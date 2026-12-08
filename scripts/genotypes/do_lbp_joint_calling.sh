#!/bin/bash
################################################################################
# Genotypes, step 5 (LBP) driver: GVCF calling of the LBP CRAMs, in batches.  #
#                                                                              #
# The CRAMs live on ATLAS, which is only mounted on the access node, and do   #
# not all fit on scratch. For each batch of samples this script:             #
#   1. copies <sample>.md.cram + .crai from ATLAS to scratch (rsync, ATLAS is #
#      only ever READ: no --delete, no --remove-source-files, no writes)      #
#   2. submits 05b_lbp_haplotypecaller.sh (sample x chunk array) with         #
#      'sbatch --wait', so this script blocks until the batch has finished,  #
#      while the next batch is already being copied (if the quota allows)    #
#   3. resubmits failed tasks once; stops if a batch is still incomplete      #
#   4. deletes the batch's CRAMs from SCRATCH only, and only for samples      #
#      whose gVCF chunks are all done and whose ATLAS copy exists with the    #
#      same size                                                               #
# Samples whose gVCFs are complete are skipped, so it can be restarted at any #
# time. The CRAMs already on scratch are processed first (nothing to copy).   #
#                                                                              #
# Run it on the ACCESS NODE inside tmux (needs the ATLAS mount and sbatch;    #
# the heavy work runs on compute nodes), from the project root:              #
#   tmux new -s lbp_gvcf        (or: tmux attach -t lbp_gvcf)                 #
#   bash scripts/genotypes/05a_lbp_make_intervals.sh     # once               #
#   TEST_N=5 bash scripts/genotypes/do_lbp_joint_calling.sh 2>&1 | tee -a logs/lbp_driver.log
#   bash scripts/genotypes/do_lbp_joint_calling.sh 2>&1 | tee -a logs/lbp_driver.log
#                                                                              #
# Settings (environment variables):                                           #
#   BATCH_SIZE   samples per batch (default 30)                               #
#   MAX_RUNNING  max array tasks running at once (default 100 = QOS limit)    #
#   TEST_N       >0: only the first TEST_N pending samples, keep their CRAMs  #
#   GVCF_GB      expected gVCF size per sample, for the quota check (def. 5)  #
#   MARGIN_GB    space kept free below the scratch quota (default 300)        #
#   DRY_RUN=1    only print the plan (sample counts, space), copy nothing     #
#                                                                              #
# Next steps once all samples are done: 06_lbp_genotype_gvcfs.sh (joint      #
# genotyping per block) and 07_lbp_standardise.sh (per-chromosome BCFs).     #
################################################################################
set -uo pipefail

wd=$(pwd)
script_dir=$HOME/projects/clock_gwas/scripts/genotypes
if [ "$wd" == "$script_dir" ]; then
        cd ../..
fi
source scripts/genotypes/config.sh

BATCH_SIZE=${BATCH_SIZE:-30}
MAX_RUNNING=${MAX_RUNNING:-100}
TEST_N=${TEST_N:-0}
GVCF_GB=${GVCF_GB:-5}
MARGIN_GB=${MARGIN_GB:-300}

project="LCSB_GWASClock"
atlas_dir=~/atlas.uni.lux-${project,,}/Guillem
atlas_cram_dir="${atlas_dir}/gwas_clock/data/AMP_AD/LBP/wgs_alignment/preprocessing/markduplicates"
scratch_cram_dir="$LBP_CRAM_DIR"

log() { echo "[$(date '+%F %T')] $*"; }

# Safety: everything this script deletes must be under the scratch CRAM dir.
[[ $scratch_cram_dir == /scratch/users/* && $scratch_cram_dir != "$atlas_dir"* ]] ||
        { log "unexpected scratch CRAM dir: $scratch_cram_dir"; exit 1; }

# ATLAS mount ------------------------------------------------------------------
if [[ ! -d $atlas_cram_dir ]]; then
        log "mounting ATLAS project $project"
        smb-storage mount guillem.santamaria --project "$project"
fi
[[ -d $atlas_cram_dir ]] || { log "ATLAS CRAM dir not found: $atlas_cram_dir"; exit 1; }

mapfile -t CHUNKS < <(cut -f1 "$LBP_INTERVALS/chunks.tsv" 2>/dev/null)
[[ ${#CHUNKS[@]} -gt 0 ]] || { log "no chunks: run scripts/genotypes/05a_lbp_make_intervals.sh first"; exit 1; }
mkdir -p logs/lbp_hc "$LBP_DIR/tasks" "$LBP_GVCF_DIR" "$scratch_cram_dir"

# Helpers ----------------------------------------------------------------------
cram_of() { echo "$scratch_cram_dir/$1/$1.md.cram"; }
atlas_cram_of() { echo "$atlas_cram_dir/$1/$1.md.cram"; }
fsize() { stat -c %s "$1" 2>/dev/null || echo -1; }

sample_done() {
        local c
        for c in "${CHUNKS[@]}"; do
                [[ -e $LBP_GVCF_DIR/$1/$1.$c.g.vcf.gz.done ]] || return 1
        done
}

# CRAM + CRAI on scratch with the same size as on ATLAS
on_scratch() {
        local l a
        l=$(cram_of "$1"); a=$(atlas_cram_of "$1")
        [[ $(fsize "$l") -gt 0 && $(fsize "$l") == $(fsize "$a") && $(fsize "$l.crai") == $(fsize "$a.crai") ]]
}

# KB still to copy for a list of samples, plus their expected gVCFs
needed_kb() {
        local s kb=0
        for s in "$@"; do
                on_scratch "$s" || kb=$(( kb + ($(fsize "$(atlas_cram_of "$s")") + $(fsize "$(atlas_cram_of "$s").crai")) / 1024 ))
                kb=$(( kb + GVCF_GB * 1024 * 1024 ))
        done
        echo $kb
}

# Does adding <kb> keep us MARGIN_GB below the scratch block quota?
quota_ok() {
        local used limit
        # 3rd line: /scratch <used KB>[*] <quota KB> <limit KB> ...; drop the label and any '*'
        read -r used limit < <(lfs quota -u "$USER" /scratch | awk 'NR == 3 { sub(/^ *[^ ]+ +/, ""); gsub(/\*/, ""); print $1, $2 }')
        if (( used + $1 + MARGIN_GB * 1024 * 1024 > limit )); then
                log "quota: used $(( used / 1024 / 1024 )) GB + needed $(( $1 / 1024 / 1024 )) GB + margin $MARGIN_GB GB > quota $(( limit / 1024 / 1024 )) GB"
                return 1
        fi
}

fetch() {
        local s
        for s in "$@"; do
                on_scratch "$s" && continue
                mkdir -p "$scratch_cram_dir/$s"
                rsync -a --size-only --no-perms --no-owner --no-group \
                        "$(atlas_cram_of "$s")" "$(atlas_cram_of "$s").crai" "$scratch_cram_dir/$s/" ||
                        { log "rsync failed for $s"; return 1; }
                on_scratch "$s" || { log "size mismatch after copy for $s"; return 1; }
        done
}

# Submit the missing (sample, chunk) tasks of a batch and wait for them.
run_hc() {
        local b=$1 attempt=$2; shift 2
        local tasks="$LBP_DIR/tasks/batch_${b}_try${attempt}.tsv" s c
        : > "$tasks"
        for s in "$@"; do
                for c in "${CHUNKS[@]}"; do
                        [[ -e $LBP_GVCF_DIR/$s/$s.$c.g.vcf.gz.done ]] || printf '%s\t%s\t%s\n' "$s" "$(cram_of "$s")" "$c" >> "$tasks"
                done
        done
        local n; n=$(wc -l < "$tasks")
        (( n > 0 )) || return 0
        log "batch $b try $attempt: submitting $n HaplotypeCaller tasks"
        sbatch --wait --array="1-${n}%${MAX_RUNNING}" scripts/genotypes/05b_lbp_haplotypecaller.sh "$tasks"
}

# Delete CRAMs from scratch (never ATLAS) for finished samples with an identical ATLAS copy.
remove_crams() {
        local s l
        for s in "$@"; do
                l=$(cram_of "$s")
                if ! sample_done "$s"; then log "keeping CRAM of $s (gVCF incomplete)"; continue; fi
                if ! on_scratch "$s"; then log "keeping CRAM of $s (no identical copy on ATLAS)"; continue; fi
                rm -f -- "$l" "$l.crai"
                rmdir -- "$scratch_cram_dir/$s" 2>/dev/null || true
        done
}

# Samples to process -----------------------------------------------------------
# A done sample whose CRAM is still on scratch (e.g. the driver was killed while
# its batch was running) gets its scratch CRAM removed here, same checks as above.
local_s=(); remote_s=(); n_done=0; leftover=()
while read -r s; do
        if sample_done "$s"; then
                n_done=$((n_done + 1))
                [[ -e $(cram_of "$s") ]] && leftover+=("$s")
        elif on_scratch "$s"; then local_s+=("$s")
        else remote_s+=("$s")
        fi
done < <(ls "$atlas_cram_dir" | sort -V)
if (( ${#leftover[@]} > 0 && TEST_N == 0 )) && [[ ${DRY_RUN:-0} != 1 ]]; then
        log "removing the scratch CRAMs of ${#leftover[@]} already-done samples"
        remove_crams "${leftover[@]}"
fi
pending=("${local_s[@]}" "${remote_s[@]}")
(( TEST_N > 0 )) && pending=("${pending[@]:0:TEST_N}")
n=${#pending[@]}
n_batches=$(( (n + BATCH_SIZE - 1) / BATCH_SIZE ))
log "samples: done $n_done | on scratch ${#local_s[@]} | to copy ${#remote_s[@]} | this run $n in $n_batches batches of $BATCH_SIZE | chunks ${#CHUNKS[@]}"
(( n > 0 )) || { log "nothing to do"; exit 0; }

batch() { echo "${pending[@]:$(( $1 * BATCH_SIZE )):BATCH_SIZE}"; }

if [[ ${DRY_RUN:-0} == 1 ]]; then
        read -r -a first <<< "$(batch 0)"
        log "dry run: batch 0 = ${#first[@]} samples, needs $(( $(needed_kb "${first[@]}") / 1024 / 1024 )) GB (copy + gVCFs)"
        quota_ok "$(needed_kb "${first[@]}")" && log "dry run: batch 0 fits in the quota"
        exit 0
fi

# Main loop --------------------------------------------------------------------
prefetch_pid=""
for (( b = 0; b < n_batches; b++ )); do
        read -r -a cur <<< "$(batch $b)"
        t0=$(date +%s)

        if [[ -n $prefetch_pid ]]; then
                wait "$prefetch_pid" || log "prefetch of batch $b had errors; retrying the copy now"
                prefetch_pid=""
        fi
        missing=(); for s in "${cur[@]}"; do on_scratch "$s" || missing+=("$s"); done
        if (( ${#missing[@]} > 0 )); then
                quota_ok "$(needed_kb "${missing[@]}")" || { log "not enough space for batch $b"; exit 1; }
                log "batch $b: copying ${#missing[@]} CRAMs from ATLAS"
                fetch "${missing[@]}" || exit 1
        fi

        run_hc "$b" 1 "${cur[@]}" &
        hc_pid=$!

        if (( b + 1 < n_batches )); then
                read -r -a nxt <<< "$(batch $((b + 1)))"
                if quota_ok "$(needed_kb "${nxt[@]}")"; then
                        log "batch $((b + 1)): prefetching ${#nxt[@]} CRAMs while batch $b runs"
                        fetch "${nxt[@]}" &
                        prefetch_pid=$!
                else
                        log "batch $((b + 1)): no prefetch (space); it will be copied after batch $b"
                fi
        fi

        wait "$hc_pid" || true
        incomplete=(); for s in "${cur[@]}"; do sample_done "$s" || incomplete+=("$s"); done
        if (( ${#incomplete[@]} > 0 )); then
                log "batch $b: ${#incomplete[@]} samples incomplete, resubmitting their failed tasks"
                run_hc "$b" 2 "${incomplete[@]}" || true
                incomplete=(); for s in "${cur[@]}"; do sample_done "$s" || incomplete+=("$s"); done
        fi
        if (( ${#incomplete[@]} > 0 )); then
                log "batch $b: still incomplete after retry: ${incomplete[*]}"
                log "check logs/lbp_hc/; CRAMs are kept. Stopping."
                [[ -n $prefetch_pid ]] && wait "$prefetch_pid"
                exit 1
        fi

        log "batch $b done in $(( ($(date +%s) - t0) / 60 )) min; gVCFs: $(du -sh "$LBP_GVCF_DIR" | cut -f1)"
        if (( TEST_N > 0 )); then
                log "test run: CRAMs kept"
        else
                remove_crams "${cur[@]}"
        fi
done

[[ -n $prefetch_pid ]] && wait "$prefetch_pid"
log "all requested samples done. Next: scripts/genotypes/06_lbp_genotype_gvcfs.sh"
