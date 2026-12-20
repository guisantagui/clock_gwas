#!/bin/bash -l
#SBATCH --job-name=mr_full_smr
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=32GB
#SBATCH --time=08:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/full/%x_%A_%a.out
################################################################################
# Full MR run, step b: SMR + HEIDI (SMR 1.3.1, defaults as in the pilot) for   #
# one exposure x chromosome, against every outcome. One array per exposure:    #
# task t = 0..21 -> chromosome t + 1.                                          #
#   1. 05b_qfile.R -> query file (genes with a SNP at p < 5e-8);               #
#   2. smr --make-besd -> <work>/besd/<exposure>/chr<c>.{besd,epi,esi};        #
#   3. smr per outcome, LD from the 1000G EUR panel chr<c>.                    #
# Output: results/mr/full/smr/<exposure>/<outcome>_chr<c>.smr (+ .stdout,     #
# .snp_failed_freq_ck.list). Query files in <work>/tmp/ (overwritten on        #
# reruns; can be deleted after the run).                                       #
# Needs 05a (outcome .ma files). From the project root (05_launch.sh does it):#
#   sbatch --array=0-21 --export=ALL,EXPOSURE=metabrain_cortex scripts/mr/05b_smr.sh
# Env: EXPOSURE (required), OUTCOMES (space-separated; default: every outcome #
# prepared by 05a), WORK, FORCE=1.                                             #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

SMR=/scratch/users/gsantamaria/test_large_files/gwas_clock/software/smr_download/smr-1.3.1-linux-x86_64/smr
LD=/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR
WORK=${WORK:-/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/full}
e=${EXPOSURE:?set EXPOSURE}
if [[ -n ${OUTCOMES:-} ]]; then read -r -a OUTS <<< "$OUTCOMES"
else mapfile -t OUTS < <(ls "$WORK/outcomes/info/" | sed 's/\.tsv$//'); fi
(( ${#OUTS[@]} )) || { echo "no prepared outcomes in $WORK/outcomes/info"; exit 1; }
T=${SLURM_CPUS_PER_TASK:-4}
t=${SLURM_ARRAY_TASK_ID:?run as an array (0-21)}
c=$(( t + 1 ))
R=results/mr/full/smr/$e
mkdir -p "$R" "$WORK/besd/$e" "$WORK/tmp"

todo=()
for o in "${OUTS[@]}"; do [[ -e $R/${o}_chr$c.smr && ${FORCE:-0} != 1 ]] || todo+=("$o"); done
if (( ! ${#todo[@]} )); then echo "$e chr$c: all ${#OUTS[@]} outcomes done; FORCE=1 to redo"; exit 0; fi
echo "$e chr$c: ${#todo[@]} / ${#OUTS[@]} outcomes to run"

if [[ ! -s $WORK/besd/$e/chr$c.besd || ${FORCE:-0} == 1 ]]; then
        q=$WORK/tmp/${e}_chr$c.query.txt
        Rscript scripts/mr/05b_qfile.R --exposure "$e" --chr "$c" --out "$q"
        "$SMR" --qfile "$q" --make-besd --out "$WORK/besd/$e/chr$c" > "$WORK/besd/$e/chr$c.make.log" 2>&1
fi
for o in "${todo[@]}"; do
        if "$SMR" --bfile "$LD/chr$c" --gwas-summary "$WORK/outcomes/$o/chr$c.ma" \
                  --beqtl-summary "$WORK/besd/$e/chr$c" --out "$R/${o}_chr$c" --thread-num "$T" \
                  > "$R/${o}_chr$c.stdout" 2>&1; then
                # SMR writes no .smr when no probe passes; keep an empty marker so reruns skip
                [[ -e $R/${o}_chr$c.smr ]] || : > "$R/${o}_chr$c.smr"
                echo "$e chr$c $o: $(sed 1d "$R/${o}_chr$c.smr" | wc -l) probes"
        else
                failed=1   # no marker: a rerun of the task redoes this outcome
                echo "WARNING: smr failed for $e chr$c $o (see $R/${o}_chr$c.stdout)"
        fi
done
exit ${failed:-0}
