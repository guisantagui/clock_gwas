#!/bin/bash -l
################################################################################
# Genotypes, step 6 (LBP): joint genotyping of the gVCFs from step 5.         #
#                                                                              #
# One array task = one block (~25 Mb within a chromosome, 05a):               #
#   GenomicsDBImport (all samples, that block) -> GenotypeGVCFs in ~5 Mb     #
#   pieces (PIECE_BP; one call per block ran out of memory) -> concat ->      #
#   SNPs only                                                                  #
#   -> GATK hard filters (FILTER column set, nothing removed yet):            #
#      QD < 2, QUAL < 30, SOR > 3, FS > 60, MQ < 40, MQRankSum < -12.5,       #
#      ReadPosRankSum < -8, ExcessHet > 54.69                                 #
#   Output: $LBP_DIR/blocks/<block>.vcf.gz (+ .tbi, .done). The GenomicsDB    #
#   workspace is deleted at the end (it is only an intermediate).             #
#   Resumable: a resubmitted task reuses a finished import and finished      #
#   pieces (.done markers in tmp_joint/<block>/). Never run two tasks on the  #
#   same block at the same time.                                               #
#                                                                              #
# Usage (from the project root):                                              #
#   bash scripts/genotypes/06_lbp_genotype_gvcfs.sh prep                       #
#        -> checks every sample has all chunks, writes the sample maps        #
#   sbatch --array=1-$(wc -l < $LBP_DIR/../lbp/intervals/blocks.tsv) \         #
#        scripts/genotypes/06_lbp_genotype_gvcfs.sh                            #
#   (the prep step prints the exact sbatch command)                          #
################################################################################
#SBATCH --job-name=lbp_joint
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=64GB
#SBATCH --time=2-00:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/lbp_joint/%A_%a.out

set -euo pipefail
source "$(dirname "$0")/config.sh" 2>/dev/null || source scripts/genotypes/config.sh
activate_env

maps=$LBP_DIR/sample_maps
mapfile -t CHUNKS < <(cut -f1 "$LBP_INTERVALS/chunks.tsv")

# Prep: one sample map per chunk (VCF sample name <TAB> gVCF of that chunk) ----
if [[ ${1:-} == prep ]]; then
        mkdir -p "$maps" logs/lbp_joint
        for c in "${CHUNKS[@]}"; do : > "$maps/$c.tsv"; done
        n_ok=0; n_bad=0
        for d in "$LBP_GVCF_DIR"/*/; do
                s=$(basename "$d"); complete=1
                for c in "${CHUNKS[@]}"; do
                        [[ -e $d/$s.$c.g.vcf.gz.done ]] || complete=0
                done
                if (( complete == 0 )); then n_bad=$((n_bad + 1)); echo "incomplete: $s"; continue; fi
                sm=$(bcftools query -l "$d/$s.${CHUNKS[0]}.g.vcf.gz")
                for c in "${CHUNKS[@]}"; do
                        printf '%s\t%s\n' "$sm" "$d$s.$c.g.vcf.gz" >> "$maps/$c.tsv"
                done
                n_ok=$((n_ok + 1))
        done
        echo "samples with all ${#CHUNKS[@]} chunks: $n_ok | incomplete: $n_bad"
        dup=$(cut -f1 "$maps/${CHUNKS[0]}.tsv" | sort | uniq -d | wc -l)
        echo "duplicated sample names: $dup"
        (( n_bad == 0 && dup == 0 )) || { echo "fix the above before joint genotyping"; exit 1; }
        echo "next: sbatch --array=1-$(wc -l < "$LBP_INTERVALS/blocks.tsv")%100 scripts/genotypes/06_lbp_genotype_gvcfs.sh"
        exit 0
fi

# Array task: one block ---------------------------------------------------------
i=${SLURM_ARRAY_TASK_ID:?run as a SLURM array over the lines of blocks.tsv}
read -r block contig chunk < <(sed -n "${i}p" "$LBP_INTERVALS/blocks.tsv")
bed=$LBP_INTERVALS/blocks/$block.bed
od=$LBP_DIR/blocks; out=$od/$block.vcf.gz
mkdir -p "$od"
if [[ -e $out.done ]]; then echo "$block already done"; exit 0; fi
[[ -s $maps/$chunk.tsv ]] || { echo "no sample map for $chunk: run '$0 prep' first"; exit 1; }

tmp=$LBP_DIR/tmp_joint/$block
mkdir -p "$tmp"
java_opts="-Xmx32g -Xms8g -XX:ParallelGCThreads=2 -Djava.io.tmpdir=$tmp"

# Resumable: the import and each GenotypeGVCFs piece leave a .done marker in $tmp,
# so a resubmitted task (e.g. after a timeout or OOM) skips the finished parts.
# Never run two tasks on the same block at once: they would share $tmp.
if [[ ! -e $tmp/db.done ]]; then
        rm -rf "$tmp/db" "$tmp/pieces" "$tmp/geno"
        echo "[$(date)] $block ($contig, $(awk '{s += $3 - $2} END {print s}' "$bed") bp, $(wc -l < "$maps/$chunk.tsv") samples): GenomicsDBImport"
        gatk --java-options "$java_opts" GenomicsDBImport \
                --sample-name-map "$maps/$chunk.tsv" \
                --genomicsdb-workspace-path "$tmp/db" \
                -L "$bed" --merge-input-intervals \
                --batch-size 50 \
                --reader-threads "$THREADS" \
                --genomicsdb-shared-posixfs-optimizations true \
                --tmp-dir "$tmp"
        touch "$tmp/db.done"
else
        echo "[$(date)] $block: GenomicsDB workspace already imported, reusing it"
fi

# GenotypeGVCFs over the whole ~25 Mb block with 493 samples keeps growing in
# memory and was OOM-killed at 48 GB after ~70% of the block (2026-12-13). So it
# runs on pieces of ~PIECE_BP calling bp (split at interval boundaries, cut
# inside an interval where needed), one after another, then the pieces are
# concatenated in order. GenotypeGVCFs only emits records starting inside -L, so
# adjacent pieces do not overlap.
PIECE_BP=${PIECE_BP:-5000000}
mkdir -p "$tmp/pieces" "$tmp/geno"
if [[ ! -e $tmp/pieces/list.txt ]]; then
        awk -v size="$PIECE_BP" -v dir="$tmp/pieces" 'BEGIN {OFS = "\t"; k = 1; acc = 0}
                {
                        s = $2; e = $3
                        while (s < e) {
                                take = size - acc; if (e - s < take) take = e - s
                                f = sprintf("%s/piece_%03d.bed", dir, k)
                                print $1, s, s + take >> f
                                s += take; acc += take
                                if (acc >= size) {k++; acc = 0}
                        }
                }' "$bed"
        ls "$tmp"/pieces/piece_*.bed | sort > "$tmp/pieces/list.txt"
fi
n_pieces=$(wc -l < "$tmp/pieces/list.txt")
while read -r pbed; do
        pn=$(basename "$pbed" .bed); pout=$tmp/geno/$pn.vcf.gz
        [[ -e $pout.done ]] && continue
        echo "[$(date)] $block: GenotypeGVCFs $pn of $n_pieces ($(awk '{s += $3 - $2} END {print s}' "$pbed") bp)"
        gatk --java-options "$java_opts" GenotypeGVCFs \
                -R "$FASTA" \
                -V "gendb://$tmp/db" \
                -L "$pbed" --merge-input-intervals \
                --genomicsdb-shared-posixfs-optimizations true \
                -O "$pout" \
                --tmp-dir "$tmp"
        touch "$pout.done"
done < "$tmp/pieces/list.txt"

echo "[$(date)] $block: concatenating $n_pieces pieces"
mapfile -t pieces < <(sed 's#/pieces/\(piece_[0-9]*\)\.bed$#/geno/\1.vcf.gz#' "$tmp/pieces/list.txt")
bcftools concat -Oz -o "$tmp/raw.vcf.gz" --threads "$THREADS" "${pieces[@]}"
bcftools index -t "$tmp/raw.vcf.gz"

echo "[$(date)] $block: SNPs + hard filters"
gatk --java-options "$java_opts" SelectVariants \
        -V "$tmp/raw.vcf.gz" --select-type-to-include SNP -O "$tmp/snps.vcf.gz"
gatk --java-options "$java_opts" VariantFiltration \
        -V "$tmp/snps.vcf.gz" -O "$tmp/filtered.vcf.gz" \
        --filter-expression "QD < 2.0" --filter-name QD2 \
        --filter-expression "QUAL < 30.0" --filter-name QUAL30 \
        --filter-expression "SOR > 3.0" --filter-name SOR3 \
        --filter-expression "FS > 60.0" --filter-name FS60 \
        --filter-expression "MQ < 40.0" --filter-name MQ40 \
        --filter-expression "MQRankSum < -12.5" --filter-name MQRankSum-12.5 \
        --filter-expression "ReadPosRankSum < -8.0" --filter-name ReadPosRankSum-8 \
        --filter-expression "ExcessHet > 54.69" --filter-name ExcessHet

mv "$tmp/filtered.vcf.gz" "$out"
mv "$tmp/filtered.vcf.gz.tbi" "$out.tbi"
n_all=$(bcftools view -H "$out" | wc -l)   # GATK .tbi has no record counts: index -n gave 0
n_pass=$(bcftools view -H -f PASS "$out" | wc -l)
rm -rf "$tmp"
touch "$out.done"
echo "[$(date)] $block done: $n_all SNPs, $n_pass PASS"
