#!/bin/bash -l
################################################################################
# Genotypes, step 7 (LBP): joint-called blocks -> per-chromosome BCFs in the   #
# same format as the other cohorts (02/03).                                    #
#                                                                              #
# Per chromosome: concatenate its blocks (06) in order, keep PASS biallelic   #
# SNVs, then the common standardise() of config.sh (normalise vs GRCh38,      #
# GQ<20 | DP<10 genotypes set missing, GT only, chr:pos:ref:alt IDs).         #
# Output: $LBP_DIR/lbp_chr<c>.bcf (+ .csi); samples.txt from chr22.           #
#                                                                              #
# Usage: sbatch --array=1-23 scripts/genotypes/07_lbp_standardise.sh           #
################################################################################
#SBATCH --job-name=lbp_std
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=16GB
#SBATCH --time=0-12:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/lbp_std_%a.out

set -euo pipefail
source "$(dirname "$0")/config.sh" 2>/dev/null || source scripts/genotypes/config.sh
activate_env

i=${SLURM_ARRAY_TASK_ID:?run as a SLURM array 1-23}
c=${CHROMS[$((i - 1))]}

mapfile -t blocks < <(awk -v c="chr$c" '$2 == c {print $1}' "$LBP_INTERVALS/blocks.tsv")
files=()
for b in "${blocks[@]}"; do
        f=$LBP_DIR/blocks/$b.vcf.gz
        [[ -e $f.done ]] || { echo "chr$c: $b not done (06)"; exit 1; }
        files+=("$f")
done

tmp=$LBP_DIR/tmp_std_chr$c
rm -rf "$tmp"; mkdir -p "$tmp"
bcftools view -h "${files[0]}" > "$tmp/header.txt"

echo "[$(date)] chr$c: ${#files[@]} blocks -> PASS biallelic SNVs -> standardise"
bcftools concat -Ou "${files[@]}" |
        bcftools view -Ou -f PASS -m2 -M2 -v snps - |
        standardise "$LBP_DIR/lbp_chr$c.bcf" "$tmp/header.txt"

[[ $c == 22 ]] && bcftools query -l "$LBP_DIR/lbp_chr$c.bcf" > "$LBP_DIR/samples.txt"
rm -rf "$tmp"
echo "[$(date)] chr$c done: $(bcftools index -n "$LBP_DIR/lbp_chr$c.bcf") variants"
