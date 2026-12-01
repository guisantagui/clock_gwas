#!/bin/bash
# GTEx is ONE job (no --array): the GTEx branch of 03_prepare_gtex_nabec.sh streams the whole
# 680 GB VCF once and splits per chromosome itself. An array would start identical tasks that all
# write the same gtex_all.bcf and corrupt it (what happened on Nov 12).

wd=$(pwd)
script_dir=$HOME/projects/clock_gwas/scripts/genotypes
if [ "$wd" == "$script_dir" ]; then
    cd ../..
    echo "Moving to ${HOME}/projects/clock_gwas/"
fi

source scripts/genotypes/config.sh

# Remove the output of the failed run (unreadable BCF, no index, no per-chromosome files).
if [ -e "$OUT/gtex/gtex_all.bcf" ]; then
    echo "Removing previous $OUT/gtex/gtex_all.bcf and its index"
    rm -f "$OUT/gtex/gtex_all.bcf" "$OUT/gtex/gtex_all.bcf.csi"
fi

mkdir -p logs
sbatch --job-name=prep_gtex --output=logs/prep_gtex.out \
    scripts/genotypes/03_prepare_gtex_nabec.sh gtex
