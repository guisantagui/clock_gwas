#!/bin/bash -l
#SBATCH --job-name=lincs_random
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 28
#SBATCH --mem=96GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/lincs/%x_%j.out
################################################################################
# LINCS: random gene-set reference for the drug-class contrasts.                #
#   06  fold-0 clocks of the random gene-set pairs, with coefficients           #
#   07  their scores in LINCS, per-compound limma, class AUCs against the null  #
# Needs: steps 1-3 of run_lincs.sh for the cell types (limma_name_<qc>), and    #
# the random sets of scripts/random_gene_null (causal-clock run:                #
# results/random_gene_null_causal/random_sets.tsv.gz).                          #
# From the project root:                                                        #
#   sbatch scripts/lincs/run_random_sets.sh                                     #
# Env: OUT (results/lincs/random_sets), SETS, TARGETS, LIMMA (space-separated   #
#   step 3 directories; default NPC pass and NEU all), SKIP_FIT=1 (keep the     #
#   existing coefficients and only run 07), TAG (suffix of the 07 outputs).     #
# Background further from any MR signal (smallest FDR >= 0.3), NPC:             #
#   Rscript scripts/random_gene_null/01_random_sets.R --n 400 --bg_min_fdr 0.3 \ #
#     --targets scripts/random_gene_null/targets_causal.tsv --out results/lincs/random_sets_bgfdr03   (env mr)
#   sbatch --export=ALL,OUT=results/lincs/random_sets_bgfdr03,SETS=results/lincs/random_sets_bgfdr03/random_sets.tsv.gz,LIMMA=results/lincs/drugs/NPC/limma_name_pass,TAG=bgfdr03 scripts/lincs/run_random_sets.sh
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=${OUT:-results/lincs/random_sets}
SETS=${SETS:-results/random_gene_null_causal/random_sets.tsv.gz}
TARGETS=${TARGETS:-scripts/random_gene_null/targets_causal.tsv}
LIMMA=${LIMMA:-results/lincs/drugs/NPC/limma_name_pass results/lincs/drugs/NEU/limma_name_all}
nc=${SLURM_CPUS_PER_TASK:-1}
mkdir -p "$OUT" logs/lincs
if [[ ${SKIP_FIT:-0} != 1 || ! -s $OUT/random_clock_coefficients.tsv.gz ]]; then
        Rscript scripts/lincs/06_random_set_clocks.R --sets "$SETS" --targets "$TARGETS" --out "$OUT" --cores "$nc"
fi
for l in $LIMMA; do
        Rscript scripts/lincs/07_random_set_lincs.R --limma "$l" --coefs "$OUT/random_clock_coefficients.tsv.gz" --targets "$TARGETS" --workers 8 --tag "${TAG:-}"
done
