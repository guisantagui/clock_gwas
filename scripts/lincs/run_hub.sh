#!/bin/bash -l
#SBATCH --job-name=lincs_hub
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=64GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/lincs/%x_%j.out
################################################################################
# LINCS: Drug Repurposing Hub classes (clinical indication, disease area).      #
#   08  class file from the Hub tables and scripts/lincs/hub_class_rules.tsv    #
#   05  each class against the other compounds (Wilcoxon), files *_hub          #
#   07  the same contrasts for the random gene-set pairs, files *_hub           #
# Needs: the Hub files in data/lincs/repurposing_hub/ (download commands in     #
# scripts/lincs/README.md), step 3 for the cell types, and the coefficients of  #
# step 6 (run_random_sets.sh).                                                  #
# From the project root:                                                        #
#   sbatch scripts/lincs/run_hub.sh                                             #
# Env: LIMMA (space-separated step 3 directories; default NPC pass and NEU      #
#   all), COEFS (results/lincs/random_sets/random_clock_coefficients.tsv.gz).   #
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
LIMMA=${LIMMA:-results/lincs/drugs/NPC/limma_name_pass results/lincs/drugs/NEU/limma_name_all}
COEFS=${COEFS:-results/lincs/random_sets/random_clock_coefficients.tsv.gz}
mkdir -p logs/lincs
Rscript scripts/lincs/08_hub_classes.R
for l in $LIMMA; do
        Rscript scripts/lincs/05_moa_enrichment.R --limma "$l" --classes scripts/lincs/hub_classes.tsv --tag hub
        Rscript scripts/lincs/07_random_set_lincs.R --limma "$l" --coefs "$COEFS" --classes scripts/lincs/hub_classes.tsv --tag hub --workers "${SLURM_CPUS_PER_TASK:-1}"
done
