#!/bin/bash -l
#SBATCH --job-name=age_trend
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 32
#SBATCH --mem=64GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/age_trend/%x_%j.out
################################################################################
# SLURM wrapper for 01_age_trend.R (env r-4.3.1). Arguments are passed on.    #
# From the project root:                                                      #
#   mkdir -p logs/age_trend                                                   #
#   pilot (2026-12-16): 1,000 random genes, rep 1 fold 1, both structures     #
#   sbatch scripts/age_trend/01_age_trend.sh --rep 1 --fold 1 --n_genes 1000 \ #
#          --models granular,nested --out results/age_trend/pilot             #
################################################################################
conda activate r-4.3.1
set -euo pipefail
Rscript scripts/age_trend/01_age_trend.R --cores "${SLURM_CPUS_PER_TASK:-1}" "$@"
