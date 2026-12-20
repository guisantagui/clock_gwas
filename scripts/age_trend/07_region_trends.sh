#!/bin/bash -l
#SBATCH --job-name=region_trends
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 32
#SBATCH --mem=64GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/age_trend/%x_%j.out
################################################################################
# SLURM wrapper for 07_region_trends.R (env r-4.3.1). Arguments are passed on. #
# From the project root:                                                      #
#   mkdir -p logs/age_trend                                                   #
#   all ages (primary) and ages <= 70 (same age window in every region):      #
#   sbatch scripts/age_trend/07_region_trends.sh --dir results/age_trend/clock_v5/granular
#   sbatch scripts/age_trend/07_region_trends.sh --dir results/age_trend/clock_v5/granular --max_age 70
################################################################################
conda activate r-4.3.1
set -euo pipefail
Rscript scripts/age_trend/07_region_trends.R --cores "${SLURM_CPUS_PER_TASK:-1}" "$@"
