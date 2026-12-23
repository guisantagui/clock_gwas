#!/bin/bash -l
#SBATCH --job-name=trend_replication
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 32
#SBATCH --mem=64GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/label_validation/%x_%j.out
################################################################################
# Leave-one-cohort-out replication of the age trends (02_age_trend_replication.R). #
# From the project root:                                                       #
#   mkdir -p logs/label_validation                                             #
#   sbatch scripts/label_validation/02_age_trend_replication.sh [extra args]   #
# e.g. --replication brainSeq_pII (default) --out results/label_validation/age_trend_replication
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript scripts/label_validation/02_age_trend_replication.R --cores "${SLURM_CPUS_PER_TASK:-1}" "$@"
