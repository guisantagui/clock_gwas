#!/bin/bash -l
#SBATCH --job-name=null_clocks
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 28
#SBATCH --mem=96GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/random_gene_null/%x_%A_%a.out
################################################################################
# Random-gene null, step 2: one CV fold per array task (task id = fold).        #
#   sbatch --array=1-5 scripts/random_gene_null/02_fit_random_clocks.sh [args]  #
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript scripts/random_gene_null/02_fit_random_clocks.R --fold "${SLURM_ARRAY_TASK_ID:?run as an array}" \
        --cores "${SLURM_CPUS_PER_TASK:-1}" "$@"
