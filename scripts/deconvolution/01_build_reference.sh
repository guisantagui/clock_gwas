#!/bin/bash -l
#SBATCH --job-name=deconv_ref
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=96GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/deconvolution/%x_%j.out
################################################################################
# SLURM wrapper for 01_build_reference.py (env scrna_env). From the project    #
# root: sbatch scripts/deconvolution/01_build_reference.sh [extra args]        #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate scrna_env
python -I scripts/deconvolution/01_build_reference.py \
        --ref_dir /scratch/users/gsantamaria/test_large_files/gwas_clock/reference/siletti_2023 \
        --out "${OUT:-/scratch/users/gsantamaria/test_large_files/gwas_clock/deconvolution/reference}" "$@"
