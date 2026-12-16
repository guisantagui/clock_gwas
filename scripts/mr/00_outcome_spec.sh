#!/bin/bash -l
#SBATCH --job-name=mr_outcome_spec
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=16GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/%x_%j.out
################################################################################
# Write scripts/mr/outcomes.tsv and run the header + APOE e4 checks on every  #
# outcome file (see 00_outcome_spec.R). Run from the project root:            #
#   mkdir -p logs/mr && sbatch scripts/mr/00_outcome_spec.sh                  #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

Rscript scripts/mr/00_outcome_spec.R --apoe --cores "${SLURM_CPUS_PER_TASK:-4}"
