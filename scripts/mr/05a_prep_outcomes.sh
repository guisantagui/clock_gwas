#!/bin/bash -l
#SBATCH --job-name=mr_full_prep
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=32GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/full/%x_%A_%a.out
################################################################################
# Full MR run, step a: 05a_prep_outcomes.R for one outcome per array task      #
# (task t -> row t + 1 of scripts/mr/outcomes.tsv; 30 outcomes: --array=0-29). #
# From the project root (05_launch.sh does it):                               #
#   sbatch --array=0-29 scripts/mr/05a_prep_outcomes.sh                        #
# Env: FORCE=1 (redo prepared outcomes).                                       #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr
t=${SLURM_ARRAY_TASK_ID:?run as an array}
id=$(awk -F'\t' -v r=$(( t + 2 )) 'NR == r {print $1}' scripts/mr/outcomes.tsv)
[[ -n $id ]] || { echo "no outcome for task $t"; exit 1; }
extra=(); [[ ${FORCE:-0} == 1 ]] && extra+=(--force)
Rscript scripts/mr/05a_prep_outcomes.R --outcomes "$id" --threads "${SLURM_CPUS_PER_TASK:-4}" "${extra[@]}"
