#!/bin/bash -l
#SBATCH --job-name=mr_pilot_mr
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 2
#SBATCH --mem=32GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/pilot/%x_%A_%a.out
################################################################################
# MR pilot, step c: Wald / IVW MR + coloc (04c_pilot_mr_coloc.R) for one       #
# exposure x chromosome against every pilot outcome.                           #
# Array task t = 0..43: exposure = EXPOSURES[t / 22], chromosome = t % 22 + 1. #
# Output: results/mr/pilot/mr_coloc/<exposure>/chr<c>_{mr,coloc}.tsv.          #
# Temporary plink files in <work>/tmp/<exposure>_chr<c>/ (delete after the     #
# pilot). Needs 04a_pilot_prep.R first. From the project root:                 #
#   sbatch --array=0-43 scripts/mr/04c_pilot_mr_coloc.sh                       #
# Env: EXPOSURES (default "metabrain_cortex gtex_cortex"), OUTCOMES            #
# ("gip1,ad,pd"), FORCE=1.                                                     #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

read -r -a EXPOSURES <<< "${EXPOSURES:-metabrain_cortex gtex_cortex}"
t=${SLURM_ARRAY_TASK_ID:?run as an array (0-43)}
e=${EXPOSURES[$(( t / 22 ))]}
c=$(( t % 22 + 1 ))
if [[ -e results/mr/pilot/mr_coloc/$e/chr${c}_coloc.tsv && ${FORCE:-0} != 1 ]]; then
        echo "$e chr$c done already; FORCE=1 to redo"; exit 0
fi
/usr/bin/time -f "elapsed %e s, max RSS %M KB" \
        Rscript scripts/mr/04c_pilot_mr_coloc.R --exposure "$e" --chr "$c" --outcomes "${OUTCOMES:-gip1,ad,pd}" \
        --threads "${SLURM_CPUS_PER_TASK:-2}"
