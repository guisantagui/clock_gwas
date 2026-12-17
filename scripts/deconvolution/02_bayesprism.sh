#!/bin/bash -l
#SBATCH --job-name=bayesprism
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 32
#SBATCH --mem=128GB
#SBATCH --time=24:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/deconvolution/%x_%A_%a.out
################################################################################
# BayesPrism per region (02_bayesprism.R, env deconv). One array task per     #
# region of scripts/clock_cv/region_map.csv (sorted; 19 regions). From the     #
# project root:                                                               #
#   sbatch --array=1-19 scripts/deconvolution/02_bayesprism.sh                #
#   one region:  sbatch --export=ALL,REGION=parietal_cortex scripts/deconvolution/02_bayesprism.sh
#   test:        sbatch --export=ALL,REGION=parietal_cortex,N_SAMPLES=20,OUT=results/deconvolution/test \
#                       scripts/deconvolution/02_bayesprism.sh                  #
# Skips regions whose output exists unless FORCE=1.                            #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate deconv

OUT=${OUT:-results/deconvolution/bayesprism}
if [[ -n ${REGION:-} ]]; then reg=$REGION
else reg=$(tail -n +2 scripts/clock_cv/region_map.csv | cut -d, -f2 | sort -u | sed -n "${SLURM_ARRAY_TASK_ID}p"); fi
[[ -n $reg ]] || { echo "no region for task ${SLURM_ARRAY_TASK_ID:-}"; exit 1; }
if [[ -s $OUT/proportions_$reg.tsv && ${FORCE:-0} != 1 ]]; then echo "$reg done, skipping"; exit 0; fi

extra=()
[[ -n ${N_SAMPLES:-} ]] && extra+=(--n_samples "$N_SAMPLES")
echo "region: $reg -> $OUT"
Rscript scripts/deconvolution/02_bayesprism.R --region "$reg" --cores "${SLURM_CPUS_PER_TASK:-1}" \
        --out "$OUT" "${extra[@]}" "$@"
