#!/bin/bash -l
#SBATCH --job-name=age_trend_folds
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 32
#SBATCH --mem=64GB
#SBATCH --time=04:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/age_trend/%x_%A_%a.out
################################################################################
# Age-trend arm: all genes, granular random effects, every clock fold.         #
# Array task -> (rep, fold):                                                   #
#   0      -> rep 1, fold 0 (final clock, all controls: reported classification)#
#   1..15  -> rep ceil(t / 5), fold ((t - 1) mod 5) + 1 (CV folds)              #
# From the project root (env r-4.3.1):                                        #
#   mkdir -p logs/age_trend                                                   #
#   sbatch --array=0-15 scripts/age_trend/01_age_trend_array.sh               #
# Env overrides: CLOCK_DIR (results/clock_cv_v5), OUT                          #
# (results/age_trend/clock_v5/granular), MODELS (granular), N_GENES (test runs: random subset),           #
# CELL_PROPS (cell-adjusted version), FORCE=1 (redo finished tasks).           #
# Then: Rscript scripts/age_trend/02_age_trend_calls.R --dir $OUT             #
################################################################################
conda activate r-4.3.1
set -euo pipefail

CLOCK_DIR=${CLOCK_DIR:-results/clock_cv_v5}
OUT=${OUT:-results/age_trend/clock_v5/granular}
MODELS=${MODELS:-granular}
t=${SLURM_ARRAY_TASK_ID:?run as an array job}
if (( t == 0 )); then rep=1; fold=0
else rep=$(( (t - 1) / 5 + 1 )); fold=$(( (t - 1) % 5 + 1 )); fi
[[ -s $CLOCK_DIR/rep$rep/fold$fold/clock.rds ]] || { echo "no clock for rep $rep fold $fold"; exit 1; }

res=$OUT/age_trend_rep${rep}_fold${fold}.tsv.gz
if [[ -s $res && ${FORCE:-0} != 1 ]]; then echo "$res exists, skipping (FORCE=1 to redo)"; exit 0; fi

extra=()
[[ -n ${N_GENES:-} ]] && extra+=(--n_genes "$N_GENES")
[[ -n ${CELL_PROPS:-} ]] && extra+=(--cell_props "$CELL_PROPS")
echo "task $t: rep $rep fold $fold -> $OUT"
Rscript scripts/age_trend/01_age_trend.R --clock_dir "$CLOCK_DIR" --rep "$rep" --fold "$fold" \
        --models "$MODELS" --cores "${SLURM_CPUS_PER_TASK:-1}" --out "$OUT" "${extra[@]}"
