#!/bin/bash -l
#SBATCH --job-name=within_cohort
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=96GB
#SBATCH --time=01:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/age_trend/%x_%A_%a.out
################################################################################
# Age-trend arm, step 5: within-cohort check of the curve shapes, every fold. #
# Array task -> (rep, fold), as in 01_age_trend_array.sh:                      #
#   0      -> rep 1, fold 0 (all controls: reported classification)          #
#   1..15  -> rep ceil(t / 5), fold ((t - 1) mod 5) + 1 (CV folds)              #
# Needs 01 (with spline coefficients, i.e. the _v2 runs) and 02 on DIR.       #
# From the project root (env r-4.3.1):                                        #
#   sbatch --array=0-15 --export=ALL,DIR=results/age_trend/clock_v6/granular \      #
#          scripts/age_trend/05_within_cohort_array.sh                         #
# Env: DIR (01 / 02 output dir; required), CELL_PROPS (same as for the 01 run #
# of DIR: cell-adjusted runs), CLOCK_DIR (results/clock_cv_v6), FORCE=1.      #
# Then: Rscript scripts/age_trend/06_final_calls.R --dir $DIR                 #
# (run_within_cohort.sh submits both, 06 after the array).                   #
################################################################################
conda activate r-4.3.1
set -euo pipefail

DIR=${DIR:?set DIR to the 01 / 02 output directory}
CLOCK_DIR=${CLOCK_DIR:-results/clock_cv_v6}
t=${SLURM_ARRAY_TASK_ID:?run as an array job}
if (( t == 0 )); then rep=1; fold=0
else rep=$(( (t - 1) / 5 + 1 )); fold=$(( (t - 1) % 5 + 1 )); fi

res=$DIR/within_cohort/shapes_rep${rep}_fold${fold}.tsv.gz
if [[ -s $res && ${FORCE:-0} != 1 ]]; then echo "$res exists, skipping (FORCE=1 to redo)"; exit 0; fi

extra=()
[[ -n ${CELL_PROPS:-} ]] && extra+=(--cell_props "$CELL_PROPS")
echo "task $t: rep $rep fold $fold, $DIR"
Rscript scripts/age_trend/05_within_cohort_shapes.R --dir "$DIR" --clock_dir "$CLOCK_DIR" \
        --rep "$rep" --fold "$fold" "${extra[@]}"
