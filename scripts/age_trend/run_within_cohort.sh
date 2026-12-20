#!/bin/bash
################################################################################
# Age-trend arm: submit steps 5 + 6 for one 01 / 02 output directory.         #
#   05_within_cohort_array.sh (array 0-15, one task per fold), then           #
#   06_final_calls.R as a dependent job (afterok), so nothing has to wait in  #
#   a login session.                                                           #
# From the project root:                                                       #
#   bash scripts/age_trend/run_within_cohort.sh results/age_trend/clock_v5/granular  #
#   CELL_PROPS=results/deconvolution/cell_props_covariates.csv \               #
#       bash scripts/age_trend/run_within_cohort.sh results/age_trend/clock_v5/granular_cell
# Env: CELL_PROPS (cell-adjusted runs: the same file as for 01), FORCE=1.     #
################################################################################
set -euo pipefail
DIR=${1:?usage: run_within_cohort.sh <01/02 output dir>}
[[ -s $DIR/calls_by_fold.tsv.gz ]] || { echo "no $DIR/calls_by_fold.tsv.gz: run 02 first"; exit 1; }
mkdir -p logs/age_trend
exp="ALL,DIR=$DIR"
[[ -n ${CELL_PROPS:-} ]] && exp="$exp,CELL_PROPS=$CELL_PROPS"
[[ -n ${FORCE:-} ]] && exp="$exp,FORCE=$FORCE"
j=$(sbatch --parsable --array=0-15 --export="$exp" scripts/age_trend/05_within_cohort_array.sh)
f=$(sbatch --parsable --dependency=afterok:"$j" -J final_calls -c 1 --mem=16G -t 00:30:00 -p batch --qos=normal \
        -o logs/age_trend/final_calls_%j.out \
        --wrap "source ~/.bashrc; conda activate r-4.3.1; Rscript scripts/age_trend/06_final_calls.R --dir $DIR")
echo "$DIR: 05 array $j, 06 final calls $f"
