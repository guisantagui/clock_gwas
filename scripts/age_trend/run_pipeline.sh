#!/bin/bash
################################################################################
# Age-trend arm: submit the whole pipeline for one clock run as dependent     #
# SLURM jobs (01 array -> 02 -> 05 array -> 06 -> 07 all ages / <= 70 and 04  #
# plots), for the unadjusted (primary) and the cell-adjusted (sensitivity)    #
# versions, then 03 (cell types of the genes whose call changes).             #
# From the project root:                                                       #
#   CLOCK_DIR=results/clock_cv_v5 OUT_BASE=results/age_trend/clock_v5 \        #
#       bash scripts/age_trend/run_pipeline.sh [clock job id to wait for]      #
# Outputs: $OUT_BASE/granular (primary), $OUT_BASE/granular_cell.             #
# Env: CLOCK_DIR, OUT_BASE (required), CELL_PROPS (default                    #
#   results/deconvolution/cell_props_covariates.csv), FORCE=1.               #
################################################################################
set -euo pipefail
CLOCK_DIR=${CLOCK_DIR:?set CLOCK_DIR}
OUT_BASE=${OUT_BASE:?set OUT_BASE}
CELL_PROPS=${CELL_PROPS:-results/deconvolution/cell_props_covariates.csv}
WAIT=${1:-}
mkdir -p logs/age_trend "$OUT_BASE"
R='source ~/.bashrc; conda activate r-4.3.1;'
sb() { sbatch --parsable -p batch --qos=normal "$@"; }
dep() { [[ -n $1 ]] && echo "--dependency=afterok:$1" || true; }

declare -A J
for v in granular granular_cell; do
        out=$OUT_BASE/$v
        mkdir -p "$out"
        exp="ALL,CLOCK_DIR=$CLOCK_DIR,OUT=$out"
        cp_arg=""
        if [[ $v == granular_cell ]]; then exp="$exp,CELL_PROPS=$CELL_PROPS"; cp_arg="--cell_props $CELL_PROPS"; fi
        [[ -n ${FORCE:-} ]] && exp="$exp,FORCE=$FORCE"
        j1=$(sb --array=0-15 $(dep "$WAIT") --export="$exp" scripts/age_trend/01_age_trend_array.sh)
        j2=$(sb --dependency=afterok:$j1 -J age_calls -c 1 --mem=16G -t 00:30:00 -o logs/age_trend/age_calls_%j.out \
                --wrap "$R Rscript scripts/age_trend/02_age_trend_calls.R --dir $out")
        j5=$(sb --dependency=afterok:$j2 --array=0-15 --export="$exp,DIR=$out" scripts/age_trend/05_within_cohort_array.sh)
        j6=$(sb --dependency=afterok:$j5 -J final_calls -c 1 --mem=16G -t 00:30:00 -o logs/age_trend/final_calls_%j.out \
                --wrap "$R Rscript scripts/age_trend/06_final_calls.R --dir $out")
        j7a=$(sb --dependency=afterok:$j6 -c 16 scripts/age_trend/07_region_trends.sh --dir "$out" --clock_dir "$CLOCK_DIR" $cp_arg)
        j7b=$(sb --dependency=afterok:$j6 -c 16 scripts/age_trend/07_region_trends.sh --dir "$out" --clock_dir "$CLOCK_DIR" $cp_arg --max_age 70)
        j4=$(sb --dependency=afterok:$j6 -J trend_plots -c 8 --mem=96G -t 01:00:00 -o logs/age_trend/trend_plots_%j.out \
                --wrap "$R Rscript scripts/age_trend/04_plot_trends.R --dir $out --clock_dir $CLOCK_DIR $cp_arg --n 12 --cores 8")
        J[$v]=$j2
        echo "$v ($out): 01 $j1, 02 $j2, 05 $j5, 06 $j6, 07 $j7a / $j7b (<= 70), 04 plots $j4"
done
j3=$(sb --dependency=afterok:${J[granular]}:${J[granular_cell]} -J adj_celltypes -c 1 --mem=32G -t 00:30:00 \
        -o logs/age_trend/adj_celltypes_%j.out \
        --wrap "$R Rscript scripts/age_trend/03_adjustment_celltypes.R --unadj $OUT_BASE/granular/calls_full.tsv.gz \
                --adj $OUT_BASE/granular_cell/calls_full.tsv.gz --out $OUT_BASE/granular_cell")
echo "03 cell types of changed calls: $j3"
