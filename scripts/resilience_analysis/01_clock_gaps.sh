#!/bin/bash -l
################################################################################
# Resilience analysis, step 1: age gaps of the damaging / adaptive test clocks. #
#                                                                              #
# For every feature-set clock under ROOT (<pool>_<class>/rep1/fold<k>/, from   #
# scripts/mr/06b_test_clocks.sh) runs scripts/clock_cv/03_collect_gaps.R with  #
# the settings of the full clock v6: adults only, 90+ level, spline df 4,      #
# cerebellum / spinal cord and batch ROSMAP_4 left out, same folds. Cases are  #
# always predicted out of sample (the clocks train on controls only).          #
# Output: ROOT/<pool>_<class>/gaps/{sample_gaps,individual_gaps}.csv, log in   #
# ROOT/<pool>_<class>/gaps.log. A few seconds per set.                         #
#                                                                              #
# From the project root:                                                       #
#   bash scripts/resilience_analysis/01_clock_gaps.sh results/mr/full/clock_test_v6
# Env: CLOCK_DIR (results/clock_cv_v6: folds), EXCLUDE_REGIONS, EXCLUDE_BATCHES,#
#   SPLINE_DF (4), GENOTYPED, LIFE_TABLE, FORCE=1 (redo sets that have gaps).  #
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true   # needed outside login shells
conda activate r-4.3.1
set -euo pipefail

ROOT=${1:?give the test-clock root, e.g. results/mr/full/clock_test_v6}
CLOCK_DIR=${CLOCK_DIR:-results/clock_cv_v6}
EXCLUDE_REGIONS=${EXCLUDE_REGIONS:-cerebellum,spinal_cord}
EXCLUDE_BATCHES=${EXCLUDE_BATCHES:-ROSMAP_4}
SPLINE_DF=${SPLINE_DF:-4}
GENOTYPED=${GENOTYPED:-data/genotypes/genotyped_individuals.txt}
LIFE_TABLE=${LIFE_TABLE:-data/life_tables/us_life_tables_e89_e90.csv}

n=0
for d in "$ROOT"/*/rep1; do
        set_dir=$(dirname "$d"); s=$(basename "$set_dir")
        [[ $s == features ]] && continue
        ok=1
        for k in 1 2 3 4 5; do   # the gaps use the CV folds; fold 0 (final model) is not needed
                [[ -s $d/fold$k/predictions.csv ]] || { echo "$s: fold $k missing (06b not run or failed): set skipped"; ok=0; break; }
        done
        (( ok )) || continue
        if [[ -s $set_dir/gaps/individual_gaps.csv && ${FORCE:-0} != 1 ]]; then echo "$s: gaps exist, skipping (FORCE=1 to redo)"; continue; fi
        Rscript scripts/clock_cv/03_collect_gaps.R --outdir "$set_dir" --folds "$CLOCK_DIR/folds.csv" \
                --exclude_regions "$EXCLUDE_REGIONS" --exclude_batches "$EXCLUDE_BATCHES" --spline_df "$SPLINE_DF" \
                --genotyped "$GENOTYPED" --life_table "$LIFE_TABLE" --write_dir "$set_dir/gaps" > "$set_dir/gaps.log" 2>&1
        echo "$s: $(grep -c . "$set_dir/gaps/individual_gaps.csv") lines in individual_gaps.csv"
        n=$((n + 1))
done
echo "gaps computed for $n sets under $ROOT"
