#!/bin/bash -l
################################################################################
# Test damaging / adaptive clocks, step 2: one clock fold per task.            #
#                                                                              #
# Task t -> feature set SETS[t / NF], fold FOLDS[t % NF]. Same preprocessing,  #
# folds and settings as clock v6 (results/clock_cv_v6), but the elastic net    #
# only sees the genes of the feature set (02_run_fold.R --features), with the  #
# set's penalty factors.                                                       #
#                                                                              #
#   sbatch --array=0-53 scripts/mr/06b_test_clocks.sh   (9 sets x 6 folds)     #
# Run from the repository root. Feature files from 06a_feature_sets.R.         #
################################################################################
#SBATCH --job-name=dmg_clock_test
#SBATCH --time=0-02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/mr/clock_test/%x_%A_%a.out
#SBATCH --error=logs/mr/clock_test/%x_%A_%a.err
#SBATCH -p batch
#SBATCH -q normal

conda activate r-4.3.1
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

CLOCK_DIR=${CLOCK_DIR:-results/clock_cv_v6}
FEAT_DIR=${FEAT_DIR:-results/mr/full/clock_test_v6/features}
OUT_BASE=${OUT_BASE:-results/mr/full/clock_test_v6}
EXCLUDE_REGIONS=${EXCLUDE_REGIONS:-cerebellum,spinal_cord}
REP=${REP:-1}
SETS=(strict_damaging strict_adaptive strict_causal lenient_damaging lenient_adaptive lenient_causal
      ying_damaging ying_adaptive ying_causal)
FOLDS=(0 1 2 3 4 5)
NF=${#FOLDS[@]}

t=${SLURM_ARRAY_TASK_ID:?run as an array}
set_name=${SETS[$(( t / NF ))]}
k=${FOLDS[$(( t % NF ))]}
feat=$FEAT_DIR/${set_name}_rep${REP}_fold${k}.tsv
[[ -f $feat ]] || { echo "Missing $feat"; exit 1; }
echo "task $t: set $set_name rep $REP fold $k"

Rscript scripts/clock_cv/02_run_fold.R --rep "$REP" --fold "$k" \
        --folds "$CLOCK_DIR/folds.csv" --exclude_regions "$EXCLUDE_REGIONS" \
        --gene_universe all --cache_dir "$CLOCK_DIR/cache" \
        --features "$feat" --cores 2 --outdir "$OUT_BASE/$set_name"
