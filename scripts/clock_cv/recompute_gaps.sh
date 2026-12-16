#!/bin/bash -l
#SBATCH --job-name=clock_gaps
#SBATCH --time=0-02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH -p batch
#SBATCH -q normal
#SBATCH --output=logs/clock_gaps_%j.out
################################################################################
# Recompute the age gaps of an existing cross-fitting run (step 3 only, no     #
# refitting), with the same inputs as launch_cv.sh, into a separate folder so  #
# the run's original gaps are kept. From the project root:                     #
#   sbatch --export=ALL,OUTDIR=results/clock_cv_v4,WRITE_DIR=results/clock_cv_v4/gaps_2026-12-16 \
#          scripts/clock_cv/recompute_gaps.sh                                  #
# Extra arguments for 03_collect_gaps.R can be appended after the script name #
# (e.g. --spline_df 4).                                                        #
################################################################################
conda activate r-4.3.1
set -euo pipefail

SAMP_MDAT=${SAMP_MDAT:-results/counts_parsed/sample_metadata_merged.csv}
IND_MDAT=${IND_MDAT:-results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv}
GENOTYPED=${GENOTYPED:-data/genotypes/genotyped_individuals.txt}
LIFE_TABLE=${LIFE_TABLE:-data/life_tables/us_life_tables_e89_e90.csv}
: "${OUTDIR:?set OUTDIR (the run to recompute)}"
: "${WRITE_DIR:?set WRITE_DIR (where the new gaps go)}"
mkdir -p "$WRITE_DIR"

# record what was used (compare with $OUTDIR/run_info.txt)
{
        echo "job: ${SLURM_JOB_ID:-local} (recompute_gaps), $(date '+%F %T') on $(hostname)"
        echo "run: $OUTDIR; extra args: $*"
        echo; echo "# inputs (md5, mtime)"
        for f in "$SAMP_MDAT" "$IND_MDAT" "$GENOTYPED" "$LIFE_TABLE" "$OUTDIR/folds.csv"; do
                [[ -f $f ]] && echo "$(md5sum < "$f" | cut -d' ' -f1)  $(date -r "$f" '+%F %T')  $f"
        done
        echo; echo "# code (md5, mtime)"
        for f in scripts/clock_cv/03_collect_gaps.R scripts/clock_cv/cv_utils.R; do
                echo "$(md5sum < "$f" | cut -d' ' -f1)  $(date -r "$f" '+%F %T')  $f"
        done
} > "$WRITE_DIR/run_info.txt"

OPT_ARGS=()
[[ -f $GENOTYPED ]] && OPT_ARGS+=(--genotyped "$GENOTYPED")
[[ -f $LIFE_TABLE ]] && OPT_ARGS+=(--life_table "$LIFE_TABLE")

Rscript scripts/clock_cv/03_collect_gaps.R --samp_mdat "$SAMP_MDAT" --ind_mdat "$IND_MDAT" \
        --outdir "$OUTDIR" --folds "$OUTDIR/folds.csv" --write_dir "$WRITE_DIR" \
        "${OPT_ARGS[@]}" "$@"
