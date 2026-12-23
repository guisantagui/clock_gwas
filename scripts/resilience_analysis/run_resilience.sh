#!/bin/bash -l
################################################################################
# Resilience analysis: gaps of the test clocks (01), resilience models (02)   #
# and Braak association (03) for one test-clock root. Light (about a minute): can run on the login node   #
# or as a SLURM job. From the project root:                                    #
#   bash   scripts/resilience_analysis/run_resilience.sh results/mr/full/clock_test_v6
#   sbatch scripts/resilience_analysis/run_resilience.sh results/mr/full/clock_test_v6
#   sbatch --dependency=afterok:<06b job> scripts/resilience_analysis/run_resilience.sh <root>
# Output: results/resilience/<name of the root>/ (OUT to change it).          #
# Extra arguments after the root go to 02_resilience.R only.                   #
################################################################################
#SBATCH --job-name=resilience
#SBATCH --time=0-01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH -p batch
#SBATCH -q normal
#SBATCH --output=logs/resilience/%x_%j.out
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true   # needed outside login shells
conda activate r-4.3.1
set -euo pipefail

ROOT=${1:?give the test-clock root, e.g. results/mr/full/clock_test_v6}
shift
OUT=${OUT:-results/resilience/$(basename "$ROOT")}
mkdir -p "$OUT" logs/resilience

bash scripts/resilience_analysis/01_clock_gaps.sh "$ROOT"
Rscript scripts/resilience_analysis/02_resilience.R --root "$ROOT" --out "$OUT" "$@"
Rscript scripts/resilience_analysis/03_braak_association.R --root "$ROOT" --out "$OUT"

# record what was used
{
        echo "run: $(date '+%F %T') on $(hostname -s), job ${SLURM_JOB_ID:-local}"
        echo "root: $ROOT; extra args: $*"
        echo; echo "# inputs / code (md5, mtime)"
        for f in "$ROOT/features/counts.tsv" "${CLOCK_DIR:-results/clock_cv_v6}/individual_gaps.csv" \
                 results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv \
                 data/metadata/AMP_AD/ROSMAP/ROSMAP_clinical.csv \
                 scripts/resilience_analysis/01_clock_gaps.sh scripts/resilience_analysis/02_resilience.R \
                 scripts/resilience_analysis/03_braak_association.R \
                 scripts/clock_cv/03_collect_gaps.R; do
                [[ -f $f ]] && echo "$(md5sum < "$f" | cut -d' ' -f1)  $(date -r "$f" '+%F %T')  $f"
        done
} > "$OUT/run_info.txt"
echo "done: $OUT"
