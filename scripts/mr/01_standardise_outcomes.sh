#!/bin/bash -l
#SBATCH --job-name=mr_std_outcome
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=160GB
#SBATCH --time=12:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/std_outcome/%x_%A_%a.out
################################################################################
# Standardise the outcome GWAS of scripts/mr/outcomes.tsv to GRCh38 (one     #
# array task per row; see 01_standardise_outcomes.R). From the project root:  #
#   mkdir -p logs/mr/std_outcome                                              #
#   n=$(( $(wc -l < scripts/mr/outcomes.tsv) - 1 ))                            #
#   sbatch --array=1-$n%10 scripts/mr/01_standardise_outcomes.sh             #
# One trait by id (no array):                                                 #
#   sbatch --export=ALL,ID=longevity90 scripts/mr/01_standardise_outcomes.sh  #
# Restartable: a task whose output and summary already exist is skipped      #
# unless FORCE=1.                                                             #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

spec=scripts/mr/outcomes.tsv
if [[ -n ${ID:-} ]]; then id=$ID
else id=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR == 1 {for (c = 1; c <= NF; c++) if ($c == "id") k = c}
                                                    NR == i + 1 {print $k}' "$spec"); fi
[[ -n $id ]] || { echo "no spec row for task ${SLURM_ARRAY_TASK_ID:-}"; exit 1; }

outdir=/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/outcomes_grch38
if [[ -e $outdir/$id.tsv.gz && -e results/mr/standardise/$id.summary.tsv && ${FORCE:-0} != 1 ]]; then
        echo "$id already done, skipping (FORCE=1 to redo)"; exit 0
fi
# MungeSumstats / R temp files on node-local disk, not on the shared /tmp of the access node
export TMPDIR=${SLURM_TMPDIR:-/tmp}/mr_std_${SLURM_JOB_ID}_${id}
mkdir -p "$TMPDIR"; trap 'rm -rf "$TMPDIR"' EXIT

Rscript scripts/mr/01_standardise_outcomes.R --id "$id" --outdir "$outdir" \
        --threads "${SLURM_CPUS_PER_TASK:-4}"
