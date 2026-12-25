#!/bin/bash -l
#SBATCH --job-name=lincs_clock
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=64GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/lincs/%x_%j.out
################################################################################
# LINCS clock pipeline for one cell type (drugs): extraction (01), clock        #
# scores (02), limma on the scores at both levels (03), DrugAge (04), moa (05).  #
# From the project root:                                                        #
#   sbatch scripts/lincs/run_lincs.sh NPC                                       #
#   sbatch scripts/lincs/run_lincs.sh NEU all      # NEU: 90% of drug wells fail QC
# Arguments: 1 cell type (NPC, NEU, ...); 2 QC filter of the limma step: pass   #
#   (default) or all.                                                           #
# Env: OUT (results/lincs/drugs), CLOCKS (scripts/lincs/clocks.tsv), FORCE=1    #
#   (re-extract even if expr.rds exists).                                       #
# Output: $OUT/<cell>/ (expr.rds, mdat.csv, clock_scores.csv,                   #
#   limma_{dose_time,name}_<qc>/).                                              #
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
cell=${1:?cell type}; qc=${2:-pass}
OUT=${OUT:-results/lincs/drugs}; CLOCKS=${CLOCKS:-scripts/lincs/clocks.tsv}
d=$OUT/$cell
mkdir -p "$d" logs/lincs
if [[ ! -s $d/expr.rds || ${FORCE:-0} == 1 ]]; then
        Rscript scripts/lincs/01_extract_lincs.R --cell "$cell" --out_dir "$d"
fi
Rscript scripts/lincs/02_clock_scores.R --dir "$d" --clocks "$CLOCKS"
for level in dose_time name; do
        Rscript scripts/lincs/03_limma_scores.R --dir "$d" --level "$level" --qc "$qc" --workers "${SLURM_CPUS_PER_TASK:-1}"
done
Rscript scripts/lincs/04_drugage_enrichment.R --limma "$d/limma_name_$qc"                                   # effect size (delta_sd)
Rscript scripts/lincs/04_drugage_enrichment.R --limma "$d/limma_name_$qc" --species "Mus|Rattus" --tag rodents
Rscript scripts/lincs/05_moa_enrichment.R --limma "$d/limma_name_$qc"                                       # pre-stated mechanism classes
