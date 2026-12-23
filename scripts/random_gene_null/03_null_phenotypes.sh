#!/bin/bash -l
#SBATCH --job-name=null_pheno
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 1
#SBATCH --mem=8GB
#SBATCH --time=06:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/random_gene_null/%x_%A_%a.out
################################################################################
# Random-gene null, step 3: gaps and phenotype models of every replicate, with  #
# the scripts used for the real clocks (scripts/resilience_analysis/):          #
# 01_clock_gaps.sh, 02_resilience.R, 03_braak_association.R.                    #
# A replicate folder is <OUT>/<target>/b<b> or, for weighted targets,           #
# <OUT>/<target>/b<b>/tau<tau>. Array task i of N handles the folders i, i + N, #
# i + 2N, ...                                                                   #
#   sbatch --array=0-39 scripts/random_gene_null/03_null_phenotypes.sh          #
# Env: OUT (results/random_gene_null), TARGETS, FORCE=1 (redo finished          #
#   replicates), CLEAN=1 (delete the replicate's predictions and gaps once its  #
#   phenotype tables exist: saves most of the disk space).                      #
# Output per replicate: <folder>/phenotypes/{resilience,braak}_results.tsv      #
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
OUT=${OUT:-results/random_gene_null}
TARGETS=${TARGETS:-scripts/random_gene_null/targets.tsv}
i=${SLURM_ARRAY_TASK_ID:-0}; n=${SLURM_ARRAY_TASK_COUNT:-1}

# replicate folders = parents of the <pool>_damaging clock folders (finished ones keep phenotypes/)
mapfile -t dirs < <( { find "$OUT" -mindepth 3 -maxdepth 4 -type d -name '*_damaging' -printf '%h\n';
                       find "$OUT" -mindepth 3 -maxdepth 4 -type d -name phenotypes -printf '%h\n'; } | sort -u -V)
done_n=0
for j in "${!dirs[@]}"; do
        (( j % n == i )) || continue
        d=${dirs[$j]}
        rel=${d#"$OUT"/}; target=${rel%%/*}
        pool=$(awk -F'\t' -v t="$target" '$1 == t {print $3}' "$TARGETS")
        if [[ -s $d/phenotypes/braak_results.tsv && ${FORCE:-0} != 1 ]]; then continue; fi
        mkdir -p "$d/phenotypes"
        {
                bash scripts/resilience_analysis/01_clock_gaps.sh "$d"
                Rscript scripts/resilience_analysis/02_resilience.R --root "$d" --pools "$pool" --out "$d/phenotypes"
                Rscript scripts/resilience_analysis/03_braak_association.R --root "$d" --pools "$pool" --out "$d/phenotypes"
        } > "$d/phenotypes/log.txt" 2>&1 || { echo "FAILED: $d (see $d/phenotypes/log.txt)"; continue; }
        rm -f "$d/phenotypes/analysis_data.tsv"       # individual-level table, not needed per replicate
        if [[ ${CLEAN:-0} == 1 ]]; then rm -rf "$d/${pool}"_*; fi
        done_n=$((done_n + 1))
done
echo "task $i of $n: $done_n replicates done"
