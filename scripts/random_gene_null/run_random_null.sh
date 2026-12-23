#!/bin/bash
################################################################################
# Random-gene null of the damaging / adaptive clocks: whole pipeline.           #
#   01  random sets matched to the real ones (login node, a few minutes)        #
#   02  clocks of every set, one job per CV fold (array 1-5, 28 cores)          #
#   03  gaps + phenotype models of every replicate (array, 40 tasks)            #
#   04  real clocks against the null -> <OUT>/null_summary.txt                  #
#   05  one test across cohorts      -> <OUT>/null_combined_summary.txt         #
# From the project root:                                                        #
#   bash scripts/random_gene_null/run_random_null.sh                            #
# Strict sets (unweighted; run of 2026-12-23):                                  #
#   bash scripts/random_gene_null/run_random_null.sh                            #
# Ying-weighted sets, tau tuned inside every replicate (pre-specified test):    #
#   OUT=results/random_gene_null_weighted N=400 CLASSES=damaging,adaptive \     #
#   TARGETS=scripts/random_gene_null/targets_weighted.tsv CLEAN=1 NTASK=80 \    #
#       bash scripts/random_gene_null/run_random_null.sh                        #
# Env: OUT (results/random_gene_null), N (200 replicates per target),           #
#   TAUS (0,0.1,0.3,0.5,1,2: weighted targets), CLASSES (clocks per replicate), #
#   NTASK (40 array tasks of step 3), CLEAN=1 (delete predictions and gaps of   #
#   a replicate once its phenotype tables exist),                               #
#   TARGETS (scripts/random_gene_null/targets.tsv), SKIP_SETS=1 (keep the       #
#   existing random_sets.tsv.gz), FORCE=1 (redo the gaps / phenotypes of        #
#   replicates that already have them; needed after refitting the clocks).      #
################################################################################
set -euo pipefail
OUT=${OUT:-results/random_gene_null}
N=${N:-200}
TARGETS=${TARGETS:-scripts/random_gene_null/targets.tsv}
TAUS=${TAUS:-0,0.1,0.3,0.5,1,2}
CLASSES=${CLASSES:-damaging,adaptive,causal}
NTASK=${NTASK:-40}
mkdir -p "$OUT" logs/random_gene_null
sb() { sbatch --parsable "$@"; }
if [[ ${SKIP_SETS:-0} != 1 || ! -s $OUT/random_sets.tsv.gz ]]; then
        eval "$(micromamba shell hook --shell bash)"; micromamba activate mr
        Rscript scripts/random_gene_null/01_random_sets.R --targets "$TARGETS" --n "$N" --out "$OUT" > "$OUT/01_random_sets.log" 2>&1
fi
j2=$(sb --array=1-5 scripts/random_gene_null/02_fit_random_clocks.sh --targets "$TARGETS" --sets "$OUT/random_sets.tsv.gz" --out "$OUT" \
        --taus "$TAUS" --classes "$CLASSES")
j3=$(sb --dependency=afterok:$j2 --array=0-$((NTASK - 1)) --export=ALL,OUT="$OUT",TARGETS="$TARGETS",FORCE="${FORCE:-0}",CLEAN="${CLEAN:-0}" \
        scripts/random_gene_null/03_null_phenotypes.sh)
j4=$(sb --dependency=afterany:$j3 -p batch --qos=normal -J null_summary -c 1 --mem=16G -t 60 -o logs/random_gene_null/summary_%j.out \
        --wrap "source \$HOME/miniconda3/etc/profile.d/conda.sh; conda activate r-4.3.1; Rscript scripts/random_gene_null/04_collect_null.R --out $OUT --targets $TARGETS && Rscript scripts/random_gene_null/05_combined_test.R --out $OUT")
echo "02 clocks $j2 | 03 phenotypes $j3 | 04 + 05 summary $j4 -> $OUT/null_summary.txt, null_combined_summary.txt" | tee "$OUT/jobs.txt"
