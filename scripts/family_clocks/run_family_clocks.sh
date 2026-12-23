#!/bin/bash
################################################################################
# Damaging / adaptive clocks per outcome family.                               #
#                                                                              #
# The pooled classification takes one MR sign per gene over 22 outcomes; that  #
# sign does not generalise across outcome families (scripts/label_validation). #
# Here the sets are built from one family at a time (families.tsv), so a       #
# gene's label only uses that family's outcomes.                               #
#                                                                              #
# For every family (or those given as arguments), submits as dependent jobs:   #
#   06a  feature sets per CV fold, --include_outcomes <family outcomes>        #
#   06d  locus / tier annotation of the sets                                   #
#   06b  test clocks, 9 sets x 6 folds (SLURM array)                            #
#   06c  accuracy summary                                                       #
#   scripts/resilience_analysis/run_resilience.sh: gaps of the clocks,         #
#        cognition given pathology, Braak association                          #
# then collect_family_results.R (accuracy + phenotype tables of all families   #
# next to the pooled sets).                                                    #
#                                                                              #
# From the project root (login node; 06a / 06d run here, a few seconds each):  #
#   bash scripts/family_clocks/run_family_clocks.sh            # all families  #
#   bash scripts/family_clocks/run_family_clocks.sh ageing     # one family    #
# Env: BASE (results/mr/full/clock_test_v6_fam: roots are $BASE_<family>),     #
#   CLOCK_DIR (results/clock_cv_v6), OUT (results/family_clocks).              #
# Outputs: $BASE_<family>/ (features, clocks, summary.txt),                    #
#   results/resilience/<root name>/, $OUT/family_summary.txt.                  #
################################################################################
set -euo pipefail
BASE=${BASE:-results/mr/full/clock_test_v6_fam}
OUT=${OUT:-results/family_clocks}
FAM_TSV=scripts/family_clocks/families.tsv
mkdir -p logs/mr/clock_test logs/resilience logs/family_clocks "$OUT"
eval "$(micromamba shell hook --shell bash)"; micromamba activate mr      # 06a, 06d (plink)
sb() { sbatch --parsable -p batch --qos=normal "$@"; }
R='source $HOME/miniconda3/etc/profile.d/conda.sh; conda activate r-4.3.1;'

fams=("$@"); (( ${#fams[@]} )) || mapfile -t fams < <(tail -n +2 "$FAM_TSV" | cut -f1)
deps=""
for fam in "${fams[@]}"; do
        outcomes=$(awk -F'\t' -v f="$fam" '$1 == f {print $3}' "$FAM_TSV")
        [[ -n $outcomes ]] || { echo "family $fam not in $FAM_TSV"; exit 1; }
        root=${BASE}_$fam
        mkdir -p "$root/features"
        Rscript scripts/mr/06a_feature_sets.R --include_outcomes "$outcomes" --out "$root/features" > "$root/06a.log" 2>&1
        Rscript scripts/mr/06d_locus_tiers.R --features "$root/features" > "$root/06d.log" 2>&1
        j1=$(FEAT_DIR=$root/features OUT_BASE=$root sb --export=ALL --array=0-53 scripts/mr/06b_test_clocks.sh)
        j2=$(sb --dependency=afterany:$j1 -J dmg_clock_summary -c 1 --mem=16G -t 30 -o logs/mr/clock_test/summary_%j.out \
                --wrap "$R Rscript scripts/mr/06c_test_clocks_summary.R --dir $root")
        j3=$(sb --dependency=afterany:$j1 scripts/resilience_analysis/run_resilience.sh "$root")
        echo "$fam ($outcomes): root $root | 06b $j1, 06c $j2, resilience $j3" | tee "$root/jobs.txt"
        deps="$deps:$j2:$j3"
done
j4=$(sb --dependency=afterany${deps} -J family_summary -c 1 --mem=8G -t 20 -o logs/family_clocks/summary_%j.out \
        --wrap "$R Rscript scripts/family_clocks/collect_family_results.R --base $BASE --out $OUT")
echo "summary of all families: job $j4 -> $OUT/family_summary.txt"
