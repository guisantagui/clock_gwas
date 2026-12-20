#!/bin/bash
################################################################################
# Full MR run (STATUS aim 5 item 5): submit everything as dependent SLURM jobs.#
#   05a outcomes (array 0-29; skipped if PREP_JOB is given or all are done)   #
#   per exposure: 05b SMR (array 0-21) and 05c MR + coloc (array 0..22*G-1)   #
#   05d summary after all of them (afterany: it reports missing outputs).     #
# Exposures: MR_EXPOSURES of mr_lib.R (16 sets, no spinal cord), or EXPOSURES. #
# From the project root:                                                       #
#   bash scripts/mr/05_launch.sh                 (log: logs/mr/full/launch_*.txt)
# Env: EXPOSURES (space-separated), N_GROUPS (3), PREP_JOB (job id of a 05a    #
# array already submitted), FORCE=1 (passed to the arrays).                    #
################################################################################
set -euo pipefail
mkdir -p logs/mr/full
WORK=/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/full
G=${N_GROUPS:-3}
if [[ -n ${EXPOSURES:-} ]]; then read -r -a EXPS <<< "$EXPOSURES"
else
        eval "$(micromamba shell hook --shell bash)"; micromamba activate mr
        mapfile -t EXPS < <(Rscript -e 'suppressMessages(library(data.table)); source("scripts/mr/mr_lib.R"); cat(MR_EXPOSURES, sep = "\n")')
fi
log=logs/mr/full/launch_$(date +%Y%m%d_%H%M%S).txt
exec > >(tee "$log") 2>&1
echo "launch $(date '+%F %T'); ${#EXPS[@]} exposures; $G outcome groups"

n_out=$(( $(wc -l < scripts/mr/outcomes.tsv) - 1 ))
dep=""
if [[ -n ${PREP_JOB:-} ]]; then dep="--dependency=afterok:$PREP_JOB"; echo "05a: waiting for $PREP_JOB"
elif (( $(ls "$WORK/outcomes/info/" 2>/dev/null | wc -l) < n_out )) || [[ ${FORCE:-0} == 1 ]]; then
        jp=$(sbatch --parsable --array=0-$(( n_out - 1 )) scripts/mr/05a_prep_outcomes.sh)
        dep="--dependency=afterok:$jp"; echo "05a outcomes: $jp"
else echo "05a: all $n_out outcomes prepared"; fi

all=()
for e in "${EXPS[@]}"; do
        exp="ALL,EXPOSURE=$e,N_GROUPS=$G"; [[ -n ${FORCE:-} ]] && exp="$exp,FORCE=$FORCE"
        js=$(sbatch --parsable $dep --array=0-21 --export="$exp" scripts/mr/05b_smr.sh)
        jm=$(sbatch --parsable $dep --array=0-$(( 22 * G - 1 )) --export="$exp" scripts/mr/05c_mr_coloc.sh)
        all+=("$js" "$jm"); echo "$e: SMR $js, MR + coloc $jm"
done
jd=$(sbatch --parsable --dependency=afterany:$(IFS=:; echo "${all[*]}") -J mr_full_summary -c 4 --mem=96G -t 4:00:00 \
        -p batch --qos=normal -o logs/mr/full/summary_%j.out \
        --wrap "eval \"\$(micromamba shell hook --shell bash)\"; micromamba activate mr; Rscript scripts/mr/05d_summary.R --n_groups $G")
echo "05d summary: $jd"
