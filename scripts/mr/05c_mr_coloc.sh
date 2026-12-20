#!/bin/bash -l
#SBATCH --job-name=mr_full_mr
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 2
#SBATCH --mem=32GB
#SBATCH --time=16:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/full/%x_%A_%a.out
################################################################################
# Full MR run, step c: Wald / IVW MR + coloc (05c_mr_coloc.R) for one exposure #
# x chromosome x outcome group. One array per exposure:                        #
#   task t = 0 .. 22 * N_GROUPS - 1 -> chromosome t % 22 + 1, outcome group   #
#   t / 22 + 1 (the prepared outcomes, sorted by id, split into N_GROUPS       #
#   groups of near-equal size; tag g<k>).                                      #
# Output: results/mr/full/mr_coloc/<exposure>/chr<c>_g<k>_{mr,coloc}.tsv.      #
# Temporary plink files in <work>/tmp/<exposure>_chr<c>_g<k>/ (can be deleted #
# after the run). From the project root (05_launch.sh does it):              #
#   sbatch --array=0-65 --export=ALL,EXPOSURE=metabrain_cortex scripts/mr/05c_mr_coloc.sh
# Env: EXPOSURE (required), N_GROUPS (3; must match --array), WORK, FORCE=1.  #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

WORK=${WORK:-/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/full}
e=${EXPOSURE:?set EXPOSURE}
G=${N_GROUPS:-3}
t=${SLURM_ARRAY_TASK_ID:?run as an array}
c=$(( t % 22 + 1 )); g=$(( t / 22 + 1 ))
(( g <= G )) || { echo "task $t beyond $G groups"; exit 1; }
mapfile -t ALL < <(ls "$WORK/outcomes/info/" | sed 's/\.tsv$//' | sort)
n=${#ALL[@]}
lo=$(( (g - 1) * n / G )); hi=$(( g * n / G ))
outs=$(IFS=,; echo "${ALL[*]:$lo:$(( hi - lo ))}")
[[ -n $outs ]] || { echo "empty outcome group $g"; exit 0; }
if [[ -e results/mr/full/mr_coloc/$e/chr${c}_g${g}_coloc.tsv && ${FORCE:-0} != 1 ]]; then
        echo "$e chr$c g$g done already; FORCE=1 to redo"; exit 0
fi
echo "$e chr$c g$g: $outs"
/usr/bin/time -f "elapsed %e s, max RSS %M KB" \
        Rscript scripts/mr/05c_mr_coloc.R --exposure "$e" --chr "$c" --outcomes "$outs" --tag "g$g" \
        --work "$WORK" --threads "${SLURM_CPUS_PER_TASK:-2}"
