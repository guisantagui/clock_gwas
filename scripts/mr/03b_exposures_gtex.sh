#!/bin/bash -l
#SBATCH --job-name=mr_gtex
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=32GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/exposures/%x_%A_%a.out
################################################################################
# MR step 3b: GTEx v10 brain cis-eQTLs -> GRCh38 project format                #
# (03b_exposures_gtex.R has the details). Needs 03a (MetaBrain) first: each    #
# task also extracts the GTEx rows at the MetaBrain top eQTLs.                 #
#                                                                              #
# Array task t = 0..285: tissue = TISSUES[t / 22], chromosome = t % 22 + 1.    #
# GENES=1 (no array): gene tables + summaries of all tissues, after the array. #
#                                                                              #
# From the project root:                                                      #
#   mkdir -p logs/mr/exposures                                                 #
#   j=$(sbatch --parsable --array=0-285 scripts/mr/03b_exposures_gtex.sh)      #
#   sbatch --dependency=afterok:$j --export=ALL,GENES=1 scripts/mr/03b_exposures_gtex.sh #
# Env: TISSUES="cortex ..." to restrict / reorder (then fewer tasks); FORCE=1  #
# redoes tasks whose output exists (results/mr/exposures/gtex_v10/<t>/chr<c>_qc.tsv). #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

read -r -a TISSUES <<< "${TISSUES:-amygdala anterior_cingulate_cortex caudate cerebellar_hemisphere cerebellum cortex frontal_cortex hippocampus hypothalamus nucleus_accumbens putamen spinal_cord substantia_nigra}"
QC=results/mr/exposures/gtex_v10
T=${SLURM_CPUS_PER_TASK:-4}

if [[ ${GENES:-0} == 1 ]]; then
        for s in "${TISSUES[@]}"; do
                Rscript scripts/mr/03b_exposures_gtex.R --tissue "$s" --genes --qc_dir "$QC" --threads "$T"
        done
        exit 0
fi

t=${SLURM_ARRAY_TASK_ID:?run as an array (0-285) or with GENES=1}
s=${TISSUES[$(( t / 22 ))]}
c=$(( t % 22 + 1 ))
if [[ -s $QC/$s/chr${c}_qc.tsv && ${FORCE:-0} != 1 ]]; then
        echo "$s chr$c done already ($QC/$s/chr${c}_qc.tsv); FORCE=1 to redo"; exit 0
fi
Rscript scripts/mr/03b_exposures_gtex.R --tissue "$s" --chr "$c" --qc_dir "$QC" --threads "$T"
