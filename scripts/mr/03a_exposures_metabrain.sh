#!/bin/bash -l
#SBATCH --job-name=mr_metabrain
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=32GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/exposures/%x_%A_%a.out
################################################################################
# MR step 3a: MetaBrain cis-eQTLs -> GRCh38 project format                     #
# (03a_exposures_metabrain.R has the details).                                 #
#                                                                              #
# Array task t = 0..109: set = SETS[t / 22], chromosome = t % 22 + 1           #
#   (0-21 cortex, 22-43 cerebellum, 44-65 basalganglia, 66-87 hippocampus,    #
#    88-109 spinalcord). GENES=1 (no array): gene tables + summaries of all    #
#   sets, after the array.                                                     #
#                                                                              #
# From the project root:                                                      #
#   mkdir -p logs/mr/exposures                                                 #
#   j=$(sbatch --parsable --array=0-109 scripts/mr/03a_exposures_metabrain.sh) #
#   sbatch --dependency=afterok:$j --export=ALL,GENES=1 \                      #
#          scripts/mr/03a_exposures_metabrain.sh                               #
# Env: SETS="cortex ..." to restrict / reorder; FORCE=1 redoes tasks whose     #
# output exists (results/mr/exposures/metabrain/<set>/chr<c>_qc.tsv).          #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

read -r -a SETS <<< "${SETS:-cortex cerebellum basalganglia hippocampus spinalcord}"
QC=results/mr/exposures/metabrain
T=${SLURM_CPUS_PER_TASK:-4}

if [[ ${GENES:-0} == 1 ]]; then
        for s in "${SETS[@]}"; do
                Rscript scripts/mr/03a_exposures_metabrain.R --set "$s" --genes --qc_dir "$QC" --threads "$T"
        done
        exit 0
fi

t=${SLURM_ARRAY_TASK_ID:?run as an array (0-109) or with GENES=1}
s=${SETS[$(( t / 22 ))]}
c=$(( t % 22 + 1 ))
if [[ -s $QC/$s/chr${c}_qc.tsv && ${FORCE:-0} != 1 ]]; then
        echo "$s chr$c done already ($QC/$s/chr${c}_qc.tsv); FORCE=1 to redo"; exit 0
fi
Rscript scripts/mr/03a_exposures_metabrain.R --set "$s" --chr "$c" --qc_dir "$QC" --threads "$T"
