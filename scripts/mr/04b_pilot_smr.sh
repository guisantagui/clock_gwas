#!/bin/bash -l
#SBATCH --job-name=mr_pilot_smr
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=32GB
#SBATCH --time=02:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/pilot/%x_%A_%a.out
################################################################################
# MR pilot, step b: SMR + HEIDI (SMR 1.3.1) for one exposure x chromosome,     #
# against every pilot outcome.                                                 #
#                                                                              #
# Array task t = 0..43: exposure = EXPOSURES[t / 22], chromosome = t % 22 + 1. #
#   1. 04b_pilot_qfile.R -> query file (genes with a SNP at p < 5e-8);         #
#   2. smr --make-besd -> <work>/besd/<exposure>/chr<c>.{besd,epi,esi};        #
#   3. smr per outcome, LD from the 1000G EUR panel chr<c> (SMR defaults:      #
#      --peqtl-smr 5e-8, --peqtl-heidi 1.57e-3, --cis-wind 2000 kb, HEIDI on  #
#      up to 20 SNPs, --diff-freq 0.2 / --diff-freq-prop 0.05).               #
# Output: results/mr/pilot/smr/<exposure>/<outcome>_chr<c>.smr (+ .log).      #
# The query file (large, text) is written to <work>/tmp/ and overwritten on    #
# reruns; delete <work>/tmp/ when the pilot is done.                          #
#                                                                              #
# Needs 04a_pilot_prep.R first. From the project root:                         #
#   mkdir -p logs/mr/pilot                                                      #
#   sbatch --array=0-43 scripts/mr/04b_pilot_smr.sh                            #
# Env: EXPOSURES, OUTCOMES (default "gip1 ad pd"), FORCE=1.                    #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

SMR=/scratch/users/gsantamaria/test_large_files/gwas_clock/software/smr_download/smr-1.3.1-linux-x86_64/smr
LD=/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR
WORK=${WORK:-/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/pilot}
read -r -a EXPOSURES <<< "${EXPOSURES:-metabrain_cortex gtex_cortex}"
read -r -a OUTCOMES <<< "${OUTCOMES:-gip1 ad pd}"
T=${SLURM_CPUS_PER_TASK:-4}

t=${SLURM_ARRAY_TASK_ID:?run as an array (0-43)}
e=${EXPOSURES[$(( t / 22 ))]}
c=$(( t % 22 + 1 ))
R=results/mr/pilot/smr/$e
mkdir -p "$R" "$WORK/besd/$e" "$WORK/tmp"

done_all=1
for o in "${OUTCOMES[@]}"; do [[ -e $R/${o}_chr$c.smr ]] || done_all=0; done
if [[ $done_all == 1 && ${FORCE:-0} != 1 ]]; then echo "$e chr$c done already; FORCE=1 to redo"; exit 0; fi

q=$WORK/tmp/${e}_chr$c.query.txt
Rscript scripts/mr/04b_pilot_qfile.R --exposure "$e" --chr "$c" --out "$q"
"$SMR" --qfile "$q" --make-besd --out "$WORK/besd/$e/chr$c" > "$WORK/besd/$e/chr$c.make.log" 2>&1
for o in "${OUTCOMES[@]}"; do
        "$SMR" --bfile "$LD/chr$c" --gwas-summary "$WORK/outcomes/$o/chr$c.ma" \
               --beqtl-summary "$WORK/besd/$e/chr$c" --out "$R/${o}_chr$c" --thread-num "$T" \
               > "$R/${o}_chr$c.stdout" 2>&1
        # SMR writes no .smr when no probe passes; keep an empty marker so reruns skip
        [[ -e $R/${o}_chr$c.smr ]] || : > "$R/${o}_chr$c.smr"
        echo "$e chr$c $o: $(( $(wc -l < "$R/${o}_chr$c.smr") - 1 )) probes"
done
