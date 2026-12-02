#!/bin/bash -l
################################################################################
# Genotypes, step 5b (LBP): HaplotypeCaller in GVCF mode, one array task =    #
# one sample x one interval chunk (05a). Submitted by do_lbp_joint_calling.sh. #
#                                                                              #
# Input: a task file, one line per array index: sample <TAB> cram <TAB> chunk #
# Output: $LBP_GVCF_DIR/<sample>/<sample>.<chunk>.g.vcf.gz (+ .tbi), and an   #
#         empty .done file written only after GATK finished successfully.     #
#         Tasks whose .done exists are skipped, so resubmitting is safe.      #
#                                                                              #
# Same settings as the Sarek run that produced the existing per-sample VCFs   #
# (Broad GRCh38, md.cram without BQSR, --pcr-indel-model CONSERVATIVE), but   #
# with -ERC GVCF so the samples can be joint-genotyped. Reference blocks use   #
# coarse GQ bands (-GQB 10..60, 99) instead of GATK's 1-by-1 bands below 60:   #
# much smaller gVCFs, same variant calls (only the GQ resolution of hom-ref    #
# blocks changes).                                                             #
#                                                                              #
# Usage: sbatch --array=1-<n>%<max running> 05b_lbp_haplotypecaller.sh <tasks> #
################################################################################
#SBATCH --job-name=lbp_hc
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=16GB
#SBATCH --time=1-12:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/lbp_hc/%A_%a.out

set -euo pipefail
source "$(dirname "$0")/config.sh" 2>/dev/null || source scripts/genotypes/config.sh
activate_env

tasks=${1:?task file}
line=$(sed -n "${SLURM_ARRAY_TASK_ID:?run as a SLURM array}p" "$tasks")
IFS=$'\t' read -r sample cram chunk <<< "$line"

od=$LBP_GVCF_DIR/$sample
out=$od/$sample.$chunk.g.vcf.gz
if [[ -e $out.done ]]; then
        echo "$sample $chunk already done"
        exit 0
fi
[[ -s $cram && -s $cram.crai ]] || { echo "missing CRAM or CRAI for $sample: $cram"; exit 1; }

tmp=$od/tmp_$chunk
rm -rf "$tmp"; mkdir -p "$tmp"

echo "[$(date)] $sample $chunk: HaplotypeCaller -ERC GVCF"
gatk --java-options "-Xmx12g -XX:ParallelGCThreads=2 -Djava.io.tmpdir=$tmp" HaplotypeCaller \
        -R "$FASTA" \
        -I "$cram" \
        -L "$LBP_INTERVALS/$chunk.bed" \
        -O "$tmp/out.g.vcf.gz" \
        -ERC GVCF \
        -GQB 10 -GQB 20 -GQB 30 -GQB 40 -GQB 50 -GQB 60 -GQB 99 \
        --pcr-indel-model CONSERVATIVE \
        --native-pair-hmm-threads "$THREADS" \
        --tmp-dir "$tmp"

mv "$tmp/out.g.vcf.gz" "$out"
mv "$tmp/out.g.vcf.gz.tbi" "$out.tbi"
rm -rf "$tmp"
touch "$out.done"
echo "[$(date)] $sample $chunk done: $(du -h "$out" | cut -f1)"
