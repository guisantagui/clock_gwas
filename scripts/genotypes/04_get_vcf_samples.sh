#!/bin/bash
################################################################################
# Genotypes, step 4: sample names actually present in each callset.           #
#                                                                              #
# Writes $OUT/vcf_samples/<cohort>.txt (one VCF sample name per line). These  #
# lists are the ground truth for who is genotyped: make_sample_map.R reads    #
# them to build the sample map and genotyped_individuals.txt.                 #
#                                                                              #
#   ampad.txt  AMP-AD joint VCF after liftover (02). WGS specimenIDs, plus    #
#              some ROSMAP IDs (ROS/MAP + digits) that the biospecimen file   #
#              lists under assay snpArray.                                    #
#   nabec.txt  NABEC (03). Sample IDs (IID); UKY donors appear as KEN-xxxx.   #
#   gtex.txt   GTEx v9 (03). Sample IDs GTEX-XXXX-xxxx, one per donor.       #
#   lbp.txt    LBP joint-genotyped BCF (07; switched 2026-12-17 from the     #
#              Sarek per-sample VCFs). Names <patient>_<specimenID> (e.g.     #
#              S11088_5721-EC-10), kept by the gVCF re-calling.               #
#              lbp_dirs.tsv: Sarek directory -> per-sample VCF name, kept as  #
#              a cross-check: the joint BCF must hold the same names.         #
#                                                                              #
# Usage (from the project root, light enough for the login node):             #
#   bash scripts/genotypes/04_get_vcf_samples.sh                               #
################################################################################
set -euo pipefail

wd=$(pwd)
script_dir=$HOME/projects/clock_gwas/scripts/genotypes
if [ "$wd" == "$script_dir" ]; then
    cd ../..
fi

source scripts/genotypes/config.sh
activate_env

VS=$OUT/vcf_samples
mkdir -p $VS

# AMP-AD, NABEC, GTEx: the per-chromosome BCFs all share the same samples.
bcftools query -l $OUT/ampad/ampad_chr22.bcf > $VS/ampad.txt
bcftools query -l $OUT/nabec/nabec_chr22.bcf > $VS/nabec.txt
bcftools query -l $OUT/gtex/gtex_chr22.bcf > $VS/gtex.txt

# LBP: joint-genotyped BCF (same samples on every chromosome).
bcftools query -l $OUT/lbp/lbp_chr22.bcf > $VS/lbp.txt

# Cross-check against the Sarek per-sample VCFs (directory -> sample name).
HC=$G/AMP_AD/LBP/alignments/variant_calling/haplotypecaller
: > $VS/lbp_dirs.tsv
for d in $HC/*/; do
    s=$(basename "$d")
    v=$d/$s.haplotypecaller.vcf.gz
    if [ ! -s "$v" ]; then
        echo "LBP: missing VCF for $s"
        continue
    fi
    bcftools query -l "$v" | awk -v s="$s" '{print s "\t" $0}' >> $VS/lbp_dirs.tsv
done
n_diff=$(comm -3 <(sort $VS/lbp.txt) <(cut -f2 $VS/lbp_dirs.tsv | sort) | wc -l)
echo "LBP joint BCF vs Sarek VCF names, differing: $n_diff"

# Summary
for co in ampad nabec gtex lbp; do
    echo "$co: $(wc -l < $VS/$co.txt) samples, $(sort -u $VS/$co.txt | wc -l) unique"
done
echo "GTEx unique donors:            $(cut -d- -f1,2 $VS/gtex.txt | sort -u | wc -l)"
echo "LBP sample dirs:               $(ls -d $HC/*/ | wc -l)"
echo "LBP name not ending in its dir: $(awk -F'\t' '$2 !~ ("_" $1 "$")' $VS/lbp_dirs.tsv | wc -l)"
