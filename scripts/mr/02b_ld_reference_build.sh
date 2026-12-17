#!/bin/bash -l
#SBATCH --job-name=mr_ld_ref
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=24GB
#SBATCH --time=08:00:00
#SBATCH -p batch
#SBATCH --qos=normal
#SBATCH --output=logs/mr/ld_reference/%x_%A_%a.out
################################################################################
# MR step 2b: build the plink LD reference from the 1000 Genomes panel        #
# downloaded by 02a. One array task per autosome, then a merge job.           #
#                                                                              #
# Per chromosome:                                                              #
#   * samples: the unrelated 2504 phase 3 samples of superpopulation SUPERPOP #
#     (default EUR = CEU, TSI, FIN, GBR, IBS: 503 samples);                    #
#   * biallelic SNVs and indels (SVs / symbolic alleles dropped), alleles    #
#     <= 50 bp, REF checked against the GRCh38 FASTA;                          #
#   * contigs renamed chrN -> N; IDs set to CHR:POS:REF:ALT, the same key as  #
#     the standardised sumstats (CHR, BP, A1 = GRCh38 ref, A2 = alt);         #
#   * MAF >= MAF in SUPERPOP (default 0.01); duplicate IDs removed;           #
#   * outputs: <out>/<superpop>/chrN.{bed,bim,fam,afreq}.                      #
#                                                                              #
# From the project root:                                                      #
#   mkdir -p logs/mr/ld_reference                                             #
#   j=$(sbatch --parsable --array=1-22 scripts/mr/02b_ld_reference_build.sh)  #
#   sbatch --dependency=afterok:$j --export=ALL,MERGE=1 \                      #
#          scripts/mr/02b_ld_reference_build.sh                               #
# MERGE=1 merges chr1-22 into <out>/<superpop>/all.{bed,bim,fam} and writes   #
# a variant-count summary. Env overrides: SUPERPOP, MAF, OUT, FORCE=1.        #
################################################################################
set -euo pipefail
eval "$(micromamba shell hook --shell bash)"
micromamba activate mr

OUT=${OUT:-/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38}
SUPERPOP=${SUPERPOP:-EUR}
MAF=${MAF:-0.01}
FASTA=/scratch/users/gsantamaria/test_large_files/gwas_clock/reference/Homo_sapiens_assembly38.fasta
RAW=$OUT/raw
D=$OUT/$SUPERPOP
mkdir -p "$D"
T=${SLURM_CPUS_PER_TASK:-4}

# ---- sample list: unrelated 2504 x superpopulation -------------------------
# (temp files per task, $$: array tasks starting together raced on one .tmp name, 2026-12-16)
keep=$D/samples.txt
if [[ ! -s $keep ]]; then
        grep -v '^#' "$RAW/1000G_2504_high_coverage.sequence.index" | cut -f10 | sort -u > "$D/.unrel.tmp.$$"
        awk -v s="$SUPERPOP" 'NR > 1 && $7 == s {print $2}' "$RAW/20130606_g1k_3202_samples_ped_population.txt" |
                sort -u | comm -12 - "$D/.unrel.tmp.$$" > "$keep.tmp.$$"
        mv "$keep.tmp.$$" "$keep"; rm -f "$D/.unrel.tmp.$$"
fi
echo "$SUPERPOP samples: $(wc -l < "$keep")"

# ---- merge -----------------------------------------------------------------
if [[ ${MERGE:-0} == 1 ]]; then
        for c in $(seq 2 22); do echo "$D/chr$c"; done > "$D/merge_list.txt"
        plink --bfile "$D/chr1" --merge-list "$D/merge_list.txt" --make-bed --out "$D/all" --threads "$T"
        {
                echo -e "chr\tn_variants\tn_snv\tn_indel"
                for c in $(seq 1 22); do
                        awk -v c="$c" 'length($5) == 1 && length($6) == 1 {s++} END {printf "%s\t%d\t%d\t%d\n", c, NR, s, NR - s}' "$D/chr$c.bim"
                done
                awk 'length($5) == 1 && length($6) == 1 {s++} END {printf "all\t%d\t%d\t%d\n", NR, s, NR - s}' "$D/all.bim"
        } > "$D/variant_counts.tsv"
        cat "$D/variant_counts.tsv"
        exit 0
fi

# ---- one chromosome ----------------------------------------------------------
c=${CHR:-$SLURM_ARRAY_TASK_ID}
vcf=$RAW/1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
[[ -s $vcf ]] || { echo "missing $vcf"; exit 1; }
if [[ -s $D/chr$c.bed && ${FORCE:-0} != 1 ]]; then echo "chr$c done, skipping (FORCE=1 to redo)"; exit 0; fi

tmp=${TMPDIR:-/tmp}/ldref_${SUPERPOP}_chr$c.$$
mkdir -p "$tmp"; trap 'rm -rf "$tmp"' EXIT
echo -e "chr$c\t$c" > "$tmp/rename.txt"

bcftools view --threads "$T" -S "$keep" -Ou "$vcf" |
        bcftools norm --threads "$T" -m -any -f "$FASTA" -c x -Ou |
        bcftools view --threads "$T" -v snps,indels -e 'strlen(REF) > 50 || strlen(ALT) > 50' -Ou |
        bcftools annotate --threads "$T" --rename-chrs "$tmp/rename.txt" -x INFO \
                --set-id '%CHROM:%POS:%REF:%ALT' -Ob -o "$tmp/chr$c.bcf"

plink2 --bcf "$tmp/chr$c.bcf" --max-alleles 2 --maf "$MAF" --rm-dup exclude-all \
        --vcf-half-call missing --make-bed --out "$tmp/chr$c" --threads "$T" --memory 16000
plink2 --bfile "$tmp/chr$c" --freq --out "$tmp/chr$c" --threads "$T"

for e in bed bim fam afreq log; do mv "$tmp/chr$c.$e" "$D/chr$c.$e"; done
echo "chr$c: $(wc -l < "$D/chr$c.bim") variants, $(wc -l < "$D/chr$c.fam") samples"
