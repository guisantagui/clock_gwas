#!/bin/bash -l
################################################################################
# MR step 2a: download the 1000 Genomes LD reference panel (GRCh38).          #
#                                                                              #
# Source: NYGC 30x high-coverage 1000 Genomes, phased SNV/INDEL/SV panel      #
# (Byrska-Bishop et al. 2022, Cell), natively GRCh38, chr1-22. Plus the       #
# sample/population table and the sequence index of the 2504 unrelated        #
# phase 3 samples (used to drop the 698 related samples).                     #
#                                                                              #
# Run on the access node (needs internet), from the project root:             #
#   tmux new-session -d -s ld_download "SUBMIT=1 bash \                       #
#     scripts/mr/02a_ld_reference_download.sh 2>&1 | tee \                     #
#     logs/mr/ld_reference_download.log"                                       #
# (tmux: survives the end of the login / Claude session; files that fail the #
# md5 check must be deleted before a rerun, wget -c would resume them.) Restartable #
# (wget -c); ends with an md5 check against the manifest. SUBMIT=1 then       #
# submits the 02b build array + merge itself; otherwise submit them by hand. #
################################################################################
set -euo pipefail

OUT=${1:-/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38}
B=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
P=$B/working/20220422_3202_phased_SNV_INDEL_SV
PROJ=$PWD
mkdir -p "$OUT/raw"; cd "$OUT/raw"

for f in 20130606_g1k_3202_samples_ped_population.txt 1000G_2504_high_coverage.sequence.index; do
        wget -q -c "$B/$f"
done
for f in 20220804_manifest.txt README_1kGP_phased_panel_110722.pdf; do wget -q -c "$P/$f"; done

# chromosomes in parallel (NJOBS at a time; the FTP gives ~2 MB/s per connection)
for c in $(seq 1 22); do
        v=1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
        echo "$v.tbi"; echo "$v"
done | xargs -P "${NJOBS:-6}" -I{} sh -c 'wget -q -c "$0/$1" && echo "$(date "+%F %T") done $1"' "$P" {}

# md5 check (manifest: "<file> <md5>")
awk '$1 ~ /chr([0-9]+)\.filtered/ {print $2 "  " $1}' 20220804_manifest.txt > md5_expected.txt
md5sum -c md5_expected.txt | tee md5_check.txt
grep -q FAILED md5_check.txt && { echo "md5 FAILED"; exit 1; }
echo "$(date '+%F %T') download done, all md5 ok"

# SUBMIT=1: submit the build array + merge (run from the project root)
if [[ ${SUBMIT:-0} == 1 ]]; then
        cd "$PROJ"
        mkdir -p logs/mr/ld_reference
        j=$(sbatch --parsable --array=1-22 scripts/mr/02b_ld_reference_build.sh)
        m=$(sbatch --parsable --dependency=afterok:"$j" --export=ALL,MERGE=1 scripts/mr/02b_ld_reference_build.sh)
        echo "$(date '+%F %T') submitted build $j, merge $m"
fi
