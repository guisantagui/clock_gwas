#!/bin/bash -l
#SBATCH --job-name=parse_counts
#SBATCH --time=0-02:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=2
#SBATCH -p batch
#SBATCH -q normal
#SBATCH --output=logs/parse_counts_%j.out
################################################################################
# Regenerate the merged counts and metadata (scripts/parse_counts/parse_counts.R) #
# without touching the files in use until the new ones are checked.             #
#   1. parse_counts.R writes to a staging directory (PARSE_COUNTS_OUT);         #
#   2. the staged files are compared with the ones in results/counts_parsed/    #
#      (counts: md5; metadata: rows, columns and cells that differ, written to  #
#      <backup>/compare.txt by compare_metadata.R);                             #
#   3. INSTALL=1: the current metadata files are copied to <backup>/ and the    #
#      staged ones installed. counts_merged.csv is replaced only if its md5     #
#      changed (replacing it makes the clock rebuild its counts cache).         #
# From the project root:                                                        #
#   sbatch scripts/parse_counts/run_parse_counts.sh <tag>          # stage + compare
#   INSTALL=1 sbatch scripts/parse_counts/run_parse_counts.sh <tag>   # and install
# <tag>: short name of the change (backup folder                                #
#   results/metadata_backup_<date>_<tag>/).                                     #
# The inputs of parse_counts.R (results/metadata_parsed/, data/metadata/) must  #
# be up to date; see STATUS.md (2026-12-21) for the notebook steps before it.   #
################################################################################
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2> /dev/null || true
conda activate r-4.3.1
set -euo pipefail
tag=${1:?tag of the change}
cur=results/counts_parsed
bk=results/metadata_backup_$(date +%F)_$tag
stage=$bk/staged
mkdir -p "$stage" logs
cp -p scripts/parse_counts/parse_counts.R "$bk/parse_counts_as_run.R"
cp -p "$cur"/geneInfo_*.tsv "$stage"/     # cached gene annotation (parse_counts.R queries biomaRt if they are missing; no network on the nodes)
echo "== parse_counts.R -> $stage: $(date)"
PARSE_COUNTS_OUT="$stage" Rscript scripts/parse_counts/parse_counts.R
echo "== compare: $(date)"
m_old=$(md5sum "$cur/counts_merged.csv" | cut -d' ' -f1); m_new=$(md5sum "$stage/counts_merged.csv" | cut -d' ' -f1)
{ echo "counts_merged.csv md5: current $m_old, staged $m_new ($([[ $m_old == "$m_new" ]] && echo identical || echo DIFFERENT))"
  Rscript scripts/parse_counts/compare_metadata.R "$cur" "$stage"; } | tee "$bk/compare.txt"
if [[ ${INSTALL:-0} == 1 ]]; then
        for f in sample_metadata_merged.csv individual_metadata_merged_rnaseq_filt.csv; do
                cp -p "$cur/$f" "$bk/$f"; cp "$stage/$f" "$cur/$f"
        done
        if [[ $m_old != "$m_new" ]]; then cp "$stage/counts_merged.csv" "$cur/counts_merged.csv"; echo "counts_merged.csv replaced"; fi
        rm -f "$stage/counts_merged.csv" "$stage"/geneInfo_*.tsv
        echo "== installed; previous metadata in $bk: $(date)"
else
        echo "== staged only (INSTALL=1 to install): $(date)"
fi
