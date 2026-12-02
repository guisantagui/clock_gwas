#!/bin/bash
################################################################################
# Genotypes, step 5a (LBP): interval files for GVCF calling and joint calling. #
#                                                                              #
# From the calling regions Sarek used (Broad wgs_calling_regions, no ALT/HLA/ #
# decoys), restricted to chr1-22, chrX:                                        #
#   chunk_NN.bed     whole chromosomes grouped in reference order, about      #
#                    CHUNK_BP calling bp each. One HaplotypeCaller task =     #
#                    one sample x one chunk; chunks.tsv lists their contigs.  #
#   blocks/block_NNN.bed  ~BLOCK_BP pieces within a chromosome. One joint-    #
#                    genotyping task = one block; blocks.tsv: block, contig,  #
#                    chunk holding that contig.                               #
#                                                                              #
# Usage (once, from the project root; light, fine on the access node):        #
#   bash scripts/genotypes/05a_lbp_make_intervals.sh                           #
################################################################################
set -euo pipefail
source scripts/genotypes/config.sh

CHUNK_BP=${CHUNK_BP:-300000000}
BLOCK_BP=${BLOCK_BP:-25000000}

mkdir -p "$LBP_INTERVALS/blocks"
cd "$LBP_INTERVALS"
rm -f chunk_*.bed chunks.tsv blocks/block_*.bed blocks.tsv

# Calling regions on chr1-22, chrX, in reference order (chr1, chr2, ..., chr22, chrX)
zcat "$LBP_CALLING_BED" |
        awk 'BEGIN { for (i = 1; i <= 22; i++) o["chr" i] = i; o["chrX"] = 23 }
             ($1 in o) { print o[$1] "\t" $0 }' |
        sort -k1,1n -k3,3n | cut -f2- > calling_regions.bed

# Chunks: whole chromosomes in reference order; a new chunk starts when adding
# the next chromosome would exceed CHUNK_BP.
awk '{ s[$1] += $3 - $2 } END { for (c in s) print c "\t" s[c] }' calling_regions.bed > contig_bp.tsv
awk -v target="$CHUNK_BP" '
        NR == FNR { size[$1] = $2; next }
        $1 != prev {
                if (prev != "" && acc + size[$1] > target) { n++; acc = 0 }
                contigs[n] = contigs[n] (contigs[n] == "" ? "" : ",") $1
                prev = $1
        }
        { print > sprintf("chunk_%02d.bed", n + 1); acc += $3 - $2 }
        END { for (i = 0; i <= n; i++) printf "chunk_%02d\t%s\n", i + 1, contigs[i] > "chunks.tsv" }
' n=0 contig_bp.tsv calling_regions.bed

# Blocks: calling regions cut into pieces of at most 5 Mb, then grouped within a
# chromosome into ~BLOCK_BP blocks.
awk 'BEGIN { OFS = "\t" } { for (s = $2; s < $3; s += 5000000) print $1, s, (s + 5000000 < $3 ? s + 5000000 : $3) }' \
        calling_regions.bed > calling_regions_split.bed
awk -v target="$BLOCK_BP" '
        NR == FNR { split($2, cs, ","); for (i in cs) chunk[cs[i]] = $1; next }
        $1 != prev || acc >= target {
                n++; acc = 0; prev = $1
                printf "block_%03d\t%s\t%s\n", n, $1, chunk[$1] > "blocks.tsv"
        }
        { print > sprintf("blocks/block_%03d.bed", n); acc += $3 - $2 }
' chunks.tsv calling_regions_split.bed

echo "calling bp: $(awk '{s += $3 - $2} END {print s}' calling_regions.bed)"
echo "chunks: $(wc -l < chunks.tsv)"; cat chunks.tsv
echo "blocks: $(wc -l < blocks.tsv)"
