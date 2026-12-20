################################################################################
# Full MR run, step b (helper of 05b_smr.sh): one exposure x chromosome ->     #
# SMR query file (input of `smr --qfile --make-besd`). Same as the pilot's     #
# 04b_pilot_qfile.R, for any exposure id of mr_lib.R.                         #
#                                                                              #
# Only genes with at least one SNP at p < --p_gene (SMR's own default          #
# threshold, 5e-8) are written; all their cis SNPs in the LD panel are kept    #
# (HEIDI uses them).                                                           #
# Columns: SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b   #
# se p, with SNP = CHR:BP:REF:ALT and A1 = EFFECT allele (= our A2).           #
# Probe_bp = gene position: MetaBrain GENE_POS for every source (GTEx genes    #
# missing from MetaBrain: middle of the GTEx cis window).                      #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
})
p <- arg_parser("Full MR run: SMR query file for one exposure x chromosome")
p <- add_argument(p, "--exposure", help = "exposure id (mr_lib.R: MR_EXPOSURES)")
p <- add_argument(p, "--chr", help = "autosome", type = "integer")
p <- add_argument(p, "--out", help = "output query file (plain text)")
p <- add_argument(p, "--p_gene", help = "keep genes with a SNP below this p", type = "numeric", default = 5e-8)
p <- add_argument(p, "--exp_dir", help = "harmonised exposures root",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures")
a <- parse_args(p)
source("scripts/mr/mr_lib.R")

x <- load_exposure(a$exposure, a$chr, a$exp_dir)
keep <- x[P < a$p_gene, unique(GENE)]
x <- x[GENE %chin% keep & IN_LDREF == 1]
fwrite(x[, .(SNP = ID, Chr = CHR, BP, A1 = A2, A2 = A1, Freq = FRQ, Probe = GENE, Probe_Chr = CHR,
             Probe_bp = GENE_POS, Gene = SYMBOL, Orientation = STRAND, b = BETA, se = SE, p = P)],
       a$out, sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("%s chr%d: %d genes, %d rows -> %s\n", a$exposure, a$chr, length(keep), nrow(x), a$out))
