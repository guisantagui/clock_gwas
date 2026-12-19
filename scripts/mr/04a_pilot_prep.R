################################################################################
# MR pilot (STATUS aim 5 item 4), step a: outcome files for SMR and coloc.     #
#                                                                              #
# For each outcome (default gip1, ad, pd) writes, per autosome,                #
#   <work>/outcomes/<id>/chr<c>.ma   GCTA-COJO / SMR format:                   #
#     SNP A1 A2 freq b se p n, with SNP = CHR:BP:REF:ALT (the key of the       #
#     exposures and the LD panel) and A1 = EFFECT allele.                      #
# The standardised outcomes (01) have A1 = GRCh38 REF and A2 = effect allele, #
# so here SMR's A1 = our A2 and SMR's A2 = our A1; b is unchanged (for A2).    #
# Duplicated IDs are dropped (both copies).                                    #
# Also writes <work>/outcomes/outcome_info.tsv: id, type (cc / quant), s =     #
# median N_CAS / N (cc), sdY (quant: 1, outcomes in SD units), median N.       #
#                                                                              #
# micromamba activate mr                                                      #
# Rscript scripts/mr/04a_pilot_prep.R [--outcomes gip1,ad,pd]                  #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
})
p <- arg_parser("MR pilot: per-chromosome outcome files (SMR .ma) + outcome info")
p <- add_argument(p, "--outcomes", help = "comma-separated outcome ids (scripts/mr/outcomes.tsv)", default = "gip1,ad,pd")
p <- add_argument(p, "--std_dir", help = "standardised outcomes (step 1)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/outcomes_grch38")
p <- add_argument(p, "--work", help = "pilot work dir",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/pilot")
p <- add_argument(p, "--threads", help = "data.table threads", type = "integer", default = 4)
a <- parse_args(p)
setDTthreads(a$threads)

info <- list()
for (id in strsplit(a$outcomes, ",")[[1]]) {
    od <- file.path(a$work, "outcomes", id)
    dir.create(od, recursive = TRUE, showWarnings = FALSE)
    x <- fread(file.path(a$std_dir, paste0(id, ".tsv.gz")))
    has_cc <- all(c("N_CAS", "N_CON") %in% names(x))
    if (!"FRQ" %in% names(x)) x[, FRQ := NA_real_]
    x <- x[CHR %in% 1:22 & !is.na(BETA) & !is.na(SE) & SE > 0]
    x[, ID := paste(CHR, BP, A1, A2, sep = ":")]
    n0 <- nrow(x)
    dup <- x[duplicated(ID), unique(ID)]
    x <- x[!ID %chin% dup]
    info[[id]] <- data.table(id = id, type = if (has_cc) "cc" else "quant",
                             s = if (has_cc) x[, median(N_CAS / N, na.rm = TRUE)] else NA_real_,
                             sdY = if (has_cc) NA_real_ else 1, N = x[, median(N, na.rm = TRUE)],
                             n_snps = nrow(x), n_dup_dropped = n0 - nrow(x), frq_missing = x[, mean(is.na(FRQ))])
    for (cn in 1:22) {
        fwrite(x[CHR == cn, .(SNP = ID, A1 = A2, A2 = A1, freq = FRQ, b = BETA, se = SE, p = P, n = N)],
               file.path(od, sprintf("chr%d.ma", cn)), sep = "\t", na = "NA", quote = FALSE)
    }
    cat(sprintf("%s: %d SNPs (%d duplicated IDs dropped)\n", id, nrow(x), n0 - nrow(x)))
}
info <- rbindlist(info)
print(info)
fwrite(info, file.path(a$work, "outcomes", "outcome_info.tsv"), sep = "\t")
