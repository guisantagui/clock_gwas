################################################################################
# Full MR run (STATUS aim 5 item 5), step a: outcome files for SMR and coloc.  #
# Same as the pilot's 04a, for any set of outcomes, plus the coloc scale of    #
# each outcome taken from scripts/mr/outcomes.tsv (`scale`):                   #
#   logOR                -> type cc (s = median N_CAS / N if the file has case #
#                           counts; otherwise no s: with beta / varbeta coloc  #
#                           does not use it, checked 2026-12-20, coloc 5.2.3)  #
#   "SD ..."             -> type quant, sdY = 1                               #
#   anything else (years, logHR, points, multivariate) -> type quant, sdY      #
#                           estimated by coloc from varbeta, MAF and N         #
# Outcomes without N (ieaa, eeaa; role "annotate"): n = NA; MR and SMR run, coloc
# is skipped for quant outcomes with neither sdY nor N (05c).
# The pilot treated every non-cc outcome as sdY = 1; that was right for its    #
# outcomes (GIP1 is in SD units) but not for e.g. years or logHR.              #
#                                                                              #
# Writes, per outcome and autosome, <work>/outcomes/<id>/chr<c>.ma (SMR / COJO #
# format: SNP A1 A2 freq b se p n; SNP = CHR:BP:REF:ALT, A1 = EFFECT allele = #
# our A2; duplicated IDs dropped) and <work>/outcomes/info/<id>.tsv (one row), #
# so outcomes can be prepared in parallel. 05c reads all info/*.tsv.            #
#                                                                              #
# micromamba activate mr                                                      #
# Rscript scripts/mr/05a_prep_outcomes.R --outcomes ad                         #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
})
p <- arg_parser("Full MR run: per-chromosome outcome files (SMR .ma) + outcome info")
p <- add_argument(p, "--outcomes", help = "comma-separated outcome ids, or 'all' (scripts/mr/outcomes.tsv)", default = "all")
p <- add_argument(p, "--spec", help = "outcome table", default = "scripts/mr/outcomes.tsv")
p <- add_argument(p, "--std_dir", help = "standardised outcomes (step 1)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/outcomes_grch38")
p <- add_argument(p, "--work", help = "work dir",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/full")
p <- add_argument(p, "--threads", help = "data.table threads", type = "integer", default = 4)
p <- add_argument(p, "--force", help = "redo outcomes already prepared", flag = TRUE)
a <- parse_args(p)
setDTthreads(a$threads)

spec <- fread(a$spec, sep = "\t", select = c("id", "trait", "role", "scale"))
ids <- if (a$outcomes == "all") spec$id else strsplit(a$outcomes, ",")[[1]]
if (length(bad <- setdiff(ids, spec$id))) stop("unknown outcomes: ", paste(bad, collapse = ", "))
dir.create(file.path(a$work, "outcomes", "info"), recursive = TRUE, showWarnings = FALSE)

for (oid in ids) {
    info_f <- file.path(a$work, "outcomes", "info", paste0(oid, ".tsv"))
    if (file.exists(info_f) && !a$force) { cat(oid, ": done already (--force to redo)\n"); next }
    sc <- spec$scale[spec$id == oid]
    od <- file.path(a$work, "outcomes", oid)
    dir.create(od, recursive = TRUE, showWarnings = FALSE)
    x <- fread(file.path(a$std_dir, paste0(oid, ".tsv.gz")))
    if (!"FRQ" %in% names(x)) x[, FRQ := NA_real_]
    if (!"N" %in% names(x)) x[, N := NA_real_]   # ieaa / eeaa: no N (coloc skipped for them in 05c)
    x <- x[CHR %in% 1:22 & !is.na(BETA) & !is.na(SE) & SE > 0]
    x[, ID := paste(CHR, BP, A1, A2, sep = ":")]
    n0 <- nrow(x)
    dup <- x[duplicated(ID), unique(ID)]
    x <- x[!ID %chin% dup]
    is_cc <- grepl("^logOR", sc)
    has_cases <- all(c("N_CAS", "N") %in% names(x)) && x[, any(!is.na(N_CAS))]
    info <- data.table(id = oid, scale = sc, type = if (is_cc) "cc" else "quant",
                       s = if (is_cc && has_cases) x[, median(N_CAS / N, na.rm = TRUE)] else NA_real_,
                       sdY = if (!is_cc && grepl("^SD", sc)) 1 else NA_real_,
                       N = x[, median(N, na.rm = TRUE)], n_snps = nrow(x), n_dup_dropped = n0 - nrow(x),
                       frq_missing = x[, mean(is.na(FRQ))])
    for (cn in 1:22) {
        fwrite(x[CHR == cn, .(SNP = ID, A1 = A2, A2 = A1, freq = FRQ, b = BETA, se = SE, p = P, n = N)],
               file.path(od, sprintf("chr%d.ma", cn)), sep = "\t", na = "NA", quote = FALSE)
    }
    fwrite(info, info_f, sep = "\t", na = "NA")      # written last: marks the outcome as complete
    cat(sprintf("%s: %d SNPs (%d duplicated IDs dropped); coloc %s%s; median N %.0f\n", oid, nrow(x), n0 - nrow(x),
                info$type, if (!is.na(info$sdY)) " sdY = 1" else if (info$type == "quant") " sdY estimated" else "",
                info$N))
}
