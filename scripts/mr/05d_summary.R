################################################################################
# Full MR run, step d: collect 05b (SMR / HEIDI) and 05c (MR grid, coloc) of   #
# every exposure x outcome and run the agreed checks (STATUS aim 5 items 4-5, #
# "MR validation checks"):                                                     #
#   0. completeness: expected vs present task outputs;                         #
#   1. diagnostics per exposure x outcome (instrumented, k, F, FDR, PP.H4,     #
#      supported, HEIDI); IVW vs SMR; grid and coloc-window stability;         #
#   2. positive controls (AD / PD, every exposure; rule as in the pilot);      #
#   3. check 2: MetaBrain region vs GTEx tissue(s) of the same region;         #
#   4. sign consistency (pre-specified 2026-12-20): across brain regions       #
#      (MetaBrain primary per region; GTEx for amygdala / hypothalamus, which  #
#      MetaBrain lacks), with and without cerebellum, against the same-region  #
#      MetaBrain-vs-GTEx baseline, with the coloc top variants of discordant   #
#      pairs; and across the "classify" outcomes per exposure.                 #
# All outcomes are oriented "+ = worse ageing" (00_outcome_spec.R), so signs   #
# compare across outcomes.                                                     #
# Main setting: p < 5e-8, r2 < 0.01, coloc +-500 kb; FDR = BH per exposure x  #
# outcome; supported = FDR < 0.05 and PP.H4 >= 0.8; HEIDI p < 0.01 = flag.    #
# The damaging / adaptive classification is a separate step (needs the clock  #
# v5 age-trend calls).                                                         #
# Outputs: results/mr/full/summary/ (main_results.tsv.gz, diagnostics.tsv,     #
# grid_counts.tsv, window.tsv, controls.tsv, concordance.tsv,                  #
# region_consistency.tsv.gz, outcome_consistency.tsv.gz, summary.txt).         #
#                                                                              #
# micromamba activate mr; Rscript scripts/mr/05d_summary.R                     #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
})
p <- arg_parser("Full MR run summary")
p <- add_argument(p, "--dir", help = "results dir", default = "results/mr/full")
p <- add_argument(p, "--work", help = "work dir (05a outcome info)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/full")
p <- add_argument(p, "--spec", help = "outcome table", default = "scripts/mr/outcomes.tsv")
p <- add_argument(p, "--pp4", help = "PP.H4 threshold for 'supported'", type = "numeric", default = 0.8)
p <- add_argument(p, "--fdr", help = "FDR threshold", type = "numeric", default = 0.05)
p <- add_argument(p, "--n_groups", help = "outcome groups of 05c (completeness check)", type = "integer", default = 3)
p <- add_argument(p, "--threads", help = "data.table threads", type = "integer", default = 4)
a <- parse_args(p)
setDTthreads(a$threads)
source("scripts/mr/mr_lib.R")
out <- file.path(a$dir, "summary"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
spec <- fread(a$spec, sep = "\t", select = c("id", "role"))
oinfo <- rbindlist(lapply(Sys.glob(file.path(a$work, "outcomes", "info", "*.tsv")), fread), fill = TRUE)
exps <- intersect(MR_EXPOSURES, list.dirs(file.path(a$dir, "mr_coloc"), full.names = FALSE, recursive = FALSE))

# ---- read --------------------------------------------------------------------------
rd <- function(files, drop = NULL) rbindlist(lapply(files, function(f) if (file.size(f) > 0) {
    x <- fread(f, drop = drop); if (nrow(x)) x }), fill = TRUE)
mr_files <- Sys.glob(file.path(a$dir, "mr_coloc", "*", "chr*_mr.tsv"))
co_files <- Sys.glob(file.path(a$dir, "mr_coloc", "*", "chr*_coloc.tsv"))
mr <- rd(mr_files, drop = "instruments")
co <- rd(co_files)
smr_files <- Sys.glob(file.path(a$dir, "smr", "*", "*_chr*.smr"))
smr <- rbindlist(lapply(smr_files, function(f) {
    if (file.size(f) == 0) return(NULL)
    x <- fread(f, select = c("probeID", "b_SMR", "p_SMR", "p_HEIDI", "nsnp_HEIDI"))
    x[, `:=`(exposure = basename(dirname(f)), outcome = sub("_chr[0-9]+\\.smr$", "", basename(f)))]
}))
if (nrow(smr)) setnames(smr, "probeID", "gene") else
    smr <- data.table(gene = character(0), b_SMR = numeric(0), p_SMR = numeric(0), p_HEIDI = numeric(0),
                      nsnp_HEIDI = integer(0), exposure = character(0), outcome = character(0))
cat("loaded: MR rows", nrow(mr), "| coloc rows", nrow(co), "| SMR rows", nrow(smr), "\n")

# ---- 0. completeness ------------------------------------------------------------------
comp <- rbindlist(lapply(exps, function(e) data.table(
    exposure = e,
    mr_tasks = sprintf("%d / %d", length(Sys.glob(file.path(a$dir, "mr_coloc", e, "chr*_coloc.tsv"))), 22 * a$n_groups),
    smr_files = sprintf("%d / %d", length(Sys.glob(file.path(a$dir, "smr", e, "*_chr*.smr"))), 22 * nrow(oinfo)))))

# ---- main table ------------------------------------------------------------------------
mr[, p_mr := 2 * pnorm(-abs(b / se))]
main <- mr[p_thr == 5e-8 & r2_thr == 0.01]
main[, fdr := p.adjust(p_mr, "BH"), by = .(exposure, outcome)]
c5 <- co[window == 5e5, .(exposure, outcome, gene, PP4, PP3, nsnps_coloc = nsnps, coloc_top = top_snp)]
c1 <- co[window == 1e6, .(exposure, outcome, gene, PP4_1mb = PP4)]
main <- merge(main, c5, by = c("exposure", "outcome", "gene"), all.x = TRUE)
main <- merge(main, c1, by = c("exposure", "outcome", "gene"), all.x = TRUE)
main <- merge(main, smr[, .(exposure, outcome, gene, b_SMR, p_SMR, p_HEIDI, nsnp_HEIDI)],
              by = c("exposure", "outcome", "gene"), all.x = TRUE)
main[, supported := fdr < a$fdr & !is.na(PP4) & PP4 >= a$pp4]
main[, heidi_flag := !is.na(p_HEIDI) & p_HEIDI < 0.01]
main <- merge(main, spec, by.x = "outcome", by.y = "id", all.x = TRUE)
fwrite(main, file.path(out, "main_results.tsv.gz"), sep = "\t", na = "NA", quote = FALSE)

# ---- 1. diagnostics ------------------------------------------------------------------------
diag <- merge(co[window == 5e5, .(coloc_tested = uniqueN(gene)), by = .(exposure, outcome)],
              main[, .(instrumented = .N, k1 = sum(k == 1), k4p = sum(k >= 4), f_min_lt10 = sum(f_min < 10),
                       median_f_min = as.numeric(round(median(f_min))), het_q_p_lt_0.05 = sum(q_p < 0.05, na.rm = TRUE),
                       fdr05 = sum(fdr < a$fdr), pp4_08 = sum(PP4 >= a$pp4, na.rm = TRUE),
                       supported = sum(supported), heidi_flag_supported = sum(supported & heidi_flag)),
                   by = .(exposure, outcome)], by = c("exposure", "outcome"), all = TRUE)
fwrite(diag, file.path(out, "diagnostics.tsv"), sep = "\t", na = "NA")
sup_wide <- dcast(diag, outcome ~ exposure, value.var = "supported", fill = 0)
setcolorder(sup_wide, c("outcome", intersect(exps, names(sup_wide))))
agree_smr <- main[!is.na(b_SMR), .(n = .N, sign_agree_ivw_smr = round(mean(sign(b) == sign(b_SMR)), 4),
                                   cor_b = round(cor(b, b_SMR), 3)), by = exposure]
mr[, fdr := p.adjust(p_mr, "BH"), by = .(exposure, outcome, p_thr, r2_thr)]
ref <- main[fdr < a$fdr, .(exposure, outcome, gene, sgn = sign(b))]
grid <- mr[, .(instrumented = .N, fdr05 = sum(fdr < a$fdr)), by = .(exposure, outcome, p_thr, r2_thr)]
ov <- merge(mr[fdr < a$fdr, .(exposure, outcome, gene, p_thr, r2_thr, s = sign(b))], ref,
            by = c("exposure", "outcome", "gene"))
grid <- merge(grid, ov[, .(in_main = .N, same_sign = sum(s == sgn)), by = .(exposure, outcome, p_thr, r2_thr)],
              by = c("exposure", "outcome", "p_thr", "r2_thr"), all.x = TRUE)
setorder(grid, exposure, outcome, p_thr, r2_thr)
fwrite(grid, file.path(out, "grid_counts.tsv"), sep = "\t", na = "NA")
main_n <- main[, .(main_fdr05 = sum(fdr < a$fdr)), by = .(exposure)]
grid_agg <- merge(grid[, .(fdr05 = sum(fdr05), in_main = sum(in_main, na.rm = TRUE),
                           same_sign = sum(same_sign, na.rm = TRUE)), by = .(exposure, p_thr, r2_thr)],
                  main_n, by = "exposure")
grid_agg[, recovered := round(in_main / main_fdr05, 3)]
win <- merge(c5, c1, by = c("exposure", "outcome", "gene"))[
    , .(n = .N, pp4_500kb = sum(PP4 >= a$pp4), pp4_1mb = sum(PP4_1mb >= a$pp4),
        both = sum(PP4 >= a$pp4 & PP4_1mb >= a$pp4)), by = .(exposure)]
fwrite(win, file.path(out, "window.tsv"), sep = "\t")

# ---- 2. positive controls --------------------------------------------------------------------
ctl <- data.table(
    tier = c(rep("primary", 5), rep("secondary", 10)),
    symbol = c("GPNMB", "CD38", "RAB29", "GRN", "ACE", "APH1B", "CTSB", "TMEM163", "WDR6", "LRRK2", "SPI1",
               "CD33", "BIN1", "LRRC37A", "LRRC37A2"),
    outcome = c("pd", "pd", "pd", "ad", "ad", "ad", "pd", "pd", "pd", "pd", "ad", "ad", "ad", "pd", "pd"),
    expected = c(1, -1, 1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1, -1, -1))
cres <- merge(ctl, main[, .(exposure, symbol, outcome, k, b, se, p_mr, fdr, PP4, PP4_1mb, b_SMR, p_HEIDI)],
              by = c("symbol", "outcome"), all.x = TRUE)
cres[, verdict := fifelse(is.na(b), "uninformative: not instrumented",
                  fifelse(is.na(PP4) | PP4 < a$pp4, fifelse(sign(b) == expected, "uninformative: no coloc (sign ok)",
                                                            "uninformative: no coloc (sign wrong)"),
                  fifelse(sign(b) == expected, "pass", "FAIL")))]
setorder(cres, -tier, outcome, symbol, exposure)
fwrite(cres, file.path(out, "controls.tsv"), sep = "\t", na = "NA")
ctl_sum <- cres[, .(pass = sum(verdict == "pass"), FAIL = sum(verdict == "FAIL"),
                    no_coloc_sign_ok = sum(verdict == "uninformative: no coloc (sign ok)"),
                    no_coloc_sign_wrong = sum(verdict == "uninformative: no coloc (sign wrong)"),
                    exposures_instrumented = sum(!is.na(b))), by = .(tier, symbol, outcome, expected)]

# ---- 3. check 2: MetaBrain vs GTEx, same region --------------------------------------------
conc <- rbindlist(lapply(seq_len(nrow(MR_PAIRS)), function(i) {
    m <- MR_PAIRS$metabrain[i]; g <- MR_PAIRS$gtex[i]
    if (!all(c(m, g) %in% exps)) return(NULL)
    w <- merge(main[exposure == m, .(outcome, gene, b_m = b, se_m = se, fdr_m = fdr, sup_m = supported)],
               main[exposure == g, .(outcome, gene, b_g = b, se_g = se, fdr_g = fdr, sup_g = supported)],
               by = c("outcome", "gene"))
    w[, .(metabrain = m, gtex = g, shared = .N, cor_z = round(cor(b_m / se_m, b_g / se_g), 3),
          n_fdr_either = sum(fdr_m < a$fdr | fdr_g < a$fdr),
          agree_fdr_either = round(mean(sign(b_m[fdr_m < a$fdr | fdr_g < a$fdr]) == sign(b_g[fdr_m < a$fdr | fdr_g < a$fdr])), 4),
          n_sup_either = sum(sup_m | sup_g),
          agree_sup_either = round(mean(sign(b_m[sup_m | sup_g]) == sign(b_g[sup_m | sup_g])), 4)), by = outcome]
}))
if (!nrow(conc)) conc <- data.table(outcome = character(0), metabrain = character(0), gtex = character(0), shared = integer(0),
                                    cor_z = numeric(0), n_fdr_either = integer(0), agree_fdr_either = numeric(0),
                                    n_sup_either = integer(0), agree_sup_either = numeric(0))
fwrite(conc, file.path(out, "concordance.tsv"), sep = "\t", na = "NA")
conc_agg <- conc[, .(outcomes = .N, median_cor_z = median(cor_z, na.rm = TRUE), n_fdr_either = sum(n_fdr_either),
                     agree_fdr_either = round(sum(agree_fdr_either * n_fdr_either, na.rm = TRUE) / sum(n_fdr_either), 4),
                     n_sup_either = sum(n_sup_either),
                     agree_sup_either = round(sum(agree_sup_either * n_sup_either, na.rm = TRUE) / sum(n_sup_either), 4)),
                 by = .(metabrain, gtex)]

# ---- 4. sign consistency -----------------------------------------------------------------------
# 4a across regions: one exposure per region (MetaBrain where it exists)
regions <- data.table(region = c("cortex", "basal_ganglia", "hippocampus", "cerebellum", "amygdala", "hypothalamus"),
                      exposure = c("metabrain_cortex", "metabrain_basalganglia", "metabrain_hippocampus",
                                   "metabrain_cerebellum", "gtex_amygdala", "gtex_hypothalamus"))
regions <- regions[exposure %in% exps]
rs <- merge(main[supported == TRUE, .(exposure, outcome, gene, symbol, b, coloc_top)], regions, by = "exposure")
reg_cons <- function(d) {
    d[, .(n_regions = .N, n_pos = sum(b > 0), n_neg = sum(b < 0),
          regions = paste(region, collapse = ","), signs = paste(ifelse(b > 0, "+", "-"), collapse = ""),
          top_variants = uniqueN(coloc_top)), by = .(outcome, gene, symbol)][n_regions >= 2]
}
rc_all <- reg_cons(rs)[, set := "with_cerebellum"]
rc_nocb <- reg_cons(rs[region != "cerebellum"])[, set := "without_cerebellum"]
rc <- rbind(rc_all, rc_nocb)
rc[, discordant := n_pos > 0 & n_neg > 0]
fwrite(rc, file.path(out, "region_consistency.tsv.gz"), sep = "\t")
rc_sum <- rc[, .(genes_ge2_regions = .N, discordant = sum(discordant), share = round(mean(discordant), 4),
                 discordant_same_top_variant = sum(discordant & top_variants == 1)), by = .(set)]
rc_by_outcome <- dcast(rc[, .(n = .N, disc = sum(discordant)), by = .(set, outcome)][
    , val := sprintf("%d/%d", disc, n)], outcome ~ set, value.var = "val", fill = "0/0")
# baseline: same region, MetaBrain vs GTEx, supported in both
base <- rbindlist(lapply(seq_len(nrow(MR_PAIRS)), function(i) {
    m <- MR_PAIRS$metabrain[i]; g <- MR_PAIRS$gtex[i]
    if (!all(c(m, g) %in% exps)) return(NULL)
    w <- merge(main[exposure == m & supported == TRUE, .(outcome, gene, b_m = b)],
               main[exposure == g & supported == TRUE, .(outcome, gene, b_g = b)], by = c("outcome", "gene"))
    w[, .(metabrain = m, gtex = g, n = .N, discordant = sum(sign(b_m) != sign(b_g)))]
}))
# 4b across the "classify" outcomes, per exposure
cls <- main[supported == TRUE & role == "classify", .(exposure, outcome, gene, symbol, b)]
oc <- cls[, .(n_outcomes = .N, n_pos = sum(b > 0), n_neg = sum(b < 0), outcomes = paste(outcome, collapse = ",")),
          by = .(exposure, gene, symbol)][n_outcomes >= 2]
oc[, discordant := n_pos > 0 & n_neg > 0]
fwrite(oc, file.path(out, "outcome_consistency.tsv.gz"), sep = "\t")
oc_sum <- oc[, .(genes_ge2_outcomes = .N, discordant = sum(discordant), share = round(mean(discordant), 4)), by = exposure]

# ---- runtime -------------------------------------------------------------------------------------
rt <- rbindlist(lapply(Sys.glob("logs/mr/full/mr_full_mr_*.out"), function(f) {
    l <- readLines(f, warn = FALSE)
    s <- grep("^elapsed", l, value = TRUE); h <- grep(" chr[0-9]+ g[0-9]+: ", l, value = TRUE)
    if (length(s) && length(h)) data.table(exposure = sub(" .*", "", h[1]),
                                           secs = as.numeric(sub("elapsed ([0-9.]+) s.*", "\\1", s[1])))
}))

# ---- report ------------------------------------------------------------------------------------
sink(file.path(out, "summary.txt"), split = TRUE)
cat("MR full-run summary (", format(Sys.time()), "): main setting p < 5e-8, r2 < 0.01, coloc +-500 kb; FDR = BH per\n",
    "exposure x outcome; supported = FDR < ", a$fdr, " and PP.H4 >= ", a$pp4, "; HEIDI p < 0.01 = flag\n\n", sep = "")
cat("== 0. Completeness ==\n"); print(comp, row.names = FALSE)
cat("\nOutcome coloc settings (05a):\n"); print(oinfo[, .(id, type, s = signif(s, 3), sdY, N = round(N))], row.names = FALSE)
cat("\n== 1. Diagnostics (per exposure x outcome in diagnostics.tsv) ==\nSupported genes, outcome x exposure:\n")
print(sup_wide, row.names = FALSE)
cat("\nPer exposure (summed over outcomes):\n")
print(diag[, .(outcomes = .N, instrumented_median = as.numeric(median(instrumented, na.rm = TRUE)),
               f_min_lt10 = sum(f_min_lt10, na.rm = TRUE), fdr05 = sum(fdr05, na.rm = TRUE),
               supported = sum(supported, na.rm = TRUE), heidi_flag_supported = sum(heidi_flag_supported, na.rm = TRUE)),
           by = exposure], row.names = FALSE)
cat("\nIVW / Wald vs SMR:\n"); print(agree_smr, row.names = FALSE)
cat("\nGrid (summed over outcomes): recovered = share of the main setting's FDR genes also FDR < 0.05 here:\n")
print(grid_agg[order(exposure, p_thr, r2_thr)], row.names = FALSE, nrows = 500)
cat("\nColoc window: PP.H4 >= ", a$pp4, " at +-500 kb vs +-1 Mb:\n", sep = ""); print(win, row.names = FALSE)
cat("\n== 2. Positive controls (rule: primary + instrumented + PP.H4 >= ", a$pp4, " must have the expected sign) ==\n", sep = "")
print(ctl_sum, row.names = FALSE)
cat(sprintf("primary FAILs: %d (details: controls.tsv)\n", cres[tier == "primary" & verdict == "FAIL", .N]))
if (cres[tier == "primary" & verdict == "FAIL", .N]) print(cres[tier == "primary" & verdict == "FAIL"])
cat("\n== 3. Check 2: MetaBrain region vs GTEx tissue of the same region (summed over outcomes; per outcome in concordance.tsv) ==\n")
print(conc_agg, row.names = FALSE)
cat("\n== 4. Sign consistency ==\n4a. Genes supported for the same outcome in >= 2 regions (one exposure per region:",
    paste(regions$region, regions$exposure, sep = "=", collapse = ", "), "):\n")
print(rc_sum, row.names = FALSE)
cat("Per outcome (discordant / genes in >= 2 regions):\n"); print(rc_by_outcome, row.names = FALSE)
if (!nrow(base)) base <- data.table(n = 0L, discordant = 0L)
cat("Baseline, same region (MetaBrain vs GTEx, supported in both): ", base[, sum(discordant)], " / ", base[, sum(n)],
    " discordant\n", sep = "")
if (rc[discordant == TRUE, .N]) {
    cat("Discordant genes (with cerebellum set):\n")
    print(rc[set == "with_cerebellum" & discordant == TRUE, .(outcome, symbol, regions, signs, top_variants)], row.names = FALSE, nrows = 200)
}
cat("\n4b. Genes supported for >= 2 'classify' outcomes in the same exposure:\n"); print(oc_sum, row.names = FALSE)
if (nrow(rt)) {
    cat("\n== Runtime (05c tasks) ==\n")
    print(rt[, .(tasks = .N, cpu_h = round(sum(secs) * 2 / 3600, 1), max_min = round(max(secs) / 60, 1),
                 median_min = round(median(secs) / 60, 1)), by = exposure], row.names = FALSE)
}
sink()
