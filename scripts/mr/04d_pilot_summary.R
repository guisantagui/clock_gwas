################################################################################
# MR pilot, step d: collect 04b (SMR / HEIDI) and 04c (MR grid, coloc) and     #
# answer the pilot questions (STATUS aim 5 item 4):                            #
#   1. diagnostics for the thresholds: genes testable / instrumented, number   #
#      of instruments, F, IVW vs SMR (top-SNP Wald) agreement, how the         #
#      significant set changes across the p x r2 grid and coloc window;        #
#   2. multiple testing: BH FDR per exposure x outcome (main setting);         #
#   3. positive controls (STATUS, approved 2026-12-19): sign, MR p, PP.H4,     #
#      HEIDI; verdict pass / FAIL / uninformative per the agreed rule;         #
#   4. check 2: MetaBrain vs GTEx cortex MR sign agreement and z correlation; #
#   5. preview of damaging / adaptive on GIP1 with the final age-trend calls. #
#                                                                              #
# Main setting: instruments p < 5e-8, r2 < 0.01; coloc +-500 kb; "supported" = #
# MR FDR < 0.05 and PP.H4 >= 0.8 (0.5 shown as an alternative).               #
# Outputs: results/mr/pilot/summary/ (main_results.tsv.gz, grid_counts.tsv,    #
# controls.tsv, concordance.tsv, classification_preview.tsv, summary.txt).     #
#                                                                              #
# micromamba activate mr; Rscript scripts/mr/04d_pilot_summary.R               #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
})
p <- arg_parser("MR pilot summary")
p <- add_argument(p, "--dir", help = "pilot results dir", default = "results/mr/pilot")
p <- add_argument(p, "--calls", help = "final age-trend calls (fold 0, primary run)",
                  default = "results/age_trend/granular_v2/calls_final_full.tsv.gz")
p <- add_argument(p, "--pp4", help = "PP.H4 threshold for 'supported'", type = "numeric", default = 0.8)
p <- add_argument(p, "--fdr", help = "FDR threshold", type = "numeric", default = 0.05)
a <- parse_args(p)
out <- file.path(a$dir, "summary"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
exps <- c("metabrain_cortex", "gtex_cortex")

rd <- function(pat) rbindlist(lapply(Sys.glob(pat), function(f) if (file.size(f) > 0) fread(f)), fill = TRUE)
mr <- rd(file.path(a$dir, "mr_coloc", "*", "chr*_mr.tsv"))
co <- rd(file.path(a$dir, "mr_coloc", "*", "chr*_coloc.tsv"))
smr <- rbindlist(lapply(exps, function(e) rbindlist(lapply(Sys.glob(file.path(a$dir, "smr", e, "*_chr*.smr")), function(f) {
    if (file.size(f) == 0) return(NULL)
    x <- fread(f); x[, `:=`(exposure = e, outcome = sub("_chr[0-9]+\\.smr$", "", basename(f)))]
}))))
setnames(smr, "probeID", "gene")
cat("loaded: MR rows", nrow(mr), "| coloc rows", nrow(co), "| SMR rows", nrow(smr), "\n")

# ---- main table --------------------------------------------------------------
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
main[, supported_pp05 := fdr < a$fdr & !is.na(PP4) & PP4 >= 0.5]
fwrite(main[, !"instruments"], file.path(out, "main_results.tsv.gz"), sep = "\t", na = "NA", quote = FALSE)

# ---- 1. diagnostics -------------------------------------------------------------
diag <- merge(co[window == 5e5, .(coloc_tested = uniqueN(gene)), by = .(exposure, outcome)],
              main[, .(instrumented = .N, k1 = sum(k == 1), k2_3 = sum(k %in% 2:3), k4p = sum(k >= 4),
                       median_k = as.numeric(median(k)), f_min_lt10 = sum(f_min < 10), median_f_min = as.numeric(round(median(f_min))),
                       het_q_p_lt_0.05 = sum(q_p < 0.05, na.rm = TRUE),
                       fdr05 = sum(fdr < a$fdr), pp4_08 = sum(PP4 >= 0.8, na.rm = TRUE),
                       supported = sum(supported), supported_pp05 = sum(supported_pp05),
                       heidi_lt_0.01_among_supported = sum(supported & p_HEIDI < 0.01, na.rm = TRUE)),
                    by = .(exposure, outcome)], by = c("exposure", "outcome"), all = TRUE)
agree_smr <- main[!is.na(b_SMR), .(n = .N, sign_agree_ivw_smr = round(mean(sign(b) == sign(b_SMR)), 4),
                                   cor_b = round(cor(b, b_SMR), 3)), by = .(exposure, outcome)]
# grid: significant genes per setting, and overlap with the main setting
mr[, fdr := p.adjust(p_mr, "BH"), by = .(exposure, outcome, p_thr, r2_thr)]
ref <- main[fdr < a$fdr, .(exposure, outcome, gene, sgn = sign(b))]
grid <- mr[, .(instrumented = .N, fdr05 = sum(fdr < a$fdr)), by = .(exposure, outcome, p_thr, r2_thr)]
ov <- merge(mr[fdr < a$fdr, .(exposure, outcome, gene, p_thr, r2_thr, s = sign(b))], ref,
            by = c("exposure", "outcome", "gene"))
grid <- merge(grid, ov[, .(in_main = .N, same_sign = sum(s == sgn)), by = .(exposure, outcome, p_thr, r2_thr)],
              by = c("exposure", "outcome", "p_thr", "r2_thr"), all.x = TRUE)
setorder(grid, exposure, outcome, p_thr, r2_thr)
fwrite(grid, file.path(out, "grid_counts.tsv"), sep = "\t")
win <- merge(c5, c1, by = c("exposure", "outcome", "gene"))[
    , .(n = .N, pp4_08_500kb = sum(PP4 >= 0.8), pp4_08_1mb = sum(PP4_1mb >= 0.8),
        both = sum(PP4 >= 0.8 & PP4_1mb >= 0.8)), by = .(exposure, outcome)]

# ---- 3. positive controls ----------------------------------------------------------
ctl <- data.table(
    tier = c("primary", "primary", "primary", "primary", "primary", "secondary", "secondary", "secondary",
             "secondary", "secondary", "secondary", "secondary", "secondary", "secondary", "secondary"),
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
setorder(cres, exposure, -tier, outcome, symbol)
fwrite(cres, file.path(out, "controls.tsv"), sep = "\t", na = "NA")

# ---- 4. check 2: MetaBrain vs GTEx ----------------------------------------------------
w <- dcast(main, outcome + gene + symbol ~ exposure, value.var = c("b", "se", "fdr", "supported"))
w <- w[!is.na(b_metabrain_cortex) & !is.na(b_gtex_cortex)]
conc <- rbindlist(lapply(split(w, by = "outcome"), function(d) {
    s1 <- d[fdr_metabrain_cortex < a$fdr | fdr_gtex_cortex < a$fdr]
    s2 <- d[supported_metabrain_cortex | supported_gtex_cortex]
    data.table(outcome = d$outcome[1], shared_instrumented = nrow(d),
               cor_z = round(cor(d$b_metabrain_cortex / d$se_metabrain_cortex, d$b_gtex_cortex / d$se_gtex_cortex), 3),
               n_fdr_either = nrow(s1), agree_fdr_either = round(mean(sign(s1$b_metabrain_cortex) == sign(s1$b_gtex_cortex)), 4),
               binom_p_fdr_either = if (nrow(s1)) signif(binom.test(sum(sign(s1$b_metabrain_cortex) == sign(s1$b_gtex_cortex)), nrow(s1))$p.value, 3) else NA,
               n_supported_either = nrow(s2), agree_supported_either = round(mean(sign(s2$b_metabrain_cortex) == sign(s2$b_gtex_cortex)), 4))
}))
fwrite(conc, file.path(out, "concordance.tsv"), sep = "\t")

# ---- 5. classification preview (GIP1, MetaBrain cortex) ------------------------------------
calls <- fread(a$calls, select = c("gene", "call_final"))
cl <- merge(main[exposure == "metabrain_cortex" & outcome == "gip1", .(gene, symbol, b, fdr, PP4, supported)],
            calls, by = "gene")
cl[, class := fifelse(call_final == "up", fifelse(b > 0, "damaging", "adaptive"),
              fifelse(call_final == "down", fifelse(b < 0, "damaging", "adaptive"), NA_character_))]
prev <- cl[call_final %in% c("up", "down"), .(instrumented = .N, fdr05 = sum(fdr < a$fdr),
                                               supported = sum(supported)), by = .(call_final, class)]
setorder(prev, call_final, class)
fwrite(cl[supported == TRUE & !is.na(class)], file.path(out, "classification_preview.tsv"), sep = "\t")

# ---- runtime ------------------------------------------------------------------------
rt <- unlist(lapply(Sys.glob("logs/mr/pilot/mr_pilot_mr_*.out"), function(f) {
    l <- grep("^elapsed", readLines(f), value = TRUE); if (length(l)) as.numeric(sub("elapsed ([0-9.]+) s.*", "\\1", l)) }))

sink(file.path(out, "summary.txt"), split = TRUE)
cat("MR pilot summary (", format(Sys.time()), "): main setting p < 5e-8, r2 < 0.01, coloc +-500 kb; supported = FDR < ",
    a$fdr, " and PP.H4 >= ", a$pp4, "\n\n", sep = "")
cat("== 1. Diagnostics ==\n"); print(diag)
cat("\nIVW / Wald vs SMR (top-SNP Wald) estimates:\n"); print(agree_smr)
cat("\nGrid: genes instrumented / FDR < 0.05 per setting; in_main = also FDR < 0.05 in the main setting, same_sign = of those with the same sign:\n")
print(grid, nrows = 100)
cat("\nColoc window: PP.H4 >= 0.8 at +-500 kb vs +-1 Mb:\n"); print(win)
cat("\n== 3. Positive controls (rule: primary + instrumented + PP.H4 >= ", a$pp4, " must have the expected sign) ==\n", sep = "")
print(cres[, .(exposure, tier, symbol, outcome, expected, k, b = signif(b, 3), p = signif(p_mr, 2), fdr = signif(fdr, 2),
               PP4 = round(PP4, 3), PP4_1mb = round(PP4_1mb, 3), b_SMR = signif(b_SMR, 3), p_HEIDI = signif(p_HEIDI, 2), verdict)], nrows = 100)
cat(sprintf("\nprimary FAILs: %d\n", cres[tier == "primary" & verdict == "FAIL", .N]))
cat("\n== 4. Check 2: MetaBrain vs GTEx cortex MR ==\n"); print(conc)
cat("\n== 5. Classification preview: GIP1 x MetaBrain cortex x final age-trend calls (fold 0) ==\n"); print(prev)
if (length(rt)) cat(sprintf("\n== Runtime (04c tasks) ==\n%d tasks; total %.1f CPU-h; max task %.1f min; median %.1f min\n",
                            length(rt), sum(rt) / 3600, max(rt) / 60, median(rt) / 60))
sink()
