################################################################################
# Age-trend pilot: granular vs nested random effects (01_age_trend.R run with  #
# --models granular,nested). Decision criteria (STATUS.md, 2026-12-16):       #
#   1. how often the macro_region variance components are clearly > 0;       #
#   2. BIC (nested vs granular, spline model);                                 #
#   3. agreement on the global age effect: slope sign, t correlation, and     #
#      significance calls (BH 5% on the spline LRT p);                         #
#   plus convergence / singular fits / time, and the non-monotonic flag       #
#   (Mann-Kendall per age segment vs spline shape).                            #
# Usage: Rscript scripts/age_trend/pilot_compare.R results/age_trend/pilot    #
################################################################################
suppressPackageStartupMessages(library(data.table))
dir <- commandArgs(trailingOnly = TRUE)[1]
f <- list.files(dir, "^age_trend_.*\\.tsv\\.gz$", full.names = TRUE)
d <- rbindlist(lapply(f, fread))
out <- file.path(dir, "pilot_comparison.txt")
sink(out, split = TRUE)
cat("Age-trend pilot:", paste(basename(f), collapse = ", "), "\n")
cat("genes:", nrow(d), "| fatal errors:", if ("fatal" %in% names(d)) sum(!is.na(d$fatal)) else 0, "\n\n")
d <- d[!g_error & !n_error]

pct <- function(x) sprintf("%.1f%%", 100 * mean(x, na.rm = TRUE))
cat("== Fit diagnostics ==\n")
cat(sprintf("%-10s singular(spline) %s  singular(linear) %s  convergence warnings %s  sec/gene %.2f\n",
            c("granular", "nested"),
            c(pct(d$g_singular_spline), pct(d$n_singular_spline)),
            c(pct(d$g_singular_linear), pct(d$n_singular_linear)),
            c(pct(d$g_warn), pct(d$n_warn)),
            c(mean(d$g_secs), mean(d$n_secs))), sep = "")

cat("\n== 1. Variance components (spline model; share of total variance) ==\n")
tot_g <- with(d, g_v_ind + g_v_reg_int + g_v_resid)
tot_n <- with(d, n_v_ind + n_v_macro_int + n_v_reg_int + n_v_resid)
q <- function(x) paste(sprintf("%.3f", quantile(x, c(.1, .5, .9), na.rm = TRUE)), collapse = " / ")
cat("granular: region intercept share (p10/median/p90):", q(d$g_v_reg_int / tot_g), "\n")
cat("          region age-slope var > 1e-6:", pct(d$g_v_reg_slope > 1e-6),
    "| SD of region slopes / |fixed slope| (median):",
    sprintf("%.2f", median(sqrt(d$g_v_reg_slope_lin) / pmax(abs(d$g_slope), 1e-3), na.rm = TRUE)), "\n")
cat("nested:   macro intercept share:", q(d$n_v_macro_int / tot_n), "\n")
cat("          region-within-macro intercept share:", q(d$n_v_reg_int / tot_n), "\n")
cat("          macro intercept var > 1% of total:", pct(d$n_v_macro_int / tot_n > 0.01),
    "| region-within-macro > 1%:", pct(d$n_v_reg_int / tot_n > 0.01), "\n")
cat("          macro age-slope var > 1e-6:", pct(d$n_v_macro_slope > 1e-6), "\n")

cat("\n== 2. BIC (spline models; negative = nested better) ==\n")
db <- d$n_bic_spline - d$g_bic_spline
cat("nested - granular BIC: median", sprintf("%.1f", median(db)), "| nested better by > 2:", pct(db < -2),
    "| granular better by > 2:", pct(db > 2), "\n")

cat("\n== 3. Agreement on the global age effect ==\n")
d[, g_fdr := p.adjust(g_p_age, "BH")]; d[, n_fdr := p.adjust(n_p_age, "BH")]
cat("cor(slope t): ", sprintf("%.4f", cor(d$g_slope_t, d$n_slope_t)),
    " | cor(slope): ", sprintf("%.4f", cor(d$g_slope, d$n_slope)),
    " | cor(-log10 p_age): ", sprintf("%.4f", cor(-log10(d$g_p_age), -log10(d$n_p_age))), "\n", sep = "")
cat("slope sign concordance, all genes:", pct(sign(d$g_slope) == sign(d$n_slope)), "\n")
sig_any <- d$g_fdr < 0.05 | d$n_fdr < 0.05
cat("slope sign concordance, genes significant in either:", pct(sign(d$g_slope[sig_any]) == sign(d$n_slope[sig_any])), "\n")
print(table(granular_BH05 = d$g_fdr < 0.05, nested_BH05 = d$n_fdr < 0.05))
cat("significant (BH 5%, spline LRT): granular", sum(d$g_fdr < 0.05), "| nested", sum(d$n_fdr < 0.05), "\n")

cat("\n== Direction and non-monotonicity (granular) ==\n")
sig <- d$g_fdr < 0.05
cat("significant genes:", sum(sig), "| linear slope p < 0.05 among them:", pct(d$g_p_slope[sig] < 0.05), "\n")
cat("Mann-Kendall (all ages) sign = slope sign, among significant genes with MK p < 0.05:",
    pct(with(d[sig & mk_p < 0.05], sign(mk_tau) == sign(g_slope))), "\n")
cat("nonlinear (spline vs linear LRT, BH 5%) among significant:", pct(p.adjust(d$g_p_nonlin, "BH")[sig] < 0.05), "\n")
nm_mk <- with(d, mk_p_lo < 0.05 & mk_p_hi < 0.05 & sign(mk_tau_lo) != sign(mk_tau_hi))
nm_sp <- d$g_nonmono_score > 0.25
cat("non-monotonic by MK (opposite significant signs below / above the break):", sum(nm_mk & sig), "of", sum(sig), "significant\n")
cat("non-monotonic by spline shape (nonmono_score > 0.25):", sum(nm_sp & sig), "of", sum(sig), "significant\n")
cat("both:", sum(nm_mk & nm_sp & sig), "\n")
cat("age of the extremum among MK-flagged genes (median):",
    if (any(nm_mk & sig)) sprintf("%.0f", median(d$g_age_extremum[nm_mk & sig])) else "NA", "\n")
sink()
message("Wrote ", out)
