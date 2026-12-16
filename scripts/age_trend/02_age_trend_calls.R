################################################################################
# Age-trend arm, step 2: per-gene age-trend calls from the 01_age_trend.R     #
# outputs of every fold (granular model, columns g_*).                         #
#                                                                              #
# Per fold (each fold separately, BH over that fold's genes):                 #
#   no_trend       : spline LRT BH-FDR >= --fdr                                #
#   non_monotonic  : significant, and either the linear slope is not           #
#                    significant (p >= --slope_p) or Mann-Kendall gives        #
#                    significant (p < --mk_p) opposite signs below / above     #
#                    the break used in 01 (--mk_break)                         #
#   up / down      : significant, monotonic; sign of the linear slope          #
# Fold 0 (all controls) = the reported classification. CV folds (rep 1-3 x    #
# fold 1-5) are used one by one for the CV damaging / adaptive clocks; their  #
# agreement gives the stability of each gene's call.                           #
#                                                                              #
# Outputs (--dir): calls_by_fold.tsv.gz (gene x fold, long), calls_full.tsv.gz #
# (fold 0 with all statistics), calls_stability.tsv.gz (per gene: counts of   #
# each call over the CV folds, agreement with fold 0), calls_summary.txt.     #
#                                                                              #
# Usage (env r-4.3.1): Rscript scripts/age_trend/02_age_trend_calls.R \        #
#                          --dir results/age_trend/granular                    #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Per-gene age-trend calls from the per-fold age-trend fits.")
p <- add_argument(p, "--dir", help = "Output directory of 01_age_trend.R.", default = "results/age_trend/granular")
p <- add_argument(p, "--fdr", help = "BH-FDR threshold on the spline LRT.", default = 0.05)
p <- add_argument(p, "--slope_p", help = "Linear slope p threshold for a clear direction.", default = 0.05)
p <- add_argument(p, "--mk_p", help = "Mann-Kendall p threshold per age segment.", default = 0.05)
a <- parse_args(p)

f <- list.files(a$dir, "^age_trend_rep[0-9]+_fold[0-9]+\\.tsv\\.gz$", full.names = TRUE)
if (!length(f)) stop("No age_trend_rep*_fold*.tsv.gz in ", a$dir)
d <- rbindlist(lapply(f, function(x) {
        dt <- fread(x)
        m <- regmatches(basename(x), regexec("rep([0-9]+)_fold([0-9]+)", basename(x)))[[1]]
        dt[, `:=`(rep = as.integer(m[2]), fold = as.integer(m[3]))]
}), fill = TRUE)
if ("fatal" %in% names(d)) {
        nf <- d[!is.na(fatal), .N]
        if (nf) message(nf, " gene x fold fits with a fatal error (call = NA)")
}
d[, fit_ok := !is.na(g_error) & !g_error]

d[, fdr := NA_real_]
d[fit_ok == TRUE, fdr := p.adjust(g_p_age, "BH"), by = .(rep, fold)]
d[, sig := fit_ok & fdr < a$fdr]
d[, mk_opposite := mk_p_lo < a$mk_p & mk_p_hi < a$mk_p & sign(mk_tau_lo) != sign(mk_tau_hi)]
d[, slope_unclear := g_p_slope >= a$slope_p]
d[, call := fifelse(!fit_ok, NA_character_,
                    fifelse(!sig, "no_trend",
                            fifelse(slope_unclear | mk_opposite %in% TRUE, "non_monotonic",
                                    fifelse(g_slope > 0, "up", "down"))))]
d[, nonmono_reason := fifelse(call == "non_monotonic",
                              fifelse(slope_unclear & mk_opposite %in% TRUE, "both",
                                      fifelse(slope_unclear, "slope_ns", "mk_opposite")), NA_character_)]

keep <- c("gene", "rep", "fold", "call", "nonmono_reason", "g_slope", "g_slope_se", "g_p_slope",
          "g_p_age", "fdr", "g_p_nonlin", "mk_tau", "mk_tau_lo", "mk_p_lo", "mk_tau_hi", "mk_p_hi",
          "g_nonmono_score", "g_age_extremum", "mean_expr")
fwrite(d[, ..keep], file.path(a$dir, "calls_by_fold.tsv.gz"), sep = "\t")

full <- d[fold == 0]
cv <- d[fold != 0]
if (nrow(full)) fwrite(full, file.path(a$dir, "calls_full.tsv.gz"), sep = "\t")

# Stability over the CV folds (genes can be absent from a fold: per-fold gene filter)
lv <- c("up", "down", "non_monotonic", "no_trend")
st <- dcast(cv[!is.na(call)], gene ~ factor(call, levels = lv), fun.aggregate = length, drop = FALSE,
            value.var = "call")
st <- merge(cv[, .(n_folds = .N, n_fit = sum(!is.na(call))), by = gene], st, by = "gene", all.x = TRUE)
for (l in lv) if (!l %in% names(st)) st[, (l) := 0L]
cnt <- as.matrix(st[, lv, with = FALSE])
st[, modal_call := lv[max.col(cnt, ties.method = "first")]]
st[, modal_share := apply(cnt, 1, max) / pmax(n_fit, 1)]
if (nrow(full)) {
        st <- merge(st, full[, .(gene, call_full = call)], by = "gene", all = TRUE)
        st[, agree_full := fcase(call_full == "up", up, call_full == "down", down,
                                 call_full == "non_monotonic", non_monotonic,
                                 call_full == "no_trend", no_trend) / pmax(n_fit, 1)]
}
fwrite(st, file.path(a$dir, "calls_stability.tsv.gz"), sep = "\t")

# Summary
sink(file.path(a$dir, "calls_summary.txt"), split = TRUE)
cat("Age-trend calls,", format(Sys.time()), "\n")
cat(sprintf("thresholds: spline LRT BH-FDR < %s; direction needs linear slope p < %s; MK segments p < %s\n",
            a$fdr, a$slope_p, a$mk_p))
cat("files:", length(f), "| gene x fold rows:", nrow(d), "| failed fits:", sum(!d$fit_ok), "\n\n")
cat("== Calls per fold ==\n")
tab <- dcast(d[!is.na(call)], rep + fold ~ factor(call, levels = lv), fun.aggregate = length, value.var = "call")
print(tab)
cat("\nnon-monotonic reasons (all folds):\n"); print(table(d$nonmono_reason, useNA = "no"))
if (nrow(full)) {
        cat("\n== Fold 0 (all controls; reported) ==\n"); print(table(full$call, useNA = "ifany"))
        s2 <- st[!is.na(call_full) & n_fit > 0]
        cat("\n== Stability: share of CV folds agreeing with the fold 0 call (median, p10) ==\n")
        print(s2[, .(genes = .N, median_agree = median(agree_full), p10_agree = quantile(agree_full, 0.1),
                     all_folds_agree = mean(agree_full == 1)), by = call_full][order(call_full)])
        cat("\nfold 0 up/down genes called the opposite direction in any CV fold:",
            s2[call_full == "up" & down > 0, .N] + s2[call_full == "down" & up > 0, .N], "\n")
}
sink()
message("Wrote calls_by_fold / calls_full / calls_stability / calls_summary to ", a$dir)
