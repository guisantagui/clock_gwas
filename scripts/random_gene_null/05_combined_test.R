################################################################################
# Random-gene null, step 5: one test across cohorts (and over tau).             #
#                                                                              #
# The per-cohort tests of 04 are underpowered one by one. Here the cohorts are #
# combined, for the real sets and for every random replicate in the same way:  #
#   combined estimate = sum_c w_c x estimate_c / sum_c w_c,                    #
#   w_c = 1 / (null SD of cohort c)^2   (fixed weights, from the replicates).  #
# A replicate uses the same gene sets in every cohort, so the distribution of  #
# the combined estimate over the replicates keeps the dependence between the   #
# cohorts (shared genes), which a formula for combining p values would not.    #
# Combinations (fixed here, before looking at the results):                    #
#   braak      Braak stage at the same age, non-controls: ROSMAP, MSBB, Mayo   #
#   cognition  cognition given Braak + CERAD: ROSMAP final clinical diagnosis, #
#              MSBB CDR (two ordinal outcomes; MMSE is left out, as it is a    #
#              second measure of the same ROSMAP individuals)                  #
# for the damaging clock, the adaptive clock and their difference, per target. #
# p_upper: share of replicates >= real (one-sided: damaging > adaptive for the #
# difference); p_two: two-sided. Also the mean of the per-cohort z scores.     #
#                                                                              #
# Weighted targets (several tau): Ying's rule, applied inside every replicate  #
# so that the null includes the selection of tau:                              #
#   admissible tau  held-out MAE of the damaging and of the adaptive clock at  #
#                   most (1 + --mae_tol) x their MAE at tau = 0;               #
#   statistic       the largest standardised combined difference               #
#                   z_tau = (combined - null mean_tau) / null SD_tau over the  #
#                   admissible tau (best association in the hypothesised       #
#                   direction);                                                #
#   p_upper_max     share of replicates whose own maximum is >= the real one.  #
#                                                                              #
# Input: <out>/null_replicates.tsv.gz (04). Output: <out>/null_combined.tsv,   #
# <out>/null_combined_tau.tsv (weighted targets), null_combined_summary.txt.   #
#   Rscript scripts/random_gene_null/05_combined_test.R     (data.table, argparser)
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Combined test across cohorts against the random-gene null.")
p <- add_argument(p, "--out", help = "Random-null directory (04 outputs).", default = "results/random_gene_null")
p <- add_argument(p, "--mae_tol", help = "Admissible tau: MAE at most (1 + this) x the MAE at tau = 0.", default = 0.05)
a <- parse_args(p)
options(width = 250)

x <- fread(file.path(a$out, "null_replicates.tsv.gz"))
if (!"tau" %in% names(x)) x[, tau := NA_real_]
x[, tau_l := fifelse(is.na(tau), "none", as.character(tau))]
combos <- list(
        braak = c("ROSMAP: Braak stage at the same age (non-controls)", "MSBB: Braak stage at the same age (non-controls)",
                  "Mayo: Braak stage at the same age (non-controls)"),
        cognition = c("ROSMAP: final clinical diagnosis (3 levels) given Braak + CERAD", "MSBB: CDR (7 levels) given Braak + CERAD"))
miss <- setdiff(unlist(combos), unique(x$analysis))
if (length(miss)) stop("Analyses not in null_replicates.tsv.gz: ", paste(miss, collapse = "; "))

# combined estimate and its standardised version, per replicate
cb <- rbindlist(lapply(names(combos), function(cn) {
        d <- x[analysis %in% combos[[cn]]]
        d <- d[, if (.N == length(combos[[cn]])) .SD, by = .(target, tau_l, b, model, term)]     # replicates with every cohort
        st <- d[b > 0, .(mu = mean(estimate), sdv = sd(estimate)), by = .(target, tau_l, model, term, analysis)]
        d <- merge(d, st, by = c("target", "tau_l", "model", "term", "analysis"))
        d[, `:=`(w = 1 / sdv^2, zc = (estimate - mu) / sdv)]
        o <- d[, .(est = sum(w * estimate) / sum(w), mean_z = mean(zc)), by = .(target, tau_l, model, term, b)]
        o[, combination := cn]
        o[, z_comb := (est - mean(est[b > 0])) / sd(est[b > 0]), by = .(target, tau_l, model, term)]
        o
}))
res <- cb[, {
        r <- est[b == 0]; nl <- est[b > 0]; B <- length(nl)
        pu <- (1 + sum(nl >= r)) / (B + 1); pl <- (1 + sum(nl <= r)) / (B + 1)
        rz <- mean_z[b == 0]; nz <- mean_z[b > 0]
        puz <- (1 + sum(nz >= rz)) / (B + 1); plz <- (1 + sum(nz <= rz)) / (B + 1)
        .(n_random = B, real = r, null_mean = mean(nl), null_sd = sd(nl), null_lo = quantile(nl, 0.025), null_hi = quantile(nl, 0.975),
          z = (r - mean(nl)) / sd(nl), p_upper = pu, p_two = min(1, 2 * min(pu, pl)), real_mean_z = rz, p_two_mean_z = min(1, 2 * min(puz, plz)))
}, by = .(combination, target, tau = tau_l, model, term)]
fwrite(res, file.path(a$out, "null_combined.tsv"), sep = "\t")

# Ying's rule over tau, inside every replicate (weighted targets)
mx <- NULL
wt <- unique(x[!is.na(tau), target])
if (length(wt)) {
        if (!all(c("mae_damaging", "mae_adaptive") %in% names(x))) stop("No accuracy in null_replicates.tsv.gz (rerun 02 and 04)")
        acc <- unique(x[target %in% wt, .(target, b, tau, tau_l, mae_damaging, mae_adaptive)])
        acc <- merge(acc, acc[tau == 0, .(target, b, d0 = mae_damaging, a0 = mae_adaptive)], by = c("target", "b"))
        acc[, admissible := mae_damaging <= (1 + a$mae_tol) * d0 & mae_adaptive <= (1 + a$mae_tol) * a0]
        d <- merge(cb[target %in% wt & model == "joint" & term == "damaging - adaptive"], acc[, .(target, b, tau_l, admissible)], by = c("target", "b", "tau_l"))
        tm <- d[admissible == TRUE, .(max_z = max(z_comb), tau_best = tau_l[which.max(z_comb)], n_admissible = .N), by = .(combination, target, b)]
        mx <- tm[, { r <- max_z[b == 0]; nl <- max_z[b > 0]
                     .(n_random = length(nl), real_max_z = r, tau_real = tau_best[b == 0], admissible_taus_real = n_admissible[b == 0],
                       null_mean = mean(nl), null_sd = sd(nl), null_95_upper = quantile(nl, 0.975), p_upper_max = (1 + sum(nl >= r)) / (length(nl) + 1)) },
                 by = .(combination, target)]
        fwrite(mx, file.path(a$out, "null_combined_tau.tsv"), sep = "\t")
}

sink(file.path(a$out, "null_combined_summary.txt"), split = TRUE)
cat(sprintf("Combined tests across cohorts against the random-gene null (%s)\n", format(Sys.time(), "%F %T")),
    "real / null_*: combined estimate (log odds per SD of gap; inverse null-variance weights) of the real sets and of the\n",
    "random replicates; z = (real - null mean) / null SD; p_upper: share of replicates >= real (one-sided); p_two: two-sided.\n",
    "mean_z: mean of the per-cohort z scores of the real sets, with its two-sided empirical p. tau: Ying exponent (none = unweighted).\n", sep = "")
if (!is.null(mx)) {
        cat(sprintf("\n===== Weighted targets: damaging - adaptive, best admissible tau (MAE within %g%% of tau 0), selection repeated in every replicate =====\n", 100 * a$mae_tol))
        print(as.data.frame(mx[order(target, combination), .(target, combination, tau_real, admissible_taus_real, real_max_z = round(real_max_z, 2),
                                null_mean = round(null_mean, 2), null_sd = round(null_sd, 2), null_95_upper = round(null_95_upper, 2),
                                p_upper_max = signif(p_upper_max, 2), n_random)]), row.names = FALSE)
}
for (cn in names(combos)) {
        cat(sprintf("\n===== %s: %s =====\n", cn, paste(sub(":.*", "", combos[[cn]]), collapse = " + ")))
        print(as.data.frame(res[combination == cn][order(target, tau, model != "single", term),
                .(target, tau, term, real = round(real, 3), null_mean = round(null_mean, 3), null_sd = round(null_sd, 3),
                  null_95 = sprintf("%.3f to %.3f", null_lo, null_hi), z = round(z, 2), p_upper = signif(p_upper, 2), p_two = signif(p_two, 2),
                  mean_z = round(real_mean_z, 2), p_two_mean_z = signif(p_two_mean_z, 2))]), row.names = FALSE)
}
sink()
