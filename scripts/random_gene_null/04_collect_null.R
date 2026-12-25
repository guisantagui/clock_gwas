################################################################################
# Random-gene null, step 4: real clocks against the null of random gene sets.   #
#                                                                              #
# For every target (and, for weighted targets, every tau): the statistics of   #
# the real sets (replicate 0, fitted with the same code) next to the           #
# distribution over the random replicates:                                     #
#   accuracy    held-out controls aged >= 20, CV folds: MAE (from the fit      #
#               tables of step 2);                                             #
#   phenotypes  cognition given pathology (ROSMAP diagnosis and MMSE, MSBB     #
#               CDR; adjusted for Braak + CERAD) and Braak stage at the same   #
#               age in non-controls (ROSMAP, MSBB, Mayo); estimates on the     #
#               log-odds scale (MMSE: points) per SD of gap, for the damaging  #
#               clock, the adaptive clock, the causal clock (both classes in   #
#               one clock, when fitted) and the damaging - adaptive difference #
#               (joint model). full_clock: the full clock v6 in the same model #
#               (reference; it is the same in every replicate).                #
# Empirical p values: p_upper = share of random replicates with a statistic    #
# >= the real one (with the +1 correction); p_two = 2 x min(upper, lower),     #
# capped at 1. z = (real - null mean) / null SD.                               #
#                                                                              #
# Output (<out>/): null_summary.txt, null_phenotypes.tsv, null_accuracy.tsv,   #
# null_replicates.tsv.gz (every replicate's statistics; input of 05).          #
#   Rscript scripts/random_gene_null/04_collect_null.R   (data.table, argparser) #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Real clocks vs the random-gene null.")
p <- add_argument(p, "--out", help = "Random-null directory (01-03 outputs).", default = "results/random_gene_null")
p <- add_argument(p, "--targets", help = "Targets (target, root, pool[, weighted]).", default = "scripts/random_gene_null/targets.tsv")
a <- parse_args(p)
options(width = 250)
tg <- fread(a$targets)

# phenotype statistics of every replicate folder (<target>/b<b> or <target>/b<b>/tau<tau>)
rows <- list(); fullref <- list()
for (t in tg$target) {
        ds <- unique(dirname(c(Sys.glob(file.path(a$out, t, "b*", "phenotypes")), Sys.glob(file.path(a$out, t, "b*", "tau*", "phenotypes")))))
        for (d in ds) {
                r1 <- file.path(d, "phenotypes", "resilience_results.tsv"); r2 <- file.path(d, "phenotypes", "braak_results.tsv")
                if (!file.exists(r1) || !file.exists(r2)) next
                tau <- if (grepl("^tau", basename(d))) as.numeric(sub("^tau", "", basename(d))) else NA_real_
                b <- as.integer(sub("^b", "", basename(if (is.na(tau)) d else dirname(d))))
                x <- fread(r1)[adjustment == "pathology-adjusted" & stratum == "all"]
                x[, analysis := paste0(cohort, ": ", outcome, " given Braak + CERAD")]
                y <- fread(r2)[subset == "non-controls"]
                y[, analysis := paste0(cohort, ": Braak stage at the same age (non-controls)")]
                z <- rbind(x[, .(analysis, model, term, n, estimate)], y[, .(analysis, model, term, n, estimate)])
                if (b == 0) fullref[[length(fullref) + 1]] <- cbind(target = t, tau = tau, z[model == "single" & term == "full", .(analysis, full_clock = estimate)])
                z <- z[(model == "single" & term %in% c("damaging", "adaptive", "causal")) | (model == "joint" & term == "damaging - adaptive")]
                rows[[length(rows) + 1]] <- cbind(target = t, b = b, tau = tau, z)
        }
}
rows <- rbindlist(rows)
fullref <- unique(rbindlist(fullref))     # full clock v6 in the same models (a constant: same clock in every replicate)
if (!nrow(rows)) stop("No phenotype results under ", a$out)

# accuracy from the fit tables (pooled over the CV folds)
fits <- rbindlist(lapply(Sys.glob(file.path(a$out, "fits_fold*.tsv")), fread), fill = TRUE)
if (!"tau" %in% names(fits)) fits[, tau := NA_real_]
accs <- if ("sae_ctl" %in% names(fits)) fits[class %in% c("damaging", "adaptive", "causal"), .(mae = sum(sae_ctl) / sum(n_ctl), n_genes = mean(n_genes)),
                                             by = .(target, b, tau, class)] else NULL
rep_tab <- rows
if (!is.null(accs)) rep_tab <- merge(rows, dcast(accs, target + b + tau ~ class, value.var = "mae")[, .(target, b, tau, mae_damaging = damaging, mae_adaptive = adaptive)],
                                     by = c("target", "b", "tau"), all.x = TRUE)
fwrite(rep_tab, file.path(a$out, "null_replicates.tsv.gz"), sep = "\t")

emp <- function(real, null) {
        B <- length(null)
        pu <- (1 + sum(null >= real)) / (B + 1); pl <- (1 + sum(null <= real)) / (B + 1)
        list(n_random = B, real = real, null_mean = mean(null), null_sd = sd(null), null_lo = quantile(null, 0.025),
             null_hi = quantile(null, 0.975), z = (real - mean(null)) / sd(null), p_upper = pu, p_two = min(1, 2 * min(pu, pl)))
}
ph <- rows[, { r <- estimate[b == 0]; if (length(r) == 1 && sum(b > 0) > 1) emp(r, estimate[b > 0]) }, by = .(target, tau, analysis, model, term)]
if (nrow(fullref)) ph <- merge(ph, fullref, by = c("target", "tau", "analysis"), all.x = TRUE) else ph[, full_clock := NA_real_]
fwrite(ph, file.path(a$out, "null_phenotypes.tsv"), sep = "\t")
ac <- NULL
if (!is.null(accs)) {
        ac <- accs[, { r <- mae[b == 0]; if (length(r) == 1 && sum(b > 0) > 1) c(emp(r, mae[b > 0]), list(genes_real = n_genes[b == 0], genes_null = mean(n_genes[b > 0]))) },
                   by = .(target, tau, class)]
        fwrite(ac, file.path(a$out, "null_accuracy.tsv"), sep = "\t")
}

r3 <- function(x) round(x, 3)
sink(file.path(a$out, "null_summary.txt"), split = TRUE)
cat(sprintf("Real damaging / adaptive clocks vs clocks of random age-trending genes of matched size (%s)\n", format(Sys.time(), "%F %T")),
    "real: the real sets; null_*: random replicates; z = (real - null mean) / null SD;\n",
    "p_upper: share of random replicates >= real; p_two: two-sided. Phenotype estimates: log odds per SD of gap\n",
    "(worse cognition / higher Braak; MMSE: points per SD, negative = worse). tau: Ying weighting exponent (NA = unweighted).\n", sep = "")
chk <- rbindlist(lapply(Sys.glob(file.path(a$out, "check_real_fold*.tsv")), fread), fill = TRUE)
if (nrow(chk) && any(!is.na(chk$max_diff_vs_06b))) {
        cat("Check: real sets refitted here vs the 06b clocks, max |difference| in predicted age (y):\n")
        print(as.data.frame(chk[!is.na(max_diff_vs_06b), .(max_diff = signif(max(max_diff_vs_06b), 3)), by = .(target, class)]), row.names = FALSE)
}
for (t in tg$target) for (ta in sort(unique(ph[target == t, tau]), na.last = TRUE)) {
        sel <- function(x) x[target == t & ((is.na(tau) & is.na(ta)) | (!is.na(tau) & !is.na(ta) & tau == ta))]
        cat(sprintf("\n===== %s%s (%d random replicates) =====\n", t, if (is.na(ta)) "" else sprintf(", tau %s", ta), max(sel(ph)$n_random, 0)))
        if (!is.null(ac)) {
                cat("\n== Accuracy (MAE, years) ==\n")
                print(as.data.frame(sel(ac)[, .(class, genes_real = round(genes_real, 1), genes_null = round(genes_null, 1), real = r3(real), null_mean = r3(null_mean),
                                                null_sd = r3(null_sd), null_95 = sprintf("%.3f to %.3f", null_lo, null_hi), z = round(z, 2), p_two = signif(p_two, 2))]), row.names = FALSE)
        }
        cat("\n== Phenotypes ==\n")
        print(as.data.frame(sel(ph)[order(analysis, model != "single", term), .(analysis, term, real = r3(real), null_mean = r3(null_mean),
                                null_sd = r3(null_sd), null_95 = sprintf("%.3f to %.3f", null_lo, null_hi), z = round(z, 2),
                                p_upper = signif(p_upper, 2), p_two = signif(p_two, 2), full_clock = r3(full_clock))]), row.names = FALSE)
}
sink()
