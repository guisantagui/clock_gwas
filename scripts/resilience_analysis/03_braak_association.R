################################################################################
# Resilience analysis, step 3: Braak stage vs the damaging and adaptive gaps.  #
#                                                                              #
# Question: among individuals of the same chronological age, do the damaging   #
# and adaptive gaps differ with Braak stage? Not a resilience test (no         #
# cognition): it asks whether the gaps track pathology burden.                 #
#                                                                              #
# Cohorts with Braak: ROSMAP, MSBB, Mayo (Mayo has half stages; its non-       #
# controls include PSP and pathological ageing besides AD).                    #
# Subsets: non-controls (diagn_4BrainClck != Control; primary, as the clock    #
# controls have Braak <= 3 by definition) and all individuals.                 #
# Model: Braak stage (ordered) ~ gap + age at death + 90+ indicator + sex,     #
# proportional-odds logistic regression (MASS::polr). Gaps: gap_blup of each   #
# test clock and of the full clock, z-scored within the analysis sample.       #
#   single  one clock per model (damaging, adaptive, causal, full);            #
#   joint   damaging and adaptive together, with the test of their difference. #
# OR > 1 = higher Braak stage per SD of gap. Nominal Wald p values.            #
#                                                                              #
# Output (<out>/): braak_results.tsv, braak_summary.txt.                       #
#   Rscript scripts/resilience_analysis/03_braak_association.R --root results/mr/full/clock_test_v6
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(MASS)
})

p <- arg_parser("Braak stage vs the damaging / adaptive clock gaps.")
p <- add_argument(p, "--root", help = "Test-clock root with <pool>_<class>/gaps/ (01_clock_gaps.sh).",
                  default = "results/mr/full/clock_test_v6")
p <- add_argument(p, "--clock_dir", help = "Full clock (individual_gaps.csv).", default = "results/clock_cv_v6")
p <- add_argument(p, "--ind_mdat", help = "Individual metadata (Braak).",
                  default = "results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv")
p <- add_argument(p, "--pools", help = "Comma-separated pools.", default = "strict,lenient,ying")
p <- add_argument(p, "--gap", help = "Individual-level gap column.", default = "gap_blup")
p <- add_argument(p, "--out", help = "Output directory.", default = "results/resilience/clock_test_v6")
a <- parse_args(p)
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
pools <- strsplit(a$pools, ",")[[1]]
# pools whose damaging and adaptive clocks have gaps (the causal clock is optional); the others are skipped
has_gaps <- sapply(pools, function(pl) all(file.exists(file.path(a$root, paste(pl, c("damaging", "adaptive"), sep = "_"),
                                                                 "gaps", "individual_gaps.csv"))))
has_causal <- function(pl) file.exists(file.path(a$root, paste0(pl, "_causal"), "gaps", "individual_gaps.csv"))
if (!all(has_gaps)) message("Pools without gaps for the damaging and adaptive clocks (skipped): ", paste(pools[!has_gaps], collapse = ", "))
pools <- pools[has_gaps]
if (!length(pools)) stop("No pool with gaps under ", a$root, " (run 01_clock_gaps.sh)")

d <- fread(file.path(a$clock_dir, "individual_gaps.csv"),
           select = c("individualID", "substudy", "sex", "age_label", "age_topcoded", a$gap))
setnames(d, a$gap, "full")
d <- d[substudy %in% c("ROSMAP", "MSBB", "Mayo") & !is.na(full)]
d[, age10 := (as.numeric(sub("\\+$", "", age_label)) - 85) / 10]
d[, age90 := as.integer(age_topcoded)]
for (pl in pools) for (cl in c("damaging", "adaptive", if (has_causal(pl)) "causal")) {
        nm <- paste(pl, cl, sep = "_")
        f <- file.path(a$root, nm, "gaps", "individual_gaps.csv")
        if (!file.exists(f)) stop("Missing ", f, " (run 01_clock_gaps.sh)")
        g <- fread(f, select = c("individualID", a$gap)); setnames(g, a$gap, nm)
        d <- merge(d, g, by = "individualID", all.x = TRUE)
}
d <- merge(d, fread(a$ind_mdat, select = c("individualID", "Braak", "diagn_4BrainClck")), by = "individualID", all.x = TRUE)
d <- d[!is.na(Braak)]

z <- function(x) (x - mean(x)) / sd(x)
fit_one <- function(dd, gaps, covs) {
        for (g in gaps) dd[[paste0("z_", g)]] <- z(dd[[g]])
        dd$braak_o <- factor(dd$Braak, ordered = TRUE)
        f <- as.formula(paste("braak_o ~", paste(c(paste0("z_", gaps), covs), collapse = " + ")))
        fit <- tryCatch(polr(f, data = dd, Hess = TRUE),
                        error = function(e) { message("  model failed (", conditionMessage(e), ")"); NULL })
        if (is.null(fit)) return(NULL)
        b <- coef(fit); V <- vcov(fit); tn <- paste0("z_", gaps)
        out <- data.table(term = names(gaps), estimate = b[tn], se = sqrt(diag(V)[tn]))
        if (length(gaps) == 2)
                out <- rbind(out, data.table(term = paste(names(gaps), collapse = " - "), estimate = b[tn[1]] - b[tn[2]],
                                             se = sqrt(V[tn[1], tn[1]] + V[tn[2], tn[2]] - 2 * V[tn[1], tn[2]])))
        out[, `:=`(n = nrow(dd), p = 2 * pnorm(-abs(estimate / se)), OR = exp(estimate),
                   OR_lo = exp(estimate - 1.96 * se), OR_hi = exp(estimate + 1.96 * se))]
        out
}

res <- list()
for (co in c("ROSMAP", "MSBB", "Mayo")) for (sub in c("non-controls", "all")) for (pl in pools) {
        gcols <- c(damaging = paste0(pl, "_damaging"), adaptive = paste0(pl, "_adaptive"),
                   if (has_causal(pl)) c(causal = paste0(pl, "_causal")), full = "full")
        dd <- d[substudy == co & (sub == "all" | diagn_4BrainClck != "Control")]
        need <- c("age10", "age90", "sex", gcols)
        dd <- dd[complete.cases(dd[, ..need])]
        covs <- c("age10", "sex", if (uniqueN(dd$age90) > 1) "age90")
        rows <- rbind(cbind(model = "single", fit_one(dd, gcols["damaging"], covs)),
                      cbind(model = "single", fit_one(dd, gcols["adaptive"], covs)),
                      if ("causal" %in% names(gcols)) cbind(model = "single", fit_one(dd, gcols["causal"], covs)),
                      cbind(model = "single", fit_one(dd, gcols["full"], covs)),
                      cbind(model = "joint", fit_one(dd, gcols[c("damaging", "adaptive")], covs)))
        res[[length(res) + 1]] <- cbind(cohort = co, subset = sub, pool = pl, rows)
}
res <- rbindlist(res)
fwrite(res, file.path(a$out, "braak_results.tsv"), sep = "\t")

sink(file.path(a$out, "braak_summary.txt"), split = TRUE)
cat(sprintf("Braak stage vs clock gaps (%s)\nroot: %s | full clock: %s | gap: %s (z-scored within the analysis sample)\n",
            format(Sys.time(), "%F %T"), a$root, a$clock_dir, a$gap),
    "Ordinal model: Braak ~ gap + age at death + 90+ indicator + sex. OR per SD of gap for a higher Braak stage.\n",
    "single = one clock per model; joint = damaging and adaptive together, with their difference. Nominal Wald p values.\n", sep = "")
cat("\n== Individuals by Braak stage ==\n")
print(as.data.frame(dcast(d[, .N, by = .(substudy, group = fifelse(diagn_4BrainClck == "Control", "controls", "non-controls"), Braak)],
                          substudy + group ~ Braak, value.var = "N", fill = 0)), row.names = FALSE)
for (co in c("ROSMAP", "MSBB", "Mayo")) for (sub in c("non-controls", "all")) {
        x <- res[cohort == co & subset == sub]
        cat(sprintf("\n== %s, %s ==\n", co, sub))
        print(as.data.frame(x[, .(pool, model, term, n, effect = sprintf("OR %.2f (%.2f-%.2f)", OR, OR_lo, OR_hi), p = signif(p, 2))]), row.names = FALSE)
}
sink()
