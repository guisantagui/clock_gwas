################################################################################
# Resilience analysis, step 2: cognition given pathology vs the damaging and   #
# adaptive clock gaps.                                                         #
#                                                                              #
# Question: among individuals with the same neuropathology, is a higher        #
# damaging gap associated with worse cognition and a higher adaptive gap with  #
# better cognition? This conditions on disease burden instead of comparing     #
# cases with controls, where expression is mostly a consequence of disease.    #
#                                                                              #
# Cohorts (the only ones with cognition):                                      #
#   ROSMAP  final clinical diagnosis (cogdx: no impairment < MCI < AD          #
#           dementia; "other dementia" left out), ordinal; last-visit MMSE,    #
#           linear (secondary). Covariates: age at death, 90+ indicator, sex,  #
#           education.                                                         #
#   MSBB    CDR (0 ... 5), ordinal. Covariates: age at death, 90+ indicator,   #
#           sex (no education in the corrected metadata).                      #
# Pathology adjustment: Braak stage (factor) + CERAD (factor). Each model is   #
# fitted with and without it; "pathology-adjusted" is the resilience test,     #
# "unadjusted" the total association. ROSMAP is also fitted within Braak 3-4.  #
#                                                                              #
# Gaps: individual-level gap (--gap, default gap_blup) of each test clock      #
# (<root>/<pool>_<class>/gaps/individual_gaps.csv, from 01_clock_gaps.sh) and  #
# of the full clock (--clock_dir), z-scored within the analysis sample.        #
# Models per cohort x outcome x pool:                                          #
#   single  outcome ~ gap + covariates (+ pathology), one clock at a time      #
#           (damaging, adaptive, causal = both sets, full clock);              #
#   joint   outcome ~ damaging gap + adaptive gap + covariates (+ pathology),  #
#           with the Wald test of damaging - adaptive.                         #
# Ordinal models: proportional-odds logistic (MASS::polr); OR > 1 = worse      #
# cognition per SD of gap. Linear (MMSE): points per SD, negative = worse.     #
# P values are nominal Wald tests; no label-shuffle or random-gene null here.  #
#                                                                              #
# Output (<out>/): resilience_results.tsv (every model), summary.txt,          #
# gap_correlations.tsv, analysis_data.tsv (individual level: controlled        #
# access, stays in results/).                                                  #
#   Rscript scripts/resilience_analysis/02_resilience.R --root results/mr/full/clock_test_v6
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(MASS)
})

p <- arg_parser("Resilience test of the damaging / adaptive clocks.")
p <- add_argument(p, "--root", help = "Test-clock root (06b) with <pool>_<class>/gaps/ from 01_clock_gaps.sh.",
                  default = "results/mr/full/clock_test_v6")
p <- add_argument(p, "--clock_dir", help = "Full clock (individual_gaps.csv).", default = "results/clock_cv_v6")
p <- add_argument(p, "--ind_mdat", help = "Individual metadata (Braak, CERAD, CDR).",
                  default = "results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv")
p <- add_argument(p, "--rosmap_clinical", help = "ROSMAP clinical file (cogdx, MMSE, education).",
                  default = "data/metadata/AMP_AD/ROSMAP/ROSMAP_clinical.csv")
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

# Data
################################################################################
read_gap <- function(f, name) {
        if (!file.exists(f)) stop("Missing ", f, " (run 01_clock_gaps.sh)")
        g <- fread(f, select = c("individualID", a$gap))
        setnames(g, a$gap, name)
        g
}
full <- fread(file.path(a$clock_dir, "individual_gaps.csv"),
              select = c("individualID", "substudy", "sex", "age_label", "age_topcoded", "n_samples", a$gap))
setnames(full, a$gap, "full")
full <- full[substudy %in% c("ROSMAP", "MSBB") & !is.na(full)]
# age at death: number, or the floor of a top-coded label ("90+" -> 90) with an indicator
full[, age := as.numeric(sub("\\+$", "", age_label))]
full[, age90 := as.integer(age_topcoded)]

d <- copy(full)
for (pl in pools) for (cl in c("damaging", "adaptive", if (has_causal(pl)) "causal")) {
        nm <- paste(pl, cl, sep = "_")
        d <- merge(d, read_gap(file.path(a$root, nm, "gaps", "individual_gaps.csv"), nm), by = "individualID", all.x = TRUE)
}

ind <- fread(a$ind_mdat, select = c("individualID", "Braak", "CERAD", "CDR", "diagnosis", "diagn_4BrainClck"))
d <- merge(d, ind, by = "individualID", all.x = TRUE)
ros <- fread(a$rosmap_clinical, select = c("individualID", "cogdx", "cts_mmse30_lv", "educ"))
ros <- ros[!duplicated(individualID)]
d <- merge(d, ros, by = "individualID", all.x = TRUE)

d[, braak_f := factor(Braak)]
d[, cerad_f := factor(CERAD, levels = c("No AD", "Possible AD", "Probable AD", "Definite AD"))]
# ROSMAP cogdx: 1 no impairment; 2, 3 MCI; 4, 5 AD dementia; 6 other dementia (left out)
d[, cog3 := factor(fifelse(cogdx == 1, "no impairment", fifelse(cogdx %in% 2:3, "MCI",
                   fifelse(cogdx %in% 4:5, "AD dementia", NA_character_))),
                   levels = c("no impairment", "MCI", "AD dementia"), ordered = TRUE)]
d[, cdr_o := factor(CDR, ordered = TRUE)]
d[, age10 := (age - 85) / 10]
fwrite(d, file.path(a$out, "analysis_data.tsv"), sep = "\t")

# Models
################################################################################
z <- function(x) (x - mean(x)) / sd(x)

fit_one <- function(dd, outcome, type, gaps, covs) {
        # gaps: named character vector (term label -> column); returns one row per gap term (+ contrast for 2 gaps)
        for (g in gaps) dd[[paste0("z_", g)]] <- z(dd[[g]])
        f <- as.formula(paste(outcome, "~", paste(c(paste0("z_", gaps), covs), collapse = " + ")))
        fit <- tryCatch(if (type == "ordinal") polr(f, data = dd, Hess = TRUE) else lm(f, data = dd),
                        error = function(e) { message("  model failed (", conditionMessage(e), "): ", deparse(f)[1]); NULL })
        if (is.null(fit)) return(NULL)
        b <- coef(fit); V <- vcov(fit)
        tn <- paste0("z_", gaps)
        est <- b[tn]; se <- sqrt(diag(V)[tn])
        out <- data.table(term = names(gaps), estimate = est, se = se)
        if (length(gaps) == 2) {
                dif <- est[1] - est[2]
                sed <- sqrt(V[tn[1], tn[1]] + V[tn[2], tn[2]] - 2 * V[tn[1], tn[2]])
                out <- rbind(out, data.table(term = paste(names(gaps), collapse = " - "), estimate = dif, se = sed))
        }
        out[, `:=`(n = nrow(dd), p = 2 * pnorm(-abs(estimate / se)))]
        if (type == "ordinal") out[, `:=`(OR = exp(estimate), OR_lo = exp(estimate - 1.96 * se), OR_hi = exp(estimate + 1.96 * se))]
        else out[, `:=`(OR = NA_real_, OR_lo = NA_real_, OR_hi = NA_real_)]
        out
}

analyses <- list(
        list(cohort = "ROSMAP", outcome = "cog3", label = "final clinical diagnosis (3 levels)", type = "ordinal",
             covs = c("age10", "age90", "sex", "educ"), stratum = "all"),
        list(cohort = "ROSMAP", outcome = "cog3", label = "final clinical diagnosis (3 levels)", type = "ordinal",
             covs = c("age10", "age90", "sex", "educ"), stratum = "Braak 3-4"),
        list(cohort = "ROSMAP", outcome = "cts_mmse30_lv", label = "last-visit MMSE", type = "linear",
             covs = c("age10", "age90", "sex", "educ"), stratum = "all"),
        list(cohort = "MSBB", outcome = "cdr_o", label = "CDR (7 levels)", type = "ordinal",
             covs = c("age10", "age90", "sex"), stratum = "all"))

res <- list(); cors <- list(); ns <- list()
for (an in analyses) {
        dc <- d[substudy == an$cohort]
        if (an$stratum == "Braak 3-4") dc <- dc[Braak %in% c(3, 4)]
        for (pl in pools) {
                gcols <- c(damaging = paste0(pl, "_damaging"), adaptive = paste0(pl, "_adaptive"),
                           if (has_causal(pl)) c(causal = paste0(pl, "_causal")), full = "full")
                need <- c(an$outcome, an$covs, "braak_f", "cerad_f", gcols)
                dd <- dc[complete.cases(dc[, ..need])]
                dd[, braak_f := droplevels(braak_f)]
                ns[[length(ns) + 1]] <- data.table(cohort = an$cohort, outcome = an$label, stratum = an$stratum, pool = pl, n = nrow(dd))
                cors[[length(cors) + 1]] <- data.table(cohort = an$cohort, stratum = an$stratum, pool = pl, n = nrow(dd),
                        r_damaging_adaptive = cor(dd[[gcols["damaging"]]], dd[[gcols["adaptive"]]]),
                        r_damaging_full = cor(dd[[gcols["damaging"]]], dd$full),
                        r_adaptive_full = cor(dd[[gcols["adaptive"]]], dd$full))
                for (adj in c("pathology-adjusted", "unadjusted")) {
                        path <- if (adj == "unadjusted") character(0) else c("braak_f", "cerad_f")
                        covs <- c(an$covs, path)
                        rows <- rbind(
                                cbind(model = "single", fit_one(dd, an$outcome, an$type, gcols["damaging"], covs)),
                                cbind(model = "single", fit_one(dd, an$outcome, an$type, gcols["adaptive"], covs)),
                                if ("causal" %in% names(gcols)) cbind(model = "single", fit_one(dd, an$outcome, an$type, gcols["causal"], covs)),
                                cbind(model = "single", fit_one(dd, an$outcome, an$type, gcols["full"], covs)),
                                cbind(model = "joint", fit_one(dd, an$outcome, an$type, gcols[c("damaging", "adaptive")], covs)))
                        res[[length(res) + 1]] <- cbind(cohort = an$cohort, outcome = an$label, type = an$type,
                                                        stratum = an$stratum, adjustment = adj, pool = pl, rows)
                }
        }
}
res <- rbindlist(res)
fwrite(res, file.path(a$out, "resilience_results.tsv"), sep = "\t")
cors <- rbindlist(cors)
fwrite(cors, file.path(a$out, "gap_correlations.tsv"), sep = "\t")

# Summary
################################################################################
fmt <- function(x) {
        x <- copy(x)
        x[, effect := fifelse(type == "ordinal", sprintf("OR %.2f (%.2f-%.2f)", OR, OR_lo, OR_hi),
                              sprintf("%.2f (SE %.2f)", estimate, se))]
        x[, p := signif(p, 2)]
        x[, .(pool, model, term, n, effect, p)]
}
sink(file.path(a$out, "summary.txt"), split = TRUE)
cat(sprintf("Resilience analysis (%s)\nroot: %s | full clock: %s | gap: %s (z-scored within the analysis sample)\n",
            format(Sys.time(), "%F %T"), a$root, a$clock_dir, a$gap))
cat("Ordinal models: OR per SD of gap for a worse cognitive category (OR > 1 = worse cognition).\n",
    "Linear model (MMSE): points per SD of gap (negative = worse cognition).\n",
    "pathology-adjusted = Braak (factor) + CERAD (factor) in the model: the resilience test.\n",
    "single = one clock per model; joint = damaging and adaptive gaps together, with their difference.\n",
    "Nominal Wald p values.\n", sep = "")
cat("\n== Individuals per analysis ==\n")
print(dcast(rbindlist(ns), cohort + outcome + stratum ~ pool, value.var = "n"), row.names = FALSE)
cat("\n== Correlation between the gaps ==\n")
print(cors[, .(cohort, stratum, pool, n, r_damaging_adaptive = round(r_damaging_adaptive, 2),
               r_damaging_full = round(r_damaging_full, 2), r_adaptive_full = round(r_adaptive_full, 2))], row.names = FALSE)
for (an in analyses) for (adj in c("pathology-adjusted", "unadjusted")) {
        x <- res[cohort == an$cohort & outcome == an$label & stratum == an$stratum & adjustment == adj]
        cat(sprintf("\n== %s, %s, %s, %s ==\n", an$cohort, an$label, an$stratum, adj))
        print(as.data.frame(fmt(x)), row.names = FALSE)
}
sink()
