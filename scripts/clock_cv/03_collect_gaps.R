################################################################################
# Brain clock cross-fitting, step 3: collect out-of-fold predictions and       #
# compute age gaps.                                                            #
#                                                                              #
# * Out-of-fold (OOF) predictions of cv samples are averaged over repeats;     #
#   external samples are averaged over all fold models.                        #
# * Raw gap = predicted - chronological age. Top-coded ages ("90+", "89+") get #
#   the sex-specific imputed age given in --topcode_age_female/male; if not    #
#   given, their gaps are left NA (age_topcoded flags them either way).        #
# * Residualised gap: lm(--resid_formula) fit on the OOF predictions of        #
#   controls with known, non-top-coded ages >= --min_train_age, applied to     #
#   everyone. A version without cohort/region terms is also given, so that     #
#   samples from cohorts/regions without OOF controls (e.g. TBI cases) still   #
#   get a gap.                                                                 #
# * Age term: natural spline with df chosen by BIC (--spline_df auto: df 1..  #
#   --spline_df_max, AIC / BIC averaged over repeats, table written to         #
#   residualisation_spline_df.csv; df 1 = linear; --df_criterion AIC to use   #
#   AIC instead), AND a linear version. BIC because samples of the same       #
#   individual (regions) are not independent, which makes AIC overfit; on v4 #
#   BIC picks df 4 and AIC df 5 (ties: gaps r 0.998).                          #
#   Spline gaps keep the old names (gap_resid, gap_mean, gap_blup); linear     #
#   ones end in _lin.                                                          #
# * Individual level: mean residualised gap and random-effect BLUP (lme4:     #
#   gap ~ region + (1 | individual)), each for spline and linear: four        #
#   individual gaps (gap_mean, gap_blup, gap_mean_lin, gap_blup_lin) and      #
#   their correlations (gap_metric_correlations.csv). Regional deviation =    #
#   sample gap - individual's mean gap (spline).                              #
# * Adults only (2026-12-20): samples below --min_train_age are dropped before  #
#   the gaps are computed (no gap, not in the BLUP model, not in the          #
#   individual table); --keep_below_min_age keeps them (old behaviour).       #
# * 90+ level (2026-12-21): top-coded controls enter the residualisation fit  #
#   with their age set to the top-coding floor (89 / 90) and a 0/1 term        #
#   (topcoded_lvl), so the expected predicted age of a top-coded person is     #
#   estimated from top-coded controls instead of extrapolating the age curve   #
#   to the imputed age (the clock saturates at old ages: that gave top-coded   #
#   controls a mean gap of about -3.7 y on v5). The imputed age is then only   #
#   used for gap_raw. --no_topcode_level restores the old behaviour.           #
# * --exclude_batches: substudy_batch levels dropped before the gaps are       #
#   computed (e.g. ROSMAP_4 on v5: offset resting on 12 control individuals). #
#   The fold models are not refitted: their training controls stay as were.   #
# * --write_dir: write outputs elsewhere than --outdir (e.g. to recompute     #
#   gaps for an existing run without overwriting it).                         #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(splines)
})
source(file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "cv_utils.R"))

p <- arg_parser("Collect OOF predictions and compute age gaps.")
p <- add_argument(p, "--outdir", help = "Output root used by 02_run_fold.R.", default = "results/clock_cv")
p <- add_argument(p, "--folds", help = "folds.csv.", default = "results/clock_cv/folds.csv")
p <- add_argument(p, "--samp_mdat", help = "Sample metadata.",
                  default = "results/counts_parsed/sample_metadata_merged.csv")
p <- add_argument(p, "--ind_mdat", help = "Individual metadata.",
                  default = "results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv")
p <- add_argument(p, "--region_map", help = "tissue -> region table.",
                  default = file.path(script_dir(), "region_map.csv"))
p <- add_argument(p, "--exclude_regions", help = "Regions left out.", default = "cerebellum")
p <- add_argument(p, "--min_train_age", help = "Minimum age of controls in the residualisation fit.", default = 20)
p <- add_argument(p, "--resid_formula", help = "Residualisation model (fit on OOF controls).",
                  default = "predicted_age ~ ns(age_used, df = DF) + substudy_batch + region")
p <- add_argument(p, "--spline_df", help = "df of ns(age_used) (DF in --resid_formula): an integer, or auto (AIC).",
                  default = "auto")
p <- add_argument(p, "--df_criterion", help = "AIC or BIC, for --spline_df auto.", default = "BIC")
p <- add_argument(p, "--spline_df_max", help = "Largest df tried with --spline_df auto.", default = 8L, type = "integer")
p <- add_argument(p, "--write_dir", help = "Output directory (default: --outdir).", default = NA)
p <- add_argument(p, "--topcode_age_female", help = "Imputed age for top-coded females (e.g. life-table E[age | >= 90]).",
                  type = "numeric", default = NA)
p <- add_argument(p, "--topcode_age_male", help = "Imputed age for top-coded males.",
                  type = "numeric", default = NA)
p <- add_argument(p, "--life_table", help = "us_life_tables_e89_e90.csv from scripts/life_tables/get_us_life_tables.sh; top-coded ages get floor + e(floor) by sex.",
                  default = NA)
p <- add_argument(p, "--life_table_years", help = "Years of the life table to average (from-to).", default = "2006-2019")
p <- add_argument(p, "--keep_below_min_age", help = "Keep samples younger than --min_train_age (dropped by default since 2026-12-20: adults only).", flag = TRUE)
p <- add_argument(p, "--exclude_batches", help = "Comma-separated substudy_batch levels left out of the gaps (samples dropped before residualisation).", default = NA)
p <- add_argument(p, "--no_topcode_level", help = "Do not fit a level for top-coded ages; residualise them at their imputed age (old behaviour, before 2026-12-21).", flag = TRUE)
p <- add_argument(p, "--no_fold_term", help = "Do not adjust for outer fold in the residualisation.", flag = TRUE)
p <- add_argument(p, "--genotyped", help = "individualIDs present in the genotype VCFs (make_sample_map.R); replaces has_WGS/has_snpArray.",
                  default = NA)
a <- parse_args(p)
wd <- if (is.na(a$write_dir)) a$outdir else a$write_dir
dir.create(wd, recursive = TRUE, showWarnings = FALSE)

# Predictions
################################################################################
pred_files <- list.files(a$outdir, pattern = "^predictions\\.csv$", recursive = TRUE, full.names = TRUE)
pred_files <- pred_files[grepl("rep[0-9]+/fold[1-9][0-9]*/predictions\\.csv$", pred_files)]
if (length(pred_files) == 0) stop("No fold predictions under ", a$outdir)
pr <- do.call(rbind, lapply(pred_files, read.csv, stringsAsFactors = FALSE))
pr <- pr[!pr$in_training, ]
message(length(pred_files), " fold prediction files, repeats: ",
        paste(sort(unique(pr$rep)), collapse = ","))

s <- load_metadata(a$samp_mdat, a$ind_mdat, a$region_map, a$genotyped)
s <- s[!s$region %in% strsplit(a$exclude_regions, ",")[[1]], ]
folds <- read.csv(a$folds, stringsAsFactors = FALSE)
s$role <- folds$role[match(s$individualID, folds$individualID)]

# Each cv sample must have exactly one OOF prediction per repeat.
per_rep <- table(pr$sample_id[pr$sample_id %in% s$sample_id[s$role == "cv"]],
                 pr$rep[pr$sample_id %in% s$sample_id[s$role == "cv"]])
if (any(per_rep > 1)) stop("Some cv samples have more than one OOF prediction in a repeat.")
n_missing <- sum(!s$sample_id[s$role == "cv"] %in% pr$sample_id)
if (n_missing > 0) warning(n_missing, " cv samples have no OOF prediction (folds not run yet?).")

agg <- aggregate(predicted_age ~ sample_id, data = pr, FUN = mean)
agg$predicted_age_sd <- aggregate(predicted_age ~ sample_id, data = pr, FUN = sd)$predicted_age
agg$n_predictions <- aggregate(predicted_age ~ sample_id, data = pr, FUN = length)$predicted_age

d <- merge(s, agg, by = "sample_id")

# Ages used for gaps
################################################################################
d$age_used <- d$age
tc <- d$age_topcoded
if (!is.na(a$life_table)) {
        lt <- read.csv(a$life_table, stringsAsFactors = FALSE)
        yrs <- as.integer(strsplit(a$life_table_years, "-")[[1]])
        lt <- lt[lt$year >= yrs[1] & lt$year <= yrs[2], ]
        for (sx in c("female", "male")) {
                for (fl in unique(d$age_floor[tc])) {
                        col <- paste0("E_age_ge", fl)
                        if (!col %in% colnames(lt)) stop("No ", col, " in ", a$life_table)
                        v <- mean(lt[[col]][lt$sex == sx])
                        d$age_used[tc & d$sex == sx & d$age_floor == fl] <- v
                        message(sprintf("Top-coded %d+ %s: imputed age %.2f (%s, %s)", fl, sx, v,
                                        basename(a$life_table), a$life_table_years))
                }
        }
}
# Explicit values override the life table (applied to every top-coding floor).
if (!is.na(a$topcode_age_female)) d$age_used[tc & d$sex == "female"] <- a$topcode_age_female
if (!is.na(a$topcode_age_male)) d$age_used[tc & d$sex == "male"] <- a$topcode_age_male
d$gap_raw <- d$predicted_age - d$age_used
d$age_below_train_range <- !is.na(d$age) & d$age < a$min_train_age
# Adults only (decided 2026-12-20): samples below --min_train_age are outside the clock's
# training range (their gaps are extrapolations, mean about -8 y on v5) and development is
# out of scope. They are dropped here, so they get no gap, do not enter the individual
# BLUP model and are not in individual_gaps.csv. --keep_below_min_age restores the old outputs.
if (!a$keep_below_min_age && any(d$age_below_train_range)) {
        message(sprintf("Dropping %d samples / %d individuals below age %s (adults only; --keep_below_min_age to keep): %s",
                        sum(d$age_below_train_range), length(unique(d$individualID[d$age_below_train_range])),
                        a$min_train_age,
                        paste(names(table(d$substudy[d$age_below_train_range])),
                              table(d$substudy[d$age_below_train_range]), collapse = ", ")))
        d <- d[!d$age_below_train_range, ]
}
if (!is.na(a$exclude_batches)) {
        xb <- strsplit(a$exclude_batches, ",")[[1]]
        if (!all(xb %in% d$substudy_batch)) stop("--exclude_batches not found: ", paste(setdiff(xb, d$substudy_batch), collapse = ", "))
        drop <- d$substudy_batch %in% xb
        message(sprintf("Dropping batches %s: %d samples of %d individuals, %d individuals left without any sample",
                        paste(xb, collapse = ", "), sum(drop), length(unique(d$individualID[drop])),
                        length(setdiff(d$individualID[drop], d$individualID[!drop]))))
        d <- d[!drop, ]
}

# Residualisation on OOF controls
################################################################################
d$in_resid_fit <- d$is_control & !is.na(d$age) & !d$age_topcoded & d$age >= a$min_train_age

# 90+ level (decided 2026-12-21). The clock saturates at old ages, so extrapolating the
# age curve to the imputed age of top-coded samples (about 94-95) overestimates their
# expected predicted age. Instead, top-coded controls are added to the fit with their age
# set to the top-coding floor and a 0/1 term: the gap of a top-coded sample is then
# relative to top-coded controls (same cohort / region / fold offsets as everyone else).
# in_resid_fit keeps its meaning (controls of known age); the added controls are flagged
# in in_resid_fit_topcoded. age_model is the age that enters the residualisation.
d$in_resid_fit_topcoded <- d$is_control & d$age_topcoded & !is.na(d$age_floor)
use_tc <- !a$no_topcode_level && any(d$in_resid_fit_topcoded)
if (a$no_topcode_level) d$in_resid_fit_topcoded <- FALSE
d$topcoded_lvl <- as.numeric(d$age_topcoded)
d$age_model <- d$age_used
if (use_tc) {
        d$age_model[d$age_topcoded] <- d$age_floor[d$age_topcoded]
        message(sprintf("90+ level: %d top-coded control samples / %d individuals added to the residualisation fit (%s); top-coded ages set to the floor (%s)",
                        sum(d$in_resid_fit_topcoded), length(unique(d$individualID[d$in_resid_fit_topcoded])),
                        paste(names(table(d$substudy[d$in_resid_fit_topcoded])),
                              table(d$substudy[d$in_resid_fit_topcoded]), collapse = ", "),
                        paste(sort(unique(d$age_floor[d$age_topcoded])), collapse = ", ")))
} else if (!a$no_topcode_level) message("No top-coded controls: no 90+ level fitted.")

# Residualisation is done separately for each repeat, with the outer fold as an
# extra factor (unless --no_fold_term), so that offsets between fold models are
# removed; the per-repeat gaps are then averaged. External samples are averaged
# over the fold models of the repeat and get their own level ("ext").
pr_rep <- aggregate(predicted_age ~ sample_id + rep, data = pr, FUN = mean)
base_cols <- setdiff(colnames(d), c("predicted_age", "predicted_age_sd", "n_predictions", "gap_raw"))
reps <- sort(unique(pr_rep$rep))
rep_dr <- lapply(reps, function(r) {
        rr <- pr_rep[pr_rep$rep == r, c("sample_id", "predicted_age")]
        dr <- d[, base_cols]
        dr$age_used <- dr$age_model  # model age: floor for top-coded samples if use_tc
        dr$predicted_age <- rr$predicted_age[match(dr$sample_id, rr$sample_id)]
        fcol <- folds[[paste0("fold_r", r)]][match(dr$individualID, folds$individualID)]
        dr$fold_f <- factor(ifelse(dr$role == "external", "ext", fcol))
        dr
})
add_fold <- function(f) {
        if (use_tc) f <- update(f, . ~ . + topcoded_lvl)
        if (a$no_fold_term) f else update(f, . ~ . + fold_f)
}
fit_set <- function(dr) dr[(dr$in_resid_fit | dr$in_resid_fit_topcoded) & !is.na(dr$predicted_age), ]

# Formulas: DF in --resid_formula is the spline df; the linear version replaces
# ns(age_used, ...) by age_used.
mk <- function(df) as.formula(gsub("DF", df, a$resid_formula, fixed = TRUE))
to_lin <- function(f) as.formula(gsub("ns\\(age_used[^)]*\\)", "age_used", paste(deparse(f), collapse = " ")))
if (!grepl("DF", a$resid_formula, fixed = TRUE)) {
        message("--resid_formula has no DF placeholder: using it as given (no df selection).")
        df_sel <- NA
        f_spl <- as.formula(a$resid_formula)
} else if (a$spline_df == "auto") {
        ic <- do.call(rbind, lapply(seq_len(a$spline_df_max), function(k) {
                f <- add_fold(mk(k))
                v <- sapply(rep_dr, function(dr) { fit <- lm(f, data = fit_set(dr)); c(AIC(fit), BIC(fit)) })
                data.frame(df = k, AIC = mean(v[1, ]), BIC = mean(v[2, ]))
        }))
        ic$dAIC <- ic$AIC - min(ic$AIC)
        ic$dBIC <- ic$BIC - min(ic$BIC)
        crit <- toupper(a$df_criterion)
        if (!crit %in% c("AIC", "BIC")) stop("--df_criterion must be AIC or BIC")
        df_sel <- ic$df[which.min(ic[[crit]])]
        write.csv(ic, file.path(wd, "residualisation_spline_df.csv"), row.names = FALSE)
        cat(sprintf("\nSpline df for the age term (df 1 = linear; AIC / BIC of the residualisation fit on OOF\ncontrols, mean over %d repeats; n = %d samples in repeat 1):\n",
                    length(reps), nrow(fit_set(rep_dr[[1]]))))
        print(ic, digits = 6, row.names = FALSE)
        cat(sprintf("Chosen by %s: df = %d (AIC: df %d, BIC: df %d)\n", crit, df_sel,
                    ic$df[which.min(ic$AIC)], ic$df[which.min(ic$BIC)]))
        f_spl <- mk(df_sel)
} else {
        df_sel <- as.integer(a$spline_df)
        f_spl <- mk(df_sel)
}
f_lin <- to_lin(f_spl)
f_spl_age <- update(f_spl, . ~ . - substudy_batch - region - substudy - sex)
f_lin_age <- to_lin(f_spl_age)
message("spline model: ", deparse(f_spl), "\nlinear model: ", deparse(f_lin))

resid_with <- function(f) {
        G <- matrix(NA_real_, nrow(d), length(reps))
        vars <- intersect(all.vars(f)[-1], c("substudy", "substudy_batch", "region", "sex"))
        unfit <- NULL
        tc_coef <- NULL
        for (j in seq_along(reps)) {
                dr <- rep_dr[[j]]
                ff <- add_fold(f)
                fd <- fit_set(dr)
                fit <- lm(ff, data = fd)
                if (use_tc) tc_coef <- rbind(tc_coef, summary(fit)$coefficients["topcoded_lvl", 1:2])
                ok <- !is.na(dr$age_used) & !is.na(dr$predicted_age) & dr$fold_f %in% unique(fd$fold_f)
                for (v in vars) ok <- ok & dr[[v]] %in% unique(fd[[v]])
                G[ok, j] <- dr$predicted_age[ok] - suppressWarnings(predict(fit, newdata = dr[ok, ]))
                unfit <- unique(rbind(unfit, dr[!ok & !is.na(dr$age_used) & !is.na(dr$predicted_age), vars, drop = FALSE]))
        }
        g <- rowMeans(G, na.rm = TRUE)
        g[is.nan(g)] <- NA
        list(gap = g, unfit_levels = unfit, tc_coef = tc_coef)
}
r_full <- resid_with(f_spl)
d$gap_resid <- r_full$gap
if (use_tc) message(sprintf("90+ level (spline model): %.2f y relative to the age curve at the floor (SE %.2f, samples taken as independent; mean over %d repeats)",
                            mean(r_full$tc_coef[, 1]), mean(r_full$tc_coef[, 2]), length(reps)))
d$gap_resid_ageonly <- resid_with(f_spl_age)$gap
d$gap_resid_lin <- resid_with(f_lin)$gap
d$gap_resid_ageonly_lin <- resid_with(f_lin_age)$gap
if (nrow(r_full$unfit_levels) > 0) {
        message("No OOF controls for these levels; gap_resid is NA there (use gap_resid_ageonly):")
        print(r_full$unfit_levels)
}

# Individual-level phenotypes and regional deviations
################################################################################
ind_mean <- tapply(d$gap_resid, d$individualID, mean, na.rm = TRUE)
ind_mean[is.nan(ind_mean)] <- NA
d$gap_ind_mean <- as.numeric(ind_mean[d$individualID])
n_reg <- tapply(d$region[!is.na(d$gap_resid)], d$individualID[!is.na(d$gap_resid)],
                function(x) length(unique(x)))
d$gap_regional_dev <- ifelse(d$individualID %in% names(n_reg)[n_reg >= 2],
                             d$gap_resid - d$gap_ind_mean, NA)

keep_cols <- c("sample_id", "specimenID", "individualID", "substudy", "substudy_batch",
               "tissue", "region", "is_postmortem", "sex", "race", "diagn_4BrainClck", "diagnosis",
               "has_genomics", "role", "RIN", "pmi", "age_label", "age", "age_topcoded",
               "age_used", "age_model", "age_below_train_range", "predicted_age", "predicted_age_sd",
               "n_predictions", "gap_raw", "gap_resid", "gap_resid_ageonly", "gap_resid_lin",
               "gap_resid_ageonly_lin",
               "gap_ind_mean", "gap_regional_dev", "in_resid_fit", "in_resid_fit_topcoded")
d <- d[order(d$substudy, d$individualID, d$region), keep_cols]
write.csv(d, file.path(wd, "sample_gaps.csv"), row.names = FALSE)

ind <- as.data.frame(data.table::as.data.table(d)[, .(
        substudy = substudy[1], diagn = diagn_4BrainClck[1], has_genomics = has_genomics[1],
        sex = sex[1], age_label = age_label[1], age_topcoded = age_topcoded[1],
        is_postmortem = paste(sort(unique(is_postmortem)), collapse = ";"),
        n_samples = sum(!is.na(gap_resid)), n_regions = data.table::uniqueN(region[!is.na(gap_resid)]),
        regions = paste(sort(unique(region)), collapse = ";"),
        gap_mean = mean(gap_resid, na.rm = TRUE),
        gap_ageonly_mean = mean(gap_resid_ageonly, na.rm = TRUE),
        gap_mean_lin = mean(gap_resid_lin, na.rm = TRUE),
        gap_ageonly_mean_lin = mean(gap_resid_ageonly_lin, na.rm = TRUE)
), by = individualID])
for (v in c("gap_mean", "gap_ageonly_mean", "gap_mean_lin", "gap_ageonly_mean_lin")) ind[[v]][is.nan(ind[[v]])] <- NA

if (requireNamespace("lme4", quietly = TRUE)) {
        for (v in c("gap_resid", "gap_resid_lin")) {
                dd <- d[!is.na(d[[v]]), ]
                mm <- lme4::lmer(as.formula(paste(v, "~ region + (1 | individualID)")), data = dd)
                re <- lme4::ranef(mm)$individualID
                out <- if (v == "gap_resid") "gap_blup" else "gap_blup_lin"
                ind[[out]] <- re[match(ind$individualID, rownames(re)), 1]
                message(sprintf("Mixed model (%s): individual SD %.2f, residual SD %.2f", v,
                                attr(lme4::VarCorr(mm)$individualID, "stddev"), sigma(mm)))
        }
        # the four individual-level gaps: spline / linear x mean / BLUP
        g4 <- intersect(c("gap_mean", "gap_mean_lin", "gap_blup", "gap_blup_lin"), colnames(ind))
        cor_tab <- function(x, set) {
                x <- x[complete.cases(x[, g4]), g4]
                m <- cor(x)
                data.frame(set = set, n = nrow(x), a = rownames(m)[row(m)[upper.tri(m)]],
                           b = colnames(m)[col(m)[upper.tri(m)]], r = round(m[upper.tri(m)], 4))
        }
        cr <- rbind(cor_tab(ind, "all"), cor_tab(ind[ind$age_topcoded, ], "top-coded (90+)"),
                    cor_tab(ind[ind$has_genomics, ], "genotyped"))
        write.csv(cr, file.path(wd, "gap_metric_correlations.csv"), row.names = FALSE)
        cat("\nCorrelation of the individual-level gaps:\n")
        print(cr, row.names = FALSE)
}
write.csv(ind, file.path(wd, "individual_gaps.csv"), row.names = FALSE)

# Performance and sanity summaries
################################################################################
ctrl <- d[d$in_resid_fit, ]
by_grp <- function(v) {
        do.call(rbind, lapply(split(ctrl, ctrl[[v]]), function(x)
                cbind(group = x[[v]][1], metrics(x$age, x$predicted_age))))
}
perf <- rbind(cbind(level = "all", group = "all", metrics(ctrl$age, ctrl$predicted_age)),
              cbind(level = "substudy", by_grp("substudy")),
              cbind(level = "region", by_grp("region")))
write.csv(perf, file.path(wd, "oof_performance_controls.csv"), row.names = FALSE)

cc <- aggregate(gap_resid ~ substudy + diagn_4BrainClck, data = d,
                FUN = function(x) c(n = length(x), mean = mean(x), sd = sd(x)))
cc <- do.call(data.frame, cc)
write.csv(cc, file.path(wd, "gap_by_substudy_diagnosis.csv"), row.names = FALSE)

cat("\nOOF performance on controls (residualisation set):\n")
print(perf, digits = 3, row.names = FALSE)
cat("\nResidualised gap by substudy x diagnosis:\n")
print(cc, digits = 3, row.names = FALSE)
cat("\nGenotyped individuals with a gap:", sum(ind$has_genomics & !is.na(ind$gap_mean)), "\n")
cat("Top-coded genotyped individuals without a gap (no imputed age given):",
    sum(ind$has_genomics & ind$age_topcoded & is.na(ind$gap_mean)), "\n")

# Fold-to-fold consistency of the clocks
################################################################################
# Each held-out sample is predicted by a different fold model. These checks
# quantify how much the models differ:
#   * per-fold performance on held-out controls (before averaging repeats);
#   * agreement of the fold models on samples that ALL of them predict out of
#     sample (external samples, and cases vs the final model, which never
#     trains on cases);
#   * correlation of coefficient vectors between fold models.
ctrl_ids <- d$sample_id[d$in_resid_fit]
pf <- merge(pr, d[, c("sample_id", "age")], by = "sample_id")
pf <- pf[pf$sample_id %in% ctrl_ids & !pf$sample_id %in% d$sample_id[d$role == "external"], ]
per_fold <- do.call(rbind, lapply(split(pf, list(pf$rep, pf$fold), drop = TRUE), function(x)
        cbind(rep = x$rep[1], fold = x$fold[1], metrics(x$age, x$predicted_age))))
write.csv(per_fold, file.path(wd, "oof_performance_per_fold.csv"), row.names = FALSE)
cat("\nPer-fold performance on held-out controls:\n")
print(per_fold, digits = 3, row.names = FALSE)

ext <- pr[pr$sample_id %in% d$sample_id[d$role == "external"], ]
if (nrow(ext) > 0) {
        ext$model <- paste0("r", ext$rep, "f", ext$fold)
        w <- reshape(ext[, c("sample_id", "model", "predicted_age")], idvar = "sample_id",
                     timevar = "model", direction = "wide")
        wm <- as.matrix(w[, -1])
        cc_m <- cor(wm, use = "pairwise.complete.obs")
        cat(sprintf("\nExternal samples (n=%d) predicted by %d fold models: median SD across models %.2f y; pairwise r min %.3f, median %.3f\n",
                    nrow(wm), ncol(wm), median(apply(wm, 1, sd)),
                    min(cc_m[upper.tri(cc_m)]), median(cc_m[upper.tri(cc_m)])))
}

f0 <- file.path(a$outdir, "rep1", "fold0", "predictions.csv")
if (file.exists(f0)) {
        p0 <- read.csv(f0, stringsAsFactors = FALSE)
        cases <- d[d$diagn_4BrainClck != "Control" & d$role == "cv", c("sample_id", "predicted_age")]
        cmp <- merge(cases, p0[, c("sample_id", "predicted_age")], by = "sample_id",
                     suffixes = c("_oof", "_final"))
        dif <- cmp$predicted_age_oof - cmp$predicted_age_final
        cat(sprintf("Cases (n=%d), OOF (mean of repeats) vs final all-controls clock: r %.3f, mean diff %.2f, SD diff %.2f y\n",
                    nrow(cmp), cor(cmp$predicted_age_oof, cmp$predicted_age_final),
                    mean(dif), sd(dif)))
        write.csv(cmp, file.path(wd, "cases_oof_vs_final.csv"), row.names = FALSE)
}

cf_files <- list.files(a$outdir, pattern = "^coefficients\\.csv$", recursive = TRUE, full.names = TRUE)
cf_files <- cf_files[grepl("rep[0-9]+/fold[0-9]+/", cf_files)]
if (length(cf_files) > 1) {
        cfs <- lapply(cf_files, read.csv, stringsAsFactors = FALSE)
        names(cfs) <- sub(".*(rep[0-9]+)/(fold[0-9]+)/.*", "\\1_\\2", cf_files)
        feats <- setdiff(unique(unlist(lapply(cfs, `[[`, "feature"))), "(Intercept)")
        cm <- sapply(cfs, function(x) { v <- setNames(rep(0, length(feats)), feats)
                     v[intersect(x$feature, feats)] <- x$coefficient[match(intersect(x$feature, feats), x$feature)]; v })
        ccf <- cor(cm)
        write.csv(ccf, file.path(wd, "coefficient_correlation_between_folds.csv"))
        sel <- colSums(cm != 0)
        cat(sprintf("Coefficient vectors across %d models: pairwise r min %.3f, median %.3f; %d genes selected by every model, %d by any\n",
                    ncol(cm), min(ccf[upper.tri(ccf)]), median(ccf[upper.tri(ccf)]),
                    sum(rowSums(cm != 0) == ncol(cm)), sum(rowSums(cm != 0) > 0)))
}
