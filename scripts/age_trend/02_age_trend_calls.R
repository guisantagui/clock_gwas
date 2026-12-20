################################################################################
# Age-trend arm, step 2: per-gene age-trend calls from the 01_age_trend.R     #
# outputs of every fold (granular model, columns g_*).                         #
#                                                                              #
# Per fold (each fold separately, BH over that fold's genes):                 #
#   no_trend : spline LRT BH-FDR >= --fdr                                      #
# Significant genes, --rule shape (default when 01 saved the spline coefs,   #
# g_b* / g_v*; added 2026-12-17): the fixed-effect spline curve f(age) and   #
# its derivative f'(age) with pointwise SEs (from the coefficient vcov) on a  #
# grid over the core ages (individual age quantiles --core_q .. 1 - core_q),  #
#   rise = largest increase of f over the core range (log2 units), fall =     #
#   largest decrease; z_max / z_min = most positive / negative f' / SE.       #
#   non_monotonic : z_max >= --z and z_min <= -z (significantly rising at     #
#                   some age and falling at another), rise, fall >=           #
#                   --min_change, and neither phase <= --opp_ratio x the other#
#   up / down     : that direction qualifies (|z| >= --z, change >=           #
#                   --min_change) and the opposite one is clearly absent      #
#                   (its |z| < --z_weak) or small (its change <= --opp_ratio  #
#                   x the main change, e.g. a shallow early dip before a      #
#                   strong rise); no direction flips across folds             #
#   unclear       : the rest of the significant genes: no qualifying          #
#                   direction, or a grey-zone opposite phase (|z| between     #
#                   --z_weak and --z). Used in neither direction.             #
# Thresholds chosen 2026-12-17 on fold stability: with --z_weak = --z = 3, 79 #
# fold 0 up / down genes flipped direction in some CV fold; z_weak 2 -> 0;   #
# opp_ratio 0.25 (0.20-0.33 tested) -> still 0, and calls strong microglial   #
# up genes with a small early dip up instead of unclear.                      #
# --rule slope_mk (the first rule, 2026-12-16): non_monotonic if the linear   #
#   slope is not significant (p >= --slope_p) or Mann-Kendall gives           #
#   significant opposite signs below / above --mk_break; up / down by the     #
#   sign of the linear slope.                                                  #
# Fold 0 (all controls) = the reported classification. CV folds (rep 1-3 x    #
# fold 1-5) are used one by one for the CV damaging / adaptive clocks; their  #
# agreement gives the stability of each gene's call.                           #
#                                                                              #
# Outputs (--dir): calls_by_fold.tsv.gz (gene x fold, long), calls_full.tsv.gz #
# (fold 0 with all statistics), calls_stability.tsv.gz (per gene: counts of   #
# each call over the CV folds, agreement with fold 0), calls_summary.txt.     #
# --tag adds a suffix to the output names (to compare rules).                 #
#                                                                              #
# Usage (env r-4.3.1): Rscript scripts/age_trend/02_age_trend_calls.R \        #
#                          --dir results/age_trend/clock_v5/granular                 #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Per-gene age-trend calls from the per-fold age-trend fits.")
p <- add_argument(p, "--dir", help = "Output directory of 01_age_trend.R.", default = "results/age_trend/clock_v5/granular")
p <- add_argument(p, "--fdr", help = "BH-FDR threshold on the spline LRT.", default = 0.05)
p <- add_argument(p, "--slope_p", help = "Linear slope p threshold for a clear direction.", default = 0.05)
p <- add_argument(p, "--mk_p", help = "Mann-Kendall p threshold per age segment.", default = 0.05)
p <- add_argument(p, "--rule", help = "shape or slope_mk (default: shape if spline coefficients are present).", default = NA)
p <- add_argument(p, "--z", help = "shape rule: pointwise |z| of the curve's derivative.", default = 3)
p <- add_argument(p, "--z_weak", help = "shape rule: the opposite phase of an up / down gene must have |z| below this.", default = 2)
p <- add_argument(p, "--opp_ratio", help = "shape rule: an opposite phase whose change is <= this x the main change is ignored.", default = 0.25)
p <- add_argument(p, "--min_change", help = "shape rule: minimum rise / fall of the curve (log2 units).", default = 0.05)
p <- add_argument(p, "--core_q", help = "shape rule: core ages = individual age quantiles core_q .. 1 - core_q.", default = 0.05)
p <- add_argument(p, "--tag", help = "Suffix for the output file names.", default = "")
a <- parse_args(p)
sfx <- if (nzchar(a$tag)) paste0("_", a$tag) else ""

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
has_coef <- all(c("g_b1", "g_v11") %in% names(d))
rule <- if (is.na(a$rule)) (if (has_coef) "shape" else "slope_mk") else a$rule
if (rule == "shape" && !has_coef) stop("--rule shape needs the spline coefficients (rerun 01_age_trend.R)")

# ---- curve shape per gene (needs g_b*, g_v* and spline_basis_<tag>.rds) ---------------
shape_features <- function(dt, basis_file) {
        bs <- readRDS(basis_file)
        aq <- bs$age_quantiles
        lo <- unname(aq[sprintf("%d%%", round(100 * a$core_q))]); hi <- unname(aq[sprintf("%d%%", round(100 * (1 - a$core_q)))])
        grid <- seq(lo, hi, length.out = 200); h <- 0.01
        nb <- function(x) splines::ns(x, knots = bs$knots, Boundary.knots = bs$boundary)
        Bg <- nb(grid); Dg <- (nb(grid + h) - nb(grid - h)) / (2 * h)
        k <- ncol(Bg)
        bcols <- paste0("g_b", seq_len(k))
        Bm <- t(as.matrix(dt[, ..bcols]))                    # k x genes
        curve <- Bg %*% Bm; deriv <- Dg %*% Bm               # grid x genes
        se2 <- matrix(0, nrow(Dg), ncol(Bm))
        for (i in seq_len(k)) for (j in seq_len(k)) {
                v <- dt[[sprintf("g_v%d%d", min(i, j), max(i, j))]]
                se2 <- se2 + outer(Dg[, i] * Dg[, j], v)
        }
        z <- deriv / sqrt(pmax(se2, 1e-20))
        rise <- apply(curve, 2, function(f) max(f - cummin(f)))
        fall <- apply(curve, 2, function(f) max(cummax(f) - f))
        zmax <- apply(z, 2, max); zmin <- apply(z, 2, min)
        first_age <- function(m) apply(m, 2, function(x) if (any(x)) grid[which(x)[1]] else NA_real_)
        up_first <- first_age(z >= a$z); down_first <- first_age(z <= -a$z)
        # turning age: extremum of the curve between the two significant phases
        turn <- sapply(seq_len(ncol(curve)), function(g) {
                if (is.na(up_first[g]) || is.na(down_first[g])) return(NA_real_)
                f <- curve[, g]
                if (up_first[g] < down_first[g]) grid[which.max(f)] else grid[which.min(f)]
        })
        data.table(gene = dt$gene, core_lo = lo, core_hi = hi, z_max = zmax, z_min = zmin,
                   rise = rise, fall = fall, up_first_age = up_first, down_first_age = down_first,
                   turn_age = turn)
}
if (rule == "shape") {
        sh <- rbindlist(lapply(split(d, by = c("rep", "fold")), function(dt) {
                bf <- file.path(a$dir, sprintf("spline_basis_rep%d_fold%d.rds", dt$rep[1], dt$fold[1]))
                if (!file.exists(bf)) stop("missing ", bf)
                ok <- dt[fit_ok == TRUE]
                cbind(ok[, .(rep, fold)], shape_features(ok, bf))
        }))
        d <- merge(d, sh, by = c("gene", "rep", "fold"), all.x = TRUE)
}

d[, fdr := NA_real_]
d[fit_ok == TRUE, fdr := p.adjust(g_p_age, "BH"), by = .(rep, fold)]
d[, sig := fit_ok & fdr < a$fdr]
d[, mk_opposite := mk_p_lo < a$mk_p & mk_p_hi < a$mk_p & sign(mk_tau_lo) != sign(mk_tau_hi)]
d[, slope_unclear := g_p_slope >= a$slope_p]
if (rule == "slope_mk") {
        d[, call := fifelse(!fit_ok, NA_character_,
                            fifelse(!sig, "no_trend",
                                    fifelse(slope_unclear | mk_opposite %in% TRUE, "non_monotonic",
                                            fifelse(g_slope > 0, "up", "down"))))]
        d[, nonmono_reason := fifelse(call == "non_monotonic",
                                      fifelse(slope_unclear & mk_opposite %in% TRUE, "both",
                                              fifelse(slope_unclear, "slope_ns", "mk_opposite")), NA_character_)]
} else {
        d[, `:=`(up_ok = z_max >= a$z & rise >= a$min_change, down_ok = z_min <= -a$z & fall >= a$min_change,
                 up_any = z_max >= a$z_weak & rise > a$opp_ratio * fall,
                 down_any = z_min <= -a$z_weak & fall > a$opp_ratio * rise)]
        d[, call := fcase(!fit_ok, NA_character_,
                          !sig, "no_trend",
                          up_ok & down_ok & up_any & down_any, "non_monotonic",
                          up_ok & !down_any, "up",
                          down_ok & !up_any, "down",
                          default = "unclear")]
        d[, nonmono_reason := fifelse(call == "non_monotonic",
                                      fifelse(up_first_age < down_first_age, "rise_then_fall", "fall_then_rise"),
                                      NA_character_)]
        d[, c("up_ok", "down_ok", "up_any", "down_any") := NULL]
}

keep <- c("gene", "rep", "fold", "call", "nonmono_reason", "g_slope", "g_slope_se", "g_p_slope",
          "g_p_age", "fdr", "g_p_nonlin", "mk_tau", "mk_tau_lo", "mk_p_lo", "mk_tau_hi", "mk_p_hi",
          "g_nonmono_score", "g_age_extremum", "mean_expr",
          intersect(c("z_max", "z_min", "rise", "fall", "up_first_age", "down_first_age", "turn_age"), names(d)))
fwrite(d[, ..keep], file.path(a$dir, paste0("calls_by_fold", sfx, ".tsv.gz")), sep = "\t")

full <- d[fold == 0]
cv <- d[fold != 0]
if (nrow(full)) fwrite(full, file.path(a$dir, paste0("calls_full", sfx, ".tsv.gz")), sep = "\t")

# Stability over the CV folds (genes can be absent from a fold: per-fold gene filter)
lv <- c("up", "down", "non_monotonic", "unclear", "no_trend")
if (nrow(cv)) {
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
                                         call_full == "non_monotonic", non_monotonic, call_full == "unclear", unclear,
                                         call_full == "no_trend", no_trend) / pmax(n_fit, 1)]
        }
        fwrite(st, file.path(a$dir, paste0("calls_stability", sfx, ".tsv.gz")), sep = "\t")
} else st <- NULL

# Summary
sink(file.path(a$dir, paste0("calls_summary", sfx, ".txt")), split = TRUE)
cat("Age-trend calls,", format(Sys.time()), "\n")
cat("rule:", rule, "\n")
if (rule == "slope_mk") cat(sprintf("thresholds: spline LRT BH-FDR < %s; direction needs linear slope p < %s; MK segments p < %s\n",
            a$fdr, a$slope_p, a$mk_p)) else
        cat(sprintf("thresholds: spline LRT BH-FDR < %s; derivative |z| >= %s (opposite phase of up / down: |z| < %s or change <= %s x main); rise / fall >= %s log2; core ages = individual quantiles %s-%s\n",
                    a$fdr, a$z, a$z_weak, a$opp_ratio, a$min_change, a$core_q, 1 - a$core_q))
cat("files:", length(f), "| gene x fold rows:", nrow(d), "| failed fits:", sum(!d$fit_ok), "\n\n")
cat("== Calls per fold ==\n")
tab <- dcast(d[!is.na(call)], rep + fold ~ factor(call, levels = lv), fun.aggregate = length, value.var = "call")
print(tab)
cat("\nnon-monotonic reasons (all folds):\n"); print(table(d$nonmono_reason, useNA = "no"))
if (nrow(full)) {
        cat("\n== Fold 0 (all controls; reported) ==\n"); print(table(full$call, useNA = "ifany"))
}
if (nrow(full) && !is.null(st)) {
        s2 <- st[!is.na(call_full) & n_fit > 0]
        cat("\n== Stability: share of CV folds agreeing with the fold 0 call (median, p10) ==\n")
        print(s2[, .(genes = .N, median_agree = median(agree_full), p10_agree = quantile(agree_full, 0.1),
                     all_folds_agree = mean(agree_full == 1)), by = call_full][order(call_full)])
        cat("\nfold 0 up/down genes called the opposite direction in any CV fold:",
            s2[call_full == "up" & down > 0, .N] + s2[call_full == "down" & up > 0, .N], "\n")
}
sink()
message("Wrote calls_by_fold / calls_full / calls_stability / calls_summary", sfx, " to ", a$dir)
