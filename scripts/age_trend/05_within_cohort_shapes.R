################################################################################
# Age-trend arm: are the shapes of the pooled age curves seen WITHIN cohorts? #
#                                                                              #
# Cohorts cover different ages (brainSeq / NABEC young, GTEx 20-70, ROSMAP /  #
# MSBB / Mayo 55+), so a pooled curve can bend where the cohort mix changes   #
# (level differences the batch term does not fully absorb). Here each phase  #
# of a gene's pooled curve is tested with within-cohort slopes only, which   #
# are blind to between-cohort level differences.                             #
#                                                                              #
# One clock fold per run (--rep / --fold; fold 0 = all controls, the reported #
# fit; CV folds use only their own training controls, so a filter built on  #
# this check obeys the leakage rule). Array launcher: 05_within_cohort_array.sh#
# Per significant gene (spline FDR < 0.05; calls_by_fold.tsv.gz of 02 for    #
# this fold, spline coefficients from age_trend_rep<r>_fold<k>.tsv.gz):      #
#  1. phases from the pooled fixed-effect spline curve over the core ages     #
#     (spline_basis_*.rds, 5th-95th percentile of individuals): one turning   #
#     point at the curve's min or max, whichever leaves the larger minor      #
#     phase; two phases if that minor change >= --min_change and both        #
#     segments >= --min_span years, else one phase (the whole core range).    #
#  2. within each cohort (substudy): residuals of expr ~ sex + region +       #
#     batch (+ cells) fitted in that cohort alone, averaged per individual;   #
#     per phase, the OLS slope of residual on age among the cohort's          #
#     individuals inside the phase's age range (needs >= --min_n individuals  #
#     spanning >= --min_span years).                                          #
#  3. per phase, inverse-variance meta-analysis of the within-cohort slopes   #
#     (fixed effect; Cochran's Q for heterogeneity). Support: "supported"     #
#     if z >= --z in the pooled direction, "opposite" if z <= -z, else "ns",  #
#     "no_data" if no cohort qualifies.                                       #
#  Shape verdict: two-phase genes "both_supported" / "main_only" /            #
#  "minor_only" / "neither" (main = the phase with the larger pooled change). #
#  check_<phase>, comparing the within-cohort meta slope with the pooled      #
#  phase slope (change / years): "confirmed" (z >= --z, size compatible:    #
#  |within - pooled| < 1.96 SE), "confirmed_other_size", "contradicted"       #
#  (not significant and incompatible with the pooled slope: the pooled phase  #
#  is not seen within cohorts), "inconclusive" (CI covers 0 and the pooled    #
#  slope: too few data), "no_data".                                           #
#                                                                              #
# Outputs (--out, default <dir>/within_cohort): shapes_rep<r>_fold<k>.tsv.gz  #
# (one row per gene), slopes_rep<r>_fold<k>.tsv.gz (gene x phase x cohort),   #
# summary_rep<r>_fold<k>.txt. Then 06_final_calls.R.                          #
#                                                                              #
# Usage (from the project root; env r-4.3.1; ~64 GB for the counts):         #
#   Rscript scripts/age_trend/05_within_cohort_shapes.R --dir results/age_trend/clock_v5/granular \
#       --rep 1 --fold 0
################################################################################
suppressPackageStartupMessages({library(argparser); library(data.table); library(splines)})
proj_scripts <- file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..")
source(file.path(proj_scripts, "clock_cv", "cv_utils.R"))

p <- arg_parser("Within-cohort check of the pooled age-curve shapes")
p <- add_argument(p, "--dir", help = "01 / 02 output directory", default = "results/age_trend/clock_v5/granular")
p <- add_argument(p, "--rep", help = "repeat", default = 1L)
p <- add_argument(p, "--fold", help = "fold (0 = all controls)", default = 0L)
p <- add_argument(p, "--clock_dir", help = "cross-fitting run", default = "results/clock_cv_v5")
p <- add_argument(p, "--region_map", help = "tissue -> region map", default = file.path(proj_scripts, "clock_cv", "region_map.csv"))
p <- add_argument(p, "--cell_props", help = "as for the 01 run of --dir (cell-adjusted runs)", default = NA)
p <- add_argument(p, "--min_change", help = "minor phase change for a two-phase shape (log2)", default = 0.05)
p <- add_argument(p, "--min_span", help = "min years per phase and per cohort-phase", default = 10)
p <- add_argument(p, "--min_n", help = "min individuals per cohort-phase", default = 20L)
p <- add_argument(p, "--z", help = "|z| for a supported phase", default = 2)
p <- add_argument(p, "--symbols", help = "gene -> symbol", default = "results/age_trend/clock_v5/granular_cell/gene_celltype_profile.tsv.gz")
p <- add_argument(p, "--out", help = "output directory (default <dir>/within_cohort)", default = NA)
a <- parse_args(p)
out <- if (is.na(a$out)) file.path(a$dir, "within_cohort") else a$out
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tag <- sprintf("rep%d_fold%d", a$rep, a$fold)
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))

# ---- genes and their pooled curves -------------------------------------------------
cl <- fread(file.path(a$dir, "calls_by_fold.tsv.gz"))[rep == a$rep & fold == a$fold]
if (!nrow(cl)) stop("no calls for ", tag, " in ", a$dir, "/calls_by_fold.tsv.gz (run 02 first)")
fits <- fread(file.path(a$dir, sprintf("age_trend_%s.tsv.gz", tag)))
bcols <- grep("^g_b[0-9]+$", names(fits), value = TRUE)
cl <- merge(cl[!is.na(call) & call != "no_trend"], fits[, c("gene", bcols), with = FALSE], by = "gene")
cl <- cl[!is.na(g_b1)]
bs <- readRDS(file.path(a$dir, sprintf("spline_basis_%s.rds", tag)))
lo <- unname(bs$age_quantiles["5%"]); hi <- unname(bs$age_quantiles["95%"])
grid <- seq(lo, hi, length.out = 200)
Bg <- ns(grid, knots = bs$knots, Boundary.knots = bs$boundary)
curve <- Bg %*% t(as.matrix(cl[, paste0("g_b", 1:ncol(Bg)), with = FALSE]))   # grid x genes

phases <- rbindlist(lapply(seq_len(nrow(cl)), function(j) {
        f <- curve[, j]; imin <- which.min(f); imax <- which.max(f); n <- length(f)
        # candidate turns: at the min (fall then rise) or at the max (rise then fall)
        cand <- list(
                list(turn = imin, d1 = -1, c1 = f[1] - f[imin], c2 = f[n] - f[imin]),
                list(turn = imax, d1 = +1, c1 = f[imax] - f[1], c2 = f[imax] - f[n]))
        minor <- sapply(cand, function(x) min(x$c1, x$c2))
        k <- which.max(minor); x <- cand[[k]]; t_age <- grid[x$turn]
        two <- minor[k] >= a$min_change && (t_age - lo) >= a$min_span && (hi - t_age) >= a$min_span
        if (two) {
                data.table(gene = cl$gene[j], n_phase = 2L, turn_age = t_age,
                           phase = 1:2, from = c(lo, t_age), to = c(t_age, hi),
                           dir = c(x$d1, -x$d1), change = c(x$c1, x$c2))
        } else {
                ch <- f[n] - f[1]
                data.table(gene = cl$gene[j], n_phase = 1L, turn_age = NA_real_, phase = 1L,
                           from = lo, to = hi, dir = sign(ch), change = abs(ch))
        }
}))
phases[, main := change == max(change), by = gene]
msg(nrow(cl), " significant genes; two-phase: ", phases[n_phase == 2, uniqueN(gene)])

# ---- data: the fold 0 clock input --------------------------------------------------------
clk <- readRDS(file.path(a$clock_dir, sprintf("rep%d", a$rep), sprintf("fold%d", a$fold), "clock.rds")); ca <- clk$args
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, a$region_map)
s <- s[match(clk$train_samples, s$sample_id), ]
cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
x <- log2(counts[clk$genes, s$sample_id] + 1); rm(counts); invisible(gc())
x <- sva_apply(clk$sva, qn_apply(x, clk$qn_target))[cl$gene, , drop = FALSE]
d <- data.frame(age = s$age, sex = factor(s$sex), batch = factor(s$substudy_batch),
                region = factor(s$region), individual = s$individualID, cohort = s$substudy)
cells <- NULL
if (!is.na(a$cell_props)) {
        cp <- fread(a$cell_props); names(cp) <- make.names(names(cp))
        ct <- setdiff(names(cp), "sample_id")[-1]
        cells <- as.matrix(cp[match(s$sample_id, cp$sample_id), ..ct])
}

# ---- within-cohort residuals, averaged per individual -------------------------------------------
coh <- lapply(split(seq_len(nrow(d)), d$cohort), function(idx) {
        dd <- droplevels(d[idx, ])
        terms <- c(if (nlevels(dd$sex) > 1) "sex", if (nlevels(dd$region) > 1) "region", if (nlevels(dd$batch) > 1) "batch")
        X <- if (length(terms)) model.matrix(as.formula(paste("~", paste(terms, collapse = "+"))), dd) else matrix(1, nrow(dd), 1)
        if (!is.null(cells)) X <- cbind(X, cells[idx, , drop = FALSE])
        Y <- t(x[, idx, drop = FALSE])
        R <- qr.resid(qr(X), Y)                                        # samples x genes
        ind <- factor(dd$individual)
        M <- rowsum(R, ind) / as.vector(table(ind))
        list(age = as.vector(tapply(dd$age, ind, mean)), M = M)
})
msg("cohorts: ", paste(names(coh), sapply(coh, function(z) length(z$age)), sep = "=", collapse = ", "))

# ---- per gene x phase x cohort slopes -------------------------------------------------
gi <- setNames(seq_len(nrow(cl)), cl$gene)
sl <- rbindlist(lapply(names(coh), function(cn) {
        A <- coh[[cn]]$age; M <- coh[[cn]]$M
        phases[, {
                sel <- A >= from & A <= to
                n <- sum(sel)
                if (n >= a$min_n && diff(quantile(A[sel], c(0.1, 0.9))) >= a$min_span) {
                        aa <- A[sel]; yy <- M[sel, gi[gene]]
                        sxx <- sum((aa - mean(aa))^2); b <- sum((aa - mean(aa)) * (yy - mean(yy))) / sxx
                        res <- yy - mean(yy) - b * (aa - mean(aa))
                        .(cohort = cn, n = n, slope = b * 10, se = sqrt(sum(res^2) / (n - 2) / sxx) * 10)
                } else .(cohort = cn, n = n, slope = NA_real_, se = NA_real_)
        }, by = .(gene, phase)]
}))
sl <- sl[!is.na(slope)]
fwrite(sl, file.path(out, sprintf("slopes_%s.tsv.gz", tag)), sep = "\t")

meta <- sl[, {
        w <- 1 / se^2; b <- sum(w * slope) / sum(w); se_m <- sqrt(1 / sum(w))
        Q <- sum(w * (slope - b)^2)
        .(n_cohorts = .N, cohorts = paste(cohort, collapse = ","), meta_slope = b, meta_se = se_m,
          q_p = if (.N > 1) pchisq(Q, .N - 1, lower.tail = FALSE) else NA_real_)
}, by = .(gene, phase)]
ph <- merge(phases, meta, by = c("gene", "phase"), all.x = TRUE)
ph[, z_dir := dir * meta_slope / meta_se]                                   # z in the pooled direction
ph[, support := fcase(is.na(meta_slope), "no_data", z_dir >= a$z, "supported", z_dir <= -a$z, "opposite", default = "ns")]
# Agreement in size with the pooled phase slope (per 10 y): separates "not seen within cohorts"
# from "too few data to tell".
ph[, pooled_slope := dir * change / (to - from) * 10]
ph[, check := fcase(is.na(meta_slope), "no_data",
                    z_dir >= a$z & abs(meta_slope - pooled_slope) < 1.96 * meta_se, "confirmed",
                    z_dir >= a$z, "confirmed_other_size",
                    abs(meta_slope - pooled_slope) >= 1.96 * meta_se, "contradicted",
                    default = "inconclusive")]

# ---- one row per gene --------------------------------------------------------------------------
w <- dcast(ph, gene + n_phase + turn_age ~ fifelse(main, "main", "minor"),
           value.var = c("from", "to", "dir", "change", "pooled_slope", "n_cohorts", "cohorts", "meta_slope", "meta_se", "z_dir", "q_p", "support", "check"))
w[, verdict := fifelse(n_phase == 1, paste0("one_phase:", support_main),
                       fcase(support_main == "supported" & support_minor == "supported", "both_supported",
                             support_main == "supported", "main_only",
                             support_minor == "supported", "minor_only",
                             default = "neither"))]
sym <- if (file.exists(a$symbols)) fread(a$symbols, select = c("gene", "symbol")) else NULL
w <- merge(cl[, .(gene, call, fdr, z_max, z_min, rise, fall, turn_age_02 = turn_age)], w, by = "gene")
if (!is.null(sym)) w[, symbol := sym$symbol[match(gene, sym$gene)]]
w[, `:=`(rep = a$rep, fold = a$fold)]
fwrite(w, file.path(out, sprintf("shapes_%s.tsv.gz", tag)), sep = "\t")

sink(file.path(out, sprintf("summary_%s.txt", tag)), split = TRUE)
cat("Within-cohort check of pooled age-curve shapes,", tag, format(Sys.time()), "\n")
cat(sprintf("dir %s | core ages %.0f-%.0f | two-phase if minor change >= %s log2 and phases >= %s y | cohort-phase: >= %d individuals spanning >= %s y | supported: within-cohort meta z >= %s in the pooled direction\n",
            a$dir, lo, hi, a$min_change, a$min_span, a$min_n, a$min_span, a$z))
cat("cohorts (individuals):", paste(names(coh), sapply(coh, function(z) length(z$age)), sep = "=", collapse = ", "), "\n\n")
cat("== Verdict by call ==\n"); print(dcast(w, call ~ verdict, fun.aggregate = length, value.var = "gene"))
cat("\n== Main phase supported within cohorts, by call (share) ==\n")
print(w[, .(genes = .N, main_supported = round(mean(support_main == "supported"), 3),
            main_opposite = round(mean(support_main == "opposite"), 3)), by = call][order(call)])
cat("\n== Two-phase genes: minor phase supported within cohorts, by call ==\n")
print(w[n_phase == 2, .(genes = .N, minor_supported = round(mean(support_minor == "supported"), 3),
                        minor_opposite = round(mean(support_minor == "opposite"), 3),
                        minor_no_data = round(mean(support_minor == "no_data"), 3)), by = call][order(call)])
cat("\n== check of the main phase, by call ==\n"); print(dcast(w, call ~ check_main, fun.aggregate = length, value.var = "gene"))
cat("\n== check of the minor phase (two-phase genes), by call ==\n"); print(dcast(w[n_phase == 2], call ~ check_minor, fun.aggregate = length, value.var = "gene"))
cat("\n== median within-cohort / pooled phase slope ==\n")
print(rbind(w[!is.na(meta_slope_main), .(phase = "main", ratio = round(median(meta_slope_main / pooled_slope_main), 2)), by = call],
            w[n_phase == 2 & !is.na(meta_slope_minor), .(phase = "minor", ratio = round(median(meta_slope_minor / pooled_slope_minor), 2)), by = call])[order(phase, call)])
cat("\n== Non-monotonic: verdict by turning age ==\n")
nm <- w[call == "non_monotonic"]
if (nrow(nm)) print(dcast(nm, cut(turn_age, c(0, 40, 50, 60, 70, 100)) ~ verdict, fun.aggregate = length, value.var = "gene"))
cat("\n== Cohorts contributing to minor phases (two-phase genes) ==\n")
print(ph[main == FALSE & !is.na(cohorts), .N, by = cohorts][order(-N)][1:10])
sink()
msg("done")
