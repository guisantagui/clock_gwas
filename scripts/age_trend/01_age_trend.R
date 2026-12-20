################################################################################
# Aim 5, age-trend arm: per-gene age trend in the training controls of one    #
# clock cross-fitting fold (or of the final model, --fold 0).                  #
#                                                                              #
# Input = exactly the clock's input for that fold: counts of the fold's       #
# training samples (clock.rds$train_samples), its gene filter, log2(x + 1),   #
# quantile normalisation to its QN target and its SVA correction (the SVs are #
# projected out; SVA was fit with age protected, mod = ~ age + region).       #
# Trends are computed inside each fold so that genes selected for the CV      #
# damaging / adaptive clocks never used the held-out samples' ages; fold 0    #
# (all controls) is the fit used for reporting.                                #
#                                                                              #
# Per gene, for each random-effect structure in --models (ML fits, lme4):     #
#   granular: (1 | individual) + (1 + age_c | region)                          #
#   nested:   (1 | individual) + (1 + age_c | macro_region)                    #
#             + (1 | macro_region:region)                                      #
# with fixed effects sex + substudy_batch [+ cell proportions], and           #
#   spline : + ns(age, df)   -> significance: LRT vs the model without age     #
#                               (df = --spline_df); nonlinearity: LRT vs linear #
#   linear : + age_c         -> direction: slope per 10 years (t from the ML    #
#                               fit); per-region slopes = fixed + BLUP          #
#   age_c = (age - 50) / 10.                                                   #
# Non-monotonicity (per gene, independent of the random-effect structure):    #
#   Mann-Kendall (= Kendall's tau of residual vs age) on per-individual mean   #
#   residuals of expr ~ sex + substudy_batch + region (+ cells), below and     #
#   above --mk_break years; plus, from the granular spline fit, the share of   #
#   the fitted curve going against its main direction (nonmono_score, 0 =      #
#   monotonic, 1 = up and down equally) and the age of the curve's extremum.   #
#                                                                              #
# Also saved (2026-12-17): the spline coefficients and their covariance       #
# (g_b*, g_v*) and spline_basis_<tag>.rds (knots, individual age quantiles),  #
# for the shape rule of 02_age_trend_calls.R and the plots of 04.            #
#                                                                              #
# Usage (from the project root; env r-4.3.1):                                 #
#   Rscript scripts/age_trend/01_age_trend.R --clock_dir results/clock_cv_v5 \ #
#       --rep 1 --fold 1 --n_genes 500 --models granular,nested --cores 32 \   #
#       --out results/age_trend/pilot                                          #
# Full runs: --chunk i --n_chunks n (genes split in n chunks).                #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(lme4)
        library(splines)
        library(parallel)
})
proj_scripts <- file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..")
source(file.path(proj_scripts, "clock_cv", "cv_utils.R"))

p <- arg_parser("Per-gene age trends in the training controls of a clock fold.")
p <- add_argument(p, "--clock_dir", help = "Cross-fitting run.", default = "results/clock_cv_v5")
p <- add_argument(p, "--rep", help = "Repeat.", default = 1L)
p <- add_argument(p, "--fold", help = "Fold (0 = final model, all controls).", default = 1L)
p <- add_argument(p, "--region_map", help = "tissue -> region -> macro_region.",
                  default = file.path(proj_scripts, "clock_cv", "region_map.csv"))
p <- add_argument(p, "--models", help = "Random-effect structures: granular,nested.", default = "granular")
p <- add_argument(p, "--spline_df", help = "df of ns(age).", default = 4L)
p <- add_argument(p, "--mk_break", help = "Age splitting the two Mann-Kendall segments.", default = 50)
p <- add_argument(p, "--cell_props", help = "Optional CSV: sample_id + one column per cell type (proportions); adds them as fixed effects (all but the first type).", default = NA)
p <- add_argument(p, "--n_genes", help = "Random subset of genes (pilot).", type = "integer", default = NA)
p <- add_argument(p, "--seed", help = "Seed for --n_genes.", default = 1L)
p <- add_argument(p, "--chunk", help = "Chunk index (1-based).", type = "integer", default = NA)
p <- add_argument(p, "--n_chunks", help = "Number of chunks.", type = "integer", default = NA)
p <- add_argument(p, "--cores", help = "Cores.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/age_trend")
a <- parse_args(p)

t0 <- Sys.time()
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
models <- strsplit(a$models, ",")[[1]]
stopifnot(all(models %in% c("granular", "nested")))
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
tag <- sprintf("rep%d_fold%d%s", a$rep, a$fold,
               if (!is.na(a$chunk)) sprintf("_chunk%03d", a$chunk) else "")

# ---- the fold's clock and its training samples ------------------------------
clk <- readRDS(file.path(a$clock_dir, sprintf("rep%d", a$rep), sprintf("fold%d", a$fold), "clock.rds"))
ca <- clk$args
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, a$region_map)
if (!"macro_region" %in% names(s)) stop("No macro_region in ", a$region_map, " (run make_region_map.R)")
s <- s[match(clk$train_samples, s$sample_id), ]
stopifnot(identical(s$sample_id, clk$train_samples))

# ---- expression: exactly the clock input --------------------------------------
cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
x <- log2(counts[clk$genes, s$sample_id] + 1)
rm(counts); invisible(gc())
x <- qn_apply(x, clk$qn_target)
x <- sva_apply(clk$sva, x)
msg(sprintf("fold rep%d/fold%d: %d genes x %d training samples, %d individuals, %d SVs projected out",
            a$rep, a$fold, nrow(x), ncol(x), length(unique(s$individualID)), clk$sva$n_sv))

# ---- genes of this run ------------------------------------------------------------
genes <- rownames(x)
if (!is.na(a$n_genes)) { set.seed(a$seed); genes <- sort(sample(genes, a$n_genes)) }
if (!is.na(a$chunk)) {
        idx <- split(seq_along(genes), cut(seq_along(genes), a$n_chunks, labels = FALSE))[[a$chunk]]
        genes <- genes[idx]
}
x <- x[genes, , drop = FALSE]

# ---- model data: one row per training sample -------------------------------------
# age_c = (age - 50) / 10: age in decades from 50. Fixed constants, not this fold's
# mean / SD (training ages: mean ~58, SD ~15), so that slopes are "per 10 years" in
# every fold, in fold 0 and per region, and stay comparable (later also as gene
# weights). Centring only helps the fit (intercept and region intercepts at 50 instead
# of an extrapolation to age 0, less intercept-slope correlation); the LRT, the slope's
# t / p and BIC are the same for any centre / scale (unstructured random-effect
# covariance). Region intercept variances and their correlation with the region slopes
# refer to age 50.
d <- data.frame(age = s$age, age_c = (s$age - 50) / 10, sex = factor(s$sex),
                batch = factor(s$substudy_batch), individual = factor(s$individualID),
                region = factor(s$region), macro_region = factor(s$macro_region))
cell_terms <- character(0)
if (!is.na(a$cell_props)) {
        cp <- fread(a$cell_props)
        m <- match(s$sample_id, cp$sample_id)
        if (anyNA(m)) stop(sum(is.na(m)), " training samples without cell proportions")
        cell_terms <- make.names(setdiff(names(cp), "sample_id"))[-1]  # first type = reference
        names(cp) <- make.names(names(cp))
        d <- cbind(d, as.data.frame(cp[m, ..cell_terms]))
}
ok <- complete.cases(d)
if (!all(ok)) msg("dropping ", sum(!ok), " samples with missing covariates")
d <- droplevels(d[ok, ]); x <- x[, ok, drop = FALSE]
covs <- paste(c("sex", if (nlevels(d$batch) > 1) "batch", cell_terms), collapse = " + ")
msg(sprintf("%d samples; regions %d, macro regions %d, batches %d; fixed covariates: %s",
            nrow(d), nlevels(d$region), nlevels(d$macro_region), nlevels(d$batch), covs))

# Fixed spline basis (same knots for every gene); curve evaluated on a grid of
# training ages for the non-monotonicity score.
B <- ns(d$age, df = a$spline_df)
colnames(B) <- paste0("ns", seq_len(ncol(B)))
d <- cbind(d, B)
spl <- paste(colnames(B), collapse = " + ")
grid_age <- seq(quantile(d$age, 0.025), quantile(d$age, 0.975), length.out = 100)
B_grid <- predict(B, grid_age)
# The basis (knots) and the age distribution, to rebuild the curves later.
saveRDS(list(basis = B[0, , drop = FALSE], knots = attr(B, "knots"), boundary = attr(B, "Boundary.knots"),
             age_quantiles = quantile(tapply(d$age, d$individual, mean), seq(0, 1, 0.01))),
        file.path(a$out, sprintf("spline_basis_%s.rds", tag)))

re <- list(granular = "(1 | individual) + (1 + age_c | region)",
           nested = "(1 | individual) + (1 + age_c | macro_region) + (1 | macro_region:region)")
ctrl <- lmerControl(calc.derivs = FALSE)

# Fits a model, recording convergence warnings.
fit_lmer <- function(f, dd) {
        w <- character(0)
        m <- withCallingHandlers(suppressMessages(lmer(f, data = dd, REML = FALSE, control = ctrl)),
                                 warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
        list(m = m, warn = length(w) > 0)
}
vc_get <- function(m, grp, var1, var2 = NA) {
        v <- as.data.frame(VarCorr(m))
        i <- v$grp == grp & v$var1 == var1 & (if (is.na(var2)) is.na(v$var2) else v$var2 %in% var2)
        if (any(i)) v$vcov[i][1] else NA_real_
}

# Mann-Kendall per segment on per-individual mean residuals.
f_mk <- as.formula(paste("y ~", covs, "+ region"))
mk <- function(age, r) {
        if (length(r) < 10) return(c(tau = NA, p = NA))
        ct <- suppressWarnings(cor.test(age, r, method = "kendall", exact = FALSE))
        c(tau = unname(ct$estimate), p = ct$p.value)
}

one_gene <- function(g) {
        dd <- d; dd$y <- as.numeric(x[g, ])
        out <- list(gene = g, mean_expr = mean(dd$y), sd_expr = sd(dd$y))
        # Mann-Kendall
        r <- residuals(lm(f_mk, data = dd))
        ri <- tapply(r, dd$individual, mean); ai <- tapply(dd$age, dd$individual, mean)
        lo <- ai < a$mk_break
        mk_all <- mk(ai, ri); mk_lo <- mk(ai[lo], ri[lo]); mk_hi <- mk(ai[!lo], ri[!lo])
        out[c("mk_tau", "mk_p", "mk_tau_lo", "mk_p_lo", "mk_tau_hi", "mk_p_hi")] <-
                as.list(c(mk_all, mk_lo, mk_hi))
        regs <- NULL
        for (mo in models) {
                f0 <- as.formula(paste("y ~", covs, "+", re[[mo]]))
                fl <- as.formula(paste("y ~ age_c +", covs, "+", re[[mo]]))
                fs <- as.formula(paste("y ~", spl, "+", covs, "+", re[[mo]]))
                tt <- system.time({
                        r0 <- tryCatch(fit_lmer(f0, dd), error = function(e) NULL)
                        rl <- tryCatch(fit_lmer(fl, dd), error = function(e) NULL)
                        rs <- tryCatch(fit_lmer(fs, dd), error = function(e) NULL)
                })[["elapsed"]]
                pre <- paste0(substr(mo, 1, 1), "_")
                res <- list(error = is.null(r0) || is.null(rl) || is.null(rs), secs = tt)
                if (!res$error) {
                        m0 <- r0$m; ml <- rl$m; ms <- rs$m
                        cf <- summary(ml)$coefficients
                        lr_age <- 2 * (as.numeric(logLik(ms)) - as.numeric(logLik(m0)))
                        lr_nl <- 2 * (as.numeric(logLik(ms)) - as.numeric(logLik(ml)))
                        res <- c(res, list(
                                slope = cf["age_c", 1], slope_se = cf["age_c", 2], slope_t = cf["age_c", 3],
                                p_slope = 2 * pnorm(-abs(cf["age_c", 3])),
                                lrt_age = lr_age, p_age = pchisq(lr_age, a$spline_df, lower.tail = FALSE),
                                lrt_nonlin = lr_nl, p_nonlin = pchisq(lr_nl, a$spline_df - 1, lower.tail = FALSE),
                                bic_spline = BIC(ms), bic_linear = BIC(ml), bic_null = BIC(m0),
                                singular_spline = isSingular(ms), singular_linear = isSingular(ml),
                                warn = r0$warn || rl$warn || rs$warn,
                                v_ind = vc_get(ms, "individual", "(Intercept)"),
                                v_resid = sigma(ms)^2))
                        if (mo == "granular") {
                                res$v_reg_int <- vc_get(ms, "region", "(Intercept)")
                                res$v_reg_slope <- vc_get(ms, "region", "age_c")
                                res$v_reg_slope_lin <- vc_get(ml, "region", "age_c")
                                # spline curve shape (fixed part)
                                b <- fixef(ms)[colnames(B)]
                                curve <- as.numeric(B_grid %*% b)
                                dc <- diff(curve)
                                up <- sum(dc[dc > 0]); down <- -sum(dc[dc < 0])
                                res$nonmono_score <- if (max(up, down) > 0) min(up, down) / max(up, down) else 0
                                res$curve_range <- diff(range(curve))
                                res$age_extremum <- grid_age[if (up >= down) which.min(curve) else which.max(curve)]
                                # spline coefficients + covariance (fixed part), so the curve, its
                                # derivative and their SEs can be recomputed afterwards on any age
                                # grid (04_trend_shape.R; basis saved in spline_basis_<tag>.rds)
                                vb <- as.matrix(vcov(ms))[colnames(B), colnames(B)]
                                for (k in seq_along(b)) res[[paste0("b", k)]] <- unname(b[k])
                                for (k in seq_along(b)) for (l in k:length(b))
                                        res[[sprintf("v%d%d", k, l)]] <- vb[k, l]
                                # per-region linear slopes (fixed + BLUP)
                                rr <- ranef(ml)$region
                                regs <- data.frame(gene = g, region = rownames(rr),
                                                   slope = cf["age_c", 1] + rr[, "age_c"])
                        } else {
                                res$v_macro_int <- vc_get(ms, "macro_region", "(Intercept)")
                                res$v_macro_slope <- vc_get(ms, "macro_region", "age_c")
                                res$v_reg_int <- vc_get(ms, "macro_region:region", "(Intercept)")
                        }
                }
                names(res) <- paste0(pre, names(res))
                out <- c(out, res)
        }
        list(gene = as.data.frame(out, stringsAsFactors = FALSE), regions = regs)
}

msg(sprintf("fitting %d genes x %d model(s) on %d cores", length(genes), length(models), a$cores))
res <- mclapply(genes, function(g) tryCatch(one_gene(g), error = function(e) {
        list(gene = data.frame(gene = g, fatal = conditionMessage(e)), regions = NULL)
}), mc.cores = a$cores, mc.preschedule = FALSE)
tab <- rbindlist(lapply(res, `[[`, "gene"), fill = TRUE)
regs <- rbindlist(lapply(res, `[[`, "regions"), fill = TRUE)
fwrite(tab, file.path(a$out, sprintf("age_trend_%s.tsv.gz", tag)), sep = "\t")
if (nrow(regs)) fwrite(regs, file.path(a$out, sprintf("region_slopes_%s.tsv.gz", tag)), sep = "\t")

# run record
writeLines(c(sprintf("date: %s", format(Sys.time())),
             sprintf("args: %s", { aa <- a[setdiff(names(a), c("", "help", "opts"))]
                     paste(names(aa), sapply(aa, paste, collapse = ","), sep = "=", collapse = " ") }),
             sprintf("samples: %d, individuals: %d, genes: %d", nrow(d), nlevels(d$individual), length(genes)),
             sprintf("fixed covariates: %s", covs),
             sprintf("regions (n samples): %s", paste(names(table(d$region)), table(d$region), sep = "=", collapse = ", ")),
             sprintf("macro regions (n samples): %s", paste(names(table(d$macro_region)), table(d$macro_region), sep = "=", collapse = ", ")),
             sprintf("elapsed: %s", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))),
           file.path(a$out, sprintf("run_info_%s.txt", tag)))
msg("done in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
