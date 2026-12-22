################################################################################
# Age-trend arm: plots of the expression-vs-age trend of selected genes, to   #
# see what the calls (02_age_trend_calls.R) look like in the data.            #
#                                                                              #
# Data = the fold's clock input, rebuilt exactly as in 01_age_trend.R (default#
# fold 0 = all controls). Per gene, the granular spline model of 01 is refit: #
#   y ~ ns(age, df) + sex + substudy_batch [+ cells] + (1 | individual)        #
#       + (1 + age_c | region)                                                 #
# Points = partial residuals, y minus the fitted covariate effects and minus  #
# the region intercept / slope BLUPs (what is left: intercept + age curve +   #
# individual + noise), averaged per individual, coloured by cohort. Line =    #
# the fixed-effect spline curve with its pointwise 95% band (spline part      #
# only); grey dashed = loess of the points; dotted verticals = core ages used #
# by the shape rule.                                                           #
#                                                                              #
# Gene panels (one page each, --n per page, ranked within each call):         #
#   up, down          : smallest spline LRT p                                  #
#   non_monotonic     : strongest weaker phase, min(z_max, -z_min)            #
#   unclear           : smallest spline LRT p                                  #
#   old_rule_nonmono  : (--old_calls) genes the first rule (slope_mk) called  #
#                       non-monotonic that the shape rule calls up / down     #
#                                                                              #
# Usage (from the project root; env r-4.3.1; needs ~64 GB for the counts):    #
#   Rscript scripts/age_trend/04_plot_trends.R --dir results/age_trend/clock_v6/granular \
#       --old_calls results/age_trend/granular/calls_full.tsv.gz --n 12        #
################################################################################
suppressPackageStartupMessages({
        library(argparser); library(data.table); library(lme4); library(splines)
        library(ggplot2); library(patchwork)
})
proj_scripts <- file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..")
source(file.path(proj_scripts, "clock_cv", "cv_utils.R"))

p <- arg_parser("Plot age trends of top genes per call")
p <- add_argument(p, "--dir", help = "01 / 02 output directory (calls_full.tsv.gz, spline_basis_*.rds)", default = "results/age_trend/clock_v6/granular")
p <- add_argument(p, "--clock_dir", help = "cross-fitting run", default = "results/clock_cv_v6")
p <- add_argument(p, "--rep", help = "repeat", default = 1L); p <- add_argument(p, "--fold", help = "fold (0 = all controls)", default = 0L)
p <- add_argument(p, "--region_map", help = "tissue -> region map", default = file.path(proj_scripts, "clock_cv", "region_map.csv"))
p <- add_argument(p, "--cell_props", help = "same as for the 01 run being plotted", default = NA)
p <- add_argument(p, "--old_calls", help = "calls_full of the first rule (optional)", default = NA)
p <- add_argument(p, "--symbols", help = "gene -> symbol table (gene, symbol)", default = "results/age_trend/clock_v6/granular_cell/gene_celltype_profile.tsv.gz")
p <- add_argument(p, "--genes", help = "extra comma-separated genes to plot (own page)", default = NA)
p <- add_argument(p, "--page", help = "name of the --genes page", default = "selected")
p <- add_argument(p, "--only_genes", help = "plot only the --genes page", flag = TRUE)
p <- add_argument(p, "--n", help = "genes per page", default = 12L)
p <- add_argument(p, "--spline_df", help = "df of ns(age), as in 01", default = 4L)
p <- add_argument(p, "--cores", help = "cores", default = 1L)
p <- add_argument(p, "--out", help = "plot directory (default <dir>/plots)", default = NA)
a <- parse_args(p)
out <- if (is.na(a$out)) file.path(a$dir, "plots") else a$out
dir.create(out, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))

# ---- gene selection -----------------------------------------------------------------
cl <- fread(file.path(a$dir, "calls_full.tsv.gz"))
sym <- if (file.exists(a$symbols)) fread(a$symbols, select = c("gene", "symbol")) else data.table(gene = character(), symbol = character())
cl[, symbol := sym$symbol[match(gene, sym$gene)]]
cl[is.na(symbol) | symbol == "", symbol := gene]
top <- function(x, by) head(x[order(by)], a$n)$gene
pages <- list(
        up = top(cl[call == "up"], cl[call == "up", g_p_age]),
        down = top(cl[call == "down"], cl[call == "down", g_p_age]),
        non_monotonic = top(cl[call == "non_monotonic"], -cl[call == "non_monotonic", pmin(z_max, -z_min)]),
        unclear = top(cl[call == "unclear"], cl[call == "unclear", g_p_age]))
if (!is.na(a$old_calls)) {
        old <- fread(a$old_calls, select = c("gene", "call"))
        x <- merge(cl, old[, .(gene, call_old = call)], by = "gene")[call_old == "non_monotonic" & call %in% c("up", "down")]
        pages$old_rule_nonmono <- top(x, x$g_p_age)
}
if (a$only_genes) pages <- list()
if (!is.na(a$genes)) pages[[a$page]] <- strsplit(a$genes, ",")[[1]]
pages <- pages[lengths(pages) > 0]
genes <- unique(unlist(pages))
msg(length(genes), " genes on ", length(pages), " pages")

# ---- the fold's data, as in 01_age_trend.R --------------------------------------------
clk <- readRDS(file.path(a$clock_dir, sprintf("rep%d", a$rep), sprintf("fold%d", a$fold), "clock.rds"))
ca <- clk$args
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, a$region_map)
s <- s[match(clk$train_samples, s$sample_id), ]
cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
x <- log2(counts[clk$genes, s$sample_id] + 1); rm(counts); invisible(gc())
x <- sva_apply(clk$sva, qn_apply(x, clk$qn_target))[genes, , drop = FALSE]
d <- data.frame(age = s$age, age_c = (s$age - 50) / 10, sex = factor(s$sex),
                batch = factor(s$substudy_batch), individual = factor(s$individualID),
                region = factor(s$region), cohort = s$substudy)
cell_terms <- character(0)
if (!is.na(a$cell_props)) {
        cp <- fread(a$cell_props); names(cp) <- make.names(names(cp))
        cell_terms <- setdiff(names(cp), "sample_id")[-1]
        d <- cbind(d, as.data.frame(cp[match(s$sample_id, cp$sample_id), ..cell_terms]))
}
B <- ns(d$age, df = a$spline_df); colnames(B) <- paste0("ns", seq_len(ncol(B)))
d <- cbind(d, B)
covs <- c("sex", if (nlevels(d$batch) > 1) "batch", cell_terms)
f <- as.formula(paste("y ~", paste(colnames(B), collapse = " + "), "+", paste(covs, collapse = " + "),
                      "+ (1 | individual) + (1 + age_c | region)"))
bs_f <- file.path(a$dir, sprintf("spline_basis_rep%d_fold%d.rds", a$rep, a$fold))
core <- if (file.exists(bs_f)) { q <- readRDS(bs_f)$age_quantiles; unname(q[c("5%", "95%")]) } else NULL
grid <- seq(min(d$age), max(d$age), length.out = 200); Bg <- predict(B, grid)

one_panel <- function(g) {
        dd <- d; dd$y <- as.numeric(x[g, ])
        m <- suppressWarnings(suppressMessages(lmer(f, data = dd, REML = FALSE, control = lmerControl(calc.derivs = FALSE))))
        fe <- fixef(m); X <- model.matrix(m)
        cov_cols <- setdiff(colnames(X), c("(Intercept)", colnames(B)))
        re <- ranef(m)$region
        pr <- dd$y - as.numeric(X[, cov_cols, drop = FALSE] %*% fe[cov_cols]) -
                re[as.character(dd$region), "(Intercept)"] - re[as.character(dd$region), "age_c"] * dd$age_c
        pts <- data.table(individual = dd$individual, age = dd$age, pr = pr, cohort = dd$cohort)[
                , .(age = mean(age), pr = mean(pr), cohort = cohort[1]), by = individual]
        b <- fe[colnames(B)]; V <- as.matrix(vcov(m))[colnames(B), colnames(B)]
        cur <- data.table(age = grid, fit = fe[["(Intercept)"]] + as.numeric(Bg %*% b),
                          se = sqrt(rowSums((Bg %*% V) * Bg)))
        r <- cl[gene == g]
        sub <- if (nrow(r)) sprintf("%s | FDR %.1e | slope %+.3f/10y\nz %+.1f / %+.1f | rise %.2f, fall %.2f",
                                    r$call, r$fdr, r$g_slope, r$z_max, r$z_min, r$rise, r$fall) else ""
        ggplot(pts, aes(age, pr)) +
                geom_point(aes(colour = cohort), size = 0.5, alpha = 0.45) +
                geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "grey30", linetype = "dashed", linewidth = 0.5) +
                geom_ribbon(data = cur, aes(age, ymin = fit - 1.96 * se, ymax = fit + 1.96 * se), inherit.aes = FALSE,
                            fill = "firebrick", alpha = 0.25) +
                geom_line(data = cur, aes(age, fit), inherit.aes = FALSE, colour = "firebrick", linewidth = 0.9) +
                { if (!is.null(core)) geom_vline(xintercept = core, linetype = "dotted", colour = "grey50") } +
                coord_cartesian(ylim = quantile(pts$pr, c(0.005, 0.995))) +
                labs(title = if (nrow(r)) r$symbol else g, subtitle = sub, x = "age (years)",
                     y = "log2 expr (partial residual)", colour = NULL) +
                theme_bw(base_size = 8) + theme(plot.subtitle = element_text(size = 6.5))
}

for (pg in names(pages)) {
        msg("page ", pg, ": ", length(pages[[pg]]), " genes")
        pl <- parallel::mclapply(pages[[pg]], function(g) tryCatch(one_panel(g), error = function(e) NULL),
                                 mc.cores = a$cores)
        pl <- Filter(Negate(is.null), pl)
        if (!length(pl)) next
        # theme per panel ('&' on patchwork objects fails with this ggplot2 / patchwork pair)
        pl <- lapply(pl, function(q) q + theme(legend.position = "bottom") +
                             guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1), nrow = 1)))
        w <- wrap_plots(pl, ncol = 4) + plot_layout(guides = "collect") +
                plot_annotation(title = sprintf("%s: top %d (%s, rep %d fold %d)", pg, length(pl), basename(a$dir), a$rep, a$fold),
                                theme = theme(legend.position = "bottom"))
        nr <- ceiling(length(pl) / 4)
        ggsave(file.path(out, sprintf("trends_%s.pdf", pg)), w, width = 13, height = 3 * nr + 1)
        ggsave(file.path(out, sprintf("trends_%s.png", pg)), w, width = 13, height = 3 * nr + 1, dpi = 110)
}
msg("plots in ", out)
