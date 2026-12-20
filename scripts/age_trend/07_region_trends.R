################################################################################
# Aim 5, age-trend arm: per-region linear age trends WITHOUT shrinkage, for    #
# the up / down genes of the final calls (06). Complements the per-region      #
# slopes of 01 (region_slopes_*.tsv.gz), which are fixed slope + BLUP of the  #
# random slope (1 + age_c | region) and therefore shrunk toward the pooled    #
# slope (strongly in small regions).                                           #
#                                                                              #
# Input = exactly the clock's input for one fold, as in 01 (training samples, #
# gene filter, log2(x + 1), quantile normalisation, SVs projected out).        #
# Regions with < --min_n training samples are dropped (default 100).          #
#                                                                              #
# Per gene (ML fits, lme4; age_c = (age - 50) / 10, slopes per 10 years):     #
#   joint (primary): y ~ region + region:age_c + covs + (1 | individual)      #
#       one fixed slope per region: same data, covariates and individual       #
#       effect as the granular model, the only change is fixed instead of      #
#       random region slopes (no shrinkage).                                   #
#       Heterogeneity: LRT vs y ~ region + age_c + covs + (1 | individual)    #
#       (one common slope; df = n regions - 1).                               #
#   separate (check): each region on its own: y ~ age_c + covs_r              #
#       (+ (1 | individual) if an individual has > 1 sample in the region);    #
#       covariate effects also region-specific.                                #
#   covs = sex + substudy_batch [+ cell proportions]; covs_r = the same, minus #
#   factors with one level in the region.                                      #
# --max_age: optional upper age limit (e.g. 70: GTEx has no donor > 70, so    #
#   all regions then cover the same age window; slopes of non-linear genes    #
#   otherwise differ between regions partly because the age windows differ).  #
#                                                                              #
# Outputs (--out, tag = rep<r>_fold<k>[_maxage<a>]):                           #
#   region_trends_<tag>.tsv.gz  gene x region: n, slope / se / p (joint and   #
#       separate), shrunk slope from 01, pooled slope and call from 06        #
#   region_het_<tag>.tsv.gz     per gene: common slope, heterogeneity LRT,    #
#       n regions with a confident opposite slope                              #
#   summary_<tag>.txt, run_info_<tag>.txt                                      #
#                                                                              #
# Usage (project root, env r-4.3.1):                                          #
#   Rscript scripts/age_trend/07_region_trends.R --dir results/age_trend/clock_v5/granular --cores 32 #
#   ... --max_age 70                                                           #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(lme4)
        library(parallel)
})
proj_scripts <- file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..")
source(file.path(proj_scripts, "clock_cv", "cv_utils.R"))

p <- arg_parser("Per-region age trends without shrinkage for the up / down genes.")
p <- add_argument(p, "--dir", help = "Age-trend run (01 / 06 outputs).", default = "results/age_trend/clock_v5/granular")
p <- add_argument(p, "--clock_dir", help = "Cross-fitting run.", default = "results/clock_cv_v5")
p <- add_argument(p, "--rep", help = "Repeat.", default = 1L)
p <- add_argument(p, "--fold", help = "Fold (0 = final model, all controls).", default = 0L)
p <- add_argument(p, "--region_map", help = "tissue -> region -> macro_region.",
                  default = file.path(proj_scripts, "clock_cv", "region_map.csv"))
p <- add_argument(p, "--calls", help = "Final calls to include (call_final).", default = "up,down")
p <- add_argument(p, "--min_n", help = "Minimum training samples per region.", default = 100L)
p <- add_argument(p, "--max_age", help = "Optional upper age limit.", type = "numeric", default = NA)
p <- add_argument(p, "--cell_props", help = "Optional CSV: sample_id + cell proportions (as in 01).", default = NA)
p <- add_argument(p, "--fdr", help = "FDR for the summary (BH within region / over genes).", default = 0.05)
p <- add_argument(p, "--n_genes", help = "Random subset of genes (test).", type = "integer", default = NA)
p <- add_argument(p, "--seed", help = "Seed for --n_genes.", default = 1L)
p <- add_argument(p, "--cores", help = "Cores.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory (default <dir>/region_trends).", default = NA)
a <- parse_args(p)

t0 <- Sys.time()
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
if (is.na(a$out)) a$out <- file.path(a$dir, "region_trends")
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
tag <- sprintf("rep%d_fold%d%s%s", a$rep, a$fold,
               if (!is.na(a$max_age)) sprintf("_maxage%g", a$max_age) else "",
               if (!is.na(a$n_genes)) sprintf("_test%d", a$n_genes) else "")

# ---- genes: up / down final calls of this fold ----------------------------------
calls_f <- file.path(a$dir, "calls_final_by_fold.tsv.gz")
cl <- fread(calls_f)
cl <- cl[rep == a$rep & fold == a$fold]
if (!nrow(cl)) stop("No calls for rep ", a$rep, " fold ", a$fold, " in ", calls_f)
keep_calls <- strsplit(a$calls, ",")[[1]]
cl <- cl[call_final %in% keep_calls, .(gene, call_final, pooled_slope = g_slope, pooled_p = g_p_slope)]
shr_f <- file.path(a$dir, sprintf("region_slopes_rep%d_fold%d.tsv.gz", a$rep, a$fold))
shr <- if (file.exists(shr_f)) fread(shr_f)[, .(gene, region, slope_shrunk = slope)] else NULL

# ---- the fold's clock input (as in 01) ----------------------------------------
clk <- readRDS(file.path(a$clock_dir, sprintf("rep%d", a$rep), sprintf("fold%d", a$fold), "clock.rds"))
ca <- clk$args
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, a$region_map)
s <- s[match(clk$train_samples, s$sample_id), ]
stopifnot(identical(s$sample_id, clk$train_samples))
genes <- intersect(cl$gene, clk$genes)
if (length(genes) < nrow(cl)) msg(nrow(cl) - length(genes), " called genes not in the clock gene set (dropped)")
if (!is.na(a$n_genes)) { set.seed(a$seed); genes <- sort(sample(genes, a$n_genes)) }

cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
x <- log2(counts[clk$genes, s$sample_id] + 1)
rm(counts); invisible(gc())
x <- qn_apply(x, clk$qn_target)        # QN / SVA on all clock genes, as in 01
x <- sva_apply(clk$sva, x)
x <- x[genes, , drop = FALSE]

d <- data.frame(age = s$age, age_c = (s$age - 50) / 10, sex = factor(s$sex),
                batch = factor(s$substudy_batch), individual = factor(s$individualID),
                region = s$region, stringsAsFactors = FALSE)
cell_terms <- character(0)
if (!is.na(a$cell_props)) {
        cp <- fread(a$cell_props)
        m <- match(s$sample_id, cp$sample_id)
        if (anyNA(m)) stop(sum(is.na(m)), " training samples without cell proportions")
        cell_terms <- make.names(setdiff(names(cp), "sample_id"))[-1]
        names(cp) <- make.names(names(cp))
        d <- cbind(d, as.data.frame(cp[m, ..cell_terms]))
}
ok <- complete.cases(d)
if (!is.na(a$max_age)) ok <- ok & d$age <= a$max_age
n_reg_all <- table(d$region[ok])
big <- names(n_reg_all)[n_reg_all >= a$min_n]
ok <- ok & d$region %in% big
msg(sprintf("dropped: %d samples (missing covariates, age > max_age, or regions < %d samples: %s)",
            sum(!ok), a$min_n, paste(setdiff(names(n_reg_all), big), collapse = ", ")))
d <- d[ok, ]; x <- x[, ok, drop = FALSE]
d$region <- factor(d$region); d <- droplevels(d)
regions <- levels(d$region)
covs <- c("sex", if (nlevels(d$batch) > 1) "batch", cell_terms)
msg(sprintf("%d genes; %d samples, %d individuals; %d regions; covariates: %s",
            length(genes), nrow(d), nlevels(d$individual), length(regions), paste(covs, collapse = " + ")))

reg_info <- rbindlist(lapply(regions, function(r) {
        dr <- d[d$region == r, ]
        data.table(region = r, n = nrow(dr), n_indiv = length(unique(dr$individual)),
                   age_min = min(dr$age), age_max = max(dr$age), n_batches = length(unique(dr$batch)))
}))

# ---- models ----------------------------------------------------------------------
ctrl <- lmerControl(calc.derivs = FALSE)
fit_lmer <- function(f, dd) {
        w <- character(0)
        m <- withCallingHandlers(suppressMessages(lmer(f, data = dd, REML = FALSE, control = ctrl)),
                                 warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
        list(m = m, warn = length(w) > 0)
}
cv <- paste(covs, collapse = " + ")
f_joint <- as.formula(paste("y ~ region + region:age_c +", cv, "+ (1 | individual)"))
f_common <- as.formula(paste("y ~ region + age_c +", cv, "+ (1 | individual)"))
slope_terms <- paste0("region", regions, ":age_c")

# per-region design for the separate fits (fixed for all genes)
sep_design <- lapply(regions, function(r) {
        idx <- which(d$region == r)
        dr <- droplevels(d[idx, ])
        cr <- covs[sapply(covs, function(v) !is.factor(dr[[v]]) || nlevels(dr[[v]]) > 1)]
        rhs <- paste(c("age_c", cr), collapse = " + ")
        dup <- any(duplicated(dr$individual))
        list(idx = idx, dr = dr, dup = dup,
             f = as.formula(paste("y ~", rhs, if (dup) "+ (1 | individual)" else "")))
})
names(sep_design) <- regions

one_gene <- function(g) {
        dd <- d; dd$y <- as.numeric(x[g, ])
        rj <- fit_lmer(f_joint, dd); rc <- fit_lmer(f_common, dd)
        cf <- summary(rj$m)$coefficients
        lr <- 2 * (as.numeric(logLik(rj$m)) - as.numeric(logLik(rc$m)))
        dfh <- attr(logLik(rj$m), "df") - attr(logLik(rc$m), "df")
        ccf <- summary(rc$m)$coefficients
        het <- data.table(gene = g, common_slope = ccf["age_c", 1], common_se = ccf["age_c", 2],
                          lrt_het = lr, df_het = dfh, p_het = pchisq(lr, dfh, lower.tail = FALSE),
                          warn = rj$warn || rc$warn, singular = isSingular(rj$m))
        st <- intersect(slope_terms, rownames(cf))
        jt <- data.table(gene = g, region = sub("^region(.*):age_c$", "\\1", st),
                         slope = cf[st, 1], se = cf[st, 2], p = 2 * pnorm(-abs(cf[st, 3])))
        sp <- rbindlist(lapply(regions, function(r) {
                sd_ <- sep_design[[r]]; dr <- sd_$dr; dr$y <- dd$y[sd_$idx]
                if (sd_$dup) {
                        m <- fit_lmer(sd_$f, dr)$m; c2 <- summary(m)$coefficients
                        data.table(region = r, slope_sep = c2["age_c", 1], se_sep = c2["age_c", 2],
                                   p_sep = 2 * pnorm(-abs(c2["age_c", 3])))
                } else {
                        c2 <- summary(lm(sd_$f, data = dr))$coefficients
                        data.table(region = r, slope_sep = c2["age_c", 1], se_sep = c2["age_c", 2],
                                   p_sep = c2["age_c", 4])
                }
        }))
        list(het = het, reg = merge(jt, sp, by = "region", all = TRUE)[, gene := g])
}

msg(sprintf("fitting %d genes on %d cores", length(genes), a$cores))
res <- mclapply(genes, function(g) tryCatch(one_gene(g), error = function(e) {
        list(het = data.table(gene = g, fatal = conditionMessage(e)), reg = NULL)
}), mc.cores = a$cores, mc.preschedule = FALSE)
het <- rbindlist(lapply(res, `[[`, "het"), fill = TRUE)
reg <- rbindlist(lapply(res, `[[`, "reg"), fill = TRUE)
if ("fatal" %in% names(het)) msg(sum(!is.na(het$fatal)), " genes failed")

# ---- annotate ------------------------------------------------------------------------
reg <- merge(reg, cl, by = "gene")
if (!is.null(shr)) reg <- merge(reg, shr, by = c("gene", "region"), all.x = TRUE)
reg <- merge(reg, reg_info[, .(region, n, n_indiv, age_min, age_max)], by = "region")
reg[, fdr := p.adjust(p, "BH"), by = region]
reg[, fdr_sep := p.adjust(p_sep, "BH"), by = region]
reg[, opposite := sign(slope) != sign(pooled_slope)]
reg[, opposite_conf := opposite & fdr < a$fdr]
reg[, same_conf := !opposite & fdr < a$fdr]
het[, fdr_het := p.adjust(p_het, "BH")]
het <- merge(het, reg[, .(n_regions = .N, n_opposite = sum(opposite), n_opposite_conf = sum(opposite_conf),
                         n_same_conf = sum(same_conf)), by = gene], by = "gene", all.x = TRUE)
het <- merge(cl, het, by = "gene")
setcolorder(reg, c("gene", "call_final", "region", "n", "n_indiv", "age_min", "age_max",
                   "pooled_slope", "slope", "se", "p", "fdr", "slope_sep", "se_sep", "p_sep", "fdr_sep"))
setorder(reg, gene, region)
fwrite(reg, file.path(a$out, sprintf("region_trends_%s.tsv.gz", tag)), sep = "\t")
fwrite(het, file.path(a$out, sprintf("region_het_%s.tsv.gz", tag)), sep = "\t")

# ---- summary ----------------------------------------------------------------------------
sm <- reg[, .(n = n[1], n_indiv = n_indiv[1], ages = sprintf("%.0f-%.0f", age_min[1], age_max[1]),
              median_se = signif(median(se), 2),
              r_joint_sep = round(cor(slope, slope_sep, use = "complete.obs"), 3),
              r_unshrunk_shrunk = if (!is.null(shr)) round(cor(slope, slope_shrunk, use = "complete.obs"), 3) else NA_real_,
              sd_ratio_shrunk_unshrunk = if (!is.null(shr)) round(sd(slope_shrunk, na.rm = TRUE) / sd(slope), 2) else NA_real_,
              opp_shrunk = if (!is.null(shr)) round(mean(sign(slope_shrunk) != sign(pooled_slope), na.rm = TRUE), 3) else NA_real_,
              opp_unshrunk = round(mean(opposite), 3),
              opp_conf = round(mean(opposite_conf), 4),
              same_conf = round(mean(same_conf), 3),
              opp_sep = round(mean(sign(slope_sep) != sign(pooled_slope)), 3),
              opp_conf_sep = round(mean(sign(slope_sep) != sign(pooled_slope) & fdr_sep < a$fdr), 4)),
          by = region][order(-n)]
sink(file.path(a$out, sprintf("summary_%s.txt", tag)))
cat(sprintf("Per-region age trends without shrinkage (%s): %d genes (%s), %d regions with >= %d samples%s\n",
            format(Sys.time(), "%Y-%m-%d"), length(genes), a$calls, length(regions), a$min_n,
            if (!is.na(a$max_age)) sprintf(", ages <= %g", a$max_age) else ""))
cat("Slopes per 10 years. opp_* = share of genes whose region slope has the opposite sign to the pooled\n",
    "slope (granular fixed slope of 01); _conf = also FDR < ", a$fdr, " (BH within region); same_conf = same\n",
    "sign and FDR < ", a$fdr, ". _sep = separate per-region fits; shrunk = 01's fixed + BLUP slopes.\n\n", sep = "")
print(sm, row.names = FALSE)
cat(sprintf("\nHeterogeneity (joint vs common slope, LRT df %d): FDR < %g in %d / %d genes (%.1f%%)\n",
            length(regions) - 1, a$fdr, sum(het$fdr_het < a$fdr, na.rm = TRUE), nrow(het),
            100 * mean(het$fdr_het < a$fdr, na.rm = TRUE)))
cat("Genes by number of regions with a confident opposite slope (FDR <", a$fdr, "):\n")
print(table(n_opposite_conf = het$n_opposite_conf, useNA = "ifany"))
cat("Genes by number of regions with an opposite-sign slope (any p):\n")
print(table(cut(het$n_opposite, c(-1, 0, 1, 2, 4, 100), labels = c("0", "1", "2", "3-4", "5+"))))
cat(sprintf("\nFits with warnings: %d genes; singular: %d\n", sum(het$warn, na.rm = TRUE), sum(het$singular, na.rm = TRUE)))
sink()

writeLines(c(sprintf("date: %s", format(Sys.time())),
             sprintf("args: %s", { aa <- a[setdiff(names(a), c("", "help", "opts"))]
                     paste(names(aa), sapply(aa, paste, collapse = ","), sep = "=", collapse = " ") }),
             sprintf("samples: %d, individuals: %d, genes: %d", nrow(d), nlevels(d$individual), length(genes)),
             sprintf("covariates: %s", paste(covs, collapse = " + ")),
             sprintf("regions (n samples): %s", paste(reg_info$region, reg_info$n, sep = "=", collapse = ", ")),
             sprintf("elapsed: %s", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))),
           file.path(a$out, sprintf("run_info_%s.txt", tag)))
msg("done in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
