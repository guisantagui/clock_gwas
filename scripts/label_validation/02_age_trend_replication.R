################################################################################
# Label validation 2: do the age trends replicate in a cohort left out of the  #
# estimate?                                                                    #
#                                                                              #
# The damaging / adaptive label uses the direction of each gene's age trend    #
# (up / down) in the clock's training controls. BrainSeq phase II (DLPFC and   #
# hippocampus, controls aged 20-84) is part of those training controls         #
# (always_train), so it cannot replicate the published calls as they are.      #
# Leave-one-cohort-out design instead (for a cohort outside the training set,  #
# e.g. --replication brainSeq_pI, 22 individuals, the discovery is the whole   #
# training set and the replication is fully external):                         #
#   discovery    linear age slope in the fold-0 training controls WITHOUT      #
#                the replication cohort:                                       #
#                expr ~ age_c + sex + batch + (1 | individual)                 #
#                       + (1 + age_c | region)      (as in 01_age_trend.R)     #
#   replication  slope in the replication cohort alone:                        #
#                expr ~ age_c + sex + region + (1 | individual)                #
#   age_c = (age - 50) / 10; ML fits (lme4); Wald p values.                    #
# Expression = the clock input of fold 0 (gene filter, log2, quantile          #
# normalisation, SVs projected out). That preprocessing was fitted with the    #
# replication cohort included, without using its ages for the trend; this is   #
# the remaining dependence between the two estimates.                          #
#                                                                              #
# Reported: sign concordance and slope correlation between discovery and       #
# replication, for (a) genes significant in the discovery (BH FDR < 0.05),     #
# (b) the clock v6 final calls (--calls; these calls used the replication      #
# cohort, shown for reference only) and (c) the damaging / adaptive sets       #
# (--gene_table, fold 0), using the discovery slope's sign.                    #
#                                                                              #
# Output (<out>/): replication_slopes.tsv.gz, replication_summary.txt.         #
# About 10 min on 32 cores: scripts/label_validation/02_age_trend_replication.sh #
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

p <- arg_parser("Leave-one-cohort-out replication of the age trends.")
p <- add_argument(p, "--clock_dir", help = "Cross-fitting run (fold 0 is used).", default = "results/clock_cv_v6")
p <- add_argument(p, "--replication", help = "Substudy left out of the discovery and used for replication.", default = "brainSeq_pII")
p <- add_argument(p, "--calls", help = "Final age-trend calls (fold 0 is used).",
                  default = "results/age_trend/clock_v6/granular/calls_final_full.tsv.gz")
p <- add_argument(p, "--gene_table", help = "06a gene_table.tsv (fold 0 is used).",
                  default = "results/mr/full/clock_test_v6/features/gene_table.tsv")
p <- add_argument(p, "--region_map", help = "tissue -> region.", default = file.path(proj_scripts, "clock_cv", "region_map.csv"))
p <- add_argument(p, "--n_genes", help = "Random subset of genes (test).", type = "integer", default = NA)
p <- add_argument(p, "--cores", help = "Cores.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/label_validation/age_trend_replication")
a <- parse_args(p)
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
options(width = 250)
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))

# fold 0 clock, its training samples and its input expression (as in 01_age_trend.R)
clk <- readRDS(file.path(a$clock_dir, "rep1", "fold0", "clock.rds"))
ca <- clk$args
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, a$region_map)
stopifnot(all(clk$train_samples %in% s$sample_id))
# Samples: the training controls, plus the replication cohort's controls if it is not part of
# the training set (external cohort, e.g. brainSeq_pI: the discovery is then the whole training set).
ext <- s$sample_id[s$substudy == a$replication & !s$sample_id %in% clk$train_samples & s$is_control &
                   !is.na(s$age) & !s$age_topcoded & s$age >= ca$min_train_age]
if (length(ext)) message(sprintf("%s: %d control samples outside the training set are used as an external replication cohort",
                                 a$replication, length(ext)))
s <- s[match(c(clk$train_samples, ext), s$sample_id), ]
cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
x <- log2(counts[clk$genes, s$sample_id] + 1)
rm(counts); invisible(gc())
x <- sva_apply(clk$sva, qn_apply(x, clk$qn_target))
genes <- rownames(x)
if (!is.na(a$n_genes)) { set.seed(1); genes <- sort(sample(genes, a$n_genes)) }

d <- data.frame(age = s$age, age_c = (s$age - 50) / 10, sex = factor(s$sex), batch = factor(s$substudy_batch),
                individual = factor(s$individualID), region = factor(s$region), substudy = s$substudy)
is_rep <- d$substudy == a$replication
if (!any(is_rep)) stop("No training samples of ", a$replication)
dd <- droplevels(d[!is_rep, ]); dr <- droplevels(d[is_rep, ])
msg(sprintf("discovery: %d samples, %d individuals, %d regions, ages %.0f-%.0f | replication (%s): %d samples, %d individuals, %d regions, ages %.0f-%.0f",
            nrow(dd), nlevels(dd$individual), nlevels(dd$region), min(dd$age), max(dd$age), a$replication,
            nrow(dr), nlevels(dr$individual), nlevels(dr$region), min(dr$age), max(dr$age)))
f_disc <- y ~ age_c + sex + batch + (1 | individual) + (1 + age_c | region)
f_rep <- as.formula(paste("y ~ age_c",
                          if (nlevels(dr$sex) > 1) "+ sex", if (nlevels(dr$batch) > 1) "+ batch",
                          if (nlevels(dr$region) > 1) "+ region",
                          if (any(duplicated(dr$individual))) "+ (1 | individual)"))
msg("replication model: ", deparse(f_rep))
ctrl <- lmerControl(calc.derivs = FALSE, check.conv.singular = "ignore")
slope <- function(f, dat, y) {
        dat$y <- y
        fit <- tryCatch(if (any(grepl("\\|", deparse(f)))) lmer(f, data = dat, REML = FALSE, control = ctrl) else lm(f, data = dat),
                        error = function(e) NULL)
        if (is.null(fit)) return(c(NA_real_, NA_real_))
        co <- coef(summary(fit))
        co["age_c", 1:2]
}
res <- rbindlist(mclapply(genes, function(g) {
        a1 <- slope(f_disc, dd, x[g, !is_rep]); a2 <- slope(f_rep, dr, x[g, is_rep])
        data.table(gene = g, disc_slope = a1[1], disc_se = a1[2], rep_slope = a2[1], rep_se = a2[2])
}, mc.cores = a$cores))
res[, `:=`(disc_p = 2 * pnorm(-abs(disc_slope / disc_se)), rep_p = 2 * pnorm(-abs(rep_slope / rep_se)))]
res[, disc_fdr := p.adjust(disc_p, "BH")]
calls <- fread(a$calls, select = c("gene", "fold", "call_final", "g_slope"))[fold == 0, .(gene, call_final, call_slope = g_slope)]
res <- merge(res, calls, by = "gene", all.x = TRUE)
fwrite(res, file.path(a$out, "replication_slopes.tsv.gz"), sep = "\t")

conc <- function(x, ref_sign) {
        x <- x[!is.na(rep_slope) & !is.na(ref_sign)]
        ref_sign <- ref_sign[!is.na(ref_sign)]
        k <- sum(sign(x$rep_slope) == ref_sign); n <- nrow(x)
        if (!n) return(data.table(genes = 0L))
        bt <- binom.test(k, n)
        sg <- x$rep_p < 0.05
        data.table(genes = n, same_sign = sprintf("%.1f%% (%.1f-%.1f)", 100 * k / n, 100 * bt$conf.int[1], 100 * bt$conf.int[2]),
                   p_binom = signif(bt$p.value, 2),
                   rep_nominal = sum(sg), same_sign_among_nominal = if (any(sg)) sprintf("%.1f%%", 100 * mean(sign(x$rep_slope[sg]) == ref_sign[sg])) else "-",
                   replicated = sprintf("%.1f%%", 100 * mean(sg & sign(x$rep_slope) == ref_sign)),
                   r_slopes = round(cor(x$disc_slope, x$rep_slope, use = "complete.obs"), 3))
}
sink(file.path(a$out, "replication_summary.txt"), split = TRUE)
cat(sprintf("Leave-one-cohort-out replication of the age trends (%s)\nclock: %s (fold 0) | replication cohort: %s\n",
            format(Sys.time(), "%F %T"), a$clock_dir, a$replication))
cat(sprintf("discovery: %d samples / %d individuals, ages %.0f-%.0f | replication: %d samples / %d individuals, ages %.0f-%.0f (median %.0f)\n",
            nrow(dd), nlevels(dd$individual), min(dd$age), max(dd$age), nrow(dr), nlevels(dr$individual), min(dr$age), max(dr$age),
            median(tapply(dr$age, dr$individual, mean))))
cat("same_sign: genes whose replication slope has the reference sign (95% binomial interval; 50% expected by chance);\n",
    "same_sign_among_nominal: among genes with replication p < 0.05; replicated: same sign and replication p < 0.05;\n",
    "r_slopes: correlation of discovery and replication slopes.\n", sep = "")
cat(sprintf("\ngenes tested: %d; discovery FDR < 0.05: %d (up %d, down %d)\n", nrow(res), sum(res$disc_fdr < 0.05, na.rm = TRUE),
            sum(res$disc_fdr < 0.05 & res$disc_slope > 0, na.rm = TRUE), sum(res$disc_fdr < 0.05 & res$disc_slope < 0, na.rm = TRUE)))
cat("\n== (a) Independent test: genes by discovery result (reference = sign of the discovery slope) ==\n")
ta <- rbind(cbind(group = "discovery FDR < 0.05, up", conc(res[disc_fdr < 0.05 & disc_slope > 0], rep(1, sum(res$disc_fdr < 0.05 & res$disc_slope > 0, na.rm = TRUE)))),
            cbind(group = "discovery FDR < 0.05, down", conc(res[disc_fdr < 0.05 & disc_slope < 0], rep(-1, sum(res$disc_fdr < 0.05 & res$disc_slope < 0, na.rm = TRUE)))),
            cbind(group = "discovery FDR >= 0.05", { x <- res[disc_fdr >= 0.05]; conc(x, sign(x$disc_slope)) }), fill = TRUE)
print(as.data.frame(ta), row.names = FALSE)
cat("\n== (b) Clock v6 final calls (reference = sign of the discovery slope, estimated without the replication cohort) ==\n")
tb <- rbindlist(lapply(c("up", "down", "no_trend", "cohort_driven", "unclear", "non_monotonic"), function(cl) {
        x <- res[call_final == cl]
        cbind(call = cl, call_vs_discovery_sign = if (cl %in% c("up", "down")) sprintf("%.1f%%", 100 * mean(sign(x$disc_slope) == ifelse(cl == "up", 1, -1), na.rm = TRUE)) else "-",
              conc(x, sign(x$disc_slope)))
}), fill = TRUE)
print(as.data.frame(tb), row.names = FALSE)
if (file.exists(a$gene_table)) {
        gt <- fread(a$gene_table)[fold == 0, .(pool, gene, class, trend)]
        gt <- merge(gt, res, by = "gene")
        cat("\n== (c) Damaging / adaptive sets (fold 0; reference = sign of the discovery slope) ==\n")
        tc <- rbindlist(lapply(split(gt, by = c("pool", "class")), function(x)
                cbind(pool = x$pool[1], class = x$class[1],
                      set_trend_vs_discovery_sign = sprintf("%.1f%%", 100 * mean(sign(x$disc_slope) == x$trend, na.rm = TRUE)),
                      conc(x, sign(x$disc_slope)))), fill = TRUE)
        print(as.data.frame(tc), row.names = FALSE)
}
sink()
