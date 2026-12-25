################################################################################
# LINCS, step 6: clocks of random gene sets, trained on all samples (fold 0),   #
# keeping their coefficients, to score them in LINCS (step 7).                  #
#                                                                              #
# Why: a drug class can shift "damaging - adaptive" simply because any two     #
# sets of age-trending genes differ. The reference is the same contrast for    #
# pairs of random age-trending gene sets of the same sizes.                    #
#                                                                              #
# Random sets: the replicates of scripts/random_gene_null/01_random_sets.R     #
# (--sets; default the ones of the causal-clock null: pooled strict, lenient   #
# and FDR-only "ying" pools, 400 pairs each, matched gene by gene to the real  #
# sets on direction and number of CV folds called, drawn among age-trending    #
# genes without MR support). The LINCS clocks are the fold-0 clocks (trained   #
# on all samples), so the fold-0 set of a replicate = its drawn genes (union   #
# over the CV folds) that are called up / down in fold 0, as the real fold-0   #
# sets are the real gene list intersected with the fold-0 calls.               #
# Replicate 0 = the real fold-0 feature files of 06a                           #
# (<root>/features/<pool>_<class>_rep<r>_fold0.tsv, with their penalties).     #
#                                                                              #
# Fit: as scripts/random_gene_null/02_fit_random_clocks.R and                  #
# scripts/clock_cv/02_run_fold.R --features (preprocessing of the full fold-0  #
# clock, elastic net over the alpha grid, inner folds by individual, same      #
# seed, lambda.min). Weighted targets: Ying-style penalties at --tau (0.3, the #
# value of 06a). Classes: damaging and adaptive.                               #
#                                                                              #
# Output (<out>/): random_clock_coefficients.tsv.gz (target, b, class,         #
# feature, coefficient; non-zero only), random_clock_fits.tsv (genes, alpha),  #
# check_real.tsv (replicate 0 against the 06b fold-0 coefficients: max         #
# absolute difference, should be ~0).                                          #
#   sbatch scripts/lincs/run_random_sets.sh        (this step and step 7)      #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(glmnet)
        library(parallel)
})
proj_scripts <- file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..")
source(file.path(proj_scripts, "clock_cv", "cv_utils.R"))

p <- arg_parser("Fold-0 clocks of the random gene sets, with coefficients.")
p <- add_argument(p, "--rep", help = "Clock repeat.", default = 1L)
p <- add_argument(p, "--clock_dir", help = "Full clock (preprocessing and folds).", default = "results/clock_cv_v6")
p <- add_argument(p, "--targets", help = "Targets (target, root, pool, weighted).", default = "scripts/random_gene_null/targets_causal.tsv")
p <- add_argument(p, "--sets", help = "Random sets (random_gene_null/01).", default = "results/random_gene_null_causal/random_sets.tsv.gz")
p <- add_argument(p, "--calls", help = "Age-trend calls by fold.", default = "results/age_trend/clock_v6/granular/calls_final_by_fold.tsv.gz")
p <- add_argument(p, "--tau", help = "tau of the weighted targets (as 06a).", default = 0.3)
p <- add_argument(p, "--cores", help = "Cores.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/lincs/random_sets")
a <- parse_args(p)
r <- a$rep; k <- 0L
seed <- 1000L * r + k            # as in 02_run_fold.R
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)

tg <- fread(a$targets)
if (!"weighted" %in% names(tg)) tg[, weighted := 0L]
classes <- c("damaging", "adaptive")
# fold-0 sets: random replicates = drawn genes (any CV fold) called up / down in fold 0
calls0 <- fread(a$calls, select = c("gene", "rep", "fold", "call_final"))[rep == r & fold == 0 & call_final %in% c("up", "down"), gene]
sets <- fread(a$sets)[b > 0 & target %in% tg$target & class %in% classes]
sets <- unique(sets[, .(target, b, class, gene, score)])[gene %in% calls0]
sets[, penalty := NA_real_]
real <- rbindlist(lapply(seq_len(nrow(tg)), function(i) rbindlist(lapply(classes, function(cl) {
        f <- file.path(tg$root[i], "features", sprintf("%s_%s_rep%d_fold0.tsv", tg$pool[i], cl, r))
        x <- fread(f)
        if (!"penalty" %in% names(x)) x[, penalty := 1]
        data.table(target = tg$target[i], b = 0L, class = cl, gene = x$gene, score = NA_real_, penalty = x$penalty)
}))))
sets <- rbind(real, sets)
sz <- sets[, .N, by = .(target, b, class)]
print(sz[, .(real = N[b == 0], random_mean = round(mean(N[b > 0]), 1), random_min = min(N[b > 0]), random_max = max(N[b > 0])), by = .(target, class)])

clk <- readRDS(file.path(a$clock_dir, sprintf("rep%d", r), "fold0", "clock.rds"))
ca <- clk$args
if (isTRUE(ca$region_covariates)) stop("region covariates in the clock are not supported here")
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, ca$region_map)
s <- s[!s$region %in% strsplit(ca$exclude_regions, ",")[[1]], ]
folds <- read.csv(ca$folds, stringsAsFactors = FALSE)
m <- match(s$individualID, folds$individualID)
s$group <- ifelse(is.na(folds$group[m]), s$individualID, folds$group[m])
s_train <- s[match(clk$train_samples, s$sample_id), ]
stopifnot(!anyNA(s_train$sample_id))
cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
x_tr <- t(sva_apply(clk$sva, qn_apply(log2(counts[clk$genes, s_train$sample_id, drop = FALSE] + 1), clk$qn_target)))
rm(counts); invisible(gc())
x_tr <- x_tr[, colnames(x_tr) %in% sets$gene, drop = FALSE]      # only the genes of some set: small matrix for the workers
y_tr <- s_train$age
msg(sprintf("fold 0: %d training samples, %d genes in some set", nrow(x_tr), ncol(x_tr)))

inner_units <- unique(data.frame(unit = s_train$group, stratum = s_train$substudy))
inner_units$n_samples <- as.numeric(table(s_train$group)[inner_units$unit])
inner_units <- inner_units[!duplicated(inner_units$unit), ]
foldid <- as.integer(assign_folds(inner_units, ca$n_inner, seed = seed)[s_train$group])
alphas <- as.numeric(strsplit(ca$alphas, ",")[[1]])
ying_penalty <- function(score, tau) {       # as 06a_feature_sets.R
        if (anyNA(score)) stop("weighted target without causality scores")
        sc <- (max(score) + min(score) - score)^tau
        length(score) * sc / sum(sc)
}
fit_set <- function(x, wt) {
        x <- x[order(gene)][gene %in% colnames(x_tr)]            # genes sorted, as in the feature files of 06a
        if (nrow(x) < 2) return(NULL)
        pen <- if (x$b[1] == 0) x$penalty else if (wt) ying_penalty(x$score, a$tau) else rep(1, nrow(x))
        best <- NULL
        for (al in alphas) {
                set.seed(seed)
                cvf <- cv.glmnet(x_tr[, x$gene, drop = FALSE], y_tr, alpha = al, foldid = foldid, standardize = TRUE, penalty.factor = pen)
                i_l <- which(cvf$lambda == cvf[[ca$lambda]])
                if (is.null(best) || cvf$cvm[i_l] < best$mse) best <- list(mse = cvf$cvm[i_l], fit = cvf, alpha = al)
        }
        co <- as.matrix(coef(best$fit, s = best$fit[[ca$lambda]]))[, 1]
        co <- co[names(co) != "(Intercept)" & co != 0]
        list(coef = data.table(target = x$target[1], b = x$b[1], class = x$class[1], feature = names(co), coefficient = unname(co)),
             fit = data.table(target = x$target[1], b = x$b[1], class = x$class[1], n_set = nrow(x), n_nonzero = length(co), alpha = best$alpha))
}
jobs <- split(sets, by = c("target", "b", "class"))
msg(length(jobs), " clocks to fit on ", a$cores, " cores")
res <- mclapply(jobs, function(x) fit_set(x, tg$weighted[tg$target == x$target[1]] == 1), mc.cores = a$cores)
bad <- sapply(res, inherits, "try-error")
if (any(bad)) stop(sum(bad), " clocks failed, e.g. ", res[[which(bad)[1]]])
res <- res[!sapply(res, is.null)]
co <- rbindlist(lapply(res, `[[`, "coef")); ft <- rbindlist(lapply(res, `[[`, "fit"))
fwrite(co, file.path(a$out, "random_clock_coefficients.tsv.gz"), sep = "\t")
fwrite(ft, file.path(a$out, "random_clock_fits.tsv"), sep = "\t")
# replicate 0 against the fold-0 coefficients of 06b
chk <- rbindlist(lapply(seq_len(nrow(tg)), function(i) rbindlist(lapply(classes, function(cl) {
        f <- file.path(tg$root[i], paste(tg$pool[i], cl, sep = "_"), sprintf("rep%d", r), "fold0", "coefficients.csv")
        if (!file.exists(f)) return(NULL)
        o <- fread(f); setnames(o, 1:2, c("feature", "coefficient")); o <- o[feature != "(Intercept)" & coefficient != 0]
        n <- co[target == tg$target[i] & b == 0 & class == cl]
        mm <- merge(o, n, by = "feature", all = TRUE)
        mm[is.na(coefficient.x), coefficient.x := 0]; mm[is.na(coefficient.y), coefficient.y := 0]
        data.table(target = tg$target[i], class = cl, genes_06b = nrow(o), genes_here = nrow(n), max_abs_diff = max(abs(mm$coefficient.x - mm$coefficient.y)))
}))))
fwrite(chk, file.path(a$out, "check_real.tsv"), sep = "\t")
print(chk)
msg("done: ", nrow(ft), " clocks")
