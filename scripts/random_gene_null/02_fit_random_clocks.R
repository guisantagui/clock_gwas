################################################################################
# Random-gene null, step 2: clocks of the random sets, one CV fold per run.     #
#                                                                              #
# The preprocessing of a fold (gene filter, log2, quantile normalisation, SVA) #
# is the same for every feature set, so it is taken once from the full clock   #
# of that fold (<clock_dir>/rep<r>/fold<k>/clock.rds) and every set of         #
# random_sets.tsv.gz is then fitted exactly as scripts/clock_cv/02_run_fold.R  #
# --features does: elastic net on the set's genes, alpha grid and inner CV     #
# folds grouped by individual (same seed), lambda.min.                         #
# Per replicate: the clocks of --classes (damaging, adaptive, causal = both).  #
# Penalty factors: 1, or, for targets with weighted = 1 in targets.tsv and     #
# each tau of --taus, the Ying-style weights of 06a_feature_sets.R from the    #
# causality score c of the set's genes: s = (max c + min c - c)^tau,           #
# penalty = n s / sum(s) (tau 0 = unweighted).                                 #
# Accuracy of every clock in the fold's held-out controls aged >= 20 is saved  #
# (n, sum of absolute errors) in fits_fold<k>.tsv.                             #
#                                                                              #
# Output, in the layout of the test clocks so that the gap and phenotype       #
# scripts run unchanged:                                                       #
#   <out>/<target>/b<b>[/tau<tau>]/<pool>_<class>/rep<r>/fold<k>/predictions.csv #
# Replicate 0 = the real sets: its predictions are compared with the ones of   #
# scripts/mr/06b_test_clocks.sh (<root>/<pool>_<class>/...; weighted targets   #
# at tau = --tau_06b, the tau used by 06a), max difference written to          #
# <out>/check_real_fold<k>.tsv (should be ~0).                                 #
#   Rscript scripts/random_gene_null/02_fit_random_clocks.R --fold 1 --cores 28 #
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

p <- arg_parser("Clocks of the random gene sets for one CV fold.")
p <- add_argument(p, "--fold", help = "CV fold (1..K).", type = "integer")
p <- add_argument(p, "--rep", help = "Clock repeat.", default = 1L)
p <- add_argument(p, "--clock_dir", help = "Full clock (preprocessing and folds).", default = "results/clock_cv_v6")
p <- add_argument(p, "--targets", help = "Targets (target, root, pool).", default = "scripts/random_gene_null/targets.tsv")
p <- add_argument(p, "--sets", help = "Random sets (01).", default = "results/random_gene_null/random_sets.tsv.gz")
p <- add_argument(p, "--taus", help = "Comma-separated tau grid for weighted targets.", default = "0,0.1,0.3,0.5,1,2")
p <- add_argument(p, "--tau_06b", help = "tau of the 06a / 06b clocks (for the check of the real sets).", default = 0.3)
p <- add_argument(p, "--classes", help = "Clocks per replicate.", default = "damaging,adaptive,causal")
p <- add_argument(p, "--cores", help = "Cores.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/random_gene_null")
a <- parse_args(p)
k <- a$fold; r <- a$rep
seed <- 1000L * r + k            # as in 02_run_fold.R
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))

clk <- readRDS(file.path(a$clock_dir, sprintf("rep%d", r), sprintf("fold%d", k), "clock.rds"))
ca <- clk$args
if (isTRUE(ca$region_covariates)) stop("region covariates in the clock are not supported here")
tpl <- fread(file.path(a$clock_dir, sprintf("rep%d", r), sprintf("fold%d", k), "predictions.csv"))   # the fold's test samples

# samples and roles, as in 02_run_fold.R
s <- load_metadata(ca$samp_mdat, ca$ind_mdat, ca$region_map)
s <- s[!s$region %in% strsplit(ca$exclude_regions, ",")[[1]], ]
folds <- read.csv(ca$folds, stringsAsFactors = FALSE)
m <- match(s$individualID, folds$individualID)
s$group <- ifelse(is.na(folds$group[m]), s$individualID, folds$group[m])
s_train <- s[match(clk$train_samples, s$sample_id), ]
s_test <- s[match(tpl$sample_id, s$sample_id), ]
stopifnot(!anyNA(s_train$sample_id), !anyNA(s_test$sample_id))

cache_f <- file.path(a$clock_dir, "cache", sprintf("counts_%s.rds", gsub("[^A-Za-z0-9]", "_", basename(ca$gene_universe))))
counts <- load_counts(ca$counts, read_gene_universe(ca$gene_universe, ca$lincs_genes), cache_f)
prep <- function(ids) sva_apply(clk$sva, qn_apply(log2(counts[clk$genes, ids, drop = FALSE] + 1), clk$qn_target))
x_tr <- t(prep(s_train$sample_id)); x_te <- t(prep(s_test$sample_id))
rm(counts); invisible(gc())
y_tr <- s_train$age
msg(sprintf("fold %d: %d training samples, %d test samples, %d genes", k, nrow(x_tr), nrow(x_te), ncol(x_tr)))

inner_units <- unique(data.frame(unit = s_train$group, stratum = s_train$substudy))
inner_units$n_samples <- as.numeric(table(s_train$group)[inner_units$unit])
inner_units <- inner_units[!duplicated(inner_units$unit), ]
foldid <- as.integer(assign_folds(inner_units, ca$n_inner, seed = seed)[s_train$group])
alphas <- as.numeric(strsplit(ca$alphas, ",")[[1]])

ctl_test <- s_test$is_control & !is.na(s_test$age) & s_test$age >= 20 & !tpl$in_training
fit_predict <- function(genes, pen = NULL) {
        ok <- genes %in% colnames(x_tr)
        keep <- genes[ok]
        if (length(keep) < 2) return(NULL)
        pen <- if (is.null(pen)) rep(1, length(keep)) else pen[ok]
        best <- NULL
        for (al in alphas) {
                set.seed(seed)
                cvf <- cv.glmnet(x_tr[, keep, drop = FALSE], y_tr, alpha = al, foldid = foldid, standardize = TRUE, penalty.factor = pen)
                i_l <- which(cvf$lambda == cvf[[ca$lambda]])
                if (is.null(best) || cvf$cvm[i_l] < best$mse) best <- list(mse = cvf$cvm[i_l], fit = cvf, alpha = al)
        }
        pred <- as.numeric(predict(best$fit, newx = x_te[, keep, drop = FALSE], s = best$fit[[ca$lambda]]))
        list(pred = pred, alpha = best$alpha, n_genes = length(keep),
             n_ctl = sum(ctl_test), sae_ctl = sum(abs(pred[ctl_test] - s_test$age[ctl_test])))
}
# Ying-style penalty factors of a set (06a_feature_sets.R): larger causality score -> smaller penalty
ying_penalty <- function(score, tau) {
        if (is.na(tau) || tau == 0) return(rep(1, length(score)))
        if (anyNA(score)) stop("weighted target without causality scores (rerun 01_random_sets.R)")
        sc <- (max(score) + min(score) - score)^tau
        length(score) * sc / sum(sc)
}

tg <- fread(a$targets)
if (!"weighted" %in% names(tg)) tg[, weighted := 0L]
taus <- as.numeric(strsplit(a$taus, ",")[[1]])
classes <- strsplit(a$classes, ",")[[1]]
sets <- fread(a$sets)[fold == k]
if (!"score" %in% names(sets)) sets[, score := NA_real_]
jobs <- unique(sets[, .(target, b)])
msg(nrow(jobs), " replicates x ", length(classes), " clocks (x ", length(taus), " taus for weighted targets) to fit on ", a$cores, " cores")
res <- mclapply(seq_len(nrow(jobs)), function(i) {
        tn <- jobs$target[i]; b <- jobs$b[i]; pool <- tg$pool[tg$target == tn]; wt <- tg$weighted[tg$target == tn] == 1
        x <- sets[target == tn & b == jobs$b[i]][order(gene)]   # genes sorted, as in the feature files of 06a
        gl <- list(damaging = x[class == "damaging"], adaptive = x[class == "adaptive"])
        gl$causal <- x[!duplicated(gene)]
        out <- list()
        for (tau in if (wt) taus else NA_real_) for (cl in classes) {
                g <- gl[[cl]]
                fp <- fit_predict(g$gene, if (wt) ying_penalty(g$score, tau))
                if (is.null(fp)) next
                d <- do.call(file.path, as.list(c(a$out, tn, sprintf("b%d", b), if (wt) sprintf("tau%s", tau), paste(pool, cl, sep = "_"),
                                                  sprintf("rep%d", r), sprintf("fold%d", k))))   # no tau level for unweighted targets
                dir.create(d, recursive = TRUE, showWarnings = FALSE)
                pr <- copy(tpl); pr[, predicted_age := fp$pred]
                fwrite(pr, file.path(d, "predictions.csv"))
                chk <- NA_real_
                if (b == 0 && (!wt || isTRUE(all.equal(tau, a$tau_06b)))) {   # real sets: compare with the 06b clocks
                        f <- file.path(tg$root[tg$target == tn], paste(pool, cl, sep = "_"), sprintf("rep%d", r), sprintf("fold%d", k), "predictions.csv")
                        if (file.exists(f)) { o <- fread(f); chk <- max(abs(o$predicted_age[match(pr$sample_id, o$sample_id)] - pr$predicted_age)) }
                }
                out[[length(out) + 1]] <- data.table(target = tn, b = b, tau = tau, fold = k, class = cl, n_genes = fp$n_genes, alpha = fp$alpha,
                                                     n_ctl = fp$n_ctl, sae_ctl = fp$sae_ctl, max_diff_vs_06b = chk)
        }
        rbindlist(out)
}, mc.cores = a$cores)
bad <- sapply(res, inherits, "try-error")
if (any(bad)) stop(sum(bad), " replicates failed, e.g. ", res[[which(bad)[1]]])
res <- rbindlist(res)
fwrite(res, file.path(a$out, sprintf("fits_fold%d.tsv", k)), sep = "\t")
fwrite(res[b == 0], file.path(a$out, sprintf("check_real_fold%d.tsv", k)), sep = "\t")
if (any(!is.na(res$max_diff_vs_06b))) msg("real sets vs 06b clocks, max |difference| in predicted age: ", signif(max(res[b == 0, max_diff_vs_06b], na.rm = TRUE), 3))
msg("done: ", nrow(res), " clocks")
