################################################################################
# Test damaging / adaptive clocks, step 3: summary.                            #
#                                                                              #
# Per feature set: genes offered (06a), genes passing the expression filter,   #
# genes kept by the elastic net (fold 0 = final clock; folds 1-5 = CV),        #
# selected alpha, and held-out control performance (out-of-fold over folds    #
# 1-5, controls only), next to the full clock (--clock_dir, same folds).       #
# Controls of age >= --min_age only (adults, as in the clock).                 #
# Output: <dir>/summary.txt, <dir>/summary.tsv                                 #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
source(file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..", "clock_cv", "cv_utils.R"))

p <- arg_parser("Summary of the test clocks.")
p <- add_argument(p, "--dir", help = "Test clock root.", default = "results/mr/full/clock_test_v6")
p <- add_argument(p, "--clock_dir", help = "Full clock (reference).", default = "results/clock_cv_v6")
p <- add_argument(p, "--rep", help = "Repeat.", default = 1L)
p <- add_argument(p, "--min_age", help = "Minimum age of the controls in the performance metrics.", default = 20)
p <- add_argument(p, "--samp_mdat", help = "Sample metadata.", default = "results/counts_parsed/sample_metadata_merged.csv")
p <- add_argument(p, "--ind_mdat", help = "Individual metadata.",
                  default = "results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv")
a <- parse_args(p)

s <- as.data.table(load_metadata(a$samp_mdat, a$ind_mdat, file.path(script_dir(), "..", "clock_cv", "region_map.csv")))
ctl <- s[is_control == TRUE & !is.na(age) & age >= a$min_age, .(sample_id, age)]

sets <- c("full_clock", sort(list.dirs(a$dir, recursive = FALSE, full.names = FALSE)))
sets <- setdiff(sets, "features")
counts <- fread(file.path(a$dir, "features", "counts.tsv"))

res <- list()
for (st in sets) {
        root <- if (st == "full_clock") a$clock_dir else file.path(a$dir, st)
        fd <- file.path(root, sprintf("rep%d", a$rep), sprintf("fold%d", 0:5))
        if (!all(file.exists(file.path(fd, "coefficients.csv")))) {
                message("incomplete: ", st); next
        }
        nz <- sapply(fd, function(d) nrow(fread(file.path(d, "coefficients.csv"))[feature != "(Intercept)"]))
        alpha <- sapply(fd, function(d) { x <- fread(file.path(d, "tuning.csv")); x$alpha[x$selected] })
        pass <- sapply(fd, function(d) {
                l <- grep("features: ", readLines(file.path(d, "log.txt")), value = TRUE)
                if (length(l)) as.integer(sub(".*features: (\\d+) of.*", "\\1", l[1])) else NA_integer_
        })
        pr <- rbindlist(lapply(fd[-1], function(d) fread(file.path(d, "predictions.csv"))))
        pr <- merge(pr[in_training == FALSE], ctl, by = "sample_id")
        m <- metrics(pr$age, pr$predicted_age)
        cl <- sub("^[a-z]+_", "", st); pl <- sub("_.*", "", st)
        offered <- if (st == "full_clock") NA else counts[pool == pl & class == cl & fold == 0, n_genes]
        res[[st]] <- data.table(set = st, offered_fold0 = offered, pass_filter_fold0 = pass[1],
                                genes_final_clock = nz[1], genes_cv_median = median(nz[-1]),
                                alpha_fold0 = alpha[1], oof_n = m$n, oof_mae = round(m$mae, 2),
                                oof_r = round(m$r, 3))
}
res <- rbindlist(res)
fwrite(res, file.path(a$dir, "summary.tsv"), sep = "\t")
sink(file.path(a$dir, "summary.txt"), split = TRUE)
cat(sprintf("Test damaging / adaptive clocks (%s), rep %d. offered / pass_filter = feature-set genes at fold 0;\n",
            Sys.time(), a$rep),
    "genes_final_clock = non-zero genes at fold 0 (all controls); genes_cv_median = folds 1-5;\n",
    "oof_* = held-out controls pooled over folds 1-5 (each fold uses its own age-trend calls).\n\n", sep = "")
print(res, row.names = FALSE)
sink()
