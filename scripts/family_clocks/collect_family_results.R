################################################################################
# Family clocks: one summary of accuracy and phenotype associations for the    #
# pooled sets and every outcome family.                                        #
#                                                                              #
# Reads, for the pooled root (--pooled) and each <base>_<family> root:         #
#   <root>/summary.tsv                      06c: genes, held-out MAE and r     #
#   <resilience>/<root name>/resilience_results.tsv   cognition given pathology #
#   <resilience>/<root name>/braak_results.tsv        Braak at the same age    #
# Output (<out>/): family_accuracy.tsv, family_phenotypes.tsv,                 #
# family_summary.txt.                                                          #
#   Rscript scripts/family_clocks/collect_family_results.R   (data.table, argparser)
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Summary of the family clocks.")
p <- add_argument(p, "--base", help = "Family roots are <base>_<family>.", default = "results/mr/full/clock_test_v6_fam")
p <- add_argument(p, "--pooled", help = "Root of the pooled sets (reference).", default = "results/mr/full/clock_test_v6")
p <- add_argument(p, "--families", help = "Family table.", default = "scripts/family_clocks/families.tsv")
p <- add_argument(p, "--resilience", help = "Resilience output root.", default = "results/resilience")
p <- add_argument(p, "--pools", help = "Pools shown in the text summary.", default = "strict,ying")
p <- add_argument(p, "--out", help = "Output directory.", default = "results/family_clocks")
a <- parse_args(p)
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
options(width = 250)
fam <- fread(a$families)
roots <- c(pooled = a$pooled, setNames(paste0(a$base, "_", fam$family), fam$family))
show_pools <- strsplit(a$pools, ",")[[1]]

acc <- rbindlist(lapply(names(roots), function(f) {
        fn <- file.path(roots[f], "summary.tsv")
        if (!file.exists(fn)) { message("no summary.tsv for ", f); return(NULL) }
        x <- fread(fn)
        x[, `:=`(family = f, pool = sub("_.*", "", set), class = sub("^[a-z]+_", "", set))]
        x[set == "full_clock", `:=`(pool = "full", class = "full")]
        x
}), fill = TRUE)
fwrite(acc, file.path(a$out, "family_accuracy.tsv"), sep = "\t")

ph <- rbindlist(lapply(names(roots), function(f) {
        d <- file.path(a$resilience, basename(roots[f]))
        r1 <- file.path(d, "resilience_results.tsv"); r2 <- file.path(d, "braak_results.tsv")
        if (!file.exists(r1) || !file.exists(r2)) { message("no phenotype results for ", f); return(NULL) }
        x <- fread(r1)[adjustment == "pathology-adjusted" & stratum == "all"]
        x[, analysis := paste0(cohort, ": ", outcome, " given Braak + CERAD")]
        y <- fread(r2)[subset == "non-controls"]
        y[, `:=`(analysis = paste0(cohort, ": Braak stage at the same age (non-controls)"), type = "ordinal")]
        cols <- c("analysis", "type", "pool", "model", "term", "n", "estimate", "se", "p", "OR", "OR_lo", "OR_hi")
        cbind(family = f, rbind(x[, ..cols], y[, ..cols]))
}))
fwrite(ph, file.path(a$out, "family_phenotypes.tsv"), sep = "\t")

eff <- function(x) ifelse(x$type == "ordinal", sprintf("%.2f (p %s)", x$OR, format(signif(x$p, 2))),
                          sprintf("%.2f (p %s)", x$estimate, format(signif(x$p, 2))))
sink(file.path(a$out, "family_summary.txt"), split = TRUE)
cat(sprintf("Damaging / adaptive clocks per outcome family (%s)\n", format(Sys.time(), "%F %T")))
cat("Families:\n"); for (i in seq_len(nrow(fam))) cat(sprintf("  %-10s %s: %s\n", fam$family[i], fam$label[i], fam$outcomes[i]))
cat(sprintf("  %-10s all classification outcomes pooled (%s)\n", "pooled", a$pooled))
cat("\n== Accuracy in held-out controls (genes offered at fold 0; MAE in years, r) ==\n")
x <- acc[pool %in% show_pools & class %in% c("damaging", "adaptive", "causal")]
x[, cell := sprintf("%d genes, MAE %.2f, r %.3f", offered_fold0, oof_mae, oof_r)]
print(as.data.frame(dcast(x, pool + class ~ factor(family, levels = names(roots)), value.var = "cell")), row.names = FALSE)
fc <- acc[set == "full_clock"][1]
if (nrow(fc)) cat(sprintf("full clock: MAE %.2f, r %.3f (n %d)\n", fc$oof_mae, fc$oof_r, fc$oof_n))
miss <- setdiff(as.vector(outer(show_pools, c("damaging", "adaptive", "causal"), paste, sep = "_")), NULL)
for (f in names(roots)) { m <- setdiff(miss, acc[family == f, set]); if (length(m)) cat(sprintf("no complete clock for %s: %s\n", f, paste(m, collapse = ", "))) }
cat("\n== Phenotypes: effect per SD of gap (ordinal: OR for a worse category / higher Braak; MMSE: points; nominal p) ==\n",
    "single = one clock per model; joint 'damaging - adaptive' = difference between the two in one model.\n", sep = "")
for (an in unique(ph$analysis)) for (pl in show_pools) {
        x <- ph[analysis == an & pool == pl & ((model == "single" & term %in% c("damaging", "adaptive")) | (model == "joint" & term == "damaging - adaptive"))]
        if (!nrow(x)) next
        x[, cell := eff(x)]
        x[, row := paste(model, term)]
        cat(sprintf("\n%s | pool %s (n %d)\n", an, pl, x$n[1]))
        print(as.data.frame(dcast(x, factor(row, levels = c("single damaging", "single adaptive", "joint damaging - adaptive")) ~ factor(family, levels = names(roots)),
                                  value.var = "cell")), row.names = FALSE)
}
sink()
