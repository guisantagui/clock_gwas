################################################################################
# Test damaging / adaptive clocks, step 1: feature sets per CV fold.          #
#                                                                              #
# For each fold (rep r, fold k) of the clock CV, combines that fold's          #
# age-trend calls (up / down, from the fold's training samples: no leakage)   #
# with the MR evidence (fold-independent) and writes one feature file per      #
# pool x class, for 02_run_fold.R --features.                                  #
#                                                                              #
# Outcomes pooled (decided 2026-12-20): general ageing traits + brain outcomes #
# + AD / PD / LBD. Not ALS, stroke, IEAA / EEAA, brain age GM / WM. Cerebellum #
# eQTL sets excluded. MR sign per gene pooled over the pool's evidence pairs;  #
# genes with opposite signs are excluded.                                      #
#                                                                              #
# Pools:                                                                       #
#   strict    FDR < 0.05 & PP.H4 >= 0.8, penalty 1                             #
#   lenient   FDR < 0.05 & PP.H4 > PP.H3, penalty 1                            #
#   ying      FDR < 0.05, penalty from the causality score (Ying 2024):        #
#             c = max over pairs of |b / se| x PP.H4 (no coloc -> pool min;    #
#             floored at 1% of max),                                           #
#             s = (max c + min c - c)^tau, w = p s / sum(s)                    #
# Classes: damaging (sign(trend) = sign(MR), MR + = worse ageing), adaptive,   #
# causal (both).                                                               #
#                                                                              #
# Defaults: clock v6 calls, output results/mr/full/clock_test_v6 (the v5 run   #
# of 2026-12-20 is in results/mr/full/clock_test).                             #
# Output: <out>/<pool>_<class>_rep<r>_fold<k>.tsv (gene, penalty) and          #
# <out>/counts.tsv.                                                            #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})

p <- arg_parser("Damaging / adaptive feature sets per CV fold.")
p <- add_argument(p, "--calls", help = "Age-trend calls by fold.",
                  default = "results/age_trend/clock_v6/granular/calls_final_by_fold.tsv.gz")
p <- add_argument(p, "--mr", help = "MR main results (05d).", default = "results/mr/full/summary/main_results.tsv.gz")
p <- add_argument(p, "--rep", help = "Repeat.", default = 1L)
p <- add_argument(p, "--folds", help = "Comma-separated folds.", default = "0,1,2,3,4,5")
p <- add_argument(p, "--exclude_outcomes", help = "Outcomes not used, comma-separated.",
                  default = "als,stroke_any,stroke_is,stroke_svs,ieaa,eeaa,brainage_gm,brainage_wm")
p <- add_argument(p, "--exclude_exposures", help = "Regex of exposures not used.", default = "cerebell")
p <- add_argument(p, "--tau", help = "Ying penalty exponent.", default = 0.3)
p <- add_argument(p, "--out", help = "Output dir.", default = "results/mr/full/clock_test_v6/features")
a <- parse_args(p)

dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
excl_out <- strsplit(a$exclude_outcomes, ",")[[1]]

mr <- fread(a$mr, select = c("outcome", "exposure", "gene", "b", "se", "fdr", "PP4", "PP3"))
mr <- mr[!outcome %in% excl_out & !grepl(a$exclude_exposures, exposure) & !is.na(fdr)]
message("MR pairs used: ", nrow(mr), " | outcomes: ", paste(sort(unique(mr$outcome)), collapse = ","))

pools <- list(
        strict = mr[fdr < 0.05 & !is.na(PP4) & PP4 >= 0.8],
        lenient = mr[fdr < 0.05 & !is.na(PP4) & !is.na(PP3) & PP4 > PP3],
        ying = mr[fdr < 0.05])

gene_evidence <- lapply(names(pools), function(pn) {
        d <- pools[[pn]]
        g <- d[, .(pos = sum(b > 0), neg = sum(b < 0),
                   c = suppressWarnings(max(abs(b / se) * PP4, na.rm = TRUE))), by = gene]
        # genes whose pairs all lack coloc (c = -Inf) get the pool's lowest score; scores are
        # floored at 1% of the maximum so the top gene's penalty (min c)^tau is never ~0
        fl <- 0.01 * max(g$c[is.finite(g$c)])
        g[!is.finite(c), c := min(g$c[is.finite(g$c)])]
        g[c < fl, c := fl]
        g[, `:=`(pool = pn, mixed = pos > 0 & neg > 0, mr_sign = fifelse(pos > 0, 1, -1))]
})
gene_evidence <- rbindlist(gene_evidence)

calls <- fread(a$calls, select = c("gene", "rep", "fold", "call_final"))
counts <- list()
for (k in as.integer(strsplit(a$folds, ",")[[1]])) {
        cf <- calls[rep == a$rep & fold == k & call_final %in% c("up", "down"),
                    .(gene, trend = fifelse(call_final == "up", 1, -1))]
        if (!nrow(cf)) stop("No calls for rep ", a$rep, " fold ", k)
        for (pn in names(pools)) {
                g <- merge(gene_evidence[pool == pn], cf, by = "gene")
                n_mixed <- g[mixed == TRUE, .N]
                g <- g[mixed == FALSE]
                g[, class := fifelse(trend == mr_sign, "damaging", "adaptive")]
                for (cl in c("damaging", "adaptive", "causal")) {
                        x <- if (cl == "causal") copy(g) else g[class == cl]
                        if (pn == "ying") {
                                s <- (max(x$c) + min(x$c) - x$c)^a$tau
                                x[, penalty := nrow(x) * s / sum(s)]
                        } else x[, penalty := 1]
                        f <- file.path(a$out, sprintf("%s_%s_rep%d_fold%d.tsv", pn, cl, a$rep, k))
                        fwrite(x[order(gene), .(gene, penalty)], f, sep = "\t")
                        counts[[length(counts) + 1]] <- data.table(rep = a$rep, fold = k, pool = pn,
                                class = cl, n_genes = nrow(x), n_mixed_excluded = n_mixed,
                                penalty_min = min(x$penalty), penalty_max = max(x$penalty))
                }
        }
}
counts <- rbindlist(counts)
fwrite(counts, file.path(a$out, "counts.tsv"), sep = "\t")
print(counts, row.names = FALSE)
