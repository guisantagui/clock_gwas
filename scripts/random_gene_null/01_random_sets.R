################################################################################
# Random-gene null, step 1: random gene sets matched to the damaging and        #
# adaptive sets.                                                               #
#                                                                              #
# Question: are the phenotype associations of the damaging / adaptive clocks   #
# (and their difference) larger than those of clocks built from random         #
# age-trending genes of the same size?                                         #
#                                                                              #
# For every target (targets.tsv: a test-clock root and a pool) and CV fold:    #
#   real sets    <root>/features/<pool>_{damaging,adaptive}_rep1_fold<k>.tsv,  #
#                split in up / down genes with that fold's age-trend calls;    #
#   background   genes called up or down in that fold, tested in the MR        #
#                (instrumented; cerebellum eQTL sets and non-classification    #
#                outcomes left out) and without any FDR < 0.05 pair: age-      #
#                trending genes without MR support;                            #
#                (--bg_min_fdr 0.3 keeps only genes whose smallest FDR over    #
#                all pairs is >= 0.3: further from any MR signal);             #
#   random pair  the real sets are a fixed gene list (genes with MR evidence)  #
#                intersected with each fold's up / down calls. Replicate b     #
#                draws a pseudo-damaging and a disjoint pseudo-adaptive gene   #
#                list from the background, matched gene by gene on the number  #
#                of folds in which the gene is called up / down and on its     #
#                direction; the set of a fold is that list intersected with    #
#                the fold's calls. So the random sets have the same sizes      #
#                (on average), up / down mix and stability across folds as the #
#                real ones, and each fold only uses its own calls (no leakage). #
# Replicate 0 holds the real sets (run through the same fitting code as a      #
# check). Every drawn gene also takes the causality score of the real gene it  #
# replaces (06a gene_table.tsv), so that weighted (Ying-style) clocks can be   #
# fitted on the random sets with the same penalty factors (02, --taus).        #
#                                                                              #
# Output: <out>/random_sets.tsv.gz (target, b, fold, class, gene, score),      #
# <out>/random_sets_sizes.tsv.                                                 #
#   Rscript scripts/random_gene_null/01_random_sets.R   (data.table, argparser) #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Random gene sets matched to the damaging / adaptive sets.")
p <- add_argument(p, "--targets", help = "Targets (target, root, pool).", default = "scripts/random_gene_null/targets.tsv")
p <- add_argument(p, "--calls", help = "Age-trend calls by fold.",
                  default = "results/age_trend/clock_v6/granular/calls_final_by_fold.tsv.gz")
p <- add_argument(p, "--mr", help = "MR main results (05d).", default = "results/mr/full/summary/main_results.tsv.gz")
p <- add_argument(p, "--exclude_outcomes", help = "Outcomes not used for the classification (as in 06a).",
                  default = "als,stroke_any,stroke_is,stroke_svs,ieaa,eeaa,brainage_gm,brainage_wm")
p <- add_argument(p, "--exclude_exposures", help = "Regex of exposures not used.", default = "cerebell")
p <- add_argument(p, "--bg_min_fdr", help = "Background: genes whose smallest FDR over all pairs is at least this (0.05 = no FDR < 0.05 pair; larger = further from any MR signal).", default = 0.05)
p <- add_argument(p, "--n", help = "Random replicates per target.", default = 200L)
p <- add_argument(p, "--rep", help = "Clock repeat.", default = 1L)
p <- add_argument(p, "--folds", help = "Comma-separated CV folds.", default = "1,2,3,4,5")
p <- add_argument(p, "--seed", help = "Seed.", default = 2026L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/random_gene_null")
a <- parse_args(p)
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
folds <- as.integer(strsplit(a$folds, ",")[[1]])
tg <- fread(a$targets)

mr <- fread(a$mr, select = c("outcome", "exposure", "gene", "fdr"))
mr <- mr[!outcome %in% strsplit(a$exclude_outcomes, ",")[[1]] & !grepl(a$exclude_exposures, exposure) & !is.na(fdr)]
bg_all <- mr[, .(min_fdr = min(fdr)), by = gene][min_fdr >= a$bg_min_fdr, gene]
message(sprintf("instrumented genes: %d; smallest FDR >= %s (background): %d", uniqueN(mr$gene), a$bg_min_fdr, length(bg_all)))
calls <- fread(a$calls, select = c("gene", "rep", "fold", "call_final"))[rep == a$rep & fold %in% folds & call_final %in% c("up", "down")]

# Per gene: in how many folds it is called up / down, and its direction (the direction of the first such fold).
prof <- calls[order(fold), .(n_folds = .N, dir = call_final[1]), by = gene]
bg_prof <- prof[gene %in% bg_all]

sets <- list(); sizes <- list()
for (i in seq_len(nrow(tg))) {
        t_name <- tg$target[i]
        set.seed(a$seed + i)
        # causality scores of the real genes (06a gene_table.tsv; one score per gene and pool), for weighted targets
        gt_f <- file.path(tg$root[i], "features", "gene_table.tsv")
        sc <- if (file.exists(gt_f)) unique(fread(gt_f)[pool == tg$pool[i], .(gene, score)])[!duplicated(gene)] else data.table(gene = character(0), score = numeric(0))
        real <- rbindlist(lapply(folds, function(k) rbindlist(lapply(c("damaging", "adaptive"), function(cl) {
                f <- file.path(tg$root[i], "features", sprintf("%s_%s_rep%d_fold%d.tsv", tg$pool[i], cl, a$rep, k))
                if (!file.exists(f)) stop("Missing ", f)
                data.table(target = t_name, b = 0L, fold = k, class = cl, gene = fread(f)$gene)
        }))))
        real <- merge(real, sc, by = "gene", all.x = TRUE)
        sets[[length(sets) + 1]] <- real[, .(target, b, fold, class, gene, score)]
        # one class per gene (a gene whose class differs between folds keeps the class of its first fold)
        rg <- merge(real[order(fold), .(class = class[1], score = score[1]), by = gene], prof, by = "gene")
        pool_bg <- bg_prof[!gene %in% rg$gene]
        chk <- merge(rg[, .(N = .N), by = .(n_folds, dir)], pool_bg[, .(avail = .N), by = .(n_folds, dir)], by = c("n_folds", "dir"), all.x = TRUE)
        if (any(is.na(chk$avail) | chk$avail < chk$N)) stop("Background too small for ", t_name)
        setkey(pool_bg, n_folds, dir)
        strata <- split(rg, by = c("n_folds", "dir"))
        for (b in seq_len(a$n)) {
                # stratified draw without replacement: each drawn gene replaces one real gene with the same
                # (folds called, direction) profile and takes its class and its causality score
                pick <- rbindlist(lapply(strata, function(st) {
                        cand <- pool_bg[.(st$n_folds[1], st$dir[1]), gene]
                        data.table(gene = cand[sample.int(length(cand), nrow(st))], class = st$class, score = st$score)
                }))
                # the set of a fold = the drawn genes called up / down in that fold
                sets[[length(sets) + 1]] <- merge(calls[, .(gene, fold)], pick, by = "gene")[, .(target = t_name, b = b, fold, class, gene, score)]
        }
}
sets <- rbindlist(sets)
dirs <- merge(sets, calls[, .(gene, fold, call_final)], by = c("gene", "fold"))
per <- dirs[, .(n_genes = .N, n_up = sum(call_final == "up"), n_down = sum(call_final == "down")), by = .(target, b, fold, class)]
sizes <- merge(per[b == 0, .(target, fold, class, real_genes = n_genes, real_up = n_up, real_down = n_down)],
               per[b > 0, .(random_genes_mean = round(mean(n_genes), 1), random_genes_min = min(n_genes), random_genes_max = max(n_genes),
                            random_up_mean = round(mean(n_up), 1)), by = .(target, fold, class)], by = c("target", "fold", "class"))
fwrite(sets, file.path(a$out, "random_sets.tsv.gz"), sep = "\t")
fwrite(sizes, file.path(a$out, "random_sets_sizes.tsv"), sep = "\t")
print(sizes[fold == folds[1]], row.names = FALSE)
# how similar a replicate's sets are across folds (real sets: b = 0)
ov <- sets[, .(n_folds = uniqueN(fold)), by = .(target, b, class, gene)][, .(in_all_folds = mean(n_folds == length(folds))), by = .(target, real = b == 0)]
cat("\nShare of a set's genes present in every fold:\n"); print(ov[order(target, -real)], row.names = FALSE)
