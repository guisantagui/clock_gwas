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
# --mask_regions (sensitivity analysis, 2026-12-22): genes in long-range LD     #
# regions are left out of every set. A gene is masked if its position or any   #
# of its lead instrument SNPs (top_id of its evidence pairs) lies in a region. #
# Regions used: MHC 6:25000000-34000000, 17q21.31 inversion                    #
# 17:45000000-47000000, APOE 19:43600000-45100000 (GRCh38).                    #
#                                                                              #
# Output: <out>/<pool>_<class>_rep<r>_fold<k>.tsv (gene, penalty),             #
# <out>/counts.tsv, and <out>/gene_table.tsv (one row per pool x fold x gene:  #
# class, trend, MR sign, position, lead SNPs, outcomes by MR sign; input of    #
# 06d_locus_tiers.R).                                                          #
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
p <- add_argument(p, "--include_outcomes", help = "If given, only these outcomes are used (comma-separated; outcome family sets, scripts/family_clocks).",
                  default = NA)
p <- add_argument(p, "--exclude_exposures", help = "Regex of exposures not used.", default = "cerebell")
p <- add_argument(p, "--tau", help = "Ying penalty exponent.", default = 0.3)
p <- add_argument(p, "--out", help = "Output dir.", default = "results/mr/full/clock_test_v6/features")
p <- add_argument(p, "--exp_dir", help = "Exposure root (<source>/<set>/genes.tsv.gz: gene positions).",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures")
p <- add_argument(p, "--mask_regions", help = "Regions left out, chr:from-to comma-separated (GRCh38), e.g. 6:25000000-34000000,17:45000000-47000000,19:43600000-45100000.",
                  default = NA)
a <- parse_args(p)

dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
excl_out <- strsplit(a$exclude_outcomes, ",")[[1]]

mr <- fread(a$mr, select = c("outcome", "exposure", "gene", "symbol", "b", "se", "fdr", "PP4", "PP3", "top_id", "chr"))
mr <- mr[!outcome %in% excl_out & !grepl(a$exclude_exposures, exposure) & !is.na(fdr)]
if (!is.na(a$include_outcomes)) {
        inc <- strsplit(a$include_outcomes, ",")[[1]]
        if (!all(inc %in% mr$outcome)) stop("--include_outcomes not in the MR results (or excluded): ", paste(setdiff(inc, mr$outcome), collapse = ", "))
        mr <- mr[outcome %in% inc]
}
mr[, top_pos := as.numeric(sub("^[^:]+:([0-9]+):.*$", "\\1", top_id))]
message("MR pairs used: ", nrow(mr), " | outcomes: ", paste(sort(unique(mr$outcome)), collapse = ","))

pools <- list(
        strict = mr[fdr < 0.05 & !is.na(PP4) & PP4 >= 0.8],
        lenient = mr[fdr < 0.05 & !is.na(PP4) & !is.na(PP3) & PP4 > PP3],
        ying = mr[fdr < 0.05])

# Gene positions: MetaBrain GENE_POS, else the middle of the GTEx cis window, else (below) the
# median position of the gene's lead instrument SNPs.
gp <- rbindlist(lapply(list.files(a$exp_dir, pattern = "^genes\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE), function(f) {
        x <- fread(f)
        if ("GENE_POS" %in% names(x)) x[!is.na(GENE_POS), .(gene = GENE, gchr = as.character(CHR), gpos = as.numeric(GENE_POS), src = 1L)]
        else if (all(c("WIN_LO", "WIN_HI") %in% names(x))) x[, .(gene = GENE, gchr = as.character(CHR), gpos = (WIN_LO + WIN_HI) / 2, src = 2L)]
        else NULL
}))
gp <- gp[order(src)][!duplicated(gene), .(gene, gchr, gpos)]

mask <- NULL
if (!is.na(a$mask_regions)) {
        mask <- rbindlist(lapply(strsplit(a$mask_regions, ",")[[1]], function(r) {
                x <- regmatches(r, regexec("^(chr)?([0-9XY]+):([0-9]+)-([0-9]+)$", r))[[1]]
                if (length(x) != 5) stop("Bad region: ", r)
                data.table(chr = x[3], from = as.numeric(x[4]), to = as.numeric(x[5]))
        }))
}
in_mask <- function(chr, pos) {
        if (is.null(mask)) return(rep(FALSE, length(pos)))
        o <- rep(FALSE, length(pos))
        for (i in seq_len(nrow(mask))) o <- o | (!is.na(pos) & chr == mask$chr[i] & pos >= mask$from[i] & pos <= mask$to[i])
        o
}
gene_evidence <- lapply(names(pools), function(pn) {
        d <- pools[[pn]]
        g <- d[, .(pos = sum(b > 0), neg = sum(b < 0),
                   c = suppressWarnings(max(abs(b / se) * PP4, na.rm = TRUE)),
                   symbol = symbol[1], chr = as.character(chr[1]), lead_pos = median(top_pos, na.rm = TRUE),
                   lead_masked = any(in_mask(as.character(chr), top_pos)),
                   leads = paste(sort(unique(top_id)), collapse = ";"),
                   outcomes_pos = paste(sort(unique(outcome[b > 0])), collapse = ","),
                   outcomes_neg = paste(sort(unique(outcome[b < 0])), collapse = ","),
                   n_pairs = .N, n_exposures = uniqueN(exposure)), by = gene]
        g <- merge(g, gp, by = "gene", all.x = TRUE)
        g[, gene_pos := fifelse(!is.na(gpos) & gchr == chr, gpos, lead_pos)]
        g[, masked := lead_masked | in_mask(chr, gene_pos)]
        g[, c("gchr", "gpos", "lead_masked") := NULL]
        # genes whose pairs all lack coloc (c = -Inf) get the pool's lowest score; scores are
        # floored at 1% of the maximum so the top gene's penalty (min c)^tau is never ~0
        fl <- 0.01 * max(g$c[is.finite(g$c)])
        g[!is.finite(c), c := min(g$c[is.finite(g$c)])]
        g[c < fl, c := fl]
        g[, `:=`(pool = pn, mixed = pos > 0 & neg > 0, mr_sign = fifelse(pos > 0, 1, -1))]
})
gene_evidence <- rbindlist(gene_evidence)
if (!is.null(mask)) {
        message("Masked regions: ", a$mask_regions)
        print(gene_evidence[, .(genes = .N, masked = sum(masked)), by = pool])
        fwrite(gene_evidence[masked == TRUE, .(pool, gene, symbol, chr, gene_pos)], file.path(a$out, "masked_genes.tsv"), sep = "\t")
        gene_evidence <- gene_evidence[masked == FALSE]
}

calls <- fread(a$calls, select = c("gene", "rep", "fold", "call_final"))
counts <- list()
gene_table <- list()
for (k in as.integer(strsplit(a$folds, ",")[[1]])) {
        cf <- calls[rep == a$rep & fold == k & call_final %in% c("up", "down"),
                    .(gene, trend = fifelse(call_final == "up", 1, -1))]
        if (!nrow(cf)) stop("No calls for rep ", a$rep, " fold ", k)
        for (pn in names(pools)) {
                g <- merge(gene_evidence[pool == pn], cf, by = "gene")
                n_mixed <- g[mixed == TRUE, .N]
                g <- g[mixed == FALSE]
                g[, class := fifelse(trend == mr_sign, "damaging", "adaptive")]
                gene_table[[length(gene_table) + 1]] <- g[order(chr, gene_pos), .(pool, rep = a$rep, fold = k, gene, symbol,
                        class, trend, mr_sign, chr, gene_pos, leads, outcomes_pos, outcomes_neg, n_pairs, n_exposures, score = c)]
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
fwrite(rbindlist(gene_table), file.path(a$out, "gene_table.tsv"), sep = "\t")
print(counts, row.names = FALSE)
