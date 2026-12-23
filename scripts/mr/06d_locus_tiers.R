################################################################################
# Damaging / adaptive gene sets: locus and confidence-tier annotation.         #
#                                                                              #
# Several supported genes can rest on one GWAS signal (shared eQTL variant or  #
# LD). SNP -> expression is real for each of them, but expression -> outcome   #
# is not established for each: a co-regulated neighbour of the true gene       #
# passes MR and colocalisation with the same SNP (bystander), and its          #
# damaging / adaptive label is then uninformative. Nothing is filtered here:   #
# every gene of 06a's gene_table.tsv is annotated.                             #
#                                                                              #
# Per pool x fold:                                                             #
#   locus       genes chained when < --window apart (gene position).           #
#   signal      LD (r2, 1000G EUR) between the lead instrument SNPs of the     #
#               genes of a locus; two genes share a signal if any pair of     #
#               their lead SNPs has r2 >= --r2_shared. Lead SNPs missing from  #
#               the LD reference count as shared (not resolvable).             #
#   route       for loci with both classes, how they arise: same MR sign and   #
#               opposite age trends / opposite MR sign on a shared outcome /   #
#               opposite MR sign on different outcomes only.                   #
#   region      long-range LD region (--regions): MHC, 17q21.31, APOE.         #
#   tier        A: only supported gene of its locus, or its signal is distinct #
#                  from every other supported gene of the locus;               #
#               B: shares its signal only with genes of the same class;        #
#               C: shares its signal with a gene of the other class, or lies   #
#                  in a long-range LD region.                                  #
# Tier A is not proof of causality (the bystander can be the only eQTL gene    #
# tested); independent evidence (burden tests, pQTL, locus-to-gene scores) is  #
# not included yet.                                                            #
#                                                                              #
# Needs plink 1.9 (micromamba env mr). Output: <features>/locus_tiers.tsv,     #
# <features>/locus_tiers_summary.txt.                                          #
#   Rscript scripts/mr/06d_locus_tiers.R [--features <dir>] [--folds 0]        #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})

p <- arg_parser("Locus and tier annotation of the damaging / adaptive gene sets.")
p <- add_argument(p, "--features", help = "06a output dir (gene_table.tsv).", default = "results/mr/full/clock_test_v6/features")
p <- add_argument(p, "--folds", help = "Comma-separated folds to annotate.", default = "0")
p <- add_argument(p, "--window", help = "Genes closer than this (bp) are chained into one locus.", default = 1e6)
p <- add_argument(p, "--r2_shared", help = "Lead SNPs with r2 >= this share a signal.", default = 0.2)
p <- add_argument(p, "--ld", help = "LD reference (plink, chr<N>.bed/bim/fam).",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR")
p <- add_argument(p, "--regions", help = "Long-range LD regions, name=chr:from-to comma-separated (GRCh38).",
                  default = "MHC=6:25000000-34000000,17q21.31=17:45000000-47000000,APOE=19:43600000-45100000")
a <- parse_args(p)

gt <- fread(file.path(a$features, "gene_table.tsv"), colClasses = list(character = c("chr", "outcomes_pos", "outcomes_neg", "leads")))
gt <- gt[fold %in% as.integer(strsplit(a$folds, ",")[[1]])]
if (!nrow(gt)) stop("No genes for folds ", a$folds)

reg <- rbindlist(lapply(strsplit(a$regions, ",")[[1]], function(r) {
        x <- regmatches(r, regexec("^([^=]+)=(chr)?([0-9XY]+):([0-9]+)-([0-9]+)$", r))[[1]]
        if (length(x) != 6) stop("Bad region: ", r)
        data.table(name = x[2], chr = x[4], from = as.numeric(x[5]), to = as.numeric(x[6]))
}))
region_of <- function(chr, pos, leads) {
        lp <- lapply(strsplit(leads, ";"), function(l) as.numeric(sub("^[^:]+:([0-9]+):.*$", "\\1", l)))
        o <- rep(NA_character_, length(pos))
        for (i in seq_len(nrow(reg))) {
                hit <- chr == reg$chr[i] & ((pos >= reg$from[i] & pos <= reg$to[i]) |
                        sapply(lp, function(x) any(x >= reg$from[i] & x <= reg$to[i])))
                o[hit %in% TRUE] <- reg$name[i]
        }
        o
}

# r2 between SNPs of one chromosome (1000G EUR); SNPs not in the reference are absent from the result
tmp <- tempfile("ld_"); dir.create(tmp)
ld_r2 <- function(chr, snps) {
        snps <- unique(snps)
        if (length(snps) < 2) return(NULL)
        writeLines(snps, file.path(tmp, "snps.txt"))
        r <- system2("plink", c("--bfile", file.path(a$ld, paste0("chr", chr)), "--extract", file.path(tmp, "snps.txt"),
                                "--r2", "square", "--write-snplist", "--silent", "--threads", "1", "--out", file.path(tmp, "ld")),
                     stdout = TRUE, stderr = TRUE)
        if (!is.null(attr(r, "status")) || !file.exists(file.path(tmp, "ld.snplist"))) return(NULL)
        ids <- readLines(file.path(tmp, "ld.snplist"))
        if (length(ids) < 2) return(NULL)
        m <- as.matrix(fread(file.path(tmp, "ld.ld"), header = FALSE))
        dimnames(m) <- list(ids, ids)
        m
}

annotate <- function(g) {
        g <- g[order(chr, gene_pos)]
        g[, locus := cumsum(c(TRUE, diff(gene_pos) > a$window | chr[-1] != chr[-.N]))]
        g[, region := region_of(chr, gene_pos, leads)]
        g[, `:=`(n_genes_locus = .N, both_classes_locus = uniqueN(class) == 2), by = locus]
        g[, `:=`(n_shared = 0L, shares_other_class = FALSE, max_r2_other_gene = NA_real_, shared_with = "", route = NA_character_,
                 leads_in_ref = NA)]
        for (L in g[n_genes_locus > 1, unique(locus)]) {
                idx <- which(g$locus == L)
                leads <- strsplit(g$leads[idx], ";")
                m <- ld_r2(g$chr[idx[1]], unlist(leads))
                for (i in seq_along(idx)) {
                        ok_i <- !is.null(m) && all(leads[[i]] %in% rownames(m))
                        g$leads_in_ref[idx[i]] <- ok_i
                        sh <- character(0); mx <- NA_real_; oc <- FALSE
                        for (j in setdiff(seq_along(idx), i)) {
                                ok_j <- !is.null(m) && all(leads[[j]] %in% rownames(m))
                                li <- intersect(leads[[i]], rownames(m)); lj <- intersect(leads[[j]], rownames(m))
                                r2 <- if (length(li) && length(lj)) max(m[li, lj], na.rm = TRUE) else NA_real_
                                same_snp <- length(intersect(leads[[i]], leads[[j]])) > 0
                                if (same_snp) r2 <- 1
                                mx <- max(mx, r2, na.rm = TRUE); if (!is.finite(mx)) mx <- NA_real_
                                # shared unless every lead SNP of both genes is in the reference and all r2 are below the limit
                                shared <- same_snp || is.na(r2) || r2 >= a$r2_shared || !(ok_i && ok_j)
                                if (shared) { sh <- c(sh, g$symbol[idx[j]]); if (g$class[idx[j]] != g$class[idx[i]]) oc <- TRUE }
                        }
                        g$n_shared[idx[i]] <- length(sh); g$shares_other_class[idx[i]] <- oc
                        g$max_r2_other_gene[idx[i]] <- mx; g$shared_with[idx[i]] <- paste(sh, collapse = ",")
                }
                if (g$both_classes_locus[idx[1]]) {
                        x <- g[idx]
                        route <- if (uniqueN(x$mr_sign) == 1) "same MR sign, opposite age trends" else {
                                op <- unique(unlist(strsplit(x$outcomes_pos, ","))); on <- unique(unlist(strsplit(x$outcomes_neg, ",")))
                                if (length(intersect(op, on))) "opposite MR sign on a shared outcome" else "opposite MR sign, different outcomes only"
                        }
                        g$route[idx] <- route
                }
        }
        g[, tier := fifelse(!is.na(region) | shares_other_class, "C", fifelse(n_shared > 0, "B", "A"))]
        g[, tier_reason := fifelse(!is.na(region), paste0("long-range LD region (", region, ")"),
                           fifelse(shares_other_class, "shares its signal with a gene of the other class",
                           fifelse(n_shared > 0, "shares its signal with genes of the same class",
                           fifelse(n_genes_locus == 1, "only supported gene of its locus", "signal distinct from the other genes of its locus"))))]
        g
}

res <- rbindlist(lapply(split(gt, by = c("pool", "fold")), annotate))
unlink(tmp, recursive = TRUE)
out_cols <- c("pool", "rep", "fold", "gene", "symbol", "class", "trend", "mr_sign", "chr", "gene_pos", "locus", "n_genes_locus",
              "both_classes_locus", "route", "region", "n_shared", "shared_with", "shares_other_class", "max_r2_other_gene",
              "leads_in_ref", "tier", "tier_reason", "leads", "outcomes_pos", "outcomes_neg", "n_pairs", "n_exposures", "score")
fwrite(res[, ..out_cols], file.path(a$features, "locus_tiers.tsv"), sep = "\t")

sink(file.path(a$features, "locus_tiers_summary.txt"), split = TRUE)
cat(sprintf("Locus and tier annotation (%s). Loci: genes < %s bp apart; shared signal: lead SNPs r2 >= %s (1000G EUR).\nRegions: %s\n",
            format(Sys.time(), "%F %T"), format(a$window, scientific = FALSE), a$r2_shared, a$regions))
for (k in sort(unique(res$fold))) {
        x <- res[fold == k]
        cat(sprintf("\n===== fold %d =====\n\n== Loci ==\n", k))
        print(x[, .(genes = .N, loci = uniqueN(locus), multi_gene_loci = uniqueN(locus[n_genes_locus > 1]),
                    genes_in_multi = sum(n_genes_locus > 1), loci_both_classes = uniqueN(locus[both_classes_locus]),
                    genes_in_both = sum(both_classes_locus)), by = pool], row.names = FALSE)
        cat("\n== Genes per tier and class ==\n")
        print(dcast(x[, .N, by = .(pool, class, tier)], pool + class ~ tier, value.var = "N", fill = 0), row.names = FALSE)
        cat("\n== Tier reasons ==\n")
        print(dcast(x[, .N, by = .(pool, tier, tier_reason)], tier + tier_reason ~ pool, value.var = "N", fill = 0), row.names = FALSE)
        cat("\n== Loci with both classes, by route ==\n")
        print(dcast(unique(x[both_classes_locus == TRUE, .(pool, locus, route)])[, .N, by = .(pool, route)], route ~ pool, value.var = "N", fill = 0), row.names = FALSE)
        cat("\n== Genes in long-range LD regions ==\n")
        print(x[!is.na(region), .(genes = paste(sprintf("%s (%s)", symbol, class), collapse = ", ")), by = .(pool, region)], row.names = FALSE)
        cat("\n== Multi-gene loci where LD resolves at least one gene (tier A within a multi-gene locus) ==\n")
        print(x[n_genes_locus > 1, .(multi_gene_loci = uniqueN(locus), genes = .N, genes_distinct_signal = sum(tier == "A"),
                                     genes_lead_not_in_ref = sum(!leads_in_ref)), by = pool], row.names = FALSE)
}
sink()
