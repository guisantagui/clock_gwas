################################################################################
# Label validation 1: is the MR sign of a gene consistent on held-out outcomes? #
#                                                                              #
# The damaging / adaptive label uses one MR sign per gene (+ = higher          #
# expression, worse ageing), pooled over the outcomes where the gene has       #
# evidence. If that sign reflects "worse ageing" in general and not noise of   #
# one GWAS, the same instrument should point the same way on outcomes that     #
# did not contribute to the label.                                             #
#                                                                              #
# Per pool (strict / lenient / ying, as in 06a_feature_sets.R):                #
#   label sign   sign of the gene's evidence pairs (genes with both signs are  #
#                left out, as in 06a);                                         #
#   discovery    the outcome groups (below) in which the gene has evidence;    #
#   held-out     every outcome of the other groups, including the outcomes     #
#                not used for the classification (ALS, stroke, IEAA / EEAA,    #
#                brain age GM / WM). The MR estimate is read from the eQTL set #
#                that gave the gene's strongest evidence pair (same            #
#                instrument), whatever its significance.                       #
#   signed z     label sign x (b / se) of the held-out pair; concordant if > 0. #
#                Expected under no consistency: 50% concordant, mean 0.        #
# Genes are grouped in loci (lead SNPs < --window apart); P values and         #
# confidence intervals are at locus level (t test on locus means; locus        #
# bootstrap), because neighbouring genes share instruments.                    #
#                                                                              #
# Outcome groups: outcomes of one group share the sample and / or are built    #
# from each other, so they never count as held-out for each other. Groups      #
# without UK Biobank participants (lbd, als, eaa; assumption from the source   #
# papers) are also reported alone: between the other groups UK Biobank overlap #
# can add a small positive correlation of the estimates.                       #
#                                                                              #
# Output (<out>/): heldout_pairs.tsv.gz, heldout_summary.tsv,                  #
# heldout_by_group.tsv, heldout_summary.txt.                                   #
#   micromamba activate mr   (or conda r-4.3.1: data.table + argparser)        #
#   Rscript scripts/label_validation/01_heldout_outcome_consistency.R          #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})

p <- arg_parser("MR sign consistency on held-out outcomes.")
p <- add_argument(p, "--mr", help = "MR main results (05d).", default = "results/mr/full/summary/main_results.tsv.gz")
p <- add_argument(p, "--gene_table", help = "06a gene_table.tsv (damaging / adaptive sets; fold 0 is used).",
                  default = "results/mr/full/clock_test_v6/features/gene_table.tsv")
p <- add_argument(p, "--exclude_outcomes", help = "Outcomes not used for the classification (as in 06a).",
                  default = "als,stroke_any,stroke_is,stroke_svs,ieaa,eeaa,brainage_gm,brainage_wm")
p <- add_argument(p, "--exclude_exposures", help = "Regex of exposures not used.", default = "cerebell")
p <- add_argument(p, "--window", help = "Genes with lead SNPs closer than this (bp) form one locus.", default = 1e6)
p <- add_argument(p, "--n_boot", help = "Locus bootstrap replicates.", default = 2000L)
p <- add_argument(p, "--seed", help = "Seed of the bootstrap.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/label_validation/heldout_outcomes")
a <- parse_args(p)
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
set.seed(a$seed)
options(width = 250)

# Outcome groups (same sample or derived from each other). no_ukb: no UK Biobank participants.
grp <- rbind(
        data.table(group = "ageing", no_ukb = FALSE, outcome = c("gip1", "gip1adj", "healthy_ageing", "parental_lifespan",
                   "longevity90", "healthspan", "frailty", "selfrated_health")),
        data.table(group = "brain_mri", no_ukb = FALSE, outcome = c("brainage_gwm", "brainage_gm", "brainage_wm", "big40_grey",
                   "big40_brain", "big40_hippo_l", "big40_hippo_r", "big40_vent_l", "big40_vent_r", "big40_wmh")),
        data.table(group = "intelligence", no_ukb = FALSE, outcome = "intelligence"),
        data.table(group = "decline", no_ukb = FALSE, outcome = c("cog_decline", "phys_decline")),
        data.table(group = "ad", no_ukb = FALSE, outcome = "ad"),
        data.table(group = "pd", no_ukb = FALSE, outcome = "pd"),
        data.table(group = "lbd", no_ukb = TRUE, outcome = "lbd"),
        data.table(group = "als", no_ukb = TRUE, outcome = "als"),
        data.table(group = "stroke", no_ukb = FALSE, outcome = c("stroke_any", "stroke_is", "stroke_svs")),
        data.table(group = "eaa", no_ukb = TRUE, outcome = c("ieaa", "eeaa")))

mr <- fread(a$mr, select = c("outcome", "exposure", "gene", "symbol", "b", "se", "fdr", "PP4", "PP3", "top_id", "chr"))
mr <- mr[!grepl(a$exclude_exposures, exposure) & !is.na(b) & !is.na(se) & se > 0]
miss <- setdiff(unique(mr$outcome), grp$outcome)
if (length(miss)) stop("Outcomes without a group: ", paste(miss, collapse = ", "))
mr <- merge(mr, grp, by = "outcome")
mr[, `:=`(z = b / se, top_pos = as.numeric(sub("^[^:]+:([0-9]+):.*$", "\\1", top_id)))]
excl <- strsplit(a$exclude_outcomes, ",")[[1]]
cls <- mr[!outcome %in% excl & !is.na(fdr)]
pools <- list(strict = cls[fdr < 0.05 & !is.na(PP4) & PP4 >= 0.8],
              lenient = cls[fdr < 0.05 & !is.na(PP4) & !is.na(PP3) & PP4 > PP3],
              ying = cls[fdr < 0.05])

sets <- if (file.exists(a$gene_table)) fread(a$gene_table)[fold == 0, .(pool, gene, class)] else NULL

pairs <- rbindlist(lapply(names(pools), function(pn) {
        ev <- pools[[pn]]
        g <- ev[, .(pos = sum(b > 0), neg = sum(b < 0), top_exposure = exposure[which.max(abs(z))],
                    chr = chr[1], lead_pos = median(top_pos), disc_groups = paste(sort(unique(group)), collapse = ","),
                    n_disc_outcomes = uniqueN(outcome)), by = .(gene, symbol)]
        g <- g[!(pos > 0 & neg > 0)]
        g[, label_sign := fifelse(pos > 0, 1, -1)]
        g <- g[order(chr, lead_pos)]
        g[, locus := cumsum(c(TRUE, diff(lead_pos) > a$window | chr[-1] != chr[-.N]))]
        h <- merge(mr[, .(gene, exposure, outcome, group, no_ukb, z)],
                   g[, .(gene, symbol, top_exposure, label_sign, locus, disc_groups, n_disc_outcomes)],
                   by.x = c("gene", "exposure"), by.y = c("gene", "top_exposure"))
        h <- h[!mapply(function(gr, dg) gr %in% strsplit(dg, ",")[[1]], group, disc_groups)]
        h[, `:=`(pool = pn, signed_z = label_sign * z, classification_outcome = !outcome %in% excl)]
        if (!is.null(sets)) h <- merge(h, sets[pool == pn, .(gene, class)], by = "gene", all.x = TRUE) else h[, class := NA_character_]
        h
}))
fwrite(pairs, file.path(a$out, "heldout_pairs.tsv.gz"), sep = "\t")

# Statistics at locus level
stat <- function(x) {
        if (!nrow(x)) return(NULL)
        loc <- x[, .(m = mean(signed_z), conc = mean(signed_z > 0), n = .N), by = locus]
        boot <- replicate(a$n_boot, { i <- sample(nrow(loc), replace = TRUE); sum(loc$conc[i] * loc$n[i]) / sum(loc$n[i]) })
        sig <- x[abs(z) > 1.96]
        data.table(pairs = nrow(x), genes = uniqueN(x$gene), loci = nrow(loc),
                   concordant = mean(x$signed_z > 0), conc_lo = quantile(boot, 0.025), conc_hi = quantile(boot, 0.975),
                   mean_signed_z = mean(x$signed_z),
                   p_locus = if (nrow(loc) > 2) t.test(loc$m)$p.value else NA_real_,
                   pairs_nominal = nrow(sig), concordant_nominal = if (nrow(sig)) mean(sig$signed_z > 0) else NA_real_)
}
subsets <- list("all genes with evidence" = function(x) x,
                "genes in the damaging / adaptive sets" = function(x) x[!is.na(class)],
                "damaging set" = function(x) x[class %in% "damaging"],
                "adaptive set" = function(x) x[class %in% "adaptive"])
scopes <- list("all held-out outcomes" = function(x) x,
               "held-out classification outcomes" = function(x) x[classification_outcome == TRUE],
               "held-out outcomes not used for the classification" = function(x) x[classification_outcome == FALSE],
               "held-out groups without UK Biobank (lbd, als, eaa)" = function(x) x[no_ukb == TRUE])
summ <- rbindlist(lapply(names(pools), function(pn) rbindlist(lapply(names(subsets), function(sn) rbindlist(lapply(names(scopes), function(sc) {
        r <- stat(scopes[[sc]](subsets[[sn]](pairs[pool == pn])))
        if (is.null(r)) NULL else cbind(pool = pn, genes_subset = sn, heldout = sc, r)
}))))))
fwrite(summ, file.path(a$out, "heldout_summary.tsv"), sep = "\t")
byg <- rbindlist(lapply(names(pools), function(pn) rbindlist(lapply(unique(grp$group), function(gr) {
        r <- stat(pairs[pool == pn & group == gr])
        if (is.null(r)) NULL else cbind(pool = pn, heldout_group = gr, r)
}))))
fwrite(byg, file.path(a$out, "heldout_by_group.tsv"), sep = "\t")

show <- function(x) {
        x <- copy(x)
        x[, `:=`(concordant = sprintf("%.1f%% (%.1f-%.1f)", 100 * concordant, 100 * conc_lo, 100 * conc_hi),
                 mean_signed_z = round(mean_signed_z, 3), p_locus = signif(p_locus, 2),
                 nominal = sprintf("%s of %d", ifelse(is.na(concordant_nominal), "-", sprintf("%.1f%%", 100 * concordant_nominal)), pairs_nominal))]
        x[, c("conc_lo", "conc_hi", "pairs_nominal", "concordant_nominal") := NULL]
        as.data.frame(x)
}
sink(file.path(a$out, "heldout_summary.txt"), split = TRUE)
cat(sprintf("MR sign consistency on held-out outcomes (%s)\nMR results: %s\n", format(Sys.time(), "%F %T"), a$mr),
    "concordant = share of held-out gene x outcome pairs whose MR estimate has the sign of the gene's label\n",
    "(95% interval: locus bootstrap); expected 50% without consistency. mean_signed_z: mean of label sign x z\n",
    "(expected 0); p_locus: t test of the locus means. nominal = concordance among held-out pairs with |z| > 1.96.\n", sep = "")
for (pn in names(pools)) {
        cat(sprintf("\n===== pool: %s =====\n", pn))
        print(show(summ[pool == pn, -"pool"]), row.names = FALSE)
        cat("\nBy held-out outcome group (all genes with evidence):\n")
        print(show(byg[pool == pn, -"pool"]), row.names = FALSE)
}
sink()
