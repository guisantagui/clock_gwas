################################################################################
# MR step 3c: exposure-side allele checks between sources (STATUS, "MR        #
# validation checks", 3b and 3c). Run after 03a (MetaBrain) and 03b (GTEx).    #
#                                                                              #
# 3c, eQTL sign agreement MetaBrain vs GTEx v10: for every gene, the MetaBrain #
#   top eQTL (gene, TOP_ID) is looked up in each GTEx tissue (03b writes those #
#   rows, chr<c>_mb_leads.tsv) and the signs of the two betas, both for A2,   #
#   are compared. All MetaBrain set x GTEx tissue pairs are tested; `matched`  #
#   marks the same region. Strata:                                             #
#     strong: MetaBrain p < 5e-8 and GTEx p < 1e-5 (should be ~100%);          #
#     nominal: MetaBrain p < 5e-8 and GTEx p < 0.05;                           #
#     egene_all: MetaBrain eGene (q < 0.05), any GTEx p.                       #
#   Agreement share, binomial test vs 50%, correlation of the Z scores.        #
#   Caveat: GTEx (v8 samples) is one of MetaBrain's datasets, so agreement and #
#   Z correlation are inflated as a replication measure; as an allele-coding  #
#   check they are not affected (a coding error flips signs either way).      #
# 3b, canonical eQTL: ERAP2 rs2248374, G allele -> alternative splicing and   #
#   NMD -> lower ERAP2: the G-allele beta must be negative in every source.   #
#                                                                              #
# Outputs (<out>, default results/mr/exposures/concordance/):                 #
#   lead_sign_agreement.tsv  one row per MetaBrain set x GTEx tissue x stratum #
#   discordant_strong_matched.tsv  genes discordant in the strong stratum,    #
#                                  matched pairs, for inspection              #
#   canonical_eqtls.tsv, summary.txt                                           #
#                                                                              #
# micromamba activate mr; Rscript scripts/mr/03c_exposure_concordance.R        #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
})
p <- arg_parser("MetaBrain vs GTEx v10 eQTL sign agreement + canonical eQTL check")
p <- add_argument(p, "--mb_dir", help = "MetaBrain exposures (03a)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures/metabrain")
p <- add_argument(p, "--gtex_dir", help = "GTEx v10 exposures (03b)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures/gtex_v10")
p <- add_argument(p, "--gtex_qc", help = "GTEx QC dir with chr<c>_mb_leads.tsv", default = "results/mr/exposures/gtex_v10")
p <- add_argument(p, "--out", help = "output dir", default = "results/mr/exposures/concordance")
a <- parse_args(p)
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)

mb_sets <- c("cortex", "cerebellum", "basalganglia", "hippocampus", "spinalcord")
tissues <- c("amygdala", "anterior_cingulate_cortex", "caudate", "cerebellar_hemisphere", "cerebellum", "cortex",
             "frontal_cortex", "hippocampus", "hypothalamus", "nucleus_accumbens", "putamen", "spinal_cord",
             "substantia_nigra")
matched <- data.table(set = c("cortex", "cortex", "cortex", "cerebellum", "cerebellum", "basalganglia",
                              "basalganglia", "basalganglia", "hippocampus", "spinalcord"),
                      tissue = c("cortex", "frontal_cortex", "anterior_cingulate_cortex", "cerebellum",
                                 "cerebellar_hemisphere", "caudate", "putamen", "nucleus_accumbens",
                                 "hippocampus", "spinal_cord"))

mb <- rbindlist(lapply(mb_sets, function(s)
    fread(file.path(a$mb_dir, s, "genes.tsv.gz"),
          select = c("GENE", "SYMBOL", "CHR", "TOP_ID", "TOP_A1", "TOP_A2", "TOP_FRQ", "TOP_BETA", "TOP_Z", "TOP_P", "EGENE"))[
        !is.na(TOP_ID)][, set := s]))
gt <- rbindlist(lapply(tissues, function(t) {
    f <- file.path(a$gtex_qc, t, sprintf("chr%d_mb_leads.tsv", 1:22))
    if (!all(file.exists(f))) stop("GTEx ", t, ": missing chr*_mb_leads.tsv (run 03b)")
    rbindlist(lapply(f, fread))[, tissue := t]
}))
setnames(gt, c("BETA", "SE", "Z", "P", "FRQ", "N"), paste0("G_", c("BETA", "SE", "Z", "P", "FRQ", "N")))

j <- merge(mb, gt, by.x = c("GENE", "TOP_ID"), by.y = c("GENE", "ID"), allow.cartesian = TRUE)
j[, agree := sign(TOP_BETA) == sign(G_BETA)]
j[, is_matched := paste(set, tissue) %chin% matched[, paste(set, tissue)]]

strata <- list(strong = quote(TOP_P < 5e-8 & G_P < 1e-5), nominal = quote(TOP_P < 5e-8 & G_P < 0.05),
               egene_all = quote(EGENE == 1))
res <- rbindlist(lapply(names(strata), function(k) j[eval(strata[[k]]), .(
    stratum = k, n = .N, agree = sum(agree), share = round(mean(agree), 4),
    binom_p = if (.N > 0) signif(binom.test(sum(agree), .N)$p.value, 3) else NA_real_,
    cor_z = round(cor(TOP_Z, G_Z), 3)), by = .(set, tissue, matched = is_matched)]))
setorder(res, -matched, set, tissue, stratum)
fwrite(res, file.path(a$out, "lead_sign_agreement.tsv"), sep = "\t")

disc <- j[is_matched & eval(strata$strong) & !agree,
          .(set, tissue, GENE, SYMBOL, ID = TOP_ID, A1 = TOP_A1, A2 = TOP_A2, MB_FRQ = TOP_FRQ, GTEX_FRQ = G_FRQ,
            MB_Z = TOP_Z, GTEX_Z = G_Z, MB_P = TOP_P, GTEX_P = G_P)]
fwrite(disc, file.path(a$out, "discordant_strong_matched.tsv"), sep = "\t")

# ---- 3b: canonical eQTL, ERAP2 rs2248374 (expected: G allele lowers ERAP2) --
canon <- data.table(gene = "ENSG00000164308", symbol = "ERAP2", rsid = "rs2248374", allele = "G", expected = -1)
tab <- function(f, region) {     # header is a plain first line (tabix -S 1), not printed by tabix -h
    r <- system2("tabix", c(f, region), stdout = TRUE)
    if (!length(r)) return(NULL)
    fread(text = c(readLines(gzcon(file(f, "rb")), n = 1), r), sep = "\t")
}
ck <- rbindlist(lapply(seq_len(nrow(canon)), function(i) {
    cg <- canon[i]
    out <- list()
    pos <- NA_integer_
    for (s in mb_sets) {
        g <- fread(file.path(a$mb_dir, s, "genes.tsv.gz"))[GENE == cg$gene]
        if (!nrow(g)) next
        x <- tab(file.path(a$mb_dir, s, sprintf("chr%d.tsv.gz", g$CHR)), sprintf("%d:%d-%d", g$CHR, g$GENE_POS, g$GENE_POS))
        x <- x[GENE == cg$gene & SNP == cg$rsid]
        if (!nrow(x)) next
        pos <- x$BP[1]; chr <- x$CHR[1]
        out[[length(out) + 1]] <- x[, .(source = "MetaBrain", set = s, ID, A1, A2, BETA, Z, P)]
    }
    if (!is.na(pos)) for (t in tissues) {
        x <- tab(file.path(a$gtex_dir, t, sprintf("chr%d.tsv.gz", chr)), sprintf("%d:%d-%d", chr, pos, pos))
        if (is.null(x)) next
        x <- x[GENE == cg$gene]
        if (nrow(x)) out[[length(out) + 1]] <- x[, .(source = "GTEx_v10", set = t, ID, A1, A2, BETA, Z, P)]
    }
    r <- rbindlist(out)
    if (!nrow(r)) return(NULL)
    r[, `:=`(symbol = cg$symbol, rsid = cg$rsid, allele = cg$allele,
             z_allele = fifelse(A2 == cg$allele, Z, fifelse(A1 == cg$allele, -Z, NA_real_)))]
    r[, ok := sign(z_allele) == cg$expected]
    r
}))
fwrite(ck, file.path(a$out, "canonical_eqtls.tsv"), sep = "\t")

sink(file.path(a$out, "summary.txt"), split = TRUE)
cat("Exposure-side allele checks, MetaBrain vs GTEx v10 (", format(Sys.time()), ")\n\n", sep = "")
cat("== 3c: sign of the MetaBrain top eQTL in GTEx, matched regions ==\n")
print(res[matched == TRUE, !"matched"], nrows = 100)
cat("\n== same, all MetaBrain cortex x GTEx tissue pairs (strong stratum) ==\n")
print(res[set == "cortex" & stratum == "strong", !c("set", "stratum")], nrows = 100)
cat(sprintf("\nall pairs, strong stratum: agreement min %.4f, median %.4f\n",
            res[stratum == "strong", min(share)], res[stratum == "strong", median(share)]))
cat(sprintf("discordant genes in the strong stratum, matched pairs: %d (discordant_strong_matched.tsv)\n", nrow(disc)))
if (nrow(disc)) print(head(disc[order(-abs(MB_Z))], 15))
cat("\n== 3b: canonical eQTLs (z for the named allele; expected sign in canonical table) ==\n")
print(ck[, .(symbol, rsid, allele, source, set, ID, z_allele = round(z_allele, 2), P = signif(P, 3), ok)], nrows = 50)
sink()
