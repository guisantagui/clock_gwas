################################################################################
# MR step 3a: MetaBrain cis-eQTL exposures -> project format (GRCh38)         #
#                                                                              #
# Two modes:                                                                   #
#   --set <set> --chr <c>   one MetaBrain set x autosome (SLURM array task):  #
#                           harmonise every tested SNP-gene pair;             #
#   --set <set> --genes     after all 22 chromosomes: gene table from the      #
#                           MetaBrain TopEffects file + per-chromosome stats,  #
#                           and the QC summary of the set.                     #
#                                                                              #
# Input: de Klein et al. 2023 (2021-07-23 release), GRCh38, SNVs only.         #
#   Per chromosome: all cis SNP-gene pairs; columns SNPAlleles "X/Y" and       #
#   SNPEffectAllele (always Y). X is not always the GRCh38 reference (~10% of  #
#   rows have Y = REF), so alleles are set from the FASTA here.               #
#                                                                              #
# Harmonisation (same convention as the outcomes, scripts/mr/README.md):      #
#   A1 = GRCh38 reference allele, A2 = the other allele = EFFECT allele;       #
#   BETA, Z and FRQ (A2 frequency) are flipped where MetaBrain's effect allele #
#   is the reference. Rows where neither allele is the reference are dropped  #
#   (counted in the QC). ID = CHR:BP:A1:A2, the key of the LD panel.          #
#   GENE = Ensembl ID without version. DIST = BP - GENE_POS (MetaBrain's       #
#   gene position). All tested SNPs are kept (window restriction, instrument  #
#   thresholds and clumping are decided in the pilot, STATUS aim 5 item 4).   #
#                                                                              #
# Output (per set, on scratch):                                                #
#   <out>/<set>/chr<c>.tsv.gz(.tbi)  sorted by GENE_POS, GENE, BP; bgzipped,   #
#     tabix on GENE_POS (columns CHR, GENE_POS) like the MetaBrain files: one  #
#     gene = tabix <c>:<GENE_POS>-<GENE_POS>, then filter GENE.                #
#     Columns: CHR GENE_POS GENE SYMBOL STRAND BP DIST ID SNP A1 A2 FRQ BETA SE#
#     Z P N N_DATASETS IN_LDREF  (SNP = rsID or NA).                          #
#   <out>/<set>/genes.tsv.gz  one row per gene: MetaBrain top eQTL            #
#     (harmonised), gene-level permutation p / q-value / nominal threshold,   #
#     EGENE (q < 0.05), number of SNPs tested / in the LD panel / p < 5e-8.   #
#   <qc>/<set>/chr<c>_qc.tsv, chr<c>_genes.tsv; <qc>/<set>/summary.txt.      #
#                                                                              #
# Checks: REF match; A2 frequency vs 1000 Genomes EUR ALT frequency           #
#   (correlation, |diff| > 0.2, also for palindromic SNPs); rs429358 (APOE e4, #
#   C = ALT) frequency ~0.14; top eQTL per gene in the chromosome files =      #
#   TopEffects top SNP after harmonisation (same SNP, same BETA).             #
#                                                                              #
# Run through 03a_exposures_metabrain.sh (scripts/mr/README.md, step 3).       #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
    library(Rsamtools)
    library(Biostrings)
})

p <- arg_parser("MetaBrain cis-eQTLs -> GRCh38 project format")
p <- add_argument(p, "--set", help = "cortex | cerebellum | basalganglia | hippocampus | spinalcord")
p <- add_argument(p, "--chr", help = "autosome 1-22 (chromosome mode)", type = "integer", default = NA)
p <- add_argument(p, "--genes", help = "gene-table + summary mode (after all chromosomes)", flag = TRUE)
p <- add_argument(p, "--in_dir", help = "MetaBrain download",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl/metabrain")
p <- add_argument(p, "--out_dir", help = "harmonised exposures",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures/metabrain")
p <- add_argument(p, "--qc_dir", help = "QC tables and summary", default = "results/mr/exposures/metabrain")
p <- add_argument(p, "--fasta", help = "GRCh38 FASTA (chrN contigs, .fai)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/reference/Homo_sapiens_assembly38.fasta")
p <- add_argument(p, "--ldref", help = "LD panel dir with chrN.afreq",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR")
p <- add_argument(p, "--calls", help = "final age-trend calls (fold 0), for the overlap in the summary",
                  default = "results/age_trend/granular_v2/calls_final_full.tsv.gz")
p <- add_argument(p, "--threads", help = "data.table threads", type = "integer", default = 4)
a <- parse_args(p)
setDTthreads(a$threads)

prefix <- c(cortex = "2021-07-23-cortex-EUR-80PCs", cerebellum = "2021-07-23-cerebellum-EUR-60PCs",
            basalganglia = "2021-07-23-basalganglia-EUR-30PCs",
            hippocampus = "2021-07-23-hippocampus-EUR-30PCs", spinalcord = "2021-07-23-spinalcord-EUR-20PCs")
if (!a$set %in% names(prefix)) stop("--set must be one of: ", paste(names(prefix), collapse = ", "))
out <- file.path(a$out_dir, a$set); qc <- file.path(a$qc_dir, a$set)
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(qc, recursive = TRUE, showWarnings = FALSE)

mb_cols <- c("Gene", "GeneChr", "GenePos", "GeneStrand", "GeneSymbol", "SNP", "SNPChr", "SNPPos",
             "SNPAlleles", "SNPEffectAllele", "SNPEffectAlleleFreq", "MetaP", "MetaPN", "MetaPZ",
             "MetaBeta", "MetaSE")

# MetaBrain rows -> A1 = REF, A2 = effect allele; returns the harmonised table
# (ref: named vector position -> GRCh38 base, for this chromosome)
harmonise <- function(x, ref) {
    x[, c("al_x", "al_y") := tstrsplit(SNPAlleles, "/", fixed = TRUE)]
    if (x[, any(SNPEffectAllele != al_y)]) stop("effect allele is not always the second allele")
    x[, REF := ref[as.character(SNPPos)]]
    x[, case := fifelse(al_x == REF, "x_ref", fifelse(al_y == REF, "y_ref", "no_ref"))]
    x <- x[case != "no_ref"]
    s <- x[, fifelse(case == "y_ref", -1, 1)]          # effect allele = REF -> flip to ALT
    x[, `:=`(A1 = REF, A2 = fifelse(case == "y_ref", al_x, al_y),
             BETA = MetaBeta * s, Z = MetaPZ * s,
             FRQ = fifelse(case == "y_ref", 1 - SNPEffectAlleleFreq, SNPEffectAlleleFreq))]
    x[, `:=`(CHR = as.integer(SNPChr), BP = as.integer(SNPPos), GENE = sub("\\..*$", "", Gene),
             SNP = fifelse(grepl("^rs", tstrsplit(SNP, ":", fixed = TRUE)[[3]]),
                           tstrsplit(SNP, ":", fixed = TRUE)[[3]], NA_character_))]
    x[, ID := paste(CHR, BP, A1, A2, sep = ":")]
    x[]
}

ref_bases <- function(chr, pos) {
    fa <- FaFile(a$fasta)
    len <- seqlengths(scanFaIndex(fa))[paste0("chr", chr)]
    s <- scanFa(fa, GRanges(paste0("chr", chr), IRanges(1, len)))[[1]]
    u <- sort(unique(pos))
    setNames(toupper(as.character(extractAt(s, IRanges(u, width = 1)))), u)
}

# ============================================================================
# chromosome mode
# ============================================================================
if (!a$genes) {
    cn <- a$chr
    if (is.na(cn) || !cn %in% 1:22) stop("--chr 1-22 needed (or --genes)")
    f <- file.path(a$in_dir, sprintf("%s-chr%d.txt.gz", prefix[[a$set]], cn))
    t0 <- Sys.time()
    x <- fread(cmd = paste("zcat", shQuote(f)), select = c(mb_cols, "NrDatasets"), sep = "\t")
    n_in <- nrow(x)
    if (x[, any(SNPChr != cn)]) stop("rows from another chromosome in ", f)
    if (x[, any(nchar(SNPAlleles) != 3)]) stop("non-SNV alleles in ", f, ": update harmonise()")
    cat(sprintf("%s chr%d: %d rows, %d genes read (%.1f min)\n", a$set, cn, n_in, uniqueN(x$Gene),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

    ref <- ref_bases(cn, x$SNPPos)
    x <- harmonise(x, ref)
    case_n <- c(n_in = n_in, x_ref = x[case == "x_ref", .N], y_ref_flipped = x[case == "y_ref", .N])
    case_n["no_ref_dropped"] <- n_in - nrow(x)

    # LD panel: membership and A2 vs 1000G EUR ALT frequency
    af <- fread(file.path(a$ldref, sprintf("chr%d.afreq", cn)), select = c("ID", "ALT_FREQS"))
    x[, IN_LDREF := ID %chin% af$ID]
    v <- unique(x[, .(ID, A1, A2, FRQ)], by = "ID")[af, on = "ID", nomatch = 0]
    v[, pal := paste0(A1, A2) %chin% c("AT", "TA", "CG", "GC")]
    fq <- v[, .(n_snps = .N, cor_frq = cor(FRQ, ALT_FREQS), n_diff_0.2 = sum(abs(FRQ - ALT_FREQS) > 0.2)),
            by = .(palindromic = pal)]

    # per-gene stats (genes mode compares the top SNP with TopEffects)
    g <- x[, {i <- which.max(abs(Z)); .(n_snps = .N, n_ldref = sum(IN_LDREF), n_p5e8 = sum(MetaP < 5e-8),
            dist_lo = min(BP - GenePos), dist_hi = max(BP - GenePos),
            top_id = ID[i], top_beta = BETA[i], top_z = Z[i])}, by = .(GENE)]
    fwrite(g, file.path(qc, sprintf("chr%d_genes.tsv", cn)), sep = "\t")

    apoe <- if (cn == 19) unique(x[BP == 44908684, .(ID, FRQ)]) else NULL
    qct <- data.table(set = a$set, chr = cn, t(case_n), n_snps_unique = uniqueN(x$ID),
                      share_in_ldref = round(x[, mean(IN_LDREF)], 4), n_genes = uniqueN(x$GENE),
                      frq_cor_nonpal = round(fq[palindromic == FALSE, cor_frq], 4),
                      frq_diff_nonpal = fq[palindromic == FALSE, n_diff_0.2],
                      frq_cor_pal = round(fq[palindromic == TRUE, cor_frq], 4),
                      frq_diff_pal = fq[palindromic == TRUE, n_diff_0.2],
                      apoe_e4_id = if (length(apoe)) apoe$ID[1] else NA,
                      apoe_e4_frq = if (length(apoe)) round(apoe$FRQ[1], 4) else NA)
    print(qct)

    x[, `:=`(GENE_POS = GenePos, SYMBOL = GeneSymbol, STRAND = GeneStrand, DIST = BP - GenePos,
             P = MetaP, N = MetaPN, N_DATASETS = NrDatasets)]
    setorder(x, GENE_POS, GENE, BP)
    o <- file.path(out, sprintf("chr%d.tsv", cn))
    fwrite(x[, .(CHR, GENE_POS, GENE, SYMBOL, STRAND, BP, DIST, ID, SNP, A1, A2, FRQ, BETA, SE = MetaSE,
                 Z, P, N, N_DATASETS, IN_LDREF = as.integer(IN_LDREF))], o, sep = "\t", na = "NA", quote = FALSE)
    if (file.exists(paste0(o, ".gz"))) file.remove(paste0(o, ".gz"))
    if (system2("bgzip", c("-f", "-@", a$threads, o)) != 0) stop("bgzip failed")
    if (system2("tabix", c("-f", "-S", "1", "-s", "1", "-b", "2", "-e", "2", paste0(o, ".gz"))) != 0)
        stop("tabix failed")
    fwrite(qct, file.path(qc, sprintf("chr%d_qc.tsv", cn)), sep = "\t")   # last: marks the task done
    cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    quit(save = "no")
}

# ============================================================================
# genes mode: gene table + summary
# ============================================================================
qf <- file.path(qc, sprintf("chr%d_qc.tsv", 1:22))
if (!all(file.exists(qf))) stop("missing chromosome results: ", paste(which(!file.exists(qf)), collapse = " "))
qct <- rbindlist(lapply(qf, fread))
gs <- rbindlist(lapply(file.path(qc, sprintf("chr%d_genes.tsv", 1:22)), fread))

top <- fread(cmd = paste("zcat", shQuote(file.path(a$in_dir, paste0(prefix[[a$set]], "-TopEffects.txt.gz")))),
             select = c(mb_cols, "NrTestedSNPs", "BetaAdjustedMetaP", "PvalueNominalThreshold", "qval"))
n_top_all <- nrow(top)
top <- top[SNPChr %in% as.character(1:22)]            # autosomes, as the chromosome files
n_top <- nrow(top)
top <- rbindlist(lapply(split(top, by = "SNPChr"), function(t) harmonise(t, ref_bases(t$SNPChr[1], t$SNPPos))))
genes <- top[, .(GENE, SYMBOL = GeneSymbol, CHR, GENE_POS = GenePos, STRAND = GeneStrand,
                 TOP_ID = ID, TOP_SNP = SNP, TOP_A1 = A1, TOP_A2 = A2, TOP_FRQ = FRQ, TOP_BETA = BETA,
                 TOP_SE = MetaSE, TOP_Z = Z, TOP_P = MetaP, TOP_N = MetaPN,
                 N_TESTED_SNPS = NrTestedSNPs, P_PERM = BetaAdjustedMetaP,
                 P_NOMINAL_THRESHOLD = PvalueNominalThreshold, QVAL = qval, EGENE = as.integer(qval < 0.05))]
genes <- merge(genes, gs, by = "GENE", all = TRUE)
setorder(genes, CHR, GENE_POS)
# top SNP consistency: chromosome files vs TopEffects (ties in |Z| can pick another SNP)
genes[, top_same := top_id == TOP_ID]
genes[, top_beta_diff := abs(top_beta - TOP_BETA)]
fwrite(genes[, !c("top_id", "top_beta", "top_z", "top_same", "top_beta_diff")],
       file.path(out, "genes.tsv.gz"), sep = "\t", na = "NA", quote = FALSE)

calls <- if (file.exists(a$calls)) fread(a$calls, select = c("gene", "call_final")) else NULL
sink(file.path(qc, "summary.txt"), split = TRUE)
cat(sprintf("MetaBrain %s (%s) -> %s, %s\n\n", a$set, prefix[[a$set]], out, format(Sys.time())))
cat("== Per chromosome ==\n"); print(qct[, !c("set", "apoe_e4_id")], nrows = 30)
tot <- qct[, lapply(.SD, sum), .SDcols = c("n_in", "x_ref", "y_ref_flipped", "no_ref_dropped", "n_snps_unique",
                                           "frq_diff_nonpal", "frq_diff_pal")]
cat("\n== Totals ==\n"); print(tot)
cat(sprintf("rows kept %.4f%%; flipped (effect allele = REF) %.2f%%; frequency correlation with 1000G EUR, non-palindromic min %.3f, palindromic min %.3f\n",
            100 * (1 - tot$no_ref_dropped / tot$n_in), 100 * tot$y_ref_flipped / tot$n_in,
            min(qct$frq_cor_nonpal, na.rm = TRUE), min(qct$frq_cor_pal, na.rm = TRUE)))
cat(sprintf("APOE e4 (rs429358, %s): A2 frequency %s (expected ~0.14)\n",
            qct[chr == 19, apoe_e4_id], qct[chr == 19, apoe_e4_frq]))
cat("\n== Genes ==\n")
cat(sprintf("TopEffects genes: %d, autosomal %d\n", n_top_all, n_top))
cat(sprintf("TopEffects autosomal genes %d (kept after REF check %d); in chromosome files %d; both %d\n",
            n_top, nrow(top), nrow(gs), genes[!is.na(TOP_ID) & !is.na(n_snps), .N]))
cat(sprintf("Ensembl IDs duplicated after removing the version: %d\n", genes[, sum(duplicated(GENE))]))
cat(sprintf("eGenes (q < 0.05): %d; genes with >= 1 SNP p < 5e-8: %d\n",
            genes[EGENE == 1, .N], genes[n_p5e8 > 0, .N]))
cat(sprintf("top SNP: same as TopEffects %d / %d (%d with a beta difference > 1e-4: should be 0)\n",
            genes[top_same == TRUE, .N], genes[!is.na(top_same), .N],
            genes[top_same == TRUE & top_beta_diff > 1e-4, .N]))
cat(sprintf("SNPs per gene: median %d (in the LD panel: median %d); window %d to %d bp around GENE_POS\n",
            as.integer(genes[, median(n_snps, na.rm = TRUE)]), as.integer(genes[, median(n_ldref, na.rm = TRUE)]),
            genes[, min(dist_lo, na.rm = TRUE)], genes[, max(dist_hi, na.rm = TRUE)]))
if (!is.null(calls)) {
    m <- merge(calls, genes[, .(gene = GENE, EGENE, p5e8 = as.integer(n_p5e8 > 0))], by = "gene", all.x = TRUE)
    cat("\n== Overlap with the final age-trend calls (", a$calls, ", fold 0) ==\n", sep = "")
    print(m[, .(genes = .N, tested = sum(!is.na(EGENE)), egene = sum(EGENE %in% 1),
                any_p5e8 = sum(p5e8 %in% 1)), by = call_final][order(call_final)])
}
sink()
