################################################################################
# MR step 3b: GTEx v10 brain cis-eQTLs (eQTL Catalogue r8) -> project format   #
#                                                                              #
# Two modes:                                                                   #
#   --tissue <t> --chr <c>   one tissue x autosome (SLURM array task);        #
#   --tissue <t> --genes     after all 22 chromosomes: gene table + summary.  #
#                                                                              #
# Input: eQTL Catalogue release 8, study QTS000015 (GTEx v10), gene-level      #
#   ("ge") datasets of the 13 brain tissues, `<QTD>.all.tsv.gz` (every cis    #
#   variant-gene pair, +-1 Mb) and `<QTD>.permuted.tsv.gz` (lead variant and  #
#   permutation p per gene). GRCh38; `ref` / `alt` given, beta is for `alt`;  #
#   SNPs and indels. A variant with several rsIDs is repeated once per rsID:  #
#   one row per gene-variant pair is kept.                                    #
#                                                                              #
# Harmonisation (same convention as the outcomes and MetaBrain, README):      #
#   A1 = ref (checked against the GRCh38 FASTA; mismatches dropped and        #
#   counted), A2 = alt = EFFECT allele, FRQ = ac / an (A2 frequency in the    #
#   GTEx genotypes, all ancestries), N = an / 2, Z = BETA / SE,               #
#   ID = CHR:BP:A1:A2, IN_LDREF = ID in the 1000 Genomes EUR panel.           #
#                                                                              #
# Output (per tissue, on scratch):                                             #
#   <out>/<tissue>/chr<c>.tsv.gz(.tbi)  sorted by BP, GENE; tabix on BP      #
#     (unlike MetaBrain, which is indexed on the gene position). One gene =  #
#     tabix chr<c>.tsv.gz <c>:<WIN_LO>-<WIN_HI> (from genes.tsv.gz), then     #
#     filter GENE. Columns: CHR BP GENE ID SNP A1 A2 FRQ BETA SE Z P N TYPE   #
#     IN_LDREF.                                                                #
#   <out>/<tissue>/genes.tsv.gz  one row per gene: lead variant and           #
#     permutation p (p_beta) from the permuted file, QVAL = BH over p_beta,   #
#     EGENE (QVAL < 0.05), MEDIAN_TPM, SNPs tested / in the LD panel /        #
#     p < 5e-8, window WIN_LO-WIN_HI.                                          #
#   <qc>/<tissue>/chr<c>_qc.tsv, chr<c>_genes.tsv, chr<c>_mb_leads.tsv, and   #
#   summary.txt. chr<c>_mb_leads.tsv = this tissue's rows for the MetaBrain   #
#   top eQTL (gene, TOP_ID) of every MetaBrain set: input of                  #
#   03c_exposure_concordance.R.                                                #
#                                                                              #
# Run through 03b_exposures_gtex.sh (scripts/mr/README.md, step 3b).           #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
    library(Rsamtools)
    library(Biostrings)
})

p <- arg_parser("GTEx v10 (eQTL Catalogue r8) brain cis-eQTLs -> GRCh38 project format")
p <- add_argument(p, "--tissue", help = "tissue name, e.g. cortex (see the table in the script)")
p <- add_argument(p, "--chr", help = "autosome 1-22 (chromosome mode)", type = "integer", default = NA)
p <- add_argument(p, "--genes", help = "gene-table + summary mode (after all chromosomes)", flag = TRUE)
p <- add_argument(p, "--in_dir", help = "eQTL Catalogue r8 download",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl/eqtl_catalogue_r8")
p <- add_argument(p, "--out_dir", help = "harmonised exposures",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures/gtex_v10")
p <- add_argument(p, "--qc_dir", help = "QC tables and summary", default = "results/mr/exposures/gtex_v10")
p <- add_argument(p, "--mb_dir", help = "harmonised MetaBrain exposures (03a), for the lead lookup",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures/metabrain")
p <- add_argument(p, "--fasta", help = "GRCh38 FASTA (chrN contigs, .fai)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/reference/Homo_sapiens_assembly38.fasta")
p <- add_argument(p, "--ldref", help = "LD panel dir with chrN.afreq",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR")
p <- add_argument(p, "--threads", help = "data.table threads", type = "integer", default = 4)
a <- parse_args(p)
setDTthreads(a$threads)

# tissue -> eQTL Catalogue gene-expression dataset (QTS000015, quant_method "ge")
qtd <- c(amygdala = "QTD000146", anterior_cingulate_cortex = "QTD000151", caudate = "QTD000156",
         cerebellar_hemisphere = "QTD000161", cerebellum = "QTD000166", cortex = "QTD000171",
         frontal_cortex = "QTD000176", hippocampus = "QTD000181", hypothalamus = "QTD000186",
         nucleus_accumbens = "QTD000191", putamen = "QTD000196", spinal_cord = "QTD000201",
         substantia_nigra = "QTD000206")
if (!a$tissue %in% names(qtd)) stop("--tissue must be one of: ", paste(names(qtd), collapse = ", "))
d <- qtd[[a$tissue]]
f_all <- file.path(a$in_dir, "GTEx_v10", d, paste0(d, ".all.tsv.gz"))
out <- file.path(a$out_dir, a$tissue); qc <- file.path(a$qc_dir, a$tissue)
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(qc, recursive = TRUE, showWarnings = FALSE)
mb_sets <- c("cortex", "cerebellum", "basalganglia", "hippocampus", "spinalcord")

# GRCh38 bases at pos .. pos + width - 1 (width = nchar of the ref allele)
ref_seq <- function(chr, pos, width) {
    fa <- FaFile(a$fasta)
    len <- seqlengths(scanFaIndex(fa))[paste0("chr", chr)]
    s <- scanFa(fa, GRanges(paste0("chr", chr), IRanges(1, len)))[[1]]
    toupper(as.character(extractAt(s, IRanges(pos, width = width))))
}

# ============================================================================
# chromosome mode
# ============================================================================
if (!a$genes) {
    cn <- a$chr
    if (is.na(cn) || !cn %in% 1:22) stop("--chr 1-22 needed (or --genes)")
    t0 <- Sys.time()
    hdr <- names(fread(cmd = paste("zcat", shQuote(f_all), "| head -1")))
    keep <- c("molecular_trait_id", "chromosome", "position", "ref", "alt", "pvalue", "beta",
              "se", "type", "ac", "an", "rsid", "median_tpm")
    x <- fread(cmd = paste("tabix", shQuote(f_all), cn), header = FALSE, sep = "\t",
               select = match(keep, hdr), col.names = keep,
               colClasses = list(character = match(c("molecular_trait_id", "ref", "alt", "type", "rsid"), hdr)))
    n_in <- nrow(x)
    x <- unique(x, by = c("molecular_trait_id", "position", "ref", "alt"))   # one row per rsID -> one
    n_dedup <- nrow(x)
    cat(sprintf("%s chr%d: %d rows, %d after removing rsID duplicates, %d genes (%.1f min)\n", a$tissue, cn,
                n_in, n_dedup, uniqueN(x$molecular_trait_id),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

    v <- unique(x[, .(position, ref)])
    v[, fa := ref_seq(cn, position, nchar(ref))]
    x <- v[x, on = .(position, ref)]
    n_ref_bad <- x[fa != ref, .N]
    x <- x[fa == ref]
    x[, `:=`(CHR = cn, BP = position, GENE = molecular_trait_id, A1 = ref, A2 = alt, FRQ = ac / an,
             BETA = beta, SE = se, Z = beta / se, P = pvalue, N = an / 2L, TYPE = type,
             SNP = fifelse(grepl("^rs", rsid), rsid, NA_character_))]
    x[, ID := paste(CHR, BP, A1, A2, sep = ":")]

    af <- fread(file.path(a$ldref, sprintf("chr%d.afreq", cn)), select = c("ID", "ALT_FREQS"))
    x[, IN_LDREF := ID %chin% af$ID]
    u <- unique(x[TYPE == "SNP", .(ID, A1, A2, FRQ)], by = "ID")[af, on = "ID", nomatch = 0]
    u[, pal := paste0(A1, A2) %chin% c("AT", "TA", "CG", "GC")]
    fq <- u[, .(cor_frq = cor(FRQ, ALT_FREQS), n_diff = sum(abs(FRQ - ALT_FREQS) > 0.2)), by = pal]

    g <- x[, .(CHR = cn, n_snps = .N, n_ldref = sum(IN_LDREF), n_p5e8 = sum(P < 5e-8),
               WIN_LO = min(BP), WIN_HI = max(BP), MEDIAN_TPM = median_tpm[1]), by = GENE]
    fwrite(g, file.path(qc, sprintf("chr%d_genes.tsv", cn)), sep = "\t")

    # rows of this tissue at the MetaBrain top eQTL of each gene, every MetaBrain set
    mb <- rbindlist(lapply(mb_sets, function(s) {
        f <- file.path(a$mb_dir, s, "genes.tsv.gz")
        if (!file.exists(f)) return(NULL)
        fread(f, select = c("GENE", "CHR", "TOP_ID"))[CHR == cn & !is.na(TOP_ID), .(GENE, ID = TOP_ID)]
    }))
    lead <- unique(x[unique(mb), on = .(GENE, ID), nomatch = 0,
                     .(GENE, ID, BETA, SE, Z, P, FRQ, N)])
    fwrite(lead, file.path(qc, sprintf("chr%d_mb_leads.tsv", cn)), sep = "\t")

    qct <- data.table(tissue = a$tissue, chr = cn, n_in = n_in, n_rsid_dup = n_in - n_dedup,
                      n_ref_mismatch_dropped = n_ref_bad, n_kept = nrow(x), n_indel = x[TYPE != "SNP", .N],
                      n_variants = uniqueN(x$ID), share_in_ldref = round(x[, mean(IN_LDREF)], 4),
                      n_genes = uniqueN(x$GENE), median_N = median(x$N),
                      frq_cor_nonpal = round(fq[pal == FALSE, cor_frq], 4), frq_diff_nonpal = fq[pal == FALSE, n_diff],
                      frq_cor_pal = round(fq[pal == TRUE, cor_frq], 4), frq_diff_pal = fq[pal == TRUE, n_diff],
                      n_mb_leads_found = nrow(lead))
    print(qct)

    setorder(x, BP, GENE, ID)
    o <- file.path(out, sprintf("chr%d.tsv", cn))
    fwrite(x[, .(CHR, BP, GENE, ID, SNP, A1, A2, FRQ, BETA, SE, Z, P, N, TYPE, IN_LDREF = as.integer(IN_LDREF))],
           o, sep = "\t", na = "NA", quote = FALSE)
    if (system2("bgzip", c("-f", "-@", a$threads, o)) != 0) stop("bgzip failed")
    if (system2("tabix", c("-f", "-S", "1", "-s", "1", "-b", "2", "-e", "2", paste0(o, ".gz"))) != 0)
        stop("tabix failed")
    fwrite(qct, file.path(qc, sprintf("chr%d_qc.tsv", cn)), sep = "\t")   # last: marks the task done
    cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    quit(save = "no")
}

# ============================================================================
# genes mode
# ============================================================================
qf <- file.path(qc, sprintf("chr%d_qc.tsv", 1:22))
if (!all(file.exists(qf))) stop("missing chromosome results: ", paste(which(!file.exists(qf)), collapse = " "))
qct <- rbindlist(lapply(qf, fread))
gs <- rbindlist(lapply(file.path(qc, sprintf("chr%d_genes.tsv", 1:22)), fread))

meta <- fread(file.path(a$in_dir, "dataset_metadata_r8.tsv"))[dataset_id == d]
perm <- fread(file.path(a$in_dir, "GTEx_v10", d, paste0(d, ".permuted.tsv.gz")))
perm <- perm[chromosome %in% as.character(1:22)]
perm[, QVAL := p.adjust(p_beta, "BH")]
genes <- merge(gs, perm[, .(GENE = molecular_trait_id, LEAD_VARIANT = variant, LEAD_P = pvalue, LEAD_BETA = beta,
                            P_PERM = p_perm, P_BETA = p_beta, QVAL, EGENE = as.integer(QVAL < 0.05))],
               by = "GENE", all.x = TRUE)
# LEAD_ID in the project format (eQTL Catalogue variant = chrC_BP_REF_ALT)
genes[, LEAD_ID := sub("^chr", "", gsub("_", ":", LEAD_VARIANT))][, LEAD_VARIANT := NULL]
setcolorder(genes, c("GENE", "CHR", "WIN_LO", "WIN_HI", "MEDIAN_TPM", "EGENE", "QVAL", "P_BETA", "P_PERM",
                     "LEAD_ID", "LEAD_BETA", "LEAD_P"))
setorder(genes, CHR, WIN_LO)
fwrite(genes, file.path(out, "genes.tsv.gz"), sep = "\t", na = "NA", quote = FALSE)

sink(file.path(qc, "summary.txt"), split = TRUE)
cat(sprintf("GTEx v10 %s (%s, eQTL Catalogue r8; metadata sample size %d) -> %s, %s\n\n", a$tissue, d,
            meta$sample_size, out, format(Sys.time())))
cat("== Per chromosome ==\n"); print(qct[, !"tissue"], nrows = 30)
tot <- qct[, lapply(.SD, sum), .SDcols = c("n_in", "n_rsid_dup", "n_ref_mismatch_dropped", "n_kept", "n_indel", "n_variants")]
cat("\n== Totals ==\n"); print(tot)
cat(sprintf("REF mismatches dropped %.4f%%; indels %.1f%% of kept rows; N (an / 2) median %g vs metadata %d\n",
            100 * tot$n_ref_mismatch_dropped / (tot$n_in - tot$n_rsid_dup), 100 * tot$n_indel / tot$n_kept,
            median(qct$median_N), meta$sample_size))
cat(sprintf("A2 frequency (GTEx, all ancestries) vs 1000G EUR ALT frequency: r min %.3f non-palindromic, %.3f palindromic\n",
            min(qct$frq_cor_nonpal), min(qct$frq_cor_pal)))
cat(sprintf("\ngenes %d; eGenes (BH q of p_beta < 0.05) %d; genes with >= 1 variant p < 5e-8 %d\n",
            nrow(genes), genes[EGENE == 1, .N], genes[n_p5e8 > 0, .N]))
cat(sprintf("variants per gene: median %d (in the LD panel %d)\n",
            as.integer(median(genes$n_snps)), as.integer(median(genes$n_ldref))))
sink()
