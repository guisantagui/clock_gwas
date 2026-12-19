################################################################################
# Shared helpers of the MR pilot scripts (04b, 04c). Sourced, not run.        #
################################################################################

# One exposure x chromosome as a data.table with the common columns
#   GENE SYMBOL STRAND GENE_POS CHR BP ID A1 A2 FRQ BETA SE Z P N IN_LDREF
# (A1 = GRCh38 REF, A2 = effect allele; GENE_POS = MetaBrain gene position).
load_exposure <- function(exposure, chr, exp_dir) {
    mb_genes <- function() fread(file.path(exp_dir, "metabrain", "cortex", "genes.tsv.gz"),
                                 select = c("GENE", "SYMBOL", "STRAND", "GENE_POS"))
    if (exposure == "metabrain_cortex") {
        x <- fread(file.path(exp_dir, "metabrain", "cortex", sprintf("chr%d.tsv.gz", chr)),
                   select = c("GENE", "SYMBOL", "STRAND", "GENE_POS", "CHR", "BP", "ID", "A1", "A2", "FRQ",
                              "BETA", "SE", "Z", "P", "N", "IN_LDREF"))
    } else if (exposure == "gtex_cortex") {
        x <- fread(file.path(exp_dir, "gtex_v10", "cortex", sprintf("chr%d.tsv.gz", chr)),
                   select = c("GENE", "CHR", "BP", "ID", "A1", "A2", "FRQ", "BETA", "SE", "Z", "P", "N", "IN_LDREF"))
        g <- fread(file.path(exp_dir, "gtex_v10", "cortex", "genes.tsv.gz"), select = c("GENE", "WIN_LO", "WIN_HI"))
        g <- merge(g, mb_genes(), by = "GENE", all.x = TRUE)
        g[is.na(GENE_POS), GENE_POS := as.integer(round((WIN_LO + WIN_HI) / 2))]
        x <- merge(x, g[, .(GENE, SYMBOL, STRAND, GENE_POS)], by = "GENE", all.x = TRUE)
        x[is.na(STRAND), STRAND := "NA"]
    } else stop("unknown exposure: ", exposure)
    # MetaBrain lists a few gene-SNP pairs twice with different N (e.g. NBPF19, chr1 segmental
    # duplications; 56 rows on chr1): keep the row with the larger N (SMR rejects duplicates and
    # IVW would count them twice)
    setorder(x, GENE, ID, -N)
    x <- unique(x, by = c("GENE", "ID"))
    x[]
}
