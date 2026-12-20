################################################################################
# Shared helpers of the full MR run (05a-05d). Sourced, not run.               #
# Generalises pilot_lib.R (kept unchanged for the pilot) to every exposure set.#
#                                                                              #
# Exposure ids: metabrain_<set> (03a: cortex, cerebellum, basalganglia,        #
#   hippocampus, spinalcord) and gtex_<tissue> (03b: the 13 GTEx v10 brain     #
#   tissues). Spinal cord is not used from 2026-12-20 (clock v5).              #
################################################################################

MR_EXPOSURES <- c(paste0("metabrain_", c("cortex", "cerebellum", "basalganglia", "hippocampus")),
                  paste0("gtex_", c("cortex", "frontal_cortex", "anterior_cingulate_cortex", "amygdala",
                                    "hippocampus", "hypothalamus", "caudate", "putamen", "nucleus_accumbens",
                                    "substantia_nigra", "cerebellum", "cerebellar_hemisphere")))

# MetaBrain region -> GTEx tissues sampling the same region (check 2 pairs)
MR_PAIRS <- data.table::data.table(
    metabrain = c("metabrain_cortex", "metabrain_cortex", "metabrain_cortex",
                  "metabrain_basalganglia", "metabrain_basalganglia", "metabrain_basalganglia",
                  "metabrain_basalganglia", "metabrain_hippocampus", "metabrain_cerebellum",
                  "metabrain_cerebellum"),
    gtex = c("gtex_cortex", "gtex_frontal_cortex", "gtex_anterior_cingulate_cortex", "gtex_caudate",
             "gtex_putamen", "gtex_nucleus_accumbens", "gtex_substantia_nigra", "gtex_hippocampus",
             "gtex_cerebellum", "gtex_cerebellar_hemisphere"))

exposure_path <- function(exposure, exp_dir) {
    if (startsWith(exposure, "metabrain_")) file.path(exp_dir, "metabrain", sub("^metabrain_", "", exposure))
    else if (startsWith(exposure, "gtex_")) file.path(exp_dir, "gtex_v10", sub("^gtex_", "", exposure))
    else stop("unknown exposure: ", exposure)
}

# One exposure x chromosome as a data.table with the common columns
#   GENE SYMBOL STRAND GENE_POS CHR BP ID A1 A2 FRQ BETA SE Z P N IN_LDREF
# (A1 = GRCh38 REF, A2 = effect allele). GENE_POS: MetaBrain gene position for
# every source (GTEx genes missing from MetaBrain cortex: middle of the GTEx cis
# window), so all sources use the same gene coordinates and +-500 kb windows.
load_exposure <- function(exposure, chr, exp_dir) {
    d <- exposure_path(exposure, exp_dir)
    if (!dir.exists(d)) stop("no exposure directory ", d)
    if (startsWith(exposure, "metabrain_")) {
        x <- fread(file.path(d, sprintf("chr%d.tsv.gz", chr)),
                   select = c("GENE", "SYMBOL", "STRAND", "GENE_POS", "CHR", "BP", "ID", "A1", "A2", "FRQ",
                              "BETA", "SE", "Z", "P", "N", "IN_LDREF"))
    } else {
        x <- fread(file.path(d, sprintf("chr%d.tsv.gz", chr)),
                   select = c("GENE", "CHR", "BP", "ID", "A1", "A2", "FRQ", "BETA", "SE", "Z", "P", "N", "IN_LDREF"))
        g <- fread(file.path(d, "genes.tsv.gz"), select = c("GENE", "WIN_LO", "WIN_HI"))
        mb <- fread(file.path(exp_dir, "metabrain", "cortex", "genes.tsv.gz"),
                    select = c("GENE", "SYMBOL", "STRAND", "GENE_POS"))
        g <- merge(g, mb, by = "GENE", all.x = TRUE)
        g[is.na(GENE_POS), GENE_POS := as.integer(round((WIN_LO + WIN_HI) / 2))]
        x <- merge(x, g[, .(GENE, SYMBOL, STRAND, GENE_POS)], by = "GENE", all.x = TRUE)
        x[is.na(STRAND), STRAND := "NA"]
    }
    # MetaBrain lists a few gene-SNP pairs twice with different N (chr1 segmental
    # duplications): keep the larger N (SMR rejects duplicates; IVW would double count)
    setorder(x, GENE, ID, -N)
    x <- unique(x, by = c("GENE", "ID"))
    x[]
}

# coloc settings of an exposure: MetaBrain betas are standardised (sdY = 1);
# GTEx betas are on the normalised-expression scale (sdY estimated by coloc).
exposure_sdY <- function(exposure) if (startsWith(exposure, "metabrain_")) 1 else NA_real_
