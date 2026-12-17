################################################################################
# Deconvolution, step 2: BayesPrism cell-type proportions per region.          #
#                                                                              #
# One region per run (SLURM array: 02_bayesprism.sh). Bulk = raw counts of     #
# ALL samples of the region (cases and controls, every cohort; label-free, so #
# no fold structure), from the clock cache (counts_all.rds = counts_merged.csv)#
# rounded to integers (0.5% of values are expected counts). Reference = the    #
# region's Siletti nuclei from 01_build_reference.py (type = major cell type, #
# state = finer label).                                                        #
#                                                                              #
# Steps (BayesPrism vignette, Chu et al. 2022):                                #
#   1. reference genes: drop chrM / chrX / chrY, ribosomal (RPL / RPS, MRPL /  #
#      MRPS) and MALAT1; keep protein-coding genes expressed in >= 5 nuclei;  #
#      keep genes present in the bulk;                                         #
#   2. signature genes: get.exp.stat + select.marker (pval < 0.01, lfc > 0.1) #
#      across cell states (--no_markers: use all genes from step 1);           #
#   3. new.prism (no malignant key) + run.prism (initial Gibbs, then updated   #
#      reference, final Gibbs).                                                #
# Regions without a Siletti dissection use another region's reference         #
# (--fallback, default white_matter:frontal_cortex), flagged in the output.    #
#                                                                              #
# Output (--out): proportions_<region>.tsv: sample_id, region, ref_region,    #
# one column per major type (final theta) + <type>_cv (posterior coefficient #
# of variation); proportions_<region>_initial.tsv (first-pass theta);        #
# bayesprism_<region>.rds (theta, theta.cv, genes used; --save_bp: the whole  #
# BayesPrism object); run_info_<region>.txt.                                   #
#                                                                              #
# Usage (env deconv, from the project root):                                  #
#   Rscript scripts/deconvolution/02_bayesprism.R --region frontal_cortex \    #
#       --cores 32 --out results/deconvolution/bayesprism                      #
################################################################################

suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(Matrix)
        library(BayesPrism)
})
proj_scripts <- file.path((function() {
        a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "..")
source(file.path(proj_scripts, "clock_cv", "cv_utils.R"))

p <- arg_parser("BayesPrism cell-type proportions for one region.")
p <- add_argument(p, "--region", help = "Harmonised region (region_map.csv).")
p <- add_argument(p, "--ref_dir", help = "Output of 01_build_reference.py.",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/deconvolution/reference")
p <- add_argument(p, "--counts_cache", help = "Bulk counts (genes x samples RDS; clock cache).",
                  default = "results/clock_cv_v4/cache/counts_all.rds")
p <- add_argument(p, "--samp_mdat", help = "Sample metadata.", default = "results/counts_parsed/sample_metadata_merged.csv")
p <- add_argument(p, "--ind_mdat", help = "Individual metadata.",
                  default = "results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv")
p <- add_argument(p, "--region_map", help = "tissue -> region.",
                  default = file.path(proj_scripts, "clock_cv", "region_map.csv"))
p <- add_argument(p, "--fallback", help = "region:reference_region pairs for regions without a reference.",
                  default = "white_matter:frontal_cortex")
p <- add_argument(p, "--min_cells", help = "Reference genes must be detected in >= this many nuclei.", default = 5L)
p <- add_argument(p, "--no_markers", help = "Use all filtered genes instead of signature genes.", flag = TRUE)
p <- add_argument(p, "--pval_max", help = "select.marker pval.max.", default = 0.01)
p <- add_argument(p, "--lfc_min", help = "select.marker lfc.min.", default = 0.1)
p <- add_argument(p, "--n_samples", help = "Test runs: random subset of bulk samples.", type = "integer", default = NA)
p <- add_argument(p, "--save_bp", help = "Save the whole BayesPrism object (large).", flag = TRUE)
p <- add_argument(p, "--cores", help = "Cores.", default = 1L)
p <- add_argument(p, "--out", help = "Output directory.", default = "results/deconvolution/bayesprism")
a <- parse_args(p)

t0 <- Sys.time()
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
reg <- a$region
fb <- strsplit(strsplit(a$fallback, ",")[[1]], ":")
fb <- setNames(vapply(fb, `[`, "", 2), vapply(fb, `[`, "", 1))
ref_reg <- if (reg %in% names(fb)) fb[[reg]] else reg
rd <- file.path(a$ref_dir, ref_reg)
if (!dir.exists(rd)) stop("No reference for ", reg, " (", rd, "); add it to --fallback")
if (ref_reg != reg) msg("region ", reg, " has no Siletti dissection: using the ", ref_reg, " reference")

# ---- bulk -------------------------------------------------------------------------------------
s <- load_metadata(a$samp_mdat, a$ind_mdat, a$region_map)
s <- s[s$region == reg, ]
if (!is.na(a$n_samples)) { set.seed(1); s <- s[sort(sample(nrow(s), min(a$n_samples, nrow(s)))), ] }
counts <- readRDS(a$counts_cache)
miss <- setdiff(s$sample_id, colnames(counts))
if (length(miss)) stop(length(miss), " samples of ", reg, " missing from the counts, e.g. ", miss[1])
bk <- round(t(counts[, s$sample_id, drop = FALSE]))   # samples x genes
rm(counts); invisible(gc())
msg(sprintf("bulk: %d samples x %d genes (%s)", nrow(bk), ncol(bk),
            paste(names(table(s$substudy)), table(s$substudy), sep = " ", collapse = ", ")))

# ---- reference ------------------------------------------------------------------------------
cells <- fread(file.path(rd, "cells.tsv"))
genes <- fread(file.path(rd, "genes.tsv"))
sc <- as(readMM(file.path(rd, "counts.mtx.gz")), "CsparseMatrix")        # nuclei x genes
dimnames(sc) <- list(cells$cell_uid, genes$ensembl_id)
stopifnot(nrow(sc) == nrow(cells), ncol(sc) == nrow(genes))
msg(sprintf("reference %s: %d nuclei x %d genes; types: %s", ref_reg, nrow(sc), ncol(sc),
            paste(names(table(cells$major)), table(cells$major), sep = "=", collapse = ", ")))

# 1. gene filter (done here from genes.tsv instead of cleanup.genes / select.gene.type, which
#    match on their own gene tables)
sym <- genes$feature_name
drop <- genes$Chromosome %in% c("chrM", "chrX", "chrY", "MT", "X", "Y") |
        grepl("^(RPL|RPS|MRPL|MRPS)[0-9]", sym) | sym == "MALAT1"
keep <- !drop & genes$feature_type == "protein_coding" &
        Matrix::colSums(sc > 0) >= a$min_cells & genes$ensembl_id %in% colnames(bk)
sc <- sc[, keep]
msg(sprintf("gene filter: %d of %d genes kept (protein-coding, not chrM/X/Y / ribosomal / MALAT1, in >= %d nuclei, in bulk)",
            sum(keep), length(keep), a$min_cells))

# 2. signature genes across cell states
cell_type <- cells$major; cell_state <- cells$state
if (!a$no_markers) {
        st <- get.exp.stat(sc.dat = as.matrix(sc), cell.type.labels = cell_type,
                           cell.state.labels = cell_state, pseudo.count = 0.1,
                           cell.count.cutoff = 50, n.cores = a$cores)
        sc_sig <- select.marker(sc.dat = as.matrix(sc), stat = st, pval.max = a$pval_max, lfc.min = a$lfc_min)
        msg(sprintf("signature genes: %d", ncol(sc_sig)))
} else {
        sc_sig <- as.matrix(sc)
}
rm(sc); invisible(gc())

# 3. BayesPrism
bp_in <- new.prism(reference = sc_sig, mixture = bk, input.type = "count.matrix",
                   cell.type.labels = cell_type, cell.state.labels = cell_state,
                   key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
bp <- run.prism(prism = bp_in, n.cores = a$cores)
msg("run.prism done")

theta <- get.fraction(bp, which.theta = "final", state.or.type = "type")
theta0 <- get.fraction(bp, which.theta = "first", state.or.type = "type")
cv <- bp@posterior.theta_f@theta.cv
if (is.null(dimnames(cv))) dimnames(cv) <- dimnames(theta)
types <- colnames(theta)
out <- data.table(sample_id = rownames(theta), region = reg, ref_region = ref_reg,
                  as.data.table(theta), setnames(as.data.table(cv[rownames(theta), types, drop = FALSE]),
                                                 paste0(types, "_cv")))
fwrite(out, file.path(a$out, sprintf("proportions_%s.tsv", reg)), sep = "\t")
fwrite(data.table(sample_id = rownames(theta0), region = reg, ref_region = ref_reg, as.data.table(theta0)),
       file.path(a$out, sprintf("proportions_%s_initial.tsv", reg)), sep = "\t")
saveRDS(if (a$save_bp) bp else list(theta = theta, theta_initial = theta0, theta_cv = cv,
                                    genes = colnames(sc_sig), types = types),
        file.path(a$out, sprintf("bayesprism_%s.rds", reg)))

mean_prop <- colMeans(theta)
writeLines(c(sprintf("date: %s", format(Sys.time())),
             sprintf("args: %s", { aa <- a[setdiff(names(a), c("", "help", "opts"))]
                     paste(names(aa), sapply(aa, paste, collapse = ","), sep = "=", collapse = " ") }),
             sprintf("region: %s, reference: %s", reg, ref_reg),
             sprintf("bulk samples: %d; reference nuclei: %d; signature genes: %d", nrow(bk), length(cell_type), ncol(sc_sig)),
             sprintf("mean proportions: %s", paste(names(mean_prop), sprintf("%.3f", mean_prop), sep = "=", collapse = ", ")),
             sprintf("cor(initial, final) per type: %s", paste(types, sprintf("%.3f", diag(cor(theta0[, types], theta[, types]))), sep = "=", collapse = ", ")),
             sprintf("BayesPrism %s", as.character(packageVersion("BayesPrism"))),
             sprintf("elapsed: %s", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))),
           file.path(a$out, sprintf("run_info_%s.txt", reg)))
msg("done in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
