################################################################################
# LINCS, step 1: extract one cell type from the Ma'ayan predicted RNA-seq       #
# profiles of LINCS L1000 (CycleGAN, 23,614 gene symbols).                      #
#                                                                              #
# Adapted from metabognn_dev/scripts/parse_lincs_data/get_lincs_exe.R. Same     #
# sample rule (lincs_select.R, copied here). Differences:                      #
#   * output is expr.rds (numeric matrix, genes x wells, perturbation wells    #
#     then controls) instead of expr.csv: smaller and faster to load;          #
#   * by default every well is kept and qc_pass is written to mdat.csv, so the #
#     QC filter is chosen at the limma step (NEU: 90% of the drug wells fail   #
#     QC); --qc_pass_only filters here instead;                                #
#   * --genes: optional file with the gene symbols to keep (default: all).     #
# Drugs: --ctrls_keep DMSO --ctrl_pert_types ctl_vehicle (controls of the      #
# perturbation plates; batch = first three fields of the well id).             #
#                                                                              #
# Output (<out_dir>/): expr.rds, mdat.csv (id, pertname, dose, timepoint,      #
# batch, exper_group pert / ctrl, qc_pass, pert_type, perturbation =           #
# name_dose_time), extract_log.txt.                                            #
#   Rscript scripts/lincs/01_extract_lincs.R --cell NPC --out_dir results/lincs/drugs/NPC
# (env r-4.3.1: cmapR, data.table, argparser)                                  #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(cmapR)
        library(data.table)
})
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "lincs_select.R"))

lincs_dir <- "/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/perturbation/lincs"
p <- arg_parser("Extract one LINCS cell type (predicted RNA-seq profiles) with its controls.")
p <- add_argument(p, "--gctx_pert", help = "Perturbation GCTX.", default = file.path(lincs_dir, "cp_predicted_RNAseq_profiles.gctx"))
p <- add_argument(p, "--gctx_ctrl", help = "Control GCTX.", default = file.path(lincs_dir, "ctl_predicted_RNAseq_profiles.gctx"))
p <- add_argument(p, "--cell", help = "Cell type as coded in the GCTX metadata (e.g. NPC, NEU).")
p <- add_argument(p, "--ctrls_keep", help = "Control names to keep, comma-separated.", default = "DMSO")
p <- add_argument(p, "--ctrl_pert_types", help = "Control instinfo pert_types to keep, comma-separated.", default = "ctl_vehicle")
p <- add_argument(p, "--perts", help = "Optional CSV (index + column pert): perturbations to keep.", default = NA)
p <- add_argument(p, "--genes", help = "Optional file, one gene symbol per line: genes to keep.", default = NA)
p <- add_argument(p, "--instinfo", help = "LINCS 2020 instinfo_beta.txt (QC flags, pert_type, timepoints).",
                  default = "/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/instinfo_beta.txt")
p <- add_argument(p, "--qc_pass_only", help = "Keep only wells with qc_pass == 1 (default: keep all, flag them).", flag = TRUE)
p <- add_argument(p, "--out_dir", help = "Output directory.")
a <- parse_args(p)
dir.create(a$out_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading GCTX column metadata...")
md_p <- read_gctx_meta(a$gctx_pert, dim = "column")
md_c <- read_gctx_meta(a$gctx_ctrl, dim = "column")
ii <- load_instinfo(a$instinfo)
for (nm in c("md_p", "md_c")) {
        m <- get(nm)
        m$batch <- lincs_batch(m$id)
        m <- fill_timepoint(annotate_instinfo(m, ii), ii)
        assign(nm, m)
}
rm(ii)
if (!a$cell %in% md_p$cell) stop("Cell ", a$cell, " not in the perturbation metadata")

perts <- if (is.na(a$perts)) NULL else read.csv(a$perts, row.names = 1)$pert
sel <- select_lincs_samples(md_p, md_c, cell = a$cell, perts = perts, ctrls_keep = split_arg(a$ctrls_keep),
                            ctrl_pert_types = split_arg(a$ctrl_pert_types), qc_pass_only = a$qc_pass_only)
passes <- function(m) !is.na(m$qc_pass) & m$qc_pass == "1"
log <- c(sprintf("cell %s | %s", a$cell, format(Sys.time(), "%F %T")), sel$log,
         sprintf("QC-passing among the kept wells: %d of %d perturbation, %d of %d control",
                 sum(passes(md_p[sel$idx_pert, ])), length(sel$idx_pert), sum(passes(md_c[sel$idx_ctrl, ])), length(sel$idx_ctrl)))
message(paste(log, collapse = "\n  "))

rid <- NULL
if (!is.na(a$genes)) {
        want <- trimws(readLines(a$genes)); want <- want[want != ""]
        all_g <- read_gctx_meta(a$gctx_pert, dim = "row")$id
        rid <- which(all_g %in% want)
        log <- c(log, sprintf("--genes: %d of %d requested symbols are in the GCTX", length(rid), length(unique(want))))
}
message("Reading the matrices...")
g_p <- parse_gctx(a$gctx_pert, cid = sel$idx_pert, rid = rid)
g_c <- parse_gctx(a$gctx_ctrl, cid = sel$idx_ctrl, rid = if (is.null(rid)) NULL else which(read_gctx_meta(a$gctx_ctrl, dim = "row")$id %in% rownames(g_p@mat)))
mat_p <- g_p@mat; mat_c <- g_c@mat
if (!setequal(rownames(mat_p), rownames(mat_c))) stop("Perturbation and control GCTX files have different genes")
mat_c <- mat_c[rownames(mat_p), , drop = FALSE]

mk <- function(md, ids, grp) {
        m <- md[match(ids, md$id), ]
        data.table(id = m$id, pertname = m$pertname, dose = m$dose, timepoint = m$timepoint, batch = m$batch,
                   exper_group = grp, qc_pass = m$qc_pass, pert_type = m$pert_type,
                   pert_id = if ("pert_id" %in% names(m)) m$pert_id else NA_character_)
}
mdat <- rbind(mk(md_p, colnames(mat_p), "pert"), mk(md_c, colnames(mat_c), "ctrl"))
# timepoint missing in both sources: take it from the plate name (third field of the well id)
miss <- is.na(mdat$timepoint) | mdat$timepoint %in% c("nan", "NA", "")
mdat[miss, timepoint := sub("H$", " h", sapply(strsplit(batch, "_", fixed = TRUE), `[`, 3))]
mdat[, perturbation := paste(pertname, dose, timepoint, sep = "_")]
stopifnot(all(mdat[exper_group == "pert", unique(batch)] %in% mdat[exper_group == "ctrl", unique(batch)]))

expr <- cbind(mat_p, mat_c)
stopifnot(identical(colnames(expr), mdat$id))
saveRDS(expr, file.path(a$out_dir, "expr.rds"))
fwrite(mdat, file.path(a$out_dir, "mdat.csv"))
log <- c(log, sprintf("written: %d genes x %d wells (%d perturbation, %d control), %d batches, %d perturbations (name_dose_time), %d names",
                      nrow(expr), ncol(expr), ncol(mat_p), ncol(mat_c), uniqueN(mdat$batch),
                      mdat[exper_group == "pert", uniqueN(perturbation)], mdat[exper_group == "pert", uniqueN(pertname)]))
writeLines(log, file.path(a$out_dir, "extract_log.txt"))
message(log[length(log)])
