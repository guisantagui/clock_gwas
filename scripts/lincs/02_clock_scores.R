################################################################################
# LINCS, step 2: clock scores of every well.                                    #
#                                                                              #
# For each clock of --clocks (name, coefficients file: feature, coefficient;   #
# Ensembl IDs, as written by scripts/clock_cv/02_run_fold.R):                  #
#   score(well) = sum over the clock genes present in LINCS of                 #
#                 coefficient x log2 expression of the well.                   #
# This is the linear part of the clock, applied to the LINCS values as they    #
# are. It is NOT a predicted age: the brain clocks were fitted on quantile-    #
# normalised, SVA-corrected bulk tissue, and the LINCS values are CycleGAN     #
# predictions in cultured cells. Only differences between wells of one batch   #
# are meaningful (treated - control, step 3): for those the intercept, the     #
# missing genes' baseline and any per-gene offset cancel. "Higher score" =     #
# expression shifted in the direction the clock reads as older.                #
#                                                                              #
# Gene symbols are mapped to Ensembl IDs with --mapping (symbol,               #
# ensembl_gene_id, status; rows with status "kept").                           #
#                                                                              #
# Output (<out_dir>/): clock_scores.csv (id + one column per clock),           #
# clock_coverage.tsv (per clock: genes with non-zero weight, present in LINCS, #
# share of the absolute weight present, measured landmark genes).              #
#   Rscript scripts/lincs/02_clock_scores.R --dir results/lincs/drugs/NPC      #
# (env r-4.3.1: data.table, argparser)                                         #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Clock scores of LINCS wells.")
p <- add_argument(p, "--dir", help = "Cell directory of step 1 (expr.rds, mdat.csv); scores are written there.")
p <- add_argument(p, "--clocks", help = "Table of clocks (name, coefficients).", default = "scripts/lincs/clocks.tsv")
p <- add_argument(p, "--mapping", help = "Symbol to Ensembl mapping of the LINCS genes.", default = "data/lincs/lincs_symbol_to_ensembl.tsv")
p <- add_argument(p, "--geneinfo", help = "LINCS geneinfo_beta.txt (feature space of each gene; optional).",
                  default = "/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/geneinfo_beta.txt")
a <- parse_args(p)

expr <- readRDS(file.path(a$dir, "expr.rds"))
mp <- fread(a$mapping)[status == "kept" & ensembl_gene_id != ""]
mp <- mp[symbol %in% rownames(expr) & !duplicated(ensembl_gene_id)]
ens <- setNames(mp$symbol, mp$ensembl_gene_id)
landmark <- if (file.exists(a$geneinfo)) fread(a$geneinfo)[feature_space == "landmark", ensembl_id] else character(0)
message(sprintf("%d wells, %d LINCS genes with an Ensembl ID", ncol(expr), length(ens)))

cl <- fread(a$clocks)
scores <- data.table(id = colnames(expr))
cov <- list()
for (i in seq_len(nrow(cl))) {
        co <- fread(cl$coefficients[i])
        setnames(co, 1:2, c("feature", "coefficient"))
        co <- co[feature != "(Intercept)" & coefficient != 0]
        co[, feature := sub("\\..*$", "", feature)]
        inl <- co$feature %in% names(ens)
        if (!any(inl)) { warning("no gene of clock ", cl$name[i], " is in LINCS"); next }
        x <- expr[ens[co$feature[inl]], , drop = FALSE]
        scores[, (cl$name[i]) := as.numeric(crossprod(x, co$coefficient[inl]))]
        cov[[i]] <- data.table(clock = cl$name[i], genes = nrow(co), in_lincs = sum(inl),
                               weight_share_in_lincs = sum(abs(co$coefficient[inl])) / sum(abs(co$coefficient)),
                               landmark = sum(co$feature %in% landmark), up_weight = sum(co$coefficient[inl] > 0),
                               down_weight = sum(co$coefficient[inl] < 0))
}
cov <- rbindlist(cov)
fwrite(scores, file.path(a$dir, "clock_scores.csv"))
fwrite(cov, file.path(a$dir, "clock_coverage.tsv"), sep = "\t")
print(as.data.frame(cov[, .(clock, genes, in_lincs, weight_share_in_lincs = round(weight_share_in_lincs, 2), landmark)]), row.names = FALSE)
