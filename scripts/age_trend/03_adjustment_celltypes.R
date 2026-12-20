################################################################################
# Age-trend arm: which cell types do the genes that change call after the     #
# cell-composition adjustment come from?                                       #
#                                                                              #
# Cell-type profile per gene from a Siletti reference region (default        #
# frontal cortex, from deconvolution/01_build_reference.py): mean CP10k per   #
# major type (each type weighted equally, not by its nucleus count); a gene's #
# top type = highest mean; share_neuron = (excitatory + inhibitory) / sum of  #
# type means. Genes with max type mean < --min_cp10k are "not_expressed" in    #
# the reference.                                                               #
#                                                                              #
# Groups (fold 0 calls, unadjusted -> adjusted): stable / lost / gained       #
# up / down, compared with all tested genes: top-type composition, median    #
# share_neuron, and the slope ratio adjusted / unadjusted by top type.        #
#                                                                              #
# Usage (from the project root; env r-4.3.1):                                 #
#   Rscript scripts/age_trend/03_adjustment_celltypes.R                        #
################################################################################
suppressPackageStartupMessages({library(argparser); library(data.table); library(Matrix)})

p <- arg_parser("Cell types of genes whose age-trend call changes with cell adjustment")
p <- add_argument(p, "--unadj", help = "unadjusted calls_full", default = "results/age_trend/clock_v5/granular/calls_full.tsv.gz")
p <- add_argument(p, "--adj", help = "cell-adjusted calls_full", default = "results/age_trend/clock_v5/granular_cell/calls_full.tsv.gz")
p <- add_argument(p, "--ref", help = "reference region directory",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/deconvolution/reference/frontal_cortex")
p <- add_argument(p, "--min_cp10k", help = "min max-type mean CP10k to count as expressed", default = 0.1)
p <- add_argument(p, "--out", help = "output directory", default = "results/age_trend/clock_v5/granular_cell")
a <- parse_args(p)

# ---- reference profiles ----------------------------------------------------------
cells <- fread(file.path(a$ref, "cells.tsv")); genes <- fread(file.path(a$ref, "genes.tsv"))
m <- as(readMM(file.path(a$ref, "counts.mtx.gz")), "CsparseMatrix")   # nuclei x genes
stopifnot(nrow(m) == nrow(cells), ncol(m) == nrow(genes))
m <- Diagonal(x = 1e4 / pmax(rowSums(m), 1)) %*% m                      # CP10k per nucleus
types <- sort(unique(cells$major))
prof <- sapply(types, function(t) colMeans(m[cells$major == t, , drop = FALSE]))
rownames(prof) <- genes$ensembl_id
neur <- intersect(c("excitatory", "inhibitory", "neuron_other"), types)
ct <- data.table(gene = rownames(prof), symbol = genes$feature_name,
                 top_type = types[max.col(prof, ties.method = "first")],
                 max_cp10k = apply(prof, 1, max),
                 share_neuron = rowSums(prof[, neur, drop = FALSE]) / pmax(rowSums(prof), 1e-12))
ct[max_cp10k < a$min_cp10k, top_type := "not_expressed"]
fwrite(ct, file.path(a$out, "gene_celltype_profile.tsv.gz"), sep = "\t")

# ---- calls -------------------------------------------------------------------------------
u <- fread(a$unadj, select = c("gene", "call", "g_slope"))
c <- fread(a$adj, select = c("gene", "call", "g_slope"))
d <- merge(u, c, by = "gene", suffixes = c("_u", "_a"))
d <- merge(d, ct, by = "gene", all.x = TRUE)
d[is.na(top_type), top_type := "not_in_reference"]
d[, group := fcase(
        call_u == "down" & call_a == "down", "down: stable",
        call_u == "down" & call_a == "no_trend", "down: lost",
        call_u == "no_trend" & call_a == "down", "down: gained",
        call_u == "up" & call_a == "up", "up: stable",
        call_u == "up" & call_a == "no_trend", "up: lost",
        call_u == "no_trend" & call_a == "up", "up: gained",
        default = NA_character_)]
lv <- c("down: stable", "down: lost", "down: gained", "up: stable", "up: lost", "up: gained", "all tested")
tt <- c("excitatory", "inhibitory", "astrocyte", "oligodendrocyte", "OPC", "microglia", "vascular",
        "ependymal", "not_expressed", "not_in_reference")
tt <- intersect(tt, unique(d$top_type))
comp <- function(x) {
        r <- as.list(round(100 * prop.table(table(factor(x$top_type, levels = tt))), 1))
        c(list(n = nrow(x), med_share_neuron = round(median(x$share_neuron, na.rm = TRUE), 2)), r)
}
tab <- rbindlist(c(lapply(lv[-7], function(g) c(list(group = g), comp(d[group == g]))),
                   list(c(list(group = "all tested"), comp(d)))))
ratio <- d[call_u %in% c("up", "down") & top_type %in% tt[1:8],
           .(n = .N, median_slope_ratio_adj_unadj = round(median(g_slope_a / g_slope_u), 2)),
           by = .(direction = call_u, top_type)][order(direction, -n)]

sink(file.path(a$out, "adjustment_celltypes.txt"), split = TRUE)
cat("Cell-type profile of genes by fold 0 call change (unadjusted -> cell-adjusted),", format(Sys.time()), "\n")
cat("reference:", a$ref, "| expressed: max type mean >=", a$min_cp10k, "CP10k\n")
cat("columns after med_share_neuron: % of genes by top cell type\n\n")
print(tab, row.names = FALSE)
cat("\n== Slope ratio adjusted / unadjusted, unadjusted up / down genes by top type ==\n")
print(ratio, row.names = FALSE)
sink()
