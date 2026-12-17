################################################################################
# Deconvolution, step 3: collect the BayesPrism proportions of all regions     #
# into one table, plus the covariate table for the cell-adjusted age trends.   #
#                                                                              #
# Inputs: proportions_<region>.tsv from 02_bayesprism.R (final theta).         #
# Types missing from a region's reference (e.g. ependymal) are set to 0.       #
#                                                                              #
# Covariate table (--covariates, for 01_age_trend.R --cell_props):             #
#   sample_id, astrocyte, neuron, oligodendrocyte, microglia, vascular.        #
#   - proportions, not log-ratios: on the raw scale bulk expression is a       #
#     linear mix of the proportions (usual practice, e.g. GTEx); log-ratios    #
#     blow up on the near-zero estimates (OPC down to 1e-7, no excitatory     #
#     neurons in striatum);                                                    #
#   - neuron = excitatory + inhibitory (+ neuron_other): the split is region- #
#     specific (striatum has no excitatory neurons) and neuron loss is the    #
#     main expected age shift;                                                 #
#   - sum to 1: 01_age_trend.R drops the FIRST column (astrocyte, present in   #
#     every region) as the reference; OPC and ependymal (<= 0.03, noisy) are  #
#     left out, i.e. part of the reference.                                    #
#                                                                              #
# Also writes a summary: mean proportions per region, and per region x cohort #
# (regions with > 1 cohort) to see cohort differences within a region.        #
#                                                                              #
# Usage (from the project root; any R with data.table + argparser):            #
#   Rscript scripts/deconvolution/03_collect_proportions.R                     #
################################################################################
suppressMessages({library(data.table); library(argparser)})

p <- arg_parser("Collect BayesPrism proportions")
p <- add_argument(p, "--dir", help = "02_bayesprism.R output directory", default = "results/deconvolution/bayesprism")
p <- add_argument(p, "--samp_mdat", help = "sample metadata (for the cohort summary)", default = "results/counts_parsed/sample_metadata_merged.csv")
p <- add_argument(p, "--all_out", help = "all types, one row per sample", default = "results/deconvolution/cell_props_all.tsv.gz")
p <- add_argument(p, "--covariates", help = "covariate table for 01_age_trend.R", default = "results/deconvolution/cell_props_covariates.csv")
p <- add_argument(p, "--summary", help = "summary text file", default = "results/deconvolution/cell_props_summary.txt")
a <- parse_args(p)

fs <- list.files(a$dir, "^proportions_.*\\.tsv$", full.names = TRUE)
fs <- fs[!grepl("_initial\\.tsv$", fs)]
if (!length(fs)) stop("no proportions_<region>.tsv in ", a$dir)
d <- rbindlist(lapply(fs, fread), fill = TRUE)
d[, grep("_cv$", names(d), value = TRUE) := NULL]
types <- setdiff(names(d), c("sample_id", "region", "ref_region"))
for (t in types) set(d, which(is.na(d[[t]])), t, 0)
if (anyDuplicated(d$sample_id)) stop("duplicated sample_id across regions")
rs <- rowSums(d[, ..types])
if (any(abs(rs - 1) > 1e-3)) warning(sum(abs(rs - 1) > 1e-3), " samples whose proportions do not sum to 1")

neur <- intersect(c("excitatory", "inhibitory", "neuron_other"), types)
d[, neuron := rowSums(.SD), .SDcols = neur]
cov <- d[, .(sample_id, astrocyte, neuron, oligodendrocyte, microglia, vascular)]

dir.create(dirname(a$all_out), showWarnings = FALSE, recursive = TRUE)
fwrite(d, a$all_out, sep = "\t")
fwrite(cov, a$covariates)

# ---- summary -----------------------------------------------------------------
sm <- fread(a$samp_mdat, select = c("specimenID", "cohort"))
d[, cohort := sm$cohort[match(sample_id, make.names(sm$specimenID))]]
show <- c("neuron", "excitatory", "inhibitory", "astrocyte", "oligodendrocyte", "OPC", "microglia", "vascular")
show <- intersect(show, names(d))
r2 <- function(x) round(x, 3)
by_region <- d[, c(list(n = .N, ref = ref_region[1]), lapply(.SD, function(x) r2(mean(x)))), by = region, .SDcols = show][order(region)]
multi <- d[, if (uniqueN(cohort) > 1) .SD, by = region]
by_cohort <- multi[, c(list(n = .N), lapply(.SD, function(x) r2(mean(x)))), by = .(region, cohort), .SDcols = show][order(region, cohort)]
# share of the variance of each covariate between cohorts within region (eta^2)
eta <- multi[, lapply(.SD, function(x) {
        if (var(x) == 0) return(NA_real_)
        r2(1 - sum((x - ave(x, cohort))^2) / sum((x - mean(x))^2))
}), by = region, .SDcols = c("neuron", "oligodendrocyte", "microglia", "vascular")][order(region)]

sink(a$summary)
cat("BayesPrism proportions collected", format(Sys.time()), "\n")
cat("files:", length(fs), "| samples:", nrow(d), "| cohort matched:", sum(!is.na(d$cohort)), "\n")
cat("types:", paste(types, collapse = ", "), "\n")
cat("covariates (first = reference, dropped by 01_age_trend.R):", paste(names(cov)[-1], collapse = ", "), "\n\n")
cat("== Mean proportions per region ==\n"); print(by_region, row.names = FALSE)
cat("\n== Per region x cohort (regions with > 1 cohort) ==\n"); print(by_cohort, row.names = FALSE)
cat("\n== Share of variance between cohorts within region (eta^2) ==\n"); print(eta, row.names = FALSE)
sink()
cat(readLines(a$summary), sep = "\n")
