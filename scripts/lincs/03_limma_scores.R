################################################################################
# LINCS, step 3: differential clock score of every perturbation (limma).        #
#                                                                              #
# Adapted from metabognn_dev/scripts/compute_labels/limma_DE.R. Same model:     #
# for each perturbation, its wells against the control wells of the same       #
# batches (plate_cell_time, so the same timepoint), controls as the reference  #
# level, batch as a blocking factor with limma::duplicateCorrelation when the  #
# perturbation spans several batches. Differences:                             #
#   * the features are the clock scores of step 2 (a handful of rows), not     #
#     genes, so the statistics are ordinary t tests of the limma fit (no       #
#     eBayes: there are too few rows to pool variances), and no checkpoints    #
#     are needed (seconds per perturbation);                                   #
#   * --level: what counts as one perturbation:                                #
#       dose_time  name_dose_time (as in limma_DE.R);                          #
#       name       all doses and times of a compound pooled (more wells per    #
#                  test; needed for NEU, where most dose_time groups have one  #
#                  QC-passing well);                                           #
#   * --qc pass (default; wells with qc_pass == 1, and perturbation wells of   #
#     batches left without controls dropped) or all.                           #
#                                                                              #
# Output (<dir>/limma_<level>_<qc>/): results.tsv, one row per perturbation    #
# and clock: n_pert, n_ctrl, n_batches, correlation, basal (control mean),     #
# delta (treated - control, in score units), se, t, df, p, q (BH over the      #
# perturbations of a clock), delta_sd (delta / residual SD: change in units of #
# the well-to-well SD); fit_info.tsv; qc_filter.txt.                           #
#   Rscript scripts/lincs/03_limma_scores.R --dir results/lincs/drugs/NPC --level name
# (env r-4.3.1: limma, statmod, data.table, argparser)                         #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(limma)
        library(parallel)
})
p <- arg_parser("limma on the clock scores of LINCS wells.")
p <- add_argument(p, "--dir", help = "Cell directory (mdat.csv, clock_scores.csv).")
p <- add_argument(p, "--level", help = "dose_time or name.", default = "dose_time")
p <- add_argument(p, "--qc", help = "pass (qc_pass == 1 only) or all.", default = "pass")
p <- add_argument(p, "--min_wells", help = "Minimum treated wells per perturbation.", default = 2)
p <- add_argument(p, "--workers", help = "Parallel workers.", default = 1)
a <- parse_args(p)
stopifnot(a$level %in% c("dose_time", "name"), a$qc %in% c("pass", "all"))
out_dir <- file.path(a$dir, sprintf("limma_%s_%s", a$level, a$qc))
dir.create(out_dir, showWarnings = FALSE)

mdat <- fread(file.path(a$dir, "mdat.csv"), colClasses = list(character = "qc_pass"))
sc <- fread(file.path(a$dir, "clock_scores.csv"))
stopifnot(identical(mdat$id, sc$id))
clocks <- setdiff(names(sc), "id")
Y <- t(as.matrix(sc[, ..clocks]))                 # clocks x wells
colnames(Y) <- sc$id

keep <- rep(TRUE, nrow(mdat))
pass <- !is.na(mdat$qc_pass) & mdat$qc_pass == "1"
if (a$qc == "pass") keep <- pass
ctrl_batches <- unique(mdat$batch[keep & mdat$exper_group == "ctrl"])
no_ctrl <- keep & mdat$exper_group == "pert" & !mdat$batch %in% ctrl_batches
keep <- keep & !no_ctrl
qc_log <- c(sprintf("qc = %s", a$qc),
            sprintf("perturbation wells: %d, failing QC (or no flag): %d, in batches without kept controls: %d",
                    sum(mdat$exper_group == "pert"), sum(!pass & mdat$exper_group == "pert"), sum(no_ctrl)),
            sprintf("control wells: %d, failing QC (or no flag): %d", sum(mdat$exper_group == "ctrl"), sum(!pass & mdat$exper_group == "ctrl")),
            sprintf("kept: %d perturbation and %d control wells", sum(keep & mdat$exper_group == "pert"), sum(keep & mdat$exper_group == "ctrl")))
message(paste(qc_log, collapse = "\n  "))
writeLines(qc_log, file.path(out_dir, "qc_filter.txt"))
mdat <- mdat[keep]; Y <- Y[, keep, drop = FALSE]

mdat[, unit := if (a$level == "name") pertname else perturbation]
is_ctrl <- mdat$exper_group == "ctrl"
units <- mdat[!is_ctrl, .N, by = unit][N >= a$min_wells, unit]
message(sprintf("%d perturbations (%s) with at least %d treated wells; %d clocks", length(units), a$level, a$min_wells, length(clocks)))
idx_unit <- split(which(!is_ctrl), mdat$unit[!is_ctrl])
idx_ctrl_batch <- split(which(is_ctrl), mdat$batch[is_ctrl])

fit_one <- function(u) {
        ip <- idx_unit[[u]]
        ic <- unlist(idx_ctrl_batch[unique(mdat$batch[ip])], use.names = FALSE)
        sel <- c(ic, ip)
        grp <- factor(c(rep("ctrl", length(ic)), rep("pert", length(ip))), levels = c("ctrl", "pert"))
        batch <- mdat$batch[sel]
        nb <- uniqueN(batch)
        if (length(sel) < 3 || !length(ic)) return(NULL)
        design <- model.matrix(~ grp)
        y <- Y[, sel, drop = FALSE]
        rho <- NA_real_
        fit <- if (nb > 1) {
                rho <- tryCatch(suppressWarnings(duplicateCorrelation(y, design, block = batch)$consensus.correlation), error = function(e) NA_real_)
                if (is.na(rho)) lmFit(y, design) else lmFit(y, design, block = batch, correlation = rho)
        } else lmFit(y, design)
        se <- fit$stdev.unscaled[, 2] * fit$sigma
        t <- fit$coefficients[, 2] / se
        data.table(perturbation = u, clock = rownames(y), n_pert = length(ip), n_ctrl = length(ic), n_batches = nb, correlation = rho,
                   basal = fit$coefficients[, 1], delta = fit$coefficients[, 2], se = se, t = t, df = fit$df.residual,
                   p = 2 * pt(-abs(t), fit$df.residual), delta_sd = fit$coefficients[, 2] / fit$sigma)
}
res <- mclapply(units, function(u) tryCatch(fit_one(u), error = function(e) structure(conditionMessage(e), class = "fit_error")),
                mc.cores = a$workers)
bad <- vapply(res, inherits, logical(1), "fit_error")
if (any(bad)) stop(sum(bad), " perturbations failed, e.g. ", units[which(bad)[1]], ": ", res[[which(bad)[1]]])
res <- rbindlist(res)
res[, q := p.adjust(p, method = "BH"), by = clock]
fwrite(res, file.path(out_dir, "results.tsv"), sep = "\t")
fwrite(unique(res[, .(perturbation, n_pert, n_ctrl, n_batches, correlation)]), file.path(out_dir, "fit_info.tsv"), sep = "\t")
writeLines("reference level: ctrl (delta = treated - control)", file.path(out_dir, "reference_level.txt"))

sm <- res[, .(perturbations = .N, median_n_pert = as.numeric(median(n_pert)), q05_up = sum(q < 0.05 & delta > 0, na.rm = TRUE),
              q05_down = sum(q < 0.05 & delta < 0, na.rm = TRUE), median_delta_sd = median(delta_sd, na.rm = TRUE)), by = clock]
fwrite(sm, file.path(out_dir, "summary.tsv"), sep = "\t")
print(as.data.frame(sm), row.names = FALSE)
