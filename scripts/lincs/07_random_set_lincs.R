################################################################################
# LINCS, step 7: are the drug-class shifts of damaging - adaptive larger than   #
# those of random splits of age-trending genes?                                 #
#                                                                              #
# For one cell type, every clock of step 6 (real sets = replicate 0, and the   #
# random pairs) is scored in the wells as in step 2 (sum of coefficient x      #
# log2 expression) and tested per compound as in step 3 (--level name: treated #
# against the DMSO wells of the same batches, batch as blocking factor). The   #
# within-batch correlation of a compound is not re-estimated: the value of     #
# step 3 is read from <limma dir>/fit_info.tsv, so replicate 0 reproduces      #
# step 3 and the random clocks go through the same model. Wells and compounds  #
# are those of step 3 (same QC filter, read from the name of --limma).         #
# Then, as in step 5, for every class of moa_classes.tsv: Wilcoxon AUC of      #
# delta_sd, class compounds against all other compounds, for the damaging      #
# clock, the adaptive clock and damaging - adaptive.                           #
#                                                                              #
# Against the null: real AUC, mean / SD / central 95% of the random            #
# replicates, z = (real - null mean) / null SD, p_two (two-sided empirical,    #
# +1 correction; smallest value 2 / (replicates + 1)).                         #
# The null says how far damaging - adaptive (or one clock) moves for a drug    #
# class when the genes are random age-trending genes without MR support,       #
# matched in number and direction: a real value inside it is not specific to   #
# the MR classes.                                                              #
#                                                                              #
# Pre-stated (2026-12-24, STATUS.md): the leads of step 5 were chosen after    #
# seeing the data, so they count only if they pass this null. Tests named:     #
#   hdac, ying, damaging - adaptive, NPC and NEU;                              #
#   statin, strict and ying, damaging - adaptive, NPC;                         #
#   igf_pi3k_akt_mtor, strict, damaging clock, NPC.                            #
# 6 tests: two-sided empirical p < 0.05 / 6 = 0.0083.                          #
#                                                                              #
# Output (<limma dir>/): random_null_moa.tsv (class x target x term),          #
# random_null_moa_replicates.tsv.gz (AUC of every replicate),                  #
# random_null_check.tsv (replicate 0 against results.tsv of step 3),           #
# random_null_summary.txt (with _<tag> before the extension if --tag).         #
#   Rscript scripts/lincs/07_random_set_lincs.R --limma results/lincs/drugs/NPC/limma_name_pass --workers 8
# (env r-4.3.1: limma, data.table, argparser)                                  #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(limma)
        library(parallel)
})
p <- arg_parser("Drug-class contrasts of the real sets against random gene-set pairs.")
p <- add_argument(p, "--limma", help = "Step 3 output directory at --level name (inside the cell directory).")
p <- add_argument(p, "--coefs", help = "Coefficients of step 6.", default = "results/lincs/random_sets/random_clock_coefficients.tsv.gz")
p <- add_argument(p, "--targets", help = "Targets (target, pool).", default = "scripts/random_gene_null/targets_causal.tsv")
p <- add_argument(p, "--classes", help = "Class definitions.", default = "scripts/lincs/moa_classes.tsv")
p <- add_argument(p, "--compoundinfo", help = "LINCS compoundinfo_beta.txt.",
                  default = "/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/compoundinfo_beta.txt")
p <- add_argument(p, "--mapping", help = "Symbol to Ensembl mapping of the LINCS genes.", default = "data/lincs/lincs_symbol_to_ensembl.tsv")
p <- add_argument(p, "--min_n", help = "Minimum number of class compounds to test.", default = 3)
p <- add_argument(p, "--workers", help = "Parallel workers.", default = 1)
p <- add_argument(p, "--tag", help = "Suffix of the output files (for a second set of random clocks).", default = "")
a <- parse_args(p)
of <- function(f) file.path(a$limma, if (nzchar(a$tag)) sub("(\\.tsv\\.gz|\\.tsv|\\.txt)$", paste0("_", a$tag, "\\1"), f) else f)   # output file name
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
dir <- dirname(a$limma)
qc <- sub(".*_", "", basename(a$limma))
stopifnot(grepl("^limma_name_", basename(a$limma)), qc %in% c("pass", "all"))

# scores of every clock (as step 2)
expr <- readRDS(file.path(dir, "expr.rds"))
mp <- fread(a$mapping)[status == "kept" & ensembl_gene_id != ""]
mp <- mp[symbol %in% rownames(expr) & !duplicated(ensembl_gene_id)]
ens <- setNames(mp$symbol, mp$ensembl_gene_id)
co <- fread(a$coefs)
co[, feature := sub("\\..*$", "", feature)]
co <- co[feature %in% names(ens)]
co[, clock := paste(target, b, class, sep = "|")]
clocks <- unique(co$clock); genes <- unique(co$feature)
W <- matrix(0, length(clocks), length(genes), dimnames = list(clocks, genes))
W[cbind(match(co$clock, clocks), match(co$feature, genes))] <- co$coefficient
Y <- W %*% expr[ens[genes], , drop = FALSE]                       # clocks x wells
rm(expr); invisible(gc())
msg(nrow(Y), " clocks scored in ", ncol(Y), " wells")

# wells and units as step 3
mdat <- fread(file.path(dir, "mdat.csv"), colClasses = list(character = "qc_pass"))
stopifnot(identical(mdat$id, colnames(Y)))
keep <- if (qc == "pass") !is.na(mdat$qc_pass) & mdat$qc_pass == "1" else rep(TRUE, nrow(mdat))
ctrl_batches <- unique(mdat$batch[keep & mdat$exper_group == "ctrl"])
keep <- keep & !(mdat$exper_group == "pert" & !mdat$batch %in% ctrl_batches)
mdat <- mdat[keep]; Y <- Y[, keep, drop = FALSE]
is_ctrl <- mdat$exper_group == "ctrl"
fi <- fread(file.path(a$limma, "fit_info.tsv"))
idx_unit <- split(which(!is_ctrl), mdat$pertname[!is_ctrl])
idx_ctrl_batch <- split(which(is_ctrl), mdat$batch[is_ctrl])
fit_one <- function(i) {
        ip <- idx_unit[[fi$perturbation[i]]]
        ic <- unlist(idx_ctrl_batch[unique(mdat$batch[ip])], use.names = FALSE)
        sel <- c(ic, ip)
        stopifnot(length(ip) == fi$n_pert[i], length(ic) == fi$n_ctrl[i])
        design <- model.matrix(~ factor(c(rep("ctrl", length(ic)), rep("pert", length(ip))), levels = c("ctrl", "pert")))
        y <- Y[, sel, drop = FALSE]
        fit <- if (is.na(fi$correlation[i])) lmFit(y, design) else lmFit(y, design, block = mdat$batch[sel], correlation = fi$correlation[i])
        fit$coefficients[, 2] / fit$sigma                         # delta_sd
}
D <- mclapply(seq_len(nrow(fi)), function(i) tryCatch(fit_one(i), error = function(e) structure(conditionMessage(e), class = "fit_error")), mc.cores = a$workers)
bad <- vapply(D, inherits, logical(1), "fit_error")
if (any(bad)) stop(sum(bad), " compounds failed, e.g. ", fi$perturbation[which(bad)[1]], ": ", D[[which(bad)[1]]])
D <- do.call(cbind, D); colnames(D) <- fi$perturbation           # clocks x compounds
msg("limma done: ", ncol(D), " compounds")

# replicate 0 against step 3
tg <- fread(a$targets)
r3 <- fread(file.path(a$limma, "results.tsv"))
chk <- rbindlist(lapply(grep("\\|0\\|", rownames(D), value = TRUE), function(cn) {
        z <- strsplit(cn, "|", fixed = TRUE)[[1]]
        o <- r3[clock == paste(tg$pool[tg$target == z[1]], z[3], sep = "_")]
        if (!nrow(o)) return(NULL)
        data.table(clock = o$clock[1], cor_delta_sd = cor(o$delta_sd, D[cn, o$perturbation], use = "complete.obs"),
                   max_abs_diff = max(abs(o$delta_sd - D[cn, o$perturbation]), na.rm = TRUE))
}))
fwrite(chk, of("random_null_check.tsv"), sep = "\t")

# class membership (as step 5)
ci <- unique(fread(a$compoundinfo, select = c("cmap_name", "moa", "target"))[cmap_name %in% colnames(D)])
cl <- fread(a$classes, sep = "\t", na.strings = NULL, colClasses = "character")
members <- function(r) {
        m <- ci[grepl(r$moa, moa)]
        if (nzchar(r$target)) m <- m[target == r$target]
        m <- unique(m$cmap_name)
        if (r$exclude_moa == "PPARG_TARGET") m <- setdiff(m, ci[target == "PPARG", cmap_name])
        else if (nzchar(r$exclude_moa)) m <- setdiff(m, ci[grepl(r$exclude_moa, moa), cmap_name])
        hand <- if (nzchar(r$compounds)) strsplit(r$compounds, ",")[[1]] else character(0)
        union(m, intersect(hand, colnames(D)))
}
mem <- lapply(seq_len(nrow(cl)), function(i) colnames(D) %in% members(cl[i]))
names(mem) <- cl$class
mem <- mem[sapply(mem, sum) >= a$min_n]

# AUC of every class for every clock and for damaging - adaptive: rank-based, all replicates at once
key <- as.data.table(tstrsplit(rownames(D), "|", fixed = TRUE)); setnames(key, c("target", "b", "class")); key[, b := as.integer(b)]
pairs <- merge(key[class == "damaging", .(target, b, i_d = which(key$class == "damaging"))],
               key[class == "adaptive", .(target, b, i_a = which(key$class == "adaptive"))], by = c("target", "b"))
M <- list(damaging = D[pairs$i_d, , drop = FALSE], adaptive = D[pairs$i_a, , drop = FALSE])
M[["damaging - adaptive"]] <- M$damaging - M$adaptive
auc_rows <- function(X, lab) {                                   # AUC per row; NA compounds dropped per row
        apply(X, 1, function(x) { ok <- !is.na(x); l <- lab[ok]; n1 <- sum(l); n0 <- sum(!l)
                if (n1 < a$min_n) return(NA_real_)
                (sum(rank(x[ok])[l]) - n1 * (n1 + 1) / 2) / (n1 * n0) })
}
rep_auc <- rbindlist(lapply(names(mem), function(cn) rbindlist(lapply(names(M), function(tm)
        data.table(class = cn, n_class = sum(mem[[cn]]), target = pairs$target, b = pairs$b, term = tm, auc = auc_rows(M[[tm]], mem[[cn]]))))))
fwrite(rep_auc, of("random_null_moa_replicates.tsv.gz"), sep = "\t")
out <- rep_auc[, {
        real <- auc[b == 0]; nl <- auc[b > 0 & !is.na(auc)]
        list(n_class = n_class[1], real = real, null_mean = mean(nl), null_sd = sd(nl), null_lo = quantile(nl, 0.025), null_hi = quantile(nl, 0.975),
             z = (real - mean(nl)) / sd(nl), p_two = min(1, 2 * min((sum(nl >= real) + 1) / (length(nl) + 1), (sum(nl <= real) + 1) / (length(nl) + 1))),
             n_random = length(nl))
}, by = .(class, target, term)]
out <- merge(out, cl[, .(class, role)], by = "class", sort = FALSE)
fwrite(out, of("random_null_moa.tsv"), sep = "\t")

options(width = 200)
sink(of("random_null_summary.txt"), split = TRUE)
cat(sprintf("Drug classes: real gene sets against random gene-set pairs (%s; %s)\n", a$limma, format(Sys.time())))
cat("AUC of delta_sd, class compounds against all other compounds (< 0.5: the class lowers the value more).\n")
cat("null: the same AUC for random age-trending gene sets of matched size and direction; p_two: two-sided empirical.\n\n")
cat("Replicate 0 against step 3 (should agree):\n"); print(as.data.frame(chk), row.names = FALSE)
named <- rbind(data.table(class = "hdac", target = "pooled_ying", term = "damaging - adaptive"),
               data.table(class = "statin", target = c("pooled_strict", "pooled_ying"), term = "damaging - adaptive"),
               data.table(class = "igf_pi3k_akt_mtor", target = "pooled_strict", term = "damaging"))
fmt <- function(x) as.data.frame(x[, .(class, role, n_class, target = sub("pooled_", "", target), term, real = round(real, 3), null_mean = round(null_mean, 3),
                                         null_sd = round(null_sd, 3), null_95 = sprintf("%.2f to %.2f", null_lo, null_hi), z = round(z, 2), p_two = signif(p_two, 2))])
nm <- merge(named, out, by = c("class", "target", "term"), sort = FALSE)
if (nrow(nm)) { cat("\n===== Tests named in advance (threshold p_two < 0.0083) =====\n"); print(fmt(nm), row.names = FALSE)
} else {       # another class file (e.g. the Repurposing Hub classes): the primary classes, damaging - adaptive
        cat("\n===== Primary classes, damaging - adaptive =====\n"); print(fmt(out[role == "primary" & term == "damaging - adaptive"]), row.names = FALSE) }
for (tm in names(M)) { cat(sprintf("\n===== all classes: %s =====\n", tm)); print(fmt(out[term == tm]), row.names = FALSE) }
sink()
