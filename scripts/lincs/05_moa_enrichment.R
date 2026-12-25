################################################################################
# LINCS, step 5: do compounds of pre-stated mechanism-of-action classes shift   #
# the clock scores differently from the other compounds?                        #
#                                                                              #
# Input: compound-level limma results of step 3 (--level name), the LINCS      #
# compound annotation (compoundinfo_beta.txt: cmap_name, moa, target; one row  #
# per compound x moa x target) and the class definitions                       #
# (scripts/lincs/moa_classes.tsv, written on 2026-12-24 BEFORE looking at any  #
# class result). Columns of the class file:                                    #
#   class, role (primary | sub | secondary | negative_control),                #
#   expected (direction of damaging - adaptive: down | up | none),             #
#   moa (regular expression on the LINCS moa label; a compound belongs to the  #
#     class if any of its labels matches),                                     #
#   target (optional: the compound must also have this target),                #
#   exclude_moa (optional: compounds with a label matching this are removed;   #
#     the keyword PPARG_TARGET removes compounds with target PPARG),           #
#   compounds (optional: comma-separated LINCS names added by hand; used for   #
#     compounds without a moa label, such as metformin).                       #
# Membership follows the LINCS labels as they are (no hand pruning).           #
#                                                                              #
# Test, per class and clock: --stat (default delta_sd, the change in units of  #
# the well-to-well SD) of the class compounds against ALL other compounds of   #
# the cell type (Wilcoxon rank-sum; AUC = probability that a class compound    #
# has a higher value than another compound; AUC < 0.5 = the class lowers the   #
# score more). Main quantity: damaging - adaptive of each pool (difference of  #
# the two statistics per compound).                                            #
#                                                                              #
# Pre-stated reading:                                                          #
#  - primary classes with expected = down (IGF / PI3K / Akt / mTOR inhibitors, #
#    HDAC inhibitors, PPAR-gamma agonists, hand-made geroprotector list):      #
#    damaging - adaptive AUC < 0.5; glucocorticoid agonists (expected = up):   #
#    AUC > 0.5.                                                                #
#  - 5 primary classes x 3 pools (strict, lenient, ying) = 15 tests on         #
#    damaging - adaptive: two-sided p < 0.05 / 15 = 0.0033 AND the expected    #
#    direction. p_bonf_primary is the p multiplied by 15.                      #
#  - negative controls (receptor antagonists without an ageing rationale)      #
#    should not pass that threshold; if they do, a hit in a primary class is   #
#    not specific.                                                             #
#  - sub (parts of the primary classes) and secondary (statins, COX            #
#    inhibitors) classes are descriptive.                                      #
#                                                                              #
# Output (<limma dir>/): moa_enrichment.tsv (all classes x clocks),            #
#   moa_members.tsv (class membership), moa_summary.txt (damaging - adaptive); #
#   with _<tag> before the extension if --tag (other class files, e.g. the     #
#   Repurposing Hub classes of step 8: --classes scripts/lincs/hub_classes.tsv #
#   --tag hub).                                                                #
#   Rscript scripts/lincs/05_moa_enrichment.R --limma results/lincs/drugs/NPC/limma_name_pass
# (env r-4.3.1: data.table, argparser)                                         #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Mechanism-of-action classes vs the other compounds, per clock.")
p <- add_argument(p, "--limma", help = "Step 3 output directory at --level name.")
p <- add_argument(p, "--classes", help = "Class definitions.", default = "scripts/lincs/moa_classes.tsv")
p <- add_argument(p, "--compoundinfo", help = "LINCS compoundinfo_beta.txt (cmap_name, moa, target).",
                  default = "/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/compoundinfo_beta.txt")
p <- add_argument(p, "--stat", help = "Statistic compared: delta_sd (default) or t.", default = "delta_sd")
p <- add_argument(p, "--min_n", help = "Minimum number of class compounds to test.", default = 3)
p <- add_argument(p, "--tag", help = "Suffix of the output files (for another class file, e.g. hub).", default = "")
a <- parse_args(p)
of <- function(f) file.path(a$limma, if (nzchar(a$tag)) sub("(\\.tsv|\\.txt)$", paste0("_", a$tag, "\\1"), f) else f)   # output file name

res <- fread(file.path(a$limma, "results.tsv"))
cmp <- unique(res$perturbation)
ci <- unique(fread(a$compoundinfo, select = c("cmap_name", "moa", "target"))[cmap_name %in% cmp])
cl <- fread(a$classes, sep = "\t", na.strings = NULL, colClasses = "character")
members <- function(r) {
        m <- ci[grepl(r$moa, moa)]
        if (nzchar(r$target)) m <- m[target == r$target]
        m <- unique(m$cmap_name)
        if (r$exclude_moa == "PPARG_TARGET") m <- setdiff(m, ci[target == "PPARG", cmap_name])
        else if (nzchar(r$exclude_moa)) m <- setdiff(m, ci[grepl(r$exclude_moa, moa), cmap_name])
        hand <- if (nzchar(r$compounds)) strsplit(r$compounds, ",")[[1]] else character(0)
        miss <- setdiff(hand, cmp)
        if (length(miss)) message(sprintf("%s: hand-listed compounds not in the data: %s", r$class, paste(miss, collapse = ", ")))
        sort(union(m, intersect(hand, cmp)))
}
mem <- rbindlist(lapply(seq_len(nrow(cl)), function(i) {
        m <- members(cl[i])
        if (!length(m)) return(NULL)
        data.table(class = cl$class[i], role = cl$role[i], perturbation = m)
}))
mem <- merge(mem, ci[, .(moa = paste(sort(unique(moa[moa != ""])), collapse = "|"), target = paste(sort(unique(target[target != ""])), collapse = ",")),
                     by = .(perturbation = cmap_name)], by = "perturbation", all.x = TRUE)
mem <- merge(mem, unique(res[, .(perturbation, n_pert)]), by = "perturbation")
setcolorder(mem, c("class", "role", "perturbation"))
fwrite(mem[order(match(class, cl$class), perturbation)], of("moa_members.tsv"), sep = "\t")

auc_test <- function(x, lab) {
        ok <- !is.na(x); x <- x[ok]; lab <- lab[ok]
        if (sum(lab) < a$min_n) return(list(n_class = sum(lab), n_other = sum(!lab), median_class = NA_real_, median_other = NA_real_, auc = NA_real_, p = NA_real_))
        w <- wilcox.test(x[lab], x[!lab])
        list(n_class = sum(lab), n_other = sum(!lab), median_class = median(x[lab]), median_other = median(x[!lab]),
             auc = unname(w$statistic) / (sum(lab) * sum(!lab)), p = w$p.value)
}
res[, stat := get(a$stat)]
w <- dcast(res, perturbation ~ clock, value.var = "stat")
pools <- unique(sub("_damaging$", "", grep("_damaging$", names(w), value = TRUE)))
pools <- pools[paste0(pools, "_adaptive") %in% names(w)]
for (pool in pools) w[, (paste0(pool, ": damaging - adaptive")) := get(paste0(pool, "_damaging")) - get(paste0(pool, "_adaptive"))]
vars <- setdiff(names(w), "perturbation")
out <- rbindlist(lapply(seq_len(nrow(cl)), function(i) {
        lab <- w$perturbation %in% mem[class == cl$class[i], perturbation]
        rbindlist(lapply(vars, function(v) cbind(data.table(class = cl$class[i], role = cl$role[i], expected = cl$expected[i], clock = v),
                                                 as.data.table(auc_test(w[[v]], lab)))))
}))
out[, contrast := grepl("damaging - adaptive", clock)]
n_prim <- out[role == "primary" & contrast == TRUE, .N]
out[, direction_ok := fifelse(expected == "down", auc < 0.5, fifelse(expected == "up", auc > 0.5, NA))]
out[, p_bonf_primary := fifelse(role == "primary" & contrast, pmin(1, p * n_prim), NA_real_)]
fwrite(out, of("moa_enrichment.tsv"), sep = "\t")

sink(of("moa_summary.txt"), split = TRUE)
cat(sprintf("Mechanism-of-action classes vs all other compounds (%s; %s; statistic %s)\n", a$limma, format(Sys.time()), a$stat))
cat(sprintf("%d compounds, %d with a moa label. AUC < 0.5: the class lowers the value more than the other compounds.\n", length(cmp), uniqueN(ci[moa != "", cmap_name])))
cat(sprintf("Primary threshold: two-sided p < 0.05 / %d = %.4f on damaging - adaptive, in the expected direction.\n\n", n_prim, 0.05 / n_prim))
s <- out[contrast == TRUE, .(class, role, expected, pool = sub(":.*", "", clock), n_class, median_class = round(median_class, 2),
                             median_other = round(median_other, 2), auc = round(auc, 3), p = signif(p, 2), direction_ok, p_bonf_primary = signif(p_bonf_primary, 2))]
cat("===== damaging - adaptive =====\n"); print(as.data.frame(s), row.names = FALSE)
for (k in c("damaging", "adaptive")) {
        cat(sprintf("\n===== %s clocks alone =====\n", k))
        s <- out[grepl(paste0("_", k, "$"), clock), .(class, role, clock, n_class, median_class = round(median_class, 2), median_other = round(median_other, 2),
                                                        auc = round(auc, 3), p = signif(p, 2))]
        print(as.data.frame(s), row.names = FALSE)
}
sink()
