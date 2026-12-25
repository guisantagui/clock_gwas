################################################################################
# LINCS, step 4 (prototype): do compounds that extend lifespan in animal models #
# (DrugAge) shift the clock scores differently from the other compounds?        #
#                                                                              #
# Input: compound-level limma results of step 3 (--level name) and DrugAge     #
# (data/lincs/drugage.csv; https://genomics.senescence.info/drugs/).           #
# DrugAge-positive compound = at least --min_exp experiments with a positive   #
# average lifespan change flagged significant ("S"); --species restricts the   #
# experiments (regular expression on the species, e.g. "Mus|Rattus").          #
# Compounds are matched by name (lower case, letters and digits only) or by    #
# the first block of the InChIKey (DrugAge keys from PubChem,                  #
# 00_drugage_inchikey.py; LINCS keys from compoundinfo_beta.txt).              #
#                                                                              #
# Per clock: --stat of the DrugAge-positive compounds against all other        #
# compounds of the cell type (Wilcoxon rank-sum test; AUC = probability that a #
# positive compound has a higher value than another one; AUC < 0.5 = the       #
# positive compounds lower the clock score more). --stat delta_sd (default) is #
# the change in units of the well-to-well SD; t grows with the number of       #
# wells, and DrugAge compounds have more wells than the rest. Also the paired  #
# contrast damaging - adaptive of each pool (difference of the two statistics  #
# per compound).                                                               #
# Hypothesis from Ying 2024: lifespan-extending compounds lower the damaging   #
# score (AUC < 0.5) and do not lower, or raise, the adaptive score.            #
#                                                                              #
# Output (<limma dir>/): drugage_enrichment.tsv, drugage_matched.tsv.          #
#   Rscript scripts/lincs/04_drugage_enrichment.R --limma results/lincs/drugs/NPC/limma_name_pass
# (env r-4.3.1: data.table, argparser)                                         #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("DrugAge compounds vs the rest, per clock.")
p <- add_argument(p, "--limma", help = "Step 3 output directory at --level name.")
p <- add_argument(p, "--drugage", help = "DrugAge csv.", default = "data/lincs/drugage.csv")
p <- add_argument(p, "--species", help = "Regular expression on the DrugAge species ('' = all).", default = "")
p <- add_argument(p, "--min_exp", help = "Minimum number of significant positive experiments.", default = 1)
p <- add_argument(p, "--tag", help = "Suffix of the output files.", default = "")
p <- add_argument(p, "--inchikey", help = "DrugAge name -> InChIKey (00_drugage_inchikey.py); '' = match by name only.", default = "data/lincs/drugage_inchikey.tsv")
p <- add_argument(p, "--compoundinfo", help = "LINCS compoundinfo_beta.txt (cmap_name, inchi_key).",
                  default = "/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/compoundinfo_beta.txt")
p <- add_argument(p, "--stat", help = "Statistic compared: delta_sd (effect size; default, does not grow with the number of wells) or t.", default = "delta_sd")
a <- parse_args(p)
norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))

da <- fread(a$drugage)
if (nzchar(a$species)) da <- da[grepl(a$species, species)]
pos <- da[avg_lifespan_change_percent > 0 & avg_lifespan_significance == "S", .(n_exp = .N, species = paste(sort(unique(species)), collapse = "; "),
                                                                                median_change = median(avg_lifespan_change_percent)), by = compound_name]
pos <- pos[n_exp >= a$min_exp]
pos[, key := norm(compound_name)]
res <- fread(file.path(a$limma, "results.tsv"))
# LINCS compound -> DrugAge compound: same name, or same first block of the InChIKey (molecular skeleton)
lk <- data.table(perturbation = unique(res$perturbation))
lk[, by_name := pos$compound_name[match(norm(perturbation), pos$key)]]
lk[, by_key := NA_character_]
if (nzchar(a$inchikey) && file.exists(a$inchikey) && file.exists(a$compoundinfo)) {
        ik <- fread(a$inchikey)[inchikey != "" & compound_name %in% pos$compound_name]
        ik[, block := substr(inchikey, 1, 14)]
        ci <- unique(fread(a$compoundinfo, select = c("cmap_name", "inchi_key"))[inchi_key != ""])
        ci[, block := substr(inchi_key, 1, 14)]
        ci <- merge(ci, ik[, .(block, compound_name)], by = "block", allow.cartesian = TRUE)
        lk[, by_key := ci$compound_name[match(perturbation, ci$cmap_name)]]
}
lk[, drugage_name := fifelse(!is.na(by_name), by_name, by_key)]
lk[, matched_by := fifelse(!is.na(by_name), "name", fifelse(!is.na(by_key), "inchikey", NA_character_))]
res[, drugage := perturbation %in% lk[!is.na(drugage_name), perturbation]]
m <- merge(unique(res[drugage == TRUE, .(perturbation, n_pert)]), lk[, .(perturbation, drugage_name, matched_by)], by = "perturbation")
m <- merge(m, pos[, .(drugage_name = compound_name, n_exp, species, median_change)], by = "drugage_name")
message(sprintf("matched by name: %d, by InChIKey only: %d", sum(m$matched_by == "name"), sum(m$matched_by == "inchikey")))
sfx <- paste0(if (a$stat == "t") "_t" else "", if (nzchar(a$tag)) paste0("_", a$tag) else "")
fwrite(m[order(-n_exp)], file.path(a$limma, sprintf("drugage_matched%s.tsv", sfx)), sep = "\t")
nw <- unique(res[, .(perturbation, drugage, n_pert)])
message(sprintf("treated wells per compound, median: DrugAge-positive %s, others %s", nw[drugage == TRUE, median(n_pert)], nw[drugage == FALSE, median(n_pert)]))
message(sprintf("DrugAge: %d positive compounds (%s); %d of the %d LINCS compounds match", nrow(pos),
                if (nzchar(a$species)) a$species else "all species", nrow(m), uniqueN(res$perturbation)))

auc_test <- function(x, lab) {
        ok <- !is.na(x); x <- x[ok]; lab <- lab[ok]
        if (sum(lab) < 3 || sum(!lab) < 3) return(list(n_pos = sum(lab), n_other = sum(!lab), median_pos = NA_real_, median_other = NA_real_, auc = NA_real_, p = NA_real_))
        w <- wilcox.test(x[lab], x[!lab])
        list(n_pos = sum(lab), n_other = sum(!lab), median_pos = median(x[lab]), median_other = median(x[!lab]),
             auc = unname(w$statistic) / (sum(lab) * sum(!lab)), p = w$p.value)
}
res[, stat := get(a$stat)]
out <- res[, auc_test(stat, drugage), by = clock]
# paired contrast per pool: t of the damaging clock minus t of the adaptive clock
w <- dcast(res, perturbation + drugage ~ clock, value.var = "stat")
for (pool in unique(sub("_damaging$", "", grep("_damaging$", names(w), value = TRUE)))) {
        d <- paste0(pool, "_damaging"); ad <- paste0(pool, "_adaptive")
        if (!ad %in% names(w)) next
        out <- rbind(out, cbind(clock = paste0(pool, ": damaging - adaptive"), as.data.table(auc_test(w[[d]] - w[[ad]], w$drugage))))
}
fwrite(out, file.path(a$limma, sprintf("drugage_enrichment%s.tsv", sfx)), sep = "\t")
print(as.data.frame(out[, .(clock, n_pos, n_other, median_pos = round(median_pos, 2), median_other = round(median_other, 2),
                            auc = round(auc, 3), p = signif(p, 2))]), row.names = FALSE)
