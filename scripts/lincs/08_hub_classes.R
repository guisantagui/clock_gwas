################################################################################
# LINCS, step 8: drug classes from the Broad Drug Repurposing Hub (clinical     #
# indication, disease area, mechanism), in the format of moa_classes.tsv, so    #
# that steps 5 (class against the other compounds) and 7 (against random        #
# gene-set pairs) run on them unchanged.                                        #
#                                                                              #
# Hub files (data/lincs/repurposing_hub/, release 2020-03-24; downloaded        #
# 2026-12-25 from https://s3.amazonaws.com/data.clue.io/repurposing/downloads/: #
# repurposing_drugs_20200324.txt, repurposing_samples_20200324.txt; Corsello    #
# 2017, Nat Med; non-commercial use).                                           #
# Hub drug -> LINCS compound (compoundinfo_beta.txt): same Broad compound ID    #
# (first 13 characters of the Hub broad_id = LINCS pert_id), or same InChIKey,  #
# or same name (lower case, letters and digits only).                           #
#                                                                              #
# Rules (scripts/lincs/hub_class_rules.tsv, written 2026-12-25 after counting   #
# the compounds per indication in NPC and BEFORE any class result): class,      #
# role, expected, field (indication | disease_area | moa | clinical_phase of    #
# the Hub; fields with several values are split on "|"), regex (a compound      #
# belongs to the class if any value matches).                                   #
#                                                                              #
# Output: --out (scripts/lincs/hub_classes.tsv; class, role, expected, moa =    #
# a rule that matches nothing, target, exclude_moa, compounds = LINCS names     #
# separated by commas) and <hub dir>/hub_lincs_match.tsv (LINCS name, Hub       #
# drug, matched_by, clinical_phase, moa, disease_area, indication).             #
#   Rscript scripts/lincs/08_hub_classes.R        (env r-4.3.1: data.table, argparser)
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
})
p <- arg_parser("Repurposing Hub classes for the LINCS compounds.")
p <- add_argument(p, "--hub_dir", help = "Folder with the Hub files.", default = "data/lincs/repurposing_hub")
p <- add_argument(p, "--release", help = "Release tag of the Hub files.", default = "20200324")
p <- add_argument(p, "--rules", help = "Class rules.", default = "scripts/lincs/hub_class_rules.tsv")
p <- add_argument(p, "--compoundinfo", help = "LINCS compoundinfo_beta.txt.",
                  default = "/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/compoundinfo_beta.txt")
p <- add_argument(p, "--out", help = "Class file for steps 5 and 7.", default = "scripts/lincs/hub_classes.tsv")
a <- parse_args(p)
rd <- function(f) fread(cmd = sprintf("grep -v '^!' '%s'", f), sep = "\t", quote = "")
d <- rd(file.path(a$hub_dir, sprintf("repurposing_drugs_%s.txt", a$release)))
s <- rd(file.path(a$hub_dir, sprintf("repurposing_samples_%s.txt", a$release)))
ci <- unique(fread(a$compoundinfo, select = c("pert_id", "cmap_name", "inchi_key")))
norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
s[, brd := substr(broad_id, 1, 13)]
m <- rbind(merge(ci, unique(s[, .(brd, pert_iname)]), by.x = "pert_id", by.y = "brd")[, .(cmap_name, pert_iname, matched_by = "broad_id")],
           merge(ci[inchi_key != ""], unique(s[InChIKey != "", .(InChIKey, pert_iname)]), by.x = "inchi_key", by.y = "InChIKey")[, .(cmap_name, pert_iname, matched_by = "inchikey")],
           merge(ci[, .(cmap_name, nm = norm(cmap_name))], data.table(pert_iname = d$pert_iname, nm = norm(d$pert_iname)), by = "nm")[, .(cmap_name, pert_iname, matched_by = "name")])
m <- m[, .(matched_by = paste(unique(matched_by), collapse = "+")), by = .(cmap_name, pert_iname)]
m <- merge(m, d, by = "pert_iname")
setcolorder(m, "cmap_name")
fwrite(m[order(cmap_name)], file.path(a$hub_dir, "hub_lincs_match.tsv"), sep = "\t")
message(sprintf("Hub: %d drugs; LINCS compounds matched: %d (to more than one Hub drug: %d)", nrow(d), uniqueN(m$cmap_name),
                sum(m[, uniqueN(pert_iname), by = cmap_name]$V1 > 1)))
if (any(grepl(",", m$cmap_name))) stop("LINCS names with a comma cannot go in the comma-separated compound list")

rl <- fread(a$rules, sep = "\t", quote = "", colClasses = "character")
out <- rbindlist(lapply(seq_len(nrow(rl)), function(i) {
        v <- m[, .(value = unlist(strsplit(get(rl$field[i]), "|", fixed = TRUE))), by = cmap_name]
        cmp <- sort(unique(v[grepl(rl$regex[i], value), cmap_name]))
        data.table(class = rl$class[i], role = rl$role[i], expected = rl$expected[i], moa = "^NO_MOA_RULE$", target = "", exclude_moa = "",
                   compounds = paste(cmp, collapse = ","), n_lincs = length(cmp))
}))
print(as.data.frame(out[, .(class, role, expected, n_lincs)]), row.names = FALSE)
fwrite(out[, !"n_lincs"], a$out, sep = "\t", quote = FALSE)
