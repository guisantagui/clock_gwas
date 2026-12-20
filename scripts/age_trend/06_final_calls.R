################################################################################
# Age-trend arm, step 6: final calls = the 02 calls + the within-cohort check #
# of 05, per fold.                                                             #
#                                                                              #
# call_final:                                                                  #
#   up / down whose main trend is "contradicted" within cohorts (05: within-  #
#   cohort slope not significant and incompatible with the pooled slope, i.e. #
#   the pooled trend comes from differences between cohorts; mostly          #
#   pseudogenes / snoRNAs / miRNA hosts, 2026-12-17) -> "cohort_driven",      #
#   excluded from the damaging / adaptive classification. Everything else    #
#   keeps the 02 call.                                                         #
# Also per gene and fold: nonmono_within (non-monotonic genes: both_confirmed #
# / contradicted / inconclusive / one_phase) and the 05 checks.               #
# Each fold uses only its own 05 result (leakage rule); fold 0 = reported.    #
#                                                                              #
# Outputs (--dir): calls_final_by_fold.tsv.gz, calls_final_full.tsv.gz (fold  #
# 0), calls_final_stability.tsv.gz, calls_final_summary.txt.                  #
#                                                                              #
# Usage (env r-4.3.1): Rscript scripts/age_trend/06_final_calls.R \            #
#                          --dir results/age_trend/clock_v5/granular                 #
################################################################################
suppressPackageStartupMessages({library(argparser); library(data.table)})
p <- arg_parser("Final age-trend calls with the within-cohort check")
p <- add_argument(p, "--dir", help = "01 / 02 / 05 output directory", default = "results/age_trend/clock_v5/granular")
p <- add_argument(p, "--allow_missing", help = "proceed if some folds lack a 05 result", flag = TRUE)
a <- parse_args(p)

cl <- fread(file.path(a$dir, "calls_by_fold.tsv.gz"))
f <- list.files(file.path(a$dir, "within_cohort"), "^shapes_rep[0-9]+_fold[0-9]+\\.tsv\\.gz$", full.names = TRUE)
wc <- rbindlist(lapply(f, fread), fill = TRUE)
folds <- unique(cl[, .(rep, fold)]); have <- unique(wc[, .(rep, fold)])
miss <- folds[!have, on = .(rep, fold)]
if (nrow(miss)) {
        m <- paste(sprintf("rep%d_fold%d", miss$rep, miss$fold), collapse = ", ")
        if (!a$allow_missing) stop("no 05 result for: ", m) else message("missing 05 results (kept the 02 call): ", m)
}
keep <- c("gene", "rep", "fold", "n_phase", "turn_age", "check_main", "check_minor", "verdict",
          "meta_slope_main", "pooled_slope_main", "z_dir_main", "z_dir_minor", "cohorts_main")
d <- merge(cl, wc[, intersect(keep, names(wc)), with = FALSE], by = c("gene", "rep", "fold"), all.x = TRUE)
d[, call_final := fifelse(call %in% c("up", "down") & check_main %in% "contradicted", "cohort_driven", call)]
d[, nonmono_within := fifelse(call != "non_monotonic", NA_character_,
                              fcase(n_phase %in% 1L, "one_phase",
                                    check_main %like% "^confirmed" & check_minor %like% "^confirmed", "both_confirmed",
                                    check_main %in% "contradicted" | check_minor %in% "contradicted", "contradicted",
                                    default = "inconclusive"))]
fwrite(d, file.path(a$dir, "calls_final_by_fold.tsv.gz"), sep = "\t")
full <- d[fold == 0]
fwrite(full, file.path(a$dir, "calls_final_full.tsv.gz"), sep = "\t")

lv <- c("up", "down", "non_monotonic", "unclear", "cohort_driven", "no_trend")
cv <- d[fold != 0 & !is.na(call_final)]
st <- dcast(cv, gene ~ factor(call_final, levels = lv), fun.aggregate = length, drop = FALSE, value.var = "call_final")
for (l in lv) if (!l %in% names(st)) st[, (l) := 0L]
st[, n_fit := rowSums(.SD), .SDcols = lv]
st <- merge(st, full[, .(gene, call_full = call_final)], by = "gene", all = TRUE)
st[, agree_full := fcase(call_full == "up", up, call_full == "down", down, call_full == "non_monotonic", non_monotonic,
                         call_full == "unclear", unclear, call_full == "cohort_driven", cohort_driven,
                         call_full == "no_trend", no_trend) / pmax(n_fit, 1)]
fwrite(st, file.path(a$dir, "calls_final_stability.tsv.gz"), sep = "\t")

sink(file.path(a$dir, "calls_final_summary.txt"), split = TRUE)
cat("Final age-trend calls (02 + within-cohort check 05),", format(Sys.time()), "\n")
cat("dir:", a$dir, "| folds with a 05 result:", nrow(have), "of", nrow(folds), "\n\n")
cat("== Final calls per fold ==\n")
print(dcast(d[!is.na(call_final)], rep + fold ~ factor(call_final, levels = lv), fun.aggregate = length, value.var = "call_final"))
cat("\n== Fold 0 (reported) ==\n"); print(table(full$call_final))
cat("\nnon-monotonic, within-cohort verdict (fold 0):\n"); print(table(full$nonmono_within))
s2 <- st[!is.na(call_full) & n_fit > 0]
cat("\n== Stability: share of CV folds agreeing with the fold 0 final call ==\n")
print(s2[, .(genes = .N, median_agree = median(agree_full), all_folds_agree = round(mean(agree_full == 1), 3)), by = call_full][order(call_full)])
cat("\nfold 0 up / down genes called the opposite direction in any CV fold:",
    s2[call_full == "up" & down > 0, .N] + s2[call_full == "down" & up > 0, .N], "\n")
cat("fold 0 up / down genes cohort_driven in >= 1 CV fold:", s2[call_full %in% c("up", "down") & cohort_driven > 0, .N], "\n")
sink()
