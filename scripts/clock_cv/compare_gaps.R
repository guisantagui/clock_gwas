################################################################################
# Compare the individual age gaps of two clock runs (e.g. v4 vs v5).           #
#   Rscript scripts/clock_cv/compare_gaps.R <old individual_gaps.csv> \       #
#           <new individual_gaps.csv>                                          #
# Prints: individuals dropped / added, agreement per gap metric (all and       #
# genotyped), change for individuals with a spinal cord sample, case - control #
# gap_blup per cohort and pooled. Used 2026-12-20 for                          #
#   results/clock_cv_v4/gaps_2026-12-16/individual_gaps.csv vs                 #
#   results/clock_cv_v5/individual_gaps.csv (results in STATUS.md, clock v5).  #
################################################################################
suppressMessages(library(data.table))
args <- commandArgs(TRUE); stopifnot(length(args) == 2)
v4 <- fread(args[1])   # old run (suffix .4 below)
v5 <- fread(args[2])   # new run (suffix .5)
gaps <- c("gap_blup","gap_mean","gap_blup_lin","gap_mean_lin","gap_ageonly_mean")
cat("individuals v4", nrow(v4), "v5", nrow(v5), "| only v4:", length(setdiff(v4$individualID, v5$individualID)),
    "only v5:", length(setdiff(v5$individualID, v4$individualID)), "\n")
gone <- v4[!individualID %in% v5$individualID]
cat("dropped individuals: regions", paste(names(table(gone$regions)), table(gone$regions), collapse="; "),
    "| has_genomics", sum(gone$has_genomics), "| diagn", paste(names(table(gone$diagn)), table(gone$diagn), collapse=", "), "\n")
m <- merge(v4, v5, by="individualID", suffixes=c(".4",".5"))
sc <- m[grepl("spinal_cord", regions.4)]
cat("individuals in both:", nrow(m), "| of which had a spinal cord sample in v4:", nrow(sc), "\n")
cat("has_genomics v4 vs v5:\n"); print(table(v4=m$has_genomics.4, v5=m$has_genomics.5))
cat("\nAgreement per gap metric (individuals in both):\n")
res <- rbindlist(lapply(gaps, function(g) { a <- m[[paste0(g,".4")]]; b <- m[[paste0(g,".5")]]; ok <- !is.na(a)&!is.na(b)
  gen <- ok & m$has_genomics.5
  data.table(gap=g, n=sum(ok), r=round(cor(a[ok],b[ok]),3), r_genotyped=round(cor(a[gen],b[gen]),3),
    mean_v4=round(mean(a[ok]),2), mean_v5=round(mean(b[ok]),2), sd_v4=round(sd(a[ok]),2), sd_v5=round(sd(b[ok]),2),
    median_abs_diff=round(median(abs(a[ok]-b[ok])),2), p95_abs_diff=round(quantile(abs(a[ok]-b[ok]),.95),2),
    r_spinalcord_inds=round(cor(sc[[paste0(g,".4")]], sc[[paste0(g,".5")]], use="complete.obs"),3)) }))
print(res, row.names=FALSE)
cat("\nRank agreement of gap_blup among genotyped (Spearman):",
    round(cor(m[has_genomics.5==TRUE, gap_blup.4], m[has_genomics.5==TRUE, gap_blup.5], method="spearman", use="complete.obs"),3), "\n")
cat("\nCase - control difference in gap_blup by substudy (mean cases - mean controls; individuals in both):\n")
cc <- m[, .(n_case=sum(diagn.5!="Control"), n_ctl=sum(diagn.5=="Control"),
            v4=round(mean(gap_blup.4[diagn.5!="Control"],na.rm=T)-mean(gap_blup.4[diagn.5=="Control"],na.rm=T),2),
            v5=round(mean(gap_blup.5[diagn.5!="Control"],na.rm=T)-mean(gap_blup.5[diagn.5=="Control"],na.rm=T),2)), by=substudy.5]
print(cc[n_case>0 & n_ctl>0], row.names=FALSE)
cat("\nPer diagnosis vs controls, pooled (gap_blup, lm with substudy):\n")
for (v in c("4","5")) { d <- m[, .(g=get(paste0("gap_blup.",v)), diagn=relevel(factor(diagn.5),"Control"), sub=substudy.5)]
  f <- coef(summary(lm(g ~ diagn + sub, d))); f <- f[grepl("^diagn", rownames(f)),c(1,4),drop=FALSE]
  cat("v",v,": ", paste(sprintf("%s %.2f (p %.1e)", sub("diagn","",rownames(f)), f[,1], f[,2]), collapse=" | "), "\n") }
big <- m[abs(gap_blup.5-gap_blup.4) > 3]
cat("\nIndividuals with |gap_blup change| > 3 y:", nrow(big), "| with a spinal cord sample:", sum(grepl("spinal_cord", big$regions.4)),
    "| substudies:", paste(names(table(big$substudy.5)), table(big$substudy.5), collapse=", "), "\n")
