################################################################################
# Compare the merged metadata files of two directories (current, staged):       #
# rows, columns added / removed, and for the shared columns the number of       #
# cells that differ, by column and substudy (rows matched by row name, or by ID #
# if the row names differ). Aggregate counts only (no IDs).                     #
#   Rscript scripts/parse_counts/compare_metadata.R <current dir> <staged dir>  #
################################################################################
a <- commandArgs(TRUE)
for (f in c("sample_metadata_merged.csv", "individual_metadata_merged_rnaseq_filt.csv")) {
        o <- read.csv(file.path(a[1], f), row.names = 1, stringsAsFactors = FALSE)
        n <- read.csv(file.path(a[2], f), row.names = 1, stringsAsFactors = FALSE)
        cat(sprintf("\n===== %s =====\nrows: current %d, staged %d; same row names in the same order: %s\n", f, nrow(o), nrow(n),
                    identical(rownames(o), rownames(n))))
        cat("columns added:", paste(setdiff(colnames(n), colnames(o)), collapse = ", "), "\n")
        cat("columns removed:", paste(setdiff(colnames(o), colnames(n)), collapse = ", "), "\n")
        if (!identical(rownames(o), rownames(n))) {
                # row names differ (they are not used downstream): match the rows by ID instead
                id <- if (grepl("^individual", f)) "individualID" else "specimenID"
                cat(sprintf("row names differ in %d rows; rows matched by %s (same set: %s)\n", sum(rownames(o) != rownames(n)), id, setequal(o[[id]], n[[id]])))
                if (!setequal(o[[id]], n[[id]]) || anyDuplicated(o[[id]]) || anyDuplicated(n[[id]])) { cat("IDs differ or are duplicated: cell comparison skipped\n"); next }
                n <- n[match(o[[id]], n[[id]]), ]
        }
        for (cl in intersect(colnames(o), colnames(n))) {
                d <- !(is.na(o[[cl]]) & is.na(n[[cl]])) & (is.na(o[[cl]]) | is.na(n[[cl]]) | as.character(o[[cl]]) != as.character(n[[cl]]))
                if (any(d)) { cat(sprintf("column %s: %d cells differ, by substudy:\n", cl, sum(d))); print(table(n$substudy[d])) }
        }
        tb <- n[n$substudy == "TBI", ]
        if ("dementia" %in% colnames(tb)) { cat("TBI rows, diagnosis x dementia:\n"); print(table(tb$diagnosis, tb$dementia, useNA = "ifany")) }
}
