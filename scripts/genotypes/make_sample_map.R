################################################################################
# Genotypes: map every sample present in the WGS callsets to the individualIDs #
# used by the clock, and decide who is genotyped.                              #
#                                                                              #
# The ground truth for "has WGS" is the list of samples actually present in   #
# each callset (vcf_samples/<cohort>.txt, written by 04_get_vcf_samples.sh),  #
# not the has_WGS / has_snpArray flags of the metadata. Metadata are only     #
# used to translate VCF sample names into individualIDs and to carry the      #
# sample-level QC flags of the data providers.                                #
#                                                                              #
# VCF sample name -> individualID:                                             #
#   ampad  specimenID in the WGS_Harmonization biospecimen files (ROSMAP,     #
#          MSBB, Mayo), all assays: ~40 ROSMAP WGS samples carry the ID that  #
#          the biospecimen file lists under assay snpArray. QC: exclude /     #
#          excludeReason (sample swaps, discordance with SNP array/RNA-seq,   #
#          sex mismatch, identical to another sample).                        #
#   lbp    trailing 5721-EC-<n> of the Sarek name <patient>_<specimenID>,     #
#          through LBP_biospecimen_metadata.csv.                               #
#   gtex   GTEX-XXXX-xxxx -> donor GTEX-XXXX (first two fields).              #
#   nabec  dbGaP sample-info (phg001711): IID (VCF) -> SubjectID (RNA-seq),   #
#          e.g. KEN-1066 -> UKY-1066. QC: PassQC == "N".                       #
#                                                                              #
# Outputs (controlled-access IDs: data/ is git-ignored, never commit):        #
#   <outdir>/sample_map.tsv   one row per VCF sample; exclude = TRUE marks   #
#       samples to drop (provider QC failure: swaps, discordance, sex       #
#       mismatch, identical samples; or not found in the metadata), with    #
#       exclude_reason                                                      #
#   <outdir>/genotyped_individuals.txt  clock individualIDs with >= 1 VCF     #
#       sample that passes provider QC -> --genotyped in the clock scripts    #
#   <outdir>/keep_<cohort>.txt  VCF sample names that pass QC and belong to   #
#       an individual with an age gap (duplicates of the same individual are #
#       all kept: pick one after KING)                                        #
# Everything printed is aggregate counts (no IDs).                            #
#                                                                              #
# Usage (from the project root):                                              #
#   Rscript scripts/genotypes/make_sample_map.R                               #
################################################################################
suppressPackageStartupMessages(library(argparser))
p <- arg_parser("Build the WGS sample map from the samples present in the VCFs.")
p <- add_argument(p, "--vcf_samples",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/genotypes/vcf_samples",
                  help = "Directory with ampad.txt, lbp.txt, gtex.txt, nabec.txt (04_get_vcf_samples.sh).")
p <- add_argument(p, "--meta", default = "data/metadata/AMP_AD", help = "AMP-AD metadata dir.")
p <- add_argument(p, "--nabec_info",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/NABEC/genomics/phg001711.v1.NABEC_WGS.sample-info.MULTI.tar.gz",
                  help = "NABEC dbGaP sample-info: the .tar.gz from phg001711, or the extracted sample-info.csv.")
p <- add_argument(p, "--ind", default = "results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv",
                  help = "Clock individual metadata.")
p <- add_argument(p, "--gaps", default = "results/clock_cv_v6/individual_gaps.csv",
                  help = "Individual gaps (03_collect_gaps.R); only used for has_gap / keep_<cohort>.txt.")
p <- add_argument(p, "--outdir", default = "data/genotypes", help = "Output directory.")
a <- parse_args(p)
dir.create(a$outdir, recursive = TRUE, showWarnings = FALSE)

rd <- function(f) read.csv(f, stringsAsFactors = FALSE, colClasses = "character")
read_samples <- function(co) {
        f <- file.path(a$vcf_samples, paste0(co, ".txt"))
        if (!file.exists(f)) stop("Missing ", f, ": run scripts/genotypes/04_get_vcf_samples.sh")
        v <- trimws(readLines(f))
        v[v != ""]
}
# One row per specimenID; stop if repeated rows disagree on the individual.
first_per_specimen <- function(b, what) {
        n_ind <- tapply(b$individualID, b$specimenID, function(x) length(unique(x)))
        if (any(n_ind > 1)) stop(what, ": ", sum(n_ind > 1), " specimenIDs map to more than one individualID")
        b[!duplicated(b$specimenID), ]
}
empty_to_na <- function(x) { x[!is.na(x) & trimws(x) == ""] <- NA; x }
is_true <- function(x) toupper(trimws(x)) %in% "TRUE"

maps <- list()

# AMP-AD joint VCF (ROSMAP, MSBB, Mayo) ----------------------------------------
v <- read_samples("ampad")
studies <- c(ROSMAP = "ROSMAP", MSBB = "MSBB", Mayo = "MayoRNAseq")
bio <- do.call(rbind, lapply(names(studies), function(s) {
        b <- rd(file.path(a$meta, "WGS_Harmonization", sprintf("%s_biospecimen_metadata.csv", studies[s])))
        for (cc in c("tissue", "exclude", "excludeReason")) if (!cc %in% colnames(b)) b[[cc]] <- NA
        data.frame(study = s, specimenID = b$specimenID, individualID = b$individualID, assay = b$assay,
                   tissue = b$tissue, exclude = b$exclude, excludeReason = b$excludeReason)
}))
bio <- bio[bio$specimenID %in% v, ]
st <- unique(bio[, c("study", "specimenID")])
if (any(duplicated(st$specimenID))) stop("AMP-AD: a VCF specimenID is listed in more than one study")
bio <- first_per_specimen(bio, "AMP-AD")
m <- bio[match(v, bio$specimenID), ]
maps$ampad <- data.frame(cohort = "ampad", vcf_id = v, individualID = m$individualID, study = m$study,
                         tissue = empty_to_na(m$tissue), exclude = is_true(m$exclude),
                         exclude_reason = ifelse(is_true(m$exclude), m$excludeReason, NA))
message(sprintf("ampad  : %d VCF samples | mapped %d | listed under assay snpArray %d",
                length(v), sum(!is.na(m$individualID)), sum(m$assay %in% "snpArray")))

# LBP --------------------------------------------------------------------------
v <- read_samples("lbp")
spec <- sub("^.*_(5721-EC-[0-9]+)$", "\\1", v)
if (any(spec == v)) stop("LBP: ", sum(spec == v), " sample names do not end in 5721-EC-<n>")
lb <- first_per_specimen(rd(file.path(a$meta, "LBP", "LBP_biospecimen_metadata.csv")), "LBP")
m <- lb[match(spec, lb$specimenID), ]
maps$lbp <- data.frame(cohort = "lbp", vcf_id = v, individualID = m$individualID, study = "LBP",
                       tissue = empty_to_na(m$tissue), exclude = FALSE, exclude_reason = NA)
message(sprintf("lbp    : %d VCF samples | mapped %d | assay wholeGenomeSeq %d",
                length(v), sum(!is.na(m$individualID)), sum(m$assay %in% "wholeGenomeSeq")))

# GTEx -------------------------------------------------------------------------
v <- read_samples("gtex")
donor <- sub("^(GTEX-[^-]+).*$", "\\1", v)
maps$gtex <- data.frame(cohort = "gtex", vcf_id = v, individualID = donor, study = "GTEx",
                        tissue = NA, exclude = FALSE, exclude_reason = NA)
message(sprintf("gtex   : %d VCF samples | %d donors", length(v), length(unique(donor))))

# NABEC ------------------------------------------------------------------------
v <- read_samples("nabec")
# dbGaP sample-info.csv: '#' lines describe the columns, no header row:
# SubjectID, IID, Consent, code, Plate, IsDup, PassQC, phg
ni_con <- if (grepl("\\.tar\\.gz$", a$nabec_info)) {
        pipe(paste("tar -xzOf", shQuote(a$nabec_info), "sample/sample-info.csv"))
} else a$nabec_info
ni <- read.csv(ni_con, header = FALSE, comment.char = "#", stringsAsFactors = FALSE, colClasses = "character")
ni <- data.frame(SubjectID = trimws(ni[[1]]), IID = trimws(ni[[2]]), IsDup = trimws(ni[[6]]), PassQC = trimws(ni[[7]]))
if (any(duplicated(ni$IID))) stop("NABEC: duplicated IIDs in sample-info")
m <- ni[match(v, ni$IID), ]
maps$nabec <- data.frame(cohort = "nabec", vcf_id = v, individualID = m$SubjectID, study = "NABEC",
                         tissue = NA, exclude = m$PassQC %in% "N",
                         exclude_reason = ifelse(m$PassQC %in% "N", "PassQC = N (dbGaP sample-info)", NA))
message(sprintf("nabec  : %d VCF samples | mapped %d | IID != SubjectID %d | PassQC N %d | IsDup Y %d",
                length(v), sum(!is.na(m$SubjectID)), sum(m$SubjectID != m$IID, na.rm = TRUE),
                sum(m$PassQC %in% "N"), sum(m$IsDup %in% "Y")))

# Combine and annotate ---------------------------------------------------------
sm <- do.call(rbind, maps)
rownames(sm) <- NULL
# exclude = TRUE: drop this VCF sample (provider QC failure, or no individual to map it to).
sm$exclude_reason[is.na(sm$individualID)] <- "VCF sample not found in the metadata"
sm$exclude[is.na(sm$individualID)] <- TRUE
ind <-read.csv(a$ind, row.names = 1, stringsAsFactors = FALSE)
gap_ids <- character(0)
if (file.exists(a$gaps)) {
        gaps <- read.csv(a$gaps, stringsAsFactors = FALSE)
        gap_ids <- gaps$individualID[!is.na(gaps$gap_mean)]
} else {
        warning("No gaps file (", a$gaps, "): has_gap is FALSE for everyone")
}
im <- match(sm$individualID, ind$individualID)
sm$in_clock_metadata <- !is.na(im)
sm$substudy <- ind$substudy[im]
sm$sex <- ind$sex[im]
sm$has_gap <- sm$individualID %in% gap_ids
# Number of QC-passing samples of the same individual (across all callsets)
ok <- !is.na(sm$individualID) & !sm$exclude
n_ok <- table(sm$individualID[ok])
sm$n_qc_samples_individual <- NA_integer_
sm$n_qc_samples_individual[ok] <- as.integer(n_ok[sm$individualID[ok]])
sm$duplicate <- sm$n_qc_samples_individual %in% 2:1000

write.table(sm, file.path(a$outdir, "sample_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

geno <- sort(unique(sm$individualID[ok & sm$in_clock_metadata]))
writeLines(geno, file.path(a$outdir, "genotyped_individuals.txt"))
for (co in unique(sm$cohort)) {
        writeLines(sm$vcf_id[sm$cohort == co & ok & sm$has_gap], file.path(a$outdir, sprintf("keep_%s.txt", co)))
}

# Report (aggregate counts only) -----------------------------------------------
status <- ifelse(is.na(sm$individualID), "unmapped",
                 ifelse(sm$exclude, "excluded (provider QC)",
                        ifelse(sm$in_clock_metadata, "clock individual", "WGS only")))
cat("\n## VCF samples per cohort\n")
print(table(cohort = sm$cohort, status))
cat("\n## Excluded samples (exclude = TRUE in sample_map.tsv)\n")
if (any(sm$exclude)) print(table(sm$exclude_reason[sm$exclude], cohort = sm$cohort[sm$exclude])) else cat("none\n")
cat("\n## Individuals with more than one QC-passing sample (pick one after KING)\n")
d <- sm[sm$duplicate & !duplicated(sm$individualID), ]
if (nrow(d)) print(table(cohort = d$cohort, in_clock = d$in_clock_metadata)) else cat("none\n")
cat("\n## Clock individuals: metadata has_WGS|has_snpArray vs present in a VCF (passing QC)\n")
ind$genotyped <- ind$individualID %in% geno
print(table(substudy = ind$substudy, metadata_flag = ind$has_WGS | ind$has_snpArray, in_vcf = ind$genotyped))
cat(sprintf("\n%d clock individuals genotyped -> %s\n", length(geno), file.path(a$outdir, "genotyped_individuals.txt")))
cat(sprintf("of which with an age gap in %s: %d\n", a$gaps, sum(geno %in% gap_ids)))
