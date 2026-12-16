################################################################################
# Aim 5 (MR): standardise one outcome GWAS to GRCh38 in the project format.   #
#                                                                              #
# Reads one row of scripts/mr/outcomes.tsv (00_outcome_spec.R), maps the raw  #
# columns, multiplies BETA by `flip` (-> + = worse ageing) and runs           #
# MungeSumstats::format_sumstats():                                           #
#   - rsID <-> position from dbSNP 155 (fills missing rsIDs / positions)      #
#   - liftover GRCh37 -> GRCh38 (UCSC chain; uncompressed copy of           #
#     $REF/hg19ToHg38.over.chain.gz in mr/reference: never give it a .gz)    #
#   - alleles checked against the reference genome; A1 = reference, A2 =     #
#     alternative; BETA and FRQ re-signed when the effect allele was the     #
#     reference                                                               #
#   - drops: SNPs not on the reference, duplicates, INFO < 0.8 (or the spec's #
#     info_min), N outliers (> 5 SD from mean N), N < n_min_frac x max(N)    #
#     where the spec sets it, chrX/Y/MT                                       #
#   - keeps: strand-ambiguous SNPs (flagged at harmonisation) and SNPs that  #
#     are multi-allelic in dbSNP (bi_allelic_filter = FALSE: dbSNP lists a   #
#     third allele for many common SNPs)                                      #
#     FRQ is flipped as 1 - FRQ at such sites (flip_frq_as_biallelic): exact #
#     for the allele pair the GWAS tested                                     #
#                                                                              #
# Output (one per trait, tab-separated, sorted, GRCh38):                      #
#   <outdir>/<id>.tsv.gz  SNP CHR BP A1 A2 FRQ BETA SE P N [N_CAS N_CON INFO] #
#   A2 is the effect allele; BETA is for A2 in the "+ = worse ageing"         #
#   convention; FRQ is the A2 frequency (NA where the source has none).      #
#   results/mr/standardise/<id>.summary.tsv  rows in / out, APOE e4 check    #
#   (aggregate numbers only)                                                  #
#                                                                              #
# Usage (from the project root, env `mr`; see 01_standardise_outcomes.sh):    #
#   Rscript scripts/mr/01_standardise_outcomes.R --id longevity90 --threads 8 #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(MungeSumstats)
})
p <- arg_parser("Standardise one outcome GWAS (row of outcomes.tsv) to GRCh38.")
p <- add_argument(p, "--id", help = "Outcome id (column id of the spec).")
p <- add_argument(p, "--index", type = "integer", help = "Alternatively, row number of the spec (1-based).")
p <- add_argument(p, "--spec", default = "scripts/mr/outcomes.tsv", help = "Outcome spec.")
p <- add_argument(p, "--sumstats_dir",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl",
                  help = "Directory with the downloaded GWAS (spec paths are relative to it).")
p <- add_argument(p, "--outdir",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/outcomes_grch38",
                  help = "Output directory for the standardised files.")
p <- add_argument(p, "--summary_dir", default = "results/mr/standardise", help = "Per-trait summaries.")
p <- add_argument(p, "--chain",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/hg19ToHg38.over.chain",
                  help = paste("UCSC hg19ToHg38 chain (GRCh37 inputs), UNCOMPRESSED private copy: MungeSumstats",
                               "gunzips a .gz chain in place and deletes the .gz (it did so to $REF on 2026-12-15)."))
p <- add_argument(p, "--info_min", default = 0.8, help = "Minimum INFO where the source has INFO.")
p <- add_argument(p, "--threads", default = 4L, type = "integer", help = "Threads.")
args <- parse_args(p)
setDTthreads(args$threads)

spec <- fread(args$spec, colClasses = "character", na.strings = "NA")
s <- if (!is.na(args$id)) spec[id == args$id] else spec[args$index]
if (nrow(s) != 1) stop("no unique spec row for id = ", args$id, " / index = ", args$index)
message("== ", s$id, ": ", s$trait, " (", s$build, ", flip ", s$flip, ")")
num <- function(x) suppressWarnings(as.numeric(x))
has <- function(x) !is.na(x) && nzchar(x)

################################################################################
# Read and map                                                                 #
################################################################################
f <- file.path(args$sumstats_dir, s$file)
cmd <- if (has(s$zip_member)) sprintf("unzip -p %s %s | zcat -f", shQuote(f), shQuote(s$zip_member)) else
        sprintf("zcat -f %s", shQuote(f))
want <- unlist(s[, .(snp, chr, pos, ea, oa, eaf, beta, se, p, n, info)])
want <- c(unique(want[!is.na(want)]), if (has(s$n_cases) && is.na(num(s$n_cases))) c(s$n_cases, s$n_controls),
          if (identical(s$special, "neale")) "low_confidence_variant")
raw <- fread(cmd = cmd, select = unique(want), nThread = args$threads, showProgress = FALSE)
n_raw <- nrow(raw)
message("read ", n_raw, " rows")

if (identical(s$special, "neale")) {
        # beta is for alt; chr / pos / ref / alt / rsid / AF (= alt frequency) / INFO from variants.tsv
        v <- fread(cmd = sprintf("zcat -f %s", shQuote(file.path(dirname(f), "variants.tsv.bgz"))),
                   select = c("variant", "chr", "pos", "ref", "alt", "rsid", "AF", "info"),
                   nThread = args$threads, showProgress = FALSE)
        raw <- merge(raw, v, by = "variant")
        s[, `:=`(snp = "rsid", chr = "chr", pos = "pos", ea = "alt", oa = "ref", eaf = "AF", info = "info")]
}
if (has(s$filter)) {
        raw <- raw[eval(parse(text = s$filter))]
        message("filter '", s$filter, "': ", nrow(raw), " rows left")
}

g <- function(col) if (has(col)) raw[[col]] else rep(NA, nrow(raw))
dt <- data.table(SNP = if (has(s$snp)) as.character(raw[[s$snp]]) else NULL,
                 CHR = as.character(g(s$chr)), BP = as.integer(g(s$pos)),
                 EFFECT_ALLELE = toupper(g(s$ea)), OTHER_ALLELE = toupper(g(s$oa)),
                 FRQ = as.numeric(g(s$eaf)), BETA = as.numeric(g(s$beta)) * num(s$flip),
                 SE = as.numeric(g(s$se)), P = as.numeric(g(s$p)))
if (isTRUE(as.logical(s$p_log10))) dt[, P := 10^(-P)]
if (has(s$info)) dt[, INFO := as.numeric(raw[[s$info]])]
if (has(s$n_cases)) {
        ca <- if (is.na(num(s$n_cases))) raw[[s$n_cases]] else num(s$n_cases)
        co <- if (is.na(num(s$n_controls))) raw[[s$n_controls]] else num(s$n_controls)
        dt[, `:=`(N_CAS = ca, N_CON = co)]
}
dt[, N := if (has(s$n)) as.numeric(raw[[s$n]]) else if (has(s$n_fixed)) num(s$n_fixed) else
                if (has(s$n_cases)) N_CAS + N_CON else NA_real_]
if (all(is.na(dt$N))) dt[, N := NULL]
if (all(is.na(dt$FRQ))) dt[, FRQ := NULL]
dt[, CHR := sub("^chr", "", CHR)]
if (has(s$n_min_frac) && "N" %in% names(dt)) {
        nmin <- num(s$n_min_frac) * max(dt$N, na.rm = TRUE)
        n0 <- nrow(dt)
        dt <- dt[!is.na(N) & N >= nmin]
        message(sprintf("N >= %s x max(N) (%.0f): %d of %d rows kept", s$n_min_frac, nmin, nrow(dt), n0))
}
rm(raw); invisible(gc())
message("mapped: ", nrow(dt), " rows; columns ", paste(names(dt), collapse = " "))

################################################################################
# MungeSumstats                                                                #
################################################################################
dir.create(args$outdir, recursive = TRUE, showWarnings = FALSE)
out <- file.path(args$outdir, paste0(s$id, ".tsv.gz"))
logdir <- file.path(args$summary_dir, paste0(s$id, "_munge_logs"))
dir.create(logdir, recursive = TRUE, showWarnings = FALSE)
res <- format_sumstats(
        path = dt, ref_genome = s$build,
        convert_ref_genome = if (s$build == "GRCh37") "GRCh38" else NULL,
        chain_source = "ucsc", local_chain = if (s$build == "GRCh37") args$chain else NULL,
        dbSNP = 155, INFO_filter = if (!"INFO" %in% names(dt)) 0 else if (has(s$info_min)) num(s$info_min) else args$info_min,
        infer_eff_direction = FALSE, frq_is_maf = FALSE, strand_ambig_filter = FALSE,
        bi_allelic_filter = FALSE, flip_frq_as_biallelic = TRUE, N_dropNA = FALSE,
        drop_na_cols = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"),
        imputation_ind = TRUE, log_folder_ind = TRUE, log_folder = logdir,
        log_mungesumstats_msgs = FALSE, nThread = args$threads,
        save_path = out, force_new = TRUE, return_data = FALSE)
rm(dt); invisible(gc())

################################################################################
# Summary + APOE check on the output (A2 = effect allele, BETA flipped)       #
################################################################################
o <- fread(out, nThread = args$threads, showProgress = FALSE)
# MungeSumstats renames FRQ to MAJOR_ALLELE_FRQ when many values are > 0.5 (frq_is_maf = FALSE);
# it is the A2 (effect allele) frequency: name it FRQ again
if ("MAJOR_ALLELE_FRQ" %in% names(o)) {
        setnames(o, "MAJOR_ALLELE_FRQ", "FRQ")
        fwrite(o, out, sep = "\t", compress = "gzip", nThread = args$threads)
}
e4 <- data.table(SNP = c("rs429358", "rs769449", "rs4420638"), tag = c("C", "A", "G"))
a <- merge(o[SNP %in% e4$SNP, .(SNP, A1, A2, BETA, SE)], e4, by = "SNP")[order(match(SNP, e4$SNP))][1]
a[, b := BETA * fifelse(A2 == tag, 1, fifelse(A1 == tag, -1, NA_real_))]
summ <- data.table(id = s$id, build_in = s$build, flip = num(s$flip), rows_raw = n_raw,
                   rows_out = nrow(o), frac_kept = round(nrow(o) / n_raw, 3),
                   n_p_5e8 = sum(o$P < 5e-8, na.rm = TRUE),
                   frq_available = "FRQ" %in% names(o) && any(!is.na(o$FRQ)),
                   n_median = if ("N" %in% names(o)) median(o$N, na.rm = TRUE) else NA_real_,
                   lambda_gc = round(median(qchisq(o$P, 1, lower.tail = FALSE), na.rm = TRUE) /
                                     qchisq(0.5, 1), 3),
                   apoe_snp = a$SNP, apoe_e4_beta = signif(a$b, 3), apoe_z = round(a$b / a$SE, 2))
dir.create(args$summary_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(summ, file.path(args$summary_dir, paste0(s$id, ".summary.tsv")), sep = "\t")
print(summ)
message("wrote ", out)
