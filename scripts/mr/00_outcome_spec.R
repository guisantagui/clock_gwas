################################################################################
# Aim 5 (MR): specification of the outcome GWAS.                               #
#                                                                              #
# One row per outcome trait: which file, which column holds what, genome      #
# build, units, and `flip`, the sign that turns the published effect into the #
# project convention "+ = worse ageing" (shorter / less healthy life, frailer,#
# older brain / epigenome, lower cognition, more decline, smaller brain,      #
# more WMH, higher disease risk). The standardisation script                  #
# (01_standardise_outcomes.R) reads outcomes.tsv and does nothing trait-      #
# specific beyond what is written here.                                       #
#                                                                              #
# The table is curated by hand below (sources: file headers, READMEs, GWAS    #
# Catalog -meta.yaml files, papers; see data/eqtl/download_notes.md). This    #
# script checks it against the files and writes it out:                      #
#   1. every file exists and every mapped column is in its header;           #
#   2. APOE e4 check (--apoe): finds rs429358 (or the e4 tags rs769449 /      #
#      rs4420638) in every file and reports the e4 effect after `flip`. e4    #
#      shortens life, raises AD / LBD risk, ages the brain, shrinks the      #
#      hippocampus, raises WMH and speeds cognitive decline, so after the   #
#      flip it must be positive wherever it is significant. A significant    #
#      negative value means a wrong `flip` or a wrong effect-allele column.  #
#                                                                              #
# Roles: classify   Ying et al. 2024 ageing traits, decide damaging/adaptive #
#        brain      brain structure / function outcomes                      #
#        disease    neurological / vascular disease                          #
#        annotate   biomarkers, annotation only (not in the classification) #
#        secondary  sensitivity versions of another row                      #
#                                                                              #
# Outputs:                                                                     #
#   scripts/mr/outcomes.tsv              the spec (tracked in git)           #
#   results/mr/outcome_spec_check.tsv    header + APOE checks (aggregate)    #
#                                                                              #
# Usage (from the project root, env `mr`):                                    #
#   Rscript scripts/mr/00_outcome_spec.R            # header checks only     #
#   sbatch scripts/mr/00_outcome_spec.sh            # + APOE check (~20 min) #
################################################################################
suppressPackageStartupMessages({
        library(argparser)
        library(data.table)
        library(parallel)
})
p <- arg_parser("Write and check the outcome GWAS specification.")
p <- add_argument(p, "--sumstats_dir",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl",
                  help = "Directory holding the downloaded outcome GWAS (paths in the spec are relative to it).")
p <- add_argument(p, "--out", default = "scripts/mr/outcomes.tsv", help = "Spec output.")
p <- add_argument(p, "--check_out", default = "results/mr/outcome_spec_check.tsv",
                  help = "Check results output.")
p <- add_argument(p, "--apoe", flag = TRUE, help = "Also run the APOE e4 sign check (reads every file).")
p <- add_argument(p, "--cores", default = 4L, type = "integer", help = "Files read in parallel (APOE check).")
args <- parse_args(p)

################################################################################
# Specification                                                                #
################################################################################
# Column fields hold the column name in the file (NA = not available).
#   n         per-SNP sample size column; n_fixed = total N when there is none
#   n_cases / n_controls: column name or number (binary traits)
#   p_log10   TRUE if the p column holds -log10(p)
#   info      imputation INFO column, if any
#   info_min  INFO threshold for this trait (default: --info_min of 01_standardise, 0.8)
#   n_min_frac  keep SNPs with N >= n_min_frac * max(N) (meta-analyses where many SNPs come
#             from only a few studies)
#   filter    R expression on the raw columns, rows kept where TRUE
#   special   non-standard reading, handled in 01_standardise_outcomes.R:
#             neale = join variants.tsv.bgz on `variant`; beta is for `alt`
#   zip_member  file inside a zip archive (`file` is the archive)
#   apoe_check  expected e4 effect after flip ("+": positive if significant)
blank <- list(id = NA, trait = NA, role = NA, file = NA, zip_member = NA, build = NA,
              snp = NA, chr = NA, pos = NA, ea = NA, oa = NA, eaf = NA, beta = NA, se = NA,
              p = NA, p_log10 = FALSE, n = NA, n_fixed = NA, n_cases = NA, n_controls = NA,
              info = NA, info_min = NA, n_min_frac = NA, filter = NA, special = NA, scale = NA, raw_direction = NA, flip = NA,
              apoe_check = "+", source = NA, notes = NA)
row <- function(...) {
        x <- modifyList(blank, list(...))
        stopifnot(all(names(x) %in% names(blank)))
        as.data.table(lapply(x, function(v) if (is.null(v)) NA else v))
}
# GWAS Catalog layouts
gc_orig <- list(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele",
                oa = "other_allele", eaf = "effect_allele_frequency", beta = "beta",
                se = "standard_error", p = "p_value")
gc_harm <- c(gc_orig, list(snp = "rsid"))
gc <- function(layout, ...) do.call(row, modifyList(layout, list(...)))

timmers <- list(snp = "rsid", chr = "chr", pos = "pos", ea = "a1", oa = "a0", eaf = "freq1",
                beta = "beta1", se = "se", p = "p", n = "n")
big40 <- function(id, acc, trait, flip, raw, n) {
        gc(gc_orig, id = id, trait = trait, role = "brain", snp = "variant_id", eaf = NA,
           file = sprintf("brain_imaging_big40_smith2021/%1$s/%1$s_buildGRCh37.tsv", acc),
           build = "GRCh37", n_fixed = n, scale = "SD (IDP quantile-normalised)",
           raw_direction = raw, flip = flip,
           source = sprintf("Smith 2021 BIG40, GWAS Catalog %s", acc),
           notes = "discovery sample; no EAF in file (take from a reference panel)")
}
neale_n <- "n_complete_samples"

spec <- rbindlist(list(
        ## core ageing traits (Ying et al. 2024 set) ---------------------------
        do.call(row, c(timmers, list(
                id = "gip1", trait = "Aging-GIP1", role = "classify",
                file = "timmers_2022/aging_gip1/2021_07_06_human_ageing_gip1_alltraits.tsv.gz",
                build = "GRCh37", scale = "SD of GIP1", raw_direction = "+ = healthier ageing",
                flip = -1, source = "Timmers 2022, DataShare 10.7488/ds/2972",
                notes = "PC1 of 6 traits; per-trait columns not used here"))),
        do.call(row, c(timmers, list(
                id = "gip1adj", trait = "Aging-GIP1 adjusted (Townsend, income)", role = "classify",
                file = "timmers_2022/aging_gip1/2021_07_06_human_ageing_gip1adj_alltraits.tsv.gz",
                build = "GRCh37", scale = "SD of GIP1", raw_direction = "+ = healthier ageing",
                flip = -1, source = "Timmers 2022, DataShare 10.7488/ds/2972"))),
        do.call(row, c(timmers, list(
                id = "healthy_ageing", trait = "Healthspan + lifespan + longevity (multivariate)",
                role = "classify",
                file = "timmers_2020/multivariate/timmers2020_healthspan_lifespan_longevity.tsv.gz",
                build = "GRCh37", info = "info", scale = "multivariate (healthspan logHR scale)",
                raw_direction = "+ = healthier / longer", flip = -1,
                source = "Timmers 2020, DataShare 10283/3599",
                notes = "SNP intersection of the three univariate GWAS"))),
        do.call(row, c(timmers, list(
                id = "parental_lifespan", trait = "Parental lifespan", role = "classify",
                file = "timmers_2020/parent_lifespan/DS_10283_3209.zip",
                zip_member = "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz",
                build = "GRCh37", info = "info", scale = "log hazard protection ratio (-logHR)",
                raw_direction = "+ = longer life", flip = -1,
                source = "Timmers 2019, DataShare 10.7488/ds/2463"))),
        row(id = "longevity90", trait = "Longevity (90th percentile)", role = "classify",
            file = "timmers_2020/longevity/Results_90th_percentile.txt.gz", build = "GRCh37",
            chr = "Chr", pos = "Position", ea = "EA", oa = "NEA", eaf = "EAF", beta = "Beta",
            se = "SE", p = "P-value", n = "Effective_N", scale = "logOR",
            raw_direction = "+ = more likely to reach 90th percentile", flip = -1,
            source = "Deelen 2019, GWAS Catalog GCST008598",
            notes = "no rsIDs (SNP = chr:pos): match by position; alleles lower case"),
        row(id = "healthspan", trait = "Healthspan", role = "classify",
            file = "timmers_2020/healthspan/healthspan_summary.csv.gz", build = "GRCh37",
            snp = "SNPID", chr = "chr", pos = "pos", ea = "EA", oa = "RA", eaf = "EAF",
            beta = "beta", se = "se", p = "-log10(p-value)", p_log10 = TRUE, n_fixed = 300447,
            scale = "logHR of first incident chronic disease",
            raw_direction = "+ = shorter healthspan", flip = 1,
            source = "Zenin 2019, Zenodo 1302861",
            notes = "beta is logHR (not -logHR): APOE e4 beta > 0, and exactly the negative of beta1_healthspan in the Timmers 2020 file"),
        row(id = "frailty", trait = "Frailty index", role = "classify",
            file = "timmers_2022/frailty_atkins/Atkins_2020_Frailty_Index_GWAS_UKB_Europeans_60_to_70_years.txt.gz",
            build = "GRCh37", snp = "SNP", chr = "CHR", pos = "BP", ea = "ALLELE1", oa = "ALLELE0",
            eaf = "A1FREQ", beta = "BETA", se = "SE", p = "P_BOLT_LMM", info = "INFO",
            n_fixed = 175226, scale = "SD of frailty index", raw_direction = "+ = frailer",
            flip = 1, source = "Atkins 2021, figshare 10.6084/m9.figshare.9204998.v3",
            notes = "UKB aged 60-70; BOLT-LMM"),
        row(id = "selfrated_health", trait = "Self-rated health", role = "classify",
            file = "timmers_2022/selfrated_health_neale/2178.gwas.imputed_v3.both_sexes.tsv.bgz",
            build = "GRCh37", snp = "variant", beta = "beta", se = "se", p = "pval", n = neale_n,
            filter = "low_confidence_variant == FALSE", special = "neale",
            scale = "points on 1 (excellent) - 4 (poor)", raw_direction = "+ = worse health",
            flip = 1, source = "Neale lab UKB round 2, field 2178",
            notes = "chr/pos/ref/alt/rsid/AF/info from variants.tsv.bgz (same folder); effect allele = alt"),
        ## biomarkers (annotation only) ---------------------------------------
        row(id = "ieaa", trait = "Intrinsic epigenetic age acceleration", role = "annotate",
            file = "timmers_2022/epigenetic_age_gibson2019/IEAA_metaPlusGS.csv.gz", build = "GRCh37",
            snp = "SNP", chr = "Chr", pos = "bp", ea = "metaA1", oa = "metaA2", eaf = "metaFreq",
            beta = "meta_b", se = "meta_se", p = "metaPval", scale = "years",
            raw_direction = "+ = older epigenome", flip = 1,
            source = "Gibson 2019, DataShare 10.7488/ds/2631",
            notes = "meta_* = meta-analysis incl. Generation Scotland (gs_* = GS alone, not used); no N column; alleles lower case"),
        row(id = "eeaa", trait = "Extrinsic epigenetic age acceleration", role = "annotate",
            file = "timmers_2022/epigenetic_age_gibson2019/EEAA_metaPlusGS.csv.gz", build = "GRCh37",
            snp = "SNP", chr = "Chr", pos = "bp", ea = "metaA1", oa = "metaA2", eaf = "metaFreq",
            beta = "meta_b", se = "meta_se", p = "metaPval", scale = "years",
            raw_direction = "+ = older epigenome", flip = 1,
            source = "Gibson 2019, DataShare 10.7488/ds/2631", notes = "as ieaa"),
        ## brain ---------------------------------------------------------------
        row(id = "brainage_gwm", trait = "MRI brain age gap (grey + white matter)", role = "brain",
            file = "brainage_jawinski2025/brainage2025.full.eur.gwm.gz", build = "GRCh37",
            snp = "ID", chr = "CHR", pos = "BP", ea = "A1", oa = "A2", eaf = "A1_FREQ",
            beta = "BETA", se = "SE", p = "P", n = "N", scale = "years",
            raw_direction = "+ = older brain", flip = 1, source = "Jawinski 2025, Zenodo 14826943",
            notes = "space-separated"),
        row(id = "brainage_gm", trait = "MRI brain age gap (grey matter)", role = "secondary",
            file = "brainage_jawinski2025/brainage2025.full.eur.gm.gz", build = "GRCh37",
            snp = "ID", chr = "CHR", pos = "BP", ea = "A1", oa = "A2", eaf = "A1_FREQ",
            beta = "BETA", se = "SE", p = "P", n = "N", scale = "years",
            raw_direction = "+ = older brain", flip = 1, source = "Jawinski 2025, Zenodo 14826943"),
        row(id = "brainage_wm", trait = "MRI brain age gap (white matter)", role = "secondary",
            file = "brainage_jawinski2025/brainage2025.full.eur.wm.gz", build = "GRCh37",
            snp = "ID", chr = "CHR", pos = "BP", ea = "A1", oa = "A2", eaf = "A1_FREQ",
            beta = "BETA", se = "SE", p = "P", n = "N", scale = "years",
            raw_direction = "+ = older brain", flip = 1, source = "Jawinski 2025, Zenodo 14826943"),
        big40("big40_grey", "GCST90002430", "Grey matter volume (SIENAX, head-size normalised)",
              -1, "+ = larger", 22138),
        big40("big40_brain", "GCST90002434", "Brain volume (SIENAX, head-size normalised)",
              -1, "+ = larger", 22138),
        big40("big40_hippo_l", "GCST90002444", "Left hippocampus volume (FIRST)", -1, "+ = larger", 22128),
        big40("big40_hippo_r", "GCST90002445", "Right hippocampus volume (FIRST)", -1, "+ = larger", 22128),
        big40("big40_vent_l", "GCST90002616", "Left lateral ventricle volume (aseg)", 1,
              "+ = larger (atrophy)", 21282),
        big40("big40_vent_r", "GCST90002633", "Right lateral ventricle volume (aseg)", 1,
              "+ = larger (atrophy)", 21282),
        big40("big40_wmh", "GCST90003862", "White matter hyperintensity volume (BIANCA)", 1,
              "+ = more WMH", 21381),
        row(id = "intelligence", trait = "Intelligence", role = "brain",
            file = "intelligence_savage2018_GCST006250/SavageJansen_2018_intelligence_metaanalysis.txt.gz",
            build = "GRCh37", snp = "SNP", chr = "CHR", pos = "POS", ea = "A1", oa = "A2",
            eaf = "EAF_HRC", beta = "stdBeta", se = "SE", p = "P", n = "N_analyzed", info = "minINFO",
            info_min = 0.6,
            scale = "SD (standardised beta from Z)", raw_direction = "+ = higher intelligence",
            flip = -1, source = "Savage 2018, GWAS Catalog GCST006250",
            notes = "cognitive level, partly developmental (decision 2026-12-14); alleles lower case; EAF from HRC; minINFO = lowest INFO across cohorts, already >= 0.6 in the file (authors' filter): 0.8 would drop 23% incl. APOE rs429358 (0.74)"),
        gc(gc_harm, id = "cog_decline", trait = "Cognitive decline (global, log-difference)",
           role = "brain", build = "GRCh38", n = "n",
           file = "cogdecline_schoeler2025/GCST90565846/harmonised/GCST90565846.h.tsv.gz",
           scale = "SD of composite decline score", raw_direction = "+ = more decline", flip = 1,
           source = "Schoeler 2025, GWAS Catalog GCST90565846",
           notes = "delta = baseline - follow-up, tests oriented higher = better (Methods); harmonised file (GRCh38, rsIDs)"),
        gc(gc_harm, id = "phys_decline", trait = "Physical decline (global, log-difference)",
           role = "classify", build = "GRCh38", n = "n", apoe_check = "none",
           file = "cogdecline_schoeler2025/GCST90565847/harmonised/GCST90565847.h.tsv.gz",
           scale = "SD of composite decline score", raw_direction = "+ = more decline", flip = 1,
           source = "Schoeler 2025, GWAS Catalog GCST90565847",
           notes = "grip, FEV1, height; extra general-ageing trait beyond the Ying set (added 2026-12-15)"),
        ## disease -------------------------------------------------------------
        gc(gc_orig, id = "ad", trait = "Alzheimer's disease", role = "disease", build = "GRCh38",
           snp = "variant_id", n_cases = "n_cases", n_controls = "n_controls",
           file = "ad_bellenguez2022_GCST90027158/GCST90027158_buildGRCh38.tsv.gz",
           scale = "logOR", raw_direction = "+ = risk", flip = 1,
           source = "Bellenguez 2022, GWAS Catalog GCST90027158 (stage I)",
           notes = "rs429358 / rs769449 / rs4420638 absent: APOE e4 is tagged by indel rs747519137; proxy cases; flag APOE region"),
        gc(gc_harm, id = "pd", trait = "Parkinson's disease", role = "disease", build = "GRCh38",
           n_cases = "N_cases", n_controls = "N_controls", n_min_frac = 0.5,
           file = "parkinsons_nalls2019_GCST009325/harmonised/GCST009325.h.tsv.gz",
           scale = "logOR", raw_direction = "+ = risk", flip = 1, apoe_check = "none",
           source = "Nalls 2019 (no 23andMe), GWAS Catalog GCST009325",
           notes = "harmonised file (GRCh38, rsIDs); per-SNP N is bimodal: 42% of SNPs in (nearly) all studies (N ~ 469-483k, lambda 1.07), the rest in a few (median N ~ 3k, lambda 0.81): keep N >= 0.5 max"),
        row(id = "lbd", trait = "Lewy body dementia", role = "disease", build = "GRCh38",
            file = "lbd_chia2021_GCST90001390/harmonised/33589841-GCST90001390-EFO_0006792.h.tsv.gz",
            snp = "hm_rsid", chr = "hm_chrom", pos = "hm_pos", ea = "hm_effect_allele",
            oa = "hm_other_allele", eaf = "hm_effect_allele_frequency", beta = "hm_beta",
            se = "standard_error", p = "p_value", n_cases = 2591, n_controls = 4027,
            scale = "logOR", raw_direction = "+ = risk", flip = 1,
            source = "Chia 2021, GWAS Catalog GCST90001390",
            notes = "harmonised (rsIDs); small: wide CIs"),
        gc(gc_orig, id = "als", trait = "ALS", role = "disease", build = "GRCh37", snp = "rsid",
           n = "N_effective", file = "als_vanrheenen2021_GCST90027164/GCST90027164_buildGRCh37.tsv.gz",
           scale = "logOR", raw_direction = "+ = risk", flip = 1, apoe_check = "none",
           source = "van Rheenen 2021, GWAS Catalog GCST90027164 (EUR)",
           notes = "N = effective N per SNP; alleles lower case"),
        gc(gc_harm, id = "stroke_any", trait = "Any stroke", role = "disease", build = "GRCh38",
           n_fixed = 1308460, apoe_check = "none",
           file = "stroke_mishra2022/GCST90104539/harmonised/GCST90104539.h.tsv.gz",
           scale = "logOR", raw_direction = "+ = risk", flip = 1,
           source = "Mishra 2022 GIGASTROKE EUR, GWAS Catalog GCST90104539",
           notes = "harmonised (GRCh38, rsIDs); n_fixed = cases + controls (Catalog); case counts from the paper"),
        gc(gc_harm, id = "stroke_is", trait = "Ischaemic stroke", role = "disease", build = "GRCh38",
           n_fixed = 1296908, apoe_check = "none",
           file = "stroke_mishra2022/GCST90104540/harmonised/GCST90104540.h.tsv.gz",
           scale = "logOR", raw_direction = "+ = risk", flip = 1,
           source = "Mishra 2022 GIGASTROKE EUR, GWAS Catalog GCST90104540", notes = "as stroke_any"),
        gc(gc_harm, id = "stroke_svs", trait = "Small vessel stroke", role = "disease", build = "GRCh38",
           n_fixed = 1241619, apoe_check = "none",
           file = "stroke_mishra2022/GCST90104543/harmonised/GCST90104543.h.tsv.gz",
           scale = "logOR", raw_direction = "+ = risk", flip = 1,
           source = "Mishra 2022 GIGASTROKE EUR, GWAS Catalog GCST90104543", notes = "as stroke_any")
), use.names = TRUE)

stopifnot(!anyDuplicated(spec$id), all(spec$flip %in% c(-1, 1)),
          all(spec$build %in% c("GRCh37", "GRCh38")),
          all(spec$role %in% c("classify", "brain", "disease", "annotate", "secondary")))
# APOE expectations not checked where e4 has no established effect
spec[id %in% c("pd", "als", "phys_decline") | grepl("^stroke", id), apoe_check := "none"]
spec[id %in% c("ieaa", "eeaa", "selfrated_health", "frailty", "big40_grey", "big40_brain",
               "big40_vent_l", "big40_vent_r"), apoe_check := "weak"]

################################################################################
# Checks                                                                       #
################################################################################
col_fields <- c("snp", "chr", "pos", "ea", "oa", "eaf", "beta", "se", "p", "n", "info")
read_cmd <- function(s) {
        f <- shQuote(file.path(args$sumstats_dir, s$file))
        if (!is.na(s$zip_member)) sprintf("unzip -p %s %s | zcat -f", f, shQuote(s$zip_member))
        else sprintf("zcat -f %s", f)
}
header_of <- function(s) names(fread(cmd = paste(read_cmd(s), "| head -2"), nrows = 1))

# e4 SNPs: rsID, GRCh37 / GRCh38 position, e4-tagging allele (in order of preference)
e4 <- data.table(rsid = c("rs429358", "rs769449", "rs4420638"),
                 GRCh37 = c(45411941L, 45410002L, 45422946L),
                 GRCh38 = c(44908684L, 44906745L, 44919689L),
                 tag = c("C", "A", "G"))

apoe_of <- function(s) {
        pos_b <- e4[[s$build]]
        pat <- paste(c(e4$rsid, pos_b), collapse = "|")
        x <- fread(cmd = sprintf("%s | awk 'NR == 1 || /%s/'", read_cmd(s), pat),
                   colClasses = "character")
        if (identical(s$special, "neale")) {  # variant = chr:pos:ref:alt, beta for alt
                v <- tstrsplit(x$variant, ":", fixed = TRUE)
                x[, `:=`(chr_ = v[[1]], pos_ = v[[2]], ea_ = v[[4]], oa_ = v[[3]], snp_ = NA_character_)]
        } else {
                x[, `:=`(chr_ = get(s$chr), pos_ = get(s$pos), ea_ = get(s$ea), oa_ = get(s$oa),
                         snp_ = if (is.na(s$snp)) NA_character_ else get(s$snp))]
        }
        x[, `:=`(beta_ = as.numeric(get(s$beta)), se_ = as.numeric(get(s$se)))]
        for (i in seq_len(nrow(e4))) {
                hit <- x[(snp_ %in% e4$rsid[i]) |
                         (sub("^chr", "", chr_) == "19" & pos_ == as.character(e4[[s$build]][i]))]
                hit <- hit[toupper(ea_) %in% e4$tag[i] | toupper(oa_) %in% e4$tag[i]]
                if (nrow(hit) == 0) next
                h <- hit[1]
                b <- h$beta_ * ifelse(toupper(h$ea_) == e4$tag[i], 1, -1) * s$flip
                return(data.table(apoe_snp = e4$rsid[i], apoe_e4_beta_flipped = signif(b, 3),
                                  apoe_z = round(b / h$se_, 2)))
        }
        data.table(apoe_snp = NA_character_, apoe_e4_beta_flipped = NA_real_, apoe_z = NA_real_)
}

check_one <- function(i) {
        s <- spec[i]
        out <- data.table(id = s$id, file_exists = file.exists(file.path(args$sumstats_dir, s$file)))
        if (!out$file_exists) return(out)
        h <- header_of(s)
        want <- unlist(s[, ..col_fields])
        want <- want[!is.na(want)]
        miss <- setdiff(want, h)
        out[, `:=`(n_header_cols = length(h), missing_cols = paste(miss, collapse = ","))]
        if (args$apoe && length(miss) == 0) out <- cbind(out, apoe_of(s))
        out
}

message("checking ", nrow(spec), " outcomes", if (args$apoe) " (with APOE e4 check)" else "")
chk <- rbindlist(mclapply(seq_len(nrow(spec)), check_one, mc.cores = args$cores), fill = TRUE)
chk <- merge(spec[, .(id, role, flip, apoe_check)], chk, by = "id", sort = FALSE)
if (args$apoe) {
        chk[, apoe_verdict := fcase(
                apoe_check == "none" | is.na(apoe_z), "not checked",
                abs(apoe_z) < 2, "ns",
                apoe_z >= 2, "ok",
                apoe_z <= -2 & apoe_check == "weak", "unexpected (weak prior)",
                default = "WRONG SIGN?")]
}

dir.create(dirname(args$check_out), recursive = TRUE, showWarnings = FALSE)
fwrite(chk, args$check_out, sep = "\t")
print(chk, nrows = 100)

bad <- chk[!file_exists | nzchar(missing_cols)]
if (nrow(bad)) stop("missing files or columns for: ", paste(bad$id, collapse = ", "))
if (args$apoe && any(chk$apoe_verdict == "WRONG SIGN?"))
        warning("APOE e4 sign check failed for: ",
                paste(chk[apoe_verdict == "WRONG SIGN?", id], collapse = ", "))

dir.create(dirname(args$out), recursive = TRUE, showWarnings = FALSE)
stopifnot(!any(sapply(spec, function(x) any(grepl("[\t\n\"]", x)))))  # safe to write unquoted
fwrite(spec, args$out, sep = "\t", na = "NA", quote = FALSE)
message("wrote ", args$out, " (", nrow(spec), " outcomes) and ", args$check_out)
