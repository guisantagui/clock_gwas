# Packages for the `mr` env that are not on conda. Run once after creating the env:
#   micromamba run -n mr Rscript env/mr_post_install.R
# Then record versions: micromamba run -n mr Rscript env/mr_post_install.R --record

args <- commandArgs(trailingOnly = TRUE)
cran <- "https://cloud.r-project.org"

if (!"--record" %in% args) {
        options(timeout = 3600) # the SNPlocs tarballs are ~2 GB each

        # dbSNP 155 rsID <-> position, used by MungeSumstats (Bioconductor release matching the env's R)
        BiocManager::install(c("SNPlocs.Hsapiens.dbSNP155.GRCh37",
                               "SNPlocs.Hsapiens.dbSNP155.GRCh38"),
                             update = FALSE, ask = FALSE)

        # TwoSampleMR (MRC IEU, not on CRAN / conda); mr.raps is a dependency not on conda
        install.packages(c("mr.raps", "TwoSampleMR"),
                         repos = c("https://mrcieu.r-universe.dev", cran))

        stopifnot(all(sapply(c("SNPlocs.Hsapiens.dbSNP155.GRCh37",
                               "SNPlocs.Hsapiens.dbSNP155.GRCh38",
                               "TwoSampleMR", "MungeSumstats", "coloc"),
                             requireNamespace, quietly = TRUE)))
}

# record every installed R package and version (conda and non-conda) next to this script
ip <- installed.packages()[, c("Package", "Version", "LibPath")]
out <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
                 "mr_r_packages.tsv")
write.table(ip[order(ip[, "Package"]), c("Package", "Version")], out,
            sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", out, " (", nrow(ip), " packages)")
