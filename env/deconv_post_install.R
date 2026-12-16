# Packages for the `deconv` env that are not on conda. Run once after creating the env:
#   micromamba run -n deconv Rscript env/deconv_post_install.R
# Then record versions: micromamba run -n deconv Rscript env/deconv_post_install.R --record
#
# BayesPrism (Chu et al. 2022, Nature Cancer; github.com/Danko-Lab/BayesPrism, package in the
# BayesPrism/ subdirectory). InstaPrism (Hu & Chikina 2024; github.com/humengying0907/InstaPrism),
# a fast re-implementation used as a cross-check. Neither is on CRAN / Bioconductor / conda.

args <- commandArgs(trailingOnly = TRUE)
cran <- "https://cloud.r-project.org"

if (!"--record" %in% args) {
        options(timeout = 3600)
        remotes::install_github("Danko-Lab/BayesPrism/BayesPrism", upgrade = "never",
                                dependencies = TRUE, repos = cran)
        remotes::install_github("humengying0907/InstaPrism", upgrade = "never",
                                dependencies = TRUE, repos = cran)
        stopifnot(all(sapply(c("BayesPrism", "InstaPrism", "scran", "data.table", "argparser"),
                             requireNamespace, quietly = TRUE)))
}

# record every installed R package and version (conda and non-conda) next to this script
ip <- installed.packages()[, c("Package", "Version", "LibPath")]
out <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
                 "deconv_r_packages.tsv")
write.table(ip[order(ip[, "Package"]), c("Package", "Version")], out,
            sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", out, " (", nrow(ip), " packages)")
