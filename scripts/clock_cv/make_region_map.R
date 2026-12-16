################################################################################
# Writes scripts/clock_cv/region_map.csv: tissue label -> harmonised region    #
# (the granular regions used by clock v4, the gap BLUP and the brain clock     #
# paper) -> macro_region (coarser anatomical grouping, added 2026-12-16 for    #
# the age-trend models: region nested in macro_region, and for summaries).     #
#                                                                              #
# The tissue -> region part reproduces the hand-written v4 table exactly (the  #
# script stops if an existing region_map.csv disagrees, unless --force).       #
# macro_region replaces the old `macro_region` of scripts/preprocessing/       #
# preproc.R, which was filled by position and misassigned some tissues        #
# (HIPPO -> frontal, DLPFC -> temporal, ACC -> frontal while PCC had its own). #
#                                                                              #
# Usage (from the project root):                                              #
#   Rscript scripts/clock_cv/make_region_map.R [--out <csv>] [--force]         #
################################################################################

args <- commandArgs(trailingOnly = TRUE)
out <- if ("--out" %in% args) args[which(args == "--out") + 1] else "scripts/clock_cv/region_map.csv"
force <- "--force" %in% args

# tissue label (as in sample_metadata_merged.csv) -> granular region
tissue_region <- read.csv(text = "tissue,region
Amygdala,amygdala
Anterior cingulate cortex (BA24),anterior_cingulate
Caudate (basal ganglia),caudate
Head of caudate nucleus,caudate
Cerebellar Hemisphere,cerebellum
Cerebellum,cerebellum
cerebellum,cerebellum
Cortex,frontal_pole
frontal pole,frontal_pole
DLPFC,frontal_cortex
dorsolateral prefrontal cortex,frontal_cortex
Frontal Cortex,frontal_cortex
Frontal Cortex (BA9),frontal_cortex
frontal cortex,frontal_cortex
prefrontal cortex,frontal_cortex
left cerebral hemisphere,frontal_cortex
right cerebral hemisphere,frontal_cortex
inferior frontal gyrus,inferior_frontal_gyrus
HIPPO,hippocampus
Hippocampus,hippocampus
hippocampus (hippocampal formation),hippocampus
parahippocampal gyrus,parahippocampal_gyrus
Hypothalamus,hypothalamus
Nucleus accumbens (basal ganglia),nucleus_accumbens
Putamen (basal ganglia),putamen
Spinal cord (cervical c-1),spinal_cord
Substantia nigra,substantia_nigra
posterior cingulate cortex,posterior_cingulate
superior temporal gyrus,superior_temporal_gyrus
temporal cortex,temporal_cortex
temporal neocortex,temporal_cortex
parietal neocortex,parietal_cortex
white matter of forebrain,white_matter", stringsAsFactors = FALSE, strip.white = TRUE)

# granular region -> macro_region
#   frontal: frontal cortex (incl. DLPFC, BA9, GTEx "Cortex" = frontal pole), IFG
#   cingulate: ACC + PCC
#   temporal_limbic: temporal neocortex, STG, hippocampus, parahippocampal gyrus,
#     amygdala (medial temporal lobe; old preproc.R put amygdala in "subcortical")
#   subcortical: striatum (caudate, putamen, nucleus accumbens) + hypothalamus
#   one-region groups: substantia_nigra, spinal_cord, cerebellum, parietal,
#     white_matter (the last two have no training controls in v4)
region_macro <- c(
        frontal_cortex = "frontal", frontal_pole = "frontal", inferior_frontal_gyrus = "frontal",
        anterior_cingulate = "cingulate", posterior_cingulate = "cingulate",
        temporal_cortex = "temporal_limbic", superior_temporal_gyrus = "temporal_limbic",
        hippocampus = "temporal_limbic", parahippocampal_gyrus = "temporal_limbic",
        amygdala = "temporal_limbic",
        caudate = "subcortical", putamen = "subcortical", nucleus_accumbens = "subcortical",
        hypothalamus = "subcortical",
        substantia_nigra = "substantia_nigra", spinal_cord = "spinal_cord",
        cerebellum = "cerebellum", parietal_cortex = "parietal", white_matter = "white_matter"
)

miss <- setdiff(tissue_region$region, names(region_macro))
if (length(miss)) stop("Regions without macro_region: ", paste(miss, collapse = ", "))
tissue_region$macro_region <- unname(region_macro[tissue_region$region])

# Consistency with an existing file (the tissue -> region part must not change)
if (file.exists(out) && !force) {
        old <- read.csv(out, stringsAsFactors = FALSE)
        m <- match(tissue_region$tissue, old$tissue)
        if (nrow(old) != nrow(tissue_region) || anyNA(m) ||
            any(old$region[m] != tissue_region$region)) {
                stop(out, " has a different tissue -> region mapping; check it, or use --force")
        }
        if ("macro_region" %in% names(old) &&
            any(old$macro_region[m] != tissue_region$macro_region)) {
                message("macro_region changes vs the existing file")
        }
}

write.csv(tissue_region, out, row.names = FALSE, quote = FALSE)
message("Wrote ", out, ": ", nrow(tissue_region), " tissues, ",
        length(unique(tissue_region$region)), " regions, ",
        length(unique(tissue_region$macro_region)), " macro regions")
print(table(macro_region = region_macro))
