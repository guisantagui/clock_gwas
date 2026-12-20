# Scripts

Run everything from the project root. The current state of the analyses, the decisions and the open
questions are in [`../STATUS.md`](../STATUS.md); software environments in
[`../env/README.md`](../env/README.md); dated write-ups in [`../reports/`](../reports/README.md).
`results/` is a symlink to scratch (`/scratch/users/gsantamaria/test_large_files/gwas_clock/results`).

## Pipeline order

| Step | Folder | README | What |
|---|---|---|---|
| Expression data curation | `brain_clock_parsing/` | yes | original brain clock parsing of the public datasets (counts + clinical metadata) |
| Metadata harmonisation | `homogenize_metadata/` | no (see below) | individual / specimen metadata per study → `results/metadata_parsed/` (`individual_metadata_combined.csv`, `specimen_metadata_combined.csv`, ...) |
| Counts merge | `parse_counts/parse_counts.R` | no (see below) | merges the counts of all studies and writes the clock inputs `results/counts_parsed/{counts_merged,sample_metadata_merged,individual_metadata_merged_rnaseq_filt}.csv` |
| Life tables | `life_tables/get_us_life_tables.sh` | in `clock_cv/README.md` | US life tables → ages of top-coded (89+ / 90+) donors |
| Clock cross-fitting | `clock_cv/` | yes | out-of-fold brain clock and age gaps (v4, v5) |
| Cell-type deconvolution | `deconvolution/` | yes | BayesPrism proportions (Siletti reference) |
| Age trends | `age_trend/` | yes | per-gene age trends in the clock's training controls (aim 5, "age" half) |
| Genotypes | `genotypes/` | yes | liftover, LBP joint calling, per-chromosome BCFs (GWAS inputs) |
| MR | `mr/` | yes | outcomes, LD reference, eQTL exposures, MR / SMR / coloc, test damaging / adaptive clocks (aim 5) |
| GWAS | `gwas/` | no | `prepare_inptus.sh`: input paths only (GWAS not written yet) |

## Folders without their own README

- `homogenize_metadata/`: `amp_ad_metadata_parsing.R` (brain clock step 1.1), the GWAS-era
  `amp_ad_homogenize_indiv_mdat.R`, `gtex_homogenize_indiv_mdat.R` and `harmonize_wgs_metadata.R`
  (controls vs cases, which individuals have RNA-seq and genomics), and the notebook
  `parse_amp_ad_specimen_mdat.ipynb` (specimen metadata, run on the HPC through
  `launch_jupyter_cpu.sh`; `Jupyter_*.{out,err}` and `connection_instructions.log` are logs of those
  sessions).
- `parse_counts/parse_counts.R`: see the table. Input and output paths are hard-coded (scratch).
- `life_tables/`, `utilities/atlas_transfer.sh`: life tables (above); rsync of the scratch project
  folder to Atlas (dry run first, then the copy; no `--delete`, so nothing is removed on Atlas).
- Carried over from the brain clock project, with laptop paths (`/Users/...`), not part of the
  current pipeline: `preprocessing/preproc.R` (earlier preprocessing / exploration),
  `clock_scripts/preproc/` (train / test split and leakage-free normalisation of the published
  clock), `NABEC/nabec_explore_mdat.R`, `TBI/parse_tbi_data.R` (+ `Untitled.R`, a scratch file),
  `config_vdb.sh` (SRA toolkit dbGaP key import).
- `results/metadata_parsed/` inside `scripts/` is an empty folder (outputs go to the top-level
  `results/`).
