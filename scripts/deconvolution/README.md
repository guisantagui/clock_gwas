# Cell-type deconvolution

Per-sample cell-type proportions of the bulk RNA-seq, used for (STATUS.md, "Cell-type
attribution"): the cell-adjusted age trends (aim 5, secondary), attributing regional acceleration in
disease to composition vs within-cell-type changes, and interpreting damaging / adaptive genes by cell
type (with Bryois 2022 cell-type eQTLs).

## Step 0: reference (done 2026-12-16)

Siletti et al. 2023 (*Science*, doi 10.1126/science.add7046), Human Brain Cell Atlas v1.0 on
CELLxGENE (collection `283d65eb-dd53-496d-adb7-7570c7caa443`): 10x 3' v3 snRNA-seq, 3 male donors
(29, 42, 50 y), one h5ad per dissection. Only the dissections matching our regions are downloaded
(the region → dissection patterns are in the script):

```bash
mkdir -p logs/deconvolution
tmux new-session -d -s siletti "bash scripts/deconvolution/00_siletti_download.sh \
     2>&1 | tee logs/deconvolution/siletti_download.log"
```

Output in `/scratch/users/gsantamaria/test_large_files/gwas_clock/reference/siletti_2023/`:
`collection.json` (API record, provenance; reused if present, delete to refresh), `manifest.tsv`
(50 datasets: version id, URL, size, nuclei, title), `region_dissections.tsv` (52 region–dissection
pairs; A46 and STG serve two regions), `region_patterns.tsv`, `h5ad/<dataset_version_id>.h5ad`
(19.3 GB, 1.65 M nuclei; sizes checked against the API, HDF5 signatures checked).

| region | Siletti dissections |
|---|---|
| frontal_cortex | A46 (DLPFC) |
| frontal_pole | A46 + A14 (no BA10 dissection) |
| inferior_frontal_gyrus | A44-A45 |
| anterior_cingulate | A24, A32 |
| posterior_cingulate | A23, A29-A30 |
| temporal_cortex | MTG, ITG, STG, A38 |
| superior_temporal_gyrus | STG |
| parahippocampal_gyrus | TH-TL, LEC, MEC, A35-A36 |
| parietal_cortex | A40, A5-A7 |
| hippocampus | 11 hippocampal dissections (head, body, tail; CA, DG, subiculum) |
| amygdala | 6 amygdala dissections |
| caudate / putamen / nucleus_accumbens | CaB / Pu / NAC |
| hypothalamus | 8 hypothalamic dissections |
| substantia_nigra | SN, SN-RN |
| spinal_cord | SpC |
| cerebellum | CBV, CBL (cerebellum is excluded from the clock; downloaded for completeness) |
| white_matter | none in Siletti |

Caveats: young / middle-aged donors only; no white matter and no BA10. Sensitivity for cortex:
SEA-AD (MTG, DLPFC; older donors).

## Step 1: major-cell-type reference per region

```bash
sbatch scripts/deconvolution/01_build_reference.sh     # env scrna_env, ~96 GB RAM
```

`01_build_reference.py` labels every nucleus of the downloaded dissections:
- **non-neuronal** major types from the curated CELLxGENE `cell_type`: astrocyte (incl. Bergmann
  glia), oligodendrocyte, OPC (incl. committed OPC), microglia (incl. CNS macrophages, T / NK / other
  immune), vascular (endothelial, pericyte, smooth muscle, VLMC, fibroblast), ependymal (incl.
  choroid plexus); state = the `cell_type` label;
- **neurons** (all other labels) split per atlas cluster by the fraction of nuclei detecting
  glutamatergic (SLC17A6/7/8) vs GABAergic (GAD1/2, SLC32A1) markers: excitatory / inhibitory, or
  neuron_other if neither reaches 0.3 (e.g. monoaminergic); state = type | Siletti supercluster
  (Siletti's "Splatter" and "Miscellaneous" superclusters mix both, and "Miscellaneous" also holds
  immune cells, hence not supercluster → type directly).
- BayesPrism uses type = major type and state = the finer label; states with < 20 nuclei in a
  region are pooled into `<type>|other`; states still < 20 and major types with < 20 nuclei in a
  region are dropped; at most 300 nuclei per state per region (seed 1).

Output in `/scratch/users/gsantamaria/test_large_files/gwas_clock/deconvolution/reference/`:
`<region>/counts.mtx.gz` (nuclei × 58,232 genes, raw UMIs; `Matrix::readMM` in R),
`<region>/cells.tsv` (labels per nucleus), `<region>/genes.tsv` (Ensembl ID, symbol, type,
chromosome); `cluster_classes.tsv` (neuronal cluster → class with marker fractions, to check
against supercluster names), `composition_full.tsv` / `composition_sampled.tsv` (region × major
type), `run_info.txt`. The files have the same genes in different orders; the script reorders
them to the first file's order.

## Step 2: BayesPrism per region

```bash
sbatch --array=1-19 scripts/deconvolution/02_bayesprism.sh     # env deconv; one task per region
# test: sbatch --export=ALL,REGION=parietal_cortex,N_SAMPLES=20,OUT=results/deconvolution/test \
#              scripts/deconvolution/02_bayesprism.sh
```

`02_bayesprism.R`, per region: bulk = raw counts of **all** samples of the region (cases and
controls, all cohorts; label-free, so no folds) from `results/clock_cv_v4/cache/counts_all.rds`,
rounded (0.5% of values are expected counts). Reference genes: protein-coding, not chrM / X / Y,
ribosomal or MALAT1, detected in ≥ 5 nuclei, present in the bulk (filtered from `genes.tsv`, not with
BayesPrism's `cleanup.genes`, which matches on its own gene tables); signature genes with
`get.exp.stat` + `select.marker` (p < 0.01, log fold change > 0.1) across cell states; then
`new.prism` + `run.prism` (initial Gibbs, reference update, final Gibbs). `white_matter` has no
Siletti dissection and uses the `frontal_cortex` reference (`--fallback`; `ref_region` column).

Outputs in `results/deconvolution/bayesprism/`: `proportions_<region>.tsv` (sample_id, region,
ref_region, one column per major type = final theta, `<type>_cv` = posterior coefficient of
variation), `proportions_<region>_initial.tsv` (first-pass theta), `bayesprism_<region>.rds`
(theta, CVs, genes used; `--save_bp` for the whole object), `run_info_<region>.txt`. Proportions
are per sample and per region, so types absent from a region's reference (e.g. no excitatory
neurons in caudate) are absent from its file.

Run 2026-12-16 (job 16843972): all 19 regions, 9,461 samples, 4.5 min – 1 h 37 min per region;
results and caveats in `reports/2026-12-16_aim5_inputs_age_trend_deconvolution.md`.

## Step 3: collect (done 2026-12-17)

```bash
Rscript scripts/deconvolution/03_collect_proportions.R   # env r-4.3.1
```

Outputs in `results/deconvolution/`:
- `cell_props_all.tsv.gz`: every sample, every type (missing types = 0) + `neuron`.
- `cell_props_covariates.csv`: `sample_id, astrocyte, neuron, oligodendrocyte, microglia, vascular`,
  for `01_age_trend.R --cell_props`, which drops the first column (astrocyte) as the reference.
  - Proportions, not log-ratios: bulk expression is linear in the proportions, and log-ratios blow
    up on near-zero estimates.
  - `neuron` = excitatory + inhibitory, because the split is region-specific (striatum has no
    excitatory neurons).
  - OPC and ependymal (≤ 0.03) are left in the reference.
- `cell_props_summary.txt`: means per region and per region × cohort, and η² of cohort within region.
  Cohort differences are sizeable (e.g. LBP frontal cortex oligodendrocytes 0.32 vs ~0.10; frontal
  pole microglia η² 0.75). They are absorbed by `substudy_batch` in the age-trend model.

Cell-adjusted age trends: `CELL_PROPS=results/deconvolution/cell_props_covariates.csv
OUT=results/age_trend/granular_cell sbatch --array=0-15 scripts/age_trend/01_age_trend_array.sh`
(job 16857270, 2026-12-17).
Current cell-adjusted runs: `results/age_trend/granular_cell_v2` (clock v4) and
`results/age_trend/clock_v5/granular_cell` (clock v5, from `scripts/age_trend/run_pipeline.sh`).

## Next
- InstaPrism cross-check on anterior cingulate (outlier .21 exc / .22 inh) and white matter.
- Disease use (STATUS "Cell-type attribution", use 2): proportions in cases vs controls; gap ~
  diagnosis with and without proportions.
