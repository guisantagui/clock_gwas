# Aim 5 inputs: outcomes, LD reference, age-trend arm, deconvolution (2026-12-16)

- **Runs:** HPC, 2026-12-16.
- **Code:** commit `3d0f183` plus uncommitted `scripts/deconvolution/02_bayesprism.{R,sh}` and the
  `scripts/deconvolution/README.md` edit (to commit).
- **Outputs:** `results/clock_cv_v4/gaps_2026-12-16/`, `results/age_trend/{pilot,granular}/`,
  `results/deconvolution/bayesprism/`; references on scratch
  (`/scratch/users/gsantamaria/test_large_files/gwas_clock/{mr/reference/1kg_grch38,reference/siletti_2023,deconvolution/reference}`).
- Aggregate numbers only.

## 1. Clock gaps: spline df and linear gaps

`scripts/clock_cv/03_collect_gaps.R` + `recompute_gaps.sh` (job 16839138). The residualisation
`predicted_age ~ ns(age, df) + substudy_batch + region + fold` was refit for df 1–8 on OOF controls.

- BIC picks df 4 (as in v4); AIC picks 5 (ΔAIC 2.9; gaps r 0.998). BIC is kept because an
  individual's regional samples are not independent.
- Linear (df 1) is rejected (ΔAIC 70). It leaves an age bias in control gaps: −1.7 y at ≤ 30 y and
  −0.6 y at 60–75 y, against ≈ 0 with the spline.
- Four individual gaps are now written (spline / linear × BLUP / mean). They correlate r 0.96–0.99,
  and the spline gaps are identical to v4.

## 2. Outcomes: PD and intelligence rerun

`scripts/mr/00_outcome_spec.R` / `01_standardise_outcomes.R` now take per-trait filters: an N filter
of 0.5 × max N for PD, and INFO ≥ 0.6 on `minINFO` for intelligence.

| Trait | Rows (GRCh38) | λGC | Note |
|---|---|---|---|
| Parkinson's (Nalls 2019) | 7,262,051 | 1.073 | 3,348 GW-significant variants; APOE z −0.69 (no APOE signal, as expected) |
| Intelligence (Savage 2018) | 9,274,827 | 1.457 | APOE e4 beta +0.0089 (z 2.22; + = lower intelligence) |

All 30 outcomes are now standardised to GRCh38 `CHR:BP:REF:ALT`. The high λGC for intelligence is most
likely polygenicity at N ≈ 270k rather than inflation; to confirm with the LDSC intercept if needed.

## 3. LD reference (1000 Genomes EUR, GRCh38)

`scripts/mr/02a_ld_reference_download.sh` / `02b_ld_reference_build.sh`.

- **Panel:** NYGC 30× phased panel, 503 unrelated EUR (CEU 99, FIN 99, GBR 91, IBS 107, TSI 107).
- **Build filters:** biallelic SNVs and indels ≤ 50 bp, MAF ≥ 0.01, IDs `CHR:BP:REF:ALT`.
- **Download:** a first download was cut by the session end, which left 6 files corrupted (deleted
  by the user). They were re-fetched in tmux; all 22 chromosomes were on disk by 20:49.
- **Script crash after the downloads:** the run died before the md5 check because the script file
  was edited while bash was executing it (bash reads scripts incrementally).
- **Relaunched** in tmux `ld_md5` with `SUBMIT=1`: all 44 files (VCF + index) passed md5 at 22:15.
  The build array (job 16847820) and merge (16847821) were submitted. Variant counts will be in
  `EUR/variant_counts.tsv`.
- **Rule from this:** never edit a script while a long run of it is going.

## 4. Region map: macro regions

`scripts/clock_cv/make_region_map.R` now writes `region_map.csv` (tissue → region, identical to v4,
plus `macro_region`). The macro regions are:

- frontal
- cingulate
- temporal_limbic
- subcortical
- substantia_nigra
- spinal_cord
- cerebellum
- parietal
- white_matter

The old `macro_region` in `preproc.R` misassigned three regions (hippocampus → frontal,
DLPFC → temporal, ACC → frontal); it was not used in the paper. `cv_utils.R::load_metadata` picks
the new column up.

## 5. Age-trend arm (unadjusted)

Design: STATUS.md, "Age-trend arm: design".

- **Input:** per fold, the clock's own input (log2, QN, SVA with age protected), training controls
  only.
- **Model per gene:** `lmer`, ML, with `sex + substudy_batch + (1|individual) + (1 + age_c|region)`.
- **Significance:** spline LRT `ns(age, 4)` vs no age (4 df), BH 5%.
- **Direction:** the linear slope.
- **Non-monotonic flag:** significant with a non-significant slope, or Mann–Kendall below / above 50 y
  significant with opposite signs.

### Pilot: granular vs nested regions

Job 16840601. 1,000 random genes, rep 1 fold 1: 2,637 samples, 837 individuals, 18 regions / 8 macro.

| | granular `(1+age_c\|region)` | nested `(1+age_c\|macro) + (1\|macro:region)` |
|---|---|---|
| BIC preferred | 87% of genes | 4% |
| Singular fits | 55% | 73% |
| BH 5% significant | 233 | 176 (166 shared) |

- Slope t correlates r 0.97 between the two, and signs agree in 99.6% of the significant genes.
- Mann–Kendall sign = slope sign in 99.5%.
- **Decision: granular.**

### Full run

Job 16841035. 16 tasks: fold 0 (all controls) + 3 repeats × 5 folds. 14–18 min each, 0 failed fits.
Calls from `02_age_trend_calls.R` (`results/age_trend/granular/calls_summary.txt`).

| | up | down | non-monotonic | no trend |
|---|---|---|---|---|
| Fold 0 (3,188 samples, 977 individuals, 25,979 genes; reported) | 3,135 | 3,370 | 1,179 | 18,295 |
| CV folds (~2,650 samples), range | 1,838–2,986 | 2,006–3,251 | 793–1,163 | 18,796–21,372 |

- **No opposite directions:** no fold 0 up / down gene is called the opposite direction in any CV
  fold. Disagreement is only significant vs not.
- **Up / down stability:** median 87% of folds agree; 35–37% of genes agree in all 15.
- **No-trend stability:** median 100% agree, 81% in all folds.
- **Non-monotonic calls are unstable:** median 53% agreement. Reasons across folds: slope n.s.
  12,500, MK opposite 1,162, both 1,742. The rule needs refining.
- **Rep 2 fold 4 is the low outlier** (1,838 up / 2,006 down at the same N). Its held-out
  individuals are to be checked.

## 6. Deconvolution (Siletti 2023 reference, BayesPrism)

### Reference

`scripts/deconvolution/00_siletti_download.sh`, `01_build_reference.py`.

**Download:** CELLxGENE collection `283d65eb-…`; 50 dissection h5ads matched to our regions (19.3 GB,
1,646,485 nuclei; sizes and HDF5 signatures verified).

**Major types:**

- non-neuronal types come from `cell_type`: astrocyte, oligodendrocyte, OPC, microglia (incl.
  immune), vascular (incl. fibroblast), ependymal (incl. choroid plexus);
- neurons are classified per cluster by GLUT / GABA marker fractions (excitatory / inhibitory); the
  classes match the Siletti superclusters 100%;
- cell states are the supercluster (neurons) or `cell_type` (others).

**Filters:**

- states with < 20 nuclei are pooled, and types with < 20 nuclei are dropped;
- each state is capped at 300 nuclei;
- this leaves 2,303–7,735 nuclei per region (job 16843447, 32 min).

**White matter:** there is no white-matter dissection, so white matter uses the frontal cortex
reference.

**Environment:** `env/deconv.yml` (+ lock, post-install script; copies in `~/env_yamls`). R 4.5.3,
BayesPrism 2.2.3, InstaPrism 0.1.6.

### BayesPrism run

`scripts/deconvolution/02_bayesprism.{R,sh}`.

- **Per region:** bulk raw counts against that region's reference.
- **Genes:** protein-coding, no chrM / X / Y, ribosomal or MALAT1.
- **Markers:** `select.marker` (p ≤ 0.01, logFC ≥ 0.1), giving 4,551–9,311 signature genes per region.
- **Settings:** `cell.type` = major type, `cell.state` = finer label.
- **Test** (parietal, 20 samples, job 16843891): 4.9 min.
- **Full run** (job 16843972, array 1–19): all 9,461 samples, 4.5 min to 1 h 37 min per region
  (frontal cortex the longest), no failures.

Mean estimated proportions (final Gibbs pass):

| region | n | exc | inh | astro | oligo | OPC | micro | vasc |
|---|---|---|---|---|---|---|---|---|
| frontal_cortex | 2743 | .46 | .06 | .20 | .13 | .01 | .03 | .11 |
| frontal_pole | 576 | .41 | .08 | .24 | .10 | .01 | .05 | .12 |
| inferior_frontal_gyrus | 301 | .36 | .07 | .23 | .15 | .01 | .04 | .14 |
| temporal_cortex | 449 | .36 | .04 | .23 | .19 | .01 | .06 | .11 |
| superior_temporal_gyrus | 327 | .43 | .06 | .19 | .17 | .01 | .05 | .09 |
| parietal_cortex | 45 | .43 | .04 | .23 | .11 | .01 | .07 | .11 |
| posterior_cingulate | 671 | .50 | .03 | .24 | .08 | .00 | .03 | .13 |
| anterior_cingulate | 233 | .21 | .22 | .36 | .05 | .02 | .04 | .09 |
| hippocampus | 530 | .38 | .04 | .16 | .18 | .01 | .08 | .11 |
| parahippocampal_gyrus | 309 | .40 | .01 | .22 | .16 | .02 | .07 | .12 |
| amygdala | 181 | .12 | .21 | .20 | .13 | .02 | .05 | .26 |
| caudate | 1049 | .00 | .40 | .21 | .11 | .00 | .05 | .23 |
| putamen | 254 | .00 | .20 | .32 | .21 | .00 | .03 | .24 |
| nucleus_accumbens | 285 | .00 | .44 | .23 | .09 | .02 | .02 | .20 |
| hypothalamus | 257 | .02 | .37 | .12 | .09 | .10 | .07 | .22 |
| substantia_nigra | 183 | .10 | .06 | .25 | .30 | .02 | .10 | .17 |
| cerebellum | 818 | .65 | .03 | .18 | .04 | .00 | .03 | .07 |
| spinal_cord | 204 | .02 | .01 | .09 | .63 | .01 | .13 | .10 |
| white_matter (frontal ref.) | 46 | .25 | .03 | .20 | .32 | .01 | .06 | .13 |

Ependymal is ≤ .03 everywhere (hippocampus .03); `neuron_other` did not survive the filters.

**What looks right:**

- The striatum (caudate, putamen, nucleus accumbens) has no excitatory neurons and is mostly
  inhibitory (GABAergic medium spiny neurons).
- The hypothalamus is inhibitory-dominated, and the cerebellum is excitatory (granule cells).
- The spinal cord and substantia nigra are oligodendrocyte-rich.
- The estimates are precise: the median posterior CV is ≤ 0.006 for the main types (OPC 0.026,
  ependymal 0.16).
- The first and final passes agree: r ≥ 0.97 pooled (OPC 0.94). The lowest per-region values are
  OPC in frontal cortex (0.60) and frontal pole (0.78), and inhibitory in hippocampus (0.69).

**Known biases:**

- Cortical inhibitory neurons (.01–.08) and OPCs (~.01) are low.
- Vascular is high, especially in amygdala and striatum (.20–.26).
- Oligodendrocytes are low in cortex and white matter.
- Part of this is expected: BayesPrism estimates RNA fractions, and neurons carry more RNA per
  nucleus. The reference donors (3 males, 29–50 y) also differ from our mostly older samples.
- Anterior cingulate is an outlier among the cortical regions (.21 exc / .22 inh).
- For the covariate use, what matters is the variation between samples within a region, not
  absolute accuracy.

## Next

1. Deconvolution checks:
   - proportions by cohort within region;
   - InstaPrism cross-check on anterior cingulate and white matter.
2. Collect the proportions into `cell_props` (missing types = 0; log-ratio vs astrocyte for the
   sum-to-1 constraint).
3. Rerun the age-trend array with `CELL_PROPS` (cell-adjusted, secondary). Count how many calls change.
4. LD reference: check `variant_counts.tsv` after the build.
5. Then exposures (MetaBrain first) and the GIP1 × MetaBrain pilot with the MR validation checks.
