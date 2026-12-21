# Audit of code, results and plan (2026-12-20)

- **What:** read-only audit of `STATUS.md`, the reports, the code and the result files, looking for
  errors and for deviations from the plan. Nothing was modified or rerun.
- **Code:** commit `0d0aae8`.
- **Results checked:** `results/clock_cv_v5/`, `results/age_trend/clock_v5/granular/`,
  `results/mr/full/{summary,clock_test}/`, `results/mr/standardise/`, `results/deconvolution/`,
  `data/genotypes/`, and the genotype / LD reference files on scratch.
- **How:** the clock, age-trend, MR and test-clock code was read in full and the headline numbers
  were recomputed from the result files. The genotype and deconvolution parts were reviewed
  separately (same session); their numbers are marked "(sub-review)" and were not recomputed a
  second time.
- Aggregate numbers only. "Verified" = recomputed from the files; "suspected" = follows from the
  code but not tested.

## Summary

- **No bug invalidates the reported numbers.** Every headline figure that was recomputed
  reproduces (list in section 6).
- **Four findings change results or the GWAS phenotype:**
  1. The age gap is biased in 90+ and under-20 individuals, and this distorts the reported
     case–control differences.
  2. The damaging / adaptive gene sets are not independent signals: long-range LD regions are
     not masked, and neighbouring genes share one GWAS signal.
  3. The cell-adjusted age trends do not test what `STATUS.md` says they test.
  4. The genotype keep lists are still on clock v4, and the four callsets are not filtered
     alike.
- **Order of fixes:** finding 1 before the REGENIE inputs; finding 2 before choosing the
  evidence threshold for the real damaging / adaptive clocks.

## 1. Age gap: bias at the ends of the age range (verified)

Source: `results/clock_cv_v5/{sample_gaps,individual_gaps}.csv`.

**90+ (top-coded) individuals.** Their gaps are about 4 y lower than everyone else's.

| Group | Not top-coded | Top-coded |
|---|---|---|
| Controls, mean `gap_resid` (samples) | 0.00 | −3.74 |
| Cases, mean `gap_resid` (samples) | +1.53 | −2.38 |

- 595 of the 2,449 genotyped individuals with a gap are top-coded (24%).
- Cause: the gap uses an imputed age (94.1–94.8) and the spline is extrapolated beyond the
  oldest controls in the fit.

**Case − control differences are confounded by top-coding.** In ROSMAP the difference is 0.07
overall, but 0.62 among non-top-coded and 1.27 among top-coded individuals.

| Cohort | Raw `gap_blup` difference (as reported) | With a 90+ indicator |
|---|---|---|
| ROSMAP | 0.07 | 0.79 (p 0.017) |
| MSBB | 1.44 | 1.82 (p 0.027) |
| Mayo | 2.44 | 2.03 (p 2e-4) |
| LBP | 1.97 | 1.93 (p 2e-7) |
| Pooled (with cohort) | 1.18 (p 2e-7) | 1.40 (p 5e-11) |

**Under-20 individuals.** 47 genotyped NABEC individuals are below the training age range
(< 20 y). Their mean `gap_blup` is −5.63 (extrapolation). The phenotype plan does not exclude
them. Without them the NABEC mean is −0.01 (167 individuals).

**Ages 70–90 in controls.** The df-4 spline leaves structure at old ages, where few controls
exist:

| Age bin | Control samples | Mean `gap_resid` |
|---|---|---|
| 20–40 | 250 | 0.29 |
| 40–60 | 1,138 | 0.12 |
| 60–70 | 1,190 | −0.27 |
| 70–80 | 131 | 1.48 |
| 80–85 | 109 | 0.86 |
| 85–90 | 111 | −1.85 |

- `STATUS.md` says the age bias is "≈ 0 with the spline". That holds below about 70 only.
- Among non-top-coded cases, the gap correlates with age at r = −0.15.

**Other points.**
- Relatedness is not handled in the folds: `launch_cv.sh` never passes `--related`, and KING has
  not been run. Duplicates or relatives could sit in different folds (suspected, untested).
- The cohort offsets of the residualisation rest on few controls in AMP-AD (24 Mayo and 74 MSBB
  control samples in the fit).

**Fix.**
- Exclude individuals under 20 from the GWAS phenotype.
- Within cohort, residualise the gap on the 90+ indicator and on age before the inverse-normal
  transform (not INT first, covariate after).
- Report case − control differences with the 90+ term.

## 2. MR: the gene sets are not independent signals (verified)

Source: `results/mr/full/summary/main_results.tsv.gz` and the v5 fold-0 calls, with the pooling
rules of `scripts/mr/06a_feature_sets.R` (13 non-cerebellum eQTL sets × 22 outcomes).

**Long-range LD regions are not masked.** Neither `05c_mr_coloc.R` nor `06a_feature_sets.R` has
a region filter. Colocalisation is unreliable in these regions.

| Region | Strict set (FDR + PP.H4 ≥ 0.8) | FDR-only ("Ying") set |
|---|---|---|
| 17q21 inversion (chr17 45–47 Mb) | NMT1, DCAKD, PLEKHM1, KANSL1 | none |
| 16p11.2 (chr16 29–31 Mb) | 6 genes, all adaptive | |
| MHC (chr6 25–34 Mb) | HLA-E, ZSCAN9 | 22 genes |
| Near APOE (chr19 43.6–45.1 Mb) | none | CEACAM19, BCAM, CBLC, GEMIN7 |

- `STATUS.md` dropped MAPT / KANSL1 as a positive control because the locus has no settled
  direction, yet KANSL1 is in the strict set.
- `STATUS.md` says to exclude or flag the APOE region for AD. This was not implemented.

**Neighbouring genes share one GWAS signal** (genes chained when < 1 Mb apart):

| Set | Genes with a position | Loci | Multi-gene loci (genes in them) | Of those, with both classes |
|---|---|---|---|---|
| Strict | 126 | 101 | 16 (41) | 7 |
| FDR-only | 496 | 309 | 95 (282) | 60 |

When one locus gives both damaging and adaptive genes, the class reflects LD more than biology.

**Evidence per gene is thin (strict set).**
- 109 of 126 genes rest on a single outcome: 19 on intelligence alone, 13 on a single BIG40
  trait.
- 102 of 126 rest on a single eQTL set.
- 93.5% of supported pairs are single-instrument Wald ratios.
- Intelligence contributes the most genes (21), then brain age (19), AD (18) and self-rated
  health (17).

**Multiple testing.** FDR is computed per exposure × outcome and then pooled over 286 such
families. 2,319 genes have at least one FDR hit, so the gene-level error rate of the FDR-only
pool is well above 5%.

**Fix.**
- Mask MHC, the 17q21.31 inversion and the APOE region.
- Keep one gene per locus, or flag loci where several genes share a signal.
- Apply a gene-level correction across the pooled families.

## 3. Cell-adjusted age trends (sub-review)

**The adjustment runs on SV-corrected expression.** `01_age_trend.R` removes the clock's
surrogate variables and then adds raw cell proportions as covariates. The three SVs already
explain much of the composition that is unrelated to age (fold 0, 3,030 training controls):

| Proportion | Variance explained by the 3 SVs |
|---|---|
| Neuron | 0.75 |
| Oligodendrocyte | 0.53 |
| Vascular | 0.31 |
| Microglia | 0.14 |
| Astrocyte | 0.08 |

- The "unadjusted" primary analysis is therefore already largely adjusted for the neuron /
  oligodendrocyte axis.
- The `STATUS.md` conclusion "what the adjustment removes is glial, not neuronal" is probably
  an artefact of this: microglia and astrocytes are the axes the SVs had not removed
  (suspected, not tested).

**Deviation from the plan.** `STATUS.md` says to use the proportions as within-region
covariates. The model fits one coefficient per cell type across all regions, and the proportions
are not centred within region. Region alone explains 31–55% of each proportion's variance.

**Partly circular for age.** Proportions come from the same bulk expression, with a reference
from three donors aged 29–50. Age-related change in marker genes is read as composition change.
This supports keeping the adjusted arm as a sensitivity analysis only.

**Smaller points.**
- One reference update per region pools polyA and total-RNA cohorts. Cohort explains up to 75%
  of a proportion's within-region variance (frontal pole microglia).
- "Ependymal ≤ .03 everywhere" is true for region means only. One hippocampus sample reaches
  0.76.
- 23 samples have fewer than 1e6 total counts (4 fewer than 1e5); 15 of the 23 are in the v5
  fold-0 training set. No depth QC exists anywhere in the project.
- `03_adjustment_celltypes.R` assigns a gene's cell type from frontal-cortex profiles built on
  few nuclei (vascular 27, microglia 208), with no specificity requirement. Vascular comes out
  as the top type for 13.6% of genes, which is implausible.

**Fix.** Centre the proportions within region. Either residualise them on the SVs, or fit SVs
and proportions together on expression that is not SV-corrected. Reword the "glial, not
neuronal" statement until then.

## 4. Genotypes (sub-review)

**Keep lists are still on clock v4.**
- `keep_gtex.txt` has 388 samples; 10 have no v5 gap (the spinal-cord-only donors).
- The default `--gaps` of `make_sample_map.R` (`results/clock_cv/individual_gaps.csv`) no longer
  exists. With it the script only warns and writes four empty keep lists.
- Fix: rerun with the v5 gaps, change the default, and stop when the file is missing.

**The four callsets are not filtered alike** (the genotypes README says they are).
- NABEC has no genotype-level filter: its file carries no GQ / DP, so 0% of genotypes are
  masked. The others are masked at GQ < 20 or DP < 10 (0.45–2.0% missing).
- GTEx and NABEC keep multiallelic sites that were already split into rows: 5,441 duplicated
  positions on GTEx chr22, 421 on NABEC.
- LBP uses GATK hard filters; AMP-AD and GTEx use VQSR; NABEC uses the TOPMed filter.

**chrX.** The DP < 10 mask is not sex-aware. In LBP 8.1% of chrX genotypes are masked, against
1.55% on chr22. On autosomes, 6.2% of common LBP sites in the window tested already exceed the
planned 5% missingness limit.

**Sample identity.**
- Provider QC is applied per specimen. 81 kept ROSMAP samples belong to individuals with another
  specimen flagged (44 as RNA sample swaps).
- 19 individuals have two QC-passing AMP-AD samples (1,468 samples, 1,452 individuals).
- Fix: sex check, KING and an RNA–DNA identity check before the GWAS.

**LD reference.** The merged `EUR/all.bim` has alleles reordered to minor / major (plink 1.9
merge without `--keep-allele-order`). No current effect: the MR uses the per-chromosome files
and unsigned r².

## 5. Smaller deviations from the plan

- **GTEx coloc uses an N-based sdY.** `STATUS.md` says to avoid it until the N discrepancy
  (205 vs 268 for cortex) is understood, but `exposure_sdY()` in `mr_lib.R` returns NA for GTEx,
  so coloc estimates sdY from N. The effect is small (empirical sdY 0.79–0.80).
- **Cognitive and physical decline are assumed to have sdY = 1.** Their empirical values are
  0.59 and 0.65. Both have no supported genes, so there is no current effect.
- **"0 direction flips across folds" is weaker than it reads.** The call thresholds were tuned
  to reach 0, and each CV fold shares about 80% of its samples with fold 0. On v5 the calls
  before the cohort filter have 1 flip; after it, 0.
- **The spline test's null model keeps the random age slope per region**, so the test is
  conservative. SVA protects linear age only, so SVs may absorb part of the non-linear age
  signal (suspected).
- **Test-clock OOF metric.** `06c_test_clocks_summary.R` uses 3,160 control predictions, not the
  2,978 of the v5 summary: it includes controls outside the residualisation set (exact
  composition not confirmed). The comparison between gene sets is still like-for-like. This is
  why the full clock shows MAE 4.92 there and 4.73 in the v5 summary.
- **No random-gene baseline** for the test clocks (already listed as not done).
- **Documentation out of date:**
  - the "Where we are" table of `STATUS.md` (still v4, "MR pilot running", "joint genotyping
    running");
  - the Decisions entry saying Ying's eight traits decide the classification;
  - `role` in `outcomes.tsv` (acknowledged in `STATUS.md`);
  - the genotypes README (v4 gaps, default path).

## 6. Checked and correct

- **Leakage.** Gene filter, quantile normalisation, SVA projection and age-trend calls are per
  fold; train / test groups are checked; the test clocks use each fold's own calls.
- **Outcome signs.** APOE e4 is positive wherever significant after the flip. Outcome allele
  frequencies match 1000 Genomes EUR (r ≥ 0.991 on chr22 for 14 outcomes), so effect alleles
  are oriented correctly.
- **MR arithmetic.** Wald / IVW formulas; clumping after intersecting with the outcome;
  MetaBrain sdY = 1 (empirical 1.000); the damaging / adaptive sign logic.
- **Reproduced numbers.**
  - 67 / 59 (strict) and 263 / 241 (FDR-only) damaging / adaptive genes;
  - 5,593 up / down genes, 3,191 instrumented;
  - 3 up / down genes excluded for mixed signs (strict);
  - 2,449 genotyped individuals with a v5 gap;
  - 0 primary positive-control failures;
  - v5 code identical to the recorded copy, except the `--features` / `--cache_dir` additions to
    `02_run_fold.R` made after the run.
- **Genotypes (sub-review).** AMP-AD liftover; LBP joint calling (126 / 126 blocks, 493 samples,
  35,644,654 SNVs; "PASS" is a real filter); LD reference (503 samples, 11,256,782 variants).
- **Deconvolution (sub-review).** Gene IDs, raw counts on both sides, matrix orientation, merge
  key, 9,461 samples with proportions summing to 1, all jobs completed.

## 7. Soundness of the project

Assessment from the audit; no new analysis.

**Solid.**
- Leakage control, positive controls fixed before the MR, and the allele checks.
- The region × disease analysis of the gap: about 7,900 samples, and the case > control gap
  holds in every cohort once the 90+ artefact is adjusted for.

**Weak by design.**
- **Gap GWAS (aim 1).** About 2,450 individuals; only variants explaining ≳ 1.6% of variance
  are detectable. The phenotype is noisier than that assumes: fold reshuffling alone moves
  individual gaps (r 0.967 between v4 and v5), and 24% of individuals have an imputed age.
  Expect APOE at most.
- **SNP × age and a PRS from this GWAS (aims 2–3).** Not realistic at this N. The genetically
  predicted expression scores of phase 3 are the better route to the collaborator cohort.
- **"Causal" is too strong for the MR.** Single-instrument Wald ratios with colocalisation are
  TWAS-type evidence and cannot exclude a nearby gene sharing the signal.
- **The damaging / adaptive label** assumes that a lifelong genetic effect of expression tells
  whether the age-related change of that gene is harmful. Ying 2024 makes the same assumption
  with thousands of CpGs; here there are 126 genes in about 100 loci.
- **Cohort, age and region are entangled.** Controls under 70 are almost all GTEx; over 70,
  almost all AMP-AD.

**Tests that would decide aim 5.**
1. Random-gene baseline: do 60 random age-trend genes predict age as well as the 60 damaging
   ones (MAE 8.8 y)?
2. Label permutation: do damaging and adaptive clocks differ in their disease, stage and region
   associations more than random splits of the same genes?
3. Locus-level gene sets with the long-range LD regions masked, and the set without AD / PD /
   LBD for all disease tests.

## Next

1. Gap phenotype: exclude under-20s; 90+ and age terms within cohort before INT (section 1).
2. MR gene sets: region mask, one gene per locus, gene-level correction (section 2).
3. Random-gene baseline and label permutation for the test clocks (section 7).
4. Sample map with v5 gaps; duplicate positions in GTEx / NABEC; chrX mask (section 4).
5. Cell adjustment: within-region centring and the SV overlap (section 3).
6. Update the stale parts of `STATUS.md` and the READMEs (section 5).
