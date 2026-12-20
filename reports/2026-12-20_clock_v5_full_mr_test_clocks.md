# Clock v5, full MR run, classification outcomes and test damaging / adaptive clocks (2026-12-20)

- **Runs:** HPC, 2026-12-19 night to 2026-12-20 evening.
- **Code:** commit `a6e6809`, plus uncommitted edits (to commit):
  - age-trend script defaults switched to v5;
  - README review (all READMEs, new `scripts/README.md`);
  - `scripts/clock_cv/compare_gaps.R`;
  - `env/r-4.3.1.lock.yml` and `env/r-4.3.1_r_packages.tsv`.
- **Outputs:**
  - `results/clock_cv_v5/`
  - `results/age_trend/clock_v5/{granular,granular_cell}/`
  - `results/age_trend/granular_v2/region_trends/`
  - `results/mr/pilot/summary/`
  - `results/mr/full/{smr,mr_coloc,summary,clock_test}/`
- Aggregate numbers only. Days 2026-12-17 to 2026-12-19 have no report:
  - within-cohort check and final age-trend calls;
  - MetaBrain and GTEx exposure extraction;
  - positive-control list.

  They are recorded in `STATUS.md`.

## Summary

- **Clock v5 drops spinal cord.** Accuracy, age-trend calls and age gaps are essentially unchanged.
  - Out-of-fold MAE 4.73 vs 4.71 y.
  - Up / down calls: Jaccard 0.83, and no gene switches between up and down.
  - Gaps: r 0.965.
  - v5 is now used everywhere downstream, including the GWAS phenotype.
- **The full MR run finished with no failures:**
  - 16 brain eQTL sets × 30 outcomes;
  - all 5 primary positive controls pass in every eQTL set where they colocalise;
  - MetaBrain and GTEx agree on the sign for the same region (92–100%);
  - genes almost never change sign between regions once cerebellum is excluded (0 / 94).
- **Classification outcomes.** The damaging / adaptive classification now pools:
  - the general ageing traits;
  - the brain outcomes (imaging, brain age, intelligence, cognitive decline);
  - AD, PD and LBD.

  This replaces the 9 general ageing traits used earlier, which left out the brain outcomes.
  ALS and stroke are used for interpretation only. With the strict evidence rule (FDR + PP.H4 ≥
  0.8) this gives 67 damaging and 59 adaptive genes.
- **Test clocks.**
  - Ying 2024 does not filter on colocalisation: they use it to weight the elastic-net penalty.
    That approach gives clocks of about 210 genes each, with out-of-fold MAE about 7.1 y (full
    clock 4.9 y).
  - The strict gene set gives about 60-gene clocks with MAE about 8.8 y.
  - The elastic net keeps almost every gene it is offered.

## 1. MR pilot: results and thresholds

The pilot (`scripts/mr/04a–04d`) used MetaBrain cortex and GTEx v10 cortex against GIP1, AD and PD.
It ran on 2026-12-19, and its results were reviewed on 2026-12-20.

- **Positive controls:** 0 primary failures.
  - GRN and ACE → AD, and GPNMB, CD38 and RAB29 → PD all pass in MetaBrain (PP.H4 0.89–1.00).
  - CD38 and GPNMB also pass in GTEx.
- **Instrument grid:**
  - r² 0.001 vs 0.01 is stable: ≥ 91% of hits recovered, and signs agree for all but one gene.
  - r² 0.1 inflates the hits, which points to correlated instruments.
- **Coloc window:** ±500 kb vs ±1 Mb are nearly identical.
- **IVW vs SMR:** sign agreement 95–99%.
- **MetaBrain vs GTEx:** r(Z) 0.82–0.90.

**Main setting kept for the full run:**
- instruments p < 5e-8, r² < 0.01, ±500 kb;
- Wald (k = 1) / IVW;
- coloc.abf at ±500 kb;
- SMR / HEIDI, with HEIDI p < 0.01 as a flag;
- supported = BH-FDR < 0.05 (per exposure × outcome) and PP.H4 ≥ 0.8.

## 2. Groundwork for the single-clock design

**MetaBrain–GTEx sample overlap.** Source: de Klein 2023 ST1; a copy is in
`data/eqtl/metabrain_supp/`. GTEx donors per MetaBrain EUR set:

| MetaBrain set | GTEx donors |
|---|---|
| cortex | 125 / 2,683 (5%) |
| cerebellum | 118 / 492 (24%) |
| basal ganglia | 98 / 208 (47%) |
| hippocampus | 67 / 168 (40%) |
| spinal cord | 47 / 108 (44%) |

Outside cortex, MetaBrain vs GTEx is therefore not independent replication, so evidence is pooled
per brain region, not per eQTL set.

**Training controls per region** (clock v4 rep 1 fold 0: 3,188 samples, 977 individuals):

| Region | Samples | Cohorts | Ages |
|---|---|---|---|
| Frontal cortex | 919 | 5 | 20–100 |
| Hippocampus | 417 | 3 | 20–97 |
| Caudate | 306 | 2 | 20–89 |
| 8 other regions | 130–239 each | almost all GTEx | 20–70 |
| 7 small regions | 3–33 each | | |

Region-specific clocks are realistic only for frontal cortex, and perhaps hippocampus.
Decision: **one whole-brain clock**. Region differences are tested as departures from the global
ageing trajectory, in three steps:
1. gap per region × disease;
2. damaging vs adaptive per region;
3. within-person comparisons across regions.

Per-region trends and frontal cortex / hippocampus clocks are secondary analyses. Plan and caveats:
`STATUS.md`, aim 5 item 6.

**Per-region age trends without shrinkage.** New script `scripts/age_trend/07_region_trends.R`.
The earlier per-region slopes were shrunk toward the pooled slope, so 07 refits the up / down genes
with one fixed slope per region. Results on clock v4 (5,554 genes, 11 regions with ≥ 100 samples):
- **Opposite sign to the pooled slope, at any p:** 3–17% of genes per region (1–6% when shrunk).
  This is mostly noise: SEs are 2–4× larger in the small GTEx regions.
- **Confidently opposite** (FDR < 0.05 within the region): ≤ 0.8% of genes per region.
  - 133 genes (2.4%) have ≥ 1 such region.
  - On clock v5: 119 genes.
- **Heterogeneity:** 52% of genes have different slopes across regions (LRT, FDR < 0.05). Regions
  differ mostly in how fast a gene changes, not in its direction.
- **Shrinkage was moderate:** r(unshrunk, shrunk) 0.88–0.998.

Reading: one pooled age-trend sign per gene is justified.

## 3. Clock v5: spinal cord excluded

- **Why:** spinal cord is not brain and is unrelated to cognition, and the published clock never
  included it. v4 had 158 spinal cord samples in training (5% of fold 0).
- **What changed:** `scripts/clock_cv/launch_cv.sh` now takes `EXCLUDE_REGIONS`, which is passed
  to steps 01–03. Inputs and clock code are otherwise identical to v4 (md5s in
  `results/clock_cv_v5/run_info.txt`).
- **Run:** job 16932804, 36 min.
- **Submission note:** a first submission passed the regions through
  `sbatch --export=...,EXCLUDE_REGIONS=a,b`. SLURM splits that value on the comma, so it was
  cancelled before producing any results. Export the variable from the shell instead.

| | v4 | v5 |
|---|---|---|
| Training controls (OOF) | 3,158 | 2,978 |
| OOF MAE / r, controls | 4.71 / 0.897 | 4.73 / 0.899 |
| Per-region MAE | | essentially unchanged |
| Genes in the final clock | | 1,793 |

**Age trends on v5.** `scripts/age_trend/run_pipeline.sh` (new) submits the whole age-trend
pipeline (steps 01 → 02 → 05 → 06 → 07 + 04, then 03) for the unadjusted and the cell-adjusted
versions. All jobs completed.

| | v4 | v5 |
|---|---|---|
| Fold-0 up | 2,692 | 2,725 |
| Fold-0 down | 2,862 | 2,868 |
| Jaccard v4 vs v5 | | up 0.83, down 0.83 |
| Genes switching between up and down | | 0 (changes are to / from no trend or unclear) |

The age-trend script defaults now point to v5. The v4 runs (`granular_v2`, `granular_cell_v2`) are
kept.

**Age gaps v5 vs v4.** Script `scripts/clock_cv/compare_gaps.R`; v4 = `gaps_2026-12-16`. Both runs
use the same gap code and select spline df 4 by BIC.
- **Individuals:** 2,803 are in both runs. The 10 dropped had only spinal cord samples. Genotyped
  status is identical.
- **Agreement:** individual gaps r 0.965–0.972 (`gap_blup` r 0.967 in genotyped individuals,
  Spearman 0.956).
  - Median absolute change 0.6 y; 95th percentile 2.0 y.
  - SD 3.76 → 3.67.
- **Source of the differences:** mostly the reshuffled CV folds. Only 28% of individuals keep the
  same fold label, against 20% by chance. Individuals who lost a spinal cord sample change about as
  much as the others (r 0.94).
- **Case − control `gap_blup`:**

| Cohort | v4 | v5 |
|---|---|---|
| Mayo | 2.58 | 2.44 |
| LBP | 2.07 | 1.97 |
| MSBB | 1.22 | 1.44 |
| GTEx | 0.89 | 0.92 |
| ROSMAP | −0.12 | 0.07 |
| Pooled (cases vs controls) | 1.13 y (p 2e-6) | 1.18 y (p 4e-7) |

v5 gaps are the GWAS phenotype from now on.

## 4. Full MR run

**Design.**
- `scripts/mr/05_launch.sh` runs 05a–05d (new) with the shared helper `mr_lib.R`.
- **Exposures (16):**
  - MetaBrain cortex, cerebellum, basal ganglia and hippocampus;
  - 12 GTEx v10 brain tissues.
  - Spinal cord eQTLs are not used, for the same reason as in the clock. ALS has no samples in the
    expression data.
- **Outcomes:** 30.
- **Coloc settings per outcome:**
  - logOR → case-control;
  - "SD" scales → quantitative, sdY = 1;
  - other scales → sdY estimated from MAF and N;
  - IEAA / EEAA have no N, so they get MR and SMR only.
- **Tests before launch:** GRN chr17 reproduces the pilot exactly.
- **Runtime:** ~690 CPU-h, 4.5 h wall time.
- **Completeness:** every MR task (66 / 66) and every SMR file (660 / 660) is present for each
  exposure.

**Supported gene × outcome pairs** (summed over 30 outcomes):

| Exposure | Supported | HEIDI-flagged |
|---|---|---|
| MetaBrain cortex | 669 | 37 |
| MetaBrain cerebellum | 328 | 15 |
| MetaBrain basal ganglia | 72 | 2 |
| MetaBrain hippocampus | 51 | 2 |
| GTEx, per tissue | 49 (substantia nigra) – 210 (cerebellum) | 1–13 |

Outcomes with no supported genes:
- cognitive decline, physical decline and longevity90: no FDR hits, or no colocalisation;
- IEAA / EEAA: no coloc, by design.

**Checks** (`results/mr/full/summary/summary.txt`):
- **Positive controls:** 0 primary failures.
  - Passes per eQTL set: GRN 3, ACE 2, CD38 4, GPNMB 15, RAB29 3.
  - Secondary: BIN1 has 3 wrong-sign results, all without coloc support.
- **IVW vs SMR:** sign agreement 95–99%, r(b) 0.97–1.00.
- **Grid:** ≥ 98% of hits recovered at r² 0.001, and 85–99% at p < 1e-6.
- **Coloc window:** 85–92% of ±500 kb hits are also PP.H4 ≥ 0.8 at ±1 Mb.
- **MetaBrain vs GTEx, same region:** r(Z) 0.86–0.90. Sign agreement 92–98% (FDR in either) and
  97–100% (supported in either).
- **Region sign consistency** (one eQTL set per region; check pre-specified before the run):
  - With cerebellum: 6 / 215 genes discordant, all involving cerebellum.
  - Without cerebellum: 0 / 94.
  - Same-region technical baseline: 2 / 493.
  - Within an exposure: 0 genes discordant across the general ageing traits.

**Decision:** cerebellum eQTLs do not count for the classification. The clock excludes cerebellum,
and cerebellum caused all the cross-region conflicts.

## 5. Which outcomes define damaging / adaptive

The outcome spec had a `classify` role covering only the 9 general ageing traits of Ying 2024.
That was set when the spec was written, not decided, and it left out the brain outcomes that are
the focus of this study. Decided 2026-12-20:

- **Pooled evidence:**
  - general ageing traits: GIP1, GIP1adj, healthy ageing, parental lifespan, longevity90,
    healthspan, frailty, self-rated health, physical decline;
  - brain outcomes: BIG40 brain / grey matter / hippocampus / ventricles / WMH, brain age, intelligence, cognitive
    decline;
  - AD, PD, LBD.
- **Interpretation only:**
  - ALS: motor neuron disease with little ageing link, and no spinal cord data;
  - stroke: mostly vascular mechanisms; the small-vessel side is covered by WMH;
  - epigenetic clocks;
  - brain age grey / white matter separately.
- **Sign conflicts:** genes with opposite MR signs across outcomes or eQTL sets are excluded and
  listed. There are 18, of which 3 have an up / down age trend; most are AD vs brain age /
  intelligence / GIP1.
- **Sensitivity check:** one gene set without AD, PD and LBD, for all disease tests, because the
  disease GWAS help choose the genes.

**Gene counts** (v5 fold-0 calls; 5,593 up / down genes, of which 3,191 are instrumented in a
non-cerebellum set):

| Outcomes / evidence | Damaging | Adaptive |
|---|---|---|
| 9 general ageing traits only, PP.H4 ≥ 0.8 (earlier) | 31 | 20 |
| Pooled, FDR + PP.H4 ≥ 0.8 (main) | 67 | 59 |
| Pooled, without AD / PD / LBD | 53 | 47 |
| Pooled, FDR + PP.H4 ≥ 0.5 | 123 | 103 |
| Pooled, FDR + PP.H4 > PP.H3 | 183 | 168 |
| Pooled, FDR only | 263 | 241 |

For comparison, Ying 2024 (Methods):
- **Their pool:**
  - blood meQTLs (GoDMC, N ≈ 28–33k);
  - 420,509 CpGs;
  - over 6,000 Bonferroni-significant causal CpGs per trait.
- **Coloc:** not a filter. The elastic-net penalty factor per feature is
  w ∝ (max c + min c − c)^τ, where c = |MR effect| × coloc probability and τ = 0.3.
- **Brain eQTLs are about 10× smaller:** MetaBrain cortex 2,683, GTEx about 200.

## 6. Test damaging / adaptive clocks

**Scripts:** `scripts/mr/06a–06c` (new) and `scripts/clock_cv/02_run_fold.R --features` (new
option; default behaviour unchanged).
- **Gene sets:** 3 pools × 3 sets (damaging, adaptive, both = "causal").
- **Folds and preprocessing:** rep 1, folds 0–5, with clock v5's folds, QN and SVA.
- **Gene selection:** each fold uses its own age-trend calls (no leakage). The elastic net sees
  only the set's genes.
- **Ying pool:** penalty factor from |b/se| × PP.H4 with τ = 0.3. The resulting penalties range from
  0.29 to 1.09.
- **Run:** array 16958170, about 10 min.

OOF = held-out controls pooled over folds 1–5; the full v5 clock is computed the same way.

| Gene set | Offered (fold 0) | Genes in final clock | OOF MAE (y) | OOF r |
|---|---|---|---|---|
| Full clock v5 | all | 1,793 | 4.92 | 0.908 |
| Strict damaging / adaptive | 67 / 59 | 65 / 57 | 8.83 / 8.80 | 0.68 / 0.68 |
| Strict causal | 126 | 118 | 7.71 | 0.77 |
| Lenient (PP.H4 > PP.H3) damaging / adaptive | 183 / 168 | 160 / 160 | 7.70 / 7.36 | 0.76 / 0.79 |
| Lenient causal | 351 | 269 | 6.71 | 0.83 |
| Ying-style damaging / adaptive | 263 / 241 | 212 / 217 | 7.09 / 7.04 | 0.81 / 0.82 |
| Ying-style causal | 504 | 411 | 6.30 | 0.85 |

- **Alpha:** 0.05 (the lowest value in the grid) in every set, so the clocks keep nearly all
  offered genes. Clock size follows pool size.
- **Accuracy:** improves steadily with pool size.
- **Balance:** damaging and adaptive clocks perform alike within each pool.
- **Not done yet:**
  - Ying's sign / upper-limit constraints on the weights;
  - a random-gene baseline;
  - alpha < 0.05.

## 7. Documentation and environment

- **READMEs:** all reviewed. The MR README now covers the full run and test clocks (steps 5–6).
  `scripts/README.md` (new) indexes every script folder in pipeline order, including those without
  their own README.
- **`r-4.3.1` env** (clock, age trends, test clocks): it had no version record. Added:
  - `env/r-4.3.1.lock.yml`;
  - `env/r-4.3.1_r_packages.tsv` (519 R packages; glmnet 4.1-8, SmartSVA 0.1.3, sva 3.50.0, lme4
    1.1-35.1).

## Next

- Evidence threshold for the gene set. Proposed:
  - main: Ying-style (FDR pool, coloc in the penalty);
  - sensitivity: strict (PP.H4 ≥ 0.8).
- Before deciding: random-gene baseline of matched size, alpha grid down to 0.01 / 0, and possibly
  Ying's sign limits.
- Rename the outcome roles in `00_outcome_spec.R` to match the pooled-outcome decision.
- Flag or exclude the 119 genes (v5) with a confidently opposite region trend.
- Then the real damaging / adaptive clocks (all CV folds) and the disease × region tests (aim 5
  item 6).
- Cleanup (user):
  - `gwas_clock/mr/full/tmp/`
  - `gwas_clock/mr/pilot/tmp/`
  - `gwas_clock/tmp_claude/{mr_full_test,region_trends_test}/`
