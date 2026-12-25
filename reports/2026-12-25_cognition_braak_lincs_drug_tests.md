# Cognition, Braak and drug (LINCS) tests of the damaging / adaptive classes (2026-12-23 to 25)

- **What:** the tests run after the report of 2026-12-23
  ([validation of the damaging / adaptive classes](2026-12-23_validation_damaging_adaptive_classes.md)):
  the causal clocks (both classes in one clock) against the random-gene null, one pooled
  ROSMAP + MSBB model, the random-gene null repeated with a background further from any MR
  signal, and the drug tests in LINCS (DrugAge, mechanism-of-action classes, Drug Repurposing
  Hub classes, each with a random gene-set reference). Section 1 recalls the earlier cognition
  and Braak results so that this report can be read alone. Also the metadata change for the
  TBI-study donors (section 7).
- **Runs:** HPC and login node, 2026-12-23 (evening) to 2026-12-25.
- **Code:** commit `8f9b30f` plus uncommitted changes in `scripts/lincs/` (05, 07, 08,
  `hub_class_rules.tsv`, `hub_classes.tsv`, `run_hub.sh`, README), `scripts/random_gene_null/`
  (`run_random_null.sh`, README) and `scripts/parse_counts/` (`run_parse_counts.sh`,
  `compare_metadata.R`). Each folder has a README with the commands.
- **Outputs:**
  - `results/random_gene_null_causal/` and `results/random_gene_null_bgfdr03/`
    (`null_summary.txt`, `null_combined_summary.txt`)
  - `results/lincs/drugs/{NPC,NEU}/` (wells, clock scores, `limma_*` folders with the DrugAge,
    `moa_*` and `random_null_*` files; `_hub` and `_bgfdr03` suffixes for the variants)
  - `results/lincs/random_sets/`, `results/lincs/random_sets_bgfdr03/` (random-set clocks)
  - `results/metadata_backup_2026-12-25_tbi_donor_info/` (previous metadata, comparison)
- Aggregate numbers only. Clock v6 and the v6 gene sets throughout. Pools: strict (FDR < 0.05
  and colocalisation PP.H4 ≥ 0.8; 62 damaging / 52 adaptive genes), lenient (FDR < 0.05 and
  PP.H4 > PP.H3; 158 / 151), FDR-only (FDR < 0.05, Ying-style weights; 228 / 223).

## Summary

- **No test supports the damaging / adaptive split at the thresholds written down beforehand.**
  This holds for cognition, Braak stage and every drug list.
- **Causal clocks carry no more signal than random age-trending genes.** One-sided p against
  400 random sets of the same size: cognition 0.15 (lenient), 0.65 (strict), 0.51 (FDR-only);
  Braak 0.22, 0.88, 0.44. The threshold was 0.008.
- **The null is not diluted by its background.** Drawing the random genes only from those whose
  smallest MR FDR is at least 0.3 leaves the results where they were (strict damaging −
  adaptive on cognition: p 0.14 → 0.16).
- **Two hints in the hypothesised direction remain, both nominal:**
  - cognition at the same pathology, strict sets: damaging − adaptive z ≈ 1.0 against the null
    (one-sided p 0.14 to 0.16); pooled ROSMAP + MSBB model 1.27, nominal p 0.056;
  - statins in neural progenitor cells raise the adaptive score: damaging − adaptive AUC 0.22
    (strict) and 0.24 (FDR-only), p 0.025 and 0.040 against random gene-set pairs; 7 compounds,
    absent in neurons, not a primary class.
- **Rank tests across compounds overstate the evidence.** HDAC inhibitors reached p 0.0002 on
  damaging − adaptive in neurons; random splits of age-trending genes give the same contrast
  (p 0.095). The same happened with the Hub's neurology / psychiatry area (p 4e-6 → 0.02).
- **PI3K / Akt / mTOR inhibitors lower age-trending expression in general in progenitor cells**
  (full clock AUC 0.34; mTOR inhibitors alone 0.21). Random sets are lowered too, so this is
  not specific to the damaging genes.
- **Conclusion:** LINCS cannot separate the two classes with any drug list tried. The readout
  is the limit (few measured genes per set, small classes), not the drug annotation.

## 1. Where cognition and Braak stood on 2026-12-23

From the earlier report; odds ratios per SD of gap, set clocks trained on controls.

| | ROSMAP strict | ROSMAP FDR-only | MSBB strict | MSBB FDR-only |
|---|---|---|---|---|
| Cognition given pathology, damaging alone | 1.27 | 1.44 | 1.36 | 1.47 |
| Cognition given pathology, adaptive alone | 1.14 | 1.26 | 1.28 | 1.57 |
| Damaging − adaptive (joint model) | 1.30 (p 0.04) | 1.26 (p 0.05) | 1.14 (p 0.59) | 0.86 (p 0.56) |

- Every gap goes with worse cognition and higher Braak stage; the adaptive clock is never
  protective.
- Braak at the same age: both classes rise with Braak in the three cohorts, with no consistent
  difference between them.
- Against random pairs of age-trending gene sets (strict sets, 200 pairs) nothing was outside
  the null; the pre-specified test with Ying-weighted cognition sets was negative (one-sided p
  0.72 for Braak, 0.64 for cognition).

## 2. Causal clocks against the random-gene null

Observation that led to the test: in ROSMAP the lenient causal clock (both classes, 309 genes)
associates with cognition at the same pathology more than the full clock (diagnosis z 6.4 vs
5.3; MMSE z −7.0 vs −5.9). The strict and FDR-only causal clocks do not (z 4.3 and 5.6), and in
MSBB and for Braak the full clock is stronger.

Claim tested: genes with MR support carry more phenotype signal than age-trending genes without
it, at the same set size. Plan written before the run: one-sided, combined over cohorts
(cognition: ROSMAP diagnosis + MSBB CDR; Braak: ROSMAP + MSBB + Mayo), 400 random sets per pool,
threshold 0.05 / 6 = 0.008 because the lenient pool was chosen after seeing three pools.

| Pool | Cognition: real vs null (log odds per SD) | p | Braak: real vs null | p |
|---|---|---|---|---|
| Lenient | 0.42 vs 0.35 ± 0.06 | 0.15 | 0.40 vs 0.35 ± 0.06 | 0.22 |
| Strict | 0.27 vs 0.30 ± 0.07 | 0.65 | 0.22 vs 0.31 ± 0.08 | 0.88 |
| FDR-only (τ 0.3) | 0.37 vs 0.37 ± 0.06 | 0.51 | 0.38 vs 0.37 ± 0.06 | 0.44 |

Negative. The lenient causal clock beating the full clock in ROSMAP reflects its set size, not
the MR support: random sets of that size do almost as well.

The same run gives damaging − adaptive for the three pooled pools (one-sided p): cognition
strict 0.14 (z 1.08), FDR-only 0.21, lenient 0.59; Braak strict 0.53, FDR-only 0.90, lenient
0.85.

## 3. One model over ROSMAP and MSBB

Harmonised three-level cognition (ROSMAP final diagnosis; MSBB CDR), 1,434 samples, ordinal
model on the damaging and adaptive gaps with cohort-specific Braak, CERAD, age and sex, and
education in ROSMAP. This was run interactively; no script was saved.

| Pool | Damaging − adaptive (odds ratio) | Nominal p |
|---|---|---|
| Strict | 1.27 (damaging z 3.46, adaptive z 0.10) | 0.056 |
| FDR-only | 1.17 | 0.15 |
| Lenient | 0.98 | 0.87 |

Single clocks in the same model (z): full clock 6.0, lenient causal 7.0, FDR-only causal 6.1,
strict causal 4.8. The nominal p of the strict contrast is not calibrated: the spread between
two random sets is about 1.5 times the model standard error, which puts it near z 1.3.

## 4. Random-gene null with a background further from any MR signal

Question (user): the random genes come from age-trending genes without an FDR < 0.05 pair. Some
of them may be related to the phenotypes and miss the threshold. Does that widen the null?

Background numbers: 13,129 genes tested in the MR, 4,539 of them age-trending, 801 with a pair
at FDR < 0.05, 3,738 in the background. A gene has a median of 22 exposure × outcome pairs, so
its smallest FDR is rarely near 1 (median 0.29; 5 genes at 0.8 or above). The null was redrawn
from genes whose smallest FDR is at least 0.3 (`BG_MIN_FDR=0.3`), same three pooled pools, 400
pairs, no failed replicate.

One-sided p, default background → smallest FDR ≥ 0.3:

| | Cognition | Braak |
|---|---|---|
| Damaging − adaptive, strict | 0.14 → 0.16 (z 1.08 → 1.00) | 0.53 → 0.52 |
| Damaging − adaptive, lenient | 0.59 → 0.55 | 0.85 → 0.85 |
| Damaging − adaptive, FDR-only | 0.21 → 0.19 | 0.90 → 0.93 |
| Causal clock, lenient | 0.15 → 0.21 | 0.22 → 0.34 |
| Causal clock, strict | 0.65 → 0.70 | 0.88 → 0.91 |
| Causal clock, FDR-only | 0.51 → 0.76 | 0.44 → 0.67 |

- The spread of the null is unchanged (SD of the difference 0.15 to 0.21 in both).
- Random clocks from the stricter background are slightly more accurate (MAE lower by 0.05 to
  0.15 years) and associate slightly more with the phenotypes, so the single-clock results get
  a little weaker.
- The same check in LINCS (section 5.4) gave the same answer.

## 5. Drug tests in LINCS

### 5.1 Pipeline

- **Data:** predicted RNA-seq profiles of LINCS L1000 (23,614 genes) for the two brain cell
  types: neural progenitor cells (NPC) and neurons (NEU). Compound wells with the DMSO wells of
  the same plates.
- **Wells:** NPC 32,720 compound wells (23,886 pass QC) and 1,640 DMSO (1,395 pass); NEU 10,875
  (1,086 pass) and 432 (47 pass). NPC is analysed on QC-passing wells; NEU on all wells,
  because 90% fail.
- **Score:** per well and clock, Σ coefficient × log2 expression. It is not a predicted age;
  only differences between treated and control wells of a batch are used.
- **Per compound:** limma on the scores, treated against DMSO wells of the same batches, batch
  as blocking factor; effect size in units of the well-to-well SD. NPC: 2,429 compounds (median
  3 wells); NEU: 2,511.
- **Gene coverage:** 96 to 100% of the set-clock genes are in the data, but only 2 to 3 per
  strict class and about 10 per FDR-only class are measured landmark genes; the rest are
  inferred. Full clock: 1,088 of 1,708 genes.
- **Class test:** Wilcoxon AUC of the effect sizes, class compounds against all other
  compounds. AUC below 0.5 means the class lowers the value more. Main quantity: damaging −
  adaptive per pool. Hypothesis: beneficial drugs lower it.

### 5.2 DrugAge (lifespan extension in animal models)

Positive compound: at least one experiment with a significant lifespan increase. Matched by
name or by InChIKey skeleton (keys from PubChem for 776 of the 1,046 DrugAge names).

| Comparison (NPC) | Compounds | Damaging AUC | Adaptive AUC | Damaging − adaptive |
|---|---|---|---|---|
| All species | 101 | 0.48–0.50 | 0.50–0.52 | not significant |
| Rodents | 12 | 0.38–0.41 | 0.48–0.55 | 0.37–0.45, p 0.13–0.55 |
| Worm | 67 | | | all AUC 0.44–0.54, smallest p 0.09 |
| Fly | 41 | | | all AUC 0.46–0.57, smallest p 0.11 |

- Rodent-validated compounds go in the hypothesised direction in the three pools, without
  significance. With the 8 compounds matched by name alone the contrast was p 0.02 to 0.04;
  the 4 added by structure weakened it.
- One structure match joins stereoisomers (LINCS estradiol with DrugAge 17-alpha-estradiol).
- NEU: no pattern (all species: lenient damaging 0.58, p 0.008, the opposite direction; 7
  rodent-validated compounds, nothing).

### 5.3 Mechanism-of-action classes

Classes fixed before any class result, from the LINCS mechanism labels (853 of the 2,429 NPC
compounds have one). Threshold: two-sided p < 0.05 / 15 = 0.0033 (5 primary classes × 3 pools)
in the expected direction.

NPC, damaging − adaptive AUC (strict / lenient / FDR-only), Wilcoxon:

| Class | Compounds | AUC | Smallest p |
|---|---|---|---|
| IGF / PI3K / Akt / mTOR inhibitors | 17 | 0.41 / 0.55 / 0.49 | 0.22 |
| HDAC inhibitors | 19 | 0.69 / 0.66 / 0.37 | 0.004 (strict, wrong direction) |
| PPAR-γ agonists | 7 | 0.54 / 0.45 / 0.51 | 0.63 |
| Geroprotector list (sirtuin activator, senolytics, glucose lowering) | 14 | 0.51 / 0.50 / 0.48 | 0.78 |
| Glucocorticoid agonists (expected higher) | 22 | 0.50 / 0.60 / 0.65 | 0.014 |
| Negative controls: histamine, adrenergic antagonists | 22, 29 | up to 0.66 | 0.012 |
| Statins (descriptive) | 7 | 0.22 / 0.35 / 0.24 | 0.011 |

- No primary class passes. The negative controls reach the same nominal p values as the
  glucocorticoids, on the same contrast.
- Single clocks: PI3K / Akt / mTOR inhibitors lower the strict damaging score (AUC 0.30,
  p 0.004) and the full clock (0.34, p 0.02; mTOR inhibitors alone 0.21, p 0.008).
- NEU (all wells): HDAC inhibitors, FDR-only, AUC 0.27, p 0.0002, which would pass; strict goes
  the other way (0.65), and HDAC and PI3K / mTOR inhibitors raise every set clock there. With
  QC-passing wells only (223 compounds), HDAC is the only testable class (5 compounds; 0.41,
  p 0.50).

### 5.4 Random gene-set reference

Why: the Wilcoxon test varies the compounds with the gene sets fixed. It says a class differs
from other drugs on this contrast, not that the difference comes from the MR classes: two
different gene lists respond differently to a strong drug whatever they are.

Reference: the 400 random pairs per pool of section 2, refitted on all samples keeping their
coefficients, scored in the wells and run through the same per-compound model and class AUCs.
The real sets go through the same code and reproduce the existing coefficients and effect sizes
to 1e-8. Tests named before the run (leads of 5.3, chosen after seeing the data): threshold
0.05 / 6 = 0.0083, two-sided empirical p.

| Class | Cell | Pool, term | Real AUC | Null (mean ± SD) | p |
|---|---|---|---|---|---|
| HDAC inhibitors | NPC | FDR-only, D − A | 0.37 | 0.50 ± 0.16 | 0.50 |
| HDAC inhibitors | NEU | FDR-only, D − A | 0.27 | 0.51 ± 0.15 | 0.095 |
| Statins | NPC | Strict, D − A | 0.22 | 0.50 ± 0.13 | 0.025 |
| Statins | NPC | FDR-only, D − A | 0.24 | 0.50 ± 0.12 | 0.040 |
| PI3K / Akt / mTOR | NPC | Strict, damaging | 0.30 | 0.47 ± 0.12 | 0.14 |

- None passes. Statins are the only lead left, through the adaptive score going up (AUC 0.76
  and 0.72 against a null of about 0.48, p 0.02 and 0.03).
- HDAC inhibitors: random splits give contrasts from 0.22 to 0.78, so the result is not
  specific.
- PI3K / Akt / mTOR inhibitors lower random age-trending sets as well (null mean 0.40 to 0.47),
  in line with the full clock; in NEU they raise them (null mean 0.57).
- Random splits vary by ± 0.12 to 0.16 in AUC for classes of 7 to 20 compounds, so only a
  class below about 0.25 or above 0.75 can stand out.
- With the stricter background (smallest FDR ≥ 0.3) the null SD is the same (median 0.079 in
  both) and the p values barely move (statins 0.020 and 0.015, HDAC 0.52, PI3K / mTOR 0.19).

### 5.5 Drug Repurposing Hub classes

Hub release 2020-03-24, matched by Broad compound ID, InChIKey or name: 1,003 of the 2,429 NPC
compounds, 737 of 2,511 in NEU. Classes fixed after counting compounds per indication and
before any result. A class would count only at p = 0.005 against the random pairs (the smallest
value 400 pairs can give; Bonferroni for 12 tests is 0.0042) in the expected direction.

NPC, damaging − adaptive AUC and two-sided p against the random pairs (strict / lenient /
FDR-only):

| Class | Compounds | AUC | p |
|---|---|---|---|
| Neurodegeneration (Alzheimer, dementia, Parkinson, MS, ALS, Huntington) | 20 | 0.62 / 0.64 / 0.70 | 0.12 / 0.11 / 0.02 |
| Antihypertensives | 39 | 0.53 / 0.63 / 0.65 | 0.59 / 0.06 / 0.04 |
| Antidiabetics | 10 | 0.56 / 0.48 / 0.50 | 0.43 / 0.82 / 0.88 |
| Lipid lowering (5 statins, 4 fibrates) | 9 | 0.39 / 0.51 / 0.45 | 0.23 / 0.92 / 0.49 |
| Control: gastroenterology | 40 | 0.58 / 0.66 / 0.65 | 0.23 / 0.025 / 0.065 |
| Control: infectious disease | 57 | 0.54 / 0.62 / 0.60 | 0.52 / 0.09 / 0.16 |
| Control: dermatology | 35 | 0.50 / 0.55 / 0.57 | 0.87 / 0.36 / 0.25 |

- No primary class passes. Neurodegeneration and antihypertensive drugs are shifted against the
  hypothesis, and the negative controls are shifted the same way: in the lenient and FDR-only
  pools nearly every Hub class is above 0.5. Clinically annotated drugs as a group differ from
  the unannotated tool compounds they are compared with, whatever their indication.
- The Hub's statin class is the same 7 compounds as in 5.3, so it adds no evidence. With the
  fibrates the class loses the signal.
- NEU: nothing (all p ≥ 0.22).

## 6. Reading

- Three independent kinds of phenotype (cognition, Braak, drug response) give the same answer:
  the set clocks behave like clocks of age-trending genes, and the damaging / adaptive label
  adds nothing detectable.
- The two hints (strict contrast on cognition, statins on the adaptive score) are in the
  hypothesised direction, were not the pre-stated primary tests, and are at z 1 to 2.2.
- What limits each test:
  - cognition and Braak: about 1,400 individuals, set clocks with 7 to 8 years of error, and a
    null spread of 0.15 to 0.21 log odds for the difference between two sets;
  - LINCS: 2 to 10 measured genes per class, progenitor cells and neurons in culture, classes
    of 7 to 40 compounds.
- The MR direction itself is the part without support (sign agreement on held-out outcomes
  49.5 to 52.9%, earlier report). The planned next step tests that directly at the set level,
  with a left-out outcome family, before any genetically predicted score is sent out.

## 7. Metadata: TBI-study donors

- The 51 individuals (186 samples) of the Allen Aging, Dementia and TBI study in the merged
  data are donors without a TBI: 51 of the 54 such donors (the 3 missing are aged 100+ with
  dementia); all 53 donors with a TBI had been left out.
- `parse_counts.R` now takes the public donor table and adds dementia status (21 with dementia,
  30 without), DSM-IV and NINCDS-ADRDA diagnoses, NIA-Reagan, the CERAD plaque score, TBI
  history and education; fills the CERAD label for these donors from the plaque score (an
  approximation); and corrects `diagnosis`, which said "traumatic brain injury" for the 43
  non-controls (now: control 8, no dementia 22, Alzheimer Disease 13, dementia 8).
- Regenerated through a staging folder and a comparison: counts byte-identical, other cohorts
  unchanged, apart from `age_sampling` of the 22 BrainSeq phase I individuals, now rounded to
  whole years in the individual file. The clock control flags did not change, so nothing was
  retrained.
- These donors can now be a third cohort for cognition at the same pathology. It is not an
  outside replication (their samples are in the age-trend calls and the clock), and the test
  has not been run.

## 8. Not done

- Set-level MR on a left-out outcome family, and the genetically predicted scores (phase 3;
  genotype QC and ancestry PCs are still pending).
- Outside replication of the strict cognition contrast (candidates: GEO GSE118553, which has an
  asymptomatic group; AMP-AD Diverse Cohorts; neither downloaded or checked).
- The pooled model of section 3 as a saved script, calibrated against the random pairs.
- In LINCS: knockdowns of longevity genes in NPC, dose response, and the reason why most
  compounds raise the lenient damaging score and lower the adaptive one (112 up / 17 down and
  9 up / 83 down at q < 0.05).
- Label shuffle by locus within the supported genes; tier-A-only sets.
