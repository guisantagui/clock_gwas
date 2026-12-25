# Validation of the damaging / adaptive classes: resilience, label checks, family clocks, random-gene nulls (2026-12-22 / 23)

- **What:** every test run so far of whether the damaging / adaptive gene classes carry
  information about cognition and neuropathology: the resilience test, Braak stage at the same
  age, validation of the two halves of the label, clocks per outcome family, the random-gene
  null, the combined test across cohorts and the pre-specified test with Ying-weighted sets. Also
  the comparison of the set clocks with the full clock v6.
- **Runs:** HPC and login node, 2026-12-22 (evening) and 2026-12-23.
- **Code:** commit `1a9d08e` (`scripts/resilience_analysis/`, `scripts/label_validation/`,
  `scripts/family_clocks/`, `scripts/random_gene_null/`; each has a README with the commands).
- **Outputs:**
  - `results/resilience/<root name>/` (`summary.txt`, `braak_summary.txt`)
  - `results/label_validation/{heldout_outcomes,age_trend_replication,age_trend_replication_brainSeq_pI}/`
  - `results/mr/full/clock_test_v6_fam_{ageing,cognition,brain}/`, `results/family_clocks/family_summary.txt`
  - `results/random_gene_null/` (strict sets; `null_summary.txt`, `null_combined_summary.txt`;
    per-replicate clocks and gaps deleted on 2026-12-23, 9.1 GB → 1.6 MB, summaries kept)
  - `results/random_gene_null_weighted/` (weighted sets; `null_combined_summary.txt`)
- Aggregate numbers only. Clock v6 and the v6 gene sets throughout (strict: 62 damaging / 52
  adaptive genes; FDR-only, Ying-weighted: 228 / 223). All set clocks are trained on controls and
  predict cases out of sample.

## Summary

- **The age-trend half of the label is solid.** Calls replicate when a cohort is left out (89–93%
  same sign) and in the external BrainSeq phase I (74–76%; 94–95% among nominally significant
  genes).
- **The MR-sign half does not generalise.** On outcomes that did not contribute to a gene's
  label, the sign agrees 52.5–52.9% of the time over all genes with evidence, and 49.5% for the
  strict-set genes (chance is 50%).
- **Every clock gap goes with worse cognition and higher Braak stage; none is protective.** This
  includes the adaptive clocks, in every cohort and every gene set.
- **By the comparison Ying 2024 used (clock against clock), the damaging clock looks good in
  ROSMAP.** With 228 genes it associates with cognition at a given pathology as strongly as the
  full clock, and more strongly than the adaptive clock.
- **Against random age-trending genes of the same size, nothing is outside the null.** Random
  sets associate with cognition and Braak as strongly as the MR-supported sets, and the damaging
  minus adaptive difference is within what two random sets give.
- **The pre-specified test was negative.** Ying-weighted cognition sets, one-sided, 400 random
  pairs: Braak p 0.72, cognition p 0.64 (threshold 0.025).
- **Conclusion:** the phenotype associations of these clocks come from age-related expression in
  general. There is no evidence yet that the MR label adds to it.

## 1. Resilience test (cognition at the same pathology)

Question: among individuals with the same Braak stage and CERAD score, does a higher damaging gap
go with worse cognition and a higher adaptive gap with better? ROSMAP: final clinical diagnosis
(three ordered levels, n 1,125) and last-visit MMSE (n 1,142); MSBB: CDR (n 309). Odds ratio per
SD of gap for a worse category, adjusted for Braak, CERAD, age, sex (and education in ROSMAP);
nominal p.

| | ROSMAP strict | ROSMAP FDR-only | MSBB strict | MSBB FDR-only |
|---|---|---|---|---|
| Damaging alone | 1.27 (p 7e-5) | 1.44 (p 7e-9) | 1.36 (p 0.007) | 1.47 (p 0.002) |
| Adaptive alone | 1.14 (p 0.03) | 1.26 (p 2e-4) | 1.28 (p 0.03) | 1.57 (p 3e-4) |
| Damaging − adaptive (joint model) | 1.30 (p 0.04) | 1.26 (p 0.05) | 1.14 (p 0.59) | 0.86 (p 0.56) |
| Full clock alone | 1.40 (p 1e-7) | | 2.00 (p 1e-7) | |

- No clock is associated with better cognition.
- In ROSMAP the damaging gap carries the association in the joint model (MMSE, strict: −1.8
  points per SD more than the adaptive gap, p 5e-4). MSBB does not replicate it.
- Masking MHC / 17q21.31 / APOE changes nothing. Sets built without the AD, PD and LBD outcomes
  give the same picture, so the result is not circular with the disease GWAS; the difference then
  holds only in the ROSMAP strict set (1.30, p 0.05; FDR-only 1.11, p 0.37).

## 2. Braak stage at the same age (non-controls)

Odds ratio per SD of gap for a higher Braak stage, adjusted for age and sex.

| | ROSMAP (1,052) | MSBB (237) | Mayo (234) |
|---|---|---|---|
| Strict damaging / adaptive | 1.09 / 1.08 (ns) | 1.67 / 1.46 | 1.64 / 1.60 |
| FDR-only damaging / adaptive | 1.21 / 1.37 | 2.12 / 2.13 | 1.78 / 2.20 |
| Full clock | 1.41 | 2.38 | 2.81 |
| Damaging − adaptive, strict | 1.03 (p 0.83) | 1.39 (p 0.27) | 0.99 (p 0.98) |
| Damaging − adaptive, FDR-only | 0.81 (p 0.05) | 1.09 (p 0.79) | 0.70 (p 0.19) |

Both classes rise with Braak and there is no consistent difference between them. Where there is
a trend, the adaptive gap tracks Braak more, which is compatible with adaptive genes responding
to pathology and equally with both sets reading the same disease-related expression shift.

## 3. Set clocks against the full clock v6

Same single-clock models as sections 1 and 2; z = estimate / standard error.

| Analysis | Full clock (MAE 4.85) | FDR-only damaging (228 genes, MAE 6.98) | FDR-only adaptive (223, MAE 6.99) | Strict damaging (62, MAE 8.30) | Strict adaptive (52, MAE 8.16) |
|---|---|---|---|---|---|
| ROSMAP diagnosis given pathology | 1.40, z 5.3 | 1.44, z 5.8 | 1.26, z 3.7 | 1.27, z 4.0 | 1.14, z 2.2 |
| ROSMAP MMSE given pathology (points) | −1.44, z −5.9 | −1.41, z −5.9 | −1.02, z −4.2 | −1.19, z −5.0 | −0.42, z −1.8 |
| MSBB CDR given pathology | 2.00, z 5.3 | 1.47, z 3.1 | 1.57, z 3.6 | 1.36, z 2.7 | 1.28, z 2.2 |
| ROSMAP Braak | 1.41, z 5.7 | 1.21, z 3.3 | 1.37, z 5.4 | 1.09, z 1.5 | 1.08, z 1.3 |
| MSBB Braak | 2.38, z 5.6 | 2.12, z 5.4 | 2.13, z 5.2 | 1.67, z 3.9 | 1.46, z 3.0 |
| Mayo Braak | 2.81, z 7.3 | 1.78, z 4.4 | 2.20, z 5.6 | 1.64, z 3.4 | 1.60, z 3.6 |

- **ROSMAP cognition:** the FDR-only damaging clock matches the full clock (z 5.8 vs 5.3; MMSE
  −5.9 vs −5.9) although it is about 2 years less accurate, and the adaptive clock is weaker.
  This is the pattern Ying 2024 reports for DamAge against more accurate clocks.
- **Everywhere else the full clock is stronger** (MSBB cognition, Braak in the three cohorts).
- **Unlike Ying's AdaptAge, the adaptive clock is never protective.**
- The lenient "causal" clock (both classes, 309 genes) exceeds the full clock in ROSMAP cognition
  (diagnosis z 6.4, MMSE z −7.0). It has not been compared with random sets of that size.
- Section 6 shows why this table is not evidence for the classes: random age-trending sets of the
  same size give the same associations.

## 4. Validation of the two halves of the label

**Age trend.** Slopes re-estimated without BrainSeq phase II (which is in the training controls)
and compared with the slopes in it alone: same sign for 89.0% of the up calls and 92.6% of the
down calls; 88–94% in the damaging / adaptive sets. External check in BrainSeq phase I (22
individuals, held out of training): 73.5% / 75.9%, and 94–95% among genes nominally significant
there.

**MR sign on held-out outcomes.** Label sign of a gene against its MR estimate (same instrument)
on outcome groups that did not contribute to the label; chance is 50%; intervals by locus.

| Genes | Strict | Lenient | FDR-only |
|---|---|---|---|
| All genes with evidence (519 / 1,450 / 2,120) | 52.5% (50.7–54.2) | 52.9% (51.8–54.1) | 52.9% (51.8–53.9) |
| Genes in the damaging / adaptive sets (114 / 309 / 451) | 49.5% (46.3–52.7) | 52.9% (51.0–54.8) | 52.9% (51.2–54.7) |

By held-out group (FDR-only, all genes): intelligence 59.7%, stroke 56.3%, ageing 55.0%, brain
MRI 52.2%, AD 47.9%, PD 45.7%. Of the 114 strict genes, 101 rest on one outcome. The label of a
strict gene is specific to the outcome that supported it; it is not a general "worse ageing"
direction.

## 5. Clocks per outcome family

Because the pooled sign does not generalise, the label was redefined within three outcome
families: general ageing (kept for comparability with Ying 2024, not brain-specific), cognition
(intelligence, cognitive decline) and brain structure (BIG40 traits and the MRI brain age gap).
Genes with evidence in two families (102, FDR-only) have the same class in 51 and the opposite
class in 51.

| Set (genes, MAE in years) | Pooled | Ageing | Cognition | Brain |
|---|---|---|---|---|
| Strict damaging | 62, 8.30 | 29, 8.67 | 10, 9.78 | 13, 10.16 |
| Strict adaptive | 52, 8.16 | 15, 9.43 | 12, 9.55 | 17, 9.59 |
| FDR-only damaging | 228, 6.98 | 121, 7.33 | 103, 8.23 | 48, 8.79 |
| FDR-only adaptive | 223, 6.99 | 93, 7.53 | 113, 7.62 | 61, 8.33 |

- No family gives a protective adaptive clock.
- Cognition given pathology, damaging − adaptive: the ROSMAP signal of the pooled strict set
  comes from the general-ageing family (1.49, p 9e-4), not from the brain or cognition families.
- Braak, damaging − adaptive: cognition family, strict, damaging higher in the three cohorts
  (1.30 / 1.81 / 1.78), but its FDR-only sets go the other way.
- Differences that flip between the strict and FDR-only sets of one family are not robust.

## 6. Random-gene null

Design: random pairs of pseudo-damaging and pseudo-adaptive sets, drawn from instrumented
age-trending genes without any FDR hit and matched gene by gene to the real sets on direction
and on the number of CV folds in which the trend is called. Clocks, gaps and phenotype models
are fitted with the same code as the real sets (real sets refitted this way differ from the
original clocks by less than 2e-6 years). Empirical p values.

**Strict sets, 200 pairs per target.**

- Single clocks: real values inside the null, most below its mean (ROSMAP diagnosis, pooled
  strict damaging: 0.24 log odds vs 0.20 ± 0.07 for random sets). Accuracy also inside the null
  (damaging MAE 8.30 vs 8.24 ± 0.27).
- Damaging − adaptive:

| Target, analysis | Real | Null (mean ± SD) | z | Two-sided p |
|---|---|---|---|---|
| Pooled strict, ROSMAP diagnosis | 0.27 | 0.02 ± 0.19 | 1.30 | 0.21 |
| Pooled strict, ROSMAP MMSE (points) | −1.77 | −0.14 ± 0.87 | −1.87 | 0.07 |
| Ageing strict, ROSMAP diagnosis | 0.40 | 0.02 ± 0.22 | 1.75 | 0.09 |
| Cognition strict, Braak, 3 cohorts combined | 0.34 | −0.02 ± 0.22 | 1.67 | 0.08 (one-sided 0.04) |
| Ageing strict, cognition, 2 cohorts combined | 0.38 | 0.05 ± 0.21 | 1.62 | 0.13 |

- The spread between two random sets is about 1.5 times the model standard error, so the nominal
  p values of sections 1 and 5 overstated the evidence.
- Combining cohorts barely helps: the same gene sets are used in every cohort, so the cohorts'
  estimates are correlated across replicates (0.26–0.57) and agreement between cohorts is not
  independent confirmation.

**Pre-specified test, Ying-weighted sets, 400 pairs** (plan written in `STATUS.md` before the
run). Hypothesis, one-sided: the damaging gap tracks the phenotype more than the adaptive gap.
Primary set: cognition family, all FDR < 0.05 genes, elastic-net penalty from the causality score
as in Ying 2024; second set: brain structure + cognition. τ from the grid 0 to 2 by Ying's rule
(largest effect among the τ that cost at most 5% accuracy), repeated inside every replicate.
Threshold 0.025 for the primary set.

| Set | Braak (3 cohorts) | Cognition given pathology (2 cohorts) |
|---|---|---|
| Cognition, weighted (primary) | z −0.61, p 0.72 | z −0.31, p 0.64 |
| Brain + cognition, weighted | z −0.79, p 0.81 | z 0.05, p 0.53 |

Not supported. τ between 0 and 1 changes the difference by less than 0.01; τ = 2 is not
admissible. Single weighted clocks are inside the null as well.

## 7. Reading

- Ying 2024 validated DamAge and AdaptAge by comparing them with other clocks. That comparison
  does not separate "these sites are causal" from "these sites change with age", because any
  clock of age-associated features is compared. On that comparison our damaging clock does well
  in ROSMAP (section 3); with the random-gene null added, the result is explained by the age
  trend alone.
- The classes differ from Ying's in one more respect: the adaptive clock is associated with
  worse outcomes in every analysis, never with better ones.
- The weak link is the MR direction (section 4), not the number of genes: the weighted sets have
  about 100 to 230 genes per class and are as null as the strict ones.
- Power limits: 1,125 ROSMAP and 309 MSBB individuals with cognition; set clocks with 7 to 10
  years of error; one eQTL instrument per gene.

## 8. Not done

- Interventions and exposures (LINCS; reprogramming and other external expression datasets), the
  part of Ying's validation that showed opposite directions for the two clocks.
- Genetically predicted damaging / adaptive scores (phase 3).
- Label shuffle by locus within the supported genes; tier-A-only sets; random null for the
  lenient sets.
- The strict-set null summaries were produced with the first version of the collection scripts;
  the numbers above are from those summaries.
