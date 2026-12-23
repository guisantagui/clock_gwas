# Audit fixes, corrected controls and clock v6, locus tiers of the gene sets (2026-12-21 / 22)

- **What:** work done after the [audit of 2026-12-20](2026-12-20_audit_code_results.md): fixes to
  the age gap, corrected control definition and clock v6, age trends and damaging / adaptive
  classification on v6, locus and tier annotation of the gene sets, masked sensitivity run, and
  the plan to validate the classes.
- **Runs:** HPC, 2026-12-21 (night) and 2026-12-22.
- **Code:** commit `38720f3`, plus uncommitted edits: `scripts/mr/06a_feature_sets.R`
  (`gene_table.tsv`, `--mask_regions`), new `scripts/mr/06d_locus_tiers.R`, `scripts/mr/README.md`,
  `STATUS.md`.
- **Outputs:**
  - `results/clock_cv_v6/` (clock, gaps, `run_info.txt`, `code/`)
  - `results/age_trend/clock_v6/{granular,granular_cell}/`
  - `results/mr/full/clock_test_v6/` and `results/mr/full/clock_test_v6_masked/`
  - `results/counts_parsed/`, `results/metadata_parsed/` (regenerated metadata; previous files in
    `results/metadata_backup_2026-12-21_before_msbb_gtex_fix/`)
  - `data/genotypes/` (sample map, keep lists; previous in `backup_2026-12-17_v4_gaps/`)
  - intermediate gap sets on clock v5: `results/clock_cv_v5/gaps_2026-12-20_adults/`,
    `gaps_2026-12-21_adults_tc90/`, `gaps_2026-12-21_adults_tc90_noROSMAP4/`
- Aggregate numbers only. "Stratum" = one cohort × region × disease combination.

## Summary

- **The clock's control set was wrong in two cohorts and is corrected.** MSBB controls had been
  defined on the uncorrected Braak / CERAD values, and GTEx donors with cerebrovascular disease
  or schizophrenia counted as controls. Clock v6 is retrained on the corrected controls and is
  now the current clock everywhere.
- **The age gap is fixed at both ends of the age range.** Under-20s are excluded (adults only),
  90+ individuals are residualised against 90+ controls, and the ROSMAP_4 batch is left out.
- **On v6 the strict gene sets are 62 damaging and 52 adaptive genes** (v5: 67 / 59). No gene
  changes class between v5 and v6.
- **Supported genes are not independent signals, but nothing is filtered.** Each gene now has a
  locus and a confidence tier: 87 of the 114 strict genes are tier A.
- **Masking MHC, the 17q21.31 inversion and the APOE region removes few genes and does not change
  the age prediction of the test clocks.** Its effect on disease associations is not tested yet.
- **Priority (user):** the gap GWAS is exploratory (about 2,400 genotyped individuals); the
  damaging / adaptive classification is the primary line.

## 1. Age gap fixes (audit finding 1)

All in `scripts/clock_cv/03_collect_gaps.R`; each has a flag restoring the old behaviour.

**Adults only.** Samples under 20 are dropped before the gaps are computed
(`--keep_below_min_age` keeps them). On v5 this removed 94 samples of 47 individuals, all NABEC
controls, all genotyped. Other individuals are unaffected (`gap_blup` r 0.9999).

**90+ level.** The clock saturates at old ages: top-coded controls are predicted at 86.8 y on
average, while the old method residualised them at an imputed age of about 94–95. Top-coded
controls now enter the residualisation fit with their age set to the top-coding floor (89 / 90)
and a 0/1 term (`--no_topcode_level` restores the old method). The imputed age is only used for
`gap_raw`.

| Mean residualised gap (clock v5, samples) | Old method | With the 90+ level |
|---|---|---|
| Controls, top-coded | −3.74 | 0.00 |
| Cases, top-coded | −2.38 | +1.44 |
| Cases, under 90 | +1.53 | +1.57 |

The between-individual SD of the gap dropped from 4.01 to 3.69 y, and the ROSMAP case − control
difference rose from 0.10 to 1.19 y (individual means).

**Structure left by the df-4 spline at ages 70–90.** Not a spline problem: more knots give the
same residuals and a worse BIC. It is cohort-specific age slopes (a cohort × age term improves
BIC by 46; NABEC deviates most). Decision: keep df 4 and use age terms within cohort downstream.
Not implemented yet.

**ROSMAP_4 left out** (`--exclude_batches`, `EXCLUDE_BATCHES` in `launch_cv.sh`). Its batch
offset rested on 12 control individuals (7 under 90 and 5 top-coded, about 5.7 y apart). Leaving
it out costs 234 samples but only 5 individuals (3 genotyped); all ROSMAP temporal cortex goes
with it. The alternative, merging it with ROSMAP_3 (same low RIN; same-individual difference
−0.8 y, SE 0.6), was not taken.

## 2. Corrected control definition and metadata

`diagn_4BrainClck` defines the clock controls (training and residualisation). It is stricter than
each cohort's diagnosis (Braak thresholds), so the two are not expected to agree fully. Two
errors were fixed upstream by the user:

| Cohort | Error | Control individuals before → after |
|---|---|---|
| MSBB | Controls defined before the August 2025 correction of Braak / CERAD was applied | 25 → 78 |
| GTEx | Cerebrovascular, schizophrenia and unknown donors flagged as controls | 351 → 306 |

The merged metadata were regenerated with the notebook steps and `parse_counts.R`. Only the
control flag changed in the sample metadata (738 samples); `counts_merged.csv` is byte-identical.

Things found while rerunning:
- The notebook reads the GTEx parsed metadata from `/work/...` (May version) and writes the
  NABEC / BrainSeq metadata there, while `parse_counts.R` reads scratch. The GTEx path was
  pointed to the regenerated files in an exported copy; the NABEC / BrainSeq files were copied
  to scratch by hand. The scripts still disagree.
- `parse_counts.R` had been failing at its last merge since 2026-12-08 (the individual file was
  from 2026-12-02). It now rounds `age_sampling` of BrainSeq before deduplicating (41 duplicated
  individuals otherwise).
- The individual metadata no longer carries `used_in_clock_training` (old published clock, not
  needed). The `_not_train` block of `parse_counts.R` was not run and its two files are stale.

## 3. Clock v6

v5 settings (cerebellum and spinal cord excluded, 5 folds × 3 repeats) on the corrected controls,
with new folds; gaps with the three fixes of section 1. Job 16961599, 49 min.

| | v5 | v6 |
|---|---|---|
| Held-out controls: MAE (y) / r | 4.73 / 0.899 (n 2,978) | 4.80 / 0.905 (n 2,831) |
| Training set (final model) | | 2,886 samples, 961 control individuals |
| Individuals with a gap / genotyped | | 2,745 / 2,399 |
| Spline df (BIC) | 4 | 4 |
| 90+ term | | −0.84 y (SE 0.61; 152 control samples, 61 individuals) |

Mean case gap by cohort (individual means; controls within 0.2 y of zero everywhere): ROSMAP
1.17, MSBB 2.85, Mayo 3.33, LBP 2.44, GTEx 0.67 y. Top-coded and under-90 cases: +1.82 and
+1.57 y. `gap_blup` correlates 0.94 with the v5 gaps computed with the same gap settings.

## 4. Age trends on v6

`run_pipeline.sh` on v6, all jobs completed. Final model, unadjusted:

| Call | v5 | v6 |
|---|---|---|
| Up | 2,725 | 2,436 |
| Down | 2,868 | 2,406 |
| No trend | 18,276 | 19,474 |
| Cohort-driven | 517 | 386 |

- Of the 5,593 v5 up / down genes, 4,070 keep their call, none changes direction, and 767 genes
  are newly up or down.
- The median up / down gene gets the same call in 93% of the cross-validation folds (v5: 80–87%).
- Cell-adjusted: 2,305 up, 1,880 down, 808 cohort-driven.

## 5. Classification and test clocks on v6

The MR (steps 1–5) does not depend on the clock and was not rerun. `06a`–`06c` now default to v6
and write to `results/mr/full/clock_test_v6/` (the v5 run stays in `clock_test/`).

| Set (final model) | Damaging v5 → v6 | Adaptive v5 → v6 | Excluded for mixed MR signs (v6) |
|---|---|---|---|
| Strict (FDR < 0.05, PP.H4 ≥ 0.8) | 67 → 62 | 59 → 52 | 2 |
| Lenient (FDR < 0.05, PP.H4 > PP.H3) | 183 → 158 | 168 → 151 | 19 |
| FDR only | 263 → 228 | 241 → 223 | 53 |

Strict set: 57 damaging and 43 adaptive genes shared with v5; no gene changes class in any set.

Test clocks, held-out controls aged 20 or more (n 2,933; `06c` now applies this age limit, so the
v5 summary is not exactly comparable):

| Clock | Genes | MAE (y) | r |
|---|---|---|---|
| Full clock | all | 4.85 | 0.901 |
| Strict damaging / adaptive | 62 / 52 | 8.30 / 8.16 | 0.672 / 0.709 |
| Lenient damaging / adaptive | 158 / 151 | 7.53 / 7.36 | 0.740 / 0.770 |
| FDR-only damaging / adaptive | 228 / 223 | 6.98 / 6.99 | 0.790 / 0.796 |

Damaging and adaptive clocks predict age about equally well, and accuracy follows the number of
genes.

## 6. Sample map and defaults

- Sample map and keep lists rebuilt on the v6 gaps: AMP-AD 1,468 → 1,465, GTEx 388 → 378, LBP 405,
  NABEC 214 → 167. `genotyped_individuals.txt` is unchanged (2,495).
- Defaults switched from v5 to v6 in `scripts/age_trend/*`, `scripts/mr/06a`–`06c` and
  `scripts/genotypes/make_sample_map.R`; READMEs updated.

## 7. Gene sets are not independent signals (audit finding 2)

**The problem.** The Wald ratio is computed at one SNP. The SNP's effect on each gene's expression
is real, but its effect on the outcome may run through only one of the genes it regulates; a
co-regulated neighbour passes MR and colocalisation with the same SNP (bystander). The class of a
gene is the product of three signs (SNP → outcome, SNP → expression, age trend), so a
bystander's label is uninformative.

**Decision (user).** Do not prune to one gene per locus: several genes from one signal are
acceptable if the biology is real, the sets are small, and regularisation handles collinearity
in the clocks. What remains an issue is the label of bystanders. So: annotate, do not filter.

**Loci on v6** (final model; genes < 1 Mb apart):

| Set | Genes | Loci | Multi-gene loci (genes) | Loci with both classes (genes) |
|---|---|---|---|---|
| Strict | 114 | 94 | 12 (32) | 6 (18) |
| Lenient | 309 | 226 | 50 (133) | 31 (91) |
| FDR only | 451 | 293 | 82 (240) | 52 (174) |

How both classes arise in a locus:

| Route | Strict | FDR only |
|---|---|---|
| Same MR sign, opposite age trends | 3 | 26 |
| Opposite MR sign on a shared outcome | 1 | 15 |
| Opposite MR sign, different outcomes only | 2 | 11 |

Only the last route is compatible with one SNP having opposite effects on two harmful traits,
and it is not shown there. Example of the first: GPNMB (up, damaging) and NUP42 (down, adaptive),
both supported for PD with the same MR sign and one shared signal (r² 0.84).

**Tiers** (`06d_locus_tiers.R` → `features/locus_tiers.tsv`). Two genes share a signal when their
lead instrument SNPs have r² ≥ 0.2 in 1000 Genomes EUR.
- A: only supported gene of its locus, or a signal distinct from the other genes there.
- B: shares its signal with genes of the same class.
- C: shares its signal with a gene of the other class, or lies in MHC / 17q21.31 / APOE.

| Set | Tier A (damaging / adaptive) | Tier B | Tier C |
|---|---|---|---|
| Strict | 87 (49 / 38) | 10 (4 / 6) | 17 (9 / 8) |
| Lenient | 242 (132 / 110) | 26 (8 / 18) | 41 (18 / 23) |
| FDR only | 340 (181 / 159) | 31 (8 / 23) | 80 (39 / 41) |

- LD resolves 7 of the 32 strict genes in multi-gene loci (131 of 240 in the FDR-only set).
- GRN (positive control) is independent of the neighbouring 17q21.31 genes (r² 0.01): tier A.
- Strict tier C: HLA-E, ZSCAN26 (MHC); NMT1, DCAKD, PLEKHM1, KANSL1 (17q21.31); and 11 genes
  sharing a signal with the other class (GCC2 / LIMS1, LANCL1 / CPS1, NUP42 / GPNMB, and WDR38 /
  ARPC5L / SCAI / PPP6C / RABEPK on chr9).
- Tier A is not proof of causality: the true gene may not be an eQTL gene at all.

**Masked sensitivity run** (MHC 6:25–34 Mb, 17q21.31 17:45–47 Mb, APOE 19:43.6–45.1 Mb; gene
position or lead SNP inside):

| Set | Damaging unmasked → masked | Adaptive unmasked → masked | MAE damaging (y) | MAE adaptive (y) |
|---|---|---|---|---|
| Strict | 62 → 58 | 52 → 50 | 8.30 → 8.30 | 8.16 → 8.19 |
| Lenient | 158 → 154 | 151 → 144 | 7.53 → 7.48 | 7.36 → 7.41 |
| FDR only | 228 → 215 | 223 → 209 | 6.98 → 7.19 | 6.99 → 7.07 |

The masked genes are not needed to predict age. Whether they change disease, stage or region
associations is untested: the damaging and adaptive clocks have not been applied to cases yet.

## 8. How to validate the classes (discussion, nothing run)

- **No directional prediction.** "Disease pushes the damaging clock more than the adaptive one"
  is not assumed: disease also changes compensatory mechanisms, and expression in diseased tissue
  is mostly a consequence of disease.
- **Underlying assumption, stated as a limitation.** The label assumes that the effect of a
  lifelong expression level on an outcome tells whether the change of that gene with age is
  harmful. The relationship between expression and phenotype is probably not the same as between
  expression and age. Shared with Ying 2024; not testable with these data.
- **Two nulls for two questions:**
  - random sets of age-trending genes (same size and up / down mix, instrumented, without MR
    support): does the MR step add anything?
  - the same supported genes with labels shuffled by locus: is the split arbitrary?
- **Heterogeneity across diseases and regions.** Each stratum gets its own null from the random
  sets, so effects are on one scale. One summary statistic, fixed in advance, is computed in the
  same way for the real sets and every random set; its empirical null accounts for strata
  sharing individuals and genes. Proposed summary for the label shuffle: squared difference
  between the two clocks' effects, averaged over the primary strata (two-sided).
- **Tests that fit the label's logic better than case vs control in tissue:** resilience
  (cognition given pathology), associations with pathology within controls, and genetically
  predicted damaging / adaptive scores (phase 3).
- **Power.** The strict clocks have an 8-year error; a null result would not show the split is
  meaningless.

## Open

1. Validation plan (section 8): check cognitive and pathology variables per cohort; confirm the
   primary strata; label-shuffle test; random-gene baseline. To-do list in `STATUS.md`.
2. Gene sets: independent-evidence lookup for tier B / C genes (burden tests, pQTL, Open Targets);
   tier-A-only analyses; gene-level multiple-testing correction; sets without AD / PD / LBD for
   disease tests.
3. Gap: age terms within cohort for the cohort-specific slopes above 70; KING / relatedness.
4. Path mismatch between the metadata notebook (`/work/...`) and `parse_counts.R` (scratch).
5. Audit findings 3 (cell adjustment) and 4 (genotype filtering) are untouched.
6. `recompute_gaps.sh` still needs `--exclude_regions` and `--exclude_batches` passed by hand;
   the deconvolution script reads the counts cache from the v4 folder (same counts).
