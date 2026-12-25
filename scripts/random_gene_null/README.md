# Random-gene null of the damaging / adaptive clocks

**Question.** The damaging and adaptive clocks associate with cognition and with Braak stage, and in
some sets the damaging clock more than the adaptive one. Are those associations, and that
difference, larger than what clocks built from **random age-trending genes of the same size** give?
Any set of genes that change with age gives a clock, and a clock's gap tends to associate with
disease; the two sets of a pair also differ in size and accuracy, which by itself can produce a
difference. The null accounts for both.

## Run

From the project root, on the login node (it submits the heavy steps to SLURM):

```bash
bash scripts/random_gene_null/run_random_null.sh
# options: N=200 (replicates per target), OUT=results/random_gene_null,
#          TARGETS=scripts/random_gene_null/targets.tsv,
#          SKIP_SETS=1 (keep random_sets.tsv.gz), FORCE=1 (redo gaps / phenotypes after refitting)
```

Results: `results/random_gene_null/null_summary.txt` and `null_combined_summary.txt`.

Ying-weighted sets, with the weighting exponent τ tuned inside every replicate (the pre-specified
test of 2026-12-23, see `STATUS.md`):

```bash
OUT=results/random_gene_null_weighted N=400 CLASSES=damaging,adaptive \
TARGETS=scripts/random_gene_null/targets_weighted.tsv CLEAN=1 NTASK=80 \
    bash scripts/random_gene_null/run_random_null.sh
```

Causal clocks (both classes in one clock) of the three pooled sets, against random sets of the
same size (plan in `STATUS.md`, 2026-12-23):

```bash
OUT=results/random_gene_null_causal N=400 TAUS=0,0.3 CLASSES=damaging,adaptive,causal \
TARGETS=scripts/random_gene_null/targets_causal.tsv CLEAN=1 NTASK=80 \
    bash scripts/random_gene_null/run_random_null.sh
```

The same three pooled sets with a background further from any MR signal (`BG_MIN_FDR=0.3`, see
"Background" below; run of 2026-12-25, jobs in `results/random_gene_null_bgfdr03/jobs.txt`):

```bash
OUT=results/random_gene_null_bgfdr03 N=400 TAUS=0,0.3 BG_MIN_FDR=0.3 \
CLASSES=damaging,adaptive,causal MEM=200G CLEAN=1 NTASK=80 \
TARGETS=scripts/random_gene_null/targets_causal.tsv \
    bash scripts/random_gene_null/run_random_null.sh
```

It only differs from the causal-clock command in `OUT`, `BG_MIN_FDR` and `MEM`, so the two
summaries can be compared line by line (`null_combined_summary.txt` of each folder).
Result: the stricter background does not change the conclusions (damaging − adaptive on
cognition, strict sets: one-sided p 0.14 with the default background, 0.16 with 0.3; details in
`STATUS.md`).

Other options: `TAUS` (τ grid, default `0,0.1,0.3,0.5,1,2`), `CLASSES` (clocks per replicate),
`NTASK` (array tasks of step 3), `CLEAN=1` (delete a replicate's predictions and gaps once its
phenotype tables exist), `BG_MIN_FDR` (default 0.05; passed to `01_random_sets.R --bg_min_fdr`),
`MEM` (memory of each step 2 task, default 96G; with the three pooled sets and the causal clock,
fold 2 needs 200G).

| Step | Script | Where | Output |
|---|---|---|---|
| 1. Random sets | `01_random_sets.R` | login node, env `mr`, ~5 min | `random_sets.tsv.gz`, `random_sets_sizes.tsv` |
| 2. Clocks of every set | `02_fit_random_clocks.R` (`.sh`: array 1–5, one CV fold per task) | SLURM, ~2 min per fold | `<target>/b<b>/<pool>_<class>/rep1/fold<k>/predictions.csv`, `fits_fold<k>.tsv`, `check_real_fold<k>.tsv` |
| 3. Gaps and phenotype models per replicate | `03_null_phenotypes.sh` (array of 40) | SLURM, ~10 min | `<target>/b<b>/phenotypes/{resilience,braak}_results.tsv` |
| 4. Real against null | `04_collect_null.R` | SLURM, ~20 min (reads every prediction file) | `null_summary.txt`, `null_phenotypes.tsv`, `null_accuracy.tsv`, `null_replicates.tsv.gz` |
| 5. One test across cohorts | `05_combined_test.R` | same job, seconds | `null_combined_summary.txt`, `null_combined.tsv` |

Targets (name, test-clock root, pool, optional `weighted`):
- `targets.tsv`: the strict sets of the pooled classification and of the three outcome families
  (`scripts/family_clocks/`); penalty factors 1.
- `targets_causal.tsv`: the pooled strict, lenient and FDR-only (`ying`, weighted) sets, for the
  test of the causal clock. When the `causal` class is fitted, 04 and 05 report it next to the
  damaging and adaptive clocks; the summaries also give the full clock v6 in the same model
  (`full_clock`, a reference value: the full clock is the same in every replicate).
- `targets_weighted.tsv`: the Ying-weighted (`ying` pool) sets of the cognition family and of the
  merged brain structure + cognition family (`braincog` in `scripts/family_clocks/families.tsv`;
  its feature sets were built with `06a_feature_sets.R --include_outcomes` and `06d`, without
  fitting the 06b clocks).

## Method

**Random sets (01).** The real sets are a fixed gene list (genes with MR evidence) intersected with
each CV fold's up / down calls. The null mirrors that:

- Background: genes tested in the MR (instrumented; cerebellum eQTL sets and non-classification
  outcomes left out) without any FDR < 0.05 pair, i.e. age-trending genes without MR support.
  `--bg_min_fdr` (launcher: `BG_MIN_FDR`) sets the cut: a gene is in the background if its
  smallest FDR over all its exposure × outcome pairs is at least this value. The default 0.05
  is the definition above. A larger value keeps only genes further from any MR signal, to check
  that the null is not widened by background genes that are related to the phenotypes but miss
  the threshold. Numbers (2026-12-24): 13,129 instrumented genes, 4,539 of them age-trending,
  801 with a pair at FDR < 0.05, 3,738 in the default background. A gene has a median of 22
  pairs, so its smallest FDR is rarely close to 1 (median 0.29; 642 genes at ≥ 0.5, 5 at ≥ 0.8):
  0.3 is used (about half of the background), and values above about 0.5 leave too few genes
  to match the larger sets (01 stops with "Background too small").
- Each replicate draws a pseudo-damaging and a disjoint pseudo-adaptive gene list, matched gene by
  gene to the real lists on (a) the number of CV folds in which the gene is called up / down and
  (b) its direction. The set of a fold is the drawn list intersected with that fold's calls.
- So the random sets have the same total size, up / down mix and stability across folds as the
  real ones (per-fold sizes match on average), and each fold only uses its own calls (no leakage).
- Replicate 0 holds the real sets, which go through the same code as the random ones.
- Each drawn gene also takes the causality score (|z| × PP.H4) of the real gene it replaces, so a
  random set has the same score distribution, and therefore the same penalty factors, as the
  real set.

**Clocks (02).** The preprocessing of a fold (gene filter, log2, quantile normalisation, SVA) does
not depend on the feature set, so it is taken once from the full clock of that fold
(`results/clock_cv_v6/rep1/fold<k>/clock.rds`); each set is then fitted as
`scripts/clock_cv/02_run_fold.R --features` does (elastic net, same alpha grid, inner folds and
seed, `lambda.min`). Clocks per replicate: damaging, adaptive, and optionally both ("causal").
For weighted targets every τ of the grid is fitted, with the penalty factors of 06a
(`s = (max c + min c − c)^τ`, penalty `n s / Σs`; τ = 0 is unweighted). The accuracy of every
clock in held-out controls is stored in `fits_fold<k>.tsv`. Check: the
real sets refitted here against the clocks of `scripts/mr/06b_test_clocks.sh`
(`check_real_fold<k>.tsv`; differences in predicted age should be about 0).

**Gaps and phenotypes (03).** Exactly the scripts used for the real clocks
(`scripts/resilience_analysis/01_clock_gaps.sh`, `02_resilience.R`, `03_braak_association.R`), run
on each replicate folder.

**Comparison (04).** Per target, for the damaging clock, the adaptive clock and their difference
(joint model):

- accuracy in held-out controls (MAE, R²);
- cognition given pathology (ROSMAP final diagnosis and MMSE, MSBB CDR; adjusted for Braak + CERAD);
- Braak stage at the same age in non-controls (ROSMAP, MSBB, Mayo).

For each statistic: the real value, the mean, SD and central 95% of the random replicates,
`z = (real − null mean) / null SD`, `p_upper` (share of replicates ≥ real, with the +1 correction)
and the two-sided `p_two`. With 200 replicates the smallest p is 0.005 (two-sided 0.01).

**Combined test across cohorts (05).** `05_combined_test.R` (seconds; run by the launcher after 04,
or alone: `Rscript scripts/random_gene_null/05_combined_test.R`) → `null_combined_summary.txt`,
`null_combined.tsv`. The per-cohort tests are underpowered one by one, so the cohorts are combined
into one estimate (weights = 1 / null variance of each cohort), computed in the same way for the
real sets and for every random replicate. A replicate uses the same gene sets in all cohorts, so
the null of the combined estimate keeps the dependence between cohorts. Two combinations, fixed in
the script: Braak stage at the same age (ROSMAP + MSBB + Mayo) and cognition given pathology
(ROSMAP final diagnosis + MSBB CDR).

**τ for the weighted sets (05).** Ying 2024 chose τ as the largest value that kept validation
error acceptable and gave the best phenotype association. Choosing τ on the phenotype is only
valid if the null does the same, so the rule is applied inside every replicate:

- admissible τ: held-out MAE of the damaging and of the adaptive clock at most 5% above their MAE
  at τ = 0 (`--mae_tol`);
- statistic: the largest standardised combined difference (damaging − adaptive, z against the null
  of that τ) over the admissible τ;
- `p_upper_max`: share of random replicates whose own maximum is at least the real one
  (one-sided: damaging tracks the phenotype more than adaptive).

→ first table of `null_combined_summary.txt`, and `null_combined_tau.tsv`.

## Reading the summary

- **Single clocks** (damaging, adaptive): the null mean is not zero, because random age genes also
  associate with cognition and Braak. A real value inside the null range means the MR-supported
  genes carry no more signal than random age genes of that size.
- **Difference** (damaging − adaptive): the null is the difference between two random sets with the
  sizes of the real pair. It is centred near zero only if the two sizes give equally accurate
  clocks. A real difference outside the null range supports the label; inside, it does not.
- Phenotype estimates are on the log-odds scale per SD of gap (MMSE: points per SD).

## Limits

- The null answers "more than random age-trending genes without MR support". It does not test the
  label within the supported genes (that would be the label shuffle, not implemented).
- Background genes are instrumented but have weaker or no GWAS signal nearby; they are not matched
  on expression level or cell-type specificity.
- Many statistics per target; the empirical p values are not corrected for multiple testing. Only
  the tests named in advance in `STATUS.md` are confirmatory.
- Disk: about 2 GB of predictions under `results/random_gene_null/<target>/` (can be deleted once
  `null_replicates.tsv.gz` exists).
