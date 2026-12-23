# Resilience analysis

Test of the damaging / adaptive classes that conditions on disease burden: **among individuals with
the same neuropathology, is a higher damaging gap associated with worse cognition, and a higher
adaptive gap with better cognition?**

Why this test: the classes combine the MR sign (effect of a lifelong expression level on outcome
risk) with the age trend in healthy adults. Comparing cases with controls in tissue reads the label
through expression changes that are mostly a consequence of disease. Cognition given pathology is
closer to what "adaptive" claims (see `STATUS.md`, aim 5, "To do: validation of the damaging /
adaptive classes").

## Inputs

| Input | From |
|---|---|
| Test clocks per gene set, `<root>/<pool>_<class>/rep1/fold{0..5}/` | `scripts/mr/06a_feature_sets.R`, `06b_test_clocks.sh` |
| Full clock gaps, `results/clock_cv_v6/individual_gaps.csv` | `scripts/clock_cv/` |
| Braak, CERAD, CDR | `results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv` |
| ROSMAP cognition (`cogdx`, `cts_mmse30_lv`, `educ`) | `data/metadata/AMP_AD/ROSMAP/ROSMAP_clinical.csv` (not in the merged metadata) |

Only ROSMAP and MSBB have cognition. Mayo has Braak and Thal but no cognition; LBP, GTEx, NABEC and
BrainSeq have neither.

## Run

From the project root. Everything takes about a minute per root, so the login node is fine; the
launcher also works with `sbatch`.

```bash
# gaps of the test clocks (01) + resilience models (02) + Braak association (03),
# output in results/resilience/<root name>/
bash scripts/resilience_analysis/run_resilience.sh results/mr/full/clock_test_v6

# as a job, e.g. waiting for the test clocks of a new root
mkdir -p logs/resilience
sbatch --dependency=afterok:<06b job id> scripts/resilience_analysis/run_resilience.sh <root>
```

The steps can be run separately:

```bash
bash scripts/resilience_analysis/01_clock_gaps.sh results/mr/full/clock_test_v6     # FORCE=1 to redo
Rscript scripts/resilience_analysis/02_resilience.R --root results/mr/full/clock_test_v6 \
        --out results/resilience/clock_test_v6                                       # env r-4.3.1
Rscript scripts/resilience_analysis/03_braak_association.R --root results/mr/full/clock_test_v6 \
        --out results/resilience/clock_test_v6
```

Runs done (2026-12-22):

| Root | Gene sets | Output |
|---|---|---|
| `results/mr/full/clock_test_v6` | v6 sets, all pooled outcomes (primary) | `results/resilience/clock_test_v6/` |
| `results/mr/full/clock_test_v6_masked` | MHC, 17q21.31 and APOE region masked | `results/resilience/clock_test_v6_masked/` |
| `results/mr/full/clock_test_v6_noNDD` | sets built without the AD, PD and LBD outcomes (no circularity with the disease) | `results/resilience/clock_test_v6_noNDD/` |

The `noNDD` root was built with:

```bash
N=results/mr/full/clock_test_v6_noNDD
Rscript scripts/mr/06a_feature_sets.R --out $N/features \
        --exclude_outcomes als,stroke_any,stroke_is,stroke_svs,ieaa,eeaa,brainage_gm,brainage_wm,ad,pd,lbd   # env mr
export FEAT_DIR=$N/features OUT_BASE=$N
j=$(sbatch --parsable --array=0-53 scripts/mr/06b_test_clocks.sh)
sbatch --dependency=afterok:$j scripts/resilience_analysis/run_resilience.sh $N
```

(the masked root: `scripts/mr/README.md`, step 6).

## What the scripts do

**`01_clock_gaps.sh <root>`.** For every `<pool>_<class>` clock under the root, runs
`scripts/clock_cv/03_collect_gaps.R` with the settings of the full clock v6: adults only, 90+ level,
spline df 4, cerebellum / spinal cord and batch ROSMAP_4 left out, clock v6 folds. Cases are always
predicted out of sample (the clocks train on controls only); controls by the fold model that did not
see them. Each fold's gene set comes from that fold's own age-trend calls. Output
`<root>/<pool>_<class>/gaps/{sample_gaps,individual_gaps}.csv` and `gaps.log`.

**`02_resilience.R`.** Individual-level models, one row per individual.

- Gap: `gap_blup` of each clock (`--gap` to change), z-scored within the analysis sample. Clocks:
  damaging, adaptive, causal (both sets together) and the full clock.
- Outcomes:
  - ROSMAP: final clinical diagnosis `cogdx` in three ordered levels (no impairment < MCI < AD
    dementia; `cogdx` 6, other dementia, left out), proportional-odds logistic regression;
    last-visit MMSE, linear regression (secondary: the last visit can be years before death).
  - MSBB: CDR (0 to 5, seven ordered levels), proportional-odds logistic regression.
- Covariates: age at death (top-coded ages set to the floor, with a 90+ indicator), sex, and
  education in ROSMAP (MSBB has none in the corrected metadata).
- Pathology adjustment: Braak stage and CERAD, both as factors. Every model is fitted with it
  (**the resilience test**) and without it (total association). ROSMAP is also fitted within Braak
  3–4, the stratum where cognition varies most at a given pathology.
- Models: `single` (one clock per model) and `joint` (damaging and adaptive gaps together, with
  the Wald test of their difference).
- Reading the output: ordinal models give the odds ratio per SD of gap for a worse cognitive
  category (OR > 1 = worse cognition); the MMSE model gives points per SD (negative = worse).

**`03_braak_association.R`.** Not a resilience test (no cognition): among individuals of the same
chronological age, do the gaps differ with Braak stage? Ordinal model `Braak ~ gap + age at death +
90+ indicator + sex` in ROSMAP, MSBB and Mayo (Mayo has half stages, and its non-controls include
PSP and pathological ageing), in non-controls (primary: clock controls have Braak ≤ 3 by
definition) and in all individuals; `single` and `joint` models as in 02. OR > 1 = higher Braak
stage per SD of gap.

Outputs in `results/resilience/<root name>/`:

| File | Content |
|---|---|
| `summary.txt` | every model, formatted; read this first |
| `resilience_results.tsv` | every model: cohort, outcome, stratum, adjustment, pool, model, term, n, estimate, SE, OR and 95% CI, p |
| `braak_summary.txt`, `braak_results.tsv` | Braak association (03) |
| `gap_correlations.tsv` | correlation between the damaging, adaptive and full-clock gaps |
| `analysis_data.tsv` | individual-level table used (controlled access: stays in `results/`) |
| `run_info.txt` | date, root, md5 of inputs and code |

## Limits

- P values are nominal Wald tests. There is no null from label shuffles or random gene sets yet, so
  a difference between the damaging and adaptive clocks is not calibrated against random splits of
  the same genes, and the many models are not corrected for multiple testing.
- The clocks differ in accuracy (full clock MAE 4.9 y; strict sets about 8.2 y; FDR-only about
  7.0 y), which by itself changes how strongly a gap associates with anything. Compare the damaging
  and adaptive clocks of one pool (similar size and accuracy), not a set against the full clock.
- The damaging and adaptive gaps are correlated (r 0.45 to 0.7), so the joint model separates them
  with limited precision.
- A gap in a case can reflect cell loss and gliosis not captured by Braak / CERAD, so "worse
  cognition at the same pathology" is not necessarily a causal effect of those genes.
- ROSMAP dominates (about 1,130 individuals; MSBB 309), and the two cohorts use different cognitive
  measures, so MSBB is a replication in direction, not in scale.
