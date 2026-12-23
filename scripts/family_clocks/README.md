# Damaging / adaptive clocks per outcome family

The pooled classification (`scripts/mr/06a_feature_sets.R`) takes one MR sign per gene over 22
outcomes. That sign does not generalise across outcome families: on held-out outcomes the strict
set genes agree with their label 49.5% of the time, and genes with evidence in two families have
the same class in only half of the cases (`scripts/label_validation/`, `STATUS.md`). Here the sets
are built from **one family of outcomes at a time**, so a gene's label only says "the age-related
change of this gene goes in the direction that worsens this family".

## Families (`families.tsv`)

| Family | Outcomes |
|---|---|
| `ageing` | gip1, gip1adj, healthy_ageing, parental_lifespan, longevity90, healthspan, frailty, selfrated_health, phys_decline |
| `cognition` | intelligence, cog_decline |
| `brain` | brainage_gwm, big40_grey, big40_brain, big40_hippo_l / r, big40_vent_l / r, big40_wmh |

AD, PD and LBD are not run as clocks (too few genes). To add a family, add a line to
`families.tsv` (name, label, comma-separated outcome ids of `scripts/mr/outcomes.tsv`).

## Run

From the project root, on the login node (it submits the heavy steps to SLURM):

```bash
bash scripts/family_clocks/run_family_clocks.sh              # every family of families.tsv
bash scripts/family_clocks/run_family_clocks.sh ageing       # one family
```

Per family, with root `results/mr/full/clock_test_v6_fam_<family>/`:

| Step | Script | Output |
|---|---|---|
| Feature sets per CV fold (strict, lenient, FDR-only × damaging, adaptive, causal) | `scripts/mr/06a_feature_sets.R --include_outcomes <family outcomes>` | `<root>/features/` |
| Locus / tier annotation | `scripts/mr/06d_locus_tiers.R` | `<root>/features/locus_tiers.tsv` |
| Test clocks, 9 sets × 6 folds (array, same folds and preprocessing as clock v6) | `scripts/mr/06b_test_clocks.sh` | `<root>/<pool>_<class>/rep1/fold<k>/` |
| Accuracy in held-out controls | `scripts/mr/06c_test_clocks_summary.R` | `<root>/summary.txt` |
| Gaps of the clocks, cognition given pathology, Braak at the same age | `scripts/resilience_analysis/run_resilience.sh` | `results/resilience/clock_test_v6_fam_<family>/` |

and at the end, for all families next to the pooled sets:

```bash
Rscript scripts/family_clocks/collect_family_results.R      # submitted by the launcher; seconds
```

→ `results/family_clocks/family_summary.txt` (read this first), `family_accuracy.tsv`,
`family_phenotypes.tsv`.

Job ids of a run are written to `<root>/jobs.txt`. The 06a and 06d steps run on the login node (a
few seconds; env `mr`, which has plink); the SLURM steps use conda `r-4.3.1`. Env variables: `BASE`
(prefix of the roots), `OUT` (summary folder).

## Reading the summary

- **Accuracy**: genes offered to the elastic net at fold 0, and MAE / r of out-of-fold predictions
  in controls aged 20 or more (each fold uses its own age-trend calls). Accuracy mostly follows the
  number of genes; compare damaging with adaptive within a family and pool.
- **Phenotypes**, per SD of gap (methods and limits in `scripts/resilience_analysis/README.md`):
  - cognition given pathology: ROSMAP final clinical diagnosis and last-visit MMSE, MSBB CDR,
    adjusted for Braak and CERAD;
  - Braak stage at the same age in non-controls: ROSMAP, MSBB, Mayo.
  Ordinal models: OR > 1 = worse cognition / higher Braak. `single` = one clock per model; `joint
  damaging - adaptive` = difference between the two clocks in one model.
- Pools with a set too small to give a clock in every fold are skipped by the gap and phenotype
  steps (message in the logs; listed in the summary).

## Limits

- P values are nominal, and there are many models (families × pools × cohorts × outcomes). No null
  from random gene sets or label shuffles.
- The strict family sets are small (10 to 29 genes), so their clocks are imprecise.
- The families are not independent of the phenotypes in the same way: the `cognition` family is
  built from cognition GWAS and tested on cognition in ROSMAP / MSBB (a consistency check of the
  label, not an independent validation).
- Direction conventions of the brain-structure outcomes (e.g. larger volume = better) are
  assumptions of `scripts/mr/00_outcome_spec.R`.
