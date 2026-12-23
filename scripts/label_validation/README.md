# Label validation

Computational checks of the two halves of the damaging / adaptive label, with data already in the
project and without fitting clocks:

| Half of the label | Check | Script |
|---|---|---|
| MR sign (higher expression → worse ageing) | Is the sign the same on outcomes that did not contribute to the label? | `01_heldout_outcome_consistency.R` |
| Age trend (up / down in healthy adults) | Does the direction replicate in a cohort left out of the estimate? | `02_age_trend_replication.R` (+ `.sh`) |

The third check discussed (do lifespan-extending / rejuvenating interventions reverse damaging but
not adaptive age changes?) is planned with LINCS and is not here. See `STATUS.md`, aim 5, "To do:
validation of the damaging / adaptive classes".

## 1. MR sign on held-out outcomes

```bash
micromamba activate mr          # or conda r-4.3.1: data.table + argparser are enough
Rscript scripts/label_validation/01_heldout_outcome_consistency.R      # under a minute
```

Inputs: `results/mr/full/summary/main_results.tsv.gz` (30 outcomes × 16 eQTL sets; cerebellum sets
left out) and the fold-0 sets in `results/mr/full/clock_test_v6/features/gene_table.tsv`.
Output: `results/label_validation/heldout_outcomes/` (`heldout_summary.txt` first; `--out` to change).

Method, per pool (strict / lenient / ying, defined as in `scripts/mr/06a_feature_sets.R`):

- **Label sign** of a gene: the sign of its evidence pairs (genes with both signs are left out).
- **Discovery groups**: the outcome groups in which the gene has evidence. Outcomes of one group
  share their sample or are built from each other, so they never count as held-out for each other:

  | Group | Outcomes | UK Biobank participants |
  |---|---|---|
  | ageing | gip1, gip1adj, healthy_ageing, parental_lifespan, longevity90, healthspan, frailty, selfrated_health | yes |
  | brain_mri | brainage_gwm / gm / wm, the seven BIG40 traits | yes |
  | intelligence | intelligence | yes |
  | decline | cog_decline, phys_decline | yes |
  | ad, pd, stroke | one group each (stroke: three traits) | yes |
  | lbd, als, eaa | one group each (eaa: IEAA, EEAA) | no |

  The "UK Biobank" column is an assumption from the source papers, not checked against the cohort
  lists. Between groups that both include UK Biobank, sample overlap can add a small positive
  correlation of the estimates; the groups without it are also reported alone.
- **Held-out pairs**: the gene × every outcome of the other groups, including the outcomes not
  used for the classification (ALS, stroke, IEAA / EEAA, brain age GM / WM). The MR estimate is
  read from the eQTL set that gave the gene's strongest evidence pair (same instrument), whatever
  its significance.
- **Signed z** = label sign × (b / se). Concordant if positive. Without consistency: 50%
  concordant, mean 0.
- Genes are grouped in loci (lead SNPs < 1 Mb apart). The interval of the concordance is a locus
  bootstrap and the p value a t test of the locus means, because neighbouring genes share
  instruments.

What the test can and cannot show: with one instrument, the sign on a held-out outcome agrees with
the label when the SNP moves both outcomes in the "worse" direction. So the test asks whether the
label sign is a general property of the instrument across ageing-related outcomes, not noise of one
GWAS. It does not show that the gene (and not a neighbour) carries the effect.

Outputs:

| File | Content |
|---|---|
| `heldout_summary.txt` | tables per pool: by gene subset × held-out scope, and by held-out group |
| `heldout_summary.tsv`, `heldout_by_group.tsv` | the same as tables |
| `heldout_pairs.tsv.gz` | every held-out gene × outcome pair (label sign, z, signed z, locus, groups, class) |

## 2. Replication of the age trends in a left-out cohort

```bash
mkdir -p logs/label_validation
sbatch scripts/label_validation/02_age_trend_replication.sh        # 32 cores, about 10 min
# test on a few genes on the login node:
Rscript scripts/label_validation/02_age_trend_replication.R --n_genes 200 --cores 4 --out /tmp/test   # env r-4.3.1
```

Inputs: clock v6 fold 0 (`results/clock_cv_v6/rep1/fold0/clock.rds`, counts cache), the final calls
(`results/age_trend/clock_v6/granular/calls_final_full.tsv.gz`) and the fold-0 sets
(`gene_table.tsv`). Output: `results/label_validation/age_trend_replication/`
(`replication_summary.txt` first).

Why leave-one-cohort-out: BrainSeq phase II (DLPFC and hippocampus; 258 control individuals aged
20–84) is the natural replication cohort, but it is part of the clock's training controls
(`always_train` in `folds.csv`), so the published calls already used it. The script therefore
re-estimates each gene's slope without it and compares with the slope in it:

- **Discovery**: fold-0 training controls without the replication cohort,
  `expr ~ age_c + sex + batch + (1 | individual) + (1 + age_c | region)` (the linear model of
  `scripts/age_trend/01_age_trend.R`).
- **Replication**: the replication cohort alone, `expr ~ age_c + sex + region + (1 | individual)`.
- `age_c = (age − 50) / 10`; ML fits; Wald p values. Expression is the clock input of fold 0 (gene
  filter, log2, quantile normalisation, SVs projected out).

Reported (reference sign = sign of the discovery slope, so the comparison is independent):
(a) genes significant in the discovery (BH FDR < 0.05), up and down; (b) the clock v6 final calls;
(c) the damaging / adaptive sets. For each: share with the same sign in the replication cohort,
the same among genes nominally significant there, share replicated (same sign and p < 0.05), and
the correlation of the slopes.

Fully external cohort: BrainSeq phase I is held out of the clock's training (22 individuals, DLPFC).
For a cohort outside the training set the discovery is the whole training set:

```bash
sbatch scripts/label_validation/02_age_trend_replication.sh --replication brainSeq_pI \
       --out results/label_validation/age_trend_replication_brainSeq_pI
```

Limits:
- The preprocessing (quantile-normalisation target, SVs) was fitted with the replication cohort
  included; its ages were used to protect the age signal in the SVA, not for the trends. This is
  the remaining dependence between discovery and replication.
- The replication cohort is younger (median about 48, few individuals above 70) and has two
  regions, so trends that appear late in life or in other regions are not tested.
- `--replication` takes any substudy of the training controls (e.g. `GTEx`, `NABEC`); the
  discovery then loses that cohort's regions and ages.
