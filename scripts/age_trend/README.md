# Aim 5: age-trend arm

Per-gene age trends in the clock's training controls: the "age" half of the damaging / adaptive
classification (design and decisions: STATUS.md, "Age-trend arm: design"). Environment: `r-4.3.1`
(the clock's), run from the project root.

| Script | What |
|---|---|
| `01_age_trend.R` / `.sh` | one fold (or fold 0 = all controls): rebuilds the clock input from `clock.rds`, fits per gene the spline / linear / null mixed models (granular and / or nested random effects), Mann–Kendall per age segment, spline shape |
| `pilot_compare.R` | granular vs nested comparison on the pilot output → `pilot_comparison.txt` |
| `01_age_trend_array.sh` | all genes, granular, every fold: array task 0 = rep 1 fold 0 (all controls), 1–15 = rep ⌈t/5⌉ fold ((t−1) mod 5)+1 |
| `02_age_trend_calls.R` | per-gene calls per fold (BH within fold): up / down / non_monotonic / unclear / no_trend; fold 0 = reported classification; stability over the 15 CV folds |
| `03_adjustment_celltypes.R` | cell type (Siletti frontal cortex profile) of the genes whose call changes with the cell adjustment → `adjustment_celltypes.txt`, `gene_celltype_profile.tsv.gz` (also gene symbols) |
| `05_within_cohort_shapes.R` | one fold: is each phase of the pooled curve seen within cohorts? Within-cohort slopes per phase, meta-analysed → `<dir>/within_cohort/shapes_rep<r>_fold<k>.tsv.gz` (per gene: `check_main` / `check_minor` = confirmed / confirmed_other_size / contradicted / inconclusive / no_data), `slopes_*.tsv.gz`, `summary_*.txt` |
| `05_within_cohort_array.sh` | 05 for every fold (array 0–15, same task → fold mapping as 01) |
| `06_final_calls.R` | final calls: 02 calls, with up / down genes whose main trend is contradicted within cohorts set to `cohort_driven` (excluded from the damaging / adaptive classification), per fold → `calls_final_{by_fold,full,stability}.tsv.gz`, `calls_final_summary.txt` |
| `run_within_cohort.sh` | submits 05 (array) and 06 (dependent job) for one directory |
| `07_region_trends.R` / `.sh` | per-region linear age trends without shrinkage for the up / down genes (joint model with fixed region slopes + heterogeneity LRT; separate per-region fits as a check); compares with 01's shrunk region slopes → `<dir>/region_trends/` |
| `04_plot_trends.R` | expression vs age of the top genes per call (partial residuals per individual, fitted spline + 95% band, loess) → `<dir>/plots/trends_<call>.{pdf,png}` |
| `run_pipeline.sh` | whole pipeline for one clock run (01 → 02 → 05 → 06 → 07 + 04, unadjusted and cell-adjusted, then 03) as dependent SLURM jobs |

```bash
mkdir -p logs/age_trend
# pilot (2026-12-16): 1,000 random genes, rep 1 fold 1, both structures
sbatch scripts/age_trend/01_age_trend.sh --rep 1 --fold 1 --n_genes 1000 \
       --models granular,nested --out results/age_trend/pilot
conda activate r-4.3.1; Rscript scripts/age_trend/pilot_compare.R results/age_trend/pilot
```

Full run (granular chosen 2026-12-16 from the pilot). **Current version: `_v2`** (2026-12-17; the
fits are identical to v1, plus the spline coefficients and their covariance `g_b*` / `g_v*` and
`spline_basis_rep<r>_fold<k>.rds`, which the shape rule needs):
```bash
sbatch --array=0-15 --export=ALL,OUT=results/age_trend/granular_v2 scripts/age_trend/01_age_trend_array.sh
sbatch --array=0-15 --export=ALL,OUT=results/age_trend/granular_cell_v2,CELL_PROPS=results/deconvolution/cell_props_covariates.csv \
       scripts/age_trend/01_age_trend_array.sh                                   # cell-adjusted (secondary)
conda activate r-4.3.1
for d in granular_v2 granular_cell_v2; do Rscript scripts/age_trend/02_age_trend_calls.R --dir results/age_trend/$d; done
Rscript scripts/age_trend/03_adjustment_celltypes.R
# within-cohort check (05, every fold) + final calls (06), as SLURM jobs (06 waits for the array):
bash scripts/age_trend/run_within_cohort.sh results/age_trend/granular_v2
CELL_PROPS=results/deconvolution/cell_props_covariates.csv \
       bash scripts/age_trend/run_within_cohort.sh results/age_trend/granular_cell_v2
sbatch -c 8 --mem=96G -t 1:00:00 -o logs/age_trend/trend_plots_%j.out --wrap "source ~/.bashrc; conda activate r-4.3.1; \
       Rscript scripts/age_trend/04_plot_trends.R --dir results/age_trend/granular_v2 \
       --old_calls results/age_trend/granular/calls_full.tsv.gz --n 12 --cores 8"
```
v1 (`granular/`, `granular_cell/`) has the same fits without the coefficients and the first rule's
calls; it can be deleted once v2 is accepted.

**Calls (02, shape rule, default since 2026-12-17).** `no_trend` if the spline LRT BH-FDR ≥ 0.05.
For significant genes, the fixed-effect spline curve and its derivative (with pointwise SEs from the
coefficient covariance) are evaluated over the core ages (5th–95th percentile of individuals,
25–87 y in fold 0):
- `up` / `down`: that direction has |z| ≥ 3 and a change ≥ 0.05 log2. The opposite phase must be
  absent (|z| < 2) or small (≤ 0.25 × the main change, e.g. a shallow early dip before a strong rise).
- `non_monotonic`: significantly rising at some age and falling at another (both |z| ≥ 3, both
  changes ≥ 0.05, neither ≤ 0.25 × the other). Turning age reported (`turn_age`).
- `unclear`: the rest. Used in neither direction.

Thresholds were chosen on fold stability. With no grey zone (z_weak = 3), 79 fold 0 up/down genes
flipped direction in some CV fold; with z_weak 2 and opp_ratio 0.25, none do.

**First rule** (`--rule slope_mk`, still available with `--tag`): non-monotonic if the linear slope
p ≥ 0.05 or Mann–Kendall gave opposite signs below / above 50 y. It was replaced because:
- most of its 1,179 calls were monotonic curves with a weak linear slope;
- the spline-shape score was inflated by wiggles at the young edge;
- the Mann–Kendall flag caught few genes.

Outputs: `calls_by_fold.tsv.gz`, `calls_full.tsv.gz` (fold 0), `calls_stability.tsv.gz`,
`calls_summary.txt`. For the CV damaging / adaptive clocks, fold k uses only fold k's calls (leakage
rule).

Outputs per run (`--out`): `age_trend_rep<r>_fold<k>[_chunkNNN].tsv.gz` (one row per gene; columns
prefixed `g_` granular, `n_` nested: slope per 10 years + SE / t, spline LRT p (`p_age`),
nonlinearity p, BICs, singular / warning flags, variance components; `mk_*` Mann–Kendall overall and
below / above `--mk_break`; `g_nonmono_score`, `g_age_extremum`; spline coefficients `g_b1..4` and
covariance `g_v11..g_v44`), `spline_basis_*.rds` (knots + individual age quantiles),
`region_slopes_*.tsv.gz` (granular per-region slopes), `run_info_*.txt`.
Cell-adjusted version: `--cell_props results/deconvolution/cell_props_covariates.csv`
(`CELL_PROPS=` in the array script).

**Within-cohort check (05, 2026-12-17).** Cohorts cover different ages, so a pooled curve can bend
where the cohort mix changes. Each gene's curve is split at its turning point when the minor phase
changes by ≥ 0.05 log2. Each phase is then re-estimated from within-cohort slopes only, which ignore
level differences between cohorts. Per cohort-phase: ≥ 20 individuals spanning ≥ 10 y; the slopes
are combined by inverse-variance meta-analysis and compared with the pooled phase slope.

Extra pages with `04_plot_trends.R --only_genes --genes <ids> --page <name>`:
`trends_{nonmono_within_confirmed,nonmono_within_contradicted,updown_within_contradicted}`.

**Final calls (06, decided 2026-12-17).** Up / down genes whose main trend is contradicted within
cohorts become `cohort_driven`: excluded from the damaging / adaptive classification. They are
mostly pseudogenes, snoRNAs and miRNA hosts. Every fold uses only its own 05 result (leakage rule).

**Primary run:** unadjusted; cell-adjusted is the sensitivity analysis, and the one to pair with
cell-type-specific eQTLs. **Current: clock v6** (corrected controls; `results/age_trend/clock_v6/granular` and
`.../granular_cell`, from `run_pipeline.sh`, 2026-12-21; used by `scripts/mr/06a_feature_sets.R`). The clock v5 run
(`results/age_trend/clock_v5/`, 2026-12-20) is kept.
`granular_v2` / `granular_cell_v2` are the same pipeline on clock v4 (kept; v4 vs v5 fold-0 calls:
Jaccard 0.83 for up and for down, no gene switches between up and down).

**Use `calls_final_*` downstream:** `calls_final_full.tsv.gz` (fold 0) for the reported
classification, `calls_final_by_fold.tsv.gz` for the CV clocks.

`nonmono_within` tells how far each non-monotonic call is confirmed within cohorts:
both_confirmed / contradicted / inconclusive / one_phase.

The first fold-0-only run of 05 (`<dir>/within_cohort_{shapes,slopes}.tsv.gz`,
`within_cohort_summary.txt`) is superseded by `within_cohort/*_rep1_fold0.*` and can be deleted.

**Per-region trends without shrinkage (07, 2026-12-20).** 01's `region_slopes_*` are fixed slope +
BLUP of the random slope `(1 + age_c | region)`: shrunk toward the pooled slope, most in small
regions, so they understate region differences. 07 refits the up / down genes of the final calls
(fold 0) on the same input:
- joint (primary): `y ~ region + region:age_c + sex + batch + (1 | individual)`, i.e. one fixed
  slope per region; the only change from the granular model is no shrinkage. Heterogeneity: LRT vs
  one common slope.
- separate (check): each region fitted on its own (covariate effects also region-specific).
- Regions with < 100 training samples are dropped (7 small regions, 105 samples).
- `--max_age 70`: all regions on the same age window (GTEx regions stop at 70), since slopes of
  curved genes otherwise differ partly because the age windows differ.

```bash
sbatch scripts/age_trend/07_region_trends.sh --dir results/age_trend/granular_v2
sbatch scripts/age_trend/07_region_trends.sh --dir results/age_trend/granular_v2 --max_age 70
```
Outputs in `<dir>/region_trends/`: `region_trends_<tag>.tsv.gz` (gene × region),
`region_het_<tag>.tsv.gz` (per gene), `summary_<tag>.txt`, `run_info_<tag>.txt`; tag
`rep1_fold0` or `rep1_fold0_maxage70`. Nothing in 01–06 is overwritten.

**Whole pipeline for a new clock run (`run_pipeline.sh`, 2026-12-20).** Submits 01 → 02 → 05 → 06 →
07 (all ages and ≤ 70) + 04 plots for the unadjusted and cell-adjusted versions, then 03, as
dependent SLURM jobs. Optional argument: a clock job id to wait for. Clock v6:
```bash
CLOCK_DIR=results/clock_cv_v6 OUT_BASE=results/age_trend/clock_v6 \
    bash scripts/age_trend/run_pipeline.sh <clock job id>
```
Outputs `results/age_trend/clock_v6/{granular,granular_cell}` (primary: `granular`). The v4 runs
(`granular_v2`, `granular_cell_v2`) and the v5 run (`clock_v5/`) are kept. **Script defaults point to v6 since
2026-12-22** (`--clock_dir results/clock_cv_v6`, `--dir results/age_trend/clock_v6/granular`, cell-adjusted
`.../clock_v6/granular_cell`); to rerun anything on an older clock, pass `--clock_dir` and the output directories
explicitly (v5: `results/clock_cv_v5`, `results/age_trend/clock_v5/...`; v4: `results/clock_cv_v4`, `_v2` directories). The commands above that name `granular_v2` are the record of the v4 runs.
