# Aim 5: age-trend arm

Per-gene age trends in the clock's training controls: the "age" half of the damaging / adaptive
classification (design and decisions: STATUS.md, "Age-trend arm: design"). Environment: `r-4.3.1`
(the clock's), run from the project root.

| Script | What |
|---|---|
| `01_age_trend.R` / `.sh` | one fold (or fold 0 = all controls): rebuilds the clock input from `clock.rds`, fits per gene the spline / linear / null mixed models (granular and / or nested random effects), Mann–Kendall per age segment, spline shape |
| `pilot_compare.R` | granular vs nested comparison on the pilot output → `pilot_comparison.txt` |
| `01_age_trend_array.sh` | all genes, granular, every fold: array task 0 = rep 1 fold 0 (all controls), 1–15 = rep ⌈t/5⌉ fold ((t−1) mod 5)+1 |
| `02_age_trend_calls.R` | per-gene calls per fold (BH within fold): up / down / non_monotonic / no_trend; fold 0 = reported classification; stability over the 15 CV folds |

```bash
mkdir -p logs/age_trend
# pilot (2026-12-16): 1,000 random genes, rep 1 fold 1, both structures
sbatch scripts/age_trend/01_age_trend.sh --rep 1 --fold 1 --n_genes 1000 \
       --models granular,nested --out results/age_trend/pilot
conda activate r-4.3.1; Rscript scripts/age_trend/pilot_compare.R results/age_trend/pilot
```

Full run (granular chosen 2026-12-16 from the pilot):
```bash
sbatch --array=0-15 scripts/age_trend/01_age_trend_array.sh          # -> results/age_trend/granular/
conda activate r-4.3.1; Rscript scripts/age_trend/02_age_trend_calls.R --dir results/age_trend/granular
```
Calls (02): `no_trend` if the spline LRT BH-FDR ≥ 0.05; `non_monotonic` if significant but the linear
slope p ≥ 0.05, or Mann–Kendall significant with opposite signs below / above 50 y; otherwise `up` /
`down` by the linear slope. Outputs: `calls_by_fold.tsv.gz`, `calls_full.tsv.gz` (fold 0),
`calls_stability.tsv.gz`, `calls_summary.txt`. For the CV damaging / adaptive clocks, fold k uses only
fold k's calls (leakage rule).

Outputs per run (`--out`): `age_trend_rep<r>_fold<k>[_chunkNNN].tsv.gz` (one row per gene; columns
prefixed `g_` granular, `n_` nested: slope per 10 years + SE / t, spline LRT p (`p_age`),
nonlinearity p, BICs, singular / warning flags, variance components; `mk_*` Mann–Kendall overall and
below / above `--mk_break`; `g_nonmono_score`, `g_age_extremum`), `region_slopes_*.tsv.gz`
(granular per-region slopes), `run_info_*.txt`.
Cell-adjusted version: `--cell_props <csv>` (sample_id + one column per cell type), once the
deconvolution exists.
