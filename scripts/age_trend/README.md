# Aim 5: age-trend arm

Per-gene age trends in the clock's training controls: the "age" half of the damaging / adaptive
classification (design and decisions: STATUS.md, "Age-trend arm: design"). Environment: `r-4.3.1`
(the clock's), run from the project root.

| Script | What |
|---|---|
| `01_age_trend.R` / `.sh` | one fold (or fold 0 = all controls): rebuilds the clock input from `clock.rds`, fits per gene the spline / linear / null mixed models (granular and / or nested random effects), Mann–Kendall per age segment, spline shape |
| `pilot_compare.R` | granular vs nested comparison on the pilot output → `pilot_comparison.txt` |

```bash
mkdir -p logs/age_trend
# pilot (2026-12-16): 1,000 random genes, rep 1 fold 1, both structures
sbatch scripts/age_trend/01_age_trend.sh --rep 1 --fold 1 --n_genes 1000 \
       --models granular,nested --out results/age_trend/pilot
conda activate r-4.3.1; Rscript scripts/age_trend/pilot_compare.R results/age_trend/pilot
```

Outputs per run (`--out`): `age_trend_rep<r>_fold<k>[_chunkNNN].tsv.gz` (one row per gene; columns
prefixed `g_` granular, `n_` nested: slope per 10 years + SE / t, spline LRT p (`p_age`),
nonlinearity p, BICs, singular / warning flags, variance components; `mk_*` Mann–Kendall overall and
below / above `--mk_break`; `g_nonmono_score`, `g_age_extremum`), `region_slopes_*.tsv.gz`
(granular per-region slopes), `run_info_*.txt`.
Cell-adjusted version: `--cell_props <csv>` (sample_id + one column per cell type), once the
deconvolution exists.
