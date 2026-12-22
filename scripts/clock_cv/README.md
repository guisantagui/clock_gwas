# Brain clock cross-fitting (out-of-fold age gaps for the GWAS)

Retrains the brain transcriptomic clock so that every genotyped individual,
and every case, gets an age gap from a model that never saw that individual.

Inputs (from `scripts/parse_counts/parse_counts.R` and the HPC notebook):
- `results/counts_parsed/counts_merged.csv`: genes × samples, columns = `make.names(specimenID)`
- `results/counts_parsed/sample_metadata_merged.csv`: aligned sample metadata
- `results/counts_parsed/individual_metadata_merged_rnaseq_filt.csv`: `has_WGS` / `has_snpArray`
- `../brain_clock/data/LINCS/lincs_genes.txt`: gene universe (`--gene_universe all` uses every gene)
- `region_map.csv` (here): tissue label → harmonised region → `macro_region`; written by
  `make_region_map.R` (edit the tables there and rerun; it stops if the tissue → region part
  changes vs the existing file unless `--force`)

## Design
| role | who | in training | gets OOF gap |
|---|---|---|---|
| `always_train` | controls without genomics (BrainSeq pII, NABEC/ROSMAP/TBI w/o genotypes) | every fold | no |
| `cv` | genotyped individuals (cases + controls) and cases without genomics | when not in the held-out fold (controls only) | yes |
| `external` | `brainSeq_pI` (as in the paper) | never | averaged over fold models |

- Folds are grouped by individual and stratified by substudy × diagnosis × age bin.
  Pass `--related` (two columns of individualIDs, e.g. KING duplicates/1st degree)
  to force related donors into the same fold.
- Training labels: controls with a numeric age ≥ 20, not top-coded, RIN ≥ 6 (NA allowed: NABEC has no RIN).
  Top-coded (`90+`, `89+`), missing-age, under-20 and low-RIN samples are still predicted.
- Cerebellum is excluded by default (as in the paper). From v5 (2026-12-20) spinal cord is excluded
  too: `EXCLUDE_REGIONS=cerebellum,spinal_cord` (export it from the shell; `sbatch --export`
  splits values on commas). v5 run: `results/clock_cv_v5/run_info.txt`.
- **Current: v6** (2026-12-21, `results/clock_cv_v6/run_info.txt`): v5 settings on the corrected control definition
  (`diagn_4BrainClck` in the metadata regenerated 2026-12-21: MSBB controls on the corrected Braak / CERAD, GTEx
  cerebrovascular / schizophrenia / unknown donors no longer controls). Gaps (03): adults only (samples under
  `--min_train_age` dropped; `--keep_below_min_age`), 90+ level (top-coded controls in the residualisation fit with
  a 0/1 term; `--no_topcode_level`), and without batch ROSMAP_4 (`EXCLUDE_BATCHES=ROSMAP_4` → `--exclude_batches`).
- Inside each outer fold, everything is fit on the training controls and applied to the held-out
  samples one at a time, without their ages:
  1. gene filter (≥ 80 % zeros; mean count < 1 in every 5-year age bin)
  2. log2(counts + 1), quantile normalisation to the training reference
  3. `SmartSVA::smartsva.cpp` (as in the paper; `--sva_method sva` for sva::sva) on training (`mod = ~ age + region`, `mod0 = ~ region`, `n.sv` from `num.sv` leek, `--n_sv rmt` for EstDimRMT + 1, or a fixed number),
     then a per-sample SV projection, the `fast` branch of `fsva` without its batch re-scaling
     (see `sva_fit()` in `cv_utils.R`). `fsva(method = "exact")` needs one SVD of the full training matrix
     per held-out sample, which is not feasible here.
  4. elastic net (`glmnet`), alpha and lambda tuned by inner CV grouped by individual; inner folds
     reuse the outer fold's preprocessing.
- `--fold 0` trains the released clock on all eligible controls; `clock.rds` holds everything
  needed to apply it (genes, QN target, SVA projection, glmnet fit).
- `--features <tsv>` (added 2026-12-20; columns `gene`, optional `penalty`): preprocessing (filter,
  QN, SVA) still uses all genes, but the elastic net only sees these genes, with these glmnet
  penalty factors. Used for the damaging / adaptive test clocks (`scripts/mr/06b_test_clocks.sh`).
  Unlike `--gene_universe`, which restricts the genes before QN and SVA. `--cache_dir` reuses the
  counts cache of another run (default `<outdir>/cache`). Without these options the script
  behaves as before.

## Run
```bash
bash scripts/clock_cv/launch_cv.sh            # K=5, N_REP=3, PARALLEL=8 folds at a time, CORES=2 each
# as one SLURM job (how v4 / v5 / v6 were run; inputs and settings are env variables, see the header).
# v6 (v5: the same without EXCLUDE_BATCHES and with clock_cv_v5):
export EXCLUDE_REGIONS=cerebellum,spinal_cord EXCLUDE_BATCHES=ROSMAP_4
mkdir -p results/clock_cv_v6
sbatch --export=ALL,OUTDIR=results/clock_cv_v6 --job-name=clock_cv_v6 \
       --output=results/clock_cv_v6/clock_cv.out --error=results/clock_cv_v6/clock_cv.err \
       scripts/clock_cv/launch_cv.sh
```
or step by step:
```bash
Rscript scripts/clock_cv/01_make_folds.R --K 5 --n_rep 3
Rscript scripts/clock_cv/02_run_fold.R --rep 1 --fold 1 --cores 4   # repeat for every rep/fold, plus --fold 0
bash scripts/life_tables/get_us_life_tables.sh          # US life tables (CDC/NCHS) -> data/life_tables/
Rscript scripts/clock_cv/03_collect_gaps.R --life_table data/life_tables/us_life_tables_e89_e90.csv
```
Recompute only the gaps of an existing run (no refitting), into a separate folder:
```bash
sbatch --export=ALL,OUTDIR=results/clock_cv_v4,WRITE_DIR=results/clock_cv_v4/gaps_2026-12-16 \
       scripts/clock_cv/recompute_gaps.sh
```
Compare the gaps of two runs: `Rscript scripts/clock_cv/compare_gaps.R <old individual_gaps.csv> <new individual_gaps.csv>`.

For a quick check, add `--debug_n_genes 600 --debug_n_train 300 --n_sv 3 --outdir results/clock_cv_debug` to 02.

## Outputs (`results/clock_cv/` by default; runs: `results/clock_cv_v4/` (cerebellum excluded),
`results/clock_cv_v5/` (cerebellum + spinal cord excluded, 2026-12-20), `results/clock_cv_v6/` (v5 on the corrected
controls, current from 2026-12-21); each has
`run_info.txt` with the command, input md5s and (v4, v5) a `code/` snapshot, written by hand at submission:
`launch_cv.sh` does not write them)
- `folds.csv`, `folds_summary.txt`: fold assignment, counts by role/fold, 90+ among genotyped, genotyped N per region
- `rep<r>/fold<k>/`: `predictions.csv`, `coefficients.csv`, `tuning.csv`, `clock.rds`, `log.txt`
- `sample_gaps.csv`: OOF predicted age (mean over repeats), `gap_raw`, `gap_resid`
  (`predicted_age ~ ns(age, df) + substudy_batch + region + outer fold`, fit on OOF controls per repeat, then averaged over repeats; df chosen by BIC over 1–8, df 4 on v4),
  `gap_resid_ageonly`, and linear-age versions `gap_resid_lin`, `gap_resid_ageonly_lin`,
  `gap_ind_mean`, `gap_regional_dev` (sample gap − individual mean; individuals with ≥ 2 regions)
- `individual_gaps.csv`: four individual gaps: mean (`gap_mean`, `gap_mean_lin`) and BLUP from
  `gap ~ region + (1 | individual)` (`gap_blup`, `gap_blup_lin`; needs `lme4`), spline and linear
- `residualisation_spline_df.csv` (AIC / BIC per df), `gap_metric_correlations.csv` (the four gaps)
- `oof_performance_controls.csv`, `gap_by_substudy_diagnosis.csv`

Top-coded ages ("90+", "89+") get floor + e(floor) from the US life tables by sex, averaged over
2006–2019 (`--life_table_years`; 2020–2022 are lowered by COVID-19): 90+ = 94.81 (F) / 94.10 (M),
89+ = 94.18 / 93.41. Without `--life_table` (or `--topcode_age_female/male`) they get no gap. `age_topcoded` flags them
for the 90+ covariate and the sensitivity analysis.
