# Reports

Dated write-ups of analyses, runs and conclusions. The current overall state is in
[`../STATUS.md`](../STATUS.md).

Rules: one file per analysis, named `YYYY-MM-DD_<topic>.md`; aggregate numbers only (no individual
or specimen IDs, which are controlled access); say which code commit and which `results/` folder
the numbers come from.

| Date | Report | Summary |
|---|---|---|
| 2026-11-17 | [Clock cross-fitting v2 (all genes)](2026-11-17_clock_cv_v2_all_genes.md) | OOF MAE 4.5 y, r 0.88 on controls; cases older in all AMP-AD/LBP cohorts; NABEC and 90+ lack gaps → v3 needed |
| 2026-12-16 | [Aim 5 inputs: outcomes, LD reference, age-trend arm, deconvolution](2026-12-16_aim5_inputs_age_trend_deconvolution.md) | Gap df 4 confirmed; PD / intelligence rerun; age trends: 3,135 up / 3,370 down (fold 0), no direction flips across folds; granular regions chosen; BayesPrism proportions for 9,461 samples (plausible by region, low inh/OPC, high vascular) |
| 2026-12-20 | [Clock v5, full MR run, classification outcomes, test damaging / adaptive clocks](2026-12-20_clock_v5_full_mr_test_clocks.md) | v5 (no spinal cord): MAE 4.73 vs 4.71, gaps r 0.965, calls Jaccard 0.83; full MR 16 eQTL sets × 30 outcomes, 0 primary control failures, 0 / 94 region sign conflicts without cerebellum; classification pools ageing + brain + AD / PD / LBD (67 damaging / 59 adaptive strict); Ying-style test clocks ~210 genes, OOF MAE ~7.1 y |
| 2026-12-20 | [Audit of code, results and plan](2026-12-20_audit_code_results.md) | No bug invalidates the numbers; 90+ gaps ~4 y lower (ROSMAP case − control 0.07 → 0.79 adjusted), 47 under-20 NABEC to exclude; gene sets hold 17q21 / 16p11.2 / MHC genes and shared-signal loci (126 genes in 101 loci); cell adjustment overlaps the SVs; keep lists still on v4 |
| 2026-12-22 | [Audit fixes, corrected controls and clock v6, locus tiers of the gene sets](2026-12-22_audit_fixes_clock_v6_locus_tiers.md) | Gap: adults only, 90+ level (top-coded controls −3.74 → 0), ROSMAP_4 out; control flag corrected (MSBB 25 → 78, GTEx 351 → 306 individuals) → clock v6 (MAE 4.80, r 0.905; 2,399 genotyped with a gap); v6 trends 2,436 up / 2,406 down; strict sets 62 damaging / 52 adaptive; locus tiers (strict: 87 A, 10 B, 17 C), no pruning; MHC / 17q21.31 / APOE mask does not change test-clock accuracy; validation plan (label shuffle by locus, random-gene baseline, resilience) |
| 2026-12-23 | [Validation of the damaging / adaptive classes](2026-12-23_validation_damaging_adaptive_classes.md) | Age trends replicate (89–93% leave-one-cohort-out; 74–76% BrainSeq pI); MR sign on held-out outcomes 52.5–52.9%, strict-set genes 49.5%; every gap goes with worse cognition and higher Braak, adaptive never protective; FDR-only damaging clock matches the full clock on ROSMAP cognition (z 5.8 vs 5.3), full clock stronger elsewhere; against matched random age-trending sets nothing is outside the null (best: cognition strict, Braak, one-sided 0.04); pre-specified Ying-weighted test negative (p 0.72 / 0.64) |
