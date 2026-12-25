# Project status: brain clock age-acceleration GWAS

_Last updated: 2026-12-22 (report: [2026-12-22](reports/2026-12-22_audit_fixes_clock_v6_locus_tiers.md); audit fixes: adults only, 90+ level, ROSMAP_4 out; corrected controls → clock v6, v6 age trends, classification and sample map on v6: see Decisions; before that: 2026-12-20 evening, clock v5, full MR run, classification outcomes, test damaging / adaptive clocks, README review; day report: [2026-12-20](reports/2026-12-20_clock_v5_full_mr_test_clocks.md); 2026-12-17 to 2026-12-19 only in this file)._ Short, living summary of where the project stands.
Dated write-ups with numbers and conclusions go in [`reports/`](reports/README.md).

## To do (in order; update as we go)
`[~]` ongoing, `[ ]` to do, `[x]` done (date). Move finished items to "Done recently" and prune
that list now and then; details live in the sections below and in `reports/`.

### Ongoing
- [x] **LBP joint genotyping** (`scripts/genotypes/06_lbp_genotype_gvcfs.sh`): resubmitted blocks
  (job 16833850) all COMPLETED by 2026-12-17. Outputs checked 2026-12-17: 126 / 126 blocks with
  vcf + tbi + `.done`, no truncation (BGZF EOF), same 493 samples in every block, variants inside
  their intervals with no overlaps, 36.4 M PASS SNVs (autosomes 10–18k per Mb, chrX 8.6–10.4k),
  PASS Ti/Tv 2.20–2.50 in three blocks tested. (The log's "N SNPs" field prints 0: cosmetic.)
  → step 07 done 2026-12-17 (job 16857296, all 23 chromosomes, 1–5 min each): 35,644,654 biallelic
  PASS SNVs in `genotypes/lbp/lbp_chr<c>.bcf`. Next: "Next: genotypes" step 2.
- [x] **LD reference built** 2026-12-17: `.../mr/reference/1kg_grch38/EUR/` (per-chr + merged `all`),
  503 EUR samples, 11,256,782 variants (8.89 M SNVs, 2.37 M indels; `variant_counts.tsv`). The
  merge log's ~650k "same position" warnings are split multiallelic sites with distinct IDs (expected).

- [~] **Clock v5 = v4 without spinal cord** (decided 2026-12-20). Spinal cord is not brain and
  not related to cognition; the published clock never had it (the data were never downloaded
  then; cerebellum was excluded actively, as a PCA outlier). v4 trained on 158 GTEx spinal cord
  samples (5% of fold-0 training). Same inputs and clock code as v4 (md5 in
  `results/clock_cv_v5/run_info.txt`); `launch_cv.sh` now takes `EXCLUDE_REGIONS` (default
  cerebellum), passed to 01 / 02 / 03.
  - **Done 2026-12-20.** v5 vs v4 out-of-fold performance in controls: MAE 4.73 vs 4.71, r 0.899 vs
    0.897 (2,978 vs 3,158 samples). Per region, essentially unchanged. Age-trend fold-0 calls
    v5: up 2,725, down 2,868 (v4: 2,692 / 2,862). Jaccard v4 vs v5: up 0.83, down 0.83; 0 genes
    switch between up and down (the changes are to and from no_trend / unclear). Unshrunk region
    trends v5: heterogeneity FDR < 0.05 in 50% of genes; 119 genes with ≥ 1 region confidently
    opposite (v4 133). Still to check: gaps.
  - Age-trend script defaults switched to v5 (2026-12-20): `--clock_dir results/clock_cv_v5`,
    `--dir results/age_trend/clock_v5/granular` (cell: `.../granular_cell`). The v5 age trends
    themselves were computed by `run_pipeline.sh` on 2026-12-20 (all 16 folds, within-cohort
    checks, final calls, region trends, plots, cell types; both versions).
  - **Gaps v5 vs v4 (checked 2026-12-20; v4 = `gaps_2026-12-16`, same 03 code, spline df 4 by
    BIC in both).** 2,803 individuals in both; the 10 dropped had only spinal cord (all
    genotyped; 4 controls, 6 cases). has_genomics identical. Individual gaps r = 0.965–0.972
    (genotyped 0.967 for `gap_blup`, Spearman 0.956); median |change| 0.6 y (`gap_blup`), 95th
    percentile 2.0 y; SD 3.76 → 3.67. The 194 individuals who lost a spinal cord sample change
    about as much as the others (r 0.94). Most of the change is fold reshuffling, not spinal cord:
    removing the samples reshuffled the CV folds (same fold label for 28% of individuals, chance
    20%), so each individual is predicted by different models. Case − control `gap_blup` per
    cohort barely moves (Mayo 2.58 → 2.44, MSBB 1.22 → 1.44, LBP 2.07 → 1.97, GTEx 0.89 → 0.92,
    ROSMAP −0.12 → 0.07); pooled cases vs controls 1.13 (p 2e-6) → 1.18 (p 4e-7). **v5 gaps are
    the GWAS phenotype from now on.** Script: `scripts/clock_cv/compare_gaps.R <old> <new>`.
  - Clock job 16932804 (`results/clock_cv_v5/`; v4 took 43 min). 16932798 was cancelled:
    `sbatch --export=...,EXCLUDE_REGIONS=a,b` splits on the comma, so export the variable from
    the shell.
  - Age-trend arm rerun on v5 (the trends are fitted on each clock fold's training samples and
    its QN / SVA, and the CV folds change): `scripts/age_trend/run_pipeline.sh`, chained after
    the clock. Unadjusted (primary) `results/age_trend/clock_v5/granular` and cell-adjusted
    `.../granular_cell`, each 01 → 02 → 05 → 06 → 07 (all ages, ≤ 70) + 04 plots, then 03. Jobs
    in `logs/age_trend/run_pipeline_clock_v5_submit.txt`.
  - All v4 results kept (`results/clock_cv_v4/`, `results/age_trend/granular_v2`,
    `granular_cell_v2`). To do when finished: compare v4 vs v5 (OOF performance, gaps, calls) and
    switch downstream (MR classification, damaging / adaptive clocks, GWAS phenotype, the
    `--clock_dir` defaults of the age-trend scripts) to v5.
  - MR: spinal cord eQTL sets (MetaBrain spinal cord, GTEx spinal cord) dropped from the full
    run (16 exposure sets).

### Next: genotypes (phase 2 prerequisite)
1. [x] 2026-12-17 06 outputs checked; 07 run (35.6 M SNVs, see Ongoing).
2. [x] 2026-12-17 `04_get_vcf_samples.sh` now reads `lbp.txt` from the joint BCF (same 493 names as
   the Sarek VCFs); 04 + `make_sample_map.R --gaps results/clock_cv_v4/individual_gaps.csv` rerun.
   Old files in `data/genotypes/backup_2026-12-02/` (the `genotyped_individuals.txt` v4 used).
   Genotyped clock individuals unchanged (2,495, same set), 2,459 with a v4 gap. QC-passing
   samples with a gap: ROSMAP 907, MSBB 300, Mayo 261 / 293, GTEx 388 / 390, LBP 405 / 407,
   NABEC 214 (was 0). `keep_*`: AMP-AD 1,468, GTEx 388, LBP 405, NABEC 214.
3. [ ] Per-cohort genotype QC; light merge of common sites shared by all cohorts for KING
   relatedness and ancestry PCs (the GWAS itself is per cohort + meta-analysis, see Decisions).
4. [ ] Expression-prediction models for the phase 3 scores (see "Phase 3: genetically predicted
   damaging / adaptive scores"): decide average vs BLUP collapsing of regions, then per-gene
   elastic-net on cis-SNPs with CV. After 3 and the aim 5 classification.

### Next: aim 5 (MR, `scripts/mr/`)
1. [x] Age-trend arm (design: "Age-trend arm: design" under aim 5; scripts / commands:
   `scripts/age_trend/README.md`). **Current results: `results/age_trend/granular_v2/` (unadjusted,
   primary) and `granular_cell_v2/` (cell-adjusted, secondary)**, 2026-12-17. v1 (`granular/`,
   `granular_cell/`) has the same fits (checked identical) without the spline coefficients; it can be
   deleted.
   - **Calls, shape rule** (replaces the slope / Mann–Kendall rule, 2026-12-17). The spline curve's
     derivative ± SE is evaluated over the core ages 25–87 y. Thresholds: |z| ≥ 3 for a phase; the
     opposite phase of an up / down gene must have |z| < 2 or be ≤ 0.25 × the main change.
     - Fold 0 unadjusted: 2,923 up, 3,097 down, 183 non-monotonic (119 fall-then-rise, 64
       rise-then-fall; turning age median 59, 44% between 50 and 70), 1,481 unclear, 18,295 no trend.
     - No fold 0 up / down gene is called the opposite direction in any CV fold. Up / down agree in a
       median of 80–87% of folds.
     - Fold 0 non-monotonic genes are never up / down in a CV fold (52% non-monotonic, 34% unclear,
       14% no trend).
     - The old rule's 1,179 non-monotonic calls became 345 up / down (monotonic, weak linear slope;
       confirmed in the plots), 685 unclear and 149 non-monotonic.
   - **Plots** (`granular_v2/plots/trends_{up,down,non_monotonic,unclear,old_rule_nonmono}.png`):
     - Top up genes are microglial / immune (FPR3, VSIG4, C1QA, MS4A4A, SLC11A1).
     - Top down genes include neuronal ones (HTR2A, CASK, MCHR1).
     - "Unclear" holds strong immune up genes with an early (20–45 y) dip driven by the young
       cohorts, and cohort-banded low-expression genes.
   - **Within-cohort check** (`05_within_cohort_shapes.R`, fold 0; 2026-12-17). Cohorts cover
     different ages (NABEC is the only one spanning 20–100), so a pooled bend can be a cohort-level
     difference. Each phase of the curve is re-estimated from within-cohort slopes only
     (meta-analysed) and compared with the pooled phase slope.
     - **Up / down:** the main trend is confirmed in 88% of genes; the within-cohort slope is ~0.9×
       the pooled one.
     - **Up / down, contradicted:** 466 genes (231 up, 235 down; 8%). Within cohorts the slope is ~0
       and incompatible with the pooled one. Only 61% are protein-coding (87% overall): pseudogenes
       (RPL / RPS, ENO1P2), snoRNAs, miRNA hosts, olfactory receptors. Several sit in a tight
       GTEx-only band, so they look like a quantification artefact.
       **Decided: excluded** from the damaging / adaptive classification (call `cohort_driven`).
     - **Minor phases** (dips, late upturns):
       - late upturns of down genes: within-cohort slope 0.25× pooled, i.e. mostly not real (so
         "down" is right);
       - early dips of up genes: 0.62×, partly real.
     - **Non-monotonic (183):**
       - within-cohort slopes are as large as pooled (0.89×) but less precise;
       - 23 are confirmed in both phases: mostly immune genes (CD86, LYVE1, TLR7, KLHL6, CD180, PLEK)
         falling in early adulthood and rising after ~48 y; 20 / 23 fall then rise; 91%
         protein-coding;
       - 26 contradicted (lncRNAs / miRNA hosts, cohort-banded);
       - 113 inconclusive.
     - Plots: `granular_v2/plots/trends_{nonmono_within_confirmed,nonmono_within_contradicted,
       updown_within_contradicted}.png`.
   - **Per-fold check and final calls** (2026-12-17; `run_within_cohort.sh` = 05 array + `06_final_calls.R`).
     Each CV fold uses only its own check. Use `calls_final_full.tsv.gz` (fold 0) and
     `calls_final_by_fold.tsv.gz` (CV) downstream.
     - Unadjusted, fold 0: 2,692 up, 2,862 down, 183 non-monotonic, 1,481 unclear, 466 cohort_driven.
       CV folds: 280–423 cohort_driven each. 0 direction flips. 377 of the fold-0 up / down genes
       are cohort_driven in ≥ 1 CV fold, so the boundary is soft.
     - Cell-adjusted, fold 0: 2,341 up, 1,979 down, 211 non-monotonic, 902 cohort_driven.
       Of these 902: 259 are cohort_driven unadjusted too, 363 were up / down unadjusted.
       Contradicted genes look alike in both runs (median within / pooled slope 0.2; 16–19% opposite
       sign). The extra exclusions probably come from cohort-specific cell coefficients in 05
       absorbing age within cohort.
     - **Decided (2026-12-17):** unadjusted (`granular_v2`) is primary for the damaging / adaptive
       classification; cell-adjusted (`granular_cell_v2`) is the sensitivity analysis, and the
       trend set to pair with cell-type-specific eQTLs later.
   - **Cell adjustment** (BayesPrism proportions, `scripts/deconvolution/03_collect_proportions.R`):
     - Fold 0: 2,823 up, 2,399 down, 211 non-monotonic.
     - 68% of unadjusted up / down genes keep their call (2 of 6,020 flip). The rest mostly become no
       trend.
     - `03_adjustment_celltypes.R`: what the adjustment removes is glial, not neuronal.
       - Lost down genes are oligodendrocyte-enriched (11% vs 5% of stable down genes);
         oligodendrocyte down-slopes shrink most (median ratio 0.58).
       - Lost up genes are microglial (33% vs 18%); microglial up-slopes ratio 0.67.
       - Neuronal down genes shrink ~21%, like the rest. They are as common among lost as among
         stable down genes.
   - **rep 2 fold 4** (fewest calls): slopes ~11% weaker than fold 0 (regression slope 0.89 vs
     0.94–1.0 in the other folds), with the same SEs. Not explained by sample size, age / cohort
     composition of the training or held-out set, or the SVs (correlation with age ≤ 0.09, partial
     R² ≤ 0.007 in every fold). Treated as sampling variation; directions are unaffected.
   - Still open (optional): deconvolution InstaPrism cross-check on anterior cingulate / white
     matter.
2. [x] LD reference: 1000 Genomes EUR, GRCh38, plink (clumping, coloc). NYGC 30× phased panel,
   503 unrelated EUR, IDs `CHR:BP:REF:ALT`, MAF ≥ 0.01 (`scripts/mr/02a_/02b_ld_reference_*.sh`).
   [x] Built 2026-12-17: 11.26 M variants, 503 samples (see Ongoing / Done).
3. [ ] Exposure extraction per gene (instruments + ±500 kb window): MetaBrain first, then GTEx
   v10, Bryois, eQTLGen (beta / SE from Z + allele frequencies). All to GRCh38 `CHR:BP:REF:ALT`, REF
   checked against the FASTA; eQTLGen is GRCh37 (lift with the same chain), Bryois build to check.
   - [x] **MetaBrain** (2026-12-17, `scripts/mr/03a_exposures_metabrain.{R,sh}`): 5 EUR sets, all
     tested SNP–gene pairs (±1 Mb), A1 = GRCh38 REF, A2 = effect allele (MetaBrain's effect allele is
     the REF in 13–28% of rows: flipped). Output `gwas_clock/mr/exposures/metabrain/<set>/`, QC in
     `results/mr/exposures/metabrain/`.
     - Checks pass in every set: ≥ 99.92% of rows match the FASTA; A2 frequency vs 1000G EUR
       r ≥ 0.993 (palindromic too); APOE e4 frequency 0.14–0.16; top SNP per gene = TopEffects
       (mismatches are exact |Z| ties).
     - eGenes (q < 0.05): cortex 16,137, cerebellum 10,561, basal ganglia 1,876, hippocampus 1,264,
       spinal cord 998.
     - Age-trend genes (fold 0, final calls): ~80% are tested in MetaBrain; cortex eGenes among
       them: up 2,098 / 2,692, down 2,125 / 2,862. The other regions add little (≤ 1,448).
     - Cortex AFR / EAS not used (EUR outcomes and LD panel).
   - [x] **GTEx v10** (2026-12-18, `scripts/mr/03b_exposures_gtex.{R,sh}`): 13 brain tissues from
     eQTL Catalogue r8, SNPs + indels, A1 = ref, A2 = alt = effect allele, one row per gene–variant
     pair (rsID duplicates removed). Output `gwas_clock/mr/exposures/gtex_v10/<tissue>/`, sorted and
     tabix-indexed by variant position (MetaBrain: by gene position); QC in
     `results/mr/exposures/gtex_v10/`.
     - Checks: 0 REF mismatches; A2 frequency vs 1000G EUR r ≥ 0.991.
     - eGenes (BH q of p_beta < 0.05): 1,494 (substantia nigra) – 6,237 (cerebellum); cortex 4,218.
     - Open (pilot): N from the genotype counts (an / 2) is ~70% of the metadata sample size (cortex
       205 vs 268). Use beta / SE in coloc (not N-based sdY) until this is understood.
   - [x] **Exposure-side allele checks 3b / 3c** (2026-12-18, `scripts/mr/03c_exposure_concordance.R`,
     `results/mr/exposures/concordance/`). Both pass:
     - 3c: sign of the MetaBrain top eQTL in GTEx, matched regions. Strong stratum (MetaBrain
       p < 5e-8, GTEx p < 1e-5): 99.7–99.97% agreement, Z correlation 0.95–0.96. GTEx p < 0.05:
       99.2–99.9%. All MetaBrain eGenes: 85–98% (power). GTEx is inside MetaBrain, so this checks the
       coding, not independent replication.
     - The 21 strong discordances are 10 genes (C2orf74 ×8, BCAS4, MRPL19, KLHL24, …) with matching
       allele frequencies: quantification / annotation differences, not allele errors. Flag them in
       the MR; don't drop them now.
     - 3b: ERAP2 rs2248374 G lowers ERAP2 in all 18 datasets (Z −7 to −47).
     - Check 2 (MR estimates MetaBrain vs GTEx per outcome) needs the MR: pilot.
   - [ ] Bryois, eQTLGen.
4. [x] Pilot: GIP1 × MetaBrain cortex end to end (MR + coloc); fix thresholds (instrument p, F,
   clumping r², coloc PP.H4, multiple testing). Run the "MR validation checks" (positive controls,
   MetaBrain–GTEx sign concordance, exposure-side allele checks) here and again on the full run;
   fix the positive-control list with expected signs before running.
   - **Done (2026-12-19); thresholds proposed, waiting for the user's OK.** Positive controls
     approved first (MR validation checks section).
     Design: exposures MetaBrain cortex + GTEx v10 cortex (check 2); outcomes GIP1, AD, PD (AD / PD
     for the controls); all genes with a SNP at p < 1e-6.
     - Main setting: instruments p < 5e-8, r² < 0.01 (±500 kb, LD panel, MAF ≥ 0.01, palindromic
       0.4–0.6 dropped). Wald (k = 1) / IVW (fixed k ≤ 3, multiplicative random k > 3). coloc.abf
       ±500 kb (default priors). SMR + HEIDI (SMR 1.3.1 defaults). Supported = FDR < 0.05 and
       PP.H4 ≥ 0.8.
     - Diagnostics: grid p {5e-8, 1e-6} × r² {0.001, 0.01, 0.1}; coloc also ±1 Mb.
     - Scripts `scripts/mr/04a–04d` + `pilot_lib.R`; work dir `gwas_clock/mr/pilot/`; results
       `results/mr/pilot/` (summary in `summary/summary.txt`).
     - Jobs: 04a 16925186; SMR array 16925196 + chr1 rerun 16925318; MR + coloc array 16925197 +
       chr1 rerun 16925319. Summary job 16925320 failed on an integer/double `median()` type clash
       in 04d (fixed with `as.numeric`); rerun interactively, log `logs/mr/pilot/summary_rerun.out`.
     - Fixed: MetaBrain lists 56 gene–SNP pairs twice on chr1 (NBPF19 segmental duplication,
       different N). SMR rejected them; the loader now keeps the larger-N row. No other MetaBrain
       chromosome and no GTEx file has duplicates.
     - **Results.**
       - Positive controls: 0 primary FAILs. All 5 primary controls pass in MetaBrain (GRN, ACE →
         AD; GPNMB, CD38, RAB29 → PD; PP.H4 0.89–1.00). CD38 and GPNMB also pass in GTEx.
         Secondary: APH1B, CD33 (AD) and CTSB (PD) pass. LRRC37A/2, WDR6, LRRK2 and TMEM163 have
         the expected sign but no coloc. BIN1 and SPI1 are not instrumented (myeloid eQTLs).
         HEIDI p < 0.01 for RAB29 (0.008); APH1B 0.037, CTSB 0.015.
       - Instruments: MetaBrain about 11,000 genes instrumented per outcome (74% k = 1; median F
         65; none with F < 10). GTEx about 2,700 genes (99% k = 1).
       - Supported (MetaBrain / GTEx): GIP1 52 / 10, AD 59 / 13, PD 24 / 5. HEIDI p < 0.01 in
         ≤ 4 supported genes per pair.
       - Grid: r² 0.001 vs 0.01 is stable (≥ 91% of the main FDR hits recovered; signs agree in
         all but one gene). r² 0.1 inflates the FDR hits (MetaBrain GIP1 295 → 486) while losing main
         hits, which points to correlated instruments in IVW. p < 1e-6 instruments 9% more genes in
         MetaBrain (33% in GTEx) and adds few hits.
       - Coloc window: ±500 kb vs ±1 Mb nearly identical (e.g. 62 vs 57 genes with PP.H4 ≥ 0.8 for
         GIP1 MetaBrain, 55 in both).
       - IVW vs SMR: sign agreement 95% (MetaBrain) and 99% (GTEx) across all instrumented genes;
         r(b) 0.96–0.99.
       - Check 2 (MetaBrain vs GTEx, shared instrumented genes): r(Z) 0.82–0.90. Sign agreement
         of FDR genes 98% (AD), 100% (GIP1), 90% (PD). Supported in either: 100% (29 genes).
       - Classification preview (GIP1 × MetaBrain × granular_v2 fold 0, up / down genes): 3,045
         instrumented, 82 FDR < 0.05, 15 supported (damaging 10, adaptive 5). Supported alone is
         too few genes for a clock.
     - Proposed thresholds for the full run: keep the main setting (p < 5e-8, r² < 0.01,
       ±500 kb). Supported = FDR < 0.05 (BH per exposure × outcome) and PP.H4 ≥ 0.8. HEIDI
       p < 0.01 as a flag, not a filter. Grid / ±1 Mb only as sensitivity on the supported set.
       - Gene set for the damaging / adaptive clocks (user, 2026-12-20): supported genes
         (FDR < 0.05 and PP.H4 ≥ 0.8). Stay open until the full run shows how many pass. With a
         single cross-tissue clock, evidence is pooled across regions (one sign per gene). If the
         numbers do not support that, consider region-specific clocks (sample counts per region:
         see below).
       - Training controls per region (clock v4 rep1 fold 0: 3,188 samples, 977 individuals;
         checked 2026-12-20):
         - Frontal cortex 919 samples (752 individuals, 5 cohorts, ages 20–100).
         - Hippocampus 417 (3 cohorts, 20–97). Caudate 306 (GTEx 259 + ROSMAP 47, 20–89).
         - Nucleus accumbens, frontal pole, hypothalamus, putamen, anterior cingulate, spinal
           cord, substantia nigra, amygdala: 130–239 each, almost all GTEx only, ages 20–70
           (GTEx has no donors over 70).
         - Temporal cortex, posterior cingulate, STG, IFG, parahippocampal, white matter,
           parietal: 3–33 each, ages 53–100.
         - Region-specific clocks: realistic only for frontal cortex, maybe hippocampus. The
           other regions are single-cohort, ≤ 240 samples, and lack ages > 70.
         - Per-region age trends: the granular model already stores per-region slopes (fixed +
           BLUP, `region_slopes_rep1_fold0.tsv.gz`). Among the 5,554 up / down genes, region
           slope opposite to the pooled slope in 0.3–5.8% of genes per region (highest: spinal
           cord 5.8%, hippocampus 2.8%, frontal cortex 2.7%). 4,624 genes (83%) have no opposite
           region. BLUPs are shrunk toward the pooled slope, especially in small regions, so
           these are lower bounds. Unshrunk per-region fits would be needed for a real test.
         - Unshrunk fits done (2026-12-20, `scripts/age_trend/07_region_trends.R`, results in
           `results/age_trend/granular_v2/region_trends/`; 11 regions with ≥ 100 samples).
           - Opposite sign to the pooled slope, any p: 3–17% of genes per region (frontal cortex
             3.4%, hippocampus 5.9%, spinal cord 17%, substantia nigra 15%), versus 1–6% shrunk.
             This is mostly noise: SEs are 2–4× larger in the small GTEx regions.
           - Confident opposite (FDR < 0.05 within region): ≤ 0.8% per region. 133 genes (2.4%)
             have ≥ 1 such region, 7 have ≥ 2.
           - Confident same direction: 86% of genes in frontal cortex, 72% hippocampus, 12–53% in
             the small regions (power).
           - Slope heterogeneity across regions (LRT, FDR < 0.05): 52% of genes. Regions differ
             mostly in how fast a gene changes, not in which direction.
           - Ages ≤ 70 (same window in every region): similar. 191 genes with a confident
             opposite region; frontal cortex 1.2%, so a few frontal genes change direction
             after 70.
           - Shrinkage was moderate: r(unshrunk, shrunk) 0.88–0.998, slope SD ratio 0.79–0.98,
             strongest in substantia nigra, amygdala and spinal cord. Joint vs separate fits
             r 0.89–0.995.
           - Reading: the direction of the age trend is shared across regions for almost all
             up / down genes. This supports one pooled sign per gene. Open (user): flag or
             exclude the 133 genes with a confident opposite region from the damaging / adaptive
             sets.
       - Sample overlap for pooling (de Klein 2023 ST1, sheet "eQTL Meta-analysis datasets"; copy
         in `data/eqtl/metabrain_supp/`): GTEx (v8) EUR donors in each MetaBrain EUR set: cortex
         125 / 2,683 (5%), cerebellum 118 / 492 (24%), basal ganglia 98 / 208 (47%; rest Braineac),
         hippocampus 67 / 168 (40%; rest Braineac), spinal cord 47 / 108 (44%; rest TargetALS).
         The totals match our extracted max N exactly. GTEx v10 brain tissues have N 180–298
         (metadata). GTEx tissues share donors with each other. MetaBrain vs GTEx is therefore not
         independent replication outside cortex. Pool per brain region, not per eQTL set.
       - One MR sign per gene is not assumed (user, 2026-12-20): decide after the full run.
         Pre-specified check for the full-run summary, per outcome with MetaBrain primary per region:
         (1) among genes supported in ≥ 2 regions, the share with opposite signs; (2) compared with
         the same-region technical baseline (cortex MetaBrain vs GTEx: 0–2% opposite among FDR
         genes for AD / GIP1 in the pilot); (3) for flipped genes, whether the lead / coloc variant
         is shared; (4) the same table across outcomes (e.g. GIP1 vs AD). Flips near the baseline →
         one sign per gene, drop the discordant genes. Many confident flips → still one sign per
         gene, because the clock is a single cross-tissue clock (user, 2026-12-20): drop genes
         with confident flips as ambiguous and report the flip rate as a limitation.
         Region-specific signs would need region-specific clocks and region-specific age trends;
         that is a possible later extension, depending on the per-region sample counts (not
         checked).
     - Runtime: 45 tasks, 9.9 CPU-h in total (median 8 min, max 61 min for chr1) for 2 exposures ×
       3 outcomes. Full run (16 exposure sets (spinal cord dropped) × 30 outcomes) scales roughly with exposure size ×
       outcomes: on the order of several hundred CPU-h. Split arrays by exposure × chr.
     - Cleanup after the pilot (user): `gwas_clock/mr/pilot/tmp/` (SMR query files, plink subsets),
       `results/mr/pilot_test/`, `gwas_clock/tmp_claude/smr_test/`.
5. [~] All genes × outcomes: MR, SMR / HEIDI, coloc; damaging / adaptive classification.
   - **Done 2026-12-20 05:37 (submitted 01:12; `logs/mr/full/launch_20261220_011217.txt`).** 16 eQTL
     sets (MetaBrain cortex / cerebellum / basal ganglia / hippocampus; 12 GTEx brain tissues; no
     spinal cord) × 30 outcomes. Settings as proposed after the pilot (item 4). Summary
     `results/mr/full/summary/summary.txt`. ~690 CPU-h, 4.5 h wall time.
   - Results (main setting):
     - Complete: 66/66 MR tasks and 660/660 SMR files for every exposure.
     - Supported (gene × outcome) per exposure: MetaBrain cortex 669, cerebellum 328,
       basal ganglia 72, hippocampus 51; GTEx 49 (substantia nigra) to 210 (cerebellum). HEIDI
       flags 1–7% of supported.
     - 0 supported for cog_decline, phys_decline, longevity90 (no FDR hits or no coloc) and
       ieaa / eeaa (no coloc by design; a few FDR hits).
     - Positive controls: 0 primary FAILs (GRN 3, ACE 2, CD38 4, GPNMB 15, RAB29 3 passes).
       Secondary: BIN1 has 3 wrong-sign results, all without coloc support.
     - IVW vs SMR sign agreement 95–99%, r(b) 0.97–1.00. Grid: ≥ 98% of main-setting FDR genes
       recovered at r² 0.001, 85–99% at p < 1e-6. PP.H4 ≥ 0.8 at ±1 Mb for 85–92% of ±500 kb hits.
     - MetaBrain vs GTEx, same region: r(Z) 0.86–0.90; sign agreement 92–98% (FDR in either),
       97–100% (supported in either).
     - Region sign consistency: 6 / 215 genes discordant across regions with cerebellum (all six
       involve cerebellum), 0 / 94 without. Same-region baseline 2 / 493. Within an exposure,
       0 discordant across classify outcomes.
   - **Outcomes for the classification (decided with the user 2026-12-20).** The earlier
     "classify" role (only the 9 Ying 2024 general ageing traits) was Claude's choice when the
     outcome spec was written, not a decision; it would have left out the brain outcomes, the
     focus of the study. Now:
     - Main gene set: evidence pooled over the general ageing traits (GIP1, GIP1adj, healthy
       ageing, parental lifespan, longevity90, healthspan, frailty, self-rated health, physical
       decline) + brain outcomes (BIG40 brain / grey / hippocampus L, R / ventricles L, R / WMH,
       brain age GWM, intelligence, cognitive decline) + AD, PD, LBD.
     - ALS and stroke: interpretation only (ALS: motor neuron, little ageing link, no spinal
       cord eQTLs or ALS samples; stroke: mostly vascular mechanisms, brain small-vessel side
       covered by WMH; together they would add 6 damaging / 4 adaptive). IEAA / EEAA: annotation.
       Brain age GM / WM: sensitivity versions of GWM only.
     - Cerebellum eQTL sets excluded (the clock excludes cerebellum; they caused all 6
       cross-region sign conflicts).
     - Genes with opposite MR signs across the pooled outcomes / exposures are excluded and
       listed (18 genes, 3 of them up / down; mostly AD vs brain age / intelligence / GIP1,
       e.g. KAT8, ILRUN, SIRPA / SIRPB1, LRRC37A, ARL17A).
     - Sensitivity for the disease tests (circularity: disease GWAS help choose the genes): one
       gene set without AD, PD and LBD MR, used for all disease tests (one extra pair of clocks;
       also covers the genetic overlap AD / PD / LBD). Per disease, for reference: without AD
       56 / 53, without PD 64 / 54, without LBD 67 / 58 damaging / adaptive.
     - `role` in `00_outcome_spec.R` / `outcomes.tsv` to be updated to match (not done yet).
   - Gene-set sizes (v5 fold-0 `call_final` up / down = 5,593 genes, 3,191 of them instrumented in
     ≥ 1 non-cerebellum set; pooled sign; mixed excluded):
     | Evidence | Damaging | Adaptive |
     |---|---|---|
     | FDR < 0.05 & PP.H4 ≥ 0.8 (main) | 67 | 59 |
     | same, without AD / PD / LBD | 53 | 47 |
     | FDR & PP.H4 ≥ 0.5 | 123 | 103 |
     | FDR & PP.H4 > PP.H3 | 183 | 168 |
     | FDR & not PP.H3 ≥ 0.8 | 221 | 199 |
     | FDR only | 263 | 241 |
     For comparison: Ying 2024 used blood meQTLs (GoDMC, N = 27,750) on 420,509 CpGs and report
     > 6,000 Bonferroni-significant causal CpGs per trait, with coloc as a check (> half
     colocalised), not a filter; final clocks of ~600–1,100 CpGs (clock sizes from a summary of
     the PMC text, to verify in the PDF). Brain eQTL N is 10× smaller (MetaBrain cortex 2,683;
     GTEx ~200), and the brain clock has 365 genes. **Open: evidence threshold for the gene
     set** (user, 2026-12-20: 126 genes is still few).
     - Test clocks (2026-12-20, `scripts/mr/06a–06c`, array 16958170, ~10 min;
       `results/mr/full/clock_test/summary.txt`): clock v5 preprocessing and folds, elastic net
       restricted to the feature set (`02_run_fold.R --features`, new option, default unchanged),
       rep 1, per-fold calls. Genes kept in the final clock / OOF MAE (r), held-out controls:
       full v5 1,793 / 4.92 (0.908); strict damaging 65 / 8.83 (0.68), adaptive 57 / 8.80
       (0.68), causal 118 / 7.71 (0.77); lenient 160 / 7.70 (0.76), 160 / 7.36 (0.79), 269 /
       6.71 (0.83); Ying 212 / 7.09 (0.81), 217 / 7.04 (0.82), 411 / 6.30 (0.85). Alpha = 0.05
       (lowest in the grid) everywhere: the elastic net keeps almost all offered genes. No sign
       limits yet; no random-gene baseline yet.
     - Ying 2024 methods (pasted by the user 2026-12-20): instruments cis-meQTL FDR < 0.05,
       clumped only at r² > 0.3, Wald / gIVW / gEgger (Egger estimate if intercept p < 0.05);
       causal = Bonferroni p < 0.05, FDR < 0.05 as sensitivity. Coloc is not a filter: the
       elastic net penalty factor per feature is w_f ∝ s_f = (max c + min c − c_f)^τ, where
       c_f = |MR effect| weighted by coloc probability, τ = 0.3 (largest τ with MAE < 5 y in
       validation and best mortality association); sign / range limits on weights (sites that
       decrease healthy longevity get a small upper limit). Trained on 2,664 blood samples.
       Option for us: pool = FDR genes, PP.H4 enters through the penalty factor instead of a
       hard filter (needs an outcome-scale-free causality score when pooling outcomes, e.g.
       |Z_MR| × PP.H4, max over outcomes / exposures).
   - Earlier preview (Ying 9 outcomes only, superseded): 193 supported genes, damaging 31,
     adaptive 20.
   - Scripts `scripts/mr/05a–05d`, `05_launch.sh`, `mr_lib.R` (generic `pilot_lib.R`); work dir
     `gwas_clock/mr/full/` (outcomes 19 GB, besd, tmp); results `results/mr/full/`.
   - Coloc scale per outcome from `outcomes.tsv` `scale`: logOR → cc (s only if case counts;
     unused by coloc when beta / varbeta are given, checked); "SD …" → quant sdY = 1; others
     (years, logHR, points) → quant, sdY estimated from varbeta, MAF, N. ieaa / eeaa have no N:
     MR + SMR only, no coloc. (The pilot's sdY = 1 for all quant outcomes was right only for
     its outcomes.)
   - Tests before launch: GRN chr17 reproduces the pilot exactly (MR b, instruments, PP.H4);
     SMR runs with n = NA; MetaBrain cortex chr22 with 10 outcomes took 11 min (cost ∝ outcomes;
     largest task ≈ 3.5 h). Expected wall time ≈ 5–8 h (100-job limit).
   - Not included: spinal cord eQTLs. ALS stays an annotation outcome (no ALS samples in the
     expression data; decided with the user 2026-12-20). They can be added later with
     `EXPOSURES="metabrain_spinalcord gtex_spinal_cord" bash scripts/mr/05_launch.sh` (then add
     them to `MR_EXPOSURES` for the summary).
   - Cerebellum eQTLs are in the run but do not count for the classification (see above).
     Classification step to write (v5 calls; gene set threshold still open).
   - Cleanup after the run (user): `gwas_clock/mr/full/tmp/`, `gwas_clock/tmp_claude/mr_full_test/`,
     `gwas_clock/tmp_claude/region_trends_test/`.
6. [ ] Damaging and adaptive clocks (`--gene_universe`); test against disease status, stage, region.
   - Plan for region differences with the single whole-brain clock (agreed 2026-12-20). This
     tests deviations of each region from the global healthy-ageing trajectory, not
     region-specific ageing mechanisms.
     1. Age gap per region × disease (main): apply the clock (overall, damaging, adaptive) to all
        samples; gap ~ disease × region + sex + batch + RIN + (1 | individual). The
        disease × region terms show where the healthy-ageing programme is accelerated (e.g. AD
        hippocampus vs AD frontal cortex; PD substantia nigra / putamen). Extend to stage (Braak,
        CERAD) within region.
     2. Damaging vs adaptive clocks per region: same model. Shows whether a region's acceleration
        is damage or compensation. The gene sets are the same in every region, so regions stay
        comparable.
     3. Within-person comparisons: donors with several regions (mostly GTEx, some ROSMAP / MSBB).
        Shows which region is oldest relative to the others in the same person, removing
        person-level confounders (genetics, PMI, agonal state). Mainly a healthy baseline, since
        GTEx has few disease cases.
   - Caveats:
     - Centre gaps within region on the controls (region baselines differ), otherwise
       systematic over- / under-prediction of a region looks like acceleration.
     - Region and cohort are entangled for disease (AD mainly ROSMAP / MSBB / Mayo in specific
       regions; PD regions possibly from one cohort): disease × region is partly
       disease × cohort. Compare within cohort where possible.
     - Disease samples per region × diagnosis × cohort not tabulated yet: decides which cells are
       testable.
   - Secondary (region-specific ageing, beyond deviations from the global trajectory):
     - Per-region age trends with unshrunk per-region fits of the up / down genes (at least
       frontal cortex, hippocampus, caudate). The current BLUP region slopes are shrunk, so they
       are lower bounds on region differences (see item 4).
     - Frontal cortex and hippocampus clocks (the only regions with enough samples, cohorts and
       age range; see item 4), with damaging / adaptive versions from region-specific MR
       (MetaBrain cortex / hippocampus) and region-specific age-trend signs.
       - Caveat: the hippocampus MR would rest on MetaBrain hippocampus (168 donors, 40% GTEx),
         so few genes will pass FDR + PP.H4 and its damaging / adaptive sets will be small. A
         frontal cortex clock can use MetaBrain cortex (2,683 donors).
7. [ ] LINCS extension (see aim 5): NPC / neuron DEGs with the metabognn limma pipeline, L1000
   coverage check, readouts, DrugAge enrichment.

#### Open issue: the damaging / adaptive gene sets are not independent signals (audit finding 2; discussed 2026-12-22)
Source: [audit](reports/2026-12-20_audit_code_results.md) section 2, recomputed on clock v6
(fold 0 sets of `results/mr/full/clock_test_v6/features/`; loci = supported genes chained when
< 1 Mb apart; positions from the MetaBrain cortex gene table). Nothing below is implemented yet.

**The problem.**
- The Wald ratio is computed at one SNP (outcome effect / eQTL effect of that SNP). It is a
  causal estimate for the gene only if the SNP acts on the outcome through that gene's
  expression. The published summary statistics are per-SNP marginal associations, so LD is not
  handled anywhere upstream.
- SNP → expression is real for every gene with a significant eQTL. Expression → outcome is not
  established for each: if the SNP acts through gene A, a co-regulated neighbour B passes MR
  and colocalisation with the same SNP (bystander). Colocalisation cannot separate A from B
  when they share the signal.
- The class of a gene is the product of three signs: SNP → outcome, SNP → expression, age trend.
  For a bystander the label is uninformative.
- Long-range LD regions are the extreme case (one haplotype or one very strong signal covers
  many genes): MHC (chr6 25–34 Mb), 17q21.31 inversion (chr17 45–47 Mb), APOE region (chr19
  43.6–45.1 Mb; the outcome signal is most likely the e4 coding change, not expression).

**Numbers on v6 (fold 0).**

| Set | Genes with a position | Loci | Multi-gene loci (genes) | Loci with both classes | v5: multi-gene / both |
|---|---|---|---|---|---|
| Strict (62 damaging / 52 adaptive) | 113 | 93 | 12 (32) | 6 (18 genes) | 16 / 7 |
| FDR only (228 / 223) | 439 | 291 | 81 (229) | 51 | 95 / 60 |

How the two classes arise within a locus:

| Route | Strict | FDR only |
|---|---|---|
| Same MR sign, opposite age trends | 3 | 24 |
| Opposite MR sign on the same outcome | 1 | 15 |
| Opposite MR sign, each gene on a different outcome | 2 | 12 |

- Only the last route is compatible with one SNP having opposite effects on two harmful
  traits, and it is not shown there (different outcomes, usually different SNPs).
- Example of the first route: GPNMB (up, damaging; positive control) and NUP42 (down, adaptive),
  both supported for PD with the same MR sign. Real if both are causal; if only GPNMB is, the
  NUP42 label is wrong. The data cannot tell.
- Long-range regions in the strict set: 17q21 inversion KANSL1 (adaptive), NMT1, DCAKD, PLEKHM1
  (damaging), each on a different trait (the 1 Mb chaining also links GRN, a positive control
  about 1 Mb upstream: keep it separate); MHC HLA-E, ZSCAN26; 16p11.2 TMEM219, MAPK3, CCDC189,
  HSD3B7 (all adaptive); none near APOE (FDR-only set: CEACAM19; MHC: one locus of 20 genes).
- Evidence per gene (strict): 101 of the 114 genes rest on a single outcome, 93
  on a single eQTL set; 93.5% of supported pairs are single-instrument Wald ratios; 61 of 1,278
  supported pairs are HEIDI-flagged.

**Decided with the user (2026-12-22).**
- Do **not** prune to one gene per locus. The aim is genes whose expression is causally related
  to the outcomes and their dynamics with age; several genes from one signal are acceptable if
  the biology is real, and may be worth exploring as a group (to be tested against a background
  of neighbouring genes). The sets are small, so filtering is to be avoided. Collinearity in
  the clocks is handled by the regularisation.
- What remains an issue is the damaging / adaptive label of bystanders, not collinearity.

**Implemented 2026-12-22 (agreed with the user): locus / tier annotation and masked sensitivity run.**
- `scripts/mr/06a_feature_sets.R` writes `features/gene_table.tsv` and has `--mask_regions`;
  new `scripts/mr/06d_locus_tiers.R` → `features/locus_tiers.tsv`, `locus_tiers_summary.txt`
  (points 1, 2 and 5 of the proposal below; nothing is filtered). Two genes share a signal if
  their lead instrument SNPs have r² ≥ 0.2 (1000G EUR).
- v6, fold 0, `results/mr/full/clock_test_v6/features/` (loci here use the lead-SNP position for
  genes without a gene position, so every gene is placed: strict 94 loci, FDR-only 293):

  | Pool | Genes | Tier A | Tier B | Tier C |
  |---|---|---|---|---|
  | Strict | 114 | 87 (49 damaging / 38 adaptive) | 10 (4 / 6) | 17 (9 / 8) |
  | Lenient | 309 | 242 (132 / 110) | 26 (8 / 18) | 41 (18 / 23) |
  | FDR only | 451 | 340 (181 / 159) | 31 (8 / 23) | 80 (39 / 41) |

  - Tier A: only supported gene of its locus (strict 80, FDR-only 209) or a signal distinct from
    the other genes of the locus (strict 7 of the 32 genes in multi-gene loci; FDR-only 131 of
    240). GRN is distinct from the 17q21.31 genes (r² 0.01): tier A.
  - Strict tier C: the 6 genes in MHC / 17q21.31 plus 11 genes sharing a signal with a gene of
    the other class (chr2 GCC2 / LIMS1, r² 0.83; chr2 LANCL1 / CPS1, r² 1.0; chr7 NUP42 / GPNMB,
    r² 0.84; chr9 WDR38 / ARPC5L / SCAI / PPP6C / RABEPK). Strict tier B: AREL1 / PROX2, the four
    16p11.2 genes, HP / HPR, LIME1 / SLC2A4RG.
- Masked sensitivity run (MHC 6:25–34 Mb, 17q21.31 17:45–47 Mb, APOE 19:43.6–45.1 Mb; gene
  position or lead SNP in the region): `results/mr/full/clock_test_v6_masked/`. Fold 0 sets:
  strict 58 damaging / 50 adaptive (unmasked 62 / 52), lenient 154 / 144 (158 / 151), FDR-only
  215 / 209 (228 / 223). Test clocks (jobs 16988934 / 16988935, all completed): held-out MAE
  masked vs unmasked, strict damaging 8.30 vs 8.30, strict adaptive 8.19 vs 8.16, lenient 7.48 vs
  7.53 and 7.41 vs 7.36, FDR-only 7.19 vs 6.98 and 7.07 vs 6.99. The mask does not change the age
  prediction of the test clocks; whether it changes disease / stage / region associations is not
  tested yet (the clocks are not applied to cases yet).
- Not done: independent evidence (point 3), joint modelling (4), tier-A-only and locus-level
  permutation analyses (6), gene-level correction and random-gene baseline (7).

**Proposal: annotate, do not filter.**
1. Locus annotation in `06a_feature_sets.R`: locus ID, number of supported genes in the locus,
   whether it holds both classes and by which route, flag for MHC / 17q21.31 / APOE.
2. Distinct or shared eQTL signal within multi-gene loci: LD between the genes' lead eQTL SNPs
   (1000G EUR reference already built). Distinct signals of which one colocalises → resolved;
   shared signal → not resolvable with these data.
3. Evidence that does not go through LD, as a lookup for the unresolved genes: rare-variant
   burden tests (exome, gene-specific), brain / CSF pQTL MR, curated locus-to-gene scores
   (Open Targets), consistency across eQTL sets and regions. None proves causality; burden tests
   will be silent for most genes.
4. Optional: joint modelling of the genes at a locus (FOCUS / cTWAS: posterior per gene); more
   work, and cannot split genes that share one variant either.
5. Confidence tiers, used as annotation or as penalty weights (the FDR-only set already has
   penalty factors), not as a cut:
   - A: only supported gene at its locus, or resolved by 2, or with independent support (3);
   - B: shares its signal with supported genes of the same class;
   - C: shares its signal with genes of the other class, or in MHC / 17q21.31 / APOE.
6. Report the damaging vs adaptive results with all genes and with tier A only (strict set:
   without the 6 mixed loci 96 of 114 genes remain); permutation / enrichment tests shuffle
   labels by locus, not by gene.
7. Still from the audit: gene-level multiple-testing correction across the pooled exposure ×
   outcome families (286 families; 2,319 genes with ≥ 1 FDR hit); random-gene baseline (the v6
   test clocks predict age about equally well for damaging and adaptive sets of the same size:
   strict 8.30 / 8.16 y, FDR-only 6.98 / 6.99 y, full clock 4.85 y); gene sets built without a
   disease's own GWAS when testing against that disease.

#### To do: validation of the damaging / adaptive classes (discussed 2026-12-22; run 2026-12-22 / 23, report `reports/2026-12-23_validation_damaging_adaptive_classes.md`; causal clocks, stricter background and LINCS drug tests 2026-12-23 to 25, report `reports/2026-12-25_cognition_braak_lincs_drug_tests.md`)
Background (user, 2026-12-22). The label combines the MR sign (effect of a lifelong, genetically
set expression level on outcome risk) with the age trend in healthy adults. Expression in
diseased tissue is a third thing, mostly a consequence of disease (cell loss, reactive glia,
compensation), and need not follow the healthy-ageing direction. So "disease pushes the damaging
clock more than the adaptive one" is **not** assumed: compensation also changes in disease. The
relationship between expression and phenotype is probably not the same as between expression
and age; this is a limitation to state (shared with Ying 2024), not testable with these data.

"Stratum" below = one cohort × region × disease combination (not a cell type).

- [x] **Cognitive and pathology variables per cohort** (checked 2026-12-22; individuals with a v6
  gap). The resilience test is possible in ROSMAP and MSBB.

  | Cohort | Individuals | Braak | CERAD | Other pathology | Cognition |
  |---|---|---|---|---|---|
  | ROSMAP | 1,143 | 1,143 | 1,143 | – | not in the merged metadata, but in `data/metadata/AMP_AD/ROSMAP/ROSMAP_clinical.csv`: last-visit MMSE (1,142), final clinical diagnosis `cogdx` (1,142), education, age at last visit |
  | MSBB | 309 | 309 | 309 | plaque mean (217) | CDR (309; merged metadata) |
  | Mayo | 270 | 269 | – | Thal (221) | none |
  | LBP | 408 | – | – | – | none (living donors, mostly PD) |
  | GTEx, NABEC, BrainSeq | 568 | – | – | – | none |

  - ROSMAP, Braak × final clinical diagnosis: Braak 3–4: 249 no impairment, 167 MCI, 186 AD
    dementia; Braak 5–6: 28 / 48 / 204; Braak 0–2: 86 / 45 / 29. Enough spread of cognition at a
    given pathology level, above all at Braak 3–4.
  - MSBB: CDR 0 to 5 well spread (39 / 43 / 31 / 41 / 67 / 40 / 48 for 0, 0.5, 1, 2, 3, 4, 5).
  - Clock controls have Braak ≤ 3 by definition, so "within controls" covers Braak 0–3 only.
  - To do: carry MMSE, `cogdx` and education into the merged metadata (not done).
- [x] **Resilience test, first run (2026-12-22).** Among individuals with similar pathology (Braak,
  CERAD), is a higher adaptive gap associated with better cognition and a higher damaging gap
  with worse? Code, launcher and instructions: `scripts/resilience_analysis/` (README there).
  Results: `results/resilience/{clock_test_v6,clock_test_v6_masked,clock_test_v6_noNDD}/summary.txt`.
  ROSMAP: final clinical diagnosis (3 ordered levels) and last-visit MMSE, n 1,125 / 1,142; MSBB:
  CDR, n 309. Odds ratios per SD of gap for a worse cognitive category, adjusted for Braak + CERAD
  (+ age, sex, education in ROSMAP); nominal p values.

  | | ROSMAP strict | ROSMAP FDR-only | MSBB strict | MSBB FDR-only |
  |---|---|---|---|---|
  | Damaging alone | 1.27 (p 7e-5) | 1.44 (p 7e-9) | 1.36 (p 0.007) | 1.47 (p 0.002) |
  | Adaptive alone | 1.14 (p 0.03) | 1.26 (p 2e-4) | 1.28 (p 0.03) | 1.57 (p 3e-4) |
  | Joint: damaging | 1.28 (p 8e-4) | 1.38 (p 3e-6) | 1.27 (p 0.09) | 1.21 (p 0.21) |
  | Joint: adaptive | 0.98 (p 0.83) | 1.10 (p 0.18) | 1.11 (p 0.43) | 1.40 (p 0.02) |
  | Damaging − adaptive | 1.30 (p 0.04) | 1.26 (p 0.05) | 1.14 (p 0.59) | 0.86 (p 0.56) |
  | Full clock alone | 1.40 (p 1e-7) | | 2.00 (p 1e-7) | |

  - **No clock is associated with better cognition.** A higher gap of every clock, adaptive
    included, goes with worse cognition at the same pathology. The "adaptive = protective"
    reading is not supported.
  - **Damaging vs adaptive:** in ROSMAP the damaging gap carries the association in the joint
    model and the adaptive gap adds nothing (strict and FDR-only; MMSE strict: difference −1.8
    points per SD, p 5e-4), but the lenient pool shows no difference (p 0.79) and MSBB does not
    replicate it (FDR-only: reversed direction, not significant). Weak, inconsistent evidence.
  - The full clock associates with cognition at least as strongly as any gene set (it is also
    far more accurate), so the sets do not add resilience signal beyond the general clock.
  - Masking MHC / 17q21.31 / APOE changes nothing (ROSMAP strict difference 1.27, p 0.06; FDR-only
    1.26, p 0.05).
  - Sets without the AD / PD / LBD outcomes (`clock_test_v6_noNDD`: strict 49 damaging / 41
    adaptive, FDR-only 207 / 210; jobs 16997283 / 16997580, all completed): same picture, so
    the result is not circular with the disease GWAS. Every single-clock OR stays above 1 (ROSMAP
    strict damaging 1.25, adaptive 1.12; FDR-only 1.42 / 1.34; MSBB strict 1.37 / 1.29; FDR-only
    1.44 / 1.58). Damaging − adaptive: ROSMAP strict 1.30 (p 0.05; MMSE −1.55 points, p 0.002),
    but ROSMAP FDR-only 1.11 (p 0.37), lenient 1.02 (p 0.87), MSBB strict 1.13 (p 0.60), MSBB
    FDR-only 0.81 (p 0.41). The damaging > adaptive difference holds only in the ROSMAP strict set.
  - **Braak stage at the same age** (`03_braak_association.R`, 2026-12-23; `braak_summary.txt`;
    OR per SD of gap for a higher Braak stage, non-controls, adjusted for age and sex). Every
    gap goes up with Braak, adaptive as much as damaging, and the full clock most:

    | | ROSMAP (1,052) | MSBB (237) | Mayo (234) |
    |---|---|---|---|
    | Strict damaging / adaptive | 1.09 / 1.08 (ns) | 1.67 / 1.46 | 1.64 / 1.60 |
    | FDR-only damaging / adaptive | 1.21 / 1.37 | 2.12 / 2.13 | 1.78 / 2.20 |
    | Full clock | 1.41 | 2.38 | 2.81 |
    | Damaging − adaptive, strict | 1.03 (p 0.83) | 1.39 (p 0.27) | 0.99 (p 0.98) |
    | Damaging − adaptive, FDR-only | 0.81 (p 0.05) | 1.09 (p 0.79) | 0.70 (p 0.19) |

    No difference between the classes in their relation to Braak; where there is a trend
    (FDR-only, ROSMAP and Mayo) the adaptive gap tracks Braak more. Compatible with adaptive
    genes responding to pathology (compensation; user, 2026-12-23), and equally with both sets
    reading the same disease-related expression shift.
  - ROSMAP last-visit MMSE does separate the clinical groups (no impairment 28.0, MCI 25.6, AD
    dementia 12.9; clock controls 28.2, non-controls 20.2).
  - Limits: nominal p values, many models, no label-shuffle / random-gene null; damaging and
    adaptive gaps are correlated (r 0.45–0.68); ROSMAP cognition is not in the merged metadata
    (read from `ROSMAP_clinical.csv`).
- [x] **Label validation without clock fits (2026-12-23; `scripts/label_validation/`, README
  there; results in `results/label_validation/`).** One check per half of the label.
  - **Age trend: replicates.** BrainSeq phase II is in the clock's training controls
    (`always_train`), so it cannot replicate the calls as they are (an earlier statement that it
    was unused was wrong). Leave-one-cohort-out instead (job 17007009): slopes re-estimated
    without it (2,473 samples, 714 individuals) vs slopes in it alone (413 samples, 247
    individuals, ages 20–84, DLPFC + hippocampus). Same sign in BrainSeq phase II: v6 up calls
    89.0%, down calls 92.6% (no_trend 62.5%); among genes nominally significant there 98%.
    Damaging / adaptive sets: strict 91.9% / 94.2%, lenient 90.5% / 88.1%, FDR-only 92.1% / 89.2%
    (slope correlation 0.70–0.76). Limits: preprocessing (QN target, SVs) fitted with the cohort
    included; the cohort is younger (median 47) and has two regions.
    Fully external check in BrainSeq phase I (the cohort held out of training; 22 individuals,
    DLPFC, ages 21–85; job 17007353, `age_trend_replication_brainSeq_pI/`): same sign for 73.5%
    of the up calls and 75.9% of the down calls (no_trend 57.3%), 94–95% among genes nominally
    significant there; sets 70–81%. Lower than in phase II because 22 individuals give noisy
    slopes, not because of disagreement.
  - **MR sign on held-out outcomes: weak in general, absent for the strict sets.** Label sign
    of a gene vs the MR estimate (same instrument) on outcomes of groups that did not contribute
    to its label; 50% expected by chance; locus-level intervals.

    | Genes | Strict | Lenient | FDR-only |
    |---|---|---|---|
    | All genes with evidence (519 / 1,450 / 2,120) | 52.5% (50.7–54.2) | 52.9% (51.8–54.1) | 52.9% (51.8–53.9) |
    | Same, held-out pairs with nominal z | 57.5% | 59.0% | 59.2% |
    | Genes in the damaging / adaptive sets (114 / 309 / 451) | 49.5% (46.3–52.7) | 52.9% (51.0–54.8) | 52.9% (51.2–54.7) |
    | Same, held-out groups without UK Biobank (LBD, ALS, EAA) | 49.3% (44.1–54.5) | 52.3% (49.0–55.8) | 52.5% (49.6–55.3) |

    By held-out group (FDR-only pool, all genes): ageing 55.0%, intelligence 59.7%, stroke
    56.3%, ALS 54.2%, brain MRI 52.2%, EAA 51.8%, LBD 50.8%, decline 50.3%, AD 47.9%, PD 45.7%.
    So the sign carries a little general information for ageing / intelligence / stroke (where
    UK Biobank overlap may contribute), none for AD or PD (below 50%), and the 114 strict set
    genes show no consistency at all: their labels rest on one outcome each (101 of 114) and do
    not generalise. The damaging / adaptive label of a strict gene is therefore specific to the
    outcome that supported it, not a general "worse ageing" direction.
- [x] **Clocks per outcome family (2026-12-23; `scripts/family_clocks/`, README there;
  `results/family_clocks/family_summary.txt`; roots `results/mr/full/clock_test_v6_fam_<family>/`).**
  Why: the pooled sign does not generalise. Genes with evidence in two families (FDR-only, 102
  genes) have the same class in 51 and the opposite in 51; only ageing–cognition (34 of 45) and
  AD–PD (8 of 8) agree; the strict pooled set is 96% single-family genes. Families
  (`families.tsv`): `ageing` (general ageing traits; kept for comparability with Ying 2024, not
  brain-specific: user, 2026-12-23), `cognition` (intelligence, cognitive decline), `brain`
  (BIG40 traits + MRI brain age gap, which stays here: user). Brain and cognition are the
  brain-relevant families. All jobs completed (06b 17008265 / 17008325 / 17008338).

  Accuracy in held-out controls (genes at fold 0, MAE in years; full clock 4.85):

  | Set | Pooled | Ageing | Cognition | Brain |
  |---|---|---|---|---|
  | Strict damaging | 62, 8.30 | 29, 8.67 | 10, 9.78 | 13, 10.16 |
  | Strict adaptive | 52, 8.16 | 15, 9.43 | 12, 9.55 | 17, 9.59 |
  | FDR-only damaging | 228, 6.98 | 121, 7.33 | 103, 8.23 | 48, 8.79 |
  | FDR-only adaptive | 223, 6.99 | 93, 7.53 | 113, 7.62 | 61, 8.33 |

  Phenotypes (per SD of gap; nominal p; many tests):
  - No family gives a protective adaptive clock: every single-clock association with worse
    cognition or higher Braak is ≥ 1 or not significant.
  - Cognition given pathology, damaging − adaptive: the pooled-strict ROSMAP signal comes from
    the **general-ageing** family (strict: OR 1.49, p 9e-4; MMSE −1.9 points, p 5e-5; MSBB same
    direction, 1.41, p 0.14); not in its FDR-only sets (1.15, p 0.24). The brain and cognition
    families show no difference (ROSMAP strict 0.96 / 0.85; FDR-only 1.19 / 1.02).
  - Braak at the same age, damaging − adaptive: cognition family, strict: damaging tracks Braak
    more in all three cohorts (ROSMAP 1.30, p 0.03; MSBB 1.81, p 0.02; Mayo 1.78, p 0.02), but
    its FDR-only sets go the other way (Mayo 0.53, p 0.01; MSBB 0.61). Brain family: adaptive
    tracks Braak more in ROSMAP strict (0.70, p 0.003) and Mayo FDR-only (0.51, p 0.003), the
    opposite in MSBB FDR-only (1.55, p 0.04). Directions are not consistent between pools.
  - Reading: the strict family clocks rest on 10–29 genes and are imprecise; differences that
    flip between the strict and FDR-only sets of one family are not robust. A random-gene null
    is needed before interpreting any of them.
- [ ] **Interventions (LINCS; user, 2026-12-23):** do lifespan-extending / rejuvenating
  perturbations reverse the damaging age changes and not the adaptive ones? (LINCS extension,
  item 7 of "Next: aim 5".)
  - **Prototype run (2026-12-23; `scripts/lincs/`, README there; `results/lincs/drugs/{NPC,NEU}/`;
    jobs 17023249 / 17023250).** Neural cell types of the Ma'ayan predicted RNA-seq profiles: NPC
    (23,886 QC-passing compound wells, 1,395 DMSO) and NEU (10,875 wells, only 1,086 pass QC, run
    on all wells). Clock score per well = Σ coefficient × log2 expression (not a predicted age);
    change per compound by limma on the scores (batch blocked), doses and times pooled.
  - Gene coverage: 96–100% of the set-clock genes are LINCS genes (no refit needed), but only
    2–3 per strict class and about 10 per FDR-only class are measured landmarks.
  - DrugAge (significant lifespan increase; matched by name or InChIKey skeleton, keys from
    PubChem), effect sizes, AUC < 0.5 = positive compounds lower the score more. NPC, all species
    (101 compounds): nothing (damaging 0.48–0.50, adaptive 0.50–0.52). NPC, rodent-validated (12):
    damaging 0.38–0.41, adaptive 0.48–0.55, damaging − adaptive 0.37–0.45 (p 0.13–0.55): the
    hypothesised direction in the three pools, not significant. With the 8 name-matched
    compounds it was p 0.02–0.04; adding 4 by structure weakened it. NEU: no pattern.
    NPC by species: worm (67 compounds) and fly (41) nothing (all AUC 0.44–0.57, smallest
    p 0.09, strict damaging − adaptive in worm).
  - **Mechanism-of-action classes (plan written 2026-12-24, before any class result;
    `scripts/lincs/05_moa_enrichment.R`, classes in `scripts/lincs/moa_classes.tsv`).** Classes
    from the LINCS moa labels as they are (853 of the 2,429 NPC compounds have one). Primary,
    expected damaging − adaptive lower than the other compounds: IGF / PI3K / Akt / mTOR
    inhibitors, HDAC inhibitors, PPAR-γ agonists, hand-made geroprotector list (sirtuin
    activator, senolytics, glucose lowering; no SGLT-2 inhibitor in the data). Primary, expected
    higher: glucocorticoid agonists. Threshold: two-sided p < 0.05 / 15 = 0.0033 (5 classes × 3
    pools) in the expected direction. Negative controls: serotonin, histamine, adrenergic
    receptor antagonists. Descriptive: parts of the primary classes, statins, COX inhibitors.
    Alzheimer drug classes left out (4 compounds; synaptic targets, progenitor cells).
    **Result (2026-12-24): negative in NPC.** No primary class passes (smallest p in the
    expected direction: HDAC FDR-only 0.047, glucocorticoid FDR-only 0.014; HDAC strict goes the
    wrong way, AUC 0.69, p 0.004). IGF / PI3K / Akt / mTOR (17): AUC 0.41–0.55, p ≥ 0.22, but it
    lowers the strict damaging score (AUC 0.30, p 0.004) and the full clock (0.34, p 0.02).
    PPAR-γ (7) and the geroprotector list (14): AUC 0.45–0.54. Negative controls reach p 0.012–
    0.047 (histamine, adrenergic; lenient and FDR-only), so nominal p values at that level are
    not specific. Statins (7; descriptive): AUC 0.22–0.35, p 0.011 strict. NEU (all wells, 90%
    fail QC; secondary): HDAC FDR-only AUC 0.27, p 0.0002 passes the threshold, but strict goes
    the other way (0.65, p 0.019) and HDAC and PI3K / mTOR inhibitors raise every set clock
    there; not counted. `moa_summary.txt`, `moa_enrichment.tsv`, `moa_members.tsv`.
    Leads kept after discussion with the user (post hoc, not passing the threshold): HDAC
    FDR-only damaging − adaptive below 0.5 in both cell types (NPC 0.37, NEU 0.26; adaptive
    score up); statins strict and FDR-only 0.22 / 0.24 through a higher adaptive score (NPC
    only); PI3K / Akt / mTOR lower strict damaging and the full clock in NPC (mTOR alone: full
    clock 0.21, p 0.008) but raise all scores in NEU. NEU with QC-passing wells only (223
    compounds, 47 controls; `limma_name_pass`): only HDAC testable (5; FDR-only 0.41, p 0.5).
  - **Random gene-set reference for the class contrasts (plan written 2026-12-24, before the
    result; `scripts/lincs/06_random_set_clocks.R`, `07_random_set_lincs.R`,
    `run_random_sets.sh`).** The 400 random pairs per pool of the causal-clock null, refitted on
    all samples keeping coefficients, scored in LINCS, same limma and class AUCs. Tests named:
    HDAC FDR-only damaging − adaptive (NPC, NEU); statins strict and FDR-only damaging −
    adaptive (NPC); PI3K / Akt / mTOR strict damaging clock (NPC). Two-sided empirical
    p < 0.05 / 6 = 0.0083; the leads were chosen after seeing the data, so they count only if
    they pass.
    **Result (2026-12-24, job 17028445; 400 pairs per pool; replicate 0 reproduces the 06b
    coefficients and step 3 to 1e-8): none passes.** HDAC FDR-only: NPC real 0.37 vs null 0.50
    ± 0.16 (p 0.50), NEU 0.27 vs 0.51 ± 0.15 (p 0.095): random splits give HDAC contrasts from
    0.22 to 0.78, so the HDAC result is not specific. Statins (NPC): strict 0.22 vs 0.50 ± 0.13
    (p 0.025), FDR-only 0.24 vs 0.50 ± 0.12 (p 0.040), through the adaptive clock (0.76 / 0.72
    vs null 0.50 / 0.46, p 0.02 / 0.03): nominal, the only lead left, 7 compounds, absent in
    NEU. PI3K / Akt / mTOR strict damaging 0.30 vs null 0.47 ± 0.12 (p 0.14): random
    age-trending sets are lowered too (null mean 0.40–0.47; mTOR alone 0.39–0.50), i.e. these
    inhibitors lower age-trending expression in general in NPC (full clock 0.34; mTOR alone
    0.21), not the damaging genes in particular; in NEU they raise it (null mean 0.57).
    `random_null_summary.txt`, `random_null_moa.tsv` in the two limma folders.
    Background check (user's question, 2026-12-24): 13,129 instrumented genes, 4,539
    age-trending, 801 with an FDR < 0.05 pair, 3,738 background (median 22 pairs per gene, so
    the smallest FDR is rarely near 1: median 0.29, only 5 genes ≥ 0.8). Null redrawn from the
    1,827 used genes with smallest FDR ≥ 0.3 (`01_random_sets.R --bg_min_fdr 0.3`, job
    17029241, NPC, files `*_bgfdr03`): null SD unchanged (median 0.079 both), statins p 0.020 /
    0.015, HDAC 0.52, PI3K / Akt / mTOR 0.19. The spread does not come from sub-threshold MR
    genes in the background.
  - **Drug Repurposing Hub classes (user, 2026-12-25; plan written before any class result;
    `scripts/lincs/08_hub_classes.R`, rules in `hub_class_rules.tsv`, launcher `run_hub.sh`).**
    Hub release 2020-03-24 in `data/lincs/repurposing_hub/`; matched to LINCS by Broad compound
    ID, InChIKey or name (1,003 of the 2,429 NPC compounds; 737 of 2,511 in NEU). Primary
    classes by clinical indication, expected damaging − adaptive lower than the other
    compounds: neurodegeneration (Alzheimer, senile dementia, Parkinson, multiple sclerosis,
    ALS, Huntington), antihypertensives, antidiabetics, lipid lowering (the last three: drugs
    for mid-life risk factors of dementia). Negative controls: infectious disease,
    gastroenterology, dermatology areas. Descriptive: dementia and Parkinson alone, Hub
    statins, the neurology / psychiatry area, depression, schizophrenia. Both the Wilcoxon test
    (step 5) and the random gene-set reference (step 7, the 400 pairs already fitted). 4 classes
    × 3 pools: Bonferroni 0.0042 is below the smallest empirical p of 400 replicates (0.005),
    so a class counts only at p = 0.005 (more extreme than every random pair) in the expected
    direction, in NPC. Caveats known beforehand: the neurodegeneration drugs are symptomatic
    (synaptic targets, progenitor cells); lipid lowering overlaps the statin lead (same
    compounds), so it is not an independent test of it.
    **Result (2026-12-25, job 17061861): no primary class passes, and none goes in the expected
    direction beyond chance.** NPC, damaging − adaptive AUC (strict / lenient / FDR-only) and
    two-sided p against the random pairs: neurodegeneration (20 compounds) 0.62 / 0.64 / 0.70,
    p 0.12 / 0.11 / 0.02, the opposite of expected; antihypertensives (39) 0.53 / 0.63 / 0.65,
    p 0.59 / 0.06 / 0.04, opposite; antidiabetics (10) 0.56 / 0.48 / 0.50, p ≥ 0.43; lipid
    lowering (9: 5 statins + 4 fibrates) 0.39 / 0.51 / 0.45, p ≥ 0.23. Negative controls are
    shifted the same way as the first two (gastroenterology 0.58 / 0.66 / 0.65, p 0.025 lenient;
    infectious 0.62 lenient), and so are depression and the whole neurology / psychiatry area:
    in the lenient and FDR-only pools nearly every Hub class sits above 0.5, i.e. clinically
    annotated drugs as a group differ from the unannotated tool compounds they are compared
    with, whatever their indication. Hub statins are the same 7 compounds as the LINCS
    HMGCR class (0.22 / 0.24, p 0.025 / 0.040): no new evidence. NEU (all wells): nothing (all
    p ≥ 0.22). Files `*_hub` in the two limma folders; match table
    `data/lincs/repurposing_hub/hub_lincs_match.tsv`.
  - To do: random age-trending sets scored in the same way (reference for damaging vs
    adaptive); check the structure matches (estradiol matched to 17-alpha-estradiol by skeleton);
    Drug Repurposing Hub indications (cognition, neurodegeneration); shRNA in NPC; dose
    response; why the lenient damaging score rises and the adaptive falls for most compounds.
- [ ] **Within controls:** association of the damaging and adaptive gaps with pathology burden in
  individuals without a dementia diagnosis (less reverse effect of advanced disease).
- [ ] **Label-shuffle test (is the split arbitrary?).** Same supported genes, damaging / adaptive
  labels shuffled **by locus** (shared signals move together; `locus_tiers.tsv`). Two-sided and
  non-directional: do the two clocks differ in their disease associations more than random splits?
  - Per stratum: same model for every clock (gap ~ diagnosis + sex + batch + RIN + (1 |
    individual)), standardised case effect; the shuffles give the null of that stratum, so
    effects of different strata are on one scale.
  - One summary fixed in advance (proposal: squared difference between the two clocks' effects,
    averaged over the primary strata), computed in the same way for every shuffle: the empirical
    null of the summary accounts for strata sharing individuals and genes.
  - Proposed primary strata (to confirm before running): AD only, within cohort (ROSMAP frontal
    cortex, MSBB regions, Mayo temporal cortex); second primary: trend of the gap with Braak stage
    among cases. Everything else secondary, with FDR.
  - Strict and FDR-only sets; with and without the masked regions / tier C.
- [x] **Random-gene null, strict sets (2026-12-23; `scripts/random_gene_null/`, README there;
  `results/random_gene_null/null_summary.txt`; jobs 17017351–17017353).** 200 random pairs of
  pseudo-damaging / pseudo-adaptive sets per target (pooled strict and the three family strict
  sets), drawn from instrumented up / down genes without any FDR hit and matched gene by gene on
  the number of CV folds called and the direction (same size, up / down mix and stability across
  folds as the real sets); clocks fitted as 06b (real sets refitted with the same code differ
  from the 06b clocks by < 2e-6 y); gaps and phenotype models with the scripts used for the
  real clocks.
  - **Nothing is outside the null.** Single clocks: random age-trending genes associate with
    cognition and with Braak as strongly as the MR-supported sets (real values inside the null,
    most of them below its mean), and are as accurate (e.g. pooled strict damaging MAE 8.30 vs
    null 8.24 ± 0.27).
  - Damaging − adaptive (log odds per SD; real vs null mean ± SD; two-sided empirical p):

    | Target, analysis | Real | Null | z | p |
    |---|---|---|---|---|
    | Pooled strict, ROSMAP diagnosis given pathology | 0.27 | 0.02 ± 0.19 | 1.30 | 0.21 |
    | Pooled strict, ROSMAP MMSE (points) | −1.77 | −0.14 ± 0.87 | −1.87 | 0.07 |
    | Ageing strict, ROSMAP diagnosis | 0.40 | 0.02 ± 0.22 | 1.75 | 0.09 |
    | Ageing strict, ROSMAP MMSE | −1.89 | −0.19 ± 0.97 | −1.76 | 0.09 |
    | Cognition strict, Braak: ROSMAP / MSBB / Mayo | 0.26 / 0.59 / 0.58 | −0.01 ± 0.20 / −0.08 ± 0.59 / −0.03 ± 0.45 | 1.36 / 1.14 / 1.34 | 0.21 / 0.27 / 0.18 |
    | Brain strict, ROSMAP Braak | −0.35 | −0.04 ± 0.19 | −1.66 | 0.10 |

  - The spread of the difference between two random sets (SD 0.19–0.22 log odds in ROSMAP) is
    about 1.5 times the model-based standard error, so the nominal p values (0.04 to 9e-4)
    overstated the evidence. The directions seen before are kept (general-ageing and pooled:
    damaging > adaptive for cognition; cognition family: damaging > adaptive for Braak in three
    cohorts), but none is significant against the null (best: ageing strict, one-sided 0.045).
  - **Combined test across cohorts** (`05_combined_test.R`, `null_combined_summary.txt`): one
    estimate over cohorts (inverse null-variance weights), computed alike for the real sets and
    every replicate. Braak (ROSMAP + MSBB + Mayo), damaging − adaptive: cognition strict 0.34 vs
    null −0.02 ± 0.22 (z 1.67, one-sided p 0.04, two-sided 0.08); brain strict −0.34 (z −1.30,
    p 0.16); ageing 0.17 (p 0.73); pooled 0.05 (p 0.96). Cognition given pathology (ROSMAP +
    MSBB): ageing strict 0.38 vs 0.05 ± 0.21 (z 1.62, p 0.13); pooled 0.23 (p 0.27). Combining
    barely helps because the cohorts' estimates are correlated across replicates (the same
    gene sets are used in every cohort), so agreement between cohorts is not independent
    confirmation: most of the null variance comes from which genes are in the set.
  - Conclusion: with the strict sets, no evidence that the MR-supported genes, or the damaging /
    adaptive split, carry phenotype signal beyond random age-trending genes of the same size.
    Not tested: the weighted FDR-only (`ying`) sets, a combined test across cohorts, label
    shuffles within the supported genes.
- [x] **Pre-specified test: Ying-weighted sets against the random null (written 2026-12-23,
  before running; user decisions of that day). Result below: the hypothesis is not supported.**
  - Hypothesis (one-sided): the damaging gap tracks the phenotype more than the adaptive gap.
  - Tests: (1) Braak stage at the same age, non-controls, ROSMAP + MSBB + Mayo combined;
    (2) cognition given Braak + CERAD, ROSMAP final diagnosis + MSBB CDR combined. Statistic:
    damaging − adaptive (joint model), combined over cohorts with inverse null-variance weights.
  - Sets: **primary = cognition family, Ying-weighted** (all FDR < 0.05 genes of the family,
    elastic-net penalty factor from the causality score |z| × PP.H4: w ∝ (max c + min c − c)^τ).
    Second set: brain structure + cognition merged (`braincog`), same weighting.
  - τ (Ying's rule, tuned inside every replicate so that the null includes the selection): grid
    0, 0.1, 0.3, 0.5, 1, 2; admissible τ = held-out MAE of the damaging and of the adaptive clock
    at most 5% above their MAE at τ = 0; statistic = the largest standardised difference
    (z against the null of that τ) over the admissible τ. Random sets inherit the scores of the
    real genes they are matched to.
  - Null: 400 random pairs per set (as in `scripts/random_gene_null/`). Decision: one-sided
    empirical p < 0.025 on either test of the primary set (Bonferroni over its two tests);
    counting the second set as well, p < 0.0125 (four tests). Everything else is secondary.
  - Known before running: the cognition strict set gave Braak one-sided p 0.04 and cognition
    p 0.70 (exploratory, selected among 8); the weighted cognition set at τ = 0.3 gave nominal
    Braak differences of 1.02 / 0.61 / 0.53 (ROSMAP / MSBB / Mayo), i.e. against the hypothesis
    in two cohorts.
  - **Result (2026-12-23; `results/random_gene_null_weighted/null_combined_summary.txt`; jobs
    17019211–17019213; command in `scripts/random_gene_null/README.md`).** Real weighted clocks
    refitted with the null code match the 06b clocks (< 1e-6 y). One-sided empirical p of the
    best admissible τ (400 random pairs; τ = 2 not admissible, it costs more than 5% accuracy):

    | Set | Braak (3 cohorts) | Cognition given pathology (2 cohorts) |
    |---|---|---|
    | Cognition, weighted (primary) | z −0.61, p 0.72 | z −0.31, p 0.64 |
    | Brain + cognition, weighted | z −0.79, p 0.81 | z 0.05, p 0.53 |

    Neither primary test is near 0.025; the differences are slightly on the adaptive side.
    τ between 0 and 1 changes the combined difference by less than 0.01 (the weights are mild
    for these scores), so the weighting does not matter here. Single clocks: inside the null
    (e.g. cognition damaging MAE 8.24 vs 7.89 ± 0.30 for random sets; adaptive 7.62 vs 7.85).
  - **Conclusion of the validation so far:** with these data there is no evidence that the
    damaging / adaptive split carries phenotype signal: strict sets inside the random-gene null
    (best one-sided 0.04, selected among 8), weighted sets pre-specified and negative. What is
    solid: the age trends replicate; the MR sign is outcome-specific. Open: interventions
    (LINCS), genetically predicted scores (phase 3), label per outcome family for gene-level
    work.
- [x] **Causal clocks (both classes in one clock) against the random null (plan written
  2026-12-23, before the results; jobs 17023144 (fold 2 refitted with 200 GB: 17023404), 17023405, 17023406; `results/random_gene_null_causal/`).**
  - Why: in ROSMAP the lenient causal clock (309 genes at fold 0) associates with cognition at
    the same pathology more than the full clock v6 (diagnosis z 6.4 vs 5.3; MMSE z −7.0 vs −5.9);
    the strict and FDR-only causal clocks do not (z 4.3 / 5.6). Seen in the data, and the best of
    three pools, so exploratory until tested. In MSBB and for Braak the full clock is stronger.
  - Claim tested (does not use the damaging / adaptive direction): genes with MR support carry
    more phenotype signal than age-trending genes without it, at the same set size. Reading (if
    it holds): an older expression state in genes whose level matters for the outcomes; adaptive
    genes mark the damage they respond to, so both classes point the same way as markers.
  - Test: single causal clock, one-sided (real ≥ random), combined over cohorts as in
    `05_combined_test.R`: cognition given pathology (ROSMAP diagnosis + MSBB CDR) and Braak at
    the same age (3 cohorts). Targets `targets_causal.tsv`: pooled lenient, strict, FDR-only
    (weighted, τ 0 and 0.3); 400 random pairs each (the causal clock of a replicate = its two
    random lists together).
  - Decision: the lenient pool was picked after seeing three pools, so one-sided p < 0.05 / 6
    = 0.008 (3 pools × 2 tests) on a combined test; anything else is suggestive at most. ROSMAP
    alone is reported but is where the observation came from.
  - **Result (2026-12-23, 400 replicates, none failed): negative.** Causal clock against random
    sets of the same size, one-sided p: cognition lenient 0.15 (z 1.06), strict 0.65, FDR-only
    0.51–0.53; Braak lenient 0.22 (z 0.81), strict 0.88, FDR-only 0.44–0.46. None near 0.008.
    Random age-trending sets of the same size associate with cognition and Braak about as much
    (lenient: real 0.42 vs null mean 0.35 log odds per SD). `null_combined_summary.txt`.
  - **Same null with a background further from any MR signal (user, 2026-12-25;
    `BG_MIN_FDR=0.3`, jobs 17061040–42, `results/random_gene_null_bgfdr03/`; command in
    `scripts/random_gene_null/README.md`).** Question: do background genes that are related to
    the phenotypes but miss FDR 0.05 widen the null and dilute the result? No. 400 replicates,
    none failed, real sets reproduce the 06b clocks (< 1e-6 y). One-sided p, default background
    → smallest FDR ≥ 0.3. Damaging − adaptive, cognition: strict 0.14 → 0.16 (z 1.08 → 1.00),
    FDR-only τ 0.3 0.21 → 0.19, lenient 0.59 → 0.55; Braak: strict 0.53 → 0.52, FDR-only 0.90 →
    0.93, lenient 0.85 → 0.85. Causal clocks, cognition: lenient 0.15 → 0.21, strict 0.65 →
    0.70, FDR-only 0.51 → 0.76; Braak: lenient 0.22 → 0.34, strict 0.88 → 0.91, FDR-only 0.44 →
    0.67. Null SD of the difference 0.15–0.21 in both; the random clocks from the stricter
    background are slightly more accurate (MAE lower by 0.05–0.15 y) and associate slightly
    more with the phenotypes (null means higher by 0.01–0.03), so the single-clock results get
    a little weaker, not stronger.
- [ ] **TBI (Allen Aging, Dementia and TBI study) as a third cohort for cognition at the same
  pathology (user, 2026-12-24 / 25).** Metadata done; the test itself is not run yet.
  - The 51 individuals / 186 samples in the merged data are the donors without a TBI (51 of the
    54 such donors of the 107; the 3 missing are aged 100+ with dementia; all 53 donors with a
    TBI were left out in the brain clock project).
  - Public donor table in `data/metadata/TBI/DonorInformation.csv` (download command in
    `parse_counts.R`). `scripts/parse_counts/parse_counts.R` now adds to the sample and
    individual metadata (NA for the other substudies): `dementia` (21 demented / 30 not),
    `dsm_iv_clinical_diagnosis`, `nincds_arda_diagnosis`, `nia_reagan`, `cerad_score`,
    `ever_tbi_w_loc`, `education_years`; fills `CERAD` for TBI from the plaque score
    (approximation: not adjusted for age or history); and corrects `diagnosis`, which said
    "traumatic brain injury" for the 43 non-controls: now control 8, no dementia 22, Alzheimer
    Disease 13 (DSM-IV Alzheimer's type), dementia 8 (individuals).
  - Regenerated 2026-12-25 (job 17060878, `scripts/parse_counts/run_parse_counts.sh
    tbi_donor_info`: staging, comparison, then install; previous files and `compare.txt` in
    `results/metadata_backup_2026-12-25_tbi_donor_info/`). `counts_merged.csv` byte-identical
    (not replaced, clock cache kept); sample metadata: only TBI `CERAD` / `diagnosis` and the 7
    new columns; individual metadata: the same, plus `age_sampling` of the 22 BrainSeq phase I
    individuals now rounded to whole years (the script's rounding of 2026-12-21, already
    applied to phase II; the clock reads ages from the sample metadata, which did not change)
    and 27 NABEC row names (not used). `diagn_4BrainClck` unchanged, so **no retraining**:
    clock v6, folds, gaps, age trends and MR are unaffected. The `_not_train` block of
    `parse_counts.R` now runs only if `used_in_clock_training` exists.
  - Not an outside replication (the samples are in the age-trend calls and the clock).
- [ ] **Case vs control in tissue: descriptive only** (per stratum), not a validation of the classes.
- [ ] **Gene sets without AD / PD / LBD outcomes** for every test against those diseases (circularity).
- [ ] **Genetically predicted damaging / adaptive scores** (phase 3): the cleanest test, same
  direction as the MR, cannot be a consequence of disease.
- [ ] Gene-set evidence: independent-evidence lookup for tier B / C genes (rare-variant burden,
  brain / CSF pQTL MR, Open Targets locus-to-gene), tier-A-only versions of the analyses,
  gene-level multiple-testing correction across the 286 exposure × outcome families.
- Power caveat: the strict clocks (62 / 52 genes) have an 8-year error, so a null result would
  not show that the split is meaningless; the FDR-only sets (228 / 223) are better placed.

### Next: clock / GWAS phenotype
1. [ ] REGENIE phenotype / covariate files per cohort (`gap_blup`, INT within cohort, n_regions,
   90+ indicator, diagnosis, PCs); `scripts/gwas/prepare_inptus.sh` is still a stub. After
   genotype QC / PCs. Then per-cohort GWAS + fixed-effects meta-analysis (METAL / REGENIE),
   heterogeneity check.
2. [ ] Sanity check: old global-SVA pipeline vs per-fold SVA case–control gaps.
3. [ ] Audit follow-up (2026-12-20, [report](reports/2026-12-20_audit_code_results.md) section 1; section 2, the gene sets, is under "Next: aim 5": open issue subsection):
   [x] under-20s excluded (see Decisions); [x] 90+ gaps about 4 y too low: 90+ level fitted on the
   100 top-coded control samples (2026-12-21, see Decisions); [ ] cohort-specific age slopes above 70 (proposal: age terms within cohort in the
   GWAS and in the disease × region models); [x] sample map / keep lists rebuilt
   on the clock v6 gaps (2026-12-22); [x] ROSMAP_4 batch
   left out of the gaps (2026-12-21, see Decisions); [x] control definition (resolved 2026-12-21: metadata corrected upstream, clock v6; see Decisions): `is_control` (clock training and residualisation, `cv_utils.R`) is
   `diagn_4BrainClck == "Control"`, which the user called an old-paper variable (2026-12-21); it
   differs from `diagnosis` (control diagnosis but not clock control: ROSMAP 276, MSBB 76, Mayo
   39 individuals; clock control with another diagnosis: MSBB 23 AD, GTEx 45).

### Housekeeping
- [ ] Clock v3 / v4 report in `reports/`; run record in `launch_cv.sh`.
- [ ] Optional cleanup (user): `$LBP_DIR/test_pieces`, eQTLGen trans file and duplicate
  `…BonferroniAdded.txt.gz.1`, GTEx `gtex_all.bcf` intermediate, `scripts/genotypes/env_gwas.lock.txt`
  (superseded by `env/gwas.lock.yml`).
- [ ] Optional cleanup (user): superseded / test outputs:
  `gwas_clock/mr/exposures_test/`, `results/mr/exposures/{metabrain_test,gtex_test}/`,
  `results/age_trend/granular_v2/within_cohort_{shapes,slopes}.tsv.gz` + `within_cohort_summary.txt`
  (replaced by `within_cohort/*_rep1_fold0.*`).
- [ ] Keep the scratch file count well below the 1,000,000 soft quota (`lfs quota -u gsantamaria
  /mnt/scratch`; was 1,099k on 2026-12-15, ~700k after cleanup).

### Done recently
- [x] 2026-12-12 LBP gVCFs verified (493 samples). 2026-12-14 piece-wise joint genotyping validated.
- [x] 2026-12-14 all outcome / exposure downloads complete; `mr` environment (`env/`).
- [x] 2026-12-17 per-fold within-cohort check + final age-trend calls (unadjusted primary,
  cell-adjusted sensitivity); `results/` moved to scratch (symlink).
- [x] 2026-12-17 MetaBrain exposures (5 EUR sets); 2026-12-18 GTEx v10 exposures (13 tissues) and
  exposure-side allele checks 3b / 3c (pass).
- [x] 2026-12-19 positive-control list approved (no GIP1 controls); SMR 1.3.1 installed; MR pilot
  done: 0 primary positive-control FAILs, check 2 passes (item 4).
- [x] 2026-12-20 MetaBrain / GTEx sample overlap per region; training controls per region; unshrunk
  per-region age trends (`07_region_trends.R`): direction shared across regions (item 4).
- [x] 2026-12-15 outcome spec + APOE e4 sign checks (`scripts/mr/00_outcome_spec.R`).
- [x] 2026-12-16 30 outcomes standardised to GRCh38 (`scripts/mr/01_standardise_outcomes.R`); PD (N filter) and
  intelligence (INFO 0.6 on `minINFO`) rerun with per-trait filters.
- [x] 2026-12-16 spline df checked (BIC → df 4, as in v4) + linear gaps added: `03_collect_gaps.R`,
  `recompute_gaps.sh`; four individual gaps in `results/clock_cv_v4/gaps_2026-12-16/` (spline ones
  identical to v4).
- [x] 2026-12-16 `region_map.csv` now written by `scripts/clock_cv/make_region_map.R` (adds
  `macro_region`; tissue → region unchanged from v4).
- [x] 2026-12-16 age-trend arm: pilot (granular chosen) + unadjusted full run, all genes × 16 fits
  (`scripts/age_trend/`, `results/age_trend/granular/`).
- [x] 2026-12-16 deconvolution: Siletti 2023 download (50 dissections, 1.65 M nuclei), per-region
  major-type reference (`01_build_reference.py`), `deconv` env (`env/deconv.yml`, BayesPrism 2.2.3,
  InstaPrism 0.1.6), BayesPrism on all 9,461 samples (job 16843972).
- [x] 2026-12-16 MR validation checks and cell-type attribution uses written into this file.
- [x] AMP-AD MSBB metadata corrections applied (the old "Mayo corrections" item; confirmed 2026-12-16).

## Goal
Genetic determinants of deviation from healthy brain ageing. Phenotype = out-of-sample
transcriptomic age gap (predicted − chronological, residualised on controls), globally and per
brain region; plus disease associations of (regional) acceleration.

### Main aims (agreed 2026-12-08)
**Priority (user, 2026-12-22):** the gap GWAS (aims 1–3) is exploratory, done because the data are
there; with about 2,400 genotyped individuals it is underpowered and is **not the primary
analysis**. The primary line is the damaging / adaptive gene classification and clocks (aim 5).
1. **GWAS of brain transcriptomic age acceleration** (REGENIE): global `gap_blup` (all genotyped
   individuals, ~2,460 with a gap in v4), with per-region gaps as secondary phenotypes.
2. **Age-dependent genetic effects**: SNP × age interaction on the gap, to find variants whose effect
   on acceleration changes with age.
3. **Polygenic score of accelerated ageing** built from aim 1, then **replication in a
   collaborator's large genotype-only cohort with clinical outcomes**: does the PRS predict
   disease / clinical outcomes there?
4. **Functional integration**: link acceleration of specific brain regions, specific diseases, the
   genetic determinants (aims 1–2) and the clock's predictor genes (enrichment, eQTL /
   colocalisation, MR-style causal selection of clock features; see aim 5).
5. **Damaging vs adaptive transcriptomic ageing (MR)**, the expression analogue of Ying et al. 2024
   (Nature Aging, "Causality-enriched epigenetic age uncouples damage and adaptation", in
   `notes.md`; DamAge / AdaptAge). For each clock / age-associated gene: MR effect of its expression
   (cis-eQTL instruments, public brain eQTLs e.g. MetaBrain / GTEx) on public GWAS of ageing traits
   (MRI brain age, cognition, lifespan / healthspan, AD, PD, LBD, ALS, stroke, WMH) + colocalisation;
   age direction = the gene's marginal age trend in our controls, per region (not the elastic-net
   coefficients, which are unstable: 278 genes in all 16 models). sign(MR) × sign(age) →
   damaging / adaptive (as in the paper's 2×2). Then: are clock genes enriched for putatively causal
   genes? Build damaging and adaptive clocks and test them against disease status, stage and region.
   MR directly on the gap is not possible (no strong instruments for the gap; gap as outcome of its
   own clock genes is circular).
   **Extension (agreed 2026-12-16): drug validation on LINCS**, as in the brain clock paper
   (NPC and neuron signatures only). Readouts: the two trained clocks (damaging, adaptive) for
   predicted-age shifts, plus four signed gene-set scores without training (damaging-up,
   damaging-down, adaptive-up, adaptive-down; CMap-style reversal / push), because four separately
   trained clocks on small gene sets may predict age poorly. Hypothesis: DrugAge lifespan-extending
   compounds uncouple the two: damaging age down, adaptive age up or unchanged (adaptive genes are
   protective responses that pro-longevity drugs may enhance, e.g. stress / maintenance
   programmes), and the opposite pattern depleted. Adaptive shifts tested two-sided; primary
   per-compound statistic: damaging shift − adaptive shift (the full clock would partly cancel
   them). Enrichment against matched
   backgrounds (full clock, random gene sets of the same size, adjusted for signature strength /
   TAS and number of signatures), since well-studied compounds have stronger signatures. DEG
   overlap with each gene class for interpretation. First step: check how many damaging / adaptive
   genes are L1000 landmark or well-inferred genes. NPC / neuron DEGs still to compute (the
   metabognn limma pipeline has other cell lines only; reuse it). After the classification.

#### Age-trend arm: design (agreed 2026-12-16; `scripts/age_trend/`)
The "age" half of the damaging / adaptive call: one model per gene (not the elastic-net coefficients:
sparse, arbitrary among correlated genes, signs conditional on the other genes).
- **Data:** exactly the clock's input per fold, rebuilt from each fold's `clock.rds` (its gene filter,
  log2 + quantile normalisation to its target, its SVA projection; SVA fit with age protected).
  Training controls only (age ≥ 20, not top-coded, RIN ≥ 6; cerebellum excluded), as for the clock.
- **Model per gene** (ML, lme4): fixed `sex + substudy_batch` (+ cell proportions), random
  `(1 | individual)` (≈ 3 regions per individual) plus regions, two options compared in the pilot:
  - *granular:* `(1 + age_c | region)`: the v4 / paper regions (16 with training controls), random
    intercept and age slope per region (per-region slopes = fixed + BLUP).
  - *nested:* `(1 + age_c | macro_region) + (1 | macro_region:region)`: regions pulled towards their
    macro-region (`macro_region` in `scripts/clock_cv/region_map.csv`, written by
    `make_region_map.R`: frontal, cingulate, temporal_limbic, subcortical, substantia_nigra,
    spinal_cord); age slopes at the macro level only. Idea: borrow across cohort-exclusive
    regions so region and cohort separate better (the cohort–region layout is already connected
    through frontal cortex / frontal pole / caudate / temporal cortex, so both are identifiable).
  - Decide on the pilot (1,000 random genes, rep 1 fold 1; `pilot_compare.R`): share of genes with
    a clearly non-zero macro-region variance, BIC, and agreement on the global age effect (slope
    sign, t correlation, BH 5% calls). Keep granular unless nested is clearly better and changes calls.
  - Caveat for either: cohort-exclusive regions are also age-window exclusive (GTEx-only regions
    20–70; MSBB regions, PCC, temporal cortex 60–90), so their slopes are late-life, one-cohort
    slopes. The global (fixed) age effect is primary; per-region slopes secondary, reported with
    cohort and age range.
- **Significance:** LRT of `ns(age, 4)` vs no age (4 df; df as BIC chose for the gap).
  **Direction:** linear slope (`age_c`, per 10 years) from the same random-effect structure.
- **Non-monotonic flag:** Mann–Kendall (Kendall's τ of covariate-residualised expression, averaged per
  individual, vs age) separately below / above 50 years; flagged if both segments are significant
  with opposite signs; supported by the spline shape (share of the fitted curve going against the
  main direction, age of the extremum) and the spline-vs-linear LRT. Flagged genes are set aside
  (or classified by their late-life slope; decide once we see how many).
- **Cell composition:** unadjusted = primary (bulk eQTL exposures and the bulk clock include
  composition shifts with age); adjusted (cell proportions as fixed covariates) = secondary, report
  how many classifications change. Proportions by deconvolution with a **snRNA-seq reference per
  region** (sn is fine: only proportions are needed); candidate reference: Siletti 2023 human
  whole-brain atlas (dissections per region), SEA-AD for cortex; major types only. Label-free, so
  run once on all samples.
- **Leakage rule:** the trends that select genes for the CV damaging / adaptive clocks are computed
  in each fold's training controls only, and fold k's clock uses only fold k's classification (no
  averaging across folds for this: every sample is in training in the other folds). The **full fit
  (fold 0, all controls)** gives the reported classification (biology, LINCS, phase 3 weights);
  report the stability of each gene's class across the 15 fold-wise fits.
- If the pilot favours nested, the v4 gap BLUP could be recomputed with the same structure (later).
- **Pilot result (2026-12-16, job 16840601; `results/age_trend/pilot/pilot_comparison.txt`):** 1,000
  random genes, rep 1 fold 1 (2,637 samples, 837 individuals, 18 regions / 8 macro regions in training).
  BIC favours granular in 87% of genes (nested in 4%; median ΔBIC +7.3 for nested); nested is singular
  more often (73% vs 55%; singular = a region slope variance at ~0, harmless for the fixed effect).
  Global age effect agrees: slope t r = 0.97, sign concordance 99.6% among significant genes; BH 5%
  calls: granular 233, nested 176 (166 shared; nested has larger SEs from the 8-level macro slope).
  Direction: Mann–Kendall sign = slope sign in 99.5% of significant genes. Non-monotonic: 31 / 233
  significant genes have a non-significant linear slope (28 of them curved by the spline shape), the
  MK segment flag catches only 5 (break at 50) → flag rule to refine. Cost: ~0.5 s / gene (granular),
  ~15–20 min per fold for all genes on 32 cores. **Decided (2026-12-16): granular** `(1 | individual) +
  (1 + age_c | region)`; nested not pursued (worse BIC, more singular, fewer discoveries, same directions).

#### MR validation checks (agreed 2026-12-16; run in the pilot, repeat on the full run)
Checks that the exposure side is coded right and that MR signs are trustworthy, before any
damaging / adaptive call is interpreted:
1. **Positive controls:** a handful of genes with well-established colocalised eQTL–disease links
   and a known direction (expression up → risk up or down). The direction of each must come out right
   in every eQTL source (MetaBrain, GTEx v10, Bryois where the gene is tested, eQTLGen). Pick them
   from the primary coloc / MR papers and record gene, outcome, expected sign and reference here
   before running, so the check is not tuned after seeing results. Candidates to verify: GPNMB
   (PD; risk allele raises expression), the 17q21 MAPT / KANSL1 locus (PD), and established AD
   loci with brain eQTL colocalisation (e.g. BIN1, CD33, ACE, PILRA); keep those whose direction
   is consistent across the literature.
   **No positive controls for GIP1 or the other ageing composites (decided 2026-12-19).** No gene has
   an independently established direction of *brain expression* on GIP1. The strongest ageing loci
   are coding (APOE), act outside brain (LPA), act through behaviour (CHRNA3/5), or have no settled
   gene and direction (FOXO3, CDKN2B-AS1, HLA). Timmers 2022 gives directions for plasma proteins
   only (pQTL MR), which can differ from brain mRNA in molecule and tissue, so they cannot act as
   known answers. Allele coding and MR signs are validated on AD / PD (same harmonisation for every
   outcome); for GIP1 the sign check is check 2 (MetaBrain vs GTEx cortex). Overlap with Timmers'
   protein MR hits may be reported descriptively, not as pass / fail.
   **Positive-control list: APPROVED 2026-12-19** (user: enough controls to verify the pipeline;
   APH1B missense question and the two unverified PMC IDs stay open, both secondary). All 5 primary
   controls are cortex eGenes in MetaBrain with 142–833 SNPs at p < 5e-8; SPI1 and BIN1 have none
   (myeloid eQTLs), checked on the eQTL side only. Expected sign = MR estimate
   on the disease outcome (+ = higher expression → higher risk). Fixed before any MR is run.
   Bulk-brain controls (MetaBrain, GTEx):

   | Tier | Gene | Outcome | Expected | Evidence |
   |---|---|---|---|---|
   | primary | GPNMB | PD | + | rs199347 risk allele raises GPNMB mRNA in all brain regions (allele-specific expression too); coloc strongest in caudate. Murthy 2017 *Neurogenetics* (doi 10.1007/s10048-017-0514-8); PMC9870036 |; Kia 2021 supp. (`data/eqtl/positive_controls/kia_2021/`) s003: coloc in 17 brain sets (PP.H4 0.76–0.97), eQTL × PD beta at the top coloc SNP + in all 17; FUSION TWAS z +6.3 to +8.6 (s004)
   | primary | CD38 | PD | − | coloc + TWAS replicated in GTEx brain and a second brain eQTL set (Kia 2021 *JAMA Neurol* 78:464, PMC7851759); MR / coloc: protective (Gu 2023 *npj Parkinson's Dis*, doi 10.1038/s41531-023-00591-0); brain proteome MR: lower CD38 → higher risk |; Kia 2021 supp. (`data/eqtl/positive_controls/kia_2021/`) s003: coloc PP.H4 0.86–1.00 in 6 brain sets (GTEx cortex 1.00), direction − in all 6; TWAS z −9.6 (CMC, s004)
   | primary | RAB29 (RAB7L1) | PD | + | Kia 2021 supp. (`data/eqtl/positive_controls/kia_2021/`) s003: coloc PP.H4 0.81–1.00 in 10 brain sets (GTEx cortex 0.99, substantia nigra 0.99, cerebellum 1.00), eQTL × PD beta + in all 10; TWAS z +8.1 (CMC, s004) |
   | primary | GRN | AD | − | Bellenguez 2022 *Nat Genet* supp. (`data/eqtl/positive_controls/bellenguez_2022/41588_2022_1024_MOESM4_ESM.xlsx`): lead rs5848, risk allele T (minor, OR 1.07, ST5) lowers GRN in every brain eQTL set (slope −0.17 to −0.44, ST22); eTWAS z −6.7 to −7.4 in 6 brain panels (ST26); eQTL coloc PP.H4 1.00 Mayo TCX, ROSMAP DLPFC, MSBB BA10, 0.97–0.98 BA36 / BA44 (ST24); not in microglia (MiGA PP.H4 ~0.06) |
   | primary | ACE | AD | − | cortical ACE eQTL colocalises with AD; MR: higher expression protective (*Neurol Genet* 2022, PMC9425221; Zheng 2025 *Alz Res Ther*, doi 10.1186/s13195-025-01671-4) |
   | secondary | APH1B | AD | + | Bellenguez 2022 supp.: eTWAS z +7.7 to +9.5 in GTEx cortex / frontal cortex / hippocampus and ROSMAP DLPFC (ST26), but −2.4 in GTEx BA24; coloc PP.H4 1.00 Mayo TCX, 0.999 ROSMAP DLPFC, ≤ 0.46 elsewhere (ST24); no lead-variant eQTL row to cross-check the allele (ST22), and the lead rs117618017 may be a missense variant (to check). Secondary until then |
   | secondary | CTSB | PD | − | Kia 2021 supp. (`data/eqtl/positive_controls/kia_2021/`) s003: coloc PP.H4 0.86–0.95 in GTEx nucleus accumbens, cerebellum, putamen, caudate (not cortex), direction − in all 4; expression TWAS z −7.5 (CMC), −6.1 (GTEx accumbens) (s004); splicing TWAS mixed signs (s004 / s006, not used). Informative for basal ganglia / cerebellum only |
   | secondary | TMEM163 | PD | + | Kia 2021 supp. (`data/eqtl/positive_controls/kia_2021/`) s003: coloc PP.H4 0.80 (Braineac FCTX), 0.78 (GTEx hypothalamus), direction + in both; TWAS z +7.1 (CMC), +3.4 (GTEx cerebellum) (s004). Borderline coloc |
   | secondary | WDR6 | PD | − | Kia 2021 supp. (`data/eqtl/positive_controls/kia_2021/`) s003: coloc PP.H4 0.76–0.96 in 10 brain sets, direction − in all 10; TWAS z −3.4 to −5.4 (s004). Dense 3p21 locus, several candidate genes |
   | secondary | LRRK2 | PD | + | rs76904798 risk allele T raises LRRK2 in monocytes and microglia, not in other cell types (Langston 2021 bioRxiv 10.1101/2021.01.15.426824; review PMC11492021); may be diluted in bulk brain |
   | secondary | SPI1 | AD | + | protective rs1057233 G lowers SPI1 in monocytes / macrophages (Huang 2017 *Nat Neurosci* 20:1052, doi 10.1038/nn.4587); myeloid eQTL |
   | secondary | CD33 | AD | + | protective allele lowers full-length CD33 in brain via exon 2 skipping (PMC3706457; PMC3742922); total mRNA effect inconsistent |
   | secondary | BIN1 | AD | + | risk insertion raises BIN1 in brain (Chapuis 2013 *Mol Psychiatry*, PMID 23399914); other studies find no or discordant eQTL; signal in a microglial enhancer |
   | secondary | LRRC37A / LRRC37A2 | PD | − | protective 17q21 sub-haplotypes raise LRRC37A/2 copy number and expression (Bowles 2022 *Mol Neurodegener*, PMC9284779); copy-number region |

   Direction pending: added as controls only if the source papers' tables give a clear direction
   (TWAS z / MR sign). Otherwise they stay out.
   - PD: resolved from the Kia 2021 supplementary (2026-12-19; tables above). Direction = sign(eQTL
     beta × PD beta) at the top coloc SNP, both aligned to the eQTL effect allele (s003), checked
     against the FUSION TWAS z (s004). Orientation confirmed on GPNMB (+ in all 17 coloc rows, TWAS z
     > 0) and CD38 (− in all 6, TWAS z < 0). Excluded: TMEM175, SNCA (TWAS z of both signs across
     models / panels); LRRK2 has no brain coloc in Kia (consistent with a microglia-only eQTL).
   - AD: APH1B and GRN resolved from the Bellenguez 2022 supplementary (2026-12-19; tables above).
     TWAS orientation checked on GRN: risk allele × eQTL slope gives the same sign as the eTWAS z, so
     z > 0 = higher expression → higher risk. Its ST22–ST30 cover only the paper's new loci, so ACE,
     BIN1, CD33, SPI1, CASS4, CR1, MS4A4E are not in them.
   - The PMC IDs PMC12187977 and PMC12288883 and the exact PP.H4 values in the candidate tables
     (user, 2026-12-19) are not verified yet: check before citing.

   Cell-type controls, for the Bryois single-nucleus step (microglia), not bulk: BIN1, CASS4, CR1,
   MS4A4E (microglia / myeloid coloc), SPI1, LRRK2. Directions to be fixed before that step.

   Dropped: PILRA (AD signal is the G78R missense, not an eQTL; Rathore 2018 *PLoS Genet*,
   PMC6235402); MAPT / KANSL1 (several genes and haplotypes, no single settled direction).

   Rule: a primary control that is instrumented and colocalises (PP.H4 above the pilot threshold)
   must have the expected sign. A wrong sign stops the analysis until the cause is found. Secondary
   controls are reported, and count only if instrumented and colocalised. Not instrumented / no coloc
   = uninformative, not a failure.
2. **Cross-source concordance:** for genes instrumented in both MetaBrain and GTEx (same tissue
   where possible: cortex), the MR estimates on each outcome should agree in sign far beyond chance:
   sign concordance among genes significant in either source (binomial test vs 50%), and
   correlation of the Wald ratios / IVW estimates. Low concordance points to allele-coding or
   gene-ID problems in one source, not biology.
3. **Exposure-side allele sign check** (the outcome APOE e4 check extended to the eQTLs): per
   source, after harmonisation to GRCh38 `CHR:BP:REF:ALT` with A2 = effect allele: (a) effect-allele
   frequency vs 1000 Genomes EUR frequency of the same allele (r ≈ 1; a cluster at 1 − f flags
   flipped alleles); (b) a few canonical eQTLs with a documented effect allele, e.g. ERAP2
   rs2248374 (G allele: alternative splicing and NMD, near-absent ERAP2), checked for the expected
   sign in every source that tests the gene; (c) for the top eQTL of genes shared between sources,
   sign agreement of the eQTL betas themselves (should be ~100%); (d) palindromic SNPs (A/T, C/G)
   with MAF > 0.4 dropped or checked by frequency.

### Phases (2026-12-08)
| Phase | Content | Needs | Collaborator |
|---|---|---|---|
| 1. Expression story (can start now) | Aim 5 + regional acceleration × disease / stage | clock v4, public eQTL + GWAS summary stats; no paired genotypes needed | no |
| 2. Genomics | Own cis-eQTLs per region, age- and disease-dependent eQTLs; external neurodegeneration PRSs vs gap **in controls only** (avoids circularity, ~810 genotyped controls; also vs Braak/CERAD in controls); gap GWAS | merged WGS (LBP calling, QC, KING, PCs) | no |
| 3. Replication | Send score weights (gap PRS and/or genetically predicted damaging / adaptive clocks); collaborator computes them on their genotype-only cohort and tests clinical outcomes | phases 1–2 | yes: contact during phase 2 (only weights are exchanged, no data) |

#### Phase 3: genetically predicted damaging / adaptive scores (agreed 2026-12-16)
How the collaborator computes the aim 5 classes from genotypes alone (only weights are exchanged):
1. **Predict each class gene's expression from cis-SNPs**: Ê_g = Σ_s w_{s,g} · SNP_s. Weights, in
   order of preference: (a) our own elastic-net models per gene on cis-SNPs, PredictDB-style, with
   cross-validation; keep genes with decent performance (e.g. CV r² > 0.01 and significant);
   (b) PredictDB GTEx brain models; (c) top eQTL only (one SNP per gene, MetaBrain beta): crude
   but robust. One score per individual is needed, so the regional data are collapsed before
   fitting, chosen up front: the **average** expression across an individual's regions, or the
   individual **BLUP** from `expression ~ region + (1 | individual)` (as for `gap_blup`). Fit
   on this individual-level expression.
2. **Combine genes into a class score**: Damaging = Σ_{g ∈ damaging} a_g · Ê_g (same for
   adaptive). Gene weights a_g: **age-trend direction / slope in our controls** (preferred:
   independent of any disease GWAS). MR estimates give a stronger score but make it partly a
   restricted PRS of the outcome GWAS: circular if tested on the same disease in a cohort that
   overlaps that GWAS. Not the elastic-net clock coefficients (unstable).
3. **Collapse to per-SNP weights**: W_s = Σ_g a_g · w_{s,g}; the collaborator scores it like a
   PRS (`plink --score`). Neighbouring genes share cis-SNPs, whose contributions add up: check
   the contribution per locus so that one region (e.g. APOE / TOMM40) does not dominate.
   Weight file: rsID, GRCh38 position, effect / other allele, weight; ask the collaborator's
   ancestry (models are trained mostly on European-ancestry individuals).
4. **Test in their cohort**: damaging and adaptive scores vs clinical outcomes, jointly with APOE
   and an AD / PD PRS (does it add anything?), with and without the APOE region.
Needs: merged, QC'd genotypes (phase 2) for (a); the classification from aim 5.

Novelty check (quick web search, 2026-12-08; not systematic, repeat before writing up): no brain
transcriptomic clock with MR-based damaging / adaptive classification found, and no GWAS of brain
transcriptomic age (only an old cerebellum methylation-age GWAS). Related: Ying 2024 (blood
methylation); blood eQTL MR on lifespan (16 genes); sc-eQTL MR on epigenetic age acceleration;
SMR of brain genes on epigenetic age; MRI brain-age GWAS (Nature Aging 2025, 59 loci: usable MR
outcome); age effects on eQTLs in GTEx; MetaBrain already pools AMP-AD RNA-seq + genotypes for eQTLs.

### Feasibility notes (2026-12-08; to revisit once ancestry / QC numbers exist)
- N ≈ 2,460 (of whom ~810 controls), four WGS cohorts, mixed diagnoses. At p < 5e-8 with 80% power,
  only variants explaining ≳1.6% of the gap variance are detectable: expect few or no new loci,
  except large-effect ones (APOE is the likely one, partly through case status).
- Case status drives the gap (cases +2–4 y), so disease-risk loci can appear as "ageing" loci.
  Run both: all individuals adjusted for diagnosis, and controls only (sensitivity).
- Genome-wide SNP × age interaction is underpowered (interactions need several times the N of main
  effects) and age here is age at death/sampling, confounded with cohort and survival (90+). More
  realistic: interaction for a few candidates (APOE, top hits) and PRS × age.
- A PRS from N ≈ 2,500 will explain little variance (≈0.1–0.5% expected): replication needs the
  collaborator cohort to be large (tens of thousands for disease outcomes), and APOE should be
  analysed in and out of the score.
- Better-powered complements: (a) existing large-GWAS PRSs (AD, PD, longevity, epigenetic clocks,
  MRI brain age) tested against the gap in our data; (b) a genetically predicted clock (eQTL
  weights, PrediXcan-style, applied to the clock genes) that the collaborator can compute from
  genotypes alone, independent of our GWAS power; (c) aim 4's phenotype-level analyses (regional
  acceleration × disease) use all ~8,600 samples and are well powered.
- Power of phase 2 parts differs: cis-eQTL main effects are well powered (eQTLs often explain
  5–50% of a gene's expression; GTEx found thousands of eGenes per brain region with N ≈ 150–250, we
  have ~300–1,700 genotyped individuals per region). Age- / disease-dependent eQTLs: moderate (best
  in frontal cortex, the largest region). External PRS vs gap in ~810 controls: detects r ≳ 0.1
  only. Gap GWAS: low (see above).
- Bulk age trends partly reflect cell-composition change: adjust with deconvolution, and consider
  single-nucleus data (e.g. ROSMAP snRNA-seq, SEA-AD, ASAP) + brain cell-type eQTLs for a
  cell-type-resolved version of aim 5 (extension, not first step).

#### Cell-type attribution (extension, added 2026-12-16; `scripts/deconvolution/`)
Deconvolution serves more than the age-trend adjustment, hence its own directory:
1. **Age-trend adjustment** (aim 5): cell proportions as covariates (secondary analysis).
2. **Where does acceleration / deceleration in disease sit?** Per-sample proportions in cases vs
   controls, and gap ~ diagnosis with and without proportions: is regional acceleration in AD / PD /
   ... explained by composition shifts (neuron loss, gliosis), or present at fixed composition?
   Cell-type-specific signal: clock genes / damaging / adaptive genes by the cell type that expresses
   them (Siletti markers), and gap–proportion interactions per region.
3. **Cell type of the causal genes:** Bryois 2022 single-nucleus eQTLs (8 cell types) as exposures
   in the MR / coloc (aim 5): a gene's damaging / adaptive effect attributed to the cell type whose
   eQTL colocalises.
Reference: Siletti 2023 human brain atlas (snRNA, ~100 dissections; one h5ad per dissection on
CELLxGENE), matched to our regions (`00_siletti_download.sh`). Caveats: 3 male donors aged 29–50
(our controls reach 100: cell states change with age, e.g. microglia / astrocyte activation); no
white-matter or BA10 dissection. Sensitivity: SEA-AD (MTG, DLPFC; older donors incl. controls) for
cortex. Major types only (excitatory / inhibitory neurons, astrocytes, oligodendrocytes, OPCs,
microglia, vascular).
- **Done 2026-12-16 (BayesPrism 2.2.3; details in the
  [report](reports/2026-12-16_aim5_inputs_age_trend_deconvolution.md)):**
  - Reference: `01_build_reference.py`, 2,303–7,735 nuclei per region (≤ 300 per state); white
    matter uses frontal cortex.
  - Run: `02_bayesprism.R` per region, 9,461 samples. Region patterns are plausible: striatum has no
    excitatory and is mostly inhibitory, the cerebellum is excitatory, and spinal cord / substantia
    nigra are oligodendrocyte-rich.
  - Known biases: cortical inhibitory (.01–.08) and OPC (~.01) are low; vascular is high (.20–.26 in
    amygdala / striatum); oligodendrocytes are low in cortex.
  - Proportions are RNA fractions, not cell counts: use them as within-region covariates, not
    absolute numbers.
- Possible extra RNA-seq: ASAP CRN Cloud (Zenodo 20186059; PD post-mortem bulk/sc/spatial RNA-seq).

### External summary statistics for aim 5 (updated 2026-12-16)
Downloads live on scratch: `/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl/`
(folder holds outcome GWAS despite its name). Commands and sources: `download_notes.md` there.
Record md5s there and check files with `gzip -t` / `unzip -t`.

**Outcome GWAS: core ageing traits (Ying et al. 2024 set; decide damaging vs adaptive)**. All GRCh37.
Sign convention for all outcomes: + = worse ageing; `flip` per trait in `scripts/mr/outcomes.tsv`
(written by `scripts/mr/00_outcome_spec.R`, which also checks the APOE e4 direction in every file).
All 30 outcomes standardised to GRCh38 (2026-12-16; `scripts/mr/01_standardise_outcomes.R`, files in
`gwas_clock/mr/outcomes_grch38/`, per-trait summaries in `results/mr/standardise/`); PD and intelligence rerun 2026-12-16 with per-trait filters (`n_min_frac`, `info_min` in the spec).

| Trait | Source | Status | Notes |
|---|---|---|---|
| Aging-GIP1, GIP1-adj | Timmers 2022, DataShare 10.7488/ds/2972 (`_alltraits` files) | downloaded | PC1 of 6 traits; per-trait columns in SD units |
| Healthy ageing (multivariate) | Timmers 2020, DataShare 10283/3599 | downloaded | `beta1/se/p`; also has univariate healthspan/lifespan/longevity columns (SNP intersection only) |
| Parental lifespan | Timmers 2019, DataShare 10.7488/ds/2463 (`DS_10283_3209.zip`) | downloaded | −logHR (positive = longer life) |
| Longevity (90th pct) | Deelen 2019, GWAS Catalog GCST008598 | downloaded | logOR; 99th pct (GCST008599) optional sensitivity |
| Healthspan | Zenin 2019, Zenodo 1302861 | downloaded | logHR, + = shorter healthspan (checked 2026-12-15 with APOE e4 and the Timmers 2020 file; not −logHR as noted before) |
| Frailty index | Atkins 2021, figshare 10.6084/m9.figshare.9204998.v3 | downloaded | higher = frailer |
| Self-rated health | Neale lab UKB round 2, field 2178 (+ `variants.tsv.bgz`) | downloaded | 1 = excellent … 4 = poor (+ = worse); no rsIDs in main file |

Rule: use the original single-study files for the single traits (full SNP coverage, own p / EAF / N);
the combined files only for GIP1 and healthy ageing, and to cross-check harmonisation. One source per trait.
UKB-based outcomes overlap each other: agreement between them is not replication.

**Outcome GWAS: biomarker annotation (not used for the classification)**

| Trait | Source | Status | Notes |
|---|---|---|---|
| Epigenetic age acceleration (IEAA, EEAA) | Gibson 2019, DataShare 10.7488/ds/2631 | downloaded | IEAA preferred; higher = older; GRCh37; use `meta_*` columns (meta-analysis incl. GS), no N column |
| Telomere length | Codd 2021 | not downloaded | ambiguous direction (CVD vs cancer); optional |
| mLOY | Thompson 2019 | skip | male-only, blood clonal expansion |

**Outcome GWAS: brain / disease (main contribution: do the classes matter for brain disease?)**

| Trait | Source | Status | Notes |
|---|---|---|---|
| MRI brain age gap | Jawinski 2025, Zenodo 14826943 | downloaded | `full.eur.{gwm,gm,wm}` (N≈54,900) + `pgsweights.gwm` (SBayesRC, for a brain-age PGS in our controls); skip discov / replic / multi; positive = older brain |
| Alzheimer's | Bellenguez 2022, GWAS Catalog GCST90027158 (stage I; 39,106 cases + 46,828 proxy cases + 401,577 controls) | downloaded | GRCh38 with rsIDs (no liftover); proxy cases shrink ORs; filter low `n_cases`; exclude / flag APOE region (chr19 ~44–46 Mb) |
| Parkinson's | Nalls 2019, GWAS Catalog GCST009325 (original GRCh37 + harmonised GRCh38 with rsIDs) | downloaded | per-SNP N is bimodal (58% of SNPs from only a few small studies, N ≤ ~12k, λGC 0.81): filtered to N ≥ 50% of max (`n_min_frac` 0.5, 2026-12-16): 7.26 M SNPs, median N 469k, λGC 1.07, 3,348 GW hits; public version without 23andMe (N = 482,730) is enough (decided 2026-12-09); the IPDGC link (pdgenetics.org) is dead, domain now a spam site: don't use; filter low `N_cases` SNPs; newer GP2 / FinnGen meta-analyses if PD becomes central |
| Lewy body dementia | Chia 2021, GWAS Catalog GCST90001390 (2,591 cases, 4,027 controls) | downloaded 2026-12-14 (md5 OK) | GRCh38; many variants lack rsIDs in the original (harmonised file adds them); small: wide CIs |
| ALS | van Rheenen 2021, GWAS Catalog GCST90027164 (EUR only; 27,205 cases, 110,881 controls) | downloaded 2026-12-14 (md5 OK) | GRCh37 with rsIDs; `N_effective` per SNP |
| Stroke | GIGASTROKE, Mishra 2022, GWAS Catalog GCST90104539 (any), GCST90104540 (ischaemic), GCST90104543 (small vessel), EUR | downloaded 2026-12-14 (md5 OK) | GRCh37 without rsIDs (harmonised files add rsIDs, GRCh38); effect allele = risk allele; small vessel closest to brain |
| Cognition | Savage 2018, GWAS Catalog GCST006250 (intelligence, N = 269,867) | downloaded 2026-12-14 (md5 OK) | `minINFO` = lowest INFO across cohorts, authors already filtered at 0.6: `info_min` 0.6 for this file (2026-12-16; 0.8 dropped 23% incl. APOE): 9.27 M SNPs, λGC 1.46, APOE e4 → lower intelligence (z 2.2); GRCh37 with rsIDs; standardised beta from Z |
| Cognitive decline | Schoeler 2025, GWAS Catalog GCST90565846 (UKB global cognitive decline, log-difference score, N = 103,938; baseline 836, per-test 848–852 optional) | downloaded 2026-12-14 (md5 OK) | original GRCh37 without rsIDs (harmonised GRCh38 + rsIDs); REGENIE; + = more decline (checked 2026-12-15: Methods + APOE e4); physical decline GCST90565847 (grip, FEV1, height; N 72,220) downloaded 2026-12-15 (md5 OK); low h², few loci: low power |
| Brain imaging (volumes, WMH) | UKB BIG40, Smith 2021, GWAS Catalog GCST90002426–GCST90006360 (one per IDP; discovery N≈21k) | downloaded 2026-12-14 (md5 OK) | BIG40 server 403 (Dec 2026): use the Catalog; chosen: WMH 3862, grey 2430, brain 2434, hippocampus L/R 2444/2445, lateral ventricles L/R 2616/2633; GRCh37, no EAF |

**Exposure: brain cis-eQTLs (full summary statistics needed, not only top hits)**

| Source | Use | Status |
|---|---|---|
| MetaBrain (cortex EUR ~2,700; cerebellum, basal ganglia, hippocampus, spinal cord) | main exposure; already pools AMP-AD, GTEx, NABEC | downloaded 2026-12-11 (all 7 sets incl. cortex AFR / EAS, 315 files, 39 GB, md5 OK); GRCh38 |
| eQTL Catalogue r8: **GTEx v10** brain tissues (13, N 180–298; QTD000146–QTD000206) | second source; regions MetaBrain lacks | downloaded 2026-12-11 (13 tissues, 40 GB, sizes match server; was ~45 GB est. `*.all.tsv.gz`; GRCh38, rsIDs; effect allele = alt); ROSMAP / CommonMind / BrainSeq also there but already in MetaBrain |
| Bryois 2022 single-nucleus eQTLs (Zenodo 6104982, CC-BY) | cell type driving each gene | downloaded (3.9 GB, md5 OK); no SE column (derive from p); alleles in `snp_pos.txt.gz` |
| eQTLGen (blood) | comparison only | optional; full cis file + allele-frequency file downloaded 2026-12-14 (Z only, GRCh37: beta / SE = Z / √(2p(1−p)(N+Z²)) as in their SMR README) |

Own cis-eQTLs (phase 2) are not needed to start: they would largely duplicate MetaBrain. They add
age- / disease-dependent eQTLs, LBP (living tissue) and region-specific validation.

## Where we are (checked against the files 2026-12-16)

| Workstream | State | Details |
|---|---|---|
| Metadata / ID harmonisation | Done: duplicates and NABEC names (Nov 12); AMP-AD's MSBB metadata corrections (age, Braak, CERAD and other fields) applied | The November note said "Mayo": it was MSBB (confirmed by the user 2026-12-16) |
| Clock cross-fitting (`scripts/clock_cv/`) | **v4** run 2026-12-08 (job 16602946; OOF controls MAE 4.71 y, r 0.897); `results/clock_cv_v4/` (`run_info.txt` records inputs + code md5) | v4 used `genotyped_individuals.txt` and the life table: NABEC (214) and top-coded (758) individuals now have gaps; 2,766 individuals with `gap_blup`, 2,463 of them genotyped. Report not written yet (v2: [2026-11-17 report](reports/2026-11-17_clock_cv_v2_all_genes.md)) |
| Genotypes (`scripts/genotypes/`) | Inventory, AMP-AD liftover, GTEx / NABEC prep, sample map with all four cohorts (2026-12-02); LBP re-calling: gVCFs done (12-12), joint genotyping running | sample map must be rerun with v4 gaps (to-do) |
| QC / KING / PCs | Not started | Per-cohort GWAS + meta-analysis (decided 2026-12-16): no full merge or imputation; light merge of shared common sites for KING / PCs only |
| GWAS (REGENIE) | Not started | `scripts/gwas/prepare_inptus.sh` is a stub |
| Aim 5 (MR, `scripts/mr/`) | 30 outcomes standardised to GRCh38; LD reference built; final age-trend calls (`results/age_trend/granular_v2/calls_final_*`, cell-adjusted in `granular_cell_v2`); BayesPrism proportions; MetaBrain + GTEx v10 exposures harmonised, allele checks 3b / 3c pass | MR pilot running (GIP1 / AD / PD × MetaBrain + GTEx cortex); then thresholds, full run; Bryois / eQTLGen exposures |

Resolved since the November status (blocking issues for v3, all handled in v4): NABEC out-of-fold
gaps (`GENOTYPED` passed), top-coded individuals' gaps (`--life_table`), NABEC added to the sample
map. LBP samples with missing ages (274 in November): none left in `sample_metadata_merged.csv`
(515 LBP samples, all with an age).

## Decisions taken
- Control definition corrected, clock v6 launched (2026-12-21). `diagn_4BrainClck` (stricter than
  each cohort's diagnosis: Braak thresholds etc.) defines the clock controls. Two errors fixed
  upstream by the user: MSBB controls were defined on the uncorrected Braak / CERAD (Aug 2025
  metadata correction) and GTEx cerebrovascular / schizophrenia / unknown donors counted as
  controls. Metadata regenerated (notebook steps + `parse_counts.R`, jobs 16961050 / 16961239):
  control individuals MSBB 25 → 78, GTEx 351 → 306; only `diagn_4BrainClck` changed in the sample
  metadata, `counts_merged.csv` is byte-identical. Previous files:
  `results/metadata_backup_2026-12-21_before_msbb_gtex_fix/`. The individual file lost
  `used_in_clock_training` (old published clock, not needed) and gained `age_sampling`,
  `is_postmortem`. Notes: the notebook reads GTEx metadata and writes NABEC / BrainSeq metadata
  under `/work/projects/car_t_methylome/gwas_clock/results/`, while `parse_counts.R` reads
  scratch (GTEx read from scratch in the exported copy that was run; NABEC / BrainSeq files copied
  to scratch by hand); the `_not_train` block of `parse_counts.R` was not run (it would write
  empty files without `used_in_clock_training`); `parse_counts.R` now rounds `age_sampling` of
  BrainSeq before deduplicating (41 duplicated individuals otherwise).
  **Clock v6** = v5 settings on the corrected controls, new folds: job 16961599,
  `results/clock_cv_v6/` (`run_info.txt`); its gaps are adults only, with the 90+ level and without
  ROSMAP_4 (`launch_cv.sh` got `EXCLUDE_BATCHES`). Age trends on v6:
  `results/age_trend/clock_v6/` (jobs 16961600–16961614, list in
  `results/clock_cv_v6/age_trend_jobs.txt`). v5 and all gaps above use the old controls.
  **Finished 2026-12-21** (clock 49 min; all age-trend jobs completed). v6 vs v5, held-out
  controls: MAE 4.80 vs 4.73, r 0.905 vs 0.899 (n 2,831 vs 2,978). Gaps: 2,745 individuals, 2,399
  genotyped; BIC df 4; 90+ term −0.84 y (SE 0.61; 152 top-coded control samples / 61 individuals);
  `gap_blup` r 0.94 with the v5 gaps under the same gap settings. Age trends (fold 0,
  unadjusted): up 2,436 / down 2,406 (v5: 2,725 / 2,868), cohort_driven 386; of the 5,593 v5
  up / down genes 4,070 keep their call, 0 change direction, 767 genes are new; median fold
  agreement of up / down calls 0.93 (v5 0.80–0.87). Cell-adjusted: up 2,305 / down 1,880.
- **v6 is the current clock everywhere (2026-12-22).** Defaults switched from v5 to v6 in
  `scripts/age_trend/*` (`--clock_dir`, `--dir`), `scripts/mr/06a–06c` and
  `scripts/genotypes/make_sample_map.R` (`--gaps results/clock_cv_v6/individual_gaps.csv`); READMEs
  of `clock_cv`, `age_trend`, `mr`, `genotypes` updated; `results/clock_cv_v6/code/` holds the clock
  code used. The MR itself (steps 1–5) does not depend on the clock and was not rerun.
  - Sample map / keep lists rebuilt on the v6 gaps (previous, v4 gaps:
    `data/genotypes/backup_2026-12-17_v4_gaps/`): `genotyped_individuals.txt` unchanged (2,495);
    keep lists ampad 1,468 → 1,465, gtex 388 → 378, lbp 405, nabec 214 → 167 (under-20s); 2,399
    genotyped individuals with a gap.
  - Damaging / adaptive classification on the v6 calls: `results/mr/full/clock_test_v6/` (the v5
    run stays in `results/mr/full/clock_test/`). Fold 0, strict: 62 damaging / 52 adaptive (v5 67 /
    59; 57 and 43 shared, no gene changes class); lenient 158 / 151 (183 / 168); FDR-only 228 /
    223 (263 / 241). Test clocks: jobs 16984749 (06b) / 16984750 (06c), `summary.txt` there.
    `06c` now counts only controls aged 20 or more.
- Adults only (2026-12-20): individuals under 20 are excluded from the gaps (development is out of
  scope; their gaps are extrapolations below the training range). `03_collect_gaps.R` drops them
  by default (`--keep_below_min_age` restores them). On v5: 94 samples / 47 individuals, all
  NABEC controls, all genotyped. Adult-only v5 gaps: `results/clock_cv_v5/gaps_2026-12-20_adults/`
  (2,756 individuals, 2,402 genotyped with a gap; `gap_blup` r 0.9999 with the previous v5 gaps,
  largest change 0.77 y). Superseded as GWAS phenotype by the 90+ level below. The gaps in `results/clock_cv_v5/`
  itself still include the under-20s. Found in the
  [audit](reports/2026-12-20_audit_code_results.md), section 1.
- 90+ level (2026-12-21): the clock saturates at old ages (top-coded controls are predicted at
  86.8 y on average), so residualising top-coded samples at their imputed age (about 94–95) gave
  them gaps about 4 y too low. `03_collect_gaps.R` now adds the top-coded controls (v5: 100
  samples / 47 individuals: ROSMAP 59, MSBB 24, Mayo 11, LBP 6) to the residualisation fit with
  their age set to the top-coding floor (89 / 90) and a 0/1 term (`topcoded_lvl`); the imputed
  age is only used for `gap_raw`. `--no_topcode_level` restores the old behaviour. New columns
  in `sample_gaps.csv`: `age_model`, `in_resid_fit_topcoded` (`in_resid_fit` unchanged).
  Adult-only v5 gaps with the 90+ level: `results/clock_cv_v5/gaps_2026-12-21_adults_tc90/`.
  (Superseded by the set without ROSMAP_4, below.) Spline df still 4 by BIC; 90+ term −0.51 y (SE 0.65).
  Mean `gap_resid`: top-coded controls −3.74 → 0.00, top-coded cases −2.38 → +1.44 (cases under
  90: +1.57); individual SD of the BLUP model 4.01 → 3.69. Case − control difference of
  individual mean gaps: ROSMAP 0.10 → 1.19, MSBB 1.75 → 2.07, Mayo 3.83 → 3.20, LBP 2.94 → 2.85.
  Samples under 90: r 0.997 with the previous gaps; cohort / batch offsets move because the
  top-coded controls now inform them (MSBB +0.39, ROSMAP_3 −0.41, ROSMAP_4 −2.38 y; others
  within ±0.2). ROSMAP_4 has only 7 control individuals under 90 and 5 top-coded, and they
  disagree by about 5.7 y, so its offset is poorly determined either way (106 case
  individuals sit in that batch). 90+ gaps remain noisier (true age unknown): keep the 90+ indicator
  downstream and the sensitivity analysis without them. The cohort-specific age slopes above 70
  are still open.
- ROSMAP_4 left out of the gaps (user, 2026-12-21): its batch offset rests on 12 control
  individuals. `03_collect_gaps.R --exclude_batches ROSMAP_4` drops its samples before the
  residualisation (fold models not refitted: its controls stay in the clock training). 234
  samples of 118 individuals dropped; 5 individuals lose all their samples (3 genotyped); all
  ROSMAP temporal cortex goes (118 samples). Gaps: `results/clock_cv_v5/gaps_2026-12-21_adults_tc90_noROSMAP4/`
  (2,751 individuals, 2,399 genotyped with a gap; BIC df 4; 90+ term −1.13 y, SE 0.68; `gap_blup`
  r 0.994 with the gaps including ROSMAP_4). **This is the GWAS phenotype**, replacing
  `gaps_2026-12-21_adults_tc90/`.
- Clock regions (2026-12-20): cerebellum (PCA outlier, as in the paper) and spinal cord (not
  brain) excluded from the clock, from v5 on.
- Individual-level cross-fitting: training pool = all controls; folds over genotyped individuals
  (cases and controls), grouped by individual, stratified by study × diagnosis × age bin.
- Preprocessing (gene filter, QN, SmartSVA with `mod = ~age + region`) fit on training controls per
  outer fold; held-out samples projected without their ages.
- Gene universe = all genes (not LINCS).
- Residualisation `predicted_age ~ ns(age, df = 4) + substudy_batch + region + outer fold`, fit on OOF
  controls. df chosen by BIC over 1–8 (2026-12-16, `residualisation_spline_df.csv`): BIC picks 4,
  AIC 5 (ΔAIC 2.9; gaps r 0.998), BIC preferred because an individual's regional samples are not
  independent. Linear rejected (ΔAIC 70): it leaves an age bias in control gaps (≤30 y −1.7 y,
  60–75 y −0.6 y vs ≈0 with the spline). Linear versions (`_lin`) still written for comparison;
  the four individual gaps correlate r 0.96–0.99.
- Genotype analysis (2026-12-16): GWAS **per cohort, then meta-analysis**, not a merged callset:
  the four WGS callsets come from different pipelines (calling artefacts would correlate with
  cohort, which is confounded with diagnosis and age); per-cohort PCs / covariates, ancestry-
  specific where needed; a collaborator cohort can join as another study. Shared common sites are
  merged only for KING and joint PCs. No TOPMed imputation (all cohorts WGS; data-use agreements
  may not allow uploading).
- GWAS phenotype: `gap_blup` (from `gap_resid ~ region + (1 | individual)`), inverse-normal within cohort,
  n_regions covariate; `gap_mean` as sensitivity.
- 90+: excluded from training labels; gap from sex-specific life-table expectation (90+ = 94.81 F /
  94.10 M); 90+ indicator in downstream models; sensitivity analysis excluding them.
- BrainSeq treated as no-genomics (SNP arrays not accessible). `brainSeq_pI` kept as external validation.
- Aim 5 outcomes (2026-12-09): Ying's eight ageing traits decide damaging vs adaptive; brain / disease
  GWAS test relevance; biomarkers (epigenetic age, telomeres) only annotate. Parkinson's: public
  Nalls 2019 (no 23andMe application).
- Cognitive outcomes (2026-12-14): keep intelligence (Savage 2018) as brain functional performance
  and add cognitive decline (Schoeler 2025); both coded so that + = worse (lower intelligence,
  more decline). The age direction comes from the age-trend arm, not from the outcome. Shi 2024
  (MMSE progression within AD, N≈2,200, conference abstract) not used: too small, collider bias.

## Conventions
- **Git/GitHub is done manually by the user**: Claude does not commit, push, pull, merge or open PRs;
  it only edits files in the working tree and says what changed.
- `results/`, `data/`, `GWAS/` are git-ignored and contain controlled-access IDs: never commit them,
  and keep reports to aggregate numbers.
- Reports: `reports/YYYY-MM-DD_<topic>.md`, one per analysis/run, listed in `reports/README.md`.
- Long downloads run in tmux. Never edit a script while it is running: bash reads scripts
  incrementally, and the LD download died this way on 2026-12-16.
- `results/` is a symlink to `/scratch/users/gsantamaria/test_large_files/gwas_clock/results`
  (moved 2026-12-17: home quota). Scripts keep using `results/...` relative to the project root;
  never hard-code the `/home/.../results` path. Put new large outputs on scratch too.
  Recreate it in a fresh clone (from the project root):
  `ln -s /scratch/users/gsantamaria/test_large_files/gwas_clock/results results`
