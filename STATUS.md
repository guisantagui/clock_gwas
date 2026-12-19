# Project status: brain clock age-acceleration GWAS

_Last updated: 2026-12-16 evening (age-trend arm, deconvolution, LD reference; day report: [2026-12-16](reports/2026-12-16_aim5_inputs_age_trend_deconvolution.md))._ Short, living summary of where the project stands.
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
4. [ ] Pilot: GIP1 × MetaBrain cortex end to end (MR + coloc); fix thresholds (instrument p, F,
   clumping r², coloc PP.H4, multiple testing). Run the "MR validation checks" (positive controls,
   MetaBrain–GTEx sign concordance, exposure-side allele checks) here and again on the full run;
   fix the positive-control list with expected signs before running.
5. [ ] All genes × outcomes: MR, SMR / HEIDI, coloc; damaging / adaptive classification.
6. [ ] Damaging and adaptive clocks (`--gene_universe`); test against disease status, stage, region.
7. [ ] LINCS extension (see aim 5): NPC / neuron DEGs with the metabognn limma pipeline, L1000
   coverage check, readouts, DrugAge enrichment.

### Next: clock / GWAS phenotype
1. [ ] REGENIE phenotype / covariate files per cohort (`gap_blup`, INT within cohort, n_regions,
   90+ indicator, diagnosis, PCs); `scripts/gwas/prepare_inptus.sh` is still a stub. After
   genotype QC / PCs. Then per-cohort GWAS + fixed-effects meta-analysis (METAL / REGENIE),
   heterogeneity check.
2. [ ] Sanity check: old global-SVA pipeline vs per-fold SVA case–control gaps.

### Housekeeping
- [ ] Clock v3 / v4 report in `reports/`; run record in `launch_cv.sh`.
- [ ] Optional cleanup (user): `$LBP_DIR/test_pieces`, eQTLGen trans file and duplicate
  `…BonferroniAdded.txt.gz.1`, GTEx `gtex_all.bcf` intermediate, `scripts/genotypes/env_gwas.lock.txt`
  (superseded by `env/gwas.lock.yml`).
- [ ] Keep the scratch file count well below the 1,000,000 soft quota (`lfs quota -u gsantamaria
  /mnt/scratch`; was 1,099k on 2026-12-15, ~700k after cleanup).

### Done recently
- [x] 2026-12-12 LBP gVCFs verified (493 samples). 2026-12-14 piece-wise joint genotyping validated.
- [x] 2026-12-14 all outcome / exposure downloads complete; `mr` environment (`env/`).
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
| Aim 5 (MR, `scripts/mr/`) | All outcome and exposure data downloaded; `mr` env; outcome spec; 30 outcomes standardised to GRCh38; age-trend arm unadjusted done (`results/age_trend/granular/`); BayesPrism proportions for all samples (`results/deconvolution/bayesprism/`) | LD reference build running; next: cell-adjusted age trends, exposures |

Resolved since the November status (blocking issues for v3, all handled in v4): NABEC out-of-fold
gaps (`GENOTYPED` passed), top-coded individuals' gaps (`--life_table`), NABEC added to the sample
map. LBP samples with missing ages (274 in November): none left in `sample_metadata_merged.csv`
(515 LBP samples, all with an age).

## Decisions taken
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
