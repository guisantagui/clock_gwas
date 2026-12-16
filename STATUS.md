# Project status: brain clock age-acceleration GWAS

_Last updated: 2026-12-16 (to-do list, aims, aim 5 data, "Where we are" checked against the files)._ Short, living summary of where the project stands.
Dated write-ups with numbers and conclusions go in [`reports/`](reports/README.md).

## To do (in order; update as we go)
`[~]` ongoing, `[ ]` to do, `[x]` done (date). Move finished items to "Done recently" and prune
that list now and then; details live in the sections below and in `reports/`.

### Ongoing
- [~] **LBP joint genotyping** (`scripts/genotypes/06_lbp_genotype_gvcfs.sh`): 116 / 126 blocks done
  (2026-12-16); the 15 blocks that failed on the scratch file quota (2026-12-15) resubmitted as job
  16833850.

### Next: genotypes (phase 2 prerequisite)
1. [ ] Check the 06 outputs (commands in `scripts/genotypes/README.md`), then
   `sbatch --array=1-23 scripts/genotypes/07_lbp_standardise.sh`.
2. [ ] Point `lbp.txt` (step 04) at the joint-genotyped BCF; rerun 04 + `make_sample_map.R` with
   `--gaps results/clock_cv_v4/individual_gaps.csv` (the current sample map, 2026-12-02, predates
   v4: NABEC has `has_gap` = 0 and `keep_nabec.txt` is empty).
3. [ ] Merge the four cohorts; genotype QC; KING relatedness; ancestry PCs.
4. [ ] Expression-prediction models for the phase 3 scores (see "Phase 3: genetically predicted
   damaging / adaptive scores"): decide average vs BLUP collapsing of regions, then per-gene
   elastic-net on cis-SNPs with CV. After 3 and the aim 5 classification.

### Next: aim 5 (MR, `scripts/mr/`)
1. [ ] Outcome fixes: PD N filter (N ≥ ~50% of max), intelligence INFO filter on `minINFO`
   (0.6 or none); rerun those two traits.
2. [ ] Age-trend arm: per-gene age trend in v4 controls, per region, adjusted for cell
   composition (deconvolution). Independent of the downloads: can run in parallel.
3. [ ] LD reference: 1000 Genomes EUR, GRCh38, plink (clumping, coloc).
4. [ ] Exposure extraction per gene (instruments + ±500 kb window): MetaBrain first, then GTEx
   v10, Bryois, eQTLGen (beta / SE from Z + allele frequencies).
5. [ ] Pilot: GIP1 × MetaBrain cortex end to end (MR + coloc); fix thresholds (instrument p, F,
   clumping r², coloc PP.H4, multiple testing).
6. [ ] All genes × outcomes: MR, SMR / HEIDI, coloc; damaging / adaptive classification.
7. [ ] Damaging and adaptive clocks (`--gene_universe`); test against disease status, stage, region.
8. [ ] LINCS extension (see aim 5): NPC / neuron DEGs with the metabognn limma pipeline, L1000
   coverage check, readouts, DrugAge enrichment.

### Next: clock / GWAS phenotype
1. [ ] Confirm the spline df of the residualisation: `03_collect_gaps.R` uses `ns(age, df = 4)`;
   was the 3 vs 4 AIC comparison done? Then record it under "Decisions taken".
2. [ ] REGENIE phenotype / covariate files (`gap_blup`, per-cohort INT, n_regions, 90+ indicator,
   diagnosis); `scripts/gwas/prepare_inptus.sh` is still a stub. After the genotype merge / PCs.
3. [ ] Sanity check: old global-SVA pipeline vs per-fold SVA case–control gaps.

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
- [x] 2026-12-16 30 outcomes standardised to GRCh38 (`scripts/mr/01_standardise_outcomes.R`).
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
- Possible extra RNA-seq: ASAP CRN Cloud (Zenodo 20186059; PD post-mortem bulk/sc/spatial RNA-seq).

### External summary statistics for aim 5 (updated 2026-12-16)
Downloads live on scratch: `/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl/`
(folder holds outcome GWAS despite its name). Commands and sources: `download_notes.md` there.
Record md5s there and check files with `gzip -t` / `unzip -t`.

**Outcome GWAS: core ageing traits (Ying et al. 2024 set; decide damaging vs adaptive)**. All GRCh37.
Sign convention for all outcomes: + = worse ageing; `flip` per trait in `scripts/mr/outcomes.tsv`
(written by `scripts/mr/00_outcome_spec.R`, which also checks the APOE e4 direction in every file).
All 30 outcomes standardised to GRCh38 (2026-12-16; `scripts/mr/01_standardise_outcomes.R`, files in
`gwas_clock/mr/outcomes_grch38/`, per-trait summaries in `results/mr/standardise/`); PD and intelligence need the fixes below.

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
| Parkinson's | Nalls 2019, GWAS Catalog GCST009325 (original GRCh37 + harmonised GRCh38 with rsIDs) | downloaded | **to fix (2026-12-16): median N per SNP ≈ 11.5k of 482k (λGC 0.90): add an N filter (e.g. N ≥ 50% of max) to the spec and rerun**; public version without 23andMe (N = 482,730) is enough (decided 2026-12-09); the IPDGC link (pdgenetics.org) is dead, domain now a spam site: don't use; filter low `N_cases` SNPs; newer GP2 / FinnGen meta-analyses if PD becomes central |
| Lewy body dementia | Chia 2021, GWAS Catalog GCST90001390 (2,591 cases, 4,027 controls) | downloaded 2026-12-14 (md5 OK) | GRCh38; many variants lack rsIDs in the original (harmonised file adds them); small: wide CIs |
| ALS | van Rheenen 2021, GWAS Catalog GCST90027164 (EUR only; 27,205 cases, 110,881 controls) | downloaded 2026-12-14 (md5 OK) | GRCh37 with rsIDs; `N_effective` per SNP |
| Stroke | GIGASTROKE, Mishra 2022, GWAS Catalog GCST90104539 (any), GCST90104540 (ischaemic), GCST90104543 (small vessel), EUR | downloaded 2026-12-14 (md5 OK) | GRCh37 without rsIDs (harmonised files add rsIDs, GRCh38); effect allele = risk allele; small vessel closest to brain |
| Cognition | Savage 2018, GWAS Catalog GCST006250 (intelligence, N = 269,867) | downloaded 2026-12-14 (md5 OK) | **to fix (2026-12-16): INFO ≥ 0.8 on `minINFO` (lowest INFO across cohorts) drops 23% of SNPs incl. APOE: lower to 0.6 / no INFO filter for this file and rerun**; GRCh37 with rsIDs; standardised beta from Z |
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
| Merge / QC / KING / PCs | Not started | All four cohorts are WGS: merge + QC (no imputation needed, unless arrays are added) |
| GWAS (REGENIE) | Not started | `scripts/gwas/prepare_inptus.sh` is a stub |
| Aim 5 (MR, `scripts/mr/`) | All outcome and exposure data downloaded; `mr` env; outcome spec; 30 outcomes standardised to GRCh38 | next: PD / intelligence fixes, age-trend arm, LD reference, exposures (to-do) |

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
- Residualisation `predicted_age ~ ns(age) + substudy_batch + region + outer fold`, fit on OOF controls.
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
