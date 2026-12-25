# LINCS: do perturbations move the damaging and adaptive clocks differently?

Prototype (2026-12-23). Question: in neural cells, do compounds known to extend lifespan in
animal models lower the damaging clock and not the adaptive one (the intervention test of
Ying 2024)? The steps here extract the neural cell types from LINCS, score every well with the
clocks, and estimate the change of each score per perturbation.

Adapted from `metabognn_dev/scripts/parse_lincs_data/` (`get_lincs_exe.R`, `lincs_select.R`) and
`metabognn_dev/scripts/compute_labels/limma_DE.R`; nothing here imports from that repository.

## Data

| Input | Where |
|---|---|
| Ma'ayan lab predicted RNA-seq profiles of LINCS L1000 (CycleGAN; 23,614 gene symbols): `cp_predicted_RNAseq_profiles.gctx` (compounds), `ctl_predicted_RNAseq_profiles.gctx` (controls) | `/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/perturbation/lincs/` |
| LINCS 2020 `instinfo_beta.txt` (QC flag, perturbation type and time of every well), `geneinfo_beta.txt` | `/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/` (source: `notes.md` there) |
| Symbol → Ensembl mapping of the LINCS genes | `data/lincs/lincs_symbol_to_ensembl.tsv`, copied from the metabognn_dev extraction (`expr_ensembl_mapping.tsv`, written by `expr_symb_to_ensembl.py`: HGNC approved symbols, previous / alias symbols only if unique) |
| DrugAge | `data/lincs/drugage.csv`, downloaded 2026-12-23: `curl -L -o drugage.zip https://genomics.senescence.info/drugs/dataset.zip && unzip drugage.zip` (file dated 2024-11-29) |
| Clocks | `clocks.tsv`: full clock v6 and the damaging / adaptive / causal clocks of the strict, lenient and FDR-only (`ying`) pools, all fitted on every control (fold 0) |

Neural cell types in LINCS (compound wells; QC = LINCS `qc_pass`):

| Cell | Compound wells | Pass QC | DMSO wells (pass) | Times |
|---|---|---|---|---|
| NPC (neural progenitors) | 32,815 | 23,981 | 1,640 (1,395) | 24 h (28 plates), 6 h (7) |
| NEU (neurons) | 10,875 | 1,086 | 432 (47) | 24 h (11 plates), 6 h (2) |

NEU loses 90% of its wells to QC, and most of its compound × dose × time groups have one passing
well. It is therefore run with every well (`all`); read its results with that in mind. NPC also has
shRNA knockdowns (6,460 passing wells), not used yet.

## Run

From the project root:

```bash
sbatch scripts/lincs/run_lincs.sh NPC          # QC-passing wells
sbatch scripts/lincs/run_lincs.sh NEU all      # every well
```

About 64 GB and under an hour per cell type. Output in `results/lincs/drugs/<cell>/`.

| Step | Script | Output |
|---|---|---|
| 1. Extraction | `01_extract_lincs.R` | `expr.rds` (genes × wells, all genes), `mdat.csv`, `extract_log.txt` |
| 2. Clock scores per well | `02_clock_scores.R` | `clock_scores.csv`, `clock_coverage.tsv` |
| 3. Change per perturbation | `03_limma_scores.R` | `limma_<level>_<qc>/results.tsv`, `summary.tsv`, `fit_info.tsv`, `qc_filter.txt` |
| 0. DrugAge InChIKeys (once) | `00_drugage_inchikey.py` (PubChem by name; login node, ~10 min) | `data/lincs/drugage_inchikey.tsv` (776 of 1,046 names found, 2026-12-23) |
| 4. DrugAge | `04_drugage_enrichment.R` | `limma_name_<qc>/drugage_enrichment[_rodents].tsv`, `drugage_matched[_rodents].tsv` |
| 5. Mechanism classes | `05_moa_enrichment.R` (classes in `moa_classes.tsv`) | `limma_name_<qc>/moa_enrichment.tsv`, `moa_members.tsv`, `moa_summary.txt` |
| 6–7. Random gene-set reference | `run_random_sets.sh` (`06_random_set_clocks.R`, `07_random_set_lincs.R`; SLURM, ~5 min) | `results/lincs/random_sets/` (coefficients, fits, check), `limma_name_<qc>/random_null_summary.txt`, `random_null_moa.tsv`, `random_null_moa_replicates.tsv.gz`, `random_null_check.tsv` |
| 8. Repurposing Hub classes | `run_hub.sh` (`08_hub_classes.R`, then 05 and 07 with `--classes scripts/lincs/hub_classes.tsv --tag hub`; SLURM, ~2 min) | `scripts/lincs/hub_classes.tsv`, `data/lincs/repurposing_hub/hub_lincs_match.tsv`, `limma_name_<qc>/moa_*_hub.*`, `random_null_*_hub.*` |

## Method

**Sample rule (01).** As in metabognn_dev (`lincs_select.R`): compound wells of the cell type, DMSO
wells (`ctl_vehicle`) of the same batches (batch = plate_cell_time, the first three fields of the
well id), perturbation wells of batches without controls dropped. Every well is extracted and its
QC flag is kept; the filter is applied in step 3.

**Clock scores (02).** `score = Σ coefficient × log2 expression` over the clock genes present in
LINCS. This is the linear part of the clock on the LINCS values as they are, not a predicted age:
the clocks were fitted on quantile-normalised, SVA-corrected brain tissue and LINCS is predicted
expression of cultured cells. Only differences within a batch are used, where the intercept and
any per-gene offset cancel. A higher score means expression moved in the direction the clock
reads as older.

**Change per perturbation (03).** The model of `limma_DE.R`: treated wells against the controls of
the same batches, controls as the reference, batch as a blocking factor
(`duplicateCorrelation`) when there are several. The features are the clock scores, so the tests
are ordinary t tests of the limma fit (too few rows for eBayes). Two levels:

- `dose_time`: one test per compound × dose × time (as in metabognn_dev);
- `name`: all doses and times of a compound pooled, one test per compound (used for DrugAge).

`delta` = treated − control in score units; `delta_sd` = the same in units of the residual
well-to-well SD; `q` = BH over the perturbations of one clock.

**DrugAge (04).** Positive compound: at least one experiment with a positive, significant average
lifespan change (all species, and rodents only). Matched to LINCS by name or InChIKey skeleton. Per clock, Wilcoxon test
of the compounds' effect sizes (`delta_sd`), positive against all others; AUC below 0.5 means the
positive compounds lower the score more. Also the paired contrast damaging − adaptive per pool.
The effect size is the default because t grows with the number of wells and DrugAge compounds
have more wells (median 6–8 against 3); `--stat t` gives the t version (files with `_t`).

### Mechanism-of-action classes (step 5)

Classes are defined in `moa_classes.tsv` from the LINCS moa labels (`compoundinfo_beta.txt`), with a few
compounds without a label added by hand (metformin, phenformin, dasatinib, quercetin). The file was written
on 2026-12-24 before any class result. Each class is compared with all other compounds of the cell type
(Wilcoxon AUC on `delta_sd`), mainly on damaging − adaptive of each pool. Primary classes: IGF / PI3K / Akt /
mTOR inhibitors, HDAC inhibitors, PPAR-γ agonists, a geroprotector list (expected lower), glucocorticoid
agonists (expected higher); threshold two-sided p < 0.05 / 15 in the expected direction. Receptor-antagonist
classes are negative controls; `sub` and `secondary` classes are descriptive. To change a class, edit the
tsv and rerun step 5 alone:

```bash
Rscript scripts/lincs/05_moa_enrichment.R --limma results/lincs/drugs/NPC/limma_name_pass
```

Result 2026-12-24: no primary class passes in NPC; negative controls reach nominal p 0.01–0.05.

### Random gene-set reference for the class contrasts (steps 6–7)

Any two sets of age-trending genes differ, so a drug class can shift damaging − adaptive without the MR
classes meaning anything. Reference: the 400 random gene-set pairs per pool of
`scripts/random_gene_null/` (causal-clock run; age-trending genes without MR support, matched to the real
sets in number and direction). Step 6 refits them on all samples (fold 0, as the LINCS clocks) and keeps
the coefficients; replicate 0 is the real sets and must reproduce the 06b coefficients (`check_real.tsv`).
Step 7 scores every clock in the wells, runs the per-compound model of step 3 (with the within-batch
correlation of step 3) and the class AUCs of step 5, and places the real AUC in the distribution of the
random pairs (z, two-sided empirical p). Needs step 3 for the cell type and
`results/random_gene_null_causal/random_sets.tsv.gz`.

```bash
sbatch scripts/lincs/run_random_sets.sh                 # NPC (pass) and NEU (all)
SKIP_FIT=1 LIMMA=results/lincs/drugs/NEU/limma_name_pass sbatch scripts/lincs/run_random_sets.sh   # another limma folder, same clocks
```

Result 2026-12-24: none of the six named tests passes (p < 0.0083). Statins in NPC are nominal (p 0.025 /
0.040); the HDAC contrast is inside the random range; PI3K / Akt / mTOR inhibitors lower random
age-trending sets as well.

### Drug Repurposing Hub classes (step 8)

Clinical annotation of the compounds (indication, disease area, phase, mechanism) from the Broad Drug
Repurposing Hub, release 2020-03-24 (Corsello 2017; non-commercial use). Download once, from the project root:

```bash
mkdir -p data/lincs/repurposing_hub && cd data/lincs/repurposing_hub
for f in repurposing_drugs_20200324.txt repurposing_samples_20200324.txt; do
    curl -L -o $f https://s3.amazonaws.com/data.clue.io/repurposing/downloads/$f
done
```

`08_hub_classes.R` matches Hub drugs to LINCS compounds (same Broad compound ID, InChIKey or name: 1,003 of
the 2,429 NPC compounds) and writes the classes of `hub_class_rules.tsv` (class, role, expected, Hub field,
regular expression; written 2026-12-25 before any class result) as `hub_classes.tsv`, in the format of
`moa_classes.tsv` with explicit compound lists. Steps 5 and 7 then run on that file with `--tag hub`, so
their outputs get `_hub` in the name and the mechanism-class outputs are kept. Step 7 reuses the random
clocks of step 6. To change or add a class, edit `hub_class_rules.tsv` and rerun:

```bash
sbatch scripts/lincs/run_hub.sh
```

Primary classes: neurodegeneration, antihypertensives, antidiabetics, lipid lowering (expected lower
damaging − adaptive); negative controls: infectious disease, gastroenterology, dermatology areas.
Result 2026-12-25: no primary class passes; neurodegeneration and antihypertensive drugs are shifted the
other way, and so are the negative controls (annotated drugs as a group differ from the unannotated
compounds they are compared with). Details in `STATUS.md`.

## Gene coverage (checked 2026-12-23)

The MR-supported sets are almost entirely in the LINCS genes, so the damaging / adaptive clocks do
not need refitting. The full clock loses its non-coding genes.

| Clock (fold 0) | Genes with weight | In LINCS | Share of absolute weight |
|---|---|---|---|
| Strict damaging / adaptive | 58 / 51 | 58 / 49 | 1.00 / 0.92 |
| FDR-only damaging / adaptive | 186 / 205 | 179 / 197 | 0.98 / 0.97 |
| Lenient causal | 261 | 252 | 0.97 |
| Full clock v6 | 1,708 | 1,088 | see `clock_coverage.tsv` |

A full clock restricted to the LINCS genes can be fitted with the existing option
`scripts/clock_cv/02_run_fold.R --gene_universe lincs` (not done).

## Limits

- **Few clock genes are measured.** L1000 measures 978 landmark genes; the rest are inferred, and
  the RNA-seq-like values are a second prediction on top. Of the strict genes 2–3 per class are
  landmarks (FDR-only: about 10). A clock score mostly reflects predicted genes.
- **Cell context.** Clocks of post-mortem adult brain tissue applied to cultured progenitors or
  neurons exposed for 6–24 h. A change in score is a change in the expression of the clock genes,
  not evidence of rejuvenation.
- **No null yet for damaging against adaptive.** The DrugAge test compares positive compounds with
  the other compounds for one clock. Whether the damaging and adaptive clocks respond differently
  more than two random age-trending gene sets would is not tested (the random-set clocks of
  `scripts/random_gene_null/` do not store coefficients).
- **Compound matching.** By name, or by the first block of the InChIKey (same skeleton), which
  also joins stereoisomers: LINCS estradiol is matched to DrugAge 17-alpha-estradiol. Extracts and
  mixtures of DrugAge have no key. Rodent-validated compounds matched: 12 in NPC, 7 in NEU.
- **NEU** is run without the QC filter (see above).
