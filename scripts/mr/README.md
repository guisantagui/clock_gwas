# Aim 5: Mendelian randomisation (brain cis-eQTL → ageing / brain outcomes)

Scripts for the DamAge/AdaptAge-style analysis (STATUS.md, aim 5). Run everything from the
project root in the `mr` environment (`env/README.md`).

Inputs (downloaded by hand, commands in `data/eqtl/download_notes.md`) live on scratch:
`/scratch/users/gsantamaria/test_large_files/gwas_clock/data/eqtl/`.
Outputs go to `results/mr/` (git-ignored; reports keep to aggregate numbers).

## Sign convention

Every outcome is used so that **+ = worse ageing**: shorter or less healthy life, frailer, worse
self-rated health, older brain or epigenome, lower intelligence, more cognitive/physical decline,
smaller brain / hippocampus, larger ventricles, more WMH, higher disease risk. `flip` in
`outcomes.tsv` is the factor (+1 / −1) that turns each published effect into this convention. A
positive MR estimate then always reads "higher expression → worse ageing".

## Steps

### 0. Outcome specification

```bash
micromamba activate mr
Rscript scripts/mr/00_outcome_spec.R            # writes outcomes.tsv, header checks only (seconds)
mkdir -p logs/mr && sbatch scripts/mr/00_outcome_spec.sh   # same + APOE e4 sign check (~20 min)
```

`00_outcome_spec.R` holds the curated table (file, column mapping, build, units, N, `flip`, role)
and writes `scripts/mr/outcomes.tsv`. Edit the R script, not the tsv. It checks that every file
exists and every mapped column is in its header. With `--apoe` it also finds APOE e4
(rs429358, or the tags rs769449 / rs4420638) in each file and reports the e4 effect after `flip`
in `results/mr/outcome_spec_check.tsv`: e4 must come out positive (worse) where it is significant.

Roles: `classify` (Ying et al. 2024 ageing traits + physical decline: decide damaging vs adaptive),
`brain`, `disease`, `annotate` (epigenetic clocks; annotation only), `secondary` (sensitivity
versions, e.g. grey / white matter brain age).

### 1. Standardise the outcomes to GRCh38

```bash
mkdir -p logs/mr/std_outcome
n=$(( $(wc -l < scripts/mr/outcomes.tsv) - 1 ))
sbatch --array=1-$n%10 scripts/mr/01_standardise_outcomes.sh          # all traits (~20-60 min each)
sbatch --export=ALL,ID=longevity90 scripts/mr/01_standardise_outcomes.sh   # one trait
```

`01_standardise_outcomes.R` reads one row of `outcomes.tsv`, maps the columns, multiplies BETA by
`flip`, and runs MungeSumstats (dbSNP 155 rsID / position lookup, liftover GRCh37 → GRCh38 with the
UCSC chain: an uncompressed copy of `$REF/hg19ToHg38.over.chain.gz` in
`gwas_clock/mr/reference/`, because MungeSumstats gunzips a `.gz` chain in place and deletes the `.gz`, alleles checked against the reference genome, INFO ≥ 0.8, duplicates and
N outliers removed; strand-ambiguous and dbSNP-multi-allelic SNPs kept). Output, one file per trait:

`/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/outcomes_grch38/<id>.tsv.gz`
columns `SNP CHR BP A1 A2 FRQ BETA SE P N` (+ `N_CAS N_CON INFO` where available).
**A2 is the effect allele**, BETA is for A2 in the "+ = worse ageing" convention, FRQ is the A2
frequency (absent for BIG40). A1 is the GRCh38 reference allele.

Per-trait summary (rows in / out, genome-wide hits, λGC, APOE e4 effect in the output) and the
MungeSumstats logs of dropped SNPs: `results/mr/standardise/`. Tasks whose output exists are
skipped; `--export=ALL,FORCE=1` redoes them. Memory: ~53 GB for 9 M rows (160 GB requested).

### Next (not written yet)

1. LD reference (1000 Genomes EUR, GRCh38, plink) for clumping and coloc.
2. Exposure extraction per gene (MetaBrain, GTEx v10, Bryois, eQTLGen).
3. MR (Wald / IVW, SMR + HEIDI), colocalisation, classification.

## Scripts

| Script | What |
|---|---|
| `00_outcome_spec.R` / `.sh` | outcome spec table + file / APOE checks |
| `outcomes.tsv` | written by `00_outcome_spec.R`; read by the later steps |
| `01_standardise_outcomes.R` / `.sh` | one outcome → GRCh38 project format (SLURM array over the spec) |
