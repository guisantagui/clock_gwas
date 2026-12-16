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

### Step 2: LD reference (1000 Genomes EUR, GRCh38)

```bash
# access node (internet), ~35 GB, ~1.5 h with 6 parallel connections; md5-checked
tmux new-session -d -s ld_download \
    "SUBMIT=1 bash scripts/mr/02a_ld_reference_download.sh 2>&1 | tee logs/mr/ld_reference_download.log"
# (tmux: survives the end of the session; tmux attach -t ld_download to watch)
# files that fail the md5 check must be deleted before rerunning (wget -c would resume them)
# SUBMIT=1 submits the build below itself after the md5 check; by hand:
mkdir -p logs/mr/ld_reference
j=$(sbatch --parsable --array=1-22 scripts/mr/02b_ld_reference_build.sh)
sbatch --dependency=afterok:$j --export=ALL,MERGE=1 scripts/mr/02b_ld_reference_build.sh
```

Source: NYGC 30× high-coverage 1000 Genomes phased panel (Byrska-Bishop et al. 2022, *Cell*),
natively GRCh38, chr1–22. Samples: the 503 unrelated EUR samples of the 2504 phase 3 set (CEU 99,
FIN 99, GBR 91, IBS 107, TSI 107); the 698 related samples are dropped. Variants: biallelic SNVs and
indels (multi-allelic sites split, SVs dropped, alleles ≤ 50 bp, REF checked against the GRCh38
FASTA), EUR MAF ≥ 0.01, duplicates removed. **Variant ID = `CHR:BP:REF:ALT`** (no `chr` prefix), i.e.
`CHR:BP:A1:A2` of the standardised sumstats, so outcomes and exposures are matched to the panel by
position and alleles, not rsID. Output in
`/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR/`:
`chrN.{bed,bim,fam,afreq}` (per-chromosome, for coloc / LD matrices of a cis window),
`all.{bed,bim,fam}` (genome-wide, for `plink --clump` / `ieugwasr::ld_clump`), `samples.txt`,
`variant_counts.tsv`. `SUPERPOP=AFR` etc. builds another ancestry the same way; `MAF=` changes the
threshold. Autosomes only (chrX not used for cis-eQTL MR).

### Next (not written yet)

1. Exposure extraction per gene (MetaBrain, GTEx v10, Bryois, eQTLGen).
2. MR (Wald / IVW, SMR + HEIDI), colocalisation, classification.

## Scripts

| Script | What |
|---|---|
| `00_outcome_spec.R` / `.sh` | outcome spec table + file / APOE checks |
| `outcomes.tsv` | written by `00_outcome_spec.R`; read by the later steps |
| `01_standardise_outcomes.R` / `.sh` | one outcome → GRCh38 project format (SLURM array over the spec) |
| `02a_ld_reference_download.sh` | download the 1000 Genomes GRCh38 phased panel (access node) |
| `02b_ld_reference_build.sh` | plink LD reference per chromosome + merged (SLURM array, `MERGE=1`) |
