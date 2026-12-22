# Genotypes: from the raw WGS callsets to standardised per-chromosome BCFs

Pipeline that brings the whole-genome sequencing data of the four cohorts to one
format before QC, merging and the GWAS:

| Cohort | Input | Build | Steps |
|---|---|---|---|
| AMP-AD (ROSMAP, Mayo, MSBB) | WGS_Harmonization joint VCF | b37 | 02 (liftover) |
| GTEx v9 | dbGaP joint VCF (phg001796), inside a tar | GRCh38 | 03 (`gtex`) |
| NABEC | dbGaP per-chromosome VCFs (phg001711), inside a tar | GRCh38 | 03 (`nabec`) |
| LBP (Living Brain Project) | Sarek CRAMs (markduplicates, no BQSR) on ATLAS | GRCh38 | 05a, 05b (driver), 06, 07 |

Every cohort ends as `$OUT/<cohort>/<cohort>_chr<c>.bcf` (+ `.csi`), chr1–22 and chrX, with the
same content: PASS biallelic SNVs, left-normalised against the Broad GRCh38 FASTA, genotypes with
GQ < 20 or DP < 10 set to missing, GT only, variant IDs `chr:pos:ref:alt` (`standardise()` in
`config.sh`).

All paths and settings are in [`config.sh`](config.sh), which every step sources. Run every
command **from the project root** (`~/projects/clock_gwas`). Output directories on scratch:

```
$G   = /scratch/users/gsantamaria/test_large_files/gwas_clock
$OUT = $G/genotypes          ampad/ gtex/ nabec/ lbp/ vcf_samples/
$REF = $G/reference          GRCh38 FASTA, hg19->hg38 chain
```

The sample map and lists of genotyped individuals go to `data/genotypes/` (git-ignored: they hold
controlled-access IDs, never commit them).

---

## 0. Environment

```bash
micromamba create -f scripts/genotypes/env_gwas.yml          # once, on a compute node
micromamba activate gwas                                     # the scripts call activate_env themselves
micromamba env export -n gwas > env/gwas.lock.yml           # exact versions (written 2026-12-14)
```

To rebuild exactly the same environment: `micromamba create -f env/gwas.lock.yml`. (The earlier
`scripts/genotypes/env_gwas.lock.txt` has the same versions but is git-ignored by the `*.txt` rule.)
GATK, bcftools, Picard and plink2 come from this environment (lock file: GATK 4.6.2.0, bcftools /
htslib 1.21, Picard 2.20.4, plink2 2.0.0a7). The env lives on project storage:
`/mnt/aiongpfs/projects/car_t_methylome/software/micromamba/envs/gwas`. `make_sample_map.R` runs in the R
environment used by the clock scripts (`conda activate r-4.3.1`).

## 1. Inventory and references (once)

```bash
bash scripts/genotypes/00_inventory.sh > scripts/genotypes/inventory.txt 2>&1   # build, samples, layout of each callset
bash scripts/genotypes/01_get_references.sh                                      # Broad GRCh38 FASTA (+ .fai, .dict, md5), UCSC hg19ToHg38 chain
```

## 2. AMP-AD: b37 -> GRCh38

```bash
sbatch --array=22 scripts/genotypes/02_ampad_liftover.sh       # test on chr22 first
sbatch --array=1-21,23 scripts/genotypes/02_ampad_liftover.sh  # the rest (= 02_launch.sh); 23 = chrX
```

Per chromosome: PASS (VQSR) biallelic SNVs, low-quality genotypes set missing, GT only, contigs
renamed 1..22,X -> chr1..chrX, Picard `LiftoverVcf` (REF/ALT swaps recovered, failures to a reject
VCF), variants that moved to another chromosome dropped, then `standardise()`. Per-chromosome
liftover counts: `$OUT/ampad/liftover_stats_chr<c>.tsv`.

## 3. GTEx and NABEC (already GRCh38)

```bash
bash scripts/genotypes/03_launch_gtex.sh     # ONE job, no --array (see below)
bash scripts/genotypes/03_launch_nabec.sh    # = sbatch --array=1-21,23 ... nabec (chr22 was run first as a test)
```

- **GTEx must be a single job.** It streams the 680 GB VCF out of the dbGaP tar once and splits it
  per chromosome itself. An array starts identical tasks that all write the same `gtex_all.bcf` and
  corrupt it (this happened on 2026-11-12). The launcher removes a broken `gtex_all.bcf` first.
  `gtex_all.bcf` is an intermediate and can be deleted once the per-chromosome BCFs are checked.
- NABEC per-chromosome VCFs are extracted from the tar and standardised.

Sanity check (Ts/Tv on chr22 should be ~2–2.1, slightly higher on chr22 because it is CpG-rich;
cohorts should agree): `bash scripts/genotypes/02_03_check_results_liftover_and_rep_chr22.sh`.

## 4. Samples present in each callset and the sample map

```bash
bash scripts/genotypes/04_get_vcf_samples.sh     # -> $OUT/vcf_samples/{ampad,gtex,nabec,lbp}.txt (light, login node is fine)
Rscript scripts/genotypes/make_sample_map.R     # --gaps defaults to the current clock, results/clock_cv_v6/individual_gaps.csv
```

The VCF sample lists are the ground truth for who is genotyped (not the `has_WGS` metadata flags).
`make_sample_map.R` maps every VCF sample to the clock's `individualID`, applies the providers' QC
exclusions (sample swaps, discordance, sex mismatch, identical samples; NABEC `PassQC == "N"`) and
writes `data/genotypes/sample_map.tsv`, `genotyped_individuals.txt` (-> `GENOTYPED=` of the clock
launcher) and `keep_<cohort>.txt`. Name translations it handles: AMP-AD specimenID, LBP
`<patient>_<specimenID>`, GTEx sample -> donor, NABEC IID `KEN-xxxx` -> RNA-seq `UKY-xxxx`.
`get_nabec_wgs_samples.sh` is only an interactive check of the NABEC sample-info file.

Since 2026-12-17 `lbp.txt` comes from the joint LBP BCF (step 7); the Sarek per-sample VCF names are
kept in `lbp_dirs.tsv` as a cross-check (0 differences). Rerun 2026-12-17 with the v4 gaps (outputs in
`data/genotypes/backup_2026-12-17_v4_gaps/`; the 2026-12-02 outputs are in `data/genotypes/backup_2026-12-02/`) and
2026-12-22 with the clock v6 gaps (adults only, 90+ level, without ROSMAP_4): current `keep_<cohort>.txt`.

## 5. LBP: GVCF calling (done 2026-12-12)

The LBP CRAMs (493 samples, ~19 GB each) are on the ATLAS share LCSB_GWASClock
(`Guillem/gwas_clock/data/AMP_AD/LBP/wgs_alignment/preprocessing/markduplicates/`), which is only
mounted on the **access node** and does not fit on scratch at once. A driver copies them in batches,
submits HaplotypeCaller and deletes the scratch copies when a sample is done. **ATLAS is only ever
read**: no `--delete`, no `--remove-source-files`, no writes.

```bash
# on the access node, with the ATLAS share mounted (needs your login):
smb-storage mount guillem.santamaria --project LCSB_GWASClock
tmux new -s lbp_gvcf                                          # or: tmux attach -t lbp_gvcf

bash scripts/genotypes/05a_lbp_make_intervals.sh              # once: 13 chunks (HaplotypeCaller), 126 blocks (joint genotyping)
DRY_RUN=1 bash scripts/genotypes/do_lbp_joint_calling.sh      # plan only: counts, space
TEST_N=5  bash scripts/genotypes/do_lbp_joint_calling.sh 2>&1 | tee -a logs/lbp_driver.log   # test on 5 samples
bash scripts/genotypes/do_lbp_joint_calling.sh 2>&1 | tee -a logs/lbp_driver.log             # everything
```

- **05a** builds the intervals from the calling regions Sarek used (Broad `wgs_calling_regions`, no
  ALT/HLA/decoys), chr1–22 + chrX: `chunk_NN.bed` (whole chromosomes grouped, one HaplotypeCaller
  task = one sample × one chunk) and `blocks/block_NNN.bed` (~25 Mb pieces, one joint-genotyping
  task each).
- **05b** (submitted by the driver, never by hand) runs HaplotypeCaller `-ERC GVCF` with the Sarek
  settings (Broad GRCh38, md.cram without BQSR, `--pcr-indel-model CONSERVATIVE`) and coarse GQ
  bands (`-GQB 10..60, 99`: much smaller gVCFs, same calls). Output
  `$LBP_GVCF_DIR/<sample>/<sample>.chunk_NN.g.vcf.gz` (+ `.tbi`), and `.done` only on success.
- **The driver** works in batches of 30 samples: rsync CRAM + CRAI from ATLAS, `sbatch --wait` the
  sample × chunk array, prefetch the next batch while the current one runs (only if the scratch
  quota leaves `MARGIN_GB`), resubmit failed tasks once, then remove the batch's scratch CRAMs (only
  for samples with all 13 `.done` and an ATLAS copy of identical size). Settings: `BATCH_SIZE`
  (30), `MAX_RUNNING` (100 = QOS limit), `TEST_N`, `GVCF_GB` (5), `MARGIN_GB` (300), `DRY_RUN`.
- **Restartable at any time.** Completed samples are skipped, and on startup the driver removes
  leftover scratch CRAMs of samples that are already done. The access node rebooted twice during
  the run (2026-12-04, 2026-12-07); rerunning the last command resumed it.
- Runtime: ~7–9 h per batch of 30 (5–17 h); 493 samples finished 2026-12-12 03:49; 2.2 TB of gVCFs.

Checks done when it finished (2026-12-12): 493 sample directories = the 493 CRAMs on ATLAS; all
6,409 chunk gVCFs present with `.tbi` and `.done`; every file ends with a valid BGZF EOF block; no
failed `lbp_hc` tasks in `sacct`; no CRAMs left on scratch. The smallest gVCFs (~0.4× the median,
in all chunks) belong to the highest-coverage CRAMs (longer hom-ref blocks), not to truncation.

**Keep the gVCFs** until the final BCFs pass QC: re-genotyping from them takes a day, re-calling
from the CRAMs takes a week.

## 6. LBP: joint genotyping

```bash
bash scripts/genotypes/06_lbp_genotype_gvcfs.sh prep          # checks all chunks, writes sample maps, fails on duplicate names
sbatch --array=1-126%40 scripts/genotypes/06_lbp_genotype_gvcfs.sh
```

One task = one ~25 Mb block, all 493 samples: `GenomicsDBImport` -> `GenotypeGVCFs` on ~5 Mb pieces one
after another (`PIECE_BP`), concatenated -> SNPs only ->
GATK hard filters written to the FILTER column (nothing removed yet): QD < 2, QUAL < 30, SOR > 3,
FS > 60, MQ < 40, MQRankSum < −12.5, ReadPosRankSum < −8, ExcessHet > 54.69. Output
`$LBP_DIR/blocks/block_NNN.vcf.gz` (+ `.tbi`, `.done`); the temporary GenomicsDB workspace in
`$LBP_DIR/tmp_joint/` is deleted at the end of each task. Tasks with `.done` are skipped, so
resubmitting the same array is safe, and a killed task resumes: it reuses a finished import and the
finished pieces (`.done` markers in `tmp_joint/<block>/`). Never run two tasks on the same block at once.

- **Why pieces (2026-12-13):** the first run called GenotypeGVCFs once per block with `--mem=48GB`.
  Its memory grows along the interval, and full 25 Mb blocks were OOM-killed after ~18 h at 67–78% of
  the block. Small blocks (0.3–10 Mb) finished. Now: 5 Mb pieces and `--mem=64GB`. Timing of a full
  block: import ~4.5 h, genotyping ~1 h per Mb.
- **Validated (2026-12-13):** block_036 (6.2 Mb) re-run in 2 pieces gave the same 111,718 records, the
  same PASS set (91,495), identical genotypes and FILTER values. The only difference: `QD` in 1,420
  records of the second piece. GATK replaces QD values above 35 with a random draw around 30 (to avoid
  inflated QD at very high depth), and a new piece restarts that random sequence. No effect on the
  QD < 2 filter, and step 7 drops INFO anyway. Test output: `$LBP_DIR/test_pieces/` (can be deleted).

- `prep` prints `%100`; we used `%40` because each running task holds a GenomicsDB workspace of all
  samples on scratch. Raise it later if space allows:
  `scontrol update ArrayTaskThrottle=80 JobId=<jobid>`.
- Logs: `logs/lbp_joint/<jobid>_<task>.out`; the last line gives the number of SNPs and PASS SNPs.

Check before step 7:

```bash
source scripts/genotypes/config.sh
ls $LBP_DIR/blocks/*.done | wc -l                              # 126
grep -L "done:" logs/lbp_joint/*.out                           # tasks without the final line
sacct -n -X --name=lbp_joint -o JobID%20,State | grep -v COMPLETED
```

## 7. LBP: per-chromosome BCFs

```bash
sbatch --array=1-23 scripts/genotypes/07_lbp_standardise.sh
```

Concatenates each chromosome's blocks in order, keeps PASS biallelic SNVs and applies
`standardise()`. Output `$LBP_DIR/lbp_chr<c>.bcf` (+ `.csi`) and `samples.txt` (from chr22).

## Next (not written yet)

Per-cohort variant QC (`MAX_MISSING`, `MIN_MAF`, `HWE_P` in `config.sh`) and sample QC (call rate,
heterozygosity, sex check, contamination). Plan (2026-12-16): **GWAS per cohort, then
meta-analysis** (each cohort in its own callset, own PCs / covariates, ancestry-specific where
needed), so no full merge or imputation. A light merge of common high-quality sites shared by all
cohorts only for KING relatedness (duplicates across cohorts -> one per individual; `--related`
folds in the clock) and joint ancestry PCs. Then REGENIE inputs per cohort.

## Script index

| Script | Role |
|---|---|
| `config.sh` | paths, filters, `activate_env`, `standardise()` |
| `env_gwas.yml` | micromamba environment |
| `00_inventory.sh`, `inventory.txt` | inventory of the input callsets and its output |
| `01_get_references.sh` | GRCh38 FASTA, hg19->hg38 chain |
| `02_ampad_liftover.sh`, `02_launch.sh` | AMP-AD liftover |
| `03_prepare_gtex_nabec.sh`, `03_launch_gtex.sh`, `03_launch_nabec.sh` | GTEx, NABEC |
| `02_03_check_results_liftover_and_rep_chr22.sh` | Ts/Tv check on chr22 |
| `04_get_vcf_samples.sh`, `get_nabec_wgs_samples.sh` | sample lists per callset |
| `make_sample_map.R` | VCF sample -> individualID, provider QC, genotyped individuals |
| `05a_lbp_make_intervals.sh` | LBP chunks and blocks |
| `do_lbp_joint_calling.sh` | LBP driver (copy CRAMs, submit 05b, clean up) |
| `05b_lbp_haplotypecaller.sh` | LBP HaplotypeCaller in GVCF mode (one sample × chunk) |
| `06_lbp_genotype_gvcfs.sh` | LBP joint genotyping (one block) |
| `07_lbp_standardise.sh` | LBP per-chromosome BCFs |
