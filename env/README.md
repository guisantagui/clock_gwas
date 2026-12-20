# Software environments

Micromamba environments used by this project. Environments are installed outside the repo, in the
default micromamba location (`~/.mambarc`: `/work/projects/car_t_methylome/software/micromamba/envs`).

| Env | Used by | Spec (what we asked for) | Lock (what was installed) |
|---|---|---|---|
| `gwas` | `scripts/genotypes/`, `scripts/gwas/` (GATK, bcftools, plink2) | `scripts/genotypes/env_gwas.yml` | `env/gwas.lock.yml` |
| `mr` | `scripts/mr/` (aim 5: MR, colocalisation, sumstats standardisation) | `env/mr.yml` + `env/mr_post_install.R` | `env/mr.lock.yml` + `env/mr_r_packages.tsv` |
| `deconv` | `scripts/deconvolution/` (BayesPrism / InstaPrism cell-type deconvolution) | `env/deconv.yml` + `env/deconv_post_install.R` | `env/deconv.lock.yml` + `env/deconv_r_packages.tsv` |

The clock, age-trend and test-clock scripts (`scripts/clock_cv/`, `scripts/age_trend/`,
`scripts/mr/06b`) use the conda env `r-4.3.1` (`~/miniconda3/envs`; R 4.3.1), not a micromamba env.
It predates this project, and most of its R packages were installed from R, not conda. Snapshot
(2026-12-20): `env/r-4.3.1.lock.yml` (`conda env export`) and `env/r-4.3.1_r_packages.tsv` (all 519 R
packages with version and repository; key ones: glmnet 4.1-8, SmartSVA 0.1.3, sva 3.50.0, lme4
1.1-35.1, data.table 1.14.8, argparser 0.7.1). There is no rebuild recipe: to recreate, create the
conda env from the lock and install the missing packages at the listed versions (e.g.
`remotes::install_version`). Refresh both files after installing anything.
`scripts/deconvolution/01_build_reference.py` uses the existing micromamba env `scrna_env` (anndata).

Lock files are `.yml`, not `.txt`: `.gitignore` excludes `*.txt`.

## Rebuild

```bash
# exact versions (preferred)
micromamba create -f env/mr.lock.yml
micromamba run -n mr Rscript env/mr_post_install.R      # SNPlocs dbSNP155 GRCh37/38, mr.raps, TwoSampleMR

micromamba create -f env/deconv.lock.yml
micromamba run -n deconv Rscript env/deconv_post_install.R  # BayesPrism, InstaPrism (GitHub)

# or latest versions from the spec
micromamba create -f env/mr.yml
micromamba run -n mr Rscript env/mr_post_install.R
```

`mr_post_install.R` installs what is not on conda: the dbSNP155 SNPlocs packages (Bioconductor,
~2 GB each, version tied to the env's Bioconductor release) and TwoSampleMR / mr.raps (MRC IEU
r-universe). Their installed versions are in `env/mr_r_packages.tsv`; TwoSampleMR from r-universe is
not pinned, so compare against that table after a rebuild.

## After changing an env

```bash
micromamba env export -n mr > env/mr.lock.yml
micromamba run -n mr Rscript env/mr_post_install.R --record   # rewrites env/mr_r_packages.tsv
cp env/mr.yml env/mr.lock.yml ~/env_yamls/                    # personal copy of all env specs
```

## History

- 2026-12-14: `mr` created (22 GB, of which ~12 GB the two dbSNP155 packages). R 4.4.1, Bioconductor 3.20,
  MungeSumstats 1.14.1, TwoSampleMR 0.7.15, SNPlocs dbSNP155 0.99.24, coloc 5.2.3,
  susieR 0.14.2, plink 1.9, plink2 2.0.0b1. `gwas` lock re-exported to `env/gwas.lock.yml`.
- 2026-12-16: `deconv` created (5.3 GB). R 4.5.3, Bioconductor 3.22, BayesPrism 2.2.3 and
  InstaPrism 0.1.6 (GitHub, unpinned: compare with `env/deconv_r_packages.tsv` after a rebuild),
  scran 1.40.0. Some suggested packages failed to build (rmarkdown, Seurat); not used.
- 2026-12-19: SMR 1.3.1 (Zhu et al. 2016 *Nat Genet*; SMR + HEIDI), static Linux binary from the
  Yang lab (`https://yanglab.westlake.edu.cn/software/smr/download/smr-1.3.1-linux-x86_64.zip`,
  zip md5 `581e534154303c19cf4c206cab8b0574`), unpacked on scratch, not in an env:
  `/scratch/users/gsantamaria/test_large_files/gwas_clock/software/smr_download/smr-1.3.1-linux-x86_64/smr`.
  Reinstall: `wget` the zip into that folder, check the md5, `unzip`.
