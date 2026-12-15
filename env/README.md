# Software environments

Micromamba environments used by this project. Environments are installed outside the repo, in the
default micromamba location (`~/.mambarc`: `/work/projects/car_t_methylome/software/micromamba/envs`).

| Env | Used by | Spec (what we asked for) | Lock (what was installed) |
|---|---|---|---|
| `gwas` | `scripts/genotypes/`, `scripts/gwas/` (GATK, bcftools, plink2) | `scripts/genotypes/env_gwas.yml` | `env/gwas.lock.yml` |
| `mr` | `scripts/mr/` (aim 5: MR, colocalisation, sumstats standardisation) | `env/mr.yml` + `env/mr_post_install.R` | `env/mr.lock.yml` + `env/mr_r_packages.tsv` |

The clock scripts use the cluster's R module (`r-4.3.1`), not a micromamba env.

Lock files are `.yml`, not `.txt`: `.gitignore` excludes `*.txt`.

## Rebuild

```bash
# exact versions (preferred)
micromamba create -f env/mr.lock.yml
micromamba run -n mr Rscript env/mr_post_install.R      # SNPlocs dbSNP155 GRCh37/38, mr.raps, TwoSampleMR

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
