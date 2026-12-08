# IMDP GWAS and genomic prediction pipeline

R pipeline for GWAS and genomic prediction on the IMDP mungbean panel (Weilv-9 assembly). Each trait is described by one YAML file; the pipeline reads it, prepares phenotypes and genotypes, and writes all results to a dated run folder.

## Status

Implemented: configuration loading, phenotype input for line BLUEs, genotype preparation.
Planned: two-stage phenotype analysis with optional SpATS, GAPIT3 and GEMMA GWAS, GP model testing, Quarto report.

## Data

- `data/genotypes/Final_GWAS_Named_Filtered.{bed,bim,fam}`: fixed genotype set, 17,928 SNPs on 517 lines after PLINK `--geno 0.1 --maf 0.03`. Treat as read-only.
- `data/genotypes/duplicates_drop.txt`: duplicate entries (`_1`, `_2` suffixes) that are always excluded.
- `data/phenotypes/`: one file per trait or study.

PLINK 1.9 splits sample names at the underscore into family and individual IDs (`PI363374_2` becomes `PI363374` and `2`). The genotype module rebuilds the original names before matching.

## Running a trait

```r
renv::restore()   # first time only
```

```
Rscript run_trait.R config/traits/pod_length_image.yaml
```

To add a trait, copy `config/traits/_template.yaml`, set the trait column and phenotype file, and run the same command. Settings not given in the trait file are taken from `config/defaults.yaml`.

## Genotype step

For each trait the module keeps lines that have both genotypes and phenotypes, removes the listed duplicates, recomputes SNP missing rate and MAF on the retained lines, imputes missing calls by the SNP mean, and writes:

- `geno/geno_012.rds`: lines x SNPs matrix (alternate allele counts)
- `geno/map.csv`: SNP, chromosome, position, alleles
- `geno/kinship.rds`: VanRaden kinship matrix
- `geno/pcs.csv`, `geno/pc_variance.csv`: principal components
- `geno/geno_subset.{bed,bim,fam}`: unimputed PLINK subset for GEMMA

For the pod traits (368 lines), 17,353 of the 17,928 SNPs pass the recomputed filters (missing rate at most 0.10, MAF at least 0.03).

## Output

`output/<trait>/<run_id>/` contains `pheno/`, `geno/`, `gwas/`, `gp/`, `logs/`, the resolved configuration (`config_used.yaml`) and `sessionInfo.txt`. Passing the same `run_id` as a second argument reuses completed steps; set `run: force: true` to recompute them.

## Required packages

yaml, data.table, genio. Later modules add GAPIT, SpATS, lme4, BGLR, rrBLUP, ranger, xgboost and quarto.
