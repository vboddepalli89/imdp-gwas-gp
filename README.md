# IMDP GWAS and genomic prediction pipeline

R pipeline for GWAS and genomic prediction on the IMDP mungbean panel (Weilv-9 assembly). Each trait is described by one YAML file; the pipeline reads it, prepares phenotypes and genotypes, and writes all results to a dated run folder.

## Status

Implemented: configuration loading, phenotype input for line BLUEs, genotype preparation, population structure, GWAS (GAPIT3 and GEMMA) with a common summary.
Planned: two-stage phenotype analysis with optional SpATS, GP model testing, Quarto report.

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

## Population structure step

Run on the lines retained for each trait; outputs go to `structure/`.

- Number of PCs (Q): with `genotype: n_pcs: auto`, the number of PCs (0 to `max_pcs`) that minimises the BIC of a linear model of the trait on the PCs, as in GAPIT's model selection. An integer fixes the number. The chosen PCs are written to `pcs_used.csv` and used as covariates by GAPIT and GEMMA. A scree plot and a PC1 by PC2 plot are also written.
- Kinship (K): heatmap of the VanRaden matrix, lines ordered by hierarchical clustering.
- LD decay: r2 for SNP pairs within `structure: ld_max_dist_kb`, fitted with the Hill and Weir (1988) expectation. The distance at which fitted r2 falls to half its maximum is reported per chromosome and genome-wide (`ld_decay.csv`). This distance will define the window for candidate genes.
- Ancestry: `LEA::snmf` for K in the configured range, with K chosen by the lowest cross-entropy. Ancestry coefficients and group assignments are in `snmf_Q.csv`.

## GWAS step

GAPIT3 runs each model listed under `gwas: gapit: models` (MLM, CMLM, FarmCPU, BLINK) in its own folder. GEMMA runs a univariate LMM (Wald test) and, when `gwas: gemma: multivariate_traits` lists other columns of the same phenotype file, a multivariate LMM. All methods use the same markers, VanRaden kinship and principal components from the genotype step.

GEMMA has no Windows build. On Windows, install GEMMA inside WSL and set `paths: gemma_bin: "wsl gemma"` in `config/defaults.yaml`; file paths are converted automatically. If GEMMA is not found, the step is skipped with a note in the log.

One significance rule is applied to all methods (`gwas: threshold`):

- `bonferroni`: alpha divided by the number of SNPs
- `meff`: alpha divided by the effective number of tests (Li and Ji 2005), computed per chromosome
- `fdr`: Benjamini-Hochberg q-values at alpha, within each method

Outputs in `gwas/`: per-method results, `all_methods.csv`, `significant_snps.csv`, `overlap.csv` (methods detecting each significant SNP), `summary.csv` (genomic inflation factor and number of hits per method) and Manhattan and QQ plots in `gwas/plots/`.

## Output

`output/<trait>/<run_id>/` contains `pheno/`, `geno/`, `gwas/`, `gp/`, `logs/`, the resolved configuration (`config_used.yaml`) and `sessionInfo.txt`. Passing the same `run_id` as a second argument reuses completed steps; set `run: force: true` to recompute them.

## Required packages

yaml, data.table, genio, ggplot2, LEA (Bioconductor), GAPIT (from GitHub: `remotes::install_github("jiabowang/GAPIT")`), and the GEMMA executable. Later modules add SpATS, lme4, BGLR, rrBLUP, ranger, xgboost and quarto.
