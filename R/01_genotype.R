# Genotype preparation for one trait.
# Reads the fixed PLINK set (read-only), restores sample names, drops listed
# duplicates, keeps lines that have phenotypes, filters SNPs on those lines,
# imputes missing calls and writes the inputs used by GAPIT, GEMMA and GP.

# PLINK 1.9 splits VCF sample names at "_" into FID and IID (for example
# PI363374_2 becomes FID PI363374, IID 2). Rebuild the original name.
restore_ids <- function(fam) {
  ifelse(fam$fam == fam$id | fam$fam == "0", fam$id, paste(fam$fam, fam$id, sep = "_"))
}

read_genotypes <- function(prefix) {
  g <- genio::read_plink(prefix, verbose = FALSE)
  ids <- restore_ids(g$fam)
  if (anyDuplicated(ids)) stop("Duplicate sample IDs after restoring names", call. = FALSE)
  colnames(g$X) <- ids
  list(X = g$X, bim = g$bim)          # X: SNPs x lines, 0/1/2 copies of alt allele, NA missing
}

prepare_genotypes <- function(cfg, pheno_ids) {
  files <- out_path(cfg, "geno", c("geno_012.rds", "map.csv", "kinship.rds", "pcs.csv"))
  if (!needs_run(cfg, files)) {
    log_msg(cfg, "Genotype step: outputs exist, skipping")
    return(invisible(files))
  }
  gc <- cfg$genotype
  g <- read_genotypes(cfg$paths$genotype_prefix)
  log_msg(cfg, "Read ", nrow(g$X), " SNPs x ", ncol(g$X), " lines")

  drop <- if (!is.null(cfg$paths$drop_ids) && file.exists(cfg$paths$drop_ids)) {
    trimws(readLines(cfg$paths$drop_ids))
  } else character(0)
  keep <- setdiff(intersect(colnames(g$X), pheno_ids), drop)
  missing_geno <- setdiff(pheno_ids, colnames(g$X))
  if (length(missing_geno)) {
    log_msg(cfg, length(missing_geno), " phenotyped lines have no genotype and are excluded")
    writeLines(missing_geno, out_path(cfg, "geno", "pheno_without_geno.txt"))
  }
  X <- g$X[, keep, drop = FALSE]
  log_msg(cfg, "Retained ", ncol(X), " lines with phenotypes (", length(drop), " IDs on drop list)")

  # SNP filters recomputed on the retained lines
  miss <- rowMeans(is.na(X))
  p <- rowMeans(X, na.rm = TRUE) / 2
  maf <- pmin(p, 1 - p)
  ok <- miss <= gc$max_missing & maf >= gc$maf_min & !is.na(maf)
  X <- X[ok, , drop = FALSE]
  bim <- g$bim[ok, ]
  log_msg(cfg, "SNPs after missing <= ", gc$max_missing, " and MAF >= ", gc$maf_min, ": ", nrow(X))

  X_raw <- X                                  # unimputed 0/1/2 with NA, for GEMMA

  # Impute missing calls per SNP
  for (i in which(rowSums(is.na(X)) > 0)) {
    v <- X[i, ]
    fill <- if (gc$impute == "mode") as.numeric(names(which.max(table(v)))) else mean(v, na.rm = TRUE)
    v[is.na(v)] <- fill
    X[i, ] <- v
  }

  M <- t(X)                                   # lines x SNPs
  map <- data.frame(SNP = bim$id, Chromosome = bim$chr, Position = bim$pos,
                    ref = bim$ref, alt = bim$alt)

  # VanRaden (2008) kinship
  p <- colMeans(M) / 2
  Z <- sweep(M, 2, 2 * p)
  K <- tcrossprod(Z) / (2 * sum(p * (1 - p)))

  pcs <- prcomp(M, center = TRUE, scale. = FALSE, rank. = gc$max_pcs)
  pc_df <- data.frame(Taxa = rownames(M), pcs$x)
  var_expl <- pcs$sdev^2 / sum(pcs$sdev^2)

  saveRDS(M, files[1])
  write.csv(map, files[2], row.names = FALSE)
  saveRDS(K, files[3])
  write.csv(pc_df, files[4], row.names = FALSE)
  write.csv(data.frame(PC = seq_along(var_expl), var_explained = var_expl)[1:min(20, length(var_expl)), ],
            out_path(cfg, "geno", "pc_variance.csv"), row.names = FALSE)

  # PLINK subset for GEMMA, unimputed (GEMMA imputes internally).
  # The phenotype column is filled in by the GEMMA module.
  genio::write_plink(out_path(cfg, "geno", "geno_subset"), X = X_raw,
                     bim = bim, fam = data.frame(fam = rownames(M), id = rownames(M),
                                                 pat = 0, mat = 0, sex = 0, pheno = -9),
                     verbose = FALSE)
  log_msg(cfg, "Genotype step done: ", nrow(M), " lines x ", ncol(M), " SNPs")
  invisible(files)
}
