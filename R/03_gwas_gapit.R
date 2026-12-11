# GWAS with GAPIT3 (MLM, FarmCPU, BLINK).
# All models use the marker matrix, kinship and PCs written by the genotype step,
# so results are comparable with GEMMA. Each model runs in its own folder.

# Standardise a GAPIT results table to SNP, chr, pos, p, maf, effect.
# Column names differ between GAPIT versions, so they are matched by pattern.
tidy_gapit <- function(res, model) {
  pick <- function(pat) {
    hit <- grep(pat, names(res), ignore.case = TRUE, value = TRUE)
    if (length(hit)) res[[hit[1]]] else NA
  }
  data.frame(method = paste0("GAPIT_", model),
             SNP = pick("^SNP$"),
             chr = pick("^Chr(omosome)?$"),
             pos = pick("^Pos(ition)?$"),
             p = pick("^P\\.value$"),
             maf = pick("^maf$"),
             effect = pick("effect"))
}

run_gapit <- function(cfg, pheno) {
  models <- unlist(cfg$gwas$gapit$models)
  if (!length(models)) return(NULL)
  files <- out_path(cfg, "gwas", paste0("gapit_", models, ".csv"))
  if (!needs_run(cfg, files)) {
    log_msg(cfg, "GAPIT: outputs exist, skipping")
    return(do.call(rbind, lapply(files, read.csv)))
  }

  M <- readRDS(out_path(cfg, "geno", "geno_012.rds"))
  map <- read.csv(out_path(cfg, "geno", "map.csv"))
  K <- readRDS(out_path(cfg, "geno", "kinship.rds"))
  pcs <- read.csv(out_path(cfg, "structure", "pcs_used.csv"))

  ids <- intersect(pheno$Taxa, rownames(M))
  myY <- data.frame(Taxa = ids, pheno$y[match(ids, pheno$Taxa)])
  names(myY)[2] <- cfg$trait$name
  myGD <- data.frame(Taxa = ids, M[ids, , drop = FALSE], check.names = FALSE)
  myGM <- map[, c("SNP", "Chromosome", "Position")]
  myKI <- data.frame(Taxa = ids, K[ids, ids], check.names = FALSE)
  myCV <- if (ncol(pcs) > 1) pcs[match(ids, pcs$Taxa), ] else NULL

  out <- list()
  for (i in seq_along(models)) {
    m <- models[i]
    wd <- out_path(cfg, "gwas", file.path("gapit", m))
    dir.create(wd, recursive = TRUE, showWarnings = FALSE)
    log_msg(cfg, "GAPIT ", m, ": ", nrow(myY), " lines, ", ncol(M), " SNPs")
    old <- setwd(wd)
    res <- tryCatch({
      g <- GAPIT::GAPIT(Y = myY, GD = myGD, GM = myGM, KI = myKI, CV = myCV,
                         PCA.total = 0, model = m, file.output = TRUE)
      r <- g$GWAS
      if (is.null(r)) {
        # Fall back to the results file written by GAPIT
        f <- list.files(".", pattern = "GWAS.?Results.*\\.csv$", full.names = TRUE)
        if (length(f)) r <- read.csv(f[1], check.names = FALSE)
      }
      r
    }, error = function(e) {
      log_msg(cfg, "GAPIT ", m, " failed: ", conditionMessage(e)); NULL
    }, finally = setwd(old))
    if (is.null(res)) next
    tid <- tidy_gapit(res, m)
    write.csv(tid, files[i], row.names = FALSE)
    out[[m]] <- tid
  }
  do.call(rbind, out)
}
