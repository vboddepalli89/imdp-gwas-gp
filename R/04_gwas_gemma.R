# GWAS with GEMMA: univariate LMM and, optionally, multivariate LMM.
# Uses the unimputed PLINK subset, the VanRaden kinship and the PCs from the
# genotype step. GEMMA has no Windows build; on Windows set paths$gemma_bin to
# "wsl gemma" (GEMMA installed inside WSL) or the step is skipped.

# Split a command such as "wsl gemma" into the program and its leading arguments.
gemma_command <- function(bin) {
  parts <- strsplit(trimws(bin), "\\s+")[[1]]
  list(cmd = parts[1], pre = parts[-1], wsl = parts[1] == "wsl")
}

# Convert C:/x/y to /mnt/c/x/y for GEMMA running under WSL.
to_wsl <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  sub("^([A-Za-z]):", "/mnt/\\L\\1", path, perl = TRUE)
}

gemma_available <- function(bin) {
  g <- gemma_command(bin)
  nzchar(Sys.which(g$cmd))
}

tidy_gemma <- function(file, method) {
  a <- read.table(file, header = TRUE, stringsAsFactors = FALSE)
  data.frame(method = method, SNP = a$rs, chr = a$chr, pos = a$ps,
             p = a$p_wald, maf = pmin(a$af, 1 - a$af),
             effect = if ("beta" %in% names(a)) a$beta else NA)
}

run_gemma <- function(cfg, pheno) {
  gm <- cfg$gwas$gemma
  mv_traits <- unlist(gm$multivariate_traits)
  if (!isTRUE(gm$univariate) && !length(mv_traits)) return(NULL)
  bin <- cfg$paths$gemma_bin
  if (!gemma_available(bin)) {
    log_msg(cfg, "GEMMA not found ('", bin, "'); skipping GEMMA")
    return(NULL)
  }
  g <- gemma_command(bin)
  p <- function(x) if (g$wsl) to_wsl(x) else normalizePath(x, winslash = "/", mustWork = FALSE)

  dir <- out_path(cfg, "gwas", "gemma")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  prefix <- out_path(cfg, "geno", "geno_subset")
  fam <- read.table(paste0(prefix, ".fam"), stringsAsFactors = FALSE)
  ids <- fam$V2

  # Phenotype matrix in .fam order: trait first, then any multivariate traits
  Y <- data.frame(y = pheno$y[match(ids, pheno$Taxa)])
  if (length(mv_traits)) {
    raw <- data.table::fread(cfg$phenotype$file, data.table = FALSE)
    raw_ids <- trimws(as.character(raw[[cfg$phenotype$id_col]]))
    for (t in mv_traits) Y[[t]] <- as.numeric(raw[[t]][match(ids, raw_ids)])
  }
  Y[is.na(Y)] <- -9
  fam_out <- cbind(fam[, 1:5], Y)
  write.table(fam_out, file.path(dir, "gemma_input.fam"), quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  for (ext in c("bed", "bim")) {
    file.copy(paste0(prefix, ".", ext), file.path(dir, paste0("gemma_input.", ext)), overwrite = TRUE)
  }

  K <- readRDS(out_path(cfg, "geno", "kinship.rds"))[ids, ids]
  write.table(K, file.path(dir, "kinship.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  pcs <- read.csv(out_path(cfg, "structure", "pcs_used.csv"))
  cov <- cbind(1, as.matrix(pcs[match(ids, pcs$Taxa), -1, drop = FALSE]))
  write.table(cov, file.path(dir, "covariates.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)

  base <- c(g$pre, "-bfile", p(file.path(dir, "gemma_input")),
            "-k", p(file.path(dir, "kinship.txt")),
            "-c", p(file.path(dir, "covariates.txt")),
            "-maf", "0", "-outdir", p(dir))
  run_one <- function(n, name) {
    log_msg(cfg, "GEMMA ", name)
    status <- system2(g$cmd, c(base, "-lmm", "1", "-n", n, "-o", name),
                      stdout = file.path(dir, paste0(name, ".log")), stderr = file.path(dir, paste0(name, ".err")))
    f <- file.path(dir, paste0(name, ".assoc.txt"))
    if (status != 0 || !file.exists(f)) {
      log_msg(cfg, "GEMMA ", name, " failed; see ", file.path(dir, paste0(name, ".err")))
      return(NULL)
    }
    f
  }

  out <- list()
  if (isTRUE(gm$univariate)) {
    f <- run_one("1", "uni")
    if (!is.null(f)) out$uni <- tidy_gemma(f, "GEMMA_LMM")
  }
  if (length(mv_traits)) {
    f <- run_one(as.character(seq_len(ncol(Y))), "multi")
    if (!is.null(f)) out$multi <- tidy_gemma(f, "GEMMA_mvLMM")
  }
  res <- do.call(rbind, out)
  if (!is.null(res)) write.csv(res, out_path(cfg, "gwas", "gemma_results.csv"), row.names = FALSE)
  res
}
