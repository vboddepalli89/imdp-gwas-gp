# Population structure for the lines retained for one trait:
# number of PCs (Q), kinship heatmap (K), LD decay and sNMF ancestry analysis.
# Outputs go to structure/. pcs_used.csv is read by the GWAS modules.

# Choose the number of PCs as the value of k (0..max_pcs) that minimises the BIC
# of lm(y ~ PC1 + ... + PCk), the same criterion as GAPIT's model selection.
choose_n_pcs <- function(pcs, pheno, max_pcs) {
  d <- merge(pheno, pcs, by = "Taxa")
  bic <- sapply(0:max_pcs, function(k) {
    f <- if (k == 0) y ~ 1 else as.formula(paste("y ~", paste0("PC", 1:k, collapse = " + ")))
    BIC(lm(f, data = d))
  })
  data.frame(n_pcs = 0:max_pcs, BIC = bic)
}

# Expected r2 under drift-recombination equilibrium (Hill and Weir 1988),
# with C = rho * distance and n the number of lines.
hill_weir <- function(C, n) {
  ((10 + C) / ((2 + C) * (11 + C))) *
    (1 + ((3 + C) * (12 + 12 * C + C^2)) / (n * (2 + C) * (11 + C)))
}

# Pairwise r2 for SNPs within max_dist (bp) on each chromosome.
ld_pairs <- function(M, map, max_dist) {
  out <- list()
  for (ch in sort(unique(map$Chromosome))) {
    idx <- which(map$Chromosome == ch)
    idx <- idx[order(map$Position[idx])]
    if (length(idx) < 2) next
    R2 <- cor(M[, idx, drop = FALSE])^2
    pos <- map$Position[idx]
    D <- abs(outer(pos, pos, "-"))
    keep <- upper.tri(D) & D <= max_dist
    out[[as.character(ch)]] <- data.frame(chr = ch, dist = D[keep], r2 = R2[keep])
  }
  do.call(rbind, out)
}

# Fit the Hill and Weir curve and return the distance where fitted r2 falls to
# half of its maximum.
ld_decay <- function(pairs, n) {
  pairs <- pairs[is.finite(pairs$r2), ]
  fit <- nls(r2 ~ hill_weir(rho * dist, n), data = pairs, start = list(rho = 0.001),
             control = nls.control(maxiter = 200, warnOnly = TRUE))
  rho <- coef(fit)[["rho"]]
  grid <- seq(0, max(pairs$dist), length.out = 5000)
  fitted <- hill_weir(rho * grid, n)
  half <- max(fitted) / 2
  list(rho = rho, half_decay_bp = grid[which(fitted <= half)[1]],
       curve = data.frame(dist = grid, r2 = fitted))
}

run_snmf <- function(cfg, M) {
  sc <- cfg$structure$snmf
  dir <- out_path(cfg, "structure", "snmf")
  dir.create(dir, showWarnings = FALSE)
  geno_file <- file.path(dir, "lines.geno")
  G <- round(M)                                   # imputed means rounded to 0/1/2
  writeLines(apply(t(G), 1, paste, collapse = ""), geno_file)   # one SNP per row
  Ks <- seq(sc$K[[1]], sc$K[[2]])
  proj <- LEA::snmf(geno_file, K = Ks, entropy = TRUE, repetitions = sc$reps,
                    project = "new", seed = cfg$run$seed, CPU = cfg$run$cores)
  ce <- sapply(Ks, function(k) min(LEA::cross.entropy(proj, K = k)))
  best_k <- Ks[which.min(ce)]
  run <- which.min(LEA::cross.entropy(proj, K = best_k))
  Q <- LEA::Q(proj, K = best_k, run = run)
  colnames(Q) <- paste0("Q", seq_len(ncol(Q)))
  Qdf <- data.frame(Taxa = rownames(M), Q,
                    group = paste0("G", apply(Q, 1, which.max)),
                    max_q = apply(Q, 1, max))
  write.csv(data.frame(K = Ks, cross_entropy = ce), out_path(cfg, "structure", "snmf_cross_entropy.csv"), row.names = FALSE)
  write.csv(Qdf, out_path(cfg, "structure", "snmf_Q.csv"), row.names = FALSE)

  ord <- order(Qdf$group, -Qdf$max_q)
  png(out_path(cfg, "structure", "snmf_barplot.png"), width = 2400, height = 700, res = 200)
  barplot(t(Q[ord, , drop = FALSE]), border = NA, space = 0, col = hcl.colors(best_k, "Dark 3"),
          xlab = "Lines", ylab = "Ancestry proportion", main = paste("sNMF, K =", best_k))
  dev.off()
  log_msg(cfg, "sNMF: K with lowest cross-entropy = ", best_k)
  best_k
}

run_structure <- function(cfg, pheno) {
  sc <- cfg$structure
  M <- readRDS(out_path(cfg, "geno", "geno_012.rds"))
  map <- read.csv(out_path(cfg, "geno", "map.csv"))
  K <- readRDS(out_path(cfg, "geno", "kinship.rds"))
  pcs <- read.csv(out_path(cfg, "geno", "pcs.csv"))
  pve <- read.csv(out_path(cfg, "geno", "pc_variance.csv"))

  # Q: number of PCs
  max_pcs <- min(cfg$genotype$max_pcs, ncol(pcs) - 1)
  bic <- choose_n_pcs(pcs, pheno, max_pcs)
  write.csv(bic, out_path(cfg, "structure", "pc_bic.csv"), row.names = FALSE)
  n_pcs <- if (identical(cfg$genotype$n_pcs, "auto")) bic$n_pcs[which.min(bic$BIC)] else as.integer(cfg$genotype$n_pcs)
  write.csv(pcs[, seq_len(n_pcs + 1), drop = FALSE], out_path(cfg, "structure", "pcs_used.csv"), row.names = FALSE)
  log_msg(cfg, "PCs used as covariates: ", n_pcs, if (identical(cfg$genotype$n_pcs, "auto")) " (lowest BIC)" else " (set in config)")

  png(out_path(cfg, "structure", "pca_scree.png"), width = 1200, height = 900, res = 200)
  plot(pve$PC, 100 * pve$var_explained, type = "b", pch = 19, xlab = "Principal component",
       ylab = "Variance explained (%)", main = "Scree plot")
  dev.off()
  png(out_path(cfg, "structure", "pca_pc1_pc2.png"), width = 1200, height = 1100, res = 200)
  plot(pcs$PC1, pcs$PC2, pch = 19, cex = 0.6,
       xlab = sprintf("PC1 (%.1f%%)", 100 * pve$var_explained[1]),
       ylab = sprintf("PC2 (%.1f%%)", 100 * pve$var_explained[2]))
  dev.off()

  # K: kinship heatmap, lines ordered by hierarchical clustering
  png(out_path(cfg, "structure", "kinship_heatmap.png"), width = 1600, height = 1600, res = 200)
  heatmap(K, symm = TRUE, labRow = NA, labCol = NA, col = hcl.colors(50, "YlOrRd", rev = TRUE),
          main = "VanRaden kinship")
  dev.off()

  # LD decay
  pairs <- ld_pairs(M, map, sc$ld_max_dist_kb * 1000)
  ld_by_chr <- lapply(split(pairs, pairs$chr), function(p) {
    d <- tryCatch(ld_decay(p, nrow(M)), error = function(e) NULL)
    data.frame(chr = p$chr[1], n_pairs = nrow(p),
               half_decay_kb = if (is.null(d)) NA else round(d$half_decay_bp / 1000, 1))
  })
  gw <- ld_decay(pairs, nrow(M))
  ld_tab <- rbind(do.call(rbind, ld_by_chr),
                  data.frame(chr = "genome", n_pairs = nrow(pairs), half_decay_kb = round(gw$half_decay_bp / 1000, 1)))
  write.csv(ld_tab, out_path(cfg, "structure", "ld_decay.csv"), row.names = FALSE)
  sub <- pairs[sample(nrow(pairs), min(nrow(pairs), 50000)), ]
  png(out_path(cfg, "structure", "ld_decay.png"), width = 1400, height = 1000, res = 200)
  plot(sub$dist / 1000, sub$r2, pch = 16, cex = 0.2, col = "grey60",
       xlab = "Distance (kb)", ylab = expression(r^2), main = "LD decay")
  lines(gw$curve$dist / 1000, gw$curve$r2, col = "firebrick", lwd = 2)
  abline(v = gw$half_decay_bp / 1000, lty = 2)
  dev.off()
  log_msg(cfg, "Genome-wide LD half-decay distance: ", round(gw$half_decay_bp / 1000, 1), " kb")

  if (isTRUE(sc$snmf$run)) {
    tryCatch(run_snmf(cfg, M), error = function(e) log_msg(cfg, "sNMF failed: ", conditionMessage(e)))
  }
  invisible(list(n_pcs = n_pcs, ld_half_decay_bp = gw$half_decay_bp))
}
