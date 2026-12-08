# GWAS summary: one significance threshold for all methods, list of significant
# SNPs, overlap between methods, Manhattan and QQ plots.

# Effective number of independent tests (Li and Ji 2005), summed over chromosomes.
meff_li_ji <- function(M, map) {
  total <- 0
  for (ch in unique(map$Chromosome)) {
    cols <- map$SNP[map$Chromosome == ch]
    if (length(cols) < 2) { total <- total + length(cols); next }
    ev <- abs(eigen(cor(M[, cols, drop = FALSE]), symmetric = TRUE, only.values = TRUE)$values)
    total <- total + sum((ev >= 1) + (ev - floor(ev)))
  }
  total
}

# Returns the p-value cutoff for bonferroni and meff, or NA for fdr (handled per method).
gwas_threshold <- function(cfg, n_snps) {
  rule <- cfg$gwas$threshold
  alpha <- cfg$gwas$alpha
  if (rule == "bonferroni") return(alpha / n_snps)
  if (rule == "meff") {
    M <- readRDS(out_path(cfg, "geno", "geno_012.rds"))
    map <- read.csv(out_path(cfg, "geno", "map.csv"))
    me <- meff_li_ji(M, map)
    log_msg(cfg, "Effective number of tests (Li and Ji): ", round(me))
    return(alpha / me)
  }
  if (rule == "fdr") return(NA_real_)
  stop("Unknown gwas$threshold: ", rule, call. = FALSE)
}

plot_manhattan <- function(res, cutoff, file, title) {
  res <- res[order(res$chr, res$pos), ]
  chr_len <- tapply(res$pos, res$chr, max)
  offset <- c(0, cumsum(as.numeric(chr_len)))[seq_along(chr_len)]
  names(offset) <- names(chr_len)
  res$x <- res$pos + offset[as.character(res$chr)]
  mids <- tapply(res$x, res$chr, function(v) mean(range(v)))
  p <- ggplot2::ggplot(res, ggplot2::aes(x, -log10(p), colour = factor(chr %% 2))) +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::scale_colour_manual(values = c("grey30", "grey65"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = mids, labels = names(mids)) +
    ggplot2::labs(x = "Chromosome", y = expression(-log[10](p)), title = title) +
    ggplot2::theme_classic()
  if (!is.na(cutoff)) p <- p + ggplot2::geom_hline(yintercept = -log10(cutoff), linetype = 2, colour = "firebrick")
  ggplot2::ggsave(file, p, width = 9, height = 3.5, dpi = 200)
}

plot_qq <- function(res, file, title) {
  obs <- sort(-log10(res$p), decreasing = TRUE)
  exp <- -log10(ppoints(length(obs)))
  lambda <- median(qchisq(res$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
  p <- ggplot2::ggplot(data.frame(exp, obs), ggplot2::aes(exp, obs)) +
    ggplot2::geom_abline(colour = "firebrick") +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::labs(x = "Expected -log10(p)", y = "Observed -log10(p)",
                  title = sprintf("%s (lambda = %.2f)", title, lambda)) +
    ggplot2::theme_classic()
  ggplot2::ggsave(file, p, width = 4, height = 4, dpi = 200)
  lambda
}

summarise_gwas <- function(cfg, res) {
  if (is.null(res) || !nrow(res)) {
    log_msg(cfg, "No GWAS results to summarise")
    return(invisible(NULL))
  }
  res <- res[!is.na(res$p), ]
  res$chr <- as.integer(res$chr)
  write.csv(res, out_path(cfg, "gwas", "all_methods.csv"), row.names = FALSE)

  n_snps <- length(unique(res$SNP))
  cutoff <- gwas_threshold(cfg, n_snps)
  plot_dir <- out_path(cfg, "gwas", "plots")
  dir.create(plot_dir, showWarnings = FALSE)

  sig <- list(); lambdas <- c()
  for (m in unique(res$method)) {
    r <- res[res$method == m, ]
    if (is.na(cutoff)) {
      r$q <- p.adjust(r$p, "BH")
      s <- r[r$q <= cfg$gwas$alpha, ]
    } else {
      s <- r[r$p <= cutoff, ]
    }
    sig[[m]] <- s
    plot_manhattan(r, cutoff, file.path(plot_dir, paste0("manhattan_", m, ".png")),
                   paste(cfg$trait$name, m))
    lambdas[m] <- plot_qq(r, file.path(plot_dir, paste0("qq_", m, ".png")), m)
  }
  sig_all <- do.call(rbind, lapply(sig, function(s) s[, c("method", "SNP", "chr", "pos", "p", "maf", "effect")]))
  write.csv(sig_all, out_path(cfg, "gwas", "significant_snps.csv"), row.names = FALSE)

  # Overlap: for each significant SNP, the methods that detect it
  if (!is.null(sig_all) && nrow(sig_all)) {
    ov <- aggregate(method ~ SNP + chr + pos, data = sig_all,
                    FUN = function(x) paste(sort(unique(x)), collapse = ";"))
    ov$n_methods <- lengths(strsplit(ov$method, ";"))
    ov <- ov[order(-ov$n_methods, ov$chr, ov$pos), ]
    write.csv(ov, out_path(cfg, "gwas", "overlap.csv"), row.names = FALSE)
  }
  summary_tab <- data.frame(method = names(lambdas), lambda = round(lambdas, 3),
                            n_significant = sapply(names(lambdas), function(m) nrow(sig[[m]])),
                            threshold = cfg$gwas$threshold,
                            p_cutoff = if (is.na(cutoff)) NA else signif(cutoff, 3))
  write.csv(summary_tab, out_path(cfg, "gwas", "summary.csv"), row.names = FALSE)
  log_msg(cfg, "GWAS summary: ", paste(summary_tab$method, summary_tab$n_significant, sep = "=", collapse = ", "))
  invisible(summary_tab)
}
