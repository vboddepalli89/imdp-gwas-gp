# Phenotype step. Returns a data frame with columns Taxa and y (one value per line).
# input_type "blue": values are already line means or BLUEs and are used as given.
# input_type "plot": two-stage analysis (stage 1 within environment, optional SpATS;
#                    stage 2 across environments). Not yet implemented.

apply_transform <- function(y, how) {
  switch(how, none = y, log = log(y), sqrt = sqrt(y),
         stop("Unknown transform: ", how, call. = FALSE))
}

prepare_phenotypes <- function(cfg) {
  pc <- cfg$phenotype
  dat <- data.table::fread(pc$file, data.table = FALSE, check.names = FALSE)
  for (col in c(pc$id_col, cfg$trait$column)) {
    if (!col %in% names(dat)) stop("Column not found in phenotype file: ", col, call. = FALSE)
  }

  if (pc$input_type == "blue") {
    out <- data.frame(Taxa = trimws(as.character(dat[[pc$id_col]])),
                      y = as.numeric(dat[[cfg$trait$column]]))
    if (anyDuplicated(out$Taxa)) {
      stop("input_type is 'blue' but some lines appear more than once", call. = FALSE)
    }
  } else {
    stop("Two-stage analysis of plot data is not implemented yet", call. = FALSE)
  }

  n_na <- sum(is.na(out$y))
  out <- out[!is.na(out$y), ]
  out$y <- apply_transform(out$y, cfg$trait$transform)
  log_msg(cfg, "Phenotypes: ", nrow(out), " lines with values (", n_na, " missing removed)")
  write.csv(out, out_path(cfg, "pheno", "line_values.csv"), row.names = FALSE)
  out
}
