# Configuration, logging and path helpers shared by all modules.

# Recursively merge list b into list a; values in b take precedence.
merge_config <- function(a, b) {
  for (nm in names(b)) {
    if (is.list(a[[nm]]) && is.list(b[[nm]]) && !is.null(names(b[[nm]]))) {
      a[[nm]] <- merge_config(a[[nm]], b[[nm]])
    } else {
      a[[nm]] <- b[[nm]]
    }
  }
  a
}

# Read defaults.yaml and a trait file, merge them and check required fields.
load_config <- function(trait_file, defaults_file = "config/defaults.yaml") {
  cfg <- merge_config(yaml::read_yaml(defaults_file), yaml::read_yaml(trait_file))
  required <- c("trait$name", "trait$column", "phenotype$file", "phenotype$id_col",
                "phenotype$input_type", "paths$genotype_prefix")
  for (r in required) {
    if (is.null(eval(parse(text = paste0("cfg$", r))))) {
      stop("Missing required config field: ", r, call. = FALSE)
    }
  }
  if (!cfg$phenotype$input_type %in% c("plot", "blue")) {
    stop("phenotype$input_type must be 'plot' or 'blue'", call. = FALSE)
  }
  cfg$trait_file <- trait_file
  cfg
}

# Create the run folder output/<trait>/<run_id>/ with its subfolders.
init_run <- function(cfg, run_id = format(Sys.time(), "%Y%m%d_%H%M")) {
  out <- file.path(cfg$paths$output_root, cfg$trait$name, run_id)
  for (d in c("geno", "structure", "pheno", "gwas", "gp", "logs")) {
    dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
  }
  yaml::write_yaml(cfg, file.path(out, "config_used.yaml"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  cfg$out_dir <- normalizePath(out, winslash = "/")
  cfg$log_file <- file.path(out, "logs", "run.log")
  cfg
}

log_msg <- function(cfg, ...) {
  line <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)
  message(line)
  if (!is.null(cfg$log_file)) cat(line, "\n", file = cfg$log_file, append = TRUE)
}

out_path <- function(cfg, step, file) file.path(cfg$out_dir, step, file)

# TRUE when the step should run: outputs are missing or force is set.
needs_run <- function(cfg, files) {
  isTRUE(cfg$run$force) || !all(file.exists(files))
}
