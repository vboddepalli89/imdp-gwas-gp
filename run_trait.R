#!/usr/bin/env Rscript
# Run the pipeline for one trait.
# Usage: Rscript run_trait.R config/traits/<trait>.yaml [run_id]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript run_trait.R config/traits/<trait>.yaml [run_id]")

for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)

cfg <- load_config(args[1])
cfg <- if (length(args) >= 2) init_run(cfg, args[2]) else init_run(cfg)
set.seed(cfg$run$seed)
log_msg(cfg, "Trait: ", cfg$trait$name, "  Output: ", cfg$out_dir)

pheno <- prepare_phenotypes(cfg)
prepare_genotypes(cfg, pheno$Taxa)
run_structure(cfg, pheno)

if ("gwas" %in% unlist(cfg$report$sections)) {
  gwas_res <- rbind(run_gapit(cfg, pheno), run_gemma(cfg, pheno))
  summarise_gwas(cfg, gwas_res)
}

# GP and report steps are added in later modules.
log_msg(cfg, "Finished")
