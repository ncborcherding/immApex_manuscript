#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(yaml)
  library(glue)
})


here <- function(...) normalizePath(file.path(...), mustWork = FALSE)


main <- function(cfg_path = here("config", "config.yml")) {
  cfg <- yaml::read_yaml(cfg_path)
  
  
  dir.create(cfg$paths$processed_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(cfg$paths$processed_dir, "individualNetworks"),
             showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$paths$viz_dir, showWarnings = FALSE, recursive = TRUE)
  
  
  source(here("R", "utils.R"))
  source(here("R", "01_import.R"))
  source(here("R", "02_process.R"))
  source(here("R", "03_diversity.R"))
  source(here("R", "04_network_build.R"))
  source(here("R", "05_network_metrics.R"))
  source(here("R", "06_bootstrap.R"))
  
  
  log_message("1) Importing metadata + repertoires …")
  out1 <- step01_import(cfg)
  
  
  log_message("2) Processing & clone summary …")
  out2 <- step02_process(cfg, out1)
  
  
  log_message("3) Diversity (PBMC/Kidney/DRTC) …")
  step03_diversity(cfg, out1)
  
  
  log_message("4) Global network (by V gene) …")
  step04_network_build(cfg)
  
  
  log_message("5) Patient-specific networks + metrics …")
  step05_network_metrics(cfg, out1)
  
  
  log_message("6) Bootstrap diversity & networks …")
  step06_bootstrap(cfg, out1)
  
  
  log_message("✔ Pipeline complete.")
}


if (identical(environment(), globalenv())) main(commandArgs(trailingOnly = TRUE)[1])