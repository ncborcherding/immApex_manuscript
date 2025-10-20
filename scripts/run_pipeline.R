#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(yaml)
  library(glue)
})

setwd("~/Documents/GitHub/immApex_manuscript")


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
  source(here("R", "03_build_network.R"))
  source(here("R", "04_quantify_networks"))
  
  
  log_message("1) Importing metadata + repertoires...")
  out1 <- step01_import(cfg)
  
  log_message("2) Processing & clone summary...")
  out2 <- step02_process(cfg, out1)
  
  log_message("3) Patient-specific networks...")
  step03_build_network(cfg, out1)
  
  log_message("4) Quantifying metrics across networks...")
  step04_quantify_networks(cfg)
  
  
  log_message("✔ Pipeline complete.")
}


if (identical(environment(), globalenv())) main(commandArgs(trailingOnly = TRUE)[1])