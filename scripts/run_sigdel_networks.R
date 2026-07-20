# ==============================================================================
# DRIVER: Build networks for the Sigdel2022 external validation cohort
# ==============================================================================
#
# Usage:
#   Rscript scripts/run_sigdel_networks.R            # all 327 files
#   Rscript scripts/run_sigdel_networks.R 10         # first 10 (smoke test)
#   Rscript scripts/run_sigdel_networks.R all force  # rebuild everything
#
# Networks already on disk are skipped unless `force` is given, so an
# interrupted run can simply be restarted.
# ==============================================================================

suppressMessages({
  library(dplyr); library(stringr); library(readr); library(janitor)
  library(tibble); library(yaml); library(immApex)
})

source("R/core/utils.R")
source("R/pipeline/01_import.R")
source("R/pipeline/01b_import_sigdel.R")

args  <- commandArgs(trailingOnly = TRUE)
limit <- if (length(args) >= 1 && args[1] != "all") as.integer(args[1]) else NULL
force <- length(args) >= 2 && args[2] == "force"

cfg <- load_config("config/config_sigdel.yml")

result <- run_sigdel_networks(cfg, force = force, limit = limit)

cat("\nBuild log written to:",
    file.path(cfg$paths$summary_dir, "sigdel_network_build_log.csv"), "\n")
