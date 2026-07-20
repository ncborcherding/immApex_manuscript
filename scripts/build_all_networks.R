# ==============================================================================
# DRIVER: Build networks across both cohorts
# ==============================================================================
#
# Single entry point for network construction on the primary cohort
# (Sanders_IA_2024) and the external validation cohort (Sigdel2022).
#
# Usage:
#   Rscript scripts/build_all_networks.R                  # both, resume
#   Rscript scripts/build_all_networks.R sanders          # primary only
#   Rscript scripts/build_all_networks.R sigdel           # external only
#   Rscript scripts/build_all_networks.R all force        # rebuild everything
#   Rscript scripts/build_all_networks.R sanders meta     # metadata refresh only
#
# Both cohorts skip networks that already exist unless `force` is given, so an
# interrupted run is restarted by re-issuing the same command.
#
# WARNING: do not run this while another build is writing to the same output
# directories. Two processes writing the same .rds files will corrupt them.
#
# ------------------------------------------------------------------------------
# On `force`
# ------------------------------------------------------------------------------
# Network construction depends only on sample_id, timepoint, tissue, and
# file_name. Changes confined to HLA columns, outcome labels, or excluded
# specimens do NOT invalidate existing networks; they invalidate the cached
# metadata that downstream steps read. In that case run with `meta` (seconds)
# rather than `force` (hours).
#
# Use `force` only when the network parameters themselves change: the edit
# distance threshold, V-gene filtering, or distance normalization.
# ==============================================================================

suppressMessages({
  library(dplyr); library(stringr); library(readr); library(readxl)
  library(janitor); library(tibble); library(yaml); library(immApex)
})

source("R/core/utils.R")
source("R/pipeline/01_import.R")
source("R/pipeline/01b_import_sigdel.R")
source("R/pipeline/02_networks.R")

args   <- commandArgs(trailingOnly = TRUE)
which_cohort <- if (length(args) >= 1) args[1] else "all"
mode         <- if (length(args) >= 2) args[2] else "resume"
force        <- identical(mode, "force")
meta_only    <- identical(mode, "meta")

stopifnot(which_cohort %in% c("all", "sanders", "sigdel"))

t_start <- Sys.time()
log_message("================================================================")
log_message(sprintf("BUILD ALL NETWORKS  |  cohort: %s  |  mode: %s",
                    which_cohort, mode))
log_message("================================================================")

# ==============================================================================
# COHORT 1: SANDERS_IA_2024 (primary)
# ==============================================================================

if (which_cohort %in% c("all", "sanders")) {
  log_message("")
  log_message("COHORT 1/2: Sanders_IA_2024")
  log_message("---------------------------")

  cfg <- load_config("config/config.yml")

  if (force) {
    # Full rerun: re-read and re-clean every raw .tsv.gz, then rebuild metadata
    # and every network from scratch. run_import(force = TRUE) rewrites both the
    # processed repertoire .rds files and metadata_objects.rds.
    log_message("[1/2] Full import (re-reading all raw repertoire files)...")
    import_results <- run_import(cfg, force = TRUE)
  } else {
    # Metadata is cheap to rebuild and is the piece most likely to be stale, so
    # it is always refreshed rather than loaded from cache.
    log_message("[1/3] Refreshing metadata...")
    metadata_obj <- refresh_metadata_only(cfg)
  }

  if (meta_only) {
    log_message("  meta mode: stopping before repertoire load and network build")
  } else {
    if (!force) {
      log_message("[2/3] Loading processed repertoires from cache...")
      processed_dir <- file.path(cfg$paths$processed_dir, "Processed")
      index_path    <- file.path(processed_dir, "repertoire_index.rds")

      if (!file.exists(index_path)) {
        # No cache yet: fall back to a full import, which also writes the index
        log_message("  No repertoire index found, running full import...")
        import_results <- run_import(cfg, force = TRUE)
      } else {
        rep_index <- readRDS(index_path)
        repertoire_list <- load_repertoires_from_index(rep_index, processed_dir)
        log_message(sprintf("  Loaded %d repertoires", length(repertoire_list)))

        vdjdb_ref <- NULL
        if (isTRUE(cfg$viral$enabled)) {
          vdjdb_ref <- load_vdjdb_reference(
            vdjdb_path = cfg$viral$vdjdb_path %||% "data/VDJdb/vdjdb.txt",
            min_score  = cfg$viral$vdjdb_min_score %||% 1,
            antigens   = cfg$viral$antigens %||% c("EBV", "CMV", "HCMV")
          )
        }

        import_results <- list(
          metadata        = metadata_obj,
          repertoire_list = repertoire_list,
          vdjdb_ref       = vdjdb_ref
        )
      }
    }

    log_message(sprintf("[%s] Building networks...", if (force) "2/2" else "3/3"))
    sanders_result <- run_networks(cfg, import_results, force = force)

    n_sanders <- length(list.files(file.path(cfg$paths$processed_dir, "Networks"),
                                   pattern = "\\.rds$"))
    log_message(sprintf("  Sanders networks on disk: %d", n_sanders))

    rm(import_results); invisible(gc())
  }
}

# ==============================================================================
# COHORT 2: SIGDEL2022 (external validation)
# ==============================================================================

if (which_cohort %in% c("all", "sigdel") && !meta_only) {
  log_message("")
  log_message("COHORT 2/2: Sigdel2022")
  log_message("----------------------")

  cfg_sigdel <- load_config("config/config_sigdel.yml")
  sigdel_result <- run_sigdel_networks(cfg_sigdel, force = force)

  n_sigdel <- length(list.files(file.path(cfg_sigdel$paths$processed_dir, "Networks"),
                                pattern = "\\.rds$"))
  log_message(sprintf("  Sigdel networks on disk: %d", n_sigdel))
}

# ==============================================================================
# SUMMARY
# ==============================================================================

log_message("")
log_message("================================================================")
log_message(sprintf("DONE in %.1f min",
                    as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
log_message("================================================================")
