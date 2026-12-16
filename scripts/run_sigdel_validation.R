#!/usr/bin/env Rscript
# ==============================================================================
# SIGDEL 2022 EXTERNAL VALIDATION DRIVER
# ==============================================================================
#
# External validation of the primary-cohort (Sanders_IA_2024) network topology
# model on the Sigdel2022 cohort, restricted to the D0 (pre-transplant) stratum:
# 91 AR vs 98 STA, all standard prep.
#
# Outcome labels are derived from immuneACCESS filenames (AR_/STA_ prefix). No
# clinical metadata exists for this cohort. Every row carries
# label_source = "filename".
#
# Usage:
#   Rscript scripts/run_sigdel_validation.R quantify   # step 03, D0 only, resumable
#   Rscript scripts/run_sigdel_validation.R unify      # lean external assembly
#   Rscript scripts/run_sigdel_validation.R transfer   # arm (1): locked model
#   Rscript scripts/run_sigdel_validation.R refit      # arm (2): de novo refit
#   Rscript scripts/run_sigdel_validation.R all
#
# Add --force to recompute cached per-network metrics.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args) >= 1) args[1] else "all"
force <- "--force" %in% args

valid <- c("quantify", "unify", "transfer", "refit", "all")
if (!stage %in% valid) {
  stop(sprintf("Unknown stage '%s'. Expected one of: %s",
               stage, paste(valid, collapse = ", ")))
}

source("R/main.R")
cfg <- load_config("config/config_sigdel.yml")

out_dir <- file.path(cfg$paths$summary_dir, "ExternalValidation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_it <- function(s) identical(stage, s) || identical(stage, "all")

# ---- Stage: quantify ---------------------------------------------------------
# ~3-6 h for the 189 D0 networks (940M edges). Resumable: per-network metrics
# are cached and skipped unless --force.
if (run_it("quantify")) {
  log_message("══ SIGDEL VALIDATION: quantify ══")
  t0 <- Sys.time()
  res <- run_quantify(cfg, network_results = NULL, force = force)
  log_message(sprintf("quantify done in %.1f min | processed=%d skipped=%d",
                      as.numeric(difftime(Sys.time(), t0, units = "mins")),
                      res$n_processed, res$n_skipped))
}

# ---- Stage: unify ------------------------------------------------------------
if (run_it("unify")) {
  log_message("══ SIGDEL VALIDATION: unify ══")
  ext <- run_unify_external(cfg)
  log_message(sprintf("unify done | %d rows, %d cols", nrow(ext$df), ncol(ext$df)))
}

# ---- Stages: validation arms -------------------------------------------------
if (run_it("transfer")) {
  log_message("══ SIGDEL VALIDATION: arm 1, locked-model transfer ══")
  run_external_transfer(cfg, out_dir = out_dir)
}

if (run_it("refit")) {
  log_message("══ SIGDEL VALIDATION: arm 2, de novo refit ══")
  run_external_refit(cfg, out_dir = out_dir)
}

log_message("DONE")
