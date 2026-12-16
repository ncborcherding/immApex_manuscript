# ==============================================================================
# 04b: LEAN UNIFIED DATAFRAME FOR EXTERNAL VALIDATION COHORTS
# ==============================================================================
#
# Assembles a minimal unified dataframe for a cohort that has repertoires,
# networks and outcome labels but NO clinical metadata.
#
# Why this exists instead of a cohort flag in 04_unify.R: run_unify() references
# `status_3mo` and `induction` unguarded inside generate_sample_summary()'s
# summarise() (04_unify.R ~1840), in a call site wrapped in no tryCatch, so it
# throws for any cohort lacking those columns -- and it throws AFTER writing the
# unified dataframe, leaving a half-finished run. Gating it would mean 15+ sites
# across ~1,500 lines of plotting code that the primary cohort's published
# figures depend on. This module touches none of it.
#
# Depends on: R/core/utils.R (add_size_normalized_metrics, log_message, %||%)
# Inputs:  <processed_dir>/Metrics/*_Metrics.rds, <summary_dir>/<cohort>_sample_metadata.csv
# Outputs: <summary_dir>/unified_graph_metrics.{rds,csv}
# ==============================================================================


#' Collect graph-level metrics across an external cohort's networks
#'
#' Mirrors the metric-collection loop in build_unified_dataframe()
#' (04_unify.R:302-324) and nothing else. Only graph-level metrics are read;
#' node- and cluster-level metrics are left on disk.
#'
#' @param cfg Configuration from load_config()
#' @return Tibble of graph metrics, one row per network, with `metric_file`
#' @export
collect_external_graph_metrics <- function(cfg) {
  metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics")
  metric_files <- list.files(metrics_dir, pattern = "_Metrics\\.rds$", full.names = TRUE)

  if (length(metric_files) == 0) {
    stop(sprintf("No *_Metrics.rds found in %s. Run the quantify stage first.", metrics_dir))
  }
  log_message(sprintf("  Reading %d metric files", length(metric_files)))

  out <- purrr::map_dfr(metric_files, function(f) {
    m <- tryCatch(readRDS(f), error = function(e) {
      log_warning(sprintf("  Unreadable metric file: %s", basename(f)))
      NULL
    })
    if (is.null(m) || is.null(m$graph_metrics)) return(NULL)
    gm <- m$graph_metrics
    gm$metric_file <- basename(f)
    gm
  })

  log_message(sprintf("  Collected graph metrics: %d rows x %d cols", nrow(out), ncol(out)))
  out
}


#' Fit per-metric size-correction models on a reference cohort
#'
#' Reconstructs the size correction the primary cohort used, so an external
#' cohort can be residualized on the SAME curve rather than its own. The fitted
#' objects are not persisted by the primary pipeline, so they are refit here;
#' GAM fitting is deterministic, which makes this an exact reconstruction that
#' `verify_size_correction()` checks against the stored `*_resid` columns.
#'
#' @param df Reference dataframe (e.g. the primary cohort's unified metrics)
#' @param metrics Character vector of metric names (unsuffixed)
#' @param gam_k Spline knots; must match the reference run's `gam_knots`
#' @param size_col Size column, default "n_nodes"
#' @return Named list of fitted models, each list(method=, fit=)
#' @export
fit_size_correction <- function(df, metrics, gam_k = 10, size_col = "n_nodes") {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required to reconstruct the GAM size correction.")
  }
  df$log_n_nodes <- log10(df[[size_col]] + 1)

  models <- list()
  for (metric in metrics) {
    if (!metric %in% names(df)) {
      log_warning(sprintf("  Metric absent from reference cohort, skipping: %s", metric))
      next
    }
    ok <- !is.na(df[[metric]]) & !is.na(df$log_n_nodes)
    if (sum(ok) < 10) {
      log_warning(sprintf("  Too few non-NA values to fit size correction: %s", metric))
      next
    }
    d <- data.frame(metric = df[[metric]][ok], log_n_nodes = df$log_n_nodes[ok])
    fit <- tryCatch(
      mgcv::gam(metric ~ s(log_n_nodes, k = gam_k), data = d),
      error = function(e) {
        log_warning(sprintf("  GAM failed for %s (%s); falling back to linear", metric, e$message))
        stats::lm(metric ~ log_n_nodes, data = d)
      }
    )
    models[[metric]] <- list(
      method    = if (inherits(fit, "gam")) "gam" else "linear",
      fit       = fit,
      gam_k     = gam_k,
      ref_range = range(d$log_n_nodes),
      ref_n     = nrow(d)
    )
  }
  log_message(sprintf("  Fitted size corrections for %d metrics", length(models)))
  models
}


#' Verify reconstructed size-correction models reproduce stored residuals
#'
#' A guard, not a formality. If the reconstruction does not reproduce the
#' reference cohort's stored `*_resid` columns, the reference run used different
#' settings than its config states and no cross-cohort transfer built on these
#' models is auditable.
#'
#' @param models Output of fit_size_correction()
#' @param df The same reference dataframe, carrying `<metric>_resid` columns
#' @param tol Maximum acceptable mean absolute difference
#' @return Tibble with one row per metric: max_abs_diff, mean_abs_diff, passed
#' @export
verify_size_correction <- function(models, df, tol = 1e-6) {
  df$log_n_nodes <- log10(df$n_nodes + 1)

  rows <- lapply(names(models), function(metric) {
    rcol <- paste0(metric, "_resid")
    if (!rcol %in% names(df)) {
      return(data.frame(metric = metric, n = NA_integer_, mean_abs_diff = NA_real_,
                        max_abs_diff = NA_real_, passed = NA, note = "no stored _resid"))
    }
    pred <- as.numeric(stats::predict(models[[metric]]$fit,
                                      newdata = data.frame(log_n_nodes = df$log_n_nodes)))
    recon <- df[[metric]] - pred
    ok <- !is.na(recon) & !is.na(df[[rcol]])
    d <- abs(recon[ok] - df[[rcol]][ok])
    data.frame(metric = metric, n = sum(ok),
               mean_abs_diff = mean(d), max_abs_diff = max(d),
               passed = mean(d) < tol, note = "")
  })
  res <- do.call(rbind, rows)
  n_pass <- sum(res$passed, na.rm = TRUE)
  log_message(sprintf("  Size-correction reconstruction: %d/%d metrics reproduce stored residuals (tol=%g)",
                      n_pass, sum(!is.na(res$passed)), tol))
  res
}


#' Apply reference-fitted size corrections to a new cohort
#'
#' @param models Output of fit_size_correction()
#' @param newdata Dataframe with the raw metrics and the size column
#' @param size_col Size column, default "n_nodes"
#' @param suffix Suffix for the residual columns
#' @return `newdata` with `<metric><suffix>` columns added, plus an
#'   `n_outside_reference_support` attribute per metric
#' @export
apply_size_correction <- function(models, newdata, size_col = "n_nodes",
                                  suffix = "_resid") {
  newdata$log_n_nodes <- log10(newdata[[size_col]] + 1)
  support <- list()

  for (metric in names(models)) {
    if (!metric %in% names(newdata)) next
    m <- models[[metric]]
    pred <- as.numeric(stats::predict(m$fit,
                                      newdata = data.frame(log_n_nodes = newdata$log_n_nodes)))
    newdata[[paste0(metric, suffix)]] <- newdata[[metric]] - pred

    outside <- sum(newdata$log_n_nodes < m$ref_range[1] |
                     newdata$log_n_nodes > m$ref_range[2], na.rm = TRUE)
    support[[metric]] <- outside
  }
  attr(newdata, "n_outside_reference_support") <- support
  n_out <- unique(unlist(support))
  log_message(sprintf("  Applied reference size correction to %d metrics; samples outside reference support: %s",
                      length(models), paste(n_out, collapse = "/")))
  newdata
}


#' Assemble the lean unified dataframe for an external cohort
#'
#' @param cfg Configuration from load_config()
#' @param metadata_path Optional explicit path to the cohort's sample metadata
#'   CSV; defaults to `<summary_dir>/<cohort>_sample_metadata.csv`
#' @param write Whether to write the unified dataframe to disk
#' @return list(df=, metrics=, metadata_path=)
#' @export
run_unify_external <- function(cfg, metadata_path = NULL, write = TRUE) {
  log_message("STEP 04b: EXTERNAL COHORT UNIFICATION (lean)")
  log_message("═══════════════════════════════════════════════════════")

  cohort <- tolower(cfg$cohort$name %||% "external")

  # ---- 1. graph metrics ------------------------------------------------------
  gm <- collect_external_graph_metrics(cfg)

  # ---- 2. sample metadata ----------------------------------------------------
  if (is.null(metadata_path)) {
    # The import step names this file after the cohort, but not always with the
    # cohort key as spelled in the config (Sigdel2022 -> sigdel_sample_metadata.csv).
    # Try the derived name, then fall back to whatever *_sample_metadata.csv exists.
    candidates <- c(
      file.path(cfg$paths$summary_dir, sprintf("%s_sample_metadata.csv", cohort)),
      Sys.glob(file.path(cfg$paths$summary_dir, "*_sample_metadata.csv"))
    )
    found <- candidates[file.exists(candidates)]
    if (length(found) == 0) {
      stop(sprintf("No sample metadata found in %s (looked for %s_sample_metadata.csv and *_sample_metadata.csv)",
                   cfg$paths$summary_dir, cohort))
    }
    if (length(unique(found)) > 1) {
      log_warning(sprintf("  Multiple sample-metadata files found; using %s", basename(found[1])))
    }
    metadata_path <- found[1]
  }
  if (!file.exists(metadata_path)) {
    stop(sprintf("Sample metadata not found: %s", metadata_path))
  }
  log_message(sprintf("  Sample metadata file: %s", basename(metadata_path)))
  meta <- utils::read.csv(metadata_path, stringsAsFactors = FALSE)
  log_message(sprintf("  Sample metadata: %d rows", nrow(meta)))

  # The metric filename is derived from the network filename, which is derived
  # from the repertoire filename, so sample_tag can be recovered from it and
  # used with sample_id as the join key. Joining on sample_id alone would be
  # wrong: AR patients carry several draws under one sample_id.
  gm$sample_tag <- sub("_Network_Metrics\\.rds$", "", gm$metric_file)
  gm$sample_tag <- mapply(function(tag, sid) sub(paste0("^", sid, "_"), "", tag),
                          gm$sample_tag, gm$sample_id, USE.NAMES = FALSE)

  keep_meta <- intersect(
    c("sample_id", "sample_tag", "group", "timepoint", "prep",
      "is_rejection_draw", "tissue", "outcome", "label_source"),
    names(meta)
  )
  meta_small <- meta[, keep_meta, drop = FALSE]

  # tissue/timepoint already ride along on graph_metrics from network metadata
  dup <- setdiff(intersect(names(gm), names(meta_small)), c("sample_id", "sample_tag"))
  if (length(dup) > 0) meta_small <- meta_small[, !names(meta_small) %in% dup, drop = FALSE]

  df <- dplyr::left_join(gm, meta_small, by = c("sample_id", "sample_tag"))

  unmatched <- sum(is.na(df$group))
  if (unmatched > 0) {
    log_warning(sprintf("  %d rows did not match sample metadata", unmatched))
  }

  # ---- 3. outcome -----------------------------------------------------------
  # Derived from `group`, NOT from the metadata's `outcome` string. The config
  # emits "Non-Stable" while the modeling code derives "NonStable"; deriving
  # from `group` sidesteps that mismatch rather than papering over it.
  gmap <- cfg$labels$group_map %||% list()
  df$outcome_raw <- df$outcome
  df$outcome <- factor(
    ifelse(df$group == "STA", "Stable", "NonStable"),
    levels = c("Stable", "NonStable")
  )
  df$non_stable_binary <- as.integer(df$outcome == "NonStable")

  log_message("  Outcome (from filename group prefix):")
  print(table(df$group, df$outcome, useNA = "ifany"))

  # ---- 4. within-cohort size normalization ----------------------------------
  # This is the SENSITIVITY arm. The primary (transfer) arm residualizes on the
  # reference cohort's curve via fit_size_correction()/apply_size_correction(),
  # because a within-cohort refit centres every residual at zero and therefore
  # invalidates the reference model's intercept.
  metrics_to_normalize <- cfg$size_normalization$metrics_to_normalize %||%
    c("modularity", "density", "mean_degree", "global_clust_coef",
      "n_communities", "giant_comp_frac", "mean_local_clust",
      "degree_entropy", "mean_kcore", "mean_strength")

  log_message("  Adding within-cohort size-normalized metrics (sensitivity arm)...")
  df <- add_size_normalized_metrics(
    df,
    metrics  = metrics_to_normalize,
    size_col = cfg$size_normalization$size_column %||% "n_nodes",
    method   = cfg$size_normalization$residualization_method %||% "auto",
    gam_k    = cfg$size_normalization$gam_knots %||% 10
  )

  resid_cols <- grep("_resid$", names(df), value = TRUE)
  log_message(sprintf("  Residual columns created: %d", length(resid_cols)))

  # ---- 5. write -------------------------------------------------------------
  if (write) {
    dir.create(cfg$paths$summary_dir, recursive = TRUE, showWarnings = FALSE)
    rds_path <- file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds")
    csv_path <- file.path(cfg$paths$summary_dir, "unified_graph_metrics.csv")
    saveRDS(df, rds_path)
    utils::write.csv(df, csv_path, row.names = FALSE)
    log_message(sprintf("  Wrote %s", rds_path))
  }

  log_message(sprintf("External unification complete: %d rows x %d cols", nrow(df), ncol(df)))
  list(df = df, metrics = resid_cols, metadata_path = metadata_path)
}
