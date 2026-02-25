# ==============================================================================
# PIPELINE STEP 05: STATISTICAL ANALYSIS
# ==============================================================================
#
# This module handles:
# - Temporal analysis with mixed-effects models
# - Tissue comparisons
# - Clinical outcome associations
# - HLA mismatch effects
# - DRTC-specific analyses
# - Sensitivity/bootstrap testing
#
# Size correction is handled by residualization in Step 04 (GAM/linear).
# LMMs here use residualized metrics directly, without log(n_nodes).
#
# Depends on: R/core/utils.R, lme4, emmeans
# Inputs: unified_graph_metrics.rds
# Outputs: Statistical test results in Summaries/StatisticalTests/
#
# ==============================================================================

# Set global seed for reproducibility in bootstrap/permutation tests
STATISTICS_SEED <- 42

# ==============================================================================
# MAIN STATISTICS FUNCTION
# ==============================================================================

#' Run comprehensive statistical analysis
#'
#' Performs all statistical comparisons with size adjustment,
#' multiple testing correction, and effect size reporting.
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param run_sensitivity Also run bootstrap sensitivity analysis
#' @return List with all statistical results
#' @export
run_statistics <- function(cfg, unified_df, run_sensitivity = TRUE) {
  log_message("STEP 05: STATISTICAL ANALYSIS")
  log_message("═══════════════════════════════════════════════════════")

  # Create output directory
  output_dir <- file.path(cfg$paths$summary_dir, "StatisticalTests")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Prepare data
  analysis_df <- prepare_analysis_data(unified_df, cfg)

  # Use canonical metric definitions from utils.R (single source of truth)
  metric_defs <- get_metric_definitions(analysis_df)
  available_metrics <- metric_defs$all

  log_message(sprintf("Analyzing %d network metrics", length(available_metrics)))
  log_message(sprintf("Repertoire size range: %d to %d nodes",
                      min(analysis_df$n_nodes, na.rm = TRUE),
                      max(analysis_df$n_nodes, na.rm = TRUE)))

  results <- list(
    temporal = list(),
    tissue = list(),
    clinical = list(),
    hla = list(),
    drtc = list(),
    viral = list(),
    sensitivity = list()
  )

  # Run analyses
  log_message("[1/7] Temporal analysis with mixed-effects models...")
  results$temporal <- run_temporal_analysis(analysis_df, available_metrics)

  log_message("[2/7] Tissue comparisons...")
  results$tissue <- run_tissue_analysis(analysis_df, available_metrics)

  log_message("[3/7] Clinical outcome analysis...")
  results$clinical <- run_clinical_analysis(analysis_df, available_metrics)

  log_message("[4/7] HLA mismatch analysis...")
  results$hla <- run_hla_mismatch_tests(analysis_df, available_metrics)

  log_message("[5/7] DRTC-specific analysis...")
  results$drtc <- run_drtc_analysis(analysis_df)

  log_message("[6/7] Viral (EBV/CMV) analysis...")
  results$viral <- run_viral_analysis(analysis_df, output_dir)

  if (run_sensitivity) {
    log_message("[7/7] Sensitivity analysis...")
    results$sensitivity <- run_sensitivity_analysis(cfg, unified_df, available_metrics, output_dir)
  }

  # ---------------------------------------------------------------------------
  # Cross-metric BH correction (per-tissue)
  # ---------------------------------------------------------------------------
  # BH is applied within each tissue stratum because the metrics are measured
  # on structurally different networks (PBMC vs Kidney) with different variance
  # profiles, making a single pooled correction overly conservative.
  # Apply BH correction across all metrics for the clinical mixed-model p-values.
  # This adjusts for testing 30+ metrics simultaneously.
  log_message("Applying cross-metric BH correction to clinical mixed-model p-values...")
  results$clinical <- apply_cross_metric_bh(
    results$clinical,
    p_field = "mixed_p_value",
    adjusted_field = "mixed_p_bh_across_metrics"
  )

  # Also apply cross-metric BH to tissue-stratified clinical p-values
  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_p_values <- sapply(names(results$clinical), function(m) {
      r <- results$clinical[[m]]
      if (is.null(r) || is.null(r$tissue_stratified) || is.null(r$tissue_stratified[[tissue_type]])) return(NA_real_)
      p <- r$tissue_stratified[[tissue_type]]$p_value
      if (is.null(p)) NA_real_ else as.numeric(p)
    })
    tissue_p_adjusted <- p.adjust(tissue_p_values, method = "BH")
    for (i in seq_along(names(results$clinical))) {
      m <- names(results$clinical)[i]
      if (!is.null(results$clinical[[m]]$tissue_stratified[[tissue_type]])) {
        results$clinical[[m]]$tissue_stratified[[tissue_type]]$p_bh_across_metrics <- tissue_p_adjusted[i]
      }
    }
  }

  log_message(sprintf("  Cross-metric BH applied to %d clinical metrics",
                      sum(!is.na(sapply(results$clinical, function(x) x$mixed_p_bh_across_metrics)))))

  # Save results
  save_statistical_results(results, output_dir)

  # Generate summary report
  generate_statistics_report(results, output_dir)

  # Strip heavy model objects before returning to prevent C stack overflow
  # in downstream code that may attempt to serialize the results
  strip_model_objects(results)
}

# ==============================================================================
# DATA PREPARATION
# ==============================================================================

#' Prepare data for statistical analysis
#' @param unified_df Unified dataframe
#' @param cfg Configuration
#' @return Prepared analysis dataframe
prepare_analysis_data <- function(unified_df, cfg) {
  has_log_n_nodes <- "log_n_nodes" %in% colnames(unified_df)
  has_n_edges <- "n_edges" %in% colnames(unified_df)
  df <- unified_df %>%
    dplyr::filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
    dplyr::mutate(
      tissue = factor(tissue),
      timepoint_factor = factor(timepoint),
      log_n_nodes = if (!has_log_n_nodes) log10(n_nodes + 1) else log_n_nodes,
      log_n_edges = if (has_n_edges) log10(n_edges + 1) else NA_real_
    )

  # Only convert status_3mo to factor if it exists

  if ("status_3mo" %in% colnames(df)) {
    df <- df %>%
      dplyr::mutate(status_3mo = factor(status_3mo, levels = cfg$factors$status_levels))
  } else {
    log_warning("status_3mo column not found in unified dataframe - clinical outcome analyses will be skipped")
  }

  df
}

# ==============================================================================
# TEMPORAL ANALYSIS
# ==============================================================================

#' Run temporal analysis with mixed-effects models
#'
#' Performs temporal analysis both pooled (across tissues) and separately for each tissue.
#' This is critical because PBMC and Kidney repertoires may have fundamentally different
#' temporal dynamics - PBMC reflects systemic immune response while Kidney reflects local
#' allograft-infiltrating T cells.
#'
#' @param analysis_df Prepared analysis dataframe
#' @param metrics Metrics to analyze
#' @return List of temporal analysis results including pooled and tissue-specific
run_temporal_analysis <- function(analysis_df, metrics) {
  results <- list(
    pooled = list(),
    tissue_specific = list(PBMC = list(), Kidney = list()),
    tissue_comparison = list()
  )

  for (metric in metrics) {
    tryCatch({
      # =========================================================================
      # POOLED ANALYSIS (tissue as covariate, categorical timepoint)
      # =========================================================================
      formula_full <- as.formula(paste0(
        bt(metric), " ~ timepoint_factor * status_3mo + tissue + (1|sample_id)"
      ))

      model_full <- safe_lmer(formula_full, analysis_df, REML = FALSE)

      if (is.null(model_full)) {
        results$pooled[[metric]] <- list(error = "Model fitting failed")
        next
      }

      # Extract fixed effects
      fixed_effects <- tryCatch({
        broom.mixed::tidy(model_full, effects = "fixed", conf.int = TRUE)
      }, error = function(e) NULL)

      # Get marginal means
      emm <- safe_emmeans(model_full, ~ timepoint_factor * status_3mo)

      # Extract interaction p-value via emmeans::joint_tests() with fallback
      jt <- tryCatch({
        emmeans::joint_tests(model_full)
      }, error = function(e) NULL)

      p_interaction <- NA
      if (!is.null(jt)) {
        jt_df <- as.data.frame(jt)
        # Find the interaction row (handle varying column name for "model term")
        term_col <- grep("model.term|model term", colnames(jt_df), ignore.case = TRUE, value = TRUE)
        if (length(term_col) > 0) {
          interaction_row <- grep("timepoint_factor:status_3mo",
                                  jt_df[[term_col[1]]], fixed = TRUE)
        } else {
          # Try rownames as fallback
          interaction_row <- grep("timepoint_factor:status_3mo", rownames(jt_df), fixed = TRUE)
        }
        if (length(interaction_row) > 0) {
          # Find p-value column (handles "p.value", "p value", "Pr(>F)", etc.)
          p_col <- grep("^p[\\. ]value$|Pr\\(>", colnames(jt_df),
                        ignore.case = TRUE, value = TRUE)
          if (length(p_col) > 0) {
            p_interaction <- jt_df[interaction_row[1], p_col[1]]
          }
        }
      }

      # Fallback: use car::Anova type II if joint_tests failed
      pooled_anova <- safe_anova(model_full)
      if (is.na(p_interaction) && !is.null(pooled_anova)) {
        int_term <- "timepoint_factor:status_3mo"
        if (int_term %in% rownames(pooled_anova)) {
          p_col_anova <- if ("Pr(>Chisq)" %in% colnames(pooled_anova)) "Pr(>Chisq)" else "Pr(>F)"
          if (p_col_anova %in% colnames(pooled_anova)) {
            p_interaction <- pooled_anova[int_term, p_col_anova]
          }
        }
      }

      results$pooled[[metric]] <- list(
        joint_tests = jt,
        fixed_effects = fixed_effects,
        emmeans = emm,
        anova = pooled_anova,
        n_obs = nrow(analysis_df),
        p_interaction = p_interaction
      )

      # =========================================================================
      # TISSUE-SPECIFIC ANALYSIS (separate models per tissue)
      # =========================================================================
      for (tissue_type in c("PBMC", "Kidney")) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tissue_type)

        # Need sufficient data for mixed model
        if (nrow(tissue_df) >= 20 && length(unique(tissue_df$sample_id)) >= 10) {

          # Full model with interaction (tissue-specific, categorical timepoint)
          formula_tissue_full <- as.formula(paste0(
            bt(metric), " ~ timepoint_factor * status_3mo + (1|sample_id)"
          ))

          model_tissue_full <- safe_lmer(formula_tissue_full, tissue_df, REML = FALSE)

          if (!is.null(model_tissue_full)) {
            # Tissue-specific fixed effects
            tissue_fixed <- tryCatch({
              broom.mixed::tidy(model_tissue_full, effects = "fixed", conf.int = TRUE)
            }, error = function(e) NULL)

            # Tissue-specific marginal means
            tissue_emm <- safe_emmeans(model_tissue_full, ~ timepoint_factor * status_3mo)

            # Tissue-specific interaction p-value via joint_tests() with fallback
            tissue_jt <- tryCatch({
              emmeans::joint_tests(model_tissue_full)
            }, error = function(e) NULL)

            tissue_p <- NA
            if (!is.null(tissue_jt)) {
              tissue_jt_df <- as.data.frame(tissue_jt)
              term_col_t <- grep("model.term|model term", colnames(tissue_jt_df),
                                 ignore.case = TRUE, value = TRUE)
              if (length(term_col_t) > 0) {
                tissue_int_row <- grep("timepoint_factor:status_3mo",
                                       tissue_jt_df[[term_col_t[1]]], fixed = TRUE)
              } else {
                tissue_int_row <- grep("timepoint_factor:status_3mo",
                                       rownames(tissue_jt_df), fixed = TRUE)
              }
              if (length(tissue_int_row) > 0) {
                p_col_t <- grep("^p[\\. ]value$|Pr\\(>", colnames(tissue_jt_df),
                                ignore.case = TRUE, value = TRUE)
                if (length(p_col_t) > 0) {
                  tissue_p <- tissue_jt_df[tissue_int_row[1], p_col_t[1]]
                }
              }
            }

            # Fallback: use car::Anova if joint_tests failed
            tissue_anova <- safe_anova(model_tissue_full)
            if (is.na(tissue_p) && !is.null(tissue_anova)) {
              int_term_t <- "timepoint_factor:status_3mo"
              if (int_term_t %in% rownames(tissue_anova)) {
                p_col_ta <- if ("Pr(>Chisq)" %in% colnames(tissue_anova)) "Pr(>Chisq)" else "Pr(>F)"
                if (p_col_ta %in% colnames(tissue_anova)) {
                  tissue_p <- tissue_anova[int_term_t, p_col_ta]
                }
              }
            }

            results$tissue_specific[[tissue_type]][[metric]] <- list(
              joint_tests = tissue_jt,
              fixed_effects = tissue_fixed,
              emmeans = tissue_emm,
              anova = tissue_anova,
              n_obs = nrow(tissue_df),
              n_patients = length(unique(tissue_df$sample_id)),
              p_interaction = tissue_p
            )
          } else {
            results$tissue_specific[[tissue_type]][[metric]] <- list(
              error = "Model fitting failed for tissue-specific analysis"
            )
          }
        } else {
          results$tissue_specific[[tissue_type]][[metric]] <- list(
            error = sprintf("Insufficient data: %d obs, %d patients",
                            nrow(tissue_df), length(unique(tissue_df$sample_id)))
          )
        }
      }

      # =========================================================================
      # TISSUE COMPARISON: Test if temporal trajectories differ between tissues
      # =========================================================================
      # Three-way interaction model: timepoint_factor × status × tissue
      formula_3way <- as.formula(paste0(
        bt(metric), " ~ timepoint_factor * status_3mo * tissue + (1|sample_id)"
      ))

      model_3way <- safe_lmer(formula_3way, analysis_df, REML = FALSE)

      if (!is.null(model_3way)) {
        anova_3way <- safe_anova(model_3way)
        p_3way <- NA

        # Extract 3-way interaction p-value
        if (!is.null(anova_3way)) {
          interaction_term <- "timepoint_factor:status_3mo:tissue"
          if (interaction_term %in% rownames(anova_3way)) {
            p_col <- if ("Pr(>Chisq)" %in% colnames(anova_3way)) "Pr(>Chisq)" else "Pr(>F)"
            p_3way <- anova_3way[interaction_term, p_col]
          }
        }

        results$tissue_comparison[[metric]] <- list(
          anova = anova_3way,
          p_three_way_interaction = p_3way,
          model = model_3way
        )
      }

      # Log results
      pooled_p <- results$pooled[[metric]]$p_interaction %||% NA
      pbmc_p <- results$tissue_specific$PBMC[[metric]]$p_interaction %||% NA
      kidney_p <- results$tissue_specific$Kidney[[metric]]$p_interaction %||% NA

      log_message(sprintf("  %s: Pooled p=%.4f | PBMC p=%.4f | Kidney p=%.4f",
                          metric, pooled_p, pbmc_p, kidney_p))

    }, error = function(e) {
      results$pooled[[metric]] <- list(error = e$message)
    })
  }

  # =========================================================================
  # GENERATE SUMMARY TABLE comparing tissue-specific results
  # =========================================================================
  results$summary <- create_temporal_summary_table(results, metrics)

  results
}

#' Create summary table comparing temporal analysis across tissues
#' @param results Temporal analysis results
#' @param metrics Metrics analyzed
#' @return Summary tibble
create_temporal_summary_table <- function(results, metrics) {
  summary_rows <- list()

  for (metric in metrics) {
    # Skip if error in pooled
    if (!is.null(results$pooled[[metric]]$error)) next

    row <- tibble::tibble(
      metric = metric,
      # Pooled results
      pooled_p_interaction = results$pooled[[metric]]$p_interaction %||% NA,
      pooled_n = results$pooled[[metric]]$n_obs %||% NA,
      # PBMC results
      pbmc_p_interaction = results$tissue_specific$PBMC[[metric]]$p_interaction %||% NA,
      pbmc_n = results$tissue_specific$PBMC[[metric]]$n_obs %||% NA,
      pbmc_n_patients = results$tissue_specific$PBMC[[metric]]$n_patients %||% NA,
      # Kidney results
      kidney_p_interaction = results$tissue_specific$Kidney[[metric]]$p_interaction %||% NA,
      kidney_n = results$tissue_specific$Kidney[[metric]]$n_obs %||% NA,
      kidney_n_patients = results$tissue_specific$Kidney[[metric]]$n_patients %||% NA,
      # 3-way interaction
      p_tissue_diff = results$tissue_comparison[[metric]]$p_three_way_interaction %||% NA,
      # Interpretation
      sig_pooled = (!is.na(results$pooled[[metric]]$p_interaction) &&
                      results$pooled[[metric]]$p_interaction < 0.05),
      sig_pbmc = (!is.na(results$tissue_specific$PBMC[[metric]]$p_interaction) &&
                    results$tissue_specific$PBMC[[metric]]$p_interaction < 0.05),
      sig_kidney = (!is.na(results$tissue_specific$Kidney[[metric]]$p_interaction) &&
                      results$tissue_specific$Kidney[[metric]]$p_interaction < 0.05)
    )

    summary_rows <- c(summary_rows, list(row))
  }

  if (length(summary_rows) > 0) {
    summary_tbl <- dplyr::bind_rows(summary_rows)

    # Apply BH correction per family of p-values
    summary_tbl <- summary_tbl %>%
      dplyr::mutate(
        pooled_p_adj = p.adjust(pooled_p_interaction, method = "BH"),
        pbmc_p_adj = p.adjust(pbmc_p_interaction, method = "BH"),
        kidney_p_adj = p.adjust(kidney_p_interaction, method = "BH"),
        p_tissue_diff_adj = p.adjust(p_tissue_diff, method = "BH"),
        # Significance flags now use BH-adjusted p-values
        sig_pooled = (!is.na(pooled_p_adj) & pooled_p_adj < 0.05),
        sig_pbmc = (!is.na(pbmc_p_adj) & pbmc_p_adj < 0.05),
        sig_kidney = (!is.na(kidney_p_adj) & kidney_p_adj < 0.05)
      )

    summary_tbl
  } else {
    tibble::tibble()
  }
}

# ==============================================================================
# TISSUE ANALYSIS
# ==============================================================================

#' Run tissue comparison analysis
#' @param analysis_df Prepared dataframe
#' @param metrics Metrics to analyze
#' @return List of tissue comparison results
run_tissue_analysis <- function(analysis_df, metrics) {
  results <- list()

  for (metric in metrics) {
    tryCatch({
      # Build paired data: patients with both PBMC and Kidney at same timepoint
      paired_df <- analysis_df %>%
        dplyr::filter(!is.na(.data[[metric]])) %>%
        dplyr::select(sample_id, timepoint, tissue, dplyr::all_of(metric)) %>%
        tidyr::pivot_wider(
          id_cols = c(sample_id, timepoint),
          names_from = tissue,
          values_from = dplyr::all_of(metric)
        ) %>%
        dplyr::filter(!is.na(PBMC), !is.na(Kidney))

      # Also get all values for unpaired reference and effect sizes
      blood_vals <- analysis_df %>%
        dplyr::filter(tissue == "PBMC", !is.na(.data[[metric]])) %>%
        dplyr::pull(!!sym(metric))

      biopsy_vals <- analysis_df %>%
        dplyr::filter(tissue == "Kidney", !is.na(.data[[metric]])) %>%
        dplyr::pull(!!sym(metric))

      if (length(blood_vals) < 2 || length(biopsy_vals) < 2) {
        results[[metric]] <- list(error = "Insufficient data")
        next
      }

      # PRIMARY: Paired Wilcoxon test on matched observations
      paired_test <- NULL
      paired_p <- NA_real_
      if (nrow(paired_df) >= 5) {
        paired_test <- safe_wilcox(paired_df$PBMC, paired_df$Kidney, paired = TRUE)
        paired_p <- if (!is.null(paired_test)) paired_test$p.value else NA_real_
      }

      # SECONDARY: Unpaired Wilcoxon for reference
      unpaired_test <- safe_wilcox(blood_vals, biopsy_vals)
      unpaired_p <- if (!is.null(unpaired_test)) unpaired_test$p.value else NA_real_

      # Effect sizes (computed on all available data)
      d <- cohens_d(blood_vals, biopsy_vals)
      cliff <- cliff_delta(blood_vals, biopsy_vals)$estimate

      results[[metric]] <- list(
        paired_wilcox = paired_test,
        unpaired_wilcox = unpaired_test,
        p_value = if (!is.na(paired_p)) paired_p else unpaired_p,
        paired_p_value = paired_p,
        unpaired_p_value = unpaired_p,
        n_paired = nrow(paired_df),
        cohens_d = d,
        cliff_delta = cliff,
        effect_interpretation = interpret_cohens_d(d),
        blood_mean = mean(blood_vals, na.rm = TRUE),
        blood_sd = sd(blood_vals, na.rm = TRUE),
        biopsy_mean = mean(biopsy_vals, na.rm = TRUE),
        biopsy_sd = sd(biopsy_vals, na.rm = TRUE),
        n_blood = length(blood_vals),
        n_biopsy = length(biopsy_vals)
      )

      log_message(sprintf("  %s: paired p = %.4f (n=%d pairs), unpaired p = %.4f, Cohen's d = %.3f (%s)",
                          metric, paired_p %||% NA, nrow(paired_df),
                          unpaired_p %||% NA, d,
                          results[[metric]]$effect_interpretation))

    }, error = function(e) {
      results[[metric]] <- list(error = e$message)
    })
  }

  results
}

# ==============================================================================
# CLINICAL OUTCOME ANALYSIS
# ==============================================================================

#' Run clinical outcome analysis with proper repeated measures handling
#'
#' IMPORTANT: This analysis properly accounts for the repeated measures structure
#' of the data (multiple timepoints and tissues per patient) using mixed-effects
#' models. Simple Kruskal-Wallis tests are included for reference but the primary
#' inference should be based on the mixed-effects model results.
#'
#' @param analysis_df Prepared dataframe
#' @param metrics Metrics to analyze
#' @return List of clinical analysis results
run_clinical_analysis <- function(analysis_df, metrics) {
  results <- list()

  for (metric in metrics) {
    tryCatch({
      result <- list()

      # ===========================================================================
      # PRIMARY ANALYSIS: Mixed-effects model (accounts for repeated measures)
      # ===========================================================================
      # This is the statistically appropriate approach for longitudinal data
      # Random intercept for patient accounts for within-patient correlation
      # Timepoint is categorical (timepoint_factor) to capture non-linear temporal effects

      formula_str <- paste0(bt(metric), " ~ status_3mo + tissue + timepoint_factor + ",
                            "log_n_nodes + (1|sample_id)")
      mixed_model <- safe_lmer(as.formula(formula_str), analysis_df)

      if (!is.null(mixed_model)) {
        # Type III ANOVA for outcome effect
        anova_result <- safe_anova(mixed_model, type = 3)
        # Store ANOVA table (lightweight) but not the full model object
        # (lmerMod objects carry large environments that cause C stack overflow on serialization)
        result$mixed_anova <- anova_result

        # Extract outcome p-value from ANOVA
        # Note: car::Anova on lmer uses "Pr(>Chisq)" column
        if (!is.null(anova_result) && "status_3mo" %in% rownames(anova_result)) {
          # Check which p-value column exists
          p_col <- if ("Pr(>Chisq)" %in% colnames(anova_result)) {
            "Pr(>Chisq)"
          } else if ("Pr(>F)" %in% colnames(anova_result)) {
            "Pr(>F)"
          } else {
            NA
          }
          result$mixed_p_value <- if (!is.na(p_col)) anova_result["status_3mo", p_col] else NA
        } else {
          result$mixed_p_value <- NA
        }

        # Pairwise contrasts using emmeans if available
        if (requireNamespace("emmeans", quietly = TRUE)) {
          emm <- tryCatch({
            emmeans::emmeans(mixed_model, pairwise ~ status_3mo)
          }, error = function(e) NULL)

          if (!is.null(emm)) {
            result$emmeans_contrasts <- as.data.frame(emm$contrasts)
          }
        }
      }

      # ===========================================================================
      # TISSUE-STRATIFIED ANALYSIS: Separate models per tissue
      # ===========================================================================
      result$tissue_stratified <- list()

      for (tissue_type in c("PBMC", "Kidney")) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tissue_type)

        if (nrow(tissue_df) >= 20 && length(unique(tissue_df$sample_id)) >= 10) {
          formula_tissue <- paste0(bt(metric), " ~ status_3mo + timepoint_factor + ",
                                   "log_n_nodes + (1|sample_id)")
          tissue_model <- safe_lmer(as.formula(formula_tissue), tissue_df)

          if (!is.null(tissue_model)) {
            tissue_anova <- safe_anova(tissue_model, type = 3)
            tissue_p <- NA
            if (!is.null(tissue_anova) && "status_3mo" %in% rownames(tissue_anova)) {
              p_col <- if ("Pr(>Chisq)" %in% colnames(tissue_anova)) "Pr(>Chisq)" else if ("Pr(>F)" %in% colnames(tissue_anova)) "Pr(>F)" else NA
              tissue_p <- if (!is.na(p_col)) tissue_anova["status_3mo", p_col] else NA
            }

            result$tissue_stratified[[tissue_type]] <- list(
              anova = tissue_anova,
              p_value = tissue_p,
              n_samples = nrow(tissue_df),
              n_patients = length(unique(tissue_df$sample_id))
            )
          }
        }
      }

      # ===========================================================================
      # BASELINE-ONLY SENSITIVITY ANALYSIS: One observation per patient
      # ===========================================================================
      # This avoids repeated measures entirely by using only baseline data
      baseline_df <- analysis_df %>%
        dplyr::filter(timepoint == 0) %>%
        dplyr::group_by(sample_id) %>%
        dplyr::slice(1) %>%
        dplyr::ungroup()

      if (nrow(baseline_df) >= 15) {
        kw_baseline <- safe_kruskal(
          as.formula(paste(bt(metric), "~ status_3mo")),
          baseline_df
        )
        result$baseline_kw <- kw_baseline
        result$baseline_p_value <- if (!is.null(kw_baseline)) kw_baseline$p.value else NA
      }

      # ===========================================================================
      # PATIENT-LEVEL SUMMARY SENSITIVITY: Average per patient across timepoints
      # ===========================================================================
      patient_summary <- analysis_df %>%
        dplyr::group_by(sample_id, status_3mo) %>%
        dplyr::summarise(
          mean_metric = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(mean_metric))

      if (nrow(patient_summary) >= 15) {
        kw_patient <- safe_kruskal(
          mean_metric ~ status_3mo,
          patient_summary
        )
        result$patient_summary_kw <- kw_patient
        result$patient_summary_p_value <- if (!is.null(kw_patient)) kw_patient$p.value else NA
      }

      # ===========================================================================
      # REFERENCE: Simple Kruskal-Wallis (pooled, for comparison only)
      # ===========================================================================
      # NOTE: This does NOT account for repeated measures and is included only

      # for comparison/legacy purposes. Do not use for primary inference.
      kw_test <- safe_kruskal(
        as.formula(paste(bt(metric), "~ status_3mo")),
        analysis_df
      )
      result$kruskal_wallis_pooled <- kw_test
      result$pooled_p_value <- if (!is.null(kw_test)) kw_test$p.value else NA

      # Pairwise comparisons (on pooled data, for reference)
      pairwise <- calculate_adjusted_pairwise(
        analysis_df, metric, "status_3mo",
        method = "wilcox.test", p_adjust_method = "BH"
      )
      result$pairwise_pooled <- pairwise

      # Group summaries
      group_stats <- summarize_by_group(analysis_df, metric, "status_3mo")
      result$group_stats <- group_stats

      # Use mixed model p-value as primary result
      result$p_value <- result$mixed_p_value %||% result$pooled_p_value

      results[[metric]] <- result

      # Log both mixed and pooled p-values for transparency
      log_message(sprintf("  %s: Mixed-model p = %.4f (Pooled KW p = %.4f)",
                          metric,
                          result$mixed_p_value %||% NA,
                          result$pooled_p_value %||% NA))

    }, error = function(e) {
      results[[metric]] <- list(error = e$message)
    })
  }

  results
}

# ==============================================================================
# HLA MISMATCH ANALYSIS
# ==============================================================================

#' Run HLA mismatch statistical tests with tissue stratification
#'
#' HLA effects may differ between peripheral blood (systemic immune response)
#' and kidney tissue (local allograft response). This function tests both
#' pooled effects and tissue-stratified effects.
#'
#' @param analysis_df Prepared dataframe
#' @param metrics Metrics to analyze
#' @return List of HLA analysis results
run_hla_mismatch_tests <- function(analysis_df, metrics) {
  results <- list()

  if (!"hla_mismatch_cat" %in% names(analysis_df) &&
      !"hla_mismatch_num" %in% names(analysis_df)) {
    log_message("  No HLA data available")
    return(results)
  }

  for (metric in metrics) {
    tryCatch({
      result <- list()

      # ===========================================================================
      # POOLED ANALYSIS: Overall HLA effect
      # ===========================================================================

      # Categorical analysis (pooled)
      if ("hla_mismatch_cat" %in% names(analysis_df)) {
        kw_test <- safe_kruskal(
          as.formula(paste(bt(metric), "~ hla_mismatch_cat")),
          analysis_df
        )
        result$categorical_p <- if (!is.null(kw_test)) kw_test$p.value else NA
      }

      # Continuous analysis with proper random effects (pooled)
      if ("hla_mismatch_num" %in% names(analysis_df)) {
        formula_pooled <- paste0(bt(metric), " ~ hla_mismatch_num + log_n_nodes + ",
                                 "timepoint_factor + tissue + status_3mo + (1|sample_id)")
        model_pooled <- safe_lmer(as.formula(formula_pooled), analysis_df)

        if (!is.null(model_pooled)) {
          anova_pooled <- safe_anova(model_pooled)
          result$pooled_anova <- anova_pooled
          result$pooled_model_summary <- summary(model_pooled)$coefficients

          # Extract HLA p-value
          if (!is.null(anova_pooled) && "hla_mismatch_num" %in% rownames(anova_pooled)) {
            result$pooled_hla_p <- anova_pooled["hla_mismatch_num", "Pr(>F)"]
          }
        }
      }

      # ===========================================================================
      # TISSUE x HLA INTERACTION: Does HLA effect differ by tissue?
      # ===========================================================================

      if ("hla_mismatch_num" %in% names(analysis_df)) {
        formula_interaction <- paste0(bt(metric), " ~ hla_mismatch_num * tissue + ",
                                      "log_n_nodes + timepoint_factor + status_3mo + (1|sample_id)")
        model_interaction <- safe_lmer(as.formula(formula_interaction), analysis_df)

        if (!is.null(model_interaction)) {
          anova_interaction <- safe_anova(model_interaction)
          result$interaction_anova <- anova_interaction

          # Check for significant interaction
          if (!is.null(anova_interaction) && "hla_mismatch_num:tissue" %in% rownames(anova_interaction)) {
            result$interaction_p <- anova_interaction["hla_mismatch_num:tissue", "Pr(>F)"]
          }
        }
      }

      # ===========================================================================
      # TISSUE-STRATIFIED ANALYSIS: Separate models for PBMC and Kidney
      # ===========================================================================

      result$tissue_stratified <- list()

      for (tissue_type in c("PBMC", "Kidney")) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tissue_type)

        if (nrow(tissue_df) >= 20 && length(unique(tissue_df$sample_id)) >= 10) {

          # Categorical analysis per tissue
          if ("hla_mismatch_cat" %in% names(tissue_df)) {
            kw_tissue <- safe_kruskal(
              as.formula(paste(bt(metric), "~ hla_mismatch_cat")),
              tissue_df
            )
            tissue_cat_p <- if (!is.null(kw_tissue)) kw_tissue$p.value else NA
          } else {
            tissue_cat_p <- NA
          }

          # Continuous analysis per tissue
          if ("hla_mismatch_num" %in% names(tissue_df)) {
            formula_tissue <- paste0(bt(metric), " ~ hla_mismatch_num + log_n_nodes + ",
                                     "timepoint_factor + status_3mo + (1|sample_id)")
            model_tissue <- safe_lmer(as.formula(formula_tissue), tissue_df)

            if (!is.null(model_tissue)) {
              anova_tissue <- safe_anova(model_tissue)
              tissue_hla_p <- if (!is.null(anova_tissue) && "hla_mismatch_num" %in% rownames(anova_tissue)) {
                anova_tissue["hla_mismatch_num", "Pr(>F)"]
              } else NA

              # Extract HLA coefficient
              coef_summary <- summary(model_tissue)$coefficients
              hla_coef <- if ("hla_mismatch_num" %in% rownames(coef_summary)) {
                coef_summary["hla_mismatch_num", "Estimate"]
              } else NA

              result$tissue_stratified[[tissue_type]] <- list(
                categorical_p = tissue_cat_p,
                continuous_p = tissue_hla_p,
                hla_coefficient = hla_coef,
                model = model_tissue,
                anova = anova_tissue,
                n_samples = nrow(tissue_df),
                n_patients = length(unique(tissue_df$sample_id))
              )
            }
          }
        }
      }

      results[[metric]] <- result

      # Log results
      pooled_p <- result$pooled_hla_p %||% result$categorical_p %||% NA
      pbmc_p <- result$tissue_stratified$PBMC$continuous_p %||% NA
      kidney_p <- result$tissue_stratified$Kidney$continuous_p %||% NA
      log_message(sprintf("  %s HLA: Pooled p=%.4f, PBMC p=%.4f, Kidney p=%.4f",
                          metric, pooled_p, pbmc_p, kidney_p))

    }, error = function(e) {
      results[[metric]] <- list(error = e$message)
    })
  }

  results
}

# ==============================================================================
# DRTC ANALYSIS
# ==============================================================================

#' Run DRTC-specific analysis
#' @param analysis_df Prepared dataframe
#' @return List of DRTC analysis results
run_drtc_analysis <- function(analysis_df) {
  results <- list()

  drtc_cols <- grep("DRTC", colnames(analysis_df), value = TRUE)

  if (length(drtc_cols) == 0) {
    log_message("  No DRTC data available")
    return(results)
  }

  for (drtc_col in drtc_cols) {
    if (!grepl("fraction", drtc_col)) next

    tryCatch({
      # Test association with clinical outcome
      kw_test <- safe_kruskal(
        as.formula(paste(bt(drtc_col), "~ status_3mo")),
        analysis_df
      )

      # Test temporal trend
      cor_test <- cor.test(
        analysis_df$timepoint,
        analysis_df[[drtc_col]],
        method = "spearman"
      )

      results[[drtc_col]] <- list(
        outcome_kruskal_p = if (!is.null(kw_test)) kw_test$p.value else NA,
        temporal_cor = cor_test$estimate,
        temporal_p = cor_test$p.value
      )

      log_message(sprintf("  %s: outcome p = %.4f, temporal r = %.3f",
                          drtc_col, results[[drtc_col]]$outcome_kruskal_p %||% NA,
                          cor_test$estimate))

    }, error = function(e) {
      results[[drtc_col]] <- list(error = e$message)
    })
  }

  results
}

# ==============================================================================
# SENSITIVITY ANALYSIS
# ==============================================================================

#' Run comprehensive sensitivity and robustness analyses
#'
#' This function performs multiple sensitivity analyses critical for peer review:
#' 1. Patient-level bootstrap (resampling at patient level, not observation level)
#' 2. Size-stratified analysis (to check if findings hold across network sizes)
#' 3. Leave-one-out cross-validation style robustness
#' 4. Baseline-only analysis (one observation per patient)
#' 5. Tissue-stratified sensitivity
#'
#' @param cfg Configuration
#' @param unified_df Unified dataframe
#' @param metrics Metrics to test
#' @param output_dir Output directory
#' @return List of sensitivity results
run_sensitivity_analysis <- function(cfg, unified_df, metrics, output_dir) {
  set.seed(STATISTICS_SEED)
  results <- list()

  # Ensure timepoint_factor exists for categorical timepoint modeling
  if (!"timepoint_factor" %in% names(unified_df)) {
    unified_df$timepoint_factor <- factor(unified_df$timepoint)
  }

  sens_dir <- file.path(output_dir, "Sensitivity")
  dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)

  # ===========================================================================
  # 1. PATIENT-LEVEL BOOTSTRAP (CORRECT for repeated measures)
  # ===========================================================================
  # Resamples at the patient level to respect repeated measures structure

  log_message("  Running patient-level bootstrap stability tests...")

  n_bootstrap <- cfg$statistics$n_bootstrap %||% 500
  key_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac",
                   "n_communities", "global_clust_coef")
  test_metrics <- intersect(key_metrics, metrics)

  for (metric in test_metrics) {
    tryCatch({
      boot_result <- bootstrap_patient_level(
        unified_df, metric, "status_3mo",
        n_boot = n_bootstrap
      )
      results$bootstrap[[metric]] <- boot_result
      log_message(sprintf("    %s: %.1f%% significant across %d bootstraps",
                          metric, boot_result$p_significant_rate * 100, n_bootstrap))
    }, error = function(e) {
      log_warning(sprintf("Bootstrap failed for %s: %s", metric, e$message))
    })
  }

  # ===========================================================================
  # 2. SIZE-STRATIFIED ANALYSIS
  # ===========================================================================

  log_message("  Running size-stratified analysis...")
  results$size_stratified <- run_size_stratified_analysis(unified_df, test_metrics)

  # ===========================================================================
  # 3. BASELINE-ONLY ANALYSIS (one observation per patient)
  # ===========================================================================

  log_message("  Running baseline-only sensitivity analysis...")
  results$baseline_only <- run_baseline_only_analysis(unified_df, test_metrics)

  # ===========================================================================
  # 4. TISSUE-STRATIFIED SENSITIVITY
  # ===========================================================================

  log_message("  Running tissue-stratified sensitivity analysis...")
  results$tissue_stratified <- run_tissue_stratified_sensitivity(unified_df, test_metrics)

  # ===========================================================================
  # 5. LEAVE-ONE-PATIENT-OUT ROBUSTNESS
  # ===========================================================================

  log_message("  Running leave-one-out robustness check...")
  results$leave_one_out <- run_leave_one_out_analysis(unified_df, test_metrics[1:min(3, length(test_metrics))])

  # ===========================================================================
  # 6. CONCORDANCE ANALYSIS (within-patient tissue agreement)
  # ===========================================================================

  log_message("  Running within-patient tissue concordance analysis...")
  results$tissue_concordance <- run_tissue_concordance_analysis(unified_df, test_metrics)

  # Save sensitivity results
  saveRDS(results, file.path(sens_dir, "sensitivity_results.rds"))

  # Create summary table
  sensitivity_summary <- create_sensitivity_summary(results, test_metrics)
  readr::write_csv(sensitivity_summary, file.path(sens_dir, "sensitivity_summary.csv"))

  log_message(sprintf("  Completed sensitivity analysis for %d metrics", length(test_metrics)))

  results
}

#' Patient-level bootstrap test (correct for repeated measures)
#'
#' CRITICAL: Resamples at patient level, not observation level.
#' Each bootstrap sample draws patients with replacement, then includes
#' ALL observations from selected patients.
#'
#' @param df Data frame
#' @param metric Metric to test
#' @param group_var Group variable
#' @param n_boot Number of bootstrap iterations
#' @return Bootstrap results
bootstrap_patient_level <- function(df, metric, group_var, n_boot = 500) {
  set.seed(STATISTICS_SEED)

  # Get unique patients
  patients <- unique(df$sample_id)
  n_patients <- length(patients)

  p_values <- replicate(n_boot, {
    # Sample PATIENTS with replacement
    boot_patients <- sample(patients, n_patients, replace = TRUE)

    # Get all observations for selected patients
    boot_df <- df %>%
      dplyr::filter(sample_id %in% boot_patients)

    # For patients selected multiple times, we get their obs multiple times
    # This is achieved by matching on sample_id
    boot_indices <- unlist(lapply(boot_patients, function(p) {
      which(df$sample_id == p)
    }))
    boot_df <- df[boot_indices, ]

    # Use mixed model for proper inference
    tryCatch({
      formula_str <- paste0(bt(metric), " ~ ", group_var, " + tissue + timepoint_factor + log_n_nodes + (1|sample_id)")
      model <- lme4::lmer(as.formula(formula_str), data = boot_df, REML = FALSE)
      anova_result <- car::Anova(model, type = "III")

      if (group_var %in% rownames(anova_result)) {
        anova_result[group_var, "Pr(>Chisq)"]
      } else NA
    }, error = function(e) NA)
  })

  list(
    p_values = p_values,
    mean_p = mean(p_values, na.rm = TRUE),
    median_p = median(p_values, na.rm = TRUE),
    p_significant_rate = mean(p_values < 0.05, na.rm = TRUE),
    ci_lower = quantile(p_values, 0.025, na.rm = TRUE),
    ci_upper = quantile(p_values, 0.975, na.rm = TRUE),
    n_boot = n_boot,
    n_valid = sum(!is.na(p_values))
  )
}

#' Run size-stratified analysis using mixed-effects models
#' @param unified_df Unified dataframe
#' @param metrics Metrics to analyze
#' @return List of stratified results
run_size_stratified_analysis <- function(unified_df, metrics) {
  results <- list()

  # Create size tertiles
  unified_df <- unified_df %>%
    dplyr::mutate(size_tertile = dplyr::ntile(n_nodes, 3))

  for (metric in metrics) {
    strat_results <- purrr::map_dfr(1:3, function(t) {
      subset_df <- unified_df %>% dplyr::filter(size_tertile == t)

      # Use mixed model
      p_value <- tryCatch({
        formula_str <- paste0(bt(metric), " ~ status_3mo + tissue + timepoint_factor + (1|sample_id)")
        model <- lme4::lmer(as.formula(formula_str), data = subset_df, REML = FALSE)
        anova_result <- car::Anova(model, type = "III")
        if ("status_3mo" %in% rownames(anova_result)) {
          anova_result["status_3mo", "Pr(>Chisq)"]
        } else NA
      }, error = function(e) NA)

      tibble::tibble(
        tertile = t,
        n_obs = nrow(subset_df),
        n_patients = length(unique(subset_df$sample_id)),
        size_range = sprintf("%d-%d",
                             min(subset_df$n_nodes, na.rm = TRUE),
                             max(subset_df$n_nodes, na.rm = TRUE)),
        p_value = p_value
      )
    })

    results[[metric]] <- strat_results
  }

  results
}

#' Run baseline-only analysis (avoids repeated measures entirely)
#' @param unified_df Unified dataframe
#' @param metrics Metrics to analyze
#' @return List of baseline-only results
run_baseline_only_analysis <- function(unified_df, metrics) {
  results <- list()

  # Get one observation per patient at baseline
  baseline_df <- unified_df %>%
    dplyr::filter(timepoint == 0) %>%
    dplyr::group_by(sample_id) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()

  n_patients <- nrow(baseline_df)

  for (metric in metrics) {
    tryCatch({
      kw_test <- kruskal.test(as.formula(paste(bt(metric), "~ status_3mo")), baseline_df)

      # Effect size
      reject_vals <- baseline_df[[metric]][baseline_df$status_3mo == "Reject"]
      stable_vals <- baseline_df[[metric]][baseline_df$status_3mo == "Stable"]
      effect_d <- cohens_d(reject_vals, stable_vals)

      results[[metric]] <- list(
        p_value = kw_test$p.value,
        effect_size = effect_d,
        n_patients = n_patients,
        n_per_group = table(baseline_df$status_3mo)
      )
    }, error = function(e) {
      results[[metric]] <- list(error = e$message)
    })
  }

  results
}

#' Run tissue-stratified sensitivity analysis
#' @param unified_df Unified dataframe
#' @param metrics Metrics to analyze
#' @return List of tissue-stratified results
run_tissue_stratified_sensitivity <- function(unified_df, metrics) {
  results <- list()

  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_df <- unified_df %>% dplyr::filter(tissue == tissue_type)

    tissue_results <- list()
    for (metric in metrics) {
      tryCatch({
        # Mixed model within tissue (categorical timepoint for non-linear effects)
        formula_str <- paste0(bt(metric), " ~ status_3mo + timepoint_factor + log_n_nodes + (1|sample_id)")
        model <- lme4::lmer(as.formula(formula_str), data = tissue_df, REML = FALSE)
        anova_result <- car::Anova(model, type = "III")

        p_value <- if ("status_3mo" %in% rownames(anova_result)) {
          anova_result["status_3mo", "Pr(>Chisq)"]
        } else NA

        tissue_results[[metric]] <- list(
          p_value = p_value,
          n_obs = nrow(tissue_df),
          n_patients = length(unique(tissue_df$sample_id))
        )
      }, error = function(e) {
        tissue_results[[metric]] <- list(error = e$message)
      })
    }

    results[[tissue_type]] <- tissue_results
  }

  results
}

#' Run leave-one-patient-out robustness analysis
#' @param unified_df Unified dataframe
#' @param metrics Metrics to test
#' @return Leave-one-out results
run_leave_one_out_analysis <- function(unified_df, metrics) {
  results <- list()

  patients <- unique(unified_df$sample_id)

  for (metric in metrics) {
    loo_p_values <- sapply(patients, function(p) {
      loo_df <- unified_df %>% dplyr::filter(sample_id != p)

      tryCatch({
        formula_str <- paste0(bt(metric), " ~ status_3mo + tissue + timepoint_factor + log_n_nodes + (1|sample_id)")
        model <- lme4::lmer(as.formula(formula_str), data = loo_df, REML = FALSE)
        anova_result <- car::Anova(model, type = "III")

        if ("status_3mo" %in% rownames(anova_result)) {
          anova_result["status_3mo", "Pr(>Chisq)"]
        } else NA
      }, error = function(e) NA)
    })

    results[[metric]] <- list(
      p_values = loo_p_values,
      mean_p = mean(loo_p_values, na.rm = TRUE),
      range_p = range(loo_p_values, na.rm = TRUE),
      # Check if any single patient removal changes significance
      always_significant = all(loo_p_values < 0.05, na.rm = TRUE),
      never_significant = all(loo_p_values >= 0.05, na.rm = TRUE),
      n_significant = sum(loo_p_values < 0.05, na.rm = TRUE),
      n_tested = sum(!is.na(loo_p_values))
    )
  }

  results
}

#' Run within-patient tissue concordance analysis
#' @param unified_df Unified dataframe
#' @param metrics Metrics to analyze
#' @return Tissue concordance results
run_tissue_concordance_analysis <- function(unified_df, metrics) {
  results <- list()

  # Get paired observations (same patient, same timepoint, both tissues)
  paired_df <- unified_df %>%
    dplyr::select(sample_id, timepoint, tissue, status_3mo, dplyr::all_of(metrics)) %>%
    tidyr::pivot_wider(
      id_cols = c(sample_id, timepoint, status_3mo),
      names_from = tissue,
      values_from = dplyr::all_of(metrics)
    )

  for (metric in metrics) {
    pbmc_col <- paste0(metric, "_PBMC")
    kidney_col <- paste0(metric, "_Kidney")

    if (all(c(pbmc_col, kidney_col) %in% names(paired_df))) {
      valid_pairs <- paired_df %>%
        dplyr::filter(!is.na(.data[[pbmc_col]]), !is.na(.data[[kidney_col]]))

      if (nrow(valid_pairs) >= 10) {
        # Spearman correlation between tissues
        cor_test <- cor.test(valid_pairs[[pbmc_col]], valid_pairs[[kidney_col]],
                             method = "spearman")

        # ICC for tissue agreement
        icc_result <- tryCatch({
          long_df <- valid_pairs %>%
            tidyr::pivot_longer(
              cols = c(dplyr::all_of(pbmc_col), dplyr::all_of(kidney_col)),
              names_to = "tissue",
              values_to = "value"
            )
          # Simple ICC approximation using variance components
          between_var <- var(tapply(long_df$value, long_df$sample_id, mean, na.rm = TRUE), na.rm = TRUE)
          total_var <- var(long_df$value, na.rm = TRUE)
          between_var / total_var
        }, error = function(e) NA)

        results[[metric]] <- list(
          correlation = cor_test$estimate,
          cor_p_value = cor_test$p.value,
          icc = icc_result,
          n_pairs = nrow(valid_pairs),
          interpretation = dplyr::case_when(
            abs(cor_test$estimate) > 0.7 ~ "Strong agreement",
            abs(cor_test$estimate) > 0.4 ~ "Moderate agreement",
            abs(cor_test$estimate) > 0.2 ~ "Weak agreement",
            TRUE ~ "Poor agreement"
          )
        )
      }
    }
  }

  results
}

#' Create sensitivity analysis summary table
#' @param results Sensitivity results
#' @param metrics Metrics analyzed
#' @return Summary tibble
create_sensitivity_summary <- function(results, metrics) {
  summary_rows <- list()

  for (metric in metrics) {
    row <- tibble::tibble(
      metric = metric,
      # Bootstrap
      bootstrap_p = results$bootstrap[[metric]]$median_p %||% NA,
      bootstrap_sig_rate = results$bootstrap[[metric]]$p_significant_rate %||% NA,
      # Baseline-only
      baseline_p = results$baseline_only[[metric]]$p_value %||% NA,
      baseline_effect = results$baseline_only[[metric]]$effect_size %||% NA,
      # Size-stratified (check consistency across tertiles)
      size_t1_p = results$size_stratified[[metric]]$p_value[1] %||% NA,
      size_t2_p = results$size_stratified[[metric]]$p_value[2] %||% NA,
      size_t3_p = results$size_stratified[[metric]]$p_value[3] %||% NA,
      # Tissue-stratified
      pbmc_p = results$tissue_stratified$PBMC[[metric]]$p_value %||% NA,
      kidney_p = results$tissue_stratified$Kidney[[metric]]$p_value %||% NA,
      # Leave-one-out
      loo_mean_p = results$leave_one_out[[metric]]$mean_p %||% NA,
      loo_always_sig = results$leave_one_out[[metric]]$always_significant %||% NA,
      # Tissue concordance
      tissue_cor = results$tissue_concordance[[metric]]$correlation %||% NA,
      tissue_agreement = results$tissue_concordance[[metric]]$interpretation %||% NA
    )

    summary_rows <- c(summary_rows, list(row))
  }

  dplyr::bind_rows(summary_rows)
}

# ==============================================================================
# VIRAL (EBV/CMV) ANALYSIS
# ==============================================================================

#' Run viral fraction analysis (EBV and CMV)
#'
#' Tests viral fractions for association with clinical outcome, temporal trends,
#' and applies logistic regression to determine optimal thresholds for patient
#' classification (EBV+/CMV+ status).
#'
#' @param analysis_df Prepared analysis dataframe
#' @param output_dir Output directory for saving results
#' @return List with viral analysis results
run_viral_analysis <- function(analysis_df, output_dir) {
  results <- list()

  viral_fraction_cols <- grep("viral_fraction$", colnames(analysis_df), value = TRUE)

  if (length(viral_fraction_cols) == 0) {
    log_message("  No viral fraction data available - skipping viral analysis")
    return(results)
  }

  log_message(sprintf("  Found %d viral fraction columns: %s",
                      length(viral_fraction_cols),
                      paste(viral_fraction_cols, collapse = ", ")))

  # =========================================================================
  # 1. Basic association tests (KW + temporal correlation) per viral fraction
  # =========================================================================
  for (viral_col in viral_fraction_cols) {
    tryCatch({
      valid_df <- analysis_df %>%
        dplyr::filter(!is.na(.data[[viral_col]]), !is.na(status_3mo))

      if (nrow(valid_df) < 20) {
        results[[viral_col]] <- list(error = "Insufficient data")
        next
      }

      # Kruskal-Wallis: viral fraction ~ outcome
      kw_test <- safe_kruskal(
        as.formula(paste(bt(viral_col), "~ status_3mo")),
        valid_df
      )

      # Temporal correlation
      cor_test <- tryCatch({
        cor.test(valid_df$timepoint, valid_df[[viral_col]], method = "spearman")
      }, error = function(e) NULL)

      # Tissue difference
      tissue_test <- tryCatch({
        wilcox.test(as.formula(paste(bt(viral_col), "~ tissue")), data = valid_df)
      }, error = function(e) NULL)

      results[[viral_col]] <- list(
        outcome_kruskal_p = if (!is.null(kw_test)) kw_test$p.value else NA,
        temporal_cor = if (!is.null(cor_test)) cor_test$estimate else NA,
        temporal_p = if (!is.null(cor_test)) cor_test$p.value else NA,
        tissue_wilcox_p = if (!is.null(tissue_test)) tissue_test$p.value else NA,
        mean_fraction = mean(valid_df[[viral_col]], na.rm = TRUE),
        sd_fraction = sd(valid_df[[viral_col]], na.rm = TRUE),
        n_positive = sum(valid_df[[viral_col]] > 0, na.rm = TRUE),
        n_total = nrow(valid_df)
      )

      log_message(sprintf("    %s: outcome p = %.4f, temporal rho = %.3f, mean = %.4f",
                          viral_col,
                          results[[viral_col]]$outcome_kruskal_p %||% NA,
                          results[[viral_col]]$temporal_cor %||% NA,
                          results[[viral_col]]$mean_fraction))
    }, error = function(e) {
      results[[viral_col]] <- list(error = e$message)
    })
  }

  # =========================================================================
  # 2. Logistic regression threshold analysis (Youden's index)
  # =========================================================================
  # For each viral fraction, determine optimal cutpoint for patient classification
  for (viral_col in viral_fraction_cols) {
    tryCatch({
      threshold_result <- determine_viral_threshold(analysis_df, viral_col, "status_3mo")
      if (!is.null(threshold_result)) {
        results[[paste0(viral_col, "_threshold")]] <- threshold_result
        log_message(sprintf("    %s threshold: %.4f (AUC = %.3f)",
                            viral_col, threshold_result$threshold, threshold_result$auc))
      }
    }, error = function(e) {
      log_warning(sprintf("Threshold analysis failed for %s: %s", viral_col, e$message))
    })
  }

  # =========================================================================
  # 3. Fisher's exact test: viral status × outcome contingency table
  # =========================================================================
  for (status_col in c("EBV_positive", "CMV_positive")) {
    if (status_col %in% colnames(analysis_df)) {
      tryCatch({
        # Use patient-level data (one row per patient)
        patient_df <- analysis_df %>%
          dplyr::filter(!is.na(.data[[status_col]]), !is.na(status_3mo)) %>%
          dplyr::distinct(sample_id, .keep_all = TRUE)

        if (nrow(patient_df) >= 10) {
          cont_table <- table(patient_df[[status_col]], patient_df$status_3mo)

          # Only test if both levels present
          if (nrow(cont_table) == 2 && ncol(cont_table) >= 2) {
            fisher_test <- fisher.test(cont_table, simulate.p.value = TRUE)
            results[[paste0(status_col, "_fisher")]] <- list(
              contingency_table = cont_table,
              fisher_p = fisher_test$p.value,
              n_patients = nrow(patient_df)
            )
            log_message(sprintf("    %s × outcome: Fisher p = %.4f (n = %d patients)",
                                status_col, fisher_test$p.value, nrow(patient_df)))
          }
        }
      }, error = function(e) {
        log_warning(sprintf("Fisher test failed for %s: %s", status_col, e$message))
      })
    }
  }

  # =========================================================================
  # 4. Viral burden score association
  # =========================================================================
  if ("viral_burden_score" %in% colnames(analysis_df)) {
    tryCatch({
      valid_df <- analysis_df %>%
        dplyr::filter(!is.na(viral_burden_score), !is.na(status_3mo))

      if (nrow(valid_df) >= 20) {
        kw_burden <- safe_kruskal(viral_burden_score ~ status_3mo, valid_df)
        results$viral_burden <- list(
          kruskal_p = if (!is.null(kw_burden)) kw_burden$p.value else NA,
          mean_by_outcome = valid_df %>%
            dplyr::group_by(status_3mo) %>%
            dplyr::summarise(
              mean = mean(viral_burden_score, na.rm = TRUE),
              sd = sd(viral_burden_score, na.rm = TRUE),
              .groups = "drop"
            )
        )
        log_message(sprintf("    Viral burden score: KW p = %.4f",
                            results$viral_burden$kruskal_p %||% NA))
      }
    }, error = function(e) {
      log_warning(sprintf("Viral burden analysis failed: %s", e$message))
    })
  }

  # Save viral-specific results
  viral_dir <- file.path(output_dir, "Viral")
  dir.create(viral_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(results, file.path(viral_dir, "viral_analysis.rds"))

  results
}

#' Determine optimal viral fraction threshold using logistic regression
#'
#' Fits logistic regression of binary outcome (Reject vs Stable) on viral fraction,
#' computes ROC curve, and finds optimal threshold via Youden's index.
#'
#' @param df Analysis dataframe
#' @param viral_metric Column name of viral fraction metric
#' @param outcome_col Column name of clinical outcome
#' @return List with model, ROC, threshold, AUC, and patient classification
determine_viral_threshold <- function(df, viral_metric, outcome_col) {

  # Create binary outcome: Reject vs Stable (exclude Borderline)
  binary_df <- df %>%
    dplyr::filter(
      !is.na(.data[[viral_metric]]),
      !is.na(.data[[outcome_col]]),
      .data[[outcome_col]] %in% c("Stable", "Reject")
    ) %>%
    dplyr::mutate(reject_binary = as.integer(.data[[outcome_col]] == "Reject"))

  # Need sufficient positive cases
  n_reject <- sum(binary_df$reject_binary == 1)
  n_stable <- sum(binary_df$reject_binary == 0)

  if (n_reject < 5 || n_stable < 5) {
    log_message(sprintf("    Insufficient cases for threshold: %d reject, %d stable",
                        n_reject, n_stable))
    return(NULL)
  }

  # Check variance in viral metric
  if (sd(binary_df[[viral_metric]], na.rm = TRUE) < 1e-10) {
    log_message(sprintf("    No variance in %s - skipping threshold analysis", viral_metric))
    return(NULL)
  }

  # Fit logistic regression
  formula_str <- paste("reject_binary ~", bt(viral_metric))
  model <- glm(as.formula(formula_str), data = binary_df, family = binomial())

  # ROC analysis
  roc_obj <- tryCatch({
    pROC::roc(binary_df$reject_binary, predict(model, type = "response"),
              quiet = TRUE, direction = "<")
  }, error = function(e) NULL)

  if (is.null(roc_obj)) return(NULL)

  # Youden's index for optimal threshold
  coords_best <- tryCatch({
    pROC::coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"),
                 best.method = "youden")
  }, error = function(e) NULL)

  if (is.null(coords_best) || nrow(coords_best) == 0) return(NULL)

  # Use first row if multiple optimal points
  optimal_threshold <- coords_best$threshold[1]
  optimal_sens <- coords_best$sensitivity[1]
  optimal_spec <- coords_best$specificity[1]

  # Back-transform: threshold on probability → threshold on viral fraction
  # Find the viral fraction value that gives this predicted probability
  # P(Y=1) = optimal_threshold → solve logit(optimal_threshold) = b0 + b1*x for x
  coefs <- coef(model)
  if (length(coefs) >= 2 && abs(coefs[2]) > 1e-10) {
    viral_cutpoint <- (log(optimal_threshold / (1 - optimal_threshold)) - coefs[1]) / coefs[2]
  } else {
    viral_cutpoint <- median(binary_df[[viral_metric]], na.rm = TRUE)
  }

  # Classify patients
  patient_classification <- binary_df %>%
    dplyr::distinct(sample_id, .keep_all = TRUE) %>%
    dplyr::mutate(
      viral_class = ifelse(.data[[viral_metric]] >= viral_cutpoint, "High", "Low")
    ) %>%
    dplyr::select(sample_id, !!sym(outcome_col), !!sym(viral_metric), viral_class)

  list(
    model = model,
    auc = as.numeric(pROC::auc(roc_obj)),
    threshold = viral_cutpoint,
    prob_threshold = optimal_threshold,
    sensitivity = optimal_sens,
    specificity = optimal_spec,
    model_p = summary(model)$coefficients[2, 4],
    model_or = exp(coefs[2]),
    patient_classification = patient_classification,
    n_reject = n_reject,
    n_stable = n_stable
  )
}

# ==============================================================================
# OUTPUT FUNCTIONS
# ==============================================================================

#' Recursively strip heavy model objects (lmerMod, glmerMod, emmGrid, etc.)
#' from a nested list to make it safe for saveRDS serialization.
#' Replaces model objects with a lightweight summary string.
#' @param x Object to strip
#' @param depth Current recursion depth
#' @return Stripped object
strip_model_objects <- function(x, depth = 0) {
  if (depth > 20) return("[stripped: max depth]")

  heavy_classes <- c("lmerMod", "glmerMod", "lmerModLmerTest", "merMod",
                     "emmGrid", "emm_list", "lm", "glm")

  if (inherits(x, heavy_classes)) {
    return(paste0("[stripped: ", class(x)[1], " object]"))
  }

  if (is.list(x) && !is.data.frame(x)) {
    for (nm in names(x)) {
      x[[nm]] <- strip_model_objects(x[[nm]], depth + 1)
    }
    # Also handle unnamed list elements
    if (is.null(names(x)) && length(x) > 0) {
      for (i in seq_along(x)) {
        x[[i]] <- strip_model_objects(x[[i]], depth + 1)
      }
    }
  }

  x
}

#' Save statistical results to files
#' @param results Results list
#' @param output_dir Output directory
save_statistical_results <- function(results, output_dir) {
  # Strip heavy lme4 model objects before serialization to prevent C stack overflow.
  # Model objects carry large environments with circular references that cause

  # infinite recursion during saveRDS. We keep only the extracted summary statistics.
  results_light <- strip_model_objects(results)

  tryCatch({
    saveRDS(results_light, file.path(output_dir, "all_statistical_tests.rds"))
  }, error = function(e) {
    log_warning(sprintf("Could not save full results RDS (likely too large): %s", e$message))
    # Fallback: save just the key summary data
    tryCatch({
      saveRDS(list(
        temporal_summary = results$temporal$summary,
        has_clinical = !is.null(results$clinical),
        has_tissue = !is.null(results$tissue),
        note = "Full results too large to serialize; see CSV summaries"
      ), file.path(output_dir, "all_statistical_tests.rds"))
    }, error = function(e2) {
      log_warning(sprintf("Fallback save also failed: %s", e2$message))
    })
  })

  # Extract p-values summary
  p_summary <- extract_all_p_values(results)
  write_csv(p_summary, file.path(output_dir, "p_values_summary.csv"))

  # Extract effect sizes
  effect_summary <- extract_effect_sizes(results)
  write_csv(effect_summary, file.path(output_dir, "effect_sizes_summary.csv"))

  # Save tissue-specific temporal analysis summary
  if (!is.null(results$temporal$summary) && nrow(results$temporal$summary) > 0) {
    write_csv(results$temporal$summary,
              file.path(output_dir, "temporal_tissue_specific_summary.csv"))
    log_message("  Saved tissue-specific temporal analysis summary")
  }
}

#' Extract all p-values from results
#' @param results Results list
#' @return Summary tibble
extract_all_p_values <- function(results) {
  p_vals <- list()

  # Temporal - Pooled
  if (!is.null(results$temporal$pooled)) {
    for (metric in names(results$temporal$pooled)) {
      if (!is.null(results$temporal$pooled[[metric]]$p_interaction)) {
        p_vals <- c(p_vals, list(tibble(
          analysis = "temporal_pooled",
          metric = metric,
          test = "interaction_lrt",
          tissue = "All",
          p_value = results$temporal$pooled[[metric]]$p_interaction
        )))
      }
    }
  } else {
    # Backward compatibility with old structure
    for (metric in names(results$temporal)) {
      if (metric %in% c("pooled", "tissue_specific", "tissue_comparison", "summary")) next
      if (!is.null(results$temporal[[metric]]$p_interaction)) {
        p_vals <- c(p_vals, list(tibble(
          analysis = "temporal_pooled",
          metric = metric,
          test = "interaction_lrt",
          tissue = "All",
          p_value = results$temporal[[metric]]$p_interaction
        )))
      }
    }
  }

  # Temporal - Tissue-specific
  if (!is.null(results$temporal$tissue_specific)) {
    for (tissue_type in c("PBMC", "Kidney")) {
      if (!is.null(results$temporal$tissue_specific[[tissue_type]])) {
        for (metric in names(results$temporal$tissue_specific[[tissue_type]])) {
          p_int <- results$temporal$tissue_specific[[tissue_type]][[metric]]$p_interaction
          if (!is.null(p_int) && !is.na(p_int)) {
            p_vals <- c(p_vals, list(tibble(
              analysis = paste0("temporal_", tolower(tissue_type)),
              metric = metric,
              test = "interaction_lrt",
              tissue = tissue_type,
              p_value = p_int
            )))
          }
        }
      }
    }
  }

  # Temporal - Tissue comparison (3-way interaction)
  if (!is.null(results$temporal$tissue_comparison)) {
    for (metric in names(results$temporal$tissue_comparison)) {
      p_3way <- results$temporal$tissue_comparison[[metric]]$p_three_way_interaction
      if (!is.null(p_3way) && !is.na(p_3way)) {
        p_vals <- c(p_vals, list(tibble(
          analysis = "temporal_tissue_diff",
          metric = metric,
          test = "3way_interaction",
          tissue = "PBMC_vs_Kidney",
          p_value = p_3way
        )))
      }
    }
  }

  # Clinical
  for (metric in names(results$clinical)) {
    if (!is.null(results$clinical[[metric]]$p_value)) {
      p_vals <- c(p_vals, list(tibble(
        analysis = "clinical",
        metric = metric,
        test = "kruskal_wallis",
        tissue = "All",
        p_value = results$clinical[[metric]]$p_value
      )))
    }
  }

  # Tissue
  for (metric in names(results$tissue)) {
    if (!is.null(results$tissue[[metric]]$p_value)) {
      p_vals <- c(p_vals, list(tibble(
        analysis = "tissue",
        metric = metric,
        test = "wilcoxon",
        tissue = "PBMC_vs_Kidney",
        p_value = results$tissue[[metric]]$p_value
      )))
    }
  }

  if (length(p_vals) > 0) {
    dplyr::bind_rows(p_vals) %>%
      dplyr::mutate(p_adjusted = p.adjust(p_value, method = "BH"))
  } else {
    tibble(analysis = character(), metric = character(),
           test = character(), tissue = character(),
           p_value = numeric(), p_adjusted = numeric())
  }
}

#' Extract effect sizes from results
#' @param results Results list
#' @return Summary tibble
extract_effect_sizes <- function(results) {
  effect_sizes <- list()

  for (metric in names(results$tissue)) {
    if (!is.null(results$tissue[[metric]]$cohens_d)) {
      effect_sizes <- c(effect_sizes, list(tibble(
        analysis = "tissue",
        metric = metric,
        effect_type = "cohens_d",
        value = results$tissue[[metric]]$cohens_d,
        interpretation = results$tissue[[metric]]$effect_interpretation
      )))
    }
  }

  if (length(effect_sizes) > 0) {
    dplyr::bind_rows(effect_sizes)
  } else {
    tibble(analysis = character(), metric = character(),
           effect_type = character(), value = numeric(),
           interpretation = character())
  }
}

#' Generate statistics summary report
#' @param results Results list
#' @param output_dir Output directory
generate_statistics_report <- function(results, output_dir) {
  report_lines <- c(
    "================================================================================",
    "STATISTICAL ANALYSIS REPORT",
    sprintf("Generated: %s", Sys.time()),
    "================================================================================",
    "",
    "NOTE: All mixed-effects models include log(n_nodes) to control for repertoire size.",
    "P-values are BH-adjusted for multiple comparisons within each analysis type.",
    ""
  )

  # Temporal summary - POOLED
  report_lines <- c(report_lines,
                    "TEMPORAL ANALYSIS - POOLED (Both Tissues)",
                    "-----------------------------------------")

  if (!is.null(results$temporal$pooled)) {
    for (metric in names(results$temporal$pooled)) {
      if (!is.null(results$temporal$pooled[[metric]]$p_interaction)) {
        report_lines <- c(report_lines,
                          sprintf("  %s: interaction p = %.4f, size_coef = %.3f",
                                  metric,
                                  results$temporal$pooled[[metric]]$p_interaction,
                                  results$temporal$pooled[[metric]]$size_coefficient %||% NA))
      }
    }
  } else {
    # Backward compatibility
    for (metric in names(results$temporal)) {
      if (metric %in% c("pooled", "tissue_specific", "tissue_comparison", "summary")) next
      if (!is.null(results$temporal[[metric]]$p_interaction)) {
        report_lines <- c(report_lines,
                          sprintf("  %s: interaction p = %.4f, size_coef = %.3f",
                                  metric,
                                  results$temporal[[metric]]$p_interaction,
                                  results$temporal[[metric]]$size_coefficient %||% NA))
      }
    }
  }

  # Temporal summary - PBMC SPECIFIC
  report_lines <- c(report_lines, "",
                    "TEMPORAL ANALYSIS - PBMC ONLY",
                    "-----------------------------")

  if (!is.null(results$temporal$tissue_specific$PBMC)) {
    for (metric in names(results$temporal$tissue_specific$PBMC)) {
      p_val <- results$temporal$tissue_specific$PBMC[[metric]]$p_interaction
      n_pat <- results$temporal$tissue_specific$PBMC[[metric]]$n_patients
      if (!is.null(p_val) && !is.na(p_val)) {
        report_lines <- c(report_lines,
                          sprintf("  %s: interaction p = %.4f (n_patients = %d)",
                                  metric, p_val, n_pat %||% NA))
      }
    }
  }

  # Temporal summary - KIDNEY SPECIFIC
  report_lines <- c(report_lines, "",
                    "TEMPORAL ANALYSIS - KIDNEY ONLY",
                    "-------------------------------")

  if (!is.null(results$temporal$tissue_specific$Kidney)) {
    for (metric in names(results$temporal$tissue_specific$Kidney)) {
      p_val <- results$temporal$tissue_specific$Kidney[[metric]]$p_interaction
      n_pat <- results$temporal$tissue_specific$Kidney[[metric]]$n_patients
      if (!is.null(p_val) && !is.na(p_val)) {
        report_lines <- c(report_lines,
                          sprintf("  %s: interaction p = %.4f (n_patients = %d)",
                                  metric, p_val, n_pat %||% NA))
      }
    }
  }

  # Temporal - Tissue comparison
  report_lines <- c(report_lines, "",
                    "TEMPORAL ANALYSIS - TISSUE TRAJECTORY COMPARISON",
                    "------------------------------------------------",
                    "(Tests if PBMC and Kidney have different temporal trajectories)")

  if (!is.null(results$temporal$tissue_comparison)) {
    for (metric in names(results$temporal$tissue_comparison)) {
      p_3way <- results$temporal$tissue_comparison[[metric]]$p_three_way_interaction
      if (!is.null(p_3way) && !is.na(p_3way)) {
        sig_marker <- if (p_3way < 0.05) " *" else ""
        report_lines <- c(report_lines,
                          sprintf("  %s: 3-way interaction p = %.4f%s",
                                  metric, p_3way, sig_marker))
      }
    }
  }

  # Clinical summary
  report_lines <- c(report_lines, "",
                    "CLINICAL OUTCOME ANALYSIS",
                    "-------------------------")

  for (metric in names(results$clinical)) {
    if (!is.null(results$clinical[[metric]]$p_value)) {
      report_lines <- c(report_lines,
                        sprintf("  %s: Kruskal-Wallis p = %.4f",
                                metric, results$clinical[[metric]]$p_value))
    }
  }

  # Viral analysis summary
  if (length(results$viral) > 0) {
    report_lines <- c(report_lines, "",
                      "VIRAL (EBV/CMV) ANALYSIS",
                      "------------------------")

    for (item_name in names(results$viral)) {
      item <- results$viral[[item_name]]
      if (is.null(item$error)) {
        if (!is.null(item$outcome_kruskal_p)) {
          report_lines <- c(report_lines,
                            sprintf("  %s: outcome KW p = %.4f, temporal rho = %.3f (p = %.4f), mean = %.4f",
                                    item_name,
                                    item$outcome_kruskal_p %||% NA,
                                    item$temporal_cor %||% NA,
                                    item$temporal_p %||% NA,
                                    item$mean_fraction %||% NA))
        } else if (!is.null(item$auc)) {
          report_lines <- c(report_lines,
                            sprintf("  %s: AUC = %.3f, threshold = %.4f, sens = %.2f, spec = %.2f",
                                    item_name,
                                    item$auc, item$threshold,
                                    item$sensitivity, item$specificity))
        } else if (!is.null(item$fisher_p)) {
          report_lines <- c(report_lines,
                            sprintf("  %s: Fisher p = %.4f (n = %d patients)",
                                    item_name, item$fisher_p, item$n_patients))
        } else if (!is.null(item$kruskal_p)) {
          report_lines <- c(report_lines,
                            sprintf("  %s: burden KW p = %.4f",
                                    item_name, item$kruskal_p))
        }
      }
    }
  }

  # Add session info for reproducibility
  report_lines <- c(report_lines, "",
                    "SESSION INFORMATION",
                    "-------------------",
                    "For reproducibility:",
                    capture.output(sessionInfo()))

  # Write report
  writeLines(report_lines, file.path(output_dir, "statistics_report.txt"))
}
