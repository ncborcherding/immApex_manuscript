# ==============================================================================
# PIPELINE STEP 09:  VISUALIZATIONS
# ==============================================================================
#
# This module handles ALL visualization for the TCR network analysis pipeline:
# - Main manuscript figures with statistical annotations
# - Supplementary figures for detailed exploration
# - Diagnostic plots for QC
# - Extended analysis visualizations
#
# Depends on: R/core/utils.R, ggplot2, ggpubr
# Inputs: unified_graph_metrics.rds, statistical results
# Outputs: Individual figures in output/Visuals/
#
# ==============================================================================

# Set global seed for reproducibility in any random operations
VISUALIZATION_SEED <- 42

#' Safe mean_se that handles small sample sizes gracefully
#'
#' Returns mean +/- SE like ggplot2::mean_se, but when n < 3 or SE is NA,
#' returns a zero-width ribbon (ymin = ymax = mean) instead of NA which
#' causes ribbons to disappear.
#' @param x Numeric vector
#' @param mult Multiplier for SE (default 1)
#' @return data.frame with y, ymin, ymax
#' @noRd
safe_mean_se <- function(x, mult = 1) {
  x <- x[!is.na(x)]
  n <- length(x)
  if (n == 0) return(data.frame(y = NA_real_, ymin = NA_real_, ymax = NA_real_))
  m <- mean(x)
  if (n < 3) {
    return(data.frame(y = m, ymin = m, ymax = m))
  }
  se <- sd(x) / sqrt(n)
  data.frame(y = m, ymin = m - mult * se, ymax = m + mult * se)
}

# ==============================================================================
# COMPREHENSIVE METRIC LIST - Helper function
# ==============================================================================

#' Get all network metrics for comprehensive visualization
#'
#' Wrapper around the canonical get_metric_definitions() from utils.R.
#' Returns a flat character vector of all metric names.
#'
#' @return Character vector of all metric names
#' @export
get_all_network_metrics <- function() {
  get_metric_definitions()$all
}

# ==============================================================================
# UNIFIED VISUALIZATION FUNCTION
# ==============================================================================

#' Generate all visualizations (unified function)
#'
#' Creates comprehensive set of figures for manuscript and supplementary material.
#' Generate comprehensive summary of residual-corrected network metrics
#'
#' Creates a structured summary CSV and heatmap visualization for a given
#' analysis context (clinical outcome, temporal, tissue, etc.) across all
#' residual-corrected metrics. Includes effect sizes, p-values, directions,
#' and interpretations.
#'
#' @param plot_df Plotting dataframe
#' @param output_dir Output directory for summary files
#' @param analysis_type Label for the analysis (e.g., "clinical_outcome", "temporal")
#' @param grouping_var Column name for grouping (e.g., "status_3mo", "tissue")
#' @param cfg Optional configuration for colors
#' @return Path to saved summary CSV
#' @keywords internal
generate_resid_metric_summary <- function(plot_df, output_dir, analysis_type,
                                           grouping_var = "status_3mo", cfg = NULL,
                                           stat_results = NULL) {

  resid_cols <- grep("_resid$", names(plot_df), value = TRUE)
  if (length(resid_cols) == 0) {
    log_warning(sprintf("No residual-corrected metrics found for %s summary", analysis_type))
    return(NULL)
  }

  summary_rows <- list()
  for (metric in resid_cols) {
    tryCatch({
      valid <- plot_df %>% dplyr::filter(!is.na(.data[[metric]]), !is.na(.data[[grouping_var]]))
      if (nrow(valid) < 10) next

      groups <- unique(valid[[grouping_var]])

      # Extract mixed-effects p-value from pre-computed statistics
      # For clinical grouping, use stat_results$clinical; for tissue, use stat_results$tissue
      mixed_p <- NA_real_
      mixed_p_bh <- NA_real_
      if (grouping_var == "status_3mo") {
        # Try the base metric name (strip _resid suffix for lookup)
        base_metric <- gsub("_resid$", "", metric)
        mixed_p <- extract_stat_p(stat_results, metric, "clinical", p_field = "mixed_p_value")
        if (is.na(mixed_p)) mixed_p <- extract_stat_p(stat_results, base_metric, "clinical", p_field = "mixed_p_value")
        mixed_p_bh <- extract_stat_p(stat_results, metric, "clinical", p_field = "mixed_p_bh_across_metrics")
        if (is.na(mixed_p_bh)) mixed_p_bh <- extract_stat_p(stat_results, base_metric, "clinical", p_field = "mixed_p_bh_across_metrics")
        # Fallback: compute inline if stat_results unavailable
        if (is.na(mixed_p)) {
          mixed_p <- compute_mixed_p(valid, metric, grouping_var)
        }
      } else if (grouping_var == "tissue") {
        base_metric <- gsub("_resid$", "", metric)
        mixed_p <- extract_stat_p(stat_results, metric, "tissue", p_field = "p_value")
        if (is.na(mixed_p)) mixed_p <- extract_stat_p(stat_results, base_metric, "tissue", p_field = "p_value")
      }

      # Group means
      group_means <- valid %>%
        dplyr::group_by(.data[[grouping_var]]) %>%
        dplyr::summarise(mean_val = mean(.data[[metric]], na.rm = TRUE),
                          sd_val = sd(.data[[metric]], na.rm = TRUE),
                          median_val = median(.data[[metric]], na.rm = TRUE),
                          n = dplyr::n(), .groups = "drop")

      # Effect size (if applicable)
      d_val <- NA_real_
      direction <- NA_character_
      if ("Reject" %in% groups && "Stable" %in% groups) {
        reject_vals <- valid[[metric]][valid[[grouping_var]] == "Reject"]
        stable_vals <- valid[[metric]][valid[[grouping_var]] == "Stable"]
        d_val <- cohens_d(reject_vals, stable_vals)
        direction <- ifelse(mean(reject_vals, na.rm = TRUE) > mean(stable_vals, na.rm = TRUE),
                            "Reject > Stable", "Stable > Reject")
      } else if ("PBMC" %in% groups && "Kidney" %in% groups) {
        pbmc_vals <- valid[[metric]][valid[[grouping_var]] == "PBMC"]
        kidney_vals <- valid[[metric]][valid[[grouping_var]] == "Kidney"]
        d_val <- cohens_d(pbmc_vals, kidney_vals)
        direction <- ifelse(mean(pbmc_vals, na.rm = TRUE) > mean(kidney_vals, na.rm = TRUE),
                            "PBMC > Kidney", "Kidney > PBMC")
      }

      row <- data.frame(
        metric = metric,
        metric_clean = gsub("_resid$", "", metric),
        analysis = analysis_type,
        n = nrow(valid),
        mixed_effects_p = mixed_p,
        mixed_effects_p_bh = mixed_p_bh,
        cohens_d = d_val,
        effect_size = dplyr::case_when(
          abs(d_val) >= 0.8 ~ "Large",
          abs(d_val) >= 0.5 ~ "Medium",
          abs(d_val) >= 0.2 ~ "Small",
          TRUE ~ "Negligible"
        ),
        direction = direction,
        stringsAsFactors = FALSE
      )

      # Add group means as columns
      for (i in seq_len(nrow(group_means))) {
        grp <- as.character(group_means[[grouping_var]][i])
        row[[paste0("mean_", grp)]] <- group_means$mean_val[i]
        row[[paste0("sd_", grp)]] <- group_means$sd_val[i]
        row[[paste0("n_", grp)]] <- group_means$n[i]
      }

      summary_rows[[metric]] <- row
    }, error = function(e) NULL)
  }

  if (length(summary_rows) == 0) return(NULL)

  summary_df <- dplyr::bind_rows(summary_rows) %>%
    dplyr::arrange(mixed_effects_p)

  # Save CSV
  csv_path <- file.path(output_dir, sprintf("resid_metrics_summary_%s.csv", analysis_type))
  write.csv(summary_df, csv_path, row.names = FALSE)

  # Generate summary heatmap
  tryCatch({
    # Create significance + effect size plot
    plot_data <- summary_df %>%
      dplyr::mutate(
        neg_log_p = -log10(pmax(mixed_effects_p, .Machine$double.eps)),
        metric_label = gsub("_", " ", tools::toTitleCase(metric_clean)),
        sig_star = dplyr::case_when(
          mixed_effects_p < 0.001 ~ "***",
          mixed_effects_p < 0.01 ~ "**",
          mixed_effects_p < 0.05 ~ "*",
          TRUE ~ ""
        )
      )

    p_summary <- ggplot2::ggplot(plot_data,
                                   ggplot2::aes(x = neg_log_p, y = abs(cohens_d))) +
      ggplot2::geom_point(ggplot2::aes(color = direction), size = 5, alpha = 0.8) +
      ggplot2::geom_text(ggplot2::aes(label = metric_label), hjust = -0.1, vjust = 0.5,
                          size = 4.5, check_overlap = TRUE) +
      ggplot2::geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "red") +
      ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray60") +
      ggplot2::scale_color_manual(values = c("Reject > Stable" = "#D55E00",
                                               "Stable > Reject" = "#0072B2",
                                               "PBMC > Kidney" = "#0072B2",
                                               "Kidney > PBMC" = "#CC79A7"),
                                    na.value = "gray50", name = "Direction") +
      ggplot2::labs(
        title = sprintf("Residual-Corrected Metrics: %s Summary",
                        gsub("_", " ", tools::toTitleCase(analysis_type))),
        subtitle = "Effect size vs significance | Dashed lines: p=0.05, |d|=0.5",
        x = "-log10(p-value)",
        y = "|Cohen's d|"
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "right",
        axis.title = ggplot2::element_text(size = 14),
        axis.text = ggplot2::element_text(size = 12),
        plot.title = ggplot2::element_text(size = 16),
        plot.subtitle = ggplot2::element_text(size = 12),
        legend.text = ggplot2::element_text(size = 11)
      )

    path <- file.path(output_dir, sprintf("resid_metrics_volcano_%s.pdf", analysis_type))
    save_plot(path, p_summary, width = 13, height = 9)
  }, error = function(e) log_warning(sprintf("Resid summary plot failed: %s", e$message)))

  csv_path
}


#' Combines run_visualizations and run_extended_visualizations into single function.
#' All figures are saved as individual plots (no patchwork combining).
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param stat_results Statistical results from run_statistics()
#' @param prediction_results Results from run_predictions() (optional)
#' @return List with paths to generated figures
#' @export
run_visualizations <- function(cfg, unified_df, stat_results = NULL, prediction_results = NULL) {

  set.seed(VISUALIZATION_SEED)

  log_message("STEP 09: VISUALIZATIONS")

log_message("═══════════════════════════════════════════════════════")
  log_message("Design: One plot per file (no combined panels)")

  # Create output directories
  dirs <- list(
    clinical_outcome = file.path(cfg$paths$viz_dir, "clinical_outcome"),
    temporal = file.path(cfg$paths$viz_dir, "temporal"),
    tissue = file.path(cfg$paths$viz_dir, "tissue"),
    drtc = file.path(cfg$paths$viz_dir, "drtc"),
    hla = file.path(cfg$paths$viz_dir, "HLA_Analysis"),
    predictions = file.path(cfg$paths$viz_dir, "predictions"),
    size_analysis = file.path(cfg$paths$viz_dir, "size_analysis"),
    correlations = file.path(cfg$paths$viz_dir, "correlations"),
    induction = file.path(cfg$paths$viz_dir, "induction"),
    representative_networks = file.path(cfg$paths$viz_dir, "representative_networks")
  )

  for (d in dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  # Prepare data
  plot_df <- unified_df %>%
    dplyr::filter(!is.na(status_3mo), !is.na(tissue), !is.na(timepoint)) %>%
    dplyr::mutate(
      status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")),
      tissue = factor(tissue),
      timepoint_factor = factor(timepoint)
    )

  figures <- list()

  # 1. Clinical outcome figures
  log_message("[1/19] Generating clinical outcome figures...")
  figures$clinical <- generate_clinical_outcome_figures(plot_df, stat_results, dirs$clinical_outcome)

  # 1b. Outcome forest plot (Cohen's d with CIs, Non-Stable vs Stable)
  log_message("[2/19] Generating outcome forest plot...")
  figures$outcome_forest <- tryCatch({
    generate_outcome_forest_plot(plot_df, dirs$clinical_outcome, cfg)
  }, error = function(e) {
    log_warning(sprintf("Outcome forest plot failed: %s", e$message))
    list()
  })

  # 1b2. Baseline PBMC forest plot (Cohen's d, T0 PBMC only)
  log_message("[2b/19] Generating baseline PBMC effect size forest plot...")
  figures$baseline_pbmc_forest <- tryCatch({
    generate_baseline_pbmc_forest_plot(plot_df, dirs$clinical_outcome, cfg)
  }, error = function(e) {
    log_warning(sprintf("Baseline PBMC forest plot failed: %s", e$message))
    list()
  })

  # 1c. Tissue-stratified outcome panels (top metrics by tissue)
  log_message("[3/19] Generating tissue-stratified outcome panels...")
  figures$outcome_tissue <- tryCatch({
    generate_outcome_tissue_panel(plot_df, dirs$clinical_outcome, cfg)
  }, error = function(e) {
    log_warning(sprintf("Outcome tissue panel failed: %s", e$message))
    list()
  })

  # 1d. Baseline (T0) figures
  log_message("[4/19] Generating baseline (T0) figures...")
  dirs$baseline <- file.path(cfg$paths$viz_dir, "baseline")
  dir.create(dirs$baseline, recursive = TRUE, showWarnings = FALSE)
  figures$baseline <- tryCatch({
    generate_baseline_figures(plot_df, dirs$baseline)
  }, error = function(e) {
    log_warning(sprintf("Baseline figures failed: %s", e$message))
    list()
  })

  # 1e. Longitudinal spaghetti plots (individual trajectories by outcome)
  log_message("[5/19] Generating longitudinal spaghetti plots...")
  dirs$spaghetti <- file.path(cfg$paths$viz_dir, "spaghetti_plots")
  dir.create(dirs$spaghetti, recursive = TRUE, showWarnings = FALSE)
  figures$spaghetti <- tryCatch({
    generate_longitudinal_spaghetti_plots(plot_df, dirs$spaghetti)
  }, error = function(e) {
    log_warning(sprintf("Spaghetti plots failed: %s", e$message))
    list()
  })

  # 2. Temporal trajectory figures
  log_message("[6/19] Generating temporal figures...")
  figures$temporal <- generate_temporal_figures_single(plot_df, stat_results, dirs$temporal)

  # 3. Tissue comparison figures
  log_message("[7/19] Generating tissue comparison figures...")
  figures$tissue <- generate_tissue_figures_single(plot_df, stat_results, dirs$tissue)

  # 4. DRTC analysis figures
  log_message("[8/19] Generating DRTC figures...")
  figures$drtc <- generate_drtc_figures_single(plot_df, stat_results, dirs$drtc, cfg)

  # 5. HLA mismatch figures
  log_message("[9/19] Generating HLA figures...")
  figures$hla <- generate_hla_figures_single(plot_df, stat_results, dirs$hla)

  # 5b. HLA residual metric summary (per-locus + total, tissue-stratified)
  log_message("[10/19] Generating HLA residual summary figures...")
  figures$hla_resid_summary <- tryCatch({
    generate_hla_residual_summary(plot_df, dirs$hla, cfg)
  }, error = function(e) {
    log_warning(sprintf("HLA residual summary failed: %s", e$message))
    list()
  })

  # 6. Size analysis and diagnostic figures
  log_message("[11/19] Generating size analysis figures...")
  figures$size <- generate_size_analysis_figures(plot_df, dirs$size_analysis)

  # 7. Correlation figures
  log_message("[12/19] Generating correlation figures...")
  figures$correlations <- generate_correlation_figures(plot_df, dirs$correlations)

  # 8. Prediction figures (if results available)
  log_message("[13/19] Generating prediction figures...")
  figures$predictions <- generate_prediction_figures_single(
    plot_df, prediction_results, dirs$predictions, cfg = cfg
  )

  # 9. Induction therapy analysis figures
  log_message("[14/19] Generating induction therapy figures...")
  figures$induction <- generate_induction_figures(plot_df, dirs$induction)

  # 10. Tissue effect size panel (Figure 3A: raw vs residualized Cohen's d)
  log_message("[14a/19] Generating tissue effect size panel (Figure 3A)...")
  figures$tissue_effect_size <- tryCatch({
    generate_tissue_effect_size_panel(dirs$tissue, cfg)
  }, error = function(e) {
    log_warning(sprintf("Tissue effect size panel failed: %s", e$message))
    list()
  })

  # 10b. Clinical parameter stratification figures (SupplementalTable2)
  if ("etiology_category" %in% names(plot_df)) {
    log_message("[14b/19] Generating clinical parameter figures...")
    dirs$clinical_params <- file.path(cfg$paths$viz_dir, "clinical_params")
    dir.create(dirs$clinical_params, recursive = TRUE, showWarnings = FALSE)
    figures$clinical_params <- tryCatch({
      generate_clinical_parameter_figures(plot_df, dirs$clinical_params, cfg)
    }, error = function(e) {
      log_warning(sprintf("Clinical parameter figures failed: %s", e$message))
      list()
    })
  }

  # 10b. Bimodal distribution investigation (Non-Stable prediction distribution)
  if (!is.null(prediction_results) && !is.null(prediction_results$patient_predictions)) {
    log_message("[14c/19] Investigating bimodal prediction distribution...")
    figures$bimodal <- tryCatch({
      generate_bimodal_investigation(plot_df, prediction_results, dirs$predictions, cfg)
    }, error = function(e) {
      log_warning(sprintf("Bimodal investigation failed: %s", e$message))
      list()
    })
  }

  # 11. Representative network visualizations
  log_message("[15/19] Generating representative network figures...")
  figures$representative_networks <- generate_representative_network_figures(
    plot_df, cfg, dirs$representative_networks
  )


  # 12. Network-Clinical Landscape PCA Biplot
  log_message("[16/19] Generating Network-Clinical PCA Landscape...")
  figures$pca_landscape <- tryCatch({
    generate_network_clinical_pca(plot_df, cfg)
  }, error = function(e) {
    log_warning(sprintf("PCA landscape generation failed: %s", e$message))
    list()
  })

  # 13. Network non-randomness visualizations
  log_message("[17/19] Generating network non-randomness figures...")
  nonrand_dir <- file.path(cfg$paths$viz_dir, "network_nonrandomness")
  dir.create(nonrand_dir, recursive = TRUE, showWarnings = FALSE)
  figures$network_nonrandomness <- tryCatch({
    generate_network_nonrandomness_figures(plot_df, cfg, nonrand_dir)
  }, error = function(e) {
    log_warning(sprintf("Network non-randomness figures failed: %s", e$message))
    list()
  })

  # 14. Viral (EBV/CMV) analysis figures
  log_message("[18/19] Generating viral (EBV/CMV) figures...")
  viral_dir <- file.path(cfg$paths$viz_dir, "viral")
  dir.create(viral_dir, recursive = TRUE, showWarnings = FALSE)
  figures$viral <- tryCatch({
    generate_viral_figures_single(plot_df, cfg, stat_results, viral_dir)
  }, error = function(e) {
    log_warning(sprintf("Viral figures failed: %s", e$message))
    list()
  })

  # ---------------------------------------------------------------------------
  # 15. COMPREHENSIVE RESIDUAL-CORRECTED METRIC SUMMARIES
  # ---------------------------------------------------------------------------
  log_message("[19/19] Generating comprehensive residual-corrected metric summaries...")
  summary_dir <- file.path(cfg$paths$viz_dir, "metric_summaries")
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

  # Clinical outcome summary
  tryCatch({
    generate_resid_metric_summary(plot_df, summary_dir, "clinical_outcome",
                                   grouping_var = "status_3mo", cfg = cfg,
                                   stat_results = stat_results)
  }, error = function(e) log_warning(sprintf("Clinical outcome summary failed: %s", e$message)))

  # Tissue comparison summary
  tryCatch({
    generate_resid_metric_summary(plot_df, summary_dir, "tissue_comparison",
                                   grouping_var = "tissue", cfg = cfg,
                                   stat_results = stat_results)
  }, error = function(e) log_warning(sprintf("Tissue comparison summary failed: %s", e$message)))

  # Per-timepoint clinical summaries
  for (tp in sort(unique(plot_df$timepoint))) {
    tryCatch({
      tp_data <- plot_df %>% dplyr::filter(timepoint == tp)
      generate_resid_metric_summary(tp_data, summary_dir,
                                     sprintf("clinical_T%d", tp),
                                     grouping_var = "status_3mo", cfg = cfg,
                                     stat_results = stat_results)
    }, error = function(e) NULL)
  }

  # Per-tissue clinical summaries
  for (tiss in unique(plot_df$tissue)) {
    tryCatch({
      tiss_data <- plot_df %>% dplyr::filter(tissue == tiss)
      generate_resid_metric_summary(tiss_data, summary_dir,
                                     sprintf("clinical_%s", tolower(tiss)),
                                     grouping_var = "status_3mo", cfg = cfg,
                                     stat_results = stat_results)
    }, error = function(e) NULL)
  }

  # Count total figures
  total_figures <- sum(sapply(figures, function(x) {
    if (is.list(x)) length(unlist(x)) else length(x)
  }))

  log_message(sprintf("Visualization complete: %d total figures generated", total_figures))
  log_message("All figures saved as individual plots (no patchwork)")

  figures
}


# ==============================================================================
# 1. CLINICAL OUTCOME FIGURES
# ==============================================================================

#' Generate individual clinical outcome figures for each metric
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_clinical_outcome_figures <- function(plot_df, stat_results, output_dir) {

  set.seed(VISUALIZATION_SEED)

  # Get comprehensive metric list
  all_metrics <- get_all_network_metrics()

  # Filter to available metrics in data
  available <- intersect(all_metrics, names(plot_df))

  log_message(sprintf("  Plotting %d metrics for clinical outcomes", length(available)))

  figures <- list()

  for (metric in available) {
    tryCatch({
      # ===========================================================================
      # Calculate patient-level summaries to handle repeated measures properly
      # ===========================================================================
      patient_summary <- plot_df %>%
        dplyr::group_by(sample_id, status_3mo) %>%
        dplyr::summarise(
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      # Extract mixed-effects p-value from pre-computed statistics
      mixed_p <- extract_stat_p(stat_results, metric, "clinical", p_field = "mixed_p_value")
      mixed_p_bh <- extract_stat_p(stat_results, metric, "clinical", p_field = "mixed_p_bh_across_metrics")

      # Pairwise comparisons with BH correction on patient means
      pairwise_results <- tryCatch({
        pw <- pairwise.wilcox.test(patient_summary$patient_mean, patient_summary$status_3mo,
                                   p.adjust.method = "BH")
        # Extract p-values into a data frame
        pw_df <- as.data.frame(as.table(pw$p.value)) %>%
          dplyr::filter(!is.na(Freq)) %>%
          dplyr::rename(group1 = Var1, group2 = Var2, p_adj = Freq) %>%
          dplyr::mutate(
            label = dplyr::case_when(
              p_adj < 0.001 ~ "***",
              p_adj < 0.01 ~ "**",
              p_adj < 0.05 ~ "*",
              p_adj < 0.1 ~ ".",
              TRUE ~ "ns"
            )
          )
        pw_df
      }, error = function(e) NULL)

      # Effect size on patient means
      reject_means <- patient_summary$patient_mean[patient_summary$status_3mo == "Reject"]
      stable_means <- patient_summary$patient_mean[patient_summary$status_3mo == "Stable"]
      d <- cohens_d(reject_means, stable_means)
      d_interp <- interpret_cohens_d(d)

      # ===========================================================================
      # PLOT 1: Patient-level summary plot with BH-corrected pairwise comparisons
      # ===========================================================================
      p_patient <- ggplot2::ggplot(patient_summary,
                                    ggplot2::aes(x = status_3mo, y = patient_mean, fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 2) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("%s by Clinical Outcome", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Mixed-model p = %.3f (BH-adj = %.3f) | Cohen's d = %.2f (%s)",
                             mixed_p %||% NA, mixed_p_bh %||% NA, d, d_interp),
          x = "Clinical Outcome (3 months)",
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add ALL BH-corrected pairwise comparisons (show all 3 regardless of significance)
      if (!is.null(pairwise_results) && nrow(pairwise_results) > 0 && requireNamespace("ggsignif", quietly = TRUE)) {
        y_max <- max(patient_summary$patient_mean, na.rm = TRUE)
        y_range <- diff(range(patient_summary$patient_mean, na.rm = TRUE))

        # Show ALL pairwise comparisons, not just significant ones
        for (i in seq_len(nrow(pairwise_results))) {
          p_patient <- p_patient + ggsignif::geom_signif(
            comparisons = list(c(as.character(pairwise_results$group1[i]),
                                 as.character(pairwise_results$group2[i]))),
            annotations = sprintf("p=%.3f %s", pairwise_results$p_adj[i], pairwise_results$label[i]),
            y_position = y_max + (i * 0.12 * y_range),
            textsize = 3.2, tip_length = 0.02
          )
        }
      }

      path_patient <- file.path(output_dir, sprintf("outcome_%s_patient_level.pdf", metric))
      save_plot(path_patient, p_patient, width = 8, height = 7)
      figures[[paste0(metric, "_patient_level")]] <- path_patient

      # ===========================================================================
      # PLOT 2: Tissue-stratified patient-level with pairwise comparisons per tissue
      # ===========================================================================
      patient_tissue_summary <- plot_df %>%
        dplyr::group_by(sample_id, status_3mo, tissue) %>%
        dplyr::summarise(
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      # Compute per-tissue KW omnibus p-values (patient-level means = one per patient)
      tissue_kw_omnibus <- sapply(c("Kidney", "PBMC"), function(tis) {
        tis_df <- patient_tissue_summary %>% dplyr::filter(tissue == tis)
        tryCatch({
          kruskal.test(patient_mean ~ status_3mo, data = tis_df)$p.value
        }, error = function(e) NA_real_)
      })
      tissue_omnibus_text <- paste(
        sapply(names(tissue_kw_omnibus), function(tis) {
          if (!is.na(tissue_kw_omnibus[tis])) {
            sprintf("%s KW p = %.3f", tis, tissue_kw_omnibus[tis])
          } else {
            sprintf("%s: insufficient data", tis)
          }
        }), collapse = " | "
      )

      # Build per-tissue BH-corrected comparison annotations
      tissue_comparison_text <- list()
      for (tis in c("PBMC", "Kidney")) {
        tis_df <- patient_tissue_summary %>% dplyr::filter(tissue == tis)
        if (nrow(tis_df) >= 10) {
          tis_pvals <- get_bh_corrected_pvalues(tis_df, "patient_mean", "status_3mo")
          tissue_comparison_text[[tis]] <- paste(
            sapply(seq_len(nrow(tis_pvals)), function(i) {
              sprintf("%s v %s: p=%s %s",
                      tis_pvals$group1[i], tis_pvals$group2[i],
                      formatC(tis_pvals$p_adj[i], format = "f", digits = 3),
                      tis_pvals$label[i])
            }), collapse = "\n"
          )
        }
      }

      p_tissue <- ggplot2::ggplot(patient_tissue_summary,
                                   ggplot2::aes(x = status_3mo, y = patient_mean, fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue, scales = "free_y") +
        ggplot2::labs(
          title = sprintf("%s by Outcome and Tissue",
                          gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Omnibus: %s | Pairwise: BH-corrected Wilcoxon", tissue_omnibus_text),
          x = "Clinical Outcome (3 months)",
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons per tissue using ggsignif
      # We create separate plots per tissue with add_bh_corrected_comparisons,
      # or annotate the faceted plot with per-tissue text
      for (tis in c("PBMC", "Kidney")) {
        tis_df <- patient_tissue_summary %>% dplyr::filter(tissue == tis)
        if (nrow(tis_df) >= 10) {
          tis_pvals <- get_bh_corrected_pvalues(tis_df, "patient_mean", "status_3mo")
          if (nrow(tis_pvals) > 0) {
            # Build annotation data frame for this tissue panel
            y_range <- diff(range(tis_df$patient_mean, na.rm = TRUE))
            y_max <- max(tis_df$patient_mean, na.rm = TRUE)

            annot_df <- data.frame(
              tissue = tis,
              x = 2,  # center of 3-level factor
              y = y_max + 0.05 * y_range,
              label = paste(
                sapply(seq_len(nrow(tis_pvals)), function(i) {
                  sprintf("%s vs %s: p=%s %s",
                          tis_pvals$group1[i], tis_pvals$group2[i],
                          formatC(tis_pvals$p_adj[i], format = "f", digits = 3),
                          tis_pvals$label[i])
                }), collapse = "\n"
              ),
              stringsAsFactors = FALSE
            )

            p_tissue <- p_tissue +
              ggplot2::geom_text(
                data = annot_df,
                ggplot2::aes(x = x, y = y, label = label),
                inherit.aes = FALSE,
                size = 2.8, hjust = 0.5, vjust = 0,
                lineheight = 1.1
              )
          }
        }
      }

      path_tissue <- file.path(output_dir, sprintf("outcome_%s_by_tissue.pdf", metric))
      save_plot(path_tissue, p_tissue, width = 12, height = 7)
      figures[[paste0(metric, "_by_tissue")]] <- path_tissue

    }, error = function(e) {
      log_warning(sprintf("Could not generate plot for %s: %s", metric, e$message))
    })
  }

  figures
}


# ==============================================================================
# 1B. OUTCOME FOREST PLOT (Cohen's d with CIs)
# ==============================================================================

#' Generate forest plot of effect sizes for outcome analysis
#'
#' Computes Cohen's d (Non-Stable vs Stable) with 95% CIs for all
#' residualized network metrics and displays as a ranked forest plot.
#'
#' @param plot_df Plotting dataframe with status_3mo and _resid metrics
#' @param output_dir Output directory
#' @param cfg Configuration list
#' @return List of figure paths
generate_outcome_forest_plot <- function(plot_df, output_dir, cfg) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  log_message("  Generating outcome forest plot (Non-Stable vs Stable)...")

  # Identify all residualized metrics available
  resid_cols <- grep("_resid$", names(plot_df), value = TRUE)
  resid_cols <- setdiff(resid_cols, c("log_n_nodes", "log_n_edges"))

  if (length(resid_cols) == 0) {
    log_warning("No residualized metrics found for forest plot")
    return(figures)
  }

  # Create binary outcome: Non-Stable vs Stable
  plot_df_binary <- plot_df %>%
    dplyr::mutate(
      outcome_binary = ifelse(status_3mo == "Stable", "Stable", "Non-Stable")
    )

  # Patient-level summaries for each metric
  forest_rows <- list()

  for (metric in resid_cols) {
    tryCatch({
      patient_summary <- plot_df_binary %>%
        dplyr::group_by(sample_id, outcome_binary) %>%
        dplyr::summarise(
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      stable_vals <- patient_summary$patient_mean[patient_summary$outcome_binary == "Stable"]
      non_stable_vals <- patient_summary$patient_mean[patient_summary$outcome_binary == "Non-Stable"]

      if (length(stable_vals) < 3 || length(non_stable_vals) < 3) next

      # Cohen's d with CI (Non-Stable minus Stable)
      d_result <- cohens_d_ci(non_stable_vals, stable_vals)

      # KW test on 3-group comparison for significance
      patient_3grp <- plot_df %>%
        dplyr::group_by(sample_id, status_3mo) %>%
        dplyr::summarise(
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      kw_p <- tryCatch({
        kruskal.test(patient_mean ~ status_3mo, data = patient_3grp)$p.value
      }, error = function(e) NA)

      # Clean metric name
      metric_clean <- gsub("_resid$", "", metric)
      metric_clean <- gsub("_", " ", metric_clean)

      forest_rows[[length(forest_rows) + 1]] <- data.frame(
        metric = metric,
        metric_clean = metric_clean,
        d = d_result$d,
        ci_lower = d_result$ci_lower,
        ci_upper = d_result$ci_upper,
        n_stable = d_result$n2,
        n_non_stable = d_result$n1,
        kw_p = kw_p,
        stringsAsFactors = FALSE
      )
    }, error = function(e) {
      log_warning(sprintf("Forest plot: skipping %s: %s", metric, e$message))
    })
  }

  if (length(forest_rows) == 0) {
    log_warning("No metrics with valid effect sizes for forest plot")
    return(figures)
  }

  forest_df <- dplyr::bind_rows(forest_rows) %>%
    dplyr::mutate(
      abs_d = abs(d),
      effect_size = interpret_cohens_d(d),
      direction = ifelse(d > 0, "Non-Stable > Stable", "Stable > Non-Stable"),
      sig_star = dplyr::case_when(
        is.na(kw_p) ~ "",
        kw_p < 0.001 ~ "***",
        kw_p < 0.01 ~ "**",
        kw_p < 0.05 ~ "*",
        kw_p < 0.1 ~ ".",
        TRUE ~ ""
      ),
      metric_label = paste0(metric_clean, " ", sig_star)
    ) %>%
    dplyr::arrange(d)

  # Order factor by effect size
  forest_df$metric_label <- factor(forest_df$metric_label,
                                    levels = forest_df$metric_label)

  # Direction colors
  dir_colors <- c("Non-Stable > Stable" = "#D55E00", "Stable > Non-Stable" = "#0072B2")

  p_forest <- ggplot2::ggplot(forest_df,
                               ggplot2::aes(x = metric_label, y = d,
                                            ymin = ci_lower, ymax = ci_upper,
                                            color = direction)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "gray40", linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = c(-0.2, 0.2), linetype = "dotted",
                         color = "gray60", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed",
                         color = "gray60", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = c(-0.8, 0.8), linetype = "dashed",
                         color = "gray40", linewidth = 0.4) +
    ggplot2::geom_pointrange(size = 0.6, fatten = 2.5) +
    ggplot2::coord_flip() +
    ggplot2::scale_color_manual(values = dir_colors, name = "Direction") +
    ggplot2::labs(
      title = "Effect Sizes: Non-Stable vs Stable (Residualized Metrics)",
      subtitle = "Cohen's d with 95% CI | Dashed lines at |d| = 0.2, 0.5, 0.8 | Stars = KW p-value",
      x = NULL,
      y = "Cohen's d (Non-Stable - Stable)"
    ) +
    theme_tcr() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 9),
      legend.position = "bottom"
    )

  path_forest <- file.path(output_dir, "outcome_forest_plot_effect_sizes.pdf")
  save_plot(path_forest, p_forest, width = 10, height = max(6, nrow(forest_df) * 0.35))
  figures$outcome_forest <- path_forest

  # Also save the effect size data
  write.csv(forest_df, file.path(output_dir, "outcome_forest_effect_sizes.csv"), row.names = FALSE)
  log_message(sprintf("  Forest plot saved with %d metrics", nrow(forest_df)))

  figures
}


# ==============================================================================
# 1B2. BASELINE PBMC EFFECT SIZE FOREST PLOT
# ==============================================================================

#' Generate forest plot of effect sizes for PBMC baseline (T0) samples
#'
#' Computes Cohen's d (Non-Stable vs Stable) with 95% CIs for all
#' residualized network metrics using only peripheral blood samples
#' at the pre-transplant timepoint (T0). Metrics are ranked by magnitude
#' with direction of effect indicated by color.
#'
#' @param plot_df Plotting dataframe with status_3mo, tissue, timepoint, and _resid metrics
#' @param output_dir Output directory
#' @param cfg Configuration list
#' @return List of figure paths
generate_baseline_pbmc_forest_plot <- function(plot_df, output_dir, cfg) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  log_message("  Generating baseline PBMC forest plot (Non-Stable vs Stable, T0 PBMC only)...")

  # Filter to PBMC at T0
  pbmc_t0 <- plot_df %>%
    dplyr::filter(tissue == "PBMC", timepoint == 0)

  if (nrow(pbmc_t0) < 10) {
    log_warning("  Insufficient PBMC T0 data for baseline forest plot")
    return(figures)
  }

  # Identify all residualized metrics available
  resid_cols <- grep("_resid$", names(pbmc_t0), value = TRUE)
  resid_cols <- setdiff(resid_cols, c("log_n_nodes", "log_n_edges"))

  if (length(resid_cols) == 0) {
    log_warning("No residualized metrics found for baseline PBMC forest plot")
    return(figures)
  }

  # Create binary outcome: Non-Stable vs Stable
  pbmc_t0_binary <- pbmc_t0 %>%
    dplyr::mutate(
      outcome_binary = ifelse(status_3mo == "Stable", "Stable", "Non-Stable")
    )

  forest_rows <- list()

  for (metric in resid_cols) {
    tryCatch({
      # At T0 PBMC, each patient has one observation — no patient-level averaging needed
      metric_df <- pbmc_t0_binary %>%
        dplyr::select(sample_id, outcome_binary, dplyr::all_of(metric)) %>%
        dplyr::filter(!is.na(.data[[metric]]))

      stable_vals <- metric_df[[metric]][metric_df$outcome_binary == "Stable"]
      non_stable_vals <- metric_df[[metric]][metric_df$outcome_binary == "Non-Stable"]

      if (length(stable_vals) < 3 || length(non_stable_vals) < 3) next

      # Cohen's d with CI (Non-Stable minus Stable)
      d_result <- cohens_d_ci(non_stable_vals, stable_vals)

      # Wilcoxon rank-sum test (two-group comparison at baseline)
      wilcox_p <- tryCatch({
        wilcox.test(non_stable_vals, stable_vals, exact = FALSE)$p.value
      }, error = function(e) NA)

      # Clean metric name
      metric_clean <- gsub("_resid$", "", metric)
      metric_clean <- gsub("_", " ", metric_clean)

      forest_rows[[length(forest_rows) + 1]] <- data.frame(
        metric = metric,
        metric_clean = metric_clean,
        d = d_result$d,
        ci_lower = d_result$ci_lower,
        ci_upper = d_result$ci_upper,
        n_stable = d_result$n2,
        n_non_stable = d_result$n1,
        wilcox_p = wilcox_p,
        stringsAsFactors = FALSE
      )
    }, error = function(e) {
      log_warning(sprintf("Baseline PBMC forest: skipping %s: %s", metric, e$message))
    })
  }

  if (length(forest_rows) == 0) {
    log_warning("No metrics with valid effect sizes for baseline PBMC forest plot")
    return(figures)
  }

  forest_df <- dplyr::bind_rows(forest_rows) %>%
    dplyr::mutate(
      # BH correction across all metrics tested
      p_adj = p.adjust(wilcox_p, method = "BH"),
      abs_d = abs(d),
      effect_size = interpret_cohens_d(d),
      direction = ifelse(d > 0, "Non-Stable > Stable", "Stable > Non-Stable"),
      sig_star = dplyr::case_when(
        is.na(p_adj) ~ "",
        p_adj < 0.001 ~ "***",
        p_adj < 0.01 ~ "**",
        p_adj < 0.05 ~ "*",
        p_adj < 0.1 ~ "\u2020",
        TRUE ~ ""
      ),
      metric_label = paste0(metric_clean, " ", sig_star)
    ) %>%
    dplyr::arrange(d)

  # Order factor by effect size
  forest_df$metric_label <- factor(forest_df$metric_label,
                                    levels = forest_df$metric_label)

  # Sample size annotation
  n_stable <- forest_df$n_stable[1]
  n_non_stable <- forest_df$n_non_stable[1]

  # Direction colors
  dir_colors <- c("Non-Stable > Stable" = "#D55E00", "Stable > Non-Stable" = "#0072B2")

  p_forest <- ggplot2::ggplot(forest_df,
                               ggplot2::aes(x = metric_label, y = d,
                                            ymin = ci_lower, ymax = ci_upper,
                                            color = direction)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "gray40", linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = c(-0.2, 0.2), linetype = "dotted",
                         color = "gray60", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed",
                         color = "gray60", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = c(-0.8, 0.8), linetype = "dashed",
                         color = "gray40", linewidth = 0.4) +
    ggplot2::geom_pointrange(size = 0.6, fatten = 2.5) +
    ggplot2::coord_flip() +
    ggplot2::scale_color_manual(values = dir_colors, name = "Direction") +
    ggplot2::labs(
      title = "Effect Sizes: Non-Stable vs Stable (PBMC, Pre-Transplant)",
      subtitle = sprintf(
        "Cohen's d with 95%% CI | n: Stable=%d, Non-Stable=%d | Dashed lines at |d| = 0.2, 0.5, 0.8 | BH-adjusted Wilcoxon",
        n_stable, n_non_stable
      ),
      x = NULL,
      y = "Cohen's d (Non-Stable \u2212 Stable)"
    ) +
    theme_tcr() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 9),
      legend.position = "bottom"
    )

  path_forest <- file.path(output_dir, "baseline_pbmc_forest_plot_effect_sizes.pdf")
  save_plot(path_forest, p_forest, width = 10, height = max(6, nrow(forest_df) * 0.35))
  figures$baseline_pbmc_forest <- path_forest

  # Save the effect size data
  write.csv(forest_df, file.path(output_dir, "baseline_pbmc_forest_effect_sizes.csv"), row.names = FALSE)
  log_message(sprintf("  Baseline PBMC forest plot saved with %d metrics (Stable=%d, Non-Stable=%d)",
                       nrow(forest_df), n_stable, n_non_stable))

  figures
}


# ==============================================================================
# 1C. OUTCOME TISSUE-STRATIFIED PANEL
# ==============================================================================

#' Generate tissue-stratified outcome panels for top metrics
#'
#' Creates violin + boxplot + jitter panels for the top 2-3 metrics by
#' effect size, faceted by tissue (PBMC vs Kidney), with all pairwise
#' BH-corrected comparisons per tissue.
#'
#' @param plot_df Plotting dataframe
#' @param output_dir Output directory
#' @param cfg Configuration list
#' @return List of figure paths
generate_outcome_tissue_panel <- function(plot_df, output_dir, cfg) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  log_message("  Generating tissue-stratified outcome panels...")

  # Load pre-computed summary to identify top metrics
  summary_path <- file.path(dirname(output_dir), "metric_summaries",
                             "resid_metrics_summary_clinical_outcome.csv")
  if (!file.exists(summary_path)) {
    # Fall back to computing top metrics on the fly
    log_message("  Summary CSV not found, computing top metrics...")
    resid_cols <- grep("_resid$", names(plot_df), value = TRUE)
    resid_cols <- setdiff(resid_cols, c("log_n_nodes", "log_n_edges"))

    effect_sizes <- sapply(resid_cols, function(m) {
      tryCatch({
        ps <- plot_df %>%
          dplyr::group_by(sample_id, status_3mo) %>%
          dplyr::summarise(pm = mean(.data[[m]], na.rm = TRUE), .groups = "drop") %>%
          dplyr::filter(!is.na(pm))
        r <- ps$pm[ps$status_3mo == "Reject"]
        s <- ps$pm[ps$status_3mo == "Stable"]
        abs(cohens_d(r, s))
      }, error = function(e) 0)
    })

    top_metrics <- names(sort(effect_sizes, decreasing = TRUE))[1:3]
  } else {
    summary_df <- utils::read.csv(summary_path, stringsAsFactors = FALSE)
    # Sort by mixed-effects p-value (or kw_p for legacy CSVs)
    sort_col <- if ("mixed_effects_p" %in% names(summary_df)) "mixed_effects_p" else "kw_p"
    top_metrics <- summary_df %>%
      dplyr::arrange(.data[[sort_col]]) %>%
      dplyr::slice_head(n = 3) %>%
      dplyr::pull(metric)
  }

  # Filter to metrics that exist in data
  top_metrics <- intersect(top_metrics, names(plot_df))
  if (length(top_metrics) == 0) {
    log_warning("No top metrics available for tissue-stratified panel")
    return(figures)
  }

  log_message(sprintf("  Top metrics for tissue panel: %s", paste(top_metrics, collapse = ", ")))

  # Create individual panels
  panel_plots <- list()

  for (metric in top_metrics) {
    tryCatch({
      # Patient-tissue level summary
      patient_tissue <- plot_df %>%
        dplyr::group_by(sample_id, status_3mo, tissue) %>%
        dplyr::summarise(
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      # Clean metric name for labels
      metric_clean <- gsub("_resid$", "", metric)
      metric_label <- gsub("_", " ", tools::toTitleCase(metric_clean))

      # Build faceted violin plot
      p <- ggplot2::ggplot(patient_tissue,
                            ggplot2::aes(x = status_3mo, y = patient_mean, fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE, scale = "width") +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue, scales = "free_y") +
        ggplot2::labs(
          title = metric_label,
          x = "Outcome",
          y = metric_label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none",
                        plot.title = ggplot2::element_text(size = 11, face = "bold"))

      # Add BH-corrected pairwise comparisons per tissue
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        for (tis in c("PBMC", "Kidney")) {
          tis_df <- patient_tissue %>% dplyr::filter(tissue == tis)
          if (nrow(tis_df) >= 10) {
            pvals_tis <- tryCatch({
              get_bh_corrected_pvalues(tis_df, "patient_mean", "status_3mo")
            }, error = function(e) NULL)

            if (!is.null(pvals_tis) && nrow(pvals_tis) > 0) {
              y_max_tis <- max(tis_df$patient_mean, na.rm = TRUE)
              y_range_tis <- diff(range(tis_df$patient_mean, na.rm = TRUE))

              for (j in seq_len(nrow(pvals_tis))) {
                p <- p + ggsignif::geom_signif(
                  data = patient_tissue %>% dplyr::filter(tissue == tis),
                  comparisons = list(c(pvals_tis$group1[j], pvals_tis$group2[j])),
                  annotations = sprintf("p=%.3f %s", pvals_tis$p_adj[j], pvals_tis$label[j]),
                  y_position = y_max_tis + (j * 0.12 * y_range_tis),
                  textsize = 2.8, tip_length = 0.02
                )
              }
            }
          }
        }
      }

      panel_plots[[metric]] <- p

    }, error = function(e) {
      log_warning(sprintf("Tissue panel: skipping %s: %s", metric, e$message))
    })
  }

  if (length(panel_plots) == 0) {
    log_warning("No panels generated for tissue-stratified view")
    return(figures)
  }

  # Compose panels with patchwork
  if (requireNamespace("patchwork", quietly = TRUE)) {
    composed <- patchwork::wrap_plots(panel_plots, ncol = length(panel_plots)) +
      patchwork::plot_annotation(
        title = "Top Outcome-Associated Metrics by Tissue",
        subtitle = "Size-corrected metrics | BH-corrected pairwise Wilcoxon tests",
        theme = ggplot2::theme(
          plot.title = ggplot2::element_text(size = 14, face = "bold"),
          plot.subtitle = ggplot2::element_text(size = 10, color = "gray40")
        )
      )

    path_composed <- file.path(output_dir, "outcome_tissue_stratified_top_metrics.pdf")
    save_plot(path_composed, composed, width = 6 * length(panel_plots), height = 7)
    figures$tissue_panel_composed <- path_composed
  }

  # Also save individual panels
  for (metric in names(panel_plots)) {
    path_ind <- file.path(output_dir, sprintf("outcome_tissue_%s.pdf", metric))
    save_plot(path_ind, panel_plots[[metric]], width = 12, height = 7)
    figures[[paste0("tissue_", metric)]] <- path_ind
  }

  log_message(sprintf("  Tissue-stratified panels saved for %d metrics", length(panel_plots)))
  figures
}


# ==============================================================================
# 2. TEMPORAL FIGURES
# ==============================================================================

#' Generate individual temporal trajectory figures
#'
#' Creates temporal trajectory visualizations including:
#' - Overall (pooled) trajectories
#' - Tissue-faceted trajectories
#' - Tissue-specific trajectories with separate p-values
#' - Smoothed (LOESS) trajectories
#' - Timepoint boxplots
#' - Slope analysis
#' - Summary comparison figure showing tissue-specific dynamics
#'
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_temporal_figures_single <- function(plot_df, stat_results, output_dir) {

  set.seed(VISUALIZATION_SEED)

  # Use comprehensive metric list
  all_metrics <- get_all_network_metrics()
  available <- intersect(all_metrics, names(plot_df))

  log_message(sprintf("  Plotting %d metrics for temporal analysis", length(available)))

  figures <- list()

  # Create subdirectories for tissue-specific analyses
  tissue_dirs <- list(
    pbmc = file.path(output_dir, "PBMC_specific"),
    kidney = file.path(output_dir, "Kidney_specific"),
    comparison = file.path(output_dir, "tissue_comparison")
  )
  for (d in tissue_dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  for (metric in available) {
    tryCatch({
      # =========================================================================
      # GET P-VALUES (pooled and tissue-specific)
      # =========================================================================
      int_p_pooled <- get_temporal_pvalue(stat_results, metric, "pooled")
      int_p_pbmc <- get_temporal_pvalue(stat_results, metric, "PBMC")
      int_p_kidney <- get_temporal_pvalue(stat_results, metric, "Kidney")
      p_tissue_diff <- get_temporal_pvalue(stat_results, metric, "tissue_diff")

      # =========================================================================
      # PLOT 1: Overall trajectories (pooled)
      # =========================================================================
      p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = timepoint, y = .data[[metric]],
                                                   color = status_3mo, group = sample_id)) +
        ggplot2::geom_line(alpha = 0.25, linewidth = 0.5) +
        ggplot2::geom_point(alpha = 0.4, size = 1.5) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                              geom = "line", linewidth = 2) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                              fun.data = safe_mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("Temporal Trajectories: %s", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = if (!is.na(int_p_pooled)) sprintf("Time × Outcome interaction p = %.4f (pooled across tissues)", int_p_pooled)
                     else "Individual trajectories with group means (± SE)",
          x = "Months Post-Transplant",
          y = gsub("_", " ", metric),
          color = "Outcome"
        ) +
        theme_tcr()

      path_overall <- file.path(output_dir, sprintf("temporal_%s.pdf", metric))
      save_plot(path_overall, p, width = 10, height = 6)
      figures[[paste0("trajectory_", metric)]] <- path_overall

      # =========================================================================
      # PLOT 2: Tissue-faceted with separate p-values
      # =========================================================================
      # Create facet labels with tissue-specific p-values
      facet_labels <- c(
        PBMC = sprintf("PBMC (interaction p = %.4f)", int_p_pbmc %||% NA),
        Kidney = sprintf("Kidney (interaction p = %.4f)", int_p_kidney %||% NA)
      )

      p_tissue <- ggplot2::ggplot(plot_df, ggplot2::aes(x = timepoint, y = .data[[metric]],
                                                         color = status_3mo, group = sample_id)) +
        ggplot2::geom_line(alpha = 0.25, linewidth = 0.5) +
        ggplot2::geom_point(alpha = 0.4, size = 1.5) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                              geom = "line", linewidth = 2) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                              fun.data = safe_mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue, labeller = ggplot2::labeller(tissue = facet_labels)) +
        ggplot2::labs(
          title = sprintf("Temporal Trajectories by Tissue: %s", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Tissue trajectory difference (3-way interaction): p = %.4f",
                            p_tissue_diff %||% NA),
          x = "Months Post-Transplant",
          y = gsub("_", " ", metric),
          color = "Outcome"
        ) +
        theme_tcr()

      path_tissue <- file.path(output_dir, sprintf("temporal_%s_by_tissue.pdf", metric))
      save_plot(path_tissue, p_tissue, width = 14, height = 6)
      figures[[paste0("trajectory_", metric, "_tissue")]] <- path_tissue

      # =========================================================================
      # PLOT 3 & 4: TISSUE-SPECIFIC individual plots (PBMC and Kidney separately)
      # =========================================================================
      for (tissue_type in c("PBMC", "Kidney")) {
        tissue_df <- plot_df %>% dplyr::filter(tissue == tissue_type)
        tissue_p <- if (tissue_type == "PBMC") int_p_pbmc else int_p_kidney
        tissue_dir <- if (tissue_type == "PBMC") tissue_dirs$pbmc else tissue_dirs$kidney

        if (nrow(tissue_df) >= 20) {
          sig_marker <- if (!is.na(tissue_p) && tissue_p < 0.05) " *" else ""

          p_tissue_only <- ggplot2::ggplot(tissue_df, ggplot2::aes(x = timepoint, y = .data[[metric]],
                                                                     color = status_3mo, group = sample_id)) +
            ggplot2::geom_line(alpha = 0.3, linewidth = 0.5) +
            ggplot2::geom_point(alpha = 0.5, size = 2) +
            ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                                  geom = "line", linewidth = 2.5) +
            ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                                  fun.data = safe_mean_se, geom = "ribbon", alpha = 0.2, color = NA) +
            ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
            ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
            ggplot2::labs(
              title = sprintf("%s Temporal Trajectories: %s", tissue_type,
                             gsub("_", " ", tools::toTitleCase(metric))),
              subtitle = sprintf("Time × Outcome interaction p = %.4f%s | n = %d patients",
                               tissue_p %||% NA, sig_marker, length(unique(tissue_df$sample_id))),
              x = "Months Post-Transplant",
              y = gsub("_", " ", metric),
              color = "Outcome"
            ) +
            theme_tcr()

          path_tissue_only <- file.path(tissue_dir, sprintf("temporal_%s_%s.pdf", tolower(tissue_type), metric))
          save_plot(path_tissue_only, p_tissue_only, width = 10, height = 6)
          figures[[paste0("trajectory_", metric, "_", tolower(tissue_type), "_only")]] <- path_tissue_only
        }
      }

      # =========================================================================
      # PLOT 5: Smoothed trajectories (LOESS) by tissue
      # =========================================================================
      p_smooth <- ggplot2::ggplot(plot_df, ggplot2::aes(x = timepoint, y = .data[[metric]],
                                                         color = status_3mo)) +
        ggplot2::geom_line(ggplot2::aes(group = sample_id), alpha = 0.15) +
        ggplot2::geom_smooth(ggplot2::aes(group = status_3mo), method = "loess",
                             formula = y ~ x, se = TRUE, linewidth = 1.5) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s: Smoothed Trajectories", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("LOESS smoothing | PBMC p=%.4f, Kidney p=%.4f",
                            int_p_pbmc %||% NA, int_p_kidney %||% NA),
          x = "Months Post-Transplant",
          y = gsub("_", " ", metric),
          color = "Outcome"
        ) +
        theme_tcr()

    }, error = function(e) {
      log_warning(sprintf("Temporal plot for %s failed: %s", metric, e$message))
    })
  }

  # =========================================================================
  # TISSUE-SPECIFIC SLOPE ANALYSIS
  # =========================================================================
  figures <- c(figures, generate_temporal_slope_analysis(plot_df, output_dir, tissue_dirs))

  # =========================================================================
  # TISSUE COMPARISON SUMMARY FIGURE
  # =========================================================================
  figures$tissue_temporal_summary <- generate_tissue_temporal_summary(
    plot_df, stat_results, tissue_dirs$comparison
  )

  figures
}

#' Helper to extract temporal p-values from stat_results
#' @keywords internal
get_temporal_pvalue <- function(stat_results, metric, type = "pooled") {
  if (is.null(stat_results) || is.null(stat_results$temporal)) return(NA)

  tryCatch({
    if (type == "pooled") {
      if (!is.null(stat_results$temporal$pooled[[metric]]$p_interaction)) {
        return(stat_results$temporal$pooled[[metric]]$p_interaction)
      } else if (!is.null(stat_results$temporal[[metric]]$p_interaction)) {
        # Backward compatibility
        return(stat_results$temporal[[metric]]$p_interaction)
      }
    } else if (type == "PBMC") {
      return(stat_results$temporal$tissue_specific$PBMC[[metric]]$p_interaction)
    } else if (type == "Kidney") {
      return(stat_results$temporal$tissue_specific$Kidney[[metric]]$p_interaction)
    } else if (type == "tissue_diff") {
      return(stat_results$temporal$tissue_comparison[[metric]]$p_three_way_interaction)
    }
    NA
  }, error = function(e) NA)
}

#' Generate temporal slope analysis figures
#' @keywords internal
generate_temporal_slope_analysis <- function(plot_df, output_dir, tissue_dirs) {

  figures <- list()

  tryCatch({
    # Calculate slopes per patient per tissue
    slope_df <- plot_df %>%
      dplyr::group_by(sample_id, tissue, status_3mo) %>%
      dplyr::filter(dplyr::n() >= 2) %>%
      dplyr::summarise(
        modularity_slope = coef(lm(modularity ~ timepoint))[2],
        density_slope = coef(lm(density ~ timepoint))[2],
        .groups = "drop"
      )

    if (nrow(slope_df) > 10) {

      # Tissue-specific slope tests
      for (tissue_type in c("PBMC", "Kidney")) {
        tissue_slopes <- slope_df %>% dplyr::filter(tissue == tissue_type)
        if (nrow(tissue_slopes) >= 10) {
          kw_p_tissue <- kruskal.test(modularity_slope ~ status_3mo, tissue_slopes)$p.value

          p_tissue <- ggplot2::ggplot(tissue_slopes,
                                       ggplot2::aes(x = status_3mo, y = modularity_slope, fill = status_3mo)) +
            ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
            ggplot2::geom_violin(alpha = 0.7) +
            ggplot2::geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.15, alpha = 0.6, size = 2) +
            ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
            ggplot2::labs(
              title = sprintf("%s: Modularity Trajectory Slopes", tissue_type),
              subtitle = sprintf("Kruskal-Wallis p = %.4f | n = %d patients",
                               kw_p_tissue, length(unique(tissue_slopes$sample_id))),
              x = "Clinical Outcome",
              y = "Modularity Slope (per month)"
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none")

          # Add BH-corrected pairwise comparisons
          if (requireNamespace("ggsignif", quietly = TRUE)) {
            signif_layers <- add_bh_corrected_comparisons(
              tissue_slopes, "modularity_slope", "status_3mo",
              comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
            )
            if (!is.null(signif_layers)) {
              for (layer in signif_layers) p_tissue <- p_tissue + layer
            }
          }

          tissue_dir <- if (tissue_type == "PBMC") tissue_dirs$pbmc else tissue_dirs$kidney
          path <- file.path(tissue_dir, sprintf("trajectory_slopes_modularity_%s.pdf", tolower(tissue_type)))
          save_plot(path, p_tissue, width = 8, height = 7)
          figures[[paste0("slopes_modularity_", tolower(tissue_type))]] <- path
        }
      }
    }
  }, error = function(e) {
    log_warning(sprintf("Slope analysis failed: %s", e$message))
  })

  figures
}

#' Generate tissue temporal summary comparison figure
#' @keywords internal
generate_tissue_temporal_summary <- function(plot_df, stat_results, output_dir) {

  tryCatch({
    # Use residual-corrected metrics for trajectory comparison
    resid_metrics <- grep("_resid$", names(plot_df), value = TRUE)
    if (length(resid_metrics) >= 3) {
      available_metrics <- resid_metrics
    } else {
      # Fallback to raw metrics
      key_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac")
      available_metrics <- intersect(key_metrics, names(plot_df))
    }

    if (length(available_metrics) == 0) return(NULL)

    # Calculate mean trajectories per tissue x outcome x timepoint
    trajectory_summary <- plot_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(tissue, status_3mo, timepoint) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(available_metrics),
                      list(mean = ~mean(., na.rm = TRUE),
                           se = ~sd(., na.rm = TRUE)/sqrt(dplyr::n()))),
        n = dplyr::n(),
        .groups = "drop"
      )

    # Create comparison plot for each metric
    for (metric in available_metrics) {
      mean_col <- paste0(metric, "_mean")
      se_col <- paste0(metric, "_se")

      # Get tissue-specific p-values
      p_pbmc <- get_temporal_pvalue(stat_results, metric, "PBMC")
      p_kidney <- get_temporal_pvalue(stat_results, metric, "Kidney")
      p_diff <- get_temporal_pvalue(stat_results, metric, "tissue_diff")

      p_compare <- ggplot2::ggplot(trajectory_summary,
                                    ggplot2::aes(x = timepoint, y = .data[[mean_col]],
                                                 color = status_3mo, linetype = tissue)) +
        ggplot2::geom_line(linewidth = 1.2) +
        ggplot2::geom_point(size = 3) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = .data[[mean_col]] - .data[[se_col]],
                       ymax = .data[[mean_col]] + .data[[se_col]]),
          width = 0.3, linewidth = 0.8
        ) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::scale_linetype_manual(values = c("PBMC" = "solid", "Kidney" = "dashed")) +
        ggplot2::labs(
          title = sprintf("Tissue Comparison: %s Trajectories",
                         gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("PBMC p=%.4f | Kidney p=%.4f | Tissue diff p=%.4f",
                            p_pbmc %||% NA, p_kidney %||% NA, p_diff %||% NA),
          x = "Months Post-Transplant",
          y = sprintf("Mean %s (± SE)", gsub("_", " ", metric)),
          color = "Outcome",
          linetype = "Tissue"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(output_dir, sprintf("tissue_trajectory_comparison_%s.pdf", metric))
      save_plot(path, p_compare, width = 10, height = 7)
    }

    # Create a multi-metric summary comparing PBMC vs Kidney effect sizes
    # Filter to residual-corrected metrics only
    if (!is.null(stat_results$temporal$summary) && nrow(stat_results$temporal$summary) > 0) {
      summary_df <- stat_results$temporal$summary %>%
        dplyr::filter(grepl("_resid$", metric)) %>%
        dplyr::select(metric, pbmc_p_interaction, kidney_p_interaction, p_tissue_diff) %>%
        dplyr::filter(!is.na(pbmc_p_interaction) | !is.na(kidney_p_interaction))

      if (nrow(summary_df) == 0) {
        log_warning("No residual metrics found for tissue temporal p-value comparison")
        return(NULL)
      }

      summary_df <- summary_df %>%
        tidyr::pivot_longer(
          cols = c(pbmc_p_interaction, kidney_p_interaction),
          names_to = "tissue",
          values_to = "p_value"
        ) %>%
        dplyr::mutate(
          tissue = ifelse(grepl("pbmc", tissue), "PBMC", "Kidney"),
          neg_log_p = -log10(p_value + 1e-10),
          metric_label = gsub("_resid$", "", metric),
          metric_label = gsub("_", " ", tools::toTitleCase(metric_label))
        )

      is_resid_only <- all(grepl("_resid$", unique(
        stat_results$temporal$summary %>%
          dplyr::filter(grepl("_resid$", metric)) %>%
          dplyr::pull(metric)
      )))

      p_summary <- ggplot2::ggplot(summary_df,
                                    ggplot2::aes(x = reorder(metric_label, neg_log_p),
                                                 y = neg_log_p, fill = tissue)) +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), alpha = 0.8, width = 0.7) +
        ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
        ggplot2::labs(
          title = "Tissue-Specific Temporal Interactions (Residual-Corrected)",
          subtitle = "Time × outcome interaction p-values | Size-corrected network metrics only",
          x = "Network Metric",
          y = "-log10(p-value)",
          fill = "Tissue"
        ) +
        ggplot2::annotate("text", x = Inf, y = -log10(0.05), label = "p = 0.05",
                          hjust = -0.1, vjust = -0.5, color = "red", size = 3.5) +
        theme_tcr()

      path_summary <- file.path(output_dir, "tissue_temporal_pvalue_comparison.pdf")
      save_plot(path_summary, p_summary, width = 10, height = 8)

      return(path_summary)
    }

    file.path(output_dir, sprintf("tissue_trajectory_comparison_%s.pdf", available_metrics[1]))

  }, error = function(e) {
    log_warning(sprintf("Tissue temporal summary failed: %s", e$message))
    NULL
  })
}


# ==============================================================================
# 3. TISSUE COMPARISON FIGURES
# ==============================================================================

#' Generate individual tissue comparison figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_tissue_figures_single <- function(plot_df, stat_results, output_dir) {

  set.seed(VISUALIZATION_SEED)

  # Use comprehensive metric list
  all_metrics <- get_all_network_metrics()
  available <- intersect(all_metrics, names(plot_df))

  log_message(sprintf("  Plotting %d metrics for tissue comparison", length(available)))

  figures <- list()

  # Individual tissue comparison for each metric (PATIENT-LEVEL)
  for (metric in available) {
    tryCatch({
      # Calculate patient-level summaries per tissue
      patient_tissue <- plot_df %>%
        dplyr::group_by(sample_id, tissue) %>%
        dplyr::summarise(
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      pbmc_means <- patient_tissue$patient_mean[patient_tissue$tissue == "PBMC"]
      kidney_means <- patient_tissue$patient_mean[patient_tissue$tissue == "Kidney"]

      # Use pre-computed paired p-value from statistics module
      paired_p <- extract_stat_p(stat_results, metric, "tissue", p_field = "paired_p_value")

      # Paired data for visualization lines
      paired_df <- patient_tissue %>%
        tidyr::pivot_wider(id_cols = sample_id, names_from = tissue, values_from = patient_mean) %>%
        dplyr::filter(!is.na(PBMC), !is.na(Kidney))

      # Fallback: compute paired test if stat_results unavailable
      if (is.na(paired_p) && nrow(paired_df) >= 5) {
        paired_p <- tryCatch(wilcox.test(paired_df$PBMC, paired_df$Kidney, paired = TRUE)$p.value, error = function(e) NA)
      }

      # Also get unpaired reference from stat_results
      unpaired_p <- extract_stat_p(stat_results, metric, "tissue", p_field = "unpaired_p_value")
      if (is.na(unpaired_p)) {
        unpaired_p <- tryCatch(wilcox.test(pbmc_means, kidney_means)$p.value, error = function(e) NA)
      }
      d <- cohens_d(pbmc_means, kidney_means)
      d_interp <- interpret_cohens_d(d)

      p <- ggplot2::ggplot(patient_tissue, ggplot2::aes(x = tissue, y = patient_mean, fill = tissue)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 2) +
        ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
        ggplot2::labs(
          title = sprintf("%s: PBMC vs Kidney", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Paired p = %.3f | Unpaired p = %.3f | d = %.2f (%s)",
                            paired_p %||% NA, unpaired_p %||% NA, d, d_interp),
          x = "Tissue",
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add paired lines for patients with both tissues
      if (nrow(paired_df) >= 3) {
        paired_long <- paired_df %>%
          tidyr::pivot_longer(cols = c(PBMC, Kidney), names_to = "tissue", values_to = "patient_mean")
        p <- p + ggplot2::geom_line(data = paired_long,
                                     ggplot2::aes(group = sample_id),
                                     alpha = 0.2, color = "gray40")
      }

      path <- file.path(output_dir, sprintf("tissue_comparison_%s.pdf", metric))
      save_plot(path, p, width = 8, height = 6)
      figures[[paste0("tissue_", metric)]] <- path

    }, error = function(e) {
      log_warning(sprintf("Tissue plot for %s failed: %s", metric, e$message))
    })
  }

  # Tissue x Outcome interaction for each metric
  for (metric in available) {
    tryCatch({
      summary_df <- plot_df %>%
        dplyr::group_by(tissue, status_3mo) %>%
        dplyr::summarise(
          mean_val = mean(.data[[metric]], na.rm = TRUE),
          se_val = sd(.data[[metric]], na.rm = TRUE) / sqrt(dplyr::n()),
          n = dplyr::n(),
          .groups = "drop"
        )

      p <- ggplot2::ggplot(summary_df, ggplot2::aes(x = tissue, y = mean_val, fill = status_3mo)) +
        ggplot2::geom_bar(stat = "identity", position = position_dodge(0.9), alpha = 0.8) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                               position = position_dodge(0.9), width = 0.25) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("%s: Tissue x Outcome Interaction", gsub("_", " ", tools::toTitleCase(metric))),
          x = "Tissue",
          y = sprintf("Mean %s (± SE)", gsub("_", " ", metric)),
          fill = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, sprintf("tissue_outcome_interaction_%s.pdf", metric))
      save_plot(path, p, width = 9, height = 6)
      figures[[paste0("interaction_", metric)]] <- path

    }, error = function(e) NULL)
  }

  # Within-tissue outcome comparisons
  for (tiss in c("PBMC", "Kidney")) {
    tissue_df <- plot_df %>% dplyr::filter(tissue == tiss)

    for (metric in available[1:min(4, length(available))]) {
      tryCatch({
        # Use pre-computed tissue-stratified mixed-model p-value
        mixed_p <- extract_stat_p(stat_results, metric, "clinical",
                                   tissue = tiss, p_field = "p_value")
        # Fallback: compute mixed model inline
        if (is.na(mixed_p)) {
          mixed_p <- compute_mixed_p(tissue_df, metric, "status_3mo",
                                      covariates = c("timepoint", "log_n_nodes"))
        }

        p <- ggplot2::ggplot(tissue_df, ggplot2::aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.3) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::labs(
            title = sprintf("%s: %s Only", tiss, gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("Mixed-model p = %.4f", mixed_p %||% NA),
            x = "Clinical Outcome",
            y = gsub("_", " ", metric)
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        # Add BH-corrected pairwise comparisons
        if (requireNamespace("ggsignif", quietly = TRUE)) {
          signif_layers <- add_bh_corrected_comparisons(
            tissue_df, metric, "status_3mo",
            comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
          )
          if (!is.null(signif_layers)) {
            for (layer in signif_layers) p <- p + layer
          }
        }

        path <- file.path(output_dir, sprintf("%s_%s_by_outcome.pdf", tolower(tiss), metric))
        save_plot(path, p, width = 8, height = 7)
        figures[[paste0(tolower(tiss), "_", metric)]] <- path

      }, error = function(e) NULL)
    }
  }

  figures
}


# ==============================================================================
# 4. DRTC FIGURES
# ==============================================================================

#' Generate individual DRTC analysis figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_drtc_figures_single <- function(plot_df, stat_results, output_dir, cfg = NULL) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()
  drtc_cols <- grep("DRTC", names(plot_df), value = TRUE)

  if (length(drtc_cols) == 0) {
    log_message("  No DRTC data available")
    return(figures)
  }

  all_fraction_cols <- grep("fraction", drtc_cols, value = TRUE)
  cd4_cols <- grep("CD4", drtc_cols, value = TRUE)
  cd8_cols <- grep("CD8", drtc_cols, value = TRUE)

  # 1. DRTC fractions by outcome
  for (drtc_col in all_fraction_cols) {
    tryCatch({
      valid_data <- plot_df %>% dplyr::filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo))
      if (nrow(valid_data) < 20) next

      mixed_p <- compute_mixed_p(valid_data, drtc_col, "status_3mo")

      reject_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Reject"]
      stable_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Stable"]
      d <- cohens_d(reject_vals, stable_vals)
      d_interp <- interpret_cohens_d(d)

      p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("%s by Clinical Outcome", gsub("_", " ", drtc_col)),
          subtitle = sprintf("Mixed-model p = %.4f | Cohen's d = %.2f (%s)", mixed_p, d, d_interp),
          x = "Clinical Outcome",
          y = "Fraction"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        signif_layers <- add_bh_corrected_comparisons(
          valid_data, drtc_col, "status_3mo",
          comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) p <- p + layer
        }
      }

      path <- file.path(output_dir, sprintf("%s_by_outcome.pdf", drtc_col))
      save_plot(path, p, width = 8, height = 7)
      figures[[drtc_col]] <- path

      # Tissue-faceted version (without pairwise brackets for clarity)
      p_tissue <- ggplot2::ggplot(valid_data, ggplot2::aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s by Clinical Outcome", gsub("_", " ", drtc_col)),
          subtitle = sprintf("Mixed-model p = %.4f | Cohen's d = %.2f (%s)", mixed_p, d, d_interp),
          x = "Clinical Outcome",
          y = "Fraction"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")
      path_tissue <- file.path(output_dir, sprintf("%s_by_outcome_tissue.pdf", drtc_col))
      save_plot(path_tissue, p_tissue, width = 12, height = 6)
      figures[[paste0(drtc_col, "_tissue")]] <- path_tissue

    }, error = function(e) {
      log_warning(sprintf("DRTC plot for %s failed: %s", drtc_col, e$message))
    })
  }

  # 2. CD4 vs CD8 comparison
  if (length(cd4_cols) > 0 && length(cd8_cols) > 0) {
    cd4_frac <- grep("fraction", cd4_cols, value = TRUE)[1]
    cd8_frac <- grep("fraction", cd8_cols, value = TRUE)[1]

    if (!is.na(cd4_frac) && !is.na(cd8_frac)) {
      tryCatch({
        compare_df <- plot_df %>%
          dplyr::filter(!is.na(.data[[cd4_frac]]), !is.na(.data[[cd8_frac]])) %>%
          tidyr::pivot_longer(
            cols = c(dplyr::all_of(cd4_frac), dplyr::all_of(cd8_frac)),
            names_to = "cell_type",
            values_to = "drtc_fraction"
          ) %>%
          dplyr::mutate(cell_type = ifelse(grepl("CD4", cell_type), "CD4", "CD8"))

        wt <- wilcox.test(drtc_fraction ~ cell_type, data = compare_df)

        p <- ggplot2::ggplot(compare_df, ggplot2::aes(x = cell_type, y = drtc_fraction, fill = cell_type)) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
          ggplot2::scale_fill_manual(values = tryCatch(get_colors("drtc", cfg),
                                                       error = function(e) c(CD4 = "#e41a1c", CD8 = "#377eb8"))) +
          ggplot2::facet_grid(tissue ~ status_3mo) +
          ggplot2::labs(
            title = "CD4 vs CD8 DRTC Fractions",
            subtitle = sprintf("Overall Wilcoxon p = %.4f", wt$p.value),
            x = "T Cell Subset",
            y = "DRTC Fraction"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(output_dir, "cd4_vs_cd8_drtc_comparison.pdf")
        save_plot(path, p, width = 12, height = 8)
        figures$cd4_cd8_comparison <- path

        # CD4/CD8 ratio
        ratio_df <- plot_df %>%
          dplyr::filter(!is.na(.data[[cd4_frac]]), !is.na(.data[[cd8_frac]]),
                        .data[[cd8_frac]] > 0, .data[[cd4_frac]] > 0) %>%
          dplyr::mutate(cd4_cd8_ratio = .data[[cd4_frac]] / .data[[cd8_frac]])

        if (nrow(ratio_df) > 20) {
          mixed_p_ratio <- compute_mixed_p(ratio_df, "cd4_cd8_ratio", "status_3mo")

          p <- ggplot2::ggplot(ratio_df, ggplot2::aes(x = status_3mo, y = cd4_cd8_ratio, fill = status_3mo)) +
            ggplot2::geom_violin(alpha = 0.7) +
            ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.1, alpha = 0.4) +
            ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
            ggplot2::scale_y_log10() +
            ggplot2::facet_wrap(~tissue) +
            ggplot2::labs(
              title = "CD4/CD8 DRTC Ratio by Clinical Outcome",
              subtitle = sprintf("Mixed-model p = %.4f", mixed_p_ratio),
              x = "Clinical Outcome",
              y = "CD4/CD8 DRTC Ratio (log scale)"
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none")

          path <- file.path(output_dir, "cd4_cd8_drtc_ratio.pdf")
          save_plot(path, p, width = 10, height = 6)
          figures$cd4_cd8_ratio <- path
        }
      }, error = function(e) {
        log_warning(sprintf("CD4/CD8 comparison failed: %s", e$message))
      })
    }
  }

  # 3. DRTC temporal dynamics
  for (drtc_col in all_fraction_cols) {
    tryCatch({
      valid_data <- plot_df %>%
        dplyr::filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo), !is.na(timepoint))
      if (nrow(valid_data) < 30) next

      int_p <- tryCatch({
        model <- lm(as.formula(paste(drtc_col, "~ timepoint * status_3mo")), data = valid_data)
        anova(model)["timepoint:status_3mo", "Pr(>F)"]
      }, error = function(e) NA)

      p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = timepoint, y = .data[[drtc_col]],
                                                     color = status_3mo, group = sample_id)) +
        ggplot2::geom_line(alpha = 0.3, linewidth = 0.5) +
        ggplot2::geom_point(alpha = 0.5, size = 1.5) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                              geom = "line", linewidth = 2) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                              fun.data = safe_mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s Temporal Dynamics", gsub("_", " ", drtc_col)),
          subtitle = if (!is.na(int_p)) sprintf("Time x Outcome interaction p = %.4f", int_p)
                     else "Individual trajectories with group means (± SE)",
          x = "Months Post-Transplant",
          y = "DRTC Fraction",
          color = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, sprintf("%s_temporal.pdf", drtc_col))
      save_plot(path, p, width = 12, height = 6)
      figures[[paste0(drtc_col, "_temporal")]] <- path

    }, error = function(e) NULL)
  }

  # 4. DRTC vs network metrics correlations
  network_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac")
  available_metrics <- intersect(network_metrics, names(plot_df))

  for (drtc_col in all_fraction_cols[1:min(2, length(all_fraction_cols))]) {
    for (metric in available_metrics[1:min(2, length(available_metrics))]) {
      tryCatch({
        valid_data <- plot_df %>%
          dplyr::filter(!is.na(.data[[drtc_col]]), !is.na(.data[[metric]]))
        if (nrow(valid_data) < 20) next

        cor_test <- cor.test(valid_data[[drtc_col]], valid_data[[metric]],
                             method = "spearman", use = "complete.obs")

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = .data[[drtc_col]], y = .data[[metric]])) +
          ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.6, size = 2) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed", se = TRUE) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = sprintf("%s vs %s", gsub("_", " ", drtc_col), gsub("_", " ", metric)),
            subtitle = sprintf("Spearman rho = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
            x = gsub("_", " ", drtc_col),
            y = gsub("_", " ", metric),
            color = "Outcome"
          ) +
          theme_tcr()

        filename <- sprintf("drtc_%s_vs_%s.pdf", gsub("_fraction", "", drtc_col), metric)
        path <- file.path(output_dir, filename)
        save_plot(path, p, width = 12, height = 6)
        figures[[paste0(drtc_col, "_vs_", metric)]] <- path

      }, error = function(e) NULL)
    }
  }

  # 5. Expanded DRTC analysis: all residual-corrected metrics + comprehensive summary
  drtc_resid_cols <- grep("DRTC.*_resid$", names(plot_df), value = TRUE)
  drtc_all_cols <- c(drtc_cols, drtc_resid_cols)
  drtc_all_cols <- unique(drtc_all_cols)

  # Process all DRTC columns (including residual-corrected)
  for (drtc_col in setdiff(drtc_all_cols, all_fraction_cols)) {
    tryCatch({
      valid_data <- plot_df %>% dplyr::filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo))
      if (nrow(valid_data) < 20) next

      mixed_p <- compute_mixed_p(valid_data, drtc_col, "status_3mo")

      reject_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Reject"]
      stable_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Stable"]
      d <- cohens_d(reject_vals, stable_vals)
      d_interp <- interpret_cohens_d(d)

      is_resid <- grepl("_resid$", drtc_col)
      y_label <- if (is_resid) "Residualized Value" else gsub("_", " ", drtc_col)

      p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("%s by Clinical Outcome%s", gsub("_", " ", drtc_col),
                          if (is_resid) " (Size-Corrected)" else ""),
          subtitle = sprintf("Mixed-model p = %.4f | Cohen's d = %.2f (%s)", mixed_p, d, d_interp),
          x = "Clinical Outcome",
          y = y_label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        signif_layers <- add_bh_corrected_comparisons(
          valid_data, drtc_col, "status_3mo",
          comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) p <- p + layer
        }
      }

      path <- file.path(output_dir, sprintf("%s_by_outcome.pdf", drtc_col))
      save_plot(path, p, width = 8, height = 7)
      figures[[drtc_col]] <- path

      # Tissue-faceted version
      p_tissue <- ggplot2::ggplot(valid_data, ggplot2::aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s by Clinical Outcome%s", gsub("_", " ", drtc_col),
                          if (is_resid) " (Size-Corrected)" else ""),
          subtitle = sprintf("Mixed-model p = %.4f | Cohen's d = %.2f (%s)", mixed_p, d, d_interp),
          x = "Clinical Outcome",
          y = y_label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")
      path_tissue <- file.path(output_dir, sprintf("%s_by_outcome_tissue.pdf", drtc_col))
      save_plot(path_tissue, p_tissue, width = 12, height = 6)
      figures[[paste0(drtc_col, "_tissue")]] <- path_tissue

    }, error = function(e) {
      log_warning(sprintf("DRTC expanded plot for %s failed: %s", drtc_col, e$message))
    })
  }

  # 6. Comprehensive DRTC Summary Table
  tryCatch({
    summary_rows <- list()
    for (drtc_col in drtc_all_cols) {
      valid_data <- plot_df %>% dplyr::filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo))
      if (nrow(valid_data) < 10) next

      mixed_p <- compute_mixed_p(valid_data, drtc_col, "status_3mo")

      reject_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Reject"]
      stable_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Stable"]
      border_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Borderline"]

      d_val <- cohens_d(reject_vals, stable_vals)

      summary_rows[[drtc_col]] <- data.frame(
        metric = drtc_col,
        is_residualized = grepl("_resid$", drtc_col),
        n = nrow(valid_data),
        stable_mean = mean(stable_vals, na.rm = TRUE),
        stable_sd = sd(stable_vals, na.rm = TRUE),
        borderline_mean = mean(border_vals, na.rm = TRUE),
        reject_mean = mean(reject_vals, na.rm = TRUE),
        reject_sd = sd(reject_vals, na.rm = TRUE),
        mixed_p = mixed_p,
        cohens_d = d_val,
        direction = ifelse(mean(reject_vals, na.rm = TRUE) > mean(stable_vals, na.rm = TRUE),
                           "Reject > Stable", "Stable > Reject"),
        stringsAsFactors = FALSE
      )
    }

    if (length(summary_rows) > 0) {
      summary_df <- dplyr::bind_rows(summary_rows) %>%
        dplyr::arrange(mixed_p)

      # Save CSV
      write.csv(summary_df, file.path(output_dir, "drtc_comprehensive_summary.csv"), row.names = FALSE)

      # Create summary forest plot
      plot_summary <- summary_df %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          sig = ifelse(mixed_p < 0.05, "p < 0.05", "NS"),
          metric_type = ifelse(is_residualized, "Residual-Corrected", "Raw")
        )

      p_forest <- ggplot2::ggplot(plot_summary,
                                    ggplot2::aes(x = reorder(metric_label, abs(cohens_d)),
                                                 y = cohens_d, fill = metric_type)) +
        ggplot2::geom_col(alpha = 0.8) +
        ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "gray40") +
        ggplot2::geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "gray70") +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c("Raw" = "#E69F00", "Residual-Corrected" = "#0072B2"),
                                    name = "Metric Type") +
        ggplot2::labs(
          title = "DRTC Metrics: Effect Sizes (Reject vs Stable)",
          subtitle = "Cohen's d with dashed lines at |d| = 0.5 (medium effect)",
          x = "DRTC Metric",
          y = "Cohen's d (Reject vs Stable)"
        ) +
        theme_tcr()

      path_forest <- file.path(output_dir, "drtc_comprehensive_forest_plot.pdf")
      save_plot(path_forest, p_forest, width = 10, height = max(6, nrow(plot_summary) * 0.35))
      figures$drtc_forest <- path_forest

      # Summary heatmap: metrics × status (mean values)
      heatmap_data <- summary_df %>%
        dplyr::select(metric, stable_mean, borderline_mean, reject_mean) %>%
        tidyr::pivot_longer(cols = c(stable_mean, borderline_mean, reject_mean),
                            names_to = "status", values_to = "mean_value") %>%
        dplyr::mutate(
          status = gsub("_mean$", "", status),
          status = tools::toTitleCase(status),
          metric_label = gsub("_", " ", metric)
        )

      # Z-score within each metric for heatmap coloring
      heatmap_data <- heatmap_data %>%
        dplyr::group_by(metric) %>%
        dplyr::mutate(z_value = (mean_value - mean(mean_value, na.rm = TRUE)) /
                        (sd(mean_value, na.rm = TRUE) + 1e-10)) %>%
        dplyr::ungroup()

      p_heatmap <- ggplot2::ggplot(heatmap_data,
                                     ggplot2::aes(x = status, y = reorder(metric_label, abs(z_value)),
                                                  fill = z_value)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.5) +
        ggplot2::scale_fill_viridis_c(option = "D", name = "Z-score") +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", mean_value)), size = 2.5, color = "white") +
        ggplot2::labs(
          title = "DRTC Metrics Across Clinical Outcomes",
          subtitle = "Z-scored mean values; text shows raw means",
          x = "Clinical Outcome",
          y = "DRTC Metric"
        ) +
        theme_tcr() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0))

      path_heatmap <- file.path(output_dir, "drtc_comprehensive_heatmap.pdf")
      save_plot(path_heatmap, p_heatmap, width = 8, height = max(6, nrow(summary_df) * 0.4))
      figures$drtc_heatmap <- path_heatmap
    }
  }, error = function(e) {
    log_warning(sprintf("DRTC comprehensive summary failed: %s", e$message))
  })

  figures
}


# ==============================================================================
# 5. HLA FIGURES
# ==============================================================================

#' Generate individual HLA mismatch figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_hla_figures_single <- function(plot_df, stat_results, output_dir) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  hla_cols <- grep("hla_mismatch", names(plot_df), value = TRUE, ignore.case = TRUE)
  if (length(hla_cols) == 0) {
    log_message("  No HLA mismatch data available")
    return(figures)
  }

  # Create categorical HLA if not exists
  if (!"hla_mismatch_cat" %in% names(plot_df) && "hla_mismatch" %in% names(plot_df)) {
    plot_df <- plot_df %>%
      dplyr::mutate(
        hla_mismatch_num = as.numeric(hla_mismatch),
        hla_mismatch_cat = dplyr::case_when(
          hla_mismatch_num == 0 ~ "0",
          hla_mismatch_num <= 2 ~ "1-2",
          hla_mismatch_num <= 4 ~ "3-4",
          TRUE ~ "5-6"
        ),
        hla_mismatch_cat = factor(hla_mismatch_cat, levels = c("0", "1-2", "3-4", "5-6"))
      )
  }

  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac")
  available <- intersect(metrics, names(plot_df))

  # Metrics by HLA mismatch category
  for (metric in available) {
    tryCatch({
      hla_df <- plot_df %>% dplyr::filter(!is.na(hla_mismatch_cat))
      if (nrow(hla_df) < 20) next

      kw_p <- compute_mixed_p(hla_df, metric, "hla_mismatch_cat")

      p <- ggplot2::ggplot(hla_df, ggplot2::aes(x = hla_mismatch_cat, y = .data[[metric]],
                                                  fill = hla_mismatch_cat)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_viridis_d(option = "D", end = 0.9) +
        ggplot2::labs(
          title = sprintf("%s by HLA Mismatch Level", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Mixed-model p = %.4f", kw_p),
          x = "HLA Mismatch Category",
          y = gsub("_", " ", metric)
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        signif_layers <- add_bh_corrected_comparisons(
          hla_df, metric, "hla_mismatch_cat"
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) p <- p + layer
        }
      }

      path <- file.path(output_dir, sprintf("hla_%s.pdf", metric))
      save_plot(path, p, width = 8, height = 7)
      figures[[paste0("hla_", metric)]] <- path

      # Tissue-faceted version (without pairwise brackets)
      p_tissue <- ggplot2::ggplot(hla_df, ggplot2::aes(x = hla_mismatch_cat, y = .data[[metric]],
                                                        fill = hla_mismatch_cat)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_viridis_d(option = "D", end = 0.9) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s by HLA Mismatch Level", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Mixed-model p = %.4f", kw_p),
          x = "HLA Mismatch Category",
          y = gsub("_", " ", metric)
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")
      path_tissue <- file.path(output_dir, sprintf("hla_%s_by_tissue.pdf", metric))
      save_plot(path_tissue, p_tissue, width = 12, height = 6)
      figures[[paste0("hla_", metric, "_tissue")]] <- path_tissue

    }, error = function(e) NULL)
  }

  # HLA x Outcome interaction
  if ("hla_mismatch_cat" %in% names(plot_df)) {
    tryCatch({
      hla_df <- plot_df %>% dplyr::filter(!is.na(hla_mismatch_cat))

      summary_df <- hla_df %>%
        dplyr::group_by(hla_mismatch_cat, status_3mo) %>%
        dplyr::summarise(
          mean_mod = mean(modularity, na.rm = TRUE),
          se_mod = sd(modularity, na.rm = TRUE) / sqrt(dplyr::n()),
          n = dplyr::n(),
          .groups = "drop"
        )

      p <- ggplot2::ggplot(summary_df, ggplot2::aes(x = hla_mismatch_cat, y = mean_mod,
                                                     color = status_3mo, group = status_3mo)) +
        ggplot2::geom_point(size = 3) +
        ggplot2::geom_line(linewidth = 1.2) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_mod - se_mod, ymax = mean_mod + se_mod),
                               width = 0.2) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "HLA Mismatch x Clinical Outcome Interaction",
          subtitle = "Network modularity by HLA mismatch level and outcome",
          x = "HLA Mismatch Category",
          y = "Mean Modularity (± SE)",
          color = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "hla_outcome_interaction.pdf")
      save_plot(path, p, width = 10, height = 6)
      figures$hla_outcome_interaction <- path

    }, error = function(e) NULL)
  }

  # HLA continuous correlations
  hla_num_col <- if ("hla_mismatch_num" %in% names(plot_df)) "hla_mismatch_num" else "hla_mismatch"

  if (hla_num_col %in% names(plot_df)) {
    hla_df <- plot_df %>%
      dplyr::filter(!is.na(.data[[hla_num_col]])) %>%
      dplyr::mutate(hla_numeric = as.numeric(.data[[hla_num_col]]))

    if (nrow(hla_df) > 20) {
      for (metric in available[1:min(2, length(available))]) {
        tryCatch({
          cor_test <- cor.test(hla_df$hla_numeric, hla_df[[metric]], method = "spearman")

          p <- ggplot2::ggplot(hla_df, ggplot2::aes(x = hla_numeric, y = .data[[metric]])) +
            ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.6, size = 2) +
            ggplot2::geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed") +
            ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
            ggplot2::facet_wrap(~tissue) +
            ggplot2::labs(
              title = sprintf("%s vs HLA Mismatch Count", gsub("_", " ", tools::toTitleCase(metric))),
              subtitle = sprintf("Spearman rho = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
              x = "HLA Mismatch Count",
              y = gsub("_", " ", metric),
              color = "Outcome"
            ) +
            theme_tcr()

          path <- file.path(output_dir, sprintf("hla_scatter_%s.pdf", metric))
          save_plot(path, p, width = 12, height = 6)
          figures[[paste0("hla_scatter_", metric)]] <- path

        }, error = function(e) NULL)
      }
    }
  }

  figures
}


# ==============================================================================
# 5b. HLA RESIDUAL METRIC SUMMARY FIGURES
# ==============================================================================

#' Compute per-locus HLA mismatches from donor/recipient allele columns
#' @param df Data frame with HLA allele columns
#' @return Data frame with a_mismatches, b_mismatches, dr_mismatches added
#' @keywords internal
compute_per_locus_mismatches <- function(df) {
  df <- df %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      a_mismatches = as.integer(!(donora1 %in% c(recipa1, recipa2))) +
        as.integer(!(donora2 %in% c(recipa1, recipa2))),
      b_mismatches = as.integer(!(donorb1 %in% c(recipb1, recipb2))) +
        as.integer(!(donorb2 %in% c(recipb1, recipb2))),
      dr_mismatches = dplyr::if_else(
        !is.na(donordr1) & !is.na(donordr2) & !is.na(recipdr1) & !is.na(recipdr2),
        as.integer(!(donordr1 %in% c(recipdr1, recipdr2))) +
          as.integer(!(donordr2 %in% c(recipdr1, recipdr2))),
        NA_integer_
      )
    ) %>%
    dplyr::ungroup()

  df
}


#' Generate HLA mismatch effects on residual network metrics
#'
#' Creates tissue-stratified summary visualizations showing how total and
#' per-locus (A, B, DR) HLA mismatches affect size-corrected network metrics.
#' Uses mixed models with patient random intercepts to handle repeated timepoints.
#'
#' @param plot_df Unified metrics data frame
#' @param output_dir Output directory for figures
#' @param cfg Configuration list (for color palettes)
#' @return List of figure paths
#' @keywords internal
generate_hla_residual_summary <- function(plot_df, output_dir, cfg = NULL) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # =========================================================================
  # 1. ENSURE PER-LOCUS COLUMNS EXIST
  # =========================================================================

  locus_cols <- c("a_mismatches", "b_mismatches", "dr_mismatches")
  has_locus <- all(locus_cols %in% names(plot_df))

  if (!has_locus) {
    allele_cols_needed <- c("donora1", "donora2", "recipa1", "recipa2",
                            "donorb1", "donorb2", "recipb1", "recipb2",
                            "donordr1", "donordr2", "recipdr1", "recipdr2")
    if (all(allele_cols_needed %in% names(plot_df))) {
      log_message("  Computing per-locus HLA mismatches from allele columns...")
      plot_df <- compute_per_locus_mismatches(plot_df)
      has_locus <- TRUE
    } else {
      log_warning("  Per-locus HLA columns not available; only total mismatch analysis")
    }
  }

  # Ensure numeric total mismatch column
  if (!"hla_mismatch_num" %in% names(plot_df) && "hla_mismatch" %in% names(plot_df)) {
    plot_df <- plot_df %>%
      dplyr::mutate(hla_mismatch_num = as.numeric(hla_mismatch))
  }

  if (!"hla_mismatch_num" %in% names(plot_df)) {
    log_warning("  No HLA mismatch data available — skipping HLA residual summary")
    return(figures)
  }

  # =========================================================================
  # 2. IDENTIFY AVAILABLE RESIDUAL METRICS
  # =========================================================================

  resid_metrics <- grep("_resid$", names(plot_df), value = TRUE)
  resid_metrics <- resid_metrics[sapply(resid_metrics, function(m) {
    sum(!is.na(plot_df[[m]])) >= 20
  })]

  if (length(resid_metrics) < 3) {
    log_warning("  Fewer than 3 residual metrics available — skipping HLA residual summary")
    return(figures)
  }

  log_message(sprintf("  HLA residual summary: %d residual metrics available", length(resid_metrics)))

  # =========================================================================
  # 3. DEFINE HLA PREDICTORS
  # =========================================================================

  hla_predictors <- list(
    Total = list(col = "hla_mismatch_num", label = "Total HLA\nMismatch"),
    A     = list(col = "a_mismatches",     label = "HLA-A\nMismatch"),
    B     = list(col = "b_mismatches",     label = "HLA-B\nMismatch"),
    DR    = list(col = "dr_mismatches",    label = "HLA-DR\nMismatch")
  )

  # Filter to available predictors
  hla_predictors <- hla_predictors[sapply(hla_predictors, function(p) p$col %in% names(plot_df))]

  if (length(hla_predictors) == 0) {
    log_warning("  No HLA predictor columns found — skipping")
    return(figures)
  }

  log_message(sprintf("  HLA predictors: %s", paste(names(hla_predictors), collapse = ", ")))

  # =========================================================================
  # 4. FIT MIXED MODELS: metric_resid ~ hla + timepoint + (1|sample_id)
  # =========================================================================

  all_results <- list()

  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_df <- plot_df %>%
      dplyr::filter(tissue == tissue_type, !is.na(sample_id))

    if (nrow(tissue_df) < 20 || length(unique(tissue_df$sample_id)) < 5) {
      log_message(sprintf("  Skipping %s: insufficient data (n=%d, patients=%d)",
                          tissue_type, nrow(tissue_df), length(unique(tissue_df$sample_id))))
      next
    }

    for (pred_name in names(hla_predictors)) {
      pred_info <- hla_predictors[[pred_name]]
      pred_col <- pred_info$col

      tissue_pred_df <- tissue_df %>%
        dplyr::filter(!is.na(.data[[pred_col]])) %>%
        dplyr::mutate(hla_pred = as.numeric(.data[[pred_col]]))

      if (nrow(tissue_pred_df) < 20 || length(unique(tissue_pred_df$sample_id)) < 5) next

      for (metric in resid_metrics) {
        result <- tryCatch({
          metric_df <- tissue_pred_df %>%
            dplyr::filter(!is.na(.data[[metric]]))

          if (nrow(metric_df) < 15 || length(unique(metric_df$sample_id)) < 5) return(NULL)

          formula_str <- paste0("`", metric, "` ~ hla_pred + timepoint + (1|sample_id)")
          model <- safe_lmer(as.formula(formula_str), metric_df, REML = FALSE)

          if (is.null(model)) return(NULL)

          coefs <- summary(model)$coefficients
          if (!"hla_pred" %in% rownames(coefs)) return(NULL)

          beta <- coefs["hla_pred", "Estimate"]
          se <- coefs["hla_pred", "Std. Error"]

          # Get p-value from Type II ANOVA
          anova_res <- safe_anova(model, type = 2)
          p_val <- if (!is.null(anova_res) && "hla_pred" %in% rownames(anova_res)) {
            anova_res["hla_pred", "Pr(>Chisq)"]
          } else {
            # Fallback: try Pr(>F) or t-value approximation
            tryCatch({
              if ("Pr(>F)" %in% colnames(anova_res)) {
                anova_res["hla_pred", "Pr(>F)"]
              } else {
                # Use Wald approximation from summary
                t_val <- coefs["hla_pred", "t value"]
                2 * pnorm(abs(t_val), lower.tail = FALSE)
              }
            }, error = function(e) NA_real_)
          }

          data.frame(
            tissue = tissue_type,
            hla_predictor = pred_name,
            hla_label = pred_info$label,
            metric = metric,
            metric_clean = gsub("_resid$", "", metric),
            beta = beta,
            se = se,
            p_raw = p_val,
            n_obs = nrow(metric_df),
            n_patients = length(unique(metric_df$sample_id)),
            stringsAsFactors = FALSE
          )
        }, error = function(e) NULL)

        if (!is.null(result)) all_results[[length(all_results) + 1]] <- result
      }
    }
  }

  if (length(all_results) == 0) {
    log_warning("  No successful model fits — skipping HLA residual summary figures")
    return(figures)
  }

  model_results <- dplyr::bind_rows(all_results)

  log_message(sprintf("  Fitted %d mixed models successfully", nrow(model_results)))

  # =========================================================================
  # 5. BH CORRECTION (within each tissue x predictor group)
  # =========================================================================

  model_results <- model_results %>%
    dplyr::group_by(tissue, hla_predictor) %>%
    dplyr::mutate(
      p_adj = p.adjust(p_raw, method = "BH"),
      sig_star = dplyr::case_when(
        is.na(p_adj) ~ "",
        p_adj < 0.001 ~ "***",
        p_adj < 0.01  ~ "**",
        p_adj < 0.05  ~ "*",
        p_adj < 0.1   ~ "n.s.",
        TRUE ~ ""
      )
    ) %>%
    dplyr::ungroup()

  n_sig <- sum(model_results$p_adj < 0.05, na.rm = TRUE)
  log_message(sprintf("  %d associations significant at BH-adjusted p < 0.05", n_sig))

  # =========================================================================
  # 6. SUMMARY HEATMAP (per tissue)
  # =========================================================================

  predictor_order <- c("Total HLA\nMismatch", "HLA-A\nMismatch",
                       "HLA-B\nMismatch", "HLA-DR\nMismatch")

  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_results <- model_results %>% dplyr::filter(tissue == tissue_type)
    if (nrow(tissue_results) == 0) next

    # Row-scale betas: z-score normalize within each metric (row) so that
    # the relative strength across HLA predictors is comparable even when
    # metrics have vastly different effect size magnitudes.
    tissue_results <- tissue_results %>%
      dplyr::group_by(metric_clean) %>%
      dplyr::mutate(
        beta_row_mean = mean(beta, na.rm = TRUE),
        beta_row_sd   = sd(beta, na.rm = TRUE),
        beta_scaled   = dplyr::if_else(
          is.na(beta_row_sd) | beta_row_sd == 0,
          0,
          (beta - beta_row_mean) / beta_row_sd
        )
      ) %>%
      dplyr::ungroup()

    # Order metrics by maximum absolute row-scaled beta
    metric_order <- tissue_results %>%
      dplyr::group_by(metric_clean) %>%
      dplyr::summarise(max_abs_beta = max(abs(beta_scaled), na.rm = TRUE), .groups = "drop") %>%
      dplyr::arrange(max_abs_beta) %>%
      dplyr::pull(metric_clean)

    tissue_results <- tissue_results %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", tools::toTitleCase(metric_clean)),
        metric_label = factor(metric_label,
                              levels = gsub("_", " ", tools::toTitleCase(metric_order))),
        hla_label = factor(hla_label, levels = predictor_order[predictor_order %in% hla_label])
      )

    p_heatmap <- ggplot2::ggplot(tissue_results,
                                  ggplot2::aes(x = hla_label, y = metric_label,
                                               fill = beta_scaled)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.5) +
      ggplot2::geom_text(ggplot2::aes(label = sig_star), size = 5, vjust = 0.8) +
      viridis::scale_fill_viridis(option = "D", name = "Row-scaled (z-score)") +
      ggplot2::labs(
        title = sprintf("HLA Mismatch Effects on Residual Network Metrics (%s)", tissue_type),
        x = "",
        y = ""
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(size = 10, lineheight = 0.9),
        axis.text.y = ggplot2::element_text(size = 9),
        plot.subtitle = ggplot2::element_text(size = 9, color = "gray40")
      )

    n_metrics <- length(unique(tissue_results$metric_clean))
    path <- file.path(output_dir, sprintf("hla_resid_summary_heatmap_%s.pdf", tolower(tissue_type)))
    save_plot(path, p_heatmap, width = 10, height = max(7, n_metrics * 0.45))
    figures[[paste0("heatmap_", tolower(tissue_type))]] <- path
    log_message(sprintf("  Saved: %s", basename(path)))
  }

  # =========================================================================
  # 7. FOREST PLOT (per tissue, top significant associations)
  # =========================================================================

  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_sig <- model_results %>%
      dplyr::filter(tissue == tissue_type, p_adj < 0.1) %>%
      dplyr::arrange(p_adj) %>%
      dplyr::slice_head(n = 15)

    if (nrow(tissue_sig) == 0) {
      log_message(sprintf("  No significant associations for %s forest plot", tissue_type))
      next
    }

    tissue_sig <- tissue_sig %>%
      dplyr::mutate(
        ci_lower = beta - 1.96 * se,
        ci_upper = beta + 1.96 * se,
        metric_predictor = sprintf("%s (%s)",
                                    gsub("_", " ", tools::toTitleCase(metric_clean)),
                                    hla_predictor),
        significant = p_adj < 0.05
      )

    p_forest <- ggplot2::ggplot(tissue_sig,
                                 ggplot2::aes(x = beta,
                                              y = reorder(metric_predictor, abs(beta)),
                                              color = significant)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
                               height = 0.25, linewidth = 0.6) +
      ggplot2::geom_point(size = 3) +
      ggplot2::scale_color_manual(values = c("TRUE" = "#0072B2", "FALSE" = "#95A5A6"),
                                   name = "BH-adj p < 0.05") +
      ggplot2::labs(
        title = sprintf("Top HLA-Associated Residual Metrics (%s)", tissue_type),
        subtitle = "95% CI from mixed model: metric_resid ~ HLA + timepoint + (1|patient)",
        x = expression(beta ~ "(HLA mismatch effect)"),
        y = ""
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, sprintf("hla_resid_forest_%s.pdf", tolower(tissue_type)))
    save_plot(path, p_forest, width = 10, height = max(5, nrow(tissue_sig) * 0.5))
    figures[[paste0("forest_", tolower(tissue_type))]] <- path
    log_message(sprintf("  Saved: %s", basename(path)))
  }

  # =========================================================================
  # 8. VIOLIN PLOTS (top per-locus hits per tissue)
  # =========================================================================

  dosage_colors <- tryCatch(
    get_colors("hla_dosage", cfg),
    error = function(e) c("0" = "#009E73", "1" = "#E69F00", "2" = "#D55E00")
  )

  for (tissue_type in c("PBMC", "Kidney")) {
    top_locus <- model_results %>%
      dplyr::filter(tissue == tissue_type,
                    hla_predictor %in% c("A", "B", "DR"),
                    p_adj < 0.1) %>%
      dplyr::arrange(p_adj) %>%
      dplyr::slice_head(n = 3)

    if (nrow(top_locus) == 0) next

    tissue_df <- plot_df %>% dplyr::filter(tissue == tissue_type)

    for (i in seq_len(nrow(top_locus))) {
      pred_col <- hla_predictors[[top_locus$hla_predictor[i]]]$col
      metric <- top_locus$metric[i]
      pred_name <- top_locus$hla_predictor[i]

      violin_df <- tissue_df %>%
        dplyr::filter(!is.na(.data[[pred_col]]), !is.na(.data[[metric]])) %>%
        dplyr::mutate(mismatch_cat = factor(.data[[pred_col]], levels = c(0, 1, 2)))

      if (nrow(violin_df) < 10) next

      p <- ggplot2::ggplot(violin_df,
                            ggplot2::aes(x = mismatch_cat, y = .data[[metric]],
                                          fill = mismatch_cat)) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.2, fill = "white", alpha = 0.8, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.12, alpha = 0.35, size = 1.5) +
        ggplot2::scale_fill_manual(values = dosage_colors, name = "Mismatches") +
        ggplot2::labs(
          title = sprintf("HLA-%s Mismatch: %s (%s)",
                          pred_name,
                          gsub("_", " ", tools::toTitleCase(gsub("_resid$", "", metric))),
                          tissue_type),
          subtitle = sprintf("Mixed model \u03B2 = %.3f, BH-adj p = %.4f | n = %d obs, %d patients",
                              top_locus$beta[i], top_locus$p_adj[i],
                              top_locus$n_obs[i], top_locus$n_patients[i]),
          x = sprintf("HLA-%s Mismatches", pred_name),
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        signif_layers <- add_bh_corrected_comparisons(
          violin_df, metric, "mismatch_cat"
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) p <- p + layer
        }
      }

      path <- file.path(output_dir,
                          sprintf("hla_%s_%s_%s_violin.pdf",
                                  tolower(pred_name),
                                  gsub("_resid$", "", metric),
                                  tolower(tissue_type)))
      save_plot(path, p, width = 8, height = 7)
      figures[[paste0("violin_", tolower(pred_name), "_",
                       gsub("_resid$", "", metric), "_",
                       tolower(tissue_type))]] <- path
      log_message(sprintf("  Saved: %s", basename(path)))
    }
  }

  # =========================================================================
  # 9. SAVE RESULTS CSV
  # =========================================================================

  csv_path <- file.path(output_dir, "hla_residual_model_results.csv")
  write.csv(model_results, csv_path, row.names = FALSE)
  figures$results_csv <- csv_path
  log_message(sprintf("  Saved model results: %s", basename(csv_path)))

  figures
}


# ==============================================================================
# 6. SIZE ANALYSIS FIGURES
# ==============================================================================

#' Generate size analysis and diagnostic figures
#' @param plot_df Data
#' @param output_dir Output directory
#' @return List of figure paths
generate_size_analysis_figures <- function(plot_df, output_dir) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  # 1. Network size distribution by tissue
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = n_nodes, fill = tissue)) +
    ggplot2::geom_histogram(alpha = 0.6, bins = 30, position = "identity") +
    ggplot2::scale_x_log10() +
    ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
    ggplot2::labs(
      title = "Network Size Distribution by Tissue",
      x = "Number of Nodes (log scale)",
      y = "Count",
      fill = "Tissue"
    ) +
    theme_tcr()

  path <- file.path(output_dir, "size_distribution_by_tissue.pdf")
  save_plot(path, p, width = 10, height = 6)
  figures$size_by_tissue <- path

  # 2. Network size by outcome
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = n_nodes, fill = status_3mo)) +
    ggplot2::geom_density(alpha = 0.6) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
    ggplot2::labs(
      title = "Network Size Distribution by Outcome",
      x = "Number of Nodes (log scale)",
      y = "Density",
      fill = "Outcome"
    ) +
    theme_tcr()

  path <- file.path(output_dir, "size_distribution_by_outcome.pdf")
  save_plot(path, p, width = 10, height = 6)
  figures$size_by_outcome <- path

  # 3. Size vs metric relationships - COMPREHENSIVE LIST
  all_metrics <- get_all_network_metrics()
  available <- intersect(all_metrics, names(plot_df))
  log_message(sprintf("  Plotting size relationships for %d metrics", length(available)))

  for (metric in available) {
    tryCatch({
      cor_test <- cor.test(log10(plot_df$n_nodes + 1), plot_df[[metric]],
                           method = "spearman", use = "complete.obs")

      p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = n_nodes, y = .data[[metric]])) +
        ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.5, size = 2) +
        ggplot2::geom_smooth(method = "loess", formula = y ~ x, color = "black", se = TRUE) +
        ggplot2::scale_x_log10() +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("Network Size vs %s", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Spearman r = %.2f, p = %.2e", cor_test$estimate, cor_test$p.value),
          x = "Network Size (log scale)",
          y = gsub("_", " ", metric),
          color = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, sprintf("size_vs_%s.pdf", metric))
      save_plot(path, p, width = 6, height = 6)
      figures[[paste0("size_vs_", metric)]] <- path

    }, error = function(e) NULL)
  }

  # 4. Raw vs size-adjusted comparison with patient-level analysis and statistics
  resid_cols <- grep("_resid$", names(plot_df), value = TRUE)

  for (resid_col in resid_cols[1:min(4, length(resid_cols))]) {
    metric_base <- gsub("_resid$", "", resid_col)

    if (!metric_base %in% names(plot_df)) next

    tryCatch({
      # Calculate patient-level summaries
      patient_raw <- plot_df %>%
        dplyr::group_by(sample_id, status_3mo) %>%
        dplyr::summarise(patient_mean = mean(.data[[metric_base]], na.rm = TRUE), .groups = "drop") %>%
        dplyr::filter(!is.na(patient_mean))

      patient_adj <- plot_df %>%
        dplyr::group_by(sample_id, status_3mo) %>%
        dplyr::summarise(patient_mean = mean(.data[[resid_col]], na.rm = TRUE), .groups = "drop") %>%
        dplyr::filter(!is.na(patient_mean))

      # Kruskal-Wallis tests on patient means
      kw_raw <- tryCatch(kruskal.test(patient_mean ~ status_3mo, patient_raw)$p.value, error = function(e) NA)
      kw_adj <- tryCatch(kruskal.test(patient_mean ~ status_3mo, patient_adj)$p.value, error = function(e) NA)

      # Raw metric with statistics
      p_raw <- ggplot2::ggplot(patient_raw, ggplot2::aes(x = status_3mo, y = patient_mean, fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("Raw %s by Outcome", gsub("_", " ", tools::toTitleCase(metric_base))),
          subtitle = sprintf("Kruskal-Wallis p = %.3f", kw_raw),
          x = "Clinical Outcome",
          y = gsub("_", " ", tools::toTitleCase(metric_base))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add pairwise comparisons with PROPER BH correction
      # NOTE: ggpubr's stat_compare_means p.adjust.method is broken per authors
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        pvals_raw <- get_bh_corrected_pvalues(patient_raw, "patient_mean", "status_3mo")
        signif_layers <- add_bh_corrected_comparisons(
          patient_raw, "patient_mean", "status_3mo",
          comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) {
            p_raw <- p_raw + layer
          }
        }
      }

      path_raw <- file.path(output_dir, sprintf("raw_%s_by_outcome.pdf", metric_base))
      save_plot(path_raw, p_raw, width = 8, height = 7)
      figures[[paste0("raw_", metric_base)]] <- path_raw

      # Size-adjusted with statistics
      p_adj <- ggplot2::ggplot(patient_adj, ggplot2::aes(x = status_3mo, y = patient_mean, fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("Size-Adjusted %s by Outcome", gsub("_", " ", tools::toTitleCase(metric_base))),
          subtitle = sprintf("Kruskal-Wallis p = %.3f (residuals after log(n_nodes))", kw_adj),
          x = "Clinical Outcome",
          y = sprintf("%s (residual)", gsub("_", " ", tools::toTitleCase(metric_base)))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add pairwise comparisons with PROPER BH correction
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        pvals_adj <- get_bh_corrected_pvalues(patient_adj, "patient_mean", "status_3mo")
        signif_layers <- add_bh_corrected_comparisons(
          patient_adj, "patient_mean", "status_3mo",
          comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) {
            p_adj <- p_adj + layer
          }
        }
      }

      path_adj <- file.path(output_dir, sprintf("adjusted_%s_by_outcome.pdf", metric_base))
      save_plot(path_adj, p_adj, width = 8, height = 7)
      figures[[paste0("adjusted_", metric_base)]] <- path_adj

    }, error = function(e) NULL)
  }

  # 5. Size correlation summary
  tryCatch({
    diagnostics <- diagnose_size_correlations(plot_df)

    p <- ggplot2::ggplot(diagnostics, ggplot2::aes(x = reorder(metric, -variance_explained_pct),
                                                    y = variance_explained_pct,
                                                    fill = interpretation)) +
      ggplot2::geom_col(alpha = 0.8) +
      ggplot2::geom_hline(yintercept = c(10, 25, 50), linetype = "dashed", color = "gray50") +
      ggplot2::coord_flip() +
      # Use performance gradient colors for severity levels
      perf_grad <- get_gradient("performance", cfg)
      ggplot2::scale_fill_manual(values = c(
        "CRITICAL: >50% variance from size - must normalize" = perf_grad["low"],
        "HIGH: 25-50% variance from size - should normalize" = perf_grad["mid"],
        "MODERATE: 10-25% variance from size - consider normalizing" = get_colors("hla_mismatch", cfg)["1-2"],
        "LOW: <10% variance from size - likely robust" = perf_grad["high"]
      )) +
      ggplot2::labs(
        title = "Size Confounding Diagnostic",
        subtitle = "Variance explained by network size (log-transformed)",
        x = "Network Metric",
        y = "Variance Explained by Size (%)",
        fill = "Interpretation"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(size = 8),
                     legend.text = ggplot2::element_text(size = 7))

    path <- file.path(output_dir, "size_confounding_diagnostic.pdf")
    save_plot(path, p, width = 12, height = 8)
    figures$size_diagnostic <- path

  }, error = function(e) NULL)

  figures
}


# ==============================================================================
# 7. CORRELATION FIGURES
# ==============================================================================

#' Generate correlation analysis figures
#' @param plot_df Data
#' @param output_dir Output directory
#' @return List of figure paths
generate_correlation_figures <- function(plot_df, output_dir) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  # ===========================================================================
  # COMPREHENSIVE METRIC LIST FOR CORRELATION ANALYSIS
  # ===========================================================================

  # Core topology metrics
  core_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac",
                    "n_communities", "global_clust_coef", "n_nodes", "n_edges")

  # Degree distribution metrics
  degree_metrics <- c("sd_degree", "degree_variance", "degree_cv", "degree_entropy")

  # Clustering metrics
  clustering_metrics <- c("mean_local_clust", "mean_local_clust_weighted")

  # Component/structure metrics
  component_metrics <- c("n_components", "max_kcore", "mean_kcore", "frac_in_max_core")

  # Path metrics
  path_metrics <- c("avg_path_length", "diameter")

  # Strength/weight metrics
  strength_metrics <- c("mean_strength", "sd_strength", "mean_edge_weight",
                        "strength_variance", "strength_cv")

  # DRTC metrics
  drtc_metrics <- c("CD8_DRTC_fraction", "CD8_DRTC_connectivity",
                    "CD4_DRTC_fraction", "CD4_DRTC_connectivity",
                    "mix_drtc_drtc", "mix_drtc_nond", "assortativity_drtc")

  # Size-adjusted residuals
  resid_metrics <- c("modularity_resid", "density_resid", "mean_degree_resid",
                     "giant_comp_frac_resid", "global_clust_coef_resid",
                     "mean_local_clust_resid", "degree_entropy_resid",
                     "mean_betweenness_resid", "n_communities_resid")

  # Combine all metrics
  all_metrics <- c(core_metrics, degree_metrics, clustering_metrics,
                   component_metrics, path_metrics, strength_metrics,
                   drtc_metrics, resid_metrics)

  available <- intersect(all_metrics, names(plot_df))

  if (length(available) < 3) {
    log_message("  Insufficient metrics for correlation analysis")
    return(figures)
  }

  log_message(sprintf("  Comprehensive correlation analysis with %d metrics", length(available)))

  # ===========================================================================
  # 1. FULL CORRELATION MATRIX (RESIDUAL-CORRECTED METRICS ONLY)
  # ===========================================================================

  # Use only residual-corrected metrics for full heatmap
  resid_available <- intersect(resid_metrics, names(plot_df))
  full_available <- if (length(resid_available) >= 3) resid_available else available

  # Use complete cases only
  full_cor_df <- plot_df %>%
    dplyr::select(dplyr::all_of(full_available)) %>%
    tidyr::drop_na()

  log_message(sprintf("  Full correlation heatmap: %d metrics, %d complete cases",
                      length(full_available), nrow(full_cor_df)))

  cor_matrix <- cor(full_cor_df, use = "complete.obs", method = "spearman")
  p_matrix <- cor.mtest(full_cor_df)$p

  # Full correlation heatmap
  path <- file.path(output_dir, "correlation_heatmap_full.pdf")
  pdf(path, width = 16, height = 16)

  viridis_colors <- viridis::viridis_pal()(100)

  corrplot::corrplot(
    cor_matrix,
    method = "color",
    type = "upper",
    order = "hclust",
    tl.col = "black",
    col = viridis_colors,
    tl.srt = 45,
    tl.cex = 0.6,
    addCoef.col = "black",
    number.cex = 0.4,
    p.mat = p_matrix,
    sig.level = 0.05,
    insig = "blank",
    title = "Residual-Corrected Metric Correlations (Spearman, complete cases)",
    mar = c(0, 0, 2, 0)
  )

  dev.off()
  figures$correlation_heatmap_full <- path

  # ===========================================================================
  # 2. CORE METRICS CORRELATION MATRIX (CLEANER VIEW)
  # ===========================================================================

  core_available <- intersect(core_metrics, names(plot_df))

  if (length(core_available) >= 4) {
    core_cor_df <- plot_df %>%
      dplyr::select(dplyr::all_of(core_available)) %>%
      tidyr::drop_na()

    cor_matrix_core <- cor(core_cor_df, use = "complete.obs", method = "spearman")
    p_matrix_core <- cor.mtest(core_cor_df)$p

    path <- file.path(output_dir, "correlation_heatmap_core.pdf")
    pdf(path, width = 10, height = 10)

    corrplot::corrplot(
      cor_matrix_core,
      method = "color",
      type = "upper",
      order = "hclust",
      tl.col = "black",
      col = viridis_colors,
      tl.srt = 45,
      addCoef.col = "black",
      number.cex = 0.8,
      p.mat = p_matrix_core,
      sig.level = 0.05,
      insig = "blank",
      title = "Core Network Metric Correlations (Spearman)",
      mar = c(0, 0, 2, 0)
    )

    dev.off()
    figures$correlation_heatmap_core <- path
  }

  # ===========================================================================
  # 3. TISSUE-STRATIFIED CORRELATION MATRICES
  # ===========================================================================

  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_df <- plot_df %>% dplyr::filter(tissue == tissue_type)

    if (nrow(tissue_df) < 20) next

    # Use full residual metrics for tissue-specific heatmaps
    tissue_cor_df <- tissue_df %>%
      dplyr::select(dplyr::all_of(full_available)) %>%
      tidyr::drop_na()

    if (nrow(tissue_cor_df) < 10) next

    cor_matrix_tissue <- cor(tissue_cor_df, use = "complete.obs", method = "spearman")
    p_matrix_tissue <- cor.mtest(tissue_cor_df)$p

    n_metrics <- ncol(tissue_cor_df)
    fig_size <- max(10, n_metrics * 0.6)

    path <- file.path(output_dir, sprintf("correlation_heatmap_%s.pdf", tolower(tissue_type)))
    pdf(path, width = fig_size, height = fig_size)

    corrplot::corrplot(
      cor_matrix_tissue,
      method = "color",
      type = "upper",
      order = "hclust",
      tl.col = "black",
      col = viridis_colors,
      tl.srt = 45,
      tl.cex = if (n_metrics > 12) 0.6 else 0.8,
      addCoef.col = "black",
      number.cex = if (n_metrics > 12) 0.4 else 0.8,
      p.mat = p_matrix_tissue,
      sig.level = 0.05,
      insig = "blank",
      title = sprintf("Residual-Corrected Metric Correlations - %s (Spearman, complete cases)", tissue_type),
      mar = c(0, 0, 2, 0)
    )

    dev.off()
    figures[[paste0("correlation_heatmap_", tolower(tissue_type))]] <- path
  }

  # ===========================================================================
  # 4. OUTCOME-STRATIFIED CORRELATION MATRICES
  # ===========================================================================

  for (outcome in c("Stable", "Reject")) {
    outcome_df <- plot_df %>% dplyr::filter(status_3mo == outcome)

    if (nrow(outcome_df) < 15) next

    # Use full residual metrics with complete cases
    outcome_cor_df <- outcome_df %>%
      dplyr::select(dplyr::all_of(full_available)) %>%
      tidyr::drop_na()

    if (nrow(outcome_cor_df) < 10) next

    cor_matrix_outcome <- cor(outcome_cor_df, use = "complete.obs", method = "spearman")
    p_matrix_outcome <- cor.mtest(outcome_cor_df)$p

    n_metrics <- ncol(outcome_cor_df)
    fig_size <- max(10, n_metrics * 0.6)

    path <- file.path(output_dir, sprintf("correlation_heatmap_%s.pdf", tolower(outcome)))
    pdf(path, width = fig_size, height = fig_size)

    corrplot::corrplot(
      cor_matrix_outcome,
      method = "color",
      type = "upper",
      order = "hclust",
      tl.col = "black",
      col = viridis_colors,
      tl.srt = 45,
      tl.cex = if (n_metrics > 12) 0.6 else 0.8,
      addCoef.col = "black",
      number.cex = if (n_metrics > 12) 0.4 else 0.8,
      p.mat = p_matrix_outcome,
      sig.level = 0.05,
      insig = "blank",
      title = sprintf("Residual-Corrected Metric Correlations - %s (Spearman, complete cases)", outcome),
      mar = c(0, 0, 2, 0)
    )

    dev.off()
    figures[[paste0("correlation_heatmap_", tolower(outcome))]] <- path
  }

  # ===========================================================================
  # 5. COMPREHENSIVE PAIRWISE SCATTER PLOTS
  # ===========================================================================

  # Expanded list of key metric pairs to visualize
  key_pairs <- list(
    # Core relationships
    c("modularity", "density"),
    c("modularity", "n_communities"),
    c("mean_degree", "density"),
    c("giant_comp_frac", "n_communities"),
    c("n_nodes", "modularity"),
    c("n_nodes", "density"),
    c("n_nodes", "mean_degree"),
    # Clustering relationships
    c("global_clust_coef", "mean_local_clust"),
    c("global_clust_coef", "modularity"),
    c("mean_local_clust", "density"),
    # Degree distribution relationships
    c("mean_degree", "degree_entropy"),
    c("mean_degree", "degree_cv"),
    c("sd_degree", "mean_degree"),
    # DRTC relationships (if available)
    c("CD8_DRTC_fraction", "modularity"),
    c("CD8_DRTC_fraction", "density"),
    c("CD4_DRTC_fraction", "CD8_DRTC_fraction"),
    # Size-adjusted relationships
    c("modularity_resid", "density_resid"),
    c("modularity_resid", "n_communities_resid"),
    c("giant_comp_frac_resid", "mean_degree_resid")
  )

  for (pair in key_pairs) {
    if (all(pair %in% available)) {
      tryCatch({
        cor_test <- cor.test(plot_df[[pair[1]]], plot_df[[pair[2]]],
                             method = "spearman", use = "complete.obs")

        p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[pair[1]]], y = .data[[pair[2]]])) +
          ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.5, size = 2) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed", se = TRUE) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = sprintf("%s vs %s",
                           gsub("_", " ", tools::toTitleCase(pair[1])),
                           gsub("_", " ", tools::toTitleCase(pair[2]))),
            subtitle = sprintf("Spearman rho = %.3f, p = %.2e", cor_test$estimate, cor_test$p.value),
            x = gsub("_", " ", tools::toTitleCase(pair[1])),
            y = gsub("_", " ", tools::toTitleCase(pair[2])),
            color = "Outcome"
          ) +
          theme_tcr()

        filename <- sprintf("scatter_%s_vs_%s.pdf", pair[1], pair[2])
        path <- file.path(output_dir, filename)
        save_plot(path, p, width = 12, height = 6)
        figures[[paste0(pair[1], "_vs_", pair[2])]] <- path

      }, error = function(e) NULL)
    }
  }

  # ===========================================================================
  # 6. CORRELATION SUMMARY TABLE
  # ===========================================================================

  # Create a comprehensive correlation summary table
  cor_summary <- data.frame()
  for (i in 1:(length(available) - 1)) {
    for (j in (i + 1):length(available)) {
      m1 <- available[i]
      m2 <- available[j]

      tryCatch({
        cor_test <- cor.test(plot_df[[m1]], plot_df[[m2]],
                             method = "spearman", use = "complete.obs")

        cor_summary <- rbind(cor_summary, data.frame(
          metric1 = m1,
          metric2 = m2,
          rho = cor_test$estimate,
          p_value = cor_test$p.value,
          n = sum(!is.na(plot_df[[m1]]) & !is.na(plot_df[[m2]])),
          stringsAsFactors = FALSE
        ))
      }, error = function(e) NULL)
    }
  }

  if (nrow(cor_summary) > 0) {
    # Add significance markers and sort by absolute correlation
    cor_summary <- cor_summary %>%
      dplyr::mutate(
        p_adj = p.adjust(p_value, method = "BH"),
        significance = dplyr::case_when(
          p_adj < 0.001 ~ "***",
          p_adj < 0.01 ~ "**",
          p_adj < 0.05 ~ "*",
          p_adj < 0.1 ~ ".",
          TRUE ~ ""
        ),
        abs_rho = abs(rho)
      ) %>%
      dplyr::arrange(dplyr::desc(abs_rho))

    # Save correlation summary
    readr::write_csv(cor_summary,
                     file.path(output_dir, "correlation_summary.csv"))

    # Plot top correlations as forest plot
    top_cors <- cor_summary %>%
      dplyr::slice_head(n = 30) %>%
      dplyr::mutate(
        pair = paste(gsub("_", " ", metric1), "vs", gsub("_", " ", metric2)),
        pair = factor(pair, levels = rev(pair))
      )

    p <- ggplot2::ggplot(top_cors, ggplot2::aes(x = rho, y = pair)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::geom_point(ggplot2::aes(color = rho), size = 3) +
      ggplot2::geom_text(ggplot2::aes(label = significance), hjust = -0.5, size = 4) +
      viridis::scale_color_viridis(name = "Spearman\nrho") + 
      ggplot2::labs(
        title = "Top 30 Network Metric Correlations",
        subtitle = "Ranked by absolute correlation magnitude",
        x = "Spearman Correlation (rho)",
        y = "",
        caption = "Significance: *** p<0.001, ** p<0.01, * p<0.05, . p<0.1 (BH-adjusted)"
      ) +
      theme_tcr() +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))

    path <- file.path(output_dir, "top_correlations_forest.pdf")
    save_plot(path, p, width = 12, height = 10)
    figures$top_correlations <- path
  }

  # ===========================================================================
  # 7. HIERARCHICAL CLUSTERING OF METRICS
  # ===========================================================================

  if (nrow(cor_matrix) >= 5) {
    tryCatch({
      # Use correlation distance for clustering
      dist_matrix <- as.dist(1 - abs(cor_matrix))
      hc <- hclust(dist_matrix, method = "ward.D2")

      # Create dendrogram plot
      path <- file.path(output_dir, "metric_clustering_dendrogram.pdf")
      pdf(path, width = 12, height = 8)

      par(mar = c(8, 4, 4, 2))
      plot(hc, main = "Hierarchical Clustering of Network Metrics",
           sub = "Distance = 1 - |Spearman correlation|, Ward.D2 linkage",
           xlab = "", ylab = "Distance",
           hang = -1, cex = 0.7)

      # Add colored rectangles for clusters
      if (length(available) >= 6) {
        n_clusters <- min(6, floor(length(available) / 2))
        rect.hclust(hc, k = n_clusters, border = 2:(n_clusters + 1))
      }

      dev.off()
      figures$metric_dendrogram <- path

    }, error = function(e) {
      log_warning(sprintf("Could not create metric dendrogram: %s", e$message))
    })
  }

  log_message(sprintf("  Generated %d correlation figures", length(figures)))

  figures
}


# ==============================================================================
# 8. PREDICTION FIGURES
# ==============================================================================

#' Generate prediction analysis figures
#' @param plot_df Data
#' @param prediction_results Results from prediction models
#' @param output_dir Output directory
#' @return List of figure paths
generate_prediction_figures_single <- function(plot_df, prediction_results, output_dir, cfg = NULL) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  if (is.null(prediction_results)) {
    log_message("  No prediction results available")
    return(figures)
  }

  # Handle different prediction result formats

  # Format 1: From run_predictions() - has $model, $evaluation, $features
  # Format 2: From clinical_monitoring - has $roc, $auc, $importance directly
  if (!is.null(prediction_results$evaluation)) {
    # Convert format 1 to expected structure
    eval_data <- prediction_results$evaluation
    model_data <- prediction_results$model
    orig_features <- prediction_results$features

    # Create calibration data from CV predictions
    cv_preds <- model_data$cv_predictions
    y_true <- model_data$y_true
    valid_idx <- !is.na(cv_preds)
    cv_preds_valid <- cv_preds[valid_idx]
    y_true_valid <- y_true[valid_idx]

    calibration_df <- tryCatch({
      tibble::tibble(predicted = cv_preds_valid, actual = y_true_valid) %>%
        dplyr::mutate(bin = cut(predicted, breaks = seq(0, 1, 0.2), include.lowest = TRUE)) %>%
        dplyr::group_by(bin) %>%
        dplyr::summarise(
          mean_predicted = mean(predicted, na.rm = TRUE),
          mean_actual = mean(actual, na.rm = TRUE),
          n = dplyr::n(),
          .groups = "drop"
        ) %>%
        dplyr::filter(n >= 2)
    }, error = function(e) NULL)

    # Create patient predictions data for distribution plot
    patient_preds <- tryCatch({
      tibble::tibble(
        sample_id = model_data$sample_ids[valid_idx],
        predicted_prob = cv_preds_valid,
        actual_outcome = y_true_valid,
        status_3mo = factor(ifelse(y_true_valid == 1, "Non-Stable", "Stable"),
                            levels = c("Stable", "Non-Stable"))
      )
    }, error = function(e) NULL)

    prediction_results <- list(
      roc = eval_data$roc_obj,
      auc = eval_data$cv_auc,
      ci = c(eval_data$auc_ci_lower, eval_data$cv_auc, eval_data$auc_ci_upper),
      sensitivity = eval_data$sensitivity,
      specificity = eval_data$specificity,
      brier_score = eval_data$brier_score,
      optimal_threshold = eval_data$optimal_threshold,
      importance = if (!is.null(model_data$coefficients)) {
        # Ensure importance data.frame always has feature, coefficient, importance columns
        coefs <- model_data$coefficients
        if (is.numeric(coefs) && !is.data.frame(coefs)) {
          data.frame(feature = names(coefs), coefficient = as.numeric(coefs),
                     importance = abs(as.numeric(coefs)), stringsAsFactors = FALSE)
        } else if (is.data.frame(coefs)) {
          # Already a data.frame (e.g., from elastic net) — ensure importance column exists
          if (!"importance" %in% names(coefs) && "coefficient" %in% names(coefs)) {
            coefs$importance <- abs(coefs$coefficient)
          }
          coefs
        } else {
          NULL
        }
      } else NULL,
      calibration = calibration_df,
      patient_predictions = patient_preds,
      features_used = orig_features,
      n_samples = eval_data$n_samples,
      n_events = eval_data$n_events,
      epv = eval_data$n_events / length(orig_features),
      individual_rocs = eval_data$individual_rocs,  # Individual feature ROCs for comparison
      feature_matrix = model_data$feature_matrix,
      y_true = model_data$y_true
    )

    log_message(sprintf("  Prediction results: AUC=%.3f, %d samples, %d features",
                        prediction_results$auc, prediction_results$n_samples,
                        length(prediction_results$features_used)))
  }

  # 1. ROC curve
  if (!is.null(prediction_results$roc)) {
    tryCatch({
      roc_obj <- prediction_results$roc
      auc_val <- prediction_results$auc
      ci_val <- prediction_results$ci

      roc_df <- data.frame(
        sensitivity = roc_obj$sensitivities,
        specificity = roc_obj$specificities,
        fpr = 1 - roc_obj$specificities
      )
      roc_df <- roc_df[order(roc_df$fpr, roc_df$sensitivity), ]

      # Get optimal point
      opt_sens <- prediction_results$sensitivity
      opt_spec <- prediction_results$specificity

      model_cols <- get_colors("model", cfg)
      p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = fpr, y = sensitivity)) +
        ggplot2::geom_step(direction = "vh", color = model_cols["Combined"], linewidth = 1.5) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
        ggplot2::geom_point(data = data.frame(fpr = 1 - opt_spec, sensitivity = opt_sens),
                            color = model_cols["Network-Only"], size = 4) +
        ggplot2::annotate("text", x = 0.6, y = 0.3,
                          label = sprintf("AUC = %.3f\n95%% CI: %.3f - %.3f\nSens: %.1f%%\nSpec: %.1f%%",
                                          auc_val, ci_val[1], ci_val[3],
                                          opt_sens * 100, opt_spec * 100),
                          hjust = 0, size = 4) +
        ggplot2::labs(
          title = "Outcome Prediction: ROC Curve",
          subtitle = "Cross-validated predictions; red dot = optimal threshold (Youden's J)",
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_tcr() +
        ggplot2::coord_equal()

      path <- file.path(output_dir, "roc_curve.pdf")
      save_plot(path, p, width = 8, height = 8)
      figures$roc_curve <- path

    }, error = function(e) {
      log_warning(sprintf("ROC curve failed: %s", e$message))
    })
  }

  # 1b. ROC Comparison: Combined Model vs Individual Features
  if (!is.null(prediction_results$individual_rocs) && length(prediction_results$individual_rocs) > 0) {
    tryCatch({
      roc_obj <- prediction_results$roc
      individual_rocs <- prediction_results$individual_rocs
      cv_auc <- prediction_results$auc

      # Create combined ROC data
      roc_data <- data.frame(
        fpr = 1 - roc_obj$specificities,
        tpr = roc_obj$sensitivities,
        model = "Combined Model"
      )

      # Add individual feature ROCs - use config colors
      model_cols <- get_colors("model", cfg)
      feat_cols <- get_colors("feature", cfg)
      colors <- c("Combined Model" = model_cols["Combined"])
      feature_colors <- unname(feat_cols[c("Features", "Network", "Clinical", "HLA", "Interaction")])

      auc_labels <- sprintf("Combined Model (AUC = %.3f)", cv_auc)

      i <- 1
      for (feat in names(individual_rocs)) {
        feat_roc <- individual_rocs[[feat]]$roc
        feat_df <- data.frame(
          fpr = 1 - feat_roc$specificities,
          tpr = feat_roc$sensitivities,
          model = feat
        )
        roc_data <- rbind(roc_data, feat_df)
        colors[feat] <- feature_colors[((i - 1) %% length(feature_colors)) + 1]
        auc_labels <- c(auc_labels, sprintf("%s (AUC = %.3f)",
                                            gsub("_", " ", feat),
                                            individual_rocs[[feat]]$auc))
        i <- i + 1
      }

      # Order factor so Combined Model is first
      model_order <- c("Combined Model", names(individual_rocs))
      roc_data$model <- factor(roc_data$model, levels = model_order)
      roc_data <- roc_data[order(roc_data$model, roc_data$fpr, roc_data$tpr), ]

      # Create plot
      p <- ggplot2::ggplot(roc_data, ggplot2::aes(x = fpr, y = tpr, color = model, linetype = model)) +
        ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "gray50") +
        ggplot2::scale_color_manual(values = colors, labels = auc_labels) +
        ggplot2::scale_linetype_manual(values = c("Combined Model" = "solid",
                                                   setNames(rep("dashed", length(individual_rocs)),
                                                            names(individual_rocs))),
                                        labels = auc_labels) +
        ggplot2::labs(
          title = "ROC Comparison: Combined Model vs Individual Features",
          subtitle = "Combined model outperforms any single feature",
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)",
          color = "Model/Feature",
          linetype = "Model/Feature"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = c(0.7, 0.25),
          legend.background = ggplot2::element_rect(fill = "white", color = "gray80"),
          legend.key.width = ggplot2::unit(1.5, "cm")
        ) +
        ggplot2::coord_equal()

      path <- file.path(output_dir, "roc_comparison_individual_features.pdf")
      save_plot(path, p, width = 10, height = 10)
      figures$roc_comparison <- path

    }, error = function(e) {
      log_warning(sprintf("ROC comparison plot failed: %s", e$message))
    })
  }
  # 2. Feature importance (scaled, showing all model features)
  if (!is.null(prediction_results$importance) &&
      is.data.frame(prediction_results$importance)) {
    tryCatch({
      imp_df <- prediction_results$importance

      # Ensure importance column exists (calculate from coefficient if needed)
      if (!"importance" %in% names(imp_df) && "coefficient" %in% names(imp_df)) {
        imp_df$importance <- abs(imp_df$coefficient)
      }

      # Ensure feature column exists
      if (!"feature" %in% names(imp_df)) {
        if ("term" %in% names(imp_df)) {
          imp_df$feature <- imp_df$term
        } else {
          imp_df$feature <- rownames(imp_df)
        }
      }

      # Ensure coefficient column exists for direction
      if (!"coefficient" %in% names(imp_df)) {
        imp_df$coefficient <- imp_df$importance
      }

      # Include ALL features_used in the model, even those regularized to zero
      if (!is.null(prediction_results$features_used)) {
        all_features <- prediction_results$features_used
        missing_features <- setdiff(all_features, imp_df$feature)
        if (length(missing_features) > 0) {
          zero_df <- tibble::tibble(
            feature = missing_features,
            coefficient = 0,
            importance = 0
          )
          # Bind only columns that exist in both
          shared_cols <- intersect(names(imp_df), names(zero_df))
          imp_df <- dplyr::bind_rows(imp_df[, shared_cols], zero_df[, shared_cols])
        }
      }

      # Prepare for plotting - keep all features
      imp_df <- imp_df %>%
        dplyr::filter(!is.na(importance)) %>%
        dplyr::arrange(dplyr::desc(importance)) %>%
        head(15) %>%
        dplyr::mutate(
          feature_label = gsub("_resid$", "", feature),
          feature_label = gsub("_", " ", feature_label),
          feature_label = tools::toTitleCase(feature_label),
          direction = dplyr::case_when(
            coefficient > 0  ~ "Higher = More Risk",
            coefficient < 0  ~ "Higher = Less Risk",
            TRUE             ~ "Regularized to Zero"
          ),
          # Scale importance to 0-100 for readability
          importance_scaled = if (max(importance) > 0) {
            100 * importance / max(importance)
          } else {
            importance
          }
        )

      if (nrow(imp_df) > 0) {
        risk_cols <- get_colors("risk_direction", cfg)
        # Add a neutral color for zero-coefficient features
        fill_vals <- c(risk_cols, "Regularized to Zero" = "#999999")

        p <- ggplot2::ggplot(imp_df, ggplot2::aes(x = reorder(feature_label, importance_scaled),
                                                    y = importance_scaled, fill = direction)) +
          ggplot2::geom_col(width = 0.7) +
          ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", importance)),
                             hjust = -0.15, size = 3.2) +
          ggplot2::coord_flip(clip = "off") +
          ggplot2::scale_fill_manual(values = fill_vals,
                                     drop = FALSE) +
          ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.25))) +
          ggplot2::labs(
            x = "",
            y = "Relative Importance (%)",
            fill = "Effect Direction"
          ) +
          theme_tcr() +
          ggplot2::theme(
            legend.position = "bottom",
            plot.title = ggplot2::element_blank(),
            plot.subtitle = ggplot2::element_blank()
          )

        # Create output directory if needed
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

        path <- file.path(output_dir, "feature_importance.pdf")
        save_plot(path, p, width = 7, height = 4)
        figures$feature_importance <- path
        log_message(sprintf("  Saved feature importance plot: %s", basename(path)))
      } else {
        log_warning("  No feature importance values to plot")
      }

    }, error = function(e) {
      log_warning(sprintf("  Feature importance plot failed: %s", e$message))
    })
  } else {
    log_message("  No feature importance data available for plotting")
  }

  # 3. Calibration plot
  if (!is.null(prediction_results$calibration)) {
    tryCatch({
      cal_df <- prediction_results$calibration %>%
        dplyr::filter(!is.na(mean_predicted), !is.na(mean_actual))

      if (nrow(cal_df) > 0) {
        p <- ggplot2::ggplot(cal_df, ggplot2::aes(x = mean_predicted, y = mean_actual)) +
          ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
          ggplot2::geom_point(ggplot2::aes(size = n), color = get_colors("model", cfg)["Combined"], alpha = 0.7) +
          ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE, color = get_colors("model", cfg)["Network-Only"]) +
          ggplot2::scale_size_continuous(range = c(2, 8)) +
          ggplot2::labs(
            title = "Model Calibration Plot",
            subtitle = sprintf("Brier score = %.3f (lower is better)", prediction_results$brier_score),
            x = "Predicted Probability of Rejection",
            y = "Observed Proportion of Rejection",
            size = "N observations",
            caption = "Perfect calibration lies on dashed diagonal"
          ) +
          theme_tcr() +
          ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1))

        path <- file.path(output_dir, "calibration_plot.pdf")
        save_plot(path, p, width = 8, height = 8)
        figures$calibration <- path
      }
    }, error = function(e) NULL)
  }

  # 4. Predicted probability distribution (density)
  if (!is.null(prediction_results$patient_predictions)) {
    tryCatch({
      pred_df <- prediction_results$patient_predictions

      binary_cols <- get_colors("binary_outcome", cfg)

      p <- ggplot2::ggplot(pred_df, ggplot2::aes(x = predicted_prob, fill = status_3mo)) +
        ggplot2::geom_density(alpha = 0.5, color = NA) +
        ggplot2::geom_rug(ggplot2::aes(color = status_3mo), alpha = 0.7, length = ggplot2::unit(0.03, "npc")) +
        ggplot2::geom_vline(xintercept = prediction_results$optimal_threshold,
                            linetype = "dashed", color = "grey30", linewidth = 0.8) +
        ggplot2::annotate("text",
                          x = prediction_results$optimal_threshold + 0.02,
                          y = Inf, vjust = 1.5, hjust = 0,
                          label = sprintf("Threshold = %.3f", prediction_results$optimal_threshold),
                          size = 3.2, color = "grey30") +
        ggplot2::scale_fill_manual(values = binary_cols) +
        ggplot2::scale_color_manual(values = binary_cols, guide = "none") +
        ggplot2::labs(
          x = "Predicted Probability of Rejection",
          y = "Density",
          fill = "Actual Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      path <- file.path(output_dir, "predicted_probability_distribution.pdf")
      save_plot(path, p, width = 7, height = 5)
      figures$prob_dist <- path

    }, error = function(e) NULL)
  }

  # 5. Performance metrics bar chart
  if (!is.null(prediction_results$auc)) {
    tryCatch({
      metrics_df <- data.frame(
        Metric = c("AUC", "Sensitivity", "Specificity", "Brier Score"),
        Value = c(
          prediction_results$auc,
          prediction_results$sensitivity,
          prediction_results$specificity,
          1 - prediction_results$brier_score  # Invert so higher = better
        ),
        Label = c(
          sprintf("%.3f", prediction_results$auc),
          sprintf("%.1f%%", prediction_results$sensitivity * 100),
          sprintf("%.1f%%", prediction_results$specificity * 100),
          sprintf("%.3f", prediction_results$brier_score)
        )
      )

      p <- ggplot2::ggplot(metrics_df, ggplot2::aes(x = Metric, y = Value, fill = Metric)) +
        ggplot2::geom_col(alpha = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = Label), vjust = -0.5, size = 4) +
        ggplot2::scale_fill_viridis_d() +
        ggplot2::labs(
          title = "Model Performance Summary",
          subtitle = sprintf("EPV = %.1f | %d features | %d patients",
                             prediction_results$epv,
                             length(prediction_results$features_used),
                             prediction_results$n_samples),
          x = "",
          y = "Value",
          caption = "AUC/Sens/Spec: higher is better | Brier: lower is better (shown as 1-Brier)"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none") +
        ggplot2::ylim(0, 1.15)

      path <- file.path(output_dir, "model_performance_summary.pdf")
      save_plot(path, p, width = 8, height = 6)
      figures$performance_summary <- path

    }, error = function(e) NULL)
  }

  # ==========================================================================
  # 6. CONFUSION MATRIX VISUALIZATION
  # ==========================================================================
  if (!is.null(prediction_results$patient_predictions) &&
      !is.null(prediction_results$optimal_threshold)) {
    tryCatch({
      pred_df <- prediction_results$patient_predictions
      threshold <- prediction_results$optimal_threshold

      # Create confusion matrix data
      # NOTE: predicted_prob is oriented so higher = NonStable (corrected in evaluate_model)
      pred_df <- pred_df %>%
        dplyr::mutate(
          predicted_class = ifelse(predicted_prob >= threshold, "Non-Stable", "Stable"),
          predicted_class = factor(predicted_class, levels = c("Stable", "Non-Stable")),
          actual_class = status_3mo
        )

      # Calculate confusion matrix
      conf_matrix <- table(Predicted = pred_df$predicted_class, Actual = pred_df$actual_class)

      # Convert to long format for ggplot
      conf_df <- as.data.frame(conf_matrix)
      conf_df$Percentage <- round(100 * conf_df$Freq / sum(conf_df$Freq), 1)

      p <- ggplot2::ggplot(conf_df, ggplot2::aes(x = Actual, y = Predicted, fill = Freq)) +
        ggplot2::geom_tile(color = "white", linewidth = 2) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%d\n(%.1f%%)", Freq, Percentage)),
                           size = 5.5, fontface = "bold") +
        ggplot2::scale_fill_gradient(low = "white", high = "#0072B2", guide = "none") +
        ggplot2::labs(
          x = "Actual Outcome",
          y = "Predicted Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        ) +
        ggplot2::coord_equal()

      path <- file.path(output_dir, "confusion_matrix.pdf")
      save_plot(path, p, width = 5.5, height = 5)
      figures$confusion_matrix <- path
      log_message("  Created confusion matrix visualization")

    }, error = function(e) {
      log_warning(sprintf("  Confusion matrix failed: %s", e$message))
    })
  }

  # ==========================================================================
  # 7. DECISION BOUNDARY VISUALIZATION (Feature Space Plot)
  # ==========================================================================
  if (!is.null(prediction_results$patient_predictions) &&
      !is.null(prediction_results$feature_matrix) &&
      !is.null(prediction_results$features_used) &&
      length(prediction_results$features_used) >= 2) {
    tryCatch({
      # Get top 2 features for 2D visualization
      features_used <- prediction_results$features_used
      X <- prediction_results$feature_matrix

      # Use first 2 features (or top 2 by importance if available)
      if (!is.null(prediction_results$importance) && nrow(prediction_results$importance) >= 2) {
        top_features <- prediction_results$importance %>%
          dplyr::arrange(dplyr::desc(importance)) %>%
          head(2) %>%
          dplyr::pull(feature)
        top_features <- intersect(top_features, colnames(X))
        if (length(top_features) < 2) {
          top_features <- colnames(X)[1:min(2, ncol(X))]
        }
      } else {
        top_features <- colnames(X)[1:min(2, ncol(X))]
      }

      if (length(top_features) >= 2) {
        pred_df <- prediction_results$patient_predictions
        valid_idx <- !is.na(pred_df$predicted_prob)
        X_valid <- X[valid_idx, ]

        # Create feature space data
        feature_space_df <- data.frame(
          feature1 = X_valid[, top_features[1]],
          feature2 = X_valid[, top_features[2]],
          predicted_prob = pred_df$predicted_prob[valid_idx],
          actual_outcome = pred_df$status_3mo[valid_idx]
        )

        p <- ggplot2::ggplot(feature_space_df,
                              ggplot2::aes(x = feature1, y = feature2)) +
          ggplot2::geom_point(ggplot2::aes(color = predicted_prob, shape = actual_outcome),
                              size = 4, alpha = 0.8) +
          ggplot2::scale_color_viridis_c(option = "D", name = "Predicted\nProbability") +
          ggplot2::scale_shape_manual(values = c("Stable" = 16, "Non-Stable" = 17),
                                       name = "Actual\nOutcome") +
          ggplot2::labs(
            title = "Feature Space: Top 2 Predictive Features",
            subtitle = "Color = predicted probability, Shape = actual outcome",
            x = gsub("_", " ", top_features[1]),
            y = gsub("_", " ", top_features[2])
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "right")

        path <- file.path(output_dir, "feature_space_top2.pdf")
        save_plot(path, p, width = 10, height = 8)
        figures$feature_space <- path
        log_message("  Created feature space visualization")
      }
    }, error = function(e) {
      log_warning(sprintf("  Feature space plot failed: %s", e$message))
    })
  }

  # ==========================================================================
  # 8. PARTIAL DEPENDENCE PLOTS (Individual Feature Effects)
  # ==========================================================================
  if (!is.null(prediction_results$feature_matrix) &&
      !is.null(prediction_results$y_true) &&
      !is.null(prediction_results$features_used)) {
    tryCatch({
      X <- prediction_results$feature_matrix
      y_true <- prediction_results$y_true
      features_used <- prediction_results$features_used

      # Create individual feature effect plots for top features
      n_features <- min(4, length(features_used))

      if (n_features > 0) {
        feature_plots <- list()

        for (i in 1:n_features) {
          feat <- features_used[i]
          if (!feat %in% colnames(X)) next

          feat_vals <- X[, feat]
          valid_idx <- !is.na(feat_vals)

          plot_df <- data.frame(
            feature_value = feat_vals[valid_idx],
            outcome = factor(ifelse(y_true[valid_idx] == 1, "Non-Stable", "Stable"),
                             levels = c("Stable", "Non-Stable"))
          )

          # Calculate AUC for this single feature
          single_auc <- tryCatch({
            roc_obj <- pROC::roc(plot_df$outcome, plot_df$feature_value, quiet = TRUE, direction = "<")
            round(pROC::auc(roc_obj), 3)
          }, error = function(e) NA)

          p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = outcome, y = feature_value, fill = outcome)) +
            ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
            ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
            ggplot2::scale_fill_manual(values = get_colors("binary_outcome", cfg)) +
            ggplot2::labs(
              title = gsub("_", " ", tools::toTitleCase(feat)),
              subtitle = sprintf("Single-feature AUC = %.3f", single_auc),
              x = "",
              y = "Value"
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none")

          path <- file.path(output_dir, sprintf("feature_effect_%s.pdf", gsub("_resid", "", feat)))
          save_plot(path, p, width = 6, height = 5)
          feature_plots[[feat]] <- path
        }

        figures$feature_effects <- feature_plots
        log_message(sprintf("  Created %d individual feature effect plots", length(feature_plots)))
      }
    }, error = function(e) {
      log_warning(sprintf("  Feature effect plots failed: %s", e$message))
    })
  }

  # ==========================================================================
  # 9. PREDICTION WATERFALL PLOT (Individual Patient Breakdown)
  # ==========================================================================
  if (!is.null(prediction_results$patient_predictions) &&
      !is.null(prediction_results$importance) &&
      nrow(prediction_results$importance) > 0) {
    tryCatch({
      pred_df <- prediction_results$patient_predictions
      imp_df <- prediction_results$importance

      # Show top 5 best and worst predictions
      pred_sorted <- pred_df %>%
        dplyr::arrange(dplyr::desc(predicted_prob)) %>%
        dplyr::mutate(rank = 1:dplyr::n())

      n_patients <- nrow(pred_sorted)
      n_show <- min(5, floor(n_patients / 2))

      if (n_show >= 2) {
        # Top predictions (highest risk) and bottom predictions (lowest risk)
        extreme_preds <- rbind(
          pred_sorted %>% head(n_show) %>% dplyr::mutate(category = "Highest Risk"),
          pred_sorted %>% tail(n_show) %>% dplyr::mutate(category = "Lowest Risk")
        )

        p <- ggplot2::ggplot(extreme_preds,
                              ggplot2::aes(x = reorder(sample_id, -predicted_prob),
                                           y = predicted_prob, fill = actual_outcome)) +
          ggplot2::geom_col(alpha = 0.8) +
          ggplot2::geom_hline(yintercept = prediction_results$optimal_threshold,
                              linetype = "dashed", color = get_colors("model", cfg)["Network-Only"], linewidth = 1) +
          ggplot2::facet_wrap(~category, scales = "free_x") +
          ggplot2::scale_fill_manual(values = get_colors("binary_outcome", cfg)) +
          ggplot2::labs(
            title = "Individual Patient Predictions",
            subtitle = "Top and bottom predicted risk patients",
            x = "Patient",
            y = "Predicted Probability of Non-Stable",
            fill = "Actual Outcome"
          ) +
          theme_tcr() +
          ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8))

        path <- file.path(output_dir, "individual_predictions.pdf")
        save_plot(path, p, width = 12, height = 6)
        figures$individual_predictions <- path
        log_message("  Created individual patient predictions plot")
      }
    }, error = function(e) {
      log_warning(sprintf("  Individual predictions plot failed: %s", e$message))
    })
  }

  # ==========================================================================
  # 10. MODEL SUMMARY DASHBOARD
  # ==========================================================================
  if (!is.null(prediction_results$auc) && !is.null(prediction_results$features_used)) {
    tryCatch({
      # Create a summary text plot
      summary_text <- c(
        sprintf("Model: Elastic Net (alpha = 0.5)"),
        sprintf("Validation: repeated stratified k-fold CV"),
        "",
        sprintf("Sample Size: %d patients", prediction_results$n_samples),
        sprintf("Events (Non-Stable): %d (%.1f%%)",
                prediction_results$n_events,
                100 * prediction_results$n_events / prediction_results$n_samples),
        sprintf("Features: %d", length(prediction_results$features_used)),
        sprintf("EPV: %.1f", prediction_results$epv),
        "",
        "Performance Metrics:",
        sprintf("  CV-AUC: %.3f (95%% CI: %.3f - %.3f)",
                prediction_results$auc, prediction_results$ci[1], prediction_results$ci[3]),
        sprintf("  Brier Score: %.3f", prediction_results$brier_score),
        sprintf("  Sensitivity: %.1f%%", prediction_results$sensitivity * 100),
        sprintf("  Specificity: %.1f%%", prediction_results$specificity * 100),
        "",
        "Features Used:",
        paste(" ", prediction_results$features_used, collapse = "\n")
      )

      # Create a simple text grob plot
      p <- ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 1, label = paste(summary_text, collapse = "\n"),
                          hjust = 0, vjust = 1, size = 4, family = "mono") +
        ggplot2::theme_void() +
        ggplot2::xlim(-0.1, 1) +
        ggplot2::ylim(0, 1.1) +
        ggplot2::labs(title = "Predictive Model Summary") +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14),
          plot.margin = ggplot2::margin(20, 20, 20, 20)
        )

      path <- file.path(output_dir, "model_summary.pdf")
      save_plot(path, p, width = 8, height = 10)
      figures$model_summary <- path
      log_message("  Created model summary dashboard")

    }, error = function(e) {
      log_warning(sprintf("  Model summary failed: %s", e$message))
    })
  }

  figures
}




# ==============================================================================
# INDUCTION THERAPY ANALYSIS FIGURES
# ==============================================================================

# Induction colors are now loaded from config via get_colors("induction", cfg)
# Legacy constant for backward compatibility - will be overwritten by init_colors_from_config()

#' Generate comprehensive induction therapy analysis figures
#'
#' Creates visualizations comparing network metrics across induction therapies:
#' - Campath (alemtuzumab): T-cell depleting antibody
#' - Simulect (basiliximab): IL-2 receptor antagonist
#' - Solumedrol: Corticosteroid only (minimal induction)
#'
#' @param plot_df Data frame with unified metrics
#' @param output_dir Output directory
#' @return List of figure paths
generate_induction_figures <- function(plot_df, output_dir) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  # Check if induction column exists
  if (!"induction" %in% names(plot_df)) {
    log_message("  Induction column not found - skipping induction analysis")
    return(figures)
  }

  # Prepare induction data
  induction_df <- plot_df %>%
    dplyr::filter(!is.na(induction), induction != "") %>%
    dplyr::mutate(
      induction = factor(induction, levels = c("campath", "simulect", "solumedrol")),
      induction_label = dplyr::case_when(
        induction == "campath" ~ "Campath\n(T-cell depleting)",
        induction == "simulect" ~ "Simulect\n(IL-2R antagonist)",
        induction == "solumedrol" ~ "Solumedrol\n(Steroid only)",
        TRUE ~ as.character(induction)
      )
    )

  if (nrow(induction_df) < 10) {
    log_message("  Insufficient induction data - skipping")
    return(figures)
  }

  log_message(sprintf("  Analyzing induction effects: %d samples", nrow(induction_df)))
  log_message(sprintf("    Campath: %d, Simulect: %d, Solumedrol: %d",
                      sum(induction_df$induction == "campath", na.rm = TRUE),
                      sum(induction_df$induction == "simulect", na.rm = TRUE),
                      sum(induction_df$induction == "solumedrol", na.rm = TRUE)))

  # ===========================================================================
  # 1. Network metrics by induction type - COMPREHENSIVE
  # ===========================================================================

  # Use all available metrics
  all_metrics <- get_all_network_metrics()
  available_metrics <- intersect(all_metrics, names(induction_df))

  log_message(sprintf("  Plotting %d metrics for induction analysis", length(available_metrics)))

  for (metric in available_metrics) {
    # Mixed-effects test across induction types (accounts for repeated measures)
    mixed_p_val <- tryCatch({
      compute_mixed_p(induction_df, metric, "induction")
    }, error = function(e) NA_real_)

    if (is.na(mixed_p_val)) next

    # Pairwise comparisons
    pairwise <- tryCatch({
      pairwise.wilcox.test(induction_df[[metric]], induction_df$induction,
                           p.adjust.method = "BH")
    }, error = function(e) NULL)

    p <- ggplot2::ggplot(induction_df, ggplot2::aes(x = induction, y = .data[[metric]], fill = induction)) +
      ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
      ggplot2::scale_fill_manual(values = INDUCTION_COLORS) +
      ggplot2::scale_x_discrete(labels = c(
        "campath" = "Campath\n(T-cell depleting)",
        "simulect" = "Simulect\n(IL-2R antagonist)",
        "solumedrol" = "Solumedrol\n(Steroid only)"
      )) +
      ggplot2::labs(
        title = sprintf("%s by Induction Therapy", gsub("_", " ", tools::toTitleCase(metric))),
        subtitle = sprintf("Mixed-model p = %.4f", mixed_p_val),
        x = "Induction Therapy",
        y = gsub("_", " ", tools::toTitleCase(metric)),
        caption = "Different immunosuppression strategies affect TCR network structure"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add significance brackets if applicable
    if (requireNamespace("ggsignif", quietly = TRUE) && !is.null(pairwise)) {
      # Extract significant pairs
      sig_pairs <- which(pairwise$p.value < 0.1, arr.ind = TRUE)
      if (nrow(sig_pairs) > 0) {
        comparisons <- lapply(1:nrow(sig_pairs), function(i) {
          c(rownames(pairwise$p.value)[sig_pairs[i, 1]],
            colnames(pairwise$p.value)[sig_pairs[i, 2]])
        })
        annotations <- sapply(1:nrow(sig_pairs), function(i) {
          pval <- pairwise$p.value[sig_pairs[i, 1], sig_pairs[i, 2]]
          ifelse(pval < 0.01, "**", ifelse(pval < 0.05, "*", "n.s."))
        })
        if (length(comparisons) > 0) {
          p <- p + ggsignif::geom_signif(
            comparisons = comparisons,
            annotations = annotations,
            step_increase = 0.1
          )
        }
      }
    }

    path <- file.path(output_dir, sprintf("induction_%s.pdf", metric))
    save_plot(path, p, width = 10, height = 7)
    figures[[paste0("induction_", metric)]] <- path
  }

  # ===========================================================================
  # 2. Induction x Tissue interaction
  # ===========================================================================

  if ("tissue" %in% names(induction_df) && "density" %in% names(induction_df)) {
    p <- ggplot2::ggplot(induction_df,
                          ggplot2::aes(x = tissue, y = density, fill = induction)) +
      ggplot2::geom_boxplot(alpha = 0.7, position = ggplot2::position_dodge(0.8)) +
      ggplot2::scale_fill_manual(values = INDUCTION_COLORS,
                                  labels = c("Campath", "Simulect", "Solumedrol")) +
      ggplot2::facet_wrap(~ tissue, scales = "free_x") +
      ggplot2::labs(
        title = "Network Density by Induction and Tissue",
        subtitle = "Induction effects may differ between PBMC and Kidney",
        x = "Tissue",
        y = "Network Density",
        fill = "Induction"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "induction_tissue_interaction.pdf")
    save_plot(path, p, width = 12, height = 6)
    figures$induction_tissue <- path
  }

  # ===========================================================================
  # 3. Induction x Timepoint trajectory
  # ===========================================================================

  if ("timepoint" %in% names(induction_df) && "density" %in% names(induction_df)) {
    # Summarize by timepoint and induction
    trajectory_summary <- induction_df %>%
      dplyr::filter(tissue == "PBMC") %>%  # Focus on PBMC for longitudinal
      dplyr::group_by(induction, timepoint) %>%
      dplyr::summarise(
        mean_density = mean(density, na.rm = TRUE),
        se_density = sd(density, na.rm = TRUE) / sqrt(dplyr::n()),
        n = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::filter(n >= 3)  # Require at least 3 observations

    if (nrow(trajectory_summary) >= 6) {
      p <- ggplot2::ggplot(trajectory_summary,
                            ggplot2::aes(x = timepoint, y = mean_density,
                                         color = induction, group = induction)) +
        ggplot2::geom_line(linewidth = 1.2) +
        ggplot2::geom_point(size = 3) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_density - se_density,
                                             ymax = mean_density + se_density),
                                width = 0.3) +
        ggplot2::scale_color_manual(values = INDUCTION_COLORS,
                                     labels = c("Campath", "Simulect", "Solumedrol")) +
        ggplot2::labs(
          title = "Network Density Trajectory by Induction Type (PBMC)",
          subtitle = "Mean \u00B1 SE over time post-transplant",
          x = "Months Post-Transplant",
          y = "Network Density",
          color = "Induction"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "induction_temporal_trajectory.pdf")
      save_plot(path, p, width = 10, height = 6)
      figures$induction_temporal <- path
    }
  }

  # ===========================================================================
  # 3b. Induction x Timepoint x Tissue - COMPREHENSIVE
  # ===========================================================================

  log_message("  Generating induction x time trajectories split by tissue...")

  # Key metrics to analyze for induction x time x tissue
  trajectory_metrics <- c("density", "modularity", "mean_degree", "giant_comp_frac",
                          "global_clust_coef", "degree_entropy", "n_communities")
  available_traj_metrics <- intersect(trajectory_metrics, names(induction_df))

  for (metric in available_traj_metrics) {
    # Filter data for this metric
    metric_df <- induction_df %>%
      dplyr::filter(!is.na(.data[[metric]]), !is.na(timepoint), !is.na(tissue))

    if (nrow(metric_df) < 20) next

    # Calculate mixed-model p-values for induction effect, time effect, and interaction
    stat_results <- tryCatch({
      formula_str <- paste0(metric, " ~ induction * factor(timepoint) + tissue + log_n_nodes + (1|sample_id)")
      model <- lme4::lmer(as.formula(formula_str), data = metric_df, REML = FALSE)
      anova_res <- car::Anova(model, type = "III")

      list(
        induction_p = extract_anova_p(anova_res, "induction"),
        time_p = extract_anova_p(anova_res, "factor(timepoint)"),
        interaction_p = extract_anova_p(anova_res, "induction:factor(timepoint)")
      )
    }, error = function(e) list(induction_p = NA, time_p = NA, interaction_p = NA))

    # Summarize by timepoint, induction, and tissue
    traj_summary <- metric_df %>%
      dplyr::group_by(induction, timepoint, tissue) %>%
      dplyr::summarise(
        mean_val = mean(.data[[metric]], na.rm = TRUE),
        se_val = sd(.data[[metric]], na.rm = TRUE) / sqrt(dplyr::n()),
        n = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::filter(n >= 2)

    if (nrow(traj_summary) < 8) next

    # Create faceted trajectory plot with statistics
    p <- ggplot2::ggplot(traj_summary,
                          ggplot2::aes(x = timepoint, y = mean_val,
                                       color = induction, group = induction)) +
      ggplot2::geom_line(linewidth = 1.2) +
      ggplot2::geom_point(size = 3) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_val - se_val,
                                           ymax = mean_val + se_val),
                              width = 0.5, alpha = 0.7) +
      ggplot2::scale_color_manual(values = INDUCTION_COLORS,
                                   labels = c("Campath", "Simulect", "Solumedrol")) +
      ggplot2::facet_wrap(~ tissue, scales = "free_y") +
      ggplot2::labs(
        title = sprintf("%s Trajectory by Induction Type",
                       gsub("_", " ", tools::toTitleCase(metric))),
        subtitle = sprintf("Induction p=%.3f | Time p=%.3f | Interaction p=%.3f (mixed-model)",
                          stat_results$induction_p %||% NA,
                          stat_results$time_p %||% NA,
                          stat_results$interaction_p %||% NA),
        x = "Months Post-Transplant",
        y = gsub("_", " ", tools::toTitleCase(metric)),
        color = "Induction Therapy"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, sprintf("induction_time_tissue_%s.pdf", metric))
    save_plot(path, p, width = 12, height = 6)
    figures[[paste0("induction_time_tissue_", metric)]] <- path
  }

  # Create comprehensive panel showing all key metrics together
  if (length(available_traj_metrics) >= 4) {
    # Calculate normalized trajectories for multi-metric comparison
    traj_all <- induction_df %>%
      dplyr::select(induction, timepoint, tissue, dplyr::all_of(available_traj_metrics)) %>%
      dplyr::filter(!is.na(timepoint), !is.na(tissue)) %>%
      tidyr::pivot_longer(cols = dplyr::all_of(available_traj_metrics),
                          names_to = "metric", values_to = "value") %>%
      dplyr::filter(!is.na(value)) %>%
      dplyr::group_by(induction, timepoint, tissue, metric) %>%
      dplyr::summarise(
        mean_val = mean(value, na.rm = TRUE),
        se_val = sd(value, na.rm = TRUE) / sqrt(dplyr::n()),
        n = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::filter(n >= 2)

    # Normalize within each metric for comparable scales
    traj_all <- traj_all %>%
      dplyr::group_by(metric) %>%
      dplyr::mutate(
        mean_scaled = (mean_val - mean(mean_val, na.rm = TRUE)) / sd(mean_val, na.rm = TRUE)
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        metric = factor(gsub("_", " ", tools::toTitleCase(metric)))
      )

    # PBMC panel
    traj_pbmc <- traj_all %>% dplyr::filter(tissue == "PBMC")
    if (nrow(traj_pbmc) > 0) {
      p_pbmc <- ggplot2::ggplot(traj_pbmc,
                                 ggplot2::aes(x = timepoint, y = mean_scaled,
                                              color = induction, group = induction)) +
        ggplot2::geom_line(linewidth = 1) +
        ggplot2::geom_point(size = 2) +
        ggplot2::scale_color_manual(values = INDUCTION_COLORS,
                                     labels = c("Campath", "Simulect", "Solumedrol")) +
        ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 4) +
        ggplot2::labs(
          title = "Network Metric Trajectories by Induction Type - PBMC",
          subtitle = "Z-scored values over time post-transplant",
          x = "Months Post-Transplant",
          y = "Z-score (within metric)",
          color = "Induction"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom",
                       strip.text = ggplot2::element_text(size = 9))

      path <- file.path(output_dir, "induction_time_all_metrics_PBMC.pdf")
      save_plot(path, p_pbmc, width = 14, height = 8)
      figures$induction_time_all_pbmc <- path
    }

    # Kidney panel
    traj_kidney <- traj_all %>% dplyr::filter(tissue == "Kidney")
    if (nrow(traj_kidney) > 0) {
      p_kidney <- ggplot2::ggplot(traj_kidney,
                                   ggplot2::aes(x = timepoint, y = mean_scaled,
                                                color = induction, group = induction)) +
        ggplot2::geom_line(linewidth = 1) +
        ggplot2::geom_point(size = 2) +
        ggplot2::scale_color_manual(values = INDUCTION_COLORS,
                                     labels = c("Campath", "Simulect", "Solumedrol")) +
        ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 4) +
        ggplot2::labs(
          title = "Network Metric Trajectories by Induction Type - Kidney",
          subtitle = "Z-scored values over time post-transplant",
          x = "Months Post-Transplant",
          y = "Z-score (within metric)",
          color = "Induction"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom",
                       strip.text = ggplot2::element_text(size = 9))

      path <- file.path(output_dir, "induction_time_all_metrics_Kidney.pdf")
      save_plot(path, p_kidney, width = 14, height = 8)
      figures$induction_time_all_kidney <- path
    }
  }

  # ===========================================================================
  # 4. Induction x Clinical Outcome
  # ===========================================================================

  if ("status_3mo" %in% names(induction_df)) {
    # Cross-tabulation
    outcome_table <- table(induction_df$induction, induction_df$status_3mo)

    # Chi-square test
    chi_test <- tryCatch({
      chisq.test(outcome_table)
    }, error = function(e) NULL)

    # Proportion plot
    outcome_props <- induction_df %>%
      dplyr::count(induction, status_3mo) %>%
      dplyr::group_by(induction) %>%
      dplyr::mutate(
        prop = n / sum(n),
        total = sum(n)
      ) %>%
      dplyr::ungroup()

    p <- ggplot2::ggplot(outcome_props, ggplot2::aes(x = induction, y = prop, fill = status_3mo)) +
      ggplot2::geom_col(position = "fill", alpha = 0.85) +
      ggplot2::geom_text(ggplot2::aes(label = n), position = ggplot2::position_fill(vjust = 0.5),
                          color = "white", fontface = "bold", size = 4) +
      ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
      ggplot2::scale_x_discrete(labels = c(
        "campath" = "Campath",
        "simulect" = "Simulect",
        "solumedrol" = "Solumedrol"
      )) +
      ggplot2::scale_y_continuous(labels = scales::percent) +
      ggplot2::labs(
        title = "Clinical Outcome Distribution by Induction Therapy",
        subtitle = sprintf("Chi-square test: p = %.4f",
                           if (!is.null(chi_test)) chi_test$p.value else NA),
        x = "Induction Therapy",
        y = "Proportion of Samples",
        fill = "Outcome"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "induction_outcome_distribution.pdf")
    save_plot(path, p, width = 10, height = 6)
    figures$induction_outcome <- path

    # Patient-level outcome (one observation per patient)
    patient_outcomes <- induction_df %>%
      dplyr::filter(timepoint == 0, tissue == "PBMC") %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      dplyr::count(induction, status_3mo) %>%
      dplyr::group_by(induction) %>%
      dplyr::mutate(
        prop = n / sum(n),
        total = sum(n)
      ) %>%
      dplyr::ungroup()

    if (nrow(patient_outcomes) > 0) {
      p2 <- ggplot2::ggplot(patient_outcomes,
                            ggplot2::aes(x = induction, y = prop, fill = status_3mo)) +
        ggplot2::geom_col(position = "fill", alpha = 0.85) +
        ggplot2::geom_text(ggplot2::aes(label = n), position = ggplot2::position_fill(vjust = 0.5),
                            color = "white", fontface = "bold", size = 4) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::scale_x_discrete(labels = c(
          "campath" = "Campath",
          "simulect" = "Simulect",
          "solumedrol" = "Solumedrol"
        )) +
        ggplot2::scale_y_continuous(labels = scales::percent) +
        ggplot2::labs(
          title = "Clinical Outcome by Induction Therapy (Patient-Level)",
          subtitle = "Pre-transplant samples only - one per patient",
          x = "Induction Therapy",
          y = "Proportion of Patients",
          fill = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "induction_outcome_patient_level.pdf")
      save_plot(path, p2, width = 10, height = 6)
      figures$induction_outcome_patient <- path
    }
  }

  # ===========================================================================
  # 5. Induction effects on DRTC fractions
  # ===========================================================================

  drtc_cols <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction")
  available_drtc <- intersect(drtc_cols, names(induction_df))

  for (drtc_col in available_drtc) {
    valid_data <- induction_df %>% dplyr::filter(!is.na(.data[[drtc_col]]))

    if (nrow(valid_data) < 10) next

    mixed_p_drtc <- tryCatch({
      compute_mixed_p(valid_data, drtc_col, "induction")
    }, error = function(e) NA_real_)

    p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = induction, y = .data[[drtc_col]], fill = induction)) +
      ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
      ggplot2::scale_fill_manual(values = INDUCTION_COLORS) +
      ggplot2::scale_x_discrete(labels = c(
        "campath" = "Campath",
        "simulect" = "Simulect",
        "solumedrol" = "Solumedrol"
      )) +
      ggplot2::labs(
        title = sprintf("%s by Induction Therapy", gsub("_", " ", drtc_col)),
        subtitle = sprintf("Mixed-model p = %.4f", mixed_p_drtc),
        x = "Induction Therapy",
        y = gsub("_", " ", drtc_col),
        caption = "Donor-reactive T cells may be differently affected by induction type"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add BH-corrected pairwise comparisons
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      signif_layers <- add_bh_corrected_comparisons(
        valid_data, drtc_col, "induction"
      )
      if (!is.null(signif_layers)) {
        for (layer in signif_layers) p <- p + layer
      }
    }

    path <- file.path(output_dir, sprintf("induction_%s.pdf", drtc_col))
    save_plot(path, p, width = 10, height = 8)
    figures[[paste0("induction_", drtc_col)]] <- path
  }

  # ===========================================================================
  # 6. Summary heatmap: Induction effects across metrics
  # ===========================================================================

  summary_metrics <- c("density", "modularity", "mean_degree", "giant_comp_frac",
                       "global_clust_coef", "CD8_DRTC_fraction", "CD4_DRTC_fraction")
  available_summary <- intersect(summary_metrics, names(induction_df))

  if (length(available_summary) >= 3) {
    # Calculate standardized means by induction
    induction_means <- induction_df %>%
      dplyr::group_by(induction) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(available_summary),
                      ~mean(., na.rm = TRUE), .names = "{.col}_mean"),
        n = dplyr::n(),
        .groups = "drop"
      )

    # Calculate mixed-model p-values for each metric
    kw_pvals <- sapply(available_summary, function(m) {
      tryCatch({
        compute_mixed_p(induction_df, m, "induction")
      }, error = function(e) NA)
    })

    # Create matrix for heatmap
    mean_cols <- paste0(available_summary, "_mean")
    heatmap_data <- as.data.frame(induction_means[, mean_cols])
    rownames(heatmap_data) <- induction_means$induction

    # Scale by column for visualization
    heatmap_scaled <- scale(heatmap_data)
    colnames(heatmap_scaled) <- gsub("_mean", "", colnames(heatmap_scaled))

    # Convert to long format
    heatmap_long <- as.data.frame(heatmap_scaled) %>%
      tibble::rownames_to_column("induction") %>%
      tidyr::pivot_longer(-induction, names_to = "metric", values_to = "z_score") %>%
      dplyr::mutate(
        metric = factor(metric, levels = available_summary),
        induction = factor(induction, levels = c("campath", "simulect", "solumedrol"))
      )

    # Add p-value annotations
    heatmap_long <- heatmap_long %>%
      dplyr::left_join(
        tibble::tibble(metric = names(kw_pvals), kw_p = kw_pvals),
        by = "metric"
      ) %>%
      dplyr::mutate(
        sig_label = dplyr::case_when(
          kw_p < 0.01 ~ "**",
          kw_p < 0.05 ~ "*",
          kw_p < 0.1 ~ "\u2020",
          TRUE ~ ""
        )
      )

    p <- ggplot2::ggplot(heatmap_long, ggplot2::aes(x = induction, y = metric, fill = z_score)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.5) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", z_score)),
                          color = "white", size = 3.5) +
      ggplot2::scale_fill_viridis_c(option = "D", name = "Z-score") +
      ggplot2::scale_x_discrete(labels = c(
        "campath" = "Campath",
        "simulect" = "Simulect",
        "solumedrol" = "Solumedrol"
      )) +
      ggplot2::scale_y_discrete(labels = function(x) gsub("_", " ", tools::toTitleCase(x))) +
      ggplot2::labs(
        title = "Network Metric Profiles by Induction Therapy",
        subtitle = "Z-scores (standardized within each metric)",
        x = "Induction Therapy",
        y = "Network Metric"
      ) +
      theme_tcr() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))

    path <- file.path(output_dir, "induction_summary_heatmap.pdf")
    save_plot(path, p, width = 10, height = 8)
    figures$induction_heatmap <- path
  }

  log_message(sprintf("  Generated %d induction analysis figures", length(figures)))

  figures
}


# ==============================================================================
# TISSUE EFFECT SIZE PANEL (Figure 3A)
# ==============================================================================

#' Generate tissue effect size panel comparing raw vs residualized Cohen's d
#'
#' Creates a paired lollipop chart showing Cohen's d for each metric,
#' comparing raw tissue differences versus size-corrected (residualized)
#' tissue differences. Demonstrates that raw tissue effects collapse after
#' size correction.
#'
#' @param output_dir Output directory for tissue figures
#' @param cfg Configuration list (unused, kept for API consistency)
#' @return List with path to the generated figure
generate_tissue_effect_size_panel <- function(output_dir, cfg = NULL) {

  figures <- list()

  es_path <- "output/Summaries/StatisticalTests/effect_sizes_summary.csv"
  if (!file.exists(es_path)) {
    log_message("  Effect sizes file not found — skipping tissue effect size panel")
    return(figures)
  }

  es_df <- read.csv(es_path, stringsAsFactors = FALSE)

  # Keep only tissue analysis rows

  es_df <- es_df[es_df$analysis == "tissue", ]

  # Exclude pure size metrics and temporal overlap metrics (no residualized counterparts)
  exclude_metrics <- c("n_nodes", "n_edges", "log_n_nodes", "log_n_edges",
                       "node_turnover", "node_retention", "edge_jaccard",
                       "assortativity_drtc")

  # Separate raw and residualized metrics
  resid_rows <- grepl("_resid$", es_df$metric)
  raw_df <- es_df[!resid_rows, ]
  resid_df <- es_df[resid_rows, ]

  # Remove excluded metrics from raw
  raw_df <- raw_df[!raw_df$metric %in% exclude_metrics, ]

  # Build base metric name for matching
  resid_df$base_metric <- sub("_resid$", "", resid_df$metric)

  # Only keep metrics that have BOTH a raw and residualized version
  paired_metrics <- intersect(raw_df$metric, resid_df$base_metric)
  raw_df <- raw_df[raw_df$metric %in% paired_metrics, ]
  resid_df <- resid_df[resid_df$base_metric %in% paired_metrics, ]

  if (nrow(raw_df) == 0 || nrow(resid_df) == 0) {
    log_message("  No paired raw/residualized metrics — skipping tissue effect size panel")
    return(figures)
  }

  # Clean metric names for display
  clean_name <- function(x) {
    x <- gsub("_resid$", "", x)
    x <- gsub("_", " ", tools::toTitleCase(x))
    x
  }

  # Build combined data frame for plotting
  plot_data <- rbind(
    data.frame(
      metric = raw_df$metric,
      metric_label = clean_name(raw_df$metric),
      cohens_d = raw_df$value,
      type = "Raw",
      stringsAsFactors = FALSE
    ),
    data.frame(
      metric = resid_df$base_metric,
      metric_label = clean_name(resid_df$base_metric),
      cohens_d = resid_df$value,
      type = "Size-Corrected (Residualized)",
      stringsAsFactors = FALSE
    )
  )

  # Order metrics by absolute raw Cohen's d (largest at top)
  raw_order <- raw_df[order(abs(raw_df$value), decreasing = FALSE), "metric"]
  plot_data$metric_label <- factor(plot_data$metric_label,
                                   levels = clean_name(raw_order))

  # Define colors
  type_colors <- c("Raw" = "#E64B35", "Size-Corrected (Residualized)" = "#4DBBD5")

  p <- ggplot2::ggplot(plot_data,
                        ggplot2::aes(x = cohens_d,
                                     y = metric_label,
                                     color = type)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.6, color = "grey30") +
    ggplot2::geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed",
                        color = "grey70", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
                        color = "grey60", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed",
                        color = "grey50", linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = cohens_d,
                                       y = metric_label, yend = metric_label),
                          linewidth = 0.6, alpha = 0.7) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggplot2::scale_color_manual(values = type_colors, name = NULL) +
    ggplot2::annotate("text", x = 0.2, y = 0.5, label = "small",
                      size = 2.5, color = "grey50", hjust = 0, fontface = "italic") +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = "medium",
                      size = 2.5, color = "grey50", hjust = 0, fontface = "italic") +
    ggplot2::annotate("text", x = 0.8, y = 0.5, label = "large",
                      size = 2.5, color = "grey50", hjust = 0, fontface = "italic") +
    ggplot2::labs(
      title = "Tissue-Specific Network Topology: PBMC vs Kidney Biopsy",
      x = "Cohen's d",
      y = NULL
    ) +
    theme_tcr() +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.major.y = ggplot2::element_line(color = "grey92")
    )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(output_dir, "tissue_effect_size_panel.pdf")
  save_plot(path, p, width = 8, height = 10)
  figures$tissue_effect_size <- path

  log_message(sprintf("  Saved tissue effect size panel: %s", path))
  figures
}


# ==============================================================================
# CLINICAL PARAMETER STRATIFICATION FIGURES
# ==============================================================================

#' Generate clinical parameter stratification figures
#'
#' Creates violin + boxplot + jitter plots for network metrics stratified
#' by clinical parameters from SupplementalTable2 (etiology, donor type,
#' prior transplant, DSA, PRA classes).
#'
#' @param plot_df Data frame with unified metrics and clinical columns
#' @param output_dir Output directory for clinical_params/
#' @param cfg Configuration list
#' @return List of figure paths
generate_clinical_parameter_figures <- function(plot_df, output_dir, cfg) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  # Run analysis for Combined, PBMC, and Kidney
  tissue_splits <- list(
    list(label = "Combined", filter_fn = function(df) df),
    list(label = "PBMC",     filter_fn = function(df) dplyr::filter(df, tissue == "PBMC")),
    list(label = "Kidney",   filter_fn = function(df) dplyr::filter(df, tissue == "Kidney"))
  )

  for (split in tissue_splits) {
    split_df <- split$filter_fn(plot_df)
    if (nrow(split_df) < 10) {
      log_message(sprintf("  Skipping %s: insufficient data (%d rows)", split$label, nrow(split_df)))
      next
    }

    split_dir <- if (split$label == "Combined") output_dir else file.path(output_dir, split$label)
    dir.create(split_dir, recursive = TRUE, showWarnings = FALSE)

    log_message(sprintf("  === Clinical parameter analysis: %s (n=%d) ===", split$label, nrow(split_df)))

    split_figs <- .run_clinical_params_analysis(split_df, split_dir, cfg, split$label)

    # Prefix figure keys with tissue label for non-combined
    if (split$label != "Combined") {
      names(split_figs) <- paste0(tolower(split$label), "_", names(split_figs))
    }
    figures <- c(figures, split_figs)
  }

  log_message(sprintf("  Generated %d total clinical parameter figures", length(figures)))
  figures
}


#' Generate clinical bubble/dot matrix plot
#'
#' Creates a bubble matrix summarizing associations between clinical variables
#' (columns) and network metrics (rows). Bubble size = effect size (eta-squared
#' or rho-squared); bubble color = -log10(p-value) on viridis gradient; star
#' overlay = significance markers.
#'
#' Two versions: raw-p (stars from raw p) and BH-adjusted (stars from p_adj).
#'
#' @param summary_df Data frame from cross-variable summary block with columns:
#'   clinical_var, metric, p_value, p_adj, eta2, sig_star, metric_clean
#' @param output_dir Output directory for PDFs
#' @param tissue_label Tissue label for titles ("Combined", "PBMC", or "Kidney")
#' @return Named list of file paths
#' @keywords internal
generate_clinical_bubble_matrix <- function(summary_df, output_dir, tissue_label) {

  results <- list()
  if (is.null(summary_df) || nrow(summary_df) == 0) return(results)

  # Compute raw -log10(p) and raw significance stars
  summary_df <- summary_df %>%
    dplyr::mutate(
      neg_log10_p_raw = -log10(pmax(p_value, 1e-20)),
      sig_star_raw = dplyr::case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        TRUE ~ ""
      )
    )

  # Assign metric categories (consistent with PCA loading annotation)
  summary_df <- summary_df %>%
    dplyr::mutate(
      metric_base = gsub("_resid$", "", metric),
      metric_category = dplyr::case_when(
        grepl("^(CD4|CD8)_DRTC|assortativity_drtc|mix_drtc", metric_base)
          ~ "Donor-Reactive T Cells",
        grepl("modularity|n_communities|max_kcore|mean_kcore|frac_in_max_core",
              metric_base) ~ "Community Structure",
        grepl("density|mean_degree|giant_comp_frac", metric_base)
          ~ "Network Topology",
        grepl("global_clust|mean_local_clust|clust|clustering", metric_base)
          ~ "Clustering",
        grepl("degree_entropy|degree_cv|sd_degree|degree_variance",
              metric_base) ~ "Degree Distribution",
        grepl("mean_strength|sd_strength|mean_edge_weight|strength_variance|strength_cv",
              metric_base) ~ "Edge Weights",
        grepl("betweenness|global_efficiency|constraint", metric_base)
          ~ "Centrality",
        grepl("avg_path_length|diameter|n_components", metric_base)
          ~ "Path/Distance",
        TRUE ~ "Other"
      ),
      metric_category = factor(metric_category, levels = c(
        "Network Topology", "Degree Distribution", "Clustering",
        "Community Structure", "Edge Weights", "Centrality",
        "Path/Distance", "Donor-Reactive T Cells", "Other"
      ))
    )

  # X-axis (columns): fixed clinical variable order
  preferred_order <- c(
    "Clinical Outcome (3mo)",
    "Induction Therapy",
    "Etiology of Renal Disease",
    "PRA Class I",
    "PRA Class II",
    "Pre-Transplant DSA",
    "Donor Type (Living vs Deceased)",
    "Prior Transplant",
    "Age"
  )
  # Keep only labels present in data; append any unexpected ones at end
  present <- unique(as.character(summary_df$clinical_var))
  var_order <- c(
    intersect(preferred_order, present),
    setdiff(present, preferred_order)
  )

  # Y-axis (rows): metrics grouped by category, then by mean eta2 within category
  metric_order <- summary_df %>%
    dplyr::group_by(metric_clean, metric_category) %>%
    dplyr::summarise(mean_eta2 = mean(eta2, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(metric_category, dplyr::desc(mean_eta2)) %>%
    dplyr::pull(metric_clean)
  # Reverse so highest-signal metrics are at top of plot
  metric_order <- rev(metric_order)

  summary_df <- summary_df %>%
    dplyr::mutate(
      clinical_var = factor(clinical_var, levels = var_order),
      metric_clean = factor(metric_clean, levels = metric_order)
    )

  # Horizontal separator positions between metric categories (since metrics are rows)
  cat_positions <- summary_df %>%
    dplyr::distinct(metric_clean, metric_category) %>%
    dplyr::mutate(y_pos = as.numeric(metric_clean)) %>%
    dplyr::group_by(metric_category) %>%
    dplyr::summarise(max_y = max(y_pos), .groups = "drop") %>%
    dplyr::arrange(max_y)
  separator_y <- utils::head(cat_positions$max_y, -1) + 0.5

  # Category midpoints for right-side labels
  cat_midpoints <- summary_df %>%
    dplyr::distinct(metric_clean, metric_category) %>%
    dplyr::mutate(y_pos = as.numeric(metric_clean)) %>%
    dplyr::group_by(metric_category) %>%
    dplyr::summarise(mid_y = mean(y_pos), .groups = "drop")

  n_clinical <- length(var_order)

  # Internal helper to build the transposed bubble plot
  .build_bubble <- function(df, color_col, star_col, color_label, subtitle_text) {
    p <- ggplot2::ggplot(df, ggplot2::aes(
      x = clinical_var, y = metric_clean
    )) +
      ggplot2::geom_point(
        ggplot2::aes(size = eta2, color = .data[[color_col]]),
        alpha = 0.85
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = .data[[star_col]]),
        size = 3, color = "black", fontface = "bold", vjust = 0.35
      ) +
      ggplot2::geom_hline(
        yintercept = separator_y,
        linetype = "dashed", color = "grey70", linewidth = 0.4
      ) +
      ggplot2::annotate(
        "text",
        x = n_clinical + 0.7,
        y = cat_midpoints$mid_y,
        label = cat_midpoints$metric_category,
        size = 2.3, fontface = "italic", color = "grey40",
        hjust = 0
      ) +
      ggplot2::scale_size_continuous(
        name = expression(eta^2 ~ "/" ~ rho^2),
        range = c(1, 10),
        limits = c(0, max(df$eta2, na.rm = TRUE)),
        breaks = scales::pretty_breaks(n = 4)
      ) +
      ggplot2::scale_color_viridis_c(
        option = "D", name = color_label, limits = c(0, NA)
      ) +
      ggplot2::labs(
        title = sprintf("Clinical Variable Associations with Network Metrics (%s)",
                        tissue_label),
        subtitle = subtitle_text,
        x = NULL, y = NULL
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = ggplot2::element_text(size = 7),
        legend.position = "right",
        panel.grid.major = ggplot2::element_line(color = "grey95"),
        panel.grid.minor = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(t = 5, r = 80, b = 5, l = 5)
      ) +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::guides(
        size = ggplot2::guide_legend(order = 1),
        color = ggplot2::guide_colorbar(order = 2)
      )
    p
  }

  # Version 1: Raw p-value coloring with raw-p significance stars
  tryCatch({
    p_raw <- .build_bubble(
      summary_df,
      color_col = "neg_log10_p_raw",
      star_col = "sig_star_raw",
      color_label = expression("-log"[10] * "(p"[raw] * ")"),
      subtitle_text = "Bubble color & stars = raw mixed-model p"
    )
    path_raw <- file.path(output_dir, "clinical_bubble_matrix_raw_p.pdf")
    save_plot(path_raw, p_raw, width = 8, height = 12)
    results$bubble_matrix_raw_p <- path_raw
    log_message(sprintf("  Saved bubble matrix (raw p): %s", path_raw))
  }, error = function(e) {
    log_warning(sprintf("Bubble matrix (raw p) failed: %s", e$message))
  })

  # Version 2: BH-adjusted p-value coloring with BH significance stars
  tryCatch({
    p_bh <- .build_bubble(
      summary_df,
      color_col = "neg_log10_p",
      star_col = "sig_star",
      color_label = expression("-log"[10] * "(p"[adj] * ")"),
      subtitle_text = "Bubble color & stars = BH-adjusted significance"
    )
    path_bh <- file.path(output_dir, "clinical_bubble_matrix_bhp.pdf")
    save_plot(path_bh, p_bh, width = 8, height = 12)
    results$bubble_matrix_bhp <- path_bh
    log_message(sprintf("  Saved bubble matrix (BH p): %s", path_bh))
  }, error = function(e) {
    log_warning(sprintf("Bubble matrix (BH p) failed: %s", e$message))
  })

  results
}


#' Age–induction confounding sub-analysis
#'
#' Documents the age–induction confound without modifying existing models.
#' Produces: (1) age × induction boxplot, (2) comparison bubble matrix of
#' unadjusted vs age-adjusted induction p-values, (3) p-value scatter plot,
#' and (4) summary CSV.
#'
#' @param plot_df Data frame (already filtered to tissue if applicable)
#' @param output_dir Output directory for this analysis pass
#' @param tissue_label Label for titles
#' @param available_metrics Character vector of metric column names to test
#' @return Named list of figure paths
#' @keywords internal
generate_age_induction_confound_analysis <- function(plot_df, output_dir,
                                                      tissue_label,
                                                      available_metrics) {
  results <- list()
  confound_dir <- file.path(output_dir, "confounding")
  dir.create(confound_dir, recursive = TRUE, showWarnings = FALSE)

  ind_df <- plot_df %>%
    dplyr::filter(!is.na(induction), !is.na(age), induction != "")

  if (nrow(ind_df) < 10 || length(unique(ind_df$induction)) < 2) {
    log_message("  Skipping confounding analysis: insufficient induction/age data")
    return(results)
  }

  # =========================================================================
  # 1. Age x Induction boxplot
  # =========================================================================
  tryCatch({
    # Use patient-level data (one row per patient) for ANOVA
    # since age is a patient-level variable
    patient_df <- ind_df %>%
      dplyr::group_by(sample_id) %>%
      dplyr::summarise(
        age = dplyr::first(age),
        induction = dplyr::first(induction),
        .groups = "drop"
      )

    aov_p <- tryCatch({
      aov_res <- stats::aov(age ~ induction, data = patient_df)
      summary(aov_res)[[1]][["Pr(>F)"]][1]
    }, error = function(e) NA_real_)

    group_summary <- patient_df %>%
      dplyr::group_by(induction) %>%
      dplyr::summarise(
        n = dplyr::n(),
        mean_age = round(mean(age, na.rm = TRUE), 1),
        .groups = "drop"
      )
    group_labels <- paste0(group_summary$induction,
                           " (n=", group_summary$n,
                           ", mean=", group_summary$mean_age, ")")

    p_box <- ggplot2::ggplot(ind_df,
                              ggplot2::aes(x = induction, y = age,
                                           fill = induction)) +
      ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.2, alpha = 0.3, size = 1.5) +
      ggplot2::labs(
        title = sprintf("Age Distribution by Induction Therapy (%s)", tissue_label),
        subtitle = sprintf("ANOVA p = %.2e | %s",
                           aov_p, paste(group_labels, collapse = " | ")),
        x = "Induction Therapy", y = "Age (years)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path_box <- file.path(confound_dir, "age_by_induction.pdf")
    save_plot(path_box, p_box, width = 8, height = 6)
    results$confound_age_boxplot <- path_box
    log_message(sprintf("  Saved confounding boxplot: %s", path_box))
  }, error = function(e) {
    log_warning(sprintf("  Confounding boxplot failed: %s", e$message))
  })

  # =========================================================================
  # 2-3. Compute unadjusted vs age-adjusted p-values for induction
  # =========================================================================
  default_covs <- c("tissue", "timepoint", "log_n_nodes")
  age_adj_covs <- c("tissue", "timepoint", "log_n_nodes", "age")

  # For single-tissue splits, tissue covariate will be auto-dropped by compute_mixed_p
  comparison_records <- list()

  for (metric in available_metrics) {
    metric_vals <- ind_df[[metric]]
    if (all(is.na(metric_vals)) || sum(!is.na(metric_vals)) < 5) next

    p_unadj <- tryCatch(
      compute_mixed_p(ind_df, metric, "induction", covariates = default_covs),
      error = function(e) NA_real_
    )
    p_adj <- tryCatch(
      compute_mixed_p(ind_df, metric, "induction", covariates = age_adj_covs),
      error = function(e) NA_real_
    )

    # Effect size (eta-squared from KW — same for both since KW doesn't use covariates)
    eta2 <- tryCatch({
      n_groups <- length(unique(ind_df$induction))
      kw <- kruskal.test(metric_vals ~ factor(ind_df$induction))
      max(0, (kw$statistic - n_groups + 1) / (sum(!is.na(metric_vals)) - n_groups))
    }, error = function(e) NA_real_)

    comparison_records[[length(comparison_records) + 1]] <- data.frame(
      metric = metric,
      metric_clean = gsub("_", " ",
                          tools::toTitleCase(gsub("_resid$", "", metric))),
      p_unadjusted = p_unadj,
      p_age_adjusted = p_adj,
      eta2 = ifelse(is.na(eta2), 0, eta2),
      stringsAsFactors = FALSE
    )
  }

  if (length(comparison_records) == 0) {
    log_message("  No metrics available for confounding comparison")
    return(results)
  }

  comp_df <- dplyr::bind_rows(comparison_records) %>%
    dplyr::mutate(
      neg_log10_unadj = -log10(pmax(p_unadjusted, 1e-20)),
      neg_log10_adj = -log10(pmax(p_age_adjusted, 1e-20)),
      p_change = dplyr::case_when(
        is.na(p_unadjusted) | is.na(p_age_adjusted) ~ "NA",
        p_age_adjusted > p_unadjusted * 1.5 ~ "Attenuated",
        p_age_adjusted < p_unadjusted / 1.5 ~ "Strengthened",
        TRUE ~ "Stable"
      ),
      sig_unadj = dplyr::case_when(
        p_unadjusted < 0.001 ~ "***",
        p_unadjusted < 0.01  ~ "**",
        p_unadjusted < 0.05  ~ "*",
        TRUE ~ ""
      ),
      sig_adj = dplyr::case_when(
        p_age_adjusted < 0.001 ~ "***",
        p_age_adjusted < 0.01  ~ "**",
        p_age_adjusted < 0.05  ~ "*",
        TRUE ~ ""
      )
    )

  # =========================================================================
  # 2. Comparison bubble matrix (unadjusted vs age-adjusted)
  # =========================================================================
  tryCatch({
    # Reshape to long format for bubble plot
    bubble_long <- comp_df %>%
      tidyr::pivot_longer(
        cols = c(neg_log10_unadj, neg_log10_adj),
        names_to = "model",
        values_to = "neg_log10_p"
      ) %>%
      dplyr::mutate(
        model = factor(
          ifelse(model == "neg_log10_unadj", "Unadjusted", "Age-Adjusted"),
          levels = c("Unadjusted", "Age-Adjusted")
        ),
        sig_label = ifelse(model == "Unadjusted", sig_unadj, sig_adj),
        metric_clean = factor(metric_clean,
                               levels = rev(comp_df$metric_clean[
                                 order(comp_df$neg_log10_unadj)]))
      )

    p_comp <- ggplot2::ggplot(bubble_long,
                               ggplot2::aes(x = model, y = metric_clean)) +
      ggplot2::geom_point(
        ggplot2::aes(size = eta2, color = neg_log10_p), alpha = 0.85
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = sig_label),
        size = 3, color = "black", fontface = "bold", vjust = 0.35
      ) +
      ggplot2::scale_size_continuous(
        name = expression(eta^2),
        range = c(1, 10),
        limits = c(0, max(bubble_long$eta2, na.rm = TRUE)),
        breaks = scales::pretty_breaks(n = 4)
      ) +
      ggplot2::scale_color_viridis_c(
        option = "D",
        name = expression("-log"[10] * "(p)"),
        limits = c(0, NA)
      ) +
      ggplot2::labs(
        title = sprintf("Induction Therapy: Unadjusted vs Age-Adjusted (%s)",
                        tissue_label),
        subtitle = "Does the induction signal persist after controlling for age?",
        x = NULL, y = NULL
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.y = ggplot2::element_text(size = 7),
        legend.position = "right",
        panel.grid.major = ggplot2::element_line(color = "grey95")
      )

    path_comp <- file.path(confound_dir, "confound_comparison_matrix.pdf")
    save_plot(path_comp, p_comp, width = 8, height = 10)
    results$confound_comparison <- path_comp
    log_message(sprintf("  Saved confounding comparison matrix: %s", path_comp))
  }, error = function(e) {
    log_warning(sprintf("  Confounding comparison matrix failed: %s", e$message))
  })

  # =========================================================================
  # 3. P-value scatter: unadjusted vs age-adjusted
  # =========================================================================
  tryCatch({
    scatter_df <- comp_df %>%
      dplyr::filter(!is.na(p_unadjusted), !is.na(p_age_adjusted))

    # Label metrics that change significance category
    scatter_df <- scatter_df %>%
      dplyr::mutate(
        label = dplyr::case_when(
          (p_unadjusted < 0.05 & p_age_adjusted >= 0.05) ~ metric_clean,
          (p_unadjusted >= 0.05 & p_age_adjusted < 0.05) ~ metric_clean,
          neg_log10_unadj > quantile(neg_log10_unadj, 0.85) ~ metric_clean,
          TRUE ~ ""
        )
      )

    max_val <- max(c(scatter_df$neg_log10_unadj, scatter_df$neg_log10_adj),
                   na.rm = TRUE) * 1.1

    p_scatter <- ggplot2::ggplot(scatter_df,
                                  ggplot2::aes(x = neg_log10_unadj,
                                               y = neg_log10_adj)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                           color = "grey50") +
      ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dotted",
                          color = "red", alpha = 0.5) +
      ggplot2::geom_vline(xintercept = -log10(0.05), linetype = "dotted",
                          color = "red", alpha = 0.5) +
      ggplot2::geom_point(
        ggplot2::aes(size = eta2, color = p_change), alpha = 0.8
      ) +
      ggplot2::scale_color_manual(
        name = "After age\nadjustment",
        values = c("Attenuated" = "#E69F00", "Strengthened" = "#0072B2",
                   "Stable" = "grey60", "NA" = "grey90")
      ) +
      ggplot2::scale_size_continuous(
        name = expression(eta^2), range = c(2, 8),
        breaks = scales::pretty_breaks(n = 3)
      ) +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = label), size = 2.5, max.overlaps = 15,
        segment.color = "grey70"
      ) +
      ggplot2::coord_fixed(xlim = c(0, max_val), ylim = c(0, max_val)) +
      ggplot2::labs(
        title = sprintf("Induction Therapy P-values: Unadjusted vs Age-Adjusted (%s)",
                        tissue_label),
        subtitle = "Points below diagonal = signal attenuated after controlling for age",
        x = expression("-log"[10] * "(p) — Unadjusted"),
        y = expression("-log"[10] * "(p) — Age-Adjusted")
      ) +
      theme_tcr()

    path_scatter <- file.path(confound_dir, "confound_pvalue_scatter.pdf")
    save_plot(path_scatter, p_scatter, width = 8, height = 8)
    results$confound_scatter <- path_scatter
    log_message(sprintf("  Saved confounding p-value scatter: %s", path_scatter))
  }, error = function(e) {
    log_warning(sprintf("  Confounding scatter plot failed: %s", e$message))
  })

  # =========================================================================
  # 4. Summary CSV
  # =========================================================================
  tryCatch({
    csv_path <- file.path(confound_dir, "confound_analysis_summary.csv")
    write.csv(
      comp_df %>% dplyr::select(metric, metric_clean, p_unadjusted,
                                 p_age_adjusted, eta2, p_change),
      csv_path, row.names = FALSE
    )
    results$confound_csv <- csv_path
    log_message(sprintf("  Saved confounding summary CSV: %s", csv_path))
  }, error = function(e) {
    log_warning(sprintf("  Confounding CSV failed: %s", e$message))
  })

  results
}


#' Core clinical parameter analysis helper
#'
#' Runs per-variable violin plots, pheatmap summaries with dendrograms,
#' outcome interaction plots, age scatter plots, and cross-variable
#' effect size / significance heatmaps.
#'
#' @param plot_df Data frame (already filtered to tissue if applicable)
#' @param output_dir Output directory for this analysis pass
#' @param cfg Configuration list
#' @param tissue_label Label for titles ("Combined", "PBMC", or "Kidney")
#' @return List of figure paths
#' @keywords internal
.run_clinical_params_analysis <- function(plot_df, output_dir, cfg, tissue_label) {

  figures <- list()

  # Define clinical variables to analyze with their display labels and color keys
  clinical_vars <- list(
    list(col = "induction", label = "Induction Therapy",
         color_key = "induction", min_groups = 2),
    list(col = "etiology_category", label = "Etiology of Renal Disease",
         color_key = "etiology", min_groups = 2),
    list(col = "donor_type", label = "Donor Type (Living vs Deceased)",
         color_key = "donor_type", min_groups = 2),
    list(col = "prior_transplant", label = "Prior Transplant",
         color_key = "prior_transplant", min_groups = 2),
    list(col = "pre_tx_dsa", label = "Pre-Transplant DSA",
         color_key = "pre_tx_dsa", min_groups = 2),
    list(col = "pra_class_i_cat", label = "PRA Class I",
         color_key = "pra", min_groups = 2),
    list(col = "pra_class_ii_cat", label = "PRA Class II",
         color_key = "pra", min_groups = 2),
    list(col = "status_3mo", label = "Clinical Outcome (3mo)",
         color_key = "outcome", min_groups = 2)
  )

  # Use ALL available residual-corrected metrics plus DRTC fractions
  resid_cols <- grep("_resid$", names(plot_df), value = TRUE)
  drtc_cols <- intersect(c(
                           "mix_drtc_drtc", "mix_drtc_nond", "assortativity_drtc"),
                         names(plot_df))
  available_metrics <- c(resid_cols, drtc_cols)
  available_metrics <- available_metrics[sapply(available_metrics, function(m)
    sum(!is.na(plot_df[[m]])) >= 5)]

  if (length(available_metrics) == 0) {
    log_message("  No network metrics available for clinical parameter analysis")
    return(figures)
  }

  log_message(sprintf("  Analyzing %d clinical variables x %d metrics",
                      length(clinical_vars), length(available_metrics)))

  for (cvar in clinical_vars) {
    # Check column exists and has data
    if (!cvar$col %in% names(plot_df)) next

    var_df <- plot_df %>%
      dplyr::filter(!is.na(.data[[cvar$col]]), .data[[cvar$col]] != "")

    n_groups <- length(unique(var_df[[cvar$col]]))
    if (n_groups < cvar$min_groups || nrow(var_df) < 5) {
      log_message(sprintf("    Skipping %s: %d groups, %d observations (tissue=%s)",
                          cvar$col, n_groups, nrow(var_df), tissue_label))
      next
    }

    # Create subdirectory for this variable
    var_dir <- file.path(output_dir, cvar$col)
    dir.create(var_dir, recursive = TRUE, showWarnings = FALSE)

    # Get colors
    colors <- tryCatch(
      get_colors(cvar$color_key, cfg),
      error = function(e) NULL
    )

    log_message(sprintf("    %s: %d groups, %d observations",
                        cvar$label, n_groups, nrow(var_df)))

    # Log group sizes
    group_counts <- table(var_df[[cvar$col]])
    log_message(sprintf("      Groups: %s",
                        paste(sprintf("%s (n=%d)", names(group_counts), group_counts),
                              collapse = ", ")))

    for (metric in available_metrics) {
      tryCatch({
        metric_df <- var_df %>% dplyr::filter(!is.na(.data[[metric]]))
        if (nrow(metric_df) < 5) next

        # Mixed-effects test (accounts for repeated measures per patient)
        mixed_p_cvar <- tryCatch({
          compute_mixed_p(metric_df, metric, cvar$col)
        }, error = function(e) NA_real_)

        test_label <- if (!is.na(mixed_p_cvar)) {
          sprintf("Mixed-model p = %.4f", mixed_p_cvar)
        } else {
          ""
        }

        metric_label <- gsub("_resid$", "", metric)
        metric_label <- gsub("_", " ", tools::toTitleCase(metric_label))

        p <- ggplot2::ggplot(metric_df,
                             ggplot2::aes(x = .data[[cvar$col]],
                                          y = .data[[metric]],
                                          fill = .data[[cvar$col]])) +
          ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8,
                                outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
          ggplot2::labs(
            title = sprintf("%s by %s (%s)", metric_label, cvar$label, tissue_label),
            subtitle = test_label,
            x = cvar$label,
            y = metric_label
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        # Apply colors if available
        if (!is.null(colors)) {
          p <- p + ggplot2::scale_fill_manual(values = colors)
        }

        # Rotate x-axis labels if many groups
        if (n_groups > 3) {
          p <- p + ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
          )
        }

        # Add pairwise comparisons (BH-corrected Wilcoxon on patient-level means)
        if (requireNamespace("ggsignif", quietly = TRUE)) {
          signif_layers <- tryCatch(
            add_bh_corrected_comparisons(metric_df, metric, cvar$col),
            error = function(e) NULL
          )
          if (!is.null(signif_layers)) {
            for (layer in signif_layers) p <- p + layer
          }
        }

        path <- file.path(var_dir, sprintf("%s_%s.pdf", cvar$col, metric))
        save_plot(path, p, width = 10, height = 7)
        figures[[paste0(cvar$col, "_", metric)]] <- path
      }, error = function(e) {
        log_warning(sprintf("      Violin plot for %s x %s failed: %s",
                            cvar$col, metric, e$message))
      })
    }

    # =========================================================================
    # Summary heatmap with dendrogram (pheatmap) for this clinical variable
    # =========================================================================
    avail_summary <- available_metrics[available_metrics %in% names(var_df)]

    if (length(avail_summary) >= 3 && n_groups >= 2) {
      tryCatch({
        # Group means
        group_means <- var_df %>%
          dplyr::group_by(.data[[cvar$col]]) %>%
          dplyr::summarise(
            dplyr::across(dplyr::all_of(avail_summary),
                          ~mean(., na.rm = TRUE), .names = "{.col}_mean"),
            n = dplyr::n(),
            .groups = "drop"
          )

        # Mixed-model p-values
        kw_pvals <- sapply(avail_summary, function(m) {
          tryCatch({
            compute_mixed_p(var_df, m, cvar$col)
          }, error = function(e) NA)
        })

        mean_cols <- paste0(avail_summary, "_mean")
        heatmap_data <- as.data.frame(group_means[, mean_cols])
        rownames(heatmap_data) <- group_means[[cvar$col]]

        heatmap_scaled <- scale(heatmap_data)
        # Guard: replace Inf/NaN from zero-variance columns with 0
        heatmap_scaled[!is.finite(heatmap_scaled)] <- 0
        clean_names <- gsub("_mean$", "", colnames(heatmap_scaled))
        clean_names <- gsub("_resid$", "", clean_names)
        clean_names <- gsub("_", " ", tools::toTitleCase(clean_names))
        colnames(heatmap_scaled) <- clean_names

        # Build significance annotation for columns
        sig_labels <- dplyr::case_when(
          kw_pvals < 0.001 ~ "***",
          kw_pvals < 0.01  ~ "**",
          kw_pvals < 0.05  ~ "*",
          kw_pvals < 0.1   ~ "\u2020",
          TRUE ~ "n.s."
        )
        sig_levels <- c("***", "**", "*", "\u2020", "n.s.")
        col_annot <- data.frame(
          Significance = factor(sig_labels, levels = sig_levels),
          row.names = clean_names
        )
        annot_colors <- list(
          Significance = c("***" = "#440154", "**" = "#31688E",
                           "*" = "#35B779", "\u2020" = "#B8DE29", "n.s." = "grey90")
        )

        # Render pheatmap with dendrograms
        path <- file.path(var_dir, sprintf("%s_summary_heatmap.pdf", cvar$col))
        grDevices::pdf(path, width = max(10, ncol(heatmap_scaled) * 0.5),
                       height = max(6, nrow(heatmap_scaled) * 1.5))
        tryCatch({
          pheatmap::pheatmap(
            t(heatmap_scaled),
            color = viridis::viridis(100, option = "D"),
            cluster_rows = TRUE,
            cluster_cols = if (n_groups > 2) TRUE else FALSE,
            display_numbers = TRUE,
            number_format = "%.2f",
            fontsize_number = 8,
            fontsize_row = 8,
            fontsize_col = 10,
            annotation_row = col_annot,
            annotation_colors = annot_colors,
            main = sprintf("Network Metric Profiles by %s (%s)", cvar$label, tissue_label),
            angle_col = if (n_groups > 3) 45 else 0
          )
        }, error = function(e) {
          log_warning(sprintf("    pheatmap for %s failed: %s", cvar$col, e$message))
        })
        grDevices::dev.off()
        figures[[paste0(cvar$col, "_heatmap")]] <- path
      }, error = function(e) {
        log_warning(sprintf("    Heatmap for %s failed: %s", cvar$col, e$message))
      })
    }

    # =========================================================================
    # Clinical variable x Outcome interaction (stacked bar)
    # Skip when variable IS outcome (self-interaction is meaningless)
    # =========================================================================
    if ("status_3mo" %in% names(var_df) && cvar$col != "status_3mo") {
      tryCatch({
        # Patient-level (one per patient) — use baseline timepoint
        # When data is already tissue-filtered, skip the tissue filter
        patient_df <- if ("tissue" %in% names(var_df) && length(unique(var_df$tissue)) > 1) {
          var_df %>%
            dplyr::filter(timepoint == 0, tissue == "PBMC") %>%
            dplyr::distinct(sample_id, .keep_all = TRUE)
        } else {
          var_df %>%
            dplyr::filter(timepoint == 0) %>%
            dplyr::distinct(sample_id, .keep_all = TRUE)
        }

        if (nrow(patient_df) >= 5) {
          outcome_props <- patient_df %>%
            dplyr::count(.data[[cvar$col]], status_3mo) %>%
            dplyr::group_by(.data[[cvar$col]]) %>%
            dplyr::mutate(
              prop = n / sum(n),
              total = sum(n)
            ) %>%
            dplyr::ungroup()

          p_outcome <- ggplot2::ggplot(outcome_props,
                                       ggplot2::aes(x = .data[[cvar$col]],
                                                    y = prop,
                                                    fill = status_3mo)) +
            ggplot2::geom_col(position = "fill", alpha = 0.85) +
            ggplot2::geom_text(ggplot2::aes(label = n),
                               position = ggplot2::position_fill(vjust = 0.5),
                               color = "white", fontface = "bold", size = 4) +
            ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
            ggplot2::scale_y_continuous(labels = scales::percent) +
            ggplot2::labs(
              title = sprintf("Clinical Outcome by %s", cvar$label),
              subtitle = "Patient-level (pre-transplant PBMC)",
              x = cvar$label,
              y = "Proportion of Patients",
              fill = "Outcome"
            ) +
            theme_tcr()

          if (n_groups > 3) {
            p_outcome <- p_outcome + ggplot2::theme(
              axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
            )
          }

          path <- file.path(var_dir, sprintf("%s_outcome_distribution.pdf", cvar$col))
          save_plot(path, p_outcome, width = 10, height = 6)
          figures[[paste0(cvar$col, "_outcome")]] <- path
        }
      }, error = function(e) NULL)
    }
  }

  # ===========================================================================
  # Age as continuous variable: scatter plots with correlation
  # ===========================================================================
  if ("age" %in% names(plot_df)) {
    age_dir <- file.path(output_dir, "age")
    dir.create(age_dir, recursive = TRUE, showWarnings = FALSE)

    age_df <- plot_df %>% dplyr::filter(!is.na(age))
    log_message(sprintf("    Age: %d observations (range %d-%d)",
                        nrow(age_df), min(age_df$age), max(age_df$age)))

    for (metric in available_metrics) {
      metric_df <- age_df %>% dplyr::filter(!is.na(.data[[metric]]))
      if (nrow(metric_df) < 5) next

      # Patient-level means to avoid pseudoreplication (same age across tissues/timepoints)
      patient_age_df <- metric_df %>%
        dplyr::group_by(sample_id) %>%
        dplyr::summarise(
          age = dplyr::first(age),
          patient_mean = mean(.data[[metric]], na.rm = TRUE),
          status_3mo = dplyr::first(status_3mo),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(patient_mean))

      cor_test <- tryCatch(
        cor.test(patient_age_df$age, patient_age_df$patient_mean, method = "spearman"),
        error = function(e) NULL
      )

      cor_label <- if (!is.null(cor_test)) {
        sprintf("Spearman rho = %.3f, p = %.4f (n = %d patients)",
                cor_test$estimate, cor_test$p.value, nrow(patient_age_df))
      } else {
        ""
      }

      metric_label <- gsub("_", " ", tools::toTitleCase(metric))

      # Color by outcome if available
      if ("status_3mo" %in% names(patient_age_df)) {
        p <- ggplot2::ggplot(patient_age_df,
                             ggplot2::aes(x = age, y = patient_mean,
                                          color = status_3mo)) +
          ggplot2::geom_point(alpha = 0.5, size = 2) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "grey30",
                               linetype = "dashed", linewidth = 0.8) +
          ggplot2::scale_color_manual(values = get_colors("binary_outcome", cfg))
      } else {
        p <- ggplot2::ggplot(patient_age_df,
                             ggplot2::aes(x = age, y = patient_mean)) +
          ggplot2::geom_point(alpha = 0.5, size = 2) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "grey30",
                               linetype = "dashed", linewidth = 0.8)
      }

      p <- p +
        ggplot2::labs(
          title = sprintf("%s vs Age (%s)", metric_label, tissue_label),
          subtitle = cor_label,
          x = "Age (years)",
          y = sprintf("%s (patient mean)", metric_label),
          color = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(age_dir, sprintf("age_%s.pdf", metric))
      save_plot(path, p, width = 8, height = 6)
      figures[[paste0("age_", metric)]] <- path
    }
  }

  # ===========================================================================
  # OVERALL SUMMARY: Cross-clinical-variable significance & effect size heatmaps
  # ===========================================================================
  # Single figure summarizing which clinical variables significantly associate
  # with which network metrics (KW/Wilcoxon p-values across all combinations).
  tryCatch({
    summary_records <- list()

    for (cvar in clinical_vars) {
      if (!cvar$col %in% names(plot_df)) next
      var_df <- plot_df %>%
        dplyr::filter(!is.na(.data[[cvar$col]]), .data[[cvar$col]] != "")
      n_groups <- length(unique(var_df[[cvar$col]]))
      if (nrow(var_df) < 5 || n_groups < 2) next

      for (metric in available_metrics) {
        metric_vals <- var_df[[metric]]
        if (all(is.na(metric_vals)) || sum(!is.na(metric_vals)) < 5) next

        p_val <- tryCatch({
          compute_mixed_p(var_df, metric, cvar$col)
        }, error = function(e) NA_real_)

        # Effect size: eta-squared approximation from KW H-statistic
        # (kept as descriptive measure; p-value above uses mixed model)
        eta2 <- tryCatch({
          kw <- kruskal.test(metric_vals ~ factor(var_df[[cvar$col]]))
          (kw$statistic - n_groups + 1) / (sum(!is.na(metric_vals)) - n_groups)
        }, error = function(e) NA_real_)

        summary_records[[length(summary_records) + 1]] <- data.frame(
          clinical_var = cvar$label,
          metric = metric,
          p_value = p_val,
          eta2 = max(0, eta2, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }

    # Add age (continuous) correlations — using patient-level means
    if ("age" %in% names(plot_df)) {
      for (metric in available_metrics) {
        patient_age_summary <- plot_df %>%
          dplyr::filter(!is.na(age), !is.na(.data[[metric]])) %>%
          dplyr::group_by(sample_id) %>%
          dplyr::summarise(
            age = dplyr::first(age),
            patient_mean = mean(.data[[metric]], na.rm = TRUE),
            .groups = "drop"
          )
        if (nrow(patient_age_summary) < 5) next
        cor_res <- tryCatch(
          cor.test(patient_age_summary$age, patient_age_summary$patient_mean, method = "spearman"),
          error = function(e) NULL
        )
        if (!is.null(cor_res)) {
          summary_records[[length(summary_records) + 1]] <- data.frame(
            clinical_var = "Age",
            metric = metric,
            p_value = cor_res$p.value,
            eta2 = abs(cor_res$estimate)^2,
            stringsAsFactors = FALSE
          )
        }
      }
    }

    if (length(summary_records) > 0) {
      summary_df <- dplyr::bind_rows(summary_records) %>%
        dplyr::mutate(
          p_adj = p.adjust(p_value, method = "BH"),
          neg_log10_p = -log10(pmax(p_adj, 1e-20)),
          metric_clean = gsub("_resid$", "", metric),
          metric_clean = gsub("_", " ", tools::toTitleCase(metric_clean)),
          sig_star = dplyr::case_when(
            p_adj < 0.001 ~ "***",
            p_adj < 0.01  ~ "**",
            p_adj < 0.05  ~ "*",
            TRUE ~ ""
          )
        )

      # Rank axes by mean effect size
      var_order <- summary_df %>%
        dplyr::group_by(clinical_var) %>%
        dplyr::summarise(mean_eta2 = mean(eta2, na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(mean_eta2) %>%
        dplyr::pull(clinical_var)

      metric_order <- summary_df %>%
        dplyr::group_by(metric_clean) %>%
        dplyr::summarise(mean_eta2 = mean(eta2, na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(dplyr::desc(mean_eta2)) %>%
        dplyr::pull(metric_clean)

      summary_df <- summary_df %>%
        dplyr::mutate(
          clinical_var = factor(clinical_var, levels = var_order),
          metric_clean = factor(metric_clean, levels = metric_order)
        )

      # =====================================================================
      # Build matrices for pheatmap: metrics (rows) x clinical_vars (columns)
      # =====================================================================

      # Effect size matrix (eta-squared / rho-squared)
      eta2_mat <- summary_df %>%
        dplyr::select(metric_clean, clinical_var, eta2) %>%
        tidyr::pivot_wider(names_from = clinical_var, values_from = eta2) %>%
        tibble::column_to_rownames("metric_clean") %>%
        as.matrix()
      eta2_mat[is.na(eta2_mat)] <- 0

      # Significance star matrix (same dimensions, for cell overlay)
      sig_mat <- summary_df %>%
        dplyr::select(metric_clean, clinical_var, sig_star) %>%
        tidyr::pivot_wider(names_from = clinical_var, values_from = sig_star) %>%
        tibble::column_to_rownames("metric_clean") %>%
        as.matrix()
      sig_mat[is.na(sig_mat)] <- ""

      # -log10(p_adj) matrix
      neglogp_mat <- summary_df %>%
        dplyr::select(metric_clean, clinical_var, neg_log10_p) %>%
        tidyr::pivot_wider(names_from = clinical_var, values_from = neg_log10_p) %>%
        tibble::column_to_rownames("metric_clean") %>%
        as.matrix()
      neglogp_mat[is.na(neglogp_mat)] <- 0

      n_metrics <- nrow(eta2_mat)
      n_vars <- ncol(eta2_mat)

      # =====================================================================
      # Significance heatmap: -log10(BH-adjusted p) with star overlays
      # =====================================================================
      # Guard: need at least 2 rows and 2 columns with non-zero variance
      row_vars <- apply(neglogp_mat, 1, var, na.rm = TRUE)
      valid_rows <- !is.na(row_vars) & row_vars > 0
      can_scale_rows <- sum(valid_rows) >= 2 && n_vars >= 2

      path_sig <- file.path(output_dir, "clinical_params_summary_heatmap.pdf")
      grDevices::pdf(path_sig,
                     width = max(8, n_vars * 1.2 + 3),
                     height = max(6, n_metrics * 0.4 + 2))
      tryCatch({
        pheatmap::pheatmap(
          neglogp_mat,
          color = viridis::viridis(100, option = "D"),
          scale = if (can_scale_rows) "row" else "none",
          cluster_rows = n_metrics >= 3,
          cluster_cols = n_vars >= 3,
          display_numbers = sig_mat,
          number_color = "black",
          fontsize_number = 10,
          fontsize_row = 8,
          fontsize_col = 9,
          main = sprintf("Clinical Variable Associations with Network Metrics (%s)\n[-log10(p_adj)%s, stars = BH significance]",
                         tissue_label,
                         if (can_scale_rows) ", Z-scored by metric" else ""),
          angle_col = 45
        )
      }, error = function(e) {
        log_warning(sprintf("Significance pheatmap failed: %s", e$message))
      })
      grDevices::dev.off()
      figures$summary_heatmap <- path_sig

      # =====================================================================
      # Effect-size heatmap: RAW eta-squared with star overlays
      # =====================================================================
      path_raw <- file.path(output_dir, "clinical_params_effect_size_heatmap_raw.pdf")
      grDevices::pdf(path_raw,
                     width = max(8, n_vars * 1.2 + 3),
                     height = max(6, n_metrics * 0.4 + 2))
      tryCatch({
        pheatmap::pheatmap(
          eta2_mat,
          color = viridis::viridis(100, option = "D"),
          scale = "none",
          cluster_rows = n_metrics >= 3,
          cluster_cols = n_vars >= 3,
          display_numbers = sig_mat,
          number_color = "black",
          fontsize_number = 10,
          fontsize_row = 8,
          fontsize_col = 9,
          main = sprintf("Effect Sizes: All Clinical Variables vs Network Metrics (%s)\n[Raw eta-sq / rho-sq, stars = BH significance]",
                         tissue_label),
          angle_col = 45
        )
      }, error = function(e) {
        log_warning(sprintf("Raw effect size pheatmap failed: %s", e$message))
      })
      grDevices::dev.off()
      figures$effect_size_heatmap_raw <- path_raw

      # =====================================================================
      # Effect-size heatmap: Z-scored by metric (row) with star overlays
      # =====================================================================
      path_zscore <- file.path(output_dir, "clinical_params_effect_size_heatmap.pdf")
      grDevices::pdf(path_zscore,
                     width = max(8, n_vars * 1.2 + 3),
                     height = max(6, n_metrics * 0.4 + 2))
      # Recheck row variance on eta2 matrix
      eta2_row_vars <- apply(eta2_mat, 1, var, na.rm = TRUE)
      can_scale_eta2 <- sum(!is.na(eta2_row_vars) & eta2_row_vars > 0) >= 2 && n_vars >= 2

      tryCatch({
        pheatmap::pheatmap(
          eta2_mat,
          color = viridis::viridis(100, option = "D"),
          scale = if (can_scale_eta2) "row" else "none",
          cluster_rows = n_metrics >= 3,
          cluster_cols = n_vars >= 3,
          display_numbers = sig_mat,
          number_color = "black",
          fontsize_number = 10,
          fontsize_row = 8,
          fontsize_col = 9,
          main = sprintf("Effect Sizes: All Clinical Variables vs Network Metrics (%s)\n[%s, stars = BH significance]",
                         tissue_label,
                         if (can_scale_eta2) "Z-scored by metric" else "Raw eta-sq"),
          angle_col = 45
        )
      }, error = function(e) {
        log_warning(sprintf("Z-scored effect size pheatmap failed: %s", e$message))
      })
      grDevices::dev.off()
      figures$effect_size_heatmap <- path_zscore

      # =====================================================================
      # Bubble matrix plots: effect size x significance for all combinations
      # =====================================================================
      tryCatch({
        bubble_figs <- generate_clinical_bubble_matrix(summary_df, output_dir, tissue_label)
        figures <- c(figures, bubble_figs)
      }, error = function(e) {
        log_warning(sprintf("Bubble matrix generation failed: %s", e$message))
      })

      # Age-induction confounding sub-analysis
      if ("induction" %in% names(plot_df) && "age" %in% names(plot_df)) {
        tryCatch({
          confound_figs <- generate_age_induction_confound_analysis(
            plot_df, output_dir, tissue_label, available_metrics)
          figures <- c(figures, confound_figs)
        }, error = function(e) {
          log_warning(sprintf("Confounding sub-analysis failed: %s", e$message))
        })
      }

      # Save CSV summary
      write.csv(summary_df %>% dplyr::select(clinical_var, metric, p_value,
                                              p_adj, eta2, sig_star),
                file.path(output_dir, "clinical_params_summary.csv"),
                row.names = FALSE)
      figures$summary_csv <- file.path(output_dir, "clinical_params_summary.csv")

      log_message(sprintf("  Saved clinical parameter summary heatmaps and CSV (%s)", tissue_label))
    }
  }, error = function(e) log_warning(sprintf("Summary heatmap failed: %s", e$message)))

  log_message(sprintf("  Generated %d clinical parameter figures (%s)", length(figures), tissue_label))

  figures
}


# ==============================================================================
# BIMODAL DISTRIBUTION INVESTIGATION
# ==============================================================================

#' Investigate whether the bimodal prediction distribution in Non-Stable
#' patients is driven by Borderline vs Reject status or clinical parameters
#'
#' @param plot_df Unified data frame with clinical columns
#' @param prediction_results Prediction results from run_predictions()
#' @param output_dir Predictions output directory
#' @param cfg Configuration list
#' @return List of figure paths and summary table path
generate_bimodal_investigation <- function(plot_df, prediction_results, output_dir, cfg) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  pred_df <- prediction_results$patient_predictions
  if (is.null(pred_df) || nrow(pred_df) == 0) return(figures)

  # =========================================================================
  # 1. Three-class prediction distribution (Stable / Borderline / Reject)
  # =========================================================================
  tryCatch({
    # Merge 3-class status from plot_df (patient-level)
    patient_status <- plot_df %>%
      dplyr::filter(timepoint == 0, tissue == "PBMC") %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      dplyr::select(sample_id, status_3mo)

    pred_3class <- pred_df %>%
      dplyr::select(-dplyr::any_of("status_3mo")) %>%
      dplyr::left_join(patient_status, by = "sample_id")

    outcome_cols <- get_colors("outcome", cfg)

    p <- ggplot2::ggplot(pred_3class,
                         ggplot2::aes(x = predicted_prob, fill = status_3mo)) +
      ggplot2::geom_density(alpha = 0.5, color = NA) +
      ggplot2::geom_rug(ggplot2::aes(color = status_3mo), alpha = 0.7,
                        length = ggplot2::unit(0.03, "npc")) +
      ggplot2::geom_vline(xintercept = prediction_results$optimal_threshold,
                          linetype = "dashed", color = "grey30", linewidth = 0.8) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::scale_color_manual(values = outcome_cols, guide = "none") +
      ggplot2::labs(
        title = "Prediction Distribution by 3-Class Outcome",
        subtitle = "Borderline and Reject shown separately within Non-Stable",
        x = "Predicted Probability of Non-Stable",
        y = "Density",
        fill = "Outcome (3-class)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, "prediction_distribution_3class.pdf")
    save_plot(path, p, width = 8, height = 5)
    figures$pred_dist_3class <- path
    log_message("  Created 3-class prediction distribution")

    # Also create histogram version for Non-Stable only
    nonstable_df <- pred_3class %>%
      dplyr::filter(status_3mo %in% c("Borderline", "Reject"))

    if (nrow(nonstable_df) >= 5) {
      p_ns <- ggplot2::ggplot(nonstable_df,
                              ggplot2::aes(x = predicted_prob, fill = status_3mo)) +
        ggplot2::geom_histogram(alpha = 0.7, position = "identity", bins = 12) +
        ggplot2::geom_rug(ggplot2::aes(color = status_3mo), alpha = 0.7) +
        ggplot2::scale_fill_manual(values = outcome_cols) +
        ggplot2::scale_color_manual(values = outcome_cols, guide = "none") +
        ggplot2::labs(
          title = "Prediction Distribution: Non-Stable Patients Only",
          subtitle = sprintf("Borderline (n=%d) vs Reject (n=%d)",
                             sum(nonstable_df$status_3mo == "Borderline"),
                             sum(nonstable_df$status_3mo == "Reject")),
          x = "Predicted Probability of Non-Stable",
          y = "Count",
          fill = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(output_dir, "prediction_distribution_nonstable_only.pdf")
      save_plot(path, p_ns, width = 8, height = 5)
      figures$pred_dist_nonstable <- path
    }
  }, error = function(e) {
    log_warning(sprintf("  3-class distribution failed: %s", e$message))
  })

  # =========================================================================
  # 2. Clinical parameter overlay plots on prediction distribution
  # =========================================================================
  clinical_vars <- list(
    list(col = "etiology_category", label = "Etiology", color_key = "etiology"),
    list(col = "donor_type", label = "Donor Type", color_key = "donor_type"),
    list(col = "prior_transplant", label = "Prior Transplant", color_key = "prior_transplant"),
    list(col = "pre_tx_dsa", label = "Pre-Tx DSA", color_key = "pre_tx_dsa"),
    list(col = "pra_class_i_cat", label = "PRA Class I", color_key = "pra"),
    list(col = "pra_class_ii_cat", label = "PRA Class II", color_key = "pra")
  )

  # Merge clinical data from plot_df into pred_df
  clinical_cols <- c("sample_id", "etiology_category", "donor_type",
                     "prior_transplant", "pre_tx_dsa",
                     "pra_class_i_cat", "pra_class_ii_cat", "age")
  available_clinical <- intersect(clinical_cols, names(plot_df))

  if (length(available_clinical) > 1) {
    patient_clinical <- plot_df %>%
      dplyr::filter(timepoint == 0, tissue == "PBMC") %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      dplyr::select(dplyr::all_of(available_clinical))

    pred_clinical <- pred_df %>%
      dplyr::left_join(patient_clinical, by = "sample_id")

    for (cvar in clinical_vars) {
      if (!cvar$col %in% names(pred_clinical)) next

      var_df <- pred_clinical %>%
        dplyr::filter(!is.na(.data[[cvar$col]]))

      if (nrow(var_df) < 10) next

      colors <- tryCatch(get_colors(cvar$color_key, cfg), error = function(e) NULL)

      # Full distribution colored by clinical variable
      p <- ggplot2::ggplot(var_df,
                           ggplot2::aes(x = predicted_prob,
                                        fill = .data[[cvar$col]])) +
        ggplot2::geom_density(alpha = 0.4, color = NA) +
        ggplot2::geom_rug(ggplot2::aes(color = .data[[cvar$col]]), alpha = 0.5) +
        ggplot2::geom_vline(xintercept = prediction_results$optimal_threshold,
                            linetype = "dashed", color = "grey30", linewidth = 0.8) +
        ggplot2::labs(
          title = sprintf("Prediction Distribution by %s", cvar$label),
          x = "Predicted Probability of Non-Stable",
          y = "Density",
          fill = cvar$label,
          color = cvar$label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      if (!is.null(colors)) {
        p <- p +
          ggplot2::scale_fill_manual(values = colors) +
          ggplot2::scale_color_manual(values = colors, guide = "none")
      }

      path <- file.path(output_dir, sprintf("prediction_dist_by_%s.pdf", cvar$col))
      save_plot(path, p, width = 8, height = 5)
      figures[[paste0("pred_dist_", cvar$col)]] <- path

      # Non-Stable only histogram
      ns_df <- var_df %>%
        dplyr::filter(status_3mo == "Non-Stable")

      if (nrow(ns_df) >= 5) {
        p_ns <- ggplot2::ggplot(ns_df,
                                ggplot2::aes(x = predicted_prob,
                                             fill = .data[[cvar$col]])) +
          ggplot2::geom_histogram(alpha = 0.7, position = "identity", bins = 10) +
          ggplot2::labs(
            title = sprintf("Non-Stable Predictions by %s", cvar$label),
            subtitle = sprintf("n = %d Non-Stable patients", nrow(ns_df)),
            x = "Predicted Probability of Non-Stable",
            y = "Count",
            fill = cvar$label
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "bottom")

        if (!is.null(colors)) {
          p_ns <- p_ns + ggplot2::scale_fill_manual(values = colors)
        }

        path <- file.path(output_dir, sprintf("prediction_dist_nonstable_%s.pdf", cvar$col))
        save_plot(path, p_ns, width = 8, height = 5)
        figures[[paste0("pred_dist_nonstable_", cvar$col)]] <- path
      }
    }

    # Age overlay (continuous - scatter)
    if ("age" %in% names(pred_clinical)) {
      age_df <- pred_clinical %>% dplyr::filter(!is.na(age))
      if (nrow(age_df) >= 10) {
        binary_cols <- get_colors("binary_outcome", cfg)

        # Convert numeric actual_outcome to factor for discrete scale
        age_df <- age_df %>%
          dplyr::mutate(outcome_label = factor(
            ifelse(actual_outcome == 1, "Non-Stable", "Stable"),
            levels = c("Stable", "Non-Stable")))

        p <- ggplot2::ggplot(age_df,
                             ggplot2::aes(x = age, y = predicted_prob,
                                          color = outcome_label)) +
          ggplot2::geom_point(size = 3, alpha = 0.7) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "grey30",
                               linetype = "dashed", linewidth = 0.8) +
          ggplot2::geom_hline(yintercept = prediction_results$optimal_threshold,
                              linetype = "dashed", color = "grey50") +
          ggplot2::scale_color_manual(values = binary_cols) +
          ggplot2::labs(
            title = "Predicted Probability vs Age",
            x = "Age (years)",
            y = "Predicted Probability of Non-Stable",
            color = "Actual Outcome"
          ) +
          theme_tcr()

        cor_test <- tryCatch(
          cor.test(age_df$age, age_df$predicted_prob, method = "spearman"),
          error = function(e) NULL
        )
        if (!is.null(cor_test)) {
          p <- p + ggplot2::labs(
            subtitle = sprintf("Spearman rho = %.3f, p = %.4f",
                               cor_test$estimate, cor_test$p.value)
          )
        }

        path <- file.path(output_dir, "prediction_dist_by_age.pdf")
        save_plot(path, p, width = 8, height = 6)
        figures$pred_dist_age <- path
      }
    }
  }

  # =========================================================================
  # 3. Bimodal driver analysis — statistical summary
  # =========================================================================
  tryCatch({
    # Merge all clinical data with predictions
    patient_clinical <- plot_df %>%
      dplyr::filter(timepoint == 0, tissue == "PBMC") %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      dplyr::select(sample_id, status_3mo,
                    dplyr::any_of(c("etiology_category", "donor_type",
                                    "prior_transplant", "pre_tx_dsa",
                                    "pra_class_i_cat", "pra_class_ii_cat",
                                    "age", "pra_class_i", "pra_class_ii")))

    pred_analysis <- pred_df %>%
      dplyr::select(-dplyr::any_of("status_3mo")) %>%
      dplyr::left_join(patient_clinical, by = "sample_id") %>%
      dplyr::filter(status_3mo %in% c("Borderline", "Reject"))

    if (nrow(pred_analysis) >= 5) {
      results <- list()

      # Test 3-class status (Borderline vs Reject)
      if ("status_3mo" %in% names(pred_analysis) &&
          length(unique(pred_analysis$status_3mo)) >= 2) {
        wt <- tryCatch(
          wilcox.test(predicted_prob ~ status_3mo, data = pred_analysis),
          error = function(e) NULL
        )
        results[[length(results) + 1]] <- data.frame(
          variable = "status_3mo (Borderline vs Reject)",
          type = "categorical",
          test = "Wilcoxon",
          statistic = if (!is.null(wt)) wt$statistic else NA,
          p_value = if (!is.null(wt)) wt$p.value else NA,
          n = nrow(pred_analysis),
          stringsAsFactors = FALSE
        )
      }

      # Test each categorical clinical variable
      cat_vars <- c("etiology_category", "donor_type", "prior_transplant",
                    "pre_tx_dsa", "pra_class_i_cat", "pra_class_ii_cat")
      for (v in cat_vars) {
        if (!v %in% names(pred_analysis)) next
        valid <- pred_analysis %>% dplyr::filter(!is.na(.data[[v]]))
        n_groups <- length(unique(valid[[v]]))
        if (n_groups < 2 || nrow(valid) < 5) next

        test_result <- tryCatch({
          if (n_groups == 2) {
            wt <- wilcox.test(as.formula(paste("predicted_prob ~", v)), data = valid)
            list(test = "Wilcoxon", stat = wt$statistic, p = wt$p.value)
          } else {
            kt <- kruskal.test(as.formula(paste("predicted_prob ~", v)), data = valid)
            list(test = "Kruskal-Wallis", stat = kt$statistic, p = kt$p.value)
          }
        }, error = function(e) NULL)

        if (!is.null(test_result)) {
          results[[length(results) + 1]] <- data.frame(
            variable = v,
            type = "categorical",
            test = test_result$test,
            statistic = test_result$stat,
            p_value = test_result$p,
            n = nrow(valid),
            stringsAsFactors = FALSE
          )
        }
      }

      # Test continuous variables (age, PRA)
      cont_vars <- c("age", "pra_class_i", "pra_class_ii")
      for (v in cont_vars) {
        if (!v %in% names(pred_analysis)) next
        valid <- pred_analysis %>% dplyr::filter(!is.na(.data[[v]]))
        if (nrow(valid) < 5) next

        cor_test <- tryCatch(
          cor.test(valid[[v]], valid$predicted_prob, method = "spearman"),
          error = function(e) NULL
        )

        if (!is.null(cor_test)) {
          results[[length(results) + 1]] <- data.frame(
            variable = v,
            type = "continuous",
            test = "Spearman",
            statistic = cor_test$estimate,
            p_value = cor_test$p.value,
            n = nrow(valid),
            stringsAsFactors = FALSE
          )
        }
      }

      # Hartigan's dip test for bimodality
      if (requireNamespace("diptest", quietly = TRUE)) {
        dip_result <- tryCatch({
          diptest::dip.test(pred_analysis$predicted_prob)
        }, error = function(e) NULL)

        if (!is.null(dip_result)) {
          results[[length(results) + 1]] <- data.frame(
            variable = "bimodality (dip test)",
            type = "distribution",
            test = "Hartigan dip",
            statistic = dip_result$statistic,
            p_value = dip_result$p.value,
            n = nrow(pred_analysis),
            stringsAsFactors = FALSE
          )
        }
      }

      if (length(results) > 0) {
        summary_df <- dplyr::bind_rows(results) %>%
          dplyr::arrange(p_value)

        summary_dir <- file.path(dirname(output_dir), "..", "Summaries", "PredictiveModels")
        if (!dir.exists(summary_dir)) {
          summary_dir <- file.path(cfg$paths$summary_dir %||% "output/Summaries",
                                   "PredictiveModels")
        }
        dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

        summary_path <- file.path(summary_dir, "bimodal_driver_analysis.csv")
        utils::write.csv(summary_df, summary_path, row.names = FALSE)
        figures$bimodal_summary <- summary_path

        log_message("  Bimodal driver analysis results:")
        for (i in seq_len(nrow(summary_df))) {
          row <- summary_df[i, ]
          sig <- if (row$p_value < 0.05) " *" else ""
          log_message(sprintf("    %s: %s stat=%.3f, p=%.4f%s",
                              row$variable, row$test, row$statistic,
                              row$p_value, sig))
        }
      }
    }
  }, error = function(e) {
    log_warning(sprintf("  Bimodal driver analysis failed: %s", e$message))
  })

  log_message(sprintf("  Generated %d bimodal investigation figures", length(figures)))

  figures
}


# ==============================================================================
# REPRESENTATIVE NETWORK VISUALIZATIONS
# ==============================================================================

#' Generate representative network visualizations for each clinical outcome
#'
#' Creates igraph visualizations comparing network topology across clinical outcomes.
#' Selects 3 representative patients (one per outcome: Stable, Borderline, Reject)
#' that have data for both PBMC and Kidney tissues.
#'
#' @param plot_df Data frame with unified metrics (used to identify representative patients)
#' @param cfg Configuration list with paths
#' @param output_dir Output directory for figures
#' @return List of figure paths
#' @export
generate_representative_network_figures <- function(plot_df, cfg, output_dir) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  # Load igraph if not already loaded
  if (!requireNamespace("igraph", quietly = TRUE)) {
    log_warning("igraph package not available - skipping representative network figures")
    return(figures)
  }

  # ===========================================================================
  # GET NETWORK VISUALIZATION PARAMETERS FROM CONFIG
  # ===========================================================================
  net_viz_cfg <- cfg$network_visualization

  # Edge visibility parameters from config (with defaults)
  edge_alpha_cfg <- net_viz_cfg$edge_alpha %||% list(
    very_large = 0.08,
    large = 0.15,
    medium = 0.30,
    small = 0.45,
    very_small = 0.60
  )

  edge_width_cfg <- net_viz_cfg$edge_width %||% list(
    very_large = 0.3,
    large = 0.5,
    medium = 0.8,
    small = 1.2
  )

  # Edge weight scaling parameters
  scale_by_weight <- net_viz_cfg$scale_by_weight %||% TRUE
  weight_scale_min <- net_viz_cfg$weight_scale_min %||% 0.5
  weight_scale_max <- net_viz_cfg$weight_scale_max %||% 2.0

  # Node appearance - use config defaults
  model_cols <- get_colors("model", cfg)
  node_color <- net_viz_cfg$node_color %||% model_cols["Combined"]
  node_size <- net_viz_cfg$node_size %||% 2.5
  node_frame_color <- net_viz_cfg$node_frame_color %||% "#34495E"
  node_frame_width <- net_viz_cfg$node_frame_width %||% 0.6

  # Max nodes for visualization
  max_nodes_for_viz <- net_viz_cfg$max_nodes_for_viz %||% 10000

  # ===========================================================================
  # 1. Identify 3 representative patients (one per outcome) with both tissues
  # ===========================================================================

  log_message("  Identifying 3 representative patients for network visualization...")
  log_message("  (Selecting patients with both PBMC and Kidney data)")

  # Use timepoint 0 data for representative selection (baseline)
  baseline_df <- plot_df %>%
    dplyr::filter(timepoint == 0, !is.na(status_3mo), !is.na(tissue))

  if (nrow(baseline_df) < 6) {
    log_warning("Insufficient baseline data for representative network selection")
    return(figures)
  }

  # Key metrics for selecting representatives
  rep_metrics <- c("modularity", "density", "mean_degree", "n_nodes")
  rep_metrics <- intersect(rep_metrics, names(baseline_df))

  if (length(rep_metrics) < 2) {
    log_warning("Insufficient metrics for representative selection")
    return(figures)
  }

  # Find patients who have BOTH PBMC and Kidney data at baseline
  patients_with_both <- baseline_df %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarise(
      n_tissues = dplyr::n_distinct(tissue),
      has_pbmc = any(tissue == "PBMC"),
      has_kidney = any(tissue == "Kidney"),
      status_3mo = dplyr::first(status_3mo),
      .groups = "drop"
    ) %>%
    dplyr::filter(has_pbmc & has_kidney)

  # Select ONE representative patient per outcome
  representative_patients <- list()

  for (outcome in c("Stable", "Borderline", "Reject")) {
    # Get patients with this outcome and both tissues
    candidates <- patients_with_both %>%
      dplyr::filter(status_3mo == outcome)

    if (nrow(candidates) == 0) {
      log_warning(sprintf("No patients with both tissues for outcome: %s", outcome))
      next
    }

    # Get the metrics for these candidates (average across tissues)
    candidate_metrics <- baseline_df %>%
      dplyr::filter(sample_id %in% candidates$sample_id) %>%
      dplyr::group_by(sample_id) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(rep_metrics), ~mean(.x, na.rm = TRUE)),
        .groups = "drop"
      )

    # Calculate group means for this outcome
    group_means <- candidate_metrics %>%
      dplyr::summarise(dplyr::across(dplyr::all_of(rep_metrics), ~mean(.x, na.rm = TRUE)))

    # Calculate Euclidean distance from each candidate to group mean
    candidate_metrics <- candidate_metrics %>%
      dplyr::mutate(
        dist_to_mean = sqrt(
          rowSums((dplyr::select(., dplyr::all_of(rep_metrics)) -
                     as.numeric(group_means[1, rep_metrics]))^2, na.rm = TRUE)
        )
      )

    # Select patient closest to group mean
    rep_patient <- candidate_metrics %>%
      dplyr::arrange(dist_to_mean) %>%
      dplyr::slice(1)

    representative_patients[[outcome]] <- list(
      sample_id = rep_patient$sample_id,
      outcome = outcome
    )

    log_message(sprintf("    %s: %s", outcome, rep_patient$sample_id))
  }

  log_message(sprintf("  Selected %d representative patients", length(representative_patients)))

  # ===========================================================================
  # 2. Setup for network visualization
  # ===========================================================================

  # Cache directory for pre-computed layouts and visualization data.
  # Layout computation (FR, KK, DrL) is the dominant cost; caching avoids
  # redundant re-computation when the underlying network files haven't changed.
  viz_cache_dir <- file.path(output_dir, ".cache")
  dir.create(viz_cache_dir, recursive = TRUE, showWarnings = FALSE)

  # Define network directory
  network_dir <- file.path(cfg$paths$processed_dir, "Networks")

  if (!dir.exists(network_dir)) {
    log_warning(sprintf("Network directory not found: %s", network_dir))
    return(figures)
  }
  # Outcome colors for network visualization - use config colors
  outcome_vertex_colors <- get_colors("outcome", cfg)

  # Helper function to load and prepare network for visualization
  load_network_graph <- function(network_file) {
    if (!file.exists(network_file)) return(NULL)

    network <- readRDS(network_file)

    g <- if (inherits(network, "igraph")) {
      network
    } else if (is.list(network) && "graph" %in% names(network)) {
      network$graph
    } else if (is.list(network) && "g" %in% names(network)) {
      network$g
    } else if (is.list(network) && "edges" %in% names(network)) {
      edges_df <- network$edges
      igraph::graph_from_data_frame(edges_df[, c("from", "to")], directed = FALSE)
    } else {
      NULL
    }

    return(g)
  }

  # Helper function to prepare visualization subset with improved structure visibility
  # ALWAYS subsamples to EXACTLY target_nodes for consistent comparison across networks
  # When force_exact = TRUE, networks larger than target will be subsampled to EXACTLY target
  # This is critical for fair visual comparison - all panels should show the same number of nodes
  prepare_viz_network <- function(g, max_nodes = 10000, force_exact = FALSE) {
    full_n_nodes <- igraph::vcount(g)
    full_n_edges <- igraph::ecount(g)

    # Determine if we need to subsample
    needs_sampling <- full_n_nodes > max_nodes

    if (needs_sampling) {
      # Use degree-weighted sampling from the full network to preserve structure
      # and guarantee exactly max_nodes nodes in the output
      degrees <- igraph::degree(g)
      current_nodes <- full_n_nodes

      # Weight by degree (higher degree = more likely to be sampled)
      # This preserves hub structure and general topology
      probs <- (degrees + 1) / sum(degrees + 1)

      # Sample EXACTLY max_nodes nodes
      sampled_indices <- sample(seq_len(current_nodes), size = max_nodes,
                                 prob = probs, replace = FALSE)

      g_viz <- igraph::induced_subgraph(g, sampled_indices)

      # Verify exact count
      if (igraph::vcount(g_viz) != max_nodes) {
        g_viz <- igraph::induced_subgraph(g, sort(sampled_indices)[1:max_nodes])
      }
    } else {
      # Network is already smaller than or equal to target - use full network
      g_viz <- g
    }

    list(
      g_viz = g_viz,
      full_n_nodes = full_n_nodes,
      full_n_edges = full_n_edges,
      n_viz = igraph::vcount(g_viz)
    )
  }

  # Helper function to compute layout optimized for structure visibility
  # Uses community-aware layouts to highlight modularity differences
  compute_layout <- function(g_viz) {
    n <- igraph::vcount(g_viz)

    # Detect communities for layout guidance
    comm <- tryCatch(igraph::cluster_louvain(g_viz), error = function(e) NULL)

    if (n > 3000) {
      # DrL is good for very large networks - fast and shows global structure
      layout <- tryCatch({
        igraph::layout_with_drl(g_viz, options = list(
          simmer.attraction = 0,
          crunch.iterations = 40,
          crunch.temperature = 20,
          simmer.iterations = 50
        ))
      }, error = function(e) {
        igraph::layout_with_fr(g_viz, niter = 500, weights = NULL)
      })
    } else if (n > 1000) {
      # For medium-large networks, use Fruchterman-Reingold with tuned parameters
      # Lower area parameter to spread things out more
      layout <- igraph::layout_with_fr(g_viz, niter = 1000,
                                        weights = NULL)
    } else if (n > 200) {
      # For medium networks, use more iterations
      layout <- igraph::layout_with_fr(g_viz, niter = 1500, weights = NULL)
    } else {
      # For small networks, use Kamada-Kawai for cleaner structure
      layout <- tryCatch({
        igraph::layout_with_kk(g_viz)
      }, error = function(e) {
        igraph::layout_with_fr(g_viz, niter = 2000, weights = NULL)
      })
    }

    # Normalize layout to unit square for consistent scaling
    x_range <- range(layout[, 1])
    y_range <- range(layout[, 2])

    if (diff(x_range) > 0) {
      layout[, 1] <- (layout[, 1] - x_range[1]) / diff(x_range)
    } else {
      layout[, 1] <- 0.5
    }

    if (diff(y_range) > 0) {
      layout[, 2] <- (layout[, 2] - y_range[1]) / diff(y_range)
    } else {
      layout[, 2] <- 0.5
    }

    layout
  }

  # Helper: load or compute visualization data (subgraph + layout + metrics)
  # for a single network file.  Cache is keyed on the network file's

  # modification time and the target node count, so it auto-invalidates
  # when the network is rebuilt or the visualization target changes.
  load_or_compute_viz <- function(network_file, target_nodes, force_exact = FALSE) {
    g <- load_network_graph(network_file)
    if (is.null(g)) return(NULL)

    net_mtime <- as.numeric(file.mtime(network_file))
    cache_key <- sprintf("%s_%d_%s",
                         tools::file_path_sans_ext(basename(network_file)),
                         target_nodes, force_exact)
    cache_file <- file.path(viz_cache_dir, paste0(cache_key, ".rds"))

    # Try loading from cache
    if (file.exists(cache_file)) {
      cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
      if (!is.null(cached) && !is.null(cached$mtime) &&
          isTRUE(abs(cached$mtime - net_mtime) < 1)) {
        # Rebuild the igraph objects from edge lists (igraph objects
        # survive serialisation but we verify vertex count as a sanity check)
        if (!is.null(cached$g_viz) &&
            igraph::vcount(cached$g_viz) == cached$viz_data$n_viz) {
          log_message(sprintf("      Loaded cached layout for %s", basename(network_file)))
          return(cached)
        }
      }
    }

    # Compute from scratch
    viz_data <- prepare_viz_network(g, max_nodes = target_nodes,
                                    force_exact = force_exact)
    layout <- compute_layout(viz_data$g_viz)

    modularity_val <- tryCatch({
      igraph::modularity(igraph::cluster_louvain(g))
    }, error = function(e) NA)
    density_val <- igraph::edge_density(g)
    n_communities <- tryCatch({
      length(unique(igraph::membership(igraph::cluster_louvain(g))))
    }, error = function(e) NA)

    result <- list(
      g_full = g,
      g_viz = viz_data$g_viz,
      layout = layout,
      viz_data = viz_data,
      metrics = list(
        n_nodes = viz_data$full_n_nodes,
        n_edges = viz_data$full_n_edges,
        density = density_val,
        modularity = modularity_val,
        n_communities = n_communities
      ),
      mtime = net_mtime
    )

    # Save to cache (igraph objects serialise fine with saveRDS)
    tryCatch(saveRDS(result, cache_file), error = function(e) NULL)

    result
  }

  # Helper function to plot a single network with improved visibility

  # Uses consistent solid outcome-based coloring for proper comparison
  plot_network_enhanced <- function(g_viz, layout, outcome) {
    n_viz <- igraph::vcount(g_viz)
    base_color <- outcome_vertex_colors[outcome]

    # Calculate degree for sizing only (no shading)
    degrees <- igraph::degree(g_viz)

    # Scale vertex sizes by degree - more pronounced for structure visibility
    # Smaller networks get slightly larger base size for visibility
    size_scale <- if (n_viz < 1000) 4 else if (n_viz < 3000) 2.5 else if (n_viz < 7000) 1.8 else 1.2
    vertex_sizes <- size_scale * (0.4 + log1p(degrees) / max(log1p(degrees) + 0.01) * 1.8)

    # Use solid outcome color for all nodes (no degree-based shading)
    vertex_colors <- adjustcolor(base_color, alpha.f = 0.75)

    # Calculate edge transparency based on network size
    # Uses config-based parameters for edge visibility
    # Edges should be clearly visible to show network structure
    n_edges <- igraph::ecount(g_viz)
    edge_alpha <- if (n_edges > 100000) {
      edge_alpha_cfg$very_large
    } else if (n_edges > 50000) {
      (edge_alpha_cfg$very_large + edge_alpha_cfg$large) / 2
    } else if (n_edges > 20000) {
      edge_alpha_cfg$large
    } else if (n_edges > 10000) {
      (edge_alpha_cfg$large + edge_alpha_cfg$medium) / 2
    } else if (n_edges > 5000) {
      edge_alpha_cfg$medium
    } else if (n_edges > 1000) {
      edge_alpha_cfg$small
    } else {
      edge_alpha_cfg$very_small
    }

    # Calculate edge width based on network size - uses config parameters
    edge_width <- if (n_edges > 50000) {
      edge_width_cfg$very_large
    } else if (n_edges > 10000) {
      edge_width_cfg$large
    } else if (n_edges > 5000) {
      (edge_width_cfg$large + edge_width_cfg$medium) / 2
    } else if (n_edges > 1000) {
      edge_width_cfg$medium
    } else {
      edge_width_cfg$small
    }

    # If edge weights are available, scale by weight (if enabled in config)
    edge_weights <- igraph::E(g_viz)$weight
    if (scale_by_weight && !is.null(edge_weights) && length(edge_weights) > 0) {
      # Normalize weights to config-specified range for width scaling
      weight_range <- range(edge_weights, na.rm = TRUE)
      if (diff(weight_range) > 0) {
        weight_scale_range <- weight_scale_max - weight_scale_min
        normalized_weights <- weight_scale_min + weight_scale_range *
          (edge_weights - weight_range[1]) / diff(weight_range)
        edge_width <- edge_width * normalized_weights
      }
    }

    # Plot with optimized parameters for structure visibility
    # Uses config-based parameters where available
    igraph::plot.igraph(
      g_viz,
      layout = layout,
      vertex.size = vertex_sizes,
      vertex.color = adjustcolor(base_color, alpha.f = 0.75),
      vertex.frame.color = adjustcolor("black", alpha.f = 0.7),
      vertex.frame.width = node_frame_width,
      vertex.label = NA,
      edge.color = adjustcolor("gray30", alpha.f = edge_alpha),  # Darker gray
      edge.width = edge_width,  # Dynamic edge width
      edge.curved = 0,
      rescale = FALSE,
      xlim = c(-0.05, 1.05),
      ylim = c(-0.05, 1.05),
      asp = 1
    )
  }

  # ===========================================================================
  # 3. Create individual network plots for each patient/tissue combination
  # ===========================================================================

  log_message("  Creating network visualizations...")

  for (outcome in names(representative_patients)) {
    rep_info <- representative_patients[[outcome]]
    patient_id <- rep_info$sample_id

    for (tissue_type in c("PBMC", "Kidney")) {
      network_file <- file.path(network_dir, sprintf("%s_tp00_%s_Network.rds", patient_id, tissue_type))

      tryCatch({
        # Use cached layout + viz data when available
        net_result <- load_or_compute_viz(network_file, target_nodes = 10000)
        if (is.null(net_result)) {
          log_warning(sprintf("Could not load network for %s %s", patient_id, tissue_type))
          next
        }

        g_viz <- net_result$g_viz
        layout <- net_result$layout
        viz_data <- net_result$viz_data
        modularity_val <- net_result$metrics$modularity
        density_val <- net_result$metrics$density
        n_communities <- net_result$metrics$n_communities

        if (viz_data$full_n_nodes > 10000) {
          log_message(sprintf("    %s %s: %d nodes -> %d for visualization",
                              patient_id, tissue_type, viz_data$full_n_nodes, viz_data$n_viz))
        }

        # Create figure
        fig_path <- file.path(output_dir, sprintf("network_%s_%s_%s.pdf",
                                                   tolower(outcome), tolower(tissue_type), patient_id))

        pdf(fig_path, width = 10, height = 10)
        par(mar = c(1, 1, 4, 1), bg = "white")

        plot_network_enhanced(g_viz, layout, outcome)

        # Title and metrics
        title(main = sprintf("%s - %s (%s)", outcome, tissue_type, patient_id),
              cex.main = 1.5, line = 2)

        viz_note <- if (viz_data$full_n_nodes > 10000) {
          sprintf(" [Showing %d of %d nodes]", viz_data$n_viz, viz_data$full_n_nodes)
        } else ""

        metrics_text <- sprintf(
          "Nodes: %d | Edges: %d | Density: %.4f | Modularity: %.3f | Communities: %s%s",
          viz_data$full_n_nodes, viz_data$full_n_edges, density_val,
          ifelse(is.na(modularity_val), NA, modularity_val),
          ifelse(is.na(n_communities), "NA", n_communities),
          viz_note
        )
        mtext(metrics_text, side = 3, line = 0.5, cex = 0.8)

        dev.off()

        key <- paste0(outcome, "_", tissue_type)
        figures[[key]] <- fig_path
        log_message(sprintf("    Created: %s", basename(fig_path)))

      }, error = function(e) {
        log_warning(sprintf("Failed to visualize %s %s: %s", patient_id, tissue_type, e$message))
      })
    }
  }

  # ===========================================================================
  # 4. Create combined comparison panels (3 patients x 2 tissues)
  # ===========================================================================

  log_message("  Creating comparison panels...")
  log_message("  (Sampling networks to TISSUE-SPECIFIC minimum node count for fair comparison)")

  # ===========================================================================
  # First, load ALL networks and compute tissue-specific minimums
  # ===========================================================================
  all_networks <- list()
  all_metrics <- list()

  for (tissue_type in c("PBMC", "Kidney")) {
    for (outcome in c("Stable", "Borderline", "Reject")) {
      if (!outcome %in% names(representative_patients)) next

      patient_id <- representative_patients[[outcome]]$sample_id
      network_file <- file.path(network_dir, sprintf("%s_tp00_%s_Network.rds", patient_id, tissue_type))

      if (!file.exists(network_file)) next

      tryCatch({
        g <- load_network_graph(network_file)
        if (is.null(g)) next

        key <- paste0(outcome, "_", tissue_type)
        all_networks[[key]] <- g
        all_metrics[[key]] <- list(
          outcome = outcome,
          tissue = tissue_type,
          patient_id = patient_id,
          n_nodes = igraph::vcount(g),
          n_edges = igraph::ecount(g),
          density = igraph::edge_density(g),
          modularity = tryCatch({
            igraph::modularity(igraph::cluster_louvain(g))
          }, error = function(e) NA)
        )
      }, error = function(e) NULL)
    }
  }

  # Calculate TISSUE-SPECIFIC minimum node counts
  # Each tissue gets its own target so PBMC and Kidney are comparable within tissue
  tissue_targets <- list()
  for (tissue_type in c("PBMC", "Kidney")) {
    tissue_keys <- grep(paste0("_", tissue_type, "$"), names(all_metrics), value = TRUE)
    if (length(tissue_keys) > 0) {
      tissue_node_counts <- sapply(tissue_keys, function(k) all_metrics[[k]]$n_nodes)
      tissue_min <- min(tissue_node_counts)
      tissue_targets[[tissue_type]] <- min(tissue_min, max_nodes_for_viz)
      log_message(sprintf("    %s node counts: %s -> target: %d",
                          tissue_type,
                          paste(names(tissue_node_counts), "=", tissue_node_counts, collapse = ", "),
                          tissue_targets[[tissue_type]]))
    }
  }

  # ===========================================================================
  # Create side-by-side comparison for each tissue using tissue-specific target
  # ===========================================================================
  for (tissue_type in c("PBMC", "Kidney")) {
    if (is.null(tissue_targets[[tissue_type]])) next
    target_nodes <- tissue_targets[[tissue_type]]

    tissue_viz_results <- list()

    for (outcome in c("Stable", "Borderline", "Reject")) {
      if (!outcome %in% names(representative_patients)) next

      patient_id <- representative_patients[[outcome]]$sample_id
      network_file <- file.path(network_dir, sprintf("%s_tp00_%s_Network.rds", patient_id, tissue_type))
      if (!file.exists(network_file)) next

      # Use cached layout + viz data with tissue-specific target
      net_result <- load_or_compute_viz(network_file, target_nodes = target_nodes,
                                         force_exact = TRUE)
      if (!is.null(net_result)) {
        net_result$metrics$outcome <- outcome
        net_result$metrics$tissue <- tissue_type
        net_result$metrics$patient_id <- patient_id
        tissue_viz_results[[outcome]] <- net_result
        log_message(sprintf("      %s_%s: %d nodes -> %d nodes for visualization",
                            outcome, tissue_type, net_result$metrics$n_nodes,
                            net_result$viz_data$n_viz))
      }
    }

    if (length(tissue_viz_results) < 2) next

    viz_node_counts <- sapply(tissue_viz_results, function(x) x$viz_data$n_viz)
    log_message(sprintf("    %s visualization node counts: %s",
                        tissue_type, paste(names(viz_node_counts), "=", viz_node_counts, collapse = ", ")))

    # Create comparison figure
    comparison_path <- file.path(output_dir, sprintf("network_comparison_%s.pdf", tolower(tissue_type)))

    pdf(comparison_path, width = 18, height = 7)
    par(mfrow = c(1, length(tissue_viz_results)), mar = c(1, 1, 4, 1), bg = "white")

    for (outcome in c("Stable", "Borderline", "Reject")) {
      if (!outcome %in% names(tissue_viz_results)) next

      nr <- tissue_viz_results[[outcome]]
      g_viz <- nr$g_viz
      layout <- nr$layout
      metrics <- nr$metrics

      # Plot with enhanced visibility (solid colors, low edge alpha)
      plot_network_enhanced(g_viz, layout, outcome)

      # Title with patient ID
      title(main = sprintf("%s (%s)", outcome, metrics$patient_id), cex.main = 1.4, line = 2)

      # Show full network stats + visualization node count
      n_viz <- igraph::vcount(g_viz)
      n_edges_viz <- igraph::ecount(g_viz)
      if (n_viz < metrics$n_nodes) {
        mtext(sprintf("Full: %d nodes, %d edges, d=%.4f, Q=%.3f | Showing: %d nodes, %d edges",
                      metrics$n_nodes, metrics$n_edges, metrics$density,
                      ifelse(is.na(metrics$modularity), NA, metrics$modularity),
                      n_viz, n_edges_viz),
              side = 3, line = 0.5, cex = 0.65)
      } else {
        mtext(sprintf("n=%d, edges=%d, d=%.4f, Q=%.3f",
                      metrics$n_nodes, metrics$n_edges, metrics$density,
                      ifelse(is.na(metrics$modularity), NA, metrics$modularity)),
              side = 3, line = 0.5, cex = 0.75)
      }
    }

    dev.off()

    figures[[paste0("comparison_", tissue_type)]] <- comparison_path
    log_message(sprintf("    Created comparison: %s", basename(comparison_path)))
  }

  # ===========================================================================
  # 5. Create metrics comparison table figure
  # ===========================================================================

  if (length(representative_patients) >= 2) {

    # Compile metrics table for all 3 patients x 2 tissues
    # Reuses cached network data (layout + metrics) when available
    metrics_table <- do.call(rbind, lapply(names(representative_patients), function(outcome) {
      patient_id <- representative_patients[[outcome]]$sample_id

      do.call(rbind, lapply(c("PBMC", "Kidney"), function(tissue_type) {
        network_file <- file.path(network_dir, sprintf("%s_tp00_%s_Network.rds", patient_id, tissue_type))
        if (!file.exists(network_file)) return(NULL)

        tryCatch({
          net_result <- load_or_compute_viz(network_file, target_nodes = 10000)
          if (is.null(net_result)) return(NULL)
          g <- net_result$g_full

          data.frame(
            Outcome = outcome,
            Tissue = tissue_type,
            Patient = patient_id,
            Nodes = net_result$metrics$n_nodes,
            Edges = net_result$metrics$n_edges,
            Density = round(net_result$metrics$density, 4),
            Mean_Degree = round(mean(igraph::degree(g)), 2),
            Modularity = round(net_result$metrics$modularity, 3),
            stringsAsFactors = FALSE
          )
        }, error = function(e) NULL)
      }))
    }))

    if (!is.null(metrics_table) && nrow(metrics_table) > 0) {
      # Create table visualization using ggplot2
      metrics_long <- metrics_table %>%
        tidyr::pivot_longer(cols = c(Nodes, Edges, Density, Mean_Degree, Modularity),
                            names_to = "Metric", values_to = "Value") %>%
        dplyr::mutate(
          Label = paste0(Outcome, "\n", Tissue),
          Outcome = factor(Outcome, levels = c("Stable", "Borderline", "Reject")),
          Metric = factor(Metric, levels = c("Nodes", "Edges", "Density", "Mean_Degree", "Modularity"))
        )

      p <- ggplot2::ggplot(metrics_long, ggplot2::aes(x = Label, y = Value, fill = Outcome)) +
        ggplot2::geom_col(alpha = 0.8) +
        ggplot2::facet_wrap(~Metric, scales = "free_y", nrow = 1) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "Network Metrics for Representative Patients",
          subtitle = "3 patients (one per outcome) with both PBMC and Kidney data at baseline",
          x = "",
          y = "Value"
        ) +
        theme_tcr() +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
          strip.text = ggplot2::element_text(size = 10, face = "bold")
        )

      metrics_path <- file.path(output_dir, "representative_network_metrics.pdf")
      save_plot(metrics_path, p, width = 14, height = 6)
      figures$metrics_comparison <- metrics_path
      log_message(sprintf("    Created metrics comparison: %s", basename(metrics_path)))
    }
  }

  log_message(sprintf("  Generated %d representative network figures", length(figures)))

  figures
}


# ==============================================================================
# MODEL BENCHMARKING VISUALIZATIONS
# ==============================================================================

#' Generate visualizations for model benchmarking results
#'
#' Creates comparison plots, PR curves, and alluvial/flow diagrams for
#' predictive model benchmarking results.
#'
#' @param benchmark_results Results from run_predictive_benchmarking()
#' @param output_dir Output directory
#' @return List with paths to generated figures
#' @export
generate_benchmarking_figures <- function(benchmark_results, output_dir) {

  if (is.null(benchmark_results) || benchmark_results$status != "completed") {
    log_message("  No benchmarking results available")
    return(list())
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  figures <- list()

  # ===========================================================================
  # 1. Model Comparison Bar Plot
  # ===========================================================================

  tryCatch({
    comparison_df <- benchmark_results$comparisons$comparison

    if (!is.null(comparison_df) && nrow(comparison_df) > 0) {
      # Reshape for plotting
      comparison_long <- comparison_df %>%
        dplyr::filter(status == "success") %>%
        tidyr::pivot_longer(
          cols = c(auc, pr_auc, accuracy),
          names_to = "Metric",
          values_to = "Value"
        ) %>%
        dplyr::mutate(
          Metric = dplyr::case_when(
            Metric == "auc" ~ "ROC-AUC",
            Metric == "pr_auc" ~ "PR-AUC",
            Metric == "accuracy" ~ "Accuracy"
          )
        )

      p <- ggplot2::ggplot(comparison_long,
                            ggplot2::aes(x = model, y = Value, fill = Metric)) +
        ggplot2::geom_col(position = "dodge", alpha = 0.8) +
        ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
        ggplot2::scale_fill_manual(values = c("ROC-AUC" = get_colors("model", cfg)["Combined"],
                                               "PR-AUC" = get_colors("model", cfg)["Network-Only"],
                                               "Accuracy" = get_colors("model", cfg)["LOIO-CV"])) +
        ggplot2::scale_y_continuous(limits = c(0, 1)) +
        ggplot2::labs(
          title = "Predictive Model Comparison",
          subtitle = "Repeated stratified k-fold cross-validation",
          x = "Model",
          y = "Performance Metric",
          fill = "Metric"
        ) +
        theme_tcr() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

      path <- file.path(output_dir, "model_comparison_barplot.pdf")
      save_plot(path, p, width = 10, height = 7)
      figures$comparison <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Model comparison plot failed: %s", e$message))
  })

  # ===========================================================================
  # 2. Alluvial/Flow Diagram (Predicted vs Actual)
  # ===========================================================================

  tryCatch({
    predictions_df <- benchmark_results$best_model$cv_predictions

    if (!is.null(predictions_df)) {
      # Prepare data for alluvial plot
      alluvial_data <- predictions_df %>%
        dplyr::mutate(
          actual = as.character(outcome),
          predicted = as.character(.pred_class)
        ) %>%
        dplyr::count(actual, predicted, name = "freq")

      # Create alluvial visualization using ggplot
      # (Alternative to ggalluvial for better compatibility)

      # Create confusion-style flow plot
      p_flow <- ggplot2::ggplot(alluvial_data,
                                 ggplot2::aes(axis1 = actual, axis2 = predicted, y = freq)) +
        ggplot2::geom_alluvium(ggplot2::aes(fill = actual == predicted), alpha = 0.7) +
        ggplot2::geom_stratum() +
        ggplot2::geom_text(stat = "stratum", ggplot2::aes(label = after_stat(stratum))) +
        ggplot2::scale_fill_manual(values = get_colors("boolean", cfg),
                                    labels = c("TRUE" = "Correct", "FALSE" = "Incorrect")) +
        ggplot2::scale_x_discrete(limits = c("Actual", "Predicted"), expand = c(0.15, 0.05)) +
        ggplot2::labs(
          title = "Prediction Flow: Actual → Predicted Outcomes",
          subtitle = sprintf("Best Model: %s", benchmark_results$best_model$model_name),
          y = "Number of Patients",
          fill = "Classification"
        ) +
        theme_tcr()

      # If ggalluvial doesn't work, use alternative
      if (!requireNamespace("ggalluvial", quietly = TRUE)) {
        # Alternative: grouped bar chart
        p_flow <- ggplot2::ggplot(alluvial_data,
                                   ggplot2::aes(x = actual, y = freq, fill = predicted)) +
          ggplot2::geom_col(position = "dodge", alpha = 0.8) +
          ggplot2::scale_fill_manual(values = c("Stable" = get_colors("binary_outcome", cfg)["Stable"],
                                                "NonStable" = get_colors("binary_outcome", cfg)["Non-Stable"])) +
          ggplot2::labs(
            title = "Prediction Results by Actual Outcome",
            subtitle = sprintf("Best Model: %s", benchmark_results$best_model$model_name),
            x = "Actual Outcome",
            y = "Count",
            fill = "Predicted"
          ) +
          theme_tcr()
      }

      path <- file.path(output_dir, "prediction_flow_alluvial.pdf")
      save_plot(path, p_flow, width = 10, height = 8)
      figures$alluvial <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Alluvial plot failed: %s", e$message))
  })

  # ===========================================================================
  # 3. Tuning History Plot
  # ===========================================================================

  tryCatch({
    tune_results <- benchmark_results$best_model$tune_results

    if (!is.null(tune_results)) {
      tune_metrics <- tune::collect_metrics(tune_results)

      p_tune <- tune::autoplot(tune_results, metric = "roc_auc") +
        ggplot2::labs(
          title = "Hyperparameter Tuning Results",
          subtitle = sprintf("%s - Bayesian Optimization", benchmark_results$best_model$model_name)
        ) +
        theme_tcr()

      path <- file.path(output_dir, "hyperparameter_tuning.pdf")
      save_plot(path, p_tune, width = 12, height = 8)
      figures$tuning <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Tuning plot failed: %s", e$message))
  })

  # ===========================================================================
  # 4. Calibration Plot
  # ===========================================================================

  tryCatch({
    predictions_df <- benchmark_results$best_model$cv_predictions

    if (!is.null(predictions_df)) {
      # Create calibration data
      cal_data <- predictions_df %>%
        dplyr::mutate(
          prob_bin = cut(.pred_NonStable, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE),
          actual_positive = outcome == "NonStable"
        ) %>%
        dplyr::group_by(prob_bin) %>%
        dplyr::summarise(
          mean_predicted = mean(.pred_NonStable, na.rm = TRUE),
          observed_rate = mean(actual_positive, na.rm = TRUE),
          n = dplyr::n(),
          se = sqrt(observed_rate * (1 - observed_rate) / n),
          .groups = "drop"
        ) %>%
        dplyr::filter(n >= 3)

      p_cal <- ggplot2::ggplot(cal_data, ggplot2::aes(x = mean_predicted, y = observed_rate)) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
        ggplot2::geom_point(ggplot2::aes(size = n), color = get_colors("model", cfg)["Combined"], alpha = 0.8) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = pmax(0, observed_rate - 1.96*se),
                                             ymax = pmin(1, observed_rate + 1.96*se)),
                               width = 0.02, alpha = 0.5) +
        ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE, color = get_colors("model", cfg)["Network-Only"], alpha = 0.3) +
        ggplot2::scale_x_continuous(limits = c(0, 1)) +
        ggplot2::scale_y_continuous(limits = c(0, 1)) +
        ggplot2::labs(
          title = "Model Calibration Plot",
          subtitle = sprintf("%s - predicted vs observed probabilities",
                             benchmark_results$best_model$model_name),
          x = "Mean Predicted Probability",
          y = "Observed Event Rate",
          size = "N"
        ) +
        theme_tcr() +
        ggplot2::coord_equal()

      path <- file.path(output_dir, "calibration_plot.pdf")
      save_plot(path, p_cal, width = 8, height = 8)
      figures$calibration <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Calibration plot failed: %s", e$message))
  })

  log_message(sprintf("  Generated %d benchmarking figures", length(figures)))

  figures
}


# ==============================================================================
# ADVANCED HLA VISUALIZATIONS
# ==============================================================================

#' Generate visualizations for advanced HLA analysis
#'
#' Creates figures for allele-specific effects, longitudinal mixed model results,
#' and HLA feature contribution.
#'
#' @param hla_results Basic HLA analysis results
#' @param hla_advanced Advanced HLA analysis results
#' @param hla_contribution HLA contribution evaluation results
#' @param output_dir Output directory
#' @return List with paths to generated figures
#' @export
generate_advanced_hla_figures <- function(hla_results, hla_advanced, hla_contribution = NULL, output_dir) {

  if (is.null(hla_advanced) || hla_advanced$status != "completed") {
    log_message("  No advanced HLA results available")
    return(list())
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  figures <- list()

  # ===========================================================================
  # 1. Allele-Specific Effects Summary Heatmap
  # ===========================================================================

  tryCatch({
    locus_effects <- hla_advanced$statistics$locus_effects

    if (!is.null(locus_effects) && nrow(locus_effects) > 0) {
      p_heatmap <- ggplot2::ggplot(locus_effects,
                                    ggplot2::aes(x = locus, y = metric, fill = -log10(p_adj))) +
        ggplot2::geom_tile(color = "white", linewidth = 0.5) +
        ggplot2::geom_text(ggplot2::aes(label = significance), size = 4) +
        ggplot2::scale_fill_viridis_c(option = "D", name = "-log10(p_adj)") +
        ggplot2::labs(
          title = "Locus-Specific Zygosity Effects at Baseline",
          subtitle = "Heterozygous vs Homozygous comparison (BH-corrected)",
          x = "HLA Locus",
          y = "Network Metric"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "allele_effects_heatmap.pdf")
      save_plot(path, p_heatmap, width = 10, height = 8)
      figures$allele_heatmap <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Allele effects heatmap failed: %s", e$message))
  })

  # ===========================================================================
  # 2. Mixed Model Results Forest Plot
  # ===========================================================================

  tryCatch({
    mixed_results <- hla_advanced$statistics$mixed_models

    if (!is.null(mixed_results) && nrow(mixed_results) > 0) {
      # Add confidence intervals (approximate)
      mixed_results <- mixed_results %>%
        dplyr::mutate(
          significant = mismatch_p_adj < 0.05,
          ci_lower = mismatch_effect - 1.96 * abs(mismatch_effect / qnorm(1 - mismatch_p/2)),
          ci_upper = mismatch_effect + 1.96 * abs(mismatch_effect / qnorm(1 - mismatch_p/2))
        )

      p_forest <- ggplot2::ggplot(mixed_results,
                                   ggplot2::aes(x = mismatch_effect, y = metric,
                                                color = significant)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
        ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
                                 height = 0.2, alpha = 0.7) +
        ggplot2::geom_point(size = 3) +
        ggplot2::scale_color_manual(values = c("TRUE" = get_colors("model", cfg)["Network-Only"], "FALSE" = "#95A5A6")) +
        ggplot2::labs(
          title = "HLA Mismatch Effects on Network Metrics",
          subtitle = "Mixed-effects models (random intercept for patient)",
          x = "Mismatch Effect (β coefficient)",
          y = "Network Metric",
          color = "Significant\n(FDR < 0.05)"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "mixed_model_forest.pdf")
      save_plot(path, p_forest, width = 10, height = 7)
      figures$mixed_forest <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Mixed model forest plot failed: %s", e$message))
  })

  # ===========================================================================
  # 3. HLA Contribution to Prediction (if available)
  # ===========================================================================

  if (!is.null(hla_contribution) && hla_contribution$status == "completed") {
    tryCatch({
      contrib_df <- data.frame(
        Model = c("Without HLA", "With HLA"),
        AUC = c(hla_contribution$auc_without_hla, hla_contribution$auc_with_hla)
      )

      p_contrib <- ggplot2::ggplot(contrib_df, ggplot2::aes(x = Model, y = AUC, fill = Model)) +
        ggplot2::geom_col(alpha = 0.8, width = 0.6) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", AUC)),
                           vjust = -0.5, size = 5) +
        ggplot2::scale_fill_manual(values = c("Without HLA" = "#95A5A6", "With HLA" = get_colors("model", cfg)["Induction-Adjusted"])) +
        ggplot2::scale_y_continuous(limits = c(0, 1)) +
        ggplot2::annotate("text", x = 1.5, y = 0.95,
                          label = sprintf("ΔAUC = %.3f\nDeLong p = %.4f",
                                          hla_contribution$auc_improvement,
                                          hla_contribution$delong_p_value %||% NA),
                          size = 4) +
        ggplot2::labs(
          title = "HLA Feature Contribution to Predictive Model",
          subtitle = sprintf("HLA features: %s", paste(hla_contribution$hla_features, collapse = ", ")),
          x = "",
          y = "ROC-AUC"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, "hla_contribution_comparison.pdf")
      save_plot(path, p_contrib, width = 8, height = 6)
      figures$hla_contribution <- path

    }, error = function(e) {
      log_warning(sprintf("HLA contribution plot failed: %s", e$message))
    })
  }

  # ===========================================================================
  # 4. Timepoint-Specific Mismatch Effects
  # ===========================================================================

  tryCatch({
    tp_effects <- hla_advanced$statistics$timepoint_effects

    if (!is.null(tp_effects) && nrow(tp_effects) > 0) {
      p_tp <- ggplot2::ggplot(tp_effects,
                               ggplot2::aes(x = factor(timepoint), y = rho,
                                            fill = p_adj < 0.1)) +
        ggplot2::geom_col(alpha = 0.8) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        ggplot2::facet_wrap(~metric, scales = "free_y") +
        ggplot2::scale_fill_manual(values = c("TRUE" = get_colors("model", cfg)["Network-Only"], "FALSE" = "#95A5A6"),
                                    labels = c("TRUE" = "FDR < 0.1", "FALSE" = "NS")) +
        ggplot2::labs(
          title = "Timepoint-Specific HLA Mismatch Effects (PBMC)",
          subtitle = "Spearman correlation: mismatch count vs network metric",
          x = "Months Post-Transplant",
          y = "Spearman ρ",
          fill = "Significance"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "timepoint_mismatch_effects.pdf")
      save_plot(path, p_tp, width = 12, height = 8)
      figures$timepoint_effects <- path
    }

  }, error = function(e) {
    log_warning(sprintf("Timepoint effects plot failed: %s", e$message))
  })

  log_message(sprintf("  Generated %d advanced HLA figures", length(figures)))

  figures
}


# ==============================================================================
# NETWORK-GWAS VOLCANO PLOT
# ==============================================================================

#' Generate Network-GWAS Volcano Plot for HLA Allele Effects
#'
#' Creates a volcano plot showing the association between specific HLA alleles
#' and network metrics. Each allele is tested for carrier vs non-carrier
#' differences in network topology metrics.
#'
#' @param unified_df Unified metrics dataframe with HLA typing
#' @param cfg Configuration list
#' @param output_dir Output directory
#' @param min_carrier_count Minimum number of carriers to test an allele
#' @return List with volcano plot path and allele association results
#' @export
generate_network_gwas_volcano <- function(unified_df, cfg, output_dir = NULL,
                                           min_carrier_count = 5) {

  log_message("Generating Network-GWAS Volcano Plot...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$viz_dir, "network_gwas")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(figures = list(), statistics = list())

  # Identify HLA allele columns (recipient alleles)
  allele_cols <- grep("^recip[abdr]\\d$", names(unified_df), value = TRUE, ignore.case = TRUE)

  if (length(allele_cols) == 0) {
    log_warning("  No HLA allele columns found in data")
    return(results)
  }

  # Metrics to test (prefer residualized, fall back to raw)
  resid_metrics <- grep("_resid$", names(unified_df), value = TRUE)

  if (length(resid_metrics) > 0) {
    test_metrics <- resid_metrics
    metric_type <- "Residualized"
    log_message(sprintf("  Using %d residualized metrics", length(test_metrics)))
  } else {
    test_metrics <- c("modularity", "density", "mean_degree", "degree_entropy")
    test_metrics <- intersect(test_metrics, names(unified_df))
    metric_type <- "Raw"
    log_message(sprintf("  Using %d raw metrics (no residuals available)", length(test_metrics)))
  }

  if (length(test_metrics) == 0) {
    log_warning("  No valid metrics for Network-GWAS")
    return(results)
  }

  # Get patient-level data (one row per patient)
  patient_df <- unified_df %>%
    dplyr::filter(!is.na(status_3mo)) %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(c(allele_cols, test_metrics)), ~dplyr::first(.x)),
      status_3mo = dplyr::first(status_3mo),
      .groups = "drop"
    )

  log_message(sprintf("  Testing %d patients", nrow(patient_df)))

  # Collect all unique alleles across all loci
  all_alleles <- list()
  for (col in allele_cols) {
    locus <- gsub("^recip([abdr])\\d$", "\\1", col, ignore.case = TRUE) %>% toupper()
    alleles <- unique(patient_df[[col]])
    alleles <- alleles[!is.na(alleles)]

    for (allele in alleles) {
      allele_name <- paste0(locus, allele)
      if (!allele_name %in% names(all_alleles)) {
        all_alleles[[allele_name]] <- list(locus = locus, allele = allele, cols = col)
      } else {
        all_alleles[[allele_name]]$cols <- c(all_alleles[[allele_name]]$cols, col)
      }
    }
  }

  log_message(sprintf("  Testing %d unique alleles", length(all_alleles)))

  # Test each allele against each metric
  allele_tests <- purrr::map_dfr(names(all_alleles), function(allele_name) {
    allele_info <- all_alleles[[allele_name]]
    locus <- allele_info$locus
    allele <- allele_info$allele

    # Create carrier/non-carrier status
    locus_cols <- grep(paste0("^recip", tolower(locus)), allele_cols, value = TRUE, ignore.case = TRUE)

    patient_df$is_carrier <- apply(patient_df[, locus_cols, drop = FALSE], 1, function(row) {
      any(row == allele, na.rm = TRUE)
    })

    n_carrier <- sum(patient_df$is_carrier, na.rm = TRUE)
    n_noncarrier <- sum(!patient_df$is_carrier, na.rm = TRUE)

    # Skip if too few carriers
    if (n_carrier < min_carrier_count || n_noncarrier < min_carrier_count) {
      return(NULL)
    }

    # Test each metric
    purrr::map_dfr(test_metrics, function(metric) {
      tryCatch({
        wt <- wilcox.test(patient_df[[metric]] ~ patient_df$is_carrier)

        carrier_mean <- mean(patient_df[[metric]][patient_df$is_carrier], na.rm = TRUE)
        noncarrier_mean <- mean(patient_df[[metric]][!patient_df$is_carrier], na.rm = TRUE)

        # Effect size (Cohen's d approximation)
        pooled_sd <- sd(patient_df[[metric]], na.rm = TRUE)
        effect_size <- (carrier_mean - noncarrier_mean) / pooled_sd

        tibble::tibble(
          allele = allele_name,
          locus = locus,
          metric = metric,
          metric_clean = gsub("^z_|_resid$", "", metric),
          n_carrier = n_carrier,
          n_noncarrier = n_noncarrier,
          carrier_mean = carrier_mean,
          noncarrier_mean = noncarrier_mean,
          effect_size = effect_size,
          p_value = wt$p.value
        )
      }, error = function(e) NULL)
    })
  })

  if (is.null(allele_tests) || nrow(allele_tests) == 0) {
    log_warning("  No valid allele-metric associations tested")
    return(results)
  }

  # Multiple testing correction
  allele_tests <- allele_tests %>%
    dplyr::mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      neg_log_p = -log10(p_value),
      significant = p_adj < 0.1
    )

  # Save results
  write.csv(allele_tests,
            file.path(output_dir, "network_gwas_results.csv"),
            row.names = FALSE)
  results$statistics$allele_tests <- allele_tests

  # ===========================================================================
  # CREATE VOLCANO PLOT
  # ===========================================================================

  # Aggregate to allele level (mean across metrics)
  allele_summary <- allele_tests %>%
    dplyr::group_by(allele, locus) %>%
    dplyr::summarise(
      mean_effect = mean(effect_size, na.rm = TRUE),
      min_p = min(p_value, na.rm = TRUE),
      n_significant = sum(significant),
      n_metrics = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      neg_log_p = -log10(min_p),
      label = dplyr::if_else(n_significant > 0 | neg_log_p > 2, allele, NA_character_)
    )

  # Create volcano plot
  p_volcano <- ggplot2::ggplot(allele_summary,
                                ggplot2::aes(x = mean_effect, y = neg_log_p)) +
    ggplot2::geom_point(ggplot2::aes(color = locus, size = n_metrics),
                        alpha = 0.7) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7) +
    ggplot2::geom_hline(yintercept = -log10(0.01), linetype = "dotted", color = "red", alpha = 0.5) +
    ggplot2::geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "gray50", alpha = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = label),
                       hjust = -0.1, vjust = 0.5, size = 3, na.rm = TRUE,
                       check_overlap = TRUE) +
    ggplot2::scale_color_brewer(palette = "Set1") +
    ggplot2::scale_size_continuous(range = c(2, 5)) +
    ggplot2::labs(
      title = "Network-GWAS: HLA Allele Effects on TCR Network Topology",
      subtitle = sprintf("Testing carrier vs non-carrier differences (%s metrics)", metric_type),
      x = "Effect Size (Cohen's d: carrier - non-carrier)",
      y = "-log10(p-value)",
      color = "HLA Locus",
      size = "# Metrics\nTested"
    ) +
    theme_tcr() +
    ggplot2::theme(legend.position = "right")

  path <- file.path(output_dir, "network_gwas_volcano.pdf")
  save_plot(path, p_volcano, width = 12, height = 8)
  results$figures$volcano <- path

  # ===========================================================================
  # CREATE METRIC-SPECIFIC VOLCANO (if multiple metrics)
  # ===========================================================================

  if (length(unique(allele_tests$metric)) >= 2) {
    # Select top 4 metrics by number of significant hits
    top_metrics <- allele_tests %>%
      dplyr::group_by(metric) %>%
      dplyr::summarise(n_sig = sum(significant), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(n_sig)) %>%
      dplyr::slice_head(n = 4) %>%
      dplyr::pull(metric)

    plot_data <- allele_tests %>%
      dplyr::filter(metric %in% top_metrics) %>%
      dplyr::mutate(
        label = dplyr::if_else(significant | neg_log_p > 2, allele, NA_character_)
      )

    p_facet <- ggplot2::ggplot(plot_data,
                                ggplot2::aes(x = effect_size, y = neg_log_p)) +
      ggplot2::geom_point(ggplot2::aes(color = locus), alpha = 0.7, size = 2) +
      ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7) +
      ggplot2::geom_vline(xintercept = 0, linetype = "solid", color = "gray50", alpha = 0.5) +
      ggplot2::geom_text(ggplot2::aes(label = label), hjust = -0.1, size = 2.5, na.rm = TRUE) +
      ggplot2::facet_wrap(~metric_clean, scales = "free") +
      ggplot2::scale_color_brewer(palette = "Set1") +
      ggplot2::labs(
        title = "Network-GWAS by Metric",
        subtitle = "Allele associations with specific network properties",
        x = "Effect Size (Cohen's d)",
        y = "-log10(p-value)",
        color = "HLA Locus"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "network_gwas_by_metric.pdf")
    save_plot(path, p_facet, width = 12, height = 10)
    results$figures$by_metric <- path
  }

  # ===========================================================================
  # TOP HITS TABLE
  # ===========================================================================

  top_hits <- allele_tests %>%
    dplyr::filter(p_adj < 0.2) %>%
    dplyr::arrange(p_value) %>%
    dplyr::select(allele, locus, metric_clean, n_carrier, n_noncarrier,
                  effect_size, p_value, p_adj)

  if (nrow(top_hits) > 0) {
    write.csv(top_hits,
              file.path(output_dir, "network_gwas_top_hits.csv"),
              row.names = FALSE)
    results$statistics$top_hits <- top_hits

    log_message(sprintf("  Found %d associations with FDR < 0.2", nrow(top_hits)))
  } else {
    log_message("  No significant associations at FDR < 0.2")
  }

  log_message(sprintf("  Generated %d Network-GWAS figures", length(results$figures)))

  results
}




# ==============================================================================
# NETWORK-CLINICAL LANDSCAPE PCA BIPLOT
# ==============================================================================

#' Generate PCA biplot of network metrics showing clinical landscape
#'
#' Creates a principal component analysis biplot where:
#' - Each point represents a patient sample
#' - Points are colored by clinical outcome (Stable vs Reject)
#' - Points are shaped by tissue type (PBMC vs Kidney)
#' - Metric loading vectors show how network properties contribute to each PC
#'
#' This visualization helps identify whether rejection occupies a distinct
#' region of the topological network space.
#'
#' @param unified_df Data frame with unified network metrics
#' @param cfg Configuration list
#' @param output_dir Output directory (default: cfg$paths$viz_dir/pca_landscape)
#' @param use_normalized Whether to prefer Z-scores or residualized metrics (default: TRUE)
#' @return List with figure paths and PCA results
#' @export
generate_network_clinical_pca <- function(unified_df, cfg, output_dir = NULL,
                                           use_normalized = TRUE) {

  log_message("Generating Network-Clinical Landscape PCA Biplot...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$viz_dir, "pca_landscape")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(figures = list(), pca_results = list())

  # ---------------------------------------------------------------------------
  # 1. SELECT METRICS FOR PCA
  # ---------------------------------------------------------------------------

  # Prefer size-corrected residual metrics (most appropriate for PCA since

  # network size effects are removed).  Fall back to z-score or raw if needed.
  # Only consider metrics with sufficient non-NA data (>= 20 values).
  min_obs <- 20
  has_data <- function(cols, df) {
    cols[sapply(cols, function(m) sum(!is.na(df[[m]])) >= min_obs)]
  }

  resid_metrics <- has_data(grep("_resid$", names(unified_df), value = TRUE), unified_df)

  # Core raw metrics as fallback
  raw_metrics <- c("modularity", "density", "mean_degree", "global_clustering",
                   "degree_entropy", "n_communities", "giant_comp_frac",
                   "betweenness_mean", "constraint_mean", "degree_cv")
  raw_metrics <- has_data(intersect(raw_metrics, names(unified_df)), unified_df)

  if (use_normalized && length(resid_metrics) >= 3) {
    pca_metrics <- resid_metrics
    metric_type <- "Residualized"
    log_message(sprintf("  Using %d residualized (size-corrected) metrics", length(pca_metrics)))
  } else {
    pca_metrics <- raw_metrics
    metric_type <- "Raw"
    log_message(sprintf("  Using %d raw metrics", length(pca_metrics)))
  }

  if (length(pca_metrics) < 3) {
    log_warning("  Fewer than 3 metrics available for PCA - skipping")
    return(results)
  }

  # ---------------------------------------------------------------------------
  # 2. PREPARE DATA FOR PCA (robust to sporadic missing values)
  # ---------------------------------------------------------------------------

  # Start with samples that have outcome information
  # Include induction therapy and clinical parameter columns if available
  has_induction <- "induction" %in% names(unified_df)
  meta_cols <- c("sample_id", "tissue", "timepoint", "status_3mo")
  if (has_induction) meta_cols <- c(meta_cols, "induction")

  # Carry clinical parameter columns for downstream overlays and driver analysis
  clinical_param_cols <- c("etiology_category", "age", "race", "prior_transplant",
                           "donor_type", "pre_tx_dsa", "pra_class_i", "pra_class_ii",
                           "pra_class_i_cat", "pra_class_ii_cat")
  available_clinical <- intersect(clinical_param_cols, names(unified_df))
  if (length(available_clinical) > 0) {
    meta_cols <- c(meta_cols, available_clinical)
    log_message(sprintf("  Including %d clinical parameter columns for PCA overlays",
                        length(available_clinical)))
  }

  pca_df <- unified_df %>%
    dplyr::filter(!is.na(status_3mo)) %>%
    dplyr::select(dplyr::all_of(meta_cols), dplyr::all_of(pca_metrics))

  # Step 2a: Drop metrics where >50% of values are NA (poor coverage)
  metric_completeness <- sapply(pca_metrics, function(m) mean(!is.na(pca_df[[m]])))
  good_metrics <- pca_metrics[metric_completeness >= 0.50]
  if (length(good_metrics) < 3) {
    log_warning(sprintf("  Fewer than 3 metrics with >=50%% coverage - skipping PCA"))
    return(results)
  }
  if (length(good_metrics) < length(pca_metrics)) {
    dropped <- setdiff(pca_metrics, good_metrics)
    log_message(sprintf("  Dropped %d metrics with >50%% NA: %s",
                        length(dropped), paste(dropped, collapse = ", ")))
    pca_metrics <- good_metrics
  }

  # Step 2b: Drop rows that are entirely NA across all selected metrics
  pca_df <- pca_df %>%
    dplyr::filter(rowSums(!is.na(dplyr::pick(dplyr::all_of(pca_metrics)))) > 0)

  if (nrow(pca_df) < 10) {
    log_warning(sprintf("  Only %d samples with any data - skipping PCA", nrow(pca_df)))
    return(results)
  }

  # Step 2c: Impute remaining sporadic NAs with column medians
  # This is standard practice for PCA: a few missing values per sample should
  # not discard the entire observation.
  n_imputed <- 0
  for (m in pca_metrics) {
    na_idx <- is.na(pca_df[[m]])
    if (any(na_idx)) {
      med_val <- median(pca_df[[m]], na.rm = TRUE)
      pca_df[[m]][na_idx] <- med_val
      n_imputed <- n_imputed + sum(na_idx)
    }
  }
  if (n_imputed > 0) {
    log_message(sprintf("  Imputed %d sporadic missing values with column medians", n_imputed))
  }

  log_message(sprintf("  PCA on %d samples x %d metrics", nrow(pca_df), length(pca_metrics)))

  # Create sample labels
  pca_df <- pca_df %>%
    dplyr::mutate(
      outcome = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")),
      tissue = factor(tissue, levels = c("PBMC", "Kidney")),
      sample_label = paste(sample_id, tissue, paste0("T", timepoint), sep = "_")
    )

  # Extract numeric matrix for PCA
  pca_matrix <- as.matrix(pca_df[, pca_metrics])
  rownames(pca_matrix) <- pca_df$sample_label

  # Scale before PCA
  pca_matrix_scaled <- scale(pca_matrix)

  # Remove columns with zero variance (if any)
  col_vars <- apply(pca_matrix_scaled, 2, var, na.rm = TRUE)
  valid_cols <- !is.na(col_vars) & col_vars > 1e-10
  if (sum(valid_cols) < 3) {
    log_warning("  Fewer than 3 metrics with non-zero variance - skipping PCA")
    return(results)
  }
  pca_matrix_scaled <- pca_matrix_scaled[, valid_cols]
  pca_metrics_used <- pca_metrics[valid_cols]

  # ---------------------------------------------------------------------------
  # 3. RUN PCA
  # ---------------------------------------------------------------------------

  pca_result <- prcomp(pca_matrix_scaled, center = FALSE, scale. = FALSE)

  # Extract scores and loadings
  scores <- as.data.frame(pca_result$x[, 1:min(3, ncol(pca_result$x))])
  loadings <- as.data.frame(pca_result$rotation[, 1:min(3, ncol(pca_result$rotation))])

  # Variance explained
  var_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

  log_message(sprintf("  PC1 explains %.1f%%, PC2 explains %.1f%% of variance",
                      var_explained[1], var_explained[2]))

  # Add metadata back to scores
  scores$sample_label <- rownames(scores)
  join_cols <- c("sample_label", "outcome", "tissue", "sample_id", "timepoint")
  if (has_induction && "induction" %in% names(pca_df)) join_cols <- c(join_cols, "induction")
  scores <- dplyr::left_join(scores, pca_df[, join_cols, drop = FALSE],
                              by = "sample_label")

  # Prepare loadings for arrows
  loadings$metric <- rownames(loadings)
  loadings$metric_clean <- gsub("^z_|_resid$", "", loadings$metric)

  # Scale loadings for visualization (make arrows proportional to plot range)
  score_range <- max(abs(c(scores$PC1, scores$PC2)))
  loading_scale <- score_range * 0.8 / max(sqrt(loadings$PC1^2 + loadings$PC2^2))
  loadings$PC1_scaled <- loadings$PC1 * loading_scale
  loadings$PC2_scaled <- loadings$PC2 * loading_scale

  # Save PCA results
  results$pca_results$scores <- scores
  results$pca_results$loadings <- loadings
  results$pca_results$var_explained <- var_explained
  results$pca_results$pca_object <- pca_result

  # ---------------------------------------------------------------------------
  # 4. CREATE BIPLOT
  # ---------------------------------------------------------------------------

  # Use config colors for outcomes
  outcome_colors <- get_colors("outcome", cfg)

  tissue_shapes <- c(
    "PBMC" = 16,    # Filled circle
    "Kidney" = 17   # Filled triangle
  )

  # Main biplot
  p_biplot <- ggplot2::ggplot() +
    # Sample points
    ggplot2::geom_point(
      data = scores,
      ggplot2::aes(x = PC1, y = PC2, color = outcome, shape = tissue),
      size = 3, alpha = 0.7
    ) +
    # Loading arrows
    ggplot2::geom_segment(
      data = loadings,
      ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
      color = "gray30", linewidth = 0.8, alpha = 0.8
    ) +
    # Loading labels
    ggplot2::geom_text(
      data = loadings,
      ggplot2::aes(x = PC1_scaled * 1.1, y = PC2_scaled * 1.1, label = metric_clean),
      size = 3, color = "gray20", fontface = "bold"
    ) +
    # Scales
    ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
    ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
    # Labels
    ggplot2::labs(
      title = "Network-Clinical Landscape: PCA Biplot",
      subtitle = sprintf("%s metrics | PC1: %.1f%%, PC2: %.1f%% variance explained",
                         metric_type, var_explained[1], var_explained[2]),
      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
      y = sprintf("PC2 (%.1f%%)", var_explained[2])
    ) +
    theme_tcr() +
    ggplot2::theme(
      legend.position = "right",
      aspect.ratio = 1
    ) +
    ggplot2::coord_fixed()

  path <- file.path(output_dir, "network_clinical_pca_biplot.pdf")
  save_plot(path, p_biplot, width = 10, height = 8)
  results$figures$biplot <- path

  # ---------------------------------------------------------------------------
  # 5. BIPLOT BY TISSUE (FACETED)
  # ---------------------------------------------------------------------------

  p_biplot_tissue <- ggplot2::ggplot() +
    # Sample points
    ggplot2::geom_point(
      data = scores,
      ggplot2::aes(x = PC1, y = PC2, color = outcome),
      size = 3, alpha = 0.7
    ) +
    # Loading arrows (same for all facets)
    ggplot2::geom_segment(
      data = loadings,
      ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
      color = "gray30", linewidth = 0.6, alpha = 0.6
    ) +
    # Loading labels
    ggplot2::geom_text(
      data = loadings,
      ggplot2::aes(x = PC1_scaled * 1.15, y = PC2_scaled * 1.15, label = metric_clean),
      size = 2.5, color = "gray30"
    ) +
    # Facet by tissue
    ggplot2::facet_wrap(~tissue, ncol = 2) +
    # Scales
    ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
    # Labels
    ggplot2::labs(
      title = "Network-Clinical Landscape by Tissue",
      subtitle = sprintf("%s metrics | PC1: %.1f%%, PC2: %.1f%% variance explained",
                         metric_type, var_explained[1], var_explained[2]),
      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
      y = sprintf("PC2 (%.1f%%)", var_explained[2])
    ) +
    theme_tcr() +
    ggplot2::theme(
      legend.position = "bottom",
      strip.text = ggplot2::element_text(size = 12, face = "bold")
    ) +
    ggplot2::coord_fixed()

  path <- file.path(output_dir, "network_clinical_pca_by_tissue.pdf")
  save_plot(path, p_biplot_tissue, width = 12, height = 6)
  results$figures$biplot_tissue <- path

  # ---------------------------------------------------------------------------
  # 5b. BIPLOT BY INDUCTION THERAPY (FACETED)
  # ---------------------------------------------------------------------------

  if (has_induction && "induction" %in% names(scores)) {
    induction_scores <- scores %>%
      dplyr::filter(!is.na(induction), induction != "")

    if (nrow(induction_scores) >= 10 && length(unique(induction_scores$induction)) >= 2) {
      induction_colors <- get_colors("induction", cfg)

      # Clean induction labels for display
      induction_scores <- induction_scores %>%
        dplyr::mutate(
          induction_label = tools::toTitleCase(as.character(induction)),
          induction_label = factor(induction_label)
        )

      # 5b-i: Color by outcome, facet by induction
      p_biplot_induction <- ggplot2::ggplot() +
        ggplot2::geom_point(
          data = induction_scores,
          ggplot2::aes(x = PC1, y = PC2, color = outcome),
          size = 3, alpha = 0.7
        ) +
        ggplot2::geom_segment(
          data = loadings,
          ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
          arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
          color = "gray30", linewidth = 0.6, alpha = 0.6
        ) +
        ggplot2::geom_text(
          data = loadings,
          ggplot2::aes(x = PC1_scaled * 1.15, y = PC2_scaled * 1.15, label = metric_clean),
          size = 2.5, color = "gray30"
        ) +
        ggplot2::facet_wrap(~induction_label) +
        ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
        ggplot2::labs(
          title = "Network-Clinical Landscape by Induction Therapy",
          subtitle = sprintf("%s metrics | PC1: %.1f%%, PC2: %.1f%% variance explained",
                             metric_type, var_explained[1], var_explained[2]),
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2])
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          strip.text = ggplot2::element_text(size = 12, face = "bold")
        ) +
        ggplot2::coord_fixed()

      n_induction <- length(unique(induction_scores$induction_label))
      n_col <- min(n_induction, 3)
      plot_w <- 6 * n_col
      plot_h <- 6 * ceiling(n_induction / n_col)

      path <- file.path(output_dir, "network_clinical_pca_by_induction.pdf")
      save_plot(path, p_biplot_induction, width = plot_w, height = plot_h)
      results$figures$biplot_induction <- path

      # 5b-ii: Color by induction, shape by tissue (single panel overview)
      # Map induction colors — match lowercase names from the palette
      ind_levels <- unique(as.character(induction_scores$induction))
      ind_color_map <- setNames(
        sapply(ind_levels, function(ind) {
          col <- induction_colors[tolower(ind)]
          if (is.null(col) || is.na(col)) "#999999" else unname(col)
        }),
        tools::toTitleCase(ind_levels)
      )

      p_biplot_ind_color <- ggplot2::ggplot() +
        ggplot2::geom_point(
          data = induction_scores,
          ggplot2::aes(x = PC1, y = PC2, color = induction_label, shape = tissue),
          size = 3, alpha = 0.7
        ) +
        ggplot2::geom_segment(
          data = loadings,
          ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
          arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
          color = "gray30", linewidth = 0.6, alpha = 0.6
        ) +
        ggplot2::geom_text(
          data = loadings,
          ggplot2::aes(x = PC1_scaled * 1.15, y = PC2_scaled * 1.15, label = metric_clean),
          size = 3, color = "gray20", fontface = "bold"
        ) +
        ggplot2::scale_color_manual(values = ind_color_map, name = "Induction") +
        ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
        ggplot2::labs(
          title = "Network-Clinical Landscape: Induction Therapy Effects",
          subtitle = sprintf("%s metrics | PC1: %.1f%%, PC2: %.1f%% variance explained",
                             metric_type, var_explained[1], var_explained[2]),
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2])
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "right",
          aspect.ratio = 1
        ) +
        ggplot2::coord_fixed()

      path <- file.path(output_dir, "network_clinical_pca_induction_overlay.pdf")
      save_plot(path, p_biplot_ind_color, width = 10, height = 8)
      results$figures$biplot_induction_overlay <- path

      # 5b-iii: Induction therapy with 68% confidence ellipses
      # Only draw ellipses for groups with >= 5 observations
      ellipse_inductions <- induction_scores %>%
        dplyr::count(induction_label) %>%
        dplyr::filter(n >= 5) %>%
        dplyr::pull(induction_label)

      if (length(ellipse_inductions) >= 2) {
        ellipse_df <- induction_scores %>%
          dplyr::filter(induction_label %in% ellipse_inductions)

        p_biplot_ind_ellipse <- ggplot2::ggplot(ellipse_df,
                                                  ggplot2::aes(x = PC1, y = PC2,
                                                               color = induction_label)) +
          ggplot2::geom_point(size = 3, alpha = 0.6) +
          ggplot2::stat_ellipse(level = 0.68, linewidth = 1, alpha = 0.8) +
          ggplot2::scale_color_manual(values = ind_color_map, name = "Induction") +
          ggplot2::labs(
            title = "PCA: Induction Therapy Clusters (68% Ellipses)",
            subtitle = sprintf("%s metrics | n = %d samples with induction data",
                               metric_type, nrow(ellipse_df)),
            x = sprintf("PC1 (%.1f%%)", var_explained[1]),
            y = sprintf("PC2 (%.1f%%)", var_explained[2])
          ) +
          theme_tcr() +
          ggplot2::theme(
            legend.position = "right",
            aspect.ratio = 1
          ) +
          ggplot2::coord_fixed()

        path <- file.path(output_dir, "network_clinical_pca_induction_ellipses.pdf")
        save_plot(path, p_biplot_ind_ellipse, width = 10, height = 8)
        results$figures$biplot_induction_ellipses <- path
      }

      log_message(sprintf("  Generated induction therapy PCA biplots (%d therapies)",
                          n_induction))
    } else {
      log_message("  Insufficient induction data for PCA stratification")
    }
  }

  # ---------------------------------------------------------------------------
  # 6. DENSITY CONTOURS BY OUTCOME
  # ---------------------------------------------------------------------------

  # Check if we have enough points per group for density estimation
  outcome_counts <- table(scores$outcome)
  has_enough_stable <- outcome_counts["Stable"] >= 5
  has_enough_reject <- outcome_counts["Reject"] >= 5

  if (has_enough_stable && has_enough_reject) {
    p_density <- ggplot2::ggplot(scores, ggplot2::aes(x = PC1, y = PC2)) +
      # Density contours
      ggplot2::stat_density_2d(
        ggplot2::aes(color = outcome, fill = outcome),
        geom = "polygon", alpha = 0.15, bins = 5
      ) +
      # Sample points
      ggplot2::geom_point(
        ggplot2::aes(color = outcome, shape = tissue),
        size = 2.5, alpha = 0.8
      ) +
      # Group centroids
      ggplot2::stat_summary(
        ggplot2::aes(color = outcome),
        fun = mean, geom = "point", size = 5, shape = 18
      ) +
      # Loading arrows
      ggplot2::geom_segment(
        data = loadings,
        ggplot2::aes(x = 0, y = 0, xend = PC1_scaled * 0.8, yend = PC2_scaled * 0.8),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm"), type = "closed"),
        color = "gray40", linewidth = 0.5, alpha = 0.7
      ) +
      # Scales
      ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
      ggplot2::scale_fill_manual(values = outcome_colors, guide = "none") +
      ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
      # Labels
      ggplot2::labs(
        title = "Network Topology Space: Outcome Separation",
        subtitle = "Density contours show outcome clustering; diamonds mark centroids",
        x = sprintf("PC1 (%.1f%%)", var_explained[1]),
        y = sprintf("PC2 (%.1f%%)", var_explained[2])
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "right",
        aspect.ratio = 1
      ) +
      ggplot2::coord_fixed()

    path <- file.path(output_dir, "network_clinical_pca_density.pdf")
    save_plot(path, p_density, width = 10, height = 8)
    results$figures$density <- path
  }

  # ---------------------------------------------------------------------------
  # 7. PC1 vs OUTCOME BOX PLOT
  # ---------------------------------------------------------------------------

  # Test if PC1 separates outcomes (mixed-effects model for repeated measures)
  if (length(unique(scores$outcome)) >= 2) {
    mixed_p_pc1 <- tryCatch({
      compute_mixed_p(scores, "PC1", "outcome")
    }, error = function(e) NA_real_)

    mixed_p_pc2 <- tryCatch({
      compute_mixed_p(scores, "PC2", "outcome")
    }, error = function(e) NA_real_)

    # Create box plots for PC scores by outcome
    pc_long <- scores %>%
      tidyr::pivot_longer(cols = c(PC1, PC2), names_to = "PC", values_to = "score")

    p_pc_box <- ggplot2::ggplot(pc_long, ggplot2::aes(x = outcome, y = score, fill = outcome)) +
      ggplot2::geom_boxplot(alpha = 0.7, outlier.size = 1) +
      ggplot2::geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
      ggplot2::facet_wrap(~PC, scales = "free_y") +
      ggplot2::scale_fill_manual(values = outcome_colors) +
      ggplot2::labs(
        title = "Principal Component Scores by Outcome",
        subtitle = sprintf("PC1 %s, PC2 %s",
                           format_test_p(mixed_p_pc1), format_test_p(mixed_p_pc2)),
        x = "Outcome",
        y = "PC Score"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, "network_clinical_pc_boxplots.pdf")
    save_plot(path, p_pc_box, width = 10, height = 5)
    results$figures$pc_boxplots <- path

    results$pca_results$mixed_p_pc1 <- mixed_p_pc1
    results$pca_results$mixed_p_pc2 <- mixed_p_pc2
  }

  # ---------------------------------------------------------------------------
  # 8. LOADING CONTRIBUTIONS
  # ---------------------------------------------------------------------------

  # Visualize which metrics contribute most to each PC
  loading_long <- loadings %>%
    dplyr::select(metric_clean, PC1, PC2) %>%
    tidyr::pivot_longer(cols = c(PC1, PC2), names_to = "PC", values_to = "loading")

  p_loadings <- ggplot2::ggplot(loading_long, ggplot2::aes(x = reorder(metric_clean, abs(loading)),
                                                            y = loading, fill = loading > 0)) +
    ggplot2::geom_col(alpha = 0.8) +
    ggplot2::facet_wrap(~PC, scales = "free_x") +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = get_colors("boolean", cfg),
                                labels = c("TRUE" = "Positive", "FALSE" = "Negative"),
                                name = "Direction") +
    ggplot2::labs(
      title = "Network Metric Contributions to Principal Components",
      subtitle = "Larger absolute values indicate stronger contribution",
      x = "Metric",
      y = "Loading"
    ) +
    theme_tcr() +
    ggplot2::theme(legend.position = "bottom")

  path <- file.path(output_dir, "network_pca_loadings.pdf")
  save_plot(path, p_loadings, width = 10, height = 6)
  results$figures$loadings <- path

  # ---------------------------------------------------------------------------
  # 9. SAVE RESULTS TABLE
  # ---------------------------------------------------------------------------

  # Metric loadings table
  loadings_export <- loadings %>%
    dplyr::select(metric, metric_clean, PC1, PC2) %>%
    dplyr::arrange(dplyr::desc(abs(PC1)))

  write.csv(loadings_export,
            file.path(output_dir, "pca_loadings.csv"),
            row.names = FALSE)

  # Variance explained
  var_df <- data.frame(
    PC = paste0("PC", 1:length(var_explained)),
    variance_explained_pct = var_explained,
    cumulative_pct = cumsum(var_explained)
  )
  write.csv(var_df,
            file.path(output_dir, "pca_variance_explained.csv"),
            row.names = FALSE)

  # Sample scores with metadata
  scores_export <- scores %>%
    dplyr::select(sample_id, tissue, timepoint, outcome, PC1, PC2)
  write.csv(scores_export,
            file.path(output_dir, "pca_sample_scores.csv"),
            row.names = FALSE)

  # ---------------------------------------------------------------------------
  # 10. INDIVIDUAL TIMEPOINT PCA PLOTS
  # ---------------------------------------------------------------------------
  tp_dir <- file.path(output_dir, "by_timepoint")
  dir.create(tp_dir, recursive = TRUE, showWarnings = FALSE)

  timepoints <- sort(unique(scores$timepoint))

  for (tp in timepoints) {
    tp_scores <- scores %>% dplyr::filter(timepoint == tp)
    if (nrow(tp_scores) < 5) next

    # Single timepoint - color by outcome, shape by tissue
    p_tp <- ggplot2::ggplot(tp_scores,
                             ggplot2::aes(x = PC1, y = PC2, color = outcome, shape = tissue)) +
      ggplot2::geom_point(size = 3.5, alpha = 0.8) +
      ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
      ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
      ggplot2::labs(
        title = sprintf("PCA: T%d (Months Post-Transplant)", tp),
        subtitle = sprintf("%s metrics | n = %d samples", metric_type, nrow(tp_scores)),
        x = sprintf("PC1 (%.1f%%)", var_explained[1]),
        y = sprintf("PC2 (%.1f%%)", var_explained[2])
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
      ggplot2::coord_fixed()

    path <- file.path(tp_dir, sprintf("pca_T%d_combined.pdf", tp))
    save_plot(path, p_tp, width = 9, height = 7)
    results$figures[[paste0("pca_T", tp, "_combined")]] <- path
  }

  # ---------------------------------------------------------------------------
  # 11. INDIVIDUAL TISSUE PCA PLOTS
  # ---------------------------------------------------------------------------
  tissue_dir <- file.path(output_dir, "by_tissue")
  dir.create(tissue_dir, recursive = TRUE, showWarnings = FALSE)

  for (tiss in unique(scores$tissue)) {
    tiss_scores <- scores %>% dplyr::filter(tissue == tiss)
    if (nrow(tiss_scores) < 5) next

    # Color by outcome
    p_tiss <- ggplot2::ggplot(tiss_scores,
                               ggplot2::aes(x = PC1, y = PC2, color = outcome)) +
      ggplot2::geom_point(size = 3.5, alpha = 0.8) +
      ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
      ggplot2::labs(
        title = sprintf("PCA: %s Only", tiss),
        subtitle = sprintf("%s metrics | n = %d samples", metric_type, nrow(tiss_scores)),
        x = sprintf("PC1 (%.1f%%)", var_explained[1]),
        y = sprintf("PC2 (%.1f%%)", var_explained[2])
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
      ggplot2::coord_fixed()

    path <- file.path(tissue_dir, sprintf("pca_%s.pdf", tolower(tiss)))
    save_plot(path, p_tiss, width = 9, height = 7)
    results$figures[[paste0("pca_", tolower(tiss))]] <- path
  }

  # ---------------------------------------------------------------------------
  # 12. INDIVIDUAL TIMEPOINT × TISSUE PCA PLOTS
  # ---------------------------------------------------------------------------
  tp_tissue_dir <- file.path(output_dir, "by_timepoint_tissue")
  dir.create(tp_tissue_dir, recursive = TRUE, showWarnings = FALSE)

  for (tp in timepoints) {
    for (tiss in unique(scores$tissue)) {
      sub_scores <- scores %>% dplyr::filter(timepoint == tp, tissue == tiss)
      if (nrow(sub_scores) < 5) next

      p_sub <- ggplot2::ggplot(sub_scores,
                                ggplot2::aes(x = PC1, y = PC2, color = outcome)) +
        ggplot2::geom_point(size = 3.5, alpha = 0.8) +
        ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
        ggplot2::labs(
          title = sprintf("PCA: %s at T%d", tiss, tp),
          subtitle = sprintf("%s metrics | n = %d samples", metric_type, nrow(sub_scores)),
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2])
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
        ggplot2::coord_fixed()

      path <- file.path(tp_tissue_dir, sprintf("pca_T%d_%s.pdf", tp, tolower(tiss)))
      save_plot(path, p_sub, width = 9, height = 7)
      results$figures[[paste0("pca_T", tp, "_", tolower(tiss))]] <- path
    }
  }

  # ---------------------------------------------------------------------------
  # 13. COMBINED TISSUE PCA PER TIMEPOINT (shape = tissue, color = outcome)
  # ---------------------------------------------------------------------------
  for (tp in timepoints) {
    tp_scores <- scores %>% dplyr::filter(timepoint == tp)
    if (nrow(tp_scores) < 5 || length(unique(tp_scores$tissue)) < 2) next

    p_combined <- ggplot2::ggplot(tp_scores,
                                   ggplot2::aes(x = PC1, y = PC2, color = outcome, shape = tissue)) +
      ggplot2::geom_point(size = 3.5, alpha = 0.8) +
      ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
      ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
      # Add convex hulls per tissue
      ggplot2::stat_ellipse(ggplot2::aes(linetype = tissue), level = 0.68,
                             geom = "path", linewidth = 0.6, alpha = 0.5) +
      ggplot2::scale_linetype_manual(values = c("PBMC" = "solid", "Kidney" = "dashed"),
                                      name = "Tissue") +
      ggplot2::labs(
        title = sprintf("PCA: Combined Tissues at T%d", tp),
        subtitle = sprintf("%s metrics | Shape = tissue, Color = outcome | 68%% ellipses",
                           metric_type),
        x = sprintf("PC1 (%.1f%%)", var_explained[1]),
        y = sprintf("PC2 (%.1f%%)", var_explained[2])
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
      ggplot2::coord_fixed()

    path <- file.path(tp_dir, sprintf("pca_T%d_tissue_combined.pdf", tp))
    save_plot(path, p_combined, width = 10, height = 8)
    results$figures[[paste0("pca_T", tp, "_tissue_combined")]] <- path
  }

  # ---------------------------------------------------------------------------
  # 13b. TEMPORAL EVOLUTION: Faceted-by-timepoint PCA for each tissue
  # ---------------------------------------------------------------------------
  # One figure per tissue showing how the PCA embedding changes across
  # timepoints.  Each facet panel = one timepoint; points colored by outcome,
  # with 68 % confidence ellipses when group size allows.  A combined
  # (both-tissues) version is also produced.
  temporal_dir <- file.path(output_dir, "temporal_evolution")
  dir.create(temporal_dir, recursive = TRUE, showWarnings = FALSE)

  # Create an ordered timepoint factor for consistent faceting
  scores <- scores %>%
    dplyr::mutate(
      tp_label = factor(paste0("Month ", timepoint),
                        levels = paste0("Month ", sort(unique(timepoint))))
    )

  # Shared axis limits so panels are comparable across timepoints
  pc1_range <- range(scores$PC1, na.rm = TRUE)
  pc2_range <- range(scores$PC2, na.rm = TRUE)
  # Pad by 10 % on each side
  pad1 <- diff(pc1_range) * 0.10
  pad2 <- diff(pc2_range) * 0.10
  pc1_lim <- pc1_range + c(-pad1, pad1)
  pc2_lim <- pc2_range + c(-pad2, pad2)

  for (tiss in c("PBMC", "Kidney")) {
    tiss_scores <- scores %>% dplyr::filter(tissue == tiss)
    n_tp <- length(unique(tiss_scores$tp_label))
    if (nrow(tiss_scores) < 10 || n_tp < 2) next

    # Determine which outcome groups have >= 5 obs per timepoint
    # (for drawing ellipses)
    ellipse_ok <- tiss_scores %>%
      dplyr::count(tp_label, outcome) %>%
      dplyr::filter(n >= 5)
    draw_ellipses <- nrow(ellipse_ok) > 0

    p_tiss_temporal <- ggplot2::ggplot(tiss_scores,
                                        ggplot2::aes(x = PC1, y = PC2,
                                                     color = outcome))

    if (draw_ellipses) {
      # Only draw ellipses for panels that have enough points per group
      ellipse_data <- tiss_scores %>%
        dplyr::semi_join(ellipse_ok, by = c("tp_label", "outcome"))
      p_tiss_temporal <- p_tiss_temporal +
        ggplot2::stat_ellipse(data = ellipse_data, level = 0.68,
                               linewidth = 0.7, alpha = 0.5,
                               show.legend = FALSE)
    }

    p_tiss_temporal <- p_tiss_temporal +
      ggplot2::geom_point(size = 2.5, alpha = 0.75) +
      ggplot2::facet_wrap(~tp_label, nrow = 1) +
      ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
      ggplot2::coord_fixed(xlim = pc1_lim, ylim = pc2_lim) +
      ggplot2::labs(
        title = sprintf("Temporal Evolution of Network Topology: %s", tiss),
        subtitle = sprintf("%s metrics | Shared axis limits across timepoints | 68%% ellipses where n \u2265 5",
                           metric_type),
        x = sprintf("PC1 (%.1f%%)", var_explained[1]),
        y = sprintf("PC2 (%.1f%%)", var_explained[2])
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        strip.text = ggplot2::element_text(size = 11, face = "bold")
      )

    plot_w <- max(12, 4 * n_tp)
    path <- file.path(temporal_dir,
                       sprintf("pca_temporal_evolution_%s.pdf", tolower(tiss)))
    save_plot(path, p_tiss_temporal, width = plot_w, height = 6)
    results$figures[[paste0("temporal_", tolower(tiss))]] <- path
    log_message(sprintf("  Saved temporal evolution PCA: %s (%d timepoints)",
                        tiss, n_tp))
  }

  # Combined tissues: facet grid (tissue × timepoint)
  n_tissues <- length(unique(scores$tissue))
  n_tps <- length(unique(scores$tp_label))
  if (n_tissues >= 2 && n_tps >= 2) {

    # Ellipse-eligible combinations
    combo_ok <- scores %>%
      dplyr::filter(!is.na(tissue), !is.na(tp_label)) %>%
      dplyr::count(tissue, tp_label, outcome) %>%
      dplyr::filter(n >= 5)
    combo_ellipse_data <- scores %>%
      dplyr::semi_join(combo_ok, by = c("tissue", "tp_label", "outcome"))

    p_grid <- ggplot2::ggplot(scores,
                                ggplot2::aes(x = PC1, y = PC2, color = outcome))

    if (nrow(combo_ellipse_data) > 0) {
      p_grid <- p_grid +
        ggplot2::stat_ellipse(data = combo_ellipse_data, level = 0.68,
                               linewidth = 0.6, alpha = 0.4,
                               show.legend = FALSE)
    }

    p_grid <- p_grid +
      ggplot2::geom_point(size = 2, alpha = 0.7) +
      ggplot2::facet_grid(tissue ~ tp_label) +
      ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
      ggplot2::coord_fixed(xlim = pc1_lim, ylim = pc2_lim) +
      ggplot2::labs(
        title = "Temporal Evolution of Network Topology: PBMC vs Kidney",
        subtitle = sprintf("%s metrics | Rows = tissue, Columns = timepoint | 68%% ellipses where n \u2265 5",
                           metric_type),
        x = sprintf("PC1 (%.1f%%)", var_explained[1]),
        y = sprintf("PC2 (%.1f%%)", var_explained[2])
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        strip.text = ggplot2::element_text(size = 11, face = "bold")
      )

    plot_w <- max(12, 3.5 * n_tps)
    plot_h <- max(7, 3.5 * n_tissues + 1)
    path <- file.path(temporal_dir, "pca_temporal_evolution_grid.pdf")
    save_plot(path, p_grid, width = plot_w, height = plot_h)
    results$figures$temporal_grid <- path
    log_message("  Saved combined tissue × timepoint PCA grid")
  }

  # ---------------------------------------------------------------------------
  # 14. PCA SUMMARY: Centroid trajectories across time
  # ---------------------------------------------------------------------------
  tryCatch({
    centroids <- scores %>%
      dplyr::group_by(outcome, tissue, timepoint) %>%
      dplyr::summarise(
        PC1_mean = mean(PC1, na.rm = TRUE),
        PC2_mean = mean(PC2, na.rm = TRUE),
        n = dplyr::n(),
        .groups = "drop"
      )

    if (nrow(centroids) > 3) {
      p_trajectory <- ggplot2::ggplot(centroids,
                                       ggplot2::aes(x = PC1_mean, y = PC2_mean,
                                                    color = outcome, shape = tissue)) +
        ggplot2::geom_path(ggplot2::aes(group = interaction(outcome, tissue)),
                            linewidth = 1, alpha = 0.7,
                            arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm"), type = "closed")) +
        ggplot2::geom_point(size = 4, alpha = 0.9) +
        ggplot2::geom_text(ggplot2::aes(label = paste0("T", timepoint)),
                            hjust = -0.3, vjust = -0.3, size = 3) +
        ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
        ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
        ggplot2::labs(
          title = "PCA Centroid Trajectories Over Time",
          subtitle = "Group centroids with directional arrows showing temporal progression",
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2])
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
        ggplot2::coord_fixed()

      path <- file.path(output_dir, "pca_centroid_trajectories.pdf")
      save_plot(path, p_trajectory, width = 10, height = 8)
      results$figures$centroid_trajectories <- path
    }
  }, error = function(e) log_warning(sprintf("PCA centroid trajectories failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14b. SCREE PLOT — Variance explained per PC with cumulative curve
  # ---------------------------------------------------------------------------
  tryCatch({
    summary_dir <- file.path(output_dir, "summary")
    dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

    n_pcs_plot <- min(length(var_explained), 15)
    scree_df <- data.frame(
      PC = factor(paste0("PC", 1:n_pcs_plot), levels = paste0("PC", 1:n_pcs_plot)),
      variance = var_explained[1:n_pcs_plot],
      cumulative = cumsum(var_explained[1:n_pcs_plot])
    )

    # Identify elbow: where adding a PC gains < 5% of total variance
    elbow_idx <- which(diff(var_explained[1:n_pcs_plot]) > -5 &
                         var_explained[2:n_pcs_plot] < 10)
    elbow_idx <- if (length(elbow_idx) > 0) min(elbow_idx) else n_pcs_plot

    p_scree <- ggplot2::ggplot(scree_df) +
      ggplot2::geom_col(ggplot2::aes(x = PC, y = variance),
                         fill = "#0072B2", alpha = 0.8, width = 0.7) +
      ggplot2::geom_line(ggplot2::aes(x = as.numeric(PC), y = cumulative),
                          color = "#D55E00", linewidth = 1.2) +
      ggplot2::geom_point(ggplot2::aes(x = as.numeric(PC), y = cumulative),
                           color = "#D55E00", size = 3) +
      ggplot2::geom_text(ggplot2::aes(x = PC, y = variance,
                                        label = sprintf("%.1f%%", variance)),
                          vjust = -0.5, size = 3.2, color = "gray30") +
      ggplot2::geom_hline(yintercept = 80, linetype = "dashed",
                           color = "gray50", linewidth = 0.5) +
      ggplot2::annotate("text", x = n_pcs_plot - 1, y = 82,
                          label = "80% cumulative", color = "gray50", size = 3.5) +
      ggplot2::scale_y_continuous(
        name = "Individual Variance Explained (%)",
        sec.axis = ggplot2::sec_axis(~., name = "Cumulative Variance (%)")
      ) +
      ggplot2::labs(
        title = "PCA Scree Plot: Variance Explained by Principal Components",
        subtitle = sprintf("%s metrics | %d components | Elbow at PC%d (%.1f%% cumulative)",
                           metric_type, length(pca_metrics_used), elbow_idx,
                           cumsum(var_explained)[elbow_idx]),
        x = "Principal Component"
      ) +
      theme_tcr() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    path <- file.path(summary_dir, "pca_scree_plot.pdf")
    save_plot(path, p_scree, width = 10, height = 6)
    results$figures$scree_plot <- path
    log_message("  Saved PCA scree plot")
  }, error = function(e) log_warning(sprintf("PCA scree plot failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14c. LOADING CONTRIBUTION HEATMAP — All metrics × top PCs
  # ---------------------------------------------------------------------------
  tryCatch({
    n_pcs_heatmap <- min(ncol(pca_result$rotation), 6)
    loading_matrix <- pca_result$rotation[, 1:n_pcs_heatmap, drop = FALSE]
    loading_heatmap_df <- as.data.frame(loading_matrix) %>%
      dplyr::mutate(metric = rownames(loading_matrix)) %>%
      dplyr::mutate(metric_clean = gsub("^z_|_resid$", "", metric)) %>%
      tidyr::pivot_longer(cols = dplyr::starts_with("PC"),
                           names_to = "PC", values_to = "loading")

    # Order metrics by absolute loading on PC1
    metric_order <- loading_heatmap_df %>%
      dplyr::filter(PC == "PC1") %>%
      dplyr::arrange(dplyr::desc(abs(loading))) %>%
      dplyr::pull(metric_clean)

    loading_heatmap_df <- loading_heatmap_df %>%
      dplyr::mutate(
        metric_clean = factor(metric_clean, levels = rev(metric_order)),
        PC = factor(PC, levels = paste0("PC", 1:n_pcs_heatmap))
      )

    # Add variance explained to PC labels
    pc_labels <- setNames(
      sprintf("PC%d (%.1f%%)", 1:n_pcs_heatmap, var_explained[1:n_pcs_heatmap]),
      paste0("PC", 1:n_pcs_heatmap)
    )

    p_loading_heatmap <- ggplot2::ggplot(loading_heatmap_df,
                                           ggplot2::aes(x = PC, y = metric_clean,
                                                        fill = loading)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.3) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", loading)),
                          size = 3, color = "black") +
      viridis::scale_fill_viridis() +
      ggplot2::scale_x_discrete(labels = pc_labels) +
      ggplot2::labs(
        title = "PCA Loading Matrix: Metric Contributions to Components",
        subtitle = sprintf("%s metrics | %d metrics × %d PCs",
                           metric_type, length(pca_metrics_used), n_pcs_heatmap),
        x = "Principal Component",
        y = "Network Metric"
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        panel.grid = ggplot2::element_blank()
      )

    n_metrics <- length(pca_metrics_used)
    path <- file.path(summary_dir, "pca_loading_heatmap.pdf")
    save_plot(path, p_loading_heatmap, width = max(8, 2 * n_pcs_heatmap),
              height = max(6, 0.45 * n_metrics))
    results$figures$loading_heatmap <- path
    log_message("  Saved PCA loading contribution heatmap")
  }, error = function(e) log_warning(sprintf("PCA loading heatmap failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14d. PC-CLINICAL VARIABLE CORRELATION HEATMAP
  # ---------------------------------------------------------------------------
  # Correlate PC scores (PC1-PC6) with available clinical/demographic
  # variables and network metrics. Uses Spearman rank correlation to handle
  # non-normal distributions.
  tryCatch({
    n_pcs_corr <- min(ncol(pca_result$x), 6)
    pc_scores_mat <- pca_result$x[, 1:n_pcs_corr, drop = FALSE]

    # Gather clinical variables from pca_df that are numeric or can be coded
    clinical_vars <- list()

    # Timepoint (numeric)
    if ("timepoint" %in% names(pca_df)) {
      clinical_vars[["Timepoint"]] <- pca_df$timepoint
    }

    # Outcome (coded: Stable=0, Borderline=1, Reject=2)
    if ("outcome" %in% names(pca_df)) {
      clinical_vars[["Outcome (ordinal)"]] <- as.numeric(pca_df$outcome) - 1
    }

    # Tissue (coded: PBMC=0, Kidney=1)
    if ("tissue" %in% names(pca_df)) {
      clinical_vars[["Tissue (Kidney=1)"]] <- as.numeric(pca_df$tissue == "Kidney")
    }

    # Induction (if available, try to code numerically)
    if (has_induction && "induction" %in% names(pca_df)) {
      ind_vals <- pca_df$induction
      if (!all(is.na(ind_vals)) && length(unique(na.omit(ind_vals))) >= 2) {
        clinical_vars[["Induction (numeric)"]] <- as.numeric(factor(ind_vals))
      }
    }

    # SupplementalTable2 clinical parameters
    if ("age" %in% names(pca_df) && !all(is.na(pca_df$age))) {
      clinical_vars[["Age"]] <- pca_df$age
    }
    if ("etiology_category" %in% names(pca_df) && !all(is.na(pca_df$etiology_category))) {
      clinical_vars[["Etiology"]] <- as.numeric(factor(pca_df$etiology_category))
    }
    if ("prior_transplant" %in% names(pca_df) && !all(is.na(pca_df$prior_transplant))) {
      clinical_vars[["Prior Transplant"]] <- as.numeric(pca_df$prior_transplant == "Yes")
    }
    if ("donor_type" %in% names(pca_df) && !all(is.na(pca_df$donor_type))) {
      clinical_vars[["Donor Type (Living=1)"]] <- as.numeric(pca_df$donor_type == "Yes")
    }
    if ("pre_tx_dsa" %in% names(pca_df) && !all(is.na(pca_df$pre_tx_dsa))) {
      clinical_vars[["Pre-Tx DSA"]] <- as.numeric(pca_df$pre_tx_dsa == "Yes")
    }
    if ("pra_class_i" %in% names(pca_df) && !all(is.na(pca_df$pra_class_i))) {
      clinical_vars[["PRA Class I"]] <- pca_df$pra_class_i
    }
    if ("pra_class_ii" %in% names(pca_df) && !all(is.na(pca_df$pra_class_ii))) {
      clinical_vars[["PRA Class II"]] <- pca_df$pra_class_ii
    }

    # Also correlate with original network metrics (before PCA) to identify
    # which raw measures drive PC variation
    for (m in pca_metrics_used) {
      clean_name <- gsub("^z_|_resid$", "", m)
      clinical_vars[[clean_name]] <- pca_df[[m]]
    }

    if (length(clinical_vars) >= 2) {
      # Compute Spearman correlation matrix
      corr_results <- expand.grid(
        PC = paste0("PC", 1:n_pcs_corr),
        Variable = names(clinical_vars),
        stringsAsFactors = FALSE
      )
      corr_results$rho <- NA_real_
      corr_results$p_value <- NA_real_

      for (i in seq_len(nrow(corr_results))) {
        pc_col <- corr_results$PC[i]
        var_name <- corr_results$Variable[i]
        pc_idx <- as.integer(gsub("PC", "", pc_col))
        x_vals <- pc_scores_mat[, pc_idx]
        y_vals <- clinical_vars[[var_name]]
        valid <- !is.na(x_vals) & !is.na(y_vals)
        if (sum(valid) >= 10) {
          ct <- cor.test(x_vals[valid], y_vals[valid], method = "spearman",
                         exact = FALSE)
          corr_results$rho[i] <- ct$estimate
          corr_results$p_value[i] <- ct$p.value
        }
      }

      # BH correction
      corr_results$p_adj <- p.adjust(corr_results$p_value, method = "BH")
      corr_results$sig_label <- dplyr::case_when(
        corr_results$p_adj < 0.001 ~ "***",
        corr_results$p_adj < 0.01  ~ "**",
        corr_results$p_adj < 0.05  ~ "*",
        TRUE ~ ""
      )

      # Separate clinical from metric variables for plotting
      is_metric_var <- corr_results$Variable %in%
        sapply(pca_metrics_used, function(m) gsub("^z_|_resid$", "", m))

      # --- 14d-i: Clinical variable correlation heatmap ---
      clinical_corr <- corr_results %>%
        dplyr::filter(!is_metric_var) %>%
        dplyr::filter(!is.na(rho))

      if (nrow(clinical_corr) > 0) {
        clinical_corr <- clinical_corr %>%
          dplyr::mutate(
            Variable = factor(Variable, levels = rev(unique(Variable))),
            PC = factor(PC, levels = paste0("PC", 1:n_pcs_corr))
          )

        p_clinical_corr <- ggplot2::ggplot(clinical_corr,
                                             ggplot2::aes(x = PC, y = Variable,
                                                          fill = rho)) +
          ggplot2::geom_tile(color = "white", linewidth = 0.3) +
          ggplot2::geom_text(ggplot2::aes(
            label = paste0(sprintf("%.2f", rho), sig_label)
          ), size = 3.2) +
          viridis::scale_fill_viridis() + 
          ggplot2::labs(
            title = "PC Scores vs Clinical Variables (Spearman Correlation)",
            subtitle = sprintf("BH-corrected: * p<0.05, ** p<0.01, *** p<0.001 | %s metrics",
                               metric_type),
            x = "Principal Component",
            y = "Clinical Variable"
          ) +
          theme_tcr() +
          ggplot2::theme(panel.grid = ggplot2::element_blank())

        path <- file.path(summary_dir, "pca_clinical_correlation.pdf")
        save_plot(path, p_clinical_corr, width = max(8, 1.8 * n_pcs_corr),
                  height = max(5, 0.6 * length(unique(clinical_corr$Variable))))
        results$figures$clinical_correlation <- path
      }

      # --- 14d-ii: Metric variable correlation heatmap ---
      metric_corr <- corr_results %>%
        dplyr::filter(is_metric_var) %>%
        dplyr::filter(!is.na(rho))

      if (nrow(metric_corr) > 0) {
        # Order metrics by absolute correlation with PC1
        metric_order_corr <- metric_corr %>%
          dplyr::filter(PC == "PC1") %>%
          dplyr::arrange(dplyr::desc(abs(rho))) %>%
          dplyr::pull(Variable)

        metric_corr <- metric_corr %>%
          dplyr::mutate(
            Variable = factor(Variable, levels = rev(metric_order_corr)),
            PC = factor(PC, levels = paste0("PC", 1:n_pcs_corr))
          )

        p_metric_corr <- ggplot2::ggplot(metric_corr,
                                           ggplot2::aes(x = PC, y = Variable,
                                                        fill = rho)) +
          ggplot2::geom_tile(color = "white", linewidth = 0.3) +
          ggplot2::geom_text(ggplot2::aes(
            label = paste0(sprintf("%.2f", rho), sig_label)
          ), size = 3) +
          viridis::scale_fill_viridis() +
          ggplot2::labs(
            title = "PC Scores vs Network Metrics (Spearman Correlation)",
            subtitle = sprintf("BH-corrected: * p<0.05, ** p<0.01, *** p<0.001 | %s metrics",
                               metric_type),
            x = "Principal Component",
            y = "Network Metric"
          ) +
          theme_tcr() +
          ggplot2::theme(panel.grid = ggplot2::element_blank())

        n_mv <- length(unique(metric_corr$Variable))
        path <- file.path(summary_dir, "pca_metric_correlation.pdf")
        save_plot(path, p_metric_corr, width = max(8, 1.8 * n_pcs_corr),
                  height = max(6, 0.45 * n_mv))
        results$figures$metric_correlation <- path
      }

      # Save correlation results CSV
      write.csv(corr_results,
                file.path(summary_dir, "pca_correlation_results.csv"),
                row.names = FALSE)
      log_message("  Saved PC-variable correlation heatmaps and CSV")
    }
  }, error = function(e) log_warning(sprintf("PC correlation heatmap failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14e. PERMANOVA — Formal statistical test of group separation
  # ---------------------------------------------------------------------------
  # Tests whether each clinical factor individually explains significant
  # variation in the PCA-derived distance matrix.  Uses vegan::adonis2
  # with 9999 permutations.  BH correction applied across all univariate tests.
  #
  # CACHING: PERMANOVA with 9999 permutations is computationally expensive.
  # Results are cached to an .rds file keyed by a fingerprint of the input
  # data (dimensions, column sums, sample labels).  On subsequent runs the
  # cache is reused if the fingerprint matches, avoiding redundant computation.
  tryCatch({
    permanova_results <- list()

    if (requireNamespace("vegan", quietly = TRUE)) {

      # --- Build data fingerprint for PERMANOVA cache validation ---
      # Captures matrix dimensions, column-level checksums, and sample identity
      # so any change in input data (new samples, different metrics, re-scaling)
      # automatically invalidates the cache.
      permanova_cache_path <- file.path(summary_dir, "permanova_cache.rds")
      permanova_fingerprint <- list(
        n_rows       = nrow(pca_matrix_scaled),
        n_cols       = ncol(pca_matrix_scaled),
        col_names    = sort(colnames(pca_matrix_scaled)),
        col_sums     = round(colSums(pca_matrix_scaled, na.rm = TRUE), 6),
        sample_ids   = sort(pca_df$sample_label),
        clinical_cols = sort(intersect(
          c("outcome", "tissue", "timepoint", "etiology_category", "donor_type",
            "prior_transplant", "pre_tx_dsa", "pra_class_i_cat", "pra_class_ii_cat",
            "race", "hla_mismatch_cat", "induction", "age"),
          names(pca_df)
        ))
      )

      # Check for valid cached PERMANOVA results
      permanova_cached <- FALSE
      if (file.exists(permanova_cache_path)) {
        cached <- tryCatch(readRDS(permanova_cache_path), error = function(e) NULL)
        if (!is.null(cached) && !is.null(cached$fingerprint) &&
            !is.null(cached$permanova_results)) {
          fp <- cached$fingerprint
          fp_match <- identical(fp$n_rows, permanova_fingerprint$n_rows) &&
            identical(fp$n_cols, permanova_fingerprint$n_cols) &&
            identical(fp$col_names, permanova_fingerprint$col_names) &&
            identical(fp$sample_ids, permanova_fingerprint$sample_ids) &&
            identical(fp$clinical_cols, permanova_fingerprint$clinical_cols) &&
            isTRUE(all(abs(fp$col_sums - permanova_fingerprint$col_sums) < 1e-4))

          if (fp_match) {
            permanova_cached <- TRUE
            permanova_results <- cached$permanova_results
            log_message(sprintf(
              "  Reusing cached PERMANOVA results (%d tests, %d samples)",
              length(permanova_results), fp$n_rows
            ))
          } else {
            log_message("  Cached PERMANOVA found but data fingerprint differs — re-running")
          }
        }
      }

      if (!permanova_cached) {
      # Use Euclidean distance on scaled PCA matrix
      dist_mat <- dist(pca_matrix_scaled, method = "euclidean")

      # Exhaustive list of univariate PERMANOVA tests — all available clinical factors
      univariate_permanova_vars <- list(
        list(col = "outcome",           name = "outcome"),
        list(col = "tissue",            name = "tissue"),
        list(col = "etiology_category", name = "etiology"),
        list(col = "donor_type",        name = "living_donor"),
        list(col = "prior_transplant",  name = "prior_transplant"),
        list(col = "pre_tx_dsa",        name = "pre_tx_dsa"),
        list(col = "pra_class_i_cat",   name = "pra_class_i"),
        list(col = "pra_class_ii_cat",  name = "pra_class_ii"),
        list(col = "race",              name = "race"),
        list(col = "hla_mismatch_cat",  name = "hla_mismatch"),
        list(col = "induction",         name = "induction"),
        list(col = "age",               name = "age")
      )

      # Also add timepoint as factor
      if ("timepoint" %in% names(pca_df) &&
          length(unique(pca_df$timepoint)) >= 2) {
        pred_tp <- data.frame(timepoint_f = factor(pca_df$timepoint))
        perm_tp <- vegan::adonis2(dist_mat ~ timepoint_f,
                                   data = pred_tp, permutations = 9999)
        permanova_results$timepoint <- list(
          R2 = perm_tp$R2[1],
          F_stat = perm_tp$F[1],
          p_value = perm_tp$`Pr(>F)`[1]
        )
      }

      # Run univariate PERMANOVA for each clinical variable
      for (cpv in univariate_permanova_vars) {
        if (cpv$col %in% names(pca_df)) {
          cpv_valid <- !is.na(pca_df[[cpv$col]]) & pca_df[[cpv$col]] != ""
          n_groups <- length(unique(pca_df[[cpv$col]][cpv_valid]))
          if (sum(cpv_valid) >= 10 && n_groups >= 2) {
            tryCatch({
              dist_cpv <- dist(pca_matrix_scaled[cpv_valid, ], method = "euclidean")
              pred_cpv <- data.frame(var = pca_df[[cpv$col]][cpv_valid])
              perm_cpv <- vegan::adonis2(dist_cpv ~ var,
                                          data = pred_cpv, permutations = 9999)
              permanova_results[[cpv$name]] <- list(
                R2 = perm_cpv$R2[1],
                F_stat = perm_cpv$F[1],
                p_value = perm_cpv$`Pr(>F)`[1]
              )
            }, error = function(e) NULL)
          }
        }
      }

      # Combined model (outcome + tissue + timepoint) — kept for backwards compat
      pred_df <- pca_df[, c("outcome", "tissue", "timepoint"), drop = FALSE]
      pred_df$timepoint_f <- factor(pred_df$timepoint)
      has_all <- length(unique(pred_df$outcome)) >= 2 &&
        length(unique(pred_df$tissue)) >= 2 &&
        length(unique(pred_df$timepoint_f)) >= 2
      if (has_all) {
        perm_full <- vegan::adonis2(dist_mat ~ outcome + tissue + timepoint_f,
                                     data = pred_df, permutations = 9999,
                                     by = "margin")
        n_terms <- nrow(perm_full) - 2
        for (t_idx in seq_len(n_terms)) {
          term_name <- rownames(perm_full)[t_idx]
          permanova_results[[paste0("full_", term_name)]] <- list(
            R2 = perm_full$R2[t_idx],
            F_stat = perm_full$F[t_idx],
            p_value = perm_full$`Pr(>F)`[t_idx]
          )
        }
      }

      # Save PERMANOVA cache
      saveRDS(list(fingerprint = permanova_fingerprint,
                   permanova_results = permanova_results),
              permanova_cache_path)
      log_message(sprintf("  PERMANOVA computed and cached (%d tests)", length(permanova_results)))
      } # end if (!permanova_cached)

      # Create PERMANOVA summary bar chart with BH correction
      if (length(permanova_results) >= 2) {
        # Proper label mapping for clinical variables (handles acronyms)
        permanova_label_map <- c(
          outcome        = "Outcome",
          timepoint      = "Timepoint",
          tissue         = "Tissue",
          etiology       = "Etiology",
          living_donor   = "Living Donor",
          prior_transplant = "Prior Transplant",
          pre_tx_dsa     = "Pre-Tx DSA",
          pra_class_i    = "PRA Class I",
          pra_class_ii   = "PRA Class II",
          race           = "Race",
          hla_mismatch   = "HLA Mismatch",
          induction      = "Induction",
          age            = "Age"
        )

        individual_names <- setdiff(names(permanova_results),
                                     grep("^full_", names(permanova_results), value = TRUE))
        perm_df <- purrr::map_dfr(individual_names, function(nm) {
          r <- permanova_results[[nm]]
          tibble::tibble(
            Factor = if (nm %in% names(permanova_label_map)) permanova_label_map[[nm]]
                     else tools::toTitleCase(gsub("_", " ", nm)),
            R2 = r$R2,
            F_stat = r$F_stat,
            p_value = r$p_value
          )
        }) %>%
          dplyr::mutate(
            p_adj = p.adjust(p_value, method = "BH"),
            sig_label = dplyr::case_when(
              p_adj < 0.001 ~ "***",
              p_adj < 0.01  ~ "**",
              p_adj < 0.05  ~ "*",
              p_adj < 0.1   ~ "\u2020",
              TRUE ~ "ns"
            ),
            Factor = factor(Factor, levels = Factor[order(R2)])
          )

        p_permanova <- ggplot2::ggplot(perm_df,
                                         ggplot2::aes(x = R2 * 100, y = Factor)) +
          ggplot2::geom_col(ggplot2::aes(fill = p_adj < 0.05),
                             alpha = 0.85, width = 0.6) +
          ggplot2::geom_text(ggplot2::aes(
            label = sprintf("R\u00B2=%.1f%%, F=%.1f, p=%s, q=%s %s",
                            R2 * 100, F_stat,
                            ifelse(p_value < 0.001, "<0.001",
                                   sprintf("%.3f", p_value)),
                            ifelse(p_adj < 0.001, "<0.001",
                                   sprintf("%.3f", p_adj)),
                            sig_label)
          ), hjust = -0.05, size = 2.8) +
          ggplot2::scale_fill_manual(
            values = c("TRUE" = "#0072B2", "FALSE" = "#999999"),
            labels = c("TRUE" = "q < 0.05", "FALSE" = "Not sig."),
            name = "Significance (BH-adjusted)"
          ) +
          ggplot2::scale_x_continuous(
            limits = c(0, max(perm_df$R2 * 100) * 1.5),
            expand = c(0, 0)
          ) +
          ggplot2::labs(
            title = "PERMANOVA: Variance Explained by Clinical Factors (Univariate)",
            subtitle = sprintf("9999 permutations, Euclidean distance | %s metrics | n = %d samples | BH-adjusted",
                               metric_type, nrow(pca_df)),
            x = expression("Variance Explained (R"^2*" %)"),
            y = "Factor"
          ) +
          theme_tcr()

        path <- file.path(summary_dir, "pca_permanova_summary.pdf")
        save_plot(path, p_permanova, width = 11,
                  height = max(5, length(individual_names) * 0.8))
        results$figures$permanova <- path

        # Save PERMANOVA results CSV
        write.csv(perm_df %>% dplyr::select(Factor, R2, F_stat, p_value, p_adj),
                  file.path(summary_dir, "pca_permanova_results.csv"),
                  row.names = FALSE)
        log_message(sprintf("  PERMANOVA (univariate, 9999 perms, BH): %s",
                            paste(sprintf("%s R\u00B2=%.1f%% q=%.3f",
                                          perm_df$Factor, perm_df$R2 * 100,
                                          perm_df$p_adj), collapse = " | ")))
      }
    } else {
      log_message("  vegan package not available - skipping PERMANOVA")
    }

    results$pca_results$permanova <- permanova_results
  }, error = function(e) log_warning(sprintf("PERMANOVA failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14f. INDIVIDUAL PATIENT TRAJECTORIES — trace each patient through PCA space
  # ---------------------------------------------------------------------------
  # For patients with ≥2 timepoints, draw connected lines through PCA space
  # showing how their network topology evolves. Separate plots per tissue.
  tryCatch({
    trajectory_dir <- file.path(output_dir, "patient_trajectories")
    dir.create(trajectory_dir, recursive = TRUE, showWarnings = FALSE)

    for (tiss in c("PBMC", "Kidney")) {
      tiss_scores <- scores %>%
        dplyr::filter(tissue == tiss) %>%
        dplyr::arrange(sample_id, timepoint)

      # Keep only patients with ≥ 2 timepoints
      multi_tp <- tiss_scores %>%
        dplyr::group_by(sample_id) %>%
        dplyr::filter(dplyr::n() >= 2) %>%
        dplyr::ungroup()

      if (nrow(multi_tp) < 6) next  # need at least a few patients

      n_patients <- length(unique(multi_tp$sample_id))

      p_traj <- ggplot2::ggplot(multi_tp,
                                  ggplot2::aes(x = PC1, y = PC2,
                                               group = sample_id,
                                               color = outcome)) +
        ggplot2::geom_path(linewidth = 0.6, alpha = 0.5,
                            arrow = ggplot2::arrow(length = ggplot2::unit(0.1, "cm"),
                                                    type = "closed")) +
        ggplot2::geom_point(size = 2, alpha = 0.8) +
        ggplot2::geom_text(
          data = multi_tp %>%
            dplyr::group_by(sample_id) %>%
            dplyr::filter(timepoint == max(timepoint)) %>%
            dplyr::ungroup(),
          ggplot2::aes(label = paste0("T", timepoint)),
          hjust = -0.3, vjust = -0.3, size = 2.2, show.legend = FALSE
        ) +
        ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
        ggplot2::labs(
          title = sprintf("Patient Trajectories in PCA Space: %s", tiss),
          subtitle = sprintf("%d patients with \u2265 2 timepoints | Arrows show temporal progression",
                             n_patients),
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2])
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
        ggplot2::coord_fixed()

      path <- file.path(trajectory_dir,
                         sprintf("patient_trajectories_%s.pdf", tolower(tiss)))
      save_plot(path, p_traj, width = 10, height = 8)
      results$figures[[paste0("patient_traj_", tolower(tiss))]] <- path

      # --- Displacement analysis: how far do patients move? ---
      displacement <- multi_tp %>%
        dplyr::group_by(sample_id, outcome) %>%
        dplyr::summarise(
          n_timepoints = dplyr::n(),
          total_displacement = sum(sqrt(diff(PC1)^2 + diff(PC2)^2)),
          max_displacement = max(sqrt((PC1 - PC1[1])^2 + (PC2 - PC2[1])^2)),
          pc1_shift = dplyr::last(PC1) - dplyr::first(PC1),
          pc2_shift = dplyr::last(PC2) - dplyr::first(PC2),
          .groups = "drop"
        )

      if (nrow(displacement) >= 10 && length(unique(displacement$outcome)) >= 2) {
        # Violin plot of total displacement by outcome
        kw_displ <- tryCatch(
          kruskal.test(total_displacement ~ outcome, data = displacement),
          error = function(e) list(p.value = NA_real_)
        )

        p_displ <- ggplot2::ggplot(displacement,
                                     ggplot2::aes(x = outcome, y = total_displacement,
                                                  fill = outcome)) +
          ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                 outlier.shape = NA, alpha = 0.8) +
          ggplot2::geom_jitter(width = 0.12, alpha = 0.5, size = 2) +
          ggplot2::scale_fill_manual(values = outcome_colors) +
          ggplot2::labs(
            title = sprintf("PCA Displacement by Outcome: %s", tiss),
            subtitle = sprintf("Total path length in PCA space | KW p = %.3f | n = %d patients",
                               kw_displ$p.value, nrow(displacement)),
            x = "Clinical Outcome",
            y = "Total PCA Displacement"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(trajectory_dir,
                           sprintf("pca_displacement_%s.pdf", tolower(tiss)))
        save_plot(path, p_displ, width = 8, height = 6)
        results$figures[[paste0("displacement_", tolower(tiss))]] <- path

        # Direction plot: arrow from (0,0) showing net PC1/PC2 shift per patient
        p_direction <- ggplot2::ggplot(displacement,
                                         ggplot2::aes(x = pc1_shift, y = pc2_shift,
                                                      color = outcome)) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray70") +
          ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray70") +
          ggplot2::geom_segment(
            ggplot2::aes(x = 0, y = 0, xend = pc1_shift, yend = pc2_shift),
            arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm"), type = "closed"),
            alpha = 0.6, linewidth = 0.7
          ) +
          ggplot2::geom_point(size = 2.5, alpha = 0.8) +
          ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
          ggplot2::labs(
            title = sprintf("Net PCA Shift per Patient: %s", tiss),
            subtitle = "Arrows from origin show net change in PC1/PC2 from first to last timepoint",
            x = "\u0394PC1 (first \u2192 last timepoint)",
            y = "\u0394PC2 (first \u2192 last timepoint)"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
          ggplot2::coord_fixed()

        path <- file.path(trajectory_dir,
                           sprintf("pca_net_shift_%s.pdf", tolower(tiss)))
        save_plot(path, p_direction, width = 9, height = 8)
        results$figures[[paste0("net_shift_", tolower(tiss))]] <- path
      }

      # Save displacement data
      if (nrow(displacement) > 0) {
        write.csv(displacement,
                  file.path(trajectory_dir,
                             sprintf("patient_displacement_%s.csv", tolower(tiss))),
                  row.names = FALSE)
      }

      log_message(sprintf("  Saved patient trajectory analysis: %s (%d patients)",
                          tiss, n_patients))
    }
  }, error = function(e) log_warning(sprintf("Patient trajectory analysis failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14g. PC SCORE VIOLIN PLOTS — Detailed outcome/tissue comparisons
  # ---------------------------------------------------------------------------
  # Violin plots of PC1-PC3 scores stratified by outcome × tissue, with
  # BH-corrected pairwise comparisons.
  tryCatch({
    n_pcs_violin <- min(3, ncol(pca_result$x))

    # PC scores by outcome, faceted by tissue
    pc_long_detail <- scores %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(paste0("PC", 1:n_pcs_violin)),
        names_to = "PC", values_to = "score"
      ) %>%
      dplyr::mutate(PC = factor(PC, levels = paste0("PC", 1:n_pcs_violin)))

    for (tiss in c("PBMC", "Kidney")) {
      tiss_data <- pc_long_detail %>% dplyr::filter(tissue == tiss)
      if (nrow(tiss_data) < 10) next

      # --- Combined faceted violin (PC1-PC3 side by side) ---
      p_violin <- ggplot2::ggplot(tiss_data,
                                    ggplot2::aes(x = outcome, y = score,
                                                 fill = outcome)) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white",
                               outlier.shape = NA, alpha = 0.8) +
        ggplot2::geom_jitter(width = 0.12, alpha = 0.4, size = 1.5) +
        ggplot2::facet_wrap(~PC, scales = "free_y", nrow = 1) +
        ggplot2::scale_fill_manual(values = outcome_colors) +
        ggplot2::labs(
          title = sprintf("PC Score Distributions by Outcome: %s", tiss),
          subtitle = sprintf("%s metrics | n = %d | PC1: %.1f%%, PC2: %.1f%%, PC3: %.1f%%",
                             metric_type, nrow(tiss_data) / n_pcs_violin,
                             var_explained[1], var_explained[2],
                             if (n_pcs_violin >= 3) var_explained[3] else 0),
          x = "Clinical Outcome",
          y = "PC Score"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none", aspect.ratio = 1)

      # Add BH-corrected pairwise comparisons PER PC facet
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        for (pc_facet in levels(tiss_data$PC)) {
          pc_subset <- tiss_data %>% dplyr::filter(PC == pc_facet)
          tryCatch({
            signif_layers <- add_bh_corrected_comparisons(
              pc_subset, "score", "outcome"
            )
            if (!is.null(signif_layers)) {
              for (layer in signif_layers) {
                layer$data <- pc_subset
                p_violin <- p_violin + layer
              }
            }
          }, error = function(e) NULL)
        }
      }

      path <- file.path(summary_dir,
                         sprintf("pca_pc_violins_%s.pdf", tolower(tiss)))
      save_plot(path, p_violin, width = max(10, 4 * n_pcs_violin), height = 6)
      results$figures[[paste0("pc_violins_", tolower(tiss))]] <- path

      # --- Individual single-PC plots (one file per PC per tissue) ---
      for (pc_i in seq_len(n_pcs_violin)) {
        pc_name <- paste0("PC", pc_i)
        pc_data <- tiss_data %>% dplyr::filter(PC == pc_name)
        if (nrow(pc_data) < 10) next

        # Mixed-effects test for this PC
        mixed_p_single <- tryCatch(
          compute_mixed_p(pc_data, "score", "outcome"),
          error = function(e) NA_real_
        )

        p_single <- ggplot2::ggplot(pc_data,
                                      ggplot2::aes(x = outcome, y = score,
                                                   fill = outcome)) +
          ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                 outlier.shape = NA, alpha = 0.8) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 2) +
          ggplot2::scale_fill_manual(values = outcome_colors) +
          ggplot2::labs(
            title = sprintf("%s Score by Outcome: %s", pc_name, tiss),
            subtitle = sprintf("%s metrics | %.1f%% variance explained | %s | n = %d",
                               metric_type, var_explained[pc_i],
                               format_test_p(mixed_p_single), nrow(pc_data)),
            x = "Clinical Outcome",
            y = sprintf("%s Score", pc_name)
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none", aspect.ratio = 1)

        if (requireNamespace("ggsignif", quietly = TRUE)) {
          tryCatch({
            signif_layers <- add_bh_corrected_comparisons(
              pc_data, "score", "outcome"
            )
            if (!is.null(signif_layers)) {
              for (layer in signif_layers) p_single <- p_single + layer
            }
          }, error = function(e) NULL)
        }

        path <- file.path(summary_dir,
                           sprintf("pca_%s_violin_%s.pdf",
                                   tolower(pc_name), tolower(tiss)))
        save_plot(path, p_single, width = 6, height = 6)
        results$figures[[paste0(tolower(pc_name), "_violin_", tolower(tiss))]] <- path
      }
    }

    # --- By tissue (combined outcomes) — shows tissue separation ---
    tissue_long <- scores %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(paste0("PC", 1:n_pcs_violin)),
        names_to = "PC", values_to = "score"
      ) %>%
      dplyr::mutate(PC = factor(PC, levels = paste0("PC", 1:n_pcs_violin)))

    if (length(unique(tissue_long$tissue)) >= 2) {
      tissue_colors <- get_colors("tissue", cfg)

      p_tissue_violin <- ggplot2::ggplot(tissue_long,
                                           ggplot2::aes(x = tissue, y = score,
                                                        fill = tissue)) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white",
                               outlier.shape = NA, alpha = 0.8) +
        ggplot2::geom_jitter(width = 0.12, alpha = 0.4, size = 1.5) +
        ggplot2::facet_wrap(~PC, scales = "free_y", nrow = 1) +
        ggplot2::scale_fill_manual(values = tissue_colors) +
        ggplot2::labs(
          title = "PC Score Distributions by Tissue",
          subtitle = sprintf("%s metrics | PBMC vs Kidney",
                             metric_type),
          x = "Tissue",
          y = "PC Score"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none", aspect.ratio = 1)

      if (requireNamespace("ggsignif", quietly = TRUE)) {
        for (pc_facet in levels(tissue_long$PC)) {
          pc_subset <- tissue_long %>% dplyr::filter(PC == pc_facet)
          tryCatch({
            signif_layers <- add_bh_corrected_comparisons(
              pc_subset, "score", "tissue"
            )
            if (!is.null(signif_layers)) {
              for (layer in signif_layers) {
                layer$data <- pc_subset
                p_tissue_violin <- p_tissue_violin + layer
              }
            }
          }, error = function(e) NULL)
        }
      }

      path <- file.path(summary_dir, "pca_pc_violins_by_tissue.pdf")
      save_plot(path, p_tissue_violin, width = max(10, 4 * n_pcs_violin), height = 6)
      results$figures$pc_violins_tissue <- path

      # --- Individual single-PC tissue comparison plots ---
      for (pc_i in seq_len(n_pcs_violin)) {
        pc_name <- paste0("PC", pc_i)
        pc_tissue_data <- tissue_long %>% dplyr::filter(PC == pc_name)
        if (nrow(pc_tissue_data) < 10) next

        mixed_p_tissue_single <- tryCatch(
          compute_mixed_p(pc_tissue_data, "score", "tissue",
                          covariates = c("timepoint", "log_n_nodes")),
          error = function(e) NA_real_
        )

        p_tissue_single <- ggplot2::ggplot(pc_tissue_data,
                                             ggplot2::aes(x = tissue, y = score,
                                                          fill = tissue)) +
          ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                 outlier.shape = NA, alpha = 0.8) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 2) +
          ggplot2::scale_fill_manual(values = tissue_colors) +
          ggplot2::labs(
            title = sprintf("%s Score by Tissue", pc_name),
            subtitle = sprintf("%s metrics | %.1f%% variance explained | %s | n = %d",
                               metric_type, var_explained[pc_i],
                               format_test_p(mixed_p_tissue_single), nrow(pc_tissue_data)),
            x = "Tissue",
            y = sprintf("%s Score", pc_name)
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none", aspect.ratio = 1)

        if (requireNamespace("ggsignif", quietly = TRUE)) {
          tryCatch({
            signif_layers <- add_bh_corrected_comparisons(
              pc_tissue_data, "score", "tissue"
            )
            if (!is.null(signif_layers)) {
              for (layer in signif_layers) p_tissue_single <- p_tissue_single + layer
            }
          }, error = function(e) NULL)
        }

        path <- file.path(summary_dir,
                           sprintf("pca_%s_violin_by_tissue.pdf",
                                   tolower(pc_name)))
        save_plot(path, p_tissue_single, width = 6, height = 6)
        results$figures[[paste0(tolower(pc_name), "_violin_tissue")]] <- path
      }
    }

    # --- Induction therapy violin comparisons ---
    if (has_induction && "induction" %in% names(scores)) {
      ind_scores <- scores %>%
        dplyr::filter(!is.na(induction), induction != "") %>%
        dplyr::mutate(
          induction_label = tools::toTitleCase(as.character(induction)),
          induction_label = factor(induction_label)
        )

      if (nrow(ind_scores) >= 10 && length(unique(ind_scores$induction_label)) >= 2) {
        induction_colors <- get_colors("induction", cfg)
        ind_levels <- unique(as.character(ind_scores$induction))
        ind_color_map <- setNames(
          sapply(ind_levels, function(ind) {
            col <- induction_colors[tolower(ind)]
            if (is.null(col) || is.na(col)) "#999999" else unname(col)
          }),
          tools::toTitleCase(ind_levels)
        )

        ind_long <- ind_scores %>%
          tidyr::pivot_longer(
            cols = dplyr::all_of(paste0("PC", 1:n_pcs_violin)),
            names_to = "PC", values_to = "score"
          ) %>%
          dplyr::mutate(PC = factor(PC, levels = paste0("PC", 1:n_pcs_violin)))

        # --- Combined faceted induction violin (all PCs side by side) ---
        p_ind_violin <- ggplot2::ggplot(ind_long,
                                          ggplot2::aes(x = induction_label,
                                                       y = score,
                                                       fill = induction_label)) +
          ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                 outlier.shape = NA, alpha = 0.8) +
          ggplot2::geom_jitter(width = 0.12, alpha = 0.4, size = 1.5) +
          ggplot2::facet_wrap(~PC, scales = "free_y", nrow = 1) +
          ggplot2::scale_fill_manual(values = ind_color_map) +
          ggplot2::labs(
            title = "PC Score Distributions by Induction Therapy",
            subtitle = sprintf("%s metrics | n = %d | All tissues combined",
                               metric_type,
                               nrow(ind_long) / n_pcs_violin),
            x = "Induction Therapy",
            y = "PC Score"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none", aspect.ratio = 1)

        if (requireNamespace("ggsignif", quietly = TRUE)) {
          for (pc_facet in levels(ind_long$PC)) {
            pc_subset <- ind_long %>% dplyr::filter(PC == pc_facet)
            tryCatch({
              signif_layers <- add_bh_corrected_comparisons(
                pc_subset, "score", "induction_label"
              )
              if (!is.null(signif_layers)) {
                for (layer in signif_layers) {
                  layer$data <- pc_subset
                  p_ind_violin <- p_ind_violin + layer
                }
              }
            }, error = function(e) NULL)
          }
        }

        path <- file.path(summary_dir, "pca_pc_violins_by_induction.pdf")
        save_plot(path, p_ind_violin,
                  width = max(10, 4 * n_pcs_violin), height = 7)
        results$figures$pc_violins_induction <- path

        # --- Individual single-PC induction plots ---
        for (pc_i in seq_len(n_pcs_violin)) {
          pc_name <- paste0("PC", pc_i)
          pc_ind_data <- ind_long %>% dplyr::filter(PC == pc_name)
          if (nrow(pc_ind_data) < 10) next

          mixed_p_ind <- tryCatch(
            compute_mixed_p(pc_ind_data, "score", "induction_label"),
            error = function(e) NA_real_
          )

          p_ind_single <- ggplot2::ggplot(pc_ind_data,
                                            ggplot2::aes(x = induction_label,
                                                         y = score,
                                                         fill = induction_label)) +
            ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
            ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                   outlier.shape = NA, alpha = 0.8) +
            ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 2) +
            ggplot2::scale_fill_manual(values = ind_color_map) +
            ggplot2::labs(
              title = sprintf("%s Score by Induction Therapy", pc_name),
              subtitle = sprintf("%s metrics | %.1f%% variance | %s | n = %d",
                                 metric_type, var_explained[pc_i],
                                 format_test_p(mixed_p_ind), nrow(pc_ind_data)),
              x = "Induction Therapy",
              y = sprintf("%s Score", pc_name)
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none", aspect.ratio = 1)

          if (requireNamespace("ggsignif", quietly = TRUE)) {
            tryCatch({
              signif_layers <- add_bh_corrected_comparisons(
                pc_ind_data, "score", "induction_label"
              )
              if (!is.null(signif_layers)) {
                for (layer in signif_layers) p_ind_single <- p_ind_single + layer
              }
            }, error = function(e) NULL)
          }

          path <- file.path(summary_dir,
                             sprintf("pca_%s_violin_induction.pdf",
                                     tolower(pc_name)))
          save_plot(path, p_ind_single, width = 7, height = 6)
          results$figures[[paste0(tolower(pc_name), "_violin_induction")]] <- path
        }

        # --- Per-tissue induction violin: faceted PC1-PC3 ---
        for (tiss in c("PBMC", "Kidney")) {
          tiss_ind_data <- ind_long %>% dplyr::filter(tissue == tiss)
          if (nrow(tiss_ind_data) < 10 ||
              length(unique(tiss_ind_data$induction_label)) < 2) next

          p_tiss_ind <- ggplot2::ggplot(tiss_ind_data,
                                          ggplot2::aes(x = induction_label,
                                                       y = score,
                                                       fill = induction_label)) +
            ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
            ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                   outlier.shape = NA, alpha = 0.8) +
            ggplot2::geom_jitter(width = 0.12, alpha = 0.4, size = 1.5) +
            ggplot2::facet_wrap(~PC, scales = "free_y", nrow = 1) +
            ggplot2::scale_fill_manual(values = ind_color_map) +
            ggplot2::labs(
              title = sprintf("PC Scores by Induction Therapy: %s", tiss),
              subtitle = sprintf("%s metrics | n = %d",
                                 metric_type,
                                 nrow(tiss_ind_data) / n_pcs_violin),
              x = "Induction Therapy",
              y = "PC Score"
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none", aspect.ratio = 1)

          if (requireNamespace("ggsignif", quietly = TRUE)) {
            tryCatch({
              signif_layers <- add_bh_corrected_comparisons(
                tiss_ind_data, "score", "induction_label"
              )
              if (!is.null(signif_layers)) {
                for (layer in signif_layers) p_tiss_ind <- p_tiss_ind + layer
              }
            }, error = function(e) NULL)
          }

          path <- file.path(summary_dir,
                             sprintf("pca_pc_violins_induction_%s.pdf",
                                     tolower(tiss)))
          save_plot(path, p_tiss_ind,
                    width = max(10, 4 * n_pcs_violin), height = 7)
          results$figures[[paste0("pc_violins_induction_", tolower(tiss))]] <- path

          # --- Single-PC per tissue × induction ---
          for (pc_i in seq_len(n_pcs_violin)) {
            pc_name <- paste0("PC", pc_i)
            pc_ti_data <- tiss_ind_data %>% dplyr::filter(PC == pc_name)
            if (nrow(pc_ti_data) < 10 ||
                length(unique(pc_ti_data$induction_label)) < 2) next

            mixed_p_ti <- tryCatch(
              compute_mixed_p(pc_ti_data, "score", "induction_label"),
              error = function(e) NA_real_
            )

            p_ti_single <- ggplot2::ggplot(pc_ti_data,
                                             ggplot2::aes(x = induction_label,
                                                          y = score,
                                                          fill = induction_label)) +
              ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
              ggplot2::geom_boxplot(width = 0.15, fill = "white",
                                     outlier.shape = NA, alpha = 0.8) +
              ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 2) +
              ggplot2::scale_fill_manual(values = ind_color_map) +
              ggplot2::labs(
                title = sprintf("%s Score by Induction: %s", pc_name, tiss),
                subtitle = sprintf("%s metrics | %.1f%% var | %s | n = %d",
                                   metric_type, var_explained[pc_i],
                                   format_test_p(mixed_p_ti), nrow(pc_ti_data)),
                x = "Induction Therapy",
                y = sprintf("%s Score", pc_name)
              ) +
              theme_tcr() +
              ggplot2::theme(legend.position = "none", aspect.ratio = 1)

            if (requireNamespace("ggsignif", quietly = TRUE)) {
              tryCatch({
                signif_layers <- add_bh_corrected_comparisons(
                  pc_ti_data, "score", "induction_label"
                )
                if (!is.null(signif_layers)) {
                  for (layer in signif_layers) p_ti_single <- p_ti_single + layer
                }
              }, error = function(e) NULL)
            }

            path <- file.path(summary_dir,
                               sprintf("pca_%s_violin_induction_%s.pdf",
                                       tolower(pc_name), tolower(tiss)))
            save_plot(path, p_ti_single, width = 7, height = 6)
            results$figures[[paste0(tolower(pc_name), "_violin_ind_",
                                     tolower(tiss))]] <- path
          }
        }

        log_message(sprintf("  Saved induction therapy PC violin plots (%d groups)",
                            length(unique(ind_scores$induction_label))))
      }
    }

    log_message("  Saved PC score violin plots with BH-corrected comparisons")
  }, error = function(e) log_warning(sprintf("PC violin plots failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14g-ii. CLINICAL PARAMETER PCA OVERLAYS — Biplots and Violins

  # ---------------------------------------------------------------------------
  # Creates biplots colored by each clinical variable and PC score violin
  # plots stratified by clinical groups. This demonstrates that PCA-captured
  # variation in corrected network metrics reflects underlying biology.
  tryCatch({
    clinical_overlay_vars <- list(
      list(col = "etiology_category", label = "Etiology", color_key = "etiology",
           type = "categorical"),
      list(col = "donor_type", label = "Donor Type", color_key = "donor_type",
           type = "categorical"),
      list(col = "prior_transplant", label = "Prior Transplant",
           color_key = "prior_transplant", type = "categorical"),
      list(col = "pre_tx_dsa", label = "Pre-Tx DSA", color_key = "pre_tx_dsa",
           type = "categorical"),
      list(col = "pra_class_i_cat", label = "PRA Class I", color_key = "pra",
           type = "categorical"),
      list(col = "pra_class_ii_cat", label = "PRA Class II", color_key = "pra",
           type = "categorical"),
      list(col = "age", label = "Age", type = "continuous"),
      list(col = "pra_class_i", label = "PRA Class I (continuous)",
           type = "continuous"),
      list(col = "pra_class_ii", label = "PRA Class II (continuous)",
           type = "continuous")
    )

    clinical_dir <- file.path(output_dir, "clinical")
    dir.create(clinical_dir, recursive = TRUE, showWarnings = FALSE)

    n_clinical_figs <- 0

    # Merge clinical columns from pca_df into scores via sample_label
    clinical_to_merge <- intersect(
      sapply(clinical_overlay_vars, `[[`, "col"),
      setdiff(names(pca_df), names(scores))
    )
    if (length(clinical_to_merge) > 0) {
      merge_df <- pca_df[, c("sample_label", clinical_to_merge), drop = FALSE]
      scores <- dplyr::left_join(scores, merge_df, by = "sample_label")
    }

    for (cov in clinical_overlay_vars) {
      if (!cov$col %in% names(scores)) next

      valid_idx <- !is.na(scores[[cov$col]])
      if (sum(valid_idx) < 10) next

      scores_valid <- scores[valid_idx, ]

      # --- Biplot colored by clinical variable ---
      if (cov$type == "categorical") {
        n_groups <- length(unique(scores_valid[[cov$col]]))
        if (n_groups < 2) next

        colors <- tryCatch(get_colors(cov$color_key, cfg), error = function(e) NULL)

        p_clin <- ggplot2::ggplot() +
          ggplot2::geom_point(
            data = scores_valid,
            ggplot2::aes(x = PC1, y = PC2, color = .data[[cov$col]]),
            size = 2.5, alpha = 0.7
          ) +
          ggplot2::geom_segment(
            data = loadings,
            ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
            arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
            color = "gray30", linewidth = 0.7, alpha = 0.7
          ) +
          ggplot2::geom_text(
            data = loadings,
            ggplot2::aes(x = PC1_scaled * 1.12, y = PC2_scaled * 1.12,
                         label = metric_clean),
            size = 2.8, color = "gray20", fontface = "bold"
          ) +
          ggplot2::labs(
            title = sprintf("PCA Biplot Colored by %s", cov$label),
            subtitle = sprintf("%s metrics | n = %d | PC1: %.1f%%, PC2: %.1f%%",
                               metric_type, nrow(scores_valid),
                               var_explained[1], var_explained[2]),
            x = sprintf("PC1 (%.1f%%)", var_explained[1]),
            y = sprintf("PC2 (%.1f%%)", var_explained[2]),
            color = cov$label
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
          ggplot2::coord_fixed()

        if (!is.null(colors)) {
          p_clin <- p_clin + ggplot2::scale_color_manual(values = colors)
        }

        # Add 68% confidence ellipses for groups with n >= 5
        ell_groups <- scores_valid %>%
          dplyr::count(.data[[cov$col]]) %>%
          dplyr::filter(n >= 5) %>%
          dplyr::pull(.data[[cov$col]])

        if (length(ell_groups) >= 2) {
          ell_data <- scores_valid %>%
            dplyr::filter(.data[[cov$col]] %in% ell_groups)
          p_clin <- p_clin +
            ggplot2::stat_ellipse(
              data = ell_data,
              ggplot2::aes(x = PC1, y = PC2, color = .data[[cov$col]]),
              level = 0.68, linewidth = 0.8, alpha = 0.6, linetype = "dashed"
            )
        }

        path <- file.path(clinical_dir, sprintf("pca_biplot_%s.pdf", cov$col))
        save_plot(path, p_clin, width = 10, height = 8)
        results$figures[[paste0("clinical_biplot_", cov$col)]] <- path
        n_clinical_figs <- n_clinical_figs + 1

      } else if (cov$type == "continuous") {
        p_clin <- ggplot2::ggplot() +
          ggplot2::geom_point(
            data = scores_valid,
            ggplot2::aes(x = PC1, y = PC2, color = .data[[cov$col]]),
            size = 2.5, alpha = 0.7
          ) +
          ggplot2::geom_segment(
            data = loadings,
            ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
            arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
            color = "gray30", linewidth = 0.7, alpha = 0.7
          ) +
          ggplot2::geom_text(
            data = loadings,
            ggplot2::aes(x = PC1_scaled * 1.12, y = PC2_scaled * 1.12,
                         label = metric_clean),
            size = 2.8, color = "gray20", fontface = "bold"
          ) +
          ggplot2::scale_color_viridis_c(option = "D", name = cov$label) +
          ggplot2::labs(
            title = sprintf("PCA Biplot Colored by %s", cov$label),
            subtitle = sprintf("%s metrics | n = %d | PC1: %.1f%%, PC2: %.1f%%",
                               metric_type, nrow(scores_valid),
                               var_explained[1], var_explained[2]),
            x = sprintf("PC1 (%.1f%%)", var_explained[1]),
            y = sprintf("PC2 (%.1f%%)", var_explained[2])
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
          ggplot2::coord_fixed()

        path <- file.path(clinical_dir, sprintf("pca_biplot_%s.pdf", cov$col))
        save_plot(path, p_clin, width = 10, height = 8)
        results$figures[[paste0("clinical_biplot_", cov$col)]] <- path
        n_clinical_figs <- n_clinical_figs + 1
      }

      # --- PC score violin plots by clinical variable (categorical only) ---
      if (cov$type == "categorical") {
        n_groups <- length(unique(scores_valid[[cov$col]]))
        if (n_groups < 2) next

        colors <- tryCatch(get_colors(cov$color_key, cfg), error = function(e) NULL)
        pc_cols <- intersect(c("PC1", "PC2", "PC3"), names(scores_valid))

        pc_long <- scores_valid %>%
          tidyr::pivot_longer(cols = dplyr::all_of(pc_cols),
                              names_to = "PC", values_to = "score")

        # Mixed-effects tests per PC
        stat_labels <- sapply(pc_cols, function(pc) {
          mixed_p_pc <- tryCatch({
            compute_mixed_p(scores_valid, pc, cov$col)
          }, error = function(e) NA_real_)
          if (!is.na(mixed_p_pc)) format_test_p(mixed_p_pc, "%.4f") else ""
        })

        # Create facet labels with p-values
        pc_labels <- setNames(
          sprintf("%s (%.1f%%) %s", pc_cols, var_explained[seq_along(pc_cols)],
                  stat_labels),
          pc_cols
        )

        p_viol <- ggplot2::ggplot(pc_long,
                                  ggplot2::aes(x = .data[[cov$col]], y = score,
                                               fill = .data[[cov$col]])) +
          ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8,
                                outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
          ggplot2::facet_wrap(~ PC, scales = "free_y",
                              labeller = ggplot2::as_labeller(pc_labels)) +
          ggplot2::labs(
            title = sprintf("PC Scores by %s", cov$label),
            subtitle = sprintf("n = %d | %s metrics", nrow(scores_valid), metric_type),
            x = cov$label,
            y = "PC Score"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        if (!is.null(colors)) {
          p_viol <- p_viol + ggplot2::scale_fill_manual(values = colors)
        }

        if (n_groups > 3) {
          p_viol <- p_viol + ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
          )
        }

        path <- file.path(clinical_dir, sprintf("pc_violins_%s.pdf", cov$col))
        save_plot(path, p_viol, width = max(10, n_groups * 2.5),
                  height = 6)
        results$figures[[paste0("clinical_violins_", cov$col)]] <- path
        n_clinical_figs <- n_clinical_figs + 1
      }
    }

    log_message(sprintf("  Generated %d clinical parameter PCA overlay figures",
                        n_clinical_figs))
  }, error = function(e) log_warning(sprintf("Clinical PCA overlays failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14g-iii. INTERPRETIVE LOADING ANNOTATION — Metric category coloring
  # ---------------------------------------------------------------------------
  # Color loadings by biological metric category to help interpret what each
  # PC captures biologically (topology vs clustering vs DRTC vs community).
  tryCatch({
    # Map metrics to biological categories
    metric_categories <- dplyr::case_when(
      grepl("modularity|n_communities|max_kcore|mean_kcore|frac_in_max_core",
            loadings$metric) ~ "Community Structure",
      grepl("density|mean_degree|n_nodes|n_edges|log_n", loadings$metric) ~ "Network Topology",
      grepl("clust|clustering", loadings$metric) ~ "Clustering",
      grepl("degree_entropy|degree_cv|sd_degree|degree_variance",
            loadings$metric) ~ "Degree Distribution",
      grepl("DRTC|drtc|mix_drtc", loadings$metric) ~ "Donor-Reactive T Cells",
      grepl("strength|edge_weight", loadings$metric) ~ "Edge Weights",
      grepl("path_length|diameter", loadings$metric) ~ "Path/Distance",
      grepl("betweenness|constraint", loadings$metric) ~ "Centrality",
      grepl("turnover|retention|jaccard", loadings$metric) ~ "Temporal Dynamics",
      TRUE ~ "Other"
    )
    loadings$category <- metric_categories

    category_colors <- c(
      "Community Structure" = "#D55E00",
      "Network Topology" = "#0072B2",
      "Clustering" = "#009E73",
      "Degree Distribution" = "#E69F00",
      "Donor-Reactive T Cells" = "#CC79A7",
      "Edge Weights" = "#56B4E9",
      "Path/Distance" = "#F0E442",
      "Centrality" = "#999999",
      "Temporal Dynamics" = "#000000",
      "Other" = "#AAAAAA"
    )

    # PC1 loadings colored by category
    load_pc1 <- loadings %>%
      dplyr::arrange(dplyr::desc(abs(PC1))) %>%
      dplyr::mutate(metric_clean = factor(metric_clean,
                                           levels = metric_clean[order(abs(PC1))]))

    p_cat_load <- ggplot2::ggplot(load_pc1,
                                  ggplot2::aes(x = metric_clean, y = PC1,
                                               fill = category)) +
      ggplot2::geom_col(alpha = 0.85) +
      ggplot2::coord_flip() +
      ggplot2::scale_fill_manual(values = category_colors, name = "Metric Category") +
      ggplot2::labs(
        title = "PC1 Loadings by Metric Category",
        subtitle = sprintf("PC1 explains %.1f%% of variance | %s metrics",
                           var_explained[1], metric_type),
        x = "Network Metric",
        y = "PC1 Loading"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "right")

    path <- file.path(summary_dir, "pca_loadings_by_category.pdf")
    save_plot(path, p_cat_load, width = 12, height = max(6, 0.4 * nrow(loadings)))
    results$figures$loadings_by_category <- path

    # Stacked contribution: which categories drive each PC
    pc_cat_contrib <- loadings %>%
      dplyr::select(metric, category, PC1, PC2) %>%
      tidyr::pivot_longer(cols = c(PC1, PC2), names_to = "PC",
                          values_to = "loading") %>%
      dplyr::group_by(PC, category) %>%
      dplyr::summarise(
        abs_contribution = sum(loading^2),
        .groups = "drop"
      ) %>%
      dplyr::group_by(PC) %>%
      dplyr::mutate(pct_contribution = abs_contribution / sum(abs_contribution) * 100) %>%
      dplyr::ungroup()

    p_cat_stack <- ggplot2::ggplot(pc_cat_contrib,
                                   ggplot2::aes(x = PC, y = pct_contribution,
                                                fill = category)) +
      ggplot2::geom_col(alpha = 0.85, position = "stack") +
      ggplot2::scale_fill_manual(values = category_colors, name = "Metric Category") +
      ggplot2::labs(
        title = "PC Composition by Metric Category",
        subtitle = "Proportion of variance explained by each biological domain",
        x = "Principal Component",
        y = "Contribution (%)"
      ) +
      theme_tcr()

    path <- file.path(summary_dir, "pca_category_composition.pdf")
    save_plot(path, p_cat_stack, width = 8, height = 6)
    results$figures$category_composition <- path
    log_message("  Saved interpretive loading annotation figures")
  }, error = function(e) log_warning(sprintf("Loading annotation failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14g-iv. MAJOR CLINICAL DRIVER ANALYSIS
  # ---------------------------------------------------------------------------
  # Quantify which clinical variables are the dominant contributors to the
  # PCA variation using PERMANOVA R2 decomposition and variable importance.
  #
  # CACHING: The combined marginal PERMANOVA is cached alongside the
  # univariate PERMANOVA using the same data fingerprint.
  tryCatch({
    driver_results <- list()

    # a) Combined PERMANOVA with all available clinical variables
    #    Uses marginal (Type III-like) decomposition so each variable's R2
    #    is adjusted for all others.  9999 permutations for stable p-values.
    #    BH correction applied across all variables tested.
    if (requireNamespace("vegan", quietly = TRUE)) {
      # Recompute distance matrix (may not be in scope from earlier tryCatch)
      dist_mat <- dist(pca_matrix_scaled, method = "euclidean")

      # Exhaustive list of clinical variables available in SupplementalTable2
      driver_vars <- list(
        list(col = "outcome",           label = "Outcome",          type = "categorical"),
        list(col = "tissue",            label = "Tissue",           type = "categorical"),
        list(col = "etiology_category", label = "Etiology",         type = "categorical"),
        list(col = "donor_type",        label = "Living Donor",     type = "categorical"),
        list(col = "prior_transplant",  label = "Prior Transplant", type = "categorical"),
        list(col = "pre_tx_dsa",        label = "Pre-Tx DSA",       type = "categorical"),
        list(col = "pra_class_i_cat",   label = "PRA Class I",      type = "categorical"),
        list(col = "pra_class_ii_cat",  label = "PRA Class II",     type = "categorical"),
        list(col = "race",              label = "Race",             type = "categorical"),
        list(col = "hla_mismatch_cat",  label = "HLA Mismatch",    type = "categorical"),
        list(col = "induction",         label = "Induction",        type = "categorical"),
        list(col = "age",               label = "Age",              type = "continuous")
      )

      # Build predictor dataframe — handle NAs per-variable rather than
      # requiring all(valid) which silently drops variables with any NA.
      # Strategy: identify rows complete across ALL candidate variables,
      # then run the combined model on that complete subset.
      pred_combined <- data.frame(row.names = seq_len(nrow(pca_df)))
      valid_driver_labels <- c()
      per_var_valid <- rep(TRUE, nrow(pca_df))

      for (dv in driver_vars) {
        if (dv$col %in% names(pca_df)) {
          vals <- pca_df[[dv$col]]
          valid <- !is.na(vals) & vals != ""
          n_groups <- length(unique(vals[valid]))
          # Require >=2 groups and >=90% non-missing (don't include nearly-empty variables)
          if (sum(valid) >= 0.90 * nrow(pca_df) && n_groups >= 2) {
            pred_combined[[dv$label]] <- vals
            valid_driver_labels <- c(valid_driver_labels, dv$label)
            per_var_valid <- per_var_valid & valid
          } else if (n_groups >= 2) {
            log_message(sprintf("    PERMANOVA: skipping %s (%.0f%% complete, %d groups)",
                                dv$label, 100 * mean(valid), n_groups))
          }
        }
      }

      # Restrict to complete cases across all included variables
      complete_idx <- per_var_valid
      n_complete <- sum(complete_idx)
      log_message(sprintf("    PERMANOVA: %d/%d samples complete for %d variables",
                          n_complete, nrow(pca_df), length(valid_driver_labels)))

      if (length(valid_driver_labels) >= 2 && n_complete >= 30) {

        # --- Check for cached combined PERMANOVA results ---
        driver_cache_path <- file.path(summary_dir, "permanova_driver_cache.rds")
        driver_cached <- FALSE
        if (exists("permanova_fingerprint") && file.exists(driver_cache_path)) {
          cached_drv <- tryCatch(readRDS(driver_cache_path), error = function(e) NULL)
          if (!is.null(cached_drv) && !is.null(cached_drv$driver_results) &&
              !is.null(cached_drv$fingerprint)) {
            fp <- cached_drv$fingerprint
            fp_match <- identical(fp$n_rows, permanova_fingerprint$n_rows) &&
              identical(fp$n_cols, permanova_fingerprint$n_cols) &&
              identical(fp$col_names, permanova_fingerprint$col_names) &&
              identical(fp$sample_ids, permanova_fingerprint$sample_ids) &&
              identical(fp$clinical_cols, permanova_fingerprint$clinical_cols) &&
              isTRUE(all(abs(fp$col_sums - permanova_fingerprint$col_sums) < 1e-4)) &&
              identical(sort(cached_drv$valid_driver_labels), sort(valid_driver_labels)) &&
              identical(cached_drv$n_complete, n_complete)

            if (fp_match) {
              driver_cached <- TRUE
              driver_results <- cached_drv$driver_results
              log_message(sprintf(
                "  Reusing cached combined PERMANOVA driver results (%d variables, %d samples)",
                length(driver_results), n_complete
              ))
            } else {
              log_message("  Cached driver PERMANOVA found but data differs — re-running")
            }
          }
        }

        if (!driver_cached) {
        dist_mat_complete <- dist(pca_matrix_scaled[complete_idx, ], method = "euclidean")
        pred_complete <- pred_combined[complete_idx, , drop = FALSE]

        # Run combined PERMANOVA (marginal = Type III-like, 9999 permutations)
        formula_str <- paste("dist_mat_complete ~",
                             paste(paste0("`", valid_driver_labels, "`"),
                                   collapse = " + "))
        perm_combined <- vegan::adonis2(as.formula(formula_str),
                                         data = pred_complete,
                                         permutations = 9999, by = "margin")

        # Extract per-variable R2
        n_terms <- length(valid_driver_labels)
        raw_p_values <- numeric(n_terms)
        for (i in seq_len(n_terms)) {
          raw_p_values[i] <- perm_combined$`Pr(>F)`[i]
          driver_results[[valid_driver_labels[i]]] <- list(
            R2 = perm_combined$R2[i],
            F_stat = perm_combined$F[i],
            p_value = perm_combined$`Pr(>F)`[i]
          )
        }

        # BH correction across all variables tested
        p_adj <- p.adjust(raw_p_values, method = "BH")
        for (i in seq_len(n_terms)) {
          driver_results[[valid_driver_labels[i]]]$p_adj <- p_adj[i]
        }

        # Save combined driver PERMANOVA cache
        if (exists("permanova_fingerprint")) {
          saveRDS(list(fingerprint = permanova_fingerprint,
                       driver_results = driver_results,
                       valid_driver_labels = valid_driver_labels,
                       n_complete = n_complete),
                  driver_cache_path)
          log_message(sprintf("  Combined PERMANOVA computed and cached (%d variables)",
                              length(driver_results)))
        }
        } # end if (!driver_cached)

        # Create driver comparison bar chart
        driver_df <- purrr::map_dfr(names(driver_results), function(nm) {
          r <- driver_results[[nm]]
          tibble::tibble(Variable = nm, R2 = r$R2, F_stat = r$F_stat,
                         p_value = r$p_value, p_adj = r$p_adj)
        }) %>%
          dplyr::mutate(
            sig_label = dplyr::case_when(
              p_adj < 0.001 ~ "***",
              p_adj < 0.01  ~ "**",
              p_adj < 0.05  ~ "*",
              p_adj < 0.1   ~ "\u2020",
              TRUE ~ "ns"
            ),
            Variable = factor(Variable, levels = Variable[order(R2)])
          )

        p_driver <- ggplot2::ggplot(driver_df,
                                    ggplot2::aes(x = R2 * 100, y = Variable)) +
          ggplot2::geom_col(ggplot2::aes(fill = p_adj < 0.05),
                            alpha = 0.85, width = 0.6) +
          ggplot2::geom_text(ggplot2::aes(
            label = sprintf("R\u00B2=%.1f%%, p=%s, q=%s %s",
                            R2 * 100,
                            ifelse(p_value < 0.001, "<0.001",
                                   sprintf("%.3f", p_value)),
                            ifelse(p_adj < 0.001, "<0.001",
                                   sprintf("%.3f", p_adj)),
                            sig_label)
          ), hjust = -0.05, size = 3.0) +
          ggplot2::scale_fill_manual(
            values = c("TRUE" = "#0072B2", "FALSE" = "#999999"),
            labels = c("TRUE" = "q < 0.05", "FALSE" = "Not sig."),
            name = "Significance (BH-adjusted)"
          ) +
          ggplot2::scale_x_continuous(
            limits = c(0, max(driver_df$R2 * 100) * 3.5),
            expand = c(0, 0)
          ) +
          ggplot2::labs(
            title = "Clinical Drivers of Network Topology Variation",
            subtitle = sprintf("Combined PERMANOVA (marginal R\u00B2, 9999 permutations) | %s metrics | n = %d",
                               metric_type, n_complete),
            x = expression("Marginal Variance Explained (R"^2*" %)"),
            y = "Clinical Variable"
          ) +
          theme_tcr()

        path <- file.path(summary_dir, "pca_clinical_driver_permanova.pdf")
        save_plot(path, p_driver, width = 11,
                  height = max(5, length(valid_driver_labels) * 0.8))
        results$figures$clinical_driver_permanova <- path

        # Save full PERMANOVA results CSV (raw + adjusted p-values)
        write.csv(driver_df %>% dplyr::select(Variable, R2, F_stat, p_value, p_adj, sig_label),
                  file.path(summary_dir, "pca_clinical_driver_permanova_results.csv"),
                  row.names = FALSE)

        log_message(sprintf("  PERMANOVA (9999 perms, BH-adjusted): %s",
                            paste(sprintf("%s R\u00B2=%.1f%% q=%.3f",
                                          driver_df$Variable, driver_df$R2 * 100,
                                          driver_df$p_adj), collapse = " | ")))
      }
    }

    # b) Variable importance for PC scores using linear models
    # (more accessible than RF, no extra dependencies)
    importance_results <- list()
    pc_cols_vi <- intersect(paste0("PC", 1:min(5, ncol(pca_result$rotation))),
                            names(scores))

    for (pc in pc_cols_vi) {
      vi_df <- data.frame(score = scores[[pc]])

      # Add clinical variables
      vi_predictors <- c()
      for (dv in driver_vars) {
        if (dv$col %in% names(pca_df)) {
          vals <- pca_df[[dv$col]]
          if (!all(is.na(vals)) && length(unique(na.omit(vals))) >= 2) {
            vi_df[[dv$label]] <- vals
            vi_predictors <- c(vi_predictors, dv$label)
          }
        }
      }

      if (length(vi_predictors) >= 2) {
        # Individual R2 for each predictor
        for (pred in vi_predictors) {
          valid <- !is.na(vi_df[[pred]]) & vi_df[[pred]] != ""
          if (sum(valid) < 10) next
          tryCatch({
            fml <- as.formula(sprintf("score ~ `%s`", pred))
            fit <- lm(fml, data = vi_df[valid, ])
            r2 <- summary(fit)$r.squared
            f_stat <- summary(fit)$fstatistic
            p_val <- if (!is.null(f_stat)) {
              pf(f_stat[1], f_stat[2], f_stat[3], lower.tail = FALSE)
            } else NA

            importance_results[[length(importance_results) + 1]] <- data.frame(
              PC = pc,
              Variable = pred,
              R2 = r2,
              p_value = p_val,
              stringsAsFactors = FALSE
            )
          }, error = function(e) NULL)
        }
      }
    }

    if (length(importance_results) > 0) {
      vi_summary <- dplyr::bind_rows(importance_results) %>%
        dplyr::mutate(
          sig_label = dplyr::case_when(
            p_value < 0.001 ~ "***",
            p_value < 0.01  ~ "**",
            p_value < 0.05  ~ "*",
            TRUE ~ "ns"
          )
        )

      # Variable importance plot
      vi_wide <- vi_summary %>%
        dplyr::select(PC, Variable, R2) %>%
        tidyr::pivot_wider(names_from = PC, values_from = R2, values_fill = 0)
      pc_num_cols <- grep("^PC[0-9]+$", names(vi_wide), value = TRUE)
      vi_wide$total <- rowSums(vi_wide[, pc_num_cols, drop = FALSE])
      vi_wide <- vi_wide %>% dplyr::arrange(dplyr::desc(total))

      vi_long <- vi_summary %>%
        dplyr::mutate(Variable = factor(Variable, levels = vi_wide$Variable))

      pc_colors <- c("PC1" = "#0072B2", "PC2" = "#D55E00", "PC3" = "#009E73",
                     "PC4" = "#CC79A7", "PC5" = "#E69F00")

      p_vi <- ggplot2::ggplot(vi_long,
                              ggplot2::aes(x = R2 * 100, y = Variable,
                                           fill = PC)) +
        ggplot2::geom_col(position = "dodge", alpha = 0.85, width = 0.7) +
        ggplot2::geom_text(ggplot2::aes(
          label = sprintf("%.1f%% %s", R2 * 100, sig_label)
        ), position = ggplot2::position_dodge(width = 0.7),
        hjust = -0.1, size = 2.8) +
        ggplot2::scale_fill_manual(
          values = pc_colors[pc_cols_vi],
          name = "Principal Component"
        ) +
        ggplot2::scale_x_continuous(
          limits = c(0, max(vi_long$R2 * 100) * 2),
          expand = c(0, 0)
        ) +
        ggplot2::labs(
          title = "Clinical Variable Importance for PC Scores",
          subtitle = sprintf("Individual linear model R\u00B2 | %s metrics | n = %d",
                             metric_type, nrow(scores)),
          x = expression("Variance Explained (R"^2*" %)"),
          y = "Clinical Variable"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(summary_dir, "pca_clinical_driver_importance.pdf")
      save_plot(path, p_vi, width = 10,
                height = max(5, length(unique(vi_long$Variable)) * 0.8))
      results$figures$clinical_driver_importance <- path

      # Save consolidated driver summary CSV
      driver_csv <- vi_summary
      if (length(driver_results) > 0) {
        perm_summary <- purrr::map_dfr(names(driver_results), function(nm) {
          r <- driver_results[[nm]]
          tibble::tibble(Variable = nm, PERMANOVA_R2 = r$R2,
                         PERMANOVA_p = r$p_value)
        })
        driver_csv <- driver_csv %>%
          dplyr::left_join(perm_summary, by = "Variable")
      }
      write.csv(driver_csv,
                file.path(summary_dir, "pca_clinical_drivers.csv"),
                row.names = FALSE)
      log_message("  Saved clinical driver importance analysis")
    }
  }, error = function(e) log_warning(sprintf("Clinical driver analysis failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14g-v. PER-PC PERMANOVA AND GRANULAR DRIVER DECOMPOSITION
  # ---------------------------------------------------------------------------
  # Tests which clinical variables drive variation along each individual PC,
  # using per-PC univariate distance PERMANOVA + KW tests + effect sizes.
  # This provides the granularity to say "Tissue drives PC1 but not PC2;
  # Etiology drives PC3" etc.
  tryCatch({
    if (requireNamespace("vegan", quietly = TRUE)) {
      n_pcs_decomp <- min(5, ncol(pca_result$rotation))
      pc_decomp_vars <- list(
        list(col = "outcome",           label = "Outcome",          type = "categorical"),
        list(col = "tissue",            label = "Tissue",           type = "categorical"),
        list(col = "etiology_category", label = "Etiology",         type = "categorical"),
        list(col = "donor_type",        label = "Living Donor",     type = "categorical"),
        list(col = "prior_transplant",  label = "Prior Transplant", type = "categorical"),
        list(col = "pre_tx_dsa",        label = "Pre-Tx DSA",       type = "categorical"),
        list(col = "pra_class_i_cat",   label = "PRA Class I",      type = "categorical"),
        list(col = "pra_class_ii_cat",  label = "PRA Class II",     type = "categorical"),
        list(col = "race",              label = "Race",             type = "categorical"),
        list(col = "hla_mismatch_cat",  label = "HLA Mismatch",    type = "categorical"),
        list(col = "induction",         label = "Induction",        type = "categorical"),
        list(col = "age",               label = "Age",              type = "continuous")
      )

      decomp_records <- list()

      # --- Check for cached per-PC decomposition results ---
      perpc_cache_path <- file.path(summary_dir, "permanova_perpc_cache.rds")
      perpc_cached <- FALSE
      if (exists("permanova_fingerprint") && file.exists(perpc_cache_path)) {
        cached_perpc <- tryCatch(readRDS(perpc_cache_path), error = function(e) NULL)
        if (!is.null(cached_perpc) && !is.null(cached_perpc$decomp_records) &&
            !is.null(cached_perpc$fingerprint)) {
          fp <- cached_perpc$fingerprint
          fp_match <- identical(fp$n_rows, permanova_fingerprint$n_rows) &&
            identical(fp$n_cols, permanova_fingerprint$n_cols) &&
            identical(fp$col_names, permanova_fingerprint$col_names) &&
            identical(fp$sample_ids, permanova_fingerprint$sample_ids) &&
            identical(fp$clinical_cols, permanova_fingerprint$clinical_cols) &&
            isTRUE(all(abs(fp$col_sums - permanova_fingerprint$col_sums) < 1e-4)) &&
            identical(cached_perpc$n_pcs, n_pcs_decomp)

          if (fp_match) {
            perpc_cached <- TRUE
            decomp_records <- cached_perpc$decomp_records
            log_message(sprintf(
              "  Reusing cached per-PC PERMANOVA decomposition (%d records, %d PCs)",
              length(decomp_records), n_pcs_decomp
            ))
          } else {
            log_message("  Cached per-PC PERMANOVA found but data differs — re-running")
          }
        }
      }

      if (!perpc_cached) {
      for (pc_i in seq_len(n_pcs_decomp)) {
        pc_name <- paste0("PC", pc_i)
        if (!pc_name %in% names(scores)) next
        pc_scores <- scores[[pc_name]]

        for (dv in pc_decomp_vars) {
          if (!dv$col %in% names(pca_df)) next
          vals <- pca_df[[dv$col]]
          valid <- !is.na(vals) & !is.na(pc_scores) & vals != ""
          if (sum(valid) < 10) next
          n_groups <- length(unique(vals[valid]))
          if (dv$type == "categorical" && n_groups < 2) next

          # Per-PC PERMANOVA (Euclidean distance on 1D PC scores)
          perm_r2 <- NA_real_; perm_p <- NA_real_
          tryCatch({
            pc_dist <- dist(matrix(pc_scores[valid], ncol = 1))
            pred_df <- data.frame(var = vals[valid])
            perm_res <- vegan::adonis2(pc_dist ~ var, data = pred_df,
                                        permutations = 9999)
            perm_r2 <- perm_res$R2[1]
            perm_p <- perm_res$`Pr(>F)`[1]
          }, error = function(e) NULL)

          # Mixed-effects test (categorical) or Spearman (continuous)
          stat_p <- NA_real_; effect_size <- NA_real_; test_used <- "none"
          tryCatch({
            if (dv$type == "categorical") {
              # Build temp df with PC score and clinical var for mixed model
              temp_df <- scores[valid, , drop = FALSE]
              temp_df$pc_score <- pc_scores[valid]
              temp_df[[dv$col]] <- vals[valid]
              stat_p <- compute_mixed_p(temp_df, "pc_score", dv$col)
              # Epsilon-squared effect size (descriptive, from KW)
              n <- sum(valid)
              kw <- kruskal.test(pc_scores[valid] ~ factor(vals[valid]))
              effect_size <- (kw$statistic - n_groups + 1) / (n - n_groups)
              effect_size <- max(0, effect_size)
              test_used <- ifelse(n_groups == 2, "Mixed (2-group)", "Mixed (>2-group)")
            } else {
              cor_res <- cor.test(pc_scores[valid], as.numeric(vals[valid]),
                                 method = "spearman")
              stat_p <- cor_res$p.value
              effect_size <- abs(cor_res$estimate)^2
              test_used <- "Spearman"
            }
          }, error = function(e) NULL)

          decomp_records[[length(decomp_records) + 1]] <- data.frame(
            PC = pc_name,
            Variable = dv$label,
            var_explained_pct = var_explained[pc_i],
            PERMANOVA_R2 = perm_r2,
            PERMANOVA_p = perm_p,
            test = test_used,
            test_p = stat_p,
            effect_size = effect_size,
            n = sum(valid),
            stringsAsFactors = FALSE
          )
        }
      }

      # Save per-PC PERMANOVA cache
      if (exists("permanova_fingerprint")) {
        saveRDS(list(fingerprint = permanova_fingerprint,
                     decomp_records = decomp_records,
                     n_pcs = n_pcs_decomp),
                perpc_cache_path)
        log_message(sprintf("  Per-PC PERMANOVA computed and cached (%d records)",
                            length(decomp_records)))
      }
      } # end if (!perpc_cached)

      if (length(decomp_records) > 0) {
        decomp_df <- dplyr::bind_rows(decomp_records) %>%
          dplyr::mutate(
            PERMANOVA_p_adj = p.adjust(PERMANOVA_p, method = "BH"),
            test_p_adj = p.adjust(test_p, method = "BH"),
            sig_label = dplyr::case_when(
              PERMANOVA_p_adj < 0.001 ~ "***",
              PERMANOVA_p_adj < 0.01  ~ "**",
              PERMANOVA_p_adj < 0.05  ~ "*",
              TRUE ~ ""
            ),
            PC_label = sprintf("%s (%.1f%%)", PC, var_explained_pct)
          )

        # Per-PC driver heatmap: R2 values with significance stars
        decomp_df$PC_label <- factor(decomp_df$PC_label,
          levels = unique(decomp_df$PC_label[order(
            as.integer(gsub("PC", "", decomp_df$PC)))]))

        p_decomp <- ggplot2::ggplot(decomp_df,
                                    ggplot2::aes(x = PC_label,
                                                 y = Variable,
                                                 fill = PERMANOVA_R2 * 100)) +
          ggplot2::geom_tile(color = "white", linewidth = 0.8) +
          ggplot2::geom_text(ggplot2::aes(
            label = sprintf("%.1f%%\n%s", PERMANOVA_R2 * 100, sig_label)
          ), size = 3, color = "black") +
          ggplot2::scale_fill_viridis_c(
            option = "D", name = expression("R"^2 * " (%)"),
            limits = c(0, NA)
          ) +
          ggplot2::labs(
            title = "Per-PC Clinical Driver Decomposition",
            subtitle = sprintf("PERMANOVA R\u00B2 per variable per PC | %s metrics | n = %d | BH-adjusted",
                               metric_type, nrow(scores)),
            x = "Principal Component (% variance)",
            y = "Clinical Variable"
          ) +
          theme_tcr() +
          ggplot2::theme(
            axis.text.x = ggplot2::element_text(size = 10),
            axis.text.y = ggplot2::element_text(size = 10)
          )

        path <- file.path(summary_dir, "pca_per_pc_driver_decomposition.pdf")
        save_plot(path, p_decomp,
                  width = max(7, n_pcs_decomp * 1.8),
                  height = max(5, length(unique(decomp_df$Variable)) * 0.7))
        results$figures$per_pc_decomposition <- path

        # Weighted importance: sum(R2 * variance_explained) per variable
        weighted_imp <- decomp_df %>%
          dplyr::group_by(Variable) %>%
          dplyr::summarise(
            weighted_R2 = sum(PERMANOVA_R2 * var_explained_pct / 100, na.rm = TRUE),
            max_single_PC_R2 = max(PERMANOVA_R2, na.rm = TRUE),
            best_PC = PC[which.max(PERMANOVA_R2)],
            n_sig_PCs = sum(PERMANOVA_p_adj < 0.05, na.rm = TRUE),
            .groups = "drop"
          ) %>%
          dplyr::arrange(dplyr::desc(weighted_R2))

        p_weighted <- ggplot2::ggplot(weighted_imp,
                                      ggplot2::aes(x = weighted_R2 * 100,
                                                   y = reorder(Variable, weighted_R2))) +
          ggplot2::geom_col(ggplot2::aes(fill = n_sig_PCs > 0),
                            alpha = 0.85, width = 0.6) +
          ggplot2::geom_text(ggplot2::aes(
            label = sprintf("%.1f%% (top: %s)", weighted_R2 * 100, best_PC)
          ), hjust = -0.05, size = 3.2) +
          ggplot2::scale_fill_manual(
            values = c("TRUE" = "#0072B2", "FALSE" = "#999999"),
            labels = c("TRUE" = "Sig. in \u22651 PC", "FALSE" = "Not sig."),
            name = "Significance"
          ) +
          ggplot2::scale_x_continuous(
            limits = c(0, max(weighted_imp$weighted_R2 * 100) * 2.5),
            expand = c(0, 0)
          ) +
          ggplot2::labs(
            title = "Variance-Weighted Clinical Variable Importance",
            subtitle = sprintf("Sum(R\u00B2 x PC%% variance) | %s metrics | PCs 1-%d",
                               metric_type, n_pcs_decomp),
            x = expression("Weighted Variance Explained (%)"),
            y = "Clinical Variable"
          ) +
          theme_tcr()

        path <- file.path(summary_dir, "pca_weighted_clinical_importance.pdf")
        save_plot(path, p_weighted, width = 10,
                  height = max(4, nrow(weighted_imp) * 0.7))
        results$figures$weighted_importance <- path

        # Save decomposition CSV
        write.csv(decomp_df %>% dplyr::select(PC, Variable, var_explained_pct,
                                               PERMANOVA_R2, PERMANOVA_p,
                                               PERMANOVA_p_adj, test, test_p,
                                               test_p_adj, effect_size, n),
                  file.path(summary_dir, "pca_per_pc_decomposition.csv"),
                  row.names = FALSE)

        # Per-PC loading × clinical variable correlation
        # Which loadings (metrics) correlate with which clinical variables?
        loading_clinical_records <- list()
        loadings_mat <- pca_result$rotation[, seq_len(n_pcs_decomp), drop = FALSE]

        for (pc_i in seq_len(n_pcs_decomp)) {
          pc_name <- paste0("PC", pc_i)
          pc_loadings <- loadings_mat[, pc_i]
          top_loaders <- names(sort(abs(pc_loadings), decreasing = TRUE))[1:min(5, length(pc_loadings))]

          for (metric_name in top_loaders) {
            if (!metric_name %in% names(pca_df)) next
            metric_vals <- pca_df[[metric_name]]

            for (dv in pc_decomp_vars) {
              if (!dv$col %in% names(pca_df)) next
              clin_vals <- pca_df[[dv$col]]
              valid <- !is.na(metric_vals) & !is.na(clin_vals) & clin_vals != ""
              if (sum(valid) < 10) next

              tryCatch({
                if (dv$type == "categorical") {
                  n_grp <- length(unique(clin_vals[valid]))
                  if (n_grp < 2) next
                  mixed_p_lc <- compute_mixed_p(pca_df[valid, , drop = FALSE],
                                                metric_name, dv$col)
                  loading_clinical_records[[length(loading_clinical_records) + 1]] <-
                    data.frame(PC = pc_name, metric = metric_name,
                               loading = pc_loadings[metric_name],
                               clinical_var = dv$label, p_value = mixed_p_lc,
                               test = "Mixed", stringsAsFactors = FALSE)
                } else {
                  cor_res <- cor.test(metric_vals[valid], as.numeric(clin_vals[valid]),
                                     method = "spearman")
                  loading_clinical_records[[length(loading_clinical_records) + 1]] <-
                    data.frame(PC = pc_name, metric = metric_name,
                               loading = pc_loadings[metric_name],
                               clinical_var = dv$label, p_value = cor_res$p.value,
                               test = "Spearman", stringsAsFactors = FALSE)
                }
              }, error = function(e) NULL)
            }
          }
        }

        if (length(loading_clinical_records) > 0) {
          lcr_df <- dplyr::bind_rows(loading_clinical_records) %>%
            dplyr::mutate(
              p_adj = p.adjust(p_value, method = "BH"),
              neg_log10_p = -log10(pmax(p_adj, 1e-20)),
              metric_clean = gsub("_resid$", "", metric),
              metric_clean = gsub("_", " ", tools::toTitleCase(metric_clean)),
              sig_star = dplyr::case_when(
                p_adj < 0.001 ~ "***",
                p_adj < 0.01  ~ "**",
                p_adj < 0.05  ~ "*",
                TRUE ~ ""
              )
            )

          # Top-loading metrics vs clinical variables heatmap (faceted by PC)
          p_lc <- ggplot2::ggplot(lcr_df,
                                  ggplot2::aes(x = clinical_var, y = metric_clean,
                                               fill = neg_log10_p)) +
            ggplot2::geom_tile(color = "white", linewidth = 0.5) +
            ggplot2::geom_text(ggplot2::aes(label = sig_star),
                               size = 3.5, color = "black") +
            ggplot2::facet_wrap(~PC, nrow = 1) +
            ggplot2::scale_fill_viridis_c(
              option = "D", name = expression("-log"[10]*"(p"[adj]*")")
            ) +
            ggplot2::labs(
              title = "Top Loading Metrics vs Clinical Variables (per PC)",
              subtitle = "BH-adjusted | Top 5 loadings per PC vs all clinical variables",
              x = "Clinical Variable", y = "Network Metric"
            ) +
            theme_tcr() +
            ggplot2::theme(
              axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
              strip.text = ggplot2::element_text(face = "bold")
            )

          path <- file.path(summary_dir, "pca_loading_clinical_associations.pdf")
          save_plot(path, p_lc,
                    width = max(12, n_pcs_decomp * 3),
                    height = max(6, length(unique(lcr_df$metric_clean)) * 0.5))
          results$figures$loading_clinical_assoc <- path

          write.csv(lcr_df %>% dplyr::select(PC, metric, loading, clinical_var,
                                              p_value, p_adj, test, sig_star),
                    file.path(summary_dir, "pca_loading_clinical_associations.csv"),
                    row.names = FALSE)
        }

        log_message(sprintf("  Saved per-PC driver decomposition (%d PCs x %d variables)",
                            n_pcs_decomp, length(unique(decomp_df$Variable))))
      }
    }
  }, error = function(e) log_warning(sprintf("Per-PC decomposition failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14g-vi. METRIC-LEVEL CLINICAL DRIVER SPECIFICITY
  # ---------------------------------------------------------------------------
  # For each residualized metric, test which clinical factors significantly
  # explain variation using individual univariate PERMANOVA on the metric
  # distance matrix.  This directly answers: "Is modularity_resid driven by
  # etiology, outcome, or PRA sensitization?" — without PCA indirection.
  #
  # Produces:
  #   1. Heatmap of eta² (effect size) for metric × clinical factor
  #   2. Specificity classification: each metric assigned to its dominant driver
  #   3. CSV with full results
  tryCatch({
    if (requireNamespace("vegan", quietly = TRUE)) {

      # Use the same driver_vars as the combined PERMANOVA (defined above)
      specificity_vars <- list(
        list(col = "outcome",           label = "Outcome",          type = "categorical"),
        list(col = "tissue",            label = "Tissue",           type = "categorical"),
        list(col = "etiology_category", label = "Etiology",         type = "categorical"),
        list(col = "donor_type",        label = "Living Donor",     type = "categorical"),
        list(col = "prior_transplant",  label = "Prior Transplant", type = "categorical"),
        list(col = "pre_tx_dsa",        label = "Pre-Tx DSA",       type = "categorical"),
        list(col = "pra_class_i_cat",   label = "PRA Class I",      type = "categorical"),
        list(col = "pra_class_ii_cat",  label = "PRA Class II",     type = "categorical"),
        list(col = "race",              label = "Race",             type = "categorical"),
        list(col = "hla_mismatch_cat",  label = "HLA Mismatch",    type = "categorical"),
        list(col = "induction",         label = "Induction",        type = "categorical"),
        list(col = "age",               label = "Age",              type = "continuous")
      )

      # Filter to variables actually available in pca_df with >=2 groups
      valid_spec_vars <- list()
      for (sv in specificity_vars) {
        if (sv$col %in% names(pca_df)) {
          vals <- pca_df[[sv$col]]
          valid <- !is.na(vals) & vals != ""
          if (sum(valid) >= 10 && length(unique(vals[valid])) >= 2) {
            valid_spec_vars[[length(valid_spec_vars) + 1]] <- sv
          }
        }
      }

      # Identify residualized metrics used in PCA
      resid_in_pca <- pca_metrics_used

      if (length(valid_spec_vars) >= 2 && length(resid_in_pca) >= 3) {

        spec_records <- list()

        # --- Check for cached per-metric specificity results ---
        metric_spec_cache_path <- file.path(summary_dir, "permanova_metric_spec_cache.rds")
        metric_spec_cached <- FALSE
        if (exists("permanova_fingerprint") && file.exists(metric_spec_cache_path)) {
          cached_spec <- tryCatch(readRDS(metric_spec_cache_path), error = function(e) NULL)
          if (!is.null(cached_spec) && !is.null(cached_spec$spec_records) &&
              !is.null(cached_spec$fingerprint)) {
            fp <- cached_spec$fingerprint
            fp_match <- identical(fp$n_rows, permanova_fingerprint$n_rows) &&
              identical(fp$n_cols, permanova_fingerprint$n_cols) &&
              identical(fp$col_names, permanova_fingerprint$col_names) &&
              identical(fp$sample_ids, permanova_fingerprint$sample_ids) &&
              identical(fp$clinical_cols, permanova_fingerprint$clinical_cols) &&
              isTRUE(all(abs(fp$col_sums - permanova_fingerprint$col_sums) < 1e-4)) &&
              identical(sort(cached_spec$metrics_used), sort(resid_in_pca))

            if (fp_match) {
              metric_spec_cached <- TRUE
              spec_records <- cached_spec$spec_records
              log_message(sprintf(
                "  Reusing cached per-metric PERMANOVA specificity (%d records)",
                length(spec_records)
              ))
            } else {
              log_message("  Cached metric specificity PERMANOVA found but data differs — re-running")
            }
          }
        }

        if (!metric_spec_cached) {
        for (metric in resid_in_pca) {
          metric_vals <- pca_df[[metric]]

          for (sv in valid_spec_vars) {
            clin_vals <- pca_df[[sv$col]]
            valid_idx <- !is.na(metric_vals) & !is.na(clin_vals) & clin_vals != ""
            if (sum(valid_idx) < 10) next

            tryCatch({
              # Univariate PERMANOVA: Euclidean distance on single metric
              met_dist <- dist(matrix(metric_vals[valid_idx], ncol = 1))
              pred <- data.frame(var = clin_vals[valid_idx])
              perm_res <- vegan::adonis2(met_dist ~ var, data = pred,
                                          permutations = 9999)
              r2 <- perm_res$R2[1]
              f_val <- perm_res$F[1]
              p_val <- perm_res$`Pr(>F)`[1]

              # Also compute eta-squared from KW (or R² from lm for continuous)
              if (sv$type == "categorical") {
                kw <- kruskal.test(metric_vals[valid_idx] ~ factor(clin_vals[valid_idx]))
                n_obs <- sum(valid_idx)
                n_grp <- length(unique(clin_vals[valid_idx]))
                eta_sq <- (kw$statistic - n_grp + 1) / (n_obs - n_grp)
                eta_sq <- max(0, eta_sq)
              } else {
                fit <- lm(metric_vals[valid_idx] ~ as.numeric(clin_vals[valid_idx]))
                eta_sq <- summary(fit)$r.squared
              }

              spec_records[[length(spec_records) + 1]] <- data.frame(
                metric = metric,
                clinical_var = sv$label,
                PERMANOVA_R2 = r2,
                PERMANOVA_F = f_val,
                PERMANOVA_p = p_val,
                eta_sq = eta_sq,
                n = sum(valid_idx),
                stringsAsFactors = FALSE
              )
            }, error = function(e) NULL)
          }
        }

        # Save per-metric PERMANOVA cache
        if (exists("permanova_fingerprint")) {
          saveRDS(list(fingerprint = permanova_fingerprint,
                       spec_records = spec_records,
                       metrics_used = resid_in_pca),
                  metric_spec_cache_path)
          log_message(sprintf("  Per-metric PERMANOVA computed and cached (%d records)",
                              length(spec_records)))
        }
        } # end if (!metric_spec_cached)

        if (length(spec_records) > 0) {
          spec_df <- dplyr::bind_rows(spec_records) %>%
            dplyr::mutate(
              # BH correction across ALL tests (metrics x variables)
              p_adj = p.adjust(PERMANOVA_p, method = "BH"),
              sig_label = dplyr::case_when(
                p_adj < 0.001 ~ "***",
                p_adj < 0.01  ~ "**",
                p_adj < 0.05  ~ "*",
                TRUE ~ ""
              ),
              metric_clean = gsub("_resid$", "", metric),
              metric_clean = gsub("_", " ", metric_clean)
            )

          # --- HEATMAP: eta² for each metric × clinical variable ---
          # Order metrics by max eta² across any variable (most driven at top)
          metric_order <- spec_df %>%
            dplyr::group_by(metric_clean) %>%
            dplyr::summarise(max_eta = max(eta_sq, na.rm = TRUE), .groups = "drop") %>%
            dplyr::arrange(dplyr::desc(max_eta))

          spec_df$metric_clean <- factor(spec_df$metric_clean,
                                          levels = rev(metric_order$metric_clean))

          p_spec_heat <- ggplot2::ggplot(spec_df,
                                          ggplot2::aes(x = clinical_var,
                                                       y = metric_clean,
                                                       fill = eta_sq * 100)) +
            ggplot2::geom_tile(color = "white", linewidth = 0.5) +
            ggplot2::geom_text(ggplot2::aes(
              label = ifelse(sig_label != "",
                             sprintf("%.1f%%\n%s", eta_sq * 100, sig_label),
                             "")
            ), size = 2.2, color = "black", lineheight = 0.8) +
            ggplot2::scale_fill_viridis_c(
              option = "D", name = expression(eta^2 * " (%)"),
              limits = c(0, NA)
            ) +
            ggplot2::labs(
              title = "Metric-Level Clinical Driver Specificity",
              subtitle = sprintf("Per-metric univariate PERMANOVA (9999 perms) | BH-adjusted | n = %d",
                                 nrow(pca_df)),
              x = "Clinical Variable",
              y = "Network Metric"
            ) +
            theme_tcr() +
            ggplot2::theme(
              axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
              axis.text.y = ggplot2::element_text(size = 7)
            )

          path_heat <- file.path(summary_dir, "pca_metric_clinical_specificity_heatmap.pdf")
          save_plot(path_heat, p_spec_heat,
                    width = max(10, length(valid_spec_vars) * 1.2),
                    height = max(8, length(resid_in_pca) * 0.4))
          results$figures$metric_specificity_heatmap <- path_heat

          # --- DOMINANT DRIVER ASSIGNMENT ---
          # For each metric, identify which clinical factor has the largest
          # significant eta² — this is the metric's "dominant driver".
          dominant <- spec_df %>%
            dplyr::filter(p_adj < 0.05) %>%
            dplyr::group_by(metric, metric_clean) %>%
            dplyr::slice_max(order_by = eta_sq, n = 1, with_ties = FALSE) %>%
            dplyr::ungroup() %>%
            dplyr::select(metric, metric_clean, dominant_driver = clinical_var,
                          driver_eta_sq = eta_sq, driver_p_adj = p_adj)

          # Metrics with no significant driver
          all_metrics_clean <- unique(spec_df$metric_clean)
          undriven <- setdiff(levels(spec_df$metric_clean),
                              as.character(dominant$metric_clean))
          if (length(undriven) > 0) {
            dominant <- dplyr::bind_rows(dominant,
              data.frame(metric = NA, metric_clean = undriven,
                         dominant_driver = "None", driver_eta_sq = 0,
                         driver_p_adj = NA, stringsAsFactors = FALSE))
          }

          # Bar chart: count of metrics per dominant driver
          driver_counts <- dominant %>%
            dplyr::count(dominant_driver, name = "n_metrics") %>%
            dplyr::arrange(dplyr::desc(n_metrics))

          driver_color_map <- c(
            "Outcome" = "#D55E00", "Etiology" = "#009E73",
            "PRA Class I" = "#CC79A7", "PRA Class II" = "#E69F00",
            "Induction" = "#0072B2", "Tissue" = "#56B4E9",
            "Living Donor" = "#F0E442", "Prior Transplant" = "#999999",
            "Pre-Tx DSA" = "#661100", "Race" = "#AA4499",
            "HLA Mismatch" = "#332288", "Age" = "#88CCEE",
            "None" = "#BBBBBB"
          )
          avail_colors <- driver_color_map[intersect(names(driver_color_map),
                                                      driver_counts$dominant_driver)]

          p_dom <- ggplot2::ggplot(driver_counts,
                                   ggplot2::aes(x = n_metrics,
                                                y = reorder(dominant_driver, n_metrics),
                                                fill = dominant_driver)) +
            ggplot2::geom_col(alpha = 0.85, width = 0.6, show.legend = FALSE) +
            ggplot2::geom_text(ggplot2::aes(
              label = sprintf("%d metrics", n_metrics)
            ), hjust = -0.1, size = 3.5) +
            ggplot2::scale_fill_manual(values = avail_colors, na.value = "#BBBBBB") +
            ggplot2::scale_x_continuous(
              limits = c(0, max(driver_counts$n_metrics) * 1.4),
              expand = c(0, 0)
            ) +
            ggplot2::labs(
              title = "Dominant Clinical Driver per Network Metric",
              subtitle = "Assigned by largest significant (q<0.05) effect size per metric",
              x = "Number of Metrics",
              y = "Dominant Clinical Driver"
            ) +
            theme_tcr()

          path_dom <- file.path(summary_dir, "pca_metric_dominant_drivers.pdf")
          save_plot(path_dom, p_dom, width = 9,
                    height = max(4, nrow(driver_counts) * 0.8))
          results$figures$metric_dominant_drivers <- path_dom

          # Save full specificity results
          write.csv(spec_df %>%
                      dplyr::select(metric, metric_clean, clinical_var,
                                    PERMANOVA_R2, PERMANOVA_F, PERMANOVA_p,
                                    p_adj, eta_sq, n),
                    file.path(summary_dir, "pca_metric_clinical_specificity.csv"),
                    row.names = FALSE)

          # Save dominant driver assignments
          write.csv(dominant,
                    file.path(summary_dir, "pca_metric_dominant_driver_assignments.csv"),
                    row.names = FALSE)

          log_message(sprintf("  Metric specificity: %d metrics x %d clinical vars, %d significant associations",
                              length(resid_in_pca), length(valid_spec_vars),
                              sum(spec_df$p_adj < 0.05)))
        }
      }
    }
  }, error = function(e) log_warning(sprintf("Metric specificity analysis failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14h. COMPREHENSIVE PCA SUMMARY DASHBOARD — Multi-panel overview
  # ---------------------------------------------------------------------------
  # Combines scree, biplot, PERMANOVA, and loading heatmap into a single
  # publication-quality multi-panel figure using patchwork.
  tryCatch({
    if (requireNamespace("patchwork", quietly = TRUE)) {
      # Panel A: Scree (compact version)
      n_pcs_dash <- min(length(var_explained), 10)
      dash_scree_df <- data.frame(
        PC = factor(paste0("PC", 1:n_pcs_dash), levels = paste0("PC", 1:n_pcs_dash)),
        variance = var_explained[1:n_pcs_dash],
        cumulative = cumsum(var_explained[1:n_pcs_dash])
      )

      pA <- ggplot2::ggplot(dash_scree_df) +
        ggplot2::geom_col(ggplot2::aes(x = PC, y = variance),
                           fill = "#0072B2", alpha = 0.8) +
        ggplot2::geom_line(ggplot2::aes(x = as.numeric(PC), y = cumulative),
                            color = "#D55E00", linewidth = 1) +
        ggplot2::geom_point(ggplot2::aes(x = as.numeric(PC), y = cumulative),
                             color = "#D55E00", size = 2) +
        ggplot2::labs(title = "A. Variance Explained", x = NULL,
                       y = "Variance (%)") +
        theme_tcr() +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
          plot.title = ggplot2::element_text(size = 12, face = "bold")
        )

      # Panel B: Biplot (compact)
      pB <- ggplot2::ggplot() +
        ggplot2::geom_point(
          data = scores,
          ggplot2::aes(x = PC1, y = PC2, color = outcome, shape = tissue),
          size = 2, alpha = 0.7
        ) +
        ggplot2::geom_segment(
          data = loadings,
          ggplot2::aes(x = 0, y = 0, xend = PC1_scaled * 0.7, yend = PC2_scaled * 0.7),
          arrow = ggplot2::arrow(length = ggplot2::unit(0.12, "cm"), type = "closed"),
          color = "gray40", linewidth = 0.5, alpha = 0.6
        ) +
        ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
        ggplot2::scale_shape_manual(values = tissue_shapes, name = "Tissue") +
        ggplot2::labs(
          title = "B. PCA Biplot",
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2])
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          legend.text = ggplot2::element_text(size = 8),
          plot.title = ggplot2::element_text(size = 12, face = "bold"),
          aspect.ratio = 1
        ) +
        ggplot2::coord_fixed()

      # Panel C: Top loadings bar chart (top 8 metrics on PC1)
      top_loadings <- loadings %>%
        dplyr::arrange(dplyr::desc(abs(PC1))) %>%
        head(8) %>%
        dplyr::mutate(metric_clean = factor(metric_clean,
                                              levels = metric_clean[order(abs(PC1))]))

      pC <- ggplot2::ggplot(top_loadings,
                              ggplot2::aes(x = metric_clean, y = PC1,
                                           fill = PC1 > 0)) +
        ggplot2::geom_col(alpha = 0.8) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#B2182B", "FALSE" = "#2166AC"),
                                    guide = "none") +
        ggplot2::labs(title = "C. Top PC1 Loadings", x = NULL, y = "Loading") +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(size = 12, face = "bold")
        )

      # Panel D: PC1 by outcome (compact boxplot)
      pD <- ggplot2::ggplot(scores,
                              ggplot2::aes(x = outcome, y = PC1, fill = outcome)) +
        ggplot2::geom_boxplot(alpha = 0.7, outlier.size = 1) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
        ggplot2::scale_fill_manual(values = outcome_colors, guide = "none") +
        ggplot2::labs(title = "D. PC1 by Outcome", x = NULL, y = "PC1 Score") +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(size = 12, face = "bold")
        )

      # Combine with patchwork
      p_dashboard <- (pA | pB) / (pC | pD) +
        patchwork::plot_annotation(
          title = "PCA Summary Dashboard: Network Topology",
          subtitle = sprintf("%s metrics | %d samples | %d metrics",
                             metric_type, nrow(scores), length(pca_metrics_used)),
          theme = ggplot2::theme(
            plot.title = ggplot2::element_text(size = 14, face = "bold"),
            plot.subtitle = ggplot2::element_text(size = 11)
          )
        )

      path <- file.path(summary_dir, "pca_summary_dashboard.pdf")
      save_plot(path, p_dashboard, width = 16, height = 14)
      results$figures$summary_dashboard <- path
      log_message("  Saved PCA summary dashboard (4-panel)")
    }
  }, error = function(e) log_warning(sprintf("PCA summary dashboard failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 14i. CLINICAL-BIOLOGY COMPOSITE DASHBOARD
  # ---------------------------------------------------------------------------
  # Multi-panel figure demonstrating that PCA variation is driven by biology.
  tryCatch({
    if (requireNamespace("patchwork", quietly = TRUE) &&
        "etiology_category" %in% names(pca_df)) {

      # Panel A: Biplot by outcome (reuse approach)
      pA_bio <- ggplot2::ggplot(scores,
                                ggplot2::aes(x = PC1, y = PC2, color = outcome)) +
        ggplot2::geom_point(size = 2, alpha = 0.7) +
        ggplot2::stat_ellipse(level = 0.68, linewidth = 0.8, linetype = "dashed") +
        ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
        ggplot2::labs(title = "A. Clinical Outcome",
                      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
                      y = sprintf("PC2 (%.1f%%)", var_explained[2])) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom",
                       plot.title = ggplot2::element_text(size = 12, face = "bold"),
                       aspect.ratio = 1) +
        ggplot2::coord_fixed()

      # Panel B: Biplot by etiology
      etiology_colors <- tryCatch(get_colors("etiology", cfg),
                                  error = function(e) NULL)
      scores_etiology <- scores
      if (!"etiology_category" %in% names(scores_etiology)) {
        scores_etiology$etiology_category <- pca_df$etiology_category
      }
      scores_etiology <- scores_etiology %>%
        dplyr::filter(!is.na(etiology_category))

      pB_bio <- ggplot2::ggplot(scores_etiology,
                                ggplot2::aes(x = PC1, y = PC2,
                                             color = etiology_category)) +
        ggplot2::geom_point(size = 2, alpha = 0.7) +
        ggplot2::labs(title = "B. Etiology of Renal Disease",
                      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
                      y = sprintf("PC2 (%.1f%%)", var_explained[2]),
                      color = "Etiology") +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom",
                       plot.title = ggplot2::element_text(size = 12, face = "bold"),
                       aspect.ratio = 1) +
        ggplot2::coord_fixed()

      if (!is.null(etiology_colors)) {
        pB_bio <- pB_bio + ggplot2::scale_color_manual(values = etiology_colors)
      }

      # Add ellipses for etiology groups with n >= 5
      et_ell <- scores_etiology %>%
        dplyr::count(etiology_category) %>%
        dplyr::filter(n >= 5) %>%
        dplyr::pull(etiology_category)
      if (length(et_ell) >= 2) {
        pB_bio <- pB_bio +
          ggplot2::stat_ellipse(
            data = scores_etiology %>%
              dplyr::filter(etiology_category %in% et_ell),
            ggplot2::aes(x = PC1, y = PC2, color = etiology_category),
            level = 0.68, linewidth = 0.8, linetype = "dashed"
          )
      }

      # Panel C: Category-colored loadings (PC1)
      if (exists("load_pc1") && "category" %in% names(load_pc1)) {
        pC_bio <- ggplot2::ggplot(load_pc1 %>% head(10),
                                  ggplot2::aes(x = metric_clean, y = PC1,
                                               fill = category)) +
          ggplot2::geom_col(alpha = 0.85) +
          ggplot2::coord_flip() +
          ggplot2::scale_fill_manual(values = category_colors,
                                     name = "Category") +
          ggplot2::labs(title = "C. PC1 Loadings", x = NULL, y = "Loading") +
          theme_tcr() +
          ggplot2::theme(legend.position = "bottom",
                         legend.text = ggplot2::element_text(size = 7),
                         plot.title = ggplot2::element_text(size = 12, face = "bold"))
      } else {
        pC_bio <- ggplot2::ggplot() + ggplot2::theme_void()
      }

      # Panel D: PERMANOVA clinical drivers (if available)
      if (exists("driver_df") && nrow(driver_df) > 0) {
        pD_bio <- ggplot2::ggplot(driver_df,
                                  ggplot2::aes(x = R2 * 100, y = Variable)) +
          ggplot2::geom_col(ggplot2::aes(fill = p_value < 0.05),
                            alpha = 0.85, width = 0.6) +
          ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%% %s",
                                                          R2 * 100, sig_label)),
                             hjust = -0.1, size = 3) +
          ggplot2::scale_fill_manual(
            values = c("TRUE" = "#0072B2", "FALSE" = "#999999"),
            guide = "none"
          ) +
          ggplot2::scale_x_continuous(
            limits = c(0, max(driver_df$R2 * 100) * 2.5),
            expand = c(0, 0)
          ) +
          ggplot2::labs(title = "D. Clinical Drivers (PERMANOVA)",
                        x = expression("R"^2*" (%)"),
                        y = NULL) +
          theme_tcr() +
          ggplot2::theme(
            plot.title = ggplot2::element_text(size = 12, face = "bold"))
      } else {
        pD_bio <- ggplot2::ggplot() + ggplot2::theme_void()
      }

      p_bio_dashboard <- (pA_bio | pB_bio) / (pC_bio | pD_bio) +
        patchwork::plot_annotation(
          title = "Network Topology Variation Reflects Clinical Biology",
          subtitle = sprintf("%s metrics | n = %d samples | PCA on size-corrected network metrics",
                             metric_type, nrow(scores)),
          theme = ggplot2::theme(
            plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),
            plot.subtitle = ggplot2::element_text(size = 11, hjust = 0.5,
                                                  color = "grey40")
          )
        )

      path <- file.path(summary_dir, "pca_clinical_biology_dashboard.pdf")
      save_plot(path, p_bio_dashboard, width = 16, height = 14)
      results$figures$clinical_biology_dashboard <- path
      log_message("  Saved clinical-biology composite dashboard")
    }
  }, error = function(e) log_warning(sprintf("Clinical-biology dashboard failed: %s", e$message)))

  # ---------------------------------------------------------------------------
  # 15. BASELINE PBMC-ONLY PCA (separate PCA on timepoint-0 PBMC samples)
  # ---------------------------------------------------------------------------
  # This is a de-novo PCA on pre-transplant PBMC samples only, capturing
  # baseline variation independently of Kidney or post-transplant data.
  tryCatch({
    baseline_dir <- file.path(output_dir, "baseline_pbmc")
    dir.create(baseline_dir, recursive = TRUE, showWarnings = FALSE)

    baseline_df <- pca_df %>%
      dplyr::filter(tissue == "PBMC", timepoint == 0)

    if (nrow(baseline_df) >= 10) {
      # Build matrix and impute sporadic NAs
      bl_matrix <- as.matrix(baseline_df[, pca_metrics])
      for (j in seq_len(ncol(bl_matrix))) {
        na_j <- is.na(bl_matrix[, j])
        if (any(na_j)) bl_matrix[na_j, j] <- median(bl_matrix[!na_j, j], na.rm = TRUE)
      }

      # Scale and remove zero-variance columns
      bl_scaled <- scale(bl_matrix)
      bl_vars <- apply(bl_scaled, 2, var, na.rm = TRUE)
      bl_valid <- !is.na(bl_vars) & bl_vars > 1e-10
      if (sum(bl_valid) >= 3) {
        bl_scaled <- bl_scaled[, bl_valid]
        bl_metrics_used <- pca_metrics[bl_valid]

        # Run PCA
        bl_pca <- prcomp(bl_scaled, center = FALSE, scale. = FALSE)
        bl_scores <- as.data.frame(bl_pca$x[, 1:min(3, ncol(bl_pca$x))])
        bl_loadings <- as.data.frame(bl_pca$rotation[, 1:min(3, ncol(bl_pca$rotation))])
        bl_var <- bl_pca$sdev^2 / sum(bl_pca$sdev^2) * 100

        bl_scores$outcome <- baseline_df$outcome
        bl_scores$sample_id <- baseline_df$sample_id
        if (has_induction && "induction" %in% names(baseline_df)) {
          bl_scores$induction <- baseline_df$induction
        }

        bl_loadings$metric <- rownames(bl_loadings)
        bl_loadings$metric_clean <- gsub("^z_|_resid$", "", bl_loadings$metric)

        bl_score_range <- max(abs(c(bl_scores$PC1, bl_scores$PC2)))
        bl_loading_scale <- bl_score_range * 0.8 / max(sqrt(bl_loadings$PC1^2 + bl_loadings$PC2^2))
        bl_loadings$PC1_scaled <- bl_loadings$PC1 * bl_loading_scale
        bl_loadings$PC2_scaled <- bl_loadings$PC2 * bl_loading_scale

        log_message(sprintf("  Baseline PBMC PCA: %d samples, %d metrics | PC1=%.1f%%, PC2=%.1f%%",
                            nrow(bl_scores), sum(bl_valid), bl_var[1], bl_var[2]))

        # 15a. Baseline biplot colored by outcome
        p_bl_biplot <- ggplot2::ggplot() +
          ggplot2::geom_point(
            data = bl_scores,
            ggplot2::aes(x = PC1, y = PC2, color = outcome),
            size = 3.5, alpha = 0.8
          ) +
          ggplot2::geom_segment(
            data = bl_loadings,
            ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
            arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"), type = "closed"),
            color = "gray30", linewidth = 0.8, alpha = 0.8
          ) +
          ggplot2::geom_text(
            data = bl_loadings,
            ggplot2::aes(x = PC1_scaled * 1.12, y = PC2_scaled * 1.12, label = metric_clean),
            size = 3, color = "gray20", fontface = "bold"
          ) +
          ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
          ggplot2::labs(
            title = "Baseline PBMC: Network Topology PCA Biplot",
            subtitle = sprintf("Pre-transplant (T0) PBMC only | %s metrics | n = %d | PC1: %.1f%%, PC2: %.1f%%",
                               metric_type, nrow(bl_scores), bl_var[1], bl_var[2]),
            x = sprintf("PC1 (%.1f%%)", bl_var[1]),
            y = sprintf("PC2 (%.1f%%)", bl_var[2])
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
          ggplot2::coord_fixed()

        path <- file.path(baseline_dir, "baseline_pbmc_pca_biplot.pdf")
        save_plot(path, p_bl_biplot, width = 10, height = 8)
        results$figures$baseline_biplot <- path

        # 15b. Baseline with 68% outcome ellipses
        outcome_n <- bl_scores %>%
          dplyr::count(outcome) %>%
          dplyr::filter(n >= 5) %>%
          dplyr::pull(outcome)

        if (length(outcome_n) >= 2) {
          ellipse_bl <- bl_scores %>% dplyr::filter(outcome %in% outcome_n)

          p_bl_ellipse <- ggplot2::ggplot(ellipse_bl,
                                           ggplot2::aes(x = PC1, y = PC2, color = outcome)) +
            ggplot2::geom_point(size = 3.5, alpha = 0.7) +
            ggplot2::stat_ellipse(level = 0.68, linewidth = 1, alpha = 0.8) +
            ggplot2::scale_color_manual(values = outcome_colors, name = "Outcome") +
            ggplot2::labs(
              title = "Baseline PBMC: Outcome Separation",
              subtitle = sprintf("68%% confidence ellipses | n = %d", nrow(ellipse_bl)),
              x = sprintf("PC1 (%.1f%%)", bl_var[1]),
              y = sprintf("PC2 (%.1f%%)", bl_var[2])
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
            ggplot2::coord_fixed()

          path <- file.path(baseline_dir, "baseline_pbmc_pca_outcome_ellipses.pdf")
          save_plot(path, p_bl_ellipse, width = 10, height = 8)
          results$figures$baseline_outcome_ellipses <- path
        }

        # 15c. Baseline colored by induction therapy
        if (has_induction && "induction" %in% names(bl_scores)) {
          bl_ind <- bl_scores %>%
            dplyr::filter(!is.na(induction), induction != "") %>%
            dplyr::mutate(induction_label = tools::toTitleCase(as.character(induction)))

          if (nrow(bl_ind) >= 10 && length(unique(bl_ind$induction_label)) >= 2) {
            ind_lvls <- unique(as.character(bl_ind$induction))
            bl_ind_color_map <- setNames(
              sapply(ind_lvls, function(ind) {
                col <- induction_colors[tolower(ind)]
                if (is.null(col) || is.na(col)) "#999999" else unname(col)
              }),
              tools::toTitleCase(ind_lvls)
            )

            p_bl_ind <- ggplot2::ggplot(bl_ind,
                                          ggplot2::aes(x = PC1, y = PC2,
                                                       color = induction_label)) +
              ggplot2::geom_point(size = 3.5, alpha = 0.8) +
              ggplot2::scale_color_manual(values = bl_ind_color_map, name = "Induction") +
              ggplot2::labs(
                title = "Baseline PBMC: Induction Therapy Effects",
                subtitle = sprintf("Pre-transplant PCA | n = %d", nrow(bl_ind)),
                x = sprintf("PC1 (%.1f%%)", bl_var[1]),
                y = sprintf("PC2 (%.1f%%)", bl_var[2])
              ) +
              theme_tcr() +
              ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
              ggplot2::coord_fixed()

            path <- file.path(baseline_dir, "baseline_pbmc_pca_induction.pdf")
            save_plot(path, p_bl_ind, width = 10, height = 8)
            results$figures$baseline_induction <- path

            # Ellipses for induction groups with enough data
            ind_ell_groups <- bl_ind %>%
              dplyr::count(induction_label) %>%
              dplyr::filter(n >= 5) %>%
              dplyr::pull(induction_label)

            if (length(ind_ell_groups) >= 2) {
              ell_ind <- bl_ind %>% dplyr::filter(induction_label %in% ind_ell_groups)

              p_bl_ind_ell <- ggplot2::ggplot(ell_ind,
                                                ggplot2::aes(x = PC1, y = PC2,
                                                             color = induction_label)) +
                ggplot2::geom_point(size = 3, alpha = 0.6) +
                ggplot2::stat_ellipse(level = 0.68, linewidth = 1, alpha = 0.8) +
                ggplot2::scale_color_manual(values = bl_ind_color_map, name = "Induction") +
                ggplot2::labs(
                  title = "Baseline PBMC: Induction Therapy Clusters",
                  subtitle = sprintf("68%% ellipses | n = %d", nrow(ell_ind)),
                  x = sprintf("PC1 (%.1f%%)", bl_var[1]),
                  y = sprintf("PC2 (%.1f%%)", bl_var[2])
                ) +
                theme_tcr() +
                ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
                ggplot2::coord_fixed()

              path <- file.path(baseline_dir, "baseline_pbmc_pca_induction_ellipses.pdf")
              save_plot(path, p_bl_ind_ell, width = 10, height = 8)
              results$figures$baseline_induction_ellipses <- path
            }
          }
        }

        # 15d. Baseline PC score boxplots by outcome
        bl_kw_pc1 <- tryCatch(kruskal.test(PC1 ~ outcome, data = bl_scores), error = function(e) NULL)
        bl_kw_pc2 <- tryCatch(kruskal.test(PC2 ~ outcome, data = bl_scores), error = function(e) NULL)

        bl_pc_long <- bl_scores %>%
          tidyr::pivot_longer(cols = c(PC1, PC2), names_to = "PC", values_to = "score")

        p_bl_box <- ggplot2::ggplot(bl_pc_long,
                                      ggplot2::aes(x = outcome, y = score, fill = outcome)) +
          ggplot2::geom_boxplot(alpha = 0.7, outlier.size = 1) +
          ggplot2::geom_jitter(width = 0.2, alpha = 0.4, size = 2) +
          ggplot2::facet_wrap(~PC, scales = "free_y") +
          ggplot2::scale_fill_manual(values = outcome_colors) +
          ggplot2::labs(
            title = "Baseline PBMC: PC Scores by Outcome",
            subtitle = sprintf("Kruskal-Wallis: PC1 p=%.3f, PC2 p=%.3f",
                               ifelse(!is.null(bl_kw_pc1), bl_kw_pc1$p.value, NA),
                               ifelse(!is.null(bl_kw_pc2), bl_kw_pc2$p.value, NA)),
            x = "Outcome",
            y = "PC Score"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(baseline_dir, "baseline_pbmc_pc_boxplots.pdf")
        save_plot(path, p_bl_box, width = 10, height = 5)
        results$figures$baseline_pc_boxplots <- path

        # 15e. Baseline loadings
        bl_loading_long <- bl_loadings %>%
          dplyr::select(metric_clean, PC1, PC2) %>%
          tidyr::pivot_longer(cols = c(PC1, PC2), names_to = "PC", values_to = "loading")

        p_bl_loadings <- ggplot2::ggplot(bl_loading_long,
                                           ggplot2::aes(x = reorder(metric_clean, abs(loading)),
                                                        y = loading, fill = loading > 0)) +
          ggplot2::geom_col(alpha = 0.8) +
          ggplot2::facet_wrap(~PC, scales = "free_x") +
          ggplot2::coord_flip() +
          ggplot2::scale_fill_manual(values = get_colors("boolean", cfg),
                                      labels = c("TRUE" = "Positive", "FALSE" = "Negative"),
                                      name = "Direction") +
          ggplot2::labs(
            title = "Baseline PBMC: Metric Contributions to PCs",
            x = "Metric",
            y = "Loading"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "bottom")

        path <- file.path(baseline_dir, "baseline_pbmc_pca_loadings.pdf")
        save_plot(path, p_bl_loadings, width = 10, height = 6)
        results$figures$baseline_loadings <- path

        # 15f. Baseline biplots colored by clinical variables
        bl_clinical_vars <- list(
          list(col = "etiology_category", label = "Etiology", color_key = "etiology",
               type = "categorical"),
          list(col = "donor_type", label = "Donor Type", color_key = "donor_type",
               type = "categorical"),
          list(col = "prior_transplant", label = "Prior Transplant",
               color_key = "prior_transplant", type = "categorical"),
          list(col = "pre_tx_dsa", label = "Pre-Tx DSA", color_key = "pre_tx_dsa",
               type = "categorical"),
          list(col = "age", label = "Age", type = "continuous")
        )

        for (bcv in bl_clinical_vars) {
          if (!bcv$col %in% names(baseline_df)) next
          bl_scores[[bcv$col]] <- baseline_df[[bcv$col]]
          valid_bl <- !is.na(bl_scores[[bcv$col]])
          if (sum(valid_bl) < 5) next

          bl_valid <- bl_scores[valid_bl, ]

          if (bcv$type == "categorical") {
            n_grp <- length(unique(bl_valid[[bcv$col]]))
            if (n_grp < 2) next
            bl_colors <- tryCatch(get_colors(bcv$color_key, cfg),
                                  error = function(e) NULL)

            p_bl_clin <- ggplot2::ggplot(bl_valid,
                                         ggplot2::aes(x = PC1, y = PC2,
                                                      color = .data[[bcv$col]])) +
              ggplot2::geom_point(size = 3.5, alpha = 0.8) +
              ggplot2::geom_segment(
                data = bl_loadings,
                ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
                arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"),
                                       type = "closed"),
                color = "gray30", linewidth = 0.7, alpha = 0.7, inherit.aes = FALSE
              ) +
              ggplot2::geom_text(
                data = bl_loadings,
                ggplot2::aes(x = PC1_scaled * 1.12, y = PC2_scaled * 1.12,
                             label = metric_clean),
                size = 2.8, color = "gray20", fontface = "bold", inherit.aes = FALSE
              ) +
              ggplot2::labs(
                title = sprintf("Baseline PBMC: %s", bcv$label),
                subtitle = sprintf("Pre-transplant PCA | n = %d", nrow(bl_valid)),
                x = sprintf("PC1 (%.1f%%)", bl_var[1]),
                y = sprintf("PC2 (%.1f%%)", bl_var[2]),
                color = bcv$label
              ) +
              theme_tcr() +
              ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
              ggplot2::coord_fixed()

            if (!is.null(bl_colors)) {
              p_bl_clin <- p_bl_clin +
                ggplot2::scale_color_manual(values = bl_colors)
            }

            # Add ellipses for groups with n >= 5
            ell_grp <- bl_valid %>%
              dplyr::count(.data[[bcv$col]]) %>%
              dplyr::filter(n >= 5) %>%
              dplyr::pull(.data[[bcv$col]])
            if (length(ell_grp) >= 2) {
              ell_bl <- bl_valid %>%
                dplyr::filter(.data[[bcv$col]] %in% ell_grp)
              p_bl_clin <- p_bl_clin +
                ggplot2::stat_ellipse(
                  data = ell_bl,
                  ggplot2::aes(x = PC1, y = PC2, color = .data[[bcv$col]]),
                  level = 0.68, linewidth = 0.8, linetype = "dashed"
                )
            }
          } else {
            p_bl_clin <- ggplot2::ggplot(bl_valid,
                                         ggplot2::aes(x = PC1, y = PC2,
                                                      color = .data[[bcv$col]])) +
              ggplot2::geom_point(size = 3.5, alpha = 0.8) +
              ggplot2::geom_segment(
                data = bl_loadings,
                ggplot2::aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
                arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm"),
                                       type = "closed"),
                color = "gray30", linewidth = 0.7, alpha = 0.7, inherit.aes = FALSE
              ) +
              ggplot2::geom_text(
                data = bl_loadings,
                ggplot2::aes(x = PC1_scaled * 1.12, y = PC2_scaled * 1.12,
                             label = metric_clean),
                size = 2.8, color = "gray20", fontface = "bold", inherit.aes = FALSE
              ) +
              ggplot2::scale_color_viridis_c(option = "D", name = bcv$label) +
              ggplot2::labs(
                title = sprintf("Baseline PBMC: %s", bcv$label),
                subtitle = sprintf("Pre-transplant PCA | n = %d", nrow(bl_valid)),
                x = sprintf("PC1 (%.1f%%)", bl_var[1]),
                y = sprintf("PC2 (%.1f%%)", bl_var[2])
              ) +
              theme_tcr() +
              ggplot2::theme(legend.position = "right", aspect.ratio = 1) +
              ggplot2::coord_fixed()
          }

          path <- file.path(baseline_dir, sprintf("baseline_pbmc_pca_%s.pdf", bcv$col))
          save_plot(path, p_bl_clin, width = 10, height = 8)
          results$figures[[paste0("baseline_", bcv$col)]] <- path
        }

        # Save baseline PCA results
        write.csv(bl_scores %>% dplyr::select(-dplyr::any_of(c("induction",
                    "etiology_category", "donor_type", "prior_transplant",
                    "pre_tx_dsa", "age"))),
                  file.path(baseline_dir, "baseline_pbmc_pca_scores.csv"),
                  row.names = FALSE)

        log_message(sprintf("  Generated baseline PBMC PCA figures (%d samples)",
                            nrow(bl_scores)))
      } else {
        log_message("  Fewer than 3 valid metrics for baseline PBMC PCA")
      }
    } else {
      log_message(sprintf("  Insufficient baseline PBMC samples (n=%d) for PCA",
                          nrow(baseline_df)))
    }
  }, error = function(e) {
    log_warning(sprintf("Baseline PBMC PCA failed: %s", e$message))
  })

  log_message(sprintf("  Generated %d PCA landscape figures", length(results$figures)))

  results
}


# ==============================================================================
# 16. VIRAL (EBV/CMV) FIGURES
# ==============================================================================

#' Generate individual viral (EBV/CMV) analysis figures
#'
#' Creates figures exploring the relationship between VDJdb-annotated viral
#' TCR fractions (EBV, CMV) and clinical outcomes, temporal dynamics,
#' and network topology metrics. All plots saved as individual files.
#'
#' @param plot_df Prepared plotting dataframe
#' @param cfg Configuration list
#' @param stat_results Statistical results list (may contain viral threshold)
#' @param output_dir Output directory for figures
#' @return List of figure paths
#' @export
generate_viral_figures_single <- function(plot_df, cfg, stat_results = NULL, output_dir) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  # Check for viral fraction columns
  viral_fraction_cols <- grep("viral_fraction$", colnames(plot_df), value = TRUE)

  if (length(viral_fraction_cols) == 0) {
    log_message("  No viral fraction data available - skipping viral figures")
    return(figures)
  }

  # Get viral colors from config
  viral_colors <- tryCatch({
    vc <- cfg$visualization$viral_colors
    if (!is.null(vc)) unlist(vc) else c(EBV = "#56B4E9", CMV = "#E69F00",
                                         "Any Viral" = "#CC79A7", "Non-Viral" = "#999999")
  }, error = function(e) {
    c(EBV = "#56B4E9", CMV = "#E69F00", "Any Viral" = "#CC79A7", "Non-Viral" = "#999999")
  })

  # =========================================================================
  # 1. Viral fraction by outcome — EBV
  # =========================================================================
  if ("EBV_viral_fraction" %in% colnames(plot_df)) {
    tryCatch({
      valid_data <- plot_df %>% dplyr::filter(!is.na(EBV_viral_fraction), !is.na(status_3mo))
      if (nrow(valid_data) >= 20) {
        mixed_p_ebv <- compute_mixed_p(valid_data, "EBV_viral_fraction", "status_3mo")

        reject_vals <- valid_data$EBV_viral_fraction[valid_data$status_3mo == "Reject"]
        stable_vals <- valid_data$EBV_viral_fraction[valid_data$status_3mo == "Stable"]
        d <- cohens_d(reject_vals, stable_vals)
        d_interp <- interpret_cohens_d(d)

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = status_3mo, y = EBV_viral_fraction,
                                                       fill = status_3mo)) +
          ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = "EBV Viral TCR Fraction by Clinical Outcome",
            subtitle = sprintf("Mixed-model p = %.4f | Cohen's d = %.2f (%s)", mixed_p_ebv, d, d_interp),
            x = "Clinical Outcome",
            y = "EBV Viral Fraction"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(output_dir, "viral_fraction_by_outcome_EBV.pdf")
        save_plot(path, p, width = 12, height = 6)
        figures$ebv_by_outcome <- path
      }
    }, error = function(e) {
      log_warning(sprintf("EBV outcome plot failed: %s", e$message))
    })
  }

  # =========================================================================
  # 2. Viral fraction by outcome — CMV
  # =========================================================================
  if ("CMV_viral_fraction" %in% colnames(plot_df)) {
    tryCatch({
      valid_data <- plot_df %>% dplyr::filter(!is.na(CMV_viral_fraction), !is.na(status_3mo))
      if (nrow(valid_data) >= 20) {
        mixed_p_cmv <- compute_mixed_p(valid_data, "CMV_viral_fraction", "status_3mo")

        reject_vals <- valid_data$CMV_viral_fraction[valid_data$status_3mo == "Reject"]
        stable_vals <- valid_data$CMV_viral_fraction[valid_data$status_3mo == "Stable"]
        d <- cohens_d(reject_vals, stable_vals)
        d_interp <- interpret_cohens_d(d)

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = status_3mo, y = CMV_viral_fraction,
                                                       fill = status_3mo)) +
          ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = "CMV Viral TCR Fraction by Clinical Outcome",
            subtitle = sprintf("Mixed-model p = %.4f | Cohen's d = %.2f (%s)", mixed_p_cmv, d, d_interp),
            x = "Clinical Outcome",
            y = "CMV Viral Fraction"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(output_dir, "viral_fraction_by_outcome_CMV.pdf")
        save_plot(path, p, width = 12, height = 6)
        figures$cmv_by_outcome <- path
      }
    }, error = function(e) {
      log_warning(sprintf("CMV outcome plot failed: %s", e$message))
    })
  }

  # =========================================================================
  # 3. Viral burden heatmap (patients × EBV/CMV, viridis)
  # =========================================================================
  if (all(c("mean_EBV_fraction", "mean_CMV_fraction") %in% colnames(plot_df))) {
    tryCatch({
      # Get patient-level data
      patient_df <- plot_df %>%
        dplyr::filter(!is.na(mean_EBV_fraction), !is.na(mean_CMV_fraction)) %>%
        dplyr::distinct(sample_id, .keep_all = TRUE) %>%
        dplyr::select(sample_id, status_3mo, mean_EBV_fraction, mean_CMV_fraction) %>%
        dplyr::filter(!is.na(status_3mo))

      if (nrow(patient_df) >= 5) {
        # Build heatmap matrix
        mat <- as.matrix(patient_df[, c("mean_EBV_fraction", "mean_CMV_fraction")])
        rownames(mat) <- patient_df$sample_id
        colnames(mat) <- c("EBV", "CMV")

        # Annotation
        annot <- data.frame(
          Outcome = as.character(patient_df$status_3mo),
          row.names = patient_df$sample_id
        )
        annot_colors <- list(Outcome = OUTCOME_COLORS[levels(patient_df$status_3mo)])

        path <- file.path(output_dir, "viral_burden_heatmap.pdf")
        grDevices::pdf(path, width = 6, height = max(8, nrow(mat) * 0.3))
        tryCatch({
          pheatmap::pheatmap(
            mat,
            color = viridis::viridis(100, option = "D"),
            annotation_row = annot,
            annotation_colors = annot_colors,
            cluster_cols = FALSE,
            clustering_method = "ward.D2",
            main = "Patient Viral Burden (Mean Fraction)",
            fontsize_row = 7,
            border_color = NA
          )
        }, finally = grDevices::dev.off())
        figures$viral_burden_heatmap <- path
      }
    }, error = function(e) {
      log_warning(sprintf("Viral burden heatmap failed: %s", e$message))
    })
  }

  # =========================================================================
  # 4. Longitudinal EBV fraction (spaghetti plot)
  # =========================================================================
  if ("EBV_viral_fraction" %in% colnames(plot_df)) {
    tryCatch({
      valid_data <- plot_df %>%
        dplyr::filter(!is.na(EBV_viral_fraction), !is.na(status_3mo), !is.na(timepoint))
      if (nrow(valid_data) >= 30) {
        int_p <- tryCatch({
          model <- lm(EBV_viral_fraction ~ timepoint * status_3mo, data = valid_data)
          anova(model)["timepoint:status_3mo", "Pr(>F)"]
        }, error = function(e) NA)

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = timepoint, y = EBV_viral_fraction,
                                                       color = status_3mo, group = sample_id)) +
          ggplot2::geom_line(alpha = 0.3, linewidth = 0.5) +
          ggplot2::geom_point(alpha = 0.5, size = 1.5) +
          ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                                geom = "line", linewidth = 2) +
          ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                                fun.data = safe_mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = "EBV Viral Fraction Temporal Dynamics",
            subtitle = if (!is.na(int_p)) sprintf("Time x Outcome interaction p = %.4f", int_p)
                       else "Individual trajectories with group means",
            x = "Months Post-Transplant",
            y = "EBV Viral Fraction",
            color = "Outcome"
          ) +
          theme_tcr()

        path <- file.path(output_dir, "viral_longitudinal_EBV.pdf")
        save_plot(path, p, width = 12, height = 6)
        figures$ebv_longitudinal <- path
      }
    }, error = function(e) {
      log_warning(sprintf("EBV longitudinal plot failed: %s", e$message))
    })
  }

  # =========================================================================
  # 5. Longitudinal CMV fraction (spaghetti plot)
  # =========================================================================
  if ("CMV_viral_fraction" %in% colnames(plot_df)) {
    tryCatch({
      valid_data <- plot_df %>%
        dplyr::filter(!is.na(CMV_viral_fraction), !is.na(status_3mo), !is.na(timepoint))
      if (nrow(valid_data) >= 30) {
        int_p <- tryCatch({
          model <- lm(CMV_viral_fraction ~ timepoint * status_3mo, data = valid_data)
          anova(model)["timepoint:status_3mo", "Pr(>F)"]
        }, error = function(e) NA)

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = timepoint, y = CMV_viral_fraction,
                                                       color = status_3mo, group = sample_id)) +
          ggplot2::geom_line(alpha = 0.3, linewidth = 0.5) +
          ggplot2::geom_point(alpha = 0.5, size = 1.5) +
          ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                                geom = "line", linewidth = 2) +
          ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                                fun.data = safe_mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = "CMV Viral Fraction Temporal Dynamics",
            subtitle = if (!is.na(int_p)) sprintf("Time x Outcome interaction p = %.4f", int_p)
                       else "Individual trajectories with group means",
            x = "Months Post-Transplant",
            y = "CMV Viral Fraction",
            color = "Outcome"
          ) +
          theme_tcr()

        path <- file.path(output_dir, "viral_longitudinal_CMV.pdf")
        save_plot(path, p, width = 12, height = 6)
        figures$cmv_longitudinal <- path
      }
    }, error = function(e) {
      log_warning(sprintf("CMV longitudinal plot failed: %s", e$message))
    })
  }

  # =========================================================================
  # 6. Viral vs DRTC scatter (EBV fraction vs DRTC fraction)
  # =========================================================================
  drtc_frac_cols <- grep("DRTC_fraction", colnames(plot_df), value = TRUE)
  if ("EBV_viral_fraction" %in% colnames(plot_df) && length(drtc_frac_cols) > 0) {
    for (drtc_col in drtc_frac_cols) {
      tryCatch({
        valid_data <- plot_df %>%
          dplyr::filter(!is.na(EBV_viral_fraction), !is.na(.data[[drtc_col]]), !is.na(status_3mo))
        if (nrow(valid_data) < 20) next

        cor_test <- cor.test(valid_data$EBV_viral_fraction, valid_data[[drtc_col]],
                             method = "spearman", use = "complete.obs")

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = EBV_viral_fraction, y = .data[[drtc_col]])) +
          ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.6, size = 2) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed", se = TRUE) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = sprintf("EBV Viral Fraction vs %s", gsub("_", " ", drtc_col)),
            subtitle = sprintf("Spearman rho = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
            x = "EBV Viral Fraction",
            y = gsub("_", " ", drtc_col),
            color = "Outcome"
          ) +
          theme_tcr()

        filename <- sprintf("viral_vs_%s_scatter.pdf", gsub("_fraction", "", drtc_col))
        path <- file.path(output_dir, filename)
        save_plot(path, p, width = 12, height = 6)
        figures[[paste0("ebv_vs_", drtc_col)]] <- path
      }, error = function(e) {
        log_warning(sprintf("EBV vs %s scatter failed: %s", drtc_col, e$message))
      })
    }
  }

  # =========================================================================
  # 7. Tissue comparison: PBMC vs Kidney viral fractions
  # =========================================================================
  for (viral_col in viral_fraction_cols) {
    tryCatch({
      valid_data <- plot_df %>%
        dplyr::filter(!is.na(.data[[viral_col]]), !is.na(tissue), !is.na(status_3mo))
      if (nrow(valid_data) < 20) next

      mixed_p_vt <- tryCatch(compute_mixed_p(valid_data, viral_col, "tissue",
                                             covariates = c("timepoint", "log_n_nodes")),
                              error = function(e) NA_real_)

      virus_label <- gsub("_viral_fraction", "", viral_col)

      p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = tissue, y = .data[[viral_col]], fill = tissue)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
        ggplot2::facet_wrap(~status_3mo) +
        ggplot2::labs(
          title = sprintf("%s Viral Fraction: PBMC vs Kidney", toupper(virus_label)),
          subtitle = if (!is.na(mixed_p_vt)) sprintf("Mixed-model p = %.4f", mixed_p_vt) else "",
          x = "Tissue",
          y = sprintf("%s Viral Fraction", toupper(virus_label))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, sprintf("viral_tissue_comparison_%s.pdf", virus_label))
      save_plot(path, p, width = 12, height = 6)
      figures[[paste0(virus_label, "_tissue")]] <- path
    }, error = function(e) {
      log_warning(sprintf("Tissue comparison for %s failed: %s", viral_col, e$message))
    })
  }

  # =========================================================================
  # 8. Viral fraction vs key network metrics (correlation panel)
  # =========================================================================
  network_metrics_to_check <- c("modularity", "density", "mean_degree",
                                 "giant_comp_frac", "global_clust_coef", "degree_entropy")
  available_net_metrics <- intersect(network_metrics_to_check, colnames(plot_df))

  for (viral_col in viral_fraction_cols) {
    virus_label <- gsub("_viral_fraction", "", viral_col)

    for (metric in available_net_metrics) {
      tryCatch({
        valid_data <- plot_df %>%
          dplyr::filter(!is.na(.data[[viral_col]]), !is.na(.data[[metric]]), !is.na(status_3mo))
        if (nrow(valid_data) < 20) next

        cor_test <- cor.test(valid_data[[viral_col]], valid_data[[metric]],
                             method = "spearman", use = "complete.obs")

        # Only plot if correlation is at least marginally interesting
        if (abs(cor_test$estimate) < 0.05 && cor_test$p.value > 0.5) next

        p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = .data[[viral_col]], y = .data[[metric]])) +
          ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.6, size = 2) +
          ggplot2::geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed", se = TRUE) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_wrap(~tissue) +
          ggplot2::labs(
            title = sprintf("%s Viral Fraction vs %s", toupper(virus_label), gsub("_", " ", metric)),
            subtitle = sprintf("Spearman rho = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
            x = sprintf("%s Viral Fraction", toupper(virus_label)),
            y = gsub("_", " ", metric),
            color = "Outcome"
          ) +
          theme_tcr()

        filename <- sprintf("viral_%s_vs_%s.pdf", virus_label, metric)
        path <- file.path(output_dir, filename)
        save_plot(path, p, width = 12, height = 6)
        figures[[paste0(virus_label, "_vs_", metric)]] <- path
      }, error = function(e) NULL)
    }
  }

  log_message(sprintf("  Generated %d viral figures", length(figures)))
  figures
}


# ==============================================================================
# 15. NETWORK NON-RANDOMNESS FIGURES
# ==============================================================================

#' Generate network non-randomness visualizations
#'
#' Creates figures demonstrating that TCR networks have non-random topological
#' structure by visualizing z-scores from null model comparisons
#' (observed vs Erdos-Renyi random graphs).
#'
#' @param unified_df Unified metrics dataframe with z_* columns
#' @param cfg Configuration list
#' @param output_dir Output directory for figures
#' @return List with paths to generated figures
#' @export
generate_network_nonrandomness_figures <- function(unified_df, cfg, output_dir = NULL) {

  log_message("Generating network non-randomness figures...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$viz_dir, "network_nonrandomness")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  figures <- list()

  # ---- Identify available z-score and p-value columns ----
  z_cols <- grep("^z_", colnames(unified_df), value = TRUE)
  p_cols <- grep("^p_", colnames(unified_df), value = TRUE)

  if (length(z_cols) == 0) {
    log_warning("No z-score columns found - skipping non-randomness figures")
    return(figures)
  }

  log_message(sprintf("  Found %d z-score metrics: %s",
                      length(z_cols), paste(z_cols, collapse = ", ")))

  # Curated key metrics for per-outcome violins

  key_z_metrics <- intersect(
    c("z_modularity", "z_transitivity", "z_mean_local_clustering",
      "z_giant_comp_frac", "z_n_communities", "z_degree_entropy",
      "z_assortativity", "z_density", "z_max_kcore"),
    z_cols
  )

  # Color palettes
  outcome_colors <- OUTCOME_COLORS
  tissue_colors <- get_colors("tissue", cfg)

  # ===========================================================================
  # FIGURE 1: Z-Score Distribution Violin Plot
  # ===========================================================================

  tryCatch({
    log_message("  [1/6] Z-score distribution violin plot...")

    violin_data <- unified_df %>%
      dplyr::select(dplyr::any_of(c("sample_id", "tissue", "status_3mo")),
                    dplyr::all_of(z_cols)) %>%
      dplyr::filter(!is.na(tissue)) %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(z_cols),
        names_to = "metric",
        values_to = "z_score"
      ) %>%
      dplyr::filter(!is.na(z_score)) %>%
      dplyr::mutate(
        metric_clean = gsub("^z_", "", metric),
        metric_clean = gsub("_", " ", metric_clean),
        metric_clean = tools::toTitleCase(metric_clean),
        # Signed log10 transform to compress extreme z-scores for visualization
        z_transformed = sign(z_score) * log10(1 + abs(z_score))
      )

    if (nrow(violin_data) > 0) {
      # Custom axis breaks and labels that map back to original z-score scale
      z_breaks_orig <- c(-100, -10, -1.96, 0, 1.96, 10, 100, 1000, 10000)
      z_breaks_trans <- sign(z_breaks_orig) * log10(1 + abs(z_breaks_orig))
      z_labels <- c("-100", "-10", "-1.96", "0", "1.96", "10", "100", "1k", "10k")

      # Filter to range with data
      data_range <- range(violin_data$z_transformed, na.rm = TRUE)
      keep <- z_breaks_trans >= data_range[1] * 1.05 & z_breaks_trans <= data_range[2] * 1.05
      z_breaks_trans <- z_breaks_trans[keep]
      z_labels <- z_labels[keep]

      # Reference lines on transformed scale
      zero_trans <- 0
      sig_trans <- sign(c(-1.96, 1.96)) * log10(1 + abs(c(-1.96, 1.96)))

      p_violin <- ggplot2::ggplot(
        violin_data,
        ggplot2::aes(x = z_transformed,
                     y = reorder(metric_clean, z_transformed, FUN = median),
                     fill = tissue)
      ) +
        ggplot2::geom_violin(alpha = 0.5, scale = "width",
                             position = ggplot2::position_dodge(width = 0.8),
                             color = NA) +
        ggplot2::geom_boxplot(width = 0.15, alpha = 0.8, outlier.size = 0.3,
                              position = ggplot2::position_dodge(width = 0.8),
                              color = "grey30", linewidth = 0.3) +
        ggplot2::geom_vline(xintercept = zero_trans,
                            linetype = "dashed", color = "grey40", linewidth = 0.6) +
        ggplot2::geom_vline(xintercept = sig_trans,
                            linetype = "dotted", color = "grey60", linewidth = 0.5) +
        ggplot2::scale_fill_manual(values = tissue_colors) +
        ggplot2::scale_x_continuous(breaks = z_breaks_trans, labels = z_labels) +
        ggplot2::labs(
          x = "Z-score (signed log scale)",
          y = "",
          fill = "Tissue"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      path <- file.path(output_dir, "zscore_distribution_violin.pdf")
      save_plot(path, p_violin, width = 8, height = max(5, length(z_cols) * 0.45))
      figures$zscore_violin <- path
      log_message(sprintf("    Saved: %s", basename(path)))
    }
  }, error = function(e) {
    log_warning(sprintf("Z-score distribution violin failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 2: Proportion Significant Heatmap
  # ===========================================================================

  tryCatch({
    log_message("  [2/6] Proportion significant heatmap...")

    prop_sig_data <- purrr::map_dfr(z_cols, function(zcol) {
      unified_df %>%
        dplyr::filter(!is.na(.data[[zcol]]), !is.na(tissue)) %>%
        dplyr::group_by(tissue) %>%
        dplyr::summarise(
          metric = gsub("^z_", "", zcol),
          n_total = dplyr::n(),
          n_sig = sum(abs(.data[[zcol]]) > 1.96, na.rm = TRUE),
          prop_sig = n_sig / n_total * 100,
          mean_abs_z = mean(abs(.data[[zcol]]), na.rm = TRUE),
          .groups = "drop"
        )
    }) %>%
      dplyr::mutate(
        metric_clean = gsub("_", " ", metric),
        metric_clean = tools::toTitleCase(metric_clean)
      )

    if (nrow(prop_sig_data) > 0) {
      # Use config sequential gradient for fill
      seq_grad <- get_gradient("sequential", cfg)

      # Text color for contrast: dark on light fills, white on dark fills
      prop_sig_data <- prop_sig_data %>%
        dplyr::mutate(text_color = ifelse(prop_sig > 60, "white", "grey20"))

      p_prop <- ggplot2::ggplot(
        prop_sig_data,
        ggplot2::aes(x = tissue, y = reorder(metric_clean, prop_sig), fill = prop_sig)
      ) +
        ggplot2::geom_tile(color = "white", linewidth = 1.5) +
        ggplot2::geom_text(
          ggplot2::aes(label = sprintf("%.0f%%", prop_sig),
                       color = text_color),
          size = 3.5, fontface = "bold", show.legend = FALSE
        ) +
        ggplot2::scale_color_identity() +
        ggplot2::scale_fill_viridis_c(
          option = "D", limits = c(0, 100),
          name = "% Significant\n(|z| > 1.96)"
        ) +
        ggplot2::labs(
          x = "Tissue",
          y = ""
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_text(size = 9),
          legend.position = "right"
        )

      path <- file.path(output_dir, "proportion_significant_heatmap.pdf")
      save_plot(path, p_prop, width = 5.5, height = max(5, length(z_cols) * 0.42))
      figures$prop_significant <- path
      log_message(sprintf("    Saved: %s", basename(path)))
    }
  }, error = function(e) {
    log_warning(sprintf("Proportion significant heatmap failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 3: Z-Score Heatmap (Networks x Metrics) via pheatmap
  # ===========================================================================

  tryCatch({
    log_message("  [3/6] Z-score heatmap (networks x metrics)...")

    heatmap_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(tissue)) %>%
      dplyr::select(dplyr::any_of(c("sample_id", "timepoint", "tissue", "status_3mo")),
                    dplyr::all_of(z_cols))

    if (nrow(heatmap_df) >= 5) {
      # Create a unique network ID
      heatmap_df <- heatmap_df %>%
        dplyr::mutate(network_id = paste(sample_id,
                                         ifelse(!is.null(timepoint), timepoint, ""),
                                         tissue, sep = "_"))

      # Select top 15 z-score metrics by variance for readability
      z_variances <- sapply(z_cols, function(col) {
        var(heatmap_df[[col]], na.rm = TRUE)
      })
      z_variances <- z_variances[!is.na(z_variances) & z_variances > 0]
      top_z_cols <- names(sort(z_variances, decreasing = TRUE))[1:min(15, length(z_variances))]

      # Build matrix
      z_matrix <- heatmap_df %>%
        dplyr::select(network_id, dplyr::all_of(top_z_cols)) %>%
        tibble::column_to_rownames("network_id") %>%
        as.matrix()

      # Remove rows/cols with all NA
      z_matrix <- z_matrix[rowSums(!is.na(z_matrix)) > 0, , drop = FALSE]
      z_matrix <- z_matrix[, colSums(!is.na(z_matrix)) > 0, drop = FALSE]

      # Replace remaining NAs with 0 for clustering
      z_matrix[is.na(z_matrix)] <- 0

      # Clean column names
      colnames(z_matrix) <- gsub("^z_", "", colnames(z_matrix))
      colnames(z_matrix) <- gsub("_", " ", colnames(z_matrix))
      colnames(z_matrix) <- tools::toTitleCase(colnames(z_matrix))

      # Row annotation
      annotation_df <- heatmap_df %>%
        dplyr::select(network_id, tissue, status_3mo) %>%
        dplyr::filter(network_id %in% rownames(z_matrix)) %>%
        dplyr::distinct(network_id, .keep_all = TRUE) %>%
        tibble::column_to_rownames("network_id")

      colnames(annotation_df) <- c("Tissue", "Outcome")

      # Annotation colors
      ann_colors <- list(
        Tissue = tissue_colors,
        Outcome = outcome_colors
      )

      path <- file.path(output_dir, "zscore_heatmap_networks_metrics.pdf")
      grDevices::pdf(path, width = 12, height = min(20, max(10, nrow(z_matrix) * 0.08)))

      pheatmap::pheatmap(
        z_matrix,
        color = viridis::viridis(100, option = "D"),
        cluster_rows = TRUE,
        cluster_cols = TRUE,
        show_rownames = FALSE,
        annotation_row = annotation_df,
        annotation_colors = ann_colors,
        main = "Z-scores: Networks Deviate from Null Across Multiple Structural Dimensions",
        fontsize = 10,
        fontsize_col = 9,
        angle_col = 45,
        border_color = NA
      )

      grDevices::dev.off()
      figures$zscore_heatmap <- path
      log_message(sprintf("    Saved: %s", basename(path)))
    } else {
      log_message("    Skipped z-score heatmap: insufficient data")
    }
  }, error = function(e) {
    log_warning(sprintf("Z-score heatmap failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 4: Forest Plot of Mean Z-Scores
  # ===========================================================================

  tryCatch({
    log_message("  [4/6] Forest plot of mean z-scores...")

    forest_data <- purrr::map_dfr(z_cols, function(zcol) {
      z_vals <- unified_df[[zcol]]
      z_vals <- z_vals[!is.na(z_vals)]

      if (length(z_vals) < 3) return(NULL)

      mean_z <- mean(z_vals)
      se_z <- sd(z_vals) / sqrt(length(z_vals))

      tibble::tibble(
        metric = gsub("^z_", "", zcol),
        mean_z = mean_z,
        ci_lower = mean_z - 1.96 * se_z,
        ci_upper = mean_z + 1.96 * se_z,
        n = length(z_vals),
        p_vs_zero = tryCatch(t.test(z_vals, mu = 0)$p.value, error = function(e) NA_real_)
      )
    }) %>%
      dplyr::mutate(
        metric_clean = gsub("_", " ", metric),
        metric_clean = tools::toTitleCase(metric_clean),
        significant = !is.na(p_vs_zero) & p_vs_zero < 0.05,
        metric_clean = factor(metric_clean, levels = metric_clean[order(abs(mean_z))])
      )

    if (nrow(forest_data) > 0) {
      p_forest <- ggplot2::ggplot(
        forest_data,
        ggplot2::aes(x = mean_z, y = metric_clean)
      ) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 1) +
        ggplot2::geom_vline(xintercept = c(-1.96, 1.96), linetype = "dotted", color = "gray50") +
        ggplot2::geom_errorbarh(
          ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
          height = 0.3, linewidth = 0.8, color = "gray30"
        ) +
        ggplot2::geom_point(
          ggplot2::aes(color = significant),
          size = 3
        ) +
        ggplot2::scale_color_manual(
          values = c("TRUE" = "#440154", "FALSE" = "gray60"),
          labels = c("TRUE" = "p < 0.05", "FALSE" = "NS"),
          name = "One-sample t-test\n(H0: z = 0)"
        ) +
        ggplot2::labs(
          title = "Network Metrics Systematically Deviate from Random Expectation",
          subtitle = "Mean z-score +/- 95% CI across all networks | Red: null (z=0) | Gray: |z|=1.96",
          x = "Mean Z-score",
          y = "Network Metric"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(output_dir, "zscore_forest_plot.pdf")
      save_plot(path, p_forest, width = 10, height = max(8, nrow(forest_data) * 0.5))
      figures$forest_plot <- path
      log_message(sprintf("    Saved: %s", basename(path)))
    }
  }, error = function(e) {
    log_warning(sprintf("Forest plot failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 5: Z-Score by Outcome Violin Plots (per key metric)
  # ===========================================================================

  log_message(sprintf("  [5/6] Z-score by outcome violins (%d key metrics)...",
                      length(key_z_metrics)))

  for (z_metric in key_z_metrics) {
    tryCatch({
      metric_base <- gsub("^z_", "", z_metric)

      plot_data <- unified_df %>%
        dplyr::filter(!is.na(.data[[z_metric]]), !is.na(status_3mo), !is.na(tissue)) %>%
        dplyr::mutate(z_value = .data[[z_metric]])

      if (nrow(plot_data) < 10) next

      # Mixed-effects model test (accounts for repeated measures)
      mixed_p_z <- tryCatch(
        compute_mixed_p(plot_data, "z_value", "status_3mo"),
        error = function(e) NA_real_
      )

      p_kw <- if (!is.na(mixed_p_z)) {
        sprintf("Mixed-model p = %.4f", mixed_p_z)
      } else {
        "Mixed-model test: NA"
      }

      metric_label <- gsub("_", " ", tools::toTitleCase(metric_base))

      p_outcome <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = status_3mo, y = z_value, fill = status_3mo)
      ) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.2, fill = "white", alpha = 0.8, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
        ggplot2::geom_hline(yintercept = c(-1.96, 1.96), linetype = "dotted", color = "gray50") +
        ggplot2::scale_fill_manual(values = outcome_colors) +
        ggplot2::facet_wrap(~tissue, scales = "free_y") +
        ggplot2::labs(
          title = sprintf("Z-score: %s by Clinical Outcome", metric_label),
          subtitle = sprintf("%s | Red: null (z=0) | Gray: significance (|z|=1.96)", p_kw),
          x = "Clinical Outcome (3 months)",
          y = sprintf("Z-score (%s)", metric_label),
          fill = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, sprintf("zscore_by_outcome_%s.pdf", metric_base))
      save_plot(path, p_outcome, width = 10, height = 6)
      figures[[paste0("outcome_", metric_base)]] <- path

    }, error = function(e) {
      log_warning(sprintf("Z-score by outcome plot failed for %s: %s", z_metric, e$message))
    })
  }
  log_message(sprintf("    Saved %d per-outcome violin plots",
                      sum(grepl("^outcome_", names(figures)))))

  # ===========================================================================
  # FIGURE 6: Significance Summary Bar Chart
  # ===========================================================================

  tryCatch({
    log_message("  [6/6] Significance summary bar chart...")

    sig_summary <- purrr::map_dfr(z_cols, function(zcol) {
      z_vals <- unified_df[[zcol]]
      z_vals <- z_vals[!is.na(z_vals)]

      if (length(z_vals) < 3) return(NULL)

      tibble::tibble(
        metric = gsub("^z_", "", zcol),
        n_total = length(z_vals),
        n_sig = sum(abs(z_vals) > 1.96),
        prop_sig = n_sig / n_total * 100,
        mean_abs_z = mean(abs(z_vals))
      )
    }) %>%
      dplyr::mutate(
        metric_clean = gsub("_", " ", metric),
        metric_clean = tools::toTitleCase(metric_clean),
        metric_clean = factor(metric_clean, levels = metric_clean[order(prop_sig)])
      )

    if (nrow(sig_summary) > 0) {
      p_bar <- ggplot2::ggplot(
        sig_summary,
        ggplot2::aes(x = prop_sig, y = metric_clean, fill = mean_abs_z)
      ) +
        ggplot2::geom_col(alpha = 0.9) +
        ggplot2::geom_text(
          ggplot2::aes(label = sprintf("%.0f%% (n=%d)", prop_sig, n_total)),
          hjust = -0.1, size = 3.2
        ) +
        viridis::scale_fill_viridis(option = "D", name = "Mean |Z|") +
        ggplot2::scale_x_continuous(limits = c(0, 115), expand = c(0, 0)) +
        ggplot2::labs(
          title = "Network Non-Randomness Summary",
          subtitle = "% of networks with |z| > 1.96 (p < 0.05) vs Erdos-Renyi null model",
          x = "% Networks Significantly Non-Random",
          y = "Network Metric"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "significance_summary_bar.pdf")
      save_plot(path, p_bar, width = 10, height = max(8, nrow(sig_summary) * 0.5))
      figures$sig_summary <- path
      log_message(sprintf("    Saved: %s", basename(path)))
    }
  }, error = function(e) {
    log_warning(sprintf("Significance summary bar chart failed: %s", e$message))
  })

  log_message(sprintf("  Generated %d network non-randomness figures", length(figures)))
  figures
}


# ==============================================================================
# BASELINE COMPARISON FIGURES (Timepoint 0 only)
# ==============================================================================

#' Generate baseline (timepoint 0) figures comparing clinical outcome groups
#'
#' Creates violin + boxplot + jitter overlays at the pre-transplant baseline
#' timepoint for each metric, stratified by tissue. Uses add_bh_corrected_comparisons()
#' from utils.R for proper pairwise Wilcoxon comparisons with BH correction.
#'
#' @param plot_df Plotting dataframe with status_3mo, tissue, timepoint columns
#' @param output_dir Output directory
#' @return List of figure paths
#' @noRd
generate_baseline_figures <- function(plot_df, output_dir) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  baseline_df <- plot_df %>%
    dplyr::filter(timepoint == 0)

  if (nrow(baseline_df) < 10) {
    log_warning("  Insufficient baseline (T0) data for baseline figures")
    return(figures)
  }

  # Use residualized metrics as the primary set for baseline comparisons
  resid_metrics <- grep("_resid$", names(baseline_df), value = TRUE)
  if (length(resid_metrics) == 0) {
    # Fall back to core metrics if no residualized metrics exist
    resid_metrics <- intersect(
      c("modularity", "density", "mean_degree", "global_clust_coef",
        "n_communities", "giant_comp_frac"),
      names(baseline_df)
    )
  }

  log_message(sprintf("  Generating baseline figures for %d metrics", length(resid_metrics)))

  comparisons_list <- list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))

  for (metric in resid_metrics) {
    tryCatch({
      metric_label <- gsub("_resid$", "", metric) %>%
        gsub("_", " ", .) %>%
        tools::toTitleCase()

      # --- Pooled (both tissues) ---
      # Omnibus: mixed-model p-value (accounts for repeated measures across tissues)
      omnibus_p <- compute_mixed_p(baseline_df, metric, "status_3mo",
                                   covariates = c("tissue", "log_n_nodes"),
                                   random_effect = "sample_id")
      omnibus_label <- if (!is.na(omnibus_p)) {
        sprintf("Mixed-model omnibus p = %.3f", omnibus_p)
      } else {
        "Pre-transplant comparison by clinical outcome"
      }

      p_pooled <- ggplot2::ggplot(
        baseline_df,
        ggplot2::aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)
      ) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE, scale = "width") +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8,
                              outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 2) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = sprintf("Baseline (T0): %s", metric_label),
          subtitle = omnibus_label,
          x = "Clinical Outcome (3 months)",
          y = metric_label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons using utils function
      bh_layers <- add_bh_corrected_comparisons(
        baseline_df, metric, "status_3mo",
        comparisons = comparisons_list,
        textsize = 3.5
      )
      if (!is.null(bh_layers)) {
        for (layer in bh_layers) p_pooled <- p_pooled + layer
      }

      path_pooled <- file.path(output_dir, sprintf("baseline_%s_pooled.pdf", metric))
      save_plot(path_pooled, p_pooled, width = 8, height = 7)
      figures[[paste0("baseline_", metric, "_pooled")]] <- path_pooled

      # --- Tissue-stratified ---
      # Compute per-tissue KW omnibus p-values (T0 = one obs per patient per tissue)
      tissue_omnibus <- sapply(c("Kidney", "PBMC"), function(tis) {
        tis_df <- baseline_df %>% dplyr::filter(tissue == tis)
        tryCatch({
          kruskal.test(as.formula(paste(metric, "~ status_3mo")), data = tis_df)$p.value
        }, error = function(e) NA_real_)
      })
      tissue_omnibus_text <- paste(
        sapply(names(tissue_omnibus), function(tis) {
          if (!is.na(tissue_omnibus[tis])) {
            sprintf("%s KW p = %.3f", tis, tissue_omnibus[tis])
          } else {
            sprintf("%s: insufficient data", tis)
          }
        }), collapse = " | "
      )

      p_tissue <- ggplot2::ggplot(
        baseline_df,
        ggplot2::aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)
      ) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE, scale = "width") +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8,
                              outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue, scales = "free_y") +
        ggplot2::labs(
          title = sprintf("Baseline (T0): %s by Tissue", metric_label),
          subtitle = tissue_omnibus_text,
          x = "Clinical Outcome (3 months)",
          y = metric_label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add per-tissue BH-corrected annotations (text-based for faceted plots)
      for (tis in c("PBMC", "Kidney")) {
        tis_base <- baseline_df %>% dplyr::filter(tissue == tis)
        if (nrow(tis_base) >= 10) {
          tis_pvals <- get_bh_corrected_pvalues(tis_base, metric, "status_3mo")
          if (nrow(tis_pvals) > 0) {
            y_max <- max(tis_base[[metric]], na.rm = TRUE)
            y_range <- diff(range(tis_base[[metric]], na.rm = TRUE))
            annot_text <- paste(
              sapply(seq_len(nrow(tis_pvals)), function(i) {
                sprintf("%s vs %s: p=%s %s",
                        tis_pvals$group1[i], tis_pvals$group2[i],
                        formatC(tis_pvals$p_adj[i], format = "f", digits = 3),
                        tis_pvals$label[i])
              }), collapse = "\n"
            )
            annot_df <- data.frame(
              tissue = tis, x = 2, y = y_max + 0.05 * y_range,
              label = annot_text, stringsAsFactors = FALSE
            )
            p_tissue <- p_tissue +
              ggplot2::geom_text(
                data = annot_df,
                ggplot2::aes(x = x, y = y, label = label),
                inherit.aes = FALSE,
                size = 2.8, hjust = 0.5, vjust = 0, lineheight = 1.1
              )
          }
        }
      }

      path_tissue <- file.path(output_dir, sprintf("baseline_%s_by_tissue.pdf", metric))
      save_plot(path_tissue, p_tissue, width = 12, height = 7)
      figures[[paste0("baseline_", metric, "_tissue")]] <- path_tissue

    }, error = function(e) {
      log_warning(sprintf("    Baseline figure failed for %s: %s", metric, e$message))
    })
  }

  log_message(sprintf("  Generated %d baseline figures", length(figures)))
  figures
}


# ==============================================================================
# LONGITUDINAL SPAGHETTI PLOTS (Individual Trajectories by Outcome)
# ==============================================================================

#' Generate longitudinal spaghetti plots for key metrics
#'
#' Creates individual-trajectory (spaghetti) plots with group-average lines
#' and standard error ribbons, using categorical timepoints on the x-axis.
#' Separate plots are created per tissue with outcome-colored trajectories.
#'
#' @param plot_df Plotting dataframe with sample_id, timepoint, tissue, status_3mo
#' @param output_dir Output directory
#' @return List of figure paths
#' @noRd
generate_longitudinal_spaghetti_plots <- function(plot_df, output_dir) {

  set.seed(VISUALIZATION_SEED)
  figures <- list()

  # Focus on residualized metrics for cleaner trajectories
  resid_metrics <- grep("_resid$", names(plot_df), value = TRUE)
  if (length(resid_metrics) == 0) {
    resid_metrics <- intersect(
      c("modularity", "density", "mean_degree", "global_clust_coef",
        "n_communities", "giant_comp_frac"),
      names(plot_df)
    )
  }

  log_message(sprintf("  Generating spaghetti plots for %d metrics", length(resid_metrics)))

  for (metric in resid_metrics) {
    tryCatch({
      metric_label <- gsub("_resid$", "", metric) %>%
        gsub("_", " ", .) %>%
        tools::toTitleCase()

      for (tiss in c("PBMC", "Kidney")) {
        tiss_df <- plot_df %>% dplyr::filter(tissue == tiss)

        if (nrow(tiss_df) < 10) next

        # Ensure timepoint_factor exists
        if (!"timepoint_factor" %in% names(tiss_df)) {
          tiss_df <- tiss_df %>%
            dplyr::mutate(timepoint_factor = factor(timepoint))
        }

        # Compute per-timepoint Kruskal-Wallis p-value across outcome groups
        tp_pvals <- tiss_df %>%
          dplyr::group_by(timepoint_factor) %>%
          dplyr::summarise(
            kw_p = tryCatch({
              kruskal.test(.data[[metric]] ~ status_3mo, data = dplyr::cur_data())$p.value
            }, error = function(e) NA_real_),
            n_total = dplyr::n(),
            y_pos = max(.data[[metric]], na.rm = TRUE),
            .groups = "drop"
          ) %>%
          dplyr::mutate(
            label = dplyr::case_when(
              is.na(kw_p) ~ "",
              kw_p < 0.001 ~ "***",
              kw_p < 0.01 ~ "**",
              kw_p < 0.05 ~ "*",
              TRUE ~ "ns"
            ),
            p_label = ifelse(is.na(kw_p), "",
                             sprintf("p=%s", formatC(kw_p, format = "f", digits = 3)))
          )

        # Compute group-level summaries for n annotation
        group_n <- tiss_df %>%
          dplyr::group_by(timepoint_factor, status_3mo) %>%
          dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
          dplyr::group_by(timepoint_factor) %>%
          dplyr::summarise(
            n_label = paste(sprintf("%s=%d", substr(status_3mo, 1, 1), n), collapse = "/"),
            .groups = "drop"
          )

        p_spaghetti <- ggplot2::ggplot(
          tiss_df,
          ggplot2::aes(x = timepoint_factor, y = .data[[metric]],
                       color = status_3mo)
        ) +
          # Individual patient trajectories (faint, grouped by sample_id)
          ggplot2::geom_line(
            ggplot2::aes(group = sample_id),
            alpha = 0.15, linewidth = 0.3
          ) +
          # Group-average lines (bold)
          ggplot2::stat_summary(
            ggplot2::aes(group = status_3mo),
            fun = mean, geom = "line", linewidth = 1.6
          ) +
          # SE ribbons
          ggplot2::stat_summary(
            ggplot2::aes(group = status_3mo, fill = status_3mo),
            fun.data = safe_mean_se, geom = "ribbon", alpha = 0.12, color = NA
          ) +
          # Pointrange: mean +/- SE at each timepoint
          ggplot2::stat_summary(
            ggplot2::aes(group = status_3mo),
            fun.data = safe_mean_se, geom = "pointrange",
            position = ggplot2::position_dodge(width = 0.25),
            size = 0.5, linewidth = 0.8
          ) +
          # Per-timepoint KW p-value annotation
          ggplot2::geom_text(
            data = tp_pvals,
            ggplot2::aes(x = timepoint_factor, y = y_pos, label = p_label),
            inherit.aes = FALSE,
            vjust = -1.5, size = 3, color = "gray30"
          ) +
          # Per-timepoint sample size annotation
          ggplot2::geom_text(
            data = group_n,
            ggplot2::aes(x = timepoint_factor, y = -Inf, label = n_label),
            inherit.aes = FALSE,
            vjust = -0.5, size = 2.5, color = "gray50"
          ) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::labs(
            title = sprintf("%s: %s Trajectories", tiss, metric_label),
            subtitle = "Group means (\u00b1 SE) with per-timepoint Kruskal-Wallis tests",
            x = "Months Post-Transplant",
            y = metric_label,
            color = "Outcome",
            fill = "Outcome"
          ) +
          theme_tcr() +
          ggplot2::theme(
            legend.position = "right",
            plot.margin = ggplot2::margin(10, 10, 20, 10)
          ) +
          ggplot2::coord_cartesian(clip = "off")

        path <- file.path(output_dir,
                          sprintf("spaghetti_%s_%s.pdf", tolower(tiss), metric))
        save_plot(path, p_spaghetti, width = 10, height = 7)
        figures[[paste0("spaghetti_", tolower(tiss), "_", metric)]] <- path
      }

    }, error = function(e) {
      log_warning(sprintf("    Spaghetti plot failed for %s: %s", metric, e$message))
    })
  }

  log_message(sprintf("  Generated %d spaghetti plots", length(figures)))
  figures
}


# ==============================================================================
# BACKWARD COMPATIBILITY
# ==============================================================================

#' Run extended visualizations (backward compatibility wrapper)
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param stat_results Statistical results
#' @return List with paths to generated figures
#' @export
run_extended_visualizations <- function(cfg, unified_df, stat_results = NULL) {
  log_message("Note: run_extended_visualizations is deprecated. Using run_visualizations instead.")
  run_visualizations(cfg, unified_df, stat_results)
}
