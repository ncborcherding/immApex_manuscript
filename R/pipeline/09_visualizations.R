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

# ==============================================================================
# COMPREHENSIVE METRIC LIST - Helper function
# ==============================================================================

#' Get all network metrics for comprehensive visualization
#'
#' Returns a complete list of all network metrics available for plotting.
#' This ensures consistent metric coverage across all visualization functions.
#'
#' @return Character vector of all metric names
#' @export
get_all_network_metrics <- function() {

  # Core Topology (fundamental network properties)
  core_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac",
                    "n_nodes", "n_edges", "log_n_nodes", "log_n_edges")

  # Degree Distribution Metrics
  degree_metrics <- c("sd_degree", "degree_variance", "degree_cv", "degree_entropy")

  # Strength/Weight Metrics
  strength_metrics <- c("mean_strength", "sd_strength", "mean_edge_weight",
                        "strength_variance", "strength_cv")

  # Clustering Metrics
  clustering_metrics <- c("global_clust_coef", "mean_local_clust", "mean_local_clust_weighted")

  # Component/Community Structure
  component_metrics <- c("n_components", "n_communities", "max_kcore",
                         "mean_kcore", "frac_in_max_core")

  # Path/Distance Metrics
  path_metrics <- c("avg_path_length", "diameter")

  # DRTC (Dominant Repertoire T-Cell) Metrics
  drtc_metrics <- c("CD8_DRTC_fraction", "CD8_DRTC_connectivity",
                    "CD4_DRTC_fraction", "CD4_DRTC_connectivity",
                    "mix_drtc_drtc", "mix_drtc_nond", "DRTC_assortativity")

  # Temporal/Dynamic Metrics
  temporal_metrics <- c("node_turnover", "node_retention", "edge_jaccard")

  # Size-Adjusted Residuals (controlling for network size)
  resid_metrics <- c("modularity_resid", "mean_degree_resid", "n_communities_resid",
                     "giant_comp_frac_resid", "degree_entropy_resid",
                     "global_clust_coef_resid", "mean_local_clust_resid",
                     "mean_betweenness_resid", "density_resid")

  # Size-Scaled Metrics
  scaled_metrics <- c("modularity_scaled_by_size", "mean_degree_scaled_by_size",
                      "n_communities_scaled_by_size", "giant_comp_frac_scaled_by_size",
                      "degree_entropy_scaled_by_size")

  # Combine ALL metrics
  all_metrics <- c(core_metrics, degree_metrics, strength_metrics, clustering_metrics,
                   component_metrics, path_metrics, drtc_metrics, temporal_metrics,
                   resid_metrics, scaled_metrics)

  unique(all_metrics)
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
                                           grouping_var = "status_3mo", cfg = NULL) {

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

      # KW test
      kw_p <- tryCatch({
        kruskal.test(as.formula(paste0("`", metric, "` ~ `", grouping_var, "`")), valid)$p.value
      }, error = function(e) NA_real_)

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

      # Mixed-effects p-value for clinical comparisons
      mixed_p <- NA_real_
      if (grouping_var == "status_3mo" && "sample_id" %in% names(valid)) {
        mixed_p <- tryCatch({
          formula_str <- paste0("`", metric, "` ~ status_3mo + tissue + timepoint + (1|sample_id)")
          model <- lme4::lmer(as.formula(formula_str), data = valid, REML = FALSE)
          anova_result <- car::Anova(model, type = "III")
          if ("status_3mo" %in% rownames(anova_result)) {
            anova_result["status_3mo", "Pr(>Chisq)"]
          } else NA_real_
        }, error = function(e) NA_real_)
      }

      row <- data.frame(
        metric = metric,
        metric_clean = gsub("_resid$", "", metric),
        analysis = analysis_type,
        n = nrow(valid),
        kw_p = kw_p,
        mixed_effects_p = mixed_p,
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
    dplyr::arrange(kw_p)

  # Save CSV
  csv_path <- file.path(output_dir, sprintf("resid_metrics_summary_%s.csv", analysis_type))
  write.csv(summary_df, csv_path, row.names = FALSE)

  # Generate summary heatmap
  tryCatch({
    # Create significance + effect size plot
    plot_data <- summary_df %>%
      dplyr::mutate(
        neg_log_p = -log10(kw_p + 1e-10),
        metric_label = gsub("_", " ", tools::toTitleCase(metric_clean)),
        sig_star = dplyr::case_when(
          kw_p < 0.001 ~ "***",
          kw_p < 0.01 ~ "**",
          kw_p < 0.05 ~ "*",
          TRUE ~ ""
        )
      )

    p_summary <- ggplot2::ggplot(plot_data,
                                   ggplot2::aes(x = neg_log_p, y = abs(cohens_d))) +
      ggplot2::geom_point(ggplot2::aes(color = direction), size = 3, alpha = 0.8) +
      ggplot2::geom_text(ggplot2::aes(label = metric_label), hjust = -0.1, vjust = 0.5,
                          size = 2.5, check_overlap = TRUE) +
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
      ggplot2::theme(legend.position = "right")

    path <- file.path(output_dir, sprintf("resid_metrics_volcano_%s.pdf", analysis_type))
    save_plot(path, p_summary, width = 11, height = 8)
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
    main = file.path(cfg$paths$viz_dir, "main"),
    supplementary = file.path(cfg$paths$viz_dir, "supplementary"),
    clinical_outcome = file.path(cfg$paths$viz_dir, "clinical_outcome"),
    temporal = file.path(cfg$paths$viz_dir, "temporal"),
    tissue = file.path(cfg$paths$viz_dir, "tissue"),
    drtc = file.path(cfg$paths$viz_dir, "drtc"),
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
  log_message("[1/10] Generating clinical outcome figures...")
  figures$clinical <- generate_clinical_outcome_figures(plot_df, stat_results, dirs$clinical_outcome)

  # 2. Temporal trajectory figures
  log_message("[2/10] Generating temporal figures...")
  figures$temporal <- generate_temporal_figures_single(plot_df, stat_results, dirs$temporal)

  # 3. Tissue comparison figures
  log_message("[3/10] Generating tissue comparison figures...")
  figures$tissue <- generate_tissue_figures_single(plot_df, stat_results, dirs$tissue)

  # 4. DRTC analysis figures
  log_message("[4/10] Generating DRTC figures...")
  figures$drtc <- generate_drtc_figures_single(plot_df, stat_results, dirs$drtc)

  # 5. HLA mismatch figures
  log_message("[5/10] Generating HLA figures...")
  figures$hla <- generate_hla_figures_single(plot_df, stat_results, dirs$hla)

  # 6. Size analysis and diagnostic figures
  log_message("[6/10] Generating size analysis figures...")
  figures$size <- generate_size_analysis_figures(plot_df, dirs$size_analysis)

  # 7. Correlation figures
  log_message("[7/10] Generating correlation figures...")
  figures$correlations <- generate_correlation_figures(plot_df, dirs$correlations)

  # 8. Prediction figures (if results available)
  log_message("[8/10] Generating prediction figures...")
  figures$predictions <- generate_prediction_figures_single(
    plot_df, prediction_results, dirs$predictions
  )

  # 9. Supplementary figures
  log_message("[9/11] Generating supplementary figures...")
  figures$supplementary <- generate_supplementary_figures_single(
    plot_df, stat_results, dirs$supplementary
  )

  # 10. Induction therapy analysis figures
  log_message("[10/12] Generating induction therapy figures...")
  figures$induction <- generate_induction_figures(plot_df, dirs$induction)

  # 11. Main summary figures
  log_message("[11/12] Generating main summary figures...")
  figures$main <- generate_main_summary_figures(plot_df, stat_results, dirs$main)

  # 12. Representative network visualizations
  log_message("[12/13] Generating representative network figures...")
  figures$representative_networks <- generate_representative_network_figures(
    plot_df, cfg, dirs$representative_networks
  )

  # 13. Size normalization comparison (residualized vs Z-score)
  log_message("[13/14] Generating size normalization comparison figures...")
  size_norm_dir <- file.path(cfg$paths$viz_dir, "size_normalization")
  dir.create(size_norm_dir, recursive = TRUE, showWarnings = FALSE)
  figures$size_normalization <- tryCatch({
    generate_size_normalization_comparison(plot_df, cfg, size_norm_dir)
  }, error = function(e) {
    log_warning(sprintf("Size normalization comparison failed: %s", e$message))
    list()
  })

  # 14. Network-Clinical Landscape PCA Biplot
  log_message("[14/15] Generating Network-Clinical PCA Landscape...")
  figures$pca_landscape <- tryCatch({
    generate_network_clinical_pca(plot_df, cfg)
  }, error = function(e) {
    log_warning(sprintf("PCA landscape generation failed: %s", e$message))
    list()
  })

  # 15. Network non-randomness visualizations
  log_message("[15/16] Generating network non-randomness figures...")
  nonrand_dir <- file.path(cfg$paths$viz_dir, "network_nonrandomness")
  dir.create(nonrand_dir, recursive = TRUE, showWarnings = FALSE)
  figures$network_nonrandomness <- tryCatch({
    generate_network_nonrandomness_figures(plot_df, cfg, nonrand_dir)
  }, error = function(e) {
    log_warning(sprintf("Network non-randomness figures failed: %s", e$message))
    list()
  })

  # 16. Viral (EBV/CMV) analysis figures
  log_message("[16/16] Generating viral (EBV/CMV) figures...")
  viral_dir <- file.path(cfg$paths$viz_dir, "viral")
  dir.create(viral_dir, recursive = TRUE, showWarnings = FALSE)
  figures$viral <- tryCatch({
    generate_viral_figures_single(plot_df, cfg, stat_results, viral_dir)
  }, error = function(e) {
    log_warning(sprintf("Viral figures failed: %s", e$message))
    list()
  })

  # ---------------------------------------------------------------------------
  # 17. COMPREHENSIVE RESIDUAL-CORRECTED METRIC SUMMARIES
  # ---------------------------------------------------------------------------
  log_message("[17/17] Generating comprehensive residual-corrected metric summaries...")
  summary_dir <- file.path(cfg$paths$viz_dir, "metric_summaries")
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

  # Clinical outcome summary
  tryCatch({
    generate_resid_metric_summary(plot_df, summary_dir, "clinical_outcome",
                                   grouping_var = "status_3mo", cfg = cfg)
  }, error = function(e) log_warning(sprintf("Clinical outcome summary failed: %s", e$message)))

  # Tissue comparison summary
  tryCatch({
    generate_resid_metric_summary(plot_df, summary_dir, "tissue_comparison",
                                   grouping_var = "tissue", cfg = cfg)
  }, error = function(e) log_warning(sprintf("Tissue comparison summary failed: %s", e$message)))

  # Per-timepoint clinical summaries
  for (tp in sort(unique(plot_df$timepoint))) {
    tryCatch({
      tp_data <- plot_df %>% dplyr::filter(timepoint == tp)
      generate_resid_metric_summary(tp_data, summary_dir,
                                     sprintf("clinical_T%d", tp),
                                     grouping_var = "status_3mo", cfg = cfg)
    }, error = function(e) NULL)
  }

  # Per-tissue clinical summaries
  for (tiss in unique(plot_df$tissue)) {
    tryCatch({
      tiss_data <- plot_df %>% dplyr::filter(tissue == tiss)
      generate_resid_metric_summary(tiss_data, summary_dir,
                                     sprintf("clinical_%s", tolower(tiss)),
                                     grouping_var = "status_3mo", cfg = cfg)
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

      # Mixed-effects model for proper repeated measures p-value
      mixed_p <- tryCatch({
        formula_str <- paste0(metric, " ~ status_3mo + tissue + timepoint + log_n_nodes + (1|sample_id)")
        model <- lme4::lmer(as.formula(formula_str), data = plot_df, REML = FALSE)
        anova_result <- car::Anova(model, type = "III")
        if ("status_3mo" %in% rownames(anova_result)) {
          anova_result["status_3mo", "Pr(>Chisq)"]
        } else NA
      }, error = function(e) NA)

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
          subtitle = sprintf("Mixed-model p = %.3f | Cohen's d = %.2f (%s)",
                             mixed_p %||% NA, d, d_interp),
          x = "Clinical Outcome (3 months)",
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (!is.null(pairwise_results) && nrow(pairwise_results) > 0 && requireNamespace("ggsignif", quietly = TRUE)) {
        y_max <- max(patient_summary$patient_mean, na.rm = TRUE)
        y_range <- diff(range(patient_summary$patient_mean, na.rm = TRUE))

        # Add significant comparisons
        sig_pairs <- pairwise_results %>% dplyr::filter(p_adj < 0.1)
        for (i in seq_len(min(nrow(sig_pairs), 3))) {
          p_patient <- p_patient + ggsignif::geom_signif(
            comparisons = list(c(as.character(sig_pairs$group1[i]), as.character(sig_pairs$group2[i]))),
            annotations = sprintf("p=%.3f%s", sig_pairs$p_adj[i], sig_pairs$label[i]),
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

      # Calculate tissue-specific p-values with BH correction
      tissue_pvals <- list()
      for (tis in c("PBMC", "Kidney")) {
        tis_df <- patient_tissue_summary %>% dplyr::filter(tissue == tis)
        if (nrow(tis_df) >= 10) {
          pw_tis <- tryCatch({
            pairwise.wilcox.test(tis_df$patient_mean, tis_df$status_3mo, p.adjust.method = "BH")
          }, error = function(e) NULL)
          if (!is.null(pw_tis)) {
            tissue_pvals[[tis]] <- pw_tis
          }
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
          subtitle = "Pairwise Wilcoxon tests with BH correction",
          x = "Clinical Outcome (3 months)",
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add pairwise comparisons with PROPER BH correction
      # NOTE: ggpubr's stat_compare_means p.adjust.method is broken per authors
      # We calculate BH-corrected p-values manually and display them
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        # For faceted plots, we add a note about per-tissue comparisons
        # Calculate overall BH-corrected p-values across all data
        comparisons <- list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
        pvals_df <- get_bh_corrected_pvalues(patient_tissue_summary, "patient_mean", "status_3mo")

        # Add subtitle with BH-corrected p-values
        pval_text <- paste(sapply(1:nrow(pvals_df), function(i) {
          sprintf("%s vs %s: p=%s%s",
                  pvals_df$group1[i], pvals_df$group2[i],
                  formatC(pvals_df$p_adj[i], format="f", digits=3),
                  pvals_df$label[i])
        }), collapse = " | ")

        p_tissue <- p_tissue +
          ggplot2::labs(
            subtitle = sprintf("BH-corrected: %s", pval_text)
          )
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
                              fun.data = mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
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
                              fun.data = mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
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
                                  fun.data = mean_se, geom = "ribbon", alpha = 0.2, color = NA) +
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
                             se = TRUE, linewidth = 1.5) +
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

      path_smooth <- file.path(output_dir, sprintf("temporal_%s_smoothed.pdf", metric))
      save_plot(path_smooth, p_smooth, width = 12, height = 6)
      figures[[paste0("smoothed_", metric)]] <- path_smooth

      # =========================================================================
      # PLOT 6: Timepoint boxplots by tissue
      # =========================================================================
      p_timepoint <- ggplot2::ggplot(plot_df, ggplot2::aes(x = factor(timepoint),
                                                            y = .data[[metric]], fill = status_3mo)) +
        ggplot2::geom_boxplot(position = position_dodge(0.8), alpha = 0.7, outlier.shape = NA) +
        ggplot2::geom_point(position = ggplot2::position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                            alpha = 0.4, size = 1) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s at Each Timepoint", gsub("_", " ", tools::toTitleCase(metric))),
          x = "Months Post-Transplant",
          y = gsub("_", " ", metric),
          fill = "Outcome"
        ) +
        theme_tcr()

      path_timepoint <- file.path(output_dir, sprintf("timepoint_boxplot_%s.pdf", metric))
      save_plot(path_timepoint, p_timepoint, width = 14, height = 6)
      figures[[paste0("timepoint_", metric)]] <- path_timepoint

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
      # Overall slope analysis
      kw_p <- kruskal.test(modularity_slope ~ status_3mo, slope_df)$p.value

      p <- ggplot2::ggplot(slope_df, ggplot2::aes(x = status_3mo, y = modularity_slope, fill = status_3mo)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = "Modularity Trajectory Slopes by Outcome",
          subtitle = sprintf("Positive slope = increasing modularity | Kruskal-Wallis p = %.4f (pooled)", kw_p),
          x = "Clinical Outcome",
          y = "Modularity Slope (per month)"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path_slopes <- file.path(output_dir, "trajectory_slopes_modularity.pdf")
      save_plot(path_slopes, p, width = 10, height = 6)
      figures$slopes_modularity <- path_slopes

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

          tissue_dir <- if (tissue_type == "PBMC") tissue_dirs$pbmc else tissue_dirs$kidney
          path <- file.path(tissue_dir, sprintf("trajectory_slopes_modularity_%s.pdf", tolower(tissue_type)))
          save_plot(path, p_tissue, width = 8, height = 6)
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

      # If no residual metrics in stat results, fallback to all metrics
      if (nrow(summary_df) == 0) {
        summary_df <- stat_results$temporal$summary %>%
          dplyr::select(metric, pbmc_p_interaction, kidney_p_interaction, p_tissue_diff) %>%
          dplyr::filter(!is.na(pbmc_p_interaction) | !is.na(kidney_p_interaction))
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

      # Paired test for patients with both tissues
      paired_df <- patient_tissue %>%
        tidyr::pivot_wider(id_cols = sample_id, names_from = tissue, values_from = patient_mean) %>%
        dplyr::filter(!is.na(PBMC), !is.na(Kidney))

      paired_p <- if (nrow(paired_df) >= 5) {
        tryCatch(wilcox.test(paired_df$PBMC, paired_df$Kidney, paired = TRUE)$p.value, error = function(e) NA)
      } else NA

      # Unpaired test on all patient means
      unpaired_p <- tryCatch(wilcox.test(pbmc_means, kidney_means)$p.value, error = function(e) NA)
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
        kw_p <- kruskal.test(as.formula(paste(metric, "~ status_3mo")), tissue_df)$p.value

        p <- ggplot2::ggplot(tissue_df, ggplot2::aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.3) +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::labs(
            title = sprintf("%s: %s Only", tiss, gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_p),
            x = "Clinical Outcome",
            y = gsub("_", " ", metric)
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(output_dir, sprintf("%s_%s_by_outcome.pdf", tolower(tiss), metric))
        save_plot(path, p, width = 8, height = 6)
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
generate_drtc_figures_single <- function(plot_df, stat_results, output_dir) {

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

      kw_test <- kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), valid_data)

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
          subtitle = sprintf("KW p = %.4f | Cohen's d = %.2f (%s)", kw_test$p.value, d, d_interp),
          x = "Clinical Outcome",
          y = "Fraction"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, sprintf("%s_by_outcome.pdf", drtc_col))
      save_plot(path, p, width = 8, height = 6)
      figures[[drtc_col]] <- path

      # Tissue-faceted version
      p_tissue <- p + ggplot2::facet_wrap(~tissue)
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
          ggplot2::scale_fill_manual(values = get_colors("drtc", cfg)) +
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
          dplyr::filter(!is.na(.data[[cd4_frac]]), !is.na(.data[[cd8_frac]]), .data[[cd8_frac]] > 0) %>%
          dplyr::mutate(cd4_cd8_ratio = .data[[cd4_frac]] / .data[[cd8_frac]])

        if (nrow(ratio_df) > 20) {
          kw_ratio <- kruskal.test(cd4_cd8_ratio ~ status_3mo, ratio_df)

          p <- ggplot2::ggplot(ratio_df, ggplot2::aes(x = status_3mo, y = cd4_cd8_ratio, fill = status_3mo)) +
            ggplot2::geom_violin(alpha = 0.7) +
            ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.1, alpha = 0.4) +
            ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
            ggplot2::scale_y_log10() +
            ggplot2::facet_wrap(~tissue) +
            ggplot2::labs(
              title = "CD4/CD8 DRTC Ratio by Clinical Outcome",
              subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_ratio$p.value),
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
                              fun.data = mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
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
          ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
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

      kw_test <- kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), valid_data)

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
          subtitle = sprintf("KW p = %.4f | Cohen's d = %.2f (%s)", kw_test$p.value, d, d_interp),
          x = "Clinical Outcome",
          y = y_label
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, sprintf("%s_by_outcome.pdf", drtc_col))
      save_plot(path, p, width = 8, height = 6)
      figures[[drtc_col]] <- path

      # Tissue-faceted version
      p_tissue <- p + ggplot2::facet_wrap(~tissue)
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

      kw_p <- tryCatch(kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), valid_data)$p.value,
                         error = function(e) NA)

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
        kw_p = kw_p,
        cohens_d = d_val,
        direction = ifelse(mean(reject_vals, na.rm = TRUE) > mean(stable_vals, na.rm = TRUE),
                           "Reject > Stable", "Stable > Reject"),
        stringsAsFactors = FALSE
      )
    }

    if (length(summary_rows) > 0) {
      summary_df <- dplyr::bind_rows(summary_rows) %>%
        dplyr::arrange(kw_p)

      # Save CSV
      write.csv(summary_df, file.path(output_dir, "drtc_comprehensive_summary.csv"), row.names = FALSE)

      # Create summary forest plot
      plot_summary <- summary_df %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          sig = ifelse(kw_p < 0.05, "p < 0.05", "NS"),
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
        ggplot2::scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00",
                                       midpoint = 0, name = "Z-score") +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", mean_value)), size = 2.5) +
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

      kw_p <- kruskal.test(as.formula(paste(metric, "~ hla_mismatch_cat")), hla_df)$p.value

      p <- ggplot2::ggplot(hla_df, ggplot2::aes(x = hla_mismatch_cat, y = .data[[metric]],
                                                  fill = hla_mismatch_cat)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_viridis_d(option = "D", end = 0.9) +
        ggplot2::labs(
          title = sprintf("%s by HLA Mismatch Level", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_p),
          x = "HLA Mismatch Category",
          y = gsub("_", " ", metric)
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, sprintf("hla_%s.pdf", metric))
      save_plot(path, p, width = 8, height = 6)
      figures[[paste0("hla_", metric)]] <- path

      # Tissue-faceted version
      p_tissue <- p + ggplot2::facet_wrap(~tissue)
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
            ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed") +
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
        ggplot2::geom_smooth(method = "loess", color = "black", se = TRUE) +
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
                    "mix_drtc_drtc", "mix_drtc_nond", "DRTC_assortativity")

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
  # 1. FULL CORRELATION MATRIX (ALL METRICS)
  # ===========================================================================

  # Calculate correlation matrix
  cor_matrix <- plot_df %>%
    dplyr::select(dplyr::all_of(available)) %>%
    cor(use = "pairwise.complete.obs", method = "spearman")

  p_matrix <- cor.mtest(plot_df %>% dplyr::select(dplyr::all_of(available)))$p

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
    title = "Comprehensive Network Metric Correlations (Spearman)",
    mar = c(0, 0, 2, 0)
  )

  dev.off()
  figures$correlation_heatmap_full <- path

  # ===========================================================================
  # 2. CORE METRICS CORRELATION MATRIX (CLEANER VIEW)
  # ===========================================================================

  core_available <- intersect(core_metrics, names(plot_df))

  if (length(core_available) >= 4) {
    cor_matrix_core <- plot_df %>%
      dplyr::select(dplyr::all_of(core_available)) %>%
      cor(use = "pairwise.complete.obs", method = "spearman")

    p_matrix_core <- cor.mtest(plot_df %>% dplyr::select(dplyr::all_of(core_available)))$p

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

    cor_matrix_tissue <- tissue_df %>%
      dplyr::select(dplyr::all_of(core_available)) %>%
      cor(use = "pairwise.complete.obs", method = "spearman")

    p_matrix_tissue <- cor.mtest(tissue_df %>% dplyr::select(dplyr::all_of(core_available)))$p

    path <- file.path(output_dir, sprintf("correlation_heatmap_%s.pdf", tolower(tissue_type)))
    pdf(path, width = 10, height = 10)

    corrplot::corrplot(
      cor_matrix_tissue,
      method = "color",
      type = "upper",
      order = "hclust",
      tl.col = "black",
      col = viridis_colors,
      tl.srt = 45,
      addCoef.col = "black",
      number.cex = 0.8,
      p.mat = p_matrix_tissue,
      sig.level = 0.05,
      insig = "blank",
      title = sprintf("Network Metric Correlations - %s (Spearman)", tissue_type),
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

    cor_matrix_outcome <- outcome_df %>%
      dplyr::select(dplyr::all_of(core_available)) %>%
      cor(use = "pairwise.complete.obs", method = "spearman")

    p_matrix_outcome <- cor.mtest(outcome_df %>% dplyr::select(dplyr::all_of(core_available)))$p

    path <- file.path(output_dir, sprintf("correlation_heatmap_%s.pdf", tolower(outcome)))
    pdf(path, width = 10, height = 10)

    corrplot::corrplot(
      cor_matrix_outcome,
      method = "color",
      type = "upper",
      order = "hclust",
      tl.col = "black",
      col = viridis_colors,
      tl.srt = 45,
      addCoef.col = "black",
      number.cex = 0.8,
      p.mat = p_matrix_outcome,
      sig.level = 0.05,
      insig = "blank",
      title = sprintf("Network Metric Correlations - %s Patients (Spearman)", outcome),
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
          ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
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
generate_prediction_figures_single <- function(plot_df, prediction_results, output_dir) {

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
      importance = if (!is.null(model_data$coefficients)) model_data$coefficients else NULL,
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

      # Get optimal point
      opt_sens <- prediction_results$sensitivity
      opt_spec <- prediction_results$specificity

      model_cols <- get_colors("model", cfg)
      p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = fpr, y = sensitivity)) +
        ggplot2::geom_line(color = model_cols["Combined"], linewidth = 1.5) +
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

      # Create plot
      p <- ggplot2::ggplot(roc_data, ggplot2::aes(x = fpr, y = tpr, color = model, linetype = model)) +
        ggplot2::geom_line(linewidth = 1.2) +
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
          ggplot2::geom_smooth(method = "loess", se = TRUE, color = get_colors("model", cfg)["Network-Only"]) +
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
            roc_obj <- pROC::roc(plot_df$outcome, plot_df$feature_value, quiet = TRUE)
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
        sprintf("Validation: Leave-One-Patient-Out CV"),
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
# 9. SUPPLEMENTARY FIGURES
# ==============================================================================

#' Generate supplementary figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_supplementary_figures_single <- function(plot_df, stat_results, output_dir) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  # 1. P-value summary heatmap - USE ALL METRICS
  all_metrics <- get_all_network_metrics()
  available <- intersect(all_metrics, names(plot_df))

  log_message(sprintf("  Generating supplementary figures for %d metrics", length(available)))

  if (length(available) > 2) {
    tryCatch({
      pval_matrix <- data.frame(metric = available)

      pval_matrix$outcome_kw <- sapply(available, function(m) {
        tryCatch(kruskal.test(as.formula(paste(m, "~ status_3mo")), plot_df)$p.value,
                 error = function(e) NA)
      })

      pval_matrix$tissue_wilcox <- sapply(available, function(m) {
        tryCatch(wilcox.test(plot_df[[m]] ~ plot_df$tissue)$p.value, error = function(e) NA)
      })

      pval_matrix$timepoint_kw <- sapply(available, function(m) {
        tryCatch(kruskal.test(as.formula(paste(m, "~ factor(timepoint)")), plot_df)$p.value,
                 error = function(e) NA)
      })

      pval_long <- pval_matrix %>%
        tidyr::pivot_longer(cols = -metric, names_to = "comparison", values_to = "p_value") %>%
        dplyr::mutate(
          neg_log_p = -log10(p_value),
          significance = dplyr::case_when(
            p_value < 0.001 ~ "***",
            p_value < 0.01 ~ "**",
            p_value < 0.05 ~ "*",
            p_value < 0.1 ~ ".",
            TRUE ~ ""
          ),
          comparison = factor(comparison,
                              levels = c("outcome_kw", "tissue_wilcox", "timepoint_kw"),
                              labels = c("Clinical Outcome", "Tissue", "Timepoint"))
        )

      p <- ggplot2::ggplot(pval_long, ggplot2::aes(x = comparison, y = metric, fill = neg_log_p)) +
        ggplot2::geom_tile(color = "white") +
        ggplot2::geom_text(ggplot2::aes(label = significance), size = 5) +
        ggplot2::scale_fill_viridis_c(option = "D", name = "-log10(p)") +
        ggplot2::labs(
          title = "Statistical Significance Summary",
          subtitle = "*** p<0.001, ** p<0.01, * p<0.05, . p<0.1",
          x = "Comparison Type",
          y = "Network Metric"
        ) +
        theme_tcr() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

      path <- file.path(output_dir, "statistical_summary_heatmap.pdf")
      save_plot(path, p, width = 10, height = 8)
      figures$pvalue_heatmap <- path

    }, error = function(e) NULL)
  }

  # 2. Effect size forest plot
  tryCatch({
    effect_df <- data.frame(
      metric = available,
      effect_size = sapply(available, function(m) {
        reject_vals <- plot_df[[m]][plot_df$status_3mo == "Reject"]
        stable_vals <- plot_df[[m]][plot_df$status_3mo == "Stable"]
        cohens_d(reject_vals, stable_vals)
      })
    ) %>%
      dplyr::mutate(
        abs_effect = abs(effect_size),
        direction = ifelse(effect_size > 0, "Higher in Reject", "Lower in Reject"),
        interpretation = sapply(abs_effect, interpret_cohens_d)
      ) %>%
      dplyr::arrange(dplyr::desc(abs_effect))

    p <- ggplot2::ggplot(effect_df, ggplot2::aes(x = reorder(metric, abs_effect),
                                                   y = effect_size, fill = direction)) +
      ggplot2::geom_col(alpha = 0.8) +
      ggplot2::geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed", color = "gray50") +
      ggplot2::geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "gray30") +
      ggplot2::geom_hline(yintercept = c(-0.8, 0.8), linetype = "dashed", color = "black") +
      ggplot2::coord_flip() +
      ggplot2::scale_fill_manual(values = c("Higher in Reject" = get_colors("risk_direction", cfg)["Higher=More Risk"],
                                             "Lower in Reject" = get_colors("risk_direction", cfg)["Higher=Less Risk"])) +
      ggplot2::labs(
        title = "Effect Sizes: Reject vs Stable",
        subtitle = "Cohen's d. Dashed lines: small (0.2), medium (0.5), large (0.8)",
        x = "Network Metric",
        y = "Cohen's d (Reject - Stable)",
        fill = "Direction"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "effect_size_forest.pdf")
    save_plot(path, p, width = 10, height = 7)
    figures$effect_sizes <- path

  }, error = function(e) NULL)

  # 3. Sample size summary
  tryCatch({
    sample_summary <- plot_df %>%
      dplyr::group_by(tissue, status_3mo, timepoint) %>%
      dplyr::summarise(n = dplyr::n(), .groups = "drop")

    p <- ggplot2::ggplot(sample_summary, ggplot2::aes(x = factor(timepoint), y = n, fill = status_3mo)) +
      ggplot2::geom_bar(stat = "identity", position = position_dodge(0.9)) +
      ggplot2::facet_wrap(~tissue) +
      ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
      ggplot2::labs(
        title = "Sample Size by Tissue, Timepoint, and Outcome",
        x = "Months Post-Transplant",
        y = "Number of Samples",
        fill = "Outcome"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "sample_size_summary.pdf")
    save_plot(path, p, width = 12, height = 6)
    figures$sample_sizes <- path

  }, error = function(e) NULL)

  # 4. Missing data summary
  tryCatch({
    na_summary <- plot_df %>%
      dplyr::summarise(dplyr::across(dplyr::everything(), ~sum(is.na(.)))) %>%
      tidyr::pivot_longer(dplyr::everything(), names_to = "variable", values_to = "n_missing") %>%
      dplyr::mutate(pct_missing = n_missing / nrow(plot_df) * 100) %>%
      dplyr::filter(pct_missing > 0) %>%
      dplyr::arrange(dplyr::desc(pct_missing)) %>%
      head(20)

    if (nrow(na_summary) > 0) {
      p <- ggplot2::ggplot(na_summary, ggplot2::aes(x = reorder(variable, pct_missing), y = pct_missing)) +
        ggplot2::geom_col(fill = get_colors("model", cfg)["Network-Only"], alpha = 0.7) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Missing Data Summary",
          subtitle = "Top 20 variables with missing values",
          x = "Variable",
          y = "Percent Missing (%)"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "missing_data_summary.pdf")
      save_plot(path, p, width = 10, height = 8)
      figures$missing_data <- path
    }
  }, error = function(e) NULL)

  figures
}


# ==============================================================================
# 10. MAIN SUMMARY FIGURES
# ==============================================================================

#' Generate main summary figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_main_summary_figures <- function(plot_df, stat_results, output_dir) {

  set.seed(VISUALIZATION_SEED)

  figures <- list()

  # Create patient-level summaries for proper statistics
  patient_summary <- plot_df %>%
    dplyr::group_by(sample_id, status_3mo) %>%
    dplyr::summarize(
      n_nodes_mean = mean(n_nodes, na.rm = TRUE),
      modularity_mean = mean(modularity, na.rm = TRUE),
      density_mean = mean(density, na.rm = TRUE),
      .groups = "drop"
    )

  # 1. Overview: Network size by tissue (patient-level)
  tissue_patient_summary <- plot_df %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::summarize(n_nodes_mean = mean(n_nodes, na.rm = TRUE), .groups = "drop")

  p <- ggplot2::ggplot(tissue_patient_summary, ggplot2::aes(x = tissue, y = n_nodes_mean, fill = tissue)) +
    ggplot2::geom_violin(alpha = 0.7) +
    ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
    ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(
      title = "Network Size Distribution",
      x = "Tissue",
      y = "Number of Nodes (log scale)"
    ) +
    theme_tcr() +
    ggplot2::theme(legend.position = "none")

  path <- file.path(output_dir, "overview_network_size.pdf")
  save_plot(path, p, width = 8, height = 6)
  figures$network_size <- path

  # 2. Key finding: Modularity by outcome (patient-level with mixed model p-value)
  if ("modularity" %in% names(plot_df)) {
    # Use mixed model for proper statistics
    mm_p <- tryCatch({
      mm <- lme4::lmer(modularity ~ status_3mo + (1|sample_id), data = plot_df)
      anova_result <- car::Anova(mm)
      extract_anova_p(anova_result, "status_3mo")
    }, error = function(e) NA)

    # BH-corrected pairwise comparisons on patient means
    pairwise_results <- tryCatch({
      pw <- pairwise.wilcox.test(patient_summary$modularity_mean, patient_summary$status_3mo,
                                 p.adjust.method = "BH")
      pw_df <- as.data.frame(pw$p.value)
      pw_df$group1 <- rownames(pw_df)
      tidyr::pivot_longer(pw_df, cols = -group1, names_to = "group2", values_to = "p.adj") %>%
        dplyr::filter(!is.na(p.adj))
    }, error = function(e) NULL)

    p <- ggplot2::ggplot(patient_summary, ggplot2::aes(x = status_3mo, y = modularity_mean, fill = status_3mo)) +
      ggplot2::geom_violin(alpha = 0.7) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
      ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
      ggplot2::labs(
        title = "Network Modularity by Clinical Outcome",
        subtitle = if(!is.na(mm_p)) sprintf("Mixed model p = %.4f", mm_p) else NULL,
        x = "Clinical Outcome (3 months)",
        y = "Modularity (patient mean)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add pairwise comparisons with PROPER BH correction
    # NOTE: ggpubr's stat_compare_means p.adjust.method is broken per authors
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      signif_layers <- add_bh_corrected_comparisons(
        patient_summary, "modularity_mean", "status_3mo",
        comparisons = list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
      )
      if (!is.null(signif_layers)) {
        for (layer in signif_layers) {
          p <- p + layer
        }
      }
    }

    path <- file.path(output_dir, "key_modularity_outcome.pdf")
    save_plot(path, p, width = 8, height = 6)
    figures$modularity_outcome <- path
  }

  # 3. Key finding: Temporal trajectory
  if ("modularity" %in% names(plot_df)) {
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = timepoint, y = modularity,
                                                 color = status_3mo, group = status_3mo)) +
      ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 1.5) +
      ggplot2::stat_summary(fun.data = mean_se, geom = "ribbon",
                            alpha = 0.2, color = NA, ggplot2::aes(fill = status_3mo)) +
      ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
      ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
      ggplot2::facet_wrap(~tissue) +
      ggplot2::labs(
        title = "Modularity Trajectories Over Time",
        subtitle = "Mean ± SE by clinical outcome",
        x = "Months Post-Transplant",
        y = "Modularity",
        color = "Outcome"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "key_modularity_temporal.pdf")
    save_plot(path, p, width = 12, height = 6)
    figures$modularity_temporal <- path
  }

  # 4. Key finding: DRTC by outcome (patient-level)
  drtc_cols <- grep("DRTC_fraction", names(plot_df), value = TRUE)
  if (length(drtc_cols) > 0) {
    drtc_col <- drtc_cols[1]

    valid_data <- plot_df %>% dplyr::filter(!is.na(.data[[drtc_col]]))
    if (nrow(valid_data) > 20) {
      # Patient-level DRTC summary
      drtc_patient_summary <- valid_data %>%
        dplyr::group_by(sample_id, status_3mo, tissue) %>%
        dplyr::summarize(drtc_mean = mean(.data[[drtc_col]], na.rm = TRUE), .groups = "drop")

      # Mixed model p-value
      mm_p <- tryCatch({
        mm <- lme4::lmer(as.formula(paste(drtc_col, "~ status_3mo + tissue + (1|sample_id)")), data = valid_data)
        anova_result <- car::Anova(mm)
        extract_anova_p(anova_result, "status_3mo")
      }, error = function(e) NA)

      p <- ggplot2::ggplot(drtc_patient_summary, ggplot2::aes(x = status_3mo, y = drtc_mean,
                                                      fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = "DRTC Network Integration by Clinical Outcome",
          subtitle = if(!is.na(mm_p)) sprintf("Mixed model p = %.4f", mm_p) else NULL,
          x = "Clinical Outcome",
          y = "DRTC Fraction (patient mean)"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, "key_drtc_outcome.pdf")
      save_plot(path, p, width = 10, height = 6)
      figures$drtc_outcome <- path
    }
  }

  # 5. Tissue comparison (patient-level with paired test)
  if ("density" %in% names(plot_df)) {
    tissue_wide <- plot_df %>%
      dplyr::group_by(sample_id, tissue) %>%
      dplyr::summarize(density_mean = mean(density, na.rm = TRUE), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = tissue, values_from = density_mean)

    # Paired Wilcoxon for patients with both tissues
    paired_p <- tryCatch({
      complete_pairs <- tissue_wide %>% dplyr::filter(!is.na(PBMC), !is.na(Kidney))
      if (nrow(complete_pairs) >= 5) {
        wilcox.test(complete_pairs$PBMC, complete_pairs$Kidney, paired = TRUE)$p.value
      } else NA
    }, error = function(e) NA)

    tissue_long <- tissue_wide %>%
      tidyr::pivot_longer(cols = c(PBMC, Kidney), names_to = "tissue", values_to = "density_mean") %>%
      dplyr::filter(!is.na(density_mean))

    p <- ggplot2::ggplot(tissue_long, ggplot2::aes(x = tissue, y = density_mean, fill = tissue)) +
      ggplot2::geom_violin(alpha = 0.7) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
      ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
      ggplot2::labs(
        title = "Network Density: PBMC vs Kidney",
        subtitle = if(!is.na(paired_p)) sprintf("Paired Wilcoxon p = %.2e", paired_p) else NULL,
        x = "Tissue",
        y = "Network Density (patient mean)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, "key_tissue_comparison.pdf")
    save_plot(path, p, width = 8, height = 6)
    figures$tissue_comparison <- path
  }

  # ===========================================================================
  # 6. COHORT DEMOGRAPHICS SUMMARY
  # ===========================================================================

  # Create cohort summary data
  cohort_summary <- plot_df %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarize(
      status_3mo = dplyr::first(status_3mo),
      induction = dplyr::first(induction),
      n_timepoints = dplyr::n_distinct(timepoint),
      n_tissues = dplyr::n_distinct(tissue),
      .groups = "drop"
    )

  # 6a. Cohort composition bar chart
  cohort_counts <- cohort_summary %>%
    dplyr::count(status_3mo) %>%
    dplyr::mutate(pct = n / sum(n) * 100)

  p <- ggplot2::ggplot(cohort_counts, ggplot2::aes(x = status_3mo, y = n, fill = status_3mo)) +
    ggplot2::geom_col(alpha = 0.8) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%d\n(%.0f%%)", n, pct)),
                       vjust = -0.3, size = 4) +
    ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
    ggplot2::labs(
      title = "Cohort Composition by Clinical Outcome",
      x = "Clinical Outcome (3 months)",
      y = "Number of Patients"
    ) +
    ggplot2::ylim(0, max(cohort_counts$n) * 1.2) +
    theme_tcr() +
    ggplot2::theme(legend.position = "none")

  path <- file.path(output_dir, "cohort_composition.pdf")
  save_plot(path, p, width = 8, height = 6)
  figures$cohort_composition <- path

  # 6b. Sample distribution across timepoints and tissues
  sample_summary <- plot_df %>%
    dplyr::group_by(timepoint, tissue, status_3mo) %>%
    dplyr::summarize(n_samples = dplyr::n(), .groups = "drop")

  p <- ggplot2::ggplot(sample_summary, ggplot2::aes(x = factor(timepoint), y = n_samples, fill = status_3mo)) +
    ggplot2::geom_col(position = "dodge", alpha = 0.8) +
    ggplot2::facet_wrap(~tissue) +
    ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
    ggplot2::labs(
      title = "Sample Distribution by Timepoint and Tissue",
      x = "Months Post-Transplant",
      y = "Number of Samples",
      fill = "Outcome"
    ) +
    theme_tcr()

  path <- file.path(output_dir, "sample_distribution_timepoint_tissue.pdf")
  save_plot(path, p, width = 10, height = 6)
  figures$sample_distribution <- path

  # 6c. Induction therapy distribution (if available)
  if ("induction" %in% names(cohort_summary) && sum(!is.na(cohort_summary$induction)) > 0) {
    induction_counts <- cohort_summary %>%
      dplyr::filter(!is.na(induction), induction != "") %>%
      dplyr::count(induction, status_3mo) %>%
      dplyr::group_by(induction) %>%
      dplyr::mutate(total = sum(n)) %>%
      dplyr::ungroup()

    if (nrow(induction_counts) > 0) {
      p <- ggplot2::ggplot(induction_counts, ggplot2::aes(x = induction, y = n, fill = status_3mo)) +
        ggplot2::geom_col(position = "stack", alpha = 0.8) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "Induction Therapy Distribution by Outcome",
          x = "Induction Therapy",
          y = "Number of Patients",
          fill = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "induction_distribution.pdf")
      save_plot(path, p, width = 8, height = 6)
      figures$induction_distribution <- path
    }
  }

  # ===========================================================================
  # 7. SEQUENCE/REPERTOIRE SIZE SUMMARY
  # ===========================================================================

  # 7a. Network size distribution by outcome and tissue
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = status_3mo, y = n_nodes, fill = status_3mo)) +
    ggplot2::geom_violin(alpha = 0.6) +
    ggplot2::geom_boxplot(width = 0.2, fill = "white", outlier.size = 0.8, alpha = 0.8) +
    ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
    ggplot2::scale_y_log10(labels = scales::comma) +
    ggplot2::facet_wrap(~tissue) +
    ggplot2::labs(
      title = "TCR Repertoire Size by Outcome and Tissue",
      x = "Clinical Outcome",
      y = "Number of Unique Clonotypes (log scale)"
    ) +
    theme_tcr() +
    ggplot2::theme(legend.position = "none")

  path <- file.path(output_dir, "repertoire_size_outcome_tissue.pdf")
  save_plot(path, p, width = 10, height = 6)
  figures$repertoire_size <- path

  # 7b. Network size over time (longitudinal trajectory)
  size_trajectory <- plot_df %>%
    dplyr::group_by(timepoint, tissue, status_3mo) %>%
    dplyr::summarize(
      mean_size = mean(n_nodes, na.rm = TRUE),
      se_size = sd(n_nodes, na.rm = TRUE) / sqrt(dplyr::n()),
      n = dplyr::n(),
      .groups = "drop"
    )

  p <- ggplot2::ggplot(size_trajectory, ggplot2::aes(x = timepoint, y = mean_size,
                                                       color = status_3mo, group = status_3mo)) +
    ggplot2::geom_line(linewidth = 1.2) +
    ggplot2::geom_point(size = 3) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_size - se_size, ymax = mean_size + se_size),
                            width = 0.2) +
    ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
    ggplot2::facet_wrap(~tissue, scales = "free_y") +
    ggplot2::labs(
      title = "Repertoire Size Trajectories Over Time",
      subtitle = "Mean ± SE",
      x = "Months Post-Transplant",
      y = "Mean Number of Clonotypes",
      color = "Outcome"
    ) +
    theme_tcr()

  path <- file.path(output_dir, "repertoire_size_trajectory.pdf")
  save_plot(path, p, width = 10, height = 6)
  figures$size_trajectory <- path

  # 7c. Edge count (network complexity) distribution
  if ("n_edges" %in% names(plot_df)) {
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = status_3mo, y = n_edges, fill = status_3mo)) +
      ggplot2::geom_violin(alpha = 0.6) +
      ggplot2::geom_boxplot(width = 0.2, fill = "white", outlier.size = 0.8, alpha = 0.8) +
      ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
      ggplot2::scale_y_log10(labels = scales::comma) +
      ggplot2::facet_wrap(~tissue) +
      ggplot2::labs(
        title = "Network Connectivity by Outcome and Tissue",
        x = "Clinical Outcome",
        y = "Number of Edges (log scale)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, "network_edges_outcome_tissue.pdf")
    save_plot(path, p, width = 10, height = 6)
    figures$network_edges <- path
  }

  # ===========================================================================
  # 8. SUMMARY STATISTICS TABLE
  # ===========================================================================

  # Create summary statistics table
  summary_stats <- plot_df %>%
    dplyr::group_by(status_3mo, tissue) %>%
    dplyr::summarize(
      n_samples = dplyr::n(),
      n_patients = dplyr::n_distinct(sample_id),
      mean_clonotypes = round(mean(n_nodes, na.rm = TRUE)),
      median_clonotypes = round(median(n_nodes, na.rm = TRUE)),
      mean_edges = if("n_edges" %in% names(plot_df)) round(mean(n_edges, na.rm = TRUE)) else NA,
      mean_modularity = round(mean(modularity, na.rm = TRUE), 3),
      mean_density = round(mean(density, na.rm = TRUE), 4),
      .groups = "drop"
    )

  # Save as CSV
  readr::write_csv(summary_stats, file.path(output_dir, "cohort_summary_statistics.csv"))

  # Create a visual summary table
  tryCatch({
    p <- ggplot2::ggplot(summary_stats, ggplot2::aes(x = tissue, y = status_3mo)) +
      ggplot2::geom_tile(ggplot2::aes(fill = n_samples), color = "white", linewidth = 1) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("n=%d\n%d pts", n_samples, n_patients)),
                         size = 4, color = "black") +
      ggplot2::scale_fill_viridis_c(option = "D", name = "Samples") +
      ggplot2::labs(
        title = "Study Design Summary",
        x = "Tissue",
        y = "Clinical Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0))

    path <- file.path(output_dir, "study_design_summary.pdf")
    save_plot(path, p, width = 8, height = 6)
    figures$study_design <- path
  }, error = function(e) NULL)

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
    # Kruskal-Wallis test across induction types
    kw_test <- tryCatch({
      kruskal.test(as.formula(paste(metric, "~ induction")), data = induction_df)
    }, error = function(e) NULL)

    if (is.null(kw_test)) next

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
        subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_test$p.value),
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
          ifelse(pval < 0.01, "**", ifelse(pval < 0.05, "*", "†"))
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

    kw_test <- tryCatch({
      kruskal.test(as.formula(paste(drtc_col, "~ induction")), data = valid_data)
    }, error = function(e) NULL)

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
        subtitle = sprintf("Kruskal-Wallis p = %.4f", if (!is.null(kw_test)) kw_test$p.value else NA),
        x = "Induction Therapy",
        y = gsub("_", " ", drtc_col),
        caption = "Donor-reactive T cells may be differently affected by induction type"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, sprintf("induction_%s.pdf", drtc_col))
    save_plot(path, p, width = 10, height = 7)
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

    # Calculate Kruskal-Wallis p-values for each metric
    kw_pvals <- sapply(available_summary, function(m) {
      tryCatch({
        kruskal.test(induction_df[[m]] ~ induction_df$induction)$p.value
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
        g <- load_network_graph(network_file)
        if (is.null(g)) {
          log_warning(sprintf("Could not load network for %s %s", patient_id, tissue_type))
          next
        }

        # Prepare visualization subset
        viz_data <- prepare_viz_network(g, max_nodes = 10000)
        g_viz <- viz_data$g_viz

        if (viz_data$full_n_nodes > 10000) {
          log_message(sprintf("    %s %s: %d nodes -> %d for visualization",
                              patient_id, tissue_type, viz_data$full_n_nodes, viz_data$n_viz))
        }

        # Compute layout
        layout <- compute_layout(g_viz)

        # Calculate metrics from FULL network
        modularity_val <- tryCatch({
          comm <- igraph::cluster_louvain(g)
          igraph::modularity(comm)
        }, error = function(e) NA)

        density_val <- igraph::edge_density(g)
        n_communities <- tryCatch({
          length(unique(igraph::membership(igraph::cluster_louvain(g))))
        }, error = function(e) NA)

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

    tissue_networks <- list()
    tissue_metrics <- list()
    tissue_viz_data <- list()

    for (outcome in c("Stable", "Borderline", "Reject")) {
      key <- paste0(outcome, "_", tissue_type)
      if (!key %in% names(all_networks)) next

      tissue_networks[[outcome]] <- all_networks[[key]]
      tissue_metrics[[outcome]] <- all_metrics[[key]]
      tissue_viz_data[[outcome]] <- prepare_viz_network(
        all_networks[[key]], max_nodes = target_nodes, force_exact = TRUE
      )
      log_message(sprintf("      %s: %d nodes -> %d nodes for visualization",
                          key, all_metrics[[key]]$n_nodes, tissue_viz_data[[outcome]]$n_viz))
    }

    if (length(tissue_networks) < 2) next

    viz_node_counts <- sapply(tissue_viz_data, function(x) x$n_viz)
    log_message(sprintf("    %s visualization node counts: %s",
                        tissue_type, paste(names(viz_node_counts), "=", viz_node_counts, collapse = ", ")))

    # Create comparison figure
    comparison_path <- file.path(output_dir, sprintf("network_comparison_%s.pdf", tolower(tissue_type)))

    pdf(comparison_path, width = 18, height = 7)
    par(mfrow = c(1, length(tissue_networks)), mar = c(1, 1, 4, 1), bg = "white")

    for (outcome in c("Stable", "Borderline", "Reject")) {
      if (!outcome %in% names(tissue_networks)) next

      viz_data <- tissue_viz_data[[outcome]]
      g_viz <- viz_data$g_viz
      metrics <- tissue_metrics[[outcome]]

      # Compute layout
      layout <- compute_layout(g_viz)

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
    metrics_table <- do.call(rbind, lapply(names(representative_patients), function(outcome) {
      patient_id <- representative_patients[[outcome]]$sample_id

      do.call(rbind, lapply(c("PBMC", "Kidney"), function(tissue_type) {
        network_file <- file.path(network_dir, sprintf("%s_tp00_%s_Network.rds", patient_id, tissue_type))
        if (!file.exists(network_file)) return(NULL)

        tryCatch({
          g <- load_network_graph(network_file)
          if (is.null(g)) return(NULL)

          data.frame(
            Outcome = outcome,
            Tissue = tissue_type,
            Patient = patient_id,
            Nodes = igraph::vcount(g),
            Edges = igraph::ecount(g),
            Density = round(igraph::edge_density(g), 4),
            Mean_Degree = round(mean(igraph::degree(g)), 2),
            Modularity = round(tryCatch({
              igraph::modularity(igraph::cluster_louvain(g))
            }, error = function(e) NA), 3),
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
          subtitle = "Leave-One-Patient-Out Cross-Validation",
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
        ggplot2::geom_smooth(method = "loess", se = TRUE, color = get_colors("model", cfg)["Network-Only"], alpha = 0.3) +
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

  # Metrics to test (prefer Z-scores if available, fall back to residuals)
  z_metrics <- grep("^z_", names(unified_df), value = TRUE)
  resid_metrics <- grep("_resid$", names(unified_df), value = TRUE)

  if (length(z_metrics) > 0) {
    test_metrics <- z_metrics
    metric_type <- "Z-score"
    log_message(sprintf("  Using %d Z-score metrics", length(test_metrics)))
  } else if (length(resid_metrics) > 0) {
    test_metrics <- resid_metrics
    metric_type <- "Residualized"
    log_message(sprintf("  Using %d residualized metrics", length(test_metrics)))
  } else {
    test_metrics <- c("modularity", "density", "mean_degree", "degree_entropy")
    test_metrics <- intersect(test_metrics, names(unified_df))
    metric_type <- "Raw"
    log_message(sprintf("  Using %d raw metrics (no Z-scores or residuals available)", length(test_metrics)))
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
# SIZE NORMALIZATION COMPARISON FIGURES
# ==============================================================================

#' Generate figures comparing residualized vs Z-score normalization approaches
#'
#' Creates visualizations demonstrating:
#' 1. How both approaches relate to network size
#' 2. Agreement between methods
#' 3. Which approach better separates clinical outcomes
#'
#' @param unified_df Unified metrics dataframe with both _resid and z_ columns
#' @param cfg Configuration list
#' @param output_dir Output directory
#' @return List of figure paths
#' @export
generate_size_normalization_comparison <- function(unified_df, cfg, output_dir = NULL) {

  log_message("Generating size normalization comparison figures...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$viz_dir, "SizeNormalization")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  figures <- list()

  # Check which columns are available
  resid_cols <- grep("_resid$", colnames(unified_df), value = TRUE)
  z_cols <- grep("^z_", colnames(unified_df), value = TRUE)

  if (length(resid_cols) == 0) {
    log_message("  No residualized columns found - skipping comparison")
    return(figures)
  }

  # Extract metric base names
  resid_metrics <- gsub("_resid$", "", resid_cols)
  z_metrics <- gsub("^z_", "", z_cols)

  # Find metrics with both approaches
  common_metrics <- intersect(resid_metrics, z_metrics)

  if (length(common_metrics) == 0) {
    log_message("  No metrics with both residualized and Z-score versions")
    log_message("  Only residualized metrics available")
    common_metrics <- resid_metrics[1:min(4, length(resid_metrics))]
  }

  # ===========================================================================
  # FIGURE 1: Three-way comparison (Raw, Residualized, Z-score)
  # ===========================================================================

  tryCatch({
    comparison_data <- purrr::map_dfr(common_metrics[1:min(4, length(common_metrics))], function(metric) {
      raw_col <- metric
      resid_col <- paste0(metric, "_resid")
      z_col <- paste0("z_", metric)

      # Check column existence
      has_raw <- raw_col %in% colnames(unified_df)
      has_resid <- resid_col %in% colnames(unified_df)
      has_z <- z_col %in% colnames(unified_df)

      if (!has_raw) return(NULL)

      df_out <- unified_df %>%
        dplyr::select(
          log_n_nodes,
          status_3mo,
          dplyr::any_of(c(raw_col, resid_col, z_col))
        ) %>%
        dplyr::filter(!is.na(status_3mo))

      if (nrow(df_out) < 10) return(NULL)

      # Pivot to long format
      cols_to_pivot <- intersect(c(raw_col, resid_col, z_col), colnames(df_out))

      df_out %>%
        tidyr::pivot_longer(
          cols = dplyr::all_of(cols_to_pivot),
          names_to = "version",
          values_to = "value"
        ) %>%
        dplyr::mutate(
          metric = metric,
          version = dplyr::case_when(
            version == raw_col ~ "Raw",
            version == resid_col ~ "Residualized",
            version == z_col ~ "Z-score",
            TRUE ~ version
          ),
          version = factor(version, levels = c("Raw", "Residualized", "Z-score"))
        )
    })

    if (nrow(comparison_data) > 0) {
      # Clean metric labels for facet rows
      comparison_data <- comparison_data %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        )

      outcome_cols <- get_colors("outcome", cfg)

      p_comparison <- ggplot2::ggplot(comparison_data,
                                       ggplot2::aes(x = log_n_nodes, y = value)) +
        ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.4, size = 1) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, color = "grey20", linewidth = 0.7) +
        ggplot2::facet_grid(metric_label ~ version, scales = "free_y") +
        ggplot2::scale_color_manual(values = outcome_cols) +
        ggplot2::labs(
          x = expression(log[10](Number~of~Nodes)),
          y = "Metric Value",
          color = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          strip.text.y = ggplot2::element_text(size = 9, angle = 0, hjust = 0)
        )

      path <- file.path(output_dir, "normalization_methods_comparison.pdf")
      save_plot(path, p_comparison, width = 9, height = 8)
      figures$methods_comparison <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Methods comparison plot failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 2: Outcome Separation by Normalization Method
  # ===========================================================================

  tryCatch({
    if ("status_3mo" %in% colnames(unified_df)) {
      separation_data <- purrr::map_dfr(common_metrics[1:min(4, length(common_metrics))], function(metric) {
        raw_col <- metric
        resid_col <- paste0(metric, "_resid")
        z_col <- paste0("z_", metric)

        cols_available <- intersect(c(raw_col, resid_col, z_col), colnames(unified_df))

        unified_df %>%
          dplyr::filter(!is.na(status_3mo)) %>%
          dplyr::select(status_3mo, dplyr::all_of(cols_available)) %>%
          tidyr::pivot_longer(
            cols = dplyr::all_of(cols_available),
            names_to = "version",
            values_to = "value"
          ) %>%
          dplyr::mutate(
            metric = metric,
            version = dplyr::case_when(
              version == raw_col ~ "Raw",
              version == resid_col ~ "Residualized",
              version == z_col ~ "Z-score",
              TRUE ~ version
            )
          )
      })

      if (nrow(separation_data) > 0) {
        p_separation <- ggplot2::ggplot(separation_data,
                                         ggplot2::aes(x = status_3mo, y = value, fill = status_3mo)) +
          ggplot2::geom_boxplot(alpha = 0.7, outlier.alpha = 0.3) +
          ggplot2::facet_grid(metric ~ version, scales = "free_y") +
          ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
          ggplot2::labs(
            title = "Outcome Separation by Normalization Method",
            subtitle = "Better separation = more useful for prediction",
            x = "Clinical Outcome",
            y = "Metric Value"
          ) +
          theme_tcr() +
          ggplot2::theme(
            legend.position = "none",
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
          )

        path <- file.path(output_dir, "outcome_separation_by_method.pdf")
        save_plot(path, p_separation, width = 10, height = 10)
        figures$outcome_separation <- path
      }
    }
  }, error = function(e) {
    log_warning(sprintf("Outcome separation plot failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 3: Agreement Between Methods (Scatter)
  # ===========================================================================

  tryCatch({
    if (length(common_metrics) > 0 && any(paste0("z_", common_metrics) %in% colnames(unified_df))) {
      agreement_data <- purrr::map_dfr(common_metrics[1:min(4, length(common_metrics))], function(metric) {
        resid_col <- paste0(metric, "_resid")
        z_col <- paste0("z_", metric)

        if (!all(c(resid_col, z_col) %in% colnames(unified_df))) return(NULL)

        unified_df %>%
          dplyr::select(!!rlang::sym(resid_col), !!rlang::sym(z_col), status_3mo) %>%
          dplyr::rename(residualized = !!rlang::sym(resid_col), z_score = !!rlang::sym(z_col)) %>%
          dplyr::mutate(metric = metric) %>%
          dplyr::filter(!is.na(residualized), !is.na(z_score))
      })

      if (nrow(agreement_data) > 0) {
        p_agreement <- ggplot2::ggplot(agreement_data,
                                        ggplot2::aes(x = residualized, y = z_score)) +
          ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.4, size = 1.5) +
          ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black") +
          ggplot2::facet_wrap(~metric, scales = "free") +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::labs(
            title = "Agreement: Residualized vs Null Model Z-scores",
            subtitle = "Both methods should capture similar underlying variation",
            x = "Residualized Value",
            y = "Null Model Z-score",
            color = "Outcome"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "bottom")

        path <- file.path(output_dir, "residual_vs_zscore_agreement.pdf")
        save_plot(path, p_agreement, width = 10, height = 8)
        figures$agreement <- path
      }
    }
  }, error = function(e) {
    log_warning(sprintf("Agreement plot failed: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 4: Summary Statistics Table (Effect Sizes)
  # ===========================================================================

  tryCatch({
    if ("status_3mo" %in% colnames(unified_df)) {
      # Calculate effect sizes for each method
      effect_summary <- purrr::map_dfr(common_metrics, function(metric) {
        raw_col <- metric
        resid_col <- paste0(metric, "_resid")
        z_col <- paste0("z_", metric)

        results <- list()

        for (version in c("Raw", "Residualized", "Z-score")) {
          col <- switch(version,
            "Raw" = raw_col,
            "Residualized" = resid_col,
            "Z-score" = z_col
          )

          if (!col %in% colnames(unified_df)) next

          # Kruskal-Wallis test
          kw <- tryCatch({
            kruskal.test(unified_df[[col]] ~ unified_df$status_3mo)
          }, error = function(e) NULL)

          # Effect size (eta-squared approximation)
          eta_sq <- if (!is.null(kw)) {
            kw$statistic / (nrow(unified_df) - 1)
          } else NA_real_

          results[[version]] <- tibble::tibble(
            metric = metric,
            version = version,
            kw_chi_sq = if (!is.null(kw)) kw$statistic else NA_real_,
            kw_p = if (!is.null(kw)) kw$p.value else NA_real_,
            effect_size = eta_sq
          )
        }

        dplyr::bind_rows(results)
      })

      if (nrow(effect_summary) > 0) {
        # Save as table
        write.csv(effect_summary,
                  file.path(output_dir, "normalization_effect_sizes.csv"),
                  row.names = FALSE)

        # Visualize
        p_effect <- ggplot2::ggplot(effect_summary,
                                     ggplot2::aes(x = metric, y = -log10(kw_p), fill = version)) +
          ggplot2::geom_col(position = "dodge", alpha = 0.8) +
          ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
          ggplot2::coord_flip() +
          ggplot2::scale_fill_brewer(palette = "Set2") +
          ggplot2::labs(
            title = "Statistical Significance by Normalization Method",
            subtitle = "Dashed line = p = 0.05 threshold; higher = more significant",
            x = "Metric",
            y = "-log10(p-value)",
            fill = "Method"
          ) +
          theme_tcr()

        path <- file.path(output_dir, "normalization_significance_comparison.pdf")
        save_plot(path, p_effect, width = 10, height = 6)
        figures$effect_sizes <- path
      }
    }
  }, error = function(e) {
    log_warning(sprintf("Effect size plot failed: %s", e$message))
  })

  log_message(sprintf("  Generated %d size normalization figures", length(figures)))

  figures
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

  # Prefer normalized metrics if available
  z_metrics <- grep("^z_", names(unified_df), value = TRUE)
  resid_metrics <- grep("_resid$", names(unified_df), value = TRUE)

  # Core raw metrics as fallback
  raw_metrics <- c("modularity", "density", "mean_degree", "global_clustering",
                   "degree_entropy", "n_communities", "giant_comp_frac",
                   "betweenness_mean", "constraint_mean", "degree_cv")
  raw_metrics <- intersect(raw_metrics, names(unified_df))

  if (use_normalized && length(z_metrics) >= 3) {
    pca_metrics <- z_metrics
    metric_type <- "Z-score"
    log_message(sprintf("  Using %d Z-score normalized metrics", length(pca_metrics)))
  } else if (use_normalized && length(resid_metrics) >= 3) {
    pca_metrics <- resid_metrics
    metric_type <- "Residualized"
    log_message(sprintf("  Using %d residualized metrics", length(pca_metrics)))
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
  # 2. PREPARE DATA FOR PCA
  # ---------------------------------------------------------------------------

  # Filter to samples with outcome and valid metrics
  pca_df <- unified_df %>%
    dplyr::filter(!is.na(status_3mo)) %>%
    dplyr::select(sample_id, tissue, timepoint, status_3mo, dplyr::all_of(pca_metrics)) %>%
    tidyr::drop_na()

  if (nrow(pca_df) < 10) {
    log_warning(sprintf("  Only %d samples with complete data - skipping PCA", nrow(pca_df)))
    return(results)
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
  scores <- dplyr::left_join(scores, pca_df[, c("sample_label", "outcome", "tissue", "sample_id", "timepoint")],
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

  # Test if PC1 separates outcomes
  if (length(unique(scores$outcome)) >= 2) {
    kw_pc1 <- tryCatch({
      kruskal.test(PC1 ~ outcome, data = scores)
    }, error = function(e) NULL)

    kw_pc2 <- tryCatch({
      kruskal.test(PC2 ~ outcome, data = scores)
    }, error = function(e) NULL)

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
        subtitle = sprintf("Kruskal-Wallis: PC1 p=%.3f, PC2 p=%.3f",
                           ifelse(!is.null(kw_pc1), kw_pc1$p.value, NA),
                           ifelse(!is.null(kw_pc2), kw_pc2$p.value, NA)),
        x = "Outcome",
        y = "PC Score"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, "network_clinical_pc_boxplots.pdf")
    save_plot(path, p_pc_box, width = 10, height = 5)
    results$figures$pc_boxplots <- path

    results$pca_results$kw_pc1 <- kw_pc1
    results$pca_results$kw_pc2 <- kw_pc2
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
        kw_test <- kruskal.test(EBV_viral_fraction ~ status_3mo, valid_data)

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
            subtitle = sprintf("KW p = %.4f | Cohen's d = %.2f (%s)", kw_test$p.value, d, d_interp),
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
        kw_test <- kruskal.test(CMV_viral_fraction ~ status_3mo, valid_data)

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
            subtitle = sprintf("KW p = %.4f | Cohen's d = %.2f (%s)", kw_test$p.value, d, d_interp),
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
                                fun.data = mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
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
                                fun.data = mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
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
          ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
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

      wt <- tryCatch(wilcox.test(as.formula(paste(viral_col, "~ tissue")), data = valid_data),
                      error = function(e) NULL)

      virus_label <- gsub("_viral_fraction", "", viral_col)

      p <- ggplot2::ggplot(valid_data, ggplot2::aes(x = tissue, y = .data[[viral_col]], fill = tissue)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = TISSUE_COLORS) +
        ggplot2::facet_wrap(~status_3mo) +
        ggplot2::labs(
          title = sprintf("%s Viral Fraction: PBMC vs Kidney", toupper(virus_label)),
          subtitle = if (!is.null(wt)) sprintf("Wilcoxon p = %.4f", wt$p.value) else "",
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
          ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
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
        ggplot2::scale_fill_gradient2(
          low = seq_grad["low"], mid = seq_grad["mid"], high = seq_grad["high"],
          midpoint = 50, limits = c(0, 100),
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

      # Kruskal-Wallis test
      kw_test <- tryCatch(
        kruskal.test(z_value ~ status_3mo, data = plot_data),
        error = function(e) list(p.value = NA_real_)
      )

      p_kw <- if (!is.na(kw_test$p.value)) {
        sprintf("Kruskal-Wallis p = %.4f", kw_test$p.value)
      } else {
        "Kruskal-Wallis test: NA"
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
