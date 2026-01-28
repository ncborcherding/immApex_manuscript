# ==============================================================================
# PIPELINE STEP 07: COMPREHENSIVE VISUALIZATIONS
# ==============================================================================
#
# This module handles:
# - Main manuscript figures with statistical annotations
# - Supplementary figures for detailed exploration
# - Diagnostic plots for QC
#
# All visualizations include:
# - P-values with BH correction
# - Effect sizes where applicable
# - Size-adjusted variants when relevant
#
# Depends on: R/core/utils.R, ggplot2, ggpubr, patchwork
# Inputs: unified_graph_metrics.rds, statistical results
# Outputs: Figures in output/Visuals/
#
# ==============================================================================

# ==============================================================================
# MAIN VISUALIZATION FUNCTION
# ==============================================================================

#' Generate all visualizations
#'
#' Creates comprehensive set of figures for manuscript and supplementary material.
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param stat_results Statistical results from run_statistics()
#' @return List with paths to generated figures
#' @export
run_visualizations <- function(cfg, unified_df, stat_results = NULL) {
  log_message("STEP 07: VISUALIZATIONS")
  log_message("═══════════════════════════════════════════════════════")

  # Create output directories
  main_dir <- file.path(cfg$paths$viz_dir, "main")
  supp_dir <- file.path(cfg$paths$viz_dir, "supplementary")
  diag_dir <- file.path(cfg$paths$viz_dir, "diagnostics")

  dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)

  # Prepare data
  plot_df <- unified_df %>%
    filter(!is.na(status_3mo), !is.na(tissue), !is.na(timepoint)) %>%
    mutate(
      status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")),
      tissue = factor(tissue),
      timepoint_factor = factor(timepoint)
    )

  figures <- list()

  # Main manuscript figures
  log_message("[1/4] Generating main figures...")
  figures$main <- generate_main_figures(plot_df, stat_results, main_dir, cfg)

  # Supplementary figures
  log_message("[2/4] Generating supplementary figures...")
  figures$supplementary <- generate_supplementary_figures(plot_df, stat_results, supp_dir, cfg)

  # Diagnostic figures
  log_message("[3/4] Generating diagnostic figures...")
  figures$diagnostics <- generate_diagnostic_figures(plot_df, diag_dir, cfg)

  # Summary multi-panel figure
  log_message("[4/4] Generating summary figure...")
  figures$summary <- generate_summary_figure(plot_df, stat_results, main_dir, cfg)

  log_message(sprintf("Generated %d main, %d supplementary, %d diagnostic figures",
                      length(figures$main), length(figures$supplementary),
                      length(figures$diagnostics)))

  figures
}

# ==============================================================================
# MAIN FIGURES
# ==============================================================================

#' Generate main manuscript figures
#' @param plot_df Prepared plotting data
#' @param stat_results Statistical results
#' @param output_dir Output directory
#' @param cfg Configuration
#' @return List of figure paths
generate_main_figures <- function(plot_df, stat_results, output_dir, cfg) {
  figures <- list()

  # Figure 1: Clinical outcome comparison
  figures$clinical_outcomes <- plot_clinical_outcomes_main(
    plot_df, stat_results, output_dir
  )

  # Figure 2: Temporal trajectories
  figures$temporal <- plot_temporal_trajectories_main(
    plot_df, stat_results, output_dir
  )

  # Figure 3: DRTC integration
  figures$drtc <- plot_drtc_main(plot_df, output_dir)

  figures
}

#' Plot clinical outcome comparison (main figure)
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output dir
#' @return Figure path
plot_clinical_outcomes_main <- function(plot_df, stat_results, output_dir) {

  metrics <- c("modularity", "giant_comp_frac", "n_communities", "mean_degree")
  available <- intersect(metrics, names(plot_df))

  plots <- list()

  for (metric in available) {
    # Calculate BH-adjusted pairwise comparisons
    pairwise <- calculate_adjusted_pairwise(
      plot_df, metric, "status_3mo",
      method = "wilcox.test", p_adjust_method = "BH"
    )

    # Get Kruskal-Wallis p-value
    kw_p <- if (!is.null(stat_results$clinical[[metric]]$p_value)) {
      stat_results$clinical[[metric]]$p_value
    } else {
      kruskal.test(as.formula(paste(metric, "~ status_3mo")), plot_df)$p.value
    }

    # Build plot
    p <- ggplot(plot_df, aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
      geom_violin(alpha = 0.7, trim = FALSE) +
      geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
      scale_fill_manual(values = OUTCOME_COLORS) +
      labs(
        title = gsub("_", " ", metric),
        subtitle = sprintf("Kruskal-Wallis p = %.3f", kw_p),
        x = "Clinical Outcome (3 months)",
        y = metric
      ) +
      theme_tcr() +
      theme(legend.position = "none")

    # Add significance brackets
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      sig_pairs <- pairwise %>%
        filter(p_adjusted < 0.1)

      if (nrow(sig_pairs) > 0) {
        y_max <- max(plot_df[[metric]], na.rm = TRUE)
        y_range <- diff(range(plot_df[[metric]], na.rm = TRUE))

        for (i in seq_len(nrow(sig_pairs))) {
          p <- p + ggsignif::geom_signif(
            comparisons = list(c(sig_pairs$group1[i], sig_pairs$group2[i])),
            annotations = sig_pairs$label[i],
            y_position = y_max + (i * 0.1 * y_range),
            textsize = 3
          )
        }
      }
    }

    plots[[metric]] <- p
  }

  # Combine plots
  combined <- patchwork::wrap_plots(plots, ncol = 2) +
    patchwork::plot_annotation(
      title = "Network Metrics by Clinical Outcome",
      subtitle = "P-values are BH-adjusted for multiple comparisons",
      theme = theme(plot.title = element_text(face = "bold", size = 14))
    )

  output_path <- file.path(output_dir, "Fig_clinical_outcomes.pdf")
  save_plot(output_path, combined, width = 12, height = 10)

  output_path
}

#' Plot temporal trajectories (main figure)
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output dir
#' @return Figure path
plot_temporal_trajectories_main <- function(plot_df, stat_results, output_dir) {

  metrics <- c("modularity", "giant_comp_frac", "mean_degree")
  available <- intersect(metrics, names(plot_df))

  plots <- list()

  for (metric in available) {
    # Get interaction p-value
    int_p <- if (!is.null(stat_results$temporal[[metric]]$p_interaction)) {
      stat_results$temporal[[metric]]$p_interaction
    } else NA

    p <- ggplot(plot_df, aes(x = timepoint, y = .data[[metric]],
                              color = status_3mo, group = sample_id)) +
      geom_line(alpha = 0.3) +
      geom_point(alpha = 0.5, size = 1) +
      stat_summary(aes(group = status_3mo),
                   fun = mean, geom = "line",
                   linewidth = 1.5, alpha = 0.9) +
      stat_summary(aes(group = status_3mo),
                   fun.data = mean_se, geom = "ribbon",
                   alpha = 0.2, color = NA) +
      scale_color_manual(values = OUTCOME_COLORS) +
      labs(
        title = gsub("_", " ", metric),
        subtitle = if (!is.na(int_p)) sprintf("Group x Time interaction p = %.3f", int_p) else "",
        x = "Months Post-Transplant",
        y = metric,
        color = "Outcome"
      ) +
      theme_tcr()

    plots[[metric]] <- p
  }

  combined <- patchwork::wrap_plots(plots, ncol = 1, guides = "collect") +
    patchwork::plot_annotation(
      title = "Temporal Trajectories by Clinical Outcome",
      subtitle = "Lines show individual patients; thick lines show group means",
      theme = theme(plot.title = element_text(face = "bold", size = 14))
    )

  output_path <- file.path(output_dir, "Fig_temporal_trajectories.pdf")
  save_plot(output_path, combined, width = 10, height = 12)

  output_path
}

#' Plot DRTC integration (main figure)
#' @param plot_df Data
#' @param output_dir Output dir
#' @return Figure path
plot_drtc_main <- function(plot_df, output_dir) {

  drtc_cols <- grep("DRTC_fraction", names(plot_df), value = TRUE)

  if (length(drtc_cols) == 0) {
    return(NULL)
  }

  plots <- list()

  for (drtc_col in drtc_cols) {
    # Test association
    pairwise <- calculate_adjusted_pairwise(
      plot_df, drtc_col, "status_3mo",
      method = "wilcox.test", p_adjust_method = "BH"
    )

    kw_test <- kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), plot_df)

    p <- ggplot(plot_df, aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
      scale_fill_manual(values = OUTCOME_COLORS) +
      labs(
        title = gsub("_", " ", drtc_col),
        subtitle = sprintf("Kruskal-Wallis p = %.3f", kw_test$p.value),
        x = "Clinical Outcome",
        y = "Fraction in Network"
      ) +
      theme_tcr() +
      theme(legend.position = "none")

    plots[[drtc_col]] <- p
  }

  if (length(plots) > 0) {
    combined <- patchwork::wrap_plots(plots, ncol = 2) +
      patchwork::plot_annotation(
        title = "Donor-Reactive T Cell (DRTC) Network Integration",
        theme = theme(plot.title = element_text(face = "bold", size = 14))
      )

    output_path <- file.path(output_dir, "Fig_drtc_integration.pdf")
    save_plot(output_path, combined, width = 10, height = 6)
    return(output_path)
  }

  NULL
}

# ==============================================================================
# SUPPLEMENTARY FIGURES
# ==============================================================================

#' Generate supplementary figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output dir
#' @param cfg Configuration
#' @return List of paths
generate_supplementary_figures <- function(plot_df, stat_results, output_dir, cfg) {
  figures <- list()

  # Tissue comparison
  figures$tissue <- plot_tissue_comparison(plot_df, stat_results, output_dir)

  # HLA mismatch effects
  figures$hla <- plot_hla_effects(plot_df, output_dir)

  # Network size distributions
  figures$size <- plot_size_distributions(plot_df, output_dir)

  # Correlation heatmap
  figures$correlations <- plot_metric_correlations(plot_df, output_dir)

  figures
}

#' Plot tissue comparison
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output dir
#' @return Figure path
plot_tissue_comparison <- function(plot_df, stat_results, output_dir) {

  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac")
  available <- intersect(metrics, names(plot_df))

  plots <- list()

  for (metric in available) {
    # Effect size
    d <- if (!is.null(stat_results$tissue[[metric]]$cohens_d)) {
      stat_results$tissue[[metric]]$cohens_d
    } else NA

    p_val <- if (!is.null(stat_results$tissue[[metric]]$p_value)) {
      stat_results$tissue[[metric]]$p_value
    } else NA

    p <- ggplot(plot_df, aes(x = tissue, y = .data[[metric]], fill = tissue)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      scale_fill_manual(values = TISSUE_COLORS) +
      labs(
        title = gsub("_", " ", metric),
        subtitle = sprintf("p = %.3f, Cohen's d = %.2f", p_val, d),
        x = "Tissue", y = metric
      ) +
      theme_tcr() +
      theme(legend.position = "none")

    plots[[metric]] <- p
  }

  combined <- patchwork::wrap_plots(plots, ncol = 2) +
    patchwork::plot_annotation(
      title = "PBMC vs Kidney Network Metrics",
      theme = theme(plot.title = element_text(face = "bold"))
    )

  output_path <- file.path(output_dir, "FigS_tissue_comparison.pdf")
  save_plot(output_path, combined, width = 10, height = 8)

  output_path
}

#' Plot HLA mismatch effects
#' @param plot_df Data
#' @param output_dir Output dir
#' @return Figure path
plot_hla_effects <- function(plot_df, output_dir) {

  if (!"hla_mismatch_cat" %in% names(plot_df)) {
    return(NULL)
  }

  p <- ggplot(plot_df %>% filter(!is.na(hla_mismatch_cat)),
              aes(x = hla_mismatch_cat, y = modularity, fill = hla_mismatch_cat)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = HLA_MM_COLORS) +
    facet_wrap(~tissue) +
    labs(
      title = "Network Modularity by HLA Mismatch Level",
      x = "HLA Mismatch Category",
      y = "Modularity"
    ) +
    theme_tcr() +
    theme(legend.position = "none")

  output_path <- file.path(output_dir, "FigS_hla_mismatch.pdf")
  save_plot(output_path, p, width = 10, height = 6)

  output_path
}

#' Plot network size distributions
#' @param plot_df Data
#' @param output_dir Output dir
#' @return Figure path
plot_size_distributions <- function(plot_df, output_dir) {

  p1 <- ggplot(plot_df, aes(x = n_nodes, fill = tissue)) +
    geom_histogram(alpha = 0.6, bins = 30, position = "identity") +
    scale_x_log10() +
    scale_fill_manual(values = TISSUE_COLORS) +
    labs(title = "Network Size Distribution", x = "Number of Nodes (log scale)", y = "Count") +
    theme_tcr()

  p2 <- ggplot(plot_df, aes(x = n_nodes, fill = status_3mo)) +
    geom_density(alpha = 0.6) +
    scale_x_log10() +
    scale_fill_manual(values = OUTCOME_COLORS) +
    labs(title = "Size by Outcome", x = "Number of Nodes (log scale)", y = "Density") +
    theme_tcr()

  combined <- p1 / p2

  output_path <- file.path(output_dir, "FigS_size_distribution.pdf")
  save_plot(output_path, combined, width = 10, height = 8)

  output_path
}

#' Plot metric correlations
#' @param plot_df Data
#' @param output_dir Output dir
#' @return Figure path
plot_metric_correlations <- function(plot_df, output_dir) {

  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac",
               "n_communities", "global_clust_coef", "n_nodes")
  available <- intersect(metrics, names(plot_df))

  cor_matrix <- plot_df %>%
    select(all_of(available)) %>%
    cor(use = "pairwise.complete.obs", method = "spearman")

  p_matrix <- cor.mtest(plot_df %>% select(all_of(available)))$p

  output_path <- file.path(output_dir, "FigS_correlation_heatmap.pdf")
  pdf(output_path, width = 10, height = 10)

  corrplot::corrplot(
    cor_matrix,
    method = "color",
    type = "upper",
    order = "hclust",
    tl.col = "black",
    tl.srt = 45,
    addCoef.col = "black",
    number.cex = 0.7,
    p.mat = p_matrix,
    sig.level = 0.05,
    insig = "blank",
    title = "Network Metric Correlations (Spearman)",
    mar = c(0, 0, 2, 0)
  )

  dev.off()

  output_path
}

# ==============================================================================
# DIAGNOSTIC FIGURES
# ==============================================================================

#' Generate diagnostic figures
#' @param plot_df Data
#' @param output_dir Output dir
#' @param cfg Configuration
#' @return List of paths
generate_diagnostic_figures <- function(plot_df, output_dir, cfg) {
  figures <- list()

  # Size vs metric relationships
  figures$size_effects <- plot_size_metric_relationships(plot_df, output_dir)

  # Raw vs adjusted comparison
  figures$adjustment <- plot_raw_vs_adjusted(plot_df, output_dir)

  figures
}

#' Plot size vs metric relationships
#' @param plot_df Data
#' @param output_dir Output dir
#' @return Figure path
plot_size_metric_relationships <- function(plot_df, output_dir) {

  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac")
  available <- intersect(metrics, names(plot_df))

  plots <- list()

  for (metric in available) {
    # Correlation
    cor_test <- cor.test(log10(plot_df$n_nodes + 1), plot_df[[metric]],
                         method = "spearman", use = "complete.obs")

    p <- ggplot(plot_df, aes(x = n_nodes, y = .data[[metric]])) +
      geom_point(aes(color = status_3mo), alpha = 0.5) +
      geom_smooth(method = "loess", color = "black", se = TRUE) +
      scale_x_log10() +
      scale_color_manual(values = OUTCOME_COLORS) +
      labs(
        title = metric,
        subtitle = sprintf("r = %.2f, p = %.2e", cor_test$estimate, cor_test$p.value),
        x = "Network Size (log scale)",
        y = metric
      ) +
      theme_tcr()

    plots[[metric]] <- p
  }

  combined <- patchwork::wrap_plots(plots, ncol = 2, guides = "collect") +
    patchwork::plot_annotation(
      title = "Network Size Effects on Metrics",
      subtitle = "Strong correlations indicate size confounding",
      theme = theme(plot.title = element_text(face = "bold"))
    )

  output_path <- file.path(output_dir, "Diag_size_effects.pdf")
  save_plot(output_path, combined, width = 12, height = 10)

  output_path
}

#' Plot raw vs size-adjusted metrics
#' @param plot_df Data
#' @param output_dir Output dir
#' @return Figure path
plot_raw_vs_adjusted <- function(plot_df, output_dir) {

  # Check for residualized columns
  resid_cols <- grep("_resid$", names(plot_df), value = TRUE)

  if (length(resid_cols) == 0) {
    return(NULL)
  }

  # Take first available
  metric_base <- gsub("_resid$", "", resid_cols[1])

  if (!metric_base %in% names(plot_df)) {
    return(NULL)
  }

  p1 <- ggplot(plot_df, aes(x = status_3mo, y = .data[[metric_base]], fill = status_3mo)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = OUTCOME_COLORS) +
    labs(title = paste("Raw", metric_base), x = "", y = metric_base) +
    theme_tcr() +
    theme(legend.position = "none")

  resid_col <- paste0(metric_base, "_resid")
  p2 <- ggplot(plot_df, aes(x = status_3mo, y = .data[[resid_col]], fill = status_3mo)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = OUTCOME_COLORS) +
    labs(title = "Size-Adjusted (Residualized)", x = "", y = paste(metric_base, "(residual)")) +
    theme_tcr() +
    theme(legend.position = "none")

  combined <- p1 + p2 +
    patchwork::plot_annotation(
      title = "Raw vs Size-Adjusted Comparison",
      subtitle = "Residualized metrics control for log(n_nodes)"
    )

  output_path <- file.path(output_dir, "Diag_raw_vs_adjusted.pdf")
  save_plot(output_path, combined, width = 10, height = 5)

  output_path
}

# ==============================================================================
# SUMMARY FIGURE
# ==============================================================================

#' Generate summary multi-panel figure
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output dir
#' @param cfg Configuration
#' @return Figure path
generate_summary_figure <- function(plot_df, stat_results, output_dir, cfg) {

  # Panel A: Size distribution
  panel_a <- ggplot(plot_df, aes(x = n_nodes, fill = tissue)) +
    geom_histogram(alpha = 0.7, bins = 30, position = "identity") +
    scale_x_log10() +
    scale_fill_manual(values = TISSUE_COLORS) +
    labs(title = "A. Network Size Distribution", x = "Nodes", y = "Count") +
    theme_tcr() +
    theme(legend.position = c(0.8, 0.8))

  # Panel B: Clinical outcome (modularity)
  panel_b <- ggplot(plot_df, aes(x = status_3mo, y = modularity, fill = status_3mo)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = OUTCOME_COLORS) +
    labs(title = "B. Modularity by Outcome", x = "", y = "Modularity") +
    theme_tcr() +
    theme(legend.position = "none")

  # Panel C: Temporal (giant component)
  panel_c <- ggplot(plot_df, aes(x = timepoint, y = giant_comp_frac,
                                  color = status_3mo, group = status_3mo)) +
    stat_summary(fun = mean, geom = "line", linewidth = 1.5) +
    stat_summary(fun.data = mean_se, geom = "ribbon", alpha = 0.2, color = NA,
                 aes(fill = status_3mo)) +
    scale_color_manual(values = OUTCOME_COLORS) +
    scale_fill_manual(values = OUTCOME_COLORS) +
    labs(title = "C. Giant Component Fraction Over Time",
         x = "Months", y = "Giant Component Fraction") +
    theme_tcr()

  # Panel D: Tissue comparison
  panel_d <- ggplot(plot_df, aes(x = tissue, y = density, fill = tissue)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = TISSUE_COLORS) +
    labs(title = "D. Network Density by Tissue", x = "", y = "Density") +
    theme_tcr() +
    theme(legend.position = "none")

  # Combine
  combined <- (panel_a | panel_b) / (panel_c | panel_d) +
    patchwork::plot_annotation(
      title = "TCR Network Analysis Summary",
      theme = theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5))
    )

  output_path <- file.path(output_dir, "Fig_summary.pdf")
  save_plot(output_path, combined, width = 14, height = 12)

  output_path
}


# ==============================================================================
# EXTENDED COMPREHENSIVE VISUALIZATIONS
# ==============================================================================

#' Generate comprehensive visualizations for all metrics, tissues, and clinical parameters
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param stat_results Statistical results
#' @return List with paths to all generated figures
#' @export
run_extended_visualizations <- function(cfg, unified_df, stat_results = NULL) {
  log_message("EXTENDED VISUALIZATIONS")
  log_message("═══════════════════════════════════════════════════════════")

  # Create output directories
  extended_dir <- file.path(cfg$paths$viz_dir, "extended")
  metrics_dir <- file.path(extended_dir, "metrics_by_outcome")
  tissue_dir <- file.path(extended_dir, "tissue_analysis")
  temporal_dir <- file.path(extended_dir, "temporal_analysis")
  hla_dir <- file.path(extended_dir, "hla_analysis")
  drtc_dir <- file.path(extended_dir, "drtc_analysis")

  for (d in c(extended_dir, metrics_dir, tissue_dir, temporal_dir, hla_dir, drtc_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  # Prepare data
  plot_df <- unified_df %>%
    filter(!is.na(status_3mo), !is.na(tissue), !is.na(timepoint)) %>%
    mutate(
      status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")),
      tissue = factor(tissue),
      timepoint_factor = factor(timepoint)
    )

  figures <- list()

  # 1. All metrics by clinical outcome
  log_message("[1/6] Generating metric-by-outcome visualizations...")
  figures$metrics <- generate_all_metrics_by_outcome(plot_df, stat_results, metrics_dir)

  # 2. Tissue-specific analyses
  log_message("[2/6] Generating tissue-specific visualizations...")
  figures$tissue <- generate_tissue_specific_figures(plot_df, stat_results, tissue_dir)

  # 3. Temporal analyses with stats
  log_message("[3/6] Generating temporal visualizations...")
  figures$temporal <- generate_temporal_figures(plot_df, stat_results, temporal_dir)

  # 4. HLA mismatch analyses
  log_message("[4/6] Generating HLA analysis visualizations...")
  figures$hla <- generate_hla_figures(plot_df, stat_results, hla_dir)

  # 5. DRTC analyses
  log_message("[5/6] Generating DRTC visualizations...")
  figures$drtc <- generate_drtc_figures(plot_df, stat_results, drtc_dir)

  # 6. Combined statistical summary
  log_message("[6/6] Generating statistical summary figures...")
  figures$summary <- generate_statistical_summary_figures(plot_df, stat_results, extended_dir)

  log_message(sprintf("Extended visualizations complete: %d total figures generated",
                      sum(sapply(figures, function(x) if(is.list(x)) length(x) else 1))))

  figures
}


#' Generate individual plots for all network metrics by clinical outcome
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_all_metrics_by_outcome <- function(plot_df, stat_results, output_dir) {

  # All network metrics to visualize
  all_metrics <- c(
    "modularity", "density", "mean_degree", "giant_comp_frac",
    "n_communities", "global_clust_coef", "mean_local_clust",
    "degree_entropy", "mean_betweenness", "diameter"
  )

  available_metrics <- intersect(all_metrics, names(plot_df))
  figures <- list()

  for (metric in available_metrics) {
    tryCatch({
      # Calculate statistics
      kw_test <- kruskal.test(as.formula(paste(metric, "~ status_3mo")), plot_df)

      # Pairwise comparisons with BH correction
      pairwise <- calculate_adjusted_pairwise(
        plot_df, metric, "status_3mo",
        method = "wilcox.test", p_adjust_method = "BH"
      )

      # Effect size (Cohen's d for Reject vs Stable)
      reject_vals <- plot_df[[metric]][plot_df$status_3mo == "Reject"]
      stable_vals <- plot_df[[metric]][plot_df$status_3mo == "Stable"]
      d <- cohens_d(reject_vals, stable_vals)
      d_interp <- interpret_cohens_d(d)

      # Create plot with statistical annotations
      p <- ggplot(plot_df, aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
        geom_violin(alpha = 0.7, trim = FALSE) +
        geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
        geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        labs(
          title = sprintf("%s by Clinical Outcome", gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Kruskal-Wallis p = %.4f | Cohen's d (Reject vs Stable) = %.2f (%s)",
                             kw_test$p.value, d, d_interp),
          x = "Clinical Outcome (3 months)",
          y = gsub("_", " ", metric),
          caption = "Pairwise comparisons: Wilcoxon test with BH correction"
        ) +
        theme_tcr() +
        theme(legend.position = "none")

      # Add significance brackets
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        sig_pairs <- pairwise %>% filter(p_adjusted < 0.1)
        if (nrow(sig_pairs) > 0) {
          y_max <- max(plot_df[[metric]], na.rm = TRUE)
          y_range <- diff(range(plot_df[[metric]], na.rm = TRUE))

          for (i in seq_len(min(nrow(sig_pairs), 3))) {
            p <- p + ggsignif::geom_signif(
              comparisons = list(c(sig_pairs$group1[i], sig_pairs$group2[i])),
              annotations = sig_pairs$label[i],
              y_position = y_max + (i * 0.12 * y_range),
              textsize = 3.5
            )
          }
        }
      }

      # Facet by tissue
      p_tissue <- p + facet_wrap(~tissue, scales = "free_y") +
        labs(title = sprintf("%s by Outcome and Tissue", gsub("_", " ", tools::toTitleCase(metric))))

      # Save both versions
      save_plot(file.path(output_dir, sprintf("metric_%s_overall.pdf", metric)), p, width = 8, height = 7)
      save_plot(file.path(output_dir, sprintf("metric_%s_by_tissue.pdf", metric)), p_tissue, width = 12, height = 7)

      figures[[metric]] <- list(
        overall = file.path(output_dir, sprintf("metric_%s_overall.pdf", metric)),
        by_tissue = file.path(output_dir, sprintf("metric_%s_by_tissue.pdf", metric))
      )

    }, error = function(e) {
      log_message(sprintf("  Warning: Could not generate plot for %s: %s", metric, e$message))
    })
  }

  # Create combined multi-panel figure
  combined_plots <- list()
  for (metric in available_metrics[1:min(6, length(available_metrics))]) {
    if (metric %in% names(plot_df)) {
      kw_p <- kruskal.test(as.formula(paste(metric, "~ status_3mo")), plot_df)$p.value
      combined_plots[[metric]] <- ggplot(plot_df, aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
        geom_violin(alpha = 0.7) +
        geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        labs(title = gsub("_", " ", metric), subtitle = sprintf("p = %.3f", kw_p), x = "", y = "") +
        theme_tcr() +
        theme(legend.position = "none", plot.title = element_text(size = 10))
    }
  }

  if (length(combined_plots) > 0) {
    combined <- patchwork::wrap_plots(combined_plots, ncol = 3) +
      patchwork::plot_annotation(
        title = "Network Metrics by Clinical Outcome",
        subtitle = "Kruskal-Wallis p-values shown. Violins show distribution, boxplots show quartiles."
      )
    save_plot(file.path(output_dir, "all_metrics_combined.pdf"), combined, width = 15, height = 12)
    figures$combined <- file.path(output_dir, "all_metrics_combined.pdf")
  }

  figures
}


#' Generate tissue-specific visualizations
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_tissue_specific_figures <- function(plot_df, stat_results, output_dir) {

  figures <- list()
  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac", "n_communities", "global_clust_coef")
  available <- intersect(metrics, names(plot_df))

  # 1. Tissue comparison for each metric with stats
  tissue_plots <- list()
  for (metric in available) {
    pbmc_vals <- plot_df[[metric]][plot_df$tissue == "PBMC"]
    kidney_vals <- plot_df[[metric]][plot_df$tissue == "Kidney"]

    # Wilcoxon test
    wt <- wilcox.test(pbmc_vals, kidney_vals)
    d <- cohens_d(pbmc_vals, kidney_vals)

    tissue_plots[[metric]] <- ggplot(plot_df, aes(x = tissue, y = .data[[metric]], fill = tissue)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
      scale_fill_manual(values = TISSUE_COLORS) +
      labs(
        title = gsub("_", " ", metric),
        subtitle = sprintf("p = %.2e, d = %.2f", wt$p.value, d),
        x = "", y = ""
      ) +
      theme_tcr() +
      theme(legend.position = "none")
  }

  combined_tissue <- patchwork::wrap_plots(tissue_plots, ncol = 3) +
    patchwork::plot_annotation(
      title = "PBMC vs Kidney Network Metrics",
      subtitle = "Wilcoxon rank-sum test p-values and Cohen's d effect sizes"
    )
  save_plot(file.path(output_dir, "tissue_comparison_all_metrics.pdf"), combined_tissue, width = 14, height = 10)
  figures$tissue_comparison <- file.path(output_dir, "tissue_comparison_all_metrics.pdf")

  # 2. Tissue x Outcome interaction plots
  for (metric in available[1:min(4, length(available))]) {
    # Two-way ANOVA style visualization
    summary_df <- plot_df %>%
      group_by(tissue, status_3mo) %>%
      summarise(
        mean_val = mean(.data[[metric]], na.rm = TRUE),
        se_val = sd(.data[[metric]], na.rm = TRUE) / sqrt(n()),
        n = n(),
        .groups = "drop"
      )

    p <- ggplot(summary_df, aes(x = tissue, y = mean_val, fill = status_3mo)) +
      geom_bar(stat = "identity", position = position_dodge(0.9), alpha = 0.8) +
      geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                    position = position_dodge(0.9), width = 0.25) +
      scale_fill_manual(values = OUTCOME_COLORS) +
      labs(
        title = sprintf("%s: Tissue x Outcome Interaction", gsub("_", " ", tools::toTitleCase(metric))),
        x = "Tissue",
        y = sprintf("Mean %s (± SE)", gsub("_", " ", metric)),
        fill = "Outcome"
      ) +
      theme_tcr()

    save_plot(file.path(output_dir, sprintf("tissue_outcome_interaction_%s.pdf", metric)), p, width = 9, height = 6)
    figures[[paste0("interaction_", metric)]] <- file.path(output_dir, sprintf("tissue_outcome_interaction_%s.pdf", metric))
  }

  # 3. Within-tissue outcome comparisons
  for (tiss in c("PBMC", "Kidney")) {
    tissue_df <- plot_df %>% filter(tissue == tiss)

    tissue_metric_plots <- list()
    for (metric in available[1:min(4, length(available))]) {
      kw_p <- kruskal.test(as.formula(paste(metric, "~ status_3mo")), tissue_df)$p.value

      tissue_metric_plots[[metric]] <- ggplot(tissue_df, aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
        geom_violin(alpha = 0.7) +
        geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        geom_jitter(width = 0.1, alpha = 0.3) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        labs(title = gsub("_", " ", metric), subtitle = sprintf("p = %.3f", kw_p), x = "", y = "") +
        theme_tcr() +
        theme(legend.position = "none")
    }

    combined <- patchwork::wrap_plots(tissue_metric_plots, ncol = 2) +
      patchwork::plot_annotation(
        title = sprintf("%s: Network Metrics by Outcome", tiss),
        subtitle = "Kruskal-Wallis p-values"
      )
    save_plot(file.path(output_dir, sprintf("%s_metrics_by_outcome.pdf", tolower(tiss))), combined, width = 10, height = 10)
    figures[[paste0(tolower(tiss), "_by_outcome")]] <- file.path(output_dir, sprintf("%s_metrics_by_outcome.pdf", tolower(tiss)))
  }

  figures
}


#' Generate temporal analysis visualizations
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_temporal_figures <- function(plot_df, stat_results, output_dir) {

  figures <- list()
  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac", "n_communities", "global_clust_coef")
  available <- intersect(metrics, names(plot_df))

  # 1. Individual patient trajectories with group means for each metric
  for (metric in available) {
    # Calculate interaction p-value if available
    int_p <- tryCatch({
      if (!is.null(stat_results$temporal[[metric]]$p_interaction)) {
        stat_results$temporal[[metric]]$p_interaction
      } else {
        NA
      }
    }, error = function(e) NA)

    p <- ggplot(plot_df, aes(x = timepoint, y = .data[[metric]], color = status_3mo, group = sample_id)) +
      geom_line(alpha = 0.25, linewidth = 0.5) +
      geom_point(alpha = 0.4, size = 1.5) +
      stat_summary(aes(group = status_3mo), fun = mean, geom = "line", linewidth = 2) +
      stat_summary(aes(group = status_3mo, fill = status_3mo), fun.data = mean_se,
                   geom = "ribbon", alpha = 0.15, color = NA) +
      scale_color_manual(values = OUTCOME_COLORS) +
      scale_fill_manual(values = OUTCOME_COLORS) +
      facet_wrap(~tissue) +
      labs(
        title = sprintf("Temporal Trajectories: %s", gsub("_", " ", tools::toTitleCase(metric))),
        subtitle = if (!is.na(int_p)) sprintf("Time x Outcome interaction p = %.4f", int_p) else "Individual trajectories with group means (± SE)",
        x = "Months Post-Transplant",
        y = gsub("_", " ", metric),
        color = "Outcome",
        fill = "Outcome"
      ) +
      theme_tcr()

    save_plot(file.path(output_dir, sprintf("temporal_%s.pdf", metric)), p, width = 12, height = 6)
    figures[[paste0("temporal_", metric)]] <- file.path(output_dir, sprintf("temporal_%s.pdf", metric))
  }

  # 2. Spaghetti plot with smoothed trends
  for (metric in available[1:min(3, length(available))]) {
    p <- ggplot(plot_df, aes(x = timepoint, y = .data[[metric]], color = status_3mo)) +
      geom_line(aes(group = sample_id), alpha = 0.15) +
      geom_smooth(aes(group = status_3mo), method = "loess", se = TRUE, linewidth = 1.5) +
      scale_color_manual(values = OUTCOME_COLORS) +
      facet_wrap(~tissue) +
      labs(
        title = sprintf("%s: Smoothed Trajectories", gsub("_", " ", tools::toTitleCase(metric))),
        subtitle = "LOESS smoothing with 95% confidence bands",
        x = "Months Post-Transplant",
        y = gsub("_", " ", metric),
        color = "Outcome"
      ) +
      theme_tcr()

    save_plot(file.path(output_dir, sprintf("temporal_smoothed_%s.pdf", metric)), p, width = 12, height = 6)
    figures[[paste0("smoothed_", metric)]] <- file.path(output_dir, sprintf("temporal_smoothed_%s.pdf", metric))
  }

  # 3. Timepoint-specific boxplots
  for (metric in available[1:min(3, length(available))]) {
    p <- ggplot(plot_df, aes(x = factor(timepoint), y = .data[[metric]], fill = status_3mo)) +
      geom_boxplot(position = position_dodge(0.8), alpha = 0.7, outlier.shape = NA) +
      geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                 alpha = 0.4, size = 1) +
      scale_fill_manual(values = OUTCOME_COLORS) +
      facet_wrap(~tissue) +
      labs(
        title = sprintf("%s at Each Timepoint", gsub("_", " ", tools::toTitleCase(metric))),
        x = "Months Post-Transplant",
        y = gsub("_", " ", metric),
        fill = "Outcome"
      ) +
      theme_tcr()

    save_plot(file.path(output_dir, sprintf("timepoint_boxplot_%s.pdf", metric)), p, width = 14, height = 6)
    figures[[paste0("timepoint_", metric)]] <- file.path(output_dir, sprintf("timepoint_boxplot_%s.pdf", metric))
  }

  # 4. Slope analysis visualization
  slope_df <- plot_df %>%
    group_by(sample_id, tissue, status_3mo) %>%
    filter(n() >= 2) %>%
    summarise(
      modularity_slope = coef(lm(modularity ~ timepoint))[2],
      density_slope = coef(lm(density ~ timepoint))[2],
      .groups = "drop"
    )

  if (nrow(slope_df) > 10) {
    p <- ggplot(slope_df, aes(x = status_3mo, y = modularity_slope, fill = status_3mo)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.5) +
      scale_fill_manual(values = OUTCOME_COLORS) +
      facet_wrap(~tissue) +
      labs(
        title = "Modularity Trajectory Slopes by Outcome",
        subtitle = "Positive slope = increasing modularity over time",
        x = "Clinical Outcome",
        y = "Modularity Slope (per month)"
      ) +
      theme_tcr() +
      theme(legend.position = "none")

    # Add Kruskal-Wallis test
    kw_p <- kruskal.test(modularity_slope ~ status_3mo, slope_df)$p.value
    p <- p + labs(caption = sprintf("Kruskal-Wallis p = %.4f", kw_p))

    save_plot(file.path(output_dir, "trajectory_slopes.pdf"), p, width = 10, height = 6)
    figures$slopes <- file.path(output_dir, "trajectory_slopes.pdf")
  }

  figures
}


#' Generate HLA mismatch visualizations
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_hla_figures <- function(plot_df, stat_results, output_dir) {

  figures <- list()

  # Check for HLA data
  hla_cols <- grep("hla_mismatch", names(plot_df), value = TRUE, ignore.case = TRUE)
  if (length(hla_cols) == 0) {
    log_message("  No HLA mismatch data available")
    return(figures)
  }

  # Create categorical HLA mismatch if not exists
  if (!"hla_mismatch_cat" %in% names(plot_df) && "hla_mismatch" %in% names(plot_df)) {
    plot_df <- plot_df %>%
      mutate(
        hla_mismatch_num = as.numeric(hla_mismatch),
        hla_mismatch_cat = case_when(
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

  # 1. Metrics by HLA mismatch category
  for (metric in available) {
    hla_df <- plot_df %>% filter(!is.na(hla_mismatch_cat))

    if (nrow(hla_df) < 20) next

    kw_p <- kruskal.test(as.formula(paste(metric, "~ hla_mismatch_cat")), hla_df)$p.value

    p <- ggplot(hla_df, aes(x = hla_mismatch_cat, y = .data[[metric]], fill = hla_mismatch_cat)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
      scale_fill_viridis_d(option = "D", end = 0.9) +
      facet_wrap(~tissue) +
      labs(
        title = sprintf("%s by HLA Mismatch Level", gsub("_", " ", tools::toTitleCase(metric))),
        subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_p),
        x = "HLA Mismatch Category",
        y = gsub("_", " ", metric)
      ) +
      theme_tcr() +
      theme(legend.position = "none")

    save_plot(file.path(output_dir, sprintf("hla_%s.pdf", metric)), p, width = 10, height = 6)
    figures[[paste0("hla_", metric)]] <- file.path(output_dir, sprintf("hla_%s.pdf", metric))
  }

  # 2. HLA x Outcome interaction
  if ("hla_mismatch_cat" %in% names(plot_df)) {
    hla_df <- plot_df %>% filter(!is.na(hla_mismatch_cat))

    # Summary for interaction plot
    summary_df <- hla_df %>%
      group_by(hla_mismatch_cat, status_3mo) %>%
      summarise(
        mean_mod = mean(modularity, na.rm = TRUE),
        se_mod = sd(modularity, na.rm = TRUE) / sqrt(n()),
        n = n(),
        .groups = "drop"
      )

    p <- ggplot(summary_df, aes(x = hla_mismatch_cat, y = mean_mod, color = status_3mo, group = status_3mo)) +
      geom_point(size = 3) +
      geom_line(linewidth = 1.2) +
      geom_errorbar(aes(ymin = mean_mod - se_mod, ymax = mean_mod + se_mod), width = 0.2) +
      scale_color_manual(values = OUTCOME_COLORS) +
      labs(
        title = "HLA Mismatch x Clinical Outcome Interaction",
        subtitle = "Network modularity by HLA mismatch level and outcome",
        x = "HLA Mismatch Category",
        y = "Mean Modularity (± SE)",
        color = "Outcome"
      ) +
      theme_tcr()

    save_plot(file.path(output_dir, "hla_outcome_interaction.pdf"), p, width = 10, height = 6)
    figures$hla_outcome_interaction <- file.path(output_dir, "hla_outcome_interaction.pdf")
  }

  # 3. HLA continuous correlation
  if ("hla_mismatch_num" %in% names(plot_df) || "hla_mismatch" %in% names(plot_df)) {
    hla_col <- if ("hla_mismatch_num" %in% names(plot_df)) "hla_mismatch_num" else "hla_mismatch"
    hla_df <- plot_df %>%
      filter(!is.na(.data[[hla_col]])) %>%
      mutate(hla_numeric = as.numeric(.data[[hla_col]]))

    if (nrow(hla_df) > 20) {
      for (metric in available[1:min(2, length(available))]) {
        cor_test <- cor.test(hla_df$hla_numeric, hla_df[[metric]], method = "spearman")

        p <- ggplot(hla_df, aes(x = hla_numeric, y = .data[[metric]])) +
          geom_point(aes(color = status_3mo), alpha = 0.6, size = 2) +
          geom_smooth(method = "lm", color = "black", linetype = "dashed") +
          scale_color_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = sprintf("%s vs HLA Mismatch Count", gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("Spearman rho = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
            x = "HLA Mismatch Count",
            y = gsub("_", " ", metric),
            color = "Outcome"
          ) +
          theme_tcr()

        save_plot(file.path(output_dir, sprintf("hla_scatter_%s.pdf", metric)), p, width = 12, height = 6)
        figures[[paste0("hla_scatter_", metric)]] <- file.path(output_dir, sprintf("hla_scatter_%s.pdf", metric))
      }
    }
  }

  figures
}


#' Generate DRTC analysis visualizations
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_drtc_figures <- function(plot_df, stat_results, output_dir) {

  figures <- list()
  drtc_cols <- grep("DRTC", names(plot_df), value = TRUE)

  if (length(drtc_cols) == 0) {
    log_message("  No DRTC data available")
    return(figures)
  }

  log_message(sprintf("  Found DRTC columns: %s", paste(drtc_cols, collapse = ", ")))

  # Separate CD4 and CD8 DRTC columns
  cd4_cols <- grep("CD4.*DRTC", drtc_cols, value = TRUE)
  cd8_cols <- grep("CD8.*DRTC", drtc_cols, value = TRUE)
  all_fraction_cols <- grep("fraction", drtc_cols, value = TRUE)

  # ==========================================================================
  # 1. DRTC fractions by outcome (for all DRTC columns)
  # ==========================================================================
  for (drtc_col in all_fraction_cols) {
    tryCatch({
      valid_data <- plot_df %>% filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo))
      if (nrow(valid_data) < 20) next

      kw_test <- kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), valid_data)

      # Effect size (Reject vs Stable)
      reject_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Reject"]
      stable_vals <- valid_data[[drtc_col]][valid_data$status_3mo == "Stable"]
      d <- cohens_d(reject_vals, stable_vals)
      d_interp <- interpret_cohens_d(d)

      # Pairwise tests
      pairwise <- calculate_adjusted_pairwise(valid_data, drtc_col, "status_3mo",
                                              method = "wilcox.test", p_adjust_method = "BH")

      p <- ggplot(valid_data, aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
        geom_violin(alpha = 0.7, trim = FALSE) +
        geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        facet_wrap(~tissue) +
        labs(
          title = sprintf("%s by Clinical Outcome", gsub("_", " ", drtc_col)),
          subtitle = sprintf("Kruskal-Wallis p = %.4f | Cohen's d (Reject vs Stable) = %.2f (%s)",
                             kw_test$p.value, d, d_interp),
          x = "Clinical Outcome",
          y = "Fraction",
          caption = "Pairwise: Wilcoxon test with BH correction"
        ) +
        theme_tcr() +
        theme(legend.position = "none")

      # Add significance brackets
      if (requireNamespace("ggsignif", quietly = TRUE) && any(pairwise$p_adjusted < 0.1)) {
        sig_pairs <- pairwise %>% filter(p_adjusted < 0.1)
        y_max <- max(valid_data[[drtc_col]], na.rm = TRUE)
        y_range <- diff(range(valid_data[[drtc_col]], na.rm = TRUE))

        for (i in seq_len(min(nrow(sig_pairs), 3))) {
          p <- p + ggsignif::geom_signif(
            comparisons = list(c(sig_pairs$group1[i], sig_pairs$group2[i])),
            annotations = sig_pairs$label[i],
            y_position = y_max + (i * 0.12 * y_range),
            textsize = 3
          )
        }
      }

      save_plot(file.path(output_dir, sprintf("%s_by_outcome.pdf", drtc_col)), p, width = 10, height = 6)
      figures[[drtc_col]] <- file.path(output_dir, sprintf("%s_by_outcome.pdf", drtc_col))
    }, error = function(e) {
      log_message(sprintf("  Warning: Could not generate %s plot: %s", drtc_col, e$message))
    })
  }

  # ==========================================================================
  # 2. CD4 vs CD8 DRTC comparison (if both available)
  # ==========================================================================
  if (length(cd4_cols) > 0 && length(cd8_cols) > 0) {
    cd4_frac <- grep("fraction", cd4_cols, value = TRUE)[1]
    cd8_frac <- grep("fraction", cd8_cols, value = TRUE)[1]

    if (!is.na(cd4_frac) && !is.na(cd8_frac)) {
      tryCatch({
        compare_df <- plot_df %>%
          filter(!is.na(.data[[cd4_frac]]), !is.na(.data[[cd8_frac]])) %>%
          tidyr::pivot_longer(
            cols = c(all_of(cd4_frac), all_of(cd8_frac)),
            names_to = "cell_type",
            values_to = "drtc_fraction"
          ) %>%
          mutate(cell_type = ifelse(grepl("CD4", cell_type), "CD4", "CD8"))

        # Statistical test for CD4 vs CD8
        wt <- wilcox.test(drtc_fraction ~ cell_type, data = compare_df)

        p <- ggplot(compare_df, aes(x = cell_type, y = drtc_fraction, fill = cell_type)) +
          geom_violin(alpha = 0.7) +
          geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
          scale_fill_manual(values = c("CD4" = "#2ECC71", "CD8" = "#E74C3C")) +
          facet_grid(tissue ~ status_3mo) +
          labs(
            title = "CD4 vs CD8 DRTC Fractions",
            subtitle = sprintf("Wilcoxon p = %.4f (overall CD4 vs CD8)", wt$p.value),
            x = "T Cell Subset",
            y = "DRTC Fraction"
          ) +
          theme_tcr() +
          theme(legend.position = "none")

        save_plot(file.path(output_dir, "cd4_vs_cd8_drtc_comparison.pdf"), p, width = 12, height = 8)
        figures$cd4_cd8_comparison <- file.path(output_dir, "cd4_vs_cd8_drtc_comparison.pdf")

        # CD4/CD8 ratio analysis
        ratio_df <- plot_df %>%
          filter(!is.na(.data[[cd4_frac]]), !is.na(.data[[cd8_frac]]), .data[[cd8_frac]] > 0) %>%
          mutate(cd4_cd8_ratio = .data[[cd4_frac]] / .data[[cd8_frac]])

        if (nrow(ratio_df) > 20) {
          kw_ratio <- kruskal.test(cd4_cd8_ratio ~ status_3mo, ratio_df)

          p <- ggplot(ratio_df, aes(x = status_3mo, y = cd4_cd8_ratio, fill = status_3mo)) +
            geom_violin(alpha = 0.7) +
            geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
            geom_jitter(width = 0.1, alpha = 0.4) +
            scale_fill_manual(values = OUTCOME_COLORS) +
            scale_y_log10() +
            facet_wrap(~tissue) +
            labs(
              title = "CD4/CD8 DRTC Ratio by Clinical Outcome",
              subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_ratio$p.value),
              x = "Clinical Outcome",
              y = "CD4/CD8 DRTC Ratio (log scale)"
            ) +
            theme_tcr() +
            theme(legend.position = "none")

          save_plot(file.path(output_dir, "cd4_cd8_drtc_ratio.pdf"), p, width = 10, height = 6)
          figures$cd4_cd8_ratio <- file.path(output_dir, "cd4_cd8_drtc_ratio.pdf")
        }
      }, error = function(e) {
        log_message(sprintf("  Warning: CD4/CD8 comparison failed: %s", e$message))
      })
    }
  }

  # ==========================================================================
  # 3. DRTC temporal dynamics with statistical annotation
  # ==========================================================================
  for (drtc_col in all_fraction_cols) {
    tryCatch({
      valid_data <- plot_df %>% filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo), !is.na(timepoint))
      if (nrow(valid_data) < 30) next

      # Calculate time x outcome interaction p-value
      int_p <- tryCatch({
        model <- lm(as.formula(paste(drtc_col, "~ timepoint * status_3mo")), data = valid_data)
        anova(model)["timepoint:status_3mo", "Pr(>F)"]
      }, error = function(e) NA)

      p <- ggplot(valid_data, aes(x = timepoint, y = .data[[drtc_col]], color = status_3mo, group = sample_id)) +
        geom_line(alpha = 0.3, linewidth = 0.5) +
        geom_point(alpha = 0.5, size = 1.5) +
        stat_summary(aes(group = status_3mo), fun = mean, geom = "line", linewidth = 2) +
        stat_summary(aes(group = status_3mo, fill = status_3mo), fun.data = mean_se,
                     geom = "ribbon", alpha = 0.15, color = NA) +
        scale_color_manual(values = OUTCOME_COLORS) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        facet_wrap(~tissue) +
        labs(
          title = sprintf("%s Temporal Dynamics", gsub("_", " ", drtc_col)),
          subtitle = if (!is.na(int_p)) sprintf("Time x Outcome interaction p = %.4f", int_p)
                     else "Individual trajectories with group means (± SE)",
          x = "Months Post-Transplant",
          y = "DRTC Fraction",
          color = "Outcome"
        ) +
        theme_tcr()

      save_plot(file.path(output_dir, sprintf("%s_temporal.pdf", drtc_col)), p, width = 12, height = 6)
      figures[[paste0(drtc_col, "_temporal")]] <- file.path(output_dir, sprintf("%s_temporal.pdf", drtc_col))
    }, error = function(e) {
      log_message(sprintf("  Warning: Temporal plot for %s failed: %s", drtc_col, e$message))
    })
  }

  # ==========================================================================
  # 4. DRTC vs network metrics correlation (both CD4 and CD8)
  # ==========================================================================
  network_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac")
  available_metrics <- intersect(network_metrics, names(plot_df))

  for (drtc_col in all_fraction_cols) {
    for (metric in available_metrics) {
      tryCatch({
        valid_data <- plot_df %>% filter(!is.na(.data[[drtc_col]]), !is.na(.data[[metric]]))
        if (nrow(valid_data) < 20) next

        cor_test <- cor.test(valid_data[[drtc_col]], valid_data[[metric]],
                             method = "spearman", use = "complete.obs")

        p <- ggplot(valid_data, aes(x = .data[[drtc_col]], y = .data[[metric]])) +
          geom_point(aes(color = status_3mo), alpha = 0.6, size = 2) +
          geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
          scale_color_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = sprintf("%s vs %s", gsub("_", " ", drtc_col), gsub("_", " ", metric)),
            subtitle = sprintf("Spearman rho = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
            x = gsub("_", " ", drtc_col),
            y = gsub("_", " ", metric),
            color = "Outcome"
          ) +
          theme_tcr()

        filename <- sprintf("%s_vs_%s.pdf", gsub("_fraction", "", drtc_col), metric)
        save_plot(file.path(output_dir, filename), p, width = 12, height = 6)
        figures[[paste0(drtc_col, "_vs_", metric)]] <- file.path(output_dir, filename)
      }, error = function(e) NULL)
    }
  }

  # ==========================================================================
  # 5. DRTC combined summary figure
  # ==========================================================================
  if (length(all_fraction_cols) >= 2) {
    tryCatch({
      summary_plots <- list()

      # Add plots for each DRTC column
      for (i in seq_along(all_fraction_cols[1:min(4, length(all_fraction_cols))])) {
        drtc_col <- all_fraction_cols[i]
        valid_data <- plot_df %>% filter(!is.na(.data[[drtc_col]]), !is.na(status_3mo))
        if (nrow(valid_data) < 10) next

        kw_p <- tryCatch(kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), valid_data)$p.value,
                         error = function(e) NA)

        summary_plots[[drtc_col]] <- ggplot(valid_data, aes(x = status_3mo, y = .data[[drtc_col]], fill = status_3mo)) +
          geom_boxplot(alpha = 0.7, outlier.shape = NA) +
          geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
          scale_fill_manual(values = OUTCOME_COLORS) +
          labs(
            title = gsub("_", " ", gsub("_fraction", "", drtc_col)),
            subtitle = if (!is.na(kw_p)) sprintf("p = %.3f", kw_p) else "",
            x = "", y = "Fraction"
          ) +
          theme_tcr() +
          theme(legend.position = "none", plot.title = element_text(size = 10))
      }

      if (length(summary_plots) >= 2) {
        combined <- patchwork::wrap_plots(summary_plots, ncol = 2) +
          patchwork::plot_annotation(
            title = "DRTC Fractions Summary by Clinical Outcome",
            subtitle = "Kruskal-Wallis p-values shown"
          )
        save_plot(file.path(output_dir, "drtc_summary_combined.pdf"), combined, width = 12, height = 10)
        figures$drtc_summary <- file.path(output_dir, "drtc_summary_combined.pdf")
      }
    }, error = function(e) {
      log_message(sprintf("  Warning: DRTC summary figure failed: %s", e$message))
    })
  }

  log_message(sprintf("  Generated %d DRTC visualizations", length(figures)))
  figures
}


#' Generate statistical summary figures
#' @param plot_df Data
#' @param stat_results Stats
#' @param output_dir Output directory
#' @return List of figure paths
generate_statistical_summary_figures <- function(plot_df, stat_results, output_dir) {

  figures <- list()

  # 1. P-value summary heatmap
  metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac", "n_communities", "global_clust_coef")
  available <- intersect(metrics, names(plot_df))

  # Calculate p-values for different comparisons
  pval_matrix <- data.frame(metric = available)

  # Clinical outcome p-values
  pval_matrix$outcome_kw <- sapply(available, function(m) {
    tryCatch(kruskal.test(as.formula(paste(m, "~ status_3mo")), plot_df)$p.value, error = function(e) NA)
  })

  # Tissue p-values
  pval_matrix$tissue_wilcox <- sapply(available, function(m) {
    tryCatch(wilcox.test(plot_df[[m]] ~ plot_df$tissue)$p.value, error = function(e) NA)
  })

  # Timepoint effect (Kruskal-Wallis)
  pval_matrix$timepoint_kw <- sapply(available, function(m) {
    tryCatch(kruskal.test(as.formula(paste(m, "~ factor(timepoint)")), plot_df)$p.value, error = function(e) NA)
  })

  # Transform for plotting
  pval_long <- pval_matrix %>%
    tidyr::pivot_longer(cols = -metric, names_to = "comparison", values_to = "p_value") %>%
    mutate(
      neg_log_p = -log10(p_value),
      significance = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**",
        p_value < 0.05 ~ "*",
        p_value < 0.1 ~ ".",
        TRUE ~ ""
      ),
      comparison = factor(comparison, levels = c("outcome_kw", "tissue_wilcox", "timepoint_kw"),
                          labels = c("Clinical Outcome", "Tissue", "Timepoint"))
    )

  p <- ggplot(pval_long, aes(x = comparison, y = metric, fill = neg_log_p)) +
    geom_tile(color = "white") +
    geom_text(aes(label = significance), size = 5) +
    scale_fill_gradient2(low = "white", mid = "yellow", high = "red",
                         midpoint = -log10(0.05), name = "-log10(p)") +
    labs(
      title = "Statistical Significance Summary",
      subtitle = "Heatmap of p-values across comparisons. *** p<0.001, ** p<0.01, * p<0.05, . p<0.1",
      x = "Comparison Type",
      y = "Network Metric"
    ) +
    theme_tcr() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_plot(file.path(output_dir, "statistical_summary_heatmap.pdf"), p, width = 10, height = 8)
  figures$pvalue_heatmap <- file.path(output_dir, "statistical_summary_heatmap.pdf")

  # 2. Effect size forest plot
  effect_df <- data.frame(
    metric = available,
    effect_size = sapply(available, function(m) {
      reject_vals <- plot_df[[m]][plot_df$status_3mo == "Reject"]
      stable_vals <- plot_df[[m]][plot_df$status_3mo == "Stable"]
      cohens_d(reject_vals, stable_vals)
    })
  ) %>%
    mutate(
      abs_effect = abs(effect_size),
      direction = ifelse(effect_size > 0, "Higher in Reject", "Lower in Reject"),
      interpretation = sapply(abs_effect, interpret_cohens_d)
    ) %>%
    arrange(desc(abs_effect))

  p <- ggplot(effect_df, aes(x = reorder(metric, abs_effect), y = effect_size, fill = direction)) +
    geom_col(alpha = 0.8) +
    geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "gray30") +
    geom_hline(yintercept = c(-0.8, 0.8), linetype = "dashed", color = "black") +
    coord_flip() +
    scale_fill_manual(values = c("Higher in Reject" = "#E74C3C", "Lower in Reject" = "#3498DB")) +
    labs(
      title = "Effect Sizes: Reject vs Stable",
      subtitle = "Cohen's d. Dashed lines: small (0.2), medium (0.5), large (0.8)",
      x = "Network Metric",
      y = "Cohen's d (Reject - Stable)",
      fill = "Direction"
    ) +
    theme_tcr()

  save_plot(file.path(output_dir, "effect_size_forest.pdf"), p, width = 10, height = 7)
  figures$effect_sizes <- file.path(output_dir, "effect_size_forest.pdf")

  # 3. Sample size summary
  sample_summary <- plot_df %>%
    group_by(tissue, status_3mo, timepoint) %>%
    summarise(n = n(), .groups = "drop")

  p <- ggplot(sample_summary, aes(x = factor(timepoint), y = n, fill = status_3mo)) +
    geom_bar(stat = "identity", position = position_dodge(0.9)) +
    facet_wrap(~tissue) +
    scale_fill_manual(values = OUTCOME_COLORS) +
    labs(
      title = "Sample Size by Tissue, Timepoint, and Outcome",
      x = "Months Post-Transplant",
      y = "Number of Samples",
      fill = "Outcome"
    ) +
    theme_tcr()

  save_plot(file.path(output_dir, "sample_size_summary.pdf"), p, width = 12, height = 6)
  figures$sample_sizes <- file.path(output_dir, "sample_size_summary.pdf")

  figures
}
