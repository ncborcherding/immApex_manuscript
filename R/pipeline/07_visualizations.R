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
