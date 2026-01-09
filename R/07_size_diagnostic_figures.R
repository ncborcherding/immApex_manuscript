# ==============================================================================
# SIZE RELATIONSHIP DIAGNOSTIC FIGURES
# ==============================================================================
#
# Publication-quality figures showing the relationship between repertoire size
# and network metrics, and demonstrating that findings are robust to size
#
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggpubr)
  library(viridis)
})

# ==============================================================================
# INDIVIDUAL DIAGNOSTIC PLOTS
# ==============================================================================

#' Plot metric vs repertoire size with outcome coloring
#'
#' @param df Data frame with metrics
#' @param metric Metric column name
#' @param size_col Size column (default: "n_nodes")
#' @param group_col Grouping/color column (default: "status_3mo")
#' @param log_x Use log scale for x-axis
#' @param add_smooth Add regression lines per group
#' @param title Plot title
#' @return ggplot object
plot_metric_vs_size <- function(
    df,
    metric,
    size_col = "n_nodes",
    group_col = "status_3mo",
    log_x = TRUE,
    add_smooth = TRUE,
    title = NULL
) {

  if(!metric %in% colnames(df)) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Metric not found"))
  }

  # Prepare data
  plot_df <- df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[size_col]]))

  if(!is.null(group_col) && group_col %in% colnames(plot_df)) {
    plot_df <- plot_df %>% filter(!is.na(.data[[group_col]]))
  }

  # Calculate correlation
  cor_test <- cor.test(plot_df[[metric]], log10(plot_df[[size_col]] + 1),
                       method = "pearson")
  r_val <- round(cor_test$estimate, 3)
  p_val <- cor_test$p.value
  r2_val <- round(r_val^2 * 100, 1)

  # Build plot
  p <- ggplot(plot_df, aes(x = .data[[size_col]], y = .data[[metric]]))

  if(!is.null(group_col) && group_col %in% colnames(plot_df)) {
    p <- p + aes(color = .data[[group_col]])
  }

  p <- p +
    geom_point(alpha = 0.6, size = 2)

  if(add_smooth) {
    if(!is.null(group_col) && group_col %in% colnames(plot_df)) {
      p <- p + geom_smooth(method = "lm", se = TRUE, alpha = 0.2, linewidth = 1)
    } else {
      p <- p + geom_smooth(method = "lm", se = TRUE, color = "black",
                           alpha = 0.2, linewidth = 1)
    }
  }

  if(log_x) {
    p <- p + scale_x_log10(
      labels = scales::comma,
      breaks = scales::trans_breaks("log10", function(x) 10^x)
    )
  }

  # Add correlation annotation
  p <- p +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("r = %.3f\nR² = %.1f%%\np %s",
                             r_val, r2_val,
                             ifelse(p_val < 0.001, "< 0.001",
                                    sprintf("= %.3f", p_val))),
             hjust = 1.1, vjust = 1.5, size = 3.5, fontface = "italic")

  # Styling
  if(is.null(title)) {
    title <- sprintf("%s vs Repertoire Size", metric)
  }

  p <- p +
    labs(
      title = title,
      x = "Network Size (# nodes)",
      y = metric,
      color = group_col
    ) +
    scale_color_manual(
      values = c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154"),
      na.value = "grey50"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      panel.grid.minor = element_blank()
    )

  return(p)
}


#' Create boxplot comparing raw vs size-residualized metric
#'
#' @param df Data frame (should have both metric and metric_resid columns)
#' @param metric Base metric name
#' @param group_col Grouping variable
#' @param title Plot title
#' @return ggplot object
plot_raw_vs_residualized <- function(
    df,
    metric,
    group_col = "status_3mo",
    title = NULL
) {

  resid_col <- paste0(metric, "_resid")

  if(!metric %in% colnames(df)) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Metric not found"))
  }

  # Check if residualized version exists, create if not
  if(!resid_col %in% colnames(df)) {
    df <- df %>%
      mutate(log_n_nodes = log10(n_nodes + 1))

    model <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)
    df[[resid_col]] <- residuals(model)
  }

  # Prepare long-format data
  plot_df <- df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[group_col]])) %>%
    select(all_of(c(group_col, metric, resid_col))) %>%
    pivot_longer(
      cols = c(all_of(metric), all_of(resid_col)),
      names_to = "type",
      values_to = "value"
    ) %>%
    mutate(
      type = factor(type,
                    levels = c(metric, resid_col),
                    labels = c("Raw", "Size-Adjusted"))
    )

  # Run statistical tests for each type
  p_raw <- kruskal.test(
    as.formula(paste("value ~", group_col)),
    data = plot_df %>% filter(type == "Raw")
  )$p.value

  p_adj <- kruskal.test(
    as.formula(paste("value ~", group_col)),
    data = plot_df %>% filter(type == "Size-Adjusted")
  )$p.value

  # Build plot
  p <- ggplot(plot_df, aes(x = .data[[group_col]], y = value, fill = .data[[group_col]])) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
    facet_wrap(~type, scales = "free_y") +
    scale_fill_manual(
      values = c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")
    ) +
    labs(
      title = if(is.null(title)) sprintf("%s: Raw vs Size-Adjusted", metric) else title,
      subtitle = sprintf("Kruskal-Wallis p: Raw = %.4f, Adjusted = %.4f", p_raw, p_adj),
      x = NULL,
      y = metric
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
      strip.background = element_rect(fill = "grey95"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  # Add significance annotation
  p <- p +
    geom_text(
      data = tibble(
        type = factor(c("Raw", "Size-Adjusted"), levels = c("Raw", "Size-Adjusted")),
        label = c(
          ifelse(p_raw < 0.05, "*", "ns"),
          ifelse(p_adj < 0.05, "*", "ns")
        ),
        y_pos = Inf
      ),
      aes(x = 2, y = y_pos, label = label),
      inherit.aes = FALSE,
      vjust = 2, size = 5, fontface = "bold"
    )

  return(p)
}


#' Plot size distribution by clinical outcome
#'
#' @param df Data frame
#' @param size_col Size column
#' @param group_col Grouping variable
#' @param title Plot title
#' @return ggplot object
plot_size_distribution <- function(
    df,
    size_col = "n_nodes",
    group_col = "status_3mo",
    title = "Repertoire Size Distribution by Outcome"
) {

  plot_df <- df %>%
    filter(!is.na(.data[[size_col]]), !is.na(.data[[group_col]]))

  # Calculate group statistics
  stats <- plot_df %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      n = n(),
      median = median(.data[[size_col]]),
      mean = mean(.data[[size_col]]),
      .groups = "drop"
    )

  # Test for size differences
  size_test <- kruskal.test(
    as.formula(paste(size_col, "~", group_col)),
    data = plot_df
  )

  p <- ggplot(plot_df, aes(x = .data[[size_col]], fill = .data[[group_col]])) +
    geom_density(alpha = 0.5) +
    geom_rug(aes(color = .data[[group_col]]), alpha = 0.3) +
    scale_x_log10(labels = scales::comma) +
    scale_fill_manual(
      values = c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")
    ) +
    scale_color_manual(
      values = c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")
    ) +
    labs(
      title = title,
      subtitle = sprintf("Kruskal-Wallis p = %.4f (testing if size differs by outcome)",
                         size_test$p.value),
      x = "Network Size (# nodes, log scale)",
      y = "Density",
      fill = "Outcome",
      color = "Outcome"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")
    )

  return(p)
}


#' Create correlation heatmap of metrics with size
#'
#' @param df Data frame
#' @param metrics Vector of metric names
#' @param size_col Size column
#' @param title Plot title
#' @return ggplot object
plot_size_correlation_heatmap <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    size_col = "n_nodes",
    title = "Metric Correlations with Repertoire Size"
) {

  available <- intersect(metrics, colnames(df))

  if(length(available) == 0) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No metrics found"))
  }

  # Add log size
  df$log_size <- log10(df[[size_col]] + 1)

  # Calculate correlations
  cor_results <- map_dfr(available, function(m) {
    cor_test <- cor.test(df[[m]], df$log_size, method = "pearson", use = "complete.obs")
    tibble(
      metric = m,
      correlation = cor_test$estimate,
      p_value = cor_test$p.value,
      r_squared = cor_test$estimate^2
    )
  }) %>%
    mutate(
      sig = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**",
        p_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      label = sprintf("%.2f%s", correlation, sig),
      metric = factor(metric, levels = metric[order(abs(correlation), decreasing = TRUE)])
    )

  p <- ggplot(cor_results, aes(x = "log(size)", y = metric, fill = correlation)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = label), color = "black", size = 4, fontface = "bold") +
    scale_fill_gradient2(
      low = "#3498DB", mid = "white", high = "#E74C3C",
      midpoint = 0, limits = c(-1, 1),
      name = "Pearson r"
    ) +
    labs(
      title = title,
      subtitle = "Significance: * p<0.05, ** p<0.01, *** p<0.001",
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey50"),
      axis.text.y = element_text(face = "bold"),
      panel.grid = element_blank()
    )

  return(p)
}


#' Plot stratified analysis results
#'
#' Shows whether metric differences are consistent across size strata
#'
#' @param df Data frame
#' @param metric Metric to analyze
#' @param group_col Grouping variable
#' @param n_strata Number of size strata
#' @param title Plot title
#' @return ggplot object
plot_stratified_by_size <- function(
    df,
    metric,
    group_col = "status_3mo",
    n_strata = 3,
    title = NULL
) {

  if(!metric %in% colnames(df)) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Metric not found"))
  }

  # Create size strata
  plot_df <- df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[group_col]]), !is.na(n_nodes)) %>%
    mutate(
      size_stratum = ntile(n_nodes, n_strata),
      size_label = paste0("Size Q", size_stratum)
    )

  # Calculate stratum ranges for labels
  stratum_labels <- plot_df %>%
    group_by(size_stratum) %>%
    summarise(
      min_size = min(n_nodes),
      max_size = max(n_nodes),
      .groups = "drop"
    ) %>%
    mutate(
      label = sprintf("Q%d\n(%s-%s)",
                      size_stratum,
                      scales::comma(min_size),
                      scales::comma(max_size))
    )

  plot_df <- plot_df %>%
    left_join(stratum_labels %>% select(size_stratum, label), by = "size_stratum") %>%
    mutate(size_label = factor(label, levels = stratum_labels$label))

  # Test within each stratum
  stratum_tests <- plot_df %>%
    group_by(size_stratum) %>%
    summarise(
      p_value = tryCatch(
        kruskal.test(as.formula(paste(metric, "~", group_col)), data = cur_data())$p.value,
        error = function(e) NA
      ),
      .groups = "drop"
    )

  p <- ggplot(plot_df, aes(x = .data[[group_col]], y = .data[[metric]],
                            fill = .data[[group_col]])) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
    facet_wrap(~size_label, scales = "free_y", nrow = 1) +
    scale_fill_manual(
      values = c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")
    ) +
    labs(
      title = if(is.null(title)) sprintf("%s by Outcome within Size Strata", metric) else title,
      x = NULL,
      y = metric
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      strip.background = element_rect(fill = "grey95"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8)
    )

  # Add p-value annotations
  for(i in 1:nrow(stratum_labels)) {
    p_val <- stratum_tests$p_value[i]
    if(!is.na(p_val)) {
      p <- p + annotate(
        "text",
        x = 2, y = Inf,
        label = sprintf("p=%.3f", p_val),
        vjust = 1.5, size = 3,
        data = tibble(size_label = factor(stratum_labels$label[i],
                                           levels = stratum_labels$label))
      )
    }
  }

  return(p)
}


# ==============================================================================
# COMPREHENSIVE FIGURE GENERATORS
# ==============================================================================

#' Create comprehensive size diagnostic figure for a single metric
#'
#' @param df Data frame
#' @param metric Metric to analyze
#' @param group_col Grouping variable
#' @param output_path Optional output file path
#' @param width Figure width
#' @param height Figure height
#' @return patchwork object
create_metric_size_diagnostic <- function(
    df,
    metric,
    group_col = "status_3mo",
    output_path = NULL,
    width = 14,
    height = 10
) {

  # Panel A: Metric vs Size scatter
  p_scatter <- plot_metric_vs_size(df, metric, group_col = group_col,
                                    title = "A. Relationship with Repertoire Size")


  # Panel B: Raw vs Residualized boxplot
  p_boxplot <- plot_raw_vs_residualized(df, metric, group_col = group_col,
                                         title = "B. Raw vs Size-Adjusted")

  # Panel C: Stratified analysis
  p_stratified <- plot_stratified_by_size(df, metric, group_col = group_col,
                                           title = "C. Consistency Across Size Strata")

  # Combine
  combined <- (p_scatter | p_boxplot) / p_stratified +
    plot_layout(heights = c(1, 0.8)) +
    plot_annotation(
      title = sprintf("Size Adjustment Diagnostics: %s", metric),
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )
    )

  if(!is.null(output_path)) {
    ggsave(output_path, combined, width = width, height = height, dpi = 300)
    message(sprintf("Figure saved: %s", output_path))
  }

  return(combined)
}


#' Create summary figure showing all metrics' size relationships
#'
#' @param df Data frame
#' @param metrics Vector of metrics to include
#' @param group_col Grouping variable
#' @param output_path Optional output file path
#' @param width Figure width
#' @param height Figure height
#' @return patchwork object
create_size_summary_figure <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    group_col = "status_3mo",
    output_path = NULL,
    width = 16,
    height = 12
) {

  available <- intersect(metrics, colnames(df))

  if(length(available) == 0) {
    warning("No metrics found in data frame")
    return(NULL)
  }

  # Panel A: Size distribution
  p_size_dist <- plot_size_distribution(df, group_col = group_col,
                                         title = "A. Repertoire Size by Outcome")

  # Panel B: Correlation heatmap
  p_cor_heatmap <- plot_size_correlation_heatmap(df, metrics = available,
                                                  title = "B. Size Correlations")

  # Panel C: Grid of metric vs size plots
  scatter_plots <- map(available[1:min(4, length(available))], function(m) {
    plot_metric_vs_size(df, m, group_col = group_col, title = m) +
      theme(legend.position = "none")
  })

  p_scatter_grid <- wrap_plots(scatter_plots, ncol = 2) +
    plot_annotation(title = "C. Metric vs Size Relationships")

  # Panel D: Summary table as plot
  # Calculate size adjustment results
  adj_results <- map_dfr(available, function(m) {
    # Fit models
    df_clean <- df %>%
      filter(!is.na(.data[[m]]), !is.na(.data[[group_col]]), !is.na(n_nodes)) %>%
      mutate(log_size = log10(n_nodes + 1))

    p_unadj <- tryCatch({
      kruskal.test(as.formula(paste(m, "~", group_col)), data = df_clean)$p.value
    }, error = function(e) NA)

    # Size-adjusted (residuals)
    model <- lm(as.formula(paste(m, "~ log_size")), data = df_clean, na.action = na.exclude)
    df_clean$resid <- residuals(model)

    p_adj <- tryCatch({
      kruskal.test(as.formula(paste("resid ~", group_col)), data = df_clean)$p.value
    }, error = function(e) NA)

    tibble(
      Metric = m,
      `p (raw)` = p_unadj,
      `p (adj)` = p_adj,
      Conclusion = case_when(
        is.na(p_unadj) | is.na(p_adj) ~ "?",
        p_unadj < 0.05 & p_adj < 0.05 ~ "Robust",
        p_unadj < 0.05 & p_adj >= 0.05 ~ "Confounded",
        p_unadj >= 0.05 & p_adj < 0.05 ~ "Masked",
        TRUE ~ "No effect"
      )
    )
  })

  # Create table plot
  p_table <- ggplot() +
    annotate("text", x = 0, y = 1, label = "D. Size Adjustment Summary",
             hjust = 0, fontface = "bold", size = 5) +
    annotate("text", x = 0, y = 0.85,
             label = paste(capture.output(print(adj_results, n = Inf)), collapse = "\n"),
             hjust = 0, family = "mono", size = 3) +
    xlim(-0.1, 1) + ylim(0, 1.1) +
    theme_void()

  # Combine all
  top_row <- (p_size_dist | p_cor_heatmap) + plot_layout(widths = c(2, 1))
  middle_row <- p_scatter_grid
  bottom_row <- p_table

  combined <- top_row / middle_row / bottom_row +
    plot_layout(heights = c(1, 1.5, 0.6)) +
    plot_annotation(
      title = "Repertoire Size Diagnostic Analysis",
      subtitle = "Assessing the impact of size variation on network metric comparisons",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40")
      )
    )

  if(!is.null(output_path)) {
    ggsave(output_path, combined, width = width, height = height, dpi = 300)
    message(sprintf("Figure saved: %s", output_path))
  }

  return(combined)
}


#' Create before/after size adjustment comparison figure
#'
#' Shows boxplots of all metrics, raw vs adjusted side by side
#'
#' @param df Data frame
#' @param metrics Metrics to include
#' @param group_col Grouping variable
#' @param output_path Optional output path
#' @param width Figure width
#' @param height Figure height
#' @return ggplot object
create_adjustment_comparison_figure <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "n_communities"),
    group_col = "status_3mo",
    output_path = NULL,
    width = 14,
    height = 10
) {

  available <- intersect(metrics, colnames(df))

  # Add residualized versions
  df <- df %>%
    mutate(log_n_nodes = log10(n_nodes + 1))

  for(m in available) {
    resid_col <- paste0(m, "_resid")
    if(!resid_col %in% colnames(df)) {
      model <- lm(as.formula(paste(m, "~ log_n_nodes")), data = df, na.action = na.exclude)
      df[[resid_col]] <- residuals(model)
    }
  }

  # Create long format
  raw_cols <- available
  resid_cols <- paste0(available, "_resid")

  plot_df <- df %>%
    select(all_of(c(group_col, raw_cols, resid_cols))) %>%
    pivot_longer(
      cols = -all_of(group_col),
      names_to = "variable",
      values_to = "value"
    ) %>%
    mutate(
      metric = str_remove(variable, "_resid"),
      type = ifelse(str_detect(variable, "_resid"), "Size-Adjusted", "Raw"),
      type = factor(type, levels = c("Raw", "Size-Adjusted"))
    ) %>%
    filter(!is.na(value), !is.na(.data[[group_col]]))

  # Calculate p-values for annotations
  p_values <- plot_df %>%
    group_by(metric, type) %>%
    summarise(
      p_value = tryCatch(
        kruskal.test(value ~ .data[[group_col]])$p.value,
        error = function(e) NA
      ),
      .groups = "drop"
    ) %>%
    mutate(
      sig = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**",
        p_value < 0.05 ~ "*",
        TRUE ~ "ns"
      ),
      y_pos = Inf
    )

  p <- ggplot(plot_df, aes(x = .data[[group_col]], y = value, fill = .data[[group_col]])) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.3, size = 0.8) +
    facet_grid(metric ~ type, scales = "free_y") +
    geom_text(
      data = p_values,
      aes(x = 2, y = y_pos, label = sig),
      inherit.aes = FALSE,
      vjust = 1.5, size = 4, fontface = "bold"
    ) +
    scale_fill_manual(
      values = c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")
    ) +
    labs(
      title = "Network Metrics: Raw vs Size-Adjusted",
      subtitle = "Kruskal-Wallis significance: *** p<0.001, ** p<0.01, * p<0.05, ns = not significant",
      x = NULL,
      y = "Metric Value"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
      strip.background = element_rect(fill = "grey95"),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  if(!is.null(output_path)) {
    ggsave(output_path, p, width = width, height = height, dpi = 300)
    message(sprintf("Figure saved: %s", output_path))
  }

  return(p)
}


# ==============================================================================
# MASTER FUNCTION
# ==============================================================================

#' Generate all size diagnostic figures
#'
#' @param unified_df Unified metrics data frame
#' @param output_dir Output directory for figures
#' @param metrics Metrics to analyze
#' @param group_col Grouping variable
#' @return List of generated figure paths
generate_size_diagnostic_figures <- function(
    unified_df,
    output_dir,
    metrics = c("modularity", "density", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    group_col = "status_3mo"
) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  figure_paths <- list()
  available <- intersect(metrics, colnames(unified_df))

  message("Generating size diagnostic figures...")

  # 1. Summary figure
  message("  Creating summary figure...")
  tryCatch({
    create_size_summary_figure(
      unified_df,
      metrics = available,
      group_col = group_col,
      output_path = file.path(output_dir, "Fig_size_diagnostic_summary.pdf")
    )
    figure_paths$summary <- file.path(output_dir, "Fig_size_diagnostic_summary.pdf")
  }, error = function(e) message("    Failed: ", e$message))

  # 2. Adjustment comparison
  message("  Creating adjustment comparison figure...")
  tryCatch({
    create_adjustment_comparison_figure(
      unified_df,
      metrics = available[1:min(4, length(available))],
      group_col = group_col,
      output_path = file.path(output_dir, "Fig_raw_vs_adjusted_comparison.pdf")
    )
    figure_paths$comparison <- file.path(output_dir, "Fig_raw_vs_adjusted_comparison.pdf")
  }, error = function(e) message("    Failed: ", e$message))

  # 3. Individual metric diagnostics (for key metrics)
  key_metrics <- intersect(c("modularity", "mean_degree"), available)
  for(m in key_metrics) {
    message(sprintf("  Creating diagnostic for %s...", m))
    tryCatch({
      create_metric_size_diagnostic(
        unified_df,
        metric = m,
        group_col = group_col,
        output_path = file.path(output_dir, sprintf("Fig_size_diagnostic_%s.pdf", m))
      )
      figure_paths[[m]] <- file.path(output_dir, sprintf("Fig_size_diagnostic_%s.pdf", m))
    }, error = function(e) message("    Failed: ", e$message))
  }

  message(sprintf("Figures saved to: %s", output_dir))

  return(figure_paths)
}
