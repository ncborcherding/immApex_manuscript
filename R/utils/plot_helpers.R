# ==============================================================================
# PLOTTING HELPER FUNCTIONS
# ==============================================================================
#
# Visualization utilities for TCR network analysis
#
# ==============================================================================

# Consistent color mapping for clinical outcomes
.outcome_cols <- c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")

# Consistent color mapping for tissues
.tissue_cols <- c("PBMC" = "#3498DB", "Kidney" = "#E74C3C")

# Consistent color mapping for HLA mismatch categories
.hla_mm_cols <- c("0" = "#2ECC71", "1-2" = "#F1C40F", "3-4" = "#E67E22", "5-6" = "#E74C3C")

#' Save a plot with safe defaults
#' @param path Output file path
#' @param p ggplot object
#' @param width Plot width in inches
#' @param height Plot height in inches
.save_plot <- function(path, p, width = 10, height = 6) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path, p, width = width, height = height, limitsize = FALSE)
}

#' Check if data frame has required columns
#' @param df Data frame
#' @param cols Vector of column names
#' @return Logical
.has_cols <- function(df, cols) {
  all(cols %in% colnames(df))
}

#' Create partial effect plot from a fitted model
#' @param model Fitted model object
#' @param var Variable name to plot
#' @param title_txt Plot title
#' @return ggplot object
.plot_partial_effect <- function(model, var, title_txt) {
  eff <- ggeffects::ggpredict(model, terms = paste0(var, " [all]"))
  ggplot2::ggplot(eff, ggplot2::aes(x = x, y = predicted,
                                     ymin = conf.low, ymax = conf.high)) +
    ggplot2::geom_ribbon(alpha = 0.2) +
    ggplot2::geom_line() +
    ggplot2::labs(title = title_txt, x = var, y = "Predicted value") +
    ggplot2::theme_bw(base_size = 11)
}

#' Create a themed ggplot base
#' @param base_size Base font size
#' @return ggplot theme
theme_tcr <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95"),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5)
    )
}

#' Create violin plot with jittered points for a metric
#' @param df Data frame
#' @param x_var X-axis variable (categorical)
#' @param y_var Y-axis variable (numeric)
#' @param fill_var Fill variable (optional)
#' @param title_txt Plot title
#' @param x_lab X-axis label
#' @param y_lab Y-axis label
#' @return ggplot object
plot_violin_with_points <- function(df, x_var, y_var, fill_var = NULL,
                                     title_txt = "", x_lab = "", y_lab = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes_string(x = x_var, y = y_var))

  if(!is.null(fill_var)) {
    p <- p + ggplot2::aes_string(fill = fill_var)
  }

  p <- p +
    ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
    ggplot2::stat_summary(fun = median, geom = "crossbar",
                          width = 0.3, color = "black", linewidth = 0.5) +
    ggplot2::labs(title = title_txt, x = x_lab, y = y_lab) +
    theme_tcr()

  p
}

#' Create boxplot with significance annotations
#' @param df Data frame
#' @param x_var X-axis variable (categorical)
#' @param y_var Y-axis variable (numeric)
#' @param fill_var Fill variable
#' @param comparisons List of comparisons for significance testing
#' @param title_txt Plot title
#' @return ggplot object
plot_boxplot_with_stats <- function(df, x_var, y_var, fill_var = NULL,
                                     comparisons = NULL, title_txt = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes_string(x = x_var, y = y_var))

  if(!is.null(fill_var)) {
    p <- p + ggplot2::aes_string(fill = fill_var)
  }

  p <- p +
    ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
    ggplot2::labs(title = title_txt) +
    theme_tcr()

  if(!is.null(comparisons)) {
    p <- p + ggpubr::stat_compare_means(
      comparisons = comparisons,
      method = "wilcox.test",
      label = "p.signif"
    )
  }

  p
}

#' Create trajectory plot for temporal data
#' @param df Data frame with timepoint and metric columns
#' @param y_var Metric variable name
#' @param group_var Grouping variable (e.g., sample_id)
#' @param color_var Color variable (e.g., status_3mo)
#' @param title_txt Plot title
#' @param y_lab Y-axis label
#' @return ggplot object
plot_trajectories <- function(df, y_var, group_var = "sample_id",
                               color_var = "status_3mo", title_txt = "", y_lab = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes_string(
    x = "timepoint", y = y_var,
    group = group_var, color = color_var
  )) +
    ggplot2::geom_line(alpha = 0.4) +
    ggplot2::geom_point(alpha = 0.6, size = 1.5) +
    ggplot2::stat_summary(
      ggplot2::aes_string(group = color_var),
      fun = mean, geom = "line",
      linewidth = 1.5, alpha = 0.9
    ) +
    ggplot2::labs(title = title_txt, x = "Timepoint (months)", y = y_lab) +
    ggplot2::scale_color_manual(values = .outcome_cols) +
    theme_tcr()

  p
}

#' Create heatmap of correlations between metrics
#' @param cor_matrix Correlation matrix
#' @param p_matrix P-value matrix (optional)
#' @param title_txt Plot title
#' @return NULL (saves plot or displays)
plot_correlation_heatmap <- function(cor_matrix, p_matrix = NULL, title_txt = "") {
  corrplot::corrplot(
    cor_matrix,
    method = "color",
    type = "upper",
    order = "hclust",
    tl.col = "black",
    tl.srt = 45,
    tl.cex = 0.7,
    addCoef.col = "black",
    number.cex = 0.6,
    p.mat = p_matrix,
    sig.level = 0.05,
    insig = "blank",
    title = title_txt,
    mar = c(0, 0, 2, 0)
  )
}

#' Create faceted density plot
#' @param df Data frame
#' @param x_var Variable to plot
#' @param fill_var Fill variable
#' @param facet_var Faceting variable
#' @param title_txt Plot title
#' @return ggplot object
plot_faceted_density <- function(df, x_var, fill_var = NULL,
                                  facet_var = NULL, title_txt = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes_string(x = x_var))

  if(!is.null(fill_var)) {
    p <- p + ggplot2::aes_string(fill = fill_var) +
      ggplot2::geom_density(alpha = 0.5)
  } else {
    p <- p + ggplot2::geom_density(fill = "steelblue", alpha = 0.5)
  }

  if(!is.null(facet_var)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_var)))
  }

  p <- p +
    ggplot2::labs(title = title_txt) +
    theme_tcr()

  p
}

#' Create ROC curve plot
#' @param roc_obj pROC roc object
#' @param title_txt Plot title
#' @param ci Show confidence interval
#' @return ggplot object
plot_roc_curve <- function(roc_obj, title_txt = "ROC Curve", ci = TRUE) {
  auc_val <- round(pROC::auc(roc_obj), 3)

  df <- data.frame(
    specificity = roc_obj$specificities,
    sensitivity = roc_obj$sensitivities
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = 1 - specificity, y = sensitivity)) +
    ggplot2::geom_line(color = "#440154", linewidth = 1.2) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                          linetype = "dashed", color = "grey50") +
    ggplot2::annotate("text", x = 0.7, y = 0.3,
                       label = paste0("AUC = ", auc_val),
                       size = 5, fontface = "bold") +
    ggplot2::labs(
      title = title_txt,
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    ggplot2::coord_equal() +
    theme_tcr()

  if(ci) {
    ci_obj <- pROC::ci.se(roc_obj, specificities = seq(0, 1, by = 0.05))
    ci_df <- data.frame(
      specificity = as.numeric(rownames(ci_obj)),
      lower = ci_obj[, 1],
      upper = ci_obj[, 3]
    )
    p <- p + ggplot2::geom_ribbon(
      data = ci_df,
      ggplot2::aes(x = 1 - specificity, y = NULL, ymin = lower, ymax = upper),
      alpha = 0.2, fill = "#440154"
    )
  }

  p
}

#' Create feature importance bar plot
#' @param importance_df Data frame with feature and importance columns
#' @param top_n Number of top features to show
#' @param title_txt Plot title
#' @return ggplot object
plot_feature_importance <- function(importance_df, top_n = 15, title_txt = "Feature Importance") {
  # Ensure proper column names
  if("MeanDecreaseGini" %in% colnames(importance_df)) {
    importance_df$importance <- importance_df$MeanDecreaseGini
  } else if("importance" %in% colnames(importance_df)) {
    # Already has importance column
  } else {
    importance_df$importance <- importance_df[[2]]  # Assume second column
  }

  if(!"feature" %in% colnames(importance_df)) {
    importance_df$feature <- rownames(importance_df)
  }

  # Get top features
  top_features <- importance_df %>%
    dplyr::arrange(dplyr::desc(importance)) %>%
    dplyr::slice_head(n = top_n)

  p <- ggplot2::ggplot(
    top_features,
    ggplot2::aes(x = stats::reorder(feature, importance), y = importance)
  ) +
    ggplot2::geom_col(fill = "#21908C", alpha = 0.8) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = title_txt, x = "Feature", y = "Importance") +
    theme_tcr()

  p
}
