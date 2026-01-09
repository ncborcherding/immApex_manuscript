# ==============================================================================
# REPERTOIRE SIZE NORMALIZATION UTILITIES
# ==============================================================================
#
# Functions to properly control for the vast differences in TCR repertoire sizes
# (from hundreds to hundreds of thousands of clones)
#
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

# ==============================================================================
# SIZE-NORMALIZED METRIC CALCULATIONS
# ==============================================================================

#' Add size-normalized and residualized network metrics
#'
#' Creates additional columns for each metric that are:
#' 1. log_n_nodes - log-transformed network size
#' 2. {metric}_resid - residuals after regressing out size effects
#' 3. {metric}_scaled - z-scored within size bins
#'
#' @param df Data frame with network metrics
#' @param metrics Vector of metric column names to normalize
#' @param size_col Column name for network size (default: "n_nodes")
#' @param n_bins Number of size bins for stratified normalization
#' @return Data frame with additional normalized columns
add_size_normalized_metrics <- function(
    df,
    metrics = c("modularity", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    size_col = "n_nodes",
    n_bins = 5
) {

  # Check inputs
  if(!size_col %in% colnames(df)) {
    warning(sprintf("Size column '%s' not found", size_col))
    return(df)
  }

  # Add log-transformed size
  df <- df %>%
    mutate(
      log_n_nodes = log10(.data[[size_col]] + 1),
      log_n_edges = if("n_edges" %in% colnames(.)) log10(n_edges + 1) else NA_real_
    )

  # Create size quantile bins
  df <- df %>%
    mutate(
      size_bin = ntile(.data[[size_col]], n_bins),
      size_category = case_when(
        .data[[size_col]] < 500 ~ "small (<500)",
        .data[[size_col]] < 2000 ~ "medium (500-2k)",
        .data[[size_col]] < 10000 ~ "large (2k-10k)",
        TRUE ~ "very_large (>10k)"
      ),
      size_category = factor(size_category,
                              levels = c("small (<500)", "medium (500-2k)",
                                         "large (2k-10k)", "very_large (>10k)"))
    )

  # For each metric, create residualized version
  available_metrics <- intersect(metrics, colnames(df))

  for(metric in available_metrics) {

    # Skip if too many NAs
    if(sum(!is.na(df[[metric]])) < 10) next

    # 1. Residualized metric (controlling for log(size))
    resid_col <- paste0(metric, "_resid")
    tryCatch({
      # Fit model: metric ~ log(n_nodes)
      model <- lm(
        as.formula(paste(metric, "~ log_n_nodes")),
        data = df,
        na.action = na.exclude
      )

      # Extract residuals (preserves NA positions)
      df[[resid_col]] <- residuals(model)

      # Also store the R² for this relationship
      r2 <- summary(model)$r.squared
      attr(df, paste0(metric, "_size_r2")) <- r2

    }, error = function(e) {
      warning(sprintf("Could not residualize %s: %s", metric, e$message))
      df[[resid_col]] <<- NA_real_
    })

    # 2. Z-scored within size bins
    scaled_col <- paste0(metric, "_scaled_by_size")
    df <- df %>%
      group_by(size_bin) %>%
      mutate(
        !!scaled_col := scale(.data[[metric]])[,1]
      ) %>%
      ungroup()
  }

  return(df)
}


#' Calculate size-correlation diagnostics for all metrics
#'
#' @param df Data frame with network metrics
#' @param metrics Metrics to check
#' @param size_col Size column name
#' @return Tibble with correlation statistics for each metric
diagnose_size_correlations <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac", "betweenness_mean"),
    size_col = "n_nodes"
) {

  available <- intersect(metrics, colnames(df))

  # Add log size if not present
  if(!"log_n_nodes" %in% colnames(df)) {
    df$log_n_nodes <- log10(df[[size_col]] + 1)
  }

  results <- map_dfr(available, function(metric) {

    vals <- df[[metric]]
    sizes <- df[[size_col]]
    log_sizes <- df$log_n_nodes

    # Correlation with raw size
    cor_raw <- cor.test(vals, sizes, method = "spearman", use = "complete.obs")

    # Correlation with log size
    cor_log <- cor.test(vals, log_sizes, method = "pearson", use = "complete.obs")

    # Linear model R²
    model <- lm(vals ~ log_sizes, na.action = na.exclude)
    r2 <- summary(model)$r.squared

    tibble(
      metric = metric,
      cor_spearman = cor_raw$estimate,
      cor_spearman_p = cor_raw$p.value,
      cor_pearson_log = cor_log$estimate,
      cor_pearson_log_p = cor_log$p.value,
      r_squared = r2,
      variance_explained_pct = r2 * 100,
      interpretation = case_when(
        r2 > 0.5 ~ "CRITICAL: >50% variance from size - must normalize",
        r2 > 0.25 ~ "HIGH: 25-50% variance from size - should normalize",
        r2 > 0.1 ~ "MODERATE: 10-25% variance from size - consider normalizing",
        TRUE ~ "LOW: <10% variance from size - likely robust"
      )
    )
  })

  return(results)
}


#' Test whether group differences survive size adjustment
#'
#' Compares models with and without size adjustment using likelihood ratio tests
#'
#' @param df Data frame
#' @param metric Metric to test
#' @param group_var Grouping variable (e.g., "status_3mo")
#' @param size_col Size column
#' @param include_random Include random effect for sample_id
#' @return List with model comparison results
test_size_adjusted_association <- function(
    df,
    metric,
    group_var = "status_3mo",
    size_col = "n_nodes",
    include_random = TRUE
) {

  # Remove NAs
  analysis_df <- df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[group_var]]),
           !is.na(.data[[size_col]])) %>%
    mutate(log_size = log10(.data[[size_col]] + 1))

  if(nrow(analysis_df) < 20) {
    return(list(error = "Insufficient data"))
  }

  results <- list()

  # Model 1: Unadjusted
  if(include_random && "sample_id" %in% colnames(analysis_df)) {
    formula_unadj <- as.formula(paste(metric, "~", group_var, "+ (1|sample_id)"))
    model_unadj <- tryCatch(
      lme4::lmer(formula_unadj, data = analysis_df, REML = FALSE),
      error = function(e) {
        # Fall back to lm
        lm(as.formula(paste(metric, "~", group_var)), data = analysis_df)
      }
    )
  } else {
    formula_unadj <- as.formula(paste(metric, "~", group_var))
    model_unadj <- lm(formula_unadj, data = analysis_df)
  }

  # Model 2: Size-adjusted (linear)
  if(include_random && "sample_id" %in% colnames(analysis_df)) {
    formula_adj <- as.formula(paste(metric, "~", group_var, "+ log_size + (1|sample_id)"))
    model_adj_linear <- tryCatch(
      lme4::lmer(formula_adj, data = analysis_df, REML = FALSE),
      error = function(e) {
        lm(as.formula(paste(metric, "~", group_var, "+ log_size")), data = analysis_df)
      }
    )
  } else {
    formula_adj <- as.formula(paste(metric, "~", group_var, "+ log_size"))
    model_adj_linear <- lm(formula_adj, data = analysis_df)
  }

  # Model 3: Size-adjusted (spline for non-linear relationship)
  tryCatch({
    if(include_random && "sample_id" %in% colnames(analysis_df)) {
      formula_spline <- as.formula(paste(metric, "~", group_var,
                                          "+ splines::ns(log_size, df=3) + (1|sample_id)"))
      model_adj_spline <- lme4::lmer(formula_spline, data = analysis_df, REML = FALSE)
    } else {
      formula_spline <- as.formula(paste(metric, "~", group_var,
                                          "+ splines::ns(log_size, df=3)"))
      model_adj_spline <- lm(formula_spline, data = analysis_df)
    }
    results$model_spline <- model_adj_spline
  }, error = function(e) NULL)

  # Extract p-values for group effect
  get_group_p <- function(model) {
    tryCatch({
      if(inherits(model, "lmerMod")) {
        anova_result <- car::Anova(model, type = 2)
        anova_result[group_var, "Pr(>Chisq)"]
      } else {
        anova_result <- anova(model)
        anova_result[group_var, "Pr(>F)"]
      }
    }, error = function(e) NA_real_)
  }

  p_unadj <- get_group_p(model_unadj)
  p_adj <- get_group_p(model_adj_linear)
  p_spline <- if(!is.null(results$model_spline)) get_group_p(results$model_spline) else NA

  # Effect size (standardized coefficient for group)
  get_effect_size <- function(model) {
    tryCatch({
      if(inherits(model, "lmerMod")) {
        coefs <- fixef(model)
      } else {
        coefs <- coef(model)
      }
      # Get the coefficient for the group effect (not intercept)
      group_coefs <- coefs[grepl(group_var, names(coefs))]
      if(length(group_coefs) > 0) mean(abs(group_coefs)) else NA
    }, error = function(e) NA)
  }

  results$summary <- tibble(
    metric = metric,
    group_var = group_var,
    n_obs = nrow(analysis_df),
    p_unadjusted = p_unadj,
    p_size_adjusted_linear = p_adj,
    p_size_adjusted_spline = p_spline,
    effect_unadj = get_effect_size(model_unadj),
    effect_adj = get_effect_size(model_adj_linear),
    conclusion = case_when(
      is.na(p_unadj) | is.na(p_adj) ~ "Could not test",
      p_unadj < 0.05 & p_adj < 0.05 ~ "ROBUST: Effect survives size adjustment",
      p_unadj < 0.05 & p_adj >= 0.05 ~ "CONFOUNDED: Effect explained by size",
      p_unadj >= 0.05 & p_adj < 0.05 ~ "MASKED: Effect revealed after adjustment",
      TRUE ~ "NO EFFECT: Not significant either way"
    )
  )

  results$model_unadjusted <- model_unadj
  results$model_adjusted <- model_adj_linear

  return(results)
}


#' Run comprehensive size adjustment analysis for all metrics
#'
#' @param unified_df Unified metrics data frame
#' @param group_var Grouping variable to test
#' @param metrics Metrics to analyze
#' @param output_dir Output directory for results
#' @return List with all size adjustment results
run_comprehensive_size_analysis <- function(
    unified_df,
    group_var = "status_3mo",
    metrics = c("modularity", "density", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    output_dir = NULL
) {

  message("Running comprehensive size adjustment analysis...")

  results <- list()

  # 1. Diagnose size correlations
  message("  Diagnosing size correlations...")
  results$correlations <- diagnose_size_correlations(unified_df, metrics)

  # Print correlation summary
  message("\n  Size correlation summary:")
  for(i in 1:nrow(results$correlations)) {
    row <- results$correlations[i,]
    message(sprintf("    %s: R² = %.1f%% - %s",
                    row$metric, row$variance_explained_pct, row$interpretation))
  }

  # 2. Add normalized metrics
  message("\n  Adding size-normalized metrics...")
  unified_df_norm <- add_size_normalized_metrics(unified_df, metrics)
  results$normalized_data <- unified_df_norm

  # 3. Test each metric with size adjustment
  message("\n  Testing group associations with size adjustment...")
  available <- intersect(metrics, colnames(unified_df))

  results$association_tests <- map_dfr(available, function(m) {
    test_result <- test_size_adjusted_association(unified_df, m, group_var)
    if(!is.null(test_result$summary)) {
      test_result$summary
    } else {
      tibble(metric = m, error = "Test failed")
    }
  })

  # Print summary
  message("\n  Association test results:")
  for(i in 1:nrow(results$association_tests)) {
    row <- results$association_tests[i,]
    message(sprintf("    %s: p(unadj)=%.4f, p(adj)=%.4f - %s",
                    row$metric,
                    ifelse(is.na(row$p_unadjusted), NA, row$p_unadjusted),
                    ifelse(is.na(row$p_size_adjusted_linear), NA, row$p_size_adjusted_linear),
                    row$conclusion))
  }

  # 4. Create diagnostic plots
  if(!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    # Save results
    readr::write_csv(results$correlations,
                     file.path(output_dir, "size_correlation_diagnostics.csv"))
    readr::write_csv(results$association_tests,
                     file.path(output_dir, "size_adjusted_associations.csv"))

    message(sprintf("\n  Results saved to: %s", output_dir))
  }

  # 5. Summary statistics
  results$summary <- list(
    metrics_confounded = sum(grepl("CONFOUNDED", results$association_tests$conclusion)),
    metrics_robust = sum(grepl("ROBUST", results$association_tests$conclusion)),
    metrics_masked = sum(grepl("MASKED", results$association_tests$conclusion)),
    high_size_correlation = sum(results$correlations$r_squared > 0.25)
  )

  return(results)
}


#' Create size-stratified analysis
#'
#' Repeats the primary analysis within size strata to check consistency
#'
#' @param unified_df Data frame
#' @param metric Metric to analyze
#' @param group_var Grouping variable
#' @param n_strata Number of size strata
#' @return Tibble with stratified results
stratified_size_analysis <- function(
    unified_df,
    metric,
    group_var = "status_3mo",
    n_strata = 3
) {

  # Create size strata
  df <- unified_df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[group_var]]), !is.na(n_nodes)) %>%
    mutate(size_stratum = ntile(n_nodes, n_strata))

  # Analyze within each stratum
  results <- map_dfr(1:n_strata, function(s) {
    stratum_df <- df %>% filter(size_stratum == s)

    size_range <- sprintf("%d-%d",
                          min(stratum_df$n_nodes),
                          max(stratum_df$n_nodes))

    # Run test
    test <- tryCatch({
      kruskal.test(as.formula(paste(metric, "~", group_var)), data = stratum_df)
    }, error = function(e) NULL)

    tibble(
      stratum = s,
      n_obs = nrow(stratum_df),
      size_range = size_range,
      median_size = median(stratum_df$n_nodes),
      p_value = if(!is.null(test)) test$p.value else NA,
      significant = if(!is.null(test)) test$p.value < 0.05 else NA
    )
  })

  # Check consistency
  n_sig <- sum(results$significant, na.rm = TRUE)
  results$consistency <- case_when(
    n_sig == n_strata ~ "Consistent across all size strata",
    n_sig == 0 ~ "No effect in any stratum",
    TRUE ~ sprintf("Inconsistent: significant in %d/%d strata", n_sig, n_strata)
  )

  return(results)
}
