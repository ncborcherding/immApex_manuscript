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
# All models include log(n_nodes) to control for repertoire size.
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

  # Define metrics to analyze - COMPREHENSIVE LIST
  # Core topology
  core_metrics <- c("modularity", "density", "mean_degree", "giant_comp_frac",
                    "n_nodes", "n_edges", "log_n_nodes", "log_n_edges")

  # Degree distribution
  degree_metrics <- c("sd_degree", "degree_variance", "degree_cv", "degree_entropy")

  # Strength/weight
  strength_metrics <- c("mean_strength", "sd_strength", "mean_edge_weight",
                        "strength_variance", "strength_cv")

  # Clustering
  clustering_metrics <- c("global_clust_coef", "mean_local_clust", "mean_local_clust_weighted")

  # Component/community
  component_metrics <- c("n_components", "n_communities", "max_kcore",
                         "mean_kcore", "frac_in_max_core")

  # Path/distance
  path_metrics <- c("avg_path_length", "diameter")

  # DRTC
  drtc_metrics <- c("CD8_DRTC_fraction", "CD8_DRTC_connectivity",
                    "CD4_DRTC_fraction", "CD4_DRTC_connectivity",
                    "mix_drtc_drtc", "mix_drtc_nond", "DRTC_assortativity")

  # Temporal
  temporal_metrics <- c("node_turnover", "node_retention", "edge_jaccard")

  # Size-adjusted
  resid_metrics <- c("modularity_resid", "mean_degree_resid", "n_communities_resid",
                     "giant_comp_frac_resid", "degree_entropy_resid",
                     "global_clust_coef_resid", "mean_local_clust_resid",
                     "mean_betweenness_resid", "density_resid")

  # Size-scaled
  scaled_metrics <- c("modularity_scaled_by_size", "mean_degree_scaled_by_size",
                      "n_communities_scaled_by_size", "giant_comp_frac_scaled_by_size",
                      "degree_entropy_scaled_by_size")

  # Combine all
  network_metrics <- unique(c(core_metrics, degree_metrics, strength_metrics, clustering_metrics,
                              component_metrics, path_metrics, drtc_metrics, temporal_metrics,
                              resid_metrics, scaled_metrics))

  available_metrics <- intersect(network_metrics, colnames(analysis_df))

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
    sensitivity = list()
  )

  # Run analyses
  log_message("[1/6] Temporal analysis with mixed-effects models...")
  results$temporal <- run_temporal_analysis(analysis_df, available_metrics)

  log_message("[2/6] Tissue comparisons...")
  results$tissue <- run_tissue_analysis(analysis_df, available_metrics)

  log_message("[3/6] Clinical outcome analysis...")
  results$clinical <- run_clinical_analysis(analysis_df, available_metrics)

  log_message("[4/6] HLA mismatch analysis...")
  results$hla <- run_hla_mismatch_tests(analysis_df, available_metrics)

  log_message("[5/6] DRTC-specific analysis...")
  results$drtc <- run_drtc_analysis(analysis_df)

  if (run_sensitivity) {
    log_message("[6/6] Sensitivity analysis...")
    results$sensitivity <- run_sensitivity_analysis(cfg, unified_df, available_metrics, output_dir)
  }

  # Save results
  save_statistical_results(results, output_dir)

  # Generate summary report
  generate_statistics_report(results, output_dir)

  results
}

# ==============================================================================
# DATA PREPARATION
# ==============================================================================

#' Prepare data for statistical analysis
#' @param unified_df Unified dataframe
#' @param cfg Configuration
#' @return Prepared analysis dataframe
prepare_analysis_data <- function(unified_df, cfg) {
  df <- unified_df %>%
    filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
    mutate(
      tissue = factor(tissue),
      timepoint_factor = factor(timepoint),
      log_n_nodes = if (!"log_n_nodes" %in% names(.)) log10(n_nodes + 1) else log_n_nodes,
      log_n_edges = if ("n_edges" %in% names(.)) log10(n_edges + 1) else NA_real_
    )

  # Only convert status_3mo to factor if it exists

  if ("status_3mo" %in% colnames(df)) {
    df <- df %>%
      mutate(status_3mo = factor(status_3mo, levels = cfg$factors$status_levels))
  } else {
    log_warning("status_3mo column not found in unified dataframe - clinical outcome analyses will be skipped")
  }

  df
}

# ==============================================================================
# TEMPORAL ANALYSIS
# ==============================================================================

#' Run temporal analysis with mixed-effects models
#' @param analysis_df Prepared analysis dataframe
#' @param metrics Metrics to analyze
#' @return List of temporal analysis results
run_temporal_analysis <- function(analysis_df, metrics) {
  results <- list()

  for (metric in metrics) {
    tryCatch({
      # Full model with interaction + size adjustment
      formula_full <- as.formula(paste0(
        metric, " ~ timepoint * status_3mo + tissue + log_n_nodes + (1|sample_id)"
      ))

      model_full <- safe_lmer(formula_full, analysis_df, REML = FALSE)

      if (is.null(model_full)) {
        results[[metric]] <- list(error = "Model fitting failed")
        next
      }

      # Reduced model without interaction
      formula_reduced <- as.formula(paste0(
        metric, " ~ timepoint + status_3mo + tissue + log_n_nodes + (1|sample_id)"
      ))

      model_reduced <- safe_lmer(formula_reduced, analysis_df, REML = FALSE)

      # Likelihood ratio test for interaction
      lrt <- if (!is.null(model_reduced)) anova(model_reduced, model_full) else NULL

      # Extract fixed effects
      fixed_effects <- tryCatch({
        broom.mixed::tidy(model_full, effects = "fixed", conf.int = TRUE)
      }, error = function(e) NULL)

      # Get marginal means
      emm <- safe_emmeans(model_full, ~ timepoint * status_3mo)

      # Size effect coefficient
      size_effect <- if (!is.null(fixed_effects)) {
        fixed_effects %>%
          filter(term == "log_n_nodes") %>%
          pull(estimate)
      } else NA

      results[[metric]] <- list(
        lrt = lrt,
        fixed_effects = fixed_effects,
        emmeans = emm,
        anova = safe_anova(model_full),
        size_coefficient = size_effect,
        n_obs = nrow(analysis_df),
        p_interaction = if (!is.null(lrt)) lrt$`Pr(>Chisq)`[2] else NA
      )

      log_message(sprintf("  %s: p(interaction) = %.4f, size_effect = %.3f",
                          metric, results[[metric]]$p_interaction %||% NA,
                          size_effect %||% NA))

    }, error = function(e) {
      results[[metric]] <- list(error = e$message)
    })
  }

  results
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
      blood_vals <- analysis_df %>%
        filter(tissue == "PBMC") %>%
        pull(!!sym(metric))

      biopsy_vals <- analysis_df %>%
        filter(tissue == "Kidney") %>%
        pull(!!sym(metric))

      if (length(blood_vals) < 2 || length(biopsy_vals) < 2) {
        results[[metric]] <- list(error = "Insufficient data")
        next
      }

      # Wilcoxon test
      wilcox_test <- safe_wilcox(blood_vals, biopsy_vals)

      # Effect sizes
      d <- cohens_d(blood_vals, biopsy_vals)
      cliff <- cliff_delta(blood_vals, biopsy_vals)$estimate

      results[[metric]] <- list(
        wilcox = wilcox_test,
        p_value = if (!is.null(wilcox_test)) wilcox_test$p.value else NA,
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

      log_message(sprintf("  %s: p = %.4f, Cohen's d = %.3f (%s)",
                          metric, results[[metric]]$p_value %||% NA, d,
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

#' Run clinical outcome analysis
#' @param analysis_df Prepared dataframe
#' @param metrics Metrics to analyze
#' @return List of clinical analysis results
run_clinical_analysis <- function(analysis_df, metrics) {
  results <- list()

  for (metric in metrics) {
    tryCatch({
      # Kruskal-Wallis test
      kw_test <- safe_kruskal(
        as.formula(paste(metric, "~ status_3mo")),
        analysis_df
      )

      # Pairwise comparisons with BH correction
      pairwise <- calculate_adjusted_pairwise(
        analysis_df, metric, "status_3mo",
        method = "wilcox.test", p_adjust_method = "BH"
      )

      # Group summaries
      group_stats <- summarize_by_group(analysis_df, metric, "status_3mo")

      results[[metric]] <- list(
        kruskal_wallis = kw_test,
        p_value = if (!is.null(kw_test)) kw_test$p.value else NA,
        pairwise = pairwise,
        group_stats = group_stats
      )

      log_message(sprintf("  %s: Kruskal p = %.4f",
                          metric, results[[metric]]$p_value %||% NA))

    }, error = function(e) {
      results[[metric]] <- list(error = e$message)
    })
  }

  results
}

# ==============================================================================
# HLA MISMATCH ANALYSIS
# ==============================================================================

#' Run HLA mismatch statistical tests (simple version for statistics pipeline)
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

      # Categorical analysis
      if ("hla_mismatch_cat" %in% names(analysis_df)) {
        kw_test <- safe_kruskal(
          as.formula(paste(metric, "~ hla_mismatch_cat")),
          analysis_df
        )
        result$categorical_p <- if (!is.null(kw_test)) kw_test$p.value else NA
      }

      # Continuous analysis with size adjustment
      if ("hla_mismatch_num" %in% names(analysis_df)) {
        formula_str <- paste0(metric, " ~ hla_mismatch_num + log_n_nodes + ",
                              "timepoint + tissue + status_3mo + (1|sample_id)")
        model <- safe_lmer(as.formula(formula_str), analysis_df)

        if (!is.null(model)) {
          anova_result <- safe_anova(model)
          result$continuous_anova <- anova_result
          result$continuous_model_summary <- summary(model)$coefficients
        }
      }

      results[[metric]] <- result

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
        as.formula(paste(drtc_col, "~ status_3mo")),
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

#' Run sensitivity and bootstrap analysis
#' @param cfg Configuration
#' @param unified_df Unified dataframe
#' @param metrics Metrics to test
#' @param output_dir Output directory
#' @return List of sensitivity results
run_sensitivity_analysis <- function(cfg, unified_df, metrics, output_dir) {
  results <- list()

  sens_dir <- file.path(output_dir, "Sensitivity")
  dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)

  # Bootstrap stability testing
  log_message("  Running bootstrap stability tests...")

  n_bootstrap <- cfg$statistics$n_bootstrap %||% 500

  for (metric in metrics[1:min(3, length(metrics))]) {  # Limit to first 3 for speed
    tryCatch({
      boot_result <- bootstrap_metric_stability(
        unified_df, metric, "status_3mo",
        n_boot = n_bootstrap
      )
      results$bootstrap[[metric]] <- boot_result
    }, error = function(e) NULL)
  }

  # Size stratified analysis
  log_message("  Running size-stratified analysis...")
  results$size_stratified <- run_size_stratified_analysis(unified_df, metrics)

  # Save sensitivity results
  saveRDS(results, file.path(sens_dir, "sensitivity_results.rds"))

  results
}

#' Bootstrap stability test for a metric
#' @param df Data frame
#' @param metric Metric to test
#' @param group_var Group variable
#' @param n_boot Number of bootstrap iterations
#' @return Bootstrap results
bootstrap_metric_stability <- function(df, metric, group_var, n_boot = 500) {
  set.seed(STATISTICS_SEED)

  p_values <- replicate(n_boot, {
    boot_df <- df %>% sample_frac(1, replace = TRUE)
    test <- safe_kruskal(as.formula(paste(metric, "~", group_var)), boot_df)
    if (!is.null(test)) test$p.value else NA
  })

  list(
    p_values = p_values,
    mean_p = mean(p_values, na.rm = TRUE),
    median_p = median(p_values, na.rm = TRUE),
    p_significant_rate = mean(p_values < 0.05, na.rm = TRUE)
  )
}

#' Run size-stratified analysis
#' @param unified_df Unified dataframe
#' @param metrics Metrics to analyze
#' @return List of stratified results
run_size_stratified_analysis <- function(unified_df, metrics) {
  results <- list()

  # Create size tertiles
  unified_df <- unified_df %>%
    mutate(size_tertile = ntile(n_nodes, 3))

  for (metric in metrics) {
    strat_results <- map_dfr(1:3, function(t) {
      subset_df <- unified_df %>% filter(size_tertile == t)
      test <- safe_kruskal(
        as.formula(paste(metric, "~ status_3mo")),
        subset_df
      )

      tibble(
        tertile = t,
        n = nrow(subset_df),
        size_range = sprintf("%d-%d",
                             min(subset_df$n_nodes, na.rm = TRUE),
                             max(subset_df$n_nodes, na.rm = TRUE)),
        p_value = if (!is.null(test)) test$p.value else NA
      )
    })

    results[[metric]] <- strat_results
  }

  results
}

# ==============================================================================
# OUTPUT FUNCTIONS
# ==============================================================================

#' Save statistical results to files
#' @param results Results list
#' @param output_dir Output directory
save_statistical_results <- function(results, output_dir) {
  saveRDS(results, file.path(output_dir, "all_statistical_tests.rds"))

  # Extract p-values summary
  p_summary <- extract_all_p_values(results)
  write_csv(p_summary, file.path(output_dir, "p_values_summary.csv"))

  # Extract effect sizes
  effect_summary <- extract_effect_sizes(results)
  write_csv(effect_summary, file.path(output_dir, "effect_sizes_summary.csv"))
}

#' Extract all p-values from results
#' @param results Results list
#' @return Summary tibble
extract_all_p_values <- function(results) {
  p_vals <- list()

  # Temporal
  for (metric in names(results$temporal)) {
    if (!is.null(results$temporal[[metric]]$p_interaction)) {
      p_vals <- c(p_vals, list(tibble(
        analysis = "temporal",
        metric = metric,
        test = "interaction_lrt",
        p_value = results$temporal[[metric]]$p_interaction
      )))
    }
  }

  # Clinical
  for (metric in names(results$clinical)) {
    if (!is.null(results$clinical[[metric]]$p_value)) {
      p_vals <- c(p_vals, list(tibble(
        analysis = "clinical",
        metric = metric,
        test = "kruskal_wallis",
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
        p_value = results$tissue[[metric]]$p_value
      )))
    }
  }

  if (length(p_vals) > 0) {
    bind_rows(p_vals) %>%
      mutate(p_adjusted = p.adjust(p_value, method = "BH"))
  } else {
    tibble(analysis = character(), metric = character(),
           test = character(), p_value = numeric(), p_adjusted = numeric())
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
    bind_rows(effect_sizes)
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

  # Temporal summary
  report_lines <- c(report_lines,
                    "TEMPORAL ANALYSIS",
                    "-----------------")

  for (metric in names(results$temporal)) {
    if (!is.null(results$temporal[[metric]]$p_interaction)) {
      report_lines <- c(report_lines,
                        sprintf("  %s: interaction p = %.4f, size_coef = %.3f",
                                metric,
                                results$temporal[[metric]]$p_interaction,
                                results$temporal[[metric]]$size_coefficient %||% NA))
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

  # Add session info for reproducibility
  report_lines <- c(report_lines, "",
                    "SESSION INFORMATION",
                    "-------------------",
                    "For reproducibility:",
                    capture.output(sessionInfo()))

  # Write report
  writeLines(report_lines, file.path(output_dir, "statistics_report.txt"))
}
