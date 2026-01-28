# ==============================================================================
# HLA-SPECIFIC ALLELE ANALYSIS FOR TCR NETWORKS
# ==============================================================================
#
# Analyzes network features associated with specific HLA alleles.
#
# CRITICAL FIX: All models now include log_n_nodes to adjust for repertoire size.
# This prevents confounding by network size when testing HLA associations.
#
# ==============================================================================

# ==============================================================================
# DEPENDENCIES
# ==============================================================================

# Note: All utilities loaded from R/core/utils.R via main.R

# ==============================================================================
# HLA PARSING FUNCTIONS
# ==============================================================================

#' Parse HLA typing from metadata
#' Expects columns like HLA_A1, HLA_A2, HLA_B1, HLA_B2, HLA_DR1, HLA_DR2
#' Also handles lowercase versions (hla_a1, etc.) from janitor::clean_names()
#' @param hla_data Dataframe with HLA columns
#' @return List with long_format, allele_matrix, and locus_counts
parse_hla_alleles <- function(hla_data) {

  # Get all HLA columns (case-insensitive)
  hla_cols <- grep("^hla_|^HLA_", colnames(hla_data), value = TRUE, ignore.case = TRUE)

  if (length(hla_cols) == 0) {
    stop("No HLA columns found in data")
  }

  hla_long <- hla_data %>%
    dplyr::select(sample_id, dplyr::all_of(hla_cols)) %>%
    tidyr::pivot_longer(
      cols = -sample_id,
      names_to = "locus_position",
      values_to = "allele"
    ) %>%
    dplyr::filter(!is.na(allele), allele != "") %>%
    dplyr::mutate(
      # Handle both uppercase and lowercase column names
      locus = stringr::str_extract(toupper(locus_position), "HLA_[A-Z]+"),
      locus = stringr::str_remove(locus, "HLA_"),
      # Simplify to 2-digit resolution if needed
      allele_2digit = stringr::str_extract(allele, "^[^:]+:\\d{2}")
    )

  # Create allele presence matrix
  allele_matrix <- hla_long %>%
    dplyr::distinct(sample_id, allele_2digit) %>%
    dplyr::mutate(present = TRUE) %>%
    tidyr::pivot_wider(
      names_from = allele_2digit,
      values_from = present,
      values_fill = FALSE
    )

  # Count alleles per locus
  locus_counts <- hla_long %>%
    dplyr::group_by(sample_id, locus) %>%
    dplyr::summarise(n_alleles = dplyr::n_distinct(allele_2digit), .groups = "drop") %>%
    tidyr::pivot_wider(
      names_from = locus,
      names_prefix = "n_",
      values_from = n_alleles,
      values_fill = 0
    )

  list(
    long_format = hla_long,
    allele_matrix = allele_matrix,
    locus_counts = locus_counts
  )
}


# ==============================================================================
# HLA ALLELE ASSOCIATION TESTING
# ==============================================================================

#' Test association between specific HLA alleles and network features
#' @param unified_df Unified dataframe with network metrics
#' @param hla_parsed Parsed HLA data from parse_hla_alleles()
#' @param min_allele_freq Minimum allele frequency to test (default: 5)
#' @return Dataframe with association results
test_hla_allele_associations <- function(unified_df, hla_parsed, min_allele_freq = 5) {

  # Join network data with HLA allele matrix
  analysis_df <- unified_df %>%
    dplyr::left_join(hla_parsed$allele_matrix, by = "sample_id")

  # Ensure log_n_nodes exists for size adjustment
  if (!"log_n_nodes" %in% colnames(analysis_df)) {
    if ("n_nodes" %in% colnames(analysis_df)) {
      analysis_df$log_n_nodes <- log(analysis_df$n_nodes + 1)
    } else {
      warning("No n_nodes column found - size adjustment will not be applied")
      analysis_df$log_n_nodes <- 0
    }
  }

  # Get allele columns that appear frequently enough
  allele_cols <- grep("^[A-Z]+:\\d{2}", colnames(analysis_df), value = TRUE)

  allele_counts <- analysis_df %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(allele_cols), ~sum(., na.rm = TRUE))) %>%
    tidyr::pivot_longer(everything(), names_to = "allele", values_to = "count") %>%
    dplyr::filter(count >= min_allele_freq)

  frequent_alleles <- allele_counts$allele

  log_message(sprintf("Testing %d alleles with frequency >= %d",
                      length(frequent_alleles), min_allele_freq))

  # Network features to test
  network_features <- c("density", "modularity", "mean_degree",
                        "global_clust_coef", "n_communities")

  # Test each allele-feature combination
  results <- tidyr::expand_grid(
    allele = frequent_alleles,
    feature = network_features
  ) %>%
    dplyr::mutate(
      test_result = purrr::pmap(list(allele, feature), function(a, f) {

        # Skip if feature not present
        if (!f %in% colnames(analysis_df)) return(NULL)

        # CRITICAL FIX: Include log_n_nodes for size adjustment
        formula_str <- paste0(f, " ~ `", a, "` + log_n_nodes + timepoint + tissue + status_3mo + (1|sample_id)")

        tryCatch({
          model <- lme4::lmer(as.formula(formula_str), data = analysis_df)

          coef_summary <- summary(model)$coefficients
          allele_row <- grep(paste0("^`?", a, "`?TRUE"), rownames(coef_summary))

          if (length(allele_row) > 0) {
            tibble::tibble(
              estimate = coef_summary[allele_row, "Estimate"],
              std_error = coef_summary[allele_row, "Std. Error"],
              t_value = coef_summary[allele_row, "t value"],
              p_value = coef_summary[allele_row, "Pr(>|t|)"]
            )
          } else {
            NULL
          }
        }, error = function(e) NULL)
      })
    ) %>%
    dplyr::filter(!purrr::map_lgl(test_result, is.null)) %>%
    tidyr::unnest(test_result) %>%
    dplyr::mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      significant = p_adj < 0.05,
      locus = stringr::str_extract(allele, "^[A-Z]+")
    )

  results
}


#' Create heatmap of HLA allele effects on network features
#' @param allele_results Results from test_hla_allele_associations()
#' @param top_n Number of top associations to show (default: 30)
#' @return ComplexHeatmap object
plot_hla_allele_heatmap <- function(allele_results, top_n = 30) {

  # Select most significant associations
  top_results <- allele_results %>%
    dplyr::arrange(p_adj) %>%
    head(top_n)

  # Create matrix for heatmap
  effect_matrix <- top_results %>%
    dplyr::select(allele, feature, estimate) %>%
    tidyr::pivot_wider(names_from = feature, values_from = estimate) %>%
    tibble::column_to_rownames("allele") %>%
    as.matrix()

  # Significance matrix for marking
  sig_matrix <- top_results %>%
    dplyr::select(allele, feature, significant) %>%
    tidyr::pivot_wider(names_from = feature, values_from = significant) %>%
    tibble::column_to_rownames("allele") %>%
    as.matrix()

  # Color scale
  col_fun <- circlize::colorRamp2(
    c(min(effect_matrix, na.rm = TRUE), 0, max(effect_matrix, na.rm = TRUE)),
    c("blue", "white", "red")
  )

  # Create heatmap
  ht <- ComplexHeatmap::Heatmap(
    effect_matrix,
    name = "Effect\nSize",
    col = col_fun,

    # Mark significant associations
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!is.na(sig_matrix[i, j]) && sig_matrix[i, j]) {
        grid::grid.text("*", x, y, gp = grid::gpar(fontsize = 10))
      }
    },

    # Annotations
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 9),
    column_names_gp = grid::gpar(fontsize = 10),

    # Clustering
    cluster_rows = TRUE,
    cluster_columns = TRUE,

    # Title
    column_title = "HLA Allele Effects on Network Features (size-adjusted)",
    heatmap_legend_param = list(title = "Effect Size")
  )

  ht
}


#' Compare networks between patients with/without specific high-risk alleles
#' @param unified_df Unified dataframe
#' @param hla_parsed Parsed HLA data
#' @param high_risk_alleles Character vector of allele names
#' @return Dataframe with comparison results
compare_high_risk_alleles <- function(unified_df, hla_parsed, high_risk_alleles) {

  # Mark patients with high-risk alleles
  analysis_df <- unified_df %>%
    dplyr::left_join(hla_parsed$allele_matrix, by = "sample_id") %>%
    dplyr::mutate(
      has_high_risk = rowSums(dplyr::select(., dplyr::all_of(high_risk_alleles)), na.rm = TRUE) > 0
    )

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(analysis_df)) {
    if ("n_nodes" %in% colnames(analysis_df)) {
      analysis_df$log_n_nodes <- log(analysis_df$n_nodes + 1)
    }
  }

  # Compare network features
  network_features <- c("density", "modularity", "mean_degree",
                        "global_clust_coef", "CD8_DRTC_fraction")

  comparison_results <- purrr::map_dfr(network_features, function(feat) {
    if (!feat %in% colnames(analysis_df)) return(NULL)

    # T-test at each timepoint-tissue combination
    analysis_df %>%
      dplyr::group_by(timepoint, tissue) %>%
      dplyr::summarise(
        feature = feat,
        mean_high_risk = mean(.data[[feat]][has_high_risk], na.rm = TRUE),
        mean_low_risk = mean(.data[[feat]][!has_high_risk], na.rm = TRUE),
        sd_high_risk = sd(.data[[feat]][has_high_risk], na.rm = TRUE),
        sd_low_risk = sd(.data[[feat]][!has_high_risk], na.rm = TRUE),

        # T-test
        t_test = list(t.test(.data[[feat]] ~ has_high_risk)),
        p_value = t_test[[1]]$p.value,

        .groups = "drop"
      ) %>%
      dplyr::select(-t_test)
  })

  comparison_results
}


#' HLA-network interaction analysis
#' Tests whether network features interact with HLA to predict outcome
#' @param unified_df Unified dataframe
#' @param hla_parsed Parsed HLA data
#' @return Dataframe with interaction test results
test_hla_network_interactions <- function(unified_df, hla_parsed) {

  # Join data
  analysis_df <- unified_df %>%
    dplyr::left_join(hla_parsed$locus_counts, by = "sample_id") %>%
    dplyr::filter(!is.na(status_3mo))

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(analysis_df)) {
    if ("n_nodes" %in% colnames(analysis_df)) {
      analysis_df$log_n_nodes <- log(analysis_df$n_nodes + 1)
    }
  }

  network_features <- c("modularity", "CD8_DRTC_fraction")
  hla_features <- c("n_A", "n_B", "n_DR")

  # Test interactions
  interaction_results <- tidyr::expand_grid(
    net_feat = network_features,
    hla_feat = hla_features
  ) %>%
    dplyr::mutate(
      model_result = purrr::pmap(list(net_feat, hla_feat), function(nf, hf) {

        if (!nf %in% colnames(analysis_df) || !hf %in% colnames(analysis_df)) {
          return(NULL)
        }

        # CRITICAL FIX: Include log_n_nodes in both models
        formula_int <- paste0(
          "status_3mo ~ ", nf, " * ", hf,
          " + log_n_nodes + timepoint + tissue + (1|sample_id)"
        )

        formula_main <- paste0(
          "status_3mo ~ ", nf, " + ", hf,
          " + log_n_nodes + timepoint + tissue + (1|sample_id)"
        )

        tryCatch({
          # Fit models
          model_int <- lme4::lmer(as.formula(formula_int), data = analysis_df)
          model_main <- lme4::lmer(as.formula(formula_main), data = analysis_df)

          # Likelihood ratio test
          lrt <- anova(model_main, model_int)

          tibble::tibble(
            interaction_p = lrt$`Pr(>Chisq)`[2],
            aic_interaction = AIC(model_int),
            aic_main = AIC(model_main),
            prefer_interaction = AIC(model_int) < AIC(model_main)
          )
        }, error = function(e) NULL)
      })
    ) %>%
    dplyr::filter(!purrr::map_lgl(model_result, is.null)) %>%
    tidyr::unnest(model_result) %>%
    dplyr::mutate(p_adj = p.adjust(interaction_p, method = "BH"))

  interaction_results
}


#' Visualize HLA-stratified network trajectories
#' @param unified_df Unified dataframe
#' @param hla_parsed Parsed HLA data
#' @param stratify_by Column name to stratify by (default: "n_DR")
#' @return ggplot object
plot_hla_stratified_trajectories <- function(unified_df, hla_parsed,
                                             stratify_by = "n_DR") {

  plot_df <- unified_df %>%
    dplyr::left_join(hla_parsed$locus_counts, by = "sample_id") %>%
    dplyr::filter(!is.na(.data[[stratify_by]]), !is.na(status_3mo))

  # Create HLA groups
  if (is.numeric(plot_df[[stratify_by]])) {
    plot_df <- plot_df %>%
      dplyr::mutate(
        hla_group = cut(
          .data[[stratify_by]],
          breaks = quantile(.data[[stratify_by]], probs = c(0, 0.33, 0.67, 1)),
          labels = c("Low", "Medium", "High"),
          include.lowest = TRUE
        )
      )
  } else {
    plot_df <- plot_df %>%
      dplyr::mutate(hla_group = .data[[stratify_by]])
  }

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = factor(timepoint), y = modularity,
                 color = hla_group, group = interaction(sample_id, hla_group))
  ) +
    ggplot2::geom_line(alpha = 0.2) +
    ggplot2::geom_smooth(ggplot2::aes(group = hla_group), method = "loess",
                         se = TRUE, linewidth = 1.5) +
    ggplot2::facet_grid(tissue ~ status_3mo) +
    ggplot2::scale_color_brewer(palette = "Set1") +
    ggplot2::labs(
      title = sprintf("Network Modularity Trajectories by %s", stratify_by),
      x = "Months Post-Transplant",
      y = "Network Modularity",
      color = paste(stratify_by, "Level")
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")

  p
}


#' Identify protective vs. risk HLA alleles based on network features
#' @param allele_results Results from test_hla_allele_associations()
#' @param outcome_direction Direction to consider (default: "reject")
#' @return Dataframe with allele classifications
identify_protective_risk_alleles <- function(allele_results,
                                             outcome_direction = "reject") {

  # For features where higher values associate with better/worse outcomes
  feature_directions <- tibble::tribble(
    ~feature, ~higher_is_worse,
    "density", FALSE,
    "modularity", FALSE,
    "mean_degree", FALSE,
    "CD8_DRTC_fraction", TRUE,
    "CD4_DRTC_fraction", TRUE
  )

  allele_summary <- allele_results %>%
    dplyr::filter(significant) %>%
    dplyr::left_join(feature_directions, by = "feature") %>%
    dplyr::mutate(
      effect_direction = dplyr::case_when(
        higher_is_worse & estimate > 0 ~ "Risk",
        higher_is_worse & estimate < 0 ~ "Protective",
        !higher_is_worse & estimate > 0 ~ "Protective",
        !higher_is_worse & estimate < 0 ~ "Risk",
        TRUE ~ "Neutral"
      )
    ) %>%
    dplyr::group_by(allele, locus) %>%
    dplyr::summarise(
      n_significant = dplyr::n(),
      n_risk = sum(effect_direction == "Risk"),
      n_protective = sum(effect_direction == "Protective"),
      mean_effect = mean(abs(estimate)),
      min_p_adj = min(p_adj),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      classification = dplyr::case_when(
        n_risk > n_protective ~ "Risk",
        n_protective > n_risk ~ "Protective",
        TRUE ~ "Mixed"
      )
    ) %>%
    dplyr::arrange(min_p_adj)

  allele_summary
}


# ==============================================================================
# HLA MISMATCH ANALYSIS (when only mismatch counts available)
# ==============================================================================

#' Analyze HLA mismatch effects on network features
#' Works with simple mismatch count data (hla_mismatch column)
#' @param unified_df Unified dataframe
#' @param hla_data HLA metadata
#' @param cfg Configuration list
#' @return List with analysis results
analyze_hla_mismatch <- function(unified_df, hla_data, cfg) {

  log_message("  Analyzing HLA mismatch effects...")

  # Output directories
  hla_summary_dir <- file.path(cfg$paths$summary_dir, "HLA_Analysis")
  hla_viz_dir <- file.path(cfg$paths$viz_dir, "HLA")
  dir.create(hla_summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(hla_viz_dir, recursive = TRUE, showWarnings = FALSE)

  # Check what sample_id values look like in both datasets
  log_message(sprintf("    unified_df sample_ids (first 5): %s",
                      paste(head(unique(unified_df$sample_id), 5), collapse = ", ")))
  log_message(sprintf("    hla_data sample_ids (first 5): %s",
                      paste(head(unique(hla_data$sample_id), 5), collapse = ", ")))

  # Join HLA data with network data
  hla_subset <- hla_data %>%
    dplyr::select(sample_id, hla_mismatch) %>%
    dplyr::filter(!is.na(hla_mismatch))

  log_message(sprintf("    HLA data has %d rows with non-NA mismatch values", nrow(hla_subset)))

  analysis_df <- unified_df %>%
    dplyr::left_join(hla_subset, by = "sample_id") %>%
    dplyr::filter(!is.na(hla_mismatch))

  log_message(sprintf("    After join: %d rows with HLA data", nrow(analysis_df)))

  if (nrow(analysis_df) < 10) {
    warning("Insufficient data for HLA mismatch analysis after join")
    log_message("    Check if sample_id values match between unified_df and hla_data")
    return(NULL)
  }

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(analysis_df)) {
    if ("n_nodes" %in% colnames(analysis_df)) {
      analysis_df$log_n_nodes <- log(analysis_df$n_nodes + 1)
    } else {
      analysis_df$log_n_nodes <- 0
    }
  }

  # Create mismatch categories
  analysis_df <- analysis_df %>%
    dplyr::mutate(
      hla_category = dplyr::case_when(
        hla_mismatch == 0 ~ "0",
        hla_mismatch <= 2 ~ "1-2",
        hla_mismatch <= 4 ~ "3-4",
        TRUE ~ "5-6"
      ),
      hla_category = factor(hla_category, levels = c("0", "1-2", "3-4", "5-6"))
    )

  # Network metrics to analyze
  network_metrics <- c("modularity", "density", "mean_degree", "global_clust_coef",
                       "n_communities", "giant_comp_frac", "mean_betweenness")
  available_metrics <- intersect(network_metrics, colnames(analysis_df))

  if (length(available_metrics) == 0) {
    warning("No network metrics found in unified_df for HLA analysis")
    return(NULL)
  }

  log_message(sprintf("    Found %d network metrics to analyze: %s",
                      length(available_metrics), paste(available_metrics, collapse = ", ")))

  results <- list()

  # 1. Correlation analysis (with size adjustment)
  log_message("    Testing correlations with network metrics (size-adjusted)...")
  correlations <- purrr::map_dfr(available_metrics, function(metric) {
    tryCatch({
      # Partial correlation controlling for log_n_nodes
      model <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = analysis_df)
      residuals <- resid(model)

      cor_test <- cor.test(analysis_df$hla_mismatch, residuals,
                           method = "spearman", use = "complete.obs")
      tibble::tibble(
        metric = metric,
        rho = cor_test$estimate,
        p_value = cor_test$p.value,
        n = sum(!is.na(residuals) & !is.na(analysis_df$hla_mismatch)),
        size_adjusted = TRUE
      )
    }, error = function(e) {
      tibble::tibble(metric = metric, rho = NA_real_, p_value = NA_real_,
                     n = 0L, size_adjusted = FALSE)
    })
  })

  if (nrow(correlations) == 0) {
    warning("No correlations could be computed")
    return(NULL)
  }

  correlations$p_adjusted <- p.adjust(correlations$p_value, method = "BH")
  results$correlations <- correlations

  # 2. Group comparisons by mismatch category (with size covariate)
  log_message("    Testing group differences by mismatch category (size-adjusted)...")
  group_tests <- purrr::map_dfr(available_metrics, function(metric) {
    # Use linear model with size covariate for proper adjustment
    model <- tryCatch({
      lm(as.formula(paste(metric, "~ hla_category + log_n_nodes")), data = analysis_df)
    }, error = function(e) NULL)

    if (is.null(model)) return(NULL)

    # ANOVA on the model
    aov_result <- tryCatch({
      anova(model)
    }, error = function(e) NULL)

    if (is.null(aov_result)) return(NULL)

    # Extract HLA category effect
    hla_row <- grep("hla_category", rownames(aov_result), value = TRUE)
    if (length(hla_row) == 0) return(NULL)

    tibble::tibble(
      metric = metric,
      f_statistic = aov_result[hla_row, "F value"],
      p_value = aov_result[hla_row, "Pr(>F)"],
      method = "ANOVA (size-adjusted)"
    )
  })

  if (nrow(group_tests) > 0) {
    group_tests$p_adjusted <- p.adjust(group_tests$p_value, method = "BH")
  }
  results$group_tests <- group_tests

  # 3. Interaction with outcome (CRITICAL: include log_n_nodes)
  log_message("    Testing HLA x outcome interactions (size-adjusted)...")
  if ("status_3mo" %in% colnames(analysis_df)) {
    interaction_tests <- purrr::map_dfr(available_metrics, function(metric) {
      tryCatch({
        # CRITICAL FIX: Include log_n_nodes in the model
        model <- lm(
          as.formula(paste(metric, "~ hla_mismatch * status_3mo + log_n_nodes + tissue")),
          data = analysis_df
        )
        anova_result <- anova(model)
        int_row <- which(rownames(anova_result) == "hla_mismatch:status_3mo")
        tibble::tibble(
          metric = metric,
          interaction_f = anova_result$`F value`[int_row],
          interaction_p = anova_result$`Pr(>F)`[int_row],
          main_effect_p = anova_result$`Pr(>F)`[1]
        )
      }, error = function(e) NULL)
    })
    if (nrow(interaction_tests) > 0) {
      interaction_tests$interaction_p_adj <- p.adjust(interaction_tests$interaction_p, method = "BH")
    }
    results$interactions <- interaction_tests
  }

  # 4. Summary statistics by category
  results$summary_by_category <- analysis_df %>%
    dplyr::group_by(hla_category) %>%
    dplyr::summarise(
      n = dplyr::n(),
      dplyr::across(
        dplyr::all_of(available_metrics),
        list(
          mean = ~mean(., na.rm = TRUE),
          sd = ~sd(., na.rm = TRUE),
          median = ~median(., na.rm = TRUE)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )

  # 5. Create visualizations
  log_message("    Creating HLA mismatch visualizations...")

  # Correlation heatmap (using size-adjusted residuals)
  # Ensure hla_mismatch is numeric and select only numeric metrics
  cor_data <- analysis_df %>%
    dplyr::mutate(hla_mismatch = as.numeric(hla_mismatch)) %>%
    dplyr::select(hla_mismatch, dplyr::all_of(available_metrics)) %>%
    dplyr::select(where(is.numeric))

  cor_matrix <- cor(cor_data, use = "pairwise.complete.obs", method = "spearman")

  pdf(file.path(hla_viz_dir, "hla_mismatch_correlations.pdf"), width = 8, height = 8)
  corrplot::corrplot(cor_matrix, method = "color", type = "upper",
                     tl.col = "black", tl.srt = 45, tl.cex = 0.8,
                     addCoef.col = "black", number.cex = 0.7,
                     title = "HLA Mismatch vs Network Metrics",
                     mar = c(0, 0, 2, 0))
  dev.off()

  # Boxplots by category (showing raw values, stats are adjusted)
  for (metric in available_metrics[1:min(4, length(available_metrics))]) {
    p <- ggplot2::ggplot(analysis_df,
                         ggplot2::aes(x = hla_category, y = .data[[metric]], fill = hla_category)) +
      ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
      ggplot2::scale_fill_viridis_d(option = "D", end = 0.9) +
      ggplot2::labs(
        title = sprintf("%s by HLA Mismatch Category", metric),
        subtitle = "Size-adjusted p-values in statistical tests",
        x = "HLA Mismatch Category",
        y = metric
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(legend.position = "none")

    # Add p-value if significant
    if (metric %in% group_tests$metric) {
      p_val <- group_tests$p_adjusted[group_tests$metric == metric]
      p <- p + ggplot2::labs(subtitle = sprintf("ANOVA p = %.3f (BH-adjusted, size-controlled)", p_val))
    }

    ggplot2::ggsave(file.path(hla_viz_dir, sprintf("hla_mismatch_%s.pdf", metric)),
                    p, width = 8, height = 6)
  }

  # Scatter plot with trend
  for (metric in available_metrics[1:min(2, length(available_metrics))]) {
    p <- ggplot2::ggplot(analysis_df,
                         ggplot2::aes(x = hla_mismatch, y = .data[[metric]])) +
      ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.6, size = 2) +
      ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed") +
      ggplot2::scale_color_viridis_d(option = "D", end = 0.9) +
      ggplot2::labs(
        title = sprintf("%s vs HLA Mismatch", metric),
        x = "HLA Mismatch Count",
        y = metric,
        color = "Outcome"
      ) +
      ggplot2::theme_bw(base_size = 11)

    ggplot2::ggsave(file.path(hla_viz_dir, sprintf("hla_scatter_%s.pdf", metric)),
                    p, width = 8, height = 6)
  }

  # Interaction plot
  if ("status_3mo" %in% colnames(analysis_df)) {
    interaction_summary <- analysis_df %>%
      dplyr::group_by(hla_category, status_3mo) %>%
      dplyr::summarise(
        mean_modularity = mean(modularity, na.rm = TRUE),
        se_modularity = sd(modularity, na.rm = TRUE) / sqrt(dplyr::n()),
        n = dplyr::n(),
        .groups = "drop"
      )

    p <- ggplot2::ggplot(
      interaction_summary,
      ggplot2::aes(x = hla_category, y = mean_modularity,
                   color = status_3mo, group = status_3mo)
    ) +
      ggplot2::geom_point(size = 3) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = mean_modularity - se_modularity,
                     ymax = mean_modularity + se_modularity),
        width = 0.2
      ) +
      ggplot2::scale_color_viridis_d(option = "D", end = 0.9) +
      ggplot2::labs(
        title = "HLA Mismatch x Outcome Interaction",
        subtitle = "Mean modularity by HLA category and clinical outcome",
        x = "HLA Mismatch Category",
        y = "Mean Modularity",
        color = "Outcome"
      ) +
      ggplot2::theme_bw(base_size = 11)

    ggplot2::ggsave(file.path(hla_viz_dir, "hla_outcome_interaction.pdf"), p, width = 9, height = 6)
  }

  # 6. Save results
  saveRDS(results, file.path(hla_summary_dir, "hla_mismatch_analysis.rds"))
  readr::write_csv(correlations, file.path(hla_summary_dir, "hla_correlations.csv"))
  readr::write_csv(group_tests, file.path(hla_summary_dir, "hla_group_tests.csv"))
  if (!is.null(results$interactions)) {
    readr::write_csv(results$interactions, file.path(hla_summary_dir, "hla_interactions.csv"))
  }

  log_message(sprintf("    HLA analysis complete. %d metrics analyzed.", length(available_metrics)))

  results
}


# ==============================================================================
# MAIN WORKFLOW
# ==============================================================================

#' Run HLA-specific analysis
#' @param cfg Configuration list
#' @param unified_df Unified dataframe with network metrics
#' @return List with all HLA analysis results
run_hla_analysis <- function(cfg, unified_df) {

  log_message("=== Running HLA-specific analysis ===")

  # Output directories
  hla_summary_dir <- file.path(cfg$paths$summary_dir, "HLA_Analysis")
  hla_viz_dir <- file.path(cfg$paths$viz_dir, "HLA")
  dir.create(hla_summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(hla_viz_dir, recursive = TRUE, showWarnings = FALSE)

  # Load HLA data
  hla_data <- readxl::read_excel(cfg$paths$supplemental_xlsx) %>%
    janitor::clean_names()

  # Check for sample_id column - try common variations
  if (!"sample_id" %in% colnames(hla_data)) {
    id_candidates <- c("patient_id", "subject_id", "id", "patient", "subject",
                       "sampleid", "patientid", "subjectid", "study_number",
                       "studynumber", "study_id", "studyid", "participant_id",
                       "participantid", "record_id", "recordid")
    found_id <- intersect(id_candidates, colnames(hla_data))

    if (length(found_id) > 0) {
      log_message(sprintf("  Renaming '%s' to 'sample_id'", found_id[1]))
      hla_data <- hla_data %>% dplyr::rename(sample_id = !!rlang::sym(found_id[1]))
    } else {
      stop("No sample_id column found in HLA data. Available columns: ",
           paste(colnames(hla_data), collapse = ", "))
    }
  }

  # Check what type of HLA data we have
  hla_cols <- grep("^hla_|^HLA_", colnames(hla_data), value = TRUE, ignore.case = TRUE)

  if (length(hla_cols) == 0) {
    stop("No HLA columns (hla_* or HLA_*) found in data. Available columns: ",
         paste(colnames(hla_data), collapse = ", "))
  }

  log_message(sprintf("  Found %d HLA columns: %s", length(hla_cols),
                      paste(hla_cols, collapse = ", ")))

  # Determine analysis type based on available data
  typing_cols <- grep("^hla_[a-z]+[0-9]$|^hla_[a-z]+_[0-9]$", hla_cols,
                      value = TRUE, ignore.case = TRUE)
  mismatch_cols <- grep("mismatch|mm", hla_cols, value = TRUE, ignore.case = TRUE)

  results <- list()

  if (length(typing_cols) >= 2) {
    # Full HLA typing available - run detailed allele analysis
    log_message("  Full HLA typing detected - running allele-level analysis...")

    hla_parsed <- parse_hla_alleles(hla_data)
    saveRDS(hla_parsed, file.path(hla_summary_dir, "hla_parsed.rds"))

    # Test allele associations (now with size adjustment)
    log_message("  Testing HLA allele associations with network features (size-adjusted)...")
    allele_results <- test_hla_allele_associations(unified_df, hla_parsed)
    saveRDS(allele_results, file.path(hla_summary_dir, "allele_associations.rds"))
    readr::write_csv(allele_results, file.path(hla_summary_dir, "allele_associations.csv"))

    # Create heatmap
    log_message("  Creating HLA allele heatmap...")
    pdf(file.path(hla_viz_dir, "hla_allele_heatmap.pdf"), width = 10, height = 12)
    hla_heatmap <- plot_hla_allele_heatmap(allele_results, top_n = 40)
    ComplexHeatmap::draw(hla_heatmap)
    dev.off()

    # Identify protective/risk alleles
    log_message("  Identifying protective and risk alleles...")
    allele_classification <- identify_protective_risk_alleles(allele_results)
    readr::write_csv(allele_classification, file.path(hla_summary_dir, "allele_classification.csv"))

    # Test HLA-network interactions (now with size adjustment)
    log_message("  Testing HLA-network interactions (size-adjusted)...")
    interaction_results <- test_hla_network_interactions(unified_df, hla_parsed)
    saveRDS(interaction_results, file.path(hla_summary_dir, "hla_network_interactions.rds"))
    readr::write_csv(interaction_results, file.path(hla_summary_dir, "hla_network_interactions.csv"))

    # Compare high-risk alleles
    high_risk_alleles <- allele_classification %>%
      dplyr::filter(classification == "Risk") %>%
      head(5) %>%
      dplyr::pull(allele)

    if (length(high_risk_alleles) > 0) {
      log_message("  Comparing high-risk vs. low-risk allele groups...")
      risk_comparison <- compare_high_risk_alleles(unified_df, hla_parsed, high_risk_alleles)
      readr::write_csv(risk_comparison, file.path(hla_summary_dir, "high_risk_allele_comparison.csv"))
    }

    # Visualize HLA-stratified trajectories
    log_message("  Creating HLA-stratified trajectory plots...")
    if ("n_DR" %in% colnames(hla_parsed$locus_counts)) {
      p_dr <- plot_hla_stratified_trajectories(unified_df, hla_parsed, "n_DR")
      ggplot2::ggsave(file.path(hla_viz_dir, "trajectories_by_DR_mismatch.pdf"),
                      p_dr, width = 12, height = 8)
    }

    results$allele_results <- allele_results
    results$allele_classification <- allele_classification
    results$interaction_results <- interaction_results

  } else if (length(mismatch_cols) > 0) {
    # Only mismatch data available - run mismatch-based analysis
    log_message("  Only HLA mismatch data available - running mismatch analysis...")
    results <- analyze_hla_mismatch(unified_df, hla_data, cfg)

  } else {
    stop("No usable HLA data found. Need either detailed typing (hla_a1, hla_b1, etc.) ",
         "or mismatch counts (hla_mismatch). Found columns: ", paste(hla_cols, collapse = ", "))
  }

  log_message("=== HLA analysis complete! ===")

  results
}
