# ==============================================================================
# TCR NETWORK ANALYSIS - CONSOLIDATED UTILITIES
# ==============================================================================
#
# Single source for ALL shared utility functions across the pipeline.
# This file consolidates functions previously scattered across multiple files.
#
# Sections:
#   1. Package Loading
#   2. Logging & Messaging
#   3. Configuration Management
#   4. Safe Model Wrappers
#   5. Effect Size Calculations
#   6. Network Helper Functions
#   7. Size Normalization
#   8. Statistical Helpers
#   9. Visualization Helpers
#
# ==============================================================================

# ==============================================================================
# 1. PACKAGE LOADING
# ==============================================================================

#' Load all required packages with suppressed startup messages
#' @return NULL (invisible)
load_required_packages <- function() {
  suppressPackageStartupMessages({
    # Core packages
    library(tidyverse)
    library(igraph)
    library(lme4)
    library(yaml)
    library(readxl)
    library(dplyr)
    library(stringr)

    # Machine learning
    library(caret)
    library(glmnet)
    library(pROC)

    # Visualization
    library(ggplot2)
    library(ggpubr)
    library(corrplot)

    # Network analysis
    library(immApex)

    # Parallel processing
    library(future)
    library(future.apply)
  })

  invisible(NULL)
}

# ==============================================================================
# 2. LOGGING & MESSAGING
# ==============================================================================

#' Log a message with timestamp
#'
#' Single canonical definition for logging. Used throughout the pipeline
#' to provide consistent, timestamped output.
#'
#' @param msg Message to log
#' @param level Log level ("INFO", "WARNING", "ERROR")
#' @return NULL (invisible)
#' @export
log_message <- function(msg, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s: %s\n", timestamp, level, msg))
  invisible(NULL)
}

#' Log a warning message
#' @param msg Warning message
#' @return NULL (invisible)
log_warning <- function(msg) {
  log_message(msg, level = "WARNING")
}

#' Log an error message
#' @param msg Error message
#' @return NULL (invisible)
log_error <- function(msg) {
  log_message(msg, level = "ERROR")
}

#' Log a progress message (compact format)
#' @param current Current item number
#' @param total Total items
#' @param item_name Name of current item
#' @return NULL (invisible)
log_progress <- function(current, total, item_name = "") {
  pct <- round(100 * current / total, 1)
  if (item_name != "") {
    cat(sprintf("\r  [%d/%d] (%0.1f%%) %s", current, total, pct, item_name))
  } else {
    cat(sprintf("\r  [%d/%d] (%0.1f%%)", current, total, pct))
  }
  if (current == total) cat("\n")
  invisible(NULL)
}

# ==============================================================================
# 3. CONFIGURATION MANAGEMENT
# ==============================================================================

#' Load configuration from YAML file
#' @param config_path Path to config.yml
#' @return List with configuration parameters
load_config <- function(config_path = "config/config.yml") {
  if (!file.exists(config_path)) {
    stop(sprintf("Configuration file not found: %s", config_path))
  }

  cfg <- yaml::read_yaml(config_path)

  # Ensure required sections exist
  required_sections <- c("paths", "filters", "network", "factors")
  missing <- setdiff(required_sections, names(cfg))
  if (length(missing) > 0) {
    stop(sprintf("Missing required config sections: %s",
                 paste(missing, collapse = ", ")))
  }

  cfg
}

#' Create output directories from config
#' @param cfg Configuration list
#' @return NULL (invisible)
create_output_dirs <- function(cfg) {
  dirs <- c(
    cfg$paths$processed_dir,
    cfg$paths$viz_dir,
    cfg$paths$summary_dir,
    file.path(cfg$paths$processed_dir, "Networks"),
    file.path(cfg$paths$processed_dir, "Metrics"),
    file.path(cfg$paths$processed_dir, "DRTC"),
    file.path(cfg$paths$processed_dir, "Processed"),
    file.path(cfg$paths$summary_dir, "StatisticalTests"),
    file.path(cfg$paths$summary_dir, "PredictiveModels"),
    file.path(cfg$paths$summary_dir, "HLA_Analysis"),
    file.path(cfg$paths$summary_dir, "ClinicalMonitoring"),
    file.path(cfg$paths$summary_dir, "BiologicalAnalyses"),
    file.path(cfg$paths$viz_dir, "main"),
    file.path(cfg$paths$viz_dir, "supplementary"),
    file.path(cfg$paths$viz_dir, "diagnostics")
  )

  for (d in dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  invisible(NULL)
}

# ==============================================================================
# 4. SAFE MODEL WRAPPERS
# ==============================================================================

#' Safely fit a mixed-effects model
#'
#' Wrapper around lme4::lmer with error handling. Returns NULL on failure
#' instead of stopping execution.
#'
#' @param formula Model formula
#' @param data Data frame
#' @param REML Use REML estimation (default: TRUE)
#' @return lmerMod object or NULL on failure
safe_lmer <- function(formula, data, REML = TRUE) {
  tryCatch(
    withCallingHandlers(
      lme4::lmer(formula, data = data, REML = REML,
                 control = lme4::lmerControl(optimizer = "bobyqa")),
      warning = function(w) {
        # Suppress known benign lme4/model.matrix warnings
        if (grepl("model.matrix|no columns are assigned|response appeared", w$message)) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e) {
      log_message(sprintf("  Note: lmer model did not converge for: %s",
                          deparse(formula[[2]])))
      NULL
    }
  )
}

#' Safely run ANOVA on model
#' @param model Model object
#' @param type Type of ANOVA (1, 2, or 3)
#' @return ANOVA table or NULL
safe_anova <- function(model, type = 2) {
  if (is.null(model)) return(NULL)

  tryCatch({
    car::Anova(model, type = type)
  }, error = function(e) {
    tryCatch({
      stats::anova(model)
    }, error = function(e2) {
      warning(sprintf("ANOVA failed: %s", e2$message))
      NULL
    })
  })
}

#' Safely run emmeans contrasts
#' @param model Model object
#' @param specs Variable specification
#' @param ... Additional arguments to emmeans
#' @return emmeans object or NULL
safe_emmeans <- function(model, specs, ...) {
  if (is.null(model)) return(NULL)

  tryCatch({
    emmeans::emmeans(model, specs = specs, ...)
  }, error = function(e) {
    # Silently return NULL — emmeans failures are expected for certain
    # metric/model combinations (e.g. singular fits, single-level factors)
    NULL
  })
}

#' Extract p-value from ANOVA result for a specific term
#'
#' Handles different ANOVA result formats (car::Anova returns "Pr(>Chisq)" for
#' lmer models, "Pr(>F)" for lm models).
#'
#' @param anova_result ANOVA result object
#' @param term Name of the term (e.g., "status_3mo")
#' @return P-value or NA if not found
extract_anova_p <- function(anova_result, term) {
  if (is.null(anova_result) || !term %in% rownames(anova_result)) {
    return(NA)
  }

  # Check which p-value column exists
  p_cols <- c("Pr(>Chisq)", "Pr(>F)", "p.value", "Pr..Chisq.", "Pr..F.")
  for (p_col in p_cols) {
    if (p_col %in% colnames(anova_result)) {
      return(anova_result[term, p_col])
    }
  }

  NA
}

#' Safely run Kruskal-Wallis test
#' @param formula Formula (y ~ group)
#' @param data Data frame
#' @return Test result or NULL
safe_kruskal <- function(formula, data) {
  tryCatch({
    kruskal.test(formula, data = data)
  }, error = function(e) {
    warning(sprintf("Kruskal-Wallis failed: %s", e$message))
    NULL
  })
}

#' Safely run Wilcoxon test
#' @param x First group values
#' @param y Second group values
#' @param paired Paired test
#' @return Test result or NULL
safe_wilcox <- function(x, y, paired = FALSE) {
  tryCatch({
    wilcox.test(x, y, paired = paired, exact = FALSE)
  }, error = function(e) {
    warning(sprintf("Wilcoxon test failed: %s", e$message))
    NULL
  })
}

# ==============================================================================
# 5. EFFECT SIZE CALCULATIONS
# ==============================================================================

#' Calculate Cohen's d effect size
#' @param x Numeric vector for group 1
#' @param y Numeric vector for group 2
#' @return Cohen's d value
cohens_d <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  nx <- length(x)
  ny <- length(y)

  if (nx < 2 || ny < 2) return(NA_real_)

  mx <- mean(x)
  my <- mean(y)
  sx <- sd(x)
  sy <- sd(y)

  # Pooled standard deviation
  sp <- sqrt(((nx - 1) * sx^2 + (ny - 1) * sy^2) / (nx + ny - 2))

  if (sp == 0) return(NA_real_)

  (mx - my) / sp
}

#' Calculate Cohen's d with confidence interval
#'
#' Returns Cohen's d point estimate and confidence interval using the
#' non-central t-distribution approach. Uses pooled standard deviation
#' consistent with cohens_d().
#'
#' @param x Numeric vector for group 1
#' @param y Numeric vector for group 2
#' @param conf.level Confidence level (default: 0.95)
#' @return Named list with d, ci_lower, ci_upper, n1, n2
cohens_d_ci <- function(x, y, conf.level = 0.95) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  n1 <- length(x)
  n2 <- length(y)

  if (n1 < 2 || n2 < 2) {
    return(list(d = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                n1 = n1, n2 = n2))
  }

  m1 <- mean(x)
  m2 <- mean(y)
  s1 <- sd(x)
  s2 <- sd(y)

  # Pooled standard deviation (same as cohens_d)
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))

  if (sp == 0) {
    return(list(d = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                n1 = n1, n2 = n2))
  }

  d <- (m1 - m2) / sp

  # Non-central t-distribution approach for CI
  # t-statistic corresponding to d
  se_d <- sqrt(1/n1 + 1/n2)
  t_stat <- d / se_d
  df <- n1 + n2 - 2

  # Find non-centrality parameter CI using qt
  alpha <- 1 - conf.level
  ncp_lower <- tryCatch({
    suppressWarnings(qt(1 - alpha/2, df = df, ncp = t_stat, lower.tail = FALSE))
  }, error = function(e) NA_real_)
  ncp_upper <- tryCatch({
    suppressWarnings(qt(alpha/2, df = df, ncp = t_stat, lower.tail = FALSE))
  }, error = function(e) NA_real_)

  # Convert ncp back to d scale
  ci_lower <- ncp_lower * se_d
  ci_upper <- ncp_upper * se_d

  list(d = d, ci_lower = ci_lower, ci_upper = ci_upper, n1 = n1, n2 = n2)
}

#' Calculate Cliff's delta effect size
#' @param x First numeric vector
#' @param y Second numeric vector
#' @return List with delta estimate
cliff_delta <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  nx <- length(x)
  ny <- length(y)

  if (nx == 0 || ny == 0) return(list(estimate = NA_real_))

  mat <- outer(x, y, FUN = function(a, b) sign(a - b))
  delta <- sum(mat) / (nx * ny)

  list(estimate = delta)
}

#' Interpret effect size (Cohen's d)
#' @param d Cohen's d value
#' @return Character interpretation
interpret_cohens_d <- function(d) {
  d <- abs(d)
  case_when(
    is.na(d) ~ "unknown",
    d < 0.2 ~ "negligible",
    d < 0.5 ~ "small",
    d < 0.8 ~ "medium",
    TRUE ~ "large"
  )
}

# ==============================================================================
# 6. NETWORK HELPER FUNCTIONS
# ==============================================================================

#' Safe density calculation for graphs
#' @param g igraph object
#' @return Edge density or 0 if graph is too small
safe_density <- function(g) {
  if (igraph::vcount(g) > 1) igraph::edge_density(g) else 0
}

#' Calculate fraction of nodes in giant component
#' @param g igraph object
#' @return Fraction of nodes in largest component
giant_component_fraction <- function(g) {
  if (igraph::vcount(g) == 0) return(0)
  comp <- igraph::components(g)
  max(comp$csize) / igraph::vcount(g)
}

#' Compute assortativity for binary node attribute
#' @param g igraph object
#' @param node_flag Named vector of binary node attributes
#' @return Assortativity coefficient or NA
compute_assortativity <- function(g, node_flag) {
  if (igraph::vcount(g) == 0 || is.null(node_flag) || length(node_flag) == 0) {
    return(NA_real_)
  }

  vertex_names <- igraph::V(g)$name
  if (!is.null(names(node_flag))) {
    node_types <- node_flag[vertex_names]
  } else if (length(node_flag) == igraph::vcount(g)) {
    node_types <- node_flag
  } else {
    return(NA_real_)
  }

  node_types_int <- as.integer(node_types)
  node_types_int[is.na(node_types_int)] <- 0L

  if (all(node_types_int == 0) || all(node_types_int == 1)) {
    return(NA_real_)
  }

  tryCatch({
    igraph::assortativity_nominal(g, types = node_types_int, directed = FALSE)
  }, error = function(e) NA_real_)
}

#' Create mixing matrix for node types
#' @param g igraph object
#' @param node_types Named vector of node type labels
#' @return Tibble with edge type counts and fractions
mixing_matrix_df <- function(g, node_types) {
  if (igraph::vcount(g) == 0 || igraph::ecount(g) == 0) {
    return(tibble::tibble(from = character(), to = character(),
                          count = integer(), frac = numeric()))
  }

  vertex_names <- igraph::V(g)$name
  if (!is.null(names(node_types))) {
    types <- node_types[vertex_names]
  } else if (length(node_types) == igraph::vcount(g)) {
    types <- node_types
    names(types) <- vertex_names
  } else {
    return(tibble::tibble(from = character(), to = character(),
                          count = integer(), frac = numeric()))
  }

  el <- igraph::as_edgelist(g, names = TRUE)
  from_types <- types[el[, 1]]
  to_types <- types[el[, 2]]

  edge_type_pairs <- data.frame(
    from = pmin(from_types, to_types),
    to = pmax(from_types, to_types),
    stringsAsFactors = FALSE
  )

  mixing <- edge_type_pairs %>%
    dplyr::count(from, to, name = "count") %>%
    dplyr::mutate(frac = count / sum(count))

  all_types <- unique(c(from_types, to_types))
  all_types <- all_types[!is.na(all_types)]

  if (length(all_types) > 0) {
    all_combos <- expand.grid(from = all_types, to = all_types,
                              stringsAsFactors = FALSE) %>%
      dplyr::filter(from <= to) %>%
      tibble::as_tibble()
    mixing <- all_combos %>%
      dplyr::left_join(mixing, by = c("from", "to")) %>%
      dplyr::mutate(
        count = tidyr::replace_na(count, 0L),
        frac = tidyr::replace_na(frac, 0)
      )
  }

  mixing
}

#' Extract nodes from various network object formats
#' @param network_obj Network object
#' @return Character vector of unique node names
extract_network_nodes <- function(network_obj) {
  if (is.null(network_obj)) return(character(0))

  edges <- NULL

  if (is.data.frame(network_obj)) {
    edges <- network_obj
  } else if (inherits(network_obj, "igraph")) {
    return(igraph::V(network_obj)$name)
  } else if (is.list(network_obj)) {
    if ("edges" %in% names(network_obj)) {
      edges <- network_obj$edges
    } else if ("edge_list" %in% names(network_obj)) {
      edges <- network_obj$edge_list
    }
  }

  if (is.null(edges) || nrow(edges) == 0) return(character(0))

  from_col <- NULL
  to_col <- NULL

  if ("from" %in% colnames(edges) && "to" %in% colnames(edges)) {
    from_col <- "from"
    to_col <- "to"
  } else if ("source" %in% colnames(edges) && "target" %in% colnames(edges)) {
    from_col <- "source"
    to_col <- "target"
  } else if ("V1" %in% colnames(edges) && "V2" %in% colnames(edges)) {
    from_col <- "V1"
    to_col <- "V2"
  } else if (ncol(edges) >= 2) {
    from_col <- colnames(edges)[1]
    to_col <- colnames(edges)[2]
  }

  if (is.null(from_col) || is.null(to_col)) return(character(0))

  unique(c(edges[[from_col]], edges[[to_col]]))
}

#' Bootstrap graph metrics with confidence intervals
#' @param g igraph object
#' @param B Number of bootstrap iterations
#' @param seed Random seed
#' @return Tibble with metric estimates and CIs
bootstrap_graph_metrics <- function(g, B = 200, seed = 1) {
  set.seed(seed)
  if (igraph::vcount(g) == 0) {
    return(tibble::tibble(metric = character(), mean = numeric(),
                          lwr = numeric(), upr = numeric()))
  }

  vnames <- igraph::V(g)$name
  Tm <- replicate(B, {
    keep <- unique(sample(vnames, length(vnames), replace = TRUE))
    gs <- igraph::induced_subgraph(g, vids = keep)
    c(
      density = safe_density(gs),
      mean_degree = if (igraph::vcount(gs) > 0) mean(igraph::degree(gs)) else 0,
      global_clust = if (igraph::vcount(gs) > 2) igraph::transitivity(gs, type = "global") else 0,
      giant_comp_frac = giant_component_fraction(gs),
      n_components = igraph::components(gs)$no
    )
  })

  df <- tibble::as_tibble(t(Tm))
  dplyr::summarise_all(df, ~stats::quantile(., probs = c(0.5, 0.025, 0.975), na.rm = TRUE)) |>
    tidyr::pivot_longer(dplyr::everything(), names_to = c("metric", ".stat"), names_sep = "_") |>
    tidyr::pivot_wider(names_from = ".stat", values_from = value) |>
    dplyr::rename(mean = `50%`, lwr = `2.5%`, upr = `97.5%`)
}

# ==============================================================================
# 7. SIZE NORMALIZATION
# ==============================================================================

#' Determine whether linear or GAM correction is appropriate for a metric
#'
#' Uses an F-test comparing linear vs quadratic fits. If the quadratic term
#' significantly improves the fit (p < threshold), the relationship is non-linear
#' and GAM is recommended. Otherwise, linear correction suffices.
#'
#' @param metric_values Numeric vector of metric values
#' @param log_size_values Numeric vector of log-transformed network sizes
#' @param p_threshold P-value threshold for the quadratic F-test (default: 0.01)
#' @return Character string: "GAM" or "Linear" (or "Unknown" on error)
determine_size_correction_method <- function(metric_values, log_size_values,
                                              p_threshold = 0.01) {
  tryCatch({
    df_tmp <- data.frame(y = metric_values, x = log_size_values)
    df_tmp <- df_tmp[complete.cases(df_tmp), ]
    if (nrow(df_tmp) < 10) return("Unknown")
    lm_lin <- lm(y ~ x, data = df_tmp, na.action = na.exclude)
    lm_quad <- lm(y ~ x + I(x^2), data = df_tmp, na.action = na.exclude)
    f_test <- anova(lm_lin, lm_quad)
    if (!is.na(f_test$`Pr(>F)`[2]) && f_test$`Pr(>F)`[2] < p_threshold) "GAM" else "Linear"
  }, error = function(e) "Unknown")
}

#' Add size-normalized and residualized network metrics
#'
#' Creates additional columns for each metric:
#' 1. log_n_nodes - log-transformed network size
#' 2. {metric}_resid - residuals after regressing out size effects
#' 3. {metric}_scaled - z-scored within size bins
#'
#' @param df Data frame with network metrics
#' @param metrics Vector of metric column names to normalize
#' @param size_col Column name for network size (default: "n_nodes")
#' @param n_bins Number of size bins for stratified normalization
#' @param method Residualization method: "linear", "gam" (spline), or "auto"
#' @param gam_k Number of knots for GAM spline (default: 5)
#' @return Data frame with additional normalized columns
add_size_normalized_metrics <- function(
    df,
    metrics = c("modularity", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    size_col = "n_nodes",
    n_bins = 5,
    method = "auto",
    gam_k = 5
) {

  if (!size_col %in% colnames(df)) {
    warning(sprintf("Size column '%s' not found", size_col))
    return(df)
  }

  # Check if mgcv is available for GAM
  has_mgcv <- requireNamespace("mgcv", quietly = TRUE)
  if (method %in% c("gam", "auto") && !has_mgcv) {
    warning("Package 'mgcv' not available. Falling back to linear residualization.")
    method <- "linear"
  }

  # Add log-transformed size
  df <- df %>%
    mutate(
      log_n_nodes = log10(.data[[size_col]] + 1),
      log_n_edges = if ("n_edges" %in% colnames(.)) log10(n_edges + 1) else NA_real_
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

  for (metric in available_metrics) {
    if (sum(!is.na(df[[metric]])) < 10) next

    resid_col <- paste0(metric, "_resid")

    tryCatch({
      # Determine which method to use
      use_method <- method

      if (method == "auto") {
        # Test linearity: compare linear vs quadratic fit
        # If quadratic significantly better, use GAM
        lm_linear <- lm(as.formula(paste(metric, "~ log_n_nodes")),
                        data = df, na.action = na.exclude)
        lm_quad <- lm(as.formula(paste(metric, "~ log_n_nodes + I(log_n_nodes^2)")),
                      data = df, na.action = na.exclude)

        # Use F-test to compare models
        anova_result <- tryCatch(anova(lm_linear, lm_quad), error = function(e) NULL)

        if (!is.null(anova_result) && anova_result$`Pr(>F)`[2] < 0.01) {
          # Quadratic significantly better -> relationship is non-linear -> use GAM
          use_method <- "gam"
        } else {
          use_method <- "linear"
        }
      }

      if (use_method == "gam" && has_mgcv) {
        # Use GAM with smoothing spline for non-linear correction
        # s() creates a smooth function, k controls flexibility
        model <- mgcv::gam(
          as.formula(paste(metric, "~ s(log_n_nodes, k =", gam_k, ")")),
          data = df,
          na.action = na.exclude
        )
        df[[resid_col]] <- residuals(model)
        r2 <- summary(model)$r.sq
        attr(df, paste0(metric, "_size_r2")) <- r2
        attr(df, paste0(metric, "_method")) <- "gam"

      } else {
        # Linear residualization (original method)
        model <- lm(
          as.formula(paste(metric, "~ log_n_nodes")),
          data = df,
          na.action = na.exclude
        )
        df[[resid_col]] <- residuals(model)
        r2 <- summary(model)$r.squared
        attr(df, paste0(metric, "_size_r2")) <- r2
        attr(df, paste0(metric, "_method")) <- "linear"
      }

    }, error = function(e) {
      warning(sprintf("Could not residualize %s: %s", metric, e$message))
      df[[resid_col]] <<- NA_real_
    })

    # Also create scaled version within size bins
    scaled_col <- paste0(metric, "_scaled_by_size")
    df <- df %>%
      group_by(size_bin) %>%
      mutate(!!scaled_col := scale(.data[[metric]])[, 1]) %>%
      ungroup()
  }

  df
}

#' Calculate size-correlation diagnostics for all metrics
#' @param df Data frame with network metrics
#' @param metrics Metrics to check
#' @param size_col Size column name
#' @return Tibble with correlation statistics for each metric
diagnose_size_correlations <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "giant_comp_frac", 
                "n_communities", "global_clust_coef", "mean_local_clust", 
                "degree_entropy", "mean_betweenness", "diameter", 
                "avg_path_length", "max_kcore"),
    size_col = "n_nodes"
) {

  available <- intersect(metrics, colnames(df))

  if (!"log_n_nodes" %in% colnames(df)) {
    df$log_n_nodes <- log10(df[[size_col]] + 1)
  }

  purrr::map_dfr(available, function(metric) {
    vals <- df[[metric]]
    sizes <- df[[size_col]]
    log_sizes <- df$log_n_nodes

    cor_raw <- cor.test(vals, sizes, method = "spearman", use = "complete.obs")
    cor_log <- cor.test(vals, log_sizes, method = "pearson", use = "complete.obs")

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
}

#' Test whether group differences survive size adjustment
#' @param df Data frame
#' @param metric Metric to test
#' @param group_var Grouping variable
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

  analysis_df <- df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[group_var]]),
           !is.na(.data[[size_col]])) %>%
    mutate(log_size = log10(.data[[size_col]] + 1))

  if (nrow(analysis_df) < 20) {
    return(list(error = "Insufficient data"))
  }

  results <- list()

  # Model 1: Unadjusted
  if (include_random && "sample_id" %in% colnames(analysis_df)) {
    formula_unadj <- as.formula(paste(metric, "~", group_var, "+ (1|sample_id)"))
    model_unadj <- tryCatch(
      lme4::lmer(formula_unadj, data = analysis_df, REML = FALSE),
      error = function(e) {
        lm(as.formula(paste(metric, "~", group_var)), data = analysis_df)
      }
    )
  } else {
    formula_unadj <- as.formula(paste(metric, "~", group_var))
    model_unadj <- lm(formula_unadj, data = analysis_df)
  }

  # Model 2: Size-adjusted
  if (include_random && "sample_id" %in% colnames(analysis_df)) {
    formula_adj <- as.formula(paste(metric, "~", group_var, "+ log_size + (1|sample_id)"))
    model_adj <- tryCatch(
      lme4::lmer(formula_adj, data = analysis_df, REML = FALSE),
      error = function(e) {
        lm(as.formula(paste(metric, "~", group_var, "+ log_size")), data = analysis_df)
      }
    )
  } else {
    formula_adj <- as.formula(paste(metric, "~", group_var, "+ log_size"))
    model_adj <- lm(formula_adj, data = analysis_df)
  }

  # Extract p-values
  get_group_p <- function(model) {
    tryCatch({
      if (inherits(model, "lmerMod")) {
        anova_result <- car::Anova(model, type = 2)
        anova_result[group_var, "Pr(>Chisq)"]
      } else {
        anova_result <- anova(model)
        anova_result[group_var, "Pr(>F)"]
      }
    }, error = function(e) NA_real_)
  }

  p_unadj <- get_group_p(model_unadj)
  p_adj <- get_group_p(model_adj)

  results$summary <- tibble(
    metric = metric,
    group_var = group_var,
    n_obs = nrow(analysis_df),
    p_unadjusted = p_unadj,
    p_size_adjusted = p_adj,
    conclusion = case_when(
      is.na(p_unadj) | is.na(p_adj) ~ "Could not test",
      p_unadj < 0.05 & p_adj < 0.05 ~ "ROBUST: Effect survives size adjustment",
      p_unadj < 0.05 & p_adj >= 0.05 ~ "CONFOUNDED: Effect explained by size",
      p_unadj >= 0.05 & p_adj < 0.05 ~ "MASKED: Effect revealed after adjustment",
      TRUE ~ "NO EFFECT: Not significant either way"
    )
  )

  results$model_unadjusted <- model_unadj
  results$model_adjusted <- model_adj

  results
}

# ==============================================================================
# 8. STATISTICAL HELPERS
# ==============================================================================

#' Run multiple comparison correction
#' @param p_values Vector of p-values
#' @param method Correction method (default: "BH")
#' @return Vector of adjusted p-values
adjust_p_values <- function(p_values, method = "BH") {
  p.adjust(p_values, method = method)
}

#' Calculate Jaccard similarity between two sets
#' @param set1 Character vector
#' @param set2 Character vector
#' @return Jaccard similarity coefficient
jaccard_similarity <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  union_size <- length(union(set1, set2))

  if (union_size == 0) return(NA_real_)
  intersection / union_size
}

#' Calculate Sorensen-Dice coefficient between two sets
#' @param set1 Character vector
#' @param set2 Character vector
#' @return Sorensen-Dice coefficient
sorensen_dice <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  total <- length(set1) + length(set2)

  if (total == 0) return(NA_real_)
  2 * intersection / total
}

#' Extract pre-computed p-value from stat_results for a metric and comparison type
#'
#' Safely navigates the nested stat_results list to retrieve the correct p-value.
#' Returns NA if the path does not exist or stat_results is NULL.
#'
#' @param stat_results Statistical results list from run_statistics()
#' @param metric Metric name (e.g., "modularity")
#' @param analysis_type One of "clinical", "tissue", "temporal", "hla", "drtc"
#' @param tissue Optional tissue filter (e.g., "PBMC", "Kidney") for tissue-stratified results
#' @param p_field P-value field name (default: "mixed_p_value")
#' @return Numeric p-value or NA
extract_stat_p <- function(stat_results, metric, analysis_type,
                           tissue = NULL, p_field = "mixed_p_value") {
  if (is.null(stat_results)) return(NA_real_)

  # Navigate to the analysis type
  analysis <- stat_results[[analysis_type]]
  if (is.null(analysis)) return(NA_real_)

  # Navigate to the metric
  metric_results <- analysis[[metric]]
  if (is.null(metric_results)) return(NA_real_)

  # If tissue-stratified result requested

  if (!is.null(tissue)) {
    tissue_results <- metric_results$tissue_stratified[[tissue]]
    if (is.null(tissue_results)) return(NA_real_)
    p <- tissue_results[[p_field]]
    if (is.null(p)) p <- tissue_results$p_value
    return(if (is.null(p)) NA_real_ else as.numeric(p))
  }

  # Direct p-value extraction
  p <- metric_results[[p_field]]
  if (is.null(p)) return(NA_real_)
  as.numeric(p)
}

#' Apply cross-metric BH correction to a results list
#'
#' Collects p-values across all metrics in a results list, applies BH correction,
#' and stores the adjusted values back into each metric's results.
#'
#' @param results Named list of per-metric results (e.g., stat_results$clinical)
#' @param p_field Source p-value field name (default: "mixed_p_value")
#' @param adjusted_field Name for the new adjusted p-value field
#' @return Modified results list with adjusted p-values added
apply_cross_metric_bh <- function(results, p_field = "mixed_p_value",
                                   adjusted_field = "mixed_p_bh_across_metrics") {
  if (is.null(results) || length(results) == 0) return(results)

  # Collect all p-values
  metrics <- names(results)
  p_values <- sapply(metrics, function(m) {
    if (is.null(results[[m]])) return(NA_real_)
    p <- results[[m]][[p_field]]
    if (is.null(p)) NA_real_ else as.numeric(p)
  })

  # Apply BH correction
  p_adjusted <- p.adjust(p_values, method = "BH")

  # Store back
  for (i in seq_along(metrics)) {
    if (!is.null(results[[metrics[i]]])) {
      results[[metrics[i]]][[adjusted_field]] <- p_adjusted[i]
    }
  }

  results
}

#' Compute a mixed-effects model p-value for a metric by a grouping variable
#'
#' Convenience wrapper for visualization code that needs mixed-effects p-values
#' for comparisons not covered by the main statistics module (e.g., induction,
#' clinical variables, PCA scores).
#'
#' @param df Data frame with repeated measures
#' @param metric Column name of the response variable
#' @param group_var Column name of the grouping variable
#' @param covariates Additional covariates to include (default: tissue + timepoint + log_n_nodes)
#' @param random_effect Random effect term (default: "sample_id")
#' @return Numeric p-value or NA
compute_mixed_p <- function(df, metric, group_var,
                            covariates = c("tissue", "timepoint", "log_n_nodes"),
                            random_effect = "sample_id") {
  tryCatch({
    # Filter available covariates
    available_covs <- intersect(covariates, colnames(df))
    re_col <- intersect(random_effect, colnames(df))

    if (length(re_col) == 0 || !metric %in% colnames(df) || !group_var %in% colnames(df)) {
      return(NA_real_)
    }

    # Build formula
    fixed_terms <- paste(c(group_var, available_covs), collapse = " + ")
    formula_str <- sprintf("%s ~ %s + (1|%s)", metric, fixed_terms, re_col)

    model <- safe_lmer(as.formula(formula_str), df, REML = TRUE)
    if (is.null(model)) return(NA_real_)

    anova_result <- safe_anova(model, type = 3)
    if (is.null(anova_result) || !group_var %in% rownames(anova_result)) return(NA_real_)

    p_col <- if ("Pr(>Chisq)" %in% colnames(anova_result)) {
      "Pr(>Chisq)"
    } else if ("Pr(>F)" %in% colnames(anova_result)) {
      "Pr(>F)"
    } else {
      return(NA_real_)
    }

    as.numeric(anova_result[group_var, p_col])
  }, error = function(e) NA_real_)
}

#' Run Wilcoxon test with effect size
#' @param x Values for group 1
#' @param y Values for group 2
#' @param paired Whether test is paired
#' @return List with test results and effect size
wilcox_with_effect <- function(x, y, paired = FALSE) {
  test_result <- wilcox.test(x, y, paired = paired, exact = FALSE)

  nx <- length(x)
  ny <- length(y)
  U <- test_result$statistic
  r <- 1 - (2 * U) / (nx * ny)

  list(
    statistic = test_result$statistic,
    p_value = test_result$p.value,
    effect_size = r,
    effect_interpretation = case_when(
      abs(r) < 0.1 ~ "negligible",
      abs(r) < 0.3 ~ "small",
      abs(r) < 0.5 ~ "medium",
      TRUE ~ "large"
    )
  )
}

#' Generate summary statistics for a numeric variable by group
#' @param df Data frame
#' @param var_name Variable name
#' @param group_var Grouping variable name
#' @return Tibble with summary statistics
summarize_by_group <- function(df, var_name, group_var) {
  df %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::summarise(
      n = sum(!is.na(.data[[var_name]])),
      mean = mean(.data[[var_name]], na.rm = TRUE),
      sd = sd(.data[[var_name]], na.rm = TRUE),
      median = median(.data[[var_name]], na.rm = TRUE),
      q25 = quantile(.data[[var_name]], 0.25, na.rm = TRUE),
      q75 = quantile(.data[[var_name]], 0.75, na.rm = TRUE),
      min = min(.data[[var_name]], na.rm = TRUE),
      max = max(.data[[var_name]], na.rm = TRUE),
      .groups = "drop"
    )
}

#' Calculate pairwise comparisons with adjusted p-values
#' @param df Data frame
#' @param y_var Response variable name
#' @param group_var Grouping variable name
#' @param comparisons List of pairwise comparisons
#' @param method Statistical test method
#' @param p_adjust_method P-value adjustment method
#' @return Data frame with comparison results
calculate_adjusted_pairwise <- function(df, y_var, group_var,
                                        comparisons = NULL,
                                        method = "wilcox.test",
                                        p_adjust_method = "BH") {

  groups <- unique(df[[group_var]])
  groups <- groups[!is.na(groups)]

  if (is.null(comparisons)) {
    comparisons <- combn(groups, 2, simplify = FALSE)
  }

  results <- purrr::map_dfr(comparisons, function(pair) {
    x <- df[[y_var]][df[[group_var]] == pair[1]]
    y <- df[[y_var]][df[[group_var]] == pair[2]]

    x <- x[!is.na(x)]
    y <- y[!is.na(y)]

    if (length(x) < 2 || length(y) < 2) {
      return(tibble::tibble(
        group1 = pair[1],
        group2 = pair[2],
        n1 = length(x),
        n2 = length(y),
        p_value = NA_real_
      ))
    }

    test_result <- tryCatch({
      if (method == "wilcox.test") {
        wilcox.test(x, y, exact = FALSE)
      } else if (method == "t.test") {
        t.test(x, y)
      } else {
        wilcox.test(x, y, exact = FALSE)
      }
    }, error = function(e) NULL)

    tibble::tibble(
      group1 = as.character(pair[1]),
      group2 = as.character(pair[2]),
      n1 = length(x),
      n2 = length(y),
      p_value = if (!is.null(test_result)) test_result$p.value else NA_real_,
      effect_size = cohens_d(x, y)
    )
  })

  results$p_adjusted <- p.adjust(results$p_value, method = p_adjust_method)

  results$label <- case_when(
    is.na(results$p_adjusted) ~ "NA",
    results$p_adjusted < 0.001 ~ "***",
    results$p_adjusted < 0.01 ~ "**",
    results$p_adjusted < 0.05 ~ "*",
    results$p_adjusted < 0.1 ~ ".",
    TRUE ~ "ns"
  )

  results
}

#' Bootstrap confidence interval for a statistic
#' @param data Numeric vector
#' @param stat_fn Function to calculate statistic
#' @param n_boot Number of bootstrap iterations
#' @param conf_level Confidence level
#' @param seed Random seed
#' @return List with estimate, lower, and upper
bootstrap_ci <- function(data, stat_fn = mean, n_boot = 1000,
                         conf_level = 0.95, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  data <- data[!is.na(data)]
  if (length(data) == 0) return(list(estimate = NA, lower = NA, upper = NA))

  boot_stats <- replicate(n_boot, {
    boot_sample <- sample(data, length(data), replace = TRUE)
    stat_fn(boot_sample)
  })

  alpha <- 1 - conf_level
  list(
    estimate = stat_fn(data),
    lower = quantile(boot_stats, alpha / 2, na.rm = TRUE),
    upper = quantile(boot_stats, 1 - alpha / 2, na.rm = TRUE)
  )
}

#' Correlation test p-value matrix
#' @param mat Numeric matrix
#' @param conf.level Confidence level
#' @return List with p-value matrix
cor.mtest <- function(mat, conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      tmp <- cor.test(mat[, i], mat[, j], method = "spearman")
      p.mat[i, j] <- p.mat[j, i] <- tmp$p.value
    }
  }
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
  list(p = p.mat)
}

# ==============================================================================
# 9. VISUALIZATION HELPERS
# ==============================================================================

# ==============================================================================
# CUSTOM GGSIGNIF COMPARISONS (avoiding broken ggpubr stat_compare_means)
# ==============================================================================
#
# IMPORTANT: ggpubr's stat_compare_means p.adjust.method parameter is broken
# per the package authors. This helper function provides correct BH-adjusted
# pairwise comparisons using ggsignif instead.
#

#' Create properly BH-corrected comparison annotations for ggplot
#'
#' This function replaces the broken ggpubr::stat_compare_means p.adjust.method
#' with correctly calculated BH-adjusted p-values using ggsignif.
#'
#' @param data Data frame containing the data
#' @param y_var Name of the y variable (character)
#' @param group_var Name of the grouping variable (character)
#' @param comparisons List of comparison pairs, e.g., list(c("A", "B"), c("B", "C"))
#'   If NULL, all pairwise comparisons are made
#' @param test Statistical test function (default: wilcox.test)
#' @param p_adjust_method P-value adjustment method (default: "BH")
#' @param step_increase Vertical spacing between comparisons (default: 0.1)
#' @param textsize Size of annotation text (default: 3.5)
#' @param tip_length Length of bracket tips (default: 0.02)
#' @param y_position Starting y position for annotations (NULL = auto-calculate)
#' @return List of ggsignif layers to add to a ggplot
#' @export
add_bh_corrected_comparisons <- function(data, y_var, group_var,
                                          comparisons = NULL,
                                          test = wilcox.test,
                                          p_adjust_method = "BH",
                                          step_increase = 0.1,
                                          textsize = 3.5,
                                          tip_length = 0.02,
                                          y_position = NULL) {

  if (!requireNamespace("ggsignif", quietly = TRUE)) {
    warning("ggsignif package not available - skipping comparison annotations")
    return(NULL)
  }

  # Get groups
  groups <- unique(data[[group_var]])
  groups <- groups[!is.na(groups)]

  # Generate all pairwise comparisons if not specified
  if (is.null(comparisons)) {
    comparisons <- utils::combn(as.character(groups), 2, simplify = FALSE)
  }

  # Calculate all raw p-values
  raw_p_values <- sapply(comparisons, function(pair) {
    x <- data[[y_var]][data[[group_var]] == pair[1]]
    y <- data[[y_var]][data[[group_var]] == pair[2]]
    x <- x[!is.na(x)]
    y <- y[!is.na(y)]

    if (length(x) < 2 || length(y) < 2) return(NA)

    tryCatch({
      test(x, y)$p.value
    }, error = function(e) NA)
  })

  # Apply BH correction to ALL comparisons together
  adj_p_values <- p.adjust(raw_p_values, method = p_adjust_method)

  # Create annotation labels
  labels <- sapply(adj_p_values, function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return(sprintf("p=%.2e***", p))
    if (p < 0.01) return(sprintf("p=%.3f**", p))
    if (p < 0.05) return(sprintf("p=%.3f*", p))
    if (p < 0.1) return(sprintf("p=%.3f.", p))
    return(sprintf("p=%.3f", p))
  })

  # Calculate y positions if not specified
  if (is.null(y_position)) {
    y_range <- range(data[[y_var]], na.rm = TRUE)
    y_max <- y_range[2]
    y_span <- diff(y_range)
    y_position <- y_max + y_span * 0.05
  }

  # Create ggsignif layers for each comparison
  signif_layers <- list()
  for (i in seq_along(comparisons)) {
    y_pos <- y_position + (i - 1) * step_increase * diff(range(data[[y_var]], na.rm = TRUE))

    signif_layers[[i]] <- ggsignif::geom_signif(
      comparisons = list(comparisons[[i]]),
      annotations = labels[i],
      y_position = y_pos,
      textsize = textsize,
      tip_length = tip_length,
      vjust = 0.2
    )
  }

  signif_layers
}

#' Convenience function to get BH-corrected pairwise p-values
#'
#' Returns a data frame with all pairwise comparisons and BH-adjusted p-values.
#' Use this when you need the p-values for custom formatting.
#'
#' @param data Data frame
#' @param y_var Name of y variable
#' @param group_var Name of grouping variable
#' @param test Statistical test function (default: wilcox.test)
#' @param p_adjust_method Adjustment method (default: "BH")
#' @return Data frame with comparisons and adjusted p-values
#' @export
get_bh_corrected_pvalues <- function(data, y_var, group_var,
                                      test = wilcox.test,
                                      p_adjust_method = "BH") {

  groups <- unique(data[[group_var]])
  groups <- groups[!is.na(groups)]
  comparisons <- utils::combn(as.character(groups), 2, simplify = FALSE)

  results <- do.call(rbind, lapply(comparisons, function(pair) {
    x <- data[[y_var]][data[[group_var]] == pair[1]]
    y <- data[[y_var]][data[[group_var]] == pair[2]]
    x <- x[!is.na(x)]
    y <- y[!is.na(y)]

    raw_p <- tryCatch({
      test(x, y)$p.value
    }, error = function(e) NA)

    data.frame(
      group1 = pair[1],
      group2 = pair[2],
      n1 = length(x),
      n2 = length(y),
      p_raw = raw_p
    )
  }))

  # Apply BH correction
  results$p_adj <- p.adjust(results$p_raw, method = p_adjust_method)

  # Add significance labels
  results$label <- dplyr::case_when(
    is.na(results$p_adj) ~ "NA",
    results$p_adj < 0.001 ~ "***",
    results$p_adj < 0.01 ~ "**",
    results$p_adj < 0.05 ~ "*",
    results$p_adj < 0.1 ~ ".",
    TRUE ~ "ns"
  )

  results
}

# ==============================================================================
# COLOR PALETTES - Loaded from config for consistency across all visualizations
# ==============================================================================

# Default colors (used as fallback if config not loaded)
# Based on Wong, 2011 colorblind-friendly palette
.DEFAULT_COLORS <- list(
  outcome = c("Stable" = "#0072B2", "Borderline" = "#E69F00", "Reject" = "#D55E00"),
  tissue = c("PBMC" = "#0072B2", "Kidney" = "#CC79A7"),
  timepoint = c("0" = "#C6DBEF", "3" = "#6BAED6", "6" = "#2171B5", "12" = "#08306B"),
  induction = c("atg" = "#D55E00", "alemtuzumab" = "#D55E00", "basiliximab" = "#0072B2",
                "none" = "#009E73", "campath" = "#D55E00", "simulect" = "#0072B2",
                "solumedrol" = "#009E73"),
  hla_mismatch = c("0" = "#009E73", "1-2" = "#F0E442", "3-4" = "#E69F00", "5-6" = "#D55E00"),
  drtc = c("CD4" = "#009E73", "CD8" = "#D55E00"),
  hla_class = c("Class I" = "#0072B2", "Class II" = "#D55E00"),
  hla_locus = c("A" = "#E69F00", "B" = "#56B4E9", "DR" = "#009E73", "DQ" = "#CC79A7"),
  hla_dosage = c("0" = "#009E73", "1" = "#E69F00", "2" = "#D55E00"),
  binary_outcome = c("Stable" = "#0072B2", "Non-Stable" = "#D55E00"),
  risk_direction = c("Higher=More Risk" = "#D55E00", "Higher=Less Risk" = "#0072B2"),
  boolean = c("TRUE" = "#009E73", "FALSE" = "#CC79A7"),
  model = c("Network-Only" = "#D55E00", "Induction-Adjusted" = "#0072B2",
            "LOIO-CV" = "#009E73", "Combined" = "#2C3E50", "HLA-Only" = "#E69F00"),
  feature = c("Combined" = "#2C3E50", "Features" = "#D55E00", "Network" = "#0072B2",
              "Clinical" = "#009E73", "HLA" = "#E69F00", "Interaction" = "#CC79A7"),
  sankey = c("PBMC" = "#0072B2", "Kidney" = "#CC79A7", "Stable" = "#0072B2",
             "Borderline" = "#E69F00", "Reject" = "#D55E00"),
  etiology = c("Immune-Reactive" = "#D55E00", "Hypertension" = "#0072B2",
               "Diabetes" = "#E69F00", "PKD" = "#009E73", "Other" = "#CC79A7"),
  donor_type = c("No" = "#0072B2", "Yes" = "#D55E00"),
  prior_transplant = c("No" = "#0072B2", "Yes" = "#D55E00"),
  pre_tx_dsa = c("No" = "#0072B2", "Yes" = "#D55E00"),
  pra = c("0" = "#009E73", "1-20" = "#F0E442", "21-80" = "#E69F00", "81-100" = "#D55E00"),
  gradients = list(
    sequential = c(low = "#F7FBFF", mid = "#6BAED6", high = "#08306B"),
    diverging = c(low = "#D55E00", mid = "#F5F5F5", high = "#0072B2"),
    heatmap = c(low = "#FDE0DD", mid = "#FA9FB5", high = "#C51B8A"),
    performance = c(low = "#D55E00", mid = "#E69F00", high = "#009E73")
  )
)

#' Get color palette from config
#'
#' Retrieves color palettes from the config file. Falls back to defaults if
#' config not available or palette not defined.
#'
#' @param palette_name Name of the palette (e.g., "outcome", "tissue", "timepoint")
#' @param cfg Optional config object. If NULL, attempts to load from default path.
#' @return Named character vector of colors
#' @export
get_colors <- function(palette_name, cfg = NULL) {
  # Map palette names to config paths
  config_map <- list(
    outcome = "outcome_colors",
    tissue = "tissue_colors",
    timepoint = "timepoint_colors",
    induction = "induction_colors",
    hla_mismatch = "hla_mismatch_colors",
    drtc = "drtc_colors",
    hla_class = "hla_class_colors",
    hla_locus = "hla_locus_colors",
    hla_dosage = "hla_dosage_colors",
    binary_outcome = "binary_outcome_colors",
    risk_direction = "risk_direction_colors",
    boolean = "boolean_colors",
    model = "model_colors",
    feature = "feature_colors",
    sankey = "sankey_colors",
    etiology = "etiology_colors",
    donor_type = "donor_type_colors",
    prior_transplant = "prior_transplant_colors",
    pre_tx_dsa = "pre_tx_dsa_colors",
    pra = "pra_colors"
  )

  # Try to get from config
  if (!is.null(cfg) && !is.null(cfg$visualization)) {
    config_key <- config_map[[palette_name]]
    if (!is.null(config_key) && !is.null(cfg$visualization[[config_key]])) {
      colors <- unlist(cfg$visualization[[config_key]])
      return(colors)
    }
  }

  # Fall back to defaults
  if (palette_name %in% names(.DEFAULT_COLORS)) {
    return(.DEFAULT_COLORS[[palette_name]])
  }

  warning(sprintf("Unknown color palette: %s", palette_name))
  return(NULL)
}

#' Get gradient colors from config
#'
#' @param gradient_name Name of gradient ("sequential", "diverging", "heatmap", "performance")
#' @param cfg Optional config object
#' @return Named character vector with low, mid, high colors
#' @export
get_gradient <- function(gradient_name, cfg = NULL) {
  if (!is.null(cfg) && !is.null(cfg$visualization$gradients[[gradient_name]])) {
    return(unlist(cfg$visualization$gradients[[gradient_name]]))
  }

  if (gradient_name %in% names(.DEFAULT_COLORS$gradients)) {
    return(.DEFAULT_COLORS$gradients[[gradient_name]])
  }

  warning(sprintf("Unknown gradient: %s", gradient_name))
  return(.DEFAULT_COLORS$gradients$sequential)
}

# Legacy constants for backward compatibility - these now use defaults
# Scripts should migrate to using get_colors() with config
OUTCOME_COLORS <- .DEFAULT_COLORS$outcome
TISSUE_COLORS <- .DEFAULT_COLORS$tissue
HLA_MM_COLORS <- .DEFAULT_COLORS$hla_mismatch
INDUCTION_COLORS <- .DEFAULT_COLORS$induction
TIMEPOINT_COLORS <- .DEFAULT_COLORS$timepoint

#' Initialize color palettes from config
#'
#' Call this function after loading config to update the global color constants.
#' This ensures backward compatibility while allowing config-based colors.
#'
#' @param cfg Config object from load_config()
#' @return NULL (invisible), updates global color constants
#' @export
init_colors_from_config <- function(cfg) {
  if (is.null(cfg) || is.null(cfg$visualization)) {
    log_warning("Config visualization section not found, using default colors")
    return(invisible(NULL))
  }

  # Update global constants from config
  if (!is.null(cfg$visualization$outcome_colors)) {
    OUTCOME_COLORS <<- unlist(cfg$visualization$outcome_colors)
  }
  if (!is.null(cfg$visualization$tissue_colors)) {
    TISSUE_COLORS <<- unlist(cfg$visualization$tissue_colors)
  }
  if (!is.null(cfg$visualization$hla_mismatch_colors)) {
    HLA_MM_COLORS <<- unlist(cfg$visualization$hla_mismatch_colors)
  }
  if (!is.null(cfg$visualization$induction_colors)) {
    INDUCTION_COLORS <<- unlist(cfg$visualization$induction_colors)
  }
  if (!is.null(cfg$visualization$timepoint_colors)) {
    TIMEPOINT_COLORS <<- unlist(cfg$visualization$timepoint_colors)
  }

  log_message("Color palettes initialized from config")
  invisible(NULL)
}

#' Get viridis color scale for continuous variables
#' @param n Number of colors
#' @param option Viridis palette option (A-H, default "D" for viridis)
#' @return Vector of colors
get_viridis_colors <- function(n = 256, option = "D") {
 if (requireNamespace("viridisLite", quietly = TRUE)) {
   viridisLite::viridis(n, option = option)
 } else {
   # Fallback to basic gradient if viridis not available
   colorRampPalette(c("#440154", "#21908C", "#FDE725"))(n)
 }
}

#' Scale for continuous variables using viridis
#' @param ... Additional arguments passed to scale_color_viridis_c
#' @return ggplot2 scale
scale_color_viridis_tcr <- function(...) {
 if (requireNamespace("ggplot2", quietly = TRUE)) {
   ggplot2::scale_color_viridis_c(option = "D", ...)
 }
}

#' Scale for continuous fill using viridis
#' @param ... Additional arguments passed to scale_fill_viridis_c
#' @return ggplot2 scale
scale_fill_viridis_tcr <- function(...) {
 if (requireNamespace("ggplot2", quietly = TRUE)) {
   ggplot2::scale_fill_viridis_c(option = "D", ...)
 }
}

#' Custom ggplot2 theme for TCR analysis
#' @param base_size Base font size
#' @return ggplot2 theme
theme_tcr <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95"),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5)
    )
}

#' Save a plot with safe defaults
#' @param path Output file path
#' @param p ggplot object
#' @param width Plot width in inches
#' @param height Plot height in inches
save_plot <- function(path, p, width = 10, height = 6) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path, p, width = width, height = height, limitsize = FALSE)
}

#' Check if data frame has required columns
#' @param df Data frame
#' @param cols Vector of column names
#' @return Logical
has_required_cols <- function(df, cols) {
  all(cols %in% colnames(df))
}

#' Create violin plot with jittered points
#' @param df Data frame
#' @param x_var X-axis variable
#' @param y_var Y-axis variable
#' @param fill_var Fill variable (optional)
#' @param title_txt Plot title
#' @param x_lab X-axis label
#' @param y_lab Y-axis label
#' @return ggplot object
plot_violin_with_points <- function(df, x_var, y_var, fill_var = NULL,
                                    title_txt = "", x_lab = "", y_lab = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]]))

  if (!is.null(fill_var)) {
    p <- p + ggplot2::aes(fill = .data[[fill_var]])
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

#' Create trajectory plot for temporal data
#' @param df Data frame with timepoint and metric columns
#' @param y_var Metric variable name
#' @param group_var Grouping variable
#' @param color_var Color variable
#' @param title_txt Plot title
#' @param y_lab Y-axis label
#' @return ggplot object
plot_trajectories <- function(df, y_var, group_var = "sample_id",
                              color_var = "status_3mo", title_txt = "", y_lab = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes(
    x = timepoint, y = .data[[y_var]],
    group = .data[[group_var]], color = .data[[color_var]]
  )) +
    ggplot2::geom_line(alpha = 0.4) +
    ggplot2::geom_point(alpha = 0.6, size = 1.5) +
    ggplot2::stat_summary(
      ggplot2::aes(group = .data[[color_var]]),
      fun = mean, geom = "line",
      linewidth = 1.5, alpha = 0.9
    ) +
    ggplot2::labs(title = title_txt, x = "Timepoint (months)", y = y_lab) +
    ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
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

  if (ci && requireNamespace("pROC", quietly = TRUE)) {
    tryCatch({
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
    }, error = function(e) NULL)
  }

  p
}

#' Create feature importance bar plot
#' @param importance_df Data frame with feature and importance columns
#' @param top_n Number of top features to show
#' @param title_txt Plot title
#' @return ggplot object
plot_feature_importance <- function(importance_df, top_n = 15,
                                    title_txt = "Feature Importance") {
  if ("MeanDecreaseGini" %in% colnames(importance_df)) {
    importance_df$importance <- importance_df$MeanDecreaseGini
  } else if (!"importance" %in% colnames(importance_df)) {
    importance_df$importance <- importance_df[[2]]
  }

  if (!"feature" %in% colnames(importance_df)) {
    importance_df$feature <- rownames(importance_df)
  }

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

# ==============================================================================
# VDJDB VIRAL SPECIFICITY ANNOTATION
# ==============================================================================

#' Standardize VDJdb V-gene names to match pipeline format
#'
#' Pipeline uses family-level V-genes: TRBV19, TRBV10, TRBV20, etc.
#' VDJdb uses IMGT format: TRBV19*01, TRBV10-1*01, TRBV20S1, TRBV20/OR9-2*03
#' This function strips allele, sub-family, and alternate designations to
#' produce family-level V-gene identifiers.
#'
#' @param v Character vector of V-gene names from VDJdb
#' @return Character vector of standardized V-gene names (e.g., "TRBV19")
#' @export
standardize_vdjdb_vgene <- function(v) {
  v %>%
    stringr::str_trim() %>%
    # Remove allele designation (*01, *02, etc.)
    stringr::str_remove("\\*\\d+$") %>%
    # Remove OR haplotype suffixes (e.g., TRBV20/OR9-2)
    stringr::str_remove("/OR.*$") %>%
    # Remove S-suffix aliases (e.g., TRBV14S1 -> TRBV14)
    stringr::str_remove("S\\d+$") %>%
    # Remove sub-family dash designation (-1, -2, -3, etc.)
    stringr::str_remove("-\\d+$") %>%
    # Extract canonical TRBV + digits pattern
    stringr::str_extract("TRBV\\d+")
}


#' Load and filter VDJdb reference database for viral TCR annotation
#'
#' Reads the VDJdb flat file, filters for human TRB entries matching specified
#' viral antigens (EBV, CMV), and standardizes V-gene names to pipeline format.
#'
#' @param vdjdb_path Path to vdjdb.txt file
#' @param min_score Minimum VDJdb confidence score (0-3). Default 1 filters out
#'   purely computational predictions.
#' @param antigens Character vector of antigen species to include.
#'   Default: c("EBV", "CMV", "HCMV")
#' @param species Species filter. Default: "HomoSapiens"
#' @param gene TCR chain filter. Default: "TRB"
#' @return Tibble with columns: cdr3_beta, v_std, antigen_type, vdjdb_score,
#'   antigen_epitope. Returns NULL if file not found.
#' @export
load_vdjdb_reference <- function(vdjdb_path,
                                  min_score = 1,
                                  antigens = c("EBV", "CMV", "HCMV"),
                                  species = "HomoSapiens",
                                  gene = "TRB") {

  if (is.null(vdjdb_path) || !file.exists(vdjdb_path)) {
    log_warning(sprintf("VDJdb file not found at '%s' - viral annotations will be skipped",
                        vdjdb_path %||% "NULL"))
    return(NULL)
  }

  log_message(sprintf("Loading VDJdb reference from: %s", vdjdb_path))

  vdjdb_raw <- tryCatch(
    readr::read_tsv(vdjdb_path, show_col_types = FALSE, progress = FALSE),
    error = function(e) {
      log_warning(sprintf("Failed to read VDJdb file: %s", e$message))
      return(NULL)
    }
  )

  if (is.null(vdjdb_raw) || nrow(vdjdb_raw) == 0) {
    log_warning("VDJdb file is empty or unreadable")
    return(NULL)
  }

  # Filter for human TRB + target antigens + minimum confidence
  vdjdb <- vdjdb_raw %>%
    dplyr::filter(
      .data$gene == !!gene,
      .data$species == !!species,
      .data$antigen.species %in% !!antigens,
      .data$vdjdb.score >= !!min_score,
      !is.na(.data$cdr3),
      nchar(.data$cdr3) >= 5
    ) %>%
    dplyr::mutate(
      cdr3_beta = .data$cdr3,
      v_std = standardize_vdjdb_vgene(.data$v.segm),
      # Normalize antigen species names
      antigen_type = dplyr::case_when(
        stringr::str_detect(.data$antigen.species, "EBV") ~ "EBV",
        stringr::str_detect(.data$antigen.species, "CMV|HCMV") ~ "CMV",
        TRUE ~ .data$antigen.species
      ),
      antigen_epitope = .data$antigen.epitope
    ) %>%
    dplyr::filter(!is.na(v_std)) %>%
    dplyr::select(cdr3_beta, v_std, antigen_type,
                  vdjdb_score = .data$vdjdb.score, antigen_epitope) %>%
    dplyr::distinct(cdr3_beta, v_std, antigen_type, .keep_all = TRUE)

  n_ebv <- sum(vdjdb$antigen_type == "EBV")
  n_cmv <- sum(vdjdb$antigen_type == "CMV")
  log_message(sprintf("  VDJdb loaded: %d unique EBV TCRs, %d unique CMV TCRs (score >= %d)",
                      n_ebv, n_cmv, min_score))

  vdjdb
}


# ==============================================================================
# NULL MODEL NORMALIZATION
# ==============================================================================

#' Calculate Network Z-Scores against Random Null Models
#'
#' Compares observed network metrics against a set of random graphs (Erdos-Renyi)
#' with identical node and edge counts to calculate Z-scores.
#'
#' @param g igraph object (observed network)
#' @param n_sim Number of random graphs to generate (default 20 for speed)
#' @return named vector of Z-scores for density, transitivity, and path length
#' @export
calculate_null_model_zscores <- function(g, n_sim = 20) {

  # 1. Get observed stats
  obs_dens  <- igraph::edge_density(g)
  obs_trans <- igraph::transitivity(g, type = "global")
  # Handle disconnected graphs for path length
  obs_path  <- igraph::mean_distance(g, directed = FALSE, unconnected = TRUE)

  # 2. Simulation loop
  sim_stats <- matrix(NA, nrow = n_sim, ncol = 3)
  colnames(sim_stats) <- c("density", "transitivity", "path_length")

  n_nodes <- igraph::vcount(g)
  n_edges <- igraph::ecount(g)

  for(i in 1:n_sim) {
    # Generate random graph with exact same N and E
    g_rand <- igraph::sample_gnm(n = n_nodes, m = n_edges)

    sim_stats[i, 1] <- igraph::edge_density(g_rand)
    sim_stats[i, 2] <- igraph::transitivity(g_rand, type = "global")
    sim_stats[i, 3] <- igraph::mean_distance(g_rand, directed = FALSE, unconnected = TRUE)
  }

  # 3. Calculate Z-scores: (Observed - Mean_Null) / SD_Null
  # Check for zero SD (e.g., density in complete graphs) to avoid NaN
  z_scores <- c()

  for(metric in colnames(sim_stats)) {
    mu <- mean(sim_stats[, metric], na.rm = TRUE)
    sigma <- sd(sim_stats[, metric], na.rm = TRUE)

    if(is.na(sigma) || sigma == 0) {
      z <- 0
    } else {
      z <- (switch(metric,
                   "density" = obs_dens,
                   "transitivity" = obs_trans,
                   "path_length" = obs_path) - mu) / sigma
    }
    z_scores[paste0("z_", metric)] <- z
  }

  return(z_scores)
}


# ==============================================================================
# 10. COMPREHENSIVE NULL MODEL Z-SCORE COMPUTATION
# ==============================================================================

#' Calculate comprehensive null model Z-scores for network metrics
#'
#' Computes Z-scores by comparing observed network metrics against a null
#' distribution from random graphs. This provides a size-independent measure
#' of network structure that complements residualization.
#'
#' Z = (Observed - Mean_Random) / SD_Random
#'
#' Positive Z: metric is higher than expected by chance
#' Negative Z: metric is lower than expected by chance
#'
#' @param g An igraph object
#' @param n_sim Number of random networks to generate (default: 100)
#' @param null_model Type of null model:
#'   - "erdos_renyi": Same N and E (Erdős–Rényi G(n,m))
#'   - "degree_preserving": Same degree sequence (configuration model)
#' @param metrics Which metrics to compute Z-scores for
#' @param seed Random seed for reproducibility
#' @return Named list with z_scores, observed, null_mean, null_sd
#' @export
calculate_comprehensive_null_zscores <- function(
    g,
    n_sim = 100,
    null_model = c("erdos_renyi", "degree_preserving"),
    metrics = c("modularity", "transitivity", "mean_path_length",
                "mean_local_clustering", "assortativity", "n_communities"),
    seed = NULL
) {

  if (!is.null(seed)) set.seed(seed)
  null_model <- match.arg(null_model)

  n_nodes <- igraph::vcount(g)
  n_edges <- igraph::ecount(g)

  # Skip for very small networks

  if (n_nodes < 10 || n_edges < 10) {
    return(list(
      z_scores = setNames(rep(NA_real_, length(metrics)), paste0("z_", metrics)),
      observed = setNames(rep(NA_real_, length(metrics)), metrics),
      status = "network_too_small"
    ))
  }

  # Calculate observed metrics
  observed <- calculate_null_model_metrics(g, metrics)

  # Generate null distribution
  null_matrix <- matrix(NA_real_, nrow = n_sim, ncol = length(metrics))
  colnames(null_matrix) <- metrics

  degree_seq <- igraph::degree(g)

  for (i in seq_len(n_sim)) {
    g_null <- tryCatch({
      if (null_model == "erdos_renyi") {
        # Erdős–Rényi: same N and E
        igraph::sample_gnm(n = n_nodes, m = n_edges)
      } else {
        # Degree-preserving: configuration model
        # Handle graphicality issues
        igraph::sample_degseq(degree_seq, method = "simple.no.multiple")
      }
    }, error = function(e) {
      # Fallback to ER if degree sequence fails
      igraph::sample_gnm(n = n_nodes, m = n_edges)
    })

    null_metrics <- calculate_null_model_metrics(g_null, metrics)
    null_matrix[i, ] <- unlist(null_metrics)
  }

  # Calculate Z-scores
  null_mean <- colMeans(null_matrix, na.rm = TRUE)
  null_sd <- apply(null_matrix, 2, sd, na.rm = TRUE)

  z_scores <- (unlist(observed) - null_mean) / null_sd
  # Handle cases where SD is 0 or NA
  z_scores[is.nan(z_scores) | is.infinite(z_scores)] <- 0
  names(z_scores) <- paste0("z_", metrics)

  # P-values (two-tailed)
  p_values <- 2 * pnorm(-abs(z_scores))
  names(p_values) <- paste0("p_", metrics)

  list(
    z_scores = z_scores,
    p_values = p_values,
    observed = unlist(observed),
    null_mean = null_mean,
    null_sd = null_sd,
    null_model = null_model,
    n_sim = n_sim,
    status = "completed"
  )
}


#' Calculate specific metrics for null model comparison
#'
#' Computes network metrics on a graph for comparison with null models.
#' Supports a wide range of metrics to match residualization approach.
#'
#' @param g igraph object
#' @param metrics Vector of metric names
#' @return Named list of metric values
calculate_null_model_metrics <- function(g, metrics) {
  results <- list()

  # Pre-compute expensive things only once if needed
  n_nodes <- igraph::vcount(g)
  degrees <- NULL
  comm <- NULL

  for (metric in metrics) {
    results[[metric]] <- tryCatch({
      switch(metric,
        # =======================================================================
        # MODULARITY & COMMUNITY STRUCTURE
        # =======================================================================
        "modularity" = {
          if (is.null(comm)) comm <<- igraph::cluster_louvain(g)
          igraph::modularity(comm)
        },
        "n_communities" = {
          if (is.null(comm)) comm <<- igraph::cluster_louvain(g)
          length(unique(igraph::membership(comm)))
        },

        # =======================================================================
        # CLUSTERING / TRANSITIVITY
        # =======================================================================
        "transitivity" = {
          igraph::transitivity(g, type = "global")
        },
        "global_clust_coef" = {
          igraph::transitivity(g, type = "global")
        },
        "mean_local_clustering" = {
          mean(igraph::transitivity(g, type = "local"), na.rm = TRUE)
        },
        "mean_local_clust" = {
          mean(igraph::transitivity(g, type = "local"), na.rm = TRUE)
        },

        # =======================================================================
        # PATH METRICS (expensive - O(V^2))
        # =======================================================================
        "mean_path_length" = {
          igraph::mean_distance(g, directed = FALSE, unconnected = TRUE)
        },
        "avg_path_length" = {
          igraph::mean_distance(g, directed = FALSE, unconnected = TRUE)
        },
        "diameter" = {
          igraph::diameter(g, directed = FALSE, unconnected = TRUE)
        },

        # =======================================================================
        # COMPONENT STRUCTURE
        # =======================================================================
        "giant_comp_frac" = {
          comp <- igraph::components(g)
          max(comp$csize) / n_nodes
        },
        "n_components" = {
          igraph::components(g)$no
        },

        # =======================================================================
        # DEGREE DISTRIBUTION
        # =======================================================================
        "mean_degree" = {
          if (is.null(degrees)) degrees <<- igraph::degree(g)
          mean(degrees)
        },
        "sd_degree" = {
          if (is.null(degrees)) degrees <<- igraph::degree(g)
          sd(degrees)
        },
        "degree_cv" = {
          if (is.null(degrees)) degrees <<- igraph::degree(g)
          sd(degrees) / mean(degrees)
        },
        "degree_variance" = {
          if (is.null(degrees)) degrees <<- igraph::degree(g)
          var(degrees)
        },
        "degree_entropy" = {
          if (is.null(degrees)) degrees <<- igraph::degree(g)
          # Shannon entropy of degree distribution
          p <- table(degrees) / length(degrees)
          -sum(p * log(p + 1e-10))
        },
        "max_degree" = {
          if (is.null(degrees)) degrees <<- igraph::degree(g)
          max(degrees)
        },

        # =======================================================================
        # DENSITY
        # =======================================================================
        "density" = {
          igraph::edge_density(g)
        },

        # =======================================================================
        # ASSORTATIVITY
        # =======================================================================
        "assortativity" = {
          igraph::assortativity_degree(g, directed = FALSE)
        },
        "assortativity_degree" = {
          igraph::assortativity_degree(g, directed = FALSE)
        },

        # =======================================================================
        # K-CORE (moderately expensive)
        # =======================================================================
        "max_kcore" = {
          max(igraph::coreness(g))
        },
        "mean_kcore" = {
          mean(igraph::coreness(g))
        },
        "frac_in_max_core" = {
          kcore <- igraph::coreness(g)
          sum(kcore == max(kcore)) / n_nodes
        },

        # =======================================================================
        # CENTRALITY (expensive for large networks)
        # =======================================================================
        "mean_betweenness" = {
          mean(igraph::betweenness(g, directed = FALSE, normalized = TRUE))
        },
        "max_betweenness" = {
          max(igraph::betweenness(g, directed = FALSE, normalized = TRUE))
        },
        "betweenness_centralization" = {
          igraph::centr_betw(g, directed = FALSE)$centralization
        },

        # =======================================================================
        # EFFICIENCY (expensive - requires distance matrix)
        # =======================================================================
        "global_efficiency" = {
          # E = 1/(N*(N-1)) * sum(1/d_ij)
          if (n_nodes > 500) {
            NA_real_  # Skip for large networks
          } else {
            dist_mat <- igraph::distances(g)
            dist_mat[dist_mat == Inf] <- NA
            dist_mat[dist_mat == 0] <- NA
            mean(1/dist_mat, na.rm = TRUE)
          }
        },

        # Default: return NA for unknown metrics
        NA_real_
      )
    }, error = function(e) NA_real_)
  }

  results
}


#' Add null model Z-scores to a unified dataframe
#'
#' Batch compute Z-scores for all networks and merge with existing metrics.
#' This is designed to be called after network construction.
#'
#' @param unified_df Unified metrics dataframe
#' @param cfg Configuration list
#' @param network_dir Directory containing network RDS files
#' @param n_sim Number of simulations per network
#' @param null_model Null model type
#' @return Updated dataframe with Z-score columns
#' @export
add_null_model_zscores <- function(
    unified_df,
    cfg,
    network_dir = NULL,
    n_sim = 100,
    null_model = "erdos_renyi"
) {

  if (is.null(network_dir)) {
    network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  }

  log_message("Computing null model Z-scores...")
  log_message(sprintf("  Null model: %s, n_sim: %d", null_model, n_sim))

  # Metrics to compute Z-scores for
  z_metrics <- c("modularity", "transitivity", "mean_path_length",
                 "mean_local_clustering", "n_communities", "giant_comp_frac")

  # Initialize Z-score columns
  for (m in z_metrics) {
    unified_df[[paste0("z_", m)]] <- NA_real_
  }

  # Process each unique network
  unique_networks <- unified_df %>%
    dplyr::distinct(sample_id, timepoint, tissue)

  n_networks <- nrow(unique_networks)
  pb_interval <- max(1, floor(n_networks / 10))

  for (i in seq_len(n_networks)) {
    row <- unique_networks[i, ]

    # Build network filename
    net_file <- file.path(
      network_dir,
      sprintf("%s_tp%02d_%s_Network.rds", row$sample_id, row$timepoint, row$tissue)
    )

    if (!file.exists(net_file)) next

    # Load network and compute Z-scores
    network_obj <- tryCatch(readRDS(net_file), error = function(e) NULL)
    if (is.null(network_obj)) next

    # Build igraph from edges
    g <- tryCatch({
      igraph::graph_from_data_frame(network_obj$edges, directed = FALSE)
    }, error = function(e) NULL)

    if (is.null(g) || igraph::vcount(g) < 10) next

    # Compute Z-scores
    z_results <- calculate_comprehensive_null_zscores(
      g,
      n_sim = n_sim,
      null_model = null_model,
      metrics = z_metrics
    )

    if (z_results$status == "completed") {
      # Update matching rows
      mask <- unified_df$sample_id == row$sample_id &
              unified_df$timepoint == row$timepoint &
              unified_df$tissue == row$tissue

      for (m in z_metrics) {
        col_name <- paste0("z_", m)
        if (col_name %in% names(z_results$z_scores)) {
          unified_df[[col_name]][mask] <- z_results$z_scores[[col_name]]
        }
      }
    }

    # Progress
    if (i %% pb_interval == 0) {
      log_message(sprintf("    Processed %d/%d networks", i, n_networks))
    }
  }

  log_message("  Z-score computation complete")

  unified_df
}


# ==============================================================================
# 11. RESIDUALIZATION DIAGNOSTICS
# ==============================================================================

#' Generate diagnostic plots for size normalization
#'
#' Creates visualizations to demonstrate that residualization is working:
#' 1. Before/after correlation with size
#' 2. Linearity assessment (residual plots)
#' 3. Q-Q plots for normality
#' 4. Distribution comparison
#'
#' @param df Data frame with metrics and residualized versions
#' @param metrics Metrics to diagnose
#' @param output_dir Output directory for plots
#' @param cfg Configuration list (optional)
#' @return List of diagnostic results and figure paths
#' @export
generate_residualization_diagnostics <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "n_communities",
                "giant_comp_frac", "degree_entropy"),
    output_dir = NULL,
    cfg = NULL
) {

  log_message("Generating residualization diagnostics...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$summary_dir, "SizeNormalization")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(
    diagnostics = list(),
    figures = list(),
    summary = NULL
  )

  # Filter to available metrics
  available_metrics <- intersect(metrics, colnames(df))

  if (!"log_n_nodes" %in% colnames(df)) {
    if ("n_nodes" %in% colnames(df)) {
      df$log_n_nodes <- log10(df$n_nodes + 1)
    } else {
      log_warning("No size column available for diagnostics")
      return(results)
    }
  }

  # Compute diagnostics for each metric
  diagnostic_summary <- purrr::map_dfr(available_metrics, function(metric) {
    resid_col <- paste0(metric, "_resid")

    if (!resid_col %in% colnames(df)) {
      return(NULL)
    }

    # Correlations before/after
    cor_before <- cor(df[[metric]], df$log_n_nodes, use = "complete.obs")
    cor_after <- cor(df[[resid_col]], df$log_n_nodes, use = "complete.obs")

    # Fit linear model and get diagnostics
    model <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)
    model_summary <- summary(model)

    # Breusch-Pagan test for heteroscedasticity (if lmtest available)
    bp_p <- tryCatch({
      if (requireNamespace("lmtest", quietly = TRUE)) {
        lmtest::bptest(model)$p.value
      } else NA_real_
    }, error = function(e) NA_real_)

    # Shapiro-Wilk test on residuals (sample if too large)
    resids <- residuals(model)
    sw_p <- tryCatch({
      if (length(resids) > 5000) {
        resids <- sample(resids[!is.na(resids)], 5000)
      }
      shapiro.test(resids)$p.value
    }, error = function(e) NA_real_)

    tibble::tibble(
      metric = metric,
      r_before = cor_before,
      r_after = cor_after,
      r2_size = model_summary$r.squared,
      pct_variance_explained = model_summary$r.squared * 100,
      slope = coef(model)[2],
      slope_p = model_summary$coefficients[2, 4],
      bp_test_p = bp_p,
      sw_test_p = sw_p,
      linearity_ok = bp_p > 0.05 | is.na(bp_p),
      normality_ok = sw_p > 0.01 | is.na(sw_p),
      residualization_effective = abs(cor_after) < 0.1
    )
  })

  results$summary <- diagnostic_summary

  # Save diagnostic summary
  write.csv(diagnostic_summary,
            file.path(output_dir, "residualization_diagnostics.csv"),
            row.names = FALSE)

  # ===========================================================================
  # DIAGNOSTIC FIGURE 1: Before/After Correlation Panel
  # ===========================================================================

  tryCatch({
    # Prepare data for plotting
    plot_data <- purrr::map_dfr(available_metrics[1:min(6, length(available_metrics))], function(metric) {
      resid_col <- paste0(metric, "_resid")
      if (!resid_col %in% colnames(df)) return(NULL)

      df %>%
        dplyr::select(log_n_nodes, raw = !!rlang::sym(metric), resid = !!rlang::sym(resid_col)) %>%
        dplyr::mutate(metric = metric) %>%
        tidyr::pivot_longer(cols = c(raw, resid), names_to = "type", values_to = "value") %>%
        dplyr::mutate(type = factor(type, levels = c("raw", "resid"),
                                    labels = c("Original", "Residualized")))
    })

    if (nrow(plot_data) > 0) {
      # Clean metric labels for facet rows
      plot_data <- plot_data %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        )

      # Colorblind-safe: Vermillion for Original, Blue for Residualized
      type_colors <- c("Original" = "#D55E00", "Residualized" = "#0072B2")

      p_before_after <- ggplot2::ggplot(plot_data,
                                         ggplot2::aes(x = log_n_nodes, y = value, color = type)) +
        ggplot2::geom_point(alpha = 0.2, size = 0.6, show.legend = FALSE) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, linewidth = 0.7) +
        ggplot2::facet_grid(metric_label ~ type, scales = "free_y") +
        ggplot2::scale_color_manual(values = type_colors) +
        ggplot2::labs(
          x = expression(log[10](Number~of~Nodes)),
          y = "Metric Value"
        ) +
        theme_tcr() +
        ggplot2::theme(
          strip.text = ggplot2::element_text(size = 9),
          strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          legend.position = "none"
        )

      path <- file.path(output_dir, "residualization_before_after.pdf")
      save_plot(path, p_before_after, width = 8, height = 10)
      results$figures$before_after <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate before/after plot: %s", e$message))
  })

  # ===========================================================================
  # DIAGNOSTIC FIGURE 2: Residual vs Fitted (Linearity Check)
  # ===========================================================================

  tryCatch({
    resid_fitted_data <- purrr::map_dfr(available_metrics[1:min(6, length(available_metrics))], function(metric) {
      model <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)

      tibble::tibble(
        metric = metric,
        fitted = fitted(model),
        residuals = residuals(model)
      )
    })

    if (nrow(resid_fitted_data) > 0) {
      # Clean metric labels
      resid_fitted_data <- resid_fitted_data %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        )

      p_resid_fitted <- ggplot2::ggplot(resid_fitted_data,
                                         ggplot2::aes(x = fitted, y = residuals)) +
        ggplot2::geom_point(alpha = 0.2, size = 0.6, color = "grey50") +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
        ggplot2::geom_smooth(method = "loess", se = TRUE, color = "#0072B2", linewidth = 0.7) +
        ggplot2::facet_wrap(~ metric_label, scales = "free", ncol = 3) +
        ggplot2::labs(
          x = "Fitted Values",
          y = "Residuals"
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          strip.text = ggplot2::element_text(size = 9)
        )

      path <- file.path(output_dir, "residualization_linearity_check.pdf")
      save_plot(path, p_resid_fitted, width = 10, height = 7)
      results$figures$linearity <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate linearity plot: %s", e$message))
  })

  # ===========================================================================
  # DIAGNOSTIC FIGURE 3: Correlation Heatmap Summary
  # ===========================================================================

  tryCatch({
    if (!is.null(diagnostic_summary) && nrow(diagnostic_summary) > 0) {
      heatmap_data <- diagnostic_summary %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        ) %>%
        dplyr::select(metric_label, r_before, r_after) %>%
        tidyr::pivot_longer(cols = c(r_before, r_after),
                            names_to = "stage", values_to = "correlation") %>%
        dplyr::mutate(stage = factor(stage, levels = c("r_before", "r_after"),
                                     labels = c("Before", "After")))

      # Diverging gradient from config: Vermillion (negative) through white to Blue (positive)
      div_grad <- if (!is.null(cfg)) get_gradient("diverging", cfg) else
        c(low = "#D55E00", mid = "#F5F5F5", high = "#0072B2")

      # Text color for contrast
      heatmap_data <- heatmap_data %>%
        dplyr::mutate(text_color = ifelse(abs(correlation) > 0.5, "white", "grey20"))

      p_heatmap <- ggplot2::ggplot(heatmap_data,
                                    ggplot2::aes(x = stage, y = metric_label, fill = correlation)) +
        ggplot2::geom_tile(color = "white", linewidth = 1.5) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", correlation),
                                        color = text_color),
                          size = 4, fontface = "bold", show.legend = FALSE) +
        ggplot2::scale_color_identity() +
        ggplot2::scale_fill_gradient2(low = div_grad["low"], mid = div_grad["mid"],
                                       high = div_grad["high"],
                                       midpoint = 0, limits = c(-1, 1),
                                       name = "Correlation\nwith Size") +
        ggplot2::labs(
          x = "",
          y = ""
        ) +
        theme_tcr() +
        ggplot2::theme(
          axis.text.y = ggplot2::element_text(size = 10),
          panel.grid = ggplot2::element_blank(),
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          legend.position = "right"
        )

      path <- file.path(output_dir, "residualization_correlation_heatmap.pdf")
      save_plot(path, p_heatmap, width = 5, height = 6)
      results$figures$heatmap <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate heatmap: %s", e$message))
  })

  # ===========================================================================
  # DIAGNOSTIC FIGURE 4: Variance Explained Summary
  # ===========================================================================

  tryCatch({
    if (!is.null(diagnostic_summary) && nrow(diagnostic_summary) > 0) {
      # Clean metric labels
      diag_plot <- diagnostic_summary %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label),
          # Colorblind-safe: Vermillion for high size-dependence, Blue for low
          high_dependence = pct_variance_explained > 25
        )

      p_variance <- ggplot2::ggplot(diag_plot,
                                     ggplot2::aes(x = reorder(metric_label, pct_variance_explained),
                                                 y = pct_variance_explained,
                                                 fill = high_dependence)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::geom_hline(yintercept = c(10, 25, 50), linetype = "dashed",
                           color = "grey50", linewidth = 0.4) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#D55E00", "FALSE" = "#0072B2"),
                                    labels = c("TRUE" = "> 25%", "FALSE" = "\u2264 25%"),
                                    name = "Size Dependence") +
        ggplot2::labs(
          x = "",
          y = "% Variance Explained by log(N)"
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          legend.position = "bottom"
        )

      path <- file.path(output_dir, "residualization_variance_explained.pdf")
      save_plot(path, p_variance, width = 7, height = 5)
      results$figures$variance <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate variance plot: %s", e$message))
  })

  log_message("  Diagnostic generation complete")

  results
}


# ==============================================================================
# 12. CACHED NULL MODEL COMPUTATION WITH PARALLEL PROCESSING
# ==============================================================================

#' Compute null model Z-scores with caching and optional parallel processing
#'
#' This function improves on add_null_model_zscores by:
#' 1. Caching null model results per network to disk (avoids re-computation)
#' 2. Supporting parallel processing via future/furrr
#' 3. Providing progress tracking and resumability
#' 4. Adaptive handling of large networks (reduced metrics, subsampling)
#'
#' For large networks (> large_network_threshold):
#' - Uses subsampling to create representative smaller networks
#' - Skips expensive O(V^2) metrics like mean_path_length
#' - Uses fewer simulations for stability
#'
#' @param unified_df Unified metrics dataframe
#' @param cfg Configuration list
#' @param network_dir Directory containing network RDS files
#' @param cache_dir Directory to cache null model results
#' @param n_sim Number of simulations per network (default 30, sufficient for stable Z-scores)
#' @param null_model Null model type ("erdos_renyi" or "degree_preserving")
#' @param parallel Use parallel processing (requires future/furrr packages)
#' @param n_workers Number of parallel workers (defaults to availableCores() - 1)
#' @param large_network_threshold Networks above this use adaptive strategy (default 5000)
#' @param subsample_target_nodes Target node count when subsampling large networks (default 5000)
#' @param seed Random seed for reproducibility
#' @return Updated dataframe with Z-score columns
#' @export
add_null_model_zscores_cached <- function(
    unified_df,
    cfg,
    network_dir = NULL,
    cache_dir = NULL,
    n_sim = 30,
    null_model = "erdos_renyi",
    parallel = FALSE,
    n_workers = NULL,
    large_network_threshold = 5000,
    subsample_target_nodes = 5000,
    seed = 42
) {

  if (is.null(network_dir)) {
    network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  }

  if (is.null(cache_dir)) {
    cache_dir <- file.path(cfg$paths$processed_dir, "NullModelCache")
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  log_message("Computing null model Z-scores (with caching)...")
  log_message(sprintf("  Null model: %s, n_sim: %d", null_model, n_sim))
  log_message(sprintf("  Large network threshold: %d nodes", large_network_threshold))
  log_message(sprintf("  Subsample target for large networks: %d nodes", subsample_target_nodes))
  log_message(sprintf("  Cache directory: %s", cache_dir))

  # Full metrics for small/medium networks (includes expensive O(V^2) metrics)
  z_metrics_full <- c(
    # Community/modularity
    "modularity", "n_communities",
    # Clustering
    "transitivity", "mean_local_clustering",
    # Component structure
    "giant_comp_frac", "n_components",
    # Degree distribution
    "mean_degree", "degree_cv", "degree_entropy", "max_degree",
    # Density & assortativity
    "density", "assortativity",
    # K-core
    "max_kcore", "mean_kcore", "frac_in_max_core",
    # Path metrics (expensive)
    "mean_path_length", "diameter"
  )

  # Fast metrics for large networks (skip O(V^2) path metrics)
  z_metrics_fast <- c(
    # Community/modularity
    "modularity", "n_communities",
    # Clustering
    "transitivity", "mean_local_clustering",
    # Component structure
    "giant_comp_frac", "n_components",
    # Degree distribution
    "mean_degree", "degree_cv", "degree_entropy", "max_degree",
    # Density & assortativity
    "density", "assortativity",
    # K-core
    "max_kcore", "mean_kcore", "frac_in_max_core"
  )

  # Initialize all Z-score columns
  all_metrics <- unique(c(z_metrics_full, z_metrics_fast))

  # Initialize Z-score columns for all possible metrics
  for (m in all_metrics) {
    unified_df[[paste0("z_", m)]] <- NA_real_
    unified_df[[paste0("p_", m)]] <- NA_real_
  }

  # Get unique networks to process
  unique_networks <- unified_df %>%
    dplyr::distinct(sample_id, timepoint, tissue) %>%
    dplyr::mutate(
      net_file = sprintf("%s_tp%02d_%s_Network.rds", sample_id, timepoint, tissue),
      cache_file = sprintf("%s_tp%02d_%s_NullModel.rds", sample_id, timepoint, tissue)
    )

  n_networks <- nrow(unique_networks)
  log_message(sprintf("  Processing %d unique networks", n_networks))

  # Check which are already cached
  cached_count <- sum(file.exists(file.path(cache_dir, unique_networks$cache_file)))
  log_message(sprintf("  Already cached: %d/%d", cached_count, n_networks))

  # Set up parallel processing if requested
  if (parallel) {
    if (!requireNamespace("future", quietly = TRUE) ||
        !requireNamespace("furrr", quietly = TRUE)) {
      log_warning("Parallel processing requires 'future' and 'furrr' packages. Falling back to sequential.")
      parallel <- FALSE
    } else {
      if (is.null(n_workers)) {
        n_workers <- max(1, future::availableCores() - 1)
      }
      log_message(sprintf("  Using parallel processing with %d workers", n_workers))

      # Use multicore on macOS/Linux (better for M1/M2 Macs), multisession on Windows
      if (.Platform$OS.type == "unix") {
        # macOS (including M1/M2) and Linux - use forked processes
        future::plan(future::multicore, workers = n_workers)
        log_message("  Backend: multicore (forked processes - optimal for macOS/Apple Silicon)")
      } else {
        # Windows - use socket-based sessions
        future::plan(future::multisession, workers = n_workers)
        log_message("  Backend: multisession (socket-based)")
      }
    }
  }

  # Function to compute or load cached null model for single network
  compute_single_network <- function(row_idx, seed_base) {
    row <- unique_networks[row_idx, ]
    net_path <- file.path(network_dir, row$net_file)
    cache_path <- file.path(cache_dir, row$cache_file)

    # Check cache first
    if (file.exists(cache_path)) {
      return(tryCatch(readRDS(cache_path), error = function(e) NULL))
    }

    # Load network
    if (!file.exists(net_path)) return(NULL)

    network_obj <- tryCatch(readRDS(net_path), error = function(e) NULL)
    if (is.null(network_obj)) return(NULL)

    # Build igraph
    g <- tryCatch({
      igraph::graph_from_data_frame(network_obj$edges, directed = FALSE)
    }, error = function(e) NULL)

    if (is.null(g)) return(NULL)

    n_nodes_original <- igraph::vcount(g)

    # Skip if too small
    if (n_nodes_original < 10) {
      result <- list(
        status = "network_too_small",
        n_nodes = n_nodes_original,
        sample_id = row$sample_id,
        timepoint = row$timepoint,
        tissue = row$tissue
      )
      saveRDS(result, cache_path)
      return(result)
    }

    # Determine strategy based on network size
    is_large_network <- n_nodes_original > large_network_threshold

    if (is_large_network) {
      # ADAPTIVE STRATEGY FOR LARGE NETWORKS
      # 1. Subsample to create representative smaller network
      # 2. Use fast metrics only (skip mean_path_length)

      set.seed(seed_base + row_idx)

      # Subsample nodes (stratified by degree to preserve structure)
      degrees <- igraph::degree(g)
      n_sample <- min(subsample_target_nodes, n_nodes_original)

      # Stratified sampling: proportionally sample from degree bins
      degree_bins <- cut(degrees, breaks = quantile(degrees, probs = seq(0, 1, 0.2)),
                         include.lowest = TRUE, labels = FALSE)

      sampled_nodes <- unlist(lapply(1:5, function(bin) {
        bin_nodes <- which(degree_bins == bin)
        n_from_bin <- ceiling(n_sample * length(bin_nodes) / n_nodes_original)
        if (length(bin_nodes) > 0 && n_from_bin > 0) {
          sample(bin_nodes, min(n_from_bin, length(bin_nodes)))
        } else {
          integer(0)
        }
      }))

      # Ensure we have enough nodes
      if (length(sampled_nodes) < 100) {
        sampled_nodes <- sample(seq_len(n_nodes_original), min(n_sample, n_nodes_original))
      }

      # Create subgraph
      g_sub <- igraph::induced_subgraph(g, sampled_nodes)

      # Use fast metrics for large networks
      z_results <- calculate_comprehensive_null_zscores(
        g_sub,
        n_sim = n_sim,
        null_model = null_model,
        metrics = z_metrics_fast,
        seed = seed_base + row_idx
      )

      z_results$strategy <- "subsampled"
      z_results$n_nodes_subsampled <- igraph::vcount(g_sub)
      z_results$subsample_fraction <- igraph::vcount(g_sub) / n_nodes_original

    } else {
      # STANDARD STRATEGY FOR SMALL/MEDIUM NETWORKS
      # Use full metrics including mean_path_length

      z_results <- calculate_comprehensive_null_zscores(
        g,
        n_sim = n_sim,
        null_model = null_model,
        metrics = z_metrics_full,
        seed = seed_base + row_idx
      )

      z_results$strategy <- "full"
    }

    # Add metadata
    z_results$sample_id <- row$sample_id
    z_results$timepoint <- row$timepoint
    z_results$tissue <- row$tissue
    z_results$n_nodes <- n_nodes_original

    # Cache results
    saveRDS(z_results, cache_path)

    z_results
  }

  # Process networks (parallel or sequential)
  if (parallel) {
    # Use furrr for parallel processing with progress
    results_list <- furrr::future_map(
      seq_len(n_networks),
      function(i) compute_single_network(i, seed),
      .progress = TRUE,
      .options = furrr::furrr_options(seed = TRUE)
    )
  } else {
    # Sequential with progress
    results_list <- vector("list", n_networks)
    pb_interval <- max(1, floor(n_networks / 20))

    for (i in seq_len(n_networks)) {
      results_list[[i]] <- compute_single_network(i, seed)

      if (i %% pb_interval == 0) {
        log_message(sprintf("    Processed %d/%d networks (%.0f%%)",
                            i, n_networks, 100 * i / n_networks))
      }
    }
  }

  # Reset parallel plan if used
  if (parallel) {
    future::plan(future::sequential)
  }

  # Summarize processing
  statuses <- sapply(results_list, function(x) x$status %||% "error")
  strategies <- sapply(results_list, function(x) x$strategy %||% NA_character_)

  log_message(sprintf("  Status summary:"))
  log_message(sprintf("    Completed: %d", sum(statuses == "completed")))
  log_message(sprintf("      - Full metrics (small/medium networks): %d",
                      sum(statuses == "completed" & strategies == "full", na.rm = TRUE)))
  log_message(sprintf("      - Subsampled (large networks): %d",
                      sum(statuses == "completed" & strategies == "subsampled", na.rm = TRUE)))
  log_message(sprintf("    Too small (<10 nodes): %d", sum(statuses == "network_too_small")))
  log_message(sprintf("    Errors: %d", sum(statuses == "error" | is.na(statuses))))

  # Merge results back into unified_df
  for (result in results_list) {
    if (is.null(result) || result$status != "completed") next

    mask <- unified_df$sample_id == result$sample_id &
      unified_df$timepoint == result$timepoint &
      unified_df$tissue == result$tissue

    # Use all_metrics to cover both full and fast metric sets
    for (m in all_metrics) {
      z_col <- paste0("z_", m)
      p_col <- paste0("p_", m)

      if (z_col %in% names(result$z_scores)) {
        unified_df[[z_col]][mask] <- result$z_scores[[z_col]]
      }
      if (p_col %in% names(result$p_values)) {
        unified_df[[p_col]][mask] <- result$p_values[[p_col]]
      }
    }
  }

  log_message("  Z-score computation complete")

  unified_df
}


#' Clear null model cache
#'
#' Removes all cached null model results
#'
#' @param cfg Configuration list
#' @param cache_dir Directory containing cache (defaults to config setting)
#' @return Invisible NULL
#' @export
clear_null_model_cache <- function(cfg = NULL, cache_dir = NULL) {
  if (is.null(cache_dir) && !is.null(cfg)) {
    cache_dir <- file.path(cfg$paths$processed_dir, "NullModelCache")
  }

  if (!is.null(cache_dir) && dir.exists(cache_dir)) {
    files <- list.files(cache_dir, pattern = "_NullModel\\.rds$", full.names = TRUE)
    if (length(files) > 0) {
      file.remove(files)
      log_message(sprintf("Cleared %d cached null model files", length(files)))
    }
  }

  invisible(NULL)
}


#' Get null model cache status
#'
#' Reports on the current state of null model caching
#'
#' @param cfg Configuration list
#' @param cache_dir Directory containing cache
#' @return Data frame with cache status
#' @export
get_null_model_cache_status <- function(cfg = NULL, cache_dir = NULL) {
  if (is.null(cache_dir) && !is.null(cfg)) {
    cache_dir <- file.path(cfg$paths$processed_dir, "NullModelCache")
  }


  if (!dir.exists(cache_dir)) {
    return(tibble::tibble(
      n_cached = 0,
      total_size_mb = 0,
      statuses = list()
    ))
  }

  files <- list.files(cache_dir, pattern = "_NullModel\\.rds$", full.names = TRUE)

  if (length(files) == 0) {
    return(tibble::tibble(
      n_cached = 0,
      total_size_mb = 0,
      statuses = list()
    ))
  }

  # Summarize cached results
  statuses <- sapply(files, function(f) {
    tryCatch({
      res <- readRDS(f)
      res$status %||% "unknown"
    }, error = function(e) "corrupt")
  })

  tibble::tibble(
    n_cached = length(files),
    total_size_mb = sum(file.size(files)) / 1e6,
    status_completed = sum(statuses == "completed"),
    status_too_small = sum(statuses == "network_too_small"),
    status_too_large = sum(statuses == "network_too_large"),
    status_other = sum(!statuses %in% c("completed", "network_too_small", "network_too_large"))
  )
}


# ==============================================================================
# 13. COMPREHENSIVE RESIDUAL METRICS VISUALIZATION
# ==============================================================================

#' Generate comprehensive residual effectiveness visualization
#'
#' Creates a multi-panel figure showing all metrics being residualized
#' with before/after comparisons and effectiveness assessment
#'
#' @param df Data frame with raw and residualized metrics
#' @param output_dir Output directory for figures
#' @param metrics Vector of metric names (will look for both raw and _resid versions)
#' @param cfg Configuration list (optional)
#' @return List with figure paths and summary statistics
#' @export
visualize_all_residual_metrics <- function(
    df,
    output_dir = NULL,
    metrics = NULL,
    cfg = NULL
) {

  log_message("Generating comprehensive residual metrics visualization...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$summary_dir, "SizeNormalization")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Auto-detect metrics with residualized versions
  if (is.null(metrics)) {
    resid_cols <- grep("_resid$", colnames(df), value = TRUE)
    metrics <- gsub("_resid$", "", resid_cols)
  }

  # Filter to metrics that exist in both raw and residualized form
  available_metrics <- metrics[metrics %in% colnames(df) &
                                 paste0(metrics, "_resid") %in% colnames(df)]

  if (length(available_metrics) == 0) {
    log_warning("No residualized metrics found for visualization")
    return(list(figures = list(), summary = NULL))
  }

  log_message(sprintf("  Found %d metrics with residualized versions", length(available_metrics)))

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(df)) {
    if ("n_nodes" %in% colnames(df)) {
      df$log_n_nodes <- log10(df$n_nodes + 1)
    } else {
      log_warning("No size column available")
      return(list(figures = list(), summary = NULL))
    }
  }

  results <- list(figures = list(), summary = NULL)

  # ===========================================================================
  # SUMMARY STATISTICS
  # ===========================================================================

  summary_stats <- purrr::map_dfr(available_metrics, function(metric) {
    resid_col <- paste0(metric, "_resid")

    cor_before <- cor(df[[metric]], df$log_n_nodes, use = "complete.obs")
    cor_after <- cor(df[[resid_col]], df$log_n_nodes, use = "complete.obs")

    # Get the method used (stored as attribute)
    # Try attribute first, fall back to re-derivation from F-test
    method_used <- attr(df, paste0(metric, "_method"))
    if (is.null(method_used) || method_used == "unknown") {
      method_used <- determine_size_correction_method(df[[metric]], df$log_n_nodes)
    }

    # Linear model for baseline R2
    model_linear <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)
    r2_linear <- summary(model_linear)$r.squared

    # Also fit quadratic to assess non-linearity
    model_quad <- tryCatch({
      lm(as.formula(paste(metric, "~ log_n_nodes + I(log_n_nodes^2)")), data = df, na.action = na.exclude)
    }, error = function(e) NULL)
    r2_quad <- if (!is.null(model_quad)) summary(model_quad)$r.squared else NA_real_

    # Non-linearity indicator: how much better is quadratic vs linear?
    nonlinearity <- if (!is.na(r2_quad)) (r2_quad - r2_linear) / r2_linear * 100 else NA_real_

    tibble::tibble(
      metric = metric,
      method = method_used,
      r_raw = cor_before,
      r_residualized = cor_after,
      r2_linear = r2_linear,
      r2_quadratic = r2_quad,
      pct_nonlinearity = nonlinearity,  # % improvement from quadratic term
      pct_variance_size = r2_linear * 100,
      correction_effective = abs(cor_after) < 0.1,
      cor_reduction_pct = if (abs(cor_before) > 0.001)
        (1 - abs(cor_after) / abs(cor_before)) * 100 else NA_real_
    )
  })

  results$summary <- summary_stats

  write.csv(summary_stats,
            file.path(output_dir, "all_residual_metrics_summary.csv"),
            row.names = FALSE)

  # ===========================================================================
  # FIGURE 1: Correlation Reduction Bar Chart
  # ===========================================================================

  tryCatch({
    plot_data <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      ) %>%
      dplyr::select(metric_label, r_raw, r_residualized) %>%
      tidyr::pivot_longer(cols = c(r_raw, r_residualized),
                          names_to = "type", values_to = "correlation") %>%
      dplyr::mutate(
        type = factor(type, levels = c("r_raw", "r_residualized"),
                      labels = c("Original", "Residualized"))
      )

    # Colorblind-safe: Vermillion for Original, Blue for Residualized
    type_colors <- c("Original" = "#D55E00", "Residualized" = "#0072B2")

    # Order by absolute original correlation
    metric_order <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      ) %>%
      dplyr::arrange(abs(r_raw)) %>%
      dplyr::pull(metric_label)
    plot_data$metric_label <- factor(plot_data$metric_label, levels = metric_order)

    p_correlation_bars <- ggplot2::ggplot(plot_data,
                                           ggplot2::aes(x = metric_label, y = correlation, fill = type)) +
      ggplot2::geom_bar(stat = "identity", position = "dodge", width = 0.7) +
      ggplot2::geom_hline(yintercept = c(-0.1, 0.1), linetype = "dashed", color = "grey50",
                          linewidth = 0.4) +
      ggplot2::scale_fill_manual(values = type_colors, name = "") +
      ggplot2::coord_flip() +
      ggplot2::labs(
        x = "",
        y = expression(Correlation~with~log[10](n[nodes]))
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "residual_correlation_comparison.pdf")
    save_plot(path, p_correlation_bars, width = 8, height = max(5, 0.35 * length(available_metrics)))
    results$figures$correlation_bars <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate correlation bar chart: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 2: Scatter Plot Grid (Before/After for All Metrics)
  # ===========================================================================

  tryCatch({
    # Prepare long-format data for all metrics
    scatter_data <- purrr::map_dfr(available_metrics, function(metric) {
      resid_col <- paste0(metric, "_resid")

      df %>%
        dplyr::select(log_n_nodes, raw = !!rlang::sym(metric), residualized = !!rlang::sym(resid_col)) %>%
        dplyr::mutate(metric = metric) %>%
        tidyr::pivot_longer(cols = c(raw, residualized),
                            names_to = "type", values_to = "value") %>%
        dplyr::mutate(type = factor(type, levels = c("raw", "residualized"),
                                    labels = c("Original", "Residualized")))
    })

    # Clean metric labels for facet strips
    scatter_data <- scatter_data %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      )

    # Calculate optimal number of rows/columns
    n_metrics <- length(available_metrics)
    n_cols <- min(4, n_metrics)
    n_rows <- ceiling(n_metrics / n_cols)

    # Colorblind-friendly palette from Wong (2011):
    # Vermillion for original (size-confounded), Blue for residualized (corrected)
    type_colors <- c("Original" = "#D55E00", "Residualized" = "#0072B2")

    # Use GAM smoother to show actual non-linear fit for Original,
    # and linear for Residualized (which should be flat)
    p_scatter_grid <- ggplot2::ggplot(scatter_data,
                                       ggplot2::aes(x = log_n_nodes, y = value, color = type)) +
      ggplot2::geom_point(alpha = 0.15, size = 0.5) +
      ggplot2::geom_smooth(data = dplyr::filter(scatter_data, type == "Original"),
                           method = "gam", formula = y ~ s(x, bs = "cs"),
                           se = FALSE, linewidth = 0.9) +
      ggplot2::geom_smooth(data = dplyr::filter(scatter_data, type == "Residualized"),
                           method = "lm", se = FALSE, linewidth = 0.9) +
      ggplot2::facet_wrap(~ metric_label, scales = "free_y", ncol = n_cols) +
      ggplot2::scale_color_manual(values = type_colors, name = "") +
      ggplot2::labs(
        x = expression(log[10](Number~of~Nodes)),
        y = "Metric Value"
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = 8)
      )

    path <- file.path(output_dir, "residual_scatter_grid.pdf")
    save_plot(path, p_scatter_grid, width = 12, height = max(8, n_rows * 2.5))
    results$figures$scatter_grid <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate scatter grid: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 3: Effectiveness Summary Heatmap
  # ===========================================================================

  tryCatch({
    heatmap_data <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      ) %>%
      dplyr::select(metric_label, pct_variance_size, cor_reduction_pct, correction_effective) %>%
      dplyr::mutate(
        effectiveness_score = dplyr::case_when(
          correction_effective & pct_variance_size > 25 ~ "Effective (needed)",
          correction_effective & pct_variance_size <= 25 ~ "Effective (minor effect)",
          !correction_effective & pct_variance_size > 25 ~ "Needs attention",
          TRUE ~ "Low impact"
        ),
        metric_label = factor(metric_label,
                              levels = metric_label[order(pct_variance_size, decreasing = TRUE)])
      )

    # Colorblind-safe Wong (2011) palette for categories
    p_effectiveness <- ggplot2::ggplot(heatmap_data,
                                        ggplot2::aes(x = 1, y = metric_label, fill = effectiveness_score)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.8) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct_variance_size)),
                          size = 3.2, fontface = "bold") +
      ggplot2::scale_fill_manual(
        values = c(
          "Effective (needed)" = "#009E73",       # Bluish green
          "Effective (minor effect)" = "#56B4E9",  # Sky blue
          "Needs attention" = "#D55E00",            # Vermillion
          "Low impact" = "#D5D8DC"                  # Grey
        ),
        name = "Correction Status"
      ) +
      ggplot2::labs(
        x = "",
        y = ""
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "residual_effectiveness_heatmap.pdf")
    save_plot(path, p_effectiveness, width = 5, height = max(5, 0.3 * length(available_metrics)))
    results$figures$effectiveness <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate effectiveness heatmap: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 4: Variance Explained by Size (Detailed)
  # ===========================================================================

  tryCatch({
    variance_data <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label),
        metric_label = factor(metric_label, levels = metric_label[order(pct_variance_size)]),
        fill_color = dplyr::case_when(
          pct_variance_size > 50 ~ "Critical (>50%)",
          pct_variance_size > 25 ~ "High (25-50%)",
          pct_variance_size > 10 ~ "Moderate (10-25%)",
          TRUE ~ "Low (<10%)"
        ),
        fill_color = factor(fill_color,
                             levels = c("Low (<10%)", "Moderate (10-25%)",
                                        "High (25-50%)", "Critical (>50%)"))
      )

    # Colorblind-safe Wong (2011) 4-level performance gradient
    p_variance <- ggplot2::ggplot(variance_data,
                                   ggplot2::aes(x = metric_label, y = pct_variance_size,
                                               fill = fill_color)) +
      ggplot2::geom_bar(stat = "identity", width = 0.7) +
      ggplot2::geom_hline(yintercept = c(10, 25, 50), linetype = "dashed",
                          color = "grey50", linewidth = 0.4) +
      ggplot2::scale_fill_manual(
        values = c(
          "Low (<10%)" = "#0072B2",       # Blue
          "Moderate (10-25%)" = "#E69F00", # Orange
          "High (25-50%)" = "#D55E00",     # Vermillion
          "Critical (>50%)" = "#CC79A7"    # Reddish purple
        ),
        name = "Size Dependence"
      ) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        x = "",
        y = expression("% Variance Explained by"~log(n[nodes]))
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "variance_explained_by_size.pdf")
    save_plot(path, p_variance, width = 8, height = max(5, 0.35 * length(available_metrics)))
    results$figures$variance <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate variance plot: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 5: Schematic — Linear vs GAM Residualization (Panel C)
  # ===========================================================================

  tryCatch({
    has_mgcv <- requireNamespace("mgcv", quietly = TRUE)
    has_cowplot <- requireNamespace("cowplot", quietly = TRUE)

    if (has_mgcv && has_cowplot) {
      set.seed(42)
      n_toy <- 150
      x_toy <- runif(n_toy, 1.5, 4.5)

      # --- Linear case: metric increases linearly with size ---
      y_linear <- 2.5 + 1.2 * x_toy + rnorm(n_toy, 0, 0.8)
      lm_fit <- lm(y_linear ~ x_toy)
      resid_linear <- residuals(lm_fit)
      r2_lin <- summary(lm_fit)$r.squared

      # --- Curvilinear case: non-monotonic relationship ---
      y_curvi <- 8.0 - 3.0 * x_toy + 0.6 * x_toy^2 + rnorm(n_toy, 0, 0.4)
      gam_fit <- mgcv::gam(y_curvi ~ s(x_toy, k = 5))
      resid_gam <- residuals(gam_fit)
      r2_gam <- summary(gam_fit)$r.sq

      toy_df <- data.frame(
        x = rep(x_toy, 4),
        y = c(y_linear, y_curvi, resid_linear, resid_gam),
        panel = factor(rep(c("linear_raw", "gam_raw", "linear_resid", "gam_resid"),
                           each = n_toy),
                       levels = c("linear_raw", "gam_raw", "linear_resid", "gam_resid"))
      )

      # Shared point aesthetics
      pt_color <- "grey50"
      pt_alpha <- 0.35
      pt_size <- 1.2
      line_lw <- 1.1

      # --- Top-left: Linear raw + fit ---
      p_lin_raw <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "linear_raw"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#D55E00",
                              linewidth = line_lw) +
        ggplot2::annotate("text", x = 1.7, y = max(y_linear) - 0.3,
                          label = paste0("R\u00B2 = ", sprintf("%.2f", r2_lin)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = NULL, y = "Metric Value") +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(5, 5, 2, 5)
        )

      # --- Top-right: Curvilinear raw + GAM fit ---
      # Predict GAM smooth for overlay
      x_pred <- seq(min(x_toy), max(x_toy), length.out = 200)
      gam_pred <- predict(gam_fit, newdata = data.frame(x_toy = x_pred))

      p_gam_raw <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "gam_raw"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_line(data = data.frame(x = x_pred, y = gam_pred),
                           ggplot2::aes(x = x, y = y),
                           color = "#0072B2", linewidth = line_lw) +
        ggplot2::annotate("text", x = 1.7, y = max(y_curvi) - 0.2,
                          label = paste0("R\u00B2 = ", sprintf("%.2f", r2_gam)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = NULL, y = NULL) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(5, 5, 2, 5)
        )

      # --- Bottom-left: Linear residuals ---
      r_resid_lin <- cor(resid_linear, x_toy)
      p_lin_resid <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "linear_resid"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey60",
                             linewidth = 0.5) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#D55E00",
                              linewidth = 0.8, linetype = "solid") +
        ggplot2::annotate("text", x = 1.7, y = max(resid_linear) - 0.2,
                          label = paste0("r \u2248 ", sprintf("%.3f", r_resid_lin)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = expression(log[10](n[nodes])), y = "Residual") +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(2, 5, 5, 5)
        )

      # --- Bottom-right: GAM residuals ---
      r_resid_gam <- cor(resid_gam, x_toy)
      p_gam_resid <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "gam_resid"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey60",
                             linewidth = 0.5) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#0072B2",
                              linewidth = 0.8, linetype = "solid") +
        ggplot2::annotate("text", x = 1.7, y = max(resid_gam) - 0.1,
                          label = paste0("r \u2248 ", sprintf("%.3f", r_resid_gam)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = expression(log[10](n[nodes])), y = NULL) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(2, 5, 5, 5)
        )

      # Assemble 2x2 grid with column labels
      p_schematic <- cowplot::plot_grid(
        cowplot::plot_grid(
          NULL, NULL,
          ncol = 2,
          labels = c("Linear Correction", "GAM Correction"),
          label_size = 10, label_fontface = "bold",
          label_x = 0.05, label_y = 0.9
        ),
        cowplot::plot_grid(p_lin_raw, p_gam_raw, ncol = 2, align = "h", axis = "tb"),
        cowplot::plot_grid(p_lin_resid, p_gam_resid, ncol = 2, align = "h", axis = "tb"),
        ncol = 1,
        rel_heights = c(0.08, 1, 1)
      )

      path <- file.path(output_dir, "size_correction_schematic.pdf")
      save_plot(path, p_schematic, width = 5, height = 4)
      results$figures$schematic <- path
    } else {
      log_warning("  Skipping schematic: requires 'mgcv' and 'cowplot' packages")
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate schematic: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 6: Method Summary — Direction, Method, and Magnitude (Panel D)
  # ===========================================================================

  tryCatch({
    method_summary <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label),
        # Determine direction for clarity
        direction = ifelse(r_raw > 0, "Positive", "Negative"),
        # Standardize method labels (attribute stores lowercase, helper uppercase)
        method_display = dplyr::case_when(
          toupper(method) == "GAM" ~ "GAM",
          toupper(method) == "LINEAR" ~ "Linear",
          TRUE ~ "Unknown"
        ),
        method_display = factor(method_display, levels = c("Linear", "GAM", "Unknown"))
      ) %>%
      dplyr::arrange(abs(r_raw)) %>%
      dplyr::mutate(
        metric_label = factor(metric_label, levels = metric_label)
      )

    # Colorblind palette: Blue for Linear, Vermillion for GAM
    method_colors <- c("Linear" = "#0072B2", "GAM" = "#D55E00", "Unknown" = "#999999")

    p_method_summary <- ggplot2::ggplot(
      method_summary,
      ggplot2::aes(x = metric_label, y = r_raw, fill = method_display)
    ) +
      ggplot2::geom_bar(stat = "identity", width = 0.7) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.5, color = "grey30") +
      ggplot2::scale_fill_manual(values = method_colors, name = "Correction Method",
                                  drop = FALSE) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        x = "",
        y = expression(Pearson~italic(r)~with~log[10](n[nodes]))
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "size_correction_method_summary.pdf")
    save_plot(path, p_method_summary, width = 5,
              height = max(5, 0.3 * nrow(method_summary)))
    results$figures$method_summary <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate method summary: %s", e$message))
  })

  log_message("  Residual visualization complete")
  log_message(sprintf("  Generated %d figures in: %s", length(results$figures), output_dir))

  results
}

