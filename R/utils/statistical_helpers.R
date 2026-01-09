# ==============================================================================
# STATISTICAL HELPER FUNCTIONS
# ==============================================================================
#
# Statistical analysis utilities for TCR network analysis
#
# ==============================================================================

#' Extract p-values from various test result formats
#' @param test_list List of test results
#' @param comparison_name Name of the comparison for labeling
#' @return Tibble with comparison, feature, term, and p_value columns
extract_p_values <- function(test_list, comparison_name) {

  # Check if test_list is valid
  if(is.null(test_list) || length(test_list) == 0) {
    warning(sprintf("Empty test list for comparison: %s", comparison_name))
    return(tibble::tibble(
      comparison = character(),
      feature = character(),
      term = character(),
      p_value = numeric()
    ))
  }

  # Extract p-values from each feature's test results
  all_pvals <- purrr::map_dfr(names(test_list), function(feat) {

    test <- test_list[[feat]]
    if(is.null(test)) {
      return(NULL)
    }

    result <- NULL

    # Handle ANOVA format
    if("anova" %in% names(test)) {
      tryCatch({
        anova_df <- as.data.frame(test$anova)

        if(nrow(anova_df) > 0 && "Pr(>F)" %in% colnames(anova_df)) {
          result <- tibble::tibble(
            comparison = comparison_name,
            feature = feat,
            term = rownames(anova_df),
            p_value = anova_df$`Pr(>F)`
          )
        }
      }, error = function(e) {
        warning(sprintf("Failed to extract ANOVA for %s in %s: %s",
                        feat, comparison_name, e$message))
      })
    }
    # Handle temporal model format
    else if("linear_time" %in% names(test)) {
      tryCatch({
        linear_anova <- as.data.frame(test$linear_time$anova)
        if(nrow(linear_anova) > 0 && "Pr(>F)" %in% colnames(linear_anova)) {
          result <- tibble::tibble(
            comparison = comparison_name,
            feature = feat,
            term = rownames(linear_anova),
            p_value = linear_anova$`Pr(>F)`,
            model_type = "linear"
          )
        }

        if("nonlinear_time" %in% names(test)) {
          nonlinear_anova <- as.data.frame(test$nonlinear_time$anova)
          if(nrow(nonlinear_anova) > 0 && "Pr(>F)" %in% colnames(nonlinear_anova)) {
            nonlinear_result <- tibble::tibble(
              comparison = comparison_name,
              feature = feat,
              term = rownames(nonlinear_anova),
              p_value = nonlinear_anova$`Pr(>F)`,
              model_type = "nonlinear"
            )
            if(!is.null(result)) {
              result <- dplyr::bind_rows(result, nonlinear_result)
            } else {
              result <- nonlinear_result
            }
          }
        }
      }, error = function(e) {
        warning(sprintf("Failed to extract temporal results for %s: %s",
                        feat, e$message))
      })
    }
    # Handle categorical/continuous format
    else if("categorical" %in% names(test) || "continuous" %in% names(test)) {
      tryCatch({
        if("continuous" %in% names(test)) {
          cont_anova <- as.data.frame(test$continuous$anova)
          if(nrow(cont_anova) > 0 && "Pr(>F)" %in% colnames(cont_anova)) {
            result <- tibble::tibble(
              comparison = comparison_name,
              feature = feat,
              term = rownames(cont_anova),
              p_value = cont_anova$`Pr(>F)`,
              model_type = "continuous"
            )
          }
        }
        if("categorical" %in% names(test)) {
          cat_anova <- as.data.frame(test$categorical$anova)
          if(nrow(cat_anova) > 0 && "Pr(>F)" %in% colnames(cat_anova)) {
            categorical_result <- tibble::tibble(
              comparison = comparison_name,
              feature = feat,
              term = rownames(cat_anova),
              p_value = cat_anova$`Pr(>F)`,
              model_type = "categorical"
            )
            if(!is.null(result)) {
              result <- dplyr::bind_rows(result, categorical_result)
            } else {
              result <- categorical_result
            }
          }
        }
      }, error = function(e) {
        warning(sprintf("Failed to extract categorical/continuous for %s: %s",
                        feat, e$message))
      })
    }

    result
  })

  # Filter out NA p-values
  if(nrow(all_pvals) > 0) {
    all_pvals <- all_pvals %>%
      dplyr::filter(!is.na(p_value))
  }

  return(all_pvals)
}

#' Safely run mixed-effects model with error handling
#' @param formula Model formula
#' @param data Data frame
#' @param REML Use REML estimation
#' @return Model object or NULL on failure
safe_lmer <- function(formula, data, REML = TRUE) {
  tryCatch({
    lme4::lmer(formula, data = data, REML = REML,
               control = lme4::lmerControl(optimizer = "bobyqa"))
  }, error = function(e) {
    warning(sprintf("lmer failed: %s", e$message))
    NULL
  })
}

#' Safely run ANOVA on model
#' @param model Model object
#' @param type Type of ANOVA (1, 2, or 3)
#' @return ANOVA table or NULL
safe_anova <- function(model, type = 2) {
  if(is.null(model)) return(NULL)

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
#' @param specs Variable specification (e.g., "status_3mo")
#' @param ... Additional arguments to emmeans
#' @return emmeans object or NULL
safe_emmeans <- function(model, specs, ...) {
  if(is.null(model)) return(NULL)

  tryCatch({
    emmeans::emmeans(model, specs = specs, ...)
  }, error = function(e) {
    warning(sprintf("emmeans failed: %s", e$message))
    NULL
  })
}

#' Calculate effect size (Cohen's d) between two groups
#' @param x Numeric vector for group 1
#' @param y Numeric vector for group 2
#' @return Cohen's d value
cohens_d <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  nx <- length(x)
  ny <- length(y)

  if(nx < 2 || ny < 2) return(NA_real_)

  mx <- mean(x)
  my <- mean(y)
  sx <- sd(x)
  sy <- sd(y)

  # Pooled standard deviation
  sp <- sqrt(((nx - 1) * sx^2 + (ny - 1) * sy^2) / (nx + ny - 2))

  if(sp == 0) return(NA_real_)

  (mx - my) / sp
}

#' Run multiple comparison correction
#' @param p_values Vector of p-values
#' @param method Correction method (default: "BH")
#' @return Vector of adjusted p-values
adjust_p_values <- function(p_values, method = "BH") {
  p.adjust(p_values, method = method)
}

#' Calculate confidence interval for a proportion
#' @param successes Number of successes
#' @param total Total number of trials
#' @param conf_level Confidence level (default: 0.95)
#' @return List with lower and upper bounds
proportion_ci <- function(successes, total, conf_level = 0.95) {
  if(total == 0) return(list(lower = NA, upper = NA))

  result <- binom.test(successes, total, conf.level = conf_level)
  list(
    lower = result$conf.int[1],
    upper = result$conf.int[2]
  )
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
  if(!is.null(seed)) set.seed(seed)

  data <- data[!is.na(data)]
  if(length(data) == 0) return(list(estimate = NA, lower = NA, upper = NA))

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

#' Perform permutation test for group difference
#' @param x Values for group 1
#' @param y Values for group 2
#' @param n_perm Number of permutations
#' @param stat_fn Statistic function (default: difference in means)
#' @param seed Random seed
#' @return List with observed statistic and p-value
permutation_test <- function(x, y, n_perm = 1000,
                              stat_fn = function(a, b) mean(a) - mean(b),
                              seed = NULL) {
  if(!is.null(seed)) set.seed(seed)

  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  if(length(x) < 2 || length(y) < 2) {
    return(list(statistic = NA, p_value = NA))
  }

  observed <- stat_fn(x, y)
  combined <- c(x, y)
  nx <- length(x)

  perm_stats <- replicate(n_perm, {
    perm <- sample(combined)
    stat_fn(perm[1:nx], perm[(nx + 1):length(perm)])
  })

  p_value <- mean(abs(perm_stats) >= abs(observed))

  list(
    statistic = observed,
    p_value = p_value
  )
}

#' Calculate Jaccard similarity between two sets
#' @param set1 Character vector
#' @param set2 Character vector
#' @return Jaccard similarity coefficient
jaccard_similarity <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  union_size <- length(union(set1, set2))

  if(union_size == 0) return(NA_real_)
  intersection / union_size
}

#' Calculate Sorensen-Dice coefficient between two sets
#' @param set1 Character vector
#' @param set2 Character vector
#' @return Sorensen-Dice coefficient
sorensen_dice <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  total <- length(set1) + length(set2)

  if(total == 0) return(NA_real_)
  2 * intersection / total
}

#' Run Wilcoxon test with effect size
#' @param x Values for group 1
#' @param y Values for group 2
#' @param paired Whether test is paired
#' @return List with test results and effect size
wilcox_with_effect <- function(x, y, paired = FALSE) {
  test_result <- wilcox.test(x, y, paired = paired, exact = FALSE)

  # Calculate rank-biserial correlation as effect size
  nx <- length(x)
  ny <- length(y)
  U <- test_result$statistic
  r <- 1 - (2 * U) / (nx * ny)

  list(
    statistic = test_result$statistic,
    p_value = test_result$p.value,
    effect_size = r,
    effect_interpretation = dplyr::case_when(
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
