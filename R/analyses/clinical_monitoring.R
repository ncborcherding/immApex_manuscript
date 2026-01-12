# ==============================================================================
# CLINICAL MONITORING ANALYSES FOR TCR NETWORK-BASED TRANSPLANT MONITORING
# ==============================================================================
#
# This module implements clinically-oriented analyses for:
# 1. Trajectory-based early warning system
# 2. Pre-transplant risk stratification
# 3. Tissue-specific divergence analysis
# 4. DRTC network dynamics scoring
# 5. Personalized monitoring thresholds
#
# KEY ML SAFEGUARDS:
# - Events Per Variable (EPV) rule limits features to prevent overfitting
# - Elastic net regularization (more appropriate than RF for small n)
# - Cross-validation predictions used for AUC (not training predictions)
# - Brier score reported for calibration assessment
# - Calibration plots generated
#
# ==============================================================================

# ==============================================================================
# DEPENDENCIES
# ==============================================================================

# Note: All utilities loaded from R/core/utils.R via main.R

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Calculate trajectory slope for a patient's metric over time
#' @param df Dataframe with timepoint and metric columns
#' @param metric_col Name of the metric column
#' @return Slope coefficient or NA if insufficient data
calculate_trajectory_slope <- function(df, metric_col) {
  if (nrow(df) < 2 || all(is.na(df[[metric_col]]))) {
    return(NA_real_)
  }

  tryCatch({
    model <- lm(as.formula(paste(metric_col, "~ timepoint")), data = df)
    coef(model)[2]  # Return slope
  }, error = function(e) NA_real_)
}


# ==============================================================================
# 1. TRAJECTORY-BASED EARLY WARNING SYSTEM
# ==============================================================================

#' Calculate patient-specific trajectory features for early warning
#' @param unified_df Unified dataframe with network metrics
#' @param cfg Configuration list
#' @return Dataframe with trajectory features per patient-tissue
calculate_trajectory_features <- function(unified_df, cfg) {

  log_message("Calculating trajectory-based features...")

  # Define metrics to analyze
  trajectory_metrics <- c(
    "modularity", "density", "mean_degree", "global_clust_coef",
    "CD8_DRTC_fraction", "CD4_DRTC_fraction", "giant_comp_frac"
  )
  available_metrics <- intersect(trajectory_metrics, colnames(unified_df))

  if (length(available_metrics) == 0) {
    warning("No trajectory metrics available")
    return(NULL)
  }

  # Calculate per-patient, per-tissue trajectories
  trajectory_base <- unified_df %>%
    dplyr::filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::filter(dplyr::n() >= 2) %>%  # Need at least 2 timepoints
    dplyr::arrange(timepoint) %>%
    dplyr::summarise(
      n_timepoints = dplyr::n(),
      first_timepoint = min(timepoint),
      last_timepoint = max(timepoint),
      status_3mo = dplyr::first(status_3mo),
      .groups = "drop"
    )

  # Calculate slopes separately for each metric
  slope_results <- list()
  for (metric in available_metrics) {
    metric_slopes <- unified_df %>%
      dplyr::filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
      dplyr::group_by(sample_id, tissue) %>%
      dplyr::filter(dplyr::n() >= 2) %>%
      dplyr::arrange(timepoint) %>%
      dplyr::summarise(
        !!paste0(metric, "_slope") := calculate_trajectory_slope(
          dplyr::pick(timepoint, dplyr::all_of(metric)), metric
        ),
        !!paste0(metric, "_early_mean") := mean(.data[[metric]][timepoint <= 3], na.rm = TRUE),
        !!paste0(metric, "_late_mean") := mean(.data[[metric]][timepoint > 3], na.rm = TRUE),
        !!paste0(metric, "_change") := {
          first_val <- dplyr::first(.data[[metric]])
          last_val <- dplyr::last(.data[[metric]])
          if (!is.na(first_val) && first_val != 0) {
            (last_val - first_val) / first_val * 100
          } else {
            NA_real_
          }
        },
        .groups = "drop"
      )
    slope_results[[metric]] <- metric_slopes
  }

  # Join all slope results to the base trajectory data
  trajectory_df <- trajectory_base
  for (metric in available_metrics) {
    trajectory_df <- trajectory_df %>%
      dplyr::left_join(slope_results[[metric]], by = c("sample_id", "tissue"))
  }

  # Add trajectory classification
  trajectory_df <- trajectory_df %>%
    dplyr::mutate(
      # Flag concerning trajectories
      modularity_declining = ifelse(!is.na(modularity_slope) & modularity_slope < -0.01, TRUE, FALSE),
      drtc_expanding = ifelse(
        !is.na(CD8_DRTC_fraction_slope) & CD8_DRTC_fraction_slope > 0.005,
        TRUE, FALSE
      ),
      # Composite risk trajectory score
      trajectory_risk_score = rowSums(cbind(
        modularity_declining * 1,
        drtc_expanding * 2,
        ifelse(!is.na(density_slope) & density_slope > 0.01, 1, 0),
        ifelse(!is.na(mean_degree_slope) & mean_degree_slope > 0.5, 1, 0)
      ), na.rm = TRUE)
    )

  log_message(sprintf("Calculated trajectories for %d patient-tissue combinations",
                      nrow(trajectory_df)))

  return(trajectory_df)
}


#' Build early warning model based on trajectory features
#' @param trajectory_df Trajectory features dataframe
#' @param unified_df Original unified dataframe for additional features
#' @return List with model and performance metrics
build_early_warning_model <- function(trajectory_df, unified_df) {

  log_message("Building early warning model...")

  if (is.null(trajectory_df) || nrow(trajectory_df) < 20) {
    warning("Insufficient data for early warning model")
    return(NULL)
  }

  # Prepare modeling data
  model_df <- trajectory_df %>%
    dplyr::filter(!is.na(status_3mo)) %>%
    dplyr::mutate(
      is_reject = factor(
        ifelse(status_3mo == "Reject", "Reject", "NotReject"),
        levels = c("NotReject", "Reject")
      )
    )

  # Select trajectory features for modeling
  feature_cols <- grep("_slope$|_change$|trajectory_risk", colnames(model_df), value = TRUE)
  feature_cols <- feature_cols[sapply(model_df[, feature_cols], function(x) sum(!is.na(x)) > 10)]

  if (length(feature_cols) < 2) {
    warning("Insufficient valid features for modeling")
    return(NULL)
  }

  # Remove NAs for modeling
  model_data <- model_df %>%
    dplyr::select(sample_id, tissue, is_reject, dplyr::all_of(feature_cols)) %>%
    tidyr::drop_na()

  n_samples <- nrow(model_data)
  n_reject <- sum(model_data$is_reject == "Reject")
  n_notreject <- n_samples - n_reject

  if (n_samples < 15) {
    warning("Insufficient complete cases for modeling")
    return(NULL)
  }

  # ==========================================================================
  # LIMIT FEATURES BASED ON EPV
  # ==========================================================================
  min_events <- min(n_reject, n_notreject)
  max_features_epv <- max(2, floor(min_events / 5))

  log_message(sprintf("  Samples: %d (%d Reject, %d NotReject)", n_samples, n_reject, n_notreject))

  if (length(feature_cols) > max_features_epv) {
    log_message(sprintf("  Limiting features from %d to %d (EPV rule)",
                        length(feature_cols), max_features_epv))

    # Select by univariate association
    univar_p <- sapply(feature_cols, function(feat) {
      tryCatch({
        wilcox.test(model_data[[feat]] ~ model_data$is_reject)$p.value
      }, error = function(e) 1)
    })
    feature_cols <- names(sort(univar_p))[1:max_features_epv]
  }

  # Train with proper CV
  set.seed(42)

  # Use repeated CV with patient-level grouping
  unique_patients <- unique(model_data$sample_id)
  n_patients <- length(unique_patients)

  if (n_patients >= 10) {
    # Group k-fold by patient
    cv_folds <- caret::groupKFold(model_data$sample_id, k = min(n_patients, 10))
    train_control <- caret::trainControl(
      method = "cv",
      index = cv_folds,
      classProbs = TRUE,
      summaryFunction = caret::twoClassSummary,
      savePredictions = "final"
    )
  } else {
    # Repeated CV for small samples
    train_control <- caret::trainControl(
      method = "repeatedcv",
      number = 5,
      repeats = 20,
      classProbs = TRUE,
      summaryFunction = caret::twoClassSummary,
      savePredictions = "final"
    )
  }

  # Use regularized model
  model <- tryCatch({
    caret::train(
      x = as.matrix(model_data[, feature_cols]),
      y = model_data$is_reject,
      method = "glmnet",
      trControl = train_control,
      metric = "ROC",
      tuneGrid = expand.grid(
        alpha = c(0.5, 1),
        lambda = 10^seq(-3, 0, length.out = 10)
      ),
      family = "binomial"
    )
  }, error = function(e) {
    log_message(sprintf("  glmnet failed: %s, trying glm", e$message))
    tryCatch({
      caret::train(
        x = model_data[, feature_cols],
        y = model_data$is_reject,
        method = "glm",
        family = "binomial",
        trControl = train_control,
        metric = "ROC"
      )
    }, error = function(e2) NULL)
  })

  if (is.null(model)) {
    warning("Model fitting failed")
    return(NULL)
  }

  # ==========================================================================
  # CRITICAL: Use CV predictions for honest performance estimate
  # ==========================================================================
  cv_preds <- model$pred

  # Filter to best hyperparameters if glmnet
  if ("alpha" %in% colnames(cv_preds)) {
    cv_preds <- cv_preds %>%
      dplyr::filter(alpha == model$bestTune$alpha,
                    lambda == model$bestTune$lambda)
  }

  roc_obj <- tryCatch({
    pROC::roc(response = cv_preds$obs, predictor = cv_preds$Reject,
              levels = c("NotReject", "Reject"), direction = "<")
  }, error = function(e) NULL)

  if (is.null(roc_obj)) {
    warning("Could not compute ROC")
    return(NULL)
  }

  # Brier score for calibration
  brier_score <- mean((cv_preds$Reject - as.numeric(cv_preds$obs == "Reject"))^2)

  results <- list(
    model = model,
    roc = roc_obj,
    auc = pROC::auc(roc_obj),
    ci = pROC::ci.auc(roc_obj),
    features_used = feature_cols,
    n_samples = n_samples,
    n_reject = n_reject,
    n_notreject = n_notreject,
    brier_score = brier_score,
    cv_predictions = cv_preds,
    model_data = model_data,
    epv = min_events / length(feature_cols),
    warnings = list(
      low_epv = min_events / length(feature_cols) < 10,
      small_sample = n_samples < 50
    )
  )

  log_message(sprintf("Early warning model CV-AUC: %.3f (95%% CI: %.3f - %.3f)",
                      results$auc, results$ci[1], results$ci[3]))
  log_message(sprintf("  Brier score: %.3f, EPV: %.1f", brier_score, results$epv))

  if (results$warnings$low_epv) {
    log_message("  WARNING: Low EPV - results may be optimistic")
  }

  return(results)
}


# ==============================================================================
# 2. PRE-TRANSPLANT RISK STRATIFICATION
# ==============================================================================

#' Build pre-transplant risk stratification model
#' @param unified_df Unified dataframe
#' @param cfg Configuration list
#' @return List with risk model and stratification results
build_pretransplant_risk_model <- function(unified_df, cfg) {

  log_message("Building pre-transplant risk stratification model...")

  # Filter to pre-transplant (timepoint 0) PBMC samples
  pretx_df <- unified_df %>%
    dplyr::filter(
      timepoint == 0,
      tissue == "PBMC",
      !is.na(status_3mo),
      !is.na(sample_id)
    )

  if (nrow(pretx_df) < 15) {
    warning("Insufficient pre-transplant samples for risk model")
    return(NULL)
  }

  log_message(sprintf("Pre-transplant samples: %d", nrow(pretx_df)))

  # Select features available at pre-transplant
  # PREFER size-normalized features to avoid confounding
  candidate_features <- c(
    # Size-normalized versions first
    "modularity_resid", "density_resid", "mean_degree_resid", "global_clust_coef_resid",
    # Then raw versions as fallback
    "modularity", "density", "mean_degree", "global_clust_coef",
    "CD8_DRTC_fraction", "CD4_DRTC_fraction",
    "giant_comp_frac", "n_communities",
    "hla_mismatch_num", "degree_entropy", "mean_local_clust"
    # NOTE: Removed n_nodes - shouldn't be a predictor, it's a confounder
  )

  available_features <- intersect(candidate_features, colnames(pretx_df))

  # Remove features with >30% NA
  na_rates <- sapply(pretx_df[, available_features], function(x) mean(is.na(x)))
  valid_features <- names(na_rates)[na_rates < 0.3]

  if (length(valid_features) < 3) {
    warning("Insufficient valid features for pre-transplant model")
    return(NULL)
  }

  # Prepare modeling data
  model_df <- pretx_df %>%
    dplyr::mutate(
      is_reject = factor(
        ifelse(status_3mo == "Reject", "Reject", "NotReject"),
        levels = c("NotReject", "Reject")
      )
    ) %>%
    dplyr::select(sample_id, is_reject, status_3mo, dplyr::all_of(valid_features)) %>%
    tidyr::drop_na()

  n_samples <- nrow(model_df)
  n_reject <- sum(model_df$is_reject == "Reject")
  n_notreject <- n_samples - n_reject

  if (n_samples < 10) {
    warning("Insufficient complete cases for pre-transplant model")
    return(NULL)
  }

  # ==========================================================================
  # CRITICAL: Limit features to prevent overfitting
  # Rule of thumb: EPV (events per variable) should be >= 10
  # With small samples, even 5 EPV is optimistic
  # ==========================================================================

  min_events <- min(n_reject, n_notreject)
  max_features_epv <- max(2, floor(min_events / 5))  # Conservative EPV of 5

  log_message(sprintf("  Sample breakdown: %d Reject, %d NotReject", n_reject, n_notreject))
  log_message(sprintf("  Max features by EPV rule (min_events/5): %d", max_features_epv))

  if (length(valid_features) > max_features_epv) {
    log_message(sprintf("  Reducing features from %d to %d to prevent overfitting",
                        length(valid_features), max_features_epv))

    # Use univariate selection with proper correction
    univar_results <- purrr::map_dfr(valid_features, function(feat) {
      test <- tryCatch({
        wilcox.test(model_df[[feat]] ~ model_df$is_reject)
      }, error = function(e) NULL)

      tibble::tibble(
        feature = feat,
        p_value = if (!is.null(test)) test$p.value else 1,
        effect_size = tryCatch({
          # Cliff's delta as effect size
          x <- model_df[[feat]][model_df$is_reject == "Reject"]
          y <- model_df[[feat]][model_df$is_reject == "NotReject"]
          mean(outer(x, y, ">")) - mean(outer(x, y, "<"))
        }, error = function(e) 0)
      )
    })

    # Select top features by effect size (more stable than p-value with small n)
    univar_results <- univar_results %>%
      dplyr::mutate(abs_effect = abs(effect_size)) %>%
      dplyr::arrange(dplyr::desc(abs_effect))

    valid_features <- head(univar_results$feature, max_features_epv)
    log_message(sprintf("  Selected features: %s", paste(valid_features, collapse = ", ")))
  }

  # ==========================================================================
  # USE REGULARIZED LOGISTIC REGRESSION INSTEAD OF RF
  # More appropriate for small samples, provides interpretable coefficients
  # ==========================================================================

  set.seed(42)

  # Use repeated 5-fold CV instead of LOOCV (more stable variance estimates)
  train_control <- caret::trainControl(
    method = "repeatedcv",
    number = 5,
    repeats = 20,  # Repeat to get stable estimates
    classProbs = TRUE,
    summaryFunction = caret::twoClassSummary,
    savePredictions = "final"
  )

  # Fit elastic net (more robust than RF for small n)
  glmnet_model <- tryCatch({
    caret::train(
      x = as.matrix(model_df[, valid_features]),
      y = model_df$is_reject,
      method = "glmnet",
      trControl = train_control,
      metric = "ROC",
      tuneGrid = expand.grid(
        alpha = c(0.5, 0.75, 1),  # Favor lasso/elastic net for sparsity
        lambda = 10^seq(-3, 0, length.out = 15)
      ),
      family = "binomial"
    )
  }, error = function(e) {
    log_message(sprintf("  Elastic net failed: %s, trying simple logistic", e$message))
    NULL
  })

  # Fallback to simple logistic if glmnet fails
  if (is.null(glmnet_model) && length(valid_features) <= 3) {
    glmnet_model <- tryCatch({
      caret::train(
        x = model_df[, valid_features],
        y = model_df$is_reject,
        method = "glm",
        family = "binomial",
        trControl = train_control,
        metric = "ROC"
      )
    }, error = function(e) NULL)
  }

  if (is.null(glmnet_model)) {
    warning("Model fitting failed")
    return(NULL)
  }

  # ==========================================================================
  # CRITICAL: Use CV predictions for ROC, NOT training predictions
  # This gives honest out-of-sample performance estimate
  # ==========================================================================

  cv_preds <- glmnet_model$pred

  # For glmnet, filter to best hyperparameters
  if ("alpha" %in% colnames(cv_preds)) {
    cv_preds <- cv_preds %>%
      dplyr::filter(alpha == glmnet_model$bestTune$alpha,
                    lambda == glmnet_model$bestTune$lambda)
  }

  # Calculate ROC from CV predictions (honest estimate)
  roc_obj <- tryCatch({
    pROC::roc(response = cv_preds$obs, predictor = cv_preds$Reject,
              levels = c("NotReject", "Reject"), direction = "<")
  }, error = function(e) NULL)

  if (is.null(roc_obj)) {
    warning("Could not compute ROC")
    return(NULL)
  }

  # Get final predictions for risk scores (these ARE on training data, clearly labeled)
  final_predictions <- predict(glmnet_model, newdata = model_df[, valid_features], type = "prob")
  model_df$risk_score <- final_predictions$Reject

  # Create risk categories using CV-derived thresholds
  # Use Youden's J statistic from ROC to find optimal threshold
  optimal_threshold <- pROC::coords(roc_obj, "best", ret = "threshold",
                                     best.method = "youden")$threshold
  if (is.na(optimal_threshold)) optimal_threshold <- 0.5

  model_df <- model_df %>%
    dplyr::mutate(
      risk_category = dplyr::case_when(
        risk_score < optimal_threshold * 0.5 ~ "Low",
        risk_score < optimal_threshold ~ "Medium",
        TRUE ~ "High"
      ),
      risk_category = factor(risk_category, levels = c("Low", "Medium", "High"))
    )

  # Variable importance from coefficients
  if ("glmnet" %in% class(glmnet_model$finalModel)) {
    coefs <- coef(glmnet_model$finalModel, s = glmnet_model$bestTune$lambda)
    coef_df <- data.frame(
      feature = rownames(coefs)[-1],  # Remove intercept
      coefficient = as.vector(coefs)[-1],
      Overall = abs(as.vector(coefs)[-1])
    ) %>%
      dplyr::filter(coefficient != 0) %>%
      dplyr::arrange(dplyr::desc(Overall))
    var_imp <- coef_df
  } else {
    var_imp <- caret::varImp(glmnet_model)$importance
    var_imp$feature <- rownames(var_imp)
    if (!"Overall" %in% colnames(var_imp)) {
      var_imp$Overall <- rowMeans(var_imp[, sapply(var_imp, is.numeric), drop = FALSE], na.rm = TRUE)
    }
    var_imp <- var_imp %>% dplyr::arrange(dplyr::desc(Overall))
  }

  # ==========================================================================
  # CALIBRATION ASSESSMENT
  # ==========================================================================

  calibration_data <- cv_preds %>%
    dplyr::mutate(
      prob_bin = cut(Reject, breaks = seq(0, 1, by = 0.2), include.lowest = TRUE),
      actual = as.numeric(obs == "Reject")
    ) %>%
    dplyr::group_by(prob_bin) %>%
    dplyr::summarise(
      mean_predicted = mean(Reject, na.rm = TRUE),
      mean_actual = mean(actual, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    )

  # Brier score (calibration metric)
  brier_score <- mean((cv_preds$Reject - as.numeric(cv_preds$obs == "Reject"))^2)

  results <- list(
    model = glmnet_model,
    roc = roc_obj,
    auc = pROC::auc(roc_obj),
    ci = pROC::ci.auc(roc_obj),
    features_used = valid_features,
    importance = var_imp,
    risk_scores = model_df %>% dplyr::select(sample_id, status_3mo, risk_score, risk_category),
    n_samples = n_samples,
    n_reject = n_reject,
    n_notreject = n_notreject,
    optimal_threshold = optimal_threshold,
    calibration = calibration_data,
    brier_score = brier_score,
    cv_predictions = cv_preds,
    # Flag potential issues
    warnings = list(
      low_epv = min_events / length(valid_features) < 10,
      small_sample = n_samples < 50,
      class_imbalance = min(n_reject, n_notreject) / n_samples < 0.3
    )
  )

  # Cross-tabulation of risk categories vs outcomes
  results$risk_table <- table(model_df$risk_category, model_df$status_3mo)

  # Report with appropriate caveats
  log_message(sprintf("Pre-transplant risk model CV-AUC: %.3f (95%% CI: %.3f - %.3f)",
                      results$auc, results$ci[1], results$ci[3]))
  log_message(sprintf("  Brier score: %.3f (lower is better, 0.25 = random)", brier_score))
  log_message(sprintf("  EPV: %.1f (recommend >= 10)", min_events / length(valid_features)))

  if (results$warnings$low_epv) {
    log_message("  WARNING: Low events-per-variable ratio - interpret with caution")
  }
  if (results$warnings$small_sample) {
    log_message("  WARNING: Small sample size - external validation needed")
  }

  return(results)
}


# ==============================================================================
# 3. TISSUE-SPECIFIC DIVERGENCE ANALYSIS
# ==============================================================================

#' Analyze PBMC-Kidney divergence patterns over time
#' @param unified_df Unified dataframe
#' @param overlap_results Results from tissue overlap analysis
#' @param cfg Configuration list
#' @return Dataframe with divergence metrics and analysis results
analyze_tissue_divergence <- function(unified_df, overlap_results, cfg) {

  log_message("Analyzing tissue-specific divergence patterns...")

  if (is.null(overlap_results) || nrow(overlap_results) == 0) {
    warning("No overlap results available for divergence analysis")
    return(NULL)
  }

  # Calculate baseline (pre-transplant) overlap for each patient
  baseline_overlap <- overlap_results %>%
    dplyr::filter(timepoint == 0) %>%
    dplyr::select(sample_id,
                  baseline_jaccard = jaccard_similarity,
                  baseline_kidney_unique = frac_kidney_unique)

  # Calculate divergence from baseline at each timepoint
  divergence_df <- overlap_results %>%
    dplyr::left_join(baseline_overlap, by = "sample_id") %>%
    dplyr::mutate(
      # Divergence metrics
      jaccard_divergence = baseline_jaccard - jaccard_similarity,
      kidney_unique_change = frac_kidney_unique - baseline_kidney_unique,
      # Normalized divergence (relative to baseline)
      relative_divergence = ifelse(
        baseline_jaccard > 0,
        (baseline_jaccard - jaccard_similarity) / baseline_jaccard * 100,
        NA_real_
      )
    )

  # Flag concerning divergence patterns
  divergence_df <- divergence_df %>%
    dplyr::mutate(
      # High kidney-specific burden (not reflected in PBMC)
      kidney_enriched = frac_kidney_unique > 0.5,
      # Rapid divergence from baseline
      rapid_divergence = relative_divergence > 25,
      # Composite divergence flag
      divergence_concern = kidney_enriched | rapid_divergence
    )

  # Statistical tests for divergence by outcome
  if ("status_3mo" %in% colnames(divergence_df)) {

    divergence_tests <- list()

    for (metric in c("jaccard_divergence", "kidney_unique_change", "relative_divergence")) {
      if (metric %in% colnames(divergence_df)) {
        test <- tryCatch({
          kruskal.test(
            as.formula(paste(metric, "~ status_3mo")),
            data = divergence_df
          )
        }, error = function(e) NULL)

        divergence_tests[[metric]] <- test
      }
    }

    # Logistic regression: divergence predicting rejection
    divergence_model <- tryCatch({
      glm(
        I(status_3mo == "Reject") ~ jaccard_divergence + frac_kidney_unique + timepoint,
        data = divergence_df,
        family = binomial
      )
    }, error = function(e) NULL)

  } else {
    divergence_tests <- NULL
    divergence_model <- NULL
  }

  # Summary statistics
  divergence_summary <- divergence_df %>%
    dplyr::group_by(status_3mo, timepoint) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
      mean_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
      mean_divergence = mean(relative_divergence, na.rm = TRUE),
      pct_divergence_concern = mean(divergence_concern, na.rm = TRUE) * 100,
      .groups = "drop"
    )

  log_message(sprintf("Divergence analysis complete: %d observations", nrow(divergence_df)))

  return(list(
    divergence_data = divergence_df,
    summary = divergence_summary,
    tests = divergence_tests,
    model = divergence_model
  ))
}


# ==============================================================================
# 4. DRTC NETWORK DYNAMICS SCORING
# ==============================================================================

#' Calculate DRTC-specific network dynamics scores
#' @param unified_df Unified dataframe with DRTC metrics
#' @param node_metrics Optional node-level metrics for detailed analysis
#' @param cfg Configuration list
#' @return Dataframe with DRTC dynamics scores
calculate_drtc_dynamics <- function(unified_df, node_metrics = NULL, cfg) {

  log_message("Calculating DRTC network dynamics...")

  # Check for required DRTC columns
  drtc_cols <- grep("DRTC", colnames(unified_df), value = TRUE)

  if (length(drtc_cols) == 0) {
    warning("No DRTC columns found in data")
    return(NULL)
  }

  # Calculate DRTC dynamics per patient-tissue
  drtc_dynamics <- unified_df %>%
    dplyr::filter(!is.na(sample_id), !is.na(tissue)) %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::arrange(timepoint) %>%
    dplyr::mutate(
      # CD8 DRTC dynamics
      CD8_DRTC_prev = dplyr::lag(CD8_DRTC_fraction),
      CD8_DRTC_change = CD8_DRTC_fraction - CD8_DRTC_prev,
      CD8_expanding = CD8_DRTC_change > 0,

      # CD4 DRTC dynamics
      CD4_DRTC_prev = dplyr::lag(CD4_DRTC_fraction),
      CD4_DRTC_change = CD4_DRTC_fraction - CD4_DRTC_prev,
      CD4_expanding = CD4_DRTC_change > 0,

      # Total DRTC dynamics
      total_DRTC_fraction = CD8_DRTC_fraction + CD4_DRTC_fraction,
      total_DRTC_prev = dplyr::lag(total_DRTC_fraction),
      total_DRTC_change = total_DRTC_fraction - total_DRTC_prev
    ) %>%
    dplyr::ungroup()

  # Calculate cumulative DRTC expansion score
  drtc_summary <- drtc_dynamics %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::summarise(
      # Expansion metrics
      n_timepoints = dplyr::n(),
      n_cd8_expansions = sum(CD8_expanding, na.rm = TRUE),
      n_cd4_expansions = sum(CD4_expanding, na.rm = TRUE),
      total_cd8_change = sum(CD8_DRTC_change, na.rm = TRUE),
      total_cd4_change = sum(CD4_DRTC_change, na.rm = TRUE),

      # Peak DRTC levels
      max_cd8_drtc = max(CD8_DRTC_fraction, na.rm = TRUE),
      max_cd4_drtc = max(CD4_DRTC_fraction, na.rm = TRUE),
      max_total_drtc = max(total_DRTC_fraction, na.rm = TRUE),

      # Final values
      final_cd8_drtc = dplyr::last(CD8_DRTC_fraction),
      final_cd4_drtc = dplyr::last(CD4_DRTC_fraction),

      # Status
      status_3mo = dplyr::first(status_3mo),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      # DRTC dynamics risk score (0-10 scale)
      drtc_dynamics_score = pmin(10,
        (n_cd8_expansions * 1.5) +
        (n_cd4_expansions * 1.0) +
        (max_total_drtc * 5) +
        ifelse(total_cd8_change > 0.05, 2, 0) +
        ifelse(total_cd4_change > 0.05, 1, 0)
      ),
      # Risk category based on score
      drtc_risk_category = dplyr::case_when(
        drtc_dynamics_score < 3 ~ "Low",
        drtc_dynamics_score < 6 ~ "Medium",
        TRUE ~ "High"
      ),
      drtc_risk_category = factor(drtc_risk_category, levels = c("Low", "Medium", "High"))
    )

  # Statistical association with outcome
  if ("status_3mo" %in% colnames(drtc_summary) &&
      sum(!is.na(drtc_summary$status_3mo)) >= 10) {

    drtc_outcome_test <- tryCatch({
      kruskal.test(drtc_dynamics_score ~ status_3mo, data = drtc_summary)
    }, error = function(e) NULL)

    # Logistic model
    drtc_model <- tryCatch({
      glm(
        I(status_3mo == "Reject") ~ drtc_dynamics_score + tissue,
        data = drtc_summary,
        family = binomial
      )
    }, error = function(e) NULL)

  } else {
    drtc_outcome_test <- NULL
    drtc_model <- NULL
  }

  log_message(sprintf("DRTC dynamics calculated for %d patient-tissue combinations",
                      nrow(drtc_summary)))

  return(list(
    dynamics_data = drtc_dynamics,
    summary = drtc_summary,
    outcome_test = drtc_outcome_test,
    model = drtc_model
  ))
}


# ==============================================================================
# 5. PERSONALIZED MONITORING THRESHOLDS
# ==============================================================================

#' Calculate personalized reference ranges based on early stable period
#' @param unified_df Unified dataframe
#' @param reference_timepoints Timepoints to use for reference (default: 0 and 3 months)
#' @param cfg Configuration list
#' @return Dataframe with personalized thresholds and deviation flags
calculate_personalized_thresholds <- function(
    unified_df,
    reference_timepoints = c(0, 3),
    cfg
) {

  log_message("Calculating personalized monitoring thresholds...")

  # Metrics to monitor
  monitor_metrics <- c(
    "modularity", "density", "mean_degree", "global_clust_coef",
    "CD8_DRTC_fraction", "CD4_DRTC_fraction", "giant_comp_frac"
  )
  available_metrics <- intersect(monitor_metrics, colnames(unified_df))

  if (length(available_metrics) == 0) {
    warning("No metrics available for personalized thresholds")
    return(NULL)
  }

  # Calculate personal reference values from early timepoints
  personal_reference <- unified_df %>%
    dplyr::filter(timepoint %in% reference_timepoints) %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::summarise(
      n_reference = dplyr::n(),
      dplyr::across(
        dplyr::all_of(available_metrics),
        list(
          ref_mean = ~mean(., na.rm = TRUE),
          ref_sd = ~sd(., na.rm = TRUE),
          ref_min = ~min(., na.rm = TRUE),
          ref_max = ~max(., na.rm = TRUE)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )

  # Join reference values to all observations
  monitored_df <- unified_df %>%
    dplyr::left_join(personal_reference, by = c("sample_id", "tissue"))

  # Calculate deviations from personal reference
  for (metric in available_metrics) {
    mean_col <- paste0(metric, "_ref_mean")
    sd_col <- paste0(metric, "_ref_sd")

    if (mean_col %in% colnames(monitored_df) && sd_col %in% colnames(monitored_df)) {
      # Z-score relative to personal baseline
      monitored_df[[paste0(metric, "_zscore")]] <-
        (monitored_df[[metric]] - monitored_df[[mean_col]]) /
        pmax(monitored_df[[sd_col]], 0.001)  # Avoid division by zero

      # Flag significant deviations (>2 SD from personal mean)
      monitored_df[[paste0(metric, "_alert")]] <-
        abs(monitored_df[[paste0(metric, "_zscore")]]) > 2
    }
  }

  # Create composite alert score
  alert_cols <- grep("_alert$", colnames(monitored_df), value = TRUE)
  if (length(alert_cols) > 0) {
    monitored_df$n_alerts <- rowSums(monitored_df[, alert_cols], na.rm = TRUE)
    monitored_df$any_alert <- monitored_df$n_alerts > 0
  }

  # Summary statistics
  alert_summary <- monitored_df %>%
    dplyr::filter(!timepoint %in% reference_timepoints) %>%  # Exclude reference period
    dplyr::group_by(status_3mo) %>%
    dplyr::summarise(
      n_observations = dplyr::n(),
      pct_any_alert = mean(any_alert, na.rm = TRUE) * 100,
      mean_n_alerts = mean(n_alerts, na.rm = TRUE),
      dplyr::across(
        dplyr::all_of(paste0(available_metrics, "_alert")),
        ~mean(., na.rm = TRUE) * 100,
        .names = "{.col}_pct"
      ),
      .groups = "drop"
    )

  log_message(sprintf("Personalized thresholds calculated for %d observations",
                      nrow(monitored_df)))

  return(list(
    monitored_data = monitored_df,
    reference_values = personal_reference,
    alert_summary = alert_summary,
    metrics_monitored = available_metrics
  ))
}


# ==============================================================================
# MASTER CLINICAL MONITORING FUNCTION
# ==============================================================================

#' Run all clinical monitoring analyses
#' @param unified_df Unified dataframe with network metrics
#' @param overlap_results Results from tissue overlap analysis (optional)
#' @param cfg Configuration list
#' @return List with all clinical monitoring results
run_clinical_monitoring <- function(
    unified_df,
    overlap_results = NULL,
    cfg
) {

  log_message("===============================================================")
  log_message("CLINICAL MONITORING ANALYSIS")
  log_message("===============================================================")

  results <- list()

  # Create output directories - separate summaries from visualizations
  output_dir <- file.path(cfg$paths$summary_dir, "ClinicalMonitoring")
  viz_dir <- file.path(cfg$paths$viz_dir, "ClinicalMonitoring")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(viz_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Trajectory Analysis
  log_message("[1/5] Trajectory-based early warning...")
  results$trajectories <- calculate_trajectory_features(unified_df, cfg)
  if (!is.null(results$trajectories)) {
    results$early_warning_model <- build_early_warning_model(results$trajectories, unified_df)
  }

  # 2. Pre-transplant Risk Stratification
  log_message("[2/5] Pre-transplant risk stratification...")
  results$pretx_risk <- build_pretransplant_risk_model(unified_df, cfg)

  # 3. Tissue Divergence Analysis
  log_message("[3/5] Tissue divergence analysis...")
  if (!is.null(overlap_results)) {
    results$tissue_divergence <- analyze_tissue_divergence(unified_df, overlap_results, cfg)
  } else {
    log_message("  Skipped: No overlap results provided")
  }

  # 4. DRTC Dynamics
  log_message("[4/5] DRTC network dynamics...")
  results$drtc_dynamics <- calculate_drtc_dynamics(unified_df, NULL, cfg)

  # 5. Personalized Thresholds
  log_message("[5/5] Personalized monitoring thresholds...")
  results$personalized <- calculate_personalized_thresholds(unified_df, c(0, 3), cfg)

  # Save results
  log_message("Saving clinical monitoring results...")

  saveRDS(results, file.path(output_dir, "clinical_monitoring_results.rds"))

  # Save key tables as CSV
  if (!is.null(results$trajectories)) {
    readr::write_csv(results$trajectories, file.path(output_dir, "trajectory_features.csv"))
  }

  if (!is.null(results$pretx_risk$risk_scores)) {
    readr::write_csv(results$pretx_risk$risk_scores, file.path(output_dir, "pretx_risk_scores.csv"))
  }

  if (!is.null(results$drtc_dynamics$summary)) {
    readr::write_csv(results$drtc_dynamics$summary, file.path(output_dir, "drtc_dynamics_summary.csv"))
  }

  if (!is.null(results$personalized$alert_summary)) {
    readr::write_csv(results$personalized$alert_summary, file.path(output_dir, "alert_summary.csv"))
  }

  # Generate summary report
  generate_clinical_monitoring_report(results, output_dir)

  log_message("===============================================================")
  log_message("CLINICAL MONITORING ANALYSIS COMPLETE")
  log_message(sprintf("Output directory: %s", output_dir))
  log_message("===============================================================")

  return(results)
}


#' Generate clinical monitoring summary report
#' @param results Results from run_clinical_monitoring
#' @param output_dir Output directory
generate_clinical_monitoring_report <- function(results, output_dir) {

  sink(file.path(output_dir, "clinical_monitoring_report.txt"))

  cat("===============================================================\n")
  cat("CLINICAL MONITORING ANALYSIS REPORT\n")
  cat(sprintf("Generated: %s\n", Sys.time()))
  cat("===============================================================\n\n")

  cat("ML SAFEGUARDS APPLIED:\n")
  cat("- EPV rule to limit features\n")
  cat("- Elastic net regularization\n")
  cat("- CV predictions for AUC (not training predictions)\n")
  cat("- Brier score for calibration assessment\n\n")

  # 1. Trajectory Analysis
  cat("1. TRAJECTORY-BASED EARLY WARNING\n")
  cat("---------------------------------\n")
  if (!is.null(results$trajectories)) {
    cat(sprintf("  Patient-tissue combinations analyzed: %d\n", nrow(results$trajectories)))

    if (!is.null(results$early_warning_model)) {
      cat(sprintf("  Early warning model CV-AUC: %.3f (95%% CI: %.3f - %.3f)\n",
                  results$early_warning_model$auc,
                  results$early_warning_model$ci[1],
                  results$early_warning_model$ci[3]))
      cat(sprintf("  Brier score: %.3f\n", results$early_warning_model$brier_score))
      cat(sprintf("  EPV: %.1f\n", results$early_warning_model$epv))
      cat(sprintf("  Features used: %s\n",
                  paste(results$early_warning_model$features_used, collapse = ", ")))
    }
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 2. Pre-transplant Risk
  cat("2. PRE-TRANSPLANT RISK STRATIFICATION\n")
  cat("-------------------------------------\n")
  if (!is.null(results$pretx_risk)) {
    cat(sprintf("  Samples: %d (%d Reject, %d NotReject)\n",
                results$pretx_risk$n_samples,
                results$pretx_risk$n_reject,
                results$pretx_risk$n_notreject))
    cat(sprintf("  Model CV-AUC: %.3f (95%% CI: %.3f - %.3f)\n",
                results$pretx_risk$auc,
                results$pretx_risk$ci[1],
                results$pretx_risk$ci[3]))
    cat(sprintf("  Brier score: %.3f\n", results$pretx_risk$brier_score))
    cat("\n  Top 5 features:\n")
    top5 <- head(results$pretx_risk$importance, 5)
    for (i in 1:nrow(top5)) {
      cat(sprintf("    %d. %s (%.2f)\n", i, top5$feature[i], top5$Overall[i]))
    }
    cat("\n  Risk category distribution:\n")
    print(results$pretx_risk$risk_table)
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 3. Tissue Divergence
  cat("3. TISSUE DIVERGENCE ANALYSIS\n")
  cat("-----------------------------\n")
  if (!is.null(results$tissue_divergence)) {
    cat("  Summary by outcome:\n")
    print(results$tissue_divergence$summary)
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 4. DRTC Dynamics
  cat("4. DRTC NETWORK DYNAMICS\n")
  cat("------------------------\n")
  if (!is.null(results$drtc_dynamics)) {
    cat(sprintf("  Patient-tissue combinations: %d\n", nrow(results$drtc_dynamics$summary)))

    if (!is.null(results$drtc_dynamics$outcome_test)) {
      cat(sprintf("  DRTC dynamics vs outcome p-value: %.4f\n",
                  results$drtc_dynamics$outcome_test$p.value))
    }

    cat("\n  DRTC risk category distribution:\n")
    print(table(results$drtc_dynamics$summary$drtc_risk_category,
                results$drtc_dynamics$summary$status_3mo))
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 5. Personalized Thresholds
  cat("5. PERSONALIZED MONITORING THRESHOLDS\n")
  cat("-------------------------------------\n")
  if (!is.null(results$personalized)) {
    cat(sprintf("  Metrics monitored: %s\n",
                paste(results$personalized$metrics_monitored, collapse = ", ")))
    cat("\n  Alert summary by outcome:\n")
    print(results$personalized$alert_summary)
  } else {
    cat("  Not available\n")
  }

  cat("\n===============================================================\n")

  sink()
}
