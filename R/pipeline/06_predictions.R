# ==============================================================================
# PIPELINE STEP 06: PREDICTIVE MODELING
# ==============================================================================
#
# This module handles:
# - Feature selection with EPV (Events Per Variable) constraints
# - Elastic net regularization for small n prediction
# - Leave-one-patient-out cross-validation
# - ROC analysis and calibration assessment
# - Feature importance ranking
#
# Depends on: R/core/utils.R, caret, glmnet, pROC
# Inputs: unified_graph_metrics.rds
# Outputs: Model objects, ROC curves, feature importance
#
# ==============================================================================

# ==============================================================================
# MAIN PREDICTION FUNCTION
# ==============================================================================

#' Run predictive modeling with ML safeguards
#'
#' Builds prediction models using elastic net with EPV-based
#' feature selection and cross-validation.
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @return List with model results, predictions, and diagnostics
#' @export
run_predictions <- function(cfg, unified_df) {
  log_message("STEP 06: PREDICTIVE MODELING")
  log_message("═══════════════════════════════════════════════════════")

  # Create output directory
  output_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Prepare modeling data
  log_message("[1/4] Preparing data for modeling...")
  model_data <- prepare_model_data(cfg, unified_df)

  if (is.null(model_data) || nrow(model_data) < 20) {
    log_warning("Insufficient data for predictive modeling")
    return(list(error = "Insufficient data"))
  }

  # Feature selection with EPV constraint
  log_message("[2/4] Selecting features (EPV constraint)...")
  features <- select_features_epv(model_data, cfg)

  if (length(features) < 2) {
    log_warning("Too few features available for modeling")
    return(list(error = "Insufficient features"))
  }

  log_message(sprintf("  Selected %d features: %s",
                      length(features), paste(features, collapse = ", ")))

  # Train model with cross-validation
  log_message("[3/4] Training elastic net model with LOOCV...")
  model_results <- train_elastic_net(model_data, features, cfg)

  # Evaluate and save
  log_message("[4/4] Evaluating model performance...")
  evaluation <- evaluate_model(model_results, model_data, output_dir)

  # Save results
  save_prediction_results(model_results, evaluation, output_dir)

  log_message(sprintf("  CV-AUC: %.3f, Brier Score: %.3f",
                      evaluation$cv_auc, evaluation$brier_score))

  list(
    model = model_results,
    evaluation = evaluation,
    features = features
  )
}

# ==============================================================================
# DATA PREPARATION
# ==============================================================================

#' Prepare data for predictive modeling
#' @param cfg Configuration
#' @param unified_df Unified dataframe
#' @return Prepared dataframe for modeling
prepare_model_data <- function(cfg, unified_df) {
  # Use pre-transplant (timepoint 0) data for prediction
  model_df <- unified_df %>%
    filter(timepoint == 0, tissue == "PBMC") %>%
    filter(!is.na(status_3mo)) %>%
    # Create binary outcome
    mutate(
      reject_binary = as.integer(status_3mo == "Reject"),
      outcome = factor(ifelse(status_3mo == "Reject", "Reject", "Non-Reject"),
                       levels = c("Non-Reject", "Reject"))
    ) %>%
    # Ensure unique patients
    distinct(sample_id, .keep_all = TRUE)

  log_message(sprintf("  Modeling data: %d patients (%d Reject, %d Non-Reject)",
                      nrow(model_df),
                      sum(model_df$reject_binary),
                      sum(!model_df$reject_binary)))

  model_df
}

#' Select features using EPV (Events Per Variable) rule
#'
#' EPV rule: Use at most min_events / 5 features to avoid overfitting.
#' Prioritizes size-normalized metrics.
#'
#' @param model_df Modeling dataframe
#' @param cfg Configuration
#' @return Vector of selected feature names
select_features_epv <- function(model_df, cfg) {
  # Count events (minority class)
  n_events <- min(sum(model_df$reject_binary), sum(!model_df$reject_binary))
  max_features <- floor(n_events / 5)  # EPV rule

  log_message(sprintf("  EPV constraint: %d events allows max %d features",
                      n_events, max_features))

  # Define candidate features (prioritize size-normalized)
  candidate_features <- c(
    # Size-normalized (preferred)
    "modularity_resid", "density_resid", "mean_degree_resid",
    "giant_comp_frac_resid", "n_communities_resid",
    # Raw metrics with log_n_nodes included
    "modularity", "density", "mean_degree", "giant_comp_frac",
    "n_communities", "global_clust_coef",
    # Size control
    "log_n_nodes",
    # DRTC if available
    "CD8_DRTC_fraction", "CD4_DRTC_fraction"
  )

  # Filter to available features
  available <- candidate_features[candidate_features %in% names(model_df)]

  # Remove features with too many NAs
  max_na <- cfg$modeling$max_na_fraction %||% 0.30
  available <- available[sapply(available, function(f) {
    mean(is.na(model_df[[f]])) <= max_na
  })]

  # Remove features with zero variance
  available <- available[sapply(available, function(f) {
    var(model_df[[f]], na.rm = TRUE) > 0
  })]

  # Select top features by univariate association
  if (length(available) > max_features) {
    univariate_p <- sapply(available, function(f) {
      test <- tryCatch({
        wilcox.test(model_df[[f]] ~ model_df$outcome)$p.value
      }, error = function(e) 1)
      test
    })

    available <- available[order(univariate_p)][1:max_features]
  }

  # Always include log_n_nodes if available
  if ("log_n_nodes" %in% names(model_df) && !"log_n_nodes" %in% available) {
    available <- c("log_n_nodes", available[1:(max_features - 1)])
  }

  available
}

# ==============================================================================
# MODEL TRAINING
# ==============================================================================

#' Train elastic net model with cross-validation
#' @param model_df Modeling dataframe
#' @param features Feature names
#' @param cfg Configuration
#' @return List with model and CV predictions
train_elastic_net <- function(model_df, features, cfg) {
  # Prepare matrices
  X <- model_df %>%
    select(all_of(features)) %>%
    as.matrix()

  y <- model_df$reject_binary

  # Impute missing values with median
  for (j in 1:ncol(X)) {
    X[is.na(X[, j]), j] <- median(X[, j], na.rm = TRUE)
  }

  # Store sample IDs for LOOCV
  sample_ids <- model_df$sample_id

  # Leave-one-out CV predictions
  cv_predictions <- numeric(nrow(X))
  cv_fold_models <- list()

  for (i in 1:nrow(X)) {
    # Train on all but one
    X_train <- X[-i, , drop = FALSE]
    y_train <- y[-i]

    # Fit elastic net (alpha = 0.5 for elastic net)
    fit <- tryCatch({
      glmnet::cv.glmnet(
        X_train, y_train,
        family = "binomial",
        alpha = 0.5,
        nfolds = min(5, length(y_train) - 1)
      )
    }, error = function(e) NULL)

    if (!is.null(fit)) {
      cv_predictions[i] <- predict(fit, newx = X[i, , drop = FALSE],
                                   s = "lambda.min", type = "response")[1]
      cv_fold_models[[i]] <- fit
    } else {
      cv_predictions[i] <- NA
    }
  }

  # Final model on all data
  final_model <- tryCatch({
    glmnet::cv.glmnet(
      X, y,
      family = "binomial",
      alpha = 0.5,
      nfolds = 5
    )
  }, error = function(e) NULL)

  # Extract coefficients
  if (!is.null(final_model)) {
    coefs <- as.matrix(coef(final_model, s = "lambda.min"))
    coef_df <- tibble(
      feature = rownames(coefs),
      coefficient = as.vector(coefs)
    ) %>%
      filter(feature != "(Intercept)", coefficient != 0) %>%
      arrange(desc(abs(coefficient)))
  } else {
    coef_df <- tibble(feature = character(), coefficient = numeric())
  }

  list(
    model = final_model,
    cv_predictions = cv_predictions,
    y_true = y,
    sample_ids = sample_ids,
    feature_matrix = X,
    features = features,
    coefficients = coef_df
  )
}

# ==============================================================================
# MODEL EVALUATION
# ==============================================================================

#' Evaluate model performance
#' @param model_results Model results from train_elastic_net
#' @param model_df Original modeling data
#' @param output_dir Output directory
#' @return List with evaluation metrics
evaluate_model <- function(model_results, model_df, output_dir) {
  predictions <- model_results$cv_predictions
  y_true <- model_results$y_true

  # Remove NAs
  valid <- !is.na(predictions)
  predictions <- predictions[valid]
  y_true <- y_true[valid]

  # ROC analysis (CV predictions!)
  roc_obj <- pROC::roc(y_true, predictions, quiet = TRUE)
  cv_auc <- as.numeric(pROC::auc(roc_obj))

  # AUC confidence interval
  ci_auc <- pROC::ci.auc(roc_obj)

  # Brier score (calibration)
  brier_score <- mean((predictions - y_true)^2)

  # Calibration slope and intercept
  cal_model <- tryCatch({
    glm(y_true ~ predictions, family = binomial())
  }, error = function(e) NULL)

  cal_intercept <- if (!is.null(cal_model)) coef(cal_model)[1] else NA
  cal_slope <- if (!is.null(cal_model)) coef(cal_model)[2] else NA

  # Optimal threshold
  coords <- pROC::coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"))

  # Generate plots
  generate_prediction_plots(roc_obj, predictions, y_true, output_dir)

  list(
    cv_auc = cv_auc,
    auc_ci_lower = ci_auc[1],
    auc_ci_upper = ci_auc[3],
    brier_score = brier_score,
    calibration_intercept = cal_intercept,
    calibration_slope = cal_slope,
    optimal_threshold = coords$threshold,
    sensitivity = coords$sensitivity,
    specificity = coords$specificity,
    n_samples = length(y_true),
    n_events = sum(y_true),
    roc_obj = roc_obj
  )
}

#' Generate prediction-related plots
#' @param roc_obj ROC object
#' @param predictions Predicted probabilities
#' @param y_true True outcomes
#' @param output_dir Output directory
generate_prediction_plots <- function(roc_obj, predictions, y_true, output_dir) {

  # ROC curve
  roc_plot <- plot_roc_curve(roc_obj, "Cross-Validated ROC Curve", ci = TRUE)
  save_plot(file.path(output_dir, "roc_curve_cv.pdf"), roc_plot)

  # Calibration plot
  cal_df <- tibble(
    predicted = predictions,
    observed = y_true
  )

  # Bin predictions for calibration
  cal_df <- cal_df %>%
    mutate(bin = cut(predicted, breaks = seq(0, 1, 0.1), include.lowest = TRUE)) %>%
    group_by(bin) %>%
    summarise(
      mean_predicted = mean(predicted),
      mean_observed = mean(observed),
      n = n(),
      se = sqrt(mean_observed * (1 - mean_observed) / n),
      .groups = "drop"
    ) %>%
    filter(n >= 2)

  cal_plot <- ggplot(cal_df, aes(x = mean_predicted, y = mean_observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    geom_point(aes(size = n), alpha = 0.7) +
    geom_errorbar(aes(ymin = pmax(0, mean_observed - 1.96 * se),
                      ymax = pmin(1, mean_observed + 1.96 * se)),
                  width = 0.02) +
    geom_smooth(method = "loess", se = FALSE, color = "#440154") +
    labs(
      title = "Calibration Plot (LOOCV Predictions)",
      x = "Mean Predicted Probability",
      y = "Observed Proportion",
      caption = "Perfect calibration lies on diagonal"
    ) +
    coord_equal() +
    xlim(0, 1) + ylim(0, 1) +
    theme_tcr()

  save_plot(file.path(output_dir, "calibration_plot.pdf"), cal_plot, width = 8, height = 8)

  # Prediction distribution by outcome
  pred_dist <- tibble(
    prediction = predictions,
    outcome = factor(ifelse(y_true == 1, "Reject", "Non-Reject"))
  )

  dist_plot <- ggplot(pred_dist, aes(x = prediction, fill = outcome)) +
    geom_density(alpha = 0.6) +
    geom_rug(aes(color = outcome), alpha = 0.5) +
    scale_fill_manual(values = c("Non-Reject" = "#2E7D32", "Reject" = "#C62828")) +
    scale_color_manual(values = c("Non-Reject" = "#2E7D32", "Reject" = "#C62828")) +
    labs(
      title = "Predicted Probability Distribution",
      x = "Predicted Probability of Rejection",
      y = "Density"
    ) +
    theme_tcr()

  save_plot(file.path(output_dir, "prediction_distribution.pdf"), dist_plot)
}

# ==============================================================================
# FEATURE IMPORTANCE
# ==============================================================================

#' Calculate and plot feature importance
#' @param model_results Model results
#' @param output_dir Output directory
#' @return Feature importance tibble
calculate_feature_importance <- function(model_results, output_dir) {
  coefs <- model_results$coefficients

  if (nrow(coefs) == 0) {
    return(tibble(feature = character(), importance = numeric()))
  }

  importance_df <- coefs %>%
    mutate(
      importance = abs(coefficient),
      direction = ifelse(coefficient > 0, "Higher = More Risk", "Higher = Less Risk")
    ) %>%
    arrange(desc(importance))

  # Save
  write_csv(importance_df, file.path(output_dir, "feature_importance.csv"))

  # Plot
  importance_plot <- plot_feature_importance(
    importance_df %>% rename(MeanDecreaseGini = importance),
    top_n = 15,
    title_txt = "Feature Coefficients (Elastic Net)"
  )

  save_plot(file.path(output_dir, "feature_importance.pdf"), importance_plot)

  importance_df
}

# ==============================================================================
# OUTPUT FUNCTIONS
# ==============================================================================

#' Save prediction results
#' @param model_results Model results
#' @param evaluation Evaluation metrics
#' @param output_dir Output directory
save_prediction_results <- function(model_results, evaluation, output_dir) {
  # Save model object
  saveRDS(model_results$model, file.path(output_dir, "elastic_net_model.rds"))

  # Save CV predictions
  pred_df <- tibble(
    sample_id = model_results$sample_ids,
    predicted_prob = model_results$cv_predictions,
    true_outcome = model_results$y_true
  )
  write_csv(pred_df, file.path(output_dir, "cv_predictions.csv"))

  # Save evaluation metrics
  eval_summary <- tibble(
    metric = c("CV_AUC", "AUC_CI_Lower", "AUC_CI_Upper", "Brier_Score",
               "Cal_Intercept", "Cal_Slope", "Optimal_Threshold",
               "Sensitivity", "Specificity", "N_Samples", "N_Events"),
    value = c(evaluation$cv_auc, evaluation$auc_ci_lower, evaluation$auc_ci_upper,
              evaluation$brier_score, evaluation$calibration_intercept,
              evaluation$calibration_slope, evaluation$optimal_threshold,
              evaluation$sensitivity, evaluation$specificity,
              evaluation$n_samples, evaluation$n_events)
  )
  write_csv(eval_summary, file.path(output_dir, "model_performance.csv"))

  # Calculate feature importance
  calculate_feature_importance(model_results, output_dir)

  # Write summary report
  report_lines <- c(
    "================================================================================",
    "PREDICTIVE MODEL REPORT",
    sprintf("Generated: %s", Sys.time()),
    "================================================================================",
    "",
    sprintf("Model: Elastic Net (alpha = 0.5)"),
    sprintf("Validation: Leave-One-Patient-Out Cross-Validation"),
    sprintf("N Samples: %d", evaluation$n_samples),
    sprintf("N Events: %d (%.1f%%)", evaluation$n_events,
            100 * evaluation$n_events / evaluation$n_samples),
    "",
    "PERFORMANCE METRICS (Cross-Validated):",
    sprintf("  AUC: %.3f (95%% CI: %.3f - %.3f)",
            evaluation$cv_auc, evaluation$auc_ci_lower, evaluation$auc_ci_upper),
    sprintf("  Brier Score: %.3f (lower is better)", evaluation$brier_score),
    sprintf("  Calibration Intercept: %.3f (ideal = 0)", evaluation$calibration_intercept),
    sprintf("  Calibration Slope: %.3f (ideal = 1)", evaluation$calibration_slope),
    "",
    "At optimal threshold:",
    sprintf("  Sensitivity: %.1f%%", 100 * evaluation$sensitivity),
    sprintf("  Specificity: %.1f%%", 100 * evaluation$specificity),
    "",
    "FEATURES:",
    sprintf("  %s", paste(model_results$features, collapse = ", ")),
    "",
    "NOTE: AUC and all metrics are from CV predictions (not training predictions)",
    "to provide honest assessment of generalization."
  )

  writeLines(report_lines, file.path(output_dir, "model_report.txt"))
}
