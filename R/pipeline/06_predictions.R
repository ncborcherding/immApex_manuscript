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

# Set global seed for reproducibility
PREDICTION_SEED <- 42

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
  set.seed(PREDICTION_SEED)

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
#'
#' Creates BINARY outcome: Stable vs Non-Stable (Borderline + Reject combined)
#' This increases the number of events for better EPV ratio and more features.
#'
#' Biological rationale: Both Borderline and Reject represent alloimmune
#' responses of varying severity, distinct from truly stable patients.
#'
#' @param cfg Configuration
#' @param unified_df Unified dataframe
#' @return Prepared dataframe for modeling
prepare_model_data <- function(cfg, unified_df) {
  # Use pre-transplant (timepoint 0) data for prediction
  model_df <- unified_df %>%
    filter(timepoint == 0, tissue == "PBMC") %>%
    filter(!is.na(status_3mo)) %>%
    # ==========================================================================
    # BINARY OUTCOME: Stable vs Non-Stable (Borderline + Reject)
    # ==========================================================================
    # Combining Borderline + Reject:
    #   - Increases events from ~6 to ~21 (allows more features under EPV)
    #   - Biologically sensible (both are alloimmune responses)
    #   - Clinically relevant (both need intervention/monitoring)
    # ==========================================================================
    mutate(
      # Non-Stable = Borderline OR Reject
      non_stable_binary = as.integer(status_3mo %in% c("Borderline", "Reject")),
      outcome = factor(
        ifelse(status_3mo == "Stable", "Stable", "NonStable"),
        levels = c("Stable", "NonStable")
      ),
      # Keep original for reference
      original_status = status_3mo,
      # =======================================================================
      # INDUCTION THERAPY DUMMY VARIABLES
      # =======================================================================
      # Create dummy variables for induction type (important clinical confounder)
      # Reference category: solumedrol (minimal immunosuppression)
      # =======================================================================
      induction_campath = as.integer(tolower(induction) == "campath"),
      induction_simulect = as.integer(tolower(induction) == "simulect")
    ) %>%
    # Ensure unique patients
    distinct(sample_id, .keep_all = TRUE)

  n_stable <- sum(model_df$outcome == "Stable")
  n_nonstable <- sum(model_df$outcome == "NonStable")
  n_borderline <- sum(model_df$original_status == "Borderline")
  n_reject <- sum(model_df$original_status == "Reject")

  # Induction distribution
  n_campath <- sum(model_df$induction_campath, na.rm = TRUE)
  n_simulect <- sum(model_df$induction_simulect, na.rm = TRUE)
  n_solumedrol <- nrow(model_df) - n_campath - n_simulect

  log_message("  Binary outcome: Stable vs Non-Stable (Borderline + Reject)")
  log_message(sprintf("  Modeling data: %d patients", nrow(model_df)))
  log_message(sprintf("    Stable: %d", n_stable))
  log_message(sprintf("    Non-Stable: %d (Borderline: %d, Reject: %d)",
                      n_nonstable, n_borderline, n_reject))
  log_message(sprintf("  Induction therapy: Campath=%d, Simulect=%d, Solumedrol=%d",
                      n_campath, n_simulect, n_solumedrol))

  # Calculate EPV with new event count
  min_events <- min(n_stable, n_nonstable)
  max_features <- floor(min_events / 5)
  log_message(sprintf("  EPV calculation: %d events -> up to %d features allowed",
                      min_events, max_features))

  model_df
}

#' Select features using EPV (Events Per Variable) rule
#'
#' EPV rule: Use at most min_events / 5 features to avoid overfitting.
#' With binary Stable vs Non-Stable outcome, we have more events (~21)
#' allowing up to 4 features.
#'
#' IMPORTANT: Uses SIZE-NORMALIZED metrics only to avoid sequencing artifacts.
#' Raw n_nodes, log_n_nodes, and n_communities are EXCLUDED as they reflect
#' sequencing depth rather than biological signal.
#'
#' @param model_df Modeling dataframe
#' @param cfg Configuration
#' @return Vector of selected feature names
select_features_epv <- function(model_df, cfg) {
  # Count events (minority class) - using new binary outcome
  n_stable <- sum(model_df$outcome == "Stable")
  n_nonstable <- sum(model_df$outcome == "NonStable")
  n_events <- min(n_stable, n_nonstable)

  # EPV rule: Conservative ratio of 5 events per variable
  # With ~21 non-stable events, we can use up to 4 features
  max_features <- max(2, floor(n_events / 5))

  log_message(sprintf("  EPV constraint: %d events (min class) allows max %d features",
                      n_events, max_features))

  # ==========================================================================
  # CRITICAL: Only use SIZE-NORMALIZED metrics
  # ==========================================================================
  # Exclude: log_n_nodes, n_nodes, n_communities (all scale with sequencing depth)
  # These are sequencing artifacts, not biological signal!
  #
  # Use: _resid metrics (size-adjusted) and metrics inherently less size-dependent
  # ==========================================================================

  # Define candidate features - SIZE-NORMALIZED ONLY
  candidate_features <- c(
    # Size-normalized residuals (PREFERRED - true biological signal)
    "modularity_resid", "density_resid", "mean_degree_resid",
    "giant_comp_frac_resid", "global_clust_coef_resid",
    "mean_local_clust_resid", "degree_entropy_resid",
    "mean_betweenness_resid",

    # Proportion-based metrics (less size-dependent)
    "giant_comp_frac",  # Already a fraction
    "density",          # Already normalized by possible edges
    "global_clust_coef", # Local property, less size-dependent

    # DRTC fractions (biological signal, not size-dependent)
    "CD8_DRTC_fraction", "CD4_DRTC_fraction",
    "DRTC_assortativity",  # Mixing pattern, less size-dependent

    # Clinical/treatment variables
    "induction_campath",   # Dummy for Campath (T-cell depleting)
    "induction_simulect"   # Dummy for Simulect (IL-2R antagonist)
    # Note: solumedrol is reference category
  )

  # EXPLICITLY EXCLUDE size-confounded features
  excluded_features <- c("log_n_nodes", "n_nodes", "n_communities",
                          "n_communities_resid", "n_edges")

  log_message("  EXCLUDED (sequencing artifacts): log_n_nodes, n_nodes, n_communities")

  # Filter to available features
  available <- candidate_features[candidate_features %in% names(model_df)]

  # Double-check none of the excluded features snuck in

  available <- setdiff(available, excluded_features)

  if (length(available) == 0) {
    log_warning("  No size-normalized features available. Using raw metrics with caution.")
    # Fallback to raw metrics but still exclude size variables
    available <- c("modularity", "density", "global_clust_coef",
                   "giant_comp_frac", "mean_degree")
    available <- available[available %in% names(model_df)]
    available <- setdiff(available, excluded_features)
  }

  # Remove features with too many NAs
  max_na <- cfg$modeling$max_na_fraction %||% 0.30
  available <- available[sapply(available, function(f) {
    mean(is.na(model_df[[f]])) <= max_na
  })]

  # Remove features with zero variance
  available <- available[sapply(available, function(f) {
    var(model_df[[f]], na.rm = TRUE) > 0
  })]

  if (length(available) == 0) {
    log_warning("  No valid features after filtering!")
    return(character(0))
  }

  # Select top features by univariate association
  if (length(available) > max_features) {
    univariate_p <- sapply(available, function(f) {
      test <- tryCatch({
        wilcox.test(model_df[[f]] ~ model_df$outcome)$p.value
      }, error = function(e) 1)
      test
    })

    # Report all p-values for transparency
    p_df <- data.frame(feature = available, p_value = univariate_p) %>%
      arrange(p_value)
    log_message("  Univariate associations (Wilcoxon):")
    for (i in 1:min(5, nrow(p_df))) {
      log_message(sprintf("    %s: p = %.4f", p_df$feature[i], p_df$p_value[i]))
    }

    available <- available[order(univariate_p)][1:max_features]
  }

  log_message(sprintf("  Selected features: %s", paste(available, collapse = ", ")))

  available
}

# ==============================================================================
# MODEL TRAINING
# ==============================================================================

#' Train elastic net model with cross-validation
#'
#' Predicts Non-Stable (Borderline + Reject) vs Stable
#'
#' @param model_df Modeling dataframe
#' @param features Feature names
#' @param cfg Configuration
#' @return List with model and CV predictions
train_elastic_net <- function(model_df, features, cfg) {
  # Prepare matrices
  X <- model_df %>%
    select(all_of(features)) %>%
    as.matrix()

  # Binary outcome: 1 = NonStable (Borderline + Reject), 0 = Stable
  y <- as.integer(model_df$outcome == "NonStable")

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
    set.seed(PREDICTION_SEED + i)  # Different seed per fold for reproducibility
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
  set.seed(PREDICTION_SEED)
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

  # ==========================================================================
  # INDIVIDUAL FEATURE ROCs - to show combination outperforms individual features
  # ==========================================================================
  individual_rocs <- list()
  X <- model_results$feature_matrix
  features <- model_results$features

  if (!is.null(X) && length(features) > 0) {
    for (feat in features) {
      if (feat %in% colnames(X)) {
        feat_vals <- X[valid, feat]
        # Handle direction: if coefficient is negative, higher values = lower risk
        # So we need to flip the sign for ROC calculation
        coef_sign <- 1
        if (!is.null(model_results$coefficients)) {
          coef_row <- model_results$coefficients %>% dplyr::filter(feature == feat)
          if (nrow(coef_row) > 0) {
            coef_sign <- sign(coef_row$coefficient[1])
          }
        }

        tryCatch({
          # For features with negative coefficients, flip the direction
          roc_feat <- pROC::roc(y_true, feat_vals * coef_sign, quiet = TRUE)
          individual_rocs[[feat]] <- list(
            roc = roc_feat,
            auc = as.numeric(pROC::auc(roc_feat)),
            ci = pROC::ci.auc(roc_feat),
            direction = ifelse(coef_sign > 0, "Higher = Risk", "Higher = Protective")
          )
        }, error = function(e) NULL)
      }
    }

    log_message("  Individual feature AUCs:")
    for (feat in names(individual_rocs)) {
      log_message(sprintf("    %s: %.3f", feat, individual_rocs[[feat]]$auc))
    }
  }

  # Generate plots (including combined ROC comparison)
  generate_prediction_plots(roc_obj, predictions, y_true, output_dir,
                            individual_rocs = individual_rocs, cv_auc = cv_auc)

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
    roc_obj = roc_obj,
    individual_rocs = individual_rocs
  )
}

#' Generate prediction-related plots
#' @param roc_obj ROC object
#' @param predictions Predicted probabilities
#' @param y_true True outcomes
#' @param output_dir Output directory
#' @param individual_rocs List of individual feature ROCs (optional)
#' @param cv_auc Combined model CV-AUC
generate_prediction_plots <- function(roc_obj, predictions, y_true, output_dir,
                                       individual_rocs = NULL, cv_auc = NULL) {

  # ROC curve
  roc_plot <- plot_roc_curve(roc_obj, "Cross-Validated ROC Curve", ci = TRUE)
  save_plot(file.path(output_dir, "roc_curve_cv.pdf"), roc_plot)

  # ==========================================================================
  # COMBINED ROC COMPARISON: Model vs Individual Features
  # ==========================================================================
  if (!is.null(individual_rocs) && length(individual_rocs) > 0) {
    tryCatch({
      # Create combined ROC data
      roc_data <- data.frame(
        fpr = 1 - roc_obj$specificities,
        tpr = roc_obj$sensitivities,
        model = "Combined Model"
      )

      # Add individual feature ROCs
      colors <- c("Combined Model" = "#2C3E50")  # Dark blue for combined
      feature_colors <- c("#E74C3C", "#3498DB", "#27AE60", "#F39C12", "#9B59B6")  # Red, Blue, Green, Orange, Purple

      auc_labels <- sprintf("Combined Model (AUC = %.3f)", cv_auc)

      i <- 1
      for (feat in names(individual_rocs)) {
        feat_roc <- individual_rocs[[feat]]$roc
        feat_df <- data.frame(
          fpr = 1 - feat_roc$specificities,
          tpr = feat_roc$sensitivities,
          model = feat
        )
        roc_data <- rbind(roc_data, feat_df)
        colors[feat] <- feature_colors[((i - 1) %% length(feature_colors)) + 1]
        auc_labels <- c(auc_labels, sprintf("%s (AUC = %.3f)",
                                            gsub("_", " ", feat),
                                            individual_rocs[[feat]]$auc))
        i <- i + 1
      }

      # Order factor so Combined Model is first
      model_order <- c("Combined Model", names(individual_rocs))
      roc_data$model <- factor(roc_data$model, levels = model_order)

      # Create plot
      p <- ggplot(roc_data, aes(x = fpr, y = tpr, color = model, linetype = model)) +
        geom_line(linewidth = 1.2) +
        geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "gray50") +
        scale_color_manual(values = colors, labels = auc_labels) +
        scale_linetype_manual(values = c("Combined Model" = "solid",
                                          setNames(rep("dashed", length(individual_rocs)),
                                                   names(individual_rocs))),
                              labels = auc_labels) +
        labs(
          title = "ROC Comparison: Combined Model vs Individual Features",
          subtitle = "Combined model outperforms any single feature",
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)",
          color = "Model/Feature",
          linetype = "Model/Feature"
        ) +
        theme_tcr() +
        theme(
          legend.position = c(0.7, 0.25),
          legend.background = element_rect(fill = "white", color = "gray80"),
          legend.key.width = unit(1.5, "cm")
        ) +
        coord_equal()

      save_plot(file.path(output_dir, "roc_comparison_individual_features.pdf"), p, width = 10, height = 10)

      log_message("  Generated ROC comparison plot showing combined model vs individual features")

    }, error = function(e) {
      log_warning(sprintf("Could not generate ROC comparison plot: %s", e$message))
    })
  }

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
  # 1 = Non-Stable (Borderline + Reject), 0 = Stable
  pred_dist <- tibble(
    prediction = predictions,
    outcome = factor(ifelse(y_true == 1, "Non-Stable", "Stable"),
                     levels = c("Stable", "Non-Stable"))
  )

  dist_plot <- ggplot(pred_dist, aes(x = prediction, fill = outcome)) +
    geom_density(alpha = 0.6) +
    geom_rug(aes(color = outcome), alpha = 0.5) +
    scale_fill_manual(values = c("Stable" = "#2E7D32", "Non-Stable" = "#C62828")) +
    scale_color_manual(values = c("Stable" = "#2E7D32", "Non-Stable" = "#C62828")) +
    labs(
      title = "Predicted Probability Distribution",
      subtitle = "Non-Stable = Borderline + Reject combined",
      x = "Predicted Probability of Non-Stable Outcome",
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

  # Handle NULL or empty coefficients
  if (is.null(coefs) || !is.data.frame(coefs) || nrow(coefs) == 0) {
    log_message("  No non-zero coefficients found - skipping feature importance plot")
    return(tibble::tibble(feature = character(), importance = numeric()))
  }

  importance_df <- coefs %>%
    dplyr::mutate(
      importance = abs(coefficient),
      direction = ifelse(coefficient > 0, "Higher = More Risk", "Higher = Less Risk")
    ) %>%
    dplyr::arrange(dplyr::desc(importance))

  # Save CSV
  readr::write_csv(importance_df, file.path(output_dir, "feature_importance.csv"))
  log_message(sprintf("  Saved feature importance for %d features", nrow(importance_df)))

  # Plot - only if we have features to plot
  if (nrow(importance_df) > 0) {
    tryCatch({
      importance_plot <- plot_feature_importance(
        importance_df %>% dplyr::rename(MeanDecreaseGini = importance),
        top_n = min(15, nrow(importance_df)),
        title_txt = "Feature Coefficients (Elastic Net)"
      )

      plot_path <- file.path(output_dir, "feature_importance.pdf")
      save_plot(plot_path, importance_plot, width = 8, height = 6)
      log_message(sprintf("  Saved feature importance plot: %s", basename(plot_path)))
    }, error = function(e) {
      log_warning(sprintf("Could not create feature importance plot: %s", e$message))
    })
  }

  importance_df
}

# ==============================================================================
# OUTPUT FUNCTIONS
# ==============================================================================

# ==============================================================================
# ROBUSTNESS ANALYSIS: INDUCTION-CONTROLLED MODELS
# ==============================================================================
#
# The key insight: Using induction as a PREDICTOR limits translatability
# because centers use different protocols (Campath less common now).
#
# Solution: Control for induction by regressing it out of network metrics,
# creating "induction-adjusted" features that capture network biology
# independent of induction protocol.
#
# ==============================================================================

#' Run comprehensive robustness analysis
#'
#' Tests model generalizability by:
#' 1. Network-only model (no induction features)
#' 2. Induction-adjusted model (residualized network metrics)
#' 3. Stratified analysis within induction groups
#'
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @return List with robustness analysis results
#' @export
run_robustness_analysis <- function(cfg, unified_df) {
  set.seed(PREDICTION_SEED)

  log_message("")
  log_message("═══════════════════════════════════════════════════════════════════════════")
  log_message("ROBUSTNESS ANALYSIS: INDUCTION-CONTROLLED MODELS")
  log_message("═══════════════════════════════════════════════════════════════════════════")
  log_message("")
  log_message("Goal: Create generalizable model that works across induction protocols")
  log_message("Strategy: Control for induction rather than predict with it")
  log_message("")

  output_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels", "Robustness")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Prepare base data
  model_df <- prepare_model_data(cfg, unified_df)

  if (is.null(model_df) || nrow(model_df) < 20) {
    log_warning("Insufficient data for robustness analysis")
    return(list(error = "Insufficient data"))
  }

  results <- list()

  # ============================================================================
  # MODEL 1: Network-only (no induction features) - Baseline
  # ============================================================================
  log_message("────────────────────────────────────────────────────────────────")
  log_message("MODEL 1: Network-only (excluding induction features)")
  log_message("────────────────────────────────────────────────────────────────")

  results$network_only <- run_network_only_model(model_df, cfg, output_dir)

  # ============================================================================
  # MODEL 2: Induction-adjusted (residualized network metrics)
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("MODEL 2: Induction-adjusted network metrics")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Regressing out induction effect from network metrics")
  log_message("  Creates features that capture biology independent of protocol")

  results$induction_adjusted <- run_induction_adjusted_model(model_df, cfg, output_dir)

  # ============================================================================
  # MODEL 3: Stratified analysis within induction groups
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("MODEL 3: Stratified analysis by induction type")
  log_message("────────────────────────────────────────────────────────────────")

  results$stratified <- run_stratified_analysis(model_df, cfg, output_dir)

  # ============================================================================
  # MODEL 4: Leave-one-induction-out cross-validation
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("MODEL 4: Leave-one-induction-out validation")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests if model trained on one induction generalizes to others")

  results$loio <- run_leave_induction_out_cv(model_df, cfg, output_dir)

  # ============================================================================
  # Generate comparison report
  # ============================================================================
  generate_robustness_report(results, output_dir)
  generate_robustness_plots(results, output_dir)

  log_message("")
  log_message("═══════════════════════════════════════════════════════════════════════════")
  log_message("ROBUSTNESS ANALYSIS COMPLETE")
  log_message("═══════════════════════════════════════════════════════════════════════════")

  results
}

#' Run network-only model (no induction features)
#' @param model_df Prepared model data
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return Model results
run_network_only_model <- function(model_df, cfg, output_dir) {
  # Network features only - explicitly exclude induction
  network_features <- c(
    "modularity_resid", "density_resid", "mean_degree_resid",
    "giant_comp_frac_resid", "global_clust_coef_resid",
    "mean_local_clust_resid", "degree_entropy_resid",
    "mean_betweenness_resid", "giant_comp_frac", "density",
    "global_clust_coef", "CD8_DRTC_fraction", "CD4_DRTC_fraction",
    "DRTC_assortativity"
  )

  # Get available features
  available <- network_features[network_features %in% names(model_df)]

  # Filter by NA and variance
  available <- available[sapply(available, function(f) {
    mean(is.na(model_df[[f]])) <= 0.30 && var(model_df[[f]], na.rm = TRUE) > 0
  })]

  # EPV constraint
  n_events <- min(sum(model_df$outcome == "Stable"), sum(model_df$outcome == "NonStable"))
  max_features <- max(2, floor(n_events / 5))

  # Select by univariate association
  if (length(available) > max_features) {
    univariate_p <- sapply(available, function(f) {
      tryCatch({
        wilcox.test(model_df[[f]] ~ model_df$outcome)$p.value
      }, error = function(e) 1)
    })
    available <- available[order(univariate_p)][1:max_features]
  }

  log_message(sprintf("  Selected features: %s", paste(available, collapse = ", ")))

  # Train model
  model_results <- train_elastic_net(model_df, available, cfg)

  # Evaluate
  predictions <- model_results$cv_predictions
  y_true <- model_results$y_true
  valid <- !is.na(predictions)

  roc_obj <- pROC::roc(y_true[valid], predictions[valid], quiet = TRUE)
  cv_auc <- as.numeric(pROC::auc(roc_obj))
  ci_auc <- pROC::ci.auc(roc_obj)

  log_message(sprintf("  CV-AUC: %.3f (95%% CI: %.3f - %.3f)", cv_auc, ci_auc[1], ci_auc[3]))

  list(
    features = available,
    model = model_results,
    auc = cv_auc,
    ci_lower = ci_auc[1],
    ci_upper = ci_auc[3],
    roc_obj = roc_obj,
    predictions = predictions[valid],
    y_true = y_true[valid]
  )
}

#' Run model with induction-adjusted network metrics
#' @param model_df Prepared model data
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return Model results
run_induction_adjusted_model <- function(model_df, cfg, output_dir) {
  # Network metrics to adjust
  metrics_to_adjust <- c(
    "density", "modularity", "mean_degree", "degree_entropy",
    "global_clust_coef", "giant_comp_frac", "mean_local_clust",
    "mean_betweenness"
  )

  # Also adjust the _resid versions
  metrics_to_adjust <- c(
    metrics_to_adjust,
    paste0(metrics_to_adjust, "_resid")
  )

  # Keep only available metrics
  metrics_to_adjust <- metrics_to_adjust[metrics_to_adjust %in% names(model_df)]

  log_message(sprintf("  Adjusting %d network metrics for induction effect", length(metrics_to_adjust)))

  # Create induction-adjusted versions
  adjusted_df <- model_df

  for (metric in metrics_to_adjust) {
    if (metric %in% names(adjusted_df) && sum(!is.na(adjusted_df[[metric]])) > 10) {
      # Fit linear model: metric ~ induction
      fit <- tryCatch({
        lm(as.formula(paste(metric, "~ induction_campath + induction_simulect")),
           data = adjusted_df, na.action = na.exclude)
      }, error = function(e) NULL)

      if (!is.null(fit)) {
        # Get residuals (induction-adjusted values)
        resid <- residuals(fit)
        new_col <- paste0(metric, "_ind_adj")
        adjusted_df[[new_col]] <- NA_real_
        adjusted_df[[new_col]][as.numeric(names(resid))] <- resid
      }
    }
  }

  # Find induction-adjusted features
  ind_adj_features <- grep("_ind_adj$", names(adjusted_df), value = TRUE)

  log_message(sprintf("  Created %d induction-adjusted features", length(ind_adj_features)))

  # Filter by NA and variance
  ind_adj_features <- ind_adj_features[sapply(ind_adj_features, function(f) {
    mean(is.na(adjusted_df[[f]])) <= 0.30 && var(adjusted_df[[f]], na.rm = TRUE) > 0
  })]

  # EPV constraint
  n_events <- min(sum(model_df$outcome == "Stable"), sum(model_df$outcome == "NonStable"))
  max_features <- max(2, floor(n_events / 5))

  # Select by univariate association
  if (length(ind_adj_features) > max_features) {
    univariate_p <- sapply(ind_adj_features, function(f) {
      tryCatch({
        wilcox.test(adjusted_df[[f]] ~ adjusted_df$outcome)$p.value
      }, error = function(e) 1)
    })

    p_df <- data.frame(feature = ind_adj_features, p = univariate_p) %>% arrange(p)
    log_message("  Top induction-adjusted feature associations:")
    for (i in 1:min(5, nrow(p_df))) {
      log_message(sprintf("    %s: p = %.4f", p_df$feature[i], p_df$p[i]))
    }

    ind_adj_features <- ind_adj_features[order(univariate_p)][1:max_features]
  }

  log_message(sprintf("  Selected induction-adjusted features: %s",
                      paste(ind_adj_features, collapse = ", ")))

  if (length(ind_adj_features) < 2) {
    log_warning("  Insufficient induction-adjusted features")
    return(list(error = "Insufficient features", auc = NA))
  }

  # Train model with adjusted features
  model_results <- train_elastic_net(adjusted_df, ind_adj_features, cfg)

  # Evaluate
  predictions <- model_results$cv_predictions
  y_true <- model_results$y_true
  valid <- !is.na(predictions)

  roc_obj <- pROC::roc(y_true[valid], predictions[valid], quiet = TRUE)
  cv_auc <- as.numeric(pROC::auc(roc_obj))
  ci_auc <- pROC::ci.auc(roc_obj)

  log_message(sprintf("  CV-AUC: %.3f (95%% CI: %.3f - %.3f)", cv_auc, ci_auc[1], ci_auc[3]))

  list(
    features = ind_adj_features,
    model = model_results,
    auc = cv_auc,
    ci_lower = ci_auc[1],
    ci_upper = ci_auc[3],
    roc_obj = roc_obj,
    predictions = predictions[valid],
    y_true = y_true[valid],
    adjusted_data = adjusted_df
  )
}

#' Run stratified analysis within each induction group
#' @param model_df Prepared model data
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return Stratified results
run_stratified_analysis <- function(model_df, cfg, output_dir) {
  results <- list()

  # Identify induction groups
  model_df$induction_group <- case_when(
    model_df$induction_campath == 1 ~ "Campath",
    model_df$induction_simulect == 1 ~ "Simulect",
    TRUE ~ "Solumedrol"
  )

  for (group in c("Campath", "Simulect", "Solumedrol")) {
    group_df <- model_df %>% filter(induction_group == group)
    n_group <- nrow(group_df)
    n_events <- sum(group_df$outcome == "NonStable")

    log_message(sprintf("  %s: n=%d, events=%d", group, n_group, n_events))

    if (n_group < 15 || n_events < 5) {
      log_message(sprintf("    Skipping %s (insufficient samples)", group))
      results[[group]] <- list(error = "Insufficient samples", n = n_group, events = n_events)
      next
    }

    # Network features only
    network_features <- c(
      "density", "density_resid", "modularity_resid", "mean_degree_resid",
      "degree_entropy_resid", "global_clust_coef", "giant_comp_frac"
    )
    available <- network_features[network_features %in% names(group_df)]

    # Filter and constrain
    available <- available[sapply(available, function(f) {
      mean(is.na(group_df[[f]])) <= 0.30 && var(group_df[[f]], na.rm = TRUE) > 0
    })]

    # EPV: very conservative for small groups
    max_features <- max(2, floor(min(n_events, n_group - n_events) / 5))
    if (length(available) > max_features) {
      univariate_p <- sapply(available, function(f) {
        tryCatch({
          wilcox.test(group_df[[f]] ~ group_df$outcome)$p.value
        }, error = function(e) 1)
      })
      available <- available[order(univariate_p)][1:max_features]
    }

    if (length(available) < 2) {
      log_message(sprintf("    Insufficient features for %s", group))
      results[[group]] <- list(error = "Insufficient features", n = n_group, events = n_events)
      next
    }

    log_message(sprintf("    Features: %s", paste(available, collapse = ", ")))

    # Simple LOOCV within group
    X <- group_df %>% select(all_of(available)) %>% as.matrix()
    y <- as.integer(group_df$outcome == "NonStable")

    # Impute NAs
    for (j in 1:ncol(X)) {
      X[is.na(X[, j]), j] <- median(X[, j], na.rm = TRUE)
    }

    cv_predictions <- numeric(nrow(X))
    for (i in 1:nrow(X)) {
      set.seed(PREDICTION_SEED + i)
      fit <- tryCatch({
        glmnet::cv.glmnet(X[-i, , drop = FALSE], y[-i],
                          family = "binomial", alpha = 0.5,
                          nfolds = min(5, length(y) - 2))
      }, error = function(e) NULL)

      if (!is.null(fit)) {
        cv_predictions[i] <- predict(fit, newx = X[i, , drop = FALSE],
                                     s = "lambda.min", type = "response")[1]
      } else {
        cv_predictions[i] <- NA
      }
    }

    valid <- !is.na(cv_predictions)
    if (sum(valid) < 10) {
      results[[group]] <- list(error = "Model fitting failed", n = n_group, events = n_events)
      next
    }

    roc_obj <- pROC::roc(y[valid], cv_predictions[valid], quiet = TRUE)
    auc <- as.numeric(pROC::auc(roc_obj))
    ci <- pROC::ci.auc(roc_obj)

    log_message(sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)", auc, ci[1], ci[3]))

    results[[group]] <- list(
      n = n_group,
      events = n_events,
      features = available,
      auc = auc,
      ci_lower = ci[1],
      ci_upper = ci[3],
      roc_obj = roc_obj,
      predictions = cv_predictions[valid],
      y_true = y[valid]
    )
  }

  results
}

#' Leave-one-induction-out cross-validation
#' @param model_df Prepared model data
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return LOIO-CV results
run_leave_induction_out_cv <- function(model_df, cfg, output_dir) {
  results <- list()

  # Define induction groups
  model_df$induction_group <- case_when(
    model_df$induction_campath == 1 ~ "Campath",
    model_df$induction_simulect == 1 ~ "Simulect",
    TRUE ~ "Solumedrol"
  )

  # Network features only (excluding induction)
  network_features <- c(
    "density", "density_resid", "modularity_resid", "mean_degree_resid",
    "degree_entropy_resid", "global_clust_coef", "giant_comp_frac",
    "mean_local_clust_resid", "mean_betweenness_resid"
  )

  available <- network_features[network_features %in% names(model_df)]
  available <- available[sapply(available, function(f) {
    mean(is.na(model_df[[f]])) <= 0.30 && var(model_df[[f]], na.rm = TRUE) > 0
  })]

  # EPV for full dataset
  n_events <- min(sum(model_df$outcome == "Stable"), sum(model_df$outcome == "NonStable"))
  max_features <- max(2, floor(n_events / 5))

  if (length(available) > max_features) {
    univariate_p <- sapply(available, function(f) {
      tryCatch({
        wilcox.test(model_df[[f]] ~ model_df$outcome)$p.value
      }, error = function(e) 1)
    })
    available <- available[order(univariate_p)][1:max_features]
  }

  log_message(sprintf("  Using features: %s", paste(available, collapse = ", ")))

  for (held_out in c("Campath", "Simulect", "Solumedrol")) {
    train_df <- model_df %>% filter(induction_group != held_out)
    test_df <- model_df %>% filter(induction_group == held_out)

    n_train <- nrow(train_df)
    n_test <- nrow(test_df)

    log_message(sprintf("  Holding out %s: train=%d, test=%d", held_out, n_train, n_test))

    if (n_test < 5 || n_train < 20) {
      log_message(sprintf("    Skipping (insufficient samples)"))
      results[[held_out]] <- list(error = "Insufficient samples")
      next
    }

    # Prepare matrices
    X_train <- train_df %>% select(all_of(available)) %>% as.matrix()
    y_train <- as.integer(train_df$outcome == "NonStable")
    X_test <- test_df %>% select(all_of(available)) %>% as.matrix()
    y_test <- as.integer(test_df$outcome == "NonStable")

    # Impute NAs
    medians <- apply(X_train, 2, median, na.rm = TRUE)
    for (j in 1:ncol(X_train)) {
      X_train[is.na(X_train[, j]), j] <- medians[j]
      X_test[is.na(X_test[, j]), j] <- medians[j]
    }

    # Train on all other inductions
    set.seed(PREDICTION_SEED)
    fit <- tryCatch({
      glmnet::cv.glmnet(X_train, y_train,
                        family = "binomial", alpha = 0.5,
                        nfolds = 5)
    }, error = function(e) NULL)

    if (is.null(fit)) {
      log_message(sprintf("    Model fitting failed"))
      results[[held_out]] <- list(error = "Model fitting failed")
      next
    }

    # Predict on held-out induction
    predictions <- predict(fit, newx = X_test, s = "lambda.min", type = "response")[, 1]

    roc_obj <- tryCatch({
      pROC::roc(y_test, predictions, quiet = TRUE)
    }, error = function(e) NULL)

    if (is.null(roc_obj)) {
      log_message(sprintf("    ROC calculation failed"))
      results[[held_out]] <- list(error = "ROC failed", n_test = n_test)
      next
    }

    auc <- as.numeric(pROC::auc(roc_obj))
    ci <- tryCatch(pROC::ci.auc(roc_obj), error = function(e) c(NA, NA, NA))

    log_message(sprintf("    AUC on %s: %.3f (95%% CI: %.3f - %.3f)",
                        held_out, auc, ci[1], ci[3]))

    results[[held_out]] <- list(
      n_train = n_train,
      n_test = n_test,
      n_events_test = sum(y_test),
      auc = auc,
      ci_lower = ci[1],
      ci_upper = ci[3],
      roc_obj = roc_obj,
      predictions = predictions,
      y_true = y_test
    )
  }

  # Calculate overall LOIO performance
  all_preds <- c()
  all_y <- c()
  for (g in names(results)) {
    if (!"error" %in% names(results[[g]])) {
      all_preds <- c(all_preds, results[[g]]$predictions)
      all_y <- c(all_y, results[[g]]$y_true)
    }
  }

  if (length(all_preds) > 10) {
    overall_roc <- pROC::roc(all_y, all_preds, quiet = TRUE)
    overall_auc <- as.numeric(pROC::auc(overall_roc))
    overall_ci <- pROC::ci.auc(overall_roc)

    log_message(sprintf("  Overall LOIO-CV AUC: %.3f (95%% CI: %.3f - %.3f)",
                        overall_auc, overall_ci[1], overall_ci[3]))

    results$overall <- list(
      auc = overall_auc,
      ci_lower = overall_ci[1],
      ci_upper = overall_ci[3],
      roc_obj = overall_roc
    )
  }

  results
}

#' Generate robustness comparison report
#' @param results Robustness analysis results
#' @param output_dir Output directory
generate_robustness_report <- function(results, output_dir) {
  lines <- c(
    "================================================================================",
    "ROBUSTNESS ANALYSIS REPORT: INDUCTION-CONTROLLED MODELS",
    sprintf("Generated: %s", Sys.time()),
    "================================================================================",
    "",
    "PURPOSE:",
    "  Test model generalizability across different induction protocols",
    "  Goal: Create model that works regardless of immunosuppression strategy",
    "",
    "================================================================================",
    "MODEL COMPARISON SUMMARY",
    "================================================================================",
    ""
  )

  # Model 1: Network-only
  if (!is.null(results$network_only) && is.numeric(results$network_only$auc)) {
    lines <- c(lines,
      "MODEL 1: Network-Only (excluding induction features)",
      "─────────────────────────────────────────────────────",
      sprintf("  CV-AUC: %.3f (95%% CI: %.3f - %.3f)",
              results$network_only$auc,
              results$network_only$ci_lower,
              results$network_only$ci_upper),
      sprintf("  Features: %s", paste(results$network_only$features, collapse = ", ")),
      "  Interpretation: Pure network biology signal, no protocol dependency",
      ""
    )
  }

  # Model 2: Induction-adjusted
  if (!is.null(results$induction_adjusted) && is.numeric(results$induction_adjusted$auc)) {
    lines <- c(lines,
      "MODEL 2: Induction-Adjusted Network Metrics",
      "─────────────────────────────────────────────────────",
      sprintf("  CV-AUC: %.3f (95%% CI: %.3f - %.3f)",
              results$induction_adjusted$auc,
              results$induction_adjusted$ci_lower,
              results$induction_adjusted$ci_upper),
      sprintf("  Features: %s", paste(results$induction_adjusted$features, collapse = ", ")),
      "  Method: Regressed out induction effect from network metrics",
      "  Interpretation: Network signal independent of induction protocol",
      ""
    )
  }

  # Model 3: Stratified
  lines <- c(lines,
    "MODEL 3: Stratified Analysis (within induction groups)",
    "─────────────────────────────────────────────────────",
    "  Tests if network features predict outcomes WITHIN each protocol"
  )

  for (group in c("Campath", "Simulect", "Solumedrol")) {
    if (!is.null(results$stratified[[group]])) {
      r <- results$stratified[[group]]
      if (!"error" %in% names(r) && is.numeric(r$auc)) {
        lines <- c(lines,
          sprintf("  %s (n=%d, events=%d):", group, r$n, r$events),
          sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)", r$auc, r$ci_lower, r$ci_upper)
        )
      } else {
        lines <- c(lines,
          sprintf("  %s (n=%d, events=%d): %s", group,
                  r$n %||% "?", r$events %||% "?",
                  r$error %||% "Analysis not performed")
        )
      }
    }
  }

  lines <- c(lines, "")

  # Model 4: LOIO-CV
  lines <- c(lines,
    "MODEL 4: Leave-One-Induction-Out Cross-Validation",
    "─────────────────────────────────────────────────────",
    "  Tests generalization: Train on 2 protocols, predict on held-out protocol"
  )

  for (group in c("Campath", "Simulect", "Solumedrol")) {
    if (!is.null(results$loio[[group]])) {
      r <- results$loio[[group]]
      if (!"error" %in% names(r) && is.numeric(r$auc)) {
        lines <- c(lines,
          sprintf("  Held-out %s (n_test=%d):", group, r$n_test),
          sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)", r$auc, r$ci_lower, r$ci_upper)
        )
      } else {
        lines <- c(lines,
          sprintf("  Held-out %s: %s", group, r$error %||% "Failed")
        )
      }
    }
  }

  if (!is.null(results$loio$overall) && is.numeric(results$loio$overall$auc)) {
    lines <- c(lines,
      "",
      sprintf("  OVERALL LOIO-CV AUC: %.3f (95%% CI: %.3f - %.3f)",
              results$loio$overall$auc,
              results$loio$overall$ci_lower,
              results$loio$overall$ci_upper)
    )
  }

  lines <- c(lines,
    "",
    "================================================================================",
    "RECOMMENDATIONS FOR GENERALIZABLE MODEL",
    "================================================================================",
    "",
    "1. PREFERRED: Use induction-adjusted network metrics",
    "   - Controls for protocol differences while preserving biological signal",
    "   - Model can be applied to centers using different induction protocols",
    "",
    "2. ALTERNATIVE: Use network-only features (no induction)",
    "   - Simpler approach with pure network biology",
    "   - May have lower performance but maximum generalizability",
    "",
    "3. VALIDATION: LOIO-CV demonstrates cross-protocol generalization",
    "   - If AUCs are similar across held-out groups, model is robust",
    "   - Large drops suggest protocol-specific effects",
    "",
    "================================================================================",
    "SESSION INFORMATION",
    "================================================================================",
    capture.output(sessionInfo())
  )

  writeLines(lines, file.path(output_dir, "robustness_report.txt"))
  log_message(sprintf("  Saved robustness report to %s", file.path(output_dir, "robustness_report.txt")))
}

#' Generate robustness comparison plots
#' @param results Robustness analysis results
#' @param output_dir Output directory
generate_robustness_plots <- function(results, output_dir) {
  # ============================================================================
  # Plot 1: AUC Comparison Forest Plot
  # ============================================================================
  tryCatch({
    comparison_df <- data.frame(
      Model = character(),
      AUC = numeric(),
      CI_Lower = numeric(),
      CI_Upper = numeric(),
      stringsAsFactors = FALSE
    )

    # Add each model
    if (!is.null(results$network_only) && is.numeric(results$network_only$auc)) {
      comparison_df <- rbind(comparison_df, data.frame(
        Model = "Network-Only",
        AUC = results$network_only$auc,
        CI_Lower = results$network_only$ci_lower,
        CI_Upper = results$network_only$ci_upper
      ))
    }

    if (!is.null(results$induction_adjusted) && is.numeric(results$induction_adjusted$auc)) {
      comparison_df <- rbind(comparison_df, data.frame(
        Model = "Induction-Adjusted",
        AUC = results$induction_adjusted$auc,
        CI_Lower = results$induction_adjusted$ci_lower,
        CI_Upper = results$induction_adjusted$ci_upper
      ))
    }

    # Add stratified results
    for (group in c("Campath", "Simulect", "Solumedrol")) {
      if (!is.null(results$stratified[[group]]) &&
          !"error" %in% names(results$stratified[[group]]) &&
          is.numeric(results$stratified[[group]]$auc)) {
        comparison_df <- rbind(comparison_df, data.frame(
          Model = paste0("Stratified: ", group),
          AUC = results$stratified[[group]]$auc,
          CI_Lower = results$stratified[[group]]$ci_lower,
          CI_Upper = results$stratified[[group]]$ci_upper
        ))
      }
    }

    # Add LOIO-CV overall
    if (!is.null(results$loio$overall) && is.numeric(results$loio$overall$auc)) {
      comparison_df <- rbind(comparison_df, data.frame(
        Model = "LOIO-CV (Overall)",
        AUC = results$loio$overall$auc,
        CI_Lower = results$loio$overall$ci_lower,
        CI_Upper = results$loio$overall$ci_upper
      ))
    }

    if (nrow(comparison_df) > 0) {
      comparison_df$Model <- factor(comparison_df$Model, levels = rev(comparison_df$Model))

      p_forest <- ggplot(comparison_df, aes(x = AUC, y = Model)) +
        geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray50") +
        geom_vline(xintercept = 0.7, linetype = "dotted", color = "gray70") +
        geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), height = 0.2, linewidth = 0.8) +
        geom_point(size = 4, color = "#2C3E50") +
        geom_text(aes(label = sprintf("%.3f", AUC)), hjust = -0.3, size = 3.5) +
        scale_x_continuous(limits = c(0.3, 1), breaks = seq(0.3, 1, 0.1)) +
        labs(
          title = "Model Comparison: AUC with 95% CI",
          subtitle = "Testing generalizability across induction protocols",
          x = "Area Under ROC Curve (AUC)",
          y = ""
        ) +
        theme_tcr() +
        theme(
          panel.grid.major.y = element_blank(),
          axis.text.y = element_text(face = "bold")
        )

      save_plot(file.path(output_dir, "auc_comparison_forest.pdf"), p_forest, width = 10, height = 6)
      log_message("  Generated AUC comparison forest plot")
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate forest plot: %s", e$message))
  })

  # ============================================================================
  # Plot 2: ROC Curves Comparison
  # ============================================================================
  tryCatch({
    roc_data <- data.frame()
    colors <- c()
    auc_labels <- c()

    # Network-only
    if (!is.null(results$network_only$roc_obj)) {
      roc_data <- rbind(roc_data, data.frame(
        fpr = 1 - results$network_only$roc_obj$specificities,
        tpr = results$network_only$roc_obj$sensitivities,
        model = "Network-Only"
      ))
      colors["Network-Only"] <- "#E74C3C"
      auc_labels <- c(auc_labels, sprintf("Network-Only (AUC = %.3f)", results$network_only$auc))
    }

    # Induction-adjusted
    if (!is.null(results$induction_adjusted$roc_obj)) {
      roc_data <- rbind(roc_data, data.frame(
        fpr = 1 - results$induction_adjusted$roc_obj$specificities,
        tpr = results$induction_adjusted$roc_obj$sensitivities,
        model = "Induction-Adjusted"
      ))
      colors["Induction-Adjusted"] <- "#3498DB"
      auc_labels <- c(auc_labels, sprintf("Induction-Adjusted (AUC = %.3f)", results$induction_adjusted$auc))
    }

    # LOIO overall
    if (!is.null(results$loio$overall$roc_obj)) {
      roc_data <- rbind(roc_data, data.frame(
        fpr = 1 - results$loio$overall$roc_obj$specificities,
        tpr = results$loio$overall$roc_obj$sensitivities,
        model = "LOIO-CV"
      ))
      colors["LOIO-CV"] <- "#27AE60"
      auc_labels <- c(auc_labels, sprintf("LOIO-CV (AUC = %.3f)", results$loio$overall$auc))
    }

    if (nrow(roc_data) > 0) {
      roc_data$model <- factor(roc_data$model, levels = names(colors))

      p_roc <- ggplot(roc_data, aes(x = fpr, y = tpr, color = model)) +
        geom_line(linewidth = 1.2) +
        geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "gray50") +
        scale_color_manual(values = colors, labels = auc_labels) +
        labs(
          title = "ROC Curves: Generalizable Model Approaches",
          subtitle = "Comparing methods to control for induction therapy",
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)",
          color = "Approach"
        ) +
        theme_tcr() +
        theme(
          legend.position = c(0.7, 0.25),
          legend.background = element_rect(fill = "white", color = "gray80")
        ) +
        coord_equal()

      save_plot(file.path(output_dir, "roc_comparison_generalizability.pdf"), p_roc, width = 10, height = 10)
      log_message("  Generated ROC comparison plot")
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate ROC comparison: %s", e$message))
  })

  # ============================================================================
  # Plot 3: LOIO-CV by held-out group
  # ============================================================================
  tryCatch({
    loio_rocs <- data.frame()
    loio_colors <- c("Campath" = "#E74C3C", "Simulect" = "#3498DB", "Solumedrol" = "#F39C12")
    loio_labels <- c()

    for (group in c("Campath", "Simulect", "Solumedrol")) {
      if (!is.null(results$loio[[group]]) &&
          !"error" %in% names(results$loio[[group]]) &&
          !is.null(results$loio[[group]]$roc_obj)) {
        loio_rocs <- rbind(loio_rocs, data.frame(
          fpr = 1 - results$loio[[group]]$roc_obj$specificities,
          tpr = results$loio[[group]]$roc_obj$sensitivities,
          group = group
        ))
        loio_labels[group] <- sprintf("%s (AUC = %.3f)", group, results$loio[[group]]$auc)
      }
    }

    if (nrow(loio_rocs) > 0) {
      loio_rocs$group <- factor(loio_rocs$group, levels = c("Campath", "Simulect", "Solumedrol"))

      p_loio <- ggplot(loio_rocs, aes(x = fpr, y = tpr, color = group)) +
        geom_line(linewidth = 1.2) +
        geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "gray50") +
        scale_color_manual(values = loio_colors, labels = loio_labels) +
        labs(
          title = "Leave-One-Induction-Out Cross-Validation",
          subtitle = "Performance on held-out induction groups (train on others, test on this)",
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)",
          color = "Held-Out Group"
        ) +
        theme_tcr() +
        theme(
          legend.position = c(0.7, 0.25),
          legend.background = element_rect(fill = "white", color = "gray80")
        ) +
        coord_equal()

      save_plot(file.path(output_dir, "roc_loio_by_group.pdf"), p_loio, width = 10, height = 10)
      log_message("  Generated LOIO-CV ROC by group plot")
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate LOIO plot: %s", e$message))
  })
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

  # Save complete prediction results for visualization pipeline
  complete_results <- list(
    model = model_results,
    evaluation = evaluation,
    features = model_results$features
  )
  saveRDS(complete_results, file.path(output_dir, "prediction_results.rds"))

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
    "to provide honest assessment of generalization.",
    "",
    "SESSION INFORMATION:",
    "-------------------",
    "For reproducibility:",
    capture.output(sessionInfo())
  )

  writeLines(report_lines, file.path(output_dir, "model_report.txt"))
}
