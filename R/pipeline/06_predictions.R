# ==============================================================================
# PIPELINE STEP 06: PREDICTIVE MODELING AND BENCHMARKING
# ==============================================================================
#
# This module handles:
# - Feature selection with EPV (Events Per Variable) constraints
# - Elastic net regularization for small n prediction
# - Leave-one-patient-out cross-validation (LOPO)
# - ROC analysis and calibration assessment
# - Feature importance ranking
# - Model benchmarking with tidymodels (Random Forest, XGBoost, Elastic Net)
# - Bayesian hyperparameter optimization
# - HLA feature contribution evaluation
#
# Depends on: R/core/utils.R, glmnet, pROC, tidymodels, ranger, xgboost
# Inputs: unified_graph_metrics.rds
# Outputs: Model objects, ROC curves, feature importance, benchmarking results
#
# ==============================================================================

# Set global seed for reproducibility
PREDICTION_SEED <- 42

# ==============================================================================
# MAIN PREDICTION FUNCTION
# ==============================================================================

#' Run predictive modeling with ML safeguards
#'
#' Builds prediction models using multiple algorithms (Elastic Net, Random Forest,
#' XGBoost) with EPV-based feature selection and proper nested cross-validation.
#' Feature selection occurs INSIDE each CV fold to prevent information leakage.
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @return List with model results, predictions, and diagnostics
#' @export
run_predictions <- function(cfg, unified_df) {
  set.seed(PREDICTION_SEED)

  log_message("STEP 06: PREDICTIVE MODELING (Multi-Model Comparison)")
  log_message("═══════════════════════════════════════════════════════")

  # Create output directory
  output_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Prepare modeling data
  log_message("[1/5] Preparing data for modeling...")
  model_data <- prepare_model_data(cfg, unified_df)

  if (is.null(model_data) || nrow(model_data) < 20) {
    log_warning("Insufficient data for predictive modeling")
    return(list(error = "Insufficient data"))
  }

  # Get candidate features (feature selection now happens INSIDE CV loop)
  log_message("[2/5] Identifying candidate features...")
  candidate_features <- get_candidate_features(model_data, cfg)

  if (length(candidate_features) < 2) {
    log_warning("Too few candidate features available for modeling")
    return(list(error = "Insufficient features"))
  }

  log_message(sprintf("  %d candidate features available for selection within CV folds",
                      length(candidate_features)))

  # ===========================================================================
  # TRAIN MULTIPLE MODELS WITH PROPER NESTED CV
  # ===========================================================================
  log_message("[3/5] Training models with LOOCV (proper nested CV)...")
  log_message("  NOTE: Feature selection occurs INSIDE each CV fold to prevent leakage")

  # Define which models to train
  models_to_train <- cfg$predictions$models %||% c("elastic_net", "random_forest", "xgboost")

  all_model_results <- list()

  # Train Elastic Net
  if ("elastic_net" %in% models_to_train) {
    log_message("  Training Elastic Net...")
    all_model_results$elastic_net <- train_elastic_net(model_data, candidate_features, cfg)
    all_model_results$elastic_net$model_type <- "Elastic Net"
  }

  # Train Random Forest
  if ("random_forest" %in% models_to_train) {
    log_message("  Training Random Forest...")
    all_model_results$random_forest <- train_random_forest_nested(model_data, candidate_features, cfg)
    all_model_results$random_forest$model_type <- "Random Forest"
  }

  # Train XGBoost
  if ("xgboost" %in% models_to_train) {
    log_message("  Training XGBoost...")
    all_model_results$xgboost <- train_xgboost_nested(model_data, candidate_features, cfg)
    all_model_results$xgboost$model_type <- "XGBoost"
  }

  # ===========================================================================
  # COMPARE MODELS AND SELECT BEST
  # ===========================================================================
  log_message("[4/5] Comparing model performance...")

  model_comparison <- compare_nested_cv_models(all_model_results, model_data, cfg)

  best_model_name <- model_comparison$best_model
  best_model_results <- all_model_results[[best_model_name]]

  log_message(sprintf("  Best model: %s (AUC = %.3f)",
                      best_model_results$model_type,
                      model_comparison$comparison$auc[model_comparison$comparison$model == best_model_name]))

  # Use best model for final evaluation
  model_results <- best_model_results
  model_results$all_models <- all_model_results
  model_results$comparison <- model_comparison

  # Evaluate and save
  log_message("[5/5] Evaluating model performance...")
  evaluation <- evaluate_model(model_results, model_data, output_dir, cfg)

  # NOTE (2026-11-16): a block here used to flip the stored cv_predictions whenever
  # pROC auto-detected direction ">", i.e. whenever higher predicted risk went with
  # Stable patients. That is best-orientation selection using the outcome labels, and
  # because the flipped vector was then persisted by save_prediction_results() below,
  # every downstream consumer (07_hla_analysis.R, 08_longitudinal.R, every figure)
  # inherited an inverted vector that no later check could detect. Removed. Predictions
  # are now stored exactly as the model produced them, and an anti-predictive model
  # reports an AUC below 0.5 instead of its mirror image.
  flip_diag <- diagnose_prediction_orientation(model_results$y_true,
                                               model_results$cv_predictions)
  if (isTRUE(flip_diag$anti_predictive)) {
    log_warning(sprintf(
      "  ANTI-PREDICTIVE: held-out predictions are inversely associated with outcome (AUC %.4f, cor %.3f). Not flipping.",
      flip_diag$auc_natural, flip_diag$cor_pred_outcome))
  }
  model_results$orientation_diagnostic <- flip_diag

  # Generate comparison visualizations
  generate_model_comparison_plots(model_comparison, all_model_results, output_dir, cfg)

  # Save results
  save_prediction_results(model_results, evaluation, output_dir)

  log_message(sprintf("  CV-AUC: %.3f, Brier Score: %.3f",
                      evaluation$cv_auc, evaluation$brier_score))

  # Construct patient_predictions for downstream bimodal investigation
  patient_predictions <- tryCatch({
    valid <- !is.na(model_results$cv_predictions)
    tibble::tibble(
      sample_id = model_results$sample_ids[valid],
      predicted_prob = model_results$cv_predictions[valid],
      actual_outcome = model_results$y_true[valid],
      status_3mo = factor(ifelse(model_results$y_true[valid] == 1, "Non-Stable", "Stable"),
                          levels = c("Stable", "Non-Stable"))
    )
  }, error = function(e) {
    log_warning(sprintf("Could not construct patient_predictions: %s", e$message))
    NULL
  })

  list(
    model = model_results,
    evaluation = evaluation,
    features = model_results$features,
    patient_predictions = patient_predictions,
    optimal_threshold = evaluation$optimal_threshold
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
      induction_simulect = as.integer(tolower(induction) == "simulect"),
      # =======================================================================
      # ETIOLOGY DUMMY VARIABLES
      # =======================================================================
      # Merge small groups (PKD + Other → Other_PKD) for adequate sample size
      # Reference category: Other_PKD (merged)
      # =======================================================================
      etiology_merged = ifelse(
        etiology_category %in% c("PKD", "Other"), "Other_PKD",
        as.character(etiology_category)
      ),
      etiology_hypertension = as.integer(etiology_merged == "Hypertension"),
      etiology_diabetes = as.integer(etiology_merged == "Diabetes"),
      etiology_immune_reactive = as.integer(etiology_merged == "Immune-Reactive")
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

  # Etiology distribution
  if ("etiology_merged" %in% names(model_df)) {
    etiology_tab <- table(model_df$etiology_merged)
    etiology_str <- paste(names(etiology_tab), etiology_tab, sep = "=", collapse = ", ")
    log_message(sprintf("  Etiology (merged): %s", etiology_str))
  }

  # Age summary
  if ("age" %in% names(model_df) && sum(!is.na(model_df$age)) > 0) {
    log_message(sprintf("  Age: mean=%.1f, range=[%.0f, %.0f]",
                        mean(model_df$age, na.rm = TRUE),
                        min(model_df$age, na.rm = TRUE),
                        max(model_df$age, na.rm = TRUE)))
  }

  # Calculate EPV with new event count
  min_events <- min(n_stable, n_nonstable)
  max_features <- floor(min_events / 5)
  log_message(sprintf("  EPV calculation: %d events -> up to %d features allowed",
                      min_events, max_features))

  model_df
}

#' Get candidate features for model selection
#'
#' Returns all candidate features that could be selected during CV.
#' Actual selection happens INSIDE each CV fold to prevent leakage.
#'
#' IMPORTANT: Uses SIZE-NORMALIZED metrics only to avoid sequencing artifacts.
#' Raw n_nodes, log_n_nodes, and n_communities are EXCLUDED as they reflect
#' sequencing depth rather than biological signal.
#'
#' @param model_df Modeling dataframe
#' @param cfg Configuration
#' @return Vector of candidate feature names
get_candidate_features <- function(model_df, cfg) {

  log_message("  Identifying candidate features (size-normalized only)...")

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
    # ==========================================================================
    # SIZE-NORMALIZED RESIDUALS (regression-based correction)
    # ==========================================================================
    "modularity_resid", "density_resid", "mean_degree_resid",
    "giant_comp_frac_resid", "global_clust_coef_resid",
    "mean_local_clust_resid", "mean_local_clust_weighted_resid",
    "degree_entropy_resid", "degree_cv_resid", "degree_variance_resid",
    "mean_betweenness_resid", "max_betweenness_resid",
    "betweenness_centralization_resid", "global_efficiency_resid",
    "max_kcore_resid", "mean_kcore_resid", "frac_in_max_core_resid",
    "avg_path_length_resid", "diameter_resid",
    "mean_strength_resid", "sd_strength_resid",
    "mean_edge_weight_resid", "strength_cv_resid",
    "sd_degree_resid", "n_components_resid",

    # ==========================================================================
    # NULL MODEL Z-SCORES (comparison to random networks)
    # These measure how much the observed network deviates from random expectation
    # ==========================================================================
    "z_modularity",           # Higher = more modular than random
    "z_transitivity",         # Higher = more clustered than random
    "z_mean_path_length",     # Higher = longer paths than random (less efficient)
    "z_mean_local_clustering", # Higher = more local clustering than random
    "z_n_communities",        # Higher = more communities than random
    "z_giant_comp_frac",      # Higher = larger giant component than random

    # ==========================================================================
    # PROPORTION-BASED METRICS (inherently less size-dependent)
    # ==========================================================================
    "global_clust_coef",      # Clustering coefficient - local property

    # ==========================================================================
    # DRTC (Donor-Reactive T Cell) METRICS
    # Biological signal, not sequencing artifacts
    # ==========================================================================
    "CD8_DRTC_fraction", "CD4_DRTC_fraction",
    "CD8_DRTC_connectivity", "CD4_DRTC_connectivity",
    "assortativity_drtc",     # DRTC mixing pattern

    # Residualized DRTC metrics (if DRTC also scales with size)
    "CD8_DRTC_fraction_resid", "CD4_DRTC_fraction_resid",
    "CD8_DRTC_connectivity_resid", "CD4_DRTC_connectivity_resid",
    # assortativity_drtc_resid removed: it was requested as a predictor here but
    # is not a column in unified_graph_metrics.csv and never was. Do not create it
    # -- stored *_resid come from a GAM fitted across every row including test
    # folds, so they are banned as model inputs. Residualise in-fold or not at all.

    # ==========================================================================
    # CLINICAL/TREATMENT VARIABLES
    # ==========================================================================
    "induction_campath",      # Dummy for Campath (T-cell depleting)
    "induction_simulect"      # Dummy for Simulect (IL-2R antagonist)
    # Note: solumedrol is reference category
  )

  # EXPLICITLY EXCLUDE size-confounded features (raw values scale with sequencing depth)
  excluded_features <- c(
    # Direct size measures
    "log_n_nodes", "n_nodes", "n_edges", "log_n_edges",

    # n_communities scales strongly with size even after residualization
    "n_communities", "n_communities_resid",

    # Raw metrics that weren't residualized but scale with size
    "modularity", "density", "mean_degree", "sd_degree",
    "mean_betweenness", "max_betweenness", "betweenness_centralization",
    "mean_local_clust", "mean_local_clust_weighted",
    "avg_path_length", "diameter", "global_efficiency",
    "degree_variance", "degree_cv", "degree_entropy",
    "mean_strength", "sd_strength", "mean_edge_weight",
    "strength_variance", "strength_cv",
    "max_kcore", "mean_kcore", "frac_in_max_core"
  )

  log_message("  EXCLUDED (sequencing artifacts): raw size-dependent metrics, n_nodes, n_edges")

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
    log_warning("  No valid candidate features after filtering!")
    return(character(0))
  }

  # NOTE: We DO NOT select features here anymore!
  # Feature selection happens INSIDE each CV fold to prevent leakage.
  # This function just returns ALL valid candidate features.

  log_message(sprintf("  Candidate features: %s", paste(available, collapse = ", ")))

  available
}

# ==============================================================================
# MODEL TRAINING
# ==============================================================================

#' Train elastic net model with PROPER cross-validation
#'
#' Predicts Non-Stable (Borderline + Reject) vs Stable
#'
#' CRITICAL FIX: Feature selection now occurs INSIDE each CV fold to prevent
#' information leakage. For each held-out patient, features are selected using
#' ONLY the training data (remaining patients).
#'
#' @param model_df Modeling dataframe
#' @param candidate_features All candidate feature names (not pre-selected)
#' @param cfg Configuration
#' @return List with model and CV predictions
train_elastic_net <- function(model_df, candidate_features, cfg) {

  # Binary outcome: 1 = NonStable (Borderline + Reject), 0 = Stable
  y <- as.integer(model_df$outcome == "NonStable")

  # Store sample IDs for LOOCV
  sample_ids <- model_df$sample_id

  # EPV constraint
  n_events <- min(sum(y == 0), sum(y == 1))
  max_features <- max(2, floor(n_events / 5))

  log_message(sprintf("  EPV constraint: max %d features per fold", max_features))
  log_message("  Feature selection occurs INSIDE each CV fold (no selection leakage)")

  # ===========================================================================
  # CROSS-VALIDATION SCHEME
  # ===========================================================================
  # Was leave-one-patient-out. LOOCV is unsafe here: the training class balance is
  # an affine function of the single held-out label, so the training base rate
  # anti-ranks that label and the reported AUC becomes the mirror image of a
  # near-chance model. Measured on this cohort, permuted labels through LOOCV
  # returned 0.705; through repeated stratified k-fold they return ~0.48-0.50.
  # See make_cv_folds() in R/core/utils.R for the derivation.
  cv_spec <- resolve_cv_scheme(cfg)
  folds <- make_cv_folds(y, scheme = cv_spec$scheme, k = cv_spec$k,
                         reps = cv_spec$reps, seed = PREDICTION_SEED)
  log_message(sprintf("  CV scheme: %s (k=%s, reps=%d)",
                      folds$scheme, folds$k, folds$reps))

  # Each observation is predicted once per repeat. Out-of-fold predictions are
  # averaged across repeats, and the per-repeat AUC spread is reported so the
  # sampling variability of the estimate is visible rather than implied.
  pred_mat <- matrix(NA_real_, nrow = nrow(model_df), ncol = folds$reps)
  cv_fold_features <- list()
  per_rep_auc <- rep(NA_real_, folds$reps)

  for (r in seq_len(folds$reps)) {
    assign_r <- folds$assignments[[r]]
    for (kk in sort(unique(assign_r))) {
      test_idx  <- which(assign_r == kk)
      train_idx <- which(assign_r != kk)
      train_df  <- model_df[train_idx, ]
      y_train   <- y[train_idx]

      if (length(unique(y_train)) < 2) next

      fold_features <- select_features_in_fold(
        train_df = train_df,
        candidate_features = candidate_features,
        max_features = max_features,
        cfg = cfg
      )
      if (length(fold_features) < 2) {
        fold_features <- candidate_features[1:min(max_features, length(candidate_features))]
      }
      cv_fold_features[[length(cv_fold_features) + 1]] <- fold_features

      X_train <- as.matrix(dplyr::select(train_df, dplyr::all_of(fold_features)))
      X_test  <- as.matrix(model_df[test_idx, fold_features, drop = FALSE])

      # Impute from TRAINING rows only.
      train_medians <- apply(X_train, 2, median, na.rm = TRUE)
      for (j in seq_len(ncol(X_train))) {
        X_train[is.na(X_train[, j]), j] <- train_medians[j]
        X_test[is.na(X_test[, j]), j]   <- train_medians[j]
      }

      set.seed(PREDICTION_SEED + 1000L * r + kk)
      fit <- tryCatch({
        glmnet::cv.glmnet(
          X_train, y_train,
          family = "binomial",
          alpha = 0.5,
          nfolds = min(5, length(y_train) - 1)
        )
      }, error = function(e) NULL)

      if (!is.null(fit)) {
        pred_mat[test_idx, r] <- as.numeric(
          predict(fit, newx = X_test, s = "lambda.min", type = "response"))
      }
    }
    ok_r <- !is.na(pred_mat[, r])
    if (sum(ok_r) > 5 && length(unique(y[ok_r])) == 2 &&
        stats::sd(pred_mat[ok_r, r]) > 0) {
      per_rep_auc[r] <- as.numeric(pROC::auc(
        pROC::roc(y[ok_r], pred_mat[ok_r, r], quiet = TRUE, direction = "<")))
    }
  }

  cv_predictions <- rowMeans(pred_mat, na.rm = TRUE)
  cv_predictions[is.nan(cv_predictions)] <- NA_real_

  log_message(sprintf("  Per-repeat AUC (direction pinned): %s",
                      paste(sprintf("%.3f", per_rep_auc), collapse = ", ")))
  log_message(sprintf("  Mean across repeats: %.4f (sd %.4f)",
                      mean(per_rep_auc, na.rm = TRUE), stats::sd(per_rep_auc, na.rm = TRUE)))

  # Report feature selection consistency across folds
  feature_counts <- table(unlist(cv_fold_features))
  log_message("  Feature selection frequency across CV folds:")
  for (f in names(sort(feature_counts, decreasing = TRUE))[1:min(5, length(feature_counts))]) {
    log_message(sprintf("    %s: selected in %d/%d folds (%.0f%%)",
                        f, feature_counts[f], length(cv_fold_features),
                        100 * feature_counts[f] / length(cv_fold_features)))
  }

  # Final model on all data (using most frequently selected features)
  # Select features that appeared in >50% of folds for final model
  stable_features <- names(feature_counts[feature_counts >= length(cv_fold_features) * 0.5])
  if (length(stable_features) < 2) {
    stable_features <- names(sort(feature_counts, decreasing = TRUE))[1:min(max_features, length(feature_counts))]
  }

  log_message(sprintf("  Final model features (appeared in >50%% of folds): %s",
                      paste(stable_features, collapse = ", ")))

  # Prepare final feature matrix
  X_final <- model_df %>%
    dplyr::select(dplyr::all_of(stable_features)) %>%
    as.matrix()

  for (j in 1:ncol(X_final)) {
    X_final[is.na(X_final[, j]), j] <- median(X_final[, j], na.rm = TRUE)
  }

  set.seed(PREDICTION_SEED)
  final_model <- tryCatch({
    glmnet::cv.glmnet(
      X_final, y,
      family = "binomial",
      alpha = 0.5,
      nfolds = 5
    )
  }, error = function(e) NULL)

  # Extract coefficients
  if (!is.null(final_model)) {
    coefs <- as.matrix(coef(final_model, s = "lambda.min"))
    coef_df <- tibble::tibble(
      feature = rownames(coefs),
      coefficient = as.vector(coefs)
    ) %>%
      dplyr::filter(feature != "(Intercept)", coefficient != 0) %>%
      dplyr::arrange(dplyr::desc(abs(coefficient)))
  } else {
    coef_df <- tibble::tibble(feature = character(), coefficient = numeric())
  }

  list(
    model = final_model,
    cv_predictions = cv_predictions,
    y_true = y,
    sample_ids = sample_ids,
    feature_matrix = X_final,
    features = stable_features,
    fold_features = cv_fold_features,
    feature_stability = feature_counts,
    coefficients = coef_df,
    cv_scheme = folds$scheme,
    cv_k = folds$k,
    cv_reps = folds$reps,
    per_rep_auc = per_rep_auc,
    cv_predictions_by_rep = pred_mat
  )
}


#' Train Random Forest with proper nested CV
#'
#' Uses the same EPV-based feature selection INSIDE each CV fold as elastic net,
#' ensuring fair comparison and no information leakage.
#'
#' @param model_df Modeling dataframe
#' @param candidate_features All candidate feature names
#' @param cfg Configuration
#' @return List with model and CV predictions
train_random_forest_nested <- function(model_df, candidate_features, cfg) {

  # Check if ranger is available

  if (!requireNamespace("ranger", quietly = TRUE)) {
    log_warning("    ranger package not installed, skipping Random Forest")
    return(list(
      cv_predictions = rep(NA, nrow(model_df)),
      y_true = as.integer(model_df$outcome == "NonStable"),
      error = "ranger not installed"
    ))
  }

  # Binary outcome: 1 = NonStable, 0 = Stable
  y <- as.integer(model_df$outcome == "NonStable")
  sample_ids <- model_df$sample_id

  # EPV constraint
  n_events <- min(sum(y == 0), sum(y == 1))
  max_features <- max(2, floor(n_events / 5))

  log_message(sprintf("    EPV constraint: max %d features per fold", max_features))

  # Was leave-one-patient-out. Replaced with repeated stratified k-fold so this
  # algorithm is compared with elastic net under the SAME scheme. Under the old
  # scheme the model comparison picked a winner by which.max over auto-direction
  # AUCs, which rewarded whichever algorithm was most strongly anti-correlated.
  cv_spec <- resolve_cv_scheme(cfg)
  folds <- make_cv_folds(y, scheme = cv_spec$scheme, k = cv_spec$k,
                         reps = cv_spec$reps, seed = PREDICTION_SEED)
  pred_mat <- matrix(NA_real_, nrow = nrow(model_df), ncol = folds$reps)
  cv_fold_features <- list()

  for (r in seq_len(folds$reps)) {
    assign_r <- folds$assignments[[r]]
    for (kk in sort(unique(assign_r))) {
      test_idx  <- which(assign_r == kk)
      train_idx <- which(assign_r != kk)
      train_df  <- model_df[train_idx, ]
      y_train   <- y[train_idx]
      if (length(unique(y_train)) < 2) next

      fold_features <- select_features_in_fold(
        train_df = train_df,
        candidate_features = candidate_features,
        max_features = max_features,
        cfg = cfg
      )
      if (length(fold_features) < 2) {
        fold_features <- candidate_features[1:min(max_features, length(candidate_features))]
      }
      cv_fold_features[[length(cv_fold_features) + 1]] <- fold_features

      X_train <- as.data.frame(dplyr::select(train_df, dplyr::all_of(fold_features)))
      X_test  <- as.data.frame(model_df[test_idx, fold_features, drop = FALSE])

      train_medians <- sapply(X_train, median, na.rm = TRUE)
      for (j in seq_along(fold_features)) {
        X_train[[j]][is.na(X_train[[j]])] <- train_medians[j]
        X_test[[j]][is.na(X_test[[j]])]   <- train_medians[j]
      }

      train_data <- X_train
      train_data$outcome <- factor(y_train, levels = c(0, 1))
      set.seed(PREDICTION_SEED + 1000L * r + kk)
      fit <- tryCatch({
        ranger::ranger(
          outcome ~ .,
          data = train_data,
          num.trees = 500,
          mtry = max(1, floor(sqrt(length(fold_features)))),
          min.node.size = 5,
          probability = TRUE,
          seed = PREDICTION_SEED + 1000L * r + kk
        )
      }, error = function(e) NULL)

      if (!is.null(fit)) {
        pred_mat[test_idx, r] <- predict(fit, data = X_test)$predictions[, "1"]
      }
    }
  }

  cv_predictions <- rowMeans(pred_mat, na.rm = TRUE)
  cv_predictions[is.nan(cv_predictions)] <- NA_real_

  # Report feature selection consistency
  feature_counts <- table(unlist(cv_fold_features))
  log_message("    Feature selection frequency across CV folds:")
  for (f in names(sort(feature_counts, decreasing = TRUE))[1:min(3, length(feature_counts))]) {
    log_message(sprintf("      %s: selected in %d/%d folds (%.0f%%)",
                        f, feature_counts[f], length(cv_fold_features),
                        100 * feature_counts[f] / length(cv_fold_features)))
  }

  # Final model with stable features
  stable_features <- names(feature_counts[feature_counts >= length(cv_fold_features) * 0.5])
  if (length(stable_features) < 2) {
    stable_features <- names(sort(feature_counts, decreasing = TRUE))[1:min(max_features, length(feature_counts))]
  }

  X_final <- model_df %>%
    dplyr::select(dplyr::all_of(stable_features)) %>%
    as.data.frame()

  for (j in seq_along(stable_features)) {
    X_final[[j]][is.na(X_final[[j]])] <- median(X_final[[j]], na.rm = TRUE)
  }

  X_final$outcome <- factor(y, levels = c(0, 1))

  set.seed(PREDICTION_SEED)
  final_model <- tryCatch({
    ranger::ranger(
      outcome ~ .,
      data = X_final,
      num.trees = 500,
      mtry = max(1, floor(sqrt(length(stable_features)))),
      min.node.size = 5,
      probability = TRUE,
      importance = "permutation",
      seed = PREDICTION_SEED
    )
  }, error = function(e) NULL)

  # Extract importance
  if (!is.null(final_model)) {
    imp <- final_model$variable.importance
    coef_df <- tibble::tibble(
      feature = names(imp),
      importance = as.vector(imp)
    ) %>%
      dplyr::arrange(dplyr::desc(importance))
  } else {
    coef_df <- tibble::tibble(feature = character(), importance = numeric())
  }

  # Store feature matrix for evaluation (consistent with elastic net)
  X_final_matrix <- model_df %>%
    dplyr::select(dplyr::all_of(stable_features)) %>%
    as.matrix()
  for (j in seq_along(stable_features)) {
    X_final_matrix[is.na(X_final_matrix[, j]), j] <- median(X_final_matrix[, j], na.rm = TRUE)
  }

  list(
    model = final_model,
    cv_predictions = cv_predictions,
    y_true = y,
    sample_ids = sample_ids,
    feature_matrix = X_final_matrix,
    features = stable_features,
    fold_features = cv_fold_features,
    feature_stability = feature_counts,
    importance = coef_df
  )
}


#' Train XGBoost with proper nested CV
#'
#' Uses the same EPV-based feature selection INSIDE each CV fold as elastic net,
#' ensuring fair comparison and no information leakage.
#'
#' @param model_df Modeling dataframe
#' @param candidate_features All candidate feature names
#' @param cfg Configuration
#' @return List with model and CV predictions
train_xgboost_nested <- function(model_df, candidate_features, cfg) {

  # Check if xgboost is available
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    log_warning("    xgboost package not installed, skipping XGBoost")
    return(list(
      cv_predictions = rep(NA, nrow(model_df)),
      y_true = as.integer(model_df$outcome == "NonStable"),
      error = "xgboost not installed"
    ))
  }

  # Binary outcome: 1 = NonStable, 0 = Stable
  y <- as.integer(model_df$outcome == "NonStable")
  sample_ids <- model_df$sample_id

  # EPV constraint
  n_events <- min(sum(y == 0), sum(y == 1))
  max_features <- max(2, floor(n_events / 5))

  log_message(sprintf("    EPV constraint: max %d features per fold", max_features))

  # Was leave-one-patient-out. Replaced with repeated stratified k-fold so all three
  # algorithms are compared under the SAME scheme. Under LOOCV this arm reported 0.688
  # against a permuted null of 0.597, with a natural-direction AUC of 0.312.
  cv_spec <- resolve_cv_scheme(cfg)
  folds <- make_cv_folds(y, scheme = cv_spec$scheme, k = cv_spec$k,
                         reps = cv_spec$reps, seed = PREDICTION_SEED)
  pred_mat <- matrix(NA_real_, nrow = nrow(model_df), ncol = folds$reps)
  cv_fold_features <- list()

  params <- list(
    objective = "binary:logistic",
    eval_metric = "auc",
    eta = 0.1,
    max_depth = 3,
    min_child_weight = 3,
    subsample = 0.8,
    colsample_bytree = 0.8
  )

  for (r in seq_len(folds$reps)) {
    assign_r <- folds$assignments[[r]]
    for (kk in sort(unique(assign_r))) {
      test_idx  <- which(assign_r == kk)
      train_idx <- which(assign_r != kk)
      train_df  <- model_df[train_idx, ]
      y_train   <- y[train_idx]
      if (length(unique(y_train)) < 2) next

      fold_features <- select_features_in_fold(
        train_df = train_df,
        candidate_features = candidate_features,
        max_features = max_features,
        cfg = cfg
      )
      if (length(fold_features) < 2) {
        fold_features <- candidate_features[1:min(max_features, length(candidate_features))]
      }
      cv_fold_features[[length(cv_fold_features) + 1]] <- fold_features

      X_train <- as.matrix(dplyr::select(train_df, dplyr::all_of(fold_features)))
      X_test  <- as.matrix(model_df[test_idx, fold_features, drop = FALSE])

      train_medians <- apply(X_train, 2, median, na.rm = TRUE)
      for (j in seq_len(ncol(X_train))) {
        X_train[is.na(X_train[, j]), j] <- train_medians[j]
        X_test[is.na(X_test[, j]), j]   <- train_medians[j]
      }

      dtrain <- xgboost::xgb.DMatrix(data = X_train, label = y_train)
      dtest  <- xgboost::xgb.DMatrix(data = X_test)

      set.seed(PREDICTION_SEED + 1000L * r + kk)
      fit <- tryCatch({
        suppressWarnings({
          xgboost::xgb.train(params = params, data = dtrain, nrounds = 100, verbose = 0)
        })
      }, error = function(e) NULL)

      if (!is.null(fit)) {
        pred_mat[test_idx, r] <- as.numeric(predict(fit, dtest))
      }
    }
  }

  cv_predictions <- rowMeans(pred_mat, na.rm = TRUE)
  cv_predictions[is.nan(cv_predictions)] <- NA_real_

  # Report feature selection consistency
  feature_counts <- table(unlist(cv_fold_features))
  log_message("    Feature selection frequency across CV folds:")
  for (f in names(sort(feature_counts, decreasing = TRUE))[1:min(3, length(feature_counts))]) {
    log_message(sprintf("      %s: selected in %d/%d folds (%.0f%%)",
                        f, feature_counts[f], length(cv_fold_features),
                        100 * feature_counts[f] / length(cv_fold_features)))
  }

  # Final model with stable features
  stable_features <- names(feature_counts[feature_counts >= length(cv_fold_features) * 0.5])
  if (length(stable_features) < 2) {
    stable_features <- names(sort(feature_counts, decreasing = TRUE))[1:min(max_features, length(feature_counts))]
  }

  X_final <- model_df %>%
    dplyr::select(dplyr::all_of(stable_features)) %>%
    as.matrix()

  for (j in 1:ncol(X_final)) {
    X_final[is.na(X_final[, j]), j] <- median(X_final[, j], na.rm = TRUE)
  }

  dtrain_final <- xgboost::xgb.DMatrix(data = X_final, label = y)

  params <- list(
    objective = "binary:logistic",
    eval_metric = "auc",
    eta = 0.1,
    max_depth = 3,
    min_child_weight = 3,
    subsample = 0.8,
    colsample_bytree = 0.8
  )

  set.seed(PREDICTION_SEED)
  final_model <- tryCatch({
    suppressWarnings({
      xgboost::xgb.train(
        params = params,
        data = dtrain_final,
        nrounds = 100,
        verbose = 0
      )
    })
  }, error = function(e) NULL)

  # Extract importance
  if (!is.null(final_model)) {
    imp <- xgboost::xgb.importance(model = final_model)
    coef_df <- tibble::tibble(
      feature = imp$Feature,
      importance = imp$Gain
    ) %>%
      dplyr::arrange(dplyr::desc(importance))
  } else {
    coef_df <- tibble::tibble(feature = character(), importance = numeric())
  }

  # Store feature matrix for evaluation (consistent with elastic net)
  feature_matrix <- model_df %>%
    dplyr::select(dplyr::all_of(stable_features)) %>%
    as.matrix()
  for (j in 1:ncol(feature_matrix)) {
    feature_matrix[is.na(feature_matrix[, j]), j] <- median(feature_matrix[, j], na.rm = TRUE)
  }

  list(
    model = final_model,
    cv_predictions = cv_predictions,
    y_true = y,
    sample_ids = sample_ids,
    feature_matrix = feature_matrix,
    features = stable_features,
    fold_features = cv_fold_features,
    feature_stability = feature_counts,
    importance = coef_df
  )
}


#' Compare models from nested CV
#'
#' Compares CV predictions from multiple models and determines the best one.
#'
#' @param all_model_results List of model results
#' @param cfg Configuration; supplies modeling$primary_algorithm. The reported model is
#'   PRESPECIFIED rather than chosen by which.max over AUCs computed on the same
#'   out-of-fold predictions used to evaluate them.
#' @param model_data Original modeling data
#' @return List with comparison results and best model name
compare_nested_cv_models <- function(all_model_results, model_data, cfg = NULL) {

  comparison_results <- lapply(names(all_model_results), function(model_name) {
    res <- all_model_results[[model_name]]

    # Skip if error
    if (!is.null(res$error)) {
      return(data.frame(
        model = model_name,
        model_type = res$model_type %||% model_name,
        auc = NA,
        auc_ci_lower = NA,
        auc_ci_upper = NA,
        pr_auc = NA,
        n_features = 0,
        status = "failed"
      ))
    }

    # Calculate AUC
    valid_idx <- !is.na(res$cv_predictions)
    if (sum(valid_idx) < 10) {
      return(data.frame(
        model = model_name,
        model_type = res$model_type %||% model_name,
        auc = NA,
        auc_ci_lower = NA,
        auc_ci_upper = NA,
        pr_auc = NA,
        n_features = length(res$features),
        status = "insufficient_predictions"
      ))
    }

    roc_obj <- tryCatch({
      # Direction pinned: higher predictor value must mean the event class.
      # The previous best-orientation flip here fed which.max() below, so the most
      # strongly ANTI-correlated algorithm won the model comparison. Removed.
      pROC::roc(
        response = res$y_true[valid_idx],
        predictor = res$cv_predictions[valid_idx],
        quiet = TRUE,
        direction = "<"
      )
    }, error = function(e) NULL)

    if (is.null(roc_obj)) {
      return(data.frame(
        model = model_name,
        model_type = res$model_type %||% model_name,
        auc = NA,
        auc_ci_lower = NA,
        auc_ci_upper = NA,
        pr_auc = NA,
        n_features = length(res$features),
        status = "roc_failed"
      ))
    }

    auc_val <- as.numeric(pROC::auc(roc_obj))
    auc_ci <- tryCatch(pROC::ci.auc(roc_obj), error = function(e) c(NA, NA, NA))

    # Calculate PR-AUC
    pr_auc <- tryCatch({
      PRROC::pr.curve(
        scores.class0 = res$cv_predictions[valid_idx & res$y_true == 1],
        scores.class1 = res$cv_predictions[valid_idx & res$y_true == 0]
      )$auc.integral
    }, error = function(e) NA)

    data.frame(
      model = model_name,
      model_type = res$model_type %||% model_name,
      auc = auc_val,
      auc_ci_lower = auc_ci[1],
      auc_ci_upper = auc_ci[3],
      pr_auc = pr_auc,
      n_features = length(res$features),
      status = "success"
    )
  })

  comparison_df <- do.call(rbind, comparison_results)

  # Find best model by AUC
  valid_models <- comparison_df$status == "success" & !is.na(comparison_df$auc)
  if (any(valid_models)) {
    # S6. Selecting the reported model by which.max over three AUCs computed on the
    # SAME out-of-fold predictions is selection on the evaluation set, and it carries
    # a winner's curse that no cross-validation inside the arms can correct. With a
    # spread of ~0.18 across algorithms and pairwise prediction agreement near 0.57,
    # the "winner" here is mostly noise, and the headline model silently changed from
    # Elastic Net to Random Forest on the first corrected run. Prespecify instead.
    prespecified <- if (is.null(cfg)) "Elastic Net" else (cfg$modeling$primary_algorithm %||% "Elastic Net")
    # comparison_df$model holds snake_case keys (elastic_net) while $model_type holds the
    # display name (Elastic Net). Accept either spelling in config, case-insensitively.
    norm <- function(x) gsub("[^a-z]", "", tolower(x))
    pre_idx <- which(norm(comparison_df$model[valid_models]) == norm(prespecified) |
                     norm(comparison_df$model_type[valid_models]) == norm(prespecified))
    if (length(pre_idx) == 1) {
      best_idx <- pre_idx
      log_message(sprintf("  Primary model is PRESPECIFIED as %s (AUC = %.3f). Other algorithms are reported as a sensitivity analysis, not ranked.",
                          prespecified, comparison_df$auc[valid_models][best_idx]))
    } else {
      best_idx <- which.max(comparison_df$auc[valid_models])
      log_warning(sprintf("  Prespecified algorithm '%s' not available; falling back to the highest AUC, which is selection on the evaluation set.",
                          prespecified))
    }
    best_model <- comparison_df$model[valid_models][best_idx]
  } else {
    best_model <- names(all_model_results)[1]
  }

  # Log comparison
  log_message("  Model Comparison (LOOCV):")
  for (i in 1:nrow(comparison_df)) {
    if (comparison_df$status[i] == "success") {
      marker <- if (comparison_df$model[i] == best_model) " *** BEST ***" else ""
      log_message(sprintf("    %s: AUC=%.3f (95%% CI: %.3f-%.3f), PR-AUC=%.3f, %d features%s",
                          comparison_df$model_type[i],
                          comparison_df$auc[i],
                          comparison_df$auc_ci_lower[i],
                          comparison_df$auc_ci_upper[i],
                          comparison_df$pr_auc[i],
                          comparison_df$n_features[i],
                          marker))
    } else {
      log_message(sprintf("    %s: FAILED (%s)",
                          comparison_df$model_type[i],
                          comparison_df$status[i]))
    }
  }

  list(
    comparison = comparison_df,
    best_model = best_model
  )
}


#' Generate model comparison visualizations
#'
#' Creates plots comparing all models from nested CV.
#'
#' @param model_comparison Comparison results
#' @param all_model_results List of all model results
#' @param output_dir Output directory
generate_model_comparison_plots <- function(model_comparison, all_model_results, output_dir, cfg = NULL) {

  comparison_df <- model_comparison$comparison %>%
    dplyr::filter(status == "success")

  if (nrow(comparison_df) == 0) {
    log_warning("  No successful models to plot")
    return(invisible(NULL))
  }

  # 1. AUC Comparison Bar Plot
  tryCatch({
    comparison_df <- comparison_df %>%
      dplyr::mutate(
        is_best = model == model_comparison$best_model,
        label = sprintf("%.3f\n(%.3f-%.3f)", auc, auc_ci_lower, auc_ci_upper)
      )

    p_auc <- ggplot2::ggplot(comparison_df,
                              ggplot2::aes(x = stats::reorder(model_type, auc),
                                           y = auc, fill = is_best)) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = auc_ci_lower, ymax = auc_ci_upper),
                              width = 0.2) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", auc)),
                         hjust = -0.1, size = 4) +
      ggplot2::scale_fill_manual(values = tryCatch(get_colors("boolean", cfg),
                                                    error = function(e) c("TRUE" = "#2166ac", "FALSE" = "#b2182b")),
                                  guide = "none") +
      ggplot2::coord_flip() +
      ggplot2::labs(
        title = "Model Comparison: AUC-ROC",
        subtitle = "Repeated stratified k-fold CV with nested feature selection",
        x = NULL,
        y = "Cross-Validated AUC"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        panel.grid.major.y = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold")
      ) +
      ggplot2::ylim(0, min(1.15, max(comparison_df$auc, na.rm = TRUE) * 1.15))

    ggplot2::ggsave(file.path(output_dir, "model_comparison_auc.pdf"),
                    p_auc, width = 8, height = 5)
    log_message("  Saved model comparison AUC plot")
  }, error = function(e) {
    log_warning(sprintf("  Could not create AUC comparison plot: %s", e$message))
  })

  # 2. Combined ROC Curves
  tryCatch({
    roc_data_list <- lapply(names(all_model_results), function(name) {
      res <- all_model_results[[name]]
      if (!is.null(res$error) || all(is.na(res$cv_predictions))) return(NULL)

      valid_idx <- !is.na(res$cv_predictions)
      # Use auto-detect for direction (consistent with evaluate_model)
      roc_obj <- pROC::roc(
        response = res$y_true[valid_idx],
        predictor = res$cv_predictions[valid_idx],
        quiet = TRUE, direction = "<")

      data.frame(
        sensitivity = roc_obj$sensitivities,
        specificity = roc_obj$specificities,
        model = res$model_type %||% name
      )
    })

    roc_data <- dplyr::bind_rows(roc_data_list[!sapply(roc_data_list, is.null)])

    if (nrow(roc_data) > 0) {
      # Add AUC to legend
      roc_data <- roc_data %>%
        dplyr::left_join(
          comparison_df %>% dplyr::select(model_type, auc) %>%
            dplyr::rename(model = model_type),
          by = "model"
        ) %>%
        dplyr::mutate(model_label = sprintf("%s (AUC=%.3f)", model, auc)) %>%
        dplyr::arrange(model_label, 1 - specificity, sensitivity)

      p_roc <- ggplot2::ggplot(roc_data,
                                ggplot2::aes(x = 1 - specificity, y = sensitivity,
                                             color = model_label)) +
        ggplot2::geom_step(direction = "vh", linewidth = 1) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
        ggplot2::scale_color_brewer(palette = "Set1") +
        ggplot2::labs(
          title = "ROC Curves: Model Comparison",
          subtitle = "LOOCV with EPV-Based Feature Selection (No Leakage)",
          x = "False Positive Rate (1 - Specificity)",
          y = "True Positive Rate (Sensitivity)",
          color = "Model"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          legend.position = "bottom",
          legend.direction = "vertical",
          plot.title = ggplot2::element_text(face = "bold")
        ) +
        ggplot2::coord_equal()

      ggplot2::ggsave(file.path(output_dir, "model_comparison_roc.pdf"),
                      p_roc, width = 8, height = 8)
      log_message("  Saved ROC comparison plot")
    }
  }, error = function(e) {
    log_warning(sprintf("  Could not create ROC comparison plot: %s", e$message))
  })

  # 3. Feature Importance Comparison
  tryCatch({
    importance_list <- lapply(names(all_model_results), function(name) {
      res <- all_model_results[[name]]
      if (!is.null(res$error)) return(NULL)

      # Get importance/coefficients
      if (!is.null(res$coefficients) && nrow(res$coefficients) > 0) {
        imp_df <- res$coefficients %>%
          dplyr::mutate(
            model = res$model_type %||% name,
            importance = if ("coefficient" %in% names(.)) abs(coefficient) else importance
          ) %>%
          dplyr::select(feature, importance, model)
        return(imp_df)
      } else if (!is.null(res$importance) && nrow(res$importance) > 0) {
        imp_df <- res$importance %>%
          dplyr::mutate(model = res$model_type %||% name) %>%
          dplyr::select(feature, importance, model)
        return(imp_df)
      }
      return(NULL)
    })

    importance_df <- dplyr::bind_rows(importance_list[!sapply(importance_list, is.null)])

    if (nrow(importance_df) > 0) {
      # Get top features across all models
      top_features <- importance_df %>%
        dplyr::group_by(feature) %>%
        dplyr::summarise(max_imp = max(importance, na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(dplyr::desc(max_imp)) %>%
        dplyr::slice_head(n = 10) %>%
        dplyr::pull(feature)

      importance_plot_df <- importance_df %>%
        dplyr::filter(feature %in% top_features) %>%
        dplyr::mutate(feature = factor(feature, levels = rev(top_features)))

      p_imp <- ggplot2::ggplot(importance_plot_df,
                                ggplot2::aes(x = feature, y = importance, fill = model)) +
        ggplot2::geom_col(position = "dodge", width = 0.7) +
        ggplot2::scale_fill_brewer(palette = "Set1") +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Feature Importance Comparison",
          subtitle = "Top 10 features across all models",
          x = NULL,
          y = "Importance",
          fill = "Model"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_text(face = "bold")
        )

      ggplot2::ggsave(file.path(output_dir, "model_comparison_importance.pdf"),
                      p_imp, width = 10, height = 7)
      log_message("  Saved feature importance comparison plot")
    }
  }, error = function(e) {
    log_warning(sprintf("  Could not create importance comparison plot: %s", e$message))
  })

  invisible(NULL)
}


#' Select features within a single CV fold (NO LEAKAGE)
#'
#' This function performs feature selection using ONLY the training data,
#' ensuring no information from the held-out test sample leaks into the process.
#'
#' @param train_df Training dataframe (excludes held-out patient)
#' @param candidate_features Vector of candidate feature names
#' @param max_features Maximum features to select (EPV constraint)
#' @param cfg Configuration
#' @return Vector of selected feature names
select_features_in_fold <- function(train_df, candidate_features, max_features, cfg) {

  # Filter to available features with sufficient data
  available <- candidate_features[candidate_features %in% names(train_df)]

  # Remove features with too many NAs
max_na <- cfg$modeling$max_na_fraction %||% 0.30
  available <- available[sapply(available, function(f) {
    mean(is.na(train_df[[f]])) <= max_na
  })]

  # Remove features with zero variance IN TRAINING DATA
  available <- available[sapply(available, function(f) {
    v <- var(train_df[[f]], na.rm = TRUE)
    !is.na(v) && v > 1e-10
  })]

  if (length(available) == 0) {
    return(character(0))
  }

  # Select top features by univariate association IN TRAINING DATA ONLY
  if (length(available) > max_features) {
    univariate_p <- sapply(available, function(f) {
      tryCatch({
        wilcox.test(train_df[[f]] ~ train_df$outcome)$p.value
      }, error = function(e) 1)
    })

    available <- available[order(univariate_p)][1:max_features]
  }

  available
}

# ==============================================================================
# MODEL EVALUATION
# ==============================================================================

#' Evaluate model performance
#' @param model_results Model results from train_elastic_net
#' @param model_df Original modeling data
#' @param output_dir Output directory
#' @return List with evaluation metrics
evaluate_model <- function(model_results, model_df, output_dir, cfg = NULL) {
  predictions <- model_results$cv_predictions
  y_true <- model_results$y_true

  # Remove NAs
  valid <- !is.na(predictions)
  predictions <- predictions[valid]
  y_true <- y_true[valid]

  # ROC analysis on the CV predictions, with direction PINNED.
  # Higher predicted probability must mean the event class (NonStable, y = 1). The
  # previous block flipped predictions to 1 - p whenever that was not true, which
  # also contaminated every metric computed below from `predictions`: Brier, Cox
  # calibration, the Youden threshold, sensitivity and specificity. Removed.
  roc_obj <- pROC::roc(y_true, predictions, quiet = TRUE, direction = "<")

  orientation <- diagnose_prediction_orientation(y_true, predictions)
  if (isTRUE(orientation$anti_predictive)) {
    log_warning(sprintf(
      "  ANTI-PREDICTIVE: AUC %.4f is below chance (cor(pred,outcome) = %.3f). Reporting as-is.",
      orientation$auc_natural, orientation$cor_pred_outcome))
  }

  cv_auc <- as.numeric(pROC::auc(roc_obj))

  # AUC confidence interval
  ci_auc <- pROC::ci.auc(roc_obj)

  # Brier score (calibration)
  brier_score <- mean((predictions - y_true)^2)

  # Calibration slope and intercept (Cox calibration).
  #
  # These must be estimated by regressing the outcome on the LOGIT of the
  # predicted probability, not on the probability itself. Only on the logit
  # scale do "intercept = 0" and "slope = 1" denote perfect calibration, which
  # is how both model_report.txt and the manuscript label them. Regressing on
  # the raw probability returns an arbitrarily scaled slope -- it is what
  # produced the uninterpretable intercept -10.556 / slope 16.543 previously
  # reported for the primary cohort.
  cal_eps <- 1e-6
  cal_logit <- qlogis(pmin(pmax(predictions, cal_eps), 1 - cal_eps))

  cal_model <- tryCatch({
    glm(y_true ~ cal_logit, family = binomial())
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

        # These are APPARENT, in-sample feature AUCs. No hold-out, no selection
        # correction. They were previously oriented twice using the outcome: the
        # feature was multiplied by sign(coefficient) from a model fitted on all
        # patients, and then scored with pROC's auto-direction on top. Every value
        # was therefore >= 0.5 by construction. For mean_kcore_resid, whose
        # coefficient the elastic net shrank to exactly zero, coef_sign fell through
        # to its default of 1, so the stored direction label and the stored AUC
        # contradicted each other. Both orientation fixes removed; direction is pinned.
        tryCatch({
          roc_feat <- pROC::roc(y_true, feat_vals, quiet = TRUE, direction = "<")
          auc_feat <- as.numeric(pROC::auc(roc_feat))
          individual_rocs[[feat]] <- list(
            roc = roc_feat,
            auc = auc_feat,
            ci = pROC::ci.auc(roc_feat),
            direction = if (auc_feat > 0.5) "Higher = Risk" else "Higher = Protective",
            in_sample = TRUE
          )
        }, error = function(e) NULL)
      }
    }

    log_message("  Individual feature AUCs (APPARENT, in-sample, direction pinned):")
    for (feat in names(individual_rocs)) {
      log_message(sprintf("    %s: %.3f", feat, individual_rocs[[feat]]$auc))
    }
  }

  # Generate plots (including combined ROC comparison)
  generate_prediction_plots(roc_obj, predictions, y_true, output_dir,
                            individual_rocs = individual_rocs, cv_auc = cv_auc, cfg = cfg)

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
    individual_rocs = individual_rocs,
    # Was `direction_corrected = TRUE`, a hard-coded literal that downstream code could
    # read as a guarantee. Predictions are no longer reoriented, so report what is true.
    direction_pinned = TRUE,       # pROC called with direction = "<"
    orientation = orientation,     # includes anti_predictive flag and cor(pred, outcome)
    predictions_flipped = FALSE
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
                                       individual_rocs = NULL, cv_auc = NULL, cfg = NULL) {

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
      # Use config colors for model comparison
      model_cols <- tryCatch(get_colors("model", cfg),
                             error = function(e) c(Combined = "#2166ac", "Network-Only" = "#4393c3",
                                                   "Induction-Adjusted" = "#d6604d", "LOIO-CV" = "#1a9850"))
      feat_cols <- tryCatch(get_colors("feature", cfg),
                            error = function(e) c(Features = "#e41a1c", Network = "#377eb8",
                                                  Clinical = "#4daf4a", HLA = "#984ea3", Interaction = "#ff7f00"))
      colors <- c("Combined Model" = model_cols["Combined"])
      feature_colors <- unname(feat_cols[c("Features", "Network", "Clinical", "HLA", "Interaction")])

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
      roc_data <- roc_data[order(roc_data$model, roc_data$fpr, roc_data$tpr), ]

      # Create plot
      p <- ggplot(roc_data, aes(x = fpr, y = tpr, color = model, linetype = model)) +
        geom_step(direction = "vh", linewidth = 1.2) +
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
    geom_smooth(method = "loess", se = FALSE, color = tryCatch(get_gradient("sequential", cfg)["high"],
                                                               error = function(e) "#08306b")) +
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
    scale_fill_manual(values = tryCatch(get_colors("binary_outcome", cfg),
                                        error = function(e) c(Stable = "#4575b4", "Non-Stable" = "#d73027"))) +
    scale_color_manual(values = tryCatch(get_colors("binary_outcome", cfg),
                                         error = function(e) c(Stable = "#4575b4", "Non-Stable" = "#d73027"))) +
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
# ROBUSTNESS ANALYSIS: MODEL STABILITY AND GENERALIZABILITY
# ==============================================================================
#
# Since the primary model uses NETWORK-ONLY features (no induction therapy),
# the robustness analysis focuses on:
#
# 1. Bootstrap resampling - AUC stability and confidence intervals
# 2. Feature stability - How often are the same features selected across folds
# 3. Model type comparison - Consistency across RF, XGBoost, Elastic Net
# 4. Stratified analysis - Does network signal work within each induction group
# 5. Leave-one-induction-out - Generalization across protocols
#
# ==============================================================================

#' Run comprehensive robustness analysis
#'
#' Tests model stability and generalizability:
#' 1. Bootstrap resampling for AUC stability
#' 2. Feature stability analysis across CV folds
#' 3. Model type comparison (consistency across algorithms)
#' 4. Stratified analysis within induction groups
#' 5. Leave-one-induction-out validation
#'
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @return List with robustness analysis results
#' @export
run_robustness_analysis <- function(cfg, unified_df) {
  set.seed(PREDICTION_SEED)

  log_message("")
  log_message("═══════════════════════════════════════════════════════════════════════════")
  log_message("ROBUSTNESS ANALYSIS: MODEL STABILITY & GENERALIZABILITY")
  log_message("═══════════════════════════════════════════════════════════════════════════")
  log_message("")
  log_message("Goal: Assess stability and generalizability of network-based prediction model")
  log_message("Strategy: Bootstrap resampling, feature stability, and cross-protocol validation")
  log_message("")

  output_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels", "Robustness")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Prepare base data
  model_df <- prepare_model_data(cfg, unified_df)

  if (is.null(model_df) || nrow(model_df) < 20) {
    log_warning("Insufficient data for robustness analysis")
    return(list(error = "Insufficient data"))
  }

  # Get candidate features (same as main model)
  candidate_features <- get_candidate_features(model_df, cfg)

  results <- list()

  # ============================================================================
  # ANALYSIS 1: Bootstrap resampling for AUC stability
  # ============================================================================
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 1: Bootstrap resampling for AUC stability")
  log_message("────────────────────────────────────────────────────────────────")

  results$bootstrap <- run_bootstrap_analysis(model_df, candidate_features, cfg, n_boot = 100)

  # ============================================================================
  # ANALYSIS 2: Feature stability across CV folds
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 2: Feature stability across CV folds")
  log_message("────────────────────────────────────────────────────────────────")

  results$feature_stability <- analyze_feature_stability(model_df, candidate_features, cfg)

  # ============================================================================
  # ANALYSIS 3: Model type comparison (algorithm stability)
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 3: Model type comparison (RF vs XGBoost vs Elastic Net)")
  log_message("────────────────────────────────────────────────────────────────")

  results$model_comparison <- summarize_model_type_consistency(cfg, unified_df)

  # ============================================================================
  # ANALYSIS 4: Stratified analysis within induction groups
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 4: Stratified analysis by induction type")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests if network signal predicts outcomes within each protocol")

  results$stratified <- run_stratified_analysis(model_df, cfg, output_dir)

  # ============================================================================
  # ANALYSIS 5: Leave-one-induction-out cross-validation
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 5: Leave-one-induction-out validation")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests if model generalizes across different induction protocols")

  results$loio <- run_leave_induction_out_cv(model_df, cfg, output_dir)

  # ============================================================================
  # SHARED: Compute base LOOCV predictions (reused by analyses 6-12)
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("Computing base LOOCV predictions (shared across independence analyses)")
  log_message("────────────────────────────────────────────────────────────────")

  base_preds <- run_base_loocv_predictions(model_df, candidate_features, cfg)
  n_valid_preds <- sum(base_preds$valid)
  log_message(sprintf("  Base predictions computed: %d/%d valid", n_valid_preds, length(base_preds$predictions)))

  # Correct prediction direction: ensure higher = NonStable (consistent with main pipeline)
  # Direction is NOT corrected here any more. The downstream independence checks
  # (size, induction, age, etiology) correlate these predictions against covariates,
  # and a flip silently inverted the sign of every one of those correlations.
  bp_orientation <- diagnose_prediction_orientation(
    base_preds$y_true[base_preds$valid], base_preds$predictions[base_preds$valid])
  if (isTRUE(bp_orientation$anti_predictive)) {
    log_warning(sprintf(
      "  ANTI-PREDICTIVE base predictions (AUC %.4f). Independence-check correlations below are reported on the UNFLIPPED vector.",
      bp_orientation$auc_natural))
  }
  results$base_prediction_orientation <- bp_orientation

  # ============================================================================
  # ANALYSIS 6: Size independence of predictions
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 6: Size independence of model predictions")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests whether predicted probabilities correlate with network size")

  results$size_independence <- assess_size_independence(model_df, candidate_features, cfg,
                                                        base_predictions = base_preds)

  # ============================================================================
  # ANALYSIS 7: Induction independence of predictions
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 7: Induction independence of model predictions")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests whether predicted probabilities differ by induction type")

  results$induction_independence <- assess_induction_independence(model_df, candidate_features, cfg,
                                                                   base_predictions = base_preds)

  # ============================================================================
  # ANALYSIS 8: Etiology stratification
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 8: Stratified analysis by disease etiology")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests if network signal predicts outcomes within each etiology group")

  results$etiology_stratified <- run_etiology_stratified_analysis(model_df, cfg, output_dir)

  # ============================================================================
  # ANALYSIS 9: Leave-one-etiology-out cross-validation
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 9: Leave-one-etiology-out validation")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests if model generalizes across different disease etiologies")

  results$loeo <- run_leave_etiology_out_cv(model_df, cfg, output_dir)

  # ============================================================================
  # ANALYSIS 10: Etiology independence of predictions
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 10: Etiology independence of model predictions")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests whether predicted probabilities differ by disease etiology")

  results$etiology_independence <- assess_etiology_independence(model_df, candidate_features, cfg,
                                                                 base_predictions = base_preds)

  # ============================================================================
  # ANALYSIS 11: Comprehensive clinical confounder assessment
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 11: Comprehensive clinical confounder assessment")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Compares network-only vs clinical vs combined models (DeLong tests)")

  results$clinical_confounding <- assess_clinical_confounding(model_df, candidate_features, cfg, output_dir)

  # ============================================================================
  # ANALYSIS 12: Age independence of predictions
  # ============================================================================
  log_message("")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("ANALYSIS 12: Age independence of model predictions")
  log_message("────────────────────────────────────────────────────────────────")
  log_message("  Tests whether predicted probabilities correlate with patient age")

  results$age_independence <- assess_age_independence(model_df, candidate_features, cfg,
                                                       base_predictions = base_preds)

  # ============================================================================
  # Generate comparison report and plots
  # ============================================================================
  generate_robustness_report_updated(results, output_dir)
  generate_robustness_plots_updated(results, output_dir, cfg)
  generate_independence_plots(results, output_dir, cfg)

  log_message("")
  log_message("═══════════════════════════════════════════════════════════════════════════")
  log_message("ROBUSTNESS ANALYSIS COMPLETE")
  log_message("═══════════════════════════════════════════════════════════════════════════")

  results
}

#' Bootstrap resampling for AUC stability analysis
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @param n_boot Number of bootstrap iterations
#' @return Bootstrap analysis results
run_bootstrap_analysis <- function(model_df, candidate_features, cfg, n_boot = 100) {
  log_message(sprintf("  Running %d bootstrap iterations...", n_boot))

  # Binary outcome
  y <- as.integer(model_df$outcome == "NonStable")
  n <- nrow(model_df)

  # EPV constraint
  n_events <- min(sum(y == 0), sum(y == 1))
  max_features <- max(2, floor(n_events / 5))

  bootstrap_aucs <- numeric(n_boot)
  bootstrap_features <- list()

  for (b in 1:n_boot) {
    set.seed(PREDICTION_SEED + b)

    # Bootstrap sample (with replacement)
    boot_idx <- sample(1:n, n, replace = TRUE)
    boot_df <- model_df[boot_idx, ]
    boot_y <- y[boot_idx]

    # Select features in this bootstrap sample
    boot_features <- tryCatch({
      select_features_in_fold(
        train_df = boot_df,
        candidate_features = candidate_features,
        max_features = max_features,
        cfg = cfg
      )
    }, error = function(e) character(0))

    if (length(boot_features) < 2) {
      bootstrap_aucs[b] <- NA
      next
    }

    bootstrap_features[[b]] <- boot_features

    # Prepare feature matrix
    X_boot <- boot_df %>%
      dplyr::select(dplyr::all_of(boot_features)) %>%
      as.matrix()

    # Impute NAs
    for (j in 1:ncol(X_boot)) {
      X_boot[is.na(X_boot[, j]), j] <- median(X_boot[, j], na.rm = TRUE)
    }

    # Fit model
    fit <- tryCatch({
      glmnet::cv.glmnet(X_boot, boot_y, family = "binomial", alpha = 0.5, nfolds = 5)
    }, error = function(e) NULL)

    if (is.null(fit)) {
      bootstrap_aucs[b] <- NA
      next
    }

    # OOB AUC (samples not in bootstrap)
    oob_idx <- setdiff(1:n, unique(boot_idx))
    if (length(oob_idx) < 5) {
      bootstrap_aucs[b] <- NA
      next
    }

    X_oob <- model_df[oob_idx, boot_features, drop = FALSE] %>% as.matrix()
    for (j in 1:ncol(X_oob)) {
      X_oob[is.na(X_oob[, j]), j] <- median(X_boot[, j], na.rm = TRUE)
    }

    oob_pred <- predict(fit, newx = X_oob, s = "lambda.min", type = "response")[, 1]
    oob_y <- y[oob_idx]

    bootstrap_aucs[b] <- tryCatch({
      as.numeric(pROC::auc(pROC::roc(oob_y, oob_pred, quiet = TRUE, direction = "<")))
    }, error = function(e) NA)
  }

  # Calculate statistics
  valid_aucs <- bootstrap_aucs[!is.na(bootstrap_aucs)]

  if (length(valid_aucs) >= 10) {
    mean_auc <- mean(valid_aucs)
    sd_auc <- sd(valid_aucs)
    ci_lower <- quantile(valid_aucs, 0.025)
    ci_upper <- quantile(valid_aucs, 0.975)

    log_message(sprintf("  Bootstrap AUC: %.3f (SD = %.3f)", mean_auc, sd_auc))
    log_message(sprintf("  95%% CI: [%.3f, %.3f]", ci_lower, ci_upper))
    log_message(sprintf("  Successful iterations: %d/%d", length(valid_aucs), n_boot))
  } else {
    mean_auc <- NA
    sd_auc <- NA
    ci_lower <- NA
    ci_upper <- NA
    log_warning("  Insufficient valid bootstrap iterations")
  }

  list(
    aucs = bootstrap_aucs,
    mean_auc = mean_auc,
    sd_auc = sd_auc,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    n_valid = length(valid_aucs),
    features_selected = bootstrap_features
  )
}

#' Analyze feature stability across CV folds
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @return Feature stability analysis results
analyze_feature_stability <- function(model_df, candidate_features, cfg) {
  log_message("  Analyzing feature selection consistency across LOOCV folds...")

  # Train elastic net to get fold-wise feature selection
  y <- as.integer(model_df$outcome == "NonStable")
  n_events <- min(sum(y == 0), sum(y == 1))
  max_features <- max(2, floor(n_events / 5))

  n_folds <- nrow(model_df)
  fold_features <- list()

  for (i in 1:n_folds) {
    train_idx <- setdiff(1:n_folds, i)
    train_df <- model_df[train_idx, ]

    fold_features[[i]] <- select_features_in_fold(
      train_df = train_df,
      candidate_features = candidate_features,
      max_features = max_features,
      cfg = cfg
    )
  }

  # Count feature frequencies
  all_features <- unlist(fold_features)
  feature_counts <- table(all_features)
  feature_freq <- data.frame(
    feature = names(feature_counts),
    count = as.integer(feature_counts),
    frequency = as.numeric(feature_counts) / n_folds
  ) %>%
    dplyr::arrange(dplyr::desc(count))

  # Stability metrics
  # Jaccard stability: average pairwise Jaccard similarity
  jaccard_vals <- c()
  for (i in 1:(n_folds - 1)) {
    for (j in (i + 1):n_folds) {
      f_i <- fold_features[[i]]
      f_j <- fold_features[[j]]
      if (length(f_i) > 0 && length(f_j) > 0) {
        jaccard <- length(intersect(f_i, f_j)) / length(union(f_i, f_j))
        jaccard_vals <- c(jaccard_vals, jaccard)
      }
    }
  }

  mean_jaccard <- if (length(jaccard_vals) > 0) mean(jaccard_vals) else NA

  # Features selected in >50% of folds are "stable"
  stable_features <- feature_freq$feature[feature_freq$frequency >= 0.5]

  log_message(sprintf("  Stable features (>50%% of folds): %d", length(stable_features)))
  if (length(stable_features) > 0) {
    log_message(sprintf("    %s", paste(stable_features, collapse = ", ")))
  }
  log_message(sprintf("  Mean Jaccard stability: %.3f", mean_jaccard))

  list(
    feature_frequencies = feature_freq,
    stable_features = stable_features,
    mean_jaccard = mean_jaccard,
    fold_features = fold_features
  )
}

#' Summarize model type consistency from main analysis
#' @param cfg Configuration
#' @param unified_df Unified dataframe
#' @return Model comparison summary
summarize_model_type_consistency <- function(cfg, unified_df) {
  # This function summarizes the model comparison that was done in run_predictions
  # It reads from saved results if available

  results_path <- file.path(cfg$paths$summary_dir, "PredictiveModels", "prediction_results.rds")

  if (file.exists(results_path)) {
    saved_results <- tryCatch(readRDS(results_path), error = function(e) NULL)

    if (!is.null(saved_results) && !is.null(saved_results$model$comparison)) {
      comparison <- saved_results$model$comparison$comparison

      log_message("  Model performance summary:")
      for (i in 1:nrow(comparison)) {
        log_message(sprintf("    %s: AUC = %.3f (%.3f - %.3f)",
                           comparison$model_type[i],
                           comparison$auc[i],
                           comparison$auc_ci_lower[i],
                           comparison$auc_ci_upper[i]))
      }

      # Calculate agreement metric: range of AUCs
      auc_range <- max(comparison$auc, na.rm = TRUE) - min(comparison$auc, na.rm = TRUE)
      log_message(sprintf("  AUC range across models: %.3f", auc_range))

      # Concordance: do all models agree on ranking?
      if (!is.null(saved_results$model$all_models)) {
        all_models <- saved_results$model$all_models
        concordance <- calculate_model_concordance(all_models)
        log_message(sprintf("  Prediction concordance (mean pairwise correlation): %.3f", concordance))
      } else {
        concordance <- NA
      }

      return(list(
        comparison = comparison,
        auc_range = auc_range,
        concordance = concordance,
        best_model = saved_results$model$comparison$best_model
      ))
    }
  }

  log_message("  Note: Run main prediction pipeline first to generate model comparison")
  list(comparison = NULL, auc_range = NA, concordance = NA)
}

#' Calculate concordance between model predictions
#' @param all_models List of model results
#' @return Mean pairwise correlation of predictions
calculate_model_concordance <- function(all_models) {
  predictions <- list()

  for (name in names(all_models)) {
    res <- all_models[[name]]
    if (!is.null(res$cv_predictions) && !all(is.na(res$cv_predictions))) {
      predictions[[name]] <- res$cv_predictions
    }
  }

  if (length(predictions) < 2) return(NA)

  # Calculate pairwise correlations
  correlations <- c()
  model_names <- names(predictions)

  for (i in 1:(length(model_names) - 1)) {
    for (j in (i + 1):length(model_names)) {
      pred_i <- predictions[[model_names[i]]]
      pred_j <- predictions[[model_names[j]]]
      valid <- !is.na(pred_i) & !is.na(pred_j)

      if (sum(valid) > 5) {
        corr <- cor(pred_i[valid], pred_j[valid], method = "spearman")
        correlations <- c(correlations, corr)
      }
    }
  }

  if (length(correlations) > 0) mean(correlations) else NA
}

#' Generate updated robustness report
#' @param results Robustness analysis results
#' @param output_dir Output directory
generate_robustness_report_updated <- function(results, output_dir) {
  lines <- c(
    "================================================================================",
    "ROBUSTNESS ANALYSIS REPORT: MODEL STABILITY & GENERALIZABILITY",
    sprintf("Generated: %s", Sys.time()),
    "================================================================================",
    "",
    "PURPOSE:",
    "  Assess stability and generalizability of network-based prediction model",
    "  Using size-normalized metrics (no induction therapy in model)",
    "",
    "================================================================================",
    "1. BOOTSTRAP RESAMPLING ANALYSIS",
    "================================================================================",
    ""
  )

  if (!is.null(results$bootstrap) && !is.na(results$bootstrap$mean_auc)) {
    lines <- c(lines,
      sprintf("Bootstrap AUC: %.3f (SD = %.3f)", results$bootstrap$mean_auc, results$bootstrap$sd_auc),
      sprintf("95%% Percentile CI: [%.3f, %.3f]", results$bootstrap$ci_lower, results$bootstrap$ci_upper),
      sprintf("Valid iterations: %d", results$bootstrap$n_valid),
      "",
      "Interpretation: Narrow CI indicates stable model performance"
    )
  } else {
    lines <- c(lines, "Bootstrap analysis not available or insufficient valid iterations")
  }

  lines <- c(lines,
    "",
    "================================================================================",
    "2. FEATURE STABILITY ANALYSIS",
    "================================================================================",
    ""
  )

  if (!is.null(results$feature_stability)) {
    lines <- c(lines,
      sprintf("Mean Jaccard stability: %.3f", results$feature_stability$mean_jaccard),
      sprintf("Stable features (>50%% of folds): %d", length(results$feature_stability$stable_features)),
      ""
    )

    if (length(results$feature_stability$stable_features) > 0) {
      lines <- c(lines, "Stable features:", paste("  -", results$feature_stability$stable_features))
    }

    lines <- c(lines,
      "",
      "Feature selection frequency:",
      sprintf("%-30s %s", "Feature", "Frequency")
    )

    top_features <- head(results$feature_stability$feature_frequencies, 10)
    for (i in 1:nrow(top_features)) {
      lines <- c(lines, sprintf("  %-28s %.1f%%",
                                 top_features$feature[i],
                                 100 * top_features$frequency[i]))
    }
  }

  lines <- c(lines,
    "",
    "================================================================================",
    "3. MODEL TYPE COMPARISON",
    "================================================================================",
    ""
  )

  if (!is.null(results$model_comparison$comparison)) {
    comp <- results$model_comparison$comparison
    for (i in 1:nrow(comp)) {
      lines <- c(lines, sprintf("  %s: AUC = %.3f (%.3f - %.3f)",
                                 comp$model_type[i], comp$auc[i],
                                 comp$auc_ci_lower[i], comp$auc_ci_upper[i]))
    }
    lines <- c(lines,
      "",
      sprintf("AUC range across models: %.3f", results$model_comparison$auc_range),
      sprintf("Prediction concordance: %.3f", results$model_comparison$concordance),
      "",
      {
        rng <- results$model_comparison$auc_range
        cnc <- results$model_comparison$concordance
        stable <- !is.na(rng) && !is.na(cnc) && rng < 0.05 && cnc > 0.8
        if (stable) {
          "Interpretation: Low AUC range and high concordance indicate algorithm stability"
        } else {
          sprintf(paste0("Interpretation: algorithms do NOT agree. AUC range %.3f ",
                         "(threshold <0.05) and concordance %.3f (threshold >0.8). ",
                         "Disagreement of this size means the reported AUC is ",
                         "algorithm-dependent, not a property of the features."),
                  rng, cnc)
        }
      }
    )
  }

  lines <- c(lines,
    "",
    "================================================================================",
    "4. STRATIFIED ANALYSIS (within induction groups)",
    "================================================================================",
    "",
    "Tests if network features predict outcomes WITHIN each protocol"
  )

  for (group in c("Campath", "Simulect", "Solumedrol")) {
    if (!is.null(results$stratified[[group]])) {
      r <- results$stratified[[group]]
      if (!"error" %in% names(r) && is.numeric(r$auc)) {
        lines <- c(lines,
          sprintf("  %s (n=%d, events=%d): AUC = %.3f (%.3f - %.3f)",
                  group, r$n, r$events, r$auc, r$ci_lower, r$ci_upper)
        )
      } else {
        lines <- c(lines,
          sprintf("  %s: %s", group, r$error %||% "Analysis not performed")
        )
      }
    }
  }

  lines <- c(lines,
    "",
    "================================================================================",
    "5. LEAVE-ONE-INDUCTION-OUT VALIDATION",
    "================================================================================",
    "",
    "Tests generalization: Train on 2 protocols, predict on held-out protocol"
  )

  for (group in c("Campath", "Simulect", "Solumedrol")) {
    if (!is.null(results$loio[[group]])) {
      r <- results$loio[[group]]
      if (!"error" %in% names(r) && is.numeric(r$auc)) {
        lines <- c(lines,
          sprintf("  Held-out %s (n_test=%d): AUC = %.3f (%.3f - %.3f)",
                  group, r$n_test, r$auc, r$ci_lower, r$ci_upper)
        )
      } else {
        lines <- c(lines, sprintf("  Held-out %s: %s", group, r$error %||% "Failed"))
      }
    }
  }

  if (!is.null(results$loio$overall) && is.numeric(results$loio$overall$auc)) {
    lines <- c(lines,
      "",
      sprintf("OVERALL LOIO-CV AUC: %.3f (%.3f - %.3f)",
              results$loio$overall$auc, results$loio$overall$ci_lower, results$loio$overall$ci_upper)
    )
  }

  # ===========================================================================
  # Section 6: Size Independence
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "6. SIZE INDEPENDENCE OF PREDICTIONS",
    "================================================================================",
    ""
  )

  if (!is.null(results$size_independence) && is.numeric(results$size_independence$pearson_r)) {
    si <- results$size_independence
    lines <- c(lines,
      sprintf("  Pearson r = %.3f (p = %.4f)", si$pearson_r, si$pearson_p),
      sprintf("  Spearman rho = %.3f (p = %.4f)", si$spearman_rho, si$spearman_p),
      sprintf("  R-squared (pred ~ size) = %.4f", si$r_squared),
      "",
      if (!is.na(si$pearson_p) && si$pearson_p < 0.05) {
        sprintf("  Interpretation: predictions ARE associated with network size (r = %.3f, p = %.4f)",
                si$pearson_r, si$pearson_p)
      } else {
        paste0("  Interpretation: no detectable association with network size. ",
               "Note this test cannot distinguish genuine size-independence from ",
               "absence of any signal, since a predictor carrying no information is ",
               "also uncorrelated with size.")
      }
    )
  } else {
    lines <- c(lines, "  Size independence analysis not available")
  }

  # ===========================================================================
  # Section 7: Induction Independence
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "7. INDUCTION INDEPENDENCE OF PREDICTIONS",
    "================================================================================",
    ""
  )

  if (!is.null(results$induction_independence) && is.numeric(results$induction_independence$kw_p)) {
    ii <- results$induction_independence
    lines <- c(lines,
      sprintf("  Kruskal-Wallis: chi-sq = %.2f, p = %.4f", ii$kw_statistic, ii$kw_p),
      sprintf("  Partial correlation (outcome-adjusted): rho = %.3f, p = %.4f",
              ii$partial_rho, ii$partial_p),
      "",
      "  Interpretation: Non-significant p indicates predictions are not induction-driven"
    )
  } else {
    lines <- c(lines, "  Induction independence analysis not available")
  }

  # ===========================================================================
  # Section 8: Etiology Stratification
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "8. ETIOLOGY STRATIFIED ANALYSIS (within etiology groups)",
    "================================================================================",
    "",
    "Tests if network features predict outcomes WITHIN each etiology group"
  )

  if (!is.null(results$etiology_stratified) && !"error" %in% names(results$etiology_stratified)) {
    for (group in c("Immune-Reactive", "Hypertension", "Diabetes", "Other_PKD")) {
      if (!is.null(results$etiology_stratified[[group]])) {
        r <- results$etiology_stratified[[group]]
        if (!"error" %in% names(r) && is.numeric(r$auc)) {
          lines <- c(lines,
            sprintf("  %s (n=%d, events=%d): AUC = %.3f (%.3f - %.3f)",
                    group, r$n, r$events, r$auc, r$ci_lower, r$ci_upper)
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
  } else {
    lines <- c(lines, "  Etiology stratified analysis not available")
  }

  # ===========================================================================
  # Section 9: Leave-One-Etiology-Out
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "9. LEAVE-ONE-ETIOLOGY-OUT VALIDATION",
    "================================================================================",
    "",
    "Tests generalization: Train on other etiologies, predict on held-out etiology"
  )

  if (!is.null(results$loeo) && !"error" %in% names(results$loeo)) {
    for (group in c("Immune-Reactive", "Hypertension", "Diabetes", "Other_PKD")) {
      if (!is.null(results$loeo[[group]])) {
        r <- results$loeo[[group]]
        if (!"error" %in% names(r) && is.numeric(r$auc)) {
          lines <- c(lines,
            sprintf("  Held-out %s (n_test=%d): AUC = %.3f (%.3f - %.3f)",
                    group, r$n_test, r$auc, r$ci_lower, r$ci_upper)
          )
        } else {
          lines <- c(lines, sprintf("  Held-out %s: %s", group, r$error %||% "Failed"))
        }
      }
    }

    if (!is.null(results$loeo$overall) && is.numeric(results$loeo$overall$auc)) {
      lines <- c(lines,
        "",
        sprintf("  OVERALL LOEO-CV AUC: %.3f (%.3f - %.3f)",
                results$loeo$overall$auc, results$loeo$overall$ci_lower, results$loeo$overall$ci_upper)
      )
    }
  } else {
    lines <- c(lines, "  LOEO analysis not available")
  }

  # ===========================================================================
  # Section 10: Etiology Independence
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "10. ETIOLOGY INDEPENDENCE OF PREDICTIONS",
    "================================================================================",
    ""
  )

  if (!is.null(results$etiology_independence) && is.numeric(results$etiology_independence$kw_p)) {
    ei <- results$etiology_independence
    lines <- c(lines,
      sprintf("  Kruskal-Wallis: chi-sq = %.2f, p = %.4f", ei$kw_statistic, ei$kw_p),
      sprintf("  Partial correlation (outcome-adjusted): rho = %.3f, p = %.4f",
              ei$partial_rho, ei$partial_p),
      "",
      "  Per-group predicted probabilities:"
    )
    if (!is.null(ei$group_summary)) {
      for (g in names(ei$group_summary)) {
        s <- ei$group_summary[[g]]
        lines <- c(lines, sprintf("    %s: mean = %.3f, median = %.3f (n=%d)",
                                   g, s["mean"], s["median"], s["n"]))
      }
    }
    lines <- c(lines,
      "",
      "  Interpretation: Non-significant p indicates predictions are not etiology-driven"
    )
  } else {
    lines <- c(lines, "  Etiology independence analysis not available")
  }

  # ===========================================================================
  # Section 11: Clinical Confounding Assessment
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "11. COMPREHENSIVE CLINICAL CONFOUNDER ASSESSMENT",
    "================================================================================",
    "",
    "Compares network-only vs clinical vs combined models (DeLong tests)"
  )

  if (!is.null(results$clinical_confounding) && !is.null(results$clinical_confounding$comparison)) {
    comp <- results$clinical_confounding$comparison
    lines <- c(lines, "",
      sprintf("%-30s %8s %20s %10s", "Model", "AUC", "95% CI", "DeLong p")
    )
    for (i in 1:nrow(comp)) {
      dp_str <- if (is.na(comp$DeLong_p[i])) "ref" else sprintf("%.4f", comp$DeLong_p[i])
      lines <- c(lines, sprintf("  %-28s %.3f    (%.3f - %.3f)    %s",
                                 comp$Model[i], comp$AUC[i],
                                 comp$CI_Lower[i], comp$CI_Upper[i], dp_str))
    }
    lines <- c(lines,
      "",
      "  Interpretation:",
      "  - If Network+Clinical AUC ~ Network-only AUC: network signal is independent",
      "  - If Clinical-only AUC << Network-only AUC: clinical factors alone are insufficient",
      "  - Non-significant DeLong p: no significant difference from network-only model"
    )
  } else {
    lines <- c(lines, "  Clinical confounding analysis not available")
  }

  # ===========================================================================
  # Section 12: Age Independence
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "12. AGE INDEPENDENCE OF PREDICTIONS",
    "================================================================================",
    ""
  )

  if (!is.null(results$age_independence) && is.numeric(results$age_independence$pearson_r)) {
    ai <- results$age_independence
    lines <- c(lines,
      sprintf("  Pearson r = %.3f (p = %.4f)", ai$pearson_r, ai$pearson_p),
      sprintf("  Spearman rho = %.3f (p = %.4f)", ai$spearman_rho, ai$spearman_p),
      sprintf("  R-squared (pred ~ age) = %.4f", ai$r_squared),
      sprintf("  Partial correlation (outcome-adjusted): rho = %.3f, p = %.4f",
              ai$partial_rho_outcome, ai$partial_p_outcome)
    )
    if (!is.na(ai$partial_rho_full)) {
      lines <- c(lines,
        sprintf("  Partial correlation (outcome + induction adjusted): rho = %.3f, p = %.4f",
                ai$partial_rho_full, ai$partial_p_full)
      )
    }
    lines <- c(lines,
      "",
      {
        pp <- ai$partial_p_full
        if (!is.null(pp) && !is.na(pp) && pp < 0.05) {
          sprintf(paste0("  Interpretation: predictions ARE age-associated after adjustment ",
                         "(partial rho = %.3f, p = %.4f). This is a confounder, not an ",
                         "independence result."), ai$partial_rho_full, pp)
        } else {
          "  Interpretation: no detectable age association after adjustment"
        }
      },
      "  Full partial correlation controls for age-induction confounding"
    )
  } else {
    lines <- c(lines, "  Age independence analysis not available")
  }

  # ===========================================================================
  # Summary
  # ===========================================================================
  lines <- c(lines,
    "",
    "================================================================================",
    "SUMMARY & RECOMMENDATIONS",
    "================================================================================",
    "",
    "Model stability is indicated by:",
    "  - Narrow bootstrap CI (SD < 0.10 is good)",
    "  - High Jaccard stability (>0.5 is good)",
    "  - Low AUC range across algorithms (<0.05 is good)",
    "  - High prediction concordance (>0.8 is good)",
    "  - Consistent LOIO-CV and LOEO-CV performance across groups",
    "",
    "Clinical independence is indicated by:",
    "  - Non-significant KW tests for induction and etiology",
    "  - Low correlations with age and network size",
    "  - Network-only AUC >= Network+Clinical AUC (DeLong tests)",
    "  - Clinical-only AUC << Network-only AUC",
    ""
  )

  writeLines(lines, file.path(output_dir, "robustness_report.txt"))
  log_message(sprintf("  Saved robustness report: %s", file.path(output_dir, "robustness_report.txt")))
}

#' Generate updated robustness plots
#' @param results Robustness analysis results
#' @param output_dir Output directory
generate_robustness_plots_updated <- function(results, output_dir, cfg = NULL) {

  # Plot 1: Bootstrap AUC distribution
  if (!is.null(results$bootstrap) && sum(!is.na(results$bootstrap$aucs)) > 10) {
    tryCatch({
      boot_df <- data.frame(auc = results$bootstrap$aucs[!is.na(results$bootstrap$aucs)])

      perf_grad <- tryCatch(get_gradient("performance", cfg),
                            error = function(e) c(low = "#d73027", mid = "#fee08b", high = "#1a9850"))
      p_boot <- ggplot2::ggplot(boot_df, ggplot2::aes(x = auc)) +
        ggplot2::geom_histogram(bins = 30, fill = perf_grad["high"], color = "white", alpha = 0.8) +
        ggplot2::geom_vline(xintercept = results$bootstrap$mean_auc,
                            color = perf_grad["low"], linewidth = 1.2, linetype = "solid") +
        ggplot2::geom_vline(xintercept = c(results$bootstrap$ci_lower, results$bootstrap$ci_upper),
                            color = perf_grad["low"], linewidth = 0.8, linetype = "dashed") +
        ggplot2::labs(
          title = "Bootstrap Distribution of AUC",
          subtitle = sprintf("Mean = %.3f, 95%% CI = [%.3f, %.3f]",
                             results$bootstrap$mean_auc,
                             results$bootstrap$ci_lower,
                             results$bootstrap$ci_upper),
          x = "Out-of-Bag AUC",
          y = "Count"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

      ggplot2::ggsave(file.path(output_dir, "bootstrap_auc_distribution.pdf"),
                      p_boot, width = 8, height = 5)
      log_message("  Saved bootstrap AUC distribution plot")
    }, error = function(e) {
      log_warning(sprintf("  Could not create bootstrap plot: %s", e$message))
    })
  }

  # Plot 2: Feature stability heatmap
  if (!is.null(results$feature_stability) && nrow(results$feature_stability$feature_frequencies) > 0) {
    tryCatch({
      freq_df <- head(results$feature_stability$feature_frequencies, 15) %>%
        dplyr::mutate(feature = factor(feature, levels = rev(feature)))

      p_feat <- ggplot2::ggplot(freq_df, ggplot2::aes(x = frequency, y = feature, fill = frequency)) +
        ggplot2::geom_col() +
        ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", color = "red") +
        ggplot2::scale_fill_gradient(
          low = tryCatch(get_gradient("heatmap", cfg)["low"], error = function(e) "#f7fbff"),
          high = tryCatch(get_gradient("heatmap", cfg)["high"], error = function(e) "#08306b")
        ) +
        ggplot2::labs(
          title = "Feature Selection Stability",
          subtitle = "Frequency of selection across LOOCV folds (red line = 50%)",
          x = "Selection Frequency",
          y = NULL,
          fill = "Freq"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold"),
          legend.position = "none"
        )

      ggplot2::ggsave(file.path(output_dir, "feature_stability.pdf"),
                      p_feat, width = 8, height = 6)
      log_message("  Saved feature stability plot")
    }, error = function(e) {
      log_warning(sprintf("  Could not create feature stability plot: %s", e$message))
    })
  }

  # Plot 3: LOIO-CV comparison (keep existing logic)
  generate_robustness_plots(results, output_dir, cfg)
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
    "assortativity_drtc"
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

  roc_obj <- pROC::roc(y_true[valid], predictions[valid], quiet = TRUE, direction = "<")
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

  roc_obj <- pROC::roc(y_true[valid], predictions[valid], quiet = TRUE, direction = "<")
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

    # S2. The univariate Wilcoxon screen used to run HERE, over the whole subgroup,
    # using every label including the ones later held out. At n = 12 to 34 that is the
    # dominant source of optimism: the best 2 of ~10 candidates are chosen on all the
    # labels and only the coefficients are then cross-validated. It is why Simulect
    # still read 0.889 at n = 18 after the fold structure was fixed. Selection now
    # happens inside each training fold.
    candidate_pool <- available

    if (length(available) < 2) {
      log_message(sprintf("    Insufficient features for %s", group))
      results[[group]] <- list(error = "Insufficient features", n = n_group, events = n_events)
      next
    }

    log_message(sprintf("    Candidate pool (%d): %s  [selected per fold]",
                        length(candidate_pool), paste(candidate_pool, collapse = ", ")))

    X <- group_df %>% select(all_of(candidate_pool)) %>% as.matrix()
    y <- as.integer(group_df$outcome == "NonStable")

    # S1 + S3. Two defects fixed here together.
    # (a) The loop was leave-one-patient-out within a subgroup of 12 to 34 patients,
    #     where the per-fold prevalence shift is 1/11 to 1/33 and therefore much
    #     larger than in the full cohort. This is what produced AUC 1.000 with a
    #     1.000-1.000 CI for Immune-Reactive (n=16) and Hypertension (n=13), both of
    #     which are perfect INVERSE classifiers, against 0.483 and 0.550 for the same
    #     patients under group hold-out.
    # (b) Median imputation ran once over the whole subgroup before the loop, so the
    #     held-out patient contributed to its own imputed values. Now done per fold
    #     from training rows only.
    st_spec <- resolve_cv_scheme(cfg)
    st_folds <- make_cv_folds(y, scheme = st_spec$scheme, k = st_spec$k,
                              reps = st_spec$reps, seed = PREDICTION_SEED)
    st_mat <- matrix(NA_real_, nrow = nrow(X), ncol = st_folds$reps)
    fold_sel <- list()

    for (r in seq_len(st_folds$reps)) {
      a_r <- st_folds$assignments[[r]]
      for (kk in sort(unique(a_r))) {
        te <- which(a_r == kk); tr <- which(a_r != kk)
        if (length(unique(y[tr])) < 2) next

        # S2: rank candidates on TRAINING rows only.
        fold_feats <- colnames(X)
        if (length(fold_feats) > max_features) {
          up <- sapply(fold_feats, function(f) tryCatch(
            wilcox.test(X[tr, f] ~ factor(y[tr]))$p.value, error = function(e) 1))
          fold_feats <- fold_feats[order(up)][1:max_features]
        }
        fold_sel[[length(fold_sel) + 1]] <- fold_feats

        Xtr <- X[tr, fold_feats, drop = FALSE]; Xte <- X[te, fold_feats, drop = FALSE]
        tr_med <- apply(Xtr, 2, median, na.rm = TRUE)
        for (j in seq_len(ncol(Xtr))) {
          Xtr[is.na(Xtr[, j]), j] <- tr_med[j]
          Xte[is.na(Xte[, j]), j] <- tr_med[j]
        }
        set.seed(PREDICTION_SEED + 1000L * r + kk)
        fit <- tryCatch({
          glmnet::cv.glmnet(Xtr, y[tr], family = "binomial", alpha = 0.5,
                            nfolds = min(5, length(tr) - 1))
        }, error = function(e) NULL)
        if (!is.null(fit)) {
          st_mat[te, r] <- as.numeric(
            predict(fit, newx = Xte, s = "lambda.min", type = "response"))
        }
      }
    }
    cv_predictions <- rowMeans(st_mat, na.rm = TRUE)
    cv_predictions[is.nan(cv_predictions)] <- NA_real_

    valid <- !is.na(cv_predictions)
    if (sum(valid) < 10) {
      results[[group]] <- list(error = "Model fitting failed", n = n_group, events = n_events)
      next
    }

    roc_obj <- pROC::roc(y[valid], cv_predictions[valid], quiet = TRUE, direction = "<")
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
      pROC::roc(y_test, predictions, quiet = TRUE, direction = "<")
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
    overall_roc <- pROC::roc(all_y, all_preds, quiet = TRUE, direction = "<")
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

# ==============================================================================
# SHARED LOOCV PREDICTION UTILITY
# ==============================================================================

#' Run base LOOCV predictions (shared across independence analyses)
#'
#' Runs the standard leave-one-patient-out cross-validation with elastic net
#' and returns per-patient predicted probabilities. Used by size independence,
#' induction independence, etiology independence, and age independence analyses
#' to avoid redundant computation.
#'
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @return List with predictions, y_true, and valid vectors
run_base_loocv_predictions <- function(model_df, candidate_features, cfg) {

  y <- as.integer(model_df$outcome == "NonStable")
  n_events <- min(sum(y == 0), sum(y == 1))
  max_features <- max(2, floor(n_events / 5))

  # Was leave-one-patient-out. This function is the shared source of base predictions
  # for every robustness analysis (size, induction, age, etiology independence), so the
  # base-rate leak propagated into all of them. Now repeated stratified k-fold.
  cv_spec <- resolve_cv_scheme(cfg)
  folds <- make_cv_folds(y, scheme = cv_spec$scheme, k = cv_spec$k,
                         reps = cv_spec$reps, seed = PREDICTION_SEED)

  pred_mat <- matrix(NA_real_, nrow = nrow(model_df), ncol = folds$reps)

  for (r in seq_len(folds$reps)) {
    assign_r <- folds$assignments[[r]]
    for (kk in sort(unique(assign_r))) {
      test_idx  <- which(assign_r == kk)
      train_idx <- which(assign_r != kk)
      train_df  <- model_df[train_idx, ]
      y_train   <- y[train_idx]
      if (length(unique(y_train)) < 2) next

      fold_features <- select_features_in_fold(train_df, candidate_features, max_features, cfg)
      if (length(fold_features) < 2) {
        fold_features <- candidate_features[1:min(max_features, length(candidate_features))]
      }

      X_train <- as.matrix(dplyr::select(train_df, dplyr::all_of(fold_features)))
      X_test  <- as.matrix(model_df[test_idx, fold_features, drop = FALSE])

      train_medians <- apply(X_train, 2, median, na.rm = TRUE)
      for (j in seq_len(ncol(X_train))) {
        X_train[is.na(X_train[, j]), j] <- train_medians[j]
        X_test[is.na(X_test[, j]), j]   <- train_medians[j]
      }

      set.seed(PREDICTION_SEED + 1000L * r + kk)
      fit <- tryCatch({
        glmnet::cv.glmnet(X_train, y_train, family = "binomial", alpha = 0.5,
                           nfolds = min(5, length(y_train) - 1))
      }, error = function(e) NULL)

      if (!is.null(fit)) {
        pred_mat[test_idx, r] <- as.numeric(
          predict(fit, newx = X_test, s = "lambda.min", type = "response"))
      }
    }
  }

  cv_predictions <- rowMeans(pred_mat, na.rm = TRUE)
  cv_predictions[is.nan(cv_predictions)] <- NA_real_

  # No direction correction. A flip here silently inverted the sign of every
  # downstream independence correlation.
  list(
    predictions = cv_predictions,
    y_true = y,
    valid = !is.na(cv_predictions),
    cv_scheme = folds$scheme,
    cv_predictions_by_rep = pred_mat
  )
}

# ==============================================================================
# SIZE INDEPENDENCE ASSESSMENT
# ==============================================================================

#' Assess whether model predictions are independent of network size
#'
#' Runs the main LOOCV prediction pipeline and correlates the resulting
#' predicted probabilities with log(n_nodes). If residualization was effective,
#' the correlation should be near zero.
#'
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @return List with correlation test results
assess_size_independence <- function(model_df, candidate_features, cfg,
                                     base_predictions = NULL) {

  # Use pre-computed predictions if available, otherwise compute
  if (!is.null(base_predictions)) {
    cv_predictions <- base_predictions$predictions
    y <- base_predictions$y_true
  } else {
    bp <- run_base_loocv_predictions(model_df, candidate_features, cfg)
    cv_predictions <- bp$predictions
    y <- bp$y_true
  }

  valid <- !is.na(cv_predictions) & !is.na(model_df$log_n_nodes)

  # Pearson and Spearman correlation with network size
  cor_pearson  <- cor.test(cv_predictions[valid], model_df$log_n_nodes[valid], method = "pearson")
  cor_spearman <- cor.test(cv_predictions[valid], model_df$log_n_nodes[valid], method = "spearman")

  # Linear model: predicted_prob ~ log_n_nodes
  lm_fit <- lm(cv_predictions[valid] ~ model_df$log_n_nodes[valid])
  lm_summary <- summary(lm_fit)

  log_message(sprintf("  Pearson r = %.3f (p = %.4f)", cor_pearson$estimate, cor_pearson$p.value))
  log_message(sprintf("  Spearman rho = %.3f (p = %.4f)", cor_spearman$estimate, cor_spearman$p.value))
  log_message(sprintf("  R-squared (pred ~ size) = %.4f", lm_summary$r.squared))

  list(
    predictions = cv_predictions,
    log_n_nodes = model_df$log_n_nodes,
    y_true = y,
    valid = valid,
    pearson_r = cor_pearson$estimate,
    pearson_p = cor_pearson$p.value,
    spearman_rho = cor_spearman$estimate,
    spearman_p = cor_spearman$p.value,
    r_squared = lm_summary$r.squared,
    lm_slope = coef(lm_fit)[2],
    lm_slope_p = lm_summary$coefficients[2, 4]
  )
}

# ==============================================================================
# INDUCTION INDEPENDENCE ASSESSMENT
# ==============================================================================

#' Assess whether model predictions are independent of induction therapy
#'
#' Runs the main LOOCV pipeline and tests whether predicted probabilities
#' differ across induction groups (Kruskal-Wallis), controlling for actual
#' outcome via a partial-correlation approach.
#'
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @return List with independence test results
assess_induction_independence <- function(model_df, candidate_features, cfg,
                                          base_predictions = NULL) {

  # Use pre-computed predictions if available, otherwise compute
  if (!is.null(base_predictions)) {
    cv_predictions <- base_predictions$predictions
    y <- base_predictions$y_true
  } else {
    bp <- run_base_loocv_predictions(model_df, candidate_features, cfg)
    cv_predictions <- bp$predictions
    y <- bp$y_true
  }

  # Define induction groups
  induction_group <- dplyr::case_when(
    model_df$induction_campath == 1  ~ "Campath",
    model_df$induction_simulect == 1 ~ "Simulect",
    TRUE ~ "Solumedrol"
  )

  valid <- !is.na(cv_predictions)

  # Kruskal-Wallis test: predicted probabilities across induction groups
  kw_test <- kruskal.test(cv_predictions[valid] ~ factor(induction_group[valid]))

  # Per-group summaries
  group_summary <- tapply(cv_predictions[valid], induction_group[valid], function(x) {
    c(mean = mean(x), median = median(x), sd = sd(x), n = length(x))
  })

  # Partial correlation: predictions vs induction, controlling for outcome
  # Using residuals from lm(prediction ~ outcome)
  resid_outcome <- residuals(lm(cv_predictions[valid] ~ y[valid]))
  # Convert induction to numeric for correlation
  ind_numeric <- as.numeric(factor(induction_group[valid]))
  partial_cor <- cor.test(resid_outcome, ind_numeric, method = "spearman")

  log_message(sprintf("  Kruskal-Wallis test: chi-sq = %.2f, p = %.4f",
                      kw_test$statistic, kw_test$p.value))
  for (g in names(group_summary)) {
    s <- group_summary[[g]]
    log_message(sprintf("    %s: mean = %.3f, median = %.3f, SD = %.3f (n=%d)",
                        g, s["mean"], s["median"], s["sd"], s["n"]))
  }
  log_message(sprintf("  Partial correlation (controlling for outcome): rho = %.3f, p = %.4f",
                      partial_cor$estimate, partial_cor$p.value))

  list(
    predictions = cv_predictions,
    induction_group = induction_group,
    y_true = y,
    valid = valid,
    kw_statistic = kw_test$statistic,
    kw_p = kw_test$p.value,
    group_summary = group_summary,
    partial_rho = partial_cor$estimate,
    partial_p = partial_cor$p.value
  )
}

# ==============================================================================
# ETIOLOGY STRATIFIED ANALYSIS (Analysis 8)
# ==============================================================================

#' Run stratified analysis within each etiology group
#'
#' Within-etiology LOOCV — tests if network signal predicts outcomes
#' within each etiology category independently. Mirrors the induction
#' stratified analysis but for disease etiology.
#'
#' @param model_df Prepared model data
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return Etiology stratified results
run_etiology_stratified_analysis <- function(model_df, cfg, output_dir) {
  results <- list()

  # Ensure etiology_merged column exists
  if (!"etiology_merged" %in% names(model_df)) {
    if ("etiology_category" %in% names(model_df)) {
      model_df$etiology_merged <- ifelse(
        as.character(model_df$etiology_category) %in% c("PKD", "Other"),
        "Other_PKD", as.character(model_df$etiology_category)
      )
    } else {
      log_warning("  No etiology data available for stratification")
      return(list(error = "No etiology data"))
    }
  }

  etiology_groups <- c("Immune-Reactive", "Hypertension", "Diabetes", "Other_PKD")

  for (group in etiology_groups) {
    group_df <- model_df %>% dplyr::filter(etiology_merged == group)
    n_group <- nrow(group_df)
    n_events <- sum(group_df$outcome == "NonStable")

    log_message(sprintf("  %s: n=%d, events=%d", group, n_group, n_events))

    if (n_group < 10 || n_events < 3) {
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

    # Filter by NA and variance
    available <- available[sapply(available, function(f) {
      mean(is.na(group_df[[f]])) <= 0.30 && var(group_df[[f]], na.rm = TRUE) > 0
    })]

    # EPV: relaxed to EPV=3 for small groups (justified by elastic net regularization)
    max_features <- max(2, floor(min(n_events, n_group - n_events) / 3))

    # S2. Same defect as run_stratified_analysis. This Wilcoxon screen used to run here,
    # over the whole etiology subgroup, using every label including the held-out ones.
    # Selection now happens inside each training fold. Note this function uses a /3 EPV
    # divisor where the induction version uses /5, so it admits MORE features on SMALLER
    # groups, which made it the more exposed of the two. The within-etiology AUCs of
    # exactly 1.000 at n = 16 and n = 13 came from here.

    if (length(available) < 2) {
      log_message(sprintf("    Insufficient features for %s", group))
      results[[group]] <- list(error = "Insufficient features", n = n_group, events = n_events)
      next
    }

    log_message(sprintf("    Candidate pool (%d): %s  [selected per fold]",
                        length(available), paste(available, collapse = ", ")))

    X <- group_df %>% dplyr::select(dplyr::all_of(available)) %>% as.matrix()
    y <- as.integer(group_df$outcome == "NonStable")

    # S1 + S3. Two defects fixed here together.
    # (a) The loop was leave-one-patient-out within a subgroup of 12 to 34 patients,
    #     where the per-fold prevalence shift is 1/11 to 1/33 and therefore much
    #     larger than in the full cohort. This is what produced AUC 1.000 with a
    #     1.000-1.000 CI for Immune-Reactive (n=16) and Hypertension (n=13), both of
    #     which are perfect INVERSE classifiers, against 0.483 and 0.550 for the same
    #     patients under group hold-out.
    # (b) Median imputation ran once over the whole subgroup before the loop, so the
    #     held-out patient contributed to its own imputed values. Now done per fold
    #     from training rows only.
    st_spec <- resolve_cv_scheme(cfg)
    st_folds <- make_cv_folds(y, scheme = st_spec$scheme, k = st_spec$k,
                              reps = st_spec$reps, seed = PREDICTION_SEED)
    st_mat <- matrix(NA_real_, nrow = nrow(X), ncol = st_folds$reps)
    fold_sel <- list()

    for (r in seq_len(st_folds$reps)) {
      a_r <- st_folds$assignments[[r]]
      for (kk in sort(unique(a_r))) {
        te <- which(a_r == kk); tr <- which(a_r != kk)
        if (length(unique(y[tr])) < 2) next

        # S2: rank candidates on TRAINING rows only.
        fold_feats <- colnames(X)
        if (length(fold_feats) > max_features) {
          up <- sapply(fold_feats, function(f) tryCatch(
            wilcox.test(X[tr, f] ~ factor(y[tr]))$p.value, error = function(e) 1))
          fold_feats <- fold_feats[order(up)][1:max_features]
        }
        fold_sel[[length(fold_sel) + 1]] <- fold_feats

        Xtr <- X[tr, fold_feats, drop = FALSE]; Xte <- X[te, fold_feats, drop = FALSE]
        tr_med <- apply(Xtr, 2, median, na.rm = TRUE)
        for (j in seq_len(ncol(Xtr))) {
          Xtr[is.na(Xtr[, j]), j] <- tr_med[j]
          Xte[is.na(Xte[, j]), j] <- tr_med[j]
        }
        set.seed(PREDICTION_SEED + 1000L * r + kk)
        fit <- tryCatch({
          glmnet::cv.glmnet(Xtr, y[tr], family = "binomial", alpha = 0.5,
                            nfolds = min(5, length(tr) - 1))
        }, error = function(e) NULL)
        if (!is.null(fit)) {
          st_mat[te, r] <- as.numeric(
            predict(fit, newx = Xte, s = "lambda.min", type = "response"))
        }
      }
    }
    cv_predictions <- rowMeans(st_mat, na.rm = TRUE)
    cv_predictions[is.nan(cv_predictions)] <- NA_real_

    valid <- !is.na(cv_predictions)
    if (sum(valid) < 8) {
      results[[group]] <- list(error = "Model fitting failed", n = n_group, events = n_events)
      next
    }

    # A constant prediction vector is not measured chance performance, it is the
    # absence of a model. pROC does not error on it; it quietly returns AUC 0.500
    # with a 0.500-0.500 CI, which then got pooled as if it were an estimate.
    if (stats::sd(cv_predictions[valid]) == 0) {
      log_warning(sprintf("    %s: predictions are constant (cv.glmnet selected an intercept-only lambda). AUC not estimable.", group))
      results[[group]] <- list(error = "not estimable: constant predictions",
                               n = n_group, events = n_events,
                               auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                               estimable = FALSE)
      next
    }

    roc_obj <- tryCatch({
      pROC::roc(y[valid], cv_predictions[valid], quiet = TRUE, direction = "<")
    }, error = function(e) NULL)

    if (is.null(roc_obj)) {
      results[[group]] <- list(error = "ROC computation failed", n = n_group,
                               events = n_events, estimable = FALSE)
      next
    }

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

# ==============================================================================
# LEAVE-ONE-ETIOLOGY-OUT CV (Analysis 9)
# ==============================================================================

#' Leave-one-etiology-out cross-validation
#'
#' Train on all patients except those in one etiology group, then test on
#' the held-out group. Tests if the prediction signal generalizes across
#' disease etiologies.
#'
#' @param model_df Prepared model data
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return LOEO-CV results
run_leave_etiology_out_cv <- function(model_df, cfg, output_dir) {
  results <- list()

  # Ensure etiology_merged column exists
  if (!"etiology_merged" %in% names(model_df)) {
    if ("etiology_category" %in% names(model_df)) {
      model_df$etiology_merged <- ifelse(
        as.character(model_df$etiology_category) %in% c("PKD", "Other"),
        "Other_PKD", as.character(model_df$etiology_category)
      )
    } else {
      log_warning("  No etiology data available for LOEO-CV")
      return(list(error = "No etiology data"))
    }
  }

  # Network features only (excluding induction and etiology)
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

  etiology_groups <- c("Immune-Reactive", "Hypertension", "Diabetes", "Other_PKD")

  for (held_out in etiology_groups) {
    train_df <- model_df %>% dplyr::filter(etiology_merged != held_out)
    test_df  <- model_df %>% dplyr::filter(etiology_merged == held_out)

    n_train <- nrow(train_df)
    n_test  <- nrow(test_df)

    log_message(sprintf("  Holding out %s: train=%d, test=%d", held_out, n_train, n_test))

    if (n_test < 5 || n_train < 20) {
      log_message(sprintf("    Skipping (insufficient samples)"))
      results[[held_out]] <- list(error = "Insufficient samples")
      next
    }

    # Prepare matrices
    X_train <- train_df %>% dplyr::select(dplyr::all_of(available)) %>% as.matrix()
    y_train <- as.integer(train_df$outcome == "NonStable")
    X_test  <- test_df %>% dplyr::select(dplyr::all_of(available)) %>% as.matrix()
    y_test  <- as.integer(test_df$outcome == "NonStable")

    # Impute NAs using training medians
    medians <- apply(X_train, 2, median, na.rm = TRUE)
    for (j in 1:ncol(X_train)) {
      X_train[is.na(X_train[, j]), j] <- medians[j]
      X_test[is.na(X_test[, j]), j]   <- medians[j]
    }

    set.seed(PREDICTION_SEED)
    fit <- tryCatch({
      glmnet::cv.glmnet(X_train, y_train, family = "binomial", alpha = 0.5,
                         nfolds = min(5, length(y_train) - 1))
    }, error = function(e) NULL)

    if (is.null(fit)) {
      results[[held_out]] <- list(error = "Model fitting failed")
      next
    }

    predictions <- predict(fit, newx = X_test, s = "lambda.min", type = "response")[, 1]

    # ROC
    roc_obj <- tryCatch({
      pROC::roc(y_test, predictions, quiet = TRUE, direction = "<")
    }, error = function(e) NULL)

    if (is.null(roc_obj)) {
      results[[held_out]] <- list(
        error = "ROC failed (likely single class in test set)",
        n_test = n_test,
        predictions = predictions,
        y_true = y_test
      )
      next
    }

    auc <- as.numeric(pROC::auc(roc_obj))
    ci  <- pROC::ci.auc(roc_obj)

    log_message(sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)", auc, ci[1], ci[3]))

    results[[held_out]] <- list(
      n_test = n_test,
      auc = auc,
      ci_lower = ci[1],
      ci_upper = ci[3],
      roc_obj = roc_obj,
      predictions = predictions,
      y_true = y_test
    )
  }

  # Calculate overall LOEO performance
  all_preds <- c()
  all_y <- c()
  for (g in etiology_groups) {
    if (!is.null(results[[g]]) && !"error" %in% names(results[[g]])) {
      all_preds <- c(all_preds, results[[g]]$predictions)
      all_y     <- c(all_y, results[[g]]$y_true)
    }
  }

  if (length(all_preds) > 10) {
    overall_roc <- pROC::roc(all_y, all_preds, quiet = TRUE, direction = "<")
    overall_auc <- as.numeric(pROC::auc(overall_roc))
    overall_ci  <- pROC::ci.auc(overall_roc)

    log_message(sprintf("  Overall LOEO-CV AUC: %.3f (95%% CI: %.3f - %.3f)",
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

# ==============================================================================
# ETIOLOGY INDEPENDENCE ASSESSMENT (Analysis 10)
# ==============================================================================

#' Assess whether model predictions are independent of disease etiology
#'
#' Tests whether predicted probabilities differ across etiology groups
#' (Kruskal-Wallis), controlling for actual outcome via partial correlation.
#' Mirrors assess_induction_independence() for etiology.
#'
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @param base_predictions Pre-computed LOOCV predictions (optional)
#' @return List with independence test results
assess_etiology_independence <- function(model_df, candidate_features, cfg,
                                         base_predictions = NULL) {

  # Use pre-computed predictions if available, otherwise compute
  if (!is.null(base_predictions)) {
    cv_predictions <- base_predictions$predictions
    y <- base_predictions$y_true
  } else {
    bp <- run_base_loocv_predictions(model_df, candidate_features, cfg)
    cv_predictions <- bp$predictions
    y <- bp$y_true
  }

  # Ensure etiology_merged column exists
  if (!"etiology_merged" %in% names(model_df)) {
    if ("etiology_category" %in% names(model_df)) {
      model_df$etiology_merged <- ifelse(
        as.character(model_df$etiology_category) %in% c("PKD", "Other"),
        "Other_PKD", as.character(model_df$etiology_category)
      )
    } else {
      log_warning("  No etiology data available for independence test")
      return(list(error = "No etiology data"))
    }
  }

  etiology_group <- model_df$etiology_merged
  valid <- !is.na(cv_predictions) & !is.na(etiology_group)

  # Kruskal-Wallis test: predicted probabilities across etiology groups
  kw_test <- kruskal.test(cv_predictions[valid] ~ factor(etiology_group[valid]))

  # Per-group summaries
  group_summary <- tapply(cv_predictions[valid], etiology_group[valid], function(x) {
    c(mean = mean(x), median = median(x), sd = sd(x), n = length(x))
  })

  # Partial correlation: predictions vs etiology, controlling for outcome
  resid_outcome <- residuals(lm(cv_predictions[valid] ~ y[valid]))
  etio_numeric  <- as.numeric(factor(etiology_group[valid]))
  partial_cor   <- cor.test(resid_outcome, etio_numeric, method = "spearman")

  log_message(sprintf("  Kruskal-Wallis test: chi-sq = %.2f, p = %.4f",
                      kw_test$statistic, kw_test$p.value))
  for (g in names(group_summary)) {
    s <- group_summary[[g]]
    log_message(sprintf("    %s: mean = %.3f, median = %.3f, SD = %.3f (n=%d)",
                        g, s["mean"], s["median"], s["sd"], s["n"]))
  }
  log_message(sprintf("  Partial correlation (controlling for outcome): rho = %.3f, p = %.4f",
                      partial_cor$estimate, partial_cor$p.value))

  list(
    predictions = cv_predictions,
    etiology_group = etiology_group,
    y_true = y,
    valid = valid,
    kw_statistic = kw_test$statistic,
    kw_p = kw_test$p.value,
    group_summary = group_summary,
    partial_rho = partial_cor$estimate,
    partial_p = partial_cor$p.value
  )
}

# ==============================================================================
# COMPREHENSIVE CLINICAL CONFOUNDER ASSESSMENT (Analysis 11)
# ==============================================================================

#' Assess clinical confounding by comparing model variants
#'
#' Compares 6 model variants to quantify the incremental contribution of
#' clinical factors (induction, etiology, age) vs network features. Uses
#' DeLong tests for paired ROC comparison.
#'
#' Models:
#' 1. Network-only (top EPV-constrained network metrics)
#' 2. Network + Induction
#' 3. Network + Etiology
#' 4. Network + Age
#' 5. Network + All Clinical
#' 6. Clinical-only (induction + etiology + age)
#'
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @param output_dir Output directory
#' @return List with model comparison results
assess_clinical_confounding <- function(model_df, candidate_features, cfg, output_dir) {

  y <- as.integer(model_df$outcome == "NonStable")
  n_events <- min(sum(y == 0), sum(y == 1))
  max_network_features <- max(2, floor(n_events / 5))

  # Select top network features by univariate association
  network_only_candidates <- candidate_features[
    !candidate_features %in% c("induction_campath", "induction_simulect",
                                "etiology_hypertension", "etiology_diabetes",
                                "etiology_immune_reactive", "age")
  ]

  network_only_available <- network_only_candidates[network_only_candidates %in% names(model_df)]
  network_only_available <- network_only_available[sapply(network_only_available, function(f) {
    mean(is.na(model_df[[f]])) <= 0.30 && var(model_df[[f]], na.rm = TRUE) > 0
  })]

  if (length(network_only_available) > max_network_features) {
    univariate_p <- sapply(network_only_available, function(f) {
      tryCatch(wilcox.test(model_df[[f]] ~ model_df$outcome)$p.value, error = function(e) 1)
    })
    network_only_available <- network_only_available[order(univariate_p)][1:max_network_features]
  }

  log_message(sprintf("  Network features selected: %s", paste(network_only_available, collapse = ", ")))

  # Define clinical features
  induction_features <- c("induction_campath", "induction_simulect")
  etiology_features  <- c("etiology_hypertension", "etiology_diabetes", "etiology_immune_reactive")
  age_feature        <- "age"

  # Check availability
  induction_avail <- all(induction_features %in% names(model_df))
  etiology_avail  <- all(etiology_features %in% names(model_df))
  age_avail       <- age_feature %in% names(model_df) && sum(!is.na(model_df$age)) > 10

  # Define model variants
  model_variants <- list(
    "Network-only" = network_only_available
  )

  if (induction_avail) {
    model_variants[["Network + Induction"]] <- c(network_only_available, induction_features)
  }
  if (etiology_avail) {
    model_variants[["Network + Etiology"]] <- c(network_only_available, etiology_features)
  }
  if (age_avail) {
    model_variants[["Network + Age"]] <- c(network_only_available, age_feature)
  }
  if (induction_avail && etiology_avail && age_avail) {
    model_variants[["Network + All Clinical"]] <- c(
      network_only_available, induction_features, etiology_features, age_feature
    )
    model_variants[["Clinical-only"]] <- c(induction_features, etiology_features, age_feature)
  }

  # Run LOOCV for each model variant
  variant_results <- list()

  for (variant_name in names(model_variants)) {
    features <- model_variants[[variant_name]]
    log_message(sprintf("  Running repeated stratified CV for: %s (%d features)",
                        variant_name, length(features)))

    # Was leave-one-patient-out. Coarse categorical predictors (the induction and
    # etiology dummies) are the MOST exposed to the base-rate leak, because within a
    # dummy stratum the fitted probability is essentially that stratum's training
    # prevalence, which shifts with the held-out label. That is how the Clinical-only
    # variant reached 0.844 with DeLong p = 0.0002 against Network-only.
    cc_spec <- resolve_cv_scheme(cfg)
    cc_folds <- make_cv_folds(y, scheme = cc_spec$scheme, k = cc_spec$k,
                              reps = cc_spec$reps, seed = PREDICTION_SEED)
    cc_mat <- matrix(NA_real_, nrow = nrow(model_df), ncol = cc_folds$reps)

    for (r in seq_len(cc_folds$reps)) {
      a_r <- cc_folds$assignments[[r]]
      for (kk in sort(unique(a_r))) {
        te <- which(a_r == kk); tr <- which(a_r != kk)
        if (length(unique(y[tr])) < 2) next
        X_train <- as.matrix(model_df[tr, features, drop = FALSE])
        X_test  <- as.matrix(model_df[te, features, drop = FALSE])
        y_train <- y[tr]

        train_medians <- apply(X_train, 2, median, na.rm = TRUE)
        for (j in seq_len(ncol(X_train))) {
          X_train[is.na(X_train[, j]), j] <- train_medians[j]
          X_test[is.na(X_test[, j]), j]   <- train_medians[j]
        }

        set.seed(PREDICTION_SEED + 1000L * r + kk)
        fit <- tryCatch({
          glmnet::cv.glmnet(X_train, y_train, family = "binomial", alpha = 0.5,
                             nfolds = min(5, length(y_train) - 1))
        }, error = function(e) NULL)

        if (!is.null(fit)) {
          cc_mat[te, r] <- as.numeric(
            predict(fit, newx = X_test, s = "lambda.min", type = "response"))
        }
      }
    }
    cv_preds <- rowMeans(cc_mat, na.rm = TRUE)
    cv_preds[is.nan(cv_preds)] <- NA_real_

    valid <- !is.na(cv_preds)
    roc_obj <- tryCatch({
      pROC::roc(y[valid], cv_preds[valid], quiet = TRUE, direction = "<")
    }, error = function(e) NULL)

    if (!is.null(roc_obj)) {
      auc <- as.numeric(pROC::auc(roc_obj))
      ci  <- pROC::ci.auc(roc_obj)
      log_message(sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)", auc, ci[1], ci[3]))

      variant_results[[variant_name]] <- list(
        features = features,
        predictions = cv_preds,
        valid = valid,
        roc_obj = roc_obj,
        auc = auc,
        ci_lower = ci[1],
        ci_upper = ci[3]
      )
    } else {
      log_warning(sprintf("    ROC failed for %s", variant_name))
      variant_results[[variant_name]] <- list(error = "ROC failed")
    }
  }

  # DeLong tests: compare each model to Network-only
  delong_results <- list()
  if (!is.null(variant_results[["Network-only"]]) && !"error" %in% names(variant_results[["Network-only"]])) {
    ref_roc <- variant_results[["Network-only"]]$roc_obj

    for (variant_name in setdiff(names(variant_results), "Network-only")) {
      if (!"error" %in% names(variant_results[[variant_name]])) {
        comp_roc <- variant_results[[variant_name]]$roc_obj

        delong <- tryCatch({
          pROC::roc.test(ref_roc, comp_roc, method = "delong")
        }, error = function(e) NULL)

        if (!is.null(delong)) {
          delong_results[[variant_name]] <- list(
            z_statistic = delong$statistic,
            p_value = delong$p.value
          )
          log_message(sprintf("    DeLong %s vs Network-only: z = %.2f, p = %.4f",
                              variant_name, delong$statistic, delong$p.value))
        }
      }
    }
  }

  # Create comparison summary
  comparison_df <- data.frame(
    Model = character(),
    AUC = numeric(),
    CI_Lower = numeric(),
    CI_Upper = numeric(),
    N_Features = integer(),
    DeLong_p = numeric(),
    stringsAsFactors = FALSE
  )

  for (variant_name in names(variant_results)) {
    vr <- variant_results[[variant_name]]
    if (!"error" %in% names(vr)) {
      delong_p <- if (variant_name %in% names(delong_results)) {
        delong_results[[variant_name]]$p_value
      } else NA

      comparison_df <- rbind(comparison_df, data.frame(
        Model = variant_name,
        AUC = vr$auc,
        CI_Lower = vr$ci_lower,
        CI_Upper = vr$ci_upper,
        N_Features = length(vr$features),
        DeLong_p = delong_p,
        stringsAsFactors = FALSE
      ))
    }
  }

  log_message("  Clinical confounding comparison summary:")
  for (i in 1:nrow(comparison_df)) {
    dp_str <- if (is.na(comparison_df$DeLong_p[i])) "reference" else sprintf("p = %.4f", comparison_df$DeLong_p[i])
    log_message(sprintf("    %s: AUC = %.3f (%.3f - %.3f), %d features, DeLong: %s",
                        comparison_df$Model[i], comparison_df$AUC[i],
                        comparison_df$CI_Lower[i], comparison_df$CI_Upper[i],
                        comparison_df$N_Features[i], dp_str))
  }

  list(
    variant_results = variant_results,
    delong_results = delong_results,
    comparison = comparison_df,
    network_features = network_only_available
  )
}

# ==============================================================================
# AGE INDEPENDENCE ASSESSMENT (Analysis 12)
# ==============================================================================

#' Assess whether model predictions are independent of patient age
#'
#' Tests whether predicted probabilities correlate with age, including
#' partial correlations controlling for outcome and induction (since age
#' confounds induction assignment: younger patients → Campath).
#'
#' @param model_df Prepared model data
#' @param candidate_features Candidate features
#' @param cfg Configuration
#' @param base_predictions Pre-computed LOOCV predictions (optional)
#' @return List with age independence test results
assess_age_independence <- function(model_df, candidate_features, cfg,
                                    base_predictions = NULL) {

  # Check age data availability
  if (!"age" %in% names(model_df) || sum(!is.na(model_df$age)) < 10) {
    log_warning("  Insufficient age data for independence test")
    return(list(error = "Insufficient age data"))
  }

  # Use pre-computed predictions if available, otherwise compute
  if (!is.null(base_predictions)) {
    cv_predictions <- base_predictions$predictions
    y <- base_predictions$y_true
  } else {
    bp <- run_base_loocv_predictions(model_df, candidate_features, cfg)
    cv_predictions <- bp$predictions
    y <- bp$y_true
  }

  valid <- !is.na(cv_predictions) & !is.na(model_df$age)

  # Pearson and Spearman correlation with age
  cor_pearson  <- cor.test(cv_predictions[valid], model_df$age[valid], method = "pearson")
  cor_spearman <- cor.test(cv_predictions[valid], model_df$age[valid], method = "spearman")

  # Linear model: predicted_prob ~ age
  lm_fit     <- lm(cv_predictions[valid] ~ model_df$age[valid])
  lm_summary <- summary(lm_fit)

  log_message(sprintf("  Pearson r = %.3f (p = %.4f)", cor_pearson$estimate, cor_pearson$p.value))
  log_message(sprintf("  Spearman rho = %.3f (p = %.4f)", cor_spearman$estimate, cor_spearman$p.value))
  log_message(sprintf("  R-squared (pred ~ age) = %.4f", lm_summary$r.squared))

  # Partial correlation: predictions vs age, controlling for outcome
  resid_outcome_pred <- residuals(lm(cv_predictions[valid] ~ y[valid]))
  resid_outcome_age  <- residuals(lm(model_df$age[valid] ~ y[valid]))
  partial_cor_outcome <- cor.test(resid_outcome_pred, resid_outcome_age, method = "spearman")

  log_message(sprintf("  Partial correlation (controlling for outcome): rho = %.3f, p = %.4f",
                      partial_cor_outcome$estimate, partial_cor_outcome$p.value))

  # Partial correlation: predictions vs age, controlling for outcome AND induction
  partial_cor_full <- tryCatch({
    induction_group <- dplyr::case_when(
      model_df$induction_campath[valid] == 1  ~ 1,
      model_df$induction_simulect[valid] == 1 ~ 2,
      TRUE ~ 3
    )
    resid_full_pred <- residuals(lm(cv_predictions[valid] ~ y[valid] + induction_group))
    resid_full_age  <- residuals(lm(model_df$age[valid] ~ y[valid] + induction_group))
    cor.test(resid_full_pred, resid_full_age, method = "spearman")
  }, error = function(e) {
    log_warning(sprintf("  Full partial correlation failed: %s", e$message))
    NULL
  })

  if (!is.null(partial_cor_full)) {
    log_message(sprintf("  Partial correlation (controlling for outcome + induction): rho = %.3f, p = %.4f",
                        partial_cor_full$estimate, partial_cor_full$p.value))
  }

  list(
    predictions = cv_predictions,
    age = model_df$age,
    y_true = y,
    valid = valid,
    pearson_r = cor_pearson$estimate,
    pearson_p = cor_pearson$p.value,
    spearman_rho = cor_spearman$estimate,
    spearman_p = cor_spearman$p.value,
    r_squared = lm_summary$r.squared,
    lm_slope = coef(lm_fit)[2],
    lm_slope_p = lm_summary$coefficients[2, 4],
    partial_rho_outcome = partial_cor_outcome$estimate,
    partial_p_outcome = partial_cor_outcome$p.value,
    partial_rho_full = if (!is.null(partial_cor_full)) partial_cor_full$estimate else NA,
    partial_p_full = if (!is.null(partial_cor_full)) partial_cor_full$p.value else NA
  )
}

# ==============================================================================
# SIZE AND INDUCTION INDEPENDENCE PLOTS
# ==============================================================================

#' Generate independence assessment plots
#'
#' Creates publication-quality visualizations showing that predictions
#' are not driven by network size or induction therapy type.
#'
#' @param results Full robustness results list
#' @param output_dir Output directory
#' @param cfg Configuration
generate_independence_plots <- function(results, output_dir, cfg) {

  # ==========================================================================
  # Plot 1: Predicted probability vs network size (scatter)
  # ==========================================================================
  if (!is.null(results$size_independence)) {
    tryCatch({
      si <- results$size_independence
      valid <- si$valid

      plot_df <- data.frame(
        predicted_prob = si$predictions[valid],
        log_n_nodes    = si$log_n_nodes[valid],
        outcome        = factor(ifelse(si$y_true[valid] == 1, "Non-Stable", "Stable"),
                                levels = c("Stable", "Non-Stable"))
      )

      outcome_cols <- get_colors("binary_outcome", cfg)

      p_size <- ggplot2::ggplot(plot_df,
                                 ggplot2::aes(x = log_n_nodes, y = predicted_prob)) +
        ggplot2::geom_point(ggplot2::aes(color = outcome), alpha = 0.6, size = 2) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, color = "grey30",
                             linewidth = 0.7, linetype = "dashed", formula = y ~ x) +
        ggplot2::annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
                          label = sprintf("r = %.3f, p = %.3f\nR\u00b2 = %.4f",
                                          si$pearson_r, si$pearson_p, si$r_squared),
                          size = 3.2, color = "grey30") +
        ggplot2::scale_color_manual(values = outcome_cols) +
        ggplot2::labs(
          x = expression(log[10](Number~of~Nodes)),
          y = "Predicted Probability",
          color = "Actual Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      save_plot(file.path(output_dir, "size_independence_scatter.pdf"), p_size,
                width = 6, height = 5)
      log_message("  Saved size independence scatter plot")

    }, error = function(e) {
      log_warning(sprintf("  Size independence plot failed: %s", e$message))
    })
  }

  # ==========================================================================
  # Plot 2: Predicted probability by induction group (boxplot + strip)
  # ==========================================================================
  if (!is.null(results$induction_independence)) {
    tryCatch({
      ii <- results$induction_independence
      valid <- ii$valid

      plot_df <- data.frame(
        predicted_prob  = ii$predictions[valid],
        induction_group = factor(ii$induction_group[valid]),
        outcome         = factor(ifelse(ii$y_true[valid] == 1, "Non-Stable", "Stable"),
                                 levels = c("Stable", "Non-Stable"))
      )

      ind_cols <- get_colors("induction", cfg)
      group_cols <- c("Campath" = ind_cols["campath"],
                      "Simulect" = ind_cols["simulect"],
                      "Solumedrol" = ind_cols["solumedrol"])

      p_ind <- ggplot2::ggplot(plot_df,
                                ggplot2::aes(x = induction_group, y = predicted_prob,
                                            fill = induction_group)) +
        ggplot2::geom_boxplot(alpha = 0.5, outlier.shape = NA, width = 0.6) +
        ggplot2::geom_jitter(ggplot2::aes(shape = outcome), width = 0.15,
                             alpha = 0.7, size = 2) +
        ggplot2::scale_fill_manual(values = group_cols, guide = "none") +
        ggplot2::scale_shape_manual(values = c("Stable" = 16, "Non-Stable" = 17)) +
        ggplot2::annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
                          label = sprintf("Kruskal-Wallis p = %.3f",
                                          ii$kw_p),
                          size = 3.2, color = "grey30") +
        ggplot2::labs(
          x = "Induction Therapy",
          y = "Predicted Probability",
          shape = "Actual Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      save_plot(file.path(output_dir, "induction_independence_boxplot.pdf"), p_ind,
                width = 6, height = 5)
      log_message("  Saved induction independence boxplot")

    }, error = function(e) {
      log_warning(sprintf("  Induction independence plot failed: %s", e$message))
    })
  }

  # ==========================================================================
  # Plot 3: Combined independence summary panel (expanded with etiology + age)
  # ==========================================================================
  tryCatch({
    test_rows <- list()

    # Size independence
    if (!is.null(results$size_independence) && is.numeric(results$size_independence$pearson_r)) {
      si <- results$size_independence
      test_rows <- c(test_rows, list(data.frame(
        Test = "Prediction ~ Network Size",
        Statistic = sprintf("r = %.3f", si$pearson_r),
        P_Value = si$pearson_p,
        stringsAsFactors = FALSE
      )))
    }

    # Induction independence
    if (!is.null(results$induction_independence) && is.numeric(results$induction_independence$kw_p)) {
      ii <- results$induction_independence
      test_rows <- c(test_rows, list(data.frame(
        Test = c("Prediction ~ Induction Type",
                 "Prediction ~ Induction\n(controlling for outcome)"),
        Statistic = c(sprintf("\u03c7\u00b2 = %.2f", ii$kw_statistic),
                      sprintf("\u03c1 = %.3f", ii$partial_rho)),
        P_Value = c(ii$kw_p, ii$partial_p),
        stringsAsFactors = FALSE
      )))
    }

    # Etiology independence
    if (!is.null(results$etiology_independence) && is.numeric(results$etiology_independence$kw_p)) {
      ei <- results$etiology_independence
      test_rows <- c(test_rows, list(data.frame(
        Test = c("Prediction ~ Etiology",
                 "Prediction ~ Etiology\n(controlling for outcome)"),
        Statistic = c(sprintf("\u03c7\u00b2 = %.2f", ei$kw_statistic),
                      sprintf("\u03c1 = %.3f", ei$partial_rho)),
        P_Value = c(ei$kw_p, ei$partial_p),
        stringsAsFactors = FALSE
      )))
    }

    # Age independence
    if (!is.null(results$age_independence) && is.numeric(results$age_independence$pearson_r)) {
      ai <- results$age_independence
      test_rows <- c(test_rows, list(data.frame(
        Test = "Prediction ~ Age",
        Statistic = sprintf("r = %.3f", ai$pearson_r),
        P_Value = ai$pearson_p,
        stringsAsFactors = FALSE
      )))
      if (!is.na(ai$partial_rho_full)) {
        test_rows <- c(test_rows, list(data.frame(
          Test = "Prediction ~ Age\n(controlling for outcome + induction)",
          Statistic = sprintf("\u03c1 = %.3f", ai$partial_rho_full),
          P_Value = ai$partial_p_full,
          stringsAsFactors = FALSE
        )))
      }
    }

    if (length(test_rows) > 0) {
      summary_df <- do.call(rbind, test_rows)
      summary_df$Significant <- summary_df$P_Value < 0.05
      summary_df$Test <- factor(summary_df$Test, levels = rev(summary_df$Test))

      p_summary <- ggplot2::ggplot(summary_df,
                                    ggplot2::aes(x = P_Value, y = Test, fill = !Significant)) +
        ggplot2::geom_col(width = 0.6) +
        ggplot2::geom_vline(xintercept = 0.05, linetype = "dashed", color = "grey40",
                            linewidth = 0.5) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%s\np = %.3f", Statistic, P_Value)),
                           hjust = -0.1, size = 3.0) +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#0072B2", "FALSE" = "#D55E00"),
                                    labels = c("TRUE" = "Not significant", "FALSE" = "Significant"),
                                    name = "") +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.45))) +
        ggplot2::labs(
          x = "P-value",
          y = ""
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      # Adjust height based on number of rows
      plot_height <- max(4, 1.5 + nrow(summary_df) * 0.6)
      save_plot(file.path(output_dir, "independence_summary.pdf"), p_summary,
                width = 8, height = plot_height)
      log_message("  Saved independence summary plot")
    }
  }, error = function(e) {
    log_warning(sprintf("  Independence summary plot failed: %s", e$message))
  })

  # ==========================================================================
  # Plot 4: Etiology independence boxplot
  # ==========================================================================
  if (!is.null(results$etiology_independence) && is.numeric(results$etiology_independence$kw_p)) {
    tryCatch({
      ei <- results$etiology_independence
      valid <- ei$valid

      plot_df <- data.frame(
        predicted_prob  = ei$predictions[valid],
        etiology_group  = factor(ei$etiology_group[valid]),
        outcome         = factor(ifelse(ei$y_true[valid] == 1, "Non-Stable", "Stable"),
                                 levels = c("Stable", "Non-Stable"))
      )

      etio_cols <- tryCatch(get_colors("etiology", cfg), error = function(e) NULL)
      if (is.null(etio_cols)) {
        etio_cols <- c("Immune-Reactive" = "#D55E00", "Hypertension" = "#0072B2",
                       "Diabetes" = "#E69F00", "Other_PKD" = "#999999", "PKD" = "#56B4E9")
      }
      # Ensure Other_PKD has a color
      if (!"Other_PKD" %in% names(etio_cols)) {
        etio_cols["Other_PKD"] <- "#999999"
      }

      p_etio <- ggplot2::ggplot(plot_df,
                                 ggplot2::aes(x = etiology_group, y = predicted_prob,
                                             fill = etiology_group)) +
        ggplot2::geom_boxplot(alpha = 0.5, outlier.shape = NA, width = 0.6) +
        ggplot2::geom_jitter(ggplot2::aes(shape = outcome), width = 0.15,
                             alpha = 0.7, size = 2) +
        ggplot2::scale_fill_manual(values = etio_cols, guide = "none") +
        ggplot2::scale_shape_manual(values = c("Stable" = 16, "Non-Stable" = 17)) +
        ggplot2::annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
                          label = sprintf("Kruskal-Wallis p = %.3f", ei$kw_p),
                          size = 3.2, color = "grey30") +
        ggplot2::labs(
          x = "Disease Etiology",
          y = "Predicted Probability",
          shape = "Actual Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
        )

      save_plot(file.path(output_dir, "etiology_independence_boxplot.pdf"), p_etio,
                width = 7, height = 5)
      log_message("  Saved etiology independence boxplot")

    }, error = function(e) {
      log_warning(sprintf("  Etiology independence plot failed: %s", e$message))
    })
  }

  # ==========================================================================
  # Plot 5: Age independence scatter
  # ==========================================================================
  if (!is.null(results$age_independence) && is.numeric(results$age_independence$pearson_r)) {
    tryCatch({
      ai <- results$age_independence
      valid <- ai$valid

      plot_df <- data.frame(
        predicted_prob = ai$predictions[valid],
        age            = ai$age[valid],
        outcome        = factor(ifelse(ai$y_true[valid] == 1, "Non-Stable", "Stable"),
                                levels = c("Stable", "Non-Stable"))
      )

      outcome_cols <- get_colors("binary_outcome", cfg)

      p_age <- ggplot2::ggplot(plot_df,
                                ggplot2::aes(x = age, y = predicted_prob)) +
        ggplot2::geom_point(ggplot2::aes(color = outcome), alpha = 0.6, size = 2) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, color = "grey30",
                             linewidth = 0.7, linetype = "dashed", formula = y ~ x) +
        ggplot2::annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
                          label = sprintf("r = %.3f, p = %.3f\nR\u00b2 = %.4f",
                                          ai$pearson_r, ai$pearson_p, ai$r_squared),
                          size = 3.2, color = "grey30") +
        ggplot2::scale_color_manual(values = outcome_cols) +
        ggplot2::labs(
          x = "Patient Age (years)",
          y = "Predicted Probability",
          color = "Actual Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      save_plot(file.path(output_dir, "age_independence_scatter.pdf"), p_age,
                width = 6, height = 5)
      log_message("  Saved age independence scatter plot")

    }, error = function(e) {
      log_warning(sprintf("  Age independence plot failed: %s", e$message))
    })
  }

  # ==========================================================================
  # Plot 6: Clinical confounding forest plot (AUC comparison)
  # ==========================================================================
  if (!is.null(results$clinical_confounding) && !is.null(results$clinical_confounding$comparison)) {
    tryCatch({
      comp <- results$clinical_confounding$comparison

      # Order models for display
      model_order <- c("Clinical-only", "Network + All Clinical", "Network + Age",
                       "Network + Etiology", "Network + Induction", "Network-only")
      comp$Model <- factor(comp$Model, levels = intersect(model_order, comp$Model))

      # Add DeLong significance labels
      comp$DeLong_label <- ifelse(is.na(comp$DeLong_p), "reference",
                                   ifelse(comp$DeLong_p < 0.05, sprintf("p = %.3f *", comp$DeLong_p),
                                          sprintf("p = %.3f", comp$DeLong_p)))

      p_conf <- ggplot2::ggplot(comp, ggplot2::aes(x = AUC, y = Model)) +
        ggplot2::geom_vline(xintercept = 0.5, linetype = "dotted", color = "grey60") +
        ggplot2::geom_errorbarh(ggplot2::aes(xmin = CI_Lower, xmax = CI_Upper),
                                height = 0.2, linewidth = 0.5) +
        ggplot2::geom_point(size = 3, color = "#0072B2") +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", AUC)),
                           hjust = -0.3, size = 3.2) +
        ggplot2::geom_text(ggplot2::aes(label = DeLong_label, x = CI_Upper),
                           hjust = -0.15, size = 2.8, color = "grey40") +
        ggplot2::scale_x_continuous(limits = c(0.3, 1.0),
                                     expand = ggplot2::expansion(mult = c(0, 0.25))) +
        ggplot2::labs(
          x = "LOOCV AUC",
          y = ""
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank()
        )

      save_plot(file.path(output_dir, "clinical_confounding_forest.pdf"), p_conf,
                width = 8, height = 5)
      log_message("  Saved clinical confounding forest plot")

    }, error = function(e) {
      log_warning(sprintf("  Clinical confounding forest plot failed: %s", e$message))
    })
  }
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
generate_robustness_plots <- function(results, output_dir, cfg = NULL) {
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
        geom_point(size = 4, color = tryCatch(get_colors("model", cfg)["Combined"],
                                              error = function(e) "#2166ac")) +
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
      colors["Network-Only"] <- tryCatch(get_colors("model", cfg)["Network-Only"],
                                         error = function(e) "#4393c3")
      auc_labels <- c(auc_labels, sprintf("Network-Only (AUC = %.3f)", results$network_only$auc))
    }

    # Induction-adjusted
    if (!is.null(results$induction_adjusted$roc_obj)) {
      roc_data <- rbind(roc_data, data.frame(
        fpr = 1 - results$induction_adjusted$roc_obj$specificities,
        tpr = results$induction_adjusted$roc_obj$sensitivities,
        model = "Induction-Adjusted"
      ))
      colors["Induction-Adjusted"] <- tryCatch(get_colors("model", cfg)["Induction-Adjusted"],
                                               error = function(e) "#d6604d")
      auc_labels <- c(auc_labels, sprintf("Induction-Adjusted (AUC = %.3f)", results$induction_adjusted$auc))
    }

    # LOIO overall
    if (!is.null(results$loio$overall$roc_obj)) {
      roc_data <- rbind(roc_data, data.frame(
        fpr = 1 - results$loio$overall$roc_obj$specificities,
        tpr = results$loio$overall$roc_obj$sensitivities,
        model = "LOIO-CV"
      ))
      colors["LOIO-CV"] <- tryCatch(get_colors("model", cfg)["LOIO-CV"],
                                    error = function(e) "#1a9850")
      auc_labels <- c(auc_labels, sprintf("LOIO-CV (AUC = %.3f)", results$loio$overall$auc))
    }

    if (nrow(roc_data) > 0) {
      roc_data$model <- factor(roc_data$model, levels = names(colors))
      roc_data <- roc_data[order(roc_data$model, roc_data$fpr, roc_data$tpr), ]

      p_roc <- ggplot(roc_data, aes(x = fpr, y = tpr, color = model)) +
        geom_step(direction = "vh", linewidth = 1.2) +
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
    # Use induction colors from config (map display names to config names)
    ind_cols <- tryCatch(get_colors("induction", cfg),
                         error = function(e) c(campath = "#1b9e77", simulect = "#d95f02", solumedrol = "#7570b3"))
    loio_colors <- c("Campath" = ind_cols["campath"], "Simulect" = ind_cols["simulect"],
                     "Solumedrol" = ind_cols["solumedrol"])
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
      loio_rocs <- loio_rocs[order(loio_rocs$group, loio_rocs$fpr, loio_rocs$tpr), ]

      p_loio <- ggplot(loio_rocs, aes(x = fpr, y = tpr, color = group)) +
        geom_step(direction = "vh", linewidth = 1.2) +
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

  # Construct patient_predictions for cached results
  patient_preds_cached <- tryCatch({
    valid <- !is.na(model_results$cv_predictions)
    tibble::tibble(
      sample_id = model_results$sample_ids[valid],
      predicted_prob = model_results$cv_predictions[valid],
      actual_outcome = model_results$y_true[valid],
      status_3mo = factor(ifelse(model_results$y_true[valid] == 1, "Non-Stable", "Stable"),
                          levels = c("Stable", "Non-Stable"))
    )
  }, error = function(e) NULL)

  # Save complete prediction results for visualization pipeline
  complete_results <- list(
    model = model_results,
    evaluation = evaluation,
    features = model_results$features,
    patient_predictions = patient_preds_cached,
    optimal_threshold = evaluation$optimal_threshold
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
    sprintf("Validation: repeated stratified k-fold cross-validation"),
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


# ==============================================================================
# ==============================================================================
# PREDICTIVE MODEL BENCHMARKING (tidymodels framework)
# ==============================================================================
# ==============================================================================
#
# Comprehensive model comparison framework using tidymodels with:
# - Multiple model types (Random Forest, XGBoost, Elastic Net)
# - Repeated stratified k-fold cross-validation (NOT leave-one-out: see make_cv_folds)
# - Bayesian hyperparameter optimization
# - Size-normalized metrics only
# - PR curves and Variable Importance
#
# ==============================================================================

#' Load required packages for benchmarking
#' @return NULL (invisible)
load_benchmarking_packages <- function() {
  required_pkgs <- c("tidymodels", "ranger", "xgboost", "glmnet", "vip",
                     "probably", "workflowsets", "broom")
  # GPfit is optional - enables Bayesian optimization via tune::tune_bayes
  optional_pkgs <- c("GPfit")

  for (pkg in required_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      log_warning(sprintf("Package %s not available - some features may be limited", pkg))
    } else {
      suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    }
  }

  invisible(NULL)
}


#' Run comprehensive predictive model benchmarking
#'
#' Compares Random Forest, XGBoost, and Elastic Net models using
#' Repeated stratified k-fold cross-validation with size-normalized features.
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param hla_results Optional HLA analysis results to include HLA features
#' @return List containing model comparisons, best model, and evaluation metrics
#' @export
run_predictive_benchmarking <- function(cfg, unified_df, hla_results = NULL) {

  log_message("")
  log_message("═══════════════════════════════════════════════════════════════")
  log_message("PREDICTIVE MODEL BENCHMARKING (tidymodels)")
  log_message("═══════════════════════════════════════════════════════════════")

  load_benchmarking_packages()

  # Create output directory
  output_dir <- file.path(cfg$paths$summary_dir, "ModelBenchmarking")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(
    status = "completed",
    models = list(),
    comparisons = list(),
    best_model = NULL,
    evaluation = list(),
    figures = list()
  )

  # ===========================================================================
  # 1. PREPARE MODELING DATA
  # ===========================================================================
  log_message("[1/6] Preparing modeling data...")

  model_data <- prepare_benchmarking_data(unified_df, hla_results, cfg)

  if (is.null(model_data) || nrow(model_data$data) < 30) {
    log_warning("Insufficient data for model benchmarking")
    return(list(status = "failed", reason = "Insufficient data"))
  }

  results$model_data <- model_data
  log_message(sprintf("  Prepared %d samples with %d features",
                      nrow(model_data$data), length(model_data$features)))

  # ===========================================================================
  # 2. DEFINE MODEL SPECIFICATIONS
  # ===========================================================================
  log_message("[2/6] Defining model specifications...")

  model_specs <- define_model_specifications(cfg)
  results$model_specs <- model_specs

  # ===========================================================================
  # 3. CREATE CROSS-VALIDATION FOLDS (stratified k-fold, NOT leave-one-out)
  # ===========================================================================
  log_message("[3/6] Creating stratified CV folds...")

  cv_folds <- create_stratified_cv_folds(model_data$data, model_data$group_var)
  results$cv_folds <- cv_folds
  log_message(sprintf("  Created %d CV folds", cv_folds$n_folds))

  # ===========================================================================
  # 4. FIT AND COMPARE MODELS
  # ===========================================================================
  log_message("[4/6] Fitting and comparing models...")

  comparison_results <- compare_benchmark_models(
    data = model_data$data,
    outcome = model_data$outcome,
    features = model_data$features,
    model_specs = model_specs,
    cv_folds = cv_folds,
    output_dir = output_dir,
    cfg = cfg
  )

  results$comparisons <- comparison_results

  # ===========================================================================
  # 5. TUNE BEST MODEL WITH BAYESIAN OPTIMIZATION
  # ===========================================================================
  log_message("[5/6] Tuning best model with Bayesian optimization...")

  best_model_name <- comparison_results$best_model_name
  log_message(sprintf("  Best model: %s (AUC = %.3f)",
                      best_model_name, comparison_results$best_auc))

  tuned_model <- tune_best_model(
    data = model_data$data,
    outcome = model_data$outcome,
    features = model_data$features,
    best_model_name = best_model_name,
    cv_folds = cv_folds,
    output_dir = output_dir,
    cfg = cfg
  )

  results$best_model <- tuned_model

  # ===========================================================================
  # 6. COMPREHENSIVE EVALUATION
  # ===========================================================================
  log_message("[6/6] Generating comprehensive evaluation...")

  evaluation <- evaluate_benchmarked_model(
    tuned_model = tuned_model,
    data = model_data$data,
    outcome = model_data$outcome,
    features = model_data$features,
    cv_folds = cv_folds,
    output_dir = output_dir,
    cfg = cfg
  )

  results$evaluation <- evaluation

  # Merge figures from comparison and evaluation
  results$figures <- c(
    comparison_results$figures %||% list(),
    evaluation$figures %||% list()
  )

  # ===========================================================================
  # SAVE RESULTS
  # ===========================================================================

  saveRDS(results, file.path(output_dir, "benchmarking_results.rds"))

  # Log clinical feature usage
  clinical_in_model <- intersect(
    c("induction_campath", "induction_simulect", "hla_mismatch_num"),
    model_data$features
  )
  if (length(clinical_in_model) > 0) {
    log_message(sprintf("  Clinical features in model: %s", paste(clinical_in_model, collapse = ", ")))
  }

  log_message("─────────────────────────────────────────────────────────────────")
  log_message("Model Benchmarking Summary:")
  log_message(sprintf("  Best model: %s", best_model_name))
  log_message(sprintf("  Tuned AUC: %.3f (95%% CI: %.3f - %.3f)",
                      evaluation$metrics$auc,
                      evaluation$metrics$auc_ci_lower,
                      evaluation$metrics$auc_ci_upper))
  log_message(sprintf("  Figures generated: %d", length(results$figures)))
  log_message("═══════════════════════════════════════════════════════════════")

  results
}


#' Prepare data for benchmarking
#'
#' Selects size-normalized metrics and clinical variables, handles missing
#' data, and creates binary outcome variable.
#'
#' @param unified_df Unified metrics dataframe
#' @param hla_results Optional HLA analysis results
#' @param cfg Configuration list
#' @return List with prepared data, features, and metadata
prepare_benchmarking_data <- function(unified_df, hla_results = NULL, cfg = NULL) {

  # ===========================================================================
  # PRE-PROCESS CLINICAL VARIABLES FROM METADATA

  # ===========================================================================

  # Create induction dummy variables if 'induction' column exists
  if ("induction" %in% names(unified_df)) {
    unified_df <- unified_df %>%
      dplyr::mutate(
        induction_campath = as.integer(tolower(induction) == "campath"),
        induction_simulect = as.integer(tolower(induction) == "simulect")
      )
    log_message("    Created induction dummy variables (campath, simulect)")
  }

  # Parse HLA mismatch from metadata if not already numeric
  if (!"hla_mismatch_num" %in% names(unified_df) && "hla mismatch status" %in% names(unified_df)) {
    # Parse "X/6" format to extract number of mismatches
    unified_df <- unified_df %>%
      dplyr::mutate(
        hla_mismatch_num = suppressWarnings(as.integer(
          gsub('["\'\\s]', '', `hla mismatch status`) %>%
            stringr::str_extract("^\\d+")
        )),
        # Convert to number of mismatches (6 - matched)
        hla_mismatch_num = 6L - hla_mismatch_num
      )
    log_message("    Parsed HLA mismatch from metadata")
  }

  # ===========================================================================
  # FEATURE SETS FOR BENCHMARKING
  # ===========================================================================

  # 1. SIZE-NORMALIZED FEATURES (GAM/linear residualized)
  size_norm_features <- c(
    # Structure residuals
    "modularity_resid", "density_resid", "mean_degree_resid", "sd_degree_resid",
    "n_communities_resid", "n_components_resid", "giant_comp_frac_resid",

    # Clustering residuals
    "global_clust_coef_resid", "mean_local_clust_resid", "mean_local_clust_weighted_resid",

    # Centrality residuals
    "mean_betweenness_resid", "max_betweenness_resid", "betweenness_centralization_resid",
    "global_efficiency_resid",

    # K-core residuals
    "max_kcore_resid", "mean_kcore_resid", "frac_in_max_core_resid",

    # Path residuals
    "avg_path_length_resid", "diameter_resid",

    # Degree distribution residuals
    "degree_variance_resid", "degree_cv_resid", "degree_entropy_resid",

    # Strength residuals
    "mean_strength_resid", "sd_strength_resid", "strength_cv_resid",
    "mean_edge_weight_resid"
  )

  # 2. NULL MODEL Z-SCORES (comparison to random networks)
  null_model_zscores <- c(
    "z_modularity", "z_n_communities",
    "z_transitivity", "z_mean_local_clustering",
    "z_giant_comp_frac", "z_n_components",
    "z_mean_degree", "z_degree_cv", "z_degree_entropy", "z_max_degree",
    "z_density", "z_assortativity",
    "z_max_kcore", "z_mean_kcore", "z_frac_in_max_core",
    "z_mean_path_length", "z_diameter"
  )

  # 3. CLINICAL/DEMOGRAPHIC FEATURES
  clinical_features <- c(
    # HLA mismatch (continuous - higher = more mismatched)
    "hla_mismatch_num",

    # Induction therapy dummies
    "induction_campath", "induction_simulect",

    # Age and other demographics (if available)
    "recipient_age", "donor_age",

    # Donor type (if available)
    "donor_type_living"  # 1 = living donor, 0 = deceased
  )

  # 4. DRTC FEATURES (donor-reactive T cells)
  drtc_features <- c(
    # Raw fractions (inherently normalized as proportions)
    "CD4_DRTC_fraction", "CD8_DRTC_fraction",
    "CD4_DRTC_connectivity", "CD8_DRTC_connectivity",

    # Residualized versions (if size-dependent)
    "CD4_DRTC_fraction_resid", "CD8_DRTC_fraction_resid",
    "CD4_DRTC_connectivity_resid", "CD8_DRTC_connectivity_resid",

    # Network position metrics
    # assortativity_drtc_resid removed: never existed as a column (see above).
    "assortativity_drtc",
    "mix_drtc_drtc", "mix_drtc_nond"
  )

  # Combine all potential features
  all_potential_features <- c(size_norm_features, null_model_zscores,
                               clinical_features, drtc_features)

  # Filter to available features
  available_features <- intersect(all_potential_features, names(unified_df))

  # Log which clinical features are available
  available_clinical <- intersect(clinical_features, available_features)
  if (length(available_clinical) > 0) {
    log_message(sprintf("    Clinical features available: %s", paste(available_clinical, collapse = ", ")))
  } else {
    log_message("    No clinical features available in data")
  }

  if (length(available_features) < 3) {
    log_warning("Insufficient size-normalized features available")
    # Fall back to key metrics with log transformation
    fallback_features <- c("modularity", "density", "mean_degree", "n_communities")
    available_features <- intersect(fallback_features, names(unified_df))
  }

  log_message(sprintf("    Initial candidate features: %d", length(available_features)))

  # Prepare outcome variable
  if (!"status_3mo" %in% names(unified_df)) {
    log_warning("Outcome variable 'status_3mo' not found")
    return(NULL)
  }

  # Create binary outcome (Stable vs Non-Stable)
  model_df <- unified_df %>%
    dplyr::filter(!is.na(status_3mo)) %>%
    dplyr::mutate(
      outcome = factor(
        dplyr::if_else(status_3mo == "Stable", "Stable", "NonStable"),
        levels = c("Stable", "NonStable")
      )
    )

  # For clinical variables, take the first value per patient (they don't change)
  clinical_cols <- intersect(c("induction_campath", "induction_simulect", "hla_mismatch_num",
                               "recipient_age", "donor_age", "donor_type_living"), names(model_df))

  # Aggregate to patient level (mean of repeated measures for network metrics,
  # first value for clinical variables)
  patient_df <- model_df %>%
    dplyr::group_by(sample_id, outcome) %>%
    dplyr::summarise(
      # Network features: take mean across observations
      dplyr::across(dplyr::all_of(setdiff(available_features, clinical_cols)), ~mean(.x, na.rm = TRUE)),
      # Clinical features: take first (they're constant per patient)
      dplyr::across(dplyr::any_of(clinical_cols), ~dplyr::first(na.omit(.x))),
      n_observations = dplyr::n(),
      .groups = "drop"
    )

  # Remove patients with too many missing values
  patient_df <- patient_df %>%
    dplyr::mutate(
      n_missing = rowSums(is.na(dplyr::select(., dplyr::all_of(available_features))))
    ) %>%
    dplyr::filter(n_missing < length(available_features) * 0.5) %>%
    dplyr::select(-n_missing)

  # Add HLA features if available (before imputation so they get imputed too)
  if (!is.null(hla_results) && !is.null(hla_results$hla_processed)) {
    hla_features <- c("total_mismatches", "a_mismatches", "b_mismatches",
                      "recip_homozygous_count")
    hla_for_merge <- hla_results$hla_processed %>%
      dplyr::select(sample_id, dplyr::any_of(hla_features)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE)

    patient_df <- patient_df %>%
      dplyr::left_join(hla_for_merge, by = "sample_id")

    # Add HLA features to available features list
    new_hla_features <- intersect(hla_features, names(patient_df))
    available_features <- c(available_features, new_hla_features)
    log_message(sprintf("    Added %d HLA features", length(new_hla_features)))
  }

  # Handle remaining missing values with median imputation
  # (AFTER HLA join so HLA features also get imputed)
  for (feat in available_features) {
    if (feat %in% names(patient_df) && any(is.na(patient_df[[feat]]))) {
      med_val <- median(patient_df[[feat]], na.rm = TRUE)
      if (!is.na(med_val)) {
        patient_df[[feat]][is.na(patient_df[[feat]])] <- med_val
      } else {
        # If all values are NA, remove this feature
        available_features <- setdiff(available_features, feat)
        log_message(sprintf("    Removed feature %s (all NA)", feat))
      }
    }
  }

  # Replace Inf/-Inf with NA, then impute
  for (feat in available_features) {
    if (feat %in% names(patient_df)) {
      # Replace infinite values with NA
      patient_df[[feat]][is.infinite(patient_df[[feat]])] <- NA
      # Re-impute any new NAs
      if (any(is.na(patient_df[[feat]]))) {
        med_val <- median(patient_df[[feat]], na.rm = TRUE)
        if (!is.na(med_val)) {
          patient_df[[feat]][is.na(patient_df[[feat]])] <- med_val
        }
      }
    }
  }

  # Final feature selection (remove any with zero variance)
  feature_vars <- sapply(available_features, function(f) {
    if (f %in% names(patient_df)) {
      v <- var(patient_df[[f]], na.rm = TRUE)
      if (is.na(v) || is.infinite(v)) 0 else v
    } else {
      0
    }
  })
  available_features <- available_features[feature_vars > 1e-10]

  # Final check: ensure no NAs remain in selected features
  for (feat in available_features) {
    if (feat %in% names(patient_df) && any(is.na(patient_df[[feat]]))) {
      # Last resort: fill with 0
      patient_df[[feat]][is.na(patient_df[[feat]])] <- 0
      log_message(sprintf("    Warning: filled remaining NAs in %s with 0", feat))
    }
  }

  # ===========================================================================
  # EPV-BASED FEATURE PRE-SELECTION (like legacy elastic net)
  # ===========================================================================
  # This prevents overfitting by limiting features based on Events Per Variable
  # Rule of thumb: need at least 5-10 events per predictor variable

  n_stable <- sum(patient_df$outcome == "Stable")
  n_nonstable <- sum(patient_df$outcome == "NonStable")
  min_events <- min(n_stable, n_nonstable)

  # EPV = 5 is aggressive, EPV = 10 is conservative
  # For tree-based models, we can be slightly less conservative than for regression
  epv_ratio <- cfg$benchmarking$epv_ratio %||% 5
  max_features_epv <- floor(min_events / epv_ratio)

  log_message(sprintf("    EPV constraint: %d events / %d = max %d features",
                      min_events, epv_ratio, max_features_epv))

  # If we have more features than EPV allows, pre-select using univariate association
  if (length(available_features) > max_features_epv && max_features_epv >= 2) {
    log_message(sprintf("    Applying univariate pre-selection (%d -> %d features)",
                        length(available_features), max_features_epv))

    # Calculate univariate p-values (Wilcoxon test for robustness)
    univariate_stats <- sapply(available_features, function(f) {
      tryCatch({
        # Use Wilcoxon rank-sum test (robust to non-normality)
        test_result <- wilcox.test(patient_df[[f]] ~ patient_df$outcome)
        list(p_value = test_result$p.value,
             auc = as.numeric(pROC::auc(pROC::roc(patient_df$outcome, patient_df[[f]],
                                                   levels = c("Stable", "NonStable"),
                                                   direction = "<", quiet = TRUE))))
      }, error = function(e) {
        list(p_value = 1, auc = 0.5)
      })
    }, simplify = FALSE)

    # Rank by AUC (better than p-value for predictive relevance)
    feature_aucs <- sapply(univariate_stats, function(x) x$auc)
    feature_pvals <- sapply(univariate_stats, function(x) x$p_value)

    # Select top features by univariate informativeness, |AUC - 0.5|.
    # This is deliberately sign-blind and that is correct: a feature with AUC 0.25 is
    # as informative as one with 0.75, and the penalised model learns the sign itself.
    # Ranking by Wilcoxon p-value, as the main LOOCV path does, is sign-blind in exactly
    # the same way. What WAS misleading is the log below, which printed the raw AUC and
    # so presented an inversely-associated feature as a "top feature by AUC" without
    # saying so. The ranking is unchanged; the reporting now states the direction.
    top_features <- names(sort(abs(feature_aucs - 0.5), decreasing = TRUE))[1:max_features_epv]

    log_message("    Top features by univariate informativeness |AUC - 0.5| (direction pinned, in-sample):")
    for (f in top_features[1:min(5, length(top_features))]) {
      log_message(sprintf("      %s: AUC=%.3f (%s), |AUC-0.5|=%.3f, p=%.4f",
                          f, feature_aucs[f],
                          if (feature_aucs[f] >= 0.5) "higher = risk" else "higher = protective",
                          abs(feature_aucs[f] - 0.5), feature_pvals[f]))
    }

    available_features <- top_features
  }

  log_message(sprintf("    Final dataset: %d patients, %d features",
                      nrow(patient_df), length(available_features)))
  log_message(sprintf("    Outcome distribution: Stable=%d, NonStable=%d",
                      n_stable, n_nonstable))

  list(
    data = patient_df,
    features = available_features,
    outcome = "outcome",
    group_var = "sample_id"
  )
}


#' Define model specifications for benchmarking
#'
#' Creates tidymodels specifications for Random Forest, XGBoost, and Elastic Net.
#' Uses parameters from config if provided, otherwise uses sensible defaults.
#'
#' @param cfg Optional configuration list with benchmarking parameters
#' @return List of model specifications
define_model_specifications <- function(cfg = NULL) {

  specs <- list()

  # Get config parameters or use defaults
  bench_cfg <- cfg$benchmarking

  # Random Forest parameters
  rf_trees <- as.integer(bench_cfg$rf_trees %||% 500)
  rf_mtry_range <- as.integer(bench_cfg$rf_mtry_range %||% c(2, 10))
  rf_min_n_range <- as.integer(bench_cfg$rf_min_n_range %||% c(2, 20))

  # XGBoost parameters
  xgb_trees <- as.integer(bench_cfg$xgb_trees %||% 500)
  xgb_tree_depth_range <- as.integer(bench_cfg$xgb_tree_depth_range %||% c(3, 8))
  # learn_rate uses log10 transform internally, so range should be on ORIGINAL scale
  xgb_learn_rate_range <- as.numeric(bench_cfg$xgb_learn_rate_range %||% c(0.001, 0.1))
  xgb_min_n_range <- as.integer(bench_cfg$xgb_min_n_range %||% c(2, 15))

  # Elastic Net parameters
  # penalty uses log10 transform internally, range should be on LOG10 scale
  # e.g., c(-4, 0) corresponds to 0.0001 to 1 on original scale
  en_penalty_range <- as.numeric(bench_cfg$en_penalty_range %||% c(-4, 0))
  en_mixture_range <- as.numeric(bench_cfg$en_mixture_range %||% c(0, 1))

  # Random Forest (ranger)
  specs$random_forest <- tryCatch({
    list(
      name = "Random Forest",
      spec = parsnip::rand_forest(
        mtry = tune::tune(),
        min_n = tune::tune(),
        trees = rf_trees
      ) %>%
        parsnip::set_engine("ranger", importance = "impurity") %>%
        parsnip::set_mode("classification"),

      # Tuning parameters
      params = dials::parameters(
        dials::mtry(range = c(rf_mtry_range[1], rf_mtry_range[2])),
        dials::min_n(range = c(rf_min_n_range[1], rf_min_n_range[2]))
      )
    )
  }, error = function(e) {
    log_warning(sprintf("Could not create Random Forest spec: %s", e$message))
    NULL
  })

  # XGBoost
  specs$xgboost <- tryCatch({
    list(
      name = "XGBoost",
      spec = parsnip::boost_tree(
        mtry = tune::tune(),
        min_n = tune::tune(),
        trees = tune::tune(),
        learn_rate = tune::tune(),
        tree_depth = tune::tune()
      ) %>%
        parsnip::set_engine("xgboost") %>%
        parsnip::set_mode("classification"),

      params = dials::parameters(
        dials::mtry(range = c(rf_mtry_range[1], rf_mtry_range[2])),
        dials::min_n(range = c(xgb_min_n_range[1], xgb_min_n_range[2])),
        dials::trees(range = c(50L, xgb_trees)),
        dials::learn_rate(range = c(xgb_learn_rate_range[1], xgb_learn_rate_range[2])),
        dials::tree_depth(range = c(xgb_tree_depth_range[1], xgb_tree_depth_range[2]))
      )
    )
  }, error = function(e) {
    log_warning(sprintf("Could not create XGBoost spec: %s", e$message))
    NULL
  })

  # Elastic Net (glmnet)
  specs$elastic_net <- tryCatch({
    list(
      name = "Elastic Net",
      spec = parsnip::logistic_reg(
        penalty = tune::tune(),
        mixture = tune::tune()
      ) %>%
        parsnip::set_engine("glmnet") %>%
        parsnip::set_mode("classification"),

      params = dials::parameters(
        dials::penalty(range = c(en_penalty_range[1], en_penalty_range[2])),
        dials::mixture(range = c(en_mixture_range[1], en_mixture_range[2]))
      )
    )
  }, error = function(e) {
    log_warning(sprintf("Could not create Elastic Net spec: %s", e$message))
    NULL
  })

  # Remove any NULL entries (failed specifications)
  specs <- specs[!sapply(specs, is.null)]

  if (length(specs) == 0) {
    stop("No model specifications could be created. Check package availability.")
  }

  log_message(sprintf("    Defined %d model specifications", length(specs)))

  specs
}


#' Create stratified cross-validation folds
#'
#' NAMING NOTE (2026-11-16): this function was called `create_lopo_folds` and was
#' logged and captioned as "Leave-One-Patient-Out". It has never done leave-one-out.
#' It builds stratified k-fold with at most 10 folds. The statistics are the good
#' kind, since stratified folds hold the training class balance roughly constant and
#' therefore avoid the base-rate leak that single-patient hold-out suffers. Only the
#' label was wrong. `create_lopo_folds` is kept as a deprecated alias so that any
#' caller written against the old name still works.
#'
#' @param data Prepared modeling data
#' @param group_var Name of grouping variable (patient ID)
#' @param outcome_var Outcome column used for stratification
#' @return List with CV fold information, including the scheme actually used
create_stratified_cv_folds <- function(data, group_var, outcome_var = "outcome") {

  # Use rsample's group_vfold_cv for leave-one-group-out
  patients <- unique(data[[group_var]])
  n_patients <- length(patients)

  # Check class balance
  if (outcome_var %in% names(data)) {
    outcome_table <- table(data[[outcome_var]])
    min_class_size <- min(outcome_table)
    log_message(sprintf("    Class distribution: %s",
                        paste(names(outcome_table), outcome_table, sep = "=", collapse = ", ")))
  } else {
    min_class_size <- n_patients
  }

  # Determine appropriate number of folds based on:
  # 1. Number of patients
  # 2. Class balance (need at least ~3 of minority class per fold for reliable estimates)
  # Max folds = floor(min_class_size / 2) to ensure each fold has minority samples
  max_folds_by_balance <- max(5, floor(min_class_size / 2))

  # Does this data actually have repeated measures per patient? If every row is its
  # own patient, ungrouped folds are harmless. If not, ungrouped folds put a patient's
  # other samples in the training set, which is leakage.
  has_repeats <- n_patients < nrow(data)
  grouped <- TRUE

  if (n_patients <= 30) {
    n_folds <- min(10, max_folds_by_balance, n_patients)
    if (has_repeats) {
      # Previously this branch called vfold_cv() with no `group`, silently splitting
      # a patient's repeated samples across train and test.
      log_message(sprintf("    Using %d-fold stratified GROUP CV (small dataset, %d patients / %d rows)",
                          n_folds, n_patients, nrow(data)))
      folds <- rsample::group_vfold_cv(
        data,
        group = !!rlang::sym(group_var),
        v = n_folds
      )
    } else {
      log_message(sprintf("    Using %d-fold stratified CV (small dataset, one row per patient)", n_folds))
      folds <- rsample::vfold_cv(
        data,
        v = n_folds,
        strata = !!rlang::sym(outcome_var)
      )
    }
  } else {
    # For larger datasets, use stratified group k-fold
    n_folds <- min(10, max_folds_by_balance)
    log_message(sprintf("    Using %d-fold stratified group CV", n_folds))

    # Try stratified group CV first
    folds <- tryCatch({
      rsample::group_vfold_cv(
        data,
        group = !!rlang::sym(group_var),
        v = n_folds,
        strata = !!rlang::sym(outcome_var)
      )
    }, error = function(e) {
      # Previously this fell back to ungrouped vfold_cv(), which splits a patient's
      # repeated samples across train and test. That is leakage, and it happened
      # silently behind a log line. Fail loudly instead when grouping is required.
      if (has_repeats) {
        stop(sprintf(paste0("Grouped CV failed and ungrouped folds would leak: data has %d ",
                            "patients across %d rows. Original error: %s"),
                     n_patients, nrow(data), conditionMessage(e)))
      }
      log_message("    Group CV unavailable; one row per patient, so ungrouped folds are safe")
      grouped <<- FALSE
      rsample::vfold_cv(
        data,
        v = n_folds,
        strata = !!rlang::sym(outcome_var)
      )
    })
  }

  list(
    folds = folds,
    n_folds = nrow(folds),
    n_patients = n_patients,
    group_var = group_var,
    # Record the scheme so captions and reports cannot misdescribe it again.
    scheme = sprintf("stratified %d-fold%s", nrow(folds),
                     if (grouped) " (grouped by patient)" else ""),
    grouped = grouped
  )
}


#' Compare multiple models using cross-validation
#'
#' Fits all model specifications using the same CV folds and compares
#' performance using AUC-ROC.
#'
#' @param data Prepared modeling data
#' @param outcome Outcome variable name
#' @param features Feature names
#' @param model_specs Model specifications
#' @param cv_folds Cross-validation folds
#' @param output_dir Output directory
#' @return List with comparison results
compare_benchmark_models <- function(data, outcome, features, model_specs, cv_folds, output_dir, cfg = NULL) {

  # Prepare data subset for modeling
  model_data <- data %>% dplyr::select(dplyr::all_of(c(outcome, features)))

  # Replace any NaN/Inf values with NA before recipe
  for (col in features) {
    if (col %in% names(model_data) && is.numeric(model_data[[col]])) {
      model_data[[col]][is.nan(model_data[[col]])] <- NA
      model_data[[col]][is.infinite(model_data[[col]])] <- NA
    }
  }

  # Log NA summary before recipe
  na_counts <- colSums(is.na(model_data))
  if (any(na_counts > 0)) {
    log_message(sprintf("    Note: %d features have missing values (will be imputed)",
                        sum(na_counts > 0)))
  }

  # Create recipe with imputation and preprocessing
  recipe <- recipes::recipe(
    formula = as.formula(paste(outcome, "~ .")),
    data = model_data
  ) %>%
    # Impute missing values with median (before normalization)
    recipes::step_impute_median(recipes::all_numeric_predictors()) %>%
    # Remove zero-variance predictors
    recipes::step_zv(recipes::all_predictors()) %>%
    # Remove highly correlated predictors (keeps model stable)
    recipes::step_corr(recipes::all_numeric_predictors(), threshold = 0.95) %>%
    # Normalize numeric predictors
    recipes::step_normalize(recipes::all_numeric_predictors())

  # Create workflow set
  model_list <- lapply(names(model_specs), function(name) {
    model_specs[[name]]$spec
  })
  names(model_list) <- names(model_specs)

  # Define metrics
  metrics <- yardstick::metric_set(
    yardstick::roc_auc,
    yardstick::pr_auc,
    yardstick::accuracy,
    yardstick::sens,
    yardstick::spec
  )

  # Fit each model with initial tuning
  results_list <- list()

  for (model_name in names(model_specs)) {
    log_message(sprintf("    Fitting %s...", model_specs[[model_name]]$name))

    tryCatch({
      # Create workflow
      wf <- workflows::workflow() %>%
        workflows::add_recipe(recipe) %>%
        workflows::add_model(model_specs[[model_name]]$spec)

      # Initial grid search (small grid for comparison)
      initial_grid <- dials::grid_space_filling(
        model_specs[[model_name]]$params,
        size = 10
      )

      # Tune
      tune_results <- tune::tune_grid(
        wf,
        resamples = cv_folds$folds,
        grid = initial_grid,
        metrics = metrics,
        control = tune::control_grid(
          verbose = FALSE,
          save_pred = TRUE
        )
      )

      # Get best results
      best_params <- tune::select_best(tune_results, metric = "roc_auc")
      best_auc <- tune::show_best(tune_results, metric = "roc_auc", n = 1)$mean

      results_list[[model_name]] <- list(
        name = model_specs[[model_name]]$name,
        tune_results = tune_results,
        best_params = best_params,
        best_auc = best_auc,
        all_metrics = tune::collect_metrics(tune_results)
      )

      log_message(sprintf("      Best AUC: %.3f", best_auc))

    }, error = function(e) {
      log_warning(sprintf("      Model %s failed: %s", model_name, e$message))
      results_list[[model_name]] <- list(
        name = model_specs[[model_name]]$name,
        error = e$message,
        best_auc = 0
      )
    })
  }

  # Find best model
  aucs <- sapply(results_list, function(x) x$best_auc %||% 0)
  best_model_name <- names(which.max(aucs))

  # Create comparison summary
  comparison_df <- do.call(rbind, lapply(names(results_list), function(name) {
    res <- results_list[[name]]
    if (!is.null(res$error)) {
      data.frame(
        model = res$name,
        auc = NA,
        pr_auc = NA,
        accuracy = NA,
        status = "failed"
      )
    } else {
      metrics_summary <- res$all_metrics %>%
        dplyr::filter(.config == res$best_params$.config[1]) %>%
        dplyr::select(.metric, mean) %>%
        tidyr::pivot_wider(names_from = .metric, values_from = mean)

      data.frame(
        model = res$name,
        auc = metrics_summary$roc_auc %||% NA,
        pr_auc = metrics_summary$pr_auc %||% NA,
        accuracy = metrics_summary$accuracy %||% NA,
        status = "success"
      )
    }
  }))

  # Save comparison
  write.csv(comparison_df, file.path(output_dir, "model_comparison.csv"), row.names = FALSE)

  # ===========================================================================
  # GENERATE BENCHMARK VISUALIZATIONS
  # ===========================================================================

  figures <- list()

  # 1. Model comparison bar plot (AUC comparison)
  tryCatch({
    comparison_plot_df <- comparison_df %>%
      dplyr::filter(status == "success") %>%
      dplyr::arrange(dplyr::desc(auc)) %>%
      dplyr::mutate(
        model = factor(model, levels = model),
        is_best = model == comparison_df$model[which.max(comparison_df$auc)]
      )

    p_comparison <- ggplot2::ggplot(comparison_plot_df,
                                     ggplot2::aes(x = stats::reorder(model, auc), y = auc, fill = is_best)) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", auc)),
                         hjust = -0.1, size = 4) +
      ggplot2::scale_fill_manual(values = tryCatch(get_colors("boolean", cfg),
                                                    error = function(e) c("TRUE" = "#2166ac", "FALSE" = "#b2182b")),
                                  guide = "none") +
      ggplot2::coord_flip() +
      ggplot2::labs(
        title = "Model Comparison: AUC-ROC",
        subtitle = "Initial hyperparameter search (10 configurations per model)",
        x = NULL,
        y = "Cross-Validated AUC"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        panel.grid.major.y = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold")
      ) +
      ggplot2::ylim(0, min(1.15, max(comparison_plot_df$auc, na.rm = TRUE) * 1.15))

    figures$model_comparison <- p_comparison
    ggplot2::ggsave(file.path(output_dir, "benchmark_model_comparison.pdf"),
                    p_comparison, width = 8, height = 5)
    log_message("    Saved model comparison plot")
  }, error = function(e) {
    log_warning(sprintf("Could not create model comparison plot: %s", e$message))
  })

  # 2. Combined ROC curves for all models
  tryCatch({
    roc_data_list <- lapply(names(results_list), function(name) {
      res <- results_list[[name]]
      if (is.null(res$error) && !is.null(res$tune_results)) {
        # Get predictions from best configuration
        preds <- tune::collect_predictions(res$tune_results) %>%
          dplyr::filter(.config == res$best_params$.config[1])

        if (nrow(preds) > 0 && ".pred_NonStable" %in% names(preds)) {
          roc_obj <- yardstick::roc_curve(preds, truth = outcome, .pred_NonStable)
          roc_obj$model <- res$name
          return(roc_obj)
        }
      }
      return(NULL)
    })

    roc_data <- dplyr::bind_rows(roc_data_list[!sapply(roc_data_list, is.null)])

    if (nrow(roc_data) > 0) {
      # Add AUC to legend labels
      model_aucs <- comparison_df %>%
        dplyr::filter(status == "success") %>%
        dplyr::mutate(label = sprintf("%s (AUC=%.3f)", model, auc))

      roc_data <- roc_data %>%
        dplyr::left_join(model_aucs %>% dplyr::select(model, label), by = "model") %>%
        dplyr::mutate(model = label) %>%
        dplyr::arrange(model, 1 - specificity, sensitivity)

      p_roc_all <- ggplot2::ggplot(roc_data,
                                    ggplot2::aes(x = 1 - specificity, y = sensitivity, color = model)) +
        ggplot2::geom_step(direction = "vh", linewidth = 1) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
        ggplot2::scale_color_brewer(palette = "Set1") +
        ggplot2::labs(
          title = "ROC Curves: Model Comparison",
          subtitle = "Cross-validated predictions from best hyperparameter configuration",
          x = "False Positive Rate (1 - Specificity)",
          y = "True Positive Rate (Sensitivity)",
          color = "Model"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          legend.position = "bottom",
          legend.direction = "vertical",
          plot.title = ggplot2::element_text(face = "bold")
        ) +
        ggplot2::coord_equal()

      figures$roc_comparison <- p_roc_all
      ggplot2::ggsave(file.path(output_dir, "benchmark_roc_comparison.pdf"),
                      p_roc_all, width = 8, height = 8)
      log_message("    Saved ROC comparison plot")
    }
  }, error = function(e) {
    log_warning(sprintf("Could not create ROC comparison plot: %s", e$message))
  })

  # 3. Metrics heatmap (multiple metrics across models)
  tryCatch({
    metrics_long <- comparison_df %>%
      dplyr::filter(status == "success") %>%
      tidyr::pivot_longer(
        cols = c(auc, pr_auc, accuracy),
        names_to = "metric",
        values_to = "value"
      ) %>%
      dplyr::mutate(
        metric = dplyr::case_when(
          metric == "auc" ~ "AUC-ROC",
          metric == "pr_auc" ~ "PR-AUC",
          metric == "accuracy" ~ "Accuracy",
          TRUE ~ metric
        )
      )

    p_metrics <- ggplot2::ggplot(metrics_long,
                                  ggplot2::aes(x = metric, y = model, fill = value)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.5) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", value)), size = 4) +
      ggplot2::scale_fill_gradient2(
        low = tryCatch(get_gradient("performance", cfg)["low"], error = function(e) "#d73027"),
        mid = tryCatch(get_gradient("performance", cfg)["mid"], error = function(e) "#fee08b"),
        high = tryCatch(get_gradient("performance", cfg)["high"], error = function(e) "#1a9850"),
        midpoint = 0.6, limits = c(0.4, 1), na.value = "gray80"
      ) +
      ggplot2::labs(
        title = "Performance Metrics Comparison",
        x = NULL,
        y = NULL,
        fill = "Score"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
        panel.grid = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold")
      )

    figures$metrics_heatmap <- p_metrics
    ggplot2::ggsave(file.path(output_dir, "benchmark_metrics_heatmap.pdf"),
                    p_metrics, width = 7, height = 5)
    log_message("    Saved metrics heatmap")
  }, error = function(e) {
    log_warning(sprintf("Could not create metrics heatmap: %s", e$message))
  })

  # 4. Hyperparameter tuning visualization for each model
  for (name in names(results_list)) {
    res <- results_list[[name]]
    if (is.null(res$error) && !is.null(res$all_metrics)) {
      tryCatch({
        tune_metrics <- res$all_metrics %>%
          dplyr::filter(.metric == "roc_auc")

        if (nrow(tune_metrics) > 1) {
          # Get parameter names
          param_cols <- setdiff(names(tune_metrics),
                                c(".metric", ".estimator", "mean", "n", "std_err", ".config"))

          if (length(param_cols) > 0) {
            # Plot AUC vs first tuning parameter
            first_param <- param_cols[1]

            p_tune <- ggplot2::ggplot(tune_metrics,
                                       ggplot2::aes(x = .data[[first_param]], y = mean)) +
              ggplot2::geom_point(size = 3, color = tryCatch(get_colors("model", cfg)["Induction-Adjusted"],
                                                               error = function(e) "#d6604d")) +
              ggplot2::geom_errorbar(ggplot2::aes(ymin = mean - std_err, ymax = mean + std_err),
                                      width = 0.1, color = tryCatch(get_colors("model", cfg)["Induction-Adjusted"],
                                                                     error = function(e) "#d6604d")) +
              ggplot2::geom_smooth(method = "loess", se = FALSE, color = tryCatch(get_colors("model", cfg)["Network-Only"],
                                                                                   error = function(e) "#4393c3"),
                                    linetype = "dashed", formula = y ~ x) +
              ggplot2::labs(
                title = sprintf("Hyperparameter Tuning: %s", res$name),
                subtitle = sprintf("AUC-ROC across %d configurations", nrow(tune_metrics)),
                x = gsub("_", " ", first_param),
                y = "Cross-Validated AUC"
              ) +
              ggplot2::theme_minimal(base_size = 12) +
              ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

            figures[[paste0("tune_", name)]] <- p_tune
            ggplot2::ggsave(file.path(output_dir, sprintf("benchmark_tuning_%s.pdf", name)),
                            p_tune, width = 7, height = 5)
          }
        }
      }, error = function(e) {
        log_warning(sprintf("Could not create tuning plot for %s: %s", name, e$message))
      })
    }
  }

  log_message(sprintf("    Generated %d benchmark visualizations", length(figures)))

  list(
    results = results_list,
    comparison = comparison_df,
    best_model_name = best_model_name,
    best_auc = max(aucs),
    recipe = recipe,
    figures = figures
  )
}


#' Tune best model using Bayesian optimization
#'
#' Performs extensive hyperparameter tuning on the best-performing model
#' using Bayesian optimization.
#'
#' @param data Prepared modeling data
#' @param outcome Outcome variable name
#' @param features Feature names
#' @param best_model_name Name of best model from comparison
#' @param cv_folds Cross-validation folds
#' @param output_dir Output directory
#' @param cfg Configuration list (optional, for model parameters)
#' @return Tuned model object
tune_best_model <- function(data, outcome, features, best_model_name, cv_folds, output_dir, cfg = NULL) {

  # Get model specification
  model_specs <- define_model_specifications(cfg)
  model_spec <- model_specs[[best_model_name]]

  # Prepare data subset for modeling
  model_data <- data %>% dplyr::select(dplyr::all_of(c(outcome, features)))

  # Replace any NaN/Inf values with NA before recipe
  for (col in features) {
    if (col %in% names(model_data) && is.numeric(model_data[[col]])) {
      model_data[[col]][is.nan(model_data[[col]])] <- NA
      model_data[[col]][is.infinite(model_data[[col]])] <- NA
    }
  }

  # Create recipe with imputation and preprocessing
  recipe <- recipes::recipe(
    formula = as.formula(paste(outcome, "~ .")),
    data = model_data
  ) %>%
    # Impute missing values with median (before normalization)
    recipes::step_impute_median(recipes::all_numeric_predictors()) %>%
    # Remove zero-variance predictors
    recipes::step_zv(recipes::all_predictors()) %>%
    # Remove highly correlated predictors (keeps model stable)
    recipes::step_corr(recipes::all_numeric_predictors(), threshold = 0.95) %>%
    # Normalize numeric predictors
    recipes::step_normalize(recipes::all_numeric_predictors())

  # Create workflow
  wf <- workflows::workflow() %>%
    workflows::add_recipe(recipe) %>%
    workflows::add_model(model_spec$spec)

  # Get tuning parameters from config
  bench_cfg <- cfg$benchmarking
  bayes_iter <- bench_cfg$bayes_iter %||% 25
  n_grid <- bench_cfg$n_grid %||% 30
  tuning_method <- bench_cfg$tuning_method %||% "bayes"
  perf_metric <- bench_cfg$metric %||% "roc_auc"

  # Bayesian optimization
  log_message(sprintf("    Running %s optimization for %s...",
                      ifelse(tuning_method == "bayes", "Bayesian", "grid"),
                      model_spec$name))

  bayes_results <- NULL

  # Check if tune_bayes is available (requires GPfit package)
  if (tuning_method == "bayes" && requireNamespace("GPfit", quietly = TRUE)) {
    tryCatch({
      # tune_bayes is in the tune package, not finetune
      bayes_results <- tune::tune_bayes(
        wf,
        resamples = cv_folds$folds,
        param_info = model_spec$params,
        initial = 10,
        iter = bayes_iter,
        metrics = yardstick::metric_set(yardstick::roc_auc, yardstick::pr_auc),
        control = tune::control_bayes(
          verbose = FALSE,
          no_improve = 10,
          save_pred = TRUE
        )
      )

      best_params <- tune::select_best(bayes_results, metric = perf_metric)

    }, error = function(e) {
      log_warning(sprintf("    Bayesian optimization failed: %s. Falling back to grid search.", e$message))
      bayes_results <- NULL
    })
  } else if (tuning_method == "bayes") {
    log_message("    Note: GPfit package not installed, using grid search instead of Bayesian optimization")
  }

  # Fallback to grid search if Bayesian fails or not requested
  if (is.null(bayes_results)) {
    grid <- dials::grid_space_filling(model_spec$params, size = n_grid)

    bayes_results <- tune::tune_grid(
      wf,
      resamples = cv_folds$folds,
      grid = grid,
      metrics = yardstick::metric_set(yardstick::roc_auc, yardstick::pr_auc),
      control = tune::control_grid(verbose = FALSE, save_pred = TRUE)
    )

    best_params <- tune::select_best(bayes_results, metric = "roc_auc")
  }

  # Finalize workflow with best parameters
  final_wf <- tune::finalize_workflow(wf, best_params)

  # Fit final model on all data
  final_fit <- parsnip::fit(final_wf, data = data %>% dplyr::select(dplyr::all_of(c(outcome, features))))

  # Get CV predictions for evaluation
  cv_predictions <- tune::collect_predictions(bayes_results) %>%
    dplyr::filter(.config == best_params$.config[1])

  list(
    model_name = model_spec$name,
    workflow = final_wf,
    final_fit = final_fit,
    tune_results = bayes_results,
    best_params = best_params,
    cv_predictions = cv_predictions,
    recipe = recipe
  )
}


#' Comprehensive evaluation of benchmarked model
#'
#' Generates evaluation metrics, PR curves, and variable importance.
#'
#' @param tuned_model Tuned model object
#' @param data Prepared modeling data
#' @param outcome Outcome variable name
#' @param features Feature names
#' @param cv_folds Cross-validation folds
#' @param output_dir Output directory
#' @return List with evaluation results and figures
evaluate_benchmarked_model <- function(tuned_model, data, outcome, features, cv_folds, output_dir, cfg = NULL) {

  results <- list(metrics = list(), figures = list())

  cv_preds <- tuned_model$cv_predictions

  # ===========================================================================
  # 1. Performance Metrics
  # ===========================================================================

  # ROC-AUC
  roc_obj <- pROC::roc(
    response = cv_preds[[outcome]],
    predictor = cv_preds$.pred_NonStable,
    levels = c("Stable", "NonStable"),
    direction = "<"
  )

  auc_val <- as.numeric(pROC::auc(roc_obj))
  auc_ci <- pROC::ci.auc(roc_obj)

  # PR-AUC
  pr_auc <- yardstick::pr_auc_vec(
    truth = cv_preds[[outcome]],
    estimate = cv_preds$.pred_NonStable,
    event_level = "second"
  )

  # Optimal threshold (Youden's J)
  coords <- pROC::coords(roc_obj, "best", best.method = "youden")
  optimal_threshold <- coords$threshold

  # Classification metrics at optimal threshold
  cv_preds <- cv_preds %>%
    dplyr::mutate(
      .pred_class_optimal = factor(
        dplyr::if_else(.pred_NonStable >= optimal_threshold, "NonStable", "Stable"),
        levels = c("Stable", "NonStable")
      )
    )

  conf_mat <- yardstick::conf_mat(cv_preds, truth = !!rlang::sym(outcome), estimate = .pred_class_optimal)

  results$metrics <- list(
    auc = auc_val,
    auc_ci_lower = auc_ci[1],
    auc_ci_upper = auc_ci[3],
    pr_auc = pr_auc,
    sensitivity = coords$sensitivity,
    specificity = coords$specificity,
    optimal_threshold = optimal_threshold,
    confusion_matrix = conf_mat
  )

  log_message(sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)",
                      auc_val, auc_ci[1], auc_ci[3]))
  log_message(sprintf("    PR-AUC: %.3f", pr_auc))

  # ===========================================================================
  # 2. Variable Importance
  # ===========================================================================

  log_message("    Calculating variable importance...")

  tryCatch({
    # Extract fitted model
    fitted_model <- tuned_model$final_fit %>%
      workflows::extract_fit_parsnip()

    # Get VIP scores
    vip_scores <- vip::vi(fitted_model)

    results$variable_importance <- vip_scores

    # Save VIP
    write.csv(vip_scores, file.path(output_dir, "variable_importance.csv"), row.names = FALSE)

    # Generate VIP plot
    p_vip <- vip::vip(fitted_model, num_features = min(15, nrow(vip_scores))) +
      ggplot2::labs(
        title = sprintf("Variable Importance: %s", tuned_model$model_name),
        subtitle = "Top predictive features"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "variable_importance_plot.pdf")
    save_plot(path, p_vip, width = 10, height = 8)
    results$figures$vip <- path

  }, error = function(e) {
    log_warning(sprintf("    Variable importance calculation failed: %s", e$message))
  })

  # ===========================================================================
  # 3. ROC and PR Curve Plots
  # ===========================================================================

  # ROC Curve
  roc_df <- data.frame(
    sensitivity = roc_obj$sensitivities,
    specificity = roc_obj$specificities,
    threshold = roc_obj$thresholds
  )
  roc_df <- roc_df[order(1 - roc_df$specificity, roc_df$sensitivity), ]

  p_roc <- ggplot2::ggplot(roc_df, ggplot2::aes(x = 1 - specificity, y = sensitivity)) +
    ggplot2::geom_step(direction = "vh",
                       color = tryCatch(get_colors("model", cfg)["Combined"],
                                        error = function(e) "#2166ac"), linewidth = 1.2) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    ggplot2::annotate("text", x = 0.7, y = 0.2,
                      label = sprintf("AUC = %.3f\n(95%% CI: %.3f - %.3f)",
                                      auc_val, auc_ci[1], auc_ci[3]),
                      size = 5) +
    ggplot2::labs(
      title = sprintf("ROC Curve: %s", tuned_model$model_name),
      subtitle = "Repeated stratified k-fold cross-validation",
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    theme_tcr() +
    ggplot2::coord_equal()

  path <- file.path(output_dir, "roc_curve_benchmarked.pdf")
  save_plot(path, p_roc, width = 8, height = 8)
  results$figures$roc <- path

  # PR Curve
  pr_df <- cv_preds %>%
    dplyr::arrange(dplyr::desc(.pred_NonStable)) %>%
    dplyr::mutate(
      tp = cumsum(!!rlang::sym(outcome) == "NonStable"),
      fp = cumsum(!!rlang::sym(outcome) == "Stable"),
      precision = tp / (tp + fp),
      recall = tp / sum(!!rlang::sym(outcome) == "NonStable")
    )

  p_pr <- ggplot2::ggplot(pr_df, ggplot2::aes(x = recall, y = precision)) +
    ggplot2::geom_line(color = tryCatch(get_colors("model", cfg)["Network-Only"],
                                        error = function(e) "#4393c3"), linewidth = 1.2) +
    ggplot2::annotate("text", x = 0.7, y = 0.2,
                      label = sprintf("PR-AUC = %.3f", pr_auc),
                      size = 5) +
    ggplot2::labs(
      title = sprintf("Precision-Recall Curve: %s", tuned_model$model_name),
      subtitle = "Repeated stratified k-fold cross-validation",
      x = "Recall (Sensitivity)",
      y = "Precision"
    ) +
    theme_tcr()

  path <- file.path(output_dir, "pr_curve_benchmarked.pdf")
  save_plot(path, p_pr, width = 8, height = 8)
  results$figures$pr <- path

  # ===========================================================================
  # 4. Confusion Matrix Plot
  # ===========================================================================

  tryCatch({
    conf_mat_data <- as.data.frame(conf_mat$table) %>%
      dplyr::mutate(
        Prediction = as.character(Prediction),
        Truth = as.character(Truth),
        # For fill coloring
        is_correct = Prediction == Truth
      )

    # Calculate percentages
    total <- sum(conf_mat_data$Freq)
    conf_mat_data <- conf_mat_data %>%
      dplyr::mutate(
        pct = Freq / total * 100,
        label = sprintf("%d\n(%.1f%%)", Freq, pct)
      )

    p_conf <- ggplot2::ggplot(conf_mat_data,
                               ggplot2::aes(x = Prediction, y = Truth, fill = Freq)) +
      ggplot2::geom_tile(color = "white", linewidth = 2) +
      ggplot2::geom_text(ggplot2::aes(label = label), size = 5.5, fontface = "bold") +
      ggplot2::scale_fill_gradient(low = "white", high = "#0072B2", guide = "none") +
      ggplot2::scale_y_discrete(limits = rev) +
      ggplot2::labs(
        x = "Predicted Class",
        y = "Actual Class"
      ) +
      theme_tcr() +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      ) +
      ggplot2::coord_equal()

    path <- file.path(output_dir, "confusion_matrix_benchmarked.pdf")
    save_plot(path, p_conf, width = 5.5, height = 5)
    results$figures$confusion <- path
    log_message("    Saved confusion matrix plot")
  }, error = function(e) {
    log_warning(sprintf("    Confusion matrix plot failed: %s", e$message))
  })

  # ===========================================================================
  # 5. Probability Distribution Plot
  # ===========================================================================

  tryCatch({
    p_dist <- ggplot2::ggplot(cv_preds,
                               ggplot2::aes(x = .pred_NonStable, fill = !!rlang::sym(outcome))) +
      ggplot2::geom_density(alpha = 0.6) +
      ggplot2::geom_vline(xintercept = optimal_threshold, linetype = "dashed", color = "black") +
      ggplot2::annotate("text", x = optimal_threshold + 0.05, y = Inf,
                        label = sprintf("Threshold\n%.3f", optimal_threshold),
                        vjust = 1.5, size = 3.5) +
      ggplot2::scale_fill_manual(
        values = c("Stable" = tryCatch(get_colors("binary_outcome", cfg)["Stable"],
                                       error = function(e) "#4575b4"),
                   "NonStable" = tryCatch(get_colors("binary_outcome", cfg)["Non-Stable"],
                                          error = function(e) "#d73027")),
        labels = c("Stable", "Non-Stable")
      ) +
      ggplot2::labs(
        title = "Predicted Probability Distribution",
        subtitle = "By true outcome class",
        x = "Predicted Probability of Non-Stable",
        y = "Density",
        fill = "True Outcome"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold"),
        legend.position = "bottom"
      )

    path <- file.path(output_dir, "probability_distribution_benchmarked.pdf")
    save_plot(path, p_dist, width = 8, height = 6)
    results$figures$prob_dist <- path
    log_message("    Saved probability distribution plot")
  }, error = function(e) {
    log_warning(sprintf("    Probability distribution plot failed: %s", e$message))
  })

  # ===========================================================================
  # 6. Predictions for Alluvial Plot
  # ===========================================================================

  # Create predictions dataframe for alluvial visualization
  results$predictions_df <- cv_preds %>%
    dplyr::mutate(
      actual = as.character(!!rlang::sym(outcome)),
      predicted = as.character(.pred_class_optimal),
      predicted_prob = .pred_NonStable
    ) %>%
    dplyr::select(.row, actual, predicted, predicted_prob)

  # Add sample information
  results$predictions_df <- results$predictions_df %>%
    dplyr::left_join(
      data %>%
        dplyr::mutate(.row = dplyr::row_number()) %>%
        dplyr::select(.row, sample_id),
      by = ".row"
    )

  # Save predictions
  write.csv(results$predictions_df, file.path(output_dir, "cv_predictions_benchmarked.csv"), row.names = FALSE)

  results$roc_data <- roc_df
  results$pr_data <- pr_df

  results
}


#' Evaluate HLA feature contribution to model
#'
#' Tests whether adding HLA features improves model performance using
#' DeLong test for comparing ROC curves.
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param hla_results HLA analysis results
#' @param benchmark_results Benchmarking results without HLA
#' @return List with comparison results
#' @export
evaluate_hla_contribution <- function(cfg, unified_df, hla_results, benchmark_results) {

  log_message("Evaluating HLA feature contribution...")

  # Prepare data with HLA features
  model_data_with_hla <- prepare_benchmarking_data(unified_df, hla_results, cfg)

  # Prepare data without HLA features
  model_data_no_hla <- prepare_benchmarking_data(unified_df, NULL, cfg)

  # Identify HLA-specific features
  hla_features <- setdiff(model_data_with_hla$features, model_data_no_hla$features)

  if (length(hla_features) == 0) {
    log_message("  No HLA-specific features available for comparison")
    return(list(
      status = "no_hla_features",
      hla_features = character(0)
    ))
  }

  log_message(sprintf("  HLA features: %s", paste(hla_features, collapse = ", ")))

  # Get best model specification (use cfg for consistent parameters)
  model_specs <- define_model_specifications(cfg)
  best_model_name <- benchmark_results$best_model$model_name

  # Determine which spec to use (convert display name back to key)
  spec_key <- names(model_specs)[sapply(model_specs, function(x) x$name == best_model_name)]
  if (length(spec_key) == 0) spec_key <- "elastic_net"  # Default

  # Create CV folds
  cv_folds <- create_lopo_folds(model_data_with_hla$data, model_data_with_hla$group_var)

  # Fit model WITH HLA features
  log_message("  Fitting model with HLA features...")

  # Prepare data and clean NaN/Inf values
  data_with_features <- model_data_with_hla$data %>%
    dplyr::select(dplyr::all_of(c(model_data_with_hla$outcome, model_data_with_hla$features)))

  for (col in model_data_with_hla$features) {
    if (col %in% names(data_with_features) && is.numeric(data_with_features[[col]])) {
      data_with_features[[col]][is.nan(data_with_features[[col]])] <- NA
      data_with_features[[col]][is.infinite(data_with_features[[col]])] <- NA
    }
  }

  recipe_with <- recipes::recipe(
    formula = as.formula(paste(model_data_with_hla$outcome, "~ .")),
    data = data_with_features
  ) %>%
    # Impute missing values with median (before normalization)
    recipes::step_impute_median(recipes::all_numeric_predictors()) %>%
    # Remove zero-variance predictors
    recipes::step_zv(recipes::all_predictors()) %>%
    # Remove highly correlated predictors
    recipes::step_corr(recipes::all_numeric_predictors(), threshold = 0.95) %>%
    # Normalize numeric predictors
    recipes::step_normalize(recipes::all_numeric_predictors())

  wf_with <- workflows::workflow() %>%
    workflows::add_recipe(recipe_with) %>%
    workflows::add_model(model_specs[[spec_key]]$spec)

  # Quick tune
  grid <- dials::grid_space_filling(model_specs[[spec_key]]$params, size = 15)

  results_with <- tune::tune_grid(
    wf_with,
    resamples = cv_folds$folds,
    grid = grid,
    metrics = yardstick::metric_set(yardstick::roc_auc),
    control = tune::control_grid(verbose = FALSE)
  )

  auc_with <- tune::show_best(results_with, metric = "roc_auc", n = 1)$mean

  # Fit model WITHOUT HLA features
  log_message("  Fitting model without HLA features...")

  features_no_hla <- setdiff(model_data_with_hla$features, hla_features)

  # Prepare data and clean NaN/Inf values
  data_without_features <- model_data_with_hla$data %>%
    dplyr::select(dplyr::all_of(c(model_data_no_hla$outcome, features_no_hla)))

  for (col in features_no_hla) {
    if (col %in% names(data_without_features) && is.numeric(data_without_features[[col]])) {
      data_without_features[[col]][is.nan(data_without_features[[col]])] <- NA
      data_without_features[[col]][is.infinite(data_without_features[[col]])] <- NA
    }
  }

  recipe_without <- recipes::recipe(
    formula = as.formula(paste(model_data_no_hla$outcome, "~ .")),
    data = data_without_features
  ) %>%
    # Impute missing values with median (before normalization)
    recipes::step_impute_median(recipes::all_numeric_predictors()) %>%
    # Remove zero-variance predictors
    recipes::step_zv(recipes::all_predictors()) %>%
    # Remove highly correlated predictors
    recipes::step_corr(recipes::all_numeric_predictors(), threshold = 0.95) %>%
    # Normalize numeric predictors
    recipes::step_normalize(recipes::all_numeric_predictors())

  wf_without <- workflows::workflow() %>%
    workflows::add_recipe(recipe_without) %>%
    workflows::add_model(model_specs[[spec_key]]$spec)

  results_without <- tune::tune_grid(
    wf_without,
    resamples = cv_folds$folds,
    grid = grid,
    metrics = yardstick::metric_set(yardstick::roc_auc),
    control = tune::control_grid(verbose = FALSE)
  )

  auc_without <- tune::show_best(results_without, metric = "roc_auc", n = 1)$mean

  # Compare using DeLong test
  delong_p <- NA
  tryCatch({
    cv_preds_with <- tune::collect_predictions(results_with)
    cv_preds_without <- tune::collect_predictions(results_without)

    roc_with <- pROC::roc(cv_preds_with[[model_data_with_hla$outcome]],
                          cv_preds_with$.pred_NonStable,
                          levels = c("Stable", "NonStable"), direction = "<")
    roc_without <- pROC::roc(cv_preds_without[[model_data_no_hla$outcome]],
                              cv_preds_without$.pred_NonStable,
                              levels = c("Stable", "NonStable"), direction = "<")

    delong_test <- pROC::roc.test(roc_with, roc_without, method = "delong")
    delong_p <- delong_test$p.value

  }, error = function(e) {
    log_warning(sprintf("  DeLong test failed: %s", e$message))
  })

  # Summary
  log_message(sprintf("  AUC with HLA: %.3f", auc_with))
  log_message(sprintf("  AUC without HLA: %.3f", auc_without))
  log_message(sprintf("  Improvement: %.3f", auc_with - auc_without))
  if (!is.na(delong_p)) {
    log_message(sprintf("  DeLong test p-value: %.4f", delong_p))
  }

  list(
    status = "completed",
    hla_features = hla_features,
    auc_with_hla = auc_with,
    auc_without_hla = auc_without,
    auc_improvement = auc_with - auc_without,
    delong_p_value = delong_p,
    significant = !is.na(delong_p) && delong_p < 0.05
  )
}


#' Deprecated alias for create_stratified_cv_folds()
#'
#' The old name described leave-one-patient-out, which this never implemented.
#' @keywords internal
create_lopo_folds <- function(data, group_var, outcome_var = "outcome") {
  warning("create_lopo_folds() is deprecated and was misnamed: it builds stratified k-fold, not leave-one-out. Use create_stratified_cv_folds().",
          call. = FALSE)
  create_stratified_cv_folds(data, group_var, outcome_var)
}
