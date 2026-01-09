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
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(survival)
  library(pROC)
  library(caret)
})

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Safe logging function
log_message <- function(msg) {
  message(sprintf("[%s] %s", Sys.time(), msg))
}

#' Calculate trajectory slope for a patient's metric over time
#' @param df Dataframe with timepoint and metric columns
#' @param metric_col Name of the metric column
#' @return Slope coefficient or NA if insufficient data
calculate_trajectory_slope <- function(df, metric_col) {
  if(nrow(df) < 2 || all(is.na(df[[metric_col]]))) {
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

  if(length(available_metrics) == 0) {
    warning("No trajectory metrics available")
    return(NULL)
  }

  # Calculate per-patient, per-tissue trajectories
  trajectory_df <- unified_df %>%
    dplyr::filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::filter(n() >= 2) %>%  # Need at least 2 timepoints
    dplyr::arrange(timepoint) %>%
    dplyr::summarise(
      n_timepoints = n(),
      first_timepoint = min(timepoint),
      last_timepoint = max(timepoint),
      status_3mo = first(status_3mo),
      # Calculate slopes for each metric
      across(
        all_of(available_metrics),
        list(
          slope = ~calculate_trajectory_slope(cur_data(), cur_column()),
          early_mean = ~mean(.[timepoint <= 3], na.rm = TRUE),
          late_mean = ~mean(.[timepoint > 3], na.rm = TRUE),
          change = ~(last(.) - first(.)) / first(.) * 100  # Percent change
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )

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

  if(is.null(trajectory_df) || nrow(trajectory_df) < 20) {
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

  if(length(feature_cols) < 2) {
    warning("Insufficient valid features for modeling")
    return(NULL)
  }

  # Remove NAs for modeling
  model_data <- model_df %>%
    dplyr::select(sample_id, tissue, is_reject, all_of(feature_cols)) %>%
    tidyr::drop_na()

  if(nrow(model_data) < 15) {
    warning("Insufficient complete cases for modeling")
    return(NULL)
  }

  # Train logistic regression model
  set.seed(42)

  # Use LOOCV
  train_control <- caret::trainControl(
    method = "LOOCV",
    classProbs = TRUE,
    summaryFunction = caret::twoClassSummary
  )

  model <- tryCatch({
    caret::train(
      x = model_data[, feature_cols],
      y = model_data$is_reject,
      method = "glm",
      family = "binomial",
      trControl = train_control,
      metric = "ROC"
    )
  }, error = function(e) {
    message("GLM failed, trying regularized logistic regression")
    caret::train(
      x = model_data[, feature_cols],
      y = model_data$is_reject,
      method = "glmnet",
      trControl = train_control,
      metric = "ROC",
      tuneLength = 5
    )
  })

  # Calculate ROC
  predictions <- predict(model, newdata = model_data[, feature_cols], type = "prob")
  roc_obj <- pROC::roc(model_data$is_reject, predictions$Reject)

  results <- list(
    model = model,
    roc = roc_obj,
    auc = pROC::auc(roc_obj),
    ci = pROC::ci.auc(roc_obj),
    features_used = feature_cols,
    n_samples = nrow(model_data),
    model_data = model_data
  )

  log_message(sprintf("Early warning model AUC: %.3f (95%% CI: %.3f - %.3f)",
                      results$auc, results$ci[1], results$ci[3]))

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

  if(nrow(pretx_df) < 15) {
    warning("Insufficient pre-transplant samples for risk model")
    return(NULL)
  }

  log_message(sprintf("Pre-transplant samples: %d", nrow(pretx_df)))

  # Select features available at pre-transplant
  candidate_features <- c(
    "modularity", "density", "mean_degree", "global_clust_coef",
    "CD8_DRTC_fraction", "CD4_DRTC_fraction",
    "giant_comp_frac", "n_communities", "n_nodes",
    "hla_mismatch_num", "degree_entropy", "mean_local_clust"
  )

  available_features <- intersect(candidate_features, colnames(pretx_df))

  # Remove features with >30% NA
  na_rates <- sapply(pretx_df[, available_features], function(x) mean(is.na(x)))
  valid_features <- names(na_rates)[na_rates < 0.3]

  if(length(valid_features) < 3) {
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
    dplyr::select(sample_id, is_reject, status_3mo, all_of(valid_features)) %>%
    tidyr::drop_na()

  if(nrow(model_df) < 10) {
    warning("Insufficient complete cases for pre-transplant model")
    return(NULL)
  }

  # Train Random Forest model with LOOCV
  set.seed(42)

  train_control <- caret::trainControl(
    method = "LOOCV",
    classProbs = TRUE,
    summaryFunction = caret::twoClassSummary
  )

  rf_model <- tryCatch({
    caret::train(
      x = model_df[, valid_features],
      y = model_df$is_reject,
      method = "rf",
      trControl = train_control,
      metric = "ROC",
      ntree = 500,
      importance = TRUE,
      tuneGrid = data.frame(mtry = max(2, floor(sqrt(length(valid_features)))))
    )
  }, error = function(e) {
    message(sprintf("RF model failed: %s", e$message))
    NULL
  })

  if(is.null(rf_model)) {
    return(NULL)
  }

  # Get predictions and ROC
  predictions <- predict(rf_model, newdata = model_df[, valid_features], type = "prob")
  roc_obj <- pROC::roc(model_df$is_reject, predictions$Reject)

  # Calculate risk scores
  model_df$risk_score <- predictions$Reject

  # Create risk categories
  model_df <- model_df %>%
    dplyr::mutate(
      risk_category = dplyr::case_when(
        risk_score < 0.33 ~ "Low",
        risk_score < 0.67 ~ "Medium",
        TRUE ~ "High"
      ),
      risk_category = factor(risk_category, levels = c("Low", "Medium", "High"))
    )

  # Variable importance
  var_imp <- caret::varImp(rf_model)$importance
  var_imp$feature <- rownames(var_imp)
  var_imp <- var_imp %>% dplyr::arrange(dplyr::desc(Overall))

  results <- list(
    model = rf_model,
    roc = roc_obj,
    auc = pROC::auc(roc_obj),
    ci = pROC::ci.auc(roc_obj),
    features_used = valid_features,
    importance = var_imp,
    risk_scores = model_df %>% dplyr::select(sample_id, status_3mo, risk_score, risk_category),
    n_samples = nrow(model_df)
  )

  # Cross-tabulation of risk categories vs outcomes
  results$risk_table <- table(model_df$risk_category, model_df$status_3mo)

  log_message(sprintf("Pre-transplant risk model AUC: %.3f", results$auc))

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

  if(is.null(overlap_results) || nrow(overlap_results) == 0) {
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
  if("status_3mo" %in% colnames(divergence_df)) {

    # Test if divergence differs by outcome
    divergence_tests <- list()

    for(metric in c("jaccard_divergence", "kidney_unique_change", "relative_divergence")) {
      if(metric %in% colnames(divergence_df)) {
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
      n = n(),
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

  if(length(drtc_cols) == 0) {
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
      n_timepoints = n(),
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
  if("status_3mo" %in% colnames(drtc_summary) &&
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

  if(length(available_metrics) == 0) {
    warning("No metrics available for personalized thresholds")
    return(NULL)
  }

  # Calculate personal reference values from early timepoints
  personal_reference <- unified_df %>%
    dplyr::filter(timepoint %in% reference_timepoints) %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::summarise(
      n_reference = n(),
      across(
        all_of(available_metrics),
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
  for(metric in available_metrics) {
    mean_col <- paste0(metric, "_ref_mean")
    sd_col <- paste0(metric, "_ref_sd")

    if(mean_col %in% colnames(monitored_df) && sd_col %in% colnames(monitored_df)) {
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
  if(length(alert_cols) > 0) {
    monitored_df$n_alerts <- rowSums(monitored_df[, alert_cols], na.rm = TRUE)
    monitored_df$any_alert <- monitored_df$n_alerts > 0
  }

  # Summary statistics
  alert_summary <- monitored_df %>%
    dplyr::filter(!timepoint %in% reference_timepoints) %>%  # Exclude reference period
    dplyr::group_by(status_3mo) %>%
    dplyr::summarise(
      n_observations = n(),
      pct_any_alert = mean(any_alert, na.rm = TRUE) * 100,
      mean_n_alerts = mean(n_alerts, na.rm = TRUE),
      across(
        all_of(paste0(available_metrics, "_alert")),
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
run_clinical_monitoring_analysis <- function(
    unified_df,
    overlap_results = NULL,
    cfg
) {

  log_message("═══════════════════════════════════════════════════════")
  log_message("CLINICAL MONITORING ANALYSIS")
  log_message("═══════════════════════════════════════════════════════")

  results <- list()

  # Create output directory
  output_dir <- file.path(cfg$paths$summary_dir, "ClinicalMonitoring")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Trajectory Analysis
  log_message("[1/5] Trajectory-based early warning...")
  results$trajectories <- calculate_trajectory_features(unified_df, cfg)
  if(!is.null(results$trajectories)) {
    results$early_warning_model <- build_early_warning_model(results$trajectories, unified_df)
  }

  # 2. Pre-transplant Risk Stratification
  log_message("[2/5] Pre-transplant risk stratification...")
  results$pretx_risk <- build_pretransplant_risk_model(unified_df, cfg)

  # 3. Tissue Divergence Analysis
  log_message("[3/5] Tissue divergence analysis...")
  if(!is.null(overlap_results)) {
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
  if(!is.null(results$trajectories)) {
    write_csv(results$trajectories, file.path(output_dir, "trajectory_features.csv"))
  }

  if(!is.null(results$pretx_risk$risk_scores)) {
    write_csv(results$pretx_risk$risk_scores, file.path(output_dir, "pretx_risk_scores.csv"))
  }

  if(!is.null(results$drtc_dynamics$summary)) {
    write_csv(results$drtc_dynamics$summary, file.path(output_dir, "drtc_dynamics_summary.csv"))
  }

  if(!is.null(results$personalized$alert_summary)) {
    write_csv(results$personalized$alert_summary, file.path(output_dir, "alert_summary.csv"))
  }

  # Generate summary report
  generate_clinical_monitoring_report(results, output_dir)

  log_message("═══════════════════════════════════════════════════════")
  log_message("CLINICAL MONITORING ANALYSIS COMPLETE")
  log_message(sprintf("Output directory: %s", output_dir))
  log_message("═══════════════════════════════════════════════════════")

  return(results)
}


#' Generate clinical monitoring summary report
#' @param results Results from run_clinical_monitoring_analysis
#' @param output_dir Output directory
generate_clinical_monitoring_report <- function(results, output_dir) {

  sink(file.path(output_dir, "clinical_monitoring_report.txt"))

  cat("═══════════════════════════════════════════════════════════════════════\n")
  cat("CLINICAL MONITORING ANALYSIS REPORT\n")
  cat(sprintf("Generated: %s\n", Sys.time()))
  cat("═══════════════════════════════════════════════════════════════════════\n\n")

  # 1. Trajectory Analysis
  cat("1. TRAJECTORY-BASED EARLY WARNING\n")
  cat("─────────────────────────────────\n")
  if(!is.null(results$trajectories)) {
    cat(sprintf("  Patient-tissue combinations analyzed: %d\n", nrow(results$trajectories)))

    if(!is.null(results$early_warning_model)) {
      cat(sprintf("  Early warning model AUC: %.3f (95%% CI: %.3f - %.3f)\n",
                  results$early_warning_model$auc,
                  results$early_warning_model$ci[1],
                  results$early_warning_model$ci[3]))
      cat(sprintf("  Features used: %s\n",
                  paste(results$early_warning_model$features_used, collapse = ", ")))
    }
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 2. Pre-transplant Risk
  cat("2. PRE-TRANSPLANT RISK STRATIFICATION\n")
  cat("─────────────────────────────────────\n")
  if(!is.null(results$pretx_risk)) {
    cat(sprintf("  Samples: %d\n", results$pretx_risk$n_samples))
    cat(sprintf("  Model AUC: %.3f (95%% CI: %.3f - %.3f)\n",
                results$pretx_risk$auc,
                results$pretx_risk$ci[1],
                results$pretx_risk$ci[3]))
    cat("\n  Top 5 features:\n")
    top5 <- head(results$pretx_risk$importance, 5)
    for(i in 1:nrow(top5)) {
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
  cat("─────────────────────────────\n")
  if(!is.null(results$tissue_divergence)) {
    cat("  Summary by outcome:\n")
    print(results$tissue_divergence$summary)
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 4. DRTC Dynamics
  cat("4. DRTC NETWORK DYNAMICS\n")
  cat("────────────────────────\n")
  if(!is.null(results$drtc_dynamics)) {
    cat(sprintf("  Patient-tissue combinations: %d\n", nrow(results$drtc_dynamics$summary)))

    if(!is.null(results$drtc_dynamics$outcome_test)) {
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
  cat("─────────────────────────────────────\n")
  if(!is.null(results$personalized)) {
    cat(sprintf("  Metrics monitored: %s\n",
                paste(results$personalized$metrics_monitored, collapse = ", ")))
    cat("\n  Alert summary by outcome:\n")
    print(results$personalized$alert_summary)
  } else {
    cat("  Not available\n")
  }

  cat("\n═══════════════════════════════════════════════════════════════════════\n")

  sink()
}
