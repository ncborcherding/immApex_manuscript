# ==============================================================================
# PIPELINE STEP 08: LONGITUDINAL DELTA ANALYSIS
# ==============================================================================
#
# This module analyzes longitudinal changes in TCR network metrics between
# timepoint 0 (pre-transplant) and timepoint 3 (3 months post-transplant):
#
# DESCRIPTIVE ANALYSIS:
#   - Delta (tp3 - tp0) computation for all metrics, both tissues
#   - Univariate comparisons of deltas by outcome group (Stable vs NonStable)
#   - Visualizations: waterfalls, heatmaps, volcano, spaghetti, violins
#
# ENSEMBLE MODELING (PBMC only):
#   - Weighted average ensemble: Step 6 TCR baseline + delta sub-model
#   - Same architecture as Step 7 HLA ensemble
#   - Permutation test + DeLong test for delta contribution
#
# Depends on: R/core/utils.R, glmnet, pROC
# Inputs: unified_graph_metrics.csv, Step 6 prediction results
# Outputs: Delta analysis results and ensemble model comparison
#
# ==============================================================================

LONGITUDINAL_SEED <- 42


# ==============================================================================
# METRIC DEFINITIONS FOR LONGITUDINAL ANALYSIS
# ==============================================================================

#' Get network metrics for delta computation
#'
#' Delegates to the canonical get_metric_definitions() from utils.R.
#' Prioritizes size-normalized metrics for longitudinal modeling.
#'
#' @param df Optional dataframe to filter by available columns
#' @return List with metric vectors by category
#' @noRd
get_longitudinal_metrics <- function(df = NULL) {
  defs <- get_metric_definitions(df)

  resid_metrics <- defs$resid
  drtc_metrics <- c(defs$drtc, defs$drtc_resid)
  raw_metrics <- defs$raw
  all_metrics <- defs$all

  list(
    resid = resid_metrics,
    drtc = drtc_metrics,
    raw = raw_metrics,
    all = all_metrics,
    preferred = c(resid_metrics, drtc_metrics)
  )
}


# ==============================================================================
# DELTA COMPUTATION
# ==============================================================================

#' Compute patient-level deltas (timepoint 3 - timepoint 0)
#'
#' For each tissue, identifies patients with paired data at both timepoints
#' and computes the change in each network metric.
#'
#' @param unified_df Unified network metrics dataframe
#' @param cfg Configuration list
#' @return List with delta dataframes, metric names, and paired counts
#' @noRd
compute_patient_deltas <- function(unified_df, cfg) {

  baseline_tp <- cfg$longitudinal$baseline_timepoint %||% 0
  followup_tp <- cfg$longitudinal$followup_timepoint %||% 3
  tissues <- cfg$longitudinal$descriptive_tissues %||% c("PBMC", "Kidney")

  metrics <- get_longitudinal_metrics(unified_df)
  all_metric_names <-  metrics$all[!metrics$all %in% metrics$raw]

  log_message(sprintf("    Computing deltas (tp%d - tp%d) for %d metrics",
                      followup_tp, baseline_tp, length(all_metric_names)))

  tissue_deltas <- list()
  n_paired <- list()

  for (tiss in tissues) {
    # Get data at each timepoint
    tp0_data <- unified_df %>%
      dplyr::filter(timepoint == baseline_tp, tissue == tiss, !is.na(status_3mo)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE)

    tp3_data <- unified_df %>%
      dplyr::filter(timepoint == followup_tp, tissue == tiss, !is.na(status_3mo)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE)

    # Find paired patients
    paired_ids <- intersect(tp0_data$sample_id, tp3_data$sample_id)
    n_paired[[tiss]] <- length(paired_ids)

    if (length(paired_ids) == 0) {
      log_warning(sprintf("    No paired patients found for %s tissue", tiss))
      next
    }

    tp0_paired <- tp0_data %>% dplyr::filter(sample_id %in% paired_ids)
    tp3_paired <- tp3_data %>% dplyr::filter(sample_id %in% paired_ids)

    # Compute delta for each metric using explicit join (not row-order alignment)
    available_metrics <- intersect(all_metric_names, names(tp0_paired))
    available_metrics <- intersect(available_metrics, names(tp3_paired))

    # Build joined dataframe: one row per patient with tp0 and tp3 values
    meta_cols <- c("sample_id", "status_3mo")
    if ("induction" %in% names(tp0_paired)) meta_cols <- c(meta_cols, "induction")

    tp0_select <- tp0_paired %>%
      dplyr::select(dplyr::all_of(c(meta_cols, available_metrics))) %>%
      dplyr::rename_with(~ paste0(., "_tp0"), .cols = dplyr::all_of(available_metrics))
    tp3_select <- tp3_paired %>%
      dplyr::select(dplyr::all_of(c("sample_id", available_metrics))) %>%
      dplyr::rename_with(~ paste0(., "_tp3"), .cols = dplyr::all_of(available_metrics))

    paired_joined <- dplyr::inner_join(tp0_select, tp3_select, by = "sample_id")

    # Outcome binarization: Borderline and Reject pooled as NonStable
    # (driven by sample size constraints for adequate statistical power)
    delta_df <- paired_joined %>%
      dplyr::mutate(
        tissue = tiss,
        outcome = factor(
          ifelse(status_3mo == "Stable", "Stable", "NonStable"),
          levels = c("Stable", "NonStable")
        )
      )

    # Compute deltas from joined columns (alignment guaranteed by join)
    for (metric in available_metrics) {
      tp0_col <- paste0(metric, "_tp0")
      tp3_col <- paste0(metric, "_tp3")
      delta_col <- paste0("delta_", metric)
      delta_df[[delta_col]] <- delta_df[[tp3_col]] - delta_df[[tp0_col]]
    }

    # Log outcome distribution
    n_stable <- sum(delta_df$outcome == "Stable")
    n_nonstable <- sum(delta_df$outcome == "NonStable")
    log_message(sprintf("    %s: %d paired patients (%d Stable, %d NonStable)",
                        tiss, nrow(delta_df), n_stable, n_nonstable))

    tissue_deltas[[tiss]] <- delta_df
  }

  # Combine all tissues
  delta_all <- dplyr::bind_rows(tissue_deltas)

  # Identify delta column names
  delta_col_names <- grep("^delta_", names(delta_all), value = TRUE)
  resid_delta_names <- grep("_resid$", delta_col_names, value = TRUE)

  list(
    delta_df = delta_all,
    delta_pbmc = tissue_deltas[["PBMC"]],
    delta_kidney = tissue_deltas[["Kidney"]],
    metric_names = delta_col_names,
    resid_delta_names = resid_delta_names,
    n_paired = n_paired,
    baseline_tp = baseline_tp,
    followup_tp = followup_tp
  )
}


# ==============================================================================
# ANCOVA-ADJUSTED DELTA ANALYSIS
# ==============================================================================
# DESIGN NOTE: Both raw deltas and ANCOVA results are co-primary inferences.
# Raw deltas are intuitive and directly interpretable; ANCOVA adjusts for
# baseline differences and regression to the mean. Neither is subordinate.

#' Test group differences in longitudinal change using ANCOVA
#'
#' Fits lm(metric_T3 ~ status_3mo + metric_T0) to test whether clinical
#' outcome groups differ in follow-up metric values after adjusting for
#' baseline. This is more rigorous than comparing raw deltas.
#'
#' @param unified_df Unified metrics dataframe
#' @param metric Metric name to analyze
#' @param tissue Tissue type ("PBMC" or "Kidney")
#' @param baseline_tp Baseline timepoint (default: 0)
#' @param followup_tp Follow-up timepoint (default: 3)
#' @return A one-row tibble with ANCOVA results
#' @noRd
test_adjusted_delta <- function(unified_df, metric, tissue,
                                 baseline_tp = 0, followup_tp = 3) {

  # Filter to tissue and required timepoints
  df_base <- unified_df %>%
    dplyr::filter(tissue == !!tissue, timepoint == baseline_tp) %>%
    dplyr::select(sample_id, status_3mo, baseline_val = dplyr::all_of(metric))

  df_followup <- unified_df %>%
    dplyr::filter(tissue == !!tissue, timepoint == followup_tp) %>%
    dplyr::select(sample_id, followup_val = dplyr::all_of(metric))

  # Merge to get paired observations
  wide_df <- dplyr::inner_join(df_base, df_followup, by = "sample_id") %>%
    dplyr::filter(!is.na(baseline_val), !is.na(followup_val), !is.na(status_3mo))

  n_paired <- nrow(wide_df)
  n_T0 <- nrow(df_base)
  n_T3 <- nrow(df_followup)

  if (n_paired < 10) {
    return(tibble::tibble(
      metric = metric, tissue = tissue,
      n_T0 = n_T0, n_T3 = n_T3, n_paired = n_paired,
      n_stable = NA_integer_, n_nonstable = NA_integer_,
      attrition_pct = NA_real_,
      ancova_p = NA_real_, ancova_estimate = NA_real_,
      raw_delta_d = NA_real_,
      note = "Insufficient paired observations"
    ))
  }

  n_stable <- sum(wide_df$status_3mo == "Stable")
  n_nonstable <- sum(wide_df$status_3mo != "Stable")
  attrition_pct <- 100 * (1 - n_paired / max(n_T0, n_T3))

  # ANCOVA: followup ~ status + baseline
  ancova_fit <- tryCatch({
    lm(followup_val ~ status_3mo + baseline_val, data = wide_df)
  }, error = function(e) NULL)

  ancova_p <- NA_real_
  ancova_est <- NA_real_
  if (!is.null(ancova_fit)) {
    coefs <- summary(ancova_fit)$coefficients
    # Extract the status_3mo effect (first non-intercept, non-baseline term)
    status_rows <- grep("status_3mo", rownames(coefs))
    if (length(status_rows) > 0) {
      ancova_p <- coefs[status_rows[1], "Pr(>|t|)"]
      ancova_est <- coefs[status_rows[1], "Estimate"]
    }
  }

  # Raw delta Cohen's d as descriptive measure
  wide_df$delta <- wide_df$followup_val - wide_df$baseline_val
  stable_delta <- na.omit(wide_df$delta[wide_df$status_3mo == "Stable"])
  nonstable_delta <- na.omit(wide_df$delta[wide_df$status_3mo != "Stable"])

  raw_d <- tryCatch({
    if (length(stable_delta) < 2 || length(nonstable_delta) < 2) return(NA_real_)
    pooled_sd <- sqrt(((length(stable_delta) - 1) * var(stable_delta) +
                        (length(nonstable_delta) - 1) * var(nonstable_delta)) /
                       (length(stable_delta) + length(nonstable_delta) - 2))
    if (is.na(pooled_sd) || pooled_sd == 0) return(NA_real_)
    (mean(nonstable_delta) - mean(stable_delta)) / pooled_sd
  }, error = function(e) NA_real_)

  tibble::tibble(
    metric = metric, tissue = tissue,
    n_T0 = n_T0, n_T3 = n_T3, n_paired = n_paired,
    n_stable = n_stable, n_nonstable = n_nonstable,
    attrition_pct = round(attrition_pct, 1),
    ancova_p = ancova_p, ancova_estimate = ancova_est,
    raw_delta_d = raw_d,
    note = "ANCOVA: followup ~ status + baseline"
  )
}


# ==============================================================================
# DESCRIPTIVE DELTA ANALYSIS
# ==============================================================================

#' Run descriptive analysis of patient deltas
#'
#' Computes summary statistics, univariate tests, and generates visualizations
#' for delta values by outcome group, for each tissue. Also runs ANCOVA-adjusted
#' analysis as the primary statistical test for group differences.
#'
#' @param delta_data List from compute_patient_deltas
#' @param unified_df Unified metrics dataframe (used for ANCOVA analysis)
#' @param cfg Configuration list
#' @param viz_dir Visualization output directory
#' @param summary_dir Summary output directory
#' @return List with figures, statistics, and ancova_results
#' @noRd
run_descriptive_delta_analysis <- function(delta_data, unified_df, cfg, viz_dir, summary_dir) {

  results <- list(figures = list(), statistics = list())
  tissues <- names(delta_data$n_paired)
  tissues <- tissues[sapply(tissues, function(t) !is.null(delta_data[[paste0("delta_", tolower(t))]]))]

  # Map tissue names to delta_data list names
  tissue_map <- c("PBMC" = "delta_pbmc", "Kidney" = "delta_kidney")

  for (tiss in tissues) {
    df_key <- tissue_map[[tiss]]
    if (is.null(df_key)) next
    tiss_df <- delta_data[[df_key]]
    if (is.null(tiss_df) || nrow(tiss_df) == 0) next

    log_message(sprintf("    Descriptive analysis for %s (n=%d)...", tiss, nrow(tiss_df)))

    delta_cols <- intersect(delta_data$metric_names, names(tiss_df))
    if (length(delta_cols) == 0) next

    # --- Summary statistics and tests ---
    stat_rows <- list()
    for (dcol in delta_cols) {
      vals <- tiss_df[[dcol]]
      stable_vals <- vals[tiss_df$outcome == "Stable"]
      nonstable_vals <- vals[tiss_df$outcome == "NonStable"]

      # Wilcoxon test
      wt <- tryCatch({
        suppressWarnings(wilcox.test(nonstable_vals, stable_vals))
      }, error = function(e) list(p.value = NA_real_))

      # Cohen's d
      pooled_sd <- sqrt((var(stable_vals, na.rm = TRUE) + var(nonstable_vals, na.rm = TRUE)) / 2)
      cohens_d <- if (!is.na(pooled_sd) && pooled_sd > 0) {
        (mean(nonstable_vals, na.rm = TRUE) - mean(stable_vals, na.rm = TRUE)) / pooled_sd
      } else NA_real_

      stat_rows[[dcol]] <- data.frame(
        metric = dcol,
        tissue = tiss,
        mean_stable = mean(stable_vals, na.rm = TRUE),
        mean_nonstable = mean(nonstable_vals, na.rm = TRUE),
        mean_diff = mean(nonstable_vals, na.rm = TRUE) - mean(stable_vals, na.rm = TRUE),
        median_stable = median(stable_vals, na.rm = TRUE),
        median_nonstable = median(nonstable_vals, na.rm = TRUE),
        sd_stable = sd(stable_vals, na.rm = TRUE),
        sd_nonstable = sd(nonstable_vals, na.rm = TRUE),
        wilcox_p = wt$p.value,
        cohens_d = cohens_d,
        stringsAsFactors = FALSE
      )
    }

    stat_df <- dplyr::bind_rows(stat_rows)
    stat_df$wilcox_p_adj <- p.adjust(stat_df$wilcox_p, method = "BH")
    results$statistics[[tiss]] <- stat_df

    readr::write_csv(stat_df, file.path(summary_dir,
                                         sprintf("delta_descriptive_stats_%s.csv", tiss)))

    # --- Get colors ---
    # Config uses "Reject" not "NonStable" — try both with NA guard
    outcome_colors <- tryCatch(get_colors("outcome", cfg), error = function(e) NULL)
    stable_color <- if (!is.null(outcome_colors)) {
      unname(outcome_colors["Stable"]) %||% "#0072B2"
    } else "#0072B2"
    if (is.na(stable_color)) stable_color <- "#0072B2"
    nonstable_color <- if (!is.null(outcome_colors)) {
      unname(outcome_colors["NonStable"]) %||%
        unname(outcome_colors["Reject"]) %||% "#D55E00"
    } else "#D55E00"
    if (is.na(nonstable_color)) nonstable_color <- "#D55E00"

    # =====================================================================
    # VISUALIZATION 1: Delta waterfall for Step 6 features
    # =====================================================================
    tryCatch({
      step6_features <- c("degree_entropy_resid", "mean_degree_resid",
                          "mean_kcore_resid", "mean_strength_resid")
      step6_delta_cols <- paste0("delta_", step6_features)
      available_step6 <- intersect(step6_delta_cols, names(tiss_df))

      if (length(available_step6) > 0) {
        waterfall_data <- tiss_df %>%
          dplyr::select(sample_id, outcome, dplyr::all_of(available_step6)) %>%
          tidyr::pivot_longer(cols = dplyr::all_of(available_step6),
                              names_to = "metric", values_to = "delta") %>%
          dplyr::mutate(metric = gsub("^delta_", "", metric))

        p_wf <- ggplot2::ggplot(waterfall_data,
                                ggplot2::aes(x = reorder(sample_id, delta),
                                             y = delta, fill = outcome)) +
          ggplot2::geom_col(alpha = 0.85) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
          ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 2) +
          ggplot2::scale_fill_manual(
            values = c("Stable" = stable_color, "NonStable" = nonstable_color),
            labels = c("Stable" = "Stable", "NonStable" = "Non-Stable")
          ) +
          ggplot2::labs(
            title = sprintf("Per-Patient Delta Values (%s)", tiss),
            subtitle = sprintf("Change from month 0 to month 3 (n=%d paired patients)",
                              nrow(tiss_df)),
            x = "Patient", y = "Delta (tp3 - tp0)", fill = "Outcome"
          ) +
          theme_tcr() +
          ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                         axis.ticks.x = ggplot2::element_blank())

        wf_path <- file.path(viz_dir, sprintf("delta_waterfall_%s.pdf", tiss))
        save_plot(wf_path, p_wf, width = 10, height = 8)
        results$figures[[sprintf("waterfall_%s", tiss)]] <- wf_path
        log_message(sprintf("      Created waterfall plot (%s)", tiss))
      }
    }, error = function(e) {
      log_warning(sprintf("      Waterfall plot failed (%s): %s", tiss, e$message))
    })

    # =====================================================================
    # VISUALIZATION 2: Heatmap of delta values with annotations + dendrogram
    # Uses pheatmap for proper dendrograms and integrated annotation bars
    # =====================================================================
    tryCatch({
      resid_delta_cols <- intersect(delta_data$resid_delta_names, names(tiss_df))
      if (length(resid_delta_cols) >= 3) {
        heat_mat <- as.matrix(tiss_df[, resid_delta_cols, drop = FALSE])

        # Remove columns that are entirely NA or have zero variance
        col_valid <- apply(heat_mat, 2, function(x) {
          n_valid <- sum(!is.na(x))
          n_valid >= 3 && sd(x, na.rm = TRUE) > 0
        })
        heat_mat <- heat_mat[, col_valid, drop = FALSE]

        if (ncol(heat_mat) >= 3) {
          # Z-score within each metric for display
          heat_mat_z <- scale(heat_mat)
          heat_mat_z[is.na(heat_mat_z)] <- 0

          # Clean column names for display
          colnames(heat_mat_z) <- gsub("^delta_", "", colnames(heat_mat_z))
          colnames(heat_mat_z) <- gsub("_resid$", "", colnames(heat_mat_z))

          # Row labels: use sample_id if available, otherwise numbered
          if ("sample_id" %in% names(tiss_df)) {
            rownames(heat_mat_z) <- tiss_df$sample_id
          } else {
            rownames(heat_mat_z) <- paste0("P", seq_len(nrow(heat_mat_z)))
          }

          # Build annotation data frame for rows
          anno_row <- data.frame(
            Outcome = factor(
              ifelse(tiss_df$outcome == "Stable", "Stable", "Non-Stable"),
              levels = c("Stable", "Non-Stable")
            ),
            row.names = rownames(heat_mat_z)
          )

          # Get colors from config
          outcome_cols <- tryCatch(get_colors("outcome", cfg), error = function(e) NULL)
          stable_col_cfg <- if (!is.null(outcome_cols)) unname(outcome_cols["Stable"]) else "#0072B2"
          nonstable_col_cfg <- if (!is.null(outcome_cols)) {
            unname(outcome_cols["Reject"]) %||% "#D55E00"
          } else "#D55E00"
          if (is.na(stable_col_cfg)) stable_col_cfg <- "#0072B2"
          if (is.na(nonstable_col_cfg)) nonstable_col_cfg <- "#D55E00"

          anno_colors <- list(
            Outcome = c("Stable" = stable_col_cfg, "Non-Stable" = nonstable_col_cfg)
          )

          # Add induction annotation if available
          if ("induction" %in% names(tiss_df)) {
            anno_row$Induction <- factor(tiss_df$induction)

            induction_cols <- tryCatch(get_colors("induction", cfg), error = function(e) NULL)
            ind_levels <- levels(anno_row$Induction)
            if (!is.null(induction_cols) && length(ind_levels) > 0) {
              ind_color_vals <- unlist(induction_cols)
              ind_mapped <- ind_color_vals[ind_levels]
              n_missing <- sum(is.na(ind_mapped))
              if (n_missing > 0) {
                ind_mapped[is.na(ind_mapped)] <- scales::hue_pal()(n_missing)
              }
              names(ind_mapped) <- ind_levels
              anno_colors$Induction <- ind_mapped
            } else if (length(ind_levels) > 0) {
              # No config colors — generate all from hue palette
              ind_mapped <- scales::hue_pal()(length(ind_levels))
              names(ind_mapped) <- ind_levels
              anno_colors$Induction <- ind_mapped
            }
          }

          # Use viridis color palette for heatmap body
          heat_colors <- viridis::viridis(100, option = "D")

          # Clamp z-scores to [-3, 3] for better visualization
          heat_mat_display <- heat_mat_z
          heat_mat_display[heat_mat_display > 3] <- 3
          heat_mat_display[heat_mat_display < -3] <- -3

          heat_path <- file.path(viz_dir, sprintf("delta_heatmap_%s.pdf", tiss))
          grDevices::pdf(heat_path, width = 14, height = 10)
          pheatmap::pheatmap(
            heat_mat_display,
            clustering_distance_rows = "euclidean",
            clustering_distance_cols = "euclidean",
            clustering_method = "ward.D2",
            annotation_row = anno_row,
            annotation_colors = anno_colors,
            color = heat_colors,
            breaks = seq(-3, 3, length.out = 101),
            show_rownames = (nrow(heat_mat_z) <= 60),
            show_colnames = TRUE,
            fontsize_row = 7,
            fontsize_col = 8,
            treeheight_row = 50,
            treeheight_col = 40,
            border_color = NA,
            main = sprintf(
              "Network Metric Deltas (%s)\ntp3 - tp0, z-scored | Ward's D2 clustering | n=%d patients, %d metrics",
              tiss, nrow(heat_mat_z), ncol(heat_mat_z)
            ),
            legend = TRUE,
            annotation_legend = TRUE,
            angle_col = 45
          )
          grDevices::dev.off()
          results$figures[[sprintf("heatmap_%s", tiss)]] <- heat_path
          log_message(sprintf("      Created pheatmap with dendrograms and annotations (%s)", tiss))
        }
      }
    }, error = function(e) {
      log_warning(sprintf("      Heatmap failed (%s): %s", tiss, e$message))
    })

    # =====================================================================
    # VISUALIZATION 3: Volcano plot (mean difference vs significance)
    # =====================================================================
    tryCatch({
      if (nrow(stat_df) >= 3) {
        volc_df <- stat_df %>%
          dplyr::mutate(
            neg_log10_p = -log10(pmax(wilcox_p, 1e-10)),
            significant = wilcox_p_adj < 0.05,
            label = gsub("^delta_", "", metric)
          )

        # Label top 5 by significance
        top_n <- min(5, nrow(volc_df))
        top_idx <- order(volc_df$wilcox_p)[seq_len(top_n)]
        volc_df$show_label <- FALSE
        volc_df$show_label[top_idx] <- TRUE

        p_volc <- ggplot2::ggplot(volc_df,
                                   ggplot2::aes(x = mean_diff, y = neg_log10_p,
                                                color = significant)) +
          ggplot2::geom_point(size = 2.5, alpha = 0.7) +
          ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed",
                              color = "grey50") +
          ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
          ggplot2::scale_color_manual(values = c("TRUE" = nonstable_color, "FALSE" = "grey60"),
                                      labels = c("TRUE" = "Significant (BH < 0.05)",
                                                 "FALSE" = "Not significant")) +
          ggrepel::geom_text_repel(
            data = volc_df[volc_df$show_label, ],
            ggplot2::aes(label = label),
            size = 3, max.overlaps = 15
          ) +
          ggplot2::labs(
            title = sprintf("Delta Significance Volcano (%s)", tiss),
            subtitle = sprintf("Mean difference (NonStable - Stable) vs -log10(p)\nn=%d paired patients",
                              delta_data$n_paired[[tiss]]),
            x = "Mean Delta Difference (NonStable - Stable)",
            y = "-log10(Wilcoxon p-value)",
            color = "Significance"
          ) +
          theme_tcr()

        volc_path <- file.path(viz_dir, sprintf("delta_volcano_%s.pdf", tiss))
        save_plot(volc_path, p_volc, width = 8, height = 6)
        results$figures[[sprintf("volcano_%s", tiss)]] <- volc_path
        log_message(sprintf("      Created volcano plot (%s)", tiss))
      }
    }, error = function(e) {
      log_warning(sprintf("      Volcano plot failed (%s): %s", tiss, e$message))
    })

    # =====================================================================
    # VISUALIZATION 4: Spaghetti plots (paired tp0 -> tp3)
    # =====================================================================
    tryCatch({
      step6_features <- c("degree_entropy_resid", "mean_degree_resid",
                          "mean_kcore_resid", "mean_strength_resid")
      available_feats <- step6_features[
        paste0(step6_features[1], "_tp0") %in% names(tiss_df) |
          step6_features %in% intersect(step6_features, gsub("_tp0$", "",
            grep("_tp0$", names(tiss_df), value = TRUE)))
      ]
      # More robust check
      available_feats <- step6_features[sapply(step6_features, function(f)
        paste0(f, "_tp0") %in% names(tiss_df) && paste0(f, "_tp3") %in% names(tiss_df)
      )]

      if (length(available_feats) > 0) {
        spag_list <- list()
        for (feat in available_feats) {
          tp0_col <- paste0(feat, "_tp0")
          tp3_col <- paste0(feat, "_tp3")
          spag_list[[feat]] <- data.frame(
            sample_id = rep(tiss_df$sample_id, 2),
            outcome = rep(tiss_df$outcome, 2),
            timepoint = rep(c(0, 3), each = nrow(tiss_df)),
            value = c(tiss_df[[tp0_col]], tiss_df[[tp3_col]]),
            metric = feat,
            stringsAsFactors = FALSE
          )
        }
        spag_df <- dplyr::bind_rows(spag_list)

        p_spag <- ggplot2::ggplot(spag_df,
                                   ggplot2::aes(x = factor(timepoint), y = value,
                                                group = sample_id, color = outcome)) +
          ggplot2::geom_line(alpha = 0.4) +
          ggplot2::geom_point(size = 1.5, alpha = 0.6) +
          ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 2) +
          ggplot2::scale_color_manual(
            values = c("Stable" = stable_color, "NonStable" = nonstable_color),
            labels = c("Stable" = "Stable", "NonStable" = "Non-Stable")
          ) +
          ggplot2::labs(
            title = sprintf("Paired Patient Trajectories (%s)", tiss),
            subtitle = sprintf("n=%d paired patients (month 0 to month 3)",
                              delta_data$n_paired[[tiss]]),
            x = "Month", y = "Metric Value", color = "Outcome"
          ) +
          theme_tcr()

        spag_path <- file.path(viz_dir, sprintf("delta_spaghetti_%s.pdf", tiss))
        save_plot(spag_path, p_spag, width = 10, height = 8)
        results$figures[[sprintf("spaghetti_%s", tiss)]] <- spag_path
        log_message(sprintf("      Created spaghetti plot (%s)", tiss))
      }
    }, error = function(e) {
      log_warning(sprintf("      Spaghetti plot failed (%s): %s", tiss, e$message))
    })

    # =====================================================================
    # VISUALIZATION 5: Distribution comparison (violin + box)
    # =====================================================================
    tryCatch({
      resid_delta_cols <- intersect(delta_data$resid_delta_names, names(tiss_df))
      if (length(resid_delta_cols) > 0) {
        # Limit to top 12 most significant for readability
        if (length(resid_delta_cols) > 12) {
          resid_stats <- stat_df %>%
            dplyr::filter(metric %in% resid_delta_cols) %>%
            dplyr::arrange(wilcox_p)
          resid_delta_cols <- resid_stats$metric[seq_len(min(12, nrow(resid_stats)))]
        }

        dist_data <- tiss_df %>%
          dplyr::select(sample_id, outcome, dplyr::all_of(resid_delta_cols)) %>%
          tidyr::pivot_longer(cols = dplyr::all_of(resid_delta_cols),
                              names_to = "metric", values_to = "delta") %>%
          dplyr::mutate(metric = gsub("^delta_", "", metric))

        # Compute per-metric Wilcoxon p-values for facet labels
        metric_pvals <- dist_data %>%
          dplyr::group_by(metric) %>%
          dplyr::summarise(
            p_value = tryCatch(
              wilcox.test(delta ~ outcome, exact = FALSE)$p.value,
              error = function(e) NA_real_
            ),
            .groups = "drop"
          ) %>%
          dplyr::mutate(
            p_label = ifelse(is.na(p_value), "",
                             sprintf("p = %s", formatC(p_value, format = "f", digits = 3)))
          )

        # Create facet labels with p-values
        facet_labels <- setNames(
          paste0(metric_pvals$metric, "\n", metric_pvals$p_label),
          metric_pvals$metric
        )

        p_dist <- ggplot2::ggplot(dist_data,
                                   ggplot2::aes(x = outcome, y = delta, fill = outcome)) +
          ggplot2::geom_violin(alpha = 0.3, draw_quantiles = c(0.5)) +
          ggplot2::geom_boxplot(width = 0.2, alpha = 0.5, outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, size = 1, alpha = 0.5) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
          ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 3,
                              labeller = ggplot2::as_labeller(facet_labels)) +
          ggplot2::scale_fill_manual(
            values = c("Stable" = stable_color, "NonStable" = nonstable_color)
          ) +
          ggplot2::labs(
            title = sprintf("Delta Distributions by Outcome (%s)", tiss),
            subtitle = sprintf("n=%d paired patients, residualized metrics (Wilcoxon p-values shown)",
                              delta_data$n_paired[[tiss]]),
            x = "Outcome", y = "Delta (tp3 - tp0)"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        dist_path <- file.path(viz_dir, sprintf("delta_distributions_%s.pdf", tiss))
        save_plot(dist_path, p_dist, width = 12, height = 10)
        results$figures[[sprintf("distributions_%s", tiss)]] <- dist_path
        log_message(sprintf("      Created distribution plot with p-values (%s)", tiss))
      }
    }, error = function(e) {
      log_warning(sprintf("      Distribution plot failed (%s): %s", tiss, e$message))
    })

    # =====================================================================
    # VISUALIZATION 5b: Individual per-metric violin + box + jitter plots
    # =====================================================================
    tryCatch({
      resid_delta_cols <- intersect(delta_data$resid_delta_names, names(tiss_df))
      if (length(resid_delta_cols) > 0) {
        indiv_viz_dir <- file.path(viz_dir, "individual_violins")
        dir.create(indiv_viz_dir, recursive = TRUE, showWarnings = FALSE)

        for (metric_name in resid_delta_cols) {
          clean_name <- gsub("^delta_", "", metric_name)
          clean_label <- gsub("_resid$", "", clean_name)
          clean_label <- gsub("_", " ", clean_label)

          metric_df <- tiss_df[, c("sample_id", "outcome", metric_name)]
          names(metric_df)[3] <- "delta"

          # Compute Wilcoxon p-value for annotation
          wilcox_p <- tryCatch(
            wilcox.test(delta ~ outcome, data = metric_df, exact = FALSE)$p.value,
            error = function(e) NA_real_
          )
          p_label <- if (!is.na(wilcox_p)) sprintf("Wilcoxon p = %s", formatC(wilcox_p, format = "f", digits = 3)) else ""

          p_indiv <- ggplot2::ggplot(metric_df,
                                      ggplot2::aes(x = outcome, y = delta,
                                                    fill = outcome)) +
            ggplot2::geom_violin(alpha = 0.3, draw_quantiles = c(0.25, 0.5, 0.75)) +
            ggplot2::geom_boxplot(width = 0.15, alpha = 0.5, outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.08, size = 2, alpha = 0.6,
                                  ggplot2::aes(color = outcome)) +
            ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                                color = "grey50") +
            ggplot2::scale_fill_manual(
              values = c("Stable" = stable_color,
                          "NonStable" = nonstable_color),
              labels = c("Stable" = "Stable",
                          "NonStable" = "Non-Stable")
            ) +
            ggplot2::scale_color_manual(
              values = c("Stable" = stable_color,
                          "NonStable" = nonstable_color),
              labels = c("Stable" = "Stable",
                          "NonStable" = "Non-Stable"),
              guide = "none"
            ) +
            ggplot2::labs(
              title = sprintf("Delta %s", clean_label),
              subtitle = sprintf("%s | n=%d paired patients (tp3 - tp0) | %s",
                                tiss, delta_data$n_paired[[tiss]], p_label),
              x = "Outcome", y = "Delta (tp3 - tp0)", fill = "Outcome"
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "bottom")

          indiv_path <- file.path(
            indiv_viz_dir,
            sprintf("delta_violin_%s_%s.pdf",
                    gsub("^delta_", "", metric_name), tolower(tiss))
          )
          save_plot(indiv_path, p_indiv, width = 5, height = 6)
        }
        results$figures[[sprintf("individual_violins_%s", tiss)]] <- indiv_viz_dir
        log_message(sprintf("      Created %d individual violin plots (%s)",
                            length(resid_delta_cols), tiss))
      }
    }, error = function(e) {
      log_warning(sprintf("      Individual violin plots failed (%s): %s",
                          tiss, e$message))
    })

    # =====================================================================
    # VISUALIZATION 6: Delta correlation heatmap
    # =====================================================================
    tryCatch({
      resid_delta_cols <- intersect(delta_data$resid_delta_names, names(tiss_df))
      if (length(resid_delta_cols) >= 3) {
        cor_mat <- cor(tiss_df[, resid_delta_cols, drop = FALSE],
                       use = "pairwise.complete.obs", method = "spearman")

        # Clean names
        clean_names <- gsub("^delta_", "", colnames(cor_mat))
        clean_names <- gsub("_resid$", "", clean_names)
        colnames(cor_mat) <- clean_names
        rownames(cor_mat) <- clean_names

        # Convert to long format
        cor_df <- expand.grid(
          metric1 = rownames(cor_mat),
          metric2 = colnames(cor_mat),
          stringsAsFactors = FALSE
        )
        cor_df$correlation <- as.vector(cor_mat)

        p_cor <- ggplot2::ggplot(cor_df,
                                  ggplot2::aes(x = metric1, y = metric2,
                                               fill = correlation)) +
          ggplot2::geom_tile() +
          viridis::scale_fill_viridis(option = "D", limits = c(-1, 1),
                                       name = "Spearman\nCorrelation") +
          ggplot2::labs(
            title = sprintf("Delta Metric Correlations (%s)", tiss),
            subtitle = sprintf("Spearman correlation of delta (tp3 - tp0) values, n=%d",
                              delta_data$n_paired[[tiss]]),
            x = NULL, y = NULL
          ) +
          theme_tcr() +
          ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
            axis.text.y = ggplot2::element_text(size = 7)
          )

        cor_path <- file.path(viz_dir, sprintf("delta_correlation_%s.pdf", tiss))
        save_plot(cor_path, p_cor, width = 10, height = 9)
        results$figures[[sprintf("correlation_%s", tiss)]] <- cor_path
        log_message(sprintf("      Created correlation heatmap (%s)", tiss))
      }
    }, error = function(e) {
      log_warning(sprintf("      Correlation heatmap failed (%s): %s", tiss, e$message))
    })
  }

  # =====================================================================
  # ANCOVA-ADJUSTED DELTA ANALYSIS
  # =====================================================================
  tryCatch({
    log_message("  Running ANCOVA-adjusted delta analysis...")

    baseline_tp <- delta_data$baseline_tp %||% 0
    followup_tp <- delta_data$followup_tp %||% 3

    # Derive original metric names from delta column names (strip "delta_" prefix)
    metric_list <- gsub("^delta_", "", delta_data$metric_names)
    # Keep only metrics that actually exist in unified_df
    metric_list <- intersect(metric_list, names(unified_df))

    ancova_results <- purrr::map_dfr(metric_list, function(metric) {
      purrr::map_dfr(c("PBMC", "Kidney"), function(tiss) {
        test_adjusted_delta(unified_df, metric, tiss,
                            baseline_tp = baseline_tp, followup_tp = followup_tp)
      })
    })

    if (nrow(ancova_results) > 0) {
      ancova_results <- ancova_results %>%
        dplyr::mutate(ancova_p_adj = p.adjust(ancova_p, method = "BH"))

      readr::write_csv(ancova_results, file.path(summary_dir, "ancova_delta_results.csv"))
      log_message(sprintf("    ANCOVA results: %d metric-tissue combinations tested",
                          nrow(ancova_results)))
      log_message(sprintf("    Significant (p_adj < 0.05): %d",
                          sum(ancova_results$ancova_p_adj < 0.05, na.rm = TRUE)))
    }

    results$ancova_results <- ancova_results
  }, error = function(e) {
    log_warning(sprintf("  ANCOVA-adjusted analysis failed: %s", e$message))
  })

  results
}


# ==============================================================================
# DELTA ENSEMBLE MODEL (PBMC ONLY)
# ==============================================================================

#' Evaluate TCR + Delta ensemble model vs TCR-only
#'
#' Uses a weighted average ensemble approach to evaluate whether longitudinal
#' delta features (tp3 - tp0) add predictive value beyond TCR network features
#' measured at baseline. Mirrors the architecture of evaluate_tcr_hla_combined_model()
#' from Step 7.
#'
#' Architecture:
#'   - TCR sub-model: STATIC — reuses Step 6's per-patient LOPO predictions
#'     (no retraining). This ensures the baseline is identical to Step 6.
#'   - Delta sub-model: Logistic regression LOPO-CV on top pre-selected delta
#'     feature(s), trained fresh on the paired cohort.
#'   - Combination: weighted average of predicted probabilities
#'   Weight w optimized via grid search on OOF predictions.
#'
#' @param cfg Configuration list
#' @param unified_df Unified network metrics dataframe
#' @param delta_data List from compute_patient_deltas
#' @param output_dir Visualization output directory
#' @param summary_dir Summary output directory
#' @return List with comparison results
#' @noRd
evaluate_tcr_delta_ensemble <- function(cfg, unified_df, delta_data,
                                         output_dir, summary_dir) {

  set.seed(LONGITUDINAL_SEED)
  outcome_var <- "outcome"

  results <- list(
    status = "completed",
    figures = list(),
    statistics = list()
  )

  # ===========================================================================
  # 1. LOAD TCR-ONLY BASELINE FROM STEP 6
  # ===========================================================================
  log_message("    Loading TCR-only prediction results from Step 6...")

  possible_paths <- c(
    file.path(cfg$paths$summary_dir, "PredictiveModels", "prediction_results.rds"),
    file.path(cfg$paths$summary_dir, "ModelBenchmarking", "benchmarking_results.rds"),
    file.path(cfg$paths$summary_dir, "PredictiveModels", "benchmarking_results.rds")
  )

  tcr_baseline <- NULL
  baseline_type <- NULL
  for (path in possible_paths) {
    if (file.exists(path)) {
      tcr_baseline <- tryCatch(readRDS(path), error = function(e) NULL)
      if (!is.null(tcr_baseline)) {
        log_message(sprintf("      Loaded from: %s", path))
        baseline_type <- if (grepl("prediction_results", path)) "legacy_glmnet" else "benchmarking"
        break
      }
    }
  }

  if (is.null(tcr_baseline)) {
    log_warning("    Step 6 prediction results not found - skipping delta ensemble")
    results$status <- "skipped"
    results$reason <- "Step 6 prediction results not available"
    return(results)
  }

  # Extract TCR-only baseline information AND per-patient LOPO predictions
  # The TCR model is static — we reuse Step 6's exact OOF predictions rather

  # than retraining, ensuring a fair apples-to-apples comparison.
  tcr_predictions_df <- NULL

  if (baseline_type == "legacy_glmnet") {
    tcr_only_auc <- tcr_baseline$evaluation$cv_auc
    tcr_features <- tcr_baseline$model$features %||% tcr_baseline$features
    tcr_model_name <- "Elastic Net (glmnet)"

    # Extract per-patient LOPO predictions from Step 6
    if (!is.null(tcr_baseline$model$cv_predictions) &&
        !is.null(tcr_baseline$model$sample_ids)) {
      tcr_predictions_df <- data.frame(
        sample_id = tcr_baseline$model$sample_ids,
        tcr_pred = tcr_baseline$model$cv_predictions,
        stringsAsFactors = FALSE
      )
      log_message(sprintf("      Loaded %d per-patient LOPO predictions from Step 6",
                          nrow(tcr_predictions_df)))
    }
    log_message(sprintf("      Using legacy Elastic Net model from Step 6"))
  } else {
    best_model <- tcr_baseline$best_model
    tcr_only_auc <- best_model$auc
    tcr_features <- best_model$features %||% tcr_baseline$model_data$features
    tcr_model_name <- best_model$model_type %||% "Best Model"

    # Extract per-patient LOPO predictions from benchmarking results
    if (!is.null(best_model$cv_predictions)) {
      cv_preds <- best_model$cv_predictions
      if (is.data.frame(cv_preds) && ".pred_NonStable" %in% names(cv_preds)) {
        tcr_predictions_df <- data.frame(
          sample_id = cv_preds$sample_id,
          tcr_pred = cv_preds$.pred_NonStable,
          stringsAsFactors = FALSE
        )
      }
      if (!is.null(tcr_predictions_df)) {
        log_message(sprintf("      Loaded %d per-patient LOPO predictions from benchmarking",
                            nrow(tcr_predictions_df)))
      }
    }
    log_message(sprintf("      Using best model from benchmarking: %s", tcr_model_name))
  }

  if (is.null(tcr_features) || length(tcr_features) == 0) {
    log_warning("    No TCR features found in Step 6 results - skipping delta ensemble")
    results$status <- "skipped"
    results$reason <- "No TCR features in Step 6 results"
    return(results)
  }

  if (is.null(tcr_predictions_df) || nrow(tcr_predictions_df) == 0) {
    log_warning("    No per-patient LOPO predictions found in Step 6 results - skipping delta ensemble")
    results$status <- "skipped"
    results$reason <- "Step 6 per-patient predictions not available"
    return(results)
  }

  log_message(sprintf("      TCR-only baseline AUC (full cohort): %.3f", tcr_only_auc))
  log_message(sprintf("      TCR features (%d): %s",
                      length(tcr_features), paste(tcr_features, collapse = ", ")))

  # ===========================================================================
  # 2. PREPARE DELTA FEATURES (PBMC ONLY)
  # ===========================================================================
  log_message("    Preparing delta features for ensemble modeling...")

  delta_pbmc <- delta_data$delta_pbmc
  if (is.null(delta_pbmc) || nrow(delta_pbmc) == 0) {
    log_warning("    No paired PBMC delta data available - skipping ensemble")
    results$status <- "skipped"
    results$reason <- "No paired PBMC data"
    return(results)
  }

  # Use only residualized delta features for modeling (size-normalized)
  available_delta_features <- intersect(delta_data$resid_delta_names, names(delta_pbmc))
  # Remove any with all NAs
  available_delta_features <- available_delta_features[
    sapply(available_delta_features, function(f) sum(!is.na(delta_pbmc[[f]])) > 0)
  ]

  log_message(sprintf("      Residualized delta features available: %d", length(available_delta_features)))

  # ===========================================================================
  # 3. BUILD MATCHED COHORT
  # ===========================================================================
  # Join delta data with Step 6 per-patient LOPO predictions.
  # The TCR model is STATIC — we reuse Step 6's exact OOF predictions
  # rather than retraining, ensuring the comparison is apples-to-apples.
  base_data <- unified_df %>%
    dplyr::filter(!is.na(status_3mo), timepoint == 0, tissue == "PBMC") %>%
    dplyr::mutate(outcome = factor(
      ifelse(status_3mo == "Stable", "Stable", "NonStable"),
      levels = c("Stable", "NonStable")
    )) %>%
    dplyr::distinct(sample_id, .keep_all = TRUE)

  delta_for_merge <- delta_pbmc %>%
    dplyr::select(sample_id, dplyr::all_of(available_delta_features)) %>%
    dplyr::distinct(sample_id, .keep_all = TRUE)

  # Three-way join: base_data + delta features + Step 6 LOPO predictions
  combined_data <- base_data %>%
    dplyr::inner_join(delta_for_merge, by = "sample_id") %>%
    dplyr::inner_join(tcr_predictions_df, by = "sample_id")

  n_matched <- nrow(combined_data)
  n_step6_total <- nrow(tcr_predictions_df)
  n_stable <- sum(combined_data$outcome == "Stable")
  n_nonstable <- sum(combined_data$outcome == "NonStable")
  n_events <- min(n_stable, n_nonstable)

  log_message(sprintf("      Step 6 LOPO predictions available: %d patients", n_step6_total))
  log_message(sprintf("      Matched cohort (paired + Step 6 predictions): %d patients (%d Stable, %d NonStable)",
                      n_matched, n_stable, n_nonstable))

  if (n_matched < 15 || n_events < 5) {
    log_warning("    Insufficient patients for delta ensemble modeling")
    results$status <- "skipped"
    results$reason <- sprintf("Insufficient data: %d patients, %d events", n_matched, n_events)
    return(results)
  }

  # ===========================================================================
  # 4. UNIVARIATE EVALUATION OF DELTA FEATURES
  # ===========================================================================
  log_message("    Evaluating individual delta feature associations...")

  univariate_results <- list()
  for (feat in available_delta_features) {
    vals <- combined_data[[feat]]
    y_bin <- as.integer(combined_data$outcome == "NonStable")

    # Wilcoxon test
    wt <- tryCatch({
      suppressWarnings(wilcox.test(vals[y_bin == 1], vals[y_bin == 0]))
    }, error = function(e) list(p.value = NA_real_))

    # Spearman correlation with binary outcome
    rho <- tryCatch({
      cor(vals, y_bin, method = "spearman", use = "pairwise.complete.obs")
    }, error = function(e) NA_real_)

    # Univariate logistic regression for OR
    # Cap extreme ORs from quasi-separation (coefficient > 10 on log scale)
    or_val <- tryCatch({
      fit <- glm(y_bin ~ vals, family = binomial)
      log_or <- coef(fit)[2]
      if (!is.na(log_or) && abs(log_or) > 10) NA_real_ else exp(log_or)
    }, error = function(e) NA_real_)

    univariate_results[[feat]] <- list(
      wilcox_p = wt$p.value,
      spearman_rho = rho,
      odds_ratio = or_val
    )

    or_display <- if (is.na(or_val)) "NA (separation)" else sprintf("%.2f", or_val)
    log_message(sprintf("      %s: Wilcoxon p=%.4f, OR=%s, rho=%.3f",
                        feat, wt$p.value, or_display,
                        ifelse(is.na(rho), 0, rho)))
  }

  n_sig <- sum(sapply(univariate_results, function(x)
    !is.na(x$wilcox_p) && x$wilcox_p < 0.05))
  log_message(sprintf("      Significant delta features (unadjusted p<0.05): %d/%d",
                      n_sig, length(available_delta_features)))

  # ===========================================================================
  # 5. PRE-SELECT TOP DELTA FEATURES BY UNIVARIATE RANKING
  # ===========================================================================
  all_delta_features <- available_delta_features

  if (length(univariate_results) > 0) {
    # Combined ranking: lowest p-value + strongest OR (furthest from 1.0)
    # Use -log10(p) * |log(OR)| as composite score (higher = better)
    delta_scores <- sapply(univariate_results, function(x) {
      p <- x$wilcox_p
      or_val <- x$odds_ratio
      if (is.na(p) || is.na(or_val) || or_val == 0) return(0)
      neg_log_p <- -log10(p)
      abs_log_or <- abs(log(or_val))
      neg_log_p * abs_log_or
    })
    delta_ranked <- names(sort(delta_scores, decreasing = TRUE))

    # EPV constraint: delta model is standalone (TCR is static), so
    # EPV budget applies only to delta features. Cap at 2 to keep simple.
    max_delta_by_epv <- max(1, floor(n_events / 5))
    n_delta_select <- min(max_delta_by_epv, 2, length(delta_ranked))
    selected_delta_features <- delta_ranked[seq_len(n_delta_select)]
  } else {
    selected_delta_features <- available_delta_features[1]
    n_delta_select <- 1
  }
  selected_delta_features <- stringr::str_remove(selected_delta_features, ".vals")

  log_message(sprintf("      Pre-selected top %d delta feature(s) by univariate ranking: %s",
                      length(selected_delta_features),
                      paste(selected_delta_features, collapse = ", ")))
  for (sf in selected_delta_features) {
    uv <- univariate_results[[sf]]
    or_disp <- if (is.na(uv$odds_ratio)) "NA (separation)" else sprintf("%.2f", uv$odds_ratio)
    log_message(sprintf("        %s: Wilcoxon p=%.4f, OR=%s", sf, uv$wilcox_p, or_disp))
  }

  # ===========================================================================
  # 6. WEIGHTED AVERAGE ENSEMBLE: STATIC TCR + LOPO DELTA
  # ===========================================================================
  # The TCR sub-model is STATIC: we reuse Step 6's per-patient LOPO predictions
  # as the fixed baseline. Only the delta sub-model is trained via LOPO-CV.
  # This ensures an apples-to-apples comparison where TCR performance is
  # identical to Step 6, and we measure only the marginal contribution of deltas.
  log_message("    Building weighted average ensemble (static TCR + LOPO Delta)...")

  n_samples <- nrow(combined_data)
  y_vec <- as.integer(combined_data[[outcome_var]] == "NonStable")

  # --- TCR sub-model: use Step 6 LOPO predictions directly ---
  tcr_oof_preds <- combined_data$tcr_pred
  n_tcr_valid <- sum(!is.na(tcr_oof_preds))
  log_message(sprintf("      TCR sub-model: Using %d/%d static Step 6 LOPO predictions (no retraining)",
                      n_tcr_valid, n_samples))

  # Compute TCR AUC on this subset to report the baseline
  tcr_matched_auc_check <- tryCatch({
    roc_obj <- pROC::roc(y_vec[!is.na(tcr_oof_preds)],
                          tcr_oof_preds[!is.na(tcr_oof_preds)], quiet = TRUE)
    as.numeric(pROC::auc(roc_obj))
  }, error = function(e) NA_real_)
  log_message(sprintf("      TCR AUC on paired subset (from Step 6 predictions): %.3f",
                      tcr_matched_auc_check))

  # --- Delta sub-model: LOPO-CV on pre-selected features ---
  X_delta <- as.matrix(combined_data[, selected_delta_features, drop = FALSE])

  # Handle NAs with median imputation
  for (j in seq_len(ncol(X_delta))) {
    na_idx <- is.na(X_delta[, j])
    if (any(na_idx)) X_delta[na_idx, j] <- median(X_delta[!na_idx, j], na.rm = TRUE)
  }

  delta_oof_preds <- rep(NA_real_, n_samples)
  delta_fold_coefs <- list()

  log_message(sprintf("      Delta sub-model: Logistic regression LOPO-CV on %d pre-selected feature(s): %s",
                      ncol(X_delta), paste(selected_delta_features, collapse = ", ")))
  log_message(sprintf("      Combination: Weighted average of sub-model probabilities"))

  # -------------------------------------------------------------------------
  # PHASE 1: LOPO-CV (delta sub-model only)
  # -------------------------------------------------------------------------
  for (i in seq_len(n_samples)) {
    train_idx <- setdiff(seq_len(n_samples), i)
    y_train <- y_vec[train_idx]

    # Skip if only one class in training
    if (length(unique(y_train)) < 2) next

    # --- Delta sub-model (logistic regression on pre-selected features) ---
    delta_train_df <- data.frame(y = y_train, X_delta[train_idx, , drop = FALSE])
    delta_test_df <- data.frame(X_delta[i, , drop = FALSE])

    delta_fit <- tryCatch({
      suppressWarnings(glm(y ~ ., data = delta_train_df, family = binomial))
    }, error = function(e) NULL)

    if (!is.null(delta_fit) && delta_fit$converged) {
      fold_coefs <- coef(delta_fit)[-1]  # exclude intercept
      # INTERCEPT-ONLY GUARD: Only use prediction if at least one coefficient is
      # meaningfully non-zero. Floating-point near-zero coefficients (e.g. 1e-15)
      # pass an exact != 0 check but produce LOPO predictions that encode the
      # held-out patient's class through base-rate shift → spurious AUC ≈ 1.0.
      if (any(abs(fold_coefs) > 1e-6)) {
        delta_oof_preds[i] <- predict(delta_fit, newdata = delta_test_df, type = "response")
        delta_fold_coefs[[length(delta_fold_coefs) + 1]] <- fold_coefs
      }
    }
  }

  n_delta_valid_folds <- length(delta_fold_coefs)
  n_delta_valid_preds <- sum(!is.na(delta_oof_preds))
  n_delta_unique <- if (n_delta_valid_preds > 0) {
    length(unique(round(delta_oof_preds[!is.na(delta_oof_preds)], 4)))
  } else 0
  log_message(sprintf("      Delta sub-model: %d/%d folds had |coef| > 1e-6, %d valid OOF predictions (%d unique values)",
                      n_delta_valid_folds, n_samples, n_delta_valid_preds, n_delta_unique))

  if (n_delta_valid_preds == 0) {
    log_warning("      No delta folds produced meaningful coefficients - delta model is uninformative")
    log_message("      Defaulting to TCR-only (no delta contribution)")
  }

  # -------------------------------------------------------------------------
  # PHASE 2: Optimize ensemble weight via grid search
  # -------------------------------------------------------------------------
  # Evaluate on ALL patients: for patients with both TCR and delta predictions,
  # combine via weighted average. For patients with only TCR, use TCR-only.
  # This avoids biased evaluation on the delta-available subset.
  valid_both <- !is.na(tcr_oof_preds) & !is.na(delta_oof_preds)
  valid_tcr <- !is.na(tcr_oof_preds)
  weight_grid <- seq(0, 1, by = 0.1)
  best_weight <- 1.0  # default: TCR-only (safe fallback)
  best_weight_auc <- -1

  # Check if delta predictions are degenerate
  delta_pred_sd <- if (sum(valid_both) > 0) {
    sd(delta_oof_preds[valid_both], na.rm = TRUE)
  } else NA_real_
  delta_degenerate <- !is.na(delta_pred_sd) && delta_pred_sd < 0.01

  log_message(sprintf("      Delta predictions available for %d/%d patients",
                      sum(valid_both), n_samples))

  if (delta_degenerate) {
    log_warning("      Delta predictions are near-constant (degenerate) - defaulting to TCR-only")
    best_weight <- 1.0
  } else if (sum(valid_both) >= 15) {
    for (w in weight_grid) {
      # For ALL patients: blend where possible, use TCR-only otherwise
      ens_preds <- rep(NA_real_, n_samples)
      ens_preds[valid_both] <- w * tcr_oof_preds[valid_both] +
        (1 - w) * delta_oof_preds[valid_both]
      ens_preds[valid_tcr & !valid_both] <- tcr_oof_preds[valid_tcr & !valid_both]

      valid_ens <- !is.na(ens_preds)
      ens_auc <- tryCatch({
        roc_obj <- pROC::roc(y_vec[valid_ens], ens_preds[valid_ens], quiet = TRUE)
        as.numeric(pROC::auc(roc_obj))
      }, error = function(e) NA_real_)

      if (!is.na(ens_auc) && ens_auc > best_weight_auc) {
        best_weight_auc <- ens_auc
        best_weight <- w
      }
    }
    log_message(sprintf("      Optimal ensemble weight: w=%.1f (TCR) / %.1f (Delta), grid-search AUC=%.3f",
                        best_weight, 1 - best_weight, best_weight_auc))
  } else {
    log_warning("      Insufficient valid predictions for grid search - defaulting to TCR-only")
  }

  # Compute ensemble OOF predictions for ALL patients
  ensemble_oof_preds <- rep(NA_real_, n_samples)
  ensemble_oof_preds[valid_both] <- best_weight * tcr_oof_preds[valid_both] +
    (1 - best_weight) * delta_oof_preds[valid_both]
  # For patients with only TCR predictions, use TCR-only
  tcr_only_valid <- valid_tcr & !valid_both
  ensemble_oof_preds[tcr_only_valid] <- tcr_oof_preds[tcr_only_valid]

  # -------------------------------------------------------------------------
  # Calculate AUCs
  # -------------------------------------------------------------------------
  calc_lopo_auc <- function(preds, y, label) {
    valid <- !is.na(preds)
    if (sum(valid) < 10 || length(unique(y[valid])) < 2) {
      log_warning(sprintf("      %s: too few valid predictions (%d)", label, sum(valid)))
      return(list(auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, roc = NULL))
    }

    # Check for near-constant predictions
    pred_sd <- sd(preds[valid], na.rm = TRUE)
    if (!is.na(pred_sd) && pred_sd < 0.01) {
      log_warning(sprintf("      %s: predictions are near-constant (degenerate)", label))
      return(list(auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, roc = NULL))
    }

    # LOPO base-rate artifact guard: when coefficients are effectively zero,
    # LOPO predictions cluster into only 2-3 unique values (one per class
    # prevalence in the N-1 training set). Genuine model predictions produce
    # many more unique values.
    n_unique_preds <- length(unique(round(preds[valid], 4)))
    if (n_unique_preds < 5) {
      log_warning(sprintf(
        "      %s: only %d unique prediction values (likely LOPO base-rate artifact) - marking degenerate",
        label, n_unique_preds))
      return(list(auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, roc = NULL))
    }

    # Partial-observation guard: if predictions exist for only a subset
    # of patients (e.g., 31/47), the subset may be non-random and
    # produce artificially inflated AUC. Check class balance in the
    # valid subset vs the full cohort.
    n_valid <- sum(valid)
    n_total <- length(y)
    if (n_valid < n_total) {
      full_prev <- mean(y)
      valid_prev <- mean(y[valid])
      # If the subset prevalence differs from full cohort by >15 percentage
      # points, the subset is biased toward easier-to-classify patients
      if (abs(valid_prev - full_prev) > 0.15) {
        log_warning(sprintf(
          "      %s: biased subset (prevalence %.1f%% vs full %.1f%%) - marking degenerate",
          label, valid_prev * 100, full_prev * 100))
        return(list(auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, roc = NULL))
      }
    }

    roc_obj <- tryCatch({
      pROC::roc(y[valid], preds[valid], quiet = TRUE)
    }, error = function(e) NULL)

    if (is.null(roc_obj)) {
      return(list(auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, roc = NULL))
    }

    auc_val <- as.numeric(pROC::auc(roc_obj))
    ci <- tryCatch({
      ci_obj <- pROC::ci.auc(roc_obj, quiet = TRUE)
      c(ci_obj[1], ci_obj[3])
    }, error = function(e) c(NA_real_, NA_real_))

    log_message(sprintf("      %s AUC: %.3f (95%% CI: %.3f - %.3f)",
                        label, auc_val, ci[1], ci[2]))
    list(auc = auc_val, ci_lower = ci[1], ci_upper = ci[2], roc = roc_obj)
  }

  tcr_result <- calc_lopo_auc(tcr_oof_preds, y_vec, "TCR-only")
  delta_result <- calc_lopo_auc(delta_oof_preds, y_vec, "Delta-only")
  ensemble_result <- calc_lopo_auc(ensemble_oof_preds, y_vec, "Ensemble (TCR+Delta)")

  tcr_matched_auc <- tcr_result$auc
  delta_only_auc <- delta_result$auc
  combined_auc <- ensemble_result$auc

  # ---------------------------------------------------------------------------
  # POST-HOC SANITY CHECK: Perfect AUC with non-significant features is artifact
  # ---------------------------------------------------------------------------
  # With LOPO on small samples, quasi-complete separation can produce AUC ≈ 1.0
  # even when no feature is significant. If Delta AUC >= 0.95 but the best
  # univariate delta feature has p > 0.05, override to NA.
  if (!is.na(delta_only_auc) && delta_only_auc >= 0.95) {
    best_delta_p <- min(sapply(univariate_results[selected_delta_features],
                                function(x) x$wilcox_p), na.rm = TRUE)
    if (best_delta_p > 0.05) {
      log_warning(sprintf(
        "      Delta AUC = %.3f but best feature p = %.3f (not significant) - quasi-separation artifact",
        delta_only_auc, best_delta_p))
      log_warning("      Overriding delta AUC to NA and defaulting ensemble to TCR-only")
      delta_only_auc <- NA_real_
      delta_result <- list(auc = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, roc = NULL)
      # Reset ensemble to TCR-only
      best_weight <- 1.0
      ensemble_oof_preds <- tcr_oof_preds
      ensemble_result <- calc_lopo_auc(ensemble_oof_preds, y_vec, "Ensemble (TCR-only fallback)")
      combined_auc <- ensemble_result$auc
    }
  }

  # Log delta model coefficients
  if (length(delta_fold_coefs) > 0) {
    avg_coefs <- Reduce(`+`, delta_fold_coefs) / length(delta_fold_coefs)
    names(avg_coefs) <- selected_delta_features
    n_delta_valid <- sum(!is.na(delta_oof_preds))
    log_message(sprintf("      Delta logistic regression coefficients (mean across %d converged folds):",
                        length(delta_fold_coefs)))
    log_message(sprintf("        %d valid OOF predictions out of %d patients",
                        n_delta_valid, n_samples))
    for (k in order(abs(avg_coefs), decreasing = TRUE)) {
      log_message(sprintf("        %s: %.6f", selected_delta_features[k], avg_coefs[k]))
    }
  }

  # Build prediction dataframes
  make_pred_df <- function(preds, y, sample_ids) {
    valid <- !is.na(preds)
    data.frame(
      sample_id = sample_ids[valid],
      outcome = ifelse(y[valid] == 1, "NonStable", "Stable"),
      .pred_NonStable = preds[valid],
      .pred_Stable = 1 - preds[valid],
      stringsAsFactors = FALSE
    )
  }

  sample_ids <- combined_data$sample_id
  tcr_pred_df <- make_pred_df(tcr_oof_preds, y_vec, sample_ids)
  delta_pred_df <- make_pred_df(delta_oof_preds, y_vec, sample_ids)
  ensemble_pred_df <- make_pred_df(ensemble_oof_preds, y_vec, sample_ids)

  # Note: TCR AUC is computed on the paired subset using static Step 6 LOPO
  # predictions (not retrained). Any difference from Step 6's full-cohort AUC
  # reflects the different patient subset, not a modeling difference.
  if (!is.na(tcr_matched_auc) && !is.na(tcr_only_auc)) {
    log_message(sprintf("      TCR AUC on paired subset: %.3f (Step 6 full cohort: %.3f)",
                        tcr_matched_auc, tcr_only_auc))
  }

  # Store results
  perfect_separation <- (!is.na(tcr_matched_auc) && tcr_matched_auc >= 0.95) ||
    (!is.na(combined_auc) && combined_auc >= 0.99)

  results$tcr_only_auc <- tcr_matched_auc
  results$delta_only_auc <- delta_only_auc
  results$combined_auc <- combined_auc
  results$combined_model_name <- sprintf("Weighted Average Ensemble (w=%.1f TCR + %.1f Delta)",
                                          best_weight, 1 - best_weight)
  results$combined_features <- c(tcr_features, selected_delta_features)
  results$delta_features_added <- selected_delta_features
  results$all_delta_features <- all_delta_features
  results$auc_improvement <- if (!is.na(combined_auc) && !is.na(tcr_matched_auc)) {
    combined_auc - tcr_matched_auc
  } else NA_real_
  results$n_matched <- n_matched
  results$ensemble_weight <- best_weight

  # Model result objects for downstream
  tcr_only_matched <- list(auc = tcr_matched_auc, predictions = tcr_pred_df,
                            roc = tcr_result$roc)
  delta_only_model <- list(auc = delta_only_auc, predictions = delta_pred_df,
                            roc = delta_result$roc)
  combined_model <- list(auc = combined_auc, predictions = ensemble_pred_df,
                          roc = ensemble_result$roc,
                          features = c(tcr_features, selected_delta_features),
                          ensemble_weight = best_weight)

  # ===========================================================================
  # 7. PERMUTATION TEST FOR DELTA CONTRIBUTION
  # ===========================================================================
  log_message("    Running permutation test for delta ensemble contribution...")

  set.seed(LONGITUDINAL_SEED)
  n_perms <- cfg$longitudinal$n_permutations %||% 1000

  valid_ensemble <- !is.na(tcr_oof_preds) & !is.na(delta_oof_preds)
  perm_auc_deltas <- numeric(n_perms)

  for (perm_i in seq_len(n_perms)) {
    perm_delta <- delta_oof_preds
    valid_idx <- which(valid_ensemble)
    perm_delta[valid_idx] <- delta_oof_preds[sample(valid_idx)]

    perm_ens_preds <- best_weight * tcr_oof_preds + (1 - best_weight) * perm_delta
    perm_ens_preds <- perm_ens_preds[valid_ensemble]

    perm_auc <- tryCatch({
      roc_obj <- pROC::roc(y_vec[valid_ensemble], perm_ens_preds, quiet = TRUE)
      as.numeric(pROC::auc(roc_obj))
    }, error = function(e) NA_real_)

    perm_auc_deltas[perm_i] <- if (!is.na(perm_auc) && !is.na(combined_auc)) {
      perm_auc - tcr_matched_auc
    } else NA_real_
  }

  obs_delta <- if (!is.na(combined_auc) && !is.na(tcr_matched_auc)) {
    combined_auc - tcr_matched_auc
  } else 0

  n_valid_perms <- sum(!is.na(perm_auc_deltas))
  if (n_valid_perms >= 100) {
    perm_p <- (sum(perm_auc_deltas >= obs_delta, na.rm = TRUE) + 1) / (n_valid_perms + 1)
    log_message(sprintf("      Permutation test: observed ensemble AUC delta = %+.3f, p = %.4f (%d perms)",
                        obs_delta, perm_p, n_perms))
    results$statistics$permutation_test <- list(
      p_value = perm_p,
      observed_delta = obs_delta,
      n_permutations = n_perms,
      n_valid = n_valid_perms
    )
  } else {
    log_warning(sprintf("      Permutation test: insufficient data (%d valid perms)", n_valid_perms))
    results$statistics$permutation_test <- list(p_value = NA, n_permutations = n_valid_perms)
  }

  # ===========================================================================
  # 8. DeLong TEST (ensemble vs TCR-only)
  # ===========================================================================
  log_message("    Comparing models using DeLong test...")

  delong_result <- list(p_value = NA_real_, z_statistic = NA_real_)
  tryCatch({
    # Use ROC objects directly from calc_lopo_auc (already computed on same data)
    if (!is.null(tcr_result$roc) && !is.null(ensemble_result$roc)) {
      delong_test <- pROC::roc.test(tcr_result$roc, ensemble_result$roc, method = "delong")
      delong_result$p_value <- delong_test$p.value
      delong_result$z_statistic <- delong_test$statistic
    } else {
      log_warning("      ROC objects not available for DeLong test")
    }
  }, error = function(e) {
    log_warning(sprintf("      DeLong test failed: %s", e$message))
  })

  results$delong_p <- delong_result$p_value
  results$delong_significant <- !is.na(delong_result$p_value) && delong_result$p_value < 0.05
  results$statistics$delong <- delong_result

  if (!is.na(delong_result$p_value)) {
    sig_str <- if (delong_result$p_value < 0.05) " (significant)" else " (not significant)"
    log_message(sprintf("      DeLong test (Ensemble vs TCR-only): p=%.4f%s",
                        delong_result$p_value, sig_str))
  }

  auc_delta <- results$auc_improvement
  pct_delta <- if (!is.na(tcr_matched_auc) && tcr_matched_auc > 0 && !is.na(auc_delta)) {
    100 * auc_delta / tcr_matched_auc
  } else NA_real_
  log_message(sprintf("      AUC improvement: %+.3f (%+.1f%%)",
                      ifelse(is.na(auc_delta), 0, auc_delta),
                      ifelse(is.na(pct_delta), 0, pct_delta)))

  # ===========================================================================
  # 9. GENERATE ENSEMBLE VISUALIZATIONS
  # ===========================================================================
  log_message("    Generating ensemble comparison visualizations...")

  # Get colors
  model_cols <- tryCatch(get_colors("model", cfg), error = function(e) NULL)
  tcr_col <- if (!is.null(model_cols)) unname(model_cols["Network-Only"]) else NULL
  comb_col <- if (!is.null(model_cols)) unname(model_cols["Combined"]) else NULL
  delta_col <- if (!is.null(model_cols)) unname(model_cols["Delta-Only"]) else NULL
  if (is.null(tcr_col) || is.na(tcr_col)) tcr_col <- "#D55E00"
  if (is.null(comb_col) || is.na(comb_col)) comb_col <- "#2C3E50"
  if (is.null(delta_col) || is.na(delta_col)) delta_col <- "#56B4E9"

  # Config uses "Reject" not "NonStable" — try both with NA guard
  outcome_colors_cfg <- tryCatch(get_colors("outcome", cfg), error = function(e) NULL)
  stable_color <- if (!is.null(outcome_colors_cfg)) {
    unname(outcome_colors_cfg["Stable"]) %||% "#0072B2"
  } else "#0072B2"
  if (is.na(stable_color)) stable_color <- "#0072B2"
  nonstable_color <- if (!is.null(outcome_colors_cfg)) {
    unname(outcome_colors_cfg["NonStable"]) %||%
      unname(outcome_colors_cfg["Reject"]) %||% "#D55E00"
  } else "#D55E00"
  if (is.na(nonstable_color)) nonstable_color <- "#D55E00"

  # 9a. ROC Curve Comparison
  roc_path <- file.path(output_dir, "tcr_vs_tcr_delta_roc_comparison.pdf")
  tryCatch({
    tcr_y <- as.integer(tcr_only_matched$predictions$outcome == "NonStable")
    tcr_roc <- pROC::roc(tcr_y, tcr_only_matched$predictions$.pred_NonStable, quiet = TRUE)

    roc_list <- list(
      list(roc = tcr_roc, name = "TCR-only", auc = tcr_matched_auc, color = tcr_col)
    )

    if (!is.null(delta_only_model$predictions) && !is.na(delta_only_auc)) {
      delta_y <- as.integer(delta_only_model$predictions$outcome == "NonStable")
      delta_roc <- pROC::roc(delta_y, delta_only_model$predictions$.pred_NonStable, quiet = TRUE)
      roc_list <- c(roc_list, list(
        list(roc = delta_roc, name = "Delta-only", auc = delta_only_auc, color = delta_col)
      ))
    }

    if (!is.null(combined_model$predictions) && !is.na(combined_auc)) {
      comb_y <- as.integer(combined_model$predictions$outcome == "NonStable")
      comb_roc <- pROC::roc(comb_y, combined_model$predictions$.pred_NonStable, quiet = TRUE)
      roc_list <- c(roc_list, list(
        list(roc = comb_roc, name = "Ensemble", auc = combined_auc, color = comb_col)
      ))
    }

    roc_df_list <- lapply(roc_list, function(r) {
      data.frame(
        sensitivity = r$roc$sensitivities,
        specificity = 1 - r$roc$specificities,
        model = sprintf("%s (AUC=%.3f)", r$name, r$auc),
        color = r$color,
        stringsAsFactors = FALSE
      )
    })
    roc_df <- dplyr::bind_rows(roc_df_list)
    roc_df <- roc_df[order(roc_df$model, roc_df$specificity, roc_df$sensitivity), ]

    color_map <- setNames(
      sapply(roc_list, function(r) r$color),
      sapply(roc_list, function(r) sprintf("%s (AUC=%.3f)", r$name, r$auc))
    )

    p_roc <- ggplot2::ggplot(roc_df, ggplot2::aes(x = specificity, y = sensitivity,
                                                    color = model)) +
      ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      ggplot2::scale_color_manual(values = color_map) +
      ggplot2::labs(
        title = "ROC Comparison: TCR-only (Step 6) vs TCR+Delta Ensemble",
        subtitle = sprintf("TCR: Step 6 static LOPO | Delta: LOPO-CV (n=%d paired patients)", n_matched),
        x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)",
        color = "Model"
      ) +
      theme_tcr()

    save_plot(roc_path, p_roc, width = 7, height = 6)
    results$figures$roc_comparison <- roc_path
    log_message("      Created ROC comparison plot")
  }, error = function(e) {
    log_warning(sprintf("      ROC plot failed: %s", e$message))
  })

  # 9b. Prediction distribution by outcome (split violin + dodged jitter)
  pred_dist_path <- file.path(output_dir, "tcr_vs_tcr_delta_pred_distributions.pdf")
  tryCatch({
    pred_all <- dplyr::bind_rows(
      dplyr::mutate(tcr_pred_df, model = "TCR-only"),
      dplyr::mutate(delta_pred_df, model = "Delta-only"),
      dplyr::mutate(ensemble_pred_df, model = "Ensemble")
    )
    pred_all$model <- factor(pred_all$model, levels = c("TCR-only", "Delta-only", "Ensemble"))
    pred_all$outcome_label <- ifelse(pred_all$outcome == "NonStable",
                                      "Non-Stable", "Stable")
    pred_all$outcome_label <- factor(pred_all$outcome_label,
                                      levels = c("Stable", "Non-Stable"))

    outcome_colors <- c("Stable" = stable_color, "Non-Stable" = nonstable_color)
    dodge_width <- 0.75

    p_pd <- ggplot2::ggplot(pred_all,
                             ggplot2::aes(x = model, y = .pred_NonStable,
                                           fill = outcome_label,
                                           color = outcome_label)) +
      ggplot2::geom_violin(position = ggplot2::position_dodge(width = dodge_width),
                            alpha = 0.2, draw_quantiles = c(0.5),
                            scale = "width", width = 0.7) +
      ggplot2::geom_boxplot(position = ggplot2::position_dodge(width = dodge_width),
                             width = 0.15, alpha = 0.4, outlier.shape = NA,
                             color = "grey30", show.legend = FALSE) +
      ggplot2::geom_point(position = ggplot2::position_jitterdodge(
                             jitter.width = 0.08, dodge.width = dodge_width),
                           size = 1.8, alpha = 0.6, shape = 16) +
      ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
      ggplot2::scale_fill_manual(values = outcome_colors, name = "True Outcome") +
      ggplot2::scale_color_manual(values = outcome_colors, name = "True Outcome") +
      ggplot2::labs(
        title = "Predicted Probability Distribution by Outcome",
        subtitle = sprintf("Matched cohort (n=%d), LOPO-CV", n_matched),
        x = "Model", y = "Predicted P(Non-Stable)"
      ) +
      ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    save_plot(pred_dist_path, p_pd, width = 8, height = 6)
    results$figures$pred_distributions <- pred_dist_path
    log_message("      Created prediction distribution plot")
  }, error = function(e) {
    log_warning(sprintf("      Prediction distribution plot failed: %s", e$message))
  })

  # 9c. Summary bar chart
  summary_path <- file.path(output_dir, "tcr_vs_tcr_delta_summary.pdf")
  tryCatch({
    bar_data <- data.frame(
      model = c("TCR-only", "Delta-only", "Ensemble"),
      auc = c(
        ifelse(is.na(tcr_matched_auc), 0, tcr_matched_auc),
        ifelse(is.na(delta_only_auc), 0, delta_only_auc),
        ifelse(is.na(combined_auc), 0, combined_auc)
      ),
      stringsAsFactors = FALSE
    )
    bar_data$model <- factor(bar_data$model, levels = c("TCR-only", "Delta-only", "Ensemble"))
    bar_colors <- c("TCR-only" = tcr_col, "Delta-only" = delta_col, "Ensemble" = comb_col)

    sub_parts <- sprintf("n=%d, w=%.1f/%.1f", n_matched, best_weight, 1 - best_weight)
    if (!is.null(results$statistics$permutation_test$p_value) &&
        !is.na(results$statistics$permutation_test$p_value)) {
      sub_parts <- paste0(sub_parts, sprintf(" | Perm p=%.3f",
                                              results$statistics$permutation_test$p_value))
    }

    p_sum <- ggplot2::ggplot(bar_data, ggplot2::aes(x = model, y = auc, fill = model)) +
      ggplot2::geom_col(alpha = 0.85, width = 0.6) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", auc)),
                          vjust = -0.5, size = 4.5, fontface = "bold") +
      ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
      ggplot2::scale_fill_manual(values = bar_colors) +
      ggplot2::scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2)) +
      ggplot2::labs(
        title = "Model Performance Comparison (LOPO-CV AUC)",
        subtitle = sub_parts,
        x = "Model", y = "AUC"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    save_plot(summary_path, p_sum, width = 7, height = 6)
    results$figures$summary <- summary_path
    log_message("      Created model comparison summary plot")
  }, error = function(e) {
    log_warning(sprintf("      Summary plot failed: %s", e$message))
  })

  # 9d. Calibration Plot (predicted vs observed probability)
  cal_path <- file.path(output_dir, "tcr_vs_tcr_delta_calibration.pdf")
  tryCatch({
    make_calibration <- function(preds_df, model_name, n_bins = 5) {
      preds_df$y_true <- as.integer(preds_df$outcome == "NonStable")
      preds_df$bin <- cut(preds_df$.pred_NonStable,
                           breaks = seq(0, 1, length.out = n_bins + 1),
                           include.lowest = TRUE)
      cal <- preds_df %>%
        dplyr::group_by(bin) %>%
        dplyr::summarise(
          mean_predicted = mean(.pred_NonStable, na.rm = TRUE),
          observed_rate = mean(y_true, na.rm = TRUE),
          n = dplyr::n(),
          .groups = "drop"
        ) %>%
        dplyr::mutate(model = model_name)
      cal
    }

    tcr_cal <- make_calibration(tcr_pred_df, "TCR-only")
    cal_parts <- list(tcr_cal)
    cal_color_vals <- c("TCR-only" = tcr_col)

    if (nrow(delta_pred_df) > 0 && !is.na(delta_only_auc)) {
      delta_cal <- make_calibration(delta_pred_df, "Delta-only")
      cal_parts <- c(cal_parts, list(delta_cal))
      cal_color_vals <- c(cal_color_vals, "Delta-only" = delta_col)
    }

    if (nrow(ensemble_pred_df) > 0) {
      ens_cal <- make_calibration(ensemble_pred_df, "Ensemble")
      cal_parts <- c(cal_parts, list(ens_cal))
      cal_color_vals <- c(cal_color_vals, "Ensemble" = comb_col)
    }

    cal_all <- do.call(rbind, cal_parts)

    p_cal <- ggplot2::ggplot(cal_all, ggplot2::aes(x = mean_predicted,
                                                      y = observed_rate,
                                                      color = model)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                            color = "grey50") +
      ggplot2::geom_point(ggplot2::aes(size = n), alpha = 0.8) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::scale_color_manual(values = cal_color_vals) +
      ggplot2::scale_size_continuous(range = c(2, 6), name = "Patients per bin") +
      ggplot2::labs(
        title = "Calibration Plot: Predicted vs Observed Probability",
        subtitle = sprintf("Matched cohort (n=%d), LOPO-CV, 5 bins", n_matched),
        x = "Mean Predicted Probability",
        y = "Observed Event Rate",
        color = "Model"
      ) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_tcr()

    save_plot(cal_path, p_cal, width = 7, height = 6)
    results$figures$calibration <- cal_path
    log_message("      Created calibration plot")
  }, error = function(e) {
    log_warning(sprintf("      Calibration plot failed: %s", e$message))
  })

  # 9e. Precision-Recall Curves with AUPRC
  pr_path <- file.path(output_dir, "tcr_vs_tcr_delta_pr_comparison.pdf")
  tryCatch({
    calc_pr_curve <- function(y_true, y_pred) {
      thresholds <- sort(unique(c(0, y_pred, 1)))
      pr_data <- lapply(thresholds, function(thr) {
        predicted_pos <- y_pred >= thr
        tp <- sum(predicted_pos & y_true == 1)
        fp <- sum(predicted_pos & y_true == 0)
        fn <- sum(!predicted_pos & y_true == 1)
        precision <- if ((tp + fp) > 0) tp / (tp + fp) else 1
        recall <- if ((tp + fn) > 0) tp / (tp + fn) else 0
        data.frame(recall = recall, precision = precision, threshold = thr)
      })
      do.call(rbind, pr_data)
    }

    calc_auprc <- function(pr_df) {
      pr_df <- pr_df[order(pr_df$recall), ]
      pr_df <- pr_df[!duplicated(pr_df$recall), ]
      n <- nrow(pr_df)
      if (n < 2) return(NA_real_)
      sum(diff(pr_df$recall) * (pr_df$precision[-1] + pr_df$precision[-n]) / 2)
    }

    tcr_y <- as.integer(tcr_pred_df$outcome == "NonStable")
    tcr_pr <- calc_pr_curve(tcr_y, tcr_pred_df$.pred_NonStable)
    tcr_pr$model <- "TCR-only"
    tcr_auprc <- calc_auprc(tcr_pr)

    pr_parts <- list(tcr_pr)
    pr_color_vals <- c("TCR-only" = tcr_col)
    pr_label_vals <- c("TCR-only" = sprintf("TCR-only (AUPRC=%.3f)", tcr_auprc))

    if (nrow(delta_pred_df) > 0 && !is.na(delta_only_auc)) {
      delta_y <- as.integer(delta_pred_df$outcome == "NonStable")
      delta_pr <- calc_pr_curve(delta_y, delta_pred_df$.pred_NonStable)
      delta_pr$model <- "Delta-only"
      delta_auprc <- calc_auprc(delta_pr)
      pr_parts <- c(pr_parts, list(delta_pr))
      pr_color_vals <- c(pr_color_vals, "Delta-only" = delta_col)
      pr_label_vals <- c(pr_label_vals,
                          "Delta-only" = sprintf("Delta-only (AUPRC=%.3f)", delta_auprc))
      results$statistics$delta_auprc <- delta_auprc
    }

    if (nrow(ensemble_pred_df) > 0) {
      ens_y <- as.integer(ensemble_pred_df$outcome == "NonStable")
      ens_pr <- calc_pr_curve(ens_y, ensemble_pred_df$.pred_NonStable)
      ens_pr$model <- "Ensemble"
      ens_auprc <- calc_auprc(ens_pr)
      pr_parts <- c(pr_parts, list(ens_pr))
      pr_color_vals <- c(pr_color_vals, "Ensemble" = comb_col)
      pr_label_vals <- c(pr_label_vals,
                          "Ensemble" = sprintf("Ensemble (AUPRC=%.3f)", ens_auprc))
      results$statistics$ensemble_auprc <- ens_auprc
    }

    pr_all <- do.call(rbind, pr_parts)
    prevalence <- mean(tcr_y)

    p_pr <- ggplot2::ggplot(pr_all, ggplot2::aes(x = recall, y = precision,
                                                    color = model)) +
      ggplot2::geom_line(linewidth = 1.2) +
      ggplot2::geom_hline(yintercept = prevalence, linetype = "dashed",
                           color = "grey50", linewidth = 0.5) +
      ggplot2::annotate("text", x = 0.95, y = prevalence + 0.03,
                         label = sprintf("Baseline (%.0f%%)", prevalence * 100),
                         hjust = 1, size = 3.5, color = "grey50") +
      ggplot2::scale_color_manual(values = pr_color_vals, labels = pr_label_vals) +
      ggplot2::labs(
        title = "Precision-Recall Curve Comparison",
        subtitle = sprintf("Matched cohort (n=%d), LOPO-CV", n_matched),
        x = "Recall (Sensitivity)",
        y = "Precision (PPV)",
        color = "Model"
      ) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_tcr() +
      ggplot2::theme(legend.position = c(0.3, 0.2))

    save_plot(pr_path, p_pr, width = 7, height = 6)
    results$figures$pr_comparison <- pr_path
    results$statistics$tcr_auprc <- tcr_auprc
    log_message(sprintf("      Created PR comparison plot (AUPRC: TCR=%.3f)", tcr_auprc))
  }, error = function(e) {
    log_warning(sprintf("      PR comparison plot failed: %s", e$message))
  })

  # 9f. Per-Patient Waterfall: TCR prediction → delta shift → ensemble
  waterfall_path <- file.path(output_dir, "per_patient_waterfall.pdf")
  tryCatch({
    # Build per-patient data with TCR pred, delta shift, and ensemble pred
    patient_wf <- data.frame(
      sample_id = combined_data$sample_id,
      outcome = combined_data[[outcome_var]],
      tcr_pred = tcr_oof_preds,
      delta_pred = delta_oof_preds,
      ensemble_pred = ensemble_oof_preds,
      stringsAsFactors = FALSE
    )
    # Delta contribution = ensemble - tcr (the marginal effect of delta features)
    patient_wf$delta_shift <- patient_wf$ensemble_pred - patient_wf$tcr_pred
    # Remove patients without both predictions
    patient_wf <- patient_wf[!is.na(patient_wf$ensemble_pred) &
                              !is.na(patient_wf$tcr_pred), ]

    if (nrow(patient_wf) > 0) {
      # Sort by ensemble prediction for visual clarity
      patient_wf <- patient_wf[order(patient_wf$ensemble_pred), ]
      patient_wf$patient_idx <- seq_len(nrow(patient_wf))

      p_wf <- ggplot2::ggplot(patient_wf) +
        # Baseline TCR prediction as grey bars
        ggplot2::geom_segment(
          ggplot2::aes(x = patient_idx, xend = patient_idx,
                        y = tcr_pred, yend = ensemble_pred,
                        color = outcome),
          linewidth = 1.5, alpha = 0.7
        ) +
        ggplot2::geom_point(
          ggplot2::aes(x = patient_idx, y = tcr_pred),
          shape = 21, fill = "grey80", color = "grey40", size = 2
        ) +
        ggplot2::geom_point(
          ggplot2::aes(x = patient_idx, y = ensemble_pred, fill = outcome),
          shape = 21, size = 2.5, color = "black"
        ) +
        ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed",
                            color = "grey50") +
        ggplot2::scale_color_manual(
          values = c("Stable" = stable_color, "NonStable" = nonstable_color),
          labels = c("Stable" = "Stable", "NonStable" = "Non-Stable"),
          name = "True Outcome"
        ) +
        ggplot2::scale_fill_manual(
          values = c("Stable" = stable_color, "NonStable" = nonstable_color),
          labels = c("Stable" = "Stable", "NonStable" = "Non-Stable"),
          name = "True Outcome"
        ) +
        ggplot2::labs(
          title = "Per-Patient Prediction Waterfall",
          subtitle = sprintf("Grey circles = TCR baseline, colored circles = ensemble\nSegment = delta contribution (n=%d, w=%.1f/%.1f)",
                              nrow(patient_wf), best_weight, 1 - best_weight),
          x = "Patients (sorted by ensemble prediction)",
          y = "Predicted P(Non-Stable)"
        ) +
        ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
        theme_tcr() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                        axis.ticks.x = ggplot2::element_blank())

      save_plot(waterfall_path, p_wf, width = 10, height = 6)
      results$figures$per_patient_waterfall <- waterfall_path
      log_message("      Created per-patient waterfall plot")
    }
  }, error = function(e) {
    log_warning(sprintf("      Per-patient waterfall plot failed: %s", e$message))
  })

  # 9g. Delta Coefficient Plot (mean ± SD across LOPO folds)
  coef_path <- file.path(output_dir, "delta_coefficient_plot.pdf")
  tryCatch({
    if (length(delta_fold_coefs) > 0) {
      coef_matrix <- do.call(rbind, delta_fold_coefs)
      coef_means <- colMeans(coef_matrix, na.rm = TRUE)
      coef_sds <- apply(coef_matrix, 2, sd, na.rm = TRUE)
      coef_df <- data.frame(
        feature = selected_delta_features,
        mean_coef = coef_means,
        sd_coef = coef_sds,
        stringsAsFactors = FALSE
      )
      # Clean feature names for display
      coef_df$feature_clean <- gsub("^delta_", "", coef_df$feature)
      coef_df$feature_clean <- gsub("_resid$", "", coef_df$feature_clean)
      coef_df$feature_clean <- gsub("_", " ", coef_df$feature_clean)

      # Sort by absolute mean coefficient
      coef_df <- coef_df[order(abs(coef_df$mean_coef), decreasing = TRUE), ]
      coef_df$feature_clean <- factor(coef_df$feature_clean,
                                        levels = coef_df$feature_clean)

      # Determine direction coloring
      coef_df$direction <- ifelse(coef_df$mean_coef > 0, "Positive", "Negative")

      p_coef <- ggplot2::ggplot(coef_df,
                                  ggplot2::aes(x = feature_clean, y = mean_coef,
                                                fill = direction)) +
        ggplot2::geom_col(alpha = 0.85, width = 0.6) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = mean_coef - sd_coef,
                        ymax = mean_coef + sd_coef),
          width = 0.2, linewidth = 0.5
        ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "solid",
                            color = "grey30") +
        ggplot2::scale_fill_manual(
          values = c("Positive" = "#D55E00", "Negative" = "#0072B2"),
          name = "Direction"
        ) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Delta Feature Coefficients (Logistic Regression)",
          subtitle = sprintf("Mean ± SD across %d LOPO folds\nPositive = increases P(Non-Stable), Negative = decreases",
                              length(delta_fold_coefs)),
          x = "Delta Feature",
          y = "Coefficient (log-odds)"
        ) +
        theme_tcr()

      save_plot(coef_path, p_coef, width = 7, height = 5)
      results$figures$delta_coefficients <- coef_path
      log_message("      Created delta coefficient plot")
    }
  }, error = function(e) {
    log_warning(sprintf("      Delta coefficient plot failed: %s", e$message))
  })

  # 9h. Ensemble Contribution Scatter (TCR pred vs Ensemble pred)
  scatter_path <- file.path(output_dir, "ensemble_contribution_scatter.pdf")
  tryCatch({
    scatter_df <- data.frame(
      tcr_pred = tcr_oof_preds,
      ensemble_pred = ensemble_oof_preds,
      outcome = combined_data[[outcome_var]],
      stringsAsFactors = FALSE
    )
    scatter_df <- scatter_df[!is.na(scatter_df$tcr_pred) &
                              !is.na(scatter_df$ensemble_pred), ]

    if (nrow(scatter_df) > 0) {
      p_scatter <- ggplot2::ggplot(scatter_df,
                                    ggplot2::aes(x = tcr_pred, y = ensemble_pred,
                                                  color = outcome)) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                              color = "grey50", linewidth = 0.5) +
        ggplot2::geom_point(size = 3, alpha = 0.7) +
        ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted",
                            color = "grey70", linewidth = 0.3) +
        ggplot2::geom_vline(xintercept = 0.5, linetype = "dotted",
                            color = "grey70", linewidth = 0.3) +
        ggplot2::scale_color_manual(
          values = c("Stable" = stable_color, "NonStable" = nonstable_color),
          labels = c("Stable" = "Stable", "NonStable" = "Non-Stable"),
          name = "True Outcome"
        ) +
        ggplot2::annotate("text", x = 0.15, y = 0.95,
                           label = "Delta increases\nprediction", size = 3,
                           color = "grey50", fontface = "italic") +
        ggplot2::annotate("text", x = 0.85, y = 0.05,
                           label = "Delta decreases\nprediction", size = 3,
                           color = "grey50", fontface = "italic") +
        ggplot2::labs(
          title = "Ensemble Contribution: Effect of Delta Features",
          subtitle = sprintf("Points above diagonal = delta increases P(Non-Stable)\nn=%d, w=%.1f TCR / %.1f Delta",
                              nrow(scatter_df), best_weight, 1 - best_weight),
          x = "TCR-only Prediction",
          y = "Ensemble Prediction (TCR + Delta)"
        ) +
        ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
        theme_tcr()

      save_plot(scatter_path, p_scatter, width = 7, height = 6.5)
      results$figures$ensemble_contribution_scatter <- scatter_path
      log_message("      Created ensemble contribution scatter plot")
    }
  }, error = function(e) {
    log_warning(sprintf("      Ensemble contribution scatter plot failed: %s", e$message))
  })

  # 9i. Confusion Matrices — individual plots (TCR-only, Delta-only, Ensemble)
  tryCatch({
    build_cm <- function(pred_df, model_name, threshold = 0.5) {
      pred_df$pred_class <- ifelse(pred_df$.pred_NonStable >= threshold,
                                    "Non-Stable", "Stable")
      pred_df$true_class <- ifelse(pred_df$outcome == "NonStable",
                                    "Non-Stable", "Stable")
      cm_table <- table(
        Predicted = factor(pred_df$pred_class, levels = c("Stable", "Non-Stable")),
        Actual = factor(pred_df$true_class, levels = c("Stable", "Non-Stable"))
      )
      cm_df <- as.data.frame(cm_table)
      names(cm_df) <- c("Predicted", "Actual", "Count")
      tp <- cm_table["Non-Stable", "Non-Stable"]
      tn <- cm_table["Stable", "Stable"]
      fp <- cm_table["Non-Stable", "Stable"]
      fn <- cm_table["Stable", "Non-Stable"]
      sensitivity <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
      specificity <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
      ppv <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
      npv <- if ((tn + fn) > 0) tn / (tn + fn) else NA_real_
      accuracy <- (tp + tn) / sum(cm_table)
      list(cm_df = cm_df, model = model_name,
           sensitivity = sensitivity, specificity = specificity,
           ppv = ppv, npv = npv, accuracy = accuracy,
           n = sum(cm_table))
    }

    plot_cm <- function(cm, file_path) {
      cm_df <- cm$cm_df
      cm_df$Label <- sprintf("%d\n(%.0f%%)", cm_df$Count,
                              100 * cm_df$Count / cm$n)
      metrics_text <- sprintf(
        "Sens=%.0f%%  Spec=%.0f%%  PPV=%.0f%%  NPV=%.0f%%  Acc=%.0f%%",
        cm$sensitivity * 100, cm$specificity * 100,
        cm$ppv * 100, cm$npv * 100, cm$accuracy * 100
      )
      p <- ggplot2::ggplot(cm_df, ggplot2::aes(x = Actual, y = Predicted)) +
        ggplot2::geom_tile(ggplot2::aes(fill = Count),
                            color = "white", linewidth = 2) +
        ggplot2::geom_text(ggplot2::aes(label = Label),
                            size = 6, fontface = "bold") +
        ggplot2::scale_fill_gradient(low = "white", high = "#0072B2",
                                      guide = "none") +
        ggplot2::scale_y_discrete(limits = rev(c("Stable", "Non-Stable"))) +
        ggplot2::labs(
          x = "Actual", y = "Predicted"
        ) +
        theme_tcr() +
        ggplot2::theme(
          panel.grid = ggplot2::element_blank(),
          axis.text = ggplot2::element_text(size = 11)
        )
      save_plot(file_path, p, width = 5.5, height = 5)
    }

    # TCR-only
    cm_tcr <- build_cm(tcr_pred_df, "TCR-only")
    cm_tcr_path <- file.path(output_dir, "confusion_matrix_tcr_only.pdf")
    plot_cm(cm_tcr, cm_tcr_path)
    results$figures$cm_tcr_only <- cm_tcr_path

    # Delta-only
    if (nrow(delta_pred_df) > 0 && !is.na(delta_only_auc)) {
      cm_delta <- build_cm(delta_pred_df, "Delta-only")
      cm_delta_path <- file.path(output_dir, "confusion_matrix_delta_only.pdf")
      plot_cm(cm_delta, cm_delta_path)
      results$figures$cm_delta_only <- cm_delta_path
    }

    # Ensemble
    if (nrow(ensemble_pred_df) > 0) {
      cm_ens <- build_cm(ensemble_pred_df, "Ensemble")
      cm_ens_path <- file.path(output_dir, "confusion_matrix_ensemble.pdf")
      plot_cm(cm_ens, cm_ens_path)
      results$figures$cm_ensemble <- cm_ens_path
    }

    log_message("      Created individual confusion matrix plots")
  }, error = function(e) {
    log_warning(sprintf("      Confusion matrix plots failed: %s", e$message))
  })

  # ===========================================================================
  # 10. SAVE COMPARISON RESULTS
  # ===========================================================================
  comparison_output <- list(
    tcr_only_matched = list(
      model = sprintf("Step 6 %s (static LOPO predictions)", tcr_model_name),
      auc = tcr_matched_auc,
      n_features = length(tcr_features),
      features = tcr_features,
      n_patients = n_matched,
      note = "Uses pre-computed Step 6 LOPO predictions (not retrained)"
    ),
    tcr_only_full_cohort = list(
      model = tcr_model_name,
      auc = tcr_only_auc,
      note = "Original Step 6 AUC on full cohort (for reference)"
    ),
    delta_only = list(
      model = sprintf("Logistic Regression (%d pre-selected)", length(selected_delta_features)),
      auc = delta_only_auc,
      n_features = length(selected_delta_features),
      features = selected_delta_features,
      n_patients = n_matched
    ),
    tcr_delta_ensemble = list(
      model = sprintf("Weighted Average Ensemble (w=%.1f TCR + %.1f Delta)",
                      best_weight, 1 - best_weight),
      auc = combined_auc,
      n_tcr_features = length(tcr_features),
      n_delta_features = length(selected_delta_features),
      tcr_features = tcr_features,
      delta_features = selected_delta_features,
      n_patients = n_matched,
      ensemble_weight = best_weight
    ),
    comparison = list(
      auc_improvement = results$auc_improvement,
      delong_p_value = delong_result$p_value,
      delong_significant = results$delong_significant,
      permutation_p = results$statistics$permutation_test$p_value,
      perfect_separation = perfect_separation,
      method = "Weighted Average Ensemble (permutation + DeLong)",
      ensemble_weight = best_weight
    ),
    univariate_delta = univariate_results,
    permutation_test = results$statistics$permutation_test
  )

  saveRDS(comparison_output, file.path(summary_dir, "tcr_delta_model_comparison.rds"))

  perm_p_val <- if (!is.null(results$statistics$permutation_test$p_value)) {
    results$statistics$permutation_test$p_value
  } else NA_real_

  summary_df <- tibble::tibble(
    model = c("TCR-only (Step 6 static)", "Delta-only", "Ensemble (TCR+Delta)"),
    algorithm = c("Step 6 LOPO predictions (static, not retrained)",
                  sprintf("Logistic Regression (%d pre-selected)", length(selected_delta_features)),
                  sprintf("Weighted Average (w=%.1f/%.1f)", best_weight, 1 - best_weight)),
    n_patients = rep(n_matched, 3),
    cv_auc = c(tcr_matched_auc, delta_only_auc, combined_auc),
    n_features = c(length(tcr_features), length(selected_delta_features),
                   length(tcr_features) + length(selected_delta_features)),
    delta_features = c("", paste(selected_delta_features, collapse = ", "),
                        paste(selected_delta_features, collapse = ", ")),
    delong_p = c(NA_real_, NA_real_, delong_result$p_value),
    permutation_p = c(NA_real_, NA_real_, perm_p_val),
    near_perfect_separation = rep(perfect_separation, 3)
  )
  readr::write_csv(summary_df, file.path(summary_dir, "tcr_delta_model_comparison.csv"))

  log_message("    TCR + Delta model comparison completed")

  results
}


# ==============================================================================
# SAVE RESULTS
# ==============================================================================

#' Save longitudinal analysis results
#' @param results Full results list
#' @param output_dir Summary output directory
#' @noRd
save_longitudinal_results <- function(results, output_dir) {
  saveRDS(results, file.path(output_dir, "longitudinal_analysis_results.rds"))

  # Create a concise summary
  summary_stats <- list(
    n_paired_pbmc = results$delta_data$n_paired$PBMC %||% NA_integer_,
    n_paired_kidney = results$delta_data$n_paired$Kidney %||% NA_integer_
  )

  if (!is.null(results$ensemble) && !is.null(results$ensemble$status) &&
      results$ensemble$status == "completed") {
    summary_stats$tcr_only_auc_matched <- results$ensemble$tcr_only_auc
    summary_stats$delta_only_auc <- results$ensemble$delta_only_auc
    summary_stats$ensemble_auc <- results$ensemble$combined_auc
    summary_stats$auc_improvement <- results$ensemble$auc_improvement
    summary_stats$ensemble_weight <- results$ensemble$ensemble_weight
    summary_stats$delong_p <- results$ensemble$delong_p
    summary_stats$permutation_p <- results$ensemble$statistics$permutation_test$p_value
    summary_stats$selected_delta_features <- paste(results$ensemble$delta_features_added,
                                                    collapse = ", ")
  }

  summary_df <- tibble::as_tibble(summary_stats)
  readr::write_csv(summary_df, file.path(output_dir, "longitudinal_analysis_summary.csv"))
}


# ==============================================================================
# MULTI-TIMEPOINT DELTA SUMMARY
# ==============================================================================

#' Compute and visualize delta changes at 3, 6, and 12 months vs baseline
#'
#' For each tissue (PBMC and Kidney), computes delta (tpX - tp0) at each
#' follow-up timepoint and summarizes direction and magnitude of changes
#' in residual-corrected network metrics.
#'
#' @param unified_df Unified network metrics dataframe
#' @param cfg Configuration list
#' @param viz_dir Visualization output directory
#' @param summary_dir Summary output directory
#' @return List with delta summary dataframe and figure paths
#' @noRd
compute_multi_timepoint_delta_summary <- function(unified_df, cfg, viz_dir, summary_dir) {

  followup_tps <- cfg$statistics$longitudinal_timepoints %||% c(3, 6, 12)
  baseline_tp <- cfg$longitudinal$baseline_timepoint %||% 0
  tissues <- cfg$longitudinal$descriptive_tissues %||% c("PBMC", "Kidney")

  metrics <- get_longitudinal_metrics(unified_df)
  resid_metrics <- metrics$resid
  if (length(resid_metrics) == 0) resid_metrics <- metrics$all

  delta_dir <- file.path(viz_dir, "multi_timepoint_deltas")
  dir.create(delta_dir, recursive = TRUE, showWarnings = FALSE)

  figures <- list()
  all_summaries <- list()

  for (tiss in tissues) {
    tp0_data <- unified_df %>%
      dplyr::filter(timepoint == baseline_tp, tissue == tiss, !is.na(status_3mo)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE)

    for (fu_tp in followup_tps) {
      tpX_data <- unified_df %>%
        dplyr::filter(timepoint == fu_tp, tissue == tiss, !is.na(status_3mo)) %>%
        dplyr::distinct(sample_id, .keep_all = TRUE)

      paired_ids <- intersect(tp0_data$sample_id, tpX_data$sample_id)
      if (length(paired_ids) < 3) next

      tp0_paired <- tp0_data %>% dplyr::filter(sample_id %in% paired_ids) %>% dplyr::arrange(sample_id)
      tpX_paired <- tpX_data %>% dplyr::filter(sample_id %in% paired_ids) %>% dplyr::arrange(sample_id)

      available_metrics <- intersect(resid_metrics, names(tp0_paired))
      available_metrics <- intersect(available_metrics, names(tpX_paired))

      for (metric in available_metrics) {
        tp0_vals <- tp0_paired[[metric]]
        tpX_vals <- tpX_paired[[metric]]
        delta_vals <- tpX_vals - tp0_vals

        # Wilcoxon signed-rank test for overall direction
        wt <- tryCatch(wilcox.test(delta_vals, mu = 0), error = function(e) NULL)

        # By outcome group
        outcome_stable <- tp0_paired$status_3mo == "Stable"
        outcome_reject <- tp0_paired$status_3mo == "Reject"

        stable_delta <- delta_vals[outcome_stable]
        reject_delta <- delta_vals[outcome_reject]

        wt_group <- tryCatch(
          wilcox.test(stable_delta, reject_delta),
          error = function(e) NULL
        )

        all_summaries[[length(all_summaries) + 1]] <- data.frame(
          tissue = tiss,
          timepoint = fu_tp,
          metric = metric,
          n_paired = length(paired_ids),
          mean_delta = mean(delta_vals, na.rm = TRUE),
          sd_delta = sd(delta_vals, na.rm = TRUE),
          median_delta = median(delta_vals, na.rm = TRUE),
          direction = ifelse(mean(delta_vals, na.rm = TRUE) > 0, "Increase", "Decrease"),
          p_vs_zero = if (!is.null(wt)) wt$p.value else NA_real_,
          stable_mean_delta = mean(stable_delta, na.rm = TRUE),
          reject_mean_delta = mean(reject_delta, na.rm = TRUE),
          p_stable_vs_reject = if (!is.null(wt_group)) wt_group$p.value else NA_real_,
          cohens_d = cohens_d(reject_delta, stable_delta),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(all_summaries) == 0) {
    log_warning("No multi-timepoint delta comparisons available")
    return(list(figures = list(), summary = NULL))
  }

  summary_df <- dplyr::bind_rows(all_summaries)

  # Save CSV
  write.csv(summary_df, file.path(summary_dir, "multi_timepoint_delta_summary.csv"), row.names = FALSE)

  # =========================================================================
  # Visualization 1: Arrow/tile plot showing direction and magnitude by tissue
  # =========================================================================
  tryCatch({
    # Build ordered comparison labels
    tp_levels <- paste0("T0 vs T", sort(unique(summary_df$timepoint)))

    plot_data <- summary_df %>%
      dplyr::mutate(
        metric_label = gsub("_resid$", "", metric),
        metric_label = gsub("_", " ", tools::toTitleCase(metric_label)),
        tp_label = factor(paste0("T0 vs T", timepoint), levels = tp_levels),
        sig_label = ifelse(!is.na(p_stable_vs_reject) & p_stable_vs_reject < 0.05, "*", "")
      ) %>%
      # Row-scale: z-score within each metric (across timepoints, within tissue)
      dplyr::group_by(metric, tissue) %>%
      dplyr::mutate(
        row_scaled = (mean_delta - mean(mean_delta, na.rm = TRUE)) /
          (sd(mean_delta, na.rm = TRUE) + 1e-10)
      ) %>%
      dplyr::ungroup()

    p_tile <- ggplot2::ggplot(plot_data,
                               ggplot2::aes(x = tp_label, y = reorder(metric_label, abs(mean_delta)),
                                            fill = row_scaled)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.5) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f%s", mean_delta, sig_label)),
                          size = 2.2, color = "white") +
      ggplot2::facet_wrap(~tissue) +
      ggplot2::scale_fill_viridis_c(option = "D", name = "Row-Scaled\nMean Delta") +
      ggplot2::labs(
        title = "Network Metric Changes vs Baseline (Residual-Corrected)",
        subtitle = "Row-scaled (z-score within metric); text = raw mean delta | * = p < 0.05 (Stable vs Reject)",
        x = "Comparison",
        y = "Network Metric"
      ) +
      theme_tcr()

    path <- file.path(delta_dir, "multi_timepoint_delta_heatmap.pdf")
    n_metrics <- length(unique(plot_data$metric_label))
    save_plot(path, p_tile, width = 12, height = max(8, n_metrics * 0.35))
    figures$delta_heatmap <- path
  }, error = function(e) log_warning(sprintf("Multi-tp delta heatmap failed: %s", e$message)))

  # =========================================================================
  # Visualization 2: Diverging bar chart of effect sizes by tissue and timepoint
  # =========================================================================
  tryCatch({
    plot_data <- summary_df %>%
      dplyr::mutate(
        metric_label = gsub("_resid$", "", metric),
        metric_label = gsub("_", " ", tools::toTitleCase(metric_label)),
        tp_label = factor(paste0("T", timepoint), levels = paste0("T", sort(unique(timepoint))))
      )

    for (tiss in unique(plot_data$tissue)) {
      tiss_data <- plot_data %>% dplyr::filter(tissue == tiss)

      p_bar <- ggplot2::ggplot(tiss_data,
                                ggplot2::aes(x = reorder(metric_label, cohens_d),
                                             y = cohens_d, fill = tp_label)) +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), alpha = 0.8, width = 0.7) +
        ggplot2::geom_hline(yintercept = 0, color = "gray40") +
        ggplot2::geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "gray70") +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = TIMEPOINT_COLORS[as.character(sort(unique(summary_df$timepoint)))],
                                    name = "Timepoint") +
        ggplot2::labs(
          title = sprintf("%s: Effect Size of Delta Changes by Timepoint", tiss),
          subtitle = "Cohen's d (Reject vs Stable) | Dashed lines = medium effect threshold",
          x = "Network Metric",
          y = "Cohen's d (Reject vs Stable)"
        ) +
        theme_tcr()

      path <- file.path(delta_dir, sprintf("delta_effect_sizes_%s.pdf", tolower(tiss)))
      save_plot(path, p_bar, width = 11, height = max(7, length(unique(tiss_data$metric_label)) * 0.35))
      figures[[paste0("delta_effects_", tolower(tiss))]] <- path
    }
  }, error = function(e) log_warning(sprintf("Delta effect size plot failed: %s", e$message)))

  # =========================================================================
  # Visualization 3: Summary table of significant findings
  # =========================================================================
  tryCatch({
    sig_summary <- summary_df %>%
      dplyr::filter(!is.na(p_stable_vs_reject)) %>%
      dplyr::mutate(
        metric_label = gsub("_resid$", "", metric),
        metric_label = gsub("_", " ", tools::toTitleCase(metric_label)),
        divergent = sign(stable_mean_delta) != sign(reject_mean_delta),
        interpretation = dplyr::case_when(
          abs(cohens_d) >= 0.8 ~ "Large",
          abs(cohens_d) >= 0.5 ~ "Medium",
          abs(cohens_d) >= 0.2 ~ "Small",
          TRUE ~ "Negligible"
        )
      ) %>%
      dplyr::arrange(p_stable_vs_reject)

    write.csv(sig_summary, file.path(summary_dir, "multi_timepoint_delta_significance.csv"),
              row.names = FALSE)
  }, error = function(e) log_warning(sprintf("Delta significance summary failed: %s", e$message)))

  log_message(sprintf("  Multi-timepoint delta: %d comparisons, %d figures",
                      nrow(summary_df), length(figures)))

  list(figures = figures, summary = summary_df)
}


# ==============================================================================
# MAIN ENTRY FUNCTION
# ==============================================================================

#' Run longitudinal delta analysis
#'
#' Main entry function for Step 08. Computes patient-level deltas (tp3 - tp0),
#' runs descriptive analysis for both tissues, and evaluates whether delta
#' features improve prediction beyond TCR baseline (PBMC only).
#'
#' @param cfg Configuration list
#' @param unified_df Unified network metrics dataframe
#' @return List with status, figures, statistics, and ensemble results
#' @export
run_longitudinal_analysis <- function(cfg, unified_df) {

  set.seed(LONGITUDINAL_SEED)

  log_message("=============================================================")
  log_message("LONGITUDINAL DELTA ANALYSIS (tp3 - tp0)")
  log_message("=============================================================")

  # Create output directories
  viz_dir <- file.path(cfg$paths$viz_dir, "Longitudinal_Analysis")
  summary_dir <- file.path(cfg$paths$summary_dir, "Longitudinal_Analysis")
  dir.create(viz_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(
    status = "completed",
    output_dirs = list(viz = viz_dir, summary = summary_dir),
    figures = list(),
    statistics = list()
  )

  # =========================================================================
  # 1. COMPUTE PATIENT DELTAS
  # =========================================================================
  log_message("[1/3] Computing patient deltas (tp3 - tp0)...")

  delta_data <- tryCatch({
    compute_patient_deltas(unified_df, cfg)
  }, error = function(e) {
    log_warning(sprintf("  Delta computation failed: %s", e$message))
    NULL
  })

  if (is.null(delta_data)) {
    results$status <- "failed"
    results$reason <- "Delta computation failed"
    return(results)
  }

  results$delta_data <- delta_data

  # Save delta data
  readr::write_csv(delta_data$delta_df, file.path(summary_dir, "patient_deltas.csv"))
  saveRDS(delta_data, file.path(summary_dir, "patient_deltas.rds"))
  log_message(sprintf("    Saved delta data for %d metrics across %d patients",
                      length(delta_data$metric_names),
                      nrow(delta_data$delta_df)))

  # =========================================================================
  # 2. DESCRIPTIVE ANALYSIS (BOTH TISSUES)
  # =========================================================================
  log_message("[2/3] Running descriptive delta analysis...")

  descriptive_results <- tryCatch({
    run_descriptive_delta_analysis(delta_data, unified_df, cfg, viz_dir, summary_dir)
  }, error = function(e) {
    log_warning(sprintf("  Descriptive analysis failed: %s", e$message))
    list(figures = list(), statistics = list())
  })

  results$figures <- c(results$figures, descriptive_results$figures)
  results$statistics$descriptive <- descriptive_results$statistics
  results$statistics$ancova <- descriptive_results$ancova_results

  # =========================================================================
  # 3. DELTA ENSEMBLE MODEL (PBMC ONLY)
  # =========================================================================
  run_ensemble <- cfg$longitudinal$run_ensemble %||% TRUE

  if (run_ensemble) {
    log_message("[3/3] Evaluating TCR + Delta ensemble model (PBMC only)...")

    ensemble_results <- tryCatch({
      evaluate_tcr_delta_ensemble(cfg, unified_df, delta_data, viz_dir, summary_dir)
    }, error = function(e) {
      log_warning(sprintf("  TCR+Delta ensemble failed: %s", e$message))
      list(status = "failed", reason = e$message)
    })

    results$ensemble <- ensemble_results
    if (!is.null(ensemble_results$figures)) {
      results$figures <- c(results$figures, ensemble_results$figures)
    }
    results$statistics$ensemble <- ensemble_results$statistics
  } else {
    log_message("[3/3] Skipping ensemble model (run_ensemble = FALSE)")
  }

  # =========================================================================
  # 4. MULTI-TIMEPOINT DELTA SUMMARY (3, 6, 12 months vs baseline)
  # =========================================================================
  log_message("[4/4] Computing multi-timepoint delta summary...")

  multi_tp_results <- tryCatch({
    compute_multi_timepoint_delta_summary(unified_df, cfg, viz_dir, summary_dir)
  }, error = function(e) {
    log_warning(sprintf("  Multi-timepoint delta summary failed: %s", e$message))
    list(figures = list(), summary = NULL)
  })

  results$figures <- c(results$figures, multi_tp_results$figures)
  results$multi_timepoint_summary <- multi_tp_results$summary

  # =========================================================================
  # SAVE AND SUMMARIZE
  # =========================================================================
  save_longitudinal_results(results, summary_dir)

  log_message("-------------------------------------------------------------")
  log_message("Longitudinal Delta Analysis Summary:")
  log_message(sprintf("  PBMC paired patients: %d",
                      delta_data$n_paired$PBMC %||% 0))
  log_message(sprintf("  Kidney paired patients: %d",
                      delta_data$n_paired$Kidney %||% 0))
  log_message(sprintf("  Figures generated: %d", length(results$figures)))

  if (!is.null(results$ensemble) && !is.null(results$ensemble$status) &&
      results$ensemble$status == "completed") {
    log_message(sprintf("  TCR-only AUC (matched): %.3f",
                        results$ensemble$tcr_only_auc %||% NA))
    log_message(sprintf("  Delta-only AUC: %.3f",
                        results$ensemble$delta_only_auc %||% NA))
    log_message(sprintf("  Ensemble AUC: %.3f (weight: w=%.1f TCR + %.1f Delta)",
                        results$ensemble$combined_auc %||% NA,
                        results$ensemble$ensemble_weight %||% 1,
                        1 - (results$ensemble$ensemble_weight %||% 1)))
    log_message(sprintf("  AUC improvement: %+.3f",
                        results$ensemble$auc_improvement %||% 0))
  }

  log_message("=============================================================")

  results
}
