#!/usr/bin/env Rscript
# Re-render ROC curve PDFs using the corrected geom_step() plotting code.
#
# Pulls cached pROC objects (and predictions, where available) out of
# output/Summaries/complete_analysis_results.rds and rebuilds each ROC plot
# without re-running the analysis pipeline.
#
# Run from the project root:
#   Rscript scripts/regenerate_roc_plots.R

suppressPackageStartupMessages({
  source("R/main.R")
})

regen_log <- function(msg) cat(sprintf("[regen-roc] %s\n", msg))

cfg <- load_config("config/config.yml")
res <- readRDS(file.path(cfg$paths$summary_dir, "complete_analysis_results.rds"))

stopifnot(!is.null(res$predictions$evaluation$roc_obj))
eval_data <- res$predictions$evaluation
roc_obj <- eval_data$roc_obj

# ----------------------------------------------------------------------
# 1) predictions/roc_curve.pdf
# ----------------------------------------------------------------------
{
  pred_dir <- file.path(cfg$paths$viz_dir, "predictions")
  dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)

  auc_val <- eval_data$cv_auc
  ci_val  <- c(eval_data$auc_ci_lower, eval_data$cv_auc, eval_data$auc_ci_upper)
  opt_sens <- eval_data$sensitivity
  opt_spec <- eval_data$specificity

  roc_df <- data.frame(
    sensitivity = roc_obj$sensitivities,
    specificity = roc_obj$specificities,
    fpr = 1 - roc_obj$specificities
  )
  roc_df <- roc_df[order(roc_df$fpr, roc_df$sensitivity), ]

  model_cols <- get_colors("model", cfg)
  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = fpr, y = sensitivity)) +
    ggplot2::geom_step(direction = "vh",
                       color = model_cols["Combined"], linewidth = 1.5) +
    ggplot2::geom_abline(intercept = 0, slope = 1,
                         linetype = "dashed", color = "gray50") +
    ggplot2::geom_point(data = data.frame(fpr = 1 - opt_spec,
                                          sensitivity = opt_sens),
                        color = model_cols["Network-Only"], size = 4) +
    ggplot2::annotate(
      "text", x = 0.6, y = 0.3,
      label = sprintf("AUC = %.3f\n95%% CI: %.3f - %.3f\nSens: %.1f%%\nSpec: %.1f%%",
                      auc_val, ci_val[1], ci_val[3],
                      opt_sens * 100, opt_spec * 100),
      hjust = 0, size = 4) +
    ggplot2::labs(
      title = "Outcome Prediction: ROC Curve",
      subtitle = "Cross-validated predictions; red dot = optimal threshold (Youden's J)",
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    theme_tcr() +
    ggplot2::coord_equal()

  out <- file.path(pred_dir, "roc_curve.pdf")
  save_plot(out, p, width = 8, height = 8)
  regen_log(sprintf("wrote %s", out))
}

# ----------------------------------------------------------------------
# 2) predictions/roc_comparison_individual_features.pdf
#    + Summaries/PredictiveModels copy
# ----------------------------------------------------------------------
if (!is.null(eval_data$individual_rocs) && length(eval_data$individual_rocs) > 0) {
  individual_rocs <- eval_data$individual_rocs
  cv_auc <- eval_data$cv_auc

  roc_data <- data.frame(
    fpr   = 1 - roc_obj$specificities,
    tpr   = roc_obj$sensitivities,
    model = "Combined Model"
  )

  model_cols <- get_colors("model", cfg)
  feat_cols  <- get_colors("feature", cfg)
  colors <- c("Combined Model" = unname(model_cols["Combined"]))
  feature_colors <- unname(feat_cols[c("Features", "Network", "Clinical",
                                       "HLA", "Interaction")])
  auc_labels <- sprintf("Combined Model (AUC = %.3f)", cv_auc)

  i <- 1
  for (feat in names(individual_rocs)) {
    feat_roc <- individual_rocs[[feat]]$roc
    roc_data <- rbind(roc_data, data.frame(
      fpr   = 1 - feat_roc$specificities,
      tpr   = feat_roc$sensitivities,
      model = feat
    ))
    colors[feat] <- feature_colors[((i - 1) %% length(feature_colors)) + 1]
    auc_labels <- c(auc_labels,
                    sprintf("%s (AUC = %.3f)", gsub("_", " ", feat),
                            individual_rocs[[feat]]$auc))
    i <- i + 1
  }

  model_order <- c("Combined Model", names(individual_rocs))
  roc_data$model <- factor(roc_data$model, levels = model_order)
  roc_data <- roc_data[order(roc_data$model, roc_data$fpr, roc_data$tpr), ]

  p <- ggplot2::ggplot(roc_data,
                       ggplot2::aes(x = fpr, y = tpr,
                                    color = model, linetype = model)) +
    ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
    ggplot2::geom_abline(intercept = 0, slope = 1,
                         linetype = "dotted", color = "gray50") +
    ggplot2::scale_color_manual(values = colors, labels = auc_labels) +
    ggplot2::scale_linetype_manual(
      values = c("Combined Model" = "solid",
                 setNames(rep("dashed", length(individual_rocs)),
                          names(individual_rocs))),
      labels = auc_labels) +
    ggplot2::labs(
      title = "ROC Comparison: Combined Model vs Individual Features",
      subtitle = "Combined model outperforms any single feature",
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)",
      color = "Model/Feature", linetype = "Model/Feature") +
    theme_tcr() +
    ggplot2::theme(
      legend.position = c(0.7, 0.25),
      legend.background = ggplot2::element_rect(fill = "white", color = "gray80"),
      legend.key.width = ggplot2::unit(1.5, "cm")) +
    ggplot2::coord_equal()

  for (dir_ in c(file.path(cfg$paths$viz_dir, "predictions"),
                 file.path(cfg$paths$summary_dir, "PredictiveModels"))) {
    dir.create(dir_, recursive = TRUE, showWarnings = FALSE)
    out <- file.path(dir_, "roc_comparison_individual_features.pdf")
    save_plot(out, p, width = 10, height = 10)
    regen_log(sprintf("wrote %s", out))
  }
} else {
  regen_log("skipped roc_comparison_individual_features.pdf - no individual_rocs cached")
}

# ----------------------------------------------------------------------
# 3) Summaries/PredictiveModels/roc_curve_cv.pdf
#    (single ROC via plot_roc_curve() — helper already uses geom_step)
# ----------------------------------------------------------------------
{
  sum_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels")
  dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)
  p <- plot_roc_curve(roc_obj, "Cross-Validated ROC Curve", ci = TRUE)
  out <- file.path(sum_dir, "roc_curve_cv.pdf")
  save_plot(out, p, width = 8, height = 8)
  regen_log(sprintf("wrote %s", out))
}

# ----------------------------------------------------------------------
# 4) Summaries/PredictiveModels/Robustness/roc_loio_by_group.pdf
# ----------------------------------------------------------------------
{
  rob_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels", "Robustness")
  dir.create(rob_dir, recursive = TRUE, showWarnings = FALSE)
  loio <- res$robustness$loio

  ind_cols <- tryCatch(get_colors("induction", cfg),
                       error = function(e) c(campath = "#1b9e77",
                                             simulect = "#d95f02",
                                             solumedrol = "#7570b3"))
  loio_colors <- c("Campath"    = unname(ind_cols["campath"]),
                   "Simulect"   = unname(ind_cols["simulect"]),
                   "Solumedrol" = unname(ind_cols["solumedrol"]))

  loio_rocs <- data.frame()
  loio_labels <- c()
  for (group in c("Campath", "Simulect", "Solumedrol")) {
    g <- loio[[group]]
    if (!is.null(g) && !is.null(g$roc_obj)) {
      loio_rocs <- rbind(loio_rocs, data.frame(
        fpr   = 1 - g$roc_obj$specificities,
        tpr   = g$roc_obj$sensitivities,
        group = group
      ))
      loio_labels[group] <- sprintf("%s (AUC = %.3f)", group, g$auc)
    }
  }
  if (nrow(loio_rocs) > 0) {
    loio_rocs$group <- factor(loio_rocs$group,
                              levels = c("Campath", "Simulect", "Solumedrol"))
    loio_rocs <- loio_rocs[order(loio_rocs$group, loio_rocs$fpr, loio_rocs$tpr), ]
    p <- ggplot2::ggplot(loio_rocs,
                         ggplot2::aes(x = fpr, y = tpr, color = group)) +
      ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
      ggplot2::geom_abline(intercept = 0, slope = 1,
                           linetype = "dotted", color = "gray50") +
      ggplot2::scale_color_manual(values = loio_colors, labels = loio_labels) +
      ggplot2::labs(
        title = "Leave-One-Induction-Out Cross-Validation",
        subtitle = "Performance on held-out induction groups (train on others, test on this)",
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)",
        color = "Held-Out Group") +
      theme_tcr() +
      ggplot2::theme(
        legend.position = c(0.7, 0.25),
        legend.background = ggplot2::element_rect(fill = "white", color = "gray80")) +
      ggplot2::coord_equal()
    out <- file.path(rob_dir, "roc_loio_by_group.pdf")
    save_plot(out, p, width = 10, height = 10)
    regen_log(sprintf("wrote %s", out))
  } else {
    regen_log("skipped roc_loio_by_group.pdf - no LOIO ROC objects cached")
  }
}

# ----------------------------------------------------------------------
# 5) Visuals/HLA_Analysis/tcr_vs_tcr_hla_roc_comparison.pdf
# ----------------------------------------------------------------------
{
  hla_dir <- file.path(cfg$paths$viz_dir, "HLA_Analysis")
  dir.create(hla_dir, recursive = TRUE, showWarnings = FALSE)
  cm <- res$hla$combined_model

  have_data <- !is.null(cm) &&
    !is.null(cm$tcr_matched_predictions) && nrow(cm$tcr_matched_predictions) > 0 &&
    !is.null(cm$combined_predictions) && nrow(cm$combined_predictions) > 0

  if (have_data) {
    feat_cols <- tryCatch(get_colors("feature", cfg),
                          error = function(e) c(Network = "#377eb8",
                                                HLA = "#984ea3"))
    model_cols <- tryCatch(get_colors("model", cfg),
                           error = function(e) c(Combined = "#e41a1c"))
    tcr_col  <- unname(feat_cols["Network"])
    hla_col  <- unname(feat_cols["HLA"])
    comb_col <- unname(model_cols["Combined"])

    tcr_pred  <- cm$tcr_matched_predictions
    comb_pred <- cm$combined_predictions
    hla_pred  <- cm$hla_only_predictions

    tcr_y  <- as.integer(tcr_pred$outcome  == "NonStable")
    comb_y <- as.integer(comb_pred$outcome == "NonStable")
    tcr_roc  <- pROC::roc(tcr_y,  tcr_pred$.pred_NonStable,  quiet = TRUE)
    comb_roc <- pROC::roc(comb_y, comb_pred$.pred_NonStable, quiet = TRUE)

    roc_list <- list(
      list(roc = tcr_roc,  name = "TCR-only", auc = cm$tcr_only_auc, color = tcr_col)
    )
    if (!is.null(hla_pred) && nrow(hla_pred) > 0) {
      hla_y   <- as.integer(hla_pred$outcome == "NonStable")
      hla_roc <- pROC::roc(hla_y, hla_pred$.pred_NonStable, quiet = TRUE)
      roc_list <- c(roc_list, list(
        list(roc = hla_roc, name = "HLA-only", auc = cm$hla_only_auc, color = hla_col)))
    }
    roc_list <- c(roc_list, list(
      list(roc = comb_roc, name = "TCR+HLA", auc = cm$combined_auc, color = comb_col)))

    roc_plot_data <- do.call(rbind, lapply(roc_list, function(r) {
      data.frame(specificity = r$roc$specificities,
                 sensitivity = r$roc$sensitivities,
                 model = sprintf("%s (AUC=%.3f)", r$name, r$auc),
                 stringsAsFactors = FALSE)
    }))
    roc_plot_data <- roc_plot_data[order(roc_plot_data$model,
                                         1 - roc_plot_data$specificity,
                                         roc_plot_data$sensitivity), ]
    color_map <- setNames(sapply(roc_list, `[[`, "color"),
                          sapply(roc_list,
                                 function(r) sprintf("%s (AUC=%.3f)", r$name, r$auc)))

    sub_parts <- sprintf("Matched cohort (n=%d), LOPO-CV", cm$n_matched)
    if (!is.null(cm$delong_p) && !is.na(cm$delong_p)) {
      sub_parts <- paste0(sub_parts, sprintf(" | DeLong p=%.3f", cm$delong_p))
    }

    p <- ggplot2::ggplot(roc_plot_data,
                         ggplot2::aes(x = 1 - specificity,
                                      y = sensitivity, color = model)) +
      ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                           color = "grey50", linewidth = 0.5) +
      ggplot2::scale_color_manual(values = color_map) +
      ggplot2::labs(
        title = "ROC Curve Comparison: TCR-only vs HLA-only vs TCR+HLA",
        subtitle = sub_parts,
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)",
        color = "Model") +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_tcr()
    out <- file.path(hla_dir, "tcr_vs_tcr_hla_roc_comparison.pdf")
    save_plot(out, p, width = 8, height = 8)
    regen_log(sprintf("wrote %s", out))
  } else {
    regen_log("skipped tcr_vs_tcr_hla_roc_comparison.pdf - HLA predictions not cached")
  }
}

# ----------------------------------------------------------------------
# Items needing a pipeline re-run (data not persisted):
#   - PredictiveModels/model_comparison_roc.pdf
#       (needs all RF / XGBoost / Elastic Net CV predictions)
#   - PredictiveModels/Robustness/roc_comparison_generalizability.pdf
#       (needs network-only and induction-adjusted ROCs)
#   - Longitudinal_Analysis/tcr_vs_tcr_delta_roc_comparison.pdf
#       (longitudinal predictions are not persisted in the cache)
# ----------------------------------------------------------------------
regen_log("SKIPPED PredictiveModels/model_comparison_roc.pdf (run 'predictions' step)")
regen_log("SKIPPED PredictiveModels/Robustness/roc_comparison_generalizability.pdf (run 'predictions' step)")
regen_log("SKIPPED Longitudinal_Analysis/tcr_vs_tcr_delta_roc_comparison.pdf (run 'longitudinal' step)")
regen_log("Done.")
