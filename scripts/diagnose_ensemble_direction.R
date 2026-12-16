#!/usr/bin/env Rscript
# Test whether flipping the TCR predictions before the ensemble grid search
# reproduces the previous (pre-6665bab) ensemble AUC of ~0.875.
#
# Loads the current cached results, computes ensemble AUC at each weight in
# the grid (1) with the corrected (higher = NonStable) TCR predictions, and
# (2) with TCR predictions inverted (the pre-fix orientation).

suppressPackageStartupMessages({
  library(dplyr); library(pROC)
})

cat("[diag] loading caches...\n")
# Read from per-step caches: complete_analysis_results.rds gets overwritten
# whenever any single step is rerun, so it isn't reliable here.
pr  <- readRDS("output/Summaries/PredictiveModels/prediction_results.rds")
lar <- readRDS("output/Summaries/Longitudinal_Analysis/longitudinal_analysis_results.rds")

# Step 6 TCR OOF predictions (current orientation: higher = NonStable)
tcr_preds_full <- pr$model$cv_predictions
tcr_y_full     <- pr$model$y_true
tcr_ids_full   <- pr$model$sample_ids

# Subset to the 47 paired patients used by the longitudinal step
delta_pbmc <- lar$delta_data$delta_pbmc
paired_ids <- delta_pbmc$sample_id

idx <- match(paired_ids, tcr_ids_full)
tcr_preds <- tcr_preds_full[idx]
tcr_y     <- tcr_y_full[idx]

cat(sprintf("[diag] paired patients: %d, with valid TCR pred: %d\n",
            length(paired_ids), sum(!is.na(tcr_preds))))

# Re-derive delta OOF predictions by refitting the same Δ-only LOPO model the
# pipeline uses. We need predictions, not just AUC.
selected <- c("delta_strength_cv_resid", "delta_degree_cv_resid")  # current top-2
y_vec    <- as.integer(delta_pbmc$outcome == "NonStable")

X <- as.matrix(delta_pbmc[, selected, drop = FALSE])
n <- nrow(X)
delta_oof <- rep(NA_real_, n)
for (i in seq_len(n)) {
  fit <- suppressWarnings(
    glm(y_vec[-i] ~ X[-i, , drop = FALSE], family = binomial())
  )
  delta_oof[i] <- predict(fit, type = "response",
                          newdata = data.frame(X = X[i, , drop = FALSE]))
}
# Match order to TCR preds
delta_oof_by_id <- setNames(delta_oof, delta_pbmc$sample_id)[paired_ids]

cat(sprintf("[diag] delta-only AUC: %.3f\n",
            as.numeric(auc(roc(tcr_y, delta_oof_by_id, quiet = TRUE)))))
cat(sprintf("[diag] TCR-only AUC (current orientation): %.3f\n",
            as.numeric(auc(roc(tcr_y, tcr_preds, quiet = TRUE)))))
cat(sprintf("[diag] TCR-only AUC (flipped orientation): %.3f\n",
            as.numeric(auc(roc(tcr_y, 1 - tcr_preds, quiet = TRUE)))))

grid <- seq(0, 1, by = 0.1)
score <- function(tcr_vec) {
  sapply(grid, function(w) {
    ens <- w * tcr_vec + (1 - w) * delta_oof_by_id
    valid <- !is.na(ens)
    as.numeric(auc(roc(tcr_y[valid], ens[valid], quiet = TRUE)))
  })
}
auc_correct <- score(tcr_preds)
auc_flipped <- score(1 - tcr_preds)

cat("\nweight w (TCR)  | ensemble AUC (current)  | ensemble AUC (TCR flipped)\n")
cat("---------------|--------------------------|----------------------------\n")
for (i in seq_along(grid)) {
  cat(sprintf("    %.1f         |          %.3f             |          %.3f\n",
              grid[i], auc_correct[i], auc_flipped[i]))
}
best_c <- which.max(auc_correct)
best_f <- which.max(auc_flipped)
cat(sprintf("\nbest: current orientation w=%.1f AUC=%.3f  |  flipped orientation w=%.1f AUC=%.3f\n",
            grid[best_c], auc_correct[best_c],
            grid[best_f], auc_flipped[best_f]))
