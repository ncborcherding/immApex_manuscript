#!/usr/bin/env Rscript
# Prototype: logit-space stacking ensemble for the TCR + Δ model.
#
# Replaces the pipeline's `w * tcr + (1-w) * delta` weighted average (whose
# weight is fit by grid search on the same LOPO preds it evaluates) with a
# proper nested-LOPO stacker:
#
#   outer LOPO over patient i:
#     • inner LOPO on the remaining 46 patients to produce honest Δ-only OOF
#       predictions for them
#     • meta-glm: y ~ logit(tcr_pred) + logit(delta_pred) on the 46-patient
#       OOF table  (no weight is shared between training the meta-model and
#       evaluating on patient i)
#     • Δ sub-model refit on all 46 → delta prediction for patient i
#     • apply meta-glm to (tcr[i], delta[i]) → ensemble prediction for i
#
# Reports both the stacked ensemble and (for reference) a nested-LOPO linear
# ensemble where the weight w is also re-picked inside the meta-loop. The
# Δ sub-model uses in-fold feature selection + the pipeline's intercept-only
# guard (no ridge — the previous prototype showed ridge collapses to base
# rate at this n).
#
# Run:  Rscript scripts/prototype_delta_logit_stack.R

suppressPackageStartupMessages({
  library(dplyr); library(pROC); library(tibble)
})

set.seed(42)

# -----------------------------------------------------------------------------
# Load cached inputs
# -----------------------------------------------------------------------------
pr  <- readRDS("output/Summaries/PredictiveModels/prediction_results.rds")
lar <- readRDS("output/Summaries/Longitudinal_Analysis/longitudinal_analysis_results.rds")

delta_pbmc <- lar$delta_data$delta_pbmc
resid_delta_names <- lar$delta_data$resid_delta_names

tcr_lookup <- tibble(sample_id = pr$model$sample_ids,
                     tcr_pred  = pr$model$cv_predictions)
df <- delta_pbmc %>%
  left_join(tcr_lookup, by = "sample_id") %>%
  filter(!is.na(tcr_pred))

n <- nrow(df)
y <- as.integer(df$outcome == "NonStable")

candidate <- intersect(resid_delta_names, names(df))
candidate <- candidate[sapply(candidate, function(f) sum(!is.na(df[[f]])) > 0)]

cat(sprintf("n = %d paired patients; %d candidate Δ features; %d/%d Stable/NonStable\n",
            n, length(candidate), sum(y == 0), sum(y == 1)))

# -----------------------------------------------------------------------------
# Helpers (same shape as previous prototype)
# -----------------------------------------------------------------------------
score_features <- function(df_in, feats, y_in) {
  out <- sapply(feats, function(f) {
    vals <- df_in[[f]]
    if (length(unique(vals[!is.na(vals)])) < 2) return(0)
    p  <- tryCatch(suppressWarnings(wilcox.test(vals[y_in == 1], vals[y_in == 0])$p.value),
                   error = function(e) NA_real_)
    or <- tryCatch({
      f_glm <- suppressWarnings(glm(y_in ~ vals, family = binomial))
      lo <- unname(coef(f_glm)[2])
      if (!is.finite(lo) || abs(lo) > 10) NA_real_ else exp(lo)
    }, error = function(e) NA_real_)
    if (is.na(p) || is.na(or) || or == 0) return(0)
    unname(-log10(p) * abs(log(or)))
  })
  names(out) <- feats
  out
}
pick_top_k <- function(scores, k) names(sort(scores, decreasing = TRUE))[seq_len(k)]
epv_cap    <- function(events) min(max(1, floor(events / 5)), 2)

median_impute <- function(X_ref, X_apply = X_ref) {
  meds <- apply(X_ref, 2, median, na.rm = TRUE)
  for (j in seq_len(ncol(X_apply))) {
    na_idx <- is.na(X_apply[, j])
    if (any(na_idx)) X_apply[na_idx, j] <- meds[j]
  }
  X_apply
}

# Fit Δ sub-model (plain glm with intercept-only guard) on (df_train, y_train)
# using a fixed feature set, predict df_test. Returns NA on guard failure.
fit_delta_predict <- function(df_train, y_train, df_test, feats) {
  X_train <- as.matrix(df_train[, feats, drop = FALSE])
  X_test  <- as.matrix(df_test[, feats, drop = FALSE])
  X_train <- median_impute(X_train)
  X_test  <- median_impute(X_train, X_test)
  fit <- tryCatch(
    suppressWarnings(glm(y_train ~ ., data = data.frame(y_train, X_train),
                          family = binomial)),
    error = function(e) NULL
  )
  if (is.null(fit) || !fit$converged) return(rep(NA_real_, nrow(X_test)))
  coefs <- coef(fit)[-1]
  if (all(is.na(coefs)) || all(abs(coefs) < 1e-6, na.rm = TRUE))
    return(rep(NA_real_, nrow(X_test)))
  as.numeric(predict(fit, newdata = data.frame(X_test), type = "response"))
}

clip <- function(p, eps = 0.01) pmin(pmax(p, eps), 1 - eps)
logit <- function(p) qlogis(clip(p))

safe_auc <- function(y_in, p_in) {
  ok <- !is.na(p_in)
  if (sum(ok) < 5 || length(unique(y_in[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(y_in[ok], p_in[ok], quiet = TRUE)))
}

# -----------------------------------------------------------------------------
# Main loop: nested LOPO with logit-space stacking and linear-weight reference
# -----------------------------------------------------------------------------
ens_stack  <- rep(NA_real_, n)   # stacker prediction for outer fold i
ens_lin    <- rep(NA_real_, n)   # nested linear-grid ensemble for comparison
delta_test <- rep(NA_real_, n)   # Δ-only prediction for outer fold i
meta_log   <- vector("list", n)  # store meta-glm coefs per fold

t0 <- Sys.time()
for (i in seq_len(n)) {
  outer_train <- setdiff(seq_len(n), i)
  y_outer     <- y[outer_train]
  if (length(unique(y_outer)) < 2) next

  # ----- Fix #1: in-fold feature selection at the outer level ---------------
  K   <- epv_cap(min(sum(y_outer == 0), sum(y_outer == 1)))
  sel <- pick_top_k(score_features(df[outer_train, ], candidate, y_outer), K)

  # ----- Inner LOPO: Δ-only OOF predictions for the 46 training patients ---
  delta_oof_inner <- rep(NA_real_, length(outer_train))
  for (j_idx in seq_along(outer_train)) {
    j <- outer_train[j_idx]
    inner_train <- setdiff(outer_train, j)
    if (length(unique(y[inner_train])) < 2) next
    delta_oof_inner[j_idx] <- fit_delta_predict(
      df_train = df[inner_train, ], y_train = y[inner_train],
      df_test  = df[j, ],            feats   = sel
    )
  }

  # ----- Δ sub-model refit on all 46 outer-training patients → predict i ---
  delta_test[i] <- fit_delta_predict(
    df_train = df[outer_train, ], y_train = y_outer,
    df_test  = df[i, ],           feats   = sel
  )

  # ----- Build the meta-glm training table ---------------------------------
  meta_train <- data.frame(
    y     = y_outer,
    tcr_l = logit(df$tcr_pred[outer_train]),
    del_l = logit(delta_oof_inner)
  )
  meta_train <- meta_train[!is.na(meta_train$del_l), ]
  if (nrow(meta_train) < 15 || length(unique(meta_train$y)) < 2) {
    # Not enough valid delta OOFs; fall back to TCR-only for this fold
    ens_stack[i] <- df$tcr_pred[i]
    ens_lin[i]   <- df$tcr_pred[i]
    next
  }

  # ----- Fit meta-glm and apply to held-out i ------------------------------
  meta_fit <- tryCatch(
    suppressWarnings(glm(y ~ tcr_l + del_l, data = meta_train, family = binomial)),
    error = function(e) NULL
  )
  if (!is.null(meta_fit) && meta_fit$converged) {
    meta_log[[i]] <- coef(meta_fit)
    if (!is.na(delta_test[i])) {
      newdat <- data.frame(tcr_l = logit(df$tcr_pred[i]),
                            del_l = logit(delta_test[i]))
      ens_stack[i] <- as.numeric(predict(meta_fit, newdata = newdat,
                                          type = "response"))
    } else {
      ens_stack[i] <- df$tcr_pred[i]   # fall back when held-out Δ guard fired
    }
  } else {
    ens_stack[i] <- df$tcr_pred[i]
  }

  # ----- Reference: nested linear-grid ensemble (no shared-w leak) --------
  if (!is.na(delta_test[i])) {
    grid <- seq(0, 1, by = 0.1)
    aucs_in <- sapply(grid, function(w) {
      ens_in <- w * df$tcr_pred[outer_train] + (1 - w) * delta_oof_inner
      ok <- !is.na(ens_in)
      if (sum(ok) < 5 || length(unique(y_outer[ok])) < 2) return(NA_real_)
      as.numeric(pROC::auc(pROC::roc(y_outer[ok], ens_in[ok], quiet = TRUE)))
    })
    w_best <- grid[which.max(aucs_in)]
    ens_lin[i] <- w_best * df$tcr_pred[i] + (1 - w_best) * delta_test[i]
  } else {
    ens_lin[i] <- df$tcr_pred[i]
  }
}
elapsed <- difftime(Sys.time(), t0, units = "secs")
cat(sprintf("[diag] nested-LOPO done in %.1fs\n", as.numeric(elapsed)))

# -----------------------------------------------------------------------------
# Report
# -----------------------------------------------------------------------------
tcr_auc       <- safe_auc(y, df$tcr_pred)
delta_only_auc<- safe_auc(y, delta_test)
stack_auc     <- safe_auc(y, ens_stack)
lin_auc       <- safe_auc(y, ens_lin)

cat("\n=========================================================\n")
cat("Δ-ENSEMBLE LOGIT-STACKING PROTOTYPE (n =", n, ")\n")
cat("=========================================================\n")
cat(sprintf("TCR-only AUC                            : %.3f\n", tcr_auc))
cat(sprintf("Δ-only AUC (in-fold sel, glm, nested)   : %.3f\n", delta_only_auc))
cat(sprintf("Linear ensemble (nested grid, no leak)  : %.3f\n", lin_auc))
cat(sprintf("Stacked ensemble (logit meta-glm)       : %.3f\n", stack_auc))
cat(sprintf("\nFor reference, current pipeline reports : Δ=0.586, Ens=0.837 (linear, leaky w)\n"))

# Diagnostics: prediction range for the stacker
sv <- ens_stack[!is.na(ens_stack)]
cat(sprintf("\n[diag] stacker prediction range %.3f - %.3f (sd=%.3f, n=%d)\n",
            min(sv), max(sv), sd(sv), length(sv)))
cat(sprintf("[diag] Δ-only prediction range  %.3f - %.3f (sd=%.3f, n=%d)\n",
            min(delta_test, na.rm = TRUE), max(delta_test, na.rm = TRUE),
            sd(delta_test, na.rm = TRUE), sum(!is.na(delta_test))))

# Meta-glm coefficients (median across outer folds)
coef_mat <- do.call(rbind, lapply(meta_log, function(z) {
  if (is.null(z)) NULL else as.data.frame(t(z))
}))
if (!is.null(coef_mat) && nrow(coef_mat) > 0) {
  cat("\n[diag] meta-glm coefficients across", nrow(coef_mat), "folds (median ± IQR):\n")
  for (nm in names(coef_mat)) {
    v <- coef_mat[[nm]]
    cat(sprintf("  %-12s  %+0.3f  [%+0.3f, %+0.3f]\n",
                nm, median(v), quantile(v, 0.25), quantile(v, 0.75)))
  }
}
