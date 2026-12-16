#!/usr/bin/env Rscript
# Prototype the two fixes to the Δ-ensemble (08_longitudinal.R):
#
#   Fix #1: feature selection inside each LOPO fold (no leakage)
#   Fix #6: glmnet ridge instead of unpenalized glm()
#
# Runs four conditions per the 2×2 matrix to attribute the AUC change:
#
#   A. global selection + glm()    — should reproduce pipeline numbers
#   B. global selection + glmnet   — isolates regularization effect
#   C. in-fold selection + glm()   — isolates leakage effect
#   D. in-fold selection + glmnet  — both fixes (the prototype)
#
# Run:
#   Rscript scripts/prototype_delta_ensemble_fixes.R

suppressPackageStartupMessages({
  library(dplyr); library(pROC); library(glmnet); library(tibble)
})

set.seed(42)

# -----------------------------------------------------------------------------
# Load cached inputs
# -----------------------------------------------------------------------------
pr  <- readRDS("output/Summaries/PredictiveModels/prediction_results.rds")
lar <- readRDS("output/Summaries/Longitudinal_Analysis/longitudinal_analysis_results.rds")

delta_pbmc <- lar$delta_data$delta_pbmc
resid_delta_names <- lar$delta_data$resid_delta_names
n_full <- nrow(delta_pbmc)

# Merge Step-6 TCR OOF predictions onto the 47 paired patients
tcr_lookup <- tibble(
  sample_id = pr$model$sample_ids,
  tcr_pred  = pr$model$cv_predictions
)
df <- delta_pbmc %>%
  left_join(tcr_lookup, by = "sample_id") %>%
  filter(!is.na(tcr_pred))
n_samples <- nrow(df)
y <- as.integer(df$outcome == "NonStable")
n_events <- min(sum(y == 1), sum(y == 0))

# Candidate Δ features (mirror the pipeline's filter)
candidate <- intersect(resid_delta_names, names(df))
candidate <- candidate[sapply(candidate, function(f) sum(!is.na(df[[f]])) > 0)]

cat(sprintf("n = %d paired patients with TCR pred; %d candidate Δ features; %d min-class events\n",
            n_samples, length(candidate), n_events))

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
# Composite univariate score: -log10(p) * |log(OR)|, with a quasi-separation guard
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
  names(out) <- feats   # belt-and-suspenders: ensure no sapply-name pollution
  out
}

pick_top_k <- function(scores, k) names(sort(scores, decreasing = TRUE))[seq_len(k)]

# EPV-budget cap, matching pipeline: floor(events/5), capped at 2
epv_cap <- function(events) min(max(1, floor(events / 5)), 2)

# Median-impute NAs in a numeric matrix using column medians from a reference
median_impute <- function(X_ref, X_apply = X_ref) {
  meds <- apply(X_ref, 2, median, na.rm = TRUE)
  for (j in seq_len(ncol(X_apply))) {
    na_idx <- is.na(X_apply[, j])
    if (any(na_idx)) X_apply[na_idx, j] <- meds[j]
  }
  X_apply
}

# Fit one model on (X_train, y_train) and return prediction for X_test
fit_predict <- function(X_train, y_train, X_test, method = c("glm", "glmnet")) {
  method <- match.arg(method)
  if (method == "glm") {
    fit <- suppressWarnings(glm(y_train ~ ., data = data.frame(y_train, X_train),
                                 family = binomial))
    if (!fit$converged) return(NA_real_)
    coefs <- coef(fit)[-1]
    if (all(abs(coefs) < 1e-6, na.rm = TRUE)) return(NA_real_)
    as.numeric(predict(fit, newdata = data.frame(X_test), type = "response"))
  } else {
    # Ridge logistic with cv.glmnet for lambda — α=0, internal CV on training fold
    if (ncol(X_train) == 1) {
      # cv.glmnet needs ≥2 columns; duplicate a tiny-jitter copy as a sentinel
      X_train <- cbind(X_train, jitter = rnorm(nrow(X_train), sd = 1e-6))
      X_test  <- cbind(X_test,  jitter = 0)
    }
    n_folds <- min(10, length(y_train))
    cv <- tryCatch(
      suppressWarnings(cv.glmnet(X_train, y_train, family = "binomial",
                                  alpha = 0, nfolds = n_folds, standardize = TRUE)),
      error = function(e) NULL
    )
    if (is.null(cv)) return(NA_real_)
    lam <- if (isTRUE(getOption("proto.use_lambda_1se"))) cv$lambda.1se else cv$lambda.min
    # Intercept-only guard (mirrors the pipeline's glm guard at line 1217).
    # If ridge has shrunk every non-intercept coefficient near-zero, the
    # prediction is essentially mean(y_train) — which in LOPO leaks the
    # held-out class via the training-fold base rate.
    cmat <- as.numeric(coef(cv, s = lam))
    nonint_norm <- sqrt(sum(cmat[-1]^2))
    if (!is.finite(nonint_norm) || nonint_norm < 1e-3) return(NA_real_)
    as.numeric(predict(cv, newx = X_test, s = lam, type = "response"))
  }
}

# Run a full LOPO experiment given a selection mode and a fit method
run_lopo <- function(df, candidate, y, selection = c("global", "in_fold"),
                     method = c("glm", "glmnet")) {
  selection <- match.arg(selection)
  method    <- match.arg(method)

  n <- nrow(df)
  oof <- rep(NA_real_, n)
  feat_log <- vector("list", n)

  if (selection == "global") {
    K   <- epv_cap(min(sum(y == 1), sum(y == 0)))
    sel <- pick_top_k(score_features(df, candidate, y), K)
  }

  for (i in seq_len(n)) {
    train_rows <- setdiff(seq_len(n), i)
    y_train <- y[train_rows]
    if (length(unique(y_train)) < 2) next

    if (selection == "in_fold") {
      events_train <- min(sum(y_train == 1), sum(y_train == 0))
      K   <- epv_cap(events_train)
      sel <- pick_top_k(score_features(df[train_rows, ], candidate, y_train), K)
    }
    feat_log[[i]] <- sel

    X_train <- as.matrix(df[train_rows, sel, drop = FALSE])
    X_test  <- as.matrix(df[i,          sel, drop = FALSE])
    X_train <- median_impute(X_train)
    X_test  <- median_impute(X_train, X_test)

    oof[i] <- tryCatch(fit_predict(X_train, y_train, X_test, method = method),
                       error = function(e) NA_real_)
  }
  list(oof = oof, feat_log = feat_log)
}

safe_auc <- function(y_in, p_in) {
  ok <- !is.na(p_in)
  if (sum(ok) < 5 || length(unique(y_in[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(y_in[ok], p_in[ok], quiet = TRUE)))
}

# Ensemble grid search: linear average of probabilities (matches pipeline)
best_ensemble <- function(y, tcr, delta) {
  grid <- seq(0, 1, by = 0.1)
  aucs <- sapply(grid, function(w) {
    ens <- ifelse(!is.na(delta), w * tcr + (1 - w) * delta, tcr)
    safe_auc(y, ens)
  })
  data.frame(w = grid, auc = aucs)
}

# -----------------------------------------------------------------------------
# Run the four conditions
# -----------------------------------------------------------------------------
cond <- expand.grid(
  selection = c("global", "in_fold"),
  method    = c("glm", "glmnet"),
  stringsAsFactors = FALSE
)

results <- vector("list", nrow(cond))
for (k in seq_len(nrow(cond))) {
  cat(sprintf("\n--- [%s | %s] ---\n", cond$selection[k], cond$method[k]))
  out <- run_lopo(df, candidate, y, cond$selection[k], cond$method[k])
  d_auc <- safe_auc(y, out$oof)
  ens   <- best_ensemble(y, df$tcr_pred, out$oof)
  best  <- ens[which.max(ens$auc), ]
  tcr_auc <- safe_auc(y, df$tcr_pred)

  # Most-frequent features (mode across folds for in-fold selection)
  feats_used <- if (length(out$feat_log) > 0) {
    tab <- sort(table(unlist(out$feat_log)), decreasing = TRUE)
    paste(names(head(tab, 4)), collapse = ", ")
  } else NA_character_

  cat(sprintf("  features (mode across folds): %s\n", feats_used))
  cat(sprintf("  Δ-only LOPO AUC: %.3f\n", d_auc))
  cat(sprintf("  best ensemble: w_tcr=%.1f, AUC=%.3f (vs TCR-only AUC=%.3f)\n",
              best$w, best$auc, tcr_auc))

  results[[k]] <- list(
    selection = cond$selection[k], method = cond$method[k],
    delta_auc = d_auc, best_w = best$w, ens_auc = best$auc,
    tcr_auc = tcr_auc, features = feats_used
  )
}

cat("\n=========================================================\n")
cat("Δ-ENSEMBLE FIX ATTRIBUTION (n =", n_samples, "paired patients)\n")
cat("=========================================================\n")
# Pull OOF prediction diagnostics for each condition to detect base-rate leak
diag_rows <- lapply(seq_len(nrow(cond)), function(k) {
  out <- run_lopo(df, candidate, y, cond$selection[k], cond$method[k])
  pv <- out$oof[!is.na(out$oof)]
  data.frame(
    selection  = cond$selection[k],
    method     = cond$method[k],
    n_valid    = length(pv),
    pred_range = if (length(pv) > 1) diff(range(pv)) else NA_real_,
    pred_sd    = if (length(pv) > 1) sd(pv)         else NA_real_,
    pred_median = if (length(pv) > 0) median(pv)    else NA_real_
  )
})
diag_df <- do.call(rbind, diag_rows)
summary_df <- do.call(rbind, lapply(results, as.data.frame))
combined <- merge(summary_df[, c("selection","method","delta_auc","best_w","ens_auc","tcr_auc")],
                  diag_df, by = c("selection","method"))
cat(sprintf("Baseline event rate (mean y) = %.3f — predictions clustered near this = base-rate leak\n",
            mean(y)))
print(combined, row.names = FALSE, digits = 3)

# ---------------- diagnostics for the in_fold | glmnet condition ------------
cat("\n--- diagnostics for in-fold + glmnet (the prototype) ---\n")
proto <- results[[which(cond$selection == "in_fold" & cond$method == "glmnet")]]
proto_run <- run_lopo(df, candidate, y, "in_fold", "glmnet")

# (a) feature-selection stability across the 47 LOPO folds
feat_freq <- sort(table(unlist(proto_run$feat_log)), decreasing = TRUE)
cat("[diag] feature frequency across folds (out of", n_samples, "folds):\n")
print(feat_freq)

# (b) prediction-value diversity (collapse to base rates = bad sign)
pv <- proto_run$oof
cat(sprintf("[diag] unique OOF predictions: %d / %d  (sd = %.3f)\n",
            length(unique(round(pv, 4))), length(pv), sd(pv, na.rm = TRUE)))
cat(sprintf("[diag] OOF pred quantiles: %s\n",
            paste(round(quantile(pv, probs = c(0, .25, .5, .75, 1), na.rm = TRUE), 3),
                  collapse = " / ")))

# (c) robustness: rerun with lambda.1se (more conservative)
cat("\n--- robustness: in-fold + glmnet with lambda.1se ---\n")
options(proto.use_lambda_1se = TRUE)
proto_1se <- run_lopo(df, candidate, y, "in_fold", "glmnet")
d_auc_1se <- safe_auc(y, proto_1se$oof)
ens_1se   <- best_ensemble(y, df$tcr_pred, proto_1se$oof)
best_1se  <- ens_1se[which.max(ens_1se$auc), ]
cat(sprintf("  Δ-only AUC: %.3f  (vs lambda.min: %.3f)\n",
            d_auc_1se, proto$delta_auc))
cat(sprintf("  best ensemble: w_tcr=%.1f, AUC=%.3f\n", best_1se$w, best_1se$auc))
options(proto.use_lambda_1se = NULL)
