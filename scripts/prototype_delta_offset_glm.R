#!/usr/bin/env Rscript
# Prototype: offset-glm ensemble where TCR's contribution is fixed at 1.0
# and only the Δ adjustment is learned.
#
#   logit(P(y=1)) = logit(p_TCR) + β₀ + β_Δ · Δ
#
# Two flavors:
#   A. Raw features  — Δ = top-K residualized delta features (in-fold ranking)
#   B. PCA features  — Δ = first 1–2 PCs of the full residualized delta matrix
#                      (PCA fit inside each outer LOPO fold)
#
# Plus a likelihood-ratio test on the full 47-patient cohort (no CV) that
# asks: "do the Δ features add anything to the TCR prediction?"
#
# Run:  Rscript scripts/prototype_delta_offset_glm.R

suppressPackageStartupMessages({
  library(dplyr); library(pROC); library(tibble)
})

set.seed(42)

# -----------------------------------------------------------------------------
# Load data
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

cat(sprintf("n = %d  candidate Δ features = %d  Stable=%d  NonStable=%d\n",
            n, length(candidate), sum(y == 0), sum(y == 1)))

# -----------------------------------------------------------------------------
# Shared helpers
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
clip       <- function(p, eps = 0.01) pmin(pmax(p, eps), 1 - eps)
logit      <- function(p) qlogis(clip(p))
safe_auc <- function(y_in, p_in) {
  ok <- !is.na(p_in)
  if (sum(ok) < 5 || length(unique(y_in[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(y_in[ok], p_in[ok], quiet = TRUE)))
}

# Median-impute using training-set medians, applied to either train or test
median_impute_train <- function(X_train) {
  meds <- apply(X_train, 2, median, na.rm = TRUE)
  for (j in seq_len(ncol(X_train))) {
    na_idx <- is.na(X_train[, j])
    if (any(na_idx)) X_train[na_idx, j] <- meds[j]
  }
  list(X = X_train, meds = meds)
}
median_impute_apply <- function(X_test, meds) {
  for (j in seq_len(ncol(X_test))) {
    na_idx <- is.na(X_test[, j])
    if (any(na_idx)) X_test[na_idx, j] <- meds[j]
  }
  X_test
}

# Generic offset-glm fit + predict.  Δ is whatever matrix you pass in.
fit_offset_predict <- function(X_train, tcr_train, y_train, X_test, tcr_test) {
  fit_df <- data.frame(y = y_train, X_train, tcr_l = tcr_train)
  fit <- tryCatch(suppressWarnings(
    glm(y ~ . - tcr_l + offset(tcr_l), data = fit_df, family = binomial)
  ), error = function(e) NULL)
  if (is.null(fit) || !fit$converged) return(list(pred = NA_real_, coef = NULL))
  coefs <- coef(fit)[-1]                # drop intercept
  if (all(is.na(coefs)) || all(abs(coefs) < 1e-6, na.rm = TRUE))
    return(list(pred = NA_real_, coef = coef(fit)))
  newdat <- data.frame(X_test, tcr_l = tcr_test)
  list(pred = as.numeric(predict(fit, newdata = newdat, type = "response")),
       coef = coef(fit))
}

# Δ-only glm (no offset), for the reference Δ-only OOF AUC
fit_delta_only_predict <- function(X_train, y_train, X_test) {
  fit_df <- data.frame(y = y_train, X_train)
  fit <- tryCatch(
    suppressWarnings(glm(y ~ ., data = fit_df, family = binomial)),
    error = function(e) NULL
  )
  if (is.null(fit) || !fit$converged) return(NA_real_)
  coefs <- coef(fit)[-1]
  if (all(is.na(coefs)) || all(abs(coefs) < 1e-6, na.rm = TRUE)) return(NA_real_)
  as.numeric(predict(fit, newdata = data.frame(X_test), type = "response"))
}

# -----------------------------------------------------------------------------
# Outer LOPO for each condition
# -----------------------------------------------------------------------------
run_outer_lopo <- function(mode = c("raw", "pca1", "pca2")) {
  mode <- match.arg(mode)
  ens   <- rep(NA_real_, n)
  d_only<- rep(NA_real_, n)
  coef_list <- vector("list", n)

  for (i in seq_len(n)) {
    train <- setdiff(seq_len(n), i)
    y_tr  <- y[train]
    if (length(unique(y_tr)) < 2) next

    tcr_tr <- logit(df$tcr_pred[train])
    tcr_te <- logit(df$tcr_pred[i])

    if (mode == "raw") {
      # In-fold top-K by composite univariate score
      K   <- epv_cap(min(sum(y_tr == 0), sum(y_tr == 1)))
      sel <- pick_top_k(score_features(df[train, ], candidate, y_tr), K)
      Xtr_raw <- as.matrix(df[train, sel, drop = FALSE])
      Xte_raw <- as.matrix(df[i,     sel, drop = FALSE])
      imp <- median_impute_train(Xtr_raw)
      X_train <- imp$X
      X_test  <- median_impute_apply(Xte_raw, imp$meds)
    } else {
      # PCA on ALL candidate features, fit on training only
      Xtr_raw <- as.matrix(df[train, candidate, drop = FALSE])
      Xte_raw <- as.matrix(df[i,     candidate, drop = FALSE])
      imp <- median_impute_train(Xtr_raw)
      Xtr_full <- imp$X
      Xte_full <- median_impute_apply(Xte_raw, imp$meds)

      pca <- prcomp(Xtr_full, center = TRUE, scale. = TRUE)
      n_pcs <- if (mode == "pca1") 1 else 2
      X_train <- predict(pca, Xtr_full)[, seq_len(n_pcs), drop = FALSE]
      X_test  <- predict(pca, Xte_full)[, seq_len(n_pcs), drop = FALSE]
      colnames(X_train) <- paste0("PC", seq_len(n_pcs))
      colnames(X_test)  <- paste0("PC", seq_len(n_pcs))
    }

    # Offset-glm ensemble prediction
    out <- fit_offset_predict(X_train, tcr_tr, y_tr, X_test, tcr_te)
    if (!is.na(out$pred)) {
      ens[i] <- out$pred
      coef_list[[i]] <- out$coef
    } else {
      ens[i] <- df$tcr_pred[i]    # fall back to TCR on guard fail
    }

    # Δ-only reference (no offset)
    d_only[i] <- fit_delta_only_predict(X_train, y_tr, X_test)
  }
  list(ens = ens, d_only = d_only, coef_list = coef_list)
}

# -----------------------------------------------------------------------------
# Full-cohort likelihood-ratio test  (no CV — global incremental-value test)
# -----------------------------------------------------------------------------
lrt_full_cohort <- function(mode = c("raw", "pca1", "pca2")) {
  mode <- match.arg(mode)
  tcr_l <- logit(df$tcr_pred)

  if (mode == "raw") {
    K   <- epv_cap(min(sum(y == 0), sum(y == 1)))
    sel <- pick_top_k(score_features(df, candidate, y), K)
    X   <- as.matrix(df[, sel, drop = FALSE])
    imp <- median_impute_train(X); X <- imp$X
    var_names <- sel
  } else {
    X_full <- as.matrix(df[, candidate, drop = FALSE])
    imp <- median_impute_train(X_full); X_full <- imp$X
    pca <- prcomp(X_full, center = TRUE, scale. = TRUE)
    n_pcs <- if (mode == "pca1") 1 else 2
    X <- pca$x[, seq_len(n_pcs), drop = FALSE]
    colnames(X) <- paste0("PC", seq_len(n_pcs))
    var_names <- colnames(X)
  }

  d0 <- data.frame(y = y, tcr_l = tcr_l)
  d1 <- data.frame(y = y, X, tcr_l = tcr_l)
  m0 <- glm(y ~ 1 + offset(tcr_l), data = d0, family = binomial)
  m1 <- glm(y ~ . - tcr_l + offset(tcr_l), data = d1, family = binomial)
  an <- anova(m0, m1, test = "Chisq")
  list(p = an$`Pr(>Chi)`[2], df = an$Df[2],
       coefs = coef(m1), features = var_names,
       null_dev = m0$deviance, full_dev = m1$deviance)
}

# -----------------------------------------------------------------------------
# Run everything
# -----------------------------------------------------------------------------
tcr_auc <- safe_auc(y, df$tcr_pred)
cat(sprintf("\nTCR-only AUC = %.3f  (the bar to clear)\n", tcr_auc))

modes <- c("raw", "pca1", "pca2")
results <- list()
for (m in modes) {
  cat(sprintf("\n----- mode: %s -----\n", m))
  cv  <- run_outer_lopo(m)
  lrt <- lrt_full_cohort(m)

  ens_auc <- safe_auc(y, cv$ens)
  d_auc   <- safe_auc(y, cv$d_only)
  ens_pv  <- cv$ens[!is.na(cv$ens)]
  ens_range <- diff(range(ens_pv))
  ens_sd  <- sd(ens_pv)

  # Median coefficients across folds — features can differ per fold under
  # in-fold selection, so use bind_rows (fills missing cols with NA)
  cf_mat <- dplyr::bind_rows(lapply(cv$coef_list, function(z) {
    if (is.null(z)) NULL else as.data.frame(t(z))
  }))

  cat(sprintf("  Δ-only AUC (no offset)        : %.3f\n", d_auc))
  cat(sprintf("  Ensemble AUC (TCR offset + Δ) : %.3f\n", ens_auc))
  cat(sprintf("  Ensemble pred range/sd        : %.3f / %.3f\n", ens_range, ens_sd))
  cat(sprintf("  Full-cohort LRT p-value       : %.4f  (df = %d, Δdev = %.2f)\n",
              lrt$p, lrt$df, lrt$null_dev - lrt$full_dev))

  if (!is.null(cf_mat) && nrow(cf_mat) > 0) {
    cat("  Per-fold offset-glm coefs (median [IQR]):\n")
    for (nm in names(cf_mat)) {
      v <- cf_mat[[nm]]
      cat(sprintf("    %-18s %+0.3f  [%+0.3f, %+0.3f]\n",
                  nm, median(v, na.rm = TRUE),
                  quantile(v, 0.25, na.rm = TRUE),
                  quantile(v, 0.75, na.rm = TRUE)))
    }
  }
  cat("  Full-cohort coefs:\n")
  for (nm in names(lrt$coefs)) {
    cat(sprintf("    %-18s %+0.3f\n", nm, lrt$coefs[nm]))
  }
  results[[m]] <- list(ens_auc = ens_auc, d_auc = d_auc, lrt_p = lrt$p,
                       ens_range = ens_range)
}

cat("\n=========================================================\n")
cat("Δ-ENSEMBLE OFFSET-GLM SUMMARY\n")
cat("=========================================================\n")
summary_df <- data.frame(
  method   = c("Raw top-K","PCA k=1","PCA k=2"),
  d_auc    = sapply(results, `[[`, "d_auc"),
  ens_auc  = sapply(results, `[[`, "ens_auc"),
  lrt_p    = sapply(results, `[[`, "lrt_p"),
  ens_range= sapply(results, `[[`, "ens_range")
)
print(summary_df, row.names = FALSE, digits = 3)
cat(sprintf("\nReference: TCR-only AUC = %.3f\n", tcr_auc))
cat("Reference: Current pipeline (leaky w grid)   Ens AUC = 0.837\n")
cat("Reference: Nested linear grid               Ens AUC = 0.642\n")
cat("Reference: Logit-stack meta-glm             Ens AUC = 0.791\n")
