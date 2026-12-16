#!/usr/bin/env Rscript
# HLA ensemble: run every method we tried on the Δ side, side-by-side.
#
# Methods evaluated (all share the same nested-LOPO scaffolding where it matters):
#   1. TCR-only                          (the baseline to beat)
#   2. Linear w-grid, leaky               (mirrors current pipeline; reference only)
#   3. Linear w-grid, nested              (proper LOPO; weight picked in inner fold)
#   4. Logit-stack meta-glm (nested)      (3-param logistic on logit-scale sub-preds)
#   5. Offset-glm + raw top-K features    (Fix #1 in-fold sel, glm, TCR offset)
#   6. Offset-glm + PCA k=1               (PC1 of full HLA matrix)
#   7. Offset-glm + PCA k=2               (PC1 + PC2)
#   8. glmnet ridge sub-model             (sanity check for base-rate leak on HLA)
#
# All methods use the same HLA-matched 37-patient cohort and the same TCR
# LOPO predictions the HLA pipeline produces.  HLA sub-models use the same
# top-K univariate feature ranking with EPV-based K cap (K=2).
#
# Run:  Rscript scripts/prototype_hla_all_methods.R

suppressPackageStartupMessages({
  library(dplyr); library(pROC); library(tibble); library(glmnet)
})
set.seed(42)

# -----------------------------------------------------------------------------
# Load HLA-matched cohort
# -----------------------------------------------------------------------------
res <- readRDS("output/Summaries/complete_analysis_results.rds")
cm  <- res$hla$combined_model
hp  <- res$hla$hla_processed

available_hla_features <- cm$all_hla_features
# TCR LOPO predictions on the matched 37-patient cohort (already OOF)
tcr_df <- cm$tcr_matched_predictions %>%
  transmute(sample_id, outcome, tcr_pred = .pred_NonStable)
hla_df <- hp %>% select(sample_id, all_of(available_hla_features))

df <- tcr_df %>% inner_join(hla_df, by = "sample_id") %>%
  filter(!is.na(tcr_pred))

n <- nrow(df)
y <- as.integer(df$outcome == "NonStable")
candidate <- intersect(available_hla_features, names(df))
candidate <- candidate[sapply(candidate, function(f) sum(!is.na(df[[f]])) > 0)]

cat(sprintf("n = %d HLA-matched patients; %d candidate HLA features; %d/%d Stable/NonStable\n",
            n, length(candidate), sum(y == 0), sum(y == 1)))

# -----------------------------------------------------------------------------
# Shared helpers (identical to the Δ prototypes)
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
  names(out) <- feats; out
}
pick_top_k <- function(s, k) names(sort(s, decreasing = TRUE))[seq_len(k)]
epv_cap    <- function(events) min(max(1, floor(events / 5)), 2)
clip       <- function(p, eps = 0.01) pmin(pmax(p, eps), 1 - eps)
logit      <- function(p) qlogis(clip(p))
safe_auc <- function(yy, pp) {
  ok <- !is.na(pp)
  if (sum(ok) < 5 || length(unique(yy[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(yy[ok], pp[ok], quiet = TRUE)))
}
median_impute_train <- function(X) {
  m <- apply(X, 2, median, na.rm = TRUE)
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- m[j]
  list(X = X, m = m)
}
median_impute_apply <- function(X, m) {
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- m[j]
  X
}

# HLA-only sub-model: plain glm with intercept-only guard
fit_hla_glm <- function(X_train, y_train, X_test) {
  fit <- tryCatch(suppressWarnings(
    glm(y_train ~ ., data = data.frame(y_train, X_train), family = binomial)
  ), error = function(e) NULL)
  if (is.null(fit) || !fit$converged) return(NA_real_)
  coefs <- coef(fit)[-1]
  if (all(is.na(coefs)) || all(abs(coefs) < 1e-6, na.rm = TRUE)) return(NA_real_)
  as.numeric(predict(fit, newdata = data.frame(X_test), type = "response"))
}

# HLA-only sub-model: ridge via cv.glmnet (with the same guard that caught the
# base-rate leak on Δ — require non-trivial coefficient norm)
fit_hla_ridge <- function(X_train, y_train, X_test) {
  if (ncol(X_train) == 1) {
    X_train <- cbind(X_train, jitter = rnorm(nrow(X_train), sd = 1e-6))
    X_test  <- cbind(X_test,  jitter = 0)
  }
  cv <- tryCatch(suppressWarnings(cv.glmnet(
    X_train, y_train, family = "binomial", alpha = 0,
    nfolds = min(10, length(y_train)), standardize = TRUE)),
    error = function(e) NULL)
  if (is.null(cv)) return(NA_real_)
  lam <- cv$lambda.min
  cmat <- as.numeric(coef(cv, s = lam))
  if (!is.finite(sqrt(sum(cmat[-1]^2))) ||
      sqrt(sum(cmat[-1]^2)) < 1e-3) return(NA_real_)
  as.numeric(predict(cv, newx = X_test, s = lam, type = "response"))
}

# Offset-glm: TCR offset + Δ/HLA features
fit_offset <- function(X_train, tcr_l_tr, y_train, X_test, tcr_l_te) {
  fit <- tryCatch(suppressWarnings(
    glm(y_train ~ . - tcr_l + offset(tcr_l),
        data = data.frame(y_train, X_train, tcr_l = tcr_l_tr),
        family = binomial)
  ), error = function(e) NULL)
  if (is.null(fit) || !fit$converged) return(list(pred = NA_real_, coef = NULL))
  coefs <- coef(fit)[-1]
  if (all(is.na(coefs)) || all(abs(coefs) < 1e-6, na.rm = TRUE))
    return(list(pred = NA_real_, coef = coef(fit)))
  list(pred = as.numeric(predict(
         fit, newdata = data.frame(X_test, tcr_l = tcr_l_te), type = "response")),
       coef = coef(fit))
}

# -----------------------------------------------------------------------------
# Outer LOPO that produces, for each method, an OOF ensemble prediction vector.
# All inner work happens per outer fold; nothing leaks between folds.
# -----------------------------------------------------------------------------
ens_linleak <- ens_linnest <- ens_stack <- ens_off_raw <-
  ens_off_pc1 <- ens_off_pc2 <- ens_ridge_only <- rep(NA_real_, n)
hla_only_glm_oof <- hla_only_ridge_oof <-
  hla_pc1_only_oof <- hla_pc2_only_oof <- rep(NA_real_, n)

for (i in seq_len(n)) {
  tr <- setdiff(seq_len(n), i)
  y_tr <- y[tr]
  if (length(unique(y_tr)) < 2) next

  tcr_l_tr <- logit(df$tcr_pred[tr])
  tcr_l_te <- logit(df$tcr_pred[i])

  # In-fold top-K univariate selection (matches Δ-side recipe)
  K   <- epv_cap(min(sum(y_tr == 0), sum(y_tr == 1)))
  sel <- pick_top_k(score_features(df[tr, ], candidate, y_tr), K)

  Xtr_raw <- as.matrix(df[tr, sel, drop = FALSE])
  Xte_raw <- as.matrix(df[i,  sel, drop = FALSE])
  imp <- median_impute_train(Xtr_raw)
  X_train_raw <- imp$X
  X_test_raw  <- median_impute_apply(Xte_raw, imp$m)

  # Full HLA matrix for PCA
  Xtr_full_raw <- as.matrix(df[tr, candidate, drop = FALSE])
  Xte_full_raw <- as.matrix(df[i,  candidate, drop = FALSE])
  imp2 <- median_impute_train(Xtr_full_raw)
  X_train_full <- imp2$X
  X_test_full  <- median_impute_apply(Xte_full_raw, imp2$m)

  pca <- tryCatch(prcomp(X_train_full, center = TRUE, scale. = TRUE),
                  error = function(e) NULL)
  if (!is.null(pca)) {
    PC_tr <- predict(pca, X_train_full)
    PC_te <- predict(pca, X_test_full)
    Xtr_pc1 <- PC_tr[, 1, drop = FALSE]; colnames(Xtr_pc1) <- "PC1"
    Xte_pc1 <- PC_te[, 1, drop = FALSE]; colnames(Xte_pc1) <- "PC1"
    Xtr_pc2 <- PC_tr[, 1:2, drop = FALSE]; colnames(Xtr_pc2) <- c("PC1","PC2")
    Xte_pc2 <- PC_te[, 1:2, drop = FALSE]; colnames(Xte_pc2) <- c("PC1","PC2")
  } else {
    Xtr_pc1 <- Xte_pc1 <- Xtr_pc2 <- Xte_pc2 <- NULL
  }

  # ---- HLA-only OOFs (no offset) for reporting & for the stacker ----
  hla_only_glm_oof[i]   <- fit_hla_glm(X_train_raw,  y_tr, X_test_raw)
  hla_only_ridge_oof[i] <- fit_hla_ridge(X_train_raw, y_tr, X_test_raw)
  if (!is.null(Xtr_pc1)) hla_pc1_only_oof[i] <- fit_hla_glm(Xtr_pc1, y_tr, Xte_pc1)
  if (!is.null(Xtr_pc2)) hla_pc2_only_oof[i] <- fit_hla_glm(Xtr_pc2, y_tr, Xte_pc2)

  # ---- Method 5: offset-glm + raw top-K ----
  o_raw <- fit_offset(X_train_raw, tcr_l_tr, y_tr, X_test_raw, tcr_l_te)
  ens_off_raw[i] <- if (!is.na(o_raw$pred)) o_raw$pred else df$tcr_pred[i]

  # ---- Methods 6/7: offset-glm + PCA k=1 and k=2 ----
  if (!is.null(Xtr_pc1)) {
    o1 <- fit_offset(Xtr_pc1, tcr_l_tr, y_tr, Xte_pc1, tcr_l_te)
    ens_off_pc1[i] <- if (!is.na(o1$pred)) o1$pred else df$tcr_pred[i]
    o2 <- fit_offset(Xtr_pc2, tcr_l_tr, y_tr, Xte_pc2, tcr_l_te)
    ens_off_pc2[i] <- if (!is.na(o2$pred)) o2$pred else df$tcr_pred[i]
  } else {
    ens_off_pc1[i] <- df$tcr_pred[i]
    ens_off_pc2[i] <- df$tcr_pred[i]
  }

  # ---- Method 8: ridge-only-as-ensemble (sanity check; same guard as Δ) ----
  ens_ridge_only[i] <- if (!is.na(hla_only_ridge_oof[i])) hla_only_ridge_oof[i]
                       else df$tcr_pred[i]

  # ---- Methods 3 + 4 need inner LOPO for the 36 training patients' HLA OOFs ---
  hla_oof_inner <- rep(NA_real_, length(tr))
  for (j_idx in seq_along(tr)) {
    j <- tr[j_idx]
    inner <- setdiff(tr, j)
    if (length(unique(y[inner])) < 2) next
    X_inner_tr <- as.matrix(df[inner, sel, drop = FALSE])
    X_inner_te <- as.matrix(df[j,     sel, drop = FALSE])
    impj <- median_impute_train(X_inner_tr)
    hla_oof_inner[j_idx] <- fit_hla_glm(
      impj$X, y[inner], median_impute_apply(X_inner_te, impj$m))
  }

  # Method 3: nested linear w-grid
  if (any(!is.na(hla_oof_inner))) {
    grid <- seq(0, 1, by = 0.1)
    aucs <- sapply(grid, function(w) {
      e <- w * df$tcr_pred[tr] + (1 - w) * hla_oof_inner
      ok <- !is.na(e)
      if (sum(ok) < 5 || length(unique(y_tr[ok])) < 2) return(NA_real_)
      as.numeric(pROC::auc(pROC::roc(y_tr[ok], e[ok], quiet = TRUE)))
    })
    w_best <- grid[which.max(aucs)]
    if (!is.na(hla_only_glm_oof[i])) {
      ens_linnest[i] <- w_best * df$tcr_pred[i] + (1 - w_best) * hla_only_glm_oof[i]
    } else ens_linnest[i] <- df$tcr_pred[i]
  } else ens_linnest[i] <- df$tcr_pred[i]

  # Method 4: logit-stack meta-glm
  meta_train <- data.frame(
    y     = y_tr,
    tcr_l = logit(df$tcr_pred[tr]),
    hla_l = logit(hla_oof_inner))
  meta_train <- meta_train[!is.na(meta_train$hla_l), ]
  if (nrow(meta_train) >= 15 && length(unique(meta_train$y)) == 2 &&
      !is.na(hla_only_glm_oof[i])) {
    mfit <- tryCatch(suppressWarnings(
      glm(y ~ tcr_l + hla_l, data = meta_train, family = binomial)),
      error = function(e) NULL)
    if (!is.null(mfit) && mfit$converged) {
      ens_stack[i] <- as.numeric(predict(mfit, newdata = data.frame(
        tcr_l = logit(df$tcr_pred[i]), hla_l = logit(hla_only_glm_oof[i])),
        type = "response"))
    } else ens_stack[i] <- df$tcr_pred[i]
  } else ens_stack[i] <- df$tcr_pred[i]
}

# ---- Method 2: leaky linear w-grid on the OOF HLA-only predictions ----
# (mirrors the current HLA pipeline's behavior — w picked on the same data
# the ensemble is evaluated on)
grid <- seq(0, 1, by = 0.1)
aucs_leak <- sapply(grid, function(w) {
  e <- ifelse(!is.na(hla_only_glm_oof),
              w * df$tcr_pred + (1 - w) * hla_only_glm_oof,
              df$tcr_pred)
  safe_auc(y, e)
})
w_leak <- grid[which.max(aucs_leak)]
ens_linleak <- ifelse(!is.na(hla_only_glm_oof),
                       w_leak * df$tcr_pred + (1 - w_leak) * hla_only_glm_oof,
                       df$tcr_pred)

# -----------------------------------------------------------------------------
# Full-cohort LRT for the three offset-glm representations
# -----------------------------------------------------------------------------
lrt_off <- function(X) {
  tcr_l <- logit(df$tcr_pred)
  d0 <- data.frame(y, tcr_l)
  d1 <- data.frame(y, X, tcr_l)
  m0 <- glm(y ~ 1 + offset(tcr_l), data = d0, family = binomial)
  m1 <- glm(y ~ . - tcr_l + offset(tcr_l), data = d1, family = binomial)
  an <- anova(m0, m1, test = "Chisq")
  list(p = an$`Pr(>Chi)`[2], df = an$Df[2],
       deltadev = m0$deviance - m1$deviance, coef = coef(m1))
}

# Raw top-K on full cohort
K_full <- epv_cap(min(sum(y == 0), sum(y == 1)))
sel_full <- pick_top_k(score_features(df, candidate, y), K_full)
X_full_raw <- median_impute_train(as.matrix(df[, sel_full, drop = FALSE]))$X
lrt_raw <- lrt_off(X_full_raw)

# PCA on full cohort (k=1, k=2)
X_full_all <- median_impute_train(as.matrix(df[, candidate, drop = FALSE]))$X
pca_full <- prcomp(X_full_all, center = TRUE, scale. = TRUE)
X_pc1_full <- pca_full$x[, 1, drop = FALSE]; colnames(X_pc1_full) <- "PC1"
X_pc2_full <- pca_full$x[, 1:2, drop = FALSE]; colnames(X_pc2_full) <- c("PC1","PC2")
lrt_pc1 <- lrt_off(X_pc1_full)
lrt_pc2 <- lrt_off(X_pc2_full)

# -----------------------------------------------------------------------------
# Diagnostics + summary
# -----------------------------------------------------------------------------
pred_diag <- function(p) {
  pv <- p[!is.na(p)]
  if (length(pv) < 2) return(c(range = NA, sd = NA, median = NA))
  c(range = diff(range(pv)), sd = sd(pv), median = median(pv))
}

methods <- list(
  "TCR-only"                = df$tcr_pred,
  "Linear leaky (current)"  = ens_linleak,
  "Linear nested"           = ens_linnest,
  "Logit-stack meta-glm"    = ens_stack,
  "Offset-glm raw top-K"    = ens_off_raw,
  "Offset-glm PCA k=1"      = ens_off_pc1,
  "Offset-glm PCA k=2"      = ens_off_pc2,
  "Ridge-only (as ensemble)"= ens_ridge_only
)

cat("\n=========================================================\n")
cat("HLA ENSEMBLE COMPARISON ACROSS ALL TESTED METHODS\n")
cat("n =", n, "matched patients;",
    sum(y == 0), "Stable /", sum(y == 1), "NonStable\n")
cat("=========================================================\n")

base_rate <- mean(y)
cat(sprintf("Baseline event rate = %.3f  (predictions clustered here = base-rate leak)\n\n",
            base_rate))

tab <- do.call(rbind, lapply(seq_along(methods), function(k) {
  d <- pred_diag(methods[[k]])
  data.frame(method = names(methods)[k], auc = safe_auc(y, methods[[k]]),
             pred_range = unname(d["range"]), pred_sd = unname(d["sd"]),
             pred_median = unname(d["median"]))
}))
print(tab, row.names = FALSE, digits = 3)

cat("\n--- HLA-only OOF AUC by sub-model representation ---\n")
cat(sprintf("  raw top-K + glm  : %.3f  (range %.3f)\n",
            safe_auc(y, hla_only_glm_oof),
            pred_diag(hla_only_glm_oof)["range"]))
cat(sprintf("  raw top-K + ridge: %.3f  (range %.3f)  ← watch for base-rate leak\n",
            safe_auc(y, hla_only_ridge_oof),
            pred_diag(hla_only_ridge_oof)["range"]))
cat(sprintf("  PCA k=1   + glm  : %.3f  (range %.3f)\n",
            safe_auc(y, hla_pc1_only_oof),
            pred_diag(hla_pc1_only_oof)["range"]))
cat(sprintf("  PCA k=2   + glm  : %.3f  (range %.3f)\n",
            safe_auc(y, hla_pc2_only_oof),
            pred_diag(hla_pc2_only_oof)["range"]))

cat("\n--- Full-cohort LRT (incremental value of HLA given TCR offset) ---\n")
cat(sprintf("  raw top-K     : Δdev = %.2f  (df = %d)  p = %.4f\n",
            lrt_raw$deltadev, lrt_raw$df, lrt_raw$p))
cat(sprintf("  PCA k=1       : Δdev = %.2f  (df = %d)  p = %.4f\n",
            lrt_pc1$deltadev, lrt_pc1$df, lrt_pc1$p))
cat(sprintf("  PCA k=2       : Δdev = %.2f  (df = %d)  p = %.4f\n",
            lrt_pc2$deltadev, lrt_pc2$df, lrt_pc2$p))

cat("\n--- Full-cohort offset-glm coefs (for the winning representations) ---\n")
cat("Raw top-K offset-glm:\n")
for (nm in names(lrt_raw$coef)) cat(sprintf("  %-22s %+0.3f\n", nm, lrt_raw$coef[nm]))
cat("PCA k=1 offset-glm:\n")
for (nm in names(lrt_pc1$coef)) cat(sprintf("  %-22s %+0.3f\n", nm, lrt_pc1$coef[nm]))
cat("PCA k=2 offset-glm:\n")
for (nm in names(lrt_pc2$coef)) cat(sprintf("  %-22s %+0.3f\n", nm, lrt_pc2$coef[nm]))
