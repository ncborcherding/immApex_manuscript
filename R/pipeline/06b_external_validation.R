# ==============================================================================
# 06b: EXTERNAL VALIDATION OF THE PRIMARY-COHORT NETWORK MODEL
# ==============================================================================
#
# Two arms, reported together:
#   (1) transfer  -- apply the locked primary-cohort elastic net unchanged
#   (2) refit     -- re-derive the model de novo inside the external cohort
#
# DIRECTION CONVENTION (important)
# -------------------------------
# Every AUC here is reported with pROC `direction = "<"`, i.e. higher predicted
# probability = NonStable, which is the orientation a binomial fit with
# y = 1 = NonStable is supposed to produce. pROC's `direction = "auto"` instead
# picks whichever orientation yields AUC >= 0.5, which silently converts an
# anti-predictive model into an apparently excellent one. Both values are
# recorded so the discrepancy is visible rather than absorbed.
#
# Depends on: R/core/utils.R, R/pipeline/04b_unify_external.R, glmnet, pROC
# ==============================================================================


#' AUC reported in both orientations, with the discrepancy made explicit
#'
#' @param y Integer 0/1 outcome, 1 = event (NonStable)
#' @param p Predicted probabilities
#' @return list with auc_natural, auc_reversed, auc_auto, auto_direction, ci
#' @export
auc_both_directions <- function(y, p) {
  ok <- !is.na(p) & !is.na(y)
  y <- y[ok]; p <- p[ok]
  if (length(unique(y)) < 2) {
    return(list(n = length(y), auc_natural = NA_real_, auc_reversed = NA_real_,
                auc_auto = NA_real_, auto_direction = NA_character_,
                ci_low = NA_real_, ci_high = NA_real_,
                anti_predictive = NA))
  }
  r_nat  <- pROC::roc(y, p, quiet = TRUE, direction = "<")
  r_auto <- pROC::roc(y, p, quiet = TRUE)
  ci     <- tryCatch(pROC::ci.auc(r_nat), error = function(e) c(NA, NA, NA))
  a_nat  <- as.numeric(pROC::auc(r_nat))
  list(
    n              = length(y),
    n_events       = sum(y),
    auc_natural    = a_nat,
    auc_reversed   = 1 - a_nat,
    auc_auto       = as.numeric(pROC::auc(r_auto)),
    auto_direction = r_auto$direction,
    ci_low         = ci[1],
    ci_high        = ci[3],
    anti_predictive = a_nat < 0.5
  )
}


#' Cox calibration (intercept and slope) on the logit scale
#' @export
cox_calibration <- function(y, p, eps = 1e-6) {
  ok <- !is.na(p) & !is.na(y)
  lg <- qlogis(pmin(pmax(p[ok], eps), 1 - eps))
  fit <- tryCatch(glm(y[ok] ~ lg, family = binomial()), error = function(e) NULL)
  if (is.null(fit)) return(list(intercept = NA_real_, slope = NA_real_, brier = NA_real_))
  pbar <- mean(y[ok])
  list(
    intercept       = unname(coef(fit)[1]),
    slope           = unname(coef(fit)[2]),
    brier           = mean((p[ok] - y[ok])^2),
    brier_noinfo    = pbar * (1 - pbar),
    brier_skill     = 1 - mean((p[ok] - y[ok])^2) / (pbar * (1 - pbar))
  )
}


#' Load the locked primary-cohort elastic net and its feature order
#' @export
load_locked_model <- function(
    model_path    = NULL,
    results_path  = NULL,
    source        = c("as_published", "current")) {

  # Which model is being transferred matters and must be stated, not inferred.
  #
  # "as_published" (default) reads the frozen 2026-03-03 snapshot. That is the model
  # the manuscript reported, so it is the one an external-validation claim is about.
  # It is also the contaminated one: its CV AUC of 0.808 was the mirror image of a
  # 0.192 produced by the leave-one-out base-rate leak. Transferring it is still the
  # right test of the published claim.
  #
  # "current" reads whatever the live pipeline last wrote, which after the 2026-11-16
  # fixes is the corrected model. Use it to ask a different question: does the
  # CORRECTED model transfer.
  source <- match.arg(source)
  snap <- "output/Summaries/PredictiveModels_AS_PUBLISHED_2026-03-03"
  live <- "output/Summaries/PredictiveModels"
  base <- if (source == "as_published" && dir.exists(snap)) snap else live

  if (source == "as_published" && !dir.exists(snap)) {
    log_warning(sprintf("  As-published snapshot not found at %s; falling back to the live model, which may have been regenerated.", snap))
  }
  if (is.null(model_path))   model_path   <- file.path(base, "elastic_net_model.rds")
  if (is.null(results_path)) results_path <- file.path(base, "prediction_results.rds")
  log_message(sprintf("  Locked model source: %s (%s)", source, base))
  if (!file.exists(model_path))   stop(sprintf("Locked model not found: %s", model_path))
  if (!file.exists(results_path)) stop(sprintf("Prediction results not found: %s", results_path))

  fit <- readRDS(model_path)
  res <- readRDS(results_path)

  features <- res$features
  if (is.null(features)) features <- res$model$features
  if (is.null(features)) stop("Could not recover feature names from prediction_results.rds")

  # Training medians for imputation must come from the TRAINING cohort, not the
  # external one, or the imputation itself leaks external-cohort information.
  fm <- res$model$feature_matrix
  train_medians <- if (!is.null(fm)) {
    apply(as.matrix(fm), 2, median, na.rm = TRUE)
  } else {
    stats::setNames(rep(NA_real_, length(features)), features)
  }

  coefs <- as.matrix(coef(fit, s = "lambda.min"))[, 1]

  list(fit = fit, features = features, coefs = coefs,
       train_medians = train_medians, threshold = res$optimal_threshold)
}


#' Build the external D0 analysis frame
#'
#' Filters to the baseline stratum BEFORE de-duplicating patients. Filtering
#' after would be wrong: AR patients carry at-rejection and follow-up draws
#' under the same sample_id, and distinct() would keep whichever sorts first.
#'
#' @export
build_external_d0_frame <- function(ext_df, min_nodes = NULL) {
  df <- ext_df[!is.na(ext_df$timepoint) & ext_df$timepoint == 0, , drop = FALSE]

  if ("prep" %in% names(df)) {
    n_before <- nrow(df)
    df <- df[df$prep == "standard", , drop = FALSE]
    if (nrow(df) < n_before) {
      log_message(sprintf("  Dropped %d non-standard-prep baseline samples", n_before - nrow(df)))
    }
  }
  df <- dplyr::distinct(df, sample_id, .keep_all = TRUE)

  if (!is.null(min_nodes)) {
    n_before <- nrow(df)
    df <- df[df$n_nodes >= min_nodes, , drop = FALSE]
    log_message(sprintf("  Size floor n_nodes >= %s: %d -> %d samples",
                        format(min_nodes), n_before, nrow(df)))
  }
  df
}


#' Arm 1: apply the locked primary-cohort model to the external cohort
#' @export
run_external_transfer <- function(cfg, out_dir,
                                  reference_unified = "output/Summaries/unified_graph_metrics.rds",
                                  reference_gam_k = 10,
                                  size_floors = c(0, 1000, 5000, 7660),
                                  model_source = "as_published") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  locked <- load_locked_model(source = model_source)
  base_metrics <- sub("_resid$", "", locked$features)
  log_message(sprintf("  Locked model features: %s", paste(locked$features, collapse = ", ")))
  log_message(sprintf("  Locked coefficients: %s",
                      paste(sprintf("%s=%.5g", names(locked$coefs), locked$coefs), collapse = ", ")))
  log_message(sprintf("  Locked threshold: %.4f", locked$threshold))

  # ---- reference size correction, reconstructed and verified ---------------
  ref <- readRDS(reference_unified)
  models <- fit_size_correction(ref, metrics = base_metrics, gam_k = reference_gam_k)
  ver <- verify_size_correction(models, ref)
  utils::write.csv(ver, file.path(out_dir, "size_correction_reconstruction_check.csv"),
                   row.names = FALSE)
  if (!all(ver$passed, na.rm = TRUE)) {
    stop("Size-correction reconstruction failed to reproduce the reference cohort's stored residuals. ",
         "The transfer is not auditable; investigate before proceeding. ",
         "See size_correction_reconstruction_check.csv")
  }

  # ---- external frame ------------------------------------------------------
  ext_path <- file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds")
  if (!file.exists(ext_path)) stop(sprintf("External unified df not found: %s. Run the unify stage.", ext_path))
  ext <- readRDS(ext_path)

  results <- list()
  for (floor_n in size_floors) {
    d <- build_external_d0_frame(ext, min_nodes = if (floor_n > 0) floor_n else NULL)
    if (nrow(d) < 20) { log_warning(sprintf("  Floor %d leaves too few samples", floor_n)); next }

    d <- apply_size_correction(models, d)
    y <- as.integer(d$outcome == "NonStable")

    X <- as.matrix(d[, locked$features, drop = FALSE])
    for (j in colnames(X)) {
      miss <- is.na(X[, j])
      if (any(miss)) X[miss, j] <- locked$train_medians[[j]]
    }
    p <- as.numeric(predict(locked$fit, newx = X, s = "lambda.min", type = "response"))

    a   <- auc_both_directions(y, p)
    cal <- cox_calibration(y, p)
    cm  <- table(factor(as.integer(p >= locked$threshold), levels = c(0, 1)),
                 factor(y, levels = c(0, 1)))
    sens <- if (sum(cm[, 2]) > 0) cm[2, 2] / sum(cm[, 2]) else NA_real_
    spec <- if (sum(cm[, 1]) > 0) cm[1, 1] / sum(cm[, 1]) else NA_real_

    results[[as.character(floor_n)]] <- data.frame(
      size_floor = floor_n, n = a$n, n_events = a$n_events,
      auc_natural = a$auc_natural, ci_low = a$ci_low, ci_high = a$ci_high,
      auc_reversed = a$auc_reversed, auc_auto = a$auc_auto,
      auto_direction = a$auto_direction, anti_predictive = a$anti_predictive,
      cal_intercept = cal$intercept, cal_slope = cal$slope,
      brier = cal$brier, brier_skill = cal$brier_skill,
      sens_at_locked_thr = sens, spec_at_locked_thr = spec,
      pred_min = min(p, na.rm = TRUE), pred_max = max(p, na.rm = TRUE)
    )
    log_message(sprintf("  floor=%-5s n=%-3d AUC(nat)=%.4f [%.3f-%.3f]  auto=%.4f (dir %s)",
                        floor_n, a$n, a$auc_natural, a$ci_low, a$ci_high,
                        a$auc_auto, a$auto_direction))
  }
  tbl <- do.call(rbind, results)
  utils::write.csv(tbl, file.path(out_dir, "transfer_auc_by_size_floor.csv"), row.names = FALSE)

  # ---- the mandatory floor: what does size alone achieve? -----------------
  d <- apply_size_correction(models, build_external_d0_frame(ext))
  y <- as.integer(d$outcome == "NonStable")
  floor_rows <- list()
  for (v in c("log_n_nodes", "n_nodes", base_metrics, locked$features)) {
    if (!v %in% names(d)) next
    a <- auc_both_directions(y, d[[v]])
    floor_rows[[v]] <- data.frame(predictor = v, n = a$n,
                                  auc_natural = a$auc_natural,
                                  auc_reversed = a$auc_reversed,
                                  auto_direction = a$auto_direction)
  }
  fl <- do.call(rbind, floor_rows)
  utils::write.csv(fl, file.path(out_dir, "univariate_floor_auc.csv"), row.names = FALSE)
  log_message("  Univariate floor (size alone and each raw metric):")
  print(fl)

  invisible(list(transfer = tbl, floor = fl, reconstruction = ver))
}


#' Arm 2: re-derive the model de novo inside the external cohort
#'
#' Reports leave-one-patient-out AND repeated stratified K-fold. LOOCV at small
#' n with weak signal can produce systematically anti-correlated held-out
#' predictions, so K-fold is the reference estimator and both are shown.
#'
#' @export
run_external_refit <- function(cfg, out_dir, min_nodes = 7660,
                               max_features_list = c(4, 18),
                               k = 5, reps = 5) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ext <- readRDS(file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds"))
  d <- build_external_d0_frame(ext, min_nodes = min_nodes)
  y <- as.integer(d$outcome == "NonStable")
  log_message(sprintf("  Refit frame: n=%d (%d events), size floor %d", nrow(d), sum(y), min_nodes))

  cand <- grep("_resid$", names(d), value = TRUE)
  cand <- cand[sapply(cand, function(f) mean(is.na(d[[f]])) <= 0.30 && var(d[[f]], na.rm = TRUE) > 1e-10)]
  log_message(sprintf("  Candidate features available in external cohort: %d", length(cand)))
  writeLines(cand, file.path(out_dir, "external_candidate_features.txt"))

  sel <- function(tr_df, yy, maxf) {
    av <- cand[sapply(cand, function(f) mean(is.na(tr_df[[f]])) <= 0.30 &&
                        var(tr_df[[f]], na.rm = TRUE) > 1e-10)]
    if (length(av) > maxf) {
      pv <- sapply(av, function(f) tryCatch(wilcox.test(tr_df[[f]] ~ factor(yy))$p.value,
                                            error = function(e) 1))
      av <- av[order(pv)][1:maxf]
    }
    av
  }
  fitp <- function(tr, te, yy, maxf, seed) {
    fs <- sel(d[tr, , drop = FALSE], yy[tr], maxf)
    if (length(fs) < 2) return(list(p = rep(NA_real_, length(te)), fs = fs))
    Xtr <- as.matrix(d[tr, fs, drop = FALSE]); Xte <- as.matrix(d[te, fs, drop = FALSE])
    mm <- apply(Xtr, 2, median, na.rm = TRUE)
    for (j in seq_len(ncol(Xtr))) { Xtr[is.na(Xtr[, j]), j] <- mm[j]; Xte[is.na(Xte[, j]), j] <- mm[j] }
    set.seed(seed)
    f <- tryCatch(glmnet::cv.glmnet(Xtr, yy[tr], family = "binomial", alpha = 0.5,
                                    nfolds = min(5, length(tr) - 1)), error = function(e) NULL)
    if (is.null(f)) return(list(p = rep(NA_real_, length(te)), fs = fs))
    list(p = as.numeric(predict(f, newx = Xte, s = "lambda.min", type = "response")),
         fs = fs, coefs = as.matrix(coef(f, s = "lambda.min"))[, 1])
  }

  rows <- list(); n <- nrow(d)
  for (maxf in max_features_list) {
    # LOOCV
    p <- rep(NA_real_, n); fsel <- list(); cf <- list()
    for (i in seq_len(n)) {
      r <- fitp(setdiff(seq_len(n), i), i, y, maxf, 42 + i)
      p[i] <- r$p; fsel[[i]] <- r$fs; cf[[i]] <- r$coefs
    }
    a <- auc_both_directions(y, p)
    rows[[paste0("loocv_", maxf)]] <- data.frame(
      scheme = "LOOCV", max_features = maxf, n = a$n, n_events = a$n_events,
      auc_natural = a$auc_natural, ci_low = a$ci_low, ci_high = a$ci_high,
      auc_auto = a$auc_auto, auto_direction = a$auto_direction,
      anti_predictive = a$anti_predictive, sd_across_reps = NA_real_)
    log_message(sprintf("  LOOCV  maxf=%-3d AUC(nat)=%.4f  auto=%.4f (dir %s)",
                        maxf, a$auc_natural, a$auc_auto, a$auto_direction))

    ft <- sort(table(unlist(fsel)), decreasing = TRUE)
    utils::write.csv(data.frame(feature = names(ft), n_folds = as.integer(ft),
                                pct = round(100 * as.integer(ft) / n, 1)),
                     file.path(out_dir, sprintf("refit_feature_frequency_maxf%d.csv", maxf)),
                     row.names = FALSE)
    cm <- do.call(rbind, lapply(cf, function(z) if (is.null(z)) NULL else
      data.frame(feature = names(z), coef = as.numeric(z))))
    if (!is.null(cm)) {
      agg <- aggregate(coef ~ feature, cm, function(z)
        c(median = median(z), pct_neg = mean(z < 0), n = length(z)))
      out <- data.frame(feature = agg$feature,
                        median_coef = agg$coef[, "median"],
                        pct_negative = agg$coef[, "pct_neg"],
                        n_folds = agg$coef[, "n"])
      utils::write.csv(out, file.path(out_dir, sprintf("refit_coefficients_maxf%d.csv", maxf)),
                       row.names = FALSE)
    }

    # Repeated stratified K-fold
    aucs <- numeric(reps)
    for (r in seq_len(reps)) {
      set.seed(1000 * r)
      fold <- integer(n)
      for (cl in c(0, 1)) { idx <- which(y == cl); fold[idx] <- sample(rep(1:k, length.out = length(idx))) }
      pk <- rep(NA_real_, n)
      for (kk in 1:k) pk[fold == kk] <- fitp(which(fold != kk), which(fold == kk), y, maxf, 2000 + 100 * r + kk)$p
      aucs[r] <- auc_both_directions(y, pk)$auc_natural
    }
    rows[[paste0("kfold_", maxf)]] <- data.frame(
      scheme = sprintf("repeated stratified %dx%d-fold", reps, k),
      max_features = maxf, n = n, n_events = sum(y),
      auc_natural = mean(aucs), ci_low = NA_real_, ci_high = NA_real_,
      auc_auto = NA_real_, auto_direction = NA_character_,
      anti_predictive = mean(aucs) < 0.5, sd_across_reps = sd(aucs))
    log_message(sprintf("  %dx%d-fold maxf=%-3d AUC(nat)=%.4f  sd=%.4f",
                        reps, k, maxf, mean(aucs), sd(aucs)))
  }
  tbl <- do.call(rbind, rows)
  utils::write.csv(tbl, file.path(out_dir, "refit_performance.csv"), row.names = FALSE)
  invisible(tbl)
}
