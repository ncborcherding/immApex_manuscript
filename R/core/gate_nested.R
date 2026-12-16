# =============================================================================
# R/core/gate_nested.R -- the nested cohort gate
#
# DELIBERATELY NOT IN R/core/utils.R.  That file holds cohort_gate() and
# gate_oof_auc(), the calibration instrument that four known verdicts depend on
# (T 0.8334 FAIL, V 0.9951 FAIL, J 0.7046 FAIL, K3 0.4973 PASS).  Refactoring
# gate_oof_auc() to take a list would change its seed path and break that
# calibration, so nested_oof_auc() is a copy with ONE line changed and
# everything else verbatim.  Sourced by the nested drivers only.
#
# WHY A NESTED GATE EXISTS AT ALL.  Family O's features cannot be computed once
# on all 205 rows: every feature is defined against a REFERENCE GRAPH built from
# training patients, so the feature matrix is a function of the fold.  A gate
# that featurised on all data and then cross-validated would let every test
# patient help build the reference it is scored against.
#
# THE ESTIMATOR IS BIASED DOWNWARD AND THAT RUNS THE DANGEROUS WAY.  164
# training rows instead of 205, and a noisier per-fold basis.  For a PREDICTIVE
# claim that is conservative.  For a CONTAMINATION GATE it is anti-conservative:
# it makes FAIL harder to reach, so a contaminated family can clear 0.70 purely
# because the estimator was weaker.  Hence `estimator` in the registry, the
# shrinkage-corrected second threshold, and G9's calibration brackets.
# =============================================================================

#' Per-rep AUC against a per-rep label
#' @keywords internal
auc_by_rep_y <- function(P, ylist) {
  vapply(seq_along(ylist), function(r) {
    p <- P[, r]; y <- ylist[[r]]; ok <- is.finite(p)
    if (sum(ok) < 10L || length(unique(y[ok])) < 2L) return(NA_real_)
    as.numeric(pROC::auc(pROC::roc(y[ok], p[ok], quiet = TRUE, direction = "<")))
  }, numeric(1))
}

#' Out-of-fold multivariate AUC on PER-FOLD feature matrices
#'
#' Line-for-line gate_oof_auc() with two changes and no others:
#'   (1) X comes from cache[[r]][[kk]] instead of a closed-over matrix
#'   (2) the label is per-rep, because a within-fold permutation is defined
#'       relative to ONE partition and the statistic averages over `reps` of them
#' @keywords internal
nested_oof_auc <- function(cache, ylist, folds, alpha = 0.5,
                           lambda_rule = "lambda.1se", max_features = NULL,
                           seed = 42L) {
  n <- length(ylist[[1]])
  P <- matrix(NA_real_, nrow = n, ncol = folds$reps)

  for (r in seq_len(folds$reps)) {
    asg   <- folds$assignments[[r]]
    group <- ylist[[r]]
    for (kk in sort(unique(asg))) {
      te <- which(asg == kk); tr <- which(asg != kk)
      ytr <- group[tr]
      if (length(unique(ytr)) < 2L) next

      X <- cache[[r]][[as.character(kk)]]
      Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]

      # in-fold median imputation (unsupervised)
      med <- apply(Xtr, 2, function(z) stats::median(z, na.rm = TRUE))
      med[!is.finite(med)] <- 0
      for (j in seq_len(ncol(Xtr))) {
        Xtr[!is.finite(Xtr[, j]), j] <- med[j]
        Xte[!is.finite(Xte[, j]), j] <- med[j]
      }

      v <- apply(Xtr, 2, stats::var)
      keep <- which(is.finite(v) & v > 1e-12)
      if (length(keep) < 1L) next
      Xtr <- Xtr[, keep, drop = FALSE]; Xte <- Xte[, keep, drop = FALSE]

      # selection uses the label, so it MUST live inside the permutation loop
      if (!is.null(max_features) && ncol(Xtr) > max_features) {
        u <- apply(Xtr, 2, function(z) auc_sym(ytr, z))
        sel <- order(u, decreasing = TRUE)[seq_len(max_features)]
        Xtr <- Xtr[, sel, drop = FALSE]; Xte <- Xte[, sel, drop = FALSE]
      }

      if (ncol(Xtr) == 1L) {
        d <- data.frame(.y = ytr, f1 = Xtr[, 1])
        fit <- tryCatch(stats::glm(.y ~ ., data = d, family = stats::binomial()),
                        error = function(e) NULL)
        if (is.null(fit)) next
        P[te, r] <- as.numeric(stats::predict(
          fit, newdata = data.frame(f1 = Xte[, 1]), type = "response"))
        next
      }

      set.seed(seed + 1000L * r + kk)
      nf <- max(3L, min(5L, floor(min(table(ytr)) / 2)))
      fit <- tryCatch(
        glmnet::cv.glmnet(Xtr, ytr, family = "binomial", alpha = alpha,
                          nfolds = nf, standardize = TRUE),
        error = function(e) NULL)
      if (is.null(fit)) next
      P[te, r] <- as.numeric(stats::predict(fit, newx = Xte, s = lambda_rule,
                                            type = "response"))
    }
  }
  P
}

#' Permute the label WITHIN each fold of one partition
#'
#' Frozen folds plus FREE permutation is not exchangeable: the partition was
#' stratified on the true label, so freely permuted labels give unbalanced fold
#' counts while the observed statistic enjoyed balanced ones, and the null sits
#' low.  Measured magnitude of that class of effect in this project: J-usage
#' moved +0.0370 when folds went from unstratified to stratified.  Permuting
#' within each frozen fold preserves every fold's class counts exactly and
#' restores exchangeability.
#' @keywords internal
perm_within_folds <- function(group, asg, rng_seed) {
  set.seed(rng_seed)
  yp <- group
  for (kk in sort(unique(asg))) {
    idx <- which(asg == kk)
    yp[idx] <- sample(group[idx])
  }
  yp
}

#' Assert the featurizer cannot see the label
#'
#' All that stands between a nested gate and a leak. Checked on every call.
#' @keywords internal
assert_featurize_blind <- function(featurize, group, verbose = TRUE) {
  fm <- names(formals(featurize))
  bad <- intersect(tolower(fm), c("group", "y", "label", "cohort", "target",
                                  "outcome", "grp"))
  if (length(bad)) {
    stop(sprintf("featurize() takes %s: the featurizer must never receive the label.",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
  if (!all(c("train_idx", "ids", "fold_tag") %in% fm)) {
    stop("featurize() must take (train_idx, ids, fold_tag).", call. = FALSE)
  }
  # Walk the closure chain for anything identical to the label.  globalenv() is
  # excluded because the calling script legitimately holds `group` there; when
  # the featurizer is defined at top level the check is correspondingly weaker
  # and that is said out loud rather than passed over.
  e <- environment(featurize); depth <- 0L; found <- character(0)
  while (!is.null(e) && !identical(e, globalenv()) &&
         !identical(e, emptyenv()) && depth < 20L) {
    for (nm in ls(e, all.names = TRUE)) {
      v <- tryCatch(get(nm, envir = e, inherits = FALSE), error = function(x) NULL)
      if (is.numeric(v) && length(v) == length(group) &&
          isTRUE(all.equal(as.numeric(v), as.numeric(group)))) found <- c(found, nm)
    }
    e <- parent.env(e); depth <- depth + 1L
  }
  if (length(found)) {
    stop(sprintf("featurize()'s closure holds the label as %s. That is a leak.",
                 paste(unique(found), collapse = ", ")), call. = FALSE)
  }
  if (identical(environment(featurize), globalenv()) && verbose) {
    message("     NOTE: featurize() is defined at top level, so the closure scan ",
            "is weakened; only its formals could be checked.")
  }
  invisible(TRUE)
}

#' The nested cohort-prediction gate
#'
#' @param featurize function(train_idx, ids, fold_tag) -> list(X, p_names, diagnostics).
#'   X must have one row per element of `ids`, in that exact order, with
#'   rownames equal to `ids`. The reference is built from `train_idx` only;
#'   EVERY row is then featurised against it.
#' @param ids character vector of unit ids, in the fixed gate order
#' @param group binary 0/1 label to be recovered. Never passed to `featurize`.
#' @param fail_auc_shrunk optional second, stricter threshold from G9's
#'   shrinkage estimate. FAIL if EITHER threshold fires.
#' @return the same elements as cohort_gate(), plus estimator, perm_scheme,
#'   sd_rep and fold_diagnostics
#' @export
cohort_gate_nested <- function(featurize, ids, group, family, label,
                               k = 5L, reps = 2L, n_perm = 200L,
                               perm_scheme = c("within_fold", "free"),
                               feature_perm = 2000L, screen_X = NULL,
                               seed = 42L, alpha = 0.5, max_features = NULL,
                               lambda_rule = "lambda.1se",
                               fail_auc = 0.70, fail_auc_shrunk = NULL,
                               fail_single_feature_auc = 0.70,
                               conditional_auc = 0.60,
                               cache_dir = NULL, n_cores = 1L,
                               strict_p_names = TRUE, verbose = TRUE) {

  perm_scheme <- match.arg(perm_scheme)
  group <- as.numeric(group)
  ids   <- as.character(ids)
  stopifnot(length(ids) == length(group), length(unique(group)) == 2L)
  assert_pinned_direction("<", sprintf("cohort_gate_nested(%s/%s)", family, label))
  assert_no_loocv(length(group), k, sprintf("cohort_gate_nested(%s/%s)", family, label))
  assert_featurize_blind(featurize, group, verbose = verbose)

  folds <- make_cv_folds(group, scheme = "repeated_stratified_kfold",
                         k = k, reps = reps, seed = seed)
  if (perm_scheme == "free" && verbose) {
    warning("perm_scheme = 'free' on frozen folds is NOT exchangeable; the null sits low.",
            call. = FALSE)
  }

  if (verbose) message(sprintf("  [%s/%s] NESTED n=%d (%d/%d) | k=%d reps=%d | featurising %d folds ...",
                               family, label, length(group), sum(group == 1),
                               sum(group == 0), folds$k, folds$reps,
                               folds$k * folds$reps))

  # ---- featurise every fold once. The label is never in scope here. --------
  if (!is.null(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache <- vector("list", folds$reps)
  diags <- list(); p_names <- NULL; p_varies <- FALSE
  for (r in seq_len(folds$reps)) {
    asg <- folds$assignments[[r]]
    cache[[r]] <- list()
    for (kk in sort(unique(asg))) {
      tr  <- which(asg != kk)
      tag <- sprintf("r%02d_k%02d", r, kk)
      key <- digest::digest(list(family, sort(ids[tr])))
      cf  <- if (is.null(cache_dir)) NULL else
               file.path(cache_dir, sprintf("%s_%s.rds", family, key))
      got <- if (!is.null(cf) && file.exists(cf)) readRDS(cf) else NULL
      if (is.null(got)) {
        t0  <- proc.time()[3]
        got <- featurize(train_idx = tr, ids = ids, fold_tag = tag)
        got$secs <- unname(proc.time()[3] - t0)
        if (!is.null(cf)) saveRDS(got, cf)
      }
      X <- as.matrix(got$X)
      # --- the three invariants, on every fold ---------------------------
      if (!identical(rownames(X), ids))
        stop(sprintf("[%s] featurize(%s): rownames(X) must equal `ids` in order.",
                     family, tag), call. = FALSE)
      if (!identical(colnames(X), as.character(got$p_names)))
        stop(sprintf("[%s] featurize(%s): colnames(X) must equal p_names.",
                     family, tag), call. = FALSE)
      if (is.null(p_names)) p_names <- got$p_names
      if (!identical(as.character(got$p_names), as.character(p_names))) {
        # strict_p_names = TRUE is the default and the right setting for any
        # family whose verdict will be reported: with fold-dependent columns,
        # max_feature names a quantity existing in one fold of k*reps and the
        # "is this family just T again" Spearman table has no stable rows.
        # It is relaxed ONLY for the G9 calibration brackets, whose whole job
        # is a per-fold VOCABULARY and whose verdicts are reproductions of
        # already-known ones rather than new claims.
        if (strict_p_names)
          stop(sprintf("[%s] featurize(%s): p_names differs between folds (%d vs %d columns). Every column must mean the same thing in every fold. Set strict_p_names = FALSE only for a calibration bracket.",
                       family, tag, length(got$p_names), length(p_names)), call. = FALSE)
        p_varies <- TRUE
      }
      cache[[r]][[as.character(kk)]] <- X
      diags[[tag]] <- c(list(rep = r, fold = kk, n_train = length(tr),
                             secs = got$secs), got$diagnostics)
      if (verbose) message(sprintf("     %s  n_train %d  %s  %.0fs%s", tag, length(tr),
                                   if (is.null(cf) || !file.exists(cf)) "built" else "cached",
                                   got$secs %||% 0,
                                   if (!is.null(got$diagnostics$note))
                                     paste0("  ", got$diagnostics$note) else ""))
    }
  }

  # ---- observed statistic -------------------------------------------------
  ylist <- rep(list(group), folds$reps)
  if (verbose) message("     point estimate ...")
  P       <- nested_oof_auc(cache, ylist, folds, alpha, lambda_rule, max_features, seed)
  per_rep <- auc_by_rep_y(P, ylist)
  auc_obs <- mean(per_rep, na.rm = TRUE)
  sd_rep  <- stats::sd(per_rep, na.rm = TRUE)

  pooled <- rowMeans(P, na.rm = TRUE)
  ci <- tryCatch({
    rr <- pROC::roc(group[is.finite(pooled)], pooled[is.finite(pooled)],
                    quiet = TRUE, direction = "<")
    as.numeric(pROC::ci.auc(rr, method = "delong"))[c(1, 3)]
  }, error = function(e) c(NA_real_, NA_real_))

  # ---- permutation null. The CACHE IS REUSED, never rebuilt. --------------
  # featurize() is a function of train_idx and the repertoire data and never
  # sees the label, so under any permuted label the feature matrices are
  # BIT-IDENTICAL. Rebuilding them would cost n_perm x k x reps reference
  # builds to return exactly the same thing.
  if (p_varies && verbose)
    message("     NOTE: p_names varies across folds (strict_p_names = FALSE); ",
            "max_feature and the per-feature screen are not interpretable.")
  if (verbose) message(sprintf("     permutation null (%d, %s, folds frozen) ...",
                               n_perm, perm_scheme))
  one_perm <- function(i) {
    yl <- lapply(seq_len(folds$reps), function(r) {
      if (perm_scheme == "within_fold")
        perm_within_folds(group, folds$assignments[[r]], seed + 7919L * i + r)
      else { set.seed(seed + 7919L * i + r); sample(group) }
    })
    mean(auc_by_rep_y(
      nested_oof_auc(cache, yl, folds, alpha, lambda_rule, max_features, seed + i),
      yl), na.rm = TRUE)
  }
  null <- if (n_cores > 1L) {
    unlist(parallel::mclapply(seq_len(n_perm), one_perm, mc.cores = n_cores))
  } else vapply(seq_len(n_perm), one_perm, numeric(1))
  p_perm <- (1 + sum(null >= auc_obs, na.rm = TRUE)) / (1 + sum(is.finite(null)))
  mc_se  <- sqrt(p_perm * (1 - p_perm) / max(1L, n_perm))

  # ---- per-feature screen: needs ONE n x p matrix, which a nested gate has
  # no such thing as. Filled from screen_X, built once on all rows. That is
  # leaky, and so is scr$max_auc in the existing gate (utils.R:3731 says so):
  # the in-sample screen is DESCRIPTION and the verdict reads only single_oof.
  scr <- if (!is.null(screen_X)) {
    if (verbose) message("     per-feature screen (screen_X, all rows, descriptive) ...")
    per_feature_screen(as.matrix(screen_X), group, n_perm = feature_perm, seed = seed)
  } else list(per_feature = setNames(rep(NA_real_, length(p_names)), p_names),
              max_auc = NA_real_, max_feature = NA_character_,
              null_max_mean = NA_real_, null_max_q95 = NA_real_,
              p_max = NA_real_, n_features = length(p_names))

  # ---- single feature, selected IN-FOLD. This still decides. --------------
  # max_features = 1L picks the best column inside each fold; nothing requires
  # column j to mean the same thing across folds. The estimator is
  # pipeline-level, which is the question the gate asks.
  if (verbose) message("     single-feature, selected in-fold ...")
  single_oof <- suppressWarnings(mean(auc_by_rep_y(
    nested_oof_auc(cache, ylist, folds, alpha, lambda_rule,
                   max_features = 1L, seed = seed), ylist), na.rm = TRUE))

  # ---- verdict ------------------------------------------------------------
  single_raw  <- isTRUE(scr$max_auc >= fail_single_feature_auc)   # descriptive
  single_fwer <- single_raw && isTRUE(scr$p_max < 0.05)           # descriptive
  single_fail <- isTRUE(single_oof >= fail_single_feature_auc)    # DECIDES
  shrunk_fail <- !is.null(fail_auc_shrunk) && isTRUE(auc_obs >= fail_auc_shrunk)
  fail <- isTRUE(auc_obs >= fail_auc) || single_fail || shrunk_fail ||
          (isTRUE(p_perm < 0.05) && isTRUE(auc_obs >= 0.65))
  verdict <- if (fail) "FAIL" else if (isTRUE(auc_obs >= conditional_auc)) "CONDITIONAL" else "PASS"

  reason <- paste(c(
    if (isTRUE(auc_obs >= fail_auc))
      sprintf("multivariate nested AUC %.3f >= %.2f", auc_obs, fail_auc),
    if (shrunk_fail)
      sprintf("nested AUC %.3f >= the shrinkage-corrected threshold %.3f (G9)",
              auc_obs, fail_auc_shrunk),
    if (!is.null(fail_auc_shrunk) && !shrunk_fail)
      sprintf("below both thresholds: %.2f and the shrinkage-corrected %.3f",
              fail_auc, fail_auc_shrunk),
    if (single_fail)
      sprintf("best single feature selected in-fold AUC %.3f >= %.2f",
              single_oof, fail_single_feature_auc),
    if (single_raw && !single_fail)
      sprintf("in-sample max %s %.3f clears %.2f but in-fold it is %.3f, below it",
              scr$max_feature, scr$max_auc, fail_single_feature_auc, single_oof),
    if (isTRUE(p_perm < 0.05) && isTRUE(auc_obs >= 0.65))
      sprintf("p=%.3g with AUC %.3f >= 0.65", p_perm, auc_obs)
  ), collapse = "; ")
  if (!nzchar(reason)) reason <- sprintf("multivariate nested AUC %.3f, p = %.3g", auc_obs, p_perm)

  list(family = family, label = label, n = length(group), n_features = length(p_names),
       n_pos = sum(group == 1), auc = auc_obs, ci_lo = ci[1], ci_hi = ci[2],
       p_perm = p_perm, mc_se = mc_se, null_mean = mean(null, na.rm = TRUE),
       max_feature = scr$max_feature, max_feature_auc = scr$max_auc,
       max_feature_p = scr$p_max, null_max_q95 = scr$null_max_q95,
       single_oof = single_oof,
       single_raw = single_raw, single_fwer = single_fwer, single_fail = single_fail,
       verdict = verdict, reason = reason,
       per_feature = scr$per_feature, per_rep = per_rep, null = null,
       k = folds$k, reps = folds$reps, n_perm = n_perm, perm_reps = folds$reps,
       seed = seed,
       # nested-only
       estimator = "nested", perm_scheme = perm_scheme, sd_rep = sd_rep,
       p_names_vary = p_varies,
       fail_auc_shrunk = if (is.null(fail_auc_shrunk)) NA_real_ else fail_auc_shrunk,
       p_names = p_names, fold_diagnostics = diags)
}
