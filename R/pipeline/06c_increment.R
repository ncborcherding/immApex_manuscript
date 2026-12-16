# ==============================================================================
# 06c_increment.R -- the primary estimand
#
#   Delta = C(depth + D + T) - C(depth + D)
#
# estimated within Sigdel D0 on the 151-patient working set, holdout untouched.
#
# Why an increment and not an AUC: a raw AUC near 0.60 is not distinguishable
# from a depth artifact when a bare n_nodes < 7660 indicator scores 0.580
# against outcome on the full 189. Only an increment answers whether topology
# carries information beyond sequencing depth and clonal expansion, and it
# closes R2-2a and the depth concern in one estimate.
#
# Design notes that matter for correctness:
#
#  * Stored *_resid columns are NEVER model inputs. They came from a GAM fit on
#    all 297 Sanders rows and all 189 Sigdel rows, so they saw every future test
#    fold. Topology is residualized in-fold: gam(metric ~ s(log_n_nodes, k=4))
#    on TRAINING rows only, predicted onto test rows.
#
#  * Residualization and median imputation are UNSUPERVISED. They are invariant
#    to a permutation of y, so caching them per fold is mathematically identical
#    to re-running them inside each permutation, and is ~100x faster. What must
#    stay inside the permutation loop is feature SELECTION, which uses y.
#
#  * Depth (log_n_nodes, log_n_edges) is forced into BOTH arms with
#    penalty.factor = 0, so the reduced model is not crippled.
#
#  * Both arms share identical folds and identical seeds, so Delta is paired.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(glmnet); library(pROC); library(mgcv)
})

DEPTH_COLS <- c("log_n_nodes", "log_n_edges")

#' Residualize topology metrics on depth, fit on training rows only
#'
#' @return list(train = matrix, test = matrix) of residuals
residualize_in_fold <- function(df, topo_cols, tr, te, gam_k = 4L) {
  # A family with nothing to residualise is a legitimate call, not an edge case:
  # Family E (ESM-2) and Family D are not residualised on depth, only topology is.
  # Without this guard the zero-column matrix below fails on dimnames.
  if (length(topo_cols) == 0L) {
    return(list(train = matrix(NA_real_, nrow = length(tr), ncol = 0L),
                test  = matrix(NA_real_, nrow = length(te), ncol = 0L)))
  }
  rtr <- matrix(NA_real_, nrow = length(tr), ncol = length(topo_cols),
                dimnames = list(NULL, paste0(topo_cols, "_resid")))
  rte <- matrix(NA_real_, nrow = length(te), ncol = length(topo_cols),
                dimnames = list(NULL, paste0(topo_cols, "_resid")))

  x_tr <- df$log_n_nodes[tr]; x_te <- df$log_n_nodes[te]

  for (j in seq_along(topo_cols)) {
    m   <- topo_cols[j]
    ytr <- df[[m]][tr]
    ok  <- is.finite(ytr) & is.finite(x_tr)
    if (sum(ok) < 10L || var(ytr[ok]) < 1e-12) next

    dtr <- data.frame(yv = ytr[ok], xv = x_tr[ok])
    fit <- tryCatch(mgcv::gam(yv ~ s(xv, k = gam_k), data = dtr),
                    error = function(e) NULL)
    if (is.null(fit)) {
      fit <- tryCatch(stats::lm(yv ~ xv, data = dtr), error = function(e) NULL)
      if (is.null(fit)) next
    }
    ptr <- as.numeric(stats::predict(fit, newdata = data.frame(xv = x_tr)))
    pte <- as.numeric(stats::predict(fit, newdata = data.frame(xv = x_te)))

    rtr[, j] <- df[[m]][tr] - ptr
    rte[, j] <- df[[m]][te] - pte
  }

  list(train = rtr, test = rte)
}

#' Build the y-independent design matrices for every (rep, fold)
#'
#' Residualization and imputation are unsupervised, so this is computed once and
#' reused across the point estimate, the permutation null and the bootstrap.
build_fold_cache <- function(df, folds, topo_cols, other_cols, gam_k = 4L) {
  cache <- vector("list", folds$reps)
  for (r in seq_len(folds$reps)) {
    asg <- folds$assignments[[r]]
    cache[[r]] <- lapply(sort(unique(asg)), function(kk) {
      te <- which(asg == kk); tr <- which(asg != kk)

      rr <- residualize_in_fold(df, topo_cols, tr, te, gam_k)

      base_tr <- as.matrix(df[tr, c(DEPTH_COLS, other_cols), drop = FALSE])
      base_te <- as.matrix(df[te, c(DEPTH_COLS, other_cols), drop = FALSE])

      Xtr <- cbind(base_tr, rr$train)
      Xte <- cbind(base_te, rr$test)

      med <- apply(Xtr, 2, function(z) stats::median(z, na.rm = TRUE))
      med[!is.finite(med)] <- 0
      for (j in seq_len(ncol(Xtr))) {
        Xtr[!is.finite(Xtr[, j]), j] <- med[j]
        Xte[!is.finite(Xte[, j]), j] <- med[j]
      }
      list(tr = tr, te = te, Xtr = Xtr, Xte = Xte)
    })
  }
  cache
}

#' Out-of-fold predictions for one arm (one feature-family subset)
#'
#' @param penalized character vector of candidate column names in the cache
#'   matrices that are eligible for selection and penalisation
#' @return numeric matrix n x reps of out-of-fold predicted probabilities
oof_predictions <- function(cache, y, penalized, max_features, seed = 42L,
                            alpha = 0.5, lambda_rule = "lambda.1se",
                            max_na = 0.30) {
  n <- length(y)
  reps <- length(cache)
  P <- matrix(NA_real_, nrow = n, ncol = reps)

  for (r in seq_len(reps)) {
    for (kk in seq_along(cache[[r]])) {
      fd <- cache[[r]][[kk]]
      tr <- fd$tr; te <- fd$te
      ytr <- y[tr]
      if (length(unique(ytr)) < 2L) next

      avail <- penalized[penalized %in% colnames(fd$Xtr)]
      if (length(avail)) {
        v <- apply(fd$Xtr[, avail, drop = FALSE], 2, var)
        avail <- avail[is.finite(v) & v > 1e-10]
      }

      # --- selection uses y and therefore MUST be inside the permutation loop
      if (length(avail) > max_features) {
        pv <- vapply(avail, function(f) {
          tryCatch(stats::wilcox.test(fd$Xtr[, f] ~ ytr)$p.value,
                   error = function(e) 1)
        }, numeric(1))
        avail <- avail[order(pv)][seq_len(max_features)]
      }

      cols <- c(DEPTH_COLS, avail)
      Xtr  <- fd$Xtr[, cols, drop = FALSE]
      Xte  <- fd$Xte[, cols, drop = FALSE]

      if (length(avail) == 0L) {
        # Depth-only reference arm. Both terms are unpenalised by definition, so
        # glmnet has nothing to tune and cv.glmnet is degenerate. Use plain glm.
        dtr <- as.data.frame(Xtr); dtr$.y <- ytr
        dte <- as.data.frame(Xte)
        fit <- tryCatch(stats::glm(.y ~ ., data = dtr, family = stats::binomial()),
                        error = function(e) NULL)
        if (is.null(fit)) next
        P[te, r] <- as.numeric(stats::predict(fit, newdata = dte, type = "response"))
        next
      }

      pf <- c(rep(0, length(DEPTH_COLS)), rep(1, length(avail)))
      set.seed(seed + 1000L * r + kk)
      fit <- tryCatch(
        glmnet::cv.glmnet(Xtr, ytr, family = "binomial", alpha = alpha,
                          penalty.factor = pf, nfolds = 5,
                          standardize = TRUE),
        error = function(e) NULL
      )
      if (is.null(fit)) next
      P[te, r] <- as.numeric(stats::predict(fit, newx = Xte,
                                            s = lambda_rule, type = "response"))
    }
  }
  P
}

#' Mean AUC across repeats, direction pinned
auc_by_rep <- function(P, y) {
  vapply(seq_len(ncol(P)), function(r) {
    p <- P[, r]; ok <- is.finite(p)
    if (sum(ok) < 10L || length(unique(y[ok])) < 2L) return(NA_real_)
    as.numeric(pROC::auc(pROC::roc(y[ok], p[ok], quiet = TRUE, direction = "<")))
  }, numeric(1))
}
