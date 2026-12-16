#!/usr/bin/env Rscript
# ==============================================================================
# Gate 2 inference: is the external-cohort signal above chance, and above SIZE?
# ==============================================================================
# Two questions the point estimates cannot answer:
#   1. Is the refit AUC above its own label-permutation null?
#   2. Does network TOPOLOGY add anything over network SIZE alone?
# Permutations are PRE-GENERATED before any model is fitted, because set.seed()
# is called inside the fitting code and a naive loop redraws the same shuffle.
# ==============================================================================
suppressMessages({library(dplyr); library(glmnet); library(pROC)})
source("R/main.R")

cfg <- load_config("config/config_sigdel.yml")
ext <- readRDS(file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds"))
d   <- build_external_d0_frame(ext, min_nodes = 7660)
y   <- as.integer(d$outcome == "NonStable")
n   <- nrow(d)
cat(sprintf("n = %d (%d events)\n", n, sum(y)))

cand <- grep("_resid$", names(d), value = TRUE)
cand <- cand[sapply(cand, function(f) mean(is.na(d[[f]])) <= 0.30 && var(d[[f]], na.rm = TRUE) > 1e-10)]
cat("candidates:", length(cand), "\n")

sel <- function(tr, yy, maxf) {
  av <- cand[sapply(cand, function(f) var(d[[f]][tr], na.rm = TRUE) > 1e-10)]
  if (length(av) > maxf) {
    pv <- sapply(av, function(f) tryCatch(wilcox.test(d[[f]][tr] ~ factor(yy[tr]))$p.value,
                                          error = function(e) 1))
    av <- av[order(pv)][1:maxf]
  }
  av
}

# one repeated-stratified-kfold pass; `extra` forces columns in (e.g. log_n_nodes)
kfold_auc <- function(yy, maxf, reps = 5, k = 5, seed = 7, extra = character(0),
                      feature_mode = c("select", "size_only")) {
  feature_mode <- match.arg(feature_mode)
  f <- make_cv_folds(yy, k = k, reps = reps, seed = seed)
  aucs <- numeric(f$reps)
  for (r in seq_len(f$reps)) {
    a <- f$assignments[[r]]; p <- rep(NA_real_, n)
    for (kk in sort(unique(a))) {
      te <- which(a == kk); tr <- which(a != kk)
      if (length(unique(yy[tr])) < 2) next
      fs <- if (feature_mode == "size_only") extra else union(extra, sel(tr, yy, maxf))
      if (length(fs) < 1) next
      Xtr <- as.matrix(d[tr, fs, drop = FALSE]); Xte <- as.matrix(d[te, fs, drop = FALSE])
      md_ <- apply(Xtr, 2, median, na.rm = TRUE)
      for (j in seq_len(ncol(Xtr))) { Xtr[is.na(Xtr[,j]),j] <- md_[j]; Xte[is.na(Xte[,j]),j] <- md_[j] }
      set.seed(seed + 1000*r + kk)
      if (ncol(Xtr) == 1) {
        # Use a named data.frame. The previous version fitted `glm(y ~ Xtr[,1])`, whose
        # term label is the expression "Xtr[, 1]", and then tried to match it against a
        # newdata column of that literal name. That matching is fragile and produced a
        # wrong size-only baseline (0.4456 instead of 0.4965).
        dtr <- data.frame(.y = yy[tr], .x = Xtr[, 1])
        fit <- glm(.y ~ .x, data = dtr, family = binomial())
        p[te] <- as.numeric(predict(fit, newdata = data.frame(.x = Xte[, 1]),
                                    type = "response"))
      } else {
        fit <- tryCatch(cv.glmnet(Xtr, yy[tr], family = "binomial", alpha = 0.5, nfolds = 5),
                        error = function(e) NULL)
        if (is.null(fit)) next
        p[te] <- as.numeric(predict(fit, newx = Xte, s = "lambda.min", type = "response"))
      }
    }
    ok <- !is.na(p)
    if (sum(ok) > 10 && length(unique(yy[ok])) == 2 && sd(p[ok]) > 0)
      aucs[r] <- as.numeric(auc(roc(yy[ok], p[ok], quiet = TRUE, direction = "<")))
    else aucs[r] <- NA
  }
  mean(aucs, na.rm = TRUE)
}

NP <- as.integer(Sys.getenv("NPERM", "200"))
set.seed(99)
perms <- lapply(seq_len(NP), function(b) sample(y))   # PRE-GENERATED
cat("pre-generated", NP, "permutations; distinct:",
    length(unique(sapply(perms, paste, collapse=""))), "\n\n")

run_arm <- function(label, maxf, extra, mode) {
  obs <- kfold_auc(y, maxf, extra = extra, feature_mode = mode)
  nul <- sapply(seq_len(NP), function(b) kfold_auc(perms[[b]], maxf, extra = extra, feature_mode = mode))
  p   <- (1 + sum(nul >= obs)) / (1 + NP)
  plo <- (1 + sum(nul <= obs)) / (1 + NP)
  p2  <- min(1, 2 * min(p, plo))
  cat(sprintf("%-34s obs %.4f | null %.4f (sd %.4f) | p_upper %.4f p_lower %.4f p_two %.4f\n",
              label, obs, mean(nul, na.rm=TRUE), sd(nul, na.rm=TRUE), p, plo, p2))
  list(label = label, obs = obs, null_mean = mean(nul, na.rm=TRUE),
       null_sd = sd(nul, na.rm=TRUE), p = p, null = nul)
}

cat("=== Question 1: is the topology signal above chance? ===\n")
r4  <- run_arm("topology, 4 features",  4,  character(0), "select")
r18 <- run_arm("topology, 18 features", 18, character(0), "select")

cat("\n=== Question 2: does topology beat SIZE alone? ===\n")
rs  <- run_arm("size only (log_n_nodes)", 0, "log_n_nodes", "size_only")
rst <- run_arm("size + topology (4 feat)", 4, "log_n_nodes", "select")

cat(sprintf("\nincrement of topology over size alone: %+.4f\n", rst$obs - rs$obs))
inc_null <- rst$null - rs$null
cat(sprintf("null increment: mean %+.4f sd %.4f | perm p for the increment = %.4f\n",
            mean(inc_null, na.rm=TRUE), sd(inc_null, na.rm=TRUE),
            (1 + sum(inc_null >= (rst$obs - rs$obs))) / (1 + NP)))

saveRDS(list(r4=r4, r18=r18, rs=rs, rst=rst, n=n, n_events=sum(y), nperm=NP),
        file.path(cfg$paths$summary_dir, "ExternalValidation", "null_and_size_baseline.rds"))
cat("\nsaved.\n")
