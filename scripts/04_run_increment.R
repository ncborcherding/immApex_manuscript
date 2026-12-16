#!/usr/bin/env Rscript
# Primary estimand and its secondaries, Sigdel D0 working set (n=151, 73 events).
#
#   Delta_T = C(depth + D + T) - C(depth + D)     <- PRIMARY, alpha 0.05 one-sided
#   Delta_D = C(depth + D)     - C(depth)         <- Family D, Bonferroni 0.025
#   Delta_V = C(depth + D + V) - C(depth + D)     <- Family V, Bonferroni 0.025
#
# Falsification stated in advance: the topology claim stands only if
# Delta_T >= +0.04 with one-sided p <= 0.05 and a bootstrap lower bound above 0.
#
# Usage: Rscript scripts/04_run_increment.R [n_perm] [perm_reps] [reps]

suppressPackageStartupMessages({ library(dplyr); library(pROC) })
source("R/pipeline/06c_increment.R")
source("R/core/utils.R")

a <- commandArgs(trailingOnly = TRUE)
N_PERM    <- if (length(a) >= 1) as.integer(a[1]) else 2000L
PERM_REPS <- if (length(a) >= 2) as.integer(a[2]) else 5L
REPS      <- if (length(a) >= 3) as.integer(a[3]) else 20L
SEED      <- 42L
MAXF      <- 7L
OUT       <- file.path("output/Sigdel2022/Summaries/Increment",
                       Sys.getenv("LAMBDA_RULE", "lambda.1se"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

fr <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
df <- fr$working; meta <- fr$meta
y  <- df$y
stopifnot(nrow(df) == 151L, sum(y) == 73L)

message(sprintf("n=%d events=%d | reps=%d perm_reps=%d n_perm=%d",
                nrow(df), sum(y), REPS, PERM_REPS, N_PERM))

other <- c(meta$dfeat, meta$vfeat)
TRES  <- paste0(meta$topo, "_resid")

folds <- make_cv_folds(y, scheme = "repeated_stratified_kfold",
                       k = 5, reps = REPS, seed = SEED)

t0 <- Sys.time()
message("building fold cache (unsupervised: residualisation + imputation) ...")
cache <- build_fold_cache(df, folds, meta$topo, other, gam_k = 4L)
message(sprintf("  cache built in %.1f min", as.numeric(difftime(Sys.time(), t0, units="mins"))))

ARMS <- list(
  depth = character(0),
  D     = meta$dfeat,
  T     = TRES,
  DT    = c(meta$dfeat, TRES),
  DV    = c(meta$dfeat, meta$vfeat),
  DTV   = c(meta$dfeat, TRES, meta$vfeat)
)

LAMBDA_RULE <- Sys.getenv("LAMBDA_RULE", "lambda.1se")
message("lambda rule: ", LAMBDA_RULE)

run_arm <- function(nm, cc, yy) {
  P <- oof_predictions(cc, yy, ARMS[[nm]], MAXF, seed = SEED,
                       lambda_rule = LAMBDA_RULE)
  list(P = P, auc = auc_by_rep(P, yy))
}

message("\n--- point estimates ---")
t1 <- Sys.time()
obs <- lapply(names(ARMS), function(nm) {
  r <- run_arm(nm, cache, y)
  message(sprintf("  %-5s AUC = %.4f  (sd across reps %.4f)",
                  nm, mean(r$auc, na.rm=TRUE), sd(r$auc, na.rm=TRUE)))
  r
})
names(obs) <- names(ARMS)
per_arm_min <- as.numeric(difftime(Sys.time(), t1, units="mins")) / length(ARMS)
message(sprintf("  ~%.2f min per arm at %d reps", per_arm_min, REPS))

A <- sapply(obs, function(r) mean(r$auc, na.rm = TRUE))
delta <- c(T = A[["DT"]] - A[["D"]],
           D = A[["D"]]  - A[["depth"]],
           V = A[["DV"]] - A[["D"]])

cat("\n=== OBSERVED ===\n")
print(round(A, 4))
cat("\nIncrements:\n"); print(round(delta, 4))

saveRDS(list(A = A, delta = delta, obs = obs, folds = folds,
             reps = REPS, maxf = MAXF),
        file.path(OUT, "point_estimates.rds"))

# ---- permutation null -------------------------------------------------------
# y is permuted OUTSIDE all preprocessing. Residualisation and imputation are
# unsupervised and therefore invariant to the permutation; feature selection
# uses y and is inside oof_predictions(), so it is re-run every draw.
if (N_PERM > 0) {
  message(sprintf("\n--- permutation null, B=%d at %d reps ---", N_PERM, PERM_REPS))
  cperm <- cache[seq_len(PERM_REPS)]

  obs_p <- sapply(c("depth","D","DT","DV"), function(nm)
    mean(run_arm(nm, cperm, y)$auc, na.rm = TRUE))
  d_obs <- c(T = obs_p[["DT"]] - obs_p[["D"]],
             D = obs_p[["D"]]  - obs_p[["depth"]],
             V = obs_p[["DV"]] - obs_p[["D"]])
  cat("\nobserved at perm_reps:\n"); print(round(d_obs, 4))

  set.seed(SEED)
  perms <- replicate(N_PERM, sample.int(length(y)), simplify = FALSE)

  NCORE <- as.integer(Sys.getenv("NCORE", "12"))
  message(sprintf("  running on %d cores", NCORE))
  t2 <- Sys.time()

  one_perm <- function(b) {
    yb <- y[perms[[b]]]
    ab <- sapply(c("depth","D","DT","DV"), function(nm)
      mean(run_arm(nm, cperm, yb)$auc, na.rm = TRUE))
    c(ab[["DT"]] - ab[["D"]], ab[["D"]] - ab[["depth"]], ab[["DV"]] - ab[["D"]])
  }

  chunk_sz <- max(NCORE, ceiling(N_PERM / 20))
  chunks <- split(seq_len(N_PERM), ceiling(seq_len(N_PERM) / chunk_sz))
  acc <- list()
  for (ci in seq_along(chunks)) {
    rows <- parallel::mclapply(chunks[[ci]], one_perm, mc.cores = NCORE)
    acc[[ci]] <- do.call(rbind, lapply(rows, function(z)
      if (is.numeric(z) && length(z) == 3L) z else rep(NA_real_, 3)))
    done <- sum(sapply(acc, nrow))
    el <- as.numeric(difftime(Sys.time(), t2, units = "mins"))
    message(sprintf("  %d/%d  %.1f min, ~%.1f min left", done, N_PERM, el,
                    el / done * (N_PERM - done)))
  }
  null <- do.call(rbind, acc)
  colnames(null) <- c("T","D","V")

  pval <- sapply(c("T","D","V"), function(k)
    (1 + sum(null[, k] >= d_obs[[k]], na.rm = TRUE)) / (1 + sum(is.finite(null[, k]))))

  cat("\n=== PERMUTATION (one-sided) ===\n")
  for (k in c("T","D","V")) {
    cat(sprintf("  Delta_%s = %+.4f | null mean %+.4f sd %.4f | p = %.4f\n",
                k, d_obs[[k]], mean(null[,k], na.rm=TRUE), sd(null[,k], na.rm=TRUE), pval[[k]]))
  }
  mc_se <- sqrt(pval * (1 - pval) / N_PERM)
  cat(sprintf("\n  Monte Carlo SE of p: T %.4f  D %.4f  V %.4f\n", mc_se[1], mc_se[2], mc_se[3]))

  saveRDS(list(null = null, d_obs = d_obs, p = pval, mc_se = mc_se,
               n_perm = N_PERM, perm_reps = PERM_REPS),
          file.path(OUT, "permutation_null.rds"))
}
message("\ndone -> ", OUT)
