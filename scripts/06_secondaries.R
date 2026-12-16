#!/usr/bin/env Rscript
# Prespecified secondaries for the increment analysis.
#
#  (a) bootstrap CI on Delta_T, paired, from the out-of-fold predictions
#  (b) DeLong CI on the pooled out-of-fold predictions
#  (c) the size-floor sweep, every rung, with differential dropout and Fisher p
#  (d) calibration beside every AUC: Cox intercept/slope on the logit scale,
#      Brier and Brier skill against the base rate
#
# The bootstrap resamples PATIENTS and re-evaluates the fixed out-of-fold
# predictions. It captures patient sampling variability with the model fitting
# held fixed. It is NOT a bootstrap of the whole CV procedure and is labelled
# as such wherever it is reported.

suppressPackageStartupMessages({ library(dplyr); library(pROC) })
source("R/core/utils.R")
source("R/pipeline/06b_external_validation.R")  # cox_calibration()

RULE <- Sys.getenv("LAMBDA_RULE", "lambda.1se")
OUT  <- file.path("output/Sigdel2022/Summaries/Increment", RULE)
NB   <- 500L
SEED <- 42L

pe <- readRDS(file.path(OUT, "point_estimates.rds"))
fr <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
df <- fr$working; y <- df$y

oof <- function(nm) rowMeans(pe$obs[[nm]]$P, na.rm = TRUE)
p_D <- oof("D"); p_DT <- oof("DT"); p_dep <- oof("depth")

safe_auc <- function(yy, pp) {
  ok <- is.finite(pp)
  if (length(unique(yy[ok])) < 2L) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(yy[ok], pp[ok], quiet = TRUE, direction = "<")))
}

cat(sprintf("=== SECONDARIES (%s) ===\n\n", RULE))

# ---- (a) paired patient bootstrap on Delta_T --------------------------------
set.seed(SEED)
bs <- vapply(seq_len(NB), function(b) {
  i <- sample.int(length(y), replace = TRUE)
  if (length(unique(y[i])) < 2L) return(NA_real_)
  safe_auc(y[i], p_DT[i]) - safe_auc(y[i], p_D[i])
}, numeric(1))
ci <- quantile(bs, c(0.025, 0.5, 0.975), na.rm = TRUE)
cat(sprintf("(a) Delta_T bootstrap (%d patient resamples, model fixed)\n", NB))
d_pool <- safe_auc(y, p_DT) - safe_auc(y, p_D)
cat(sprintf("    NOTE: the bootstrap and DeLong use the POOLED out-of-fold estimator\n"))
cat(sprintf("          (AUC of mean predictions) = %+.4f, while the primary and the\n", d_pool))
cat(sprintf("          permutation test use the mean of per-repeat AUCs = %+.4f.\n", pe$delta[["T"]]))
cat(sprintf("    pooled point %+.4f | boot median %+.4f | 95%% CI [%+.4f, %+.4f]\n",
            d_pool, ci[2], ci[1], ci[3]))
cat(sprintf("    P(Delta > 0) = %.3f\n\n", mean(bs > 0, na.rm = TRUE)))

# ---- (b) DeLong on pooled out-of-fold predictions ---------------------------
r_D  <- roc(y, p_D,  quiet = TRUE, direction = "<")
r_DT <- roc(y, p_DT, quiet = TRUE, direction = "<")
dl <- roc.test(r_DT, r_D, method = "delong", paired = TRUE)
cat("(b) DeLong on pooled out-of-fold predictions\n")
cat(sprintf("    AUC depth+D    = %.4f [%.4f, %.4f]\n",
            as.numeric(auc(r_D)), as.numeric(ci.auc(r_D))[1], as.numeric(ci.auc(r_D))[3]))
cat(sprintf("    AUC depth+D+T  = %.4f [%.4f, %.4f]\n",
            as.numeric(auc(r_DT)), as.numeric(ci.auc(r_DT))[1], as.numeric(ci.auc(r_DT))[3]))
cat(sprintf("    paired DeLong p = %.4f  (two-sided; descriptive only, the\n", dl$p.value))
cat("      predictions are repeated-CV averages so DeLong's variance is approximate)\n\n")

# ---- (c) floor sweep --------------------------------------------------------
cat("(c) size-floor sweep on the working set\n")
cat("    floor    n   AR  STA   dropAR dropSTA  fisher_p   AUC(D+T)  AUC(D)   Delta\n")
for (fl in c(0, 1000, 5000, 7660)) {
  keep <- df$n_nodes >= fl
  nAR <- sum(keep & y == 1); nST <- sum(keep & y == 0)
  dAR <- sum(!keep & y == 1); dST <- sum(!keep & y == 0)
  fp <- if (dAR + dST > 0)
    fisher.test(matrix(c(dAR, sum(y == 1) - dAR, dST, sum(y == 0) - dST), 2))$p.value else NA_real_
  a1 <- safe_auc(y[keep], p_DT[keep]); a0 <- safe_auc(y[keep], p_D[keep])
  cat(sprintf("  %6d %4d %4d %4d %7d %7d %9s   %7.4f  %7.4f  %+.4f\n",
              fl, sum(keep), nAR, nST, dAR, dST,
              ifelse(is.na(fp), "-", sprintf("%.4f", fp)), a1, a0, a1 - a0))
}

# ---- (d) calibration --------------------------------------------------------
cat("\n(d) calibration, out-of-fold\n")
base <- mean(y)
for (nm in c("depth","D","DT","DV","DTV")) {
  p <- oof(nm); ok <- is.finite(p)
  cal <- cox_calibration(y[ok], p[ok])
  br  <- mean((p[ok] - y[ok])^2)
  bs0 <- mean((base - y[ok])^2)
  cat(sprintf("  %-5s AUC %.4f | intercept %+.3f slope %+.3f | Brier %.4f skill %+.4f\n",
              nm, safe_auc(y[ok], p[ok]), cal$intercept, cal$slope, br, 1 - br / bs0))
}

saveRDS(list(boot = bs, ci = ci, delong = dl, rule = RULE),
        file.path(OUT, "secondaries.rds"))
cat("\nwritten -> ", file.path(OUT, "secondaries.rds"), "\n")
