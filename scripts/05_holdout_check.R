#!/usr/bin/env Rscript
# Phase 4: the one-shot holdout check.
#
# ROLE: descriptive sign check, NOT a significance test. At n=38 (18 events,
# 20 non-events) and a true AUC of 0.60, Hanley-McNeil gives SE ~0.093 and a
# one-sided critical value of 0.656. That is an 86% chance of landing above 0.5
# but only 27% power for a formal test at alpha 0.05. It can confirm direction.
# It cannot distinguish 0.58 from 0.65.
#
# Run ONCE, only after the primary increment is locked in the model ledger.

suppressPackageStartupMessages({ library(dplyr); library(glmnet); library(pROC) })
source("R/pipeline/06c_increment.R")
source("R/core/utils.R")
source("R/pipeline/06b_external_validation.R")  # cox_calibration()

OUT  <- "output/Sigdel2022/Summaries/Increment"
MAXF <- 7L; SEED <- 42L; ALPHA <- 0.5
RULE <- Sys.getenv("LAMBDA_RULE", "lambda.1se")
OUT  <- file.path(OUT, RULE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
message("lambda rule: ", RULE)

led <- read.csv("output/Sigdel2022/Summaries/model_ledger.csv")
if (!any(grepl("^primary_delta", led$estimand))) {
  stop("Refusing to open the holdout: no primary_delta row in the model ledger. ",
       "Run scripts/04_run_increment.R first.")
}

wkf <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
hof <- readRDS("output/Sigdel2022/Summaries/model_frame_HOLDOUT.rds")
wk <- wkf$working; ho <- hof$holdout; meta <- wkf$meta
stopifnot(nrow(wk) == 151L, nrow(ho) == 38L)

tr <- seq_len(nrow(wk)); te <- nrow(wk) + seq_len(nrow(ho))
both <- bind_rows(wk, ho)

rr <- residualize_in_fold(both, meta$topo, tr, te, gam_k = 4L)
base_tr <- as.matrix(both[tr, c(DEPTH_COLS, meta$dfeat, meta$vfeat), drop = FALSE])
base_te <- as.matrix(both[te, c(DEPTH_COLS, meta$dfeat, meta$vfeat), drop = FALSE])
Xtr <- cbind(base_tr, rr$train); Xte <- cbind(base_te, rr$test)

med <- apply(Xtr, 2, median, na.rm = TRUE); med[!is.finite(med)] <- 0
for (j in seq_len(ncol(Xtr))) {
  Xtr[!is.finite(Xtr[, j]), j] <- med[j]; Xte[!is.finite(Xte[, j]), j] <- med[j]
}

ytr <- wk$y; yte <- ho$y
penal <- c(meta$dfeat, paste0(meta$topo, "_resid"))   # primary arm: depth + D + T
penal <- penal[penal %in% colnames(Xtr)]

pv <- vapply(penal, function(f) tryCatch(wilcox.test(Xtr[, f] ~ ytr)$p.value,
                                         error = function(e) 1), numeric(1))
sel <- penal[order(pv)][seq_len(min(MAXF, length(penal)))]
cat("selected on the full working set:\n  ", paste(sel, collapse = "\n   "), "\n\n")

cols <- c(DEPTH_COLS, sel)
pf   <- c(rep(0, length(DEPTH_COLS)), rep(1, length(sel)))
set.seed(SEED)
fit <- cv.glmnet(Xtr[, cols, drop = FALSE], ytr, family = "binomial",
                 alpha = ALPHA, penalty.factor = pf, nfolds = 5)
p_ho <- as.numeric(predict(fit, newx = Xte[, cols, drop = FALSE],
                           s = RULE, type = "response"))

r  <- roc(yte, p_ho, quiet = TRUE, direction = "<")
ci <- as.numeric(ci.auc(r))
cal <- cox_calibration(yte, p_ho)
brier <- mean((p_ho - yte)^2)
base  <- mean(ytr)
brier_skill <- 1 - brier / mean((base - yte)^2)

cat("=== HOLDOUT, n=38 (18 events) -- DESCRIPTIVE SIGN CHECK ===\n")
cat(sprintf("  AUC          = %.4f  [%.4f, %.4f]\n", ci[2], ci[1], ci[3]))
cat(sprintf("  above 0.5    = %s\n", ifelse(ci[2] > 0.5, "YES", "NO")))
cat(sprintf("  cal intercept= %.4f   slope = %.4f\n", cal$intercept, cal$slope))
cat(sprintf("  Brier        = %.4f   skill vs base rate = %+.4f\n", brier, brier_skill))
cat("\n  One-sided critical value at alpha 0.05 is ~0.656.\n")
cat("  Power for a formal test at true AUC 0.60 is ~27%. Report direction only.\n")

saveRDS(list(auc = ci[2], ci = ci, cal = cal, brier = brier,
             brier_skill = brier_skill, selected = sel, p = p_ho, y = yte),
        file.path(OUT, "holdout_result.rds"))
