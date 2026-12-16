#!/usr/bin/env Rscript
# =============================================================================
# 12_transfer_apply.R -- Phase 3 Direction A, STAGE 2 of 2
#
# Apply the locked Sigdel model to Sanders, unchanged. The hash is verified
# against the one in the ledger before anything is computed; if the model moved
# since it was logged, this stops.
#
# Reported: L1 (Non-Stable = Borderline + Reject vs Stable, 21 vs 33) as primary,
# L2 (Reject only vs Stable, 6 vs 33) as a SIGN CHECK WITH A CI, never a point
# estimate -- at 6 events Hanley-McNeil gives SE about 0.12. auc_auto is printed
# beside auc_natural so a direction discrepancy is visible rather than silent.
#
# F11: FAIL if L1 AUC <= 0.5, or L1 and L2 fall on opposite sides of 0.5, or the
# calibration slope <= 0.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(glmnet); library(digest); library(pROC)
})
source("R/core/utils.R")
source("R/pipeline/06b_external_validation.R")

OUT <- "output/Summaries/Transfer"
lf  <- file.path(OUT, "locked_model_directionA.rds")
m   <- readRDS(lf)
h   <- digest::digest(m, algo = "sha256")
logged <- trimws(readLines(file.path(OUT, "locked_model_directionA.sha256")))
led <- readLines("output/Sigdel2022/Summaries/model_ledger.csv")
in_ledger <- any(grepl(h, led, fixed = TRUE))
cat(sprintf("locked model sha256 %s\n  matches sidecar: %s\n  present in ledger: %s\n",
            h, identical(h, logged), in_ledger))
if (!identical(h, logged) || !in_ledger)
  stop("The locked model does not match what was logged. Refusing to transfer.")

# ---- Sanders, opened now and not before ------------------------------------
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L)
dv <- readRDS("output/Summaries/family_D_diversity_sanders.rds") %>%
        filter(tissue == "PBMC", timepoint == 0)
dv <- dv[match(san$sample_id, dv$sample_id), , drop = FALSE]
k3 <- readRDS("output/Objects/Features/kmer3_trimmed.rds")
ord <- match(san$sample_id, k3$ids); stopifnot(!anyNA(ord))

avail <- cbind(as.matrix(san[, intersect(m$depth_cols, names(san)), drop = FALSE]),
               as.matrix(dv[, intersect(names(dv), m$feature_order), drop = FALSE]),
               k3$X[ord, intersect(colnames(k3$X), m$feature_order), drop = FALSE])
missing <- setdiff(m$feature_order, colnames(avail))
if (length(missing)) stop(sprintf("Sanders is missing locked features: %s",
                                  paste(missing, collapse = ", ")))
X <- avail[, m$feature_order, drop = FALSE]

# preprocessing comes from the LOCK, never recomputed on the test cohort
for (j in seq_len(ncol(X))) X[!is.finite(X[, j]), j] <- m$preprocess$median[j]
Xs <- sweep(sweep(X, 2, m$preprocess$center, "-"), 2, m$preprocess$scale, "/")
lp <- as.numeric(Xs %*% m$coefficients[m$feature_order]) + m$intercept
p  <- 1 / (1 + exp(-lp))

cat(sprintf("\napplied to %d Sanders patients | score range %.4f - %.4f (sd %.4f)\n",
            length(p), min(p), max(p), sd(p)))

LABS <- list(
  L1 = list(y = as.integer(san$status_3mo %in% c("Borderline", "Reject")),
            desc = "Non-Stable (Borderline + Reject) vs Stable  [PRIMARY]"),
  L2 = list(y = ifelse(san$status_3mo == "Reject", 1L,
                ifelse(san$status_3mo == "Stable", 0L, NA_integer_)),
            desc = "Reject only vs Stable  [SIGN CHECK, not a point estimate]"))

res <- list()
for (nm in names(LABS)) {
  y <- LABS[[nm]]$y; ok <- !is.na(y)
  a <- auc_both_directions(y[ok], p[ok])
  cal <- cox_calibration(y[ok], p[ok])
  res[[nm]] <- c(a, cal)
  cat(sprintf("\n--- %s: %s ---\n", nm, LABS[[nm]]$desc))
  cat(sprintf("  n %d (%d events)\n", a$n, a$n_events))
  cat(sprintf("  AUC natural  %.4f  [%.3f, %.3f]\n", a$auc_natural, a$ci_low, a$ci_high))
  cat(sprintf("  AUC auto     %.4f  (direction '%s')%s\n", a$auc_auto, a$auto_direction,
              if (!identical(a$auto_direction, "<")) "   <-- DIRECTION DISCREPANCY" else ""))
  cat(sprintf("  calibration  intercept %+.3f  slope %+.3f\n", cal$intercept, cal$slope))
  cat(sprintf("  Brier %.4f (no-info %.4f)  skill %+.4f\n", cal$brier, cal$brier_noinfo, cal$brier_skill))
}

# ---- F11 -------------------------------------------------------------------
l1 <- res$L1; l2 <- res$L2
f11 <- c(
  if (isTRUE(l1$auc_natural <= 0.5)) "L1 AUC <= 0.5",
  if (isTRUE((l1$auc_natural - 0.5) * (l2$auc_natural - 0.5) < 0)) "L1 and L2 on opposite sides of 0.5",
  if (isTRUE(l1$slope <= 0)) "calibration slope <= 0")
cat("\n================ F11 ================\n")
if (length(f11)) {
  cat(sprintf("  FAIL: %s\n", paste(f11, collapse = "; ")))
  cat("  Direction A does not transfer. This is the pre-stated criterion, not a post-hoc reading.\n")
} else cat("  PASS: L1 above 0.5, L1 and L2 agree in sign, calibration slope positive.\n")

saveRDS(list(model_hash = h, p = p, sample_id = san$sample_id,
             results = res, f11 = f11), file.path(OUT, "directionA_results.rds"))
cat(sprintf("\nwrote %s\n", file.path(OUT, "directionA_results.rds")))
