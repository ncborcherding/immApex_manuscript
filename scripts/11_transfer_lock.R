#!/usr/bin/env Rscript
# =============================================================================
# 11_transfer_lock.R -- Phase 3 Direction A, STAGE 1 of 2
#
#   Train on Sigdel (151 working patients, 73 events), LOCK, hash, stop.
#   Sanders is NOT read by this script. That separation is the point: the lock
#   is committed to disk and to the ledger before the test cohort is opened, so
#   there is no opportunity to tune against it.
#
# Which families may enter is NOT a judgement call here. assert_gate_passed()
# reads the Phase 2 registry and stop()s on anything that failed. As of
# 2026-11-19 that bars topology (cohort AUC 0.8334), V-gene usage (0.9951) and
# J-gene usage (0.7046). The surviving pool is depth, Family D and CDR3 3-mers.
#
# Say plainly what that means: the feature family this manuscript's claim is
# ABOUT cannot legally enter the transfer. What follows therefore cannot test
# the topology claim. It tests whether anything that survived the gate carries
# transferable outcome signal, and the pre-stated expectation is that it does
# not, because Family D plus depth is the REFERENCE arm the topology increment
# was measured against, and 3-mers already read outcome at 0.445 (p = 0.286).
#
# Usage: Rscript scripts/11_transfer_lock.R
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(glmnet); library(digest); library(tibble)
})
source("R/core/utils.R")

SEED <- 42L; ALPHA <- 0.5; MAXF <- 7L; LAMBDA <- "lambda.1se"
OUT  <- "output/Summaries/Transfer"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- 1. the gate decides the feature pool, not me --------------------------
message("Gate check (assert_gate_passed reads the Phase 2 registry):")
POOL <- c()
for (f in c("depth", "D", "K3", "T", "V", "J")) {
  v <- tryCatch({ assert_gate_passed(f); "PASS" },
                error = function(e) sub("^assert_gate_passed\\([^)]*\\): ", "", conditionMessage(e)))
  if (identical(v, "PASS")) POOL <- c(POOL, f)
  message(sprintf("  %-6s %s", f, substr(v, 1, 86)))
}
stopifnot(all(c("depth", "D", "K3") %in% POOL), !any(c("T", "V", "J") %in% POOL))
message(sprintf("\n  surviving pool: %s\n", paste(POOL, collapse = ", ")))

# ---- 2. Sigdel training matrix --------------------------------------------
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working; meta <- fr$meta
stopifnot(nrow(sig) == 151L)
y <- as.integer(sig$outcome == "NonStable")
stopifnot(sum(y) == 73L)

k3 <- readRDS("output/Objects/Features/kmer3_trimmed.rds")
ord <- match(sig$sample_id, k3$ids); stopifnot(!anyNA(ord))
K3X <- k3$X[ord, , drop = FALSE]

DEPTH <- meta$depth
DCOLS <- meta$dfeat
Xtr <- cbind(as.matrix(sig[, c(DEPTH, DCOLS), drop = FALSE]), K3X)
stopifnot(nrow(Xtr) == 151L)
message(sprintf("training matrix: %d x %d  (%d depth forced, %d penalised candidates)",
                nrow(Xtr), ncol(Xtr), length(DEPTH), ncol(Xtr) - length(DEPTH)))

# ---- 3. preprocessing, fitted on TRAINING ONLY and stored with the model ---
med <- apply(Xtr, 2, function(z) median(z[is.finite(z)], na.rm = TRUE))
med[!is.finite(med)] <- 0
for (j in seq_len(ncol(Xtr))) Xtr[!is.finite(Xtr[, j]), j] <- med[j]
ctr <- colMeans(Xtr); scl <- apply(Xtr, 2, sd); scl[!is.finite(scl) | scl < 1e-12] <- 1
Xs  <- sweep(sweep(Xtr, 2, ctr, "-"), 2, scl, "/")

# ---- 4. selection on TRAINING ONLY, then the fit ---------------------------
cand <- setdiff(colnames(Xs), DEPTH)
pv <- vapply(cand, function(f)
  tryCatch(stats::wilcox.test(Xs[, f] ~ y)$p.value, error = function(e) 1), numeric(1))
sel <- cand[order(pv)][seq_len(MAXF)]
message(sprintf("selected %d of %d candidates (EPV %.1f): %s",
                length(sel), length(cand), sum(y) / (length(sel) + length(DEPTH)),
                paste(sel, collapse = ", ")))

cols <- c(DEPTH, sel)
pf   <- c(rep(0, length(DEPTH)), rep(1, length(sel)))
set.seed(SEED)
cvfit <- glmnet::cv.glmnet(Xs[, cols, drop = FALSE], y, family = "binomial",
                           alpha = ALPHA, penalty.factor = pf, nfolds = 10,
                           standardize = FALSE)
co <- as.matrix(coef(cvfit, s = LAMBDA))
message(sprintf("lambda.1se = %.5g | %d of %d coefficients nonzero",
                cvfit$lambda.1se, sum(co[-1, 1] != 0), length(cols)))

# ---- 5. LOCK ---------------------------------------------------------------
locked <- list(
  direction = "A_sigdel_to_sanders",
  trained_on = list(cohort = "Sigdel2022", unit = "D0 working set",
                    n = nrow(Xs), n_events = sum(y), label = "AR vs STA"),
  pool = POOL, barred = c("T", "V", "J"),
  feature_order = cols, depth_cols = DEPTH, selected = sel,
  coefficients = setNames(co[-1, 1], rownames(co)[-1]),
  intercept = co[1, 1],
  preprocess = list(median = med[cols], center = ctr[cols], scale = scl[cols]),
  alpha = ALPHA, lambda_rule = LAMBDA, lambda = cvfit$lambda.1se,
  max_features = MAXF, seed = SEED,
  locked_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  sanders_touched = FALSE)
lf <- file.path(OUT, "locked_model_directionA.rds")
saveRDS(locked, lf)
h <- digest::digest(locked, algo = "sha256")
writeLines(h, file.path(OUT, "locked_model_directionA.sha256"))

cat(sprintf("\n=== LOCKED ===\n  file   %s\n  sha256 %s\n", lf, h))
cat(sprintf("  features (%d): %s\n", length(cols), paste(cols, collapse = ", ")))
cat("  Sanders has NOT been read by this script.\n")
cat("\nNow append the hash to the ledger, THEN run scripts/12_transfer_apply.R\n")
