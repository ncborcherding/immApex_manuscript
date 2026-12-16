#!/usr/bin/env Rscript
# =============================================================================
# 18_esm_increment.R -- Phase 4 step 5, the outcome question
#
#   Delta_E = C(depth + D + E) - C(depth + D)
#
# The SAME estimand as the topology increment, unchanged, so the two are
# comparable. Only E_wmean is eligible: umean (0.8858), sd (0.8100) and the
# combined block (0.8805) all failed the cohort gate and are excluded by
# assert_gate_passed(), not by preference.
#
# Runs on the 122 Sigdel patients retained after the 20,000-template floor.
# That subset is OUTCOME-SELECTED (AR dropped at 27.4% vs STA at 11.5%,
# Fisher p = 0.0219) and no depth floor avoids it. The event rate falls from
# 48.3% to 43.4%. Every number below inherits that.
#
# Pre-stated expectation, written before the number existed: no outcome signal.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(glmnet); library(pROC); library(mgcv); library(parallel)
})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")

N_PERM <- if (length(commandArgs(TRUE)) >= 1) as.integer(commandArgs(TRUE)[1]) else 1000L
REPS   <- if (length(commandArgs(TRUE)) >= 2) as.integer(commandArgs(TRUE)[2]) else 20L
PERM_REPS <- 5L; SEED <- 42L; MAXF <- 7L
NCORE <- max(1L, detectCores() - 2L)
OUT <- "output/Summaries/Gates"

assert_gate_passed("E_wmean"); assert_gate_passed("depth"); assert_gate_passed("D")
for (bad in c("E_umean", "E_sd", "E_all")) {
  r <- tryCatch({ assert_gate_passed(bad); "ALLOWED" }, error = function(e) "blocked")
  stopifnot(identical(r, "blocked"))
}
message("gate: E_wmean, depth, D eligible. E_umean, E_sd, E_all blocked.\n")

fr <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working; meta <- fr$meta
emb <- read_csv("output/Objects/ESM/patient_full.csv", show_col_types = FALSE) %>%
         filter(cohort == "Sigdel")
E <- grep("^wmean_", names(emb), value = TRUE)
df <- sig %>% inner_join(emb %>% select(sample_id, all_of(E)), by = "sample_id")
y  <- as.integer(df$outcome == "NonStable")
message(sprintf("n = %d (%d events, %.1f%%) | was 151 (73, 48.3%%) before the depth floor",
                nrow(df), sum(y), 100 * mean(y)))
message(sprintf("features: %d depth (forced), %d Family D, %d ESM wmean\n",
                length(meta$depth), length(meta$dfeat), length(E)))

folds <- make_cv_folds(y, "repeated_stratified_kfold", k = 5, reps = REPS, seed = SEED)
cache <- build_fold_cache(df, folds, topo_cols = character(0),
                          other_cols = c(meta$dfeat, E))
ARMS <- list(D = meta$dfeat, DE = c(meta$dfeat, E))
obs <- sapply(names(ARMS), function(a)
  mean(auc_by_rep(oof_predictions(cache, y, ARMS[[a]], MAXF, SEED), y), na.rm = TRUE))
d_obs <- obs[["DE"]] - obs[["D"]]
cat(sprintf("\n  C(depth + D)       = %.4f\n", obs[["D"]]))
cat(sprintf("  C(depth + D + E)   = %.4f\n", obs[["DE"]]))
cat(sprintf("  Delta_E            = %+.4f\n", d_obs))

pf <- make_cv_folds(y, "repeated_stratified_kfold", k = 5, reps = PERM_REPS, seed = SEED)
pc <- build_fold_cache(df, pf, topo_cols = character(0), other_cols = c(meta$dfeat, E))
one <- function(i) {
  set.seed(SEED + 7919L * i); yp <- sample(y)
  mean(auc_by_rep(oof_predictions(pc, yp, ARMS$DE, MAXF, SEED + i), yp), na.rm = TRUE) -
  mean(auc_by_rep(oof_predictions(pc, yp, ARMS$D,  MAXF, SEED + i), yp), na.rm = TRUE)
}
message(sprintf("\npermutation null: %d x %d reps ...", N_PERM, PERM_REPS))
null <- unlist(mclapply(seq_len(N_PERM), one, mc.cores = NCORE))
p <- (1 + sum(null >= d_obs, na.rm = TRUE)) / (1 + sum(is.finite(null)))
cat(sprintf("\n  null mean %+.4f  sd %.4f | one-sided p = %.4f (MC SE %.4f)\n",
            mean(null, na.rm = TRUE), sd(null, na.rm = TRUE), p, sqrt(p * (1 - p) / N_PERM)))

cat("\n================ PHASE 4 RESULT ================\n")
crit <- d_obs >= 0.04 && p <= 0.05
cat(sprintf("  Delta_E = %+.4f at p = %.4f -> %s\n", d_obs, p,
            if (crit) "clears the pre-stated bar (>= +0.04, p <= 0.05)"
            else "FAILS the pre-stated bar (needs >= +0.04 and p <= 0.05)"))
cat(sprintf("  For comparison, Delta_T (topology) was +0.0022 at p = 0.154.\n"))
if (d_obs > 0.0 && p < 0.05)
  cat("  F10: any outcome AUC > 0.65 must survive depth / templates-per-clonotype / D PC1 adjustment.\n")
saveRDS(list(obs = obs, delta = d_obs, p = p, null = null, n = nrow(df), events = sum(y),
             features = list(depth = meta$depth, D = meta$dfeat, E = E)),
        file.path(OUT, "esm_increment.rds"))
cat(sprintf("\nwrote %s\n", file.path(OUT, "esm_increment.rds")))
