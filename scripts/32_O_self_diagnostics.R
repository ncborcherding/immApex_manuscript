#!/usr/bin/env Rscript
# =============================================================================
# 32_O_self_diagnostics.R -- what the gate's own fold diagnostics could not say
#
# Three things this recovers, all from artifacts the gate already wrote:
#
#   1. G6 ON TEST ROWS. The featurizer recorded median mass_unmatched over all
#      205 rows, but ~80% of rows in any fold are TRAINING rows whose sequences
#      built the reference, so they match perfectly by construction and the
#      median is 0.000 regardless. The G6 quantity is the median over the HELD
#      OUT rows. A flaw in my instrumentation, not in the data: the per-fold X
#      matrices are cached and the folds are reproducible, so the real number
#      is recoverable exactly.
#
#   2. THE PRE-REGISTERED MARGIN, PER FOLD. r* was fixed on the all-data
#      reference where it gave m = K_giant/n_other = 3.038, clearing the
#      margin of 3. Fold references are smaller (~75,600 vs 93,726 nodes), so m
#      falls. Whether each fold still clears the 0.50 ABORT line is a different
#      question from whether it clears the MARGIN, and both are reported.
#
#   3. IS FAMILY O JUST FAMILY T AGAIN. The same Spearman census that found 21
#      of family P's 42 features reproducing a family N feature at |rho| >=
#      0.999. Plus the one exact redundancy inside O_self itself.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(digest); library(pROC)
})
source("R/core/utils.R")
OUT  <- "output/Summaries/Gates"
SEED <- 42L
# Runs against the finished gate when its detail file exists, and otherwise
# against whatever fold caches are already on disk -- everything except the
# verdict itself is recoverable from those, and the two findings that bound the
# result (G6 on test rows, the per-fold margin) are entirely in them.
DETF <- file.path(OUT, "family_O_gate_detail.rds")
LIVE <- file.exists(DETF)
if (LIVE) {
  det <- readRDS(DETF); g <- det$O_self; SX <- det$screen$X
  KK <- g$k; RR <- g$reps
} else {
  det <- NULL; g <- NULL; SX <- NULL; KK <- 5L; RR <- 2L
  message("gate still running: no detail file. Running on the fold caches.\n",
          "The verdict, its CI and the gate's own screen are deferred.")
}

fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
IDS   <- c(san$sample_id, fr$working$sample_id)
GROUP <- c(rep(0L, nrow(san)), rep(1L, nrow(fr$working)))

if (LIVE) {
  cat(sprintf("O_self: nested AUC %.4f [%.3f, %.3f] | single %.4f | sd_rep %.4f | %s\n",
              g$auc, g$ci_lo, g$ci_hi, g$single_oof, g$sd_rep, g$verdict))
  cat(sprintf("thresholds: 0.70 pre-registered, %.4f shrinkage-corrected\n\n",
              g$fail_auc_shrunk))
} else {
  cat("O_self: VERDICT PENDING (gate still featurising)\n")
  cat("thresholds, already fixed by G9: 0.70 pre-registered, 0.6851 shrinkage-corrected\n\n")
}

# ---------------------------------------------- 1 & 2: per-fold, properly ----
CACHE <- "output/Objects/NestedCache/O_self"
folds <- make_cv_folds(GROUP, "repeated_stratified_kfold", k = KK,
                       reps = RR, seed = SEED)
rows <- list()
for (r in seq_len(folds$reps)) {
  asg <- folds$assignments[[r]]
  for (kk in sort(unique(asg))) {
    tr <- which(asg != kk); te <- which(asg == kk)
    key <- digest::digest(list("O_self", sort(IDS[tr])))
    f <- file.path(CACHE, sprintf("O_self_%s.rds", key))
    if (!file.exists(f)) next
    got <- readRDS(f); X <- got$X; d <- got$diagnostics
    rows[[length(rows) + 1]] <- tibble(
      fold = sprintf("r%02d_k%02d", r, kk), n_train = length(tr), n_test = length(te),
      n_ref_nodes = d$n_ref_nodes, K = d$K, K_giant = d$K_giant,
      n_other = d$n_other, m = d$m, frac_far = d$frac_far,
      mu_all   = median(X[, "mass_unmatched"]),
      mu_train = median(X[tr, "mass_unmatched"]),
      mu_test  = median(X[te, "mass_unmatched"]),
      mu_test_max = max(X[te, "mass_unmatched"]))
  }
}
fd <- bind_rows(rows)
cat("---- per fold, with TRAIN and TEST coverage separated ----\n")
print(as.data.frame(fd %>% mutate(across(where(is.numeric), ~round(.x, 4)))))
write_csv(fd, file.path(OUT, "family_O_fold_diagnostics_full.csv"))

MARGIN <- 3.0
cat(sprintf("\n  G6, median mass_unmatched on TEST rows: max over folds %.4f  (limit 0.25) -> %s\n",
            max(fd$mu_test), if (max(fd$mu_test) <= 0.25) "SATISFIED" else "VIOLATED"))
cat(sprintf("      same on ALL rows, which is what the gate logged:  %.4f  <- masked by training rows\n",
            max(fd$mu_all)))
cat(sprintf("      worst single test row, any fold:                  %.4f\n", max(fd$mu_test_max)))
cat(sprintf("\n  G5' abort line, frac_far per fold: max %.4f (limit 0.50) -> %s\n",
            max(fd$frac_far), if (max(fd$frac_far) <= 0.50) "CLEAR" else "VIOLATED"))
cat(sprintf("  pre-registered margin, m per fold: min %.3f (margin %.1f) -> %s\n",
            min(fd$m), MARGIN,
            if (min(fd$m) >= MARGIN) "met" else "NOT MET -- see the caveat below"))
cat(sprintf("  all-data reference, for comparison: m 3.038, frac_far 0.4339\n"))
cat(sprintf("\n  G17 stability: n_ref_nodes %.3fx, m %.3fx across folds (wants < 2x) -> %s\n",
            max(fd$n_ref_nodes)/min(fd$n_ref_nodes), max(fd$m)/min(fd$m),
            if (max(fd$m)/min(fd$m) < 2 && max(fd$n_ref_nodes)/min(fd$n_ref_nodes) < 2)
              "OK" else "VIOLATED"))
if (min(fd$m) < MARGIN) {
  cat("\n  CAVEAT, and it bounds the result rather than changing the verdict.\n")
  cat("  r* was fixed ONCE on the all-data reference, as pre-registered -- re-tuning\n")
  cat("  per fold would make folds incomparable, which is why the plan forbids it.\n")
  cat("  The fold references are smaller, so the same r* yields a lower m and a\n")
  cat("  higher frac_far than the reference abort B' was measured on. Every fold\n")
  cat("  still clears the 0.50 ABORT LINE, so each fold's cost carries geometry by\n")
  cat("  the pre-registered criterion, but the margin of 3 -- which existed so the\n")
  cat("  gate would not be decided inside the projection's uncertainty -- is NOT\n")
  cat("  met on the matrices the features were actually computed from.\n")
}

# ----------------------------------------- 3: redundancy, inside and out ----
# Without the gate's screen_X, use a cached FOLD matrix. Arguably the better
# choice anyway: it is a matrix the gate actually fitted on, not an all-rows
# reference built only to feed the descriptive screen.
if (is.null(SX)) {
  fcs <- list.files(CACHE, pattern = "^O_self_.*\\.rds$", full.names = TRUE)
  SX  <- readRDS(fcs[[1]])$X
  cat(sprintf("\n(using a cached fold matrix for the feature-level work: %s)\n",
              basename(fcs[[1]])))
}
PF <- if (!is.null(g)) g$per_feature else
        vapply(colnames(SX), function(j) auc_sym(GROUP, SX[, j]), numeric(1))

cat("\n---- the exact redundancy inside O_self ----\n")
rho_int <- suppressWarnings(cor(SX[, "ref_self_entropy"],
                                SX[, "n_comm_occupied_eff"], method = "spearman"))
cat(sprintf("  ref_self_entropy vs n_comm_occupied_eff: Spearman %.6f\n", rho_int))
cat("  n_comm_occupied_eff = 2^ref_self_entropy, a monotone transform, so these\n")
cat("  are ONE feature under any rank statistic. Pre-registered as 11 features,\n")
cat("  so 11 were built; the effective count is 10.\n")

cat("\n---- per-feature cohort AUC (in-sample, descriptive) ----\n")
pf <- sort(PF, decreasing = TRUE)
for (nm in names(pf)) cat(sprintf("  %-22s %.4f\n", nm, pf[[nm]]))
if (!is.null(g))
  cat(sprintf("\n  family noise floor (95th pct of the permuted max): %.4f\n",
              g$null_max_q95))
cat(sprintf("  n_nodes alone reads cohort 0.6497, for comparison\n"))

cat("\n---- is family O just family T or N again? ----\n")
cmp <- list()
for (f in c(N = "output/Objects/Features/family_N.rds")) {
  if (!file.exists(f)) next
  d <- readRDS(f); ord <- match(IDS, d$ids)
  if (anyNA(ord)) next
  cmp[["N"]] <- d$X[ord, , drop = FALSE]
}
tcols <- intersect(fr$meta$topo, intersect(names(san), names(fr$working)))
if (length(tcols) >= 5) cmp[["T"]] <- rbind(as.matrix(san[, tcols, drop = FALSE]),
                                            as.matrix(fr$working[, tcols, drop = FALSE]))
if (length(cmp)) {
  tab <- bind_rows(lapply(colnames(SX), function(j) {
    r <- lapply(names(cmp), function(fam) {
      M <- cmp[[fam]]
      suppressWarnings(max(abs(apply(M, 2, function(z)
        cor(SX[, j], z, method = "spearman", use = "complete.obs"))), na.rm = TRUE))
    })
    names(r) <- paste0("max_rho_", names(cmp))
    bind_cols(tibble(feature = j, cohort_auc = unname(PF[j])),
              as_tibble(r))
  }))
  print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~round(.x, 4)))))
  write_csv(tab, file.path(OUT, "family_O_redundancy.csv"))
  mx <- do.call(pmax, tab[, grep("^max_rho_", names(tab))])
  cat(sprintf("\n  features with |rho| >= 0.90 against N or T: %d of %d\n",
              sum(mx >= 0.90, na.rm = TRUE), nrow(tab)))
  cat(sprintf("  features below 0.70 against BOTH:           %d of %d\n",
              sum(mx < 0.70, na.rm = TRUE), nrow(tab)))
  ind <- tab$feature[which(mx < 0.70)]
  if (length(ind)) cat(sprintf("    %s\n", paste(ind, collapse = ", ")))
}
cat("\nwrote family_O_fold_diagnostics_full.csv, family_O_redundancy.csv\n")
flush(stdout())
