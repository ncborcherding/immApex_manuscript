#!/usr/bin/env Rscript
# =============================================================================
# 19_phase3b_timing.R -- Phase 3b, and why it stops
#
# The diagnostic delta arm (AR D0 -> at-rejection, 44, vs STA D0 -> 6M, 49) has a
# mandatory gate, F15: if the delta separates the arms at AUC >= 0.70 from draw
# TIMING alone, that is confounding by indication and the arm reports nothing.
#
# F15 CANNOT BE EVALUATED IN SIGDEL. All 50 at-rejection draws carry
# timepoint = NA; the filename tag is literally "AR" with no time; and
# label_source is "filename" for all 327 samples, i.e. there is no clinical
# metadata file. Time since transplant does not exist in the data we hold.
#
# So instead of reporting a contrast we cannot clear, this measures HOW BIG the
# unmeasurable confound is, using the cohort where draw time IS known. Sanders
# has PBMC draws at 0, 3, 6 and 12 months. If the delta from baseline is strongly
# determined by WHICH follow-up month you drew, then the Sigdel arm -- where AR
# draws float with the rejection episode and STA draws are fixed at 6M -- is
# confounded by an effect of at least that size.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(pROC); library(glmnet)
})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")
SEED <- 42L

fr <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds"); meta <- fr$meta
dv <- readRDS("output/Summaries/family_D_diversity_sanders.rds") %>%
        filter(tissue == "PBMC", timepoint %in% c(0, 3, 6, 12))
D <- intersect(meta$dfeat, names(dv))
cat(sprintf("Sanders PBMC, Family D: %d features, draws at 0/3/6/12\n", length(D)))
print(dv %>% count(timepoint, name = "n_patients"))

cat("\n-- depth by timepoint (a delta could be depth, not time) --\n")
print(dv %>% group_by(timepoint) %>%
        summarise(n = n(), median_templates = median(total_templates),
                  median_clonotypes = median(n_clonotypes), .groups = "drop"))

base <- dv %>% filter(timepoint == 0) %>% select(sample_id, all_of(D), total_templates)
mk_delta <- function(tp) {
  f <- dv %>% filter(timepoint == tp) %>% select(sample_id, all_of(D), total_templates)
  j <- inner_join(base, f, by = "sample_id", suffix = c("_0", "_t"))
  d <- as.data.frame(sapply(D, function(k) j[[paste0(k, "_t")]] - j[[paste0(k, "_0")]]))
  names(d) <- D
  d$sample_id <- j$sample_id; d$tp <- tp
  d$d_depth <- log10(pmax(j$total_templates_t, 1)) - log10(pmax(j$total_templates_0, 1))
  d
}
dl <- bind_rows(lapply(c(3, 6, 12), mk_delta))
cat(sprintf("\ndelta sets: %s\n", paste(sprintf("tp%d n=%d", c(3,6,12),
      sapply(c(3,6,12), function(t) sum(dl$tp == t))), collapse = " | ")))

cat("\n================ F15 PROXY: does draw TIMING drive the delta? ================\n")
pairs <- list(c(3, 6), c(3, 12), c(6, 12))
for (p in pairs) {
  s <- dl %>% filter(tp %in% p)
  y <- as.integer(s$tp == p[2])
  X <- as.matrix(s[, D, drop = FALSE])
  X[!is.finite(X)] <- 0
  f <- make_cv_folds(y, "repeated_stratified_kfold", k = 5, reps = 20, seed = SEED)
  a <- suppressWarnings(mean(auc_by_rep(
    gate_oof_auc(X, y, f, max_features = 7L, seed = SEED), y), na.rm = TRUE))
  # and with the depth change added, since depth is part of what time does
  Xd <- cbind(X, d_depth = s$d_depth); Xd[!is.finite(Xd)] <- 0
  ad <- suppressWarnings(mean(auc_by_rep(
    gate_oof_auc(Xd, y, f, max_features = 7L, seed = SEED), y), na.rm = TRUE))
  cat(sprintf("  delta(%2dM) vs delta(%2dM): n %3d | Family D alone AUC %.4f | + depth change %.4f  %s\n",
              p[1], p[2], nrow(s), a, ad,
              if (max(a, ad) >= 0.70) "<-- TIMING DOMINATES" else ""))
}
cat("\n  Reference: F15 fails the arm at AUC >= 0.70 from timing alone.\n")
saveRDS(dl, "output/Sigdel2022/Summaries/phase3b_sanders_timing_deltas.rds")
