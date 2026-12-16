#!/usr/bin/env Rscript
# =============================================================================
# 17_gate_esm.R -- Phase 4 step 4, the binding gate
#
# The pilot (n = 39) was a screen to decide whether the embedding spend was
# justified. This is the decision. Each aggregation block is gated separately,
# because the pilot showed they do not behave alike: the unweighted mean carried
# cohort at 0.7988 while the abundance-weighted mean did not.
#
# NO OUTCOME AUC IS COMPUTED HERE. If the primary block fails, none is computed
# at all. Computing one and caveating it is how 0.808 happened.
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(readr); library(tibble)})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")

N_PERM <- if (length(commandArgs(TRUE))) as.integer(commandArgs(TRUE)[1]) else 200L
OUT <- "output/Summaries/Gates"
d <- read_csv("output/Objects/ESM/patient_full.csv", show_col_types = FALSE)
X <- as.matrix(d[, -(1:2)]); g <- as.integer(d$cohort == "Sigdel")
stopifnot(all(is.finite(X)))
cat(sprintf("family E: %d patients (%d Sigdel / %d Sanders), %d features, all finite, range %.3f to %.3f\n\n",
            nrow(X), sum(g), sum(1 - g), ncol(X), min(X), max(X)))

BLOCKS <- list(E_wmean = "^wmean_", E_umean = "^umean_", E_sd = "^sd_", E_all = ".")
rows <- list(); det <- list()
for (nm in names(BLOCKS)) {
  idx <- if (BLOCKS[[nm]] == ".") seq_len(ncol(X)) else grep(BLOCKS[[nm]], colnames(X))
  gg <- cohort_gate(X[, idx, drop = FALSE], g, family = nm, label = "cohort",
                    k = 5L, reps = 20L, n_perm = N_PERM, perm_reps = 5L,
                    feature_perm = 2000L, seed = 42L,
                    n_cores = max(1L, parallel::detectCores() - 2L), verbose = FALSE)
  det[[nm]] <- gg
  rows[[nm]] <- tibble(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), family = nm, label = "cohort",
    description = paste("ESM-2 t12_35M,", sub("^E_", "", nm), "aggregation"),
    n = gg$n, n_features = gg$n_features, n_pos = gg$n_pos,
    auc = round(gg$auc, 4), ci_lo = round(gg$ci_lo, 4), ci_hi = round(gg$ci_hi, 4),
    p_perm = signif(gg$p_perm, 3), mc_se = signif(gg$mc_se, 3),
    null_mean = round(gg$null_mean, 4), single_oof = round(gg$single_oof, 4),
    max_feature = gg$max_feature, max_feature_auc = round(gg$max_feature_auc, 4),
    max_feature_p = signif(gg$max_feature_p, 3), null_max_q95 = round(gg$null_max_q95, 4),
    single_raw = gg$single_raw, single_fwer = gg$single_fwer, single_fail = gg$single_fail,
    verdict = gg$verdict, target = NA_character_, calibrated = NA,
    reason = gg$reason, k = gg$k, reps = gg$reps, n_perm = gg$n_perm,
    perm_reps = gg$perm_reps, seed = gg$seed)
  cat(sprintf("  %-8s %4d feat | AUC %.4f [%.3f, %.3f] p %-7.3g | single in-fold %.3f | %s\n",
              nm, gg$n_features, gg$auc, gg$ci_lo, gg$ci_hi, gg$p_perm, gg$single_oof, gg$verdict))
}
new <- bind_rows(rows)
saveRDS(det, file.path(OUT, "esm_gate_detail.rds"))

f <- file.path(OUT, "cohort_gate_registry.csv")
prev <- read_csv(f, show_col_types = FALSE, col_types = cols(.default = col_character()))
prev <- prev %>% filter(!(paste(family, label) %in% paste(new$family, new$label)))
reg <- bind_rows(prev %>% mutate(across(everything(), as.character)),
                 new %>% mutate(across(everything(), as.character)))
num <- c("n","n_features","n_pos","auc","ci_lo","ci_hi","p_perm","mc_se","null_mean",
         "single_oof","max_feature_auc","max_feature_p","null_max_q95","k","reps","n_perm","perm_reps","seed")
reg <- reg %>% mutate(across(any_of(num), as.numeric),
                      across(any_of(c("single_raw","single_fwer","single_fail","calibrated")), as.logical))
write_csv(reg, f)

prim <- det$E_wmean
cat("\n================ PHASE 4 GATE ================\n")
cat(sprintf("  primary block (abundance-weighted mean): %s\n", prim$verdict))
if (identical(prim$verdict, "PASS")) {
  cat("  -> an outcome model on E_wmean is permitted. Pre-stated expectation: no outcome signal.\n")
} else {
  cat("  -> NO OUTCOME AUC IS COMPUTED. Phase 4 ends here.\n")
}
cat(sprintf("\nwrote %s\n", f))
