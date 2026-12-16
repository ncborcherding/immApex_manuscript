#!/usr/bin/env Rscript
# =============================================================================
# 27_gate_family_P.R -- Phase 1, the binding gate for family P
#
# Three arms, ALL THREE PRE-REGISTERED IN THE PLAN BEFORE ANY NUMBER EXISTED.
# That ordering is the fix for the N_noraw mistake, where an undeclared variant
# made two FAILs read as more evidence than one.
#
#   P       42 features, native graphs.  Does the full PAGA set carry cohort?
#   P_abs   33 features: P minus the 9 columns whose Spearman against n_nodes
#           measured >= 0.9 in family N (n_communities 0.997-0.998,
#           community_size_gini 0.976-0.981, community_size_entropy 0.925-0.968,
#           at all three resolutions).  Does PAGA carry anything once the
#           size-determined scalars are gone?
#   P_rare  42 features on graphs rebuilt from repertoires rarefied to 20,000
#           templates.  Does harmonisation rescue it?
#
# P_abs DELIBERATELY KEEPS modularity and max_community_fraction.  The criterion
# is "size-determined", not "already in family N".  Family N's per-feature cohort
# AUCs are why: modularity reads 0.5399 / 0.5373 / 0.5825, the LEAST
# cohort-informative scalar family N has, while max_community_fraction reads
# 0.6858 at resolution 0.01 and is the family's top carrier.  Dropping all five
# community scalars would discard modularity, so the all-five-dropped version is
# not nested in informativeness with this one.
#
# Written-down prediction, recorded before the numbers existed: P on native
# graphs FAILS, multivariately, for family N's reason.  P_abs is the open
# question.  P_rare is the arm with a real chance of passing.
#
# NO OUTCOME AUC IS COMPUTED HERE, for any arm, whatever the verdict.
#
# This is a standalone gate, as scripts/17_gate_esm.R is, because P_rare has
# about 175 rows and 09_cohort_gate.R's builders all assume the 205-row unit.
# It does NOT re-run the calibration: it ASSERTS that the registry's standing
# calibration holds on all four known verdicts and refuses to judge anything if
# it does not.  Nothing in R/core/utils.R is touched.
#
# Usage: Rscript scripts/27_gate_family_P.R [n_perm] [arms_csv]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
})
source("R/core/utils.R")
source("R/pipeline/06c_increment.R")   # auc_by_rep, as 09_cohort_gate.R:28 does

a      <- commandArgs(trailingOnly = TRUE)
N_PERM <- if (length(a) >= 1) as.integer(a[1]) else 200L
ARMS   <- if (length(a) >= 2) strsplit(a[2], ",")[[1]] else c("P_rare", "P", "P_abs")
OUT    <- "output/Summaries/Gates"
REG    <- file.path(OUT, "cohort_gate_registry.csv")

# ----------------------------------------------- the calibration precondition
prev <- read_csv(REG, show_col_types = FALSE, col_types = cols(.default = col_character()))
cal  <- prev %>% filter(!is.na(target), target != "NA")
need <- c("T", "V", "J", "K3")
if (!all(need %in% cal$family))
  stop("the registry does not carry all four calibration families; run scripts/09_cohort_gate.R")
if (!all(as.logical(cal$calibrated)))
  stop("CALIBRATION FAILED in the standing registry. Do not gate anything new.")
cat(sprintf("calibration precondition: %s all OK (%s)\n",
            paste(cal$family, collapse = "/"),
            paste(sprintf("%s %.4f", cal$family, as.numeric(cal$auc)), collapse = ", ")))

# ----------------------------------------------------------- the 9 dropped ---
# Pre-registered by NAME, from family N's measurements, not chosen after seeing
# family P's numbers.
ABS_DROP_STEMS <- c("n_communities", "community_size_gini", "community_size_entropy")

load_arm <- function(arm) {
  f <- if (arm == "P_rare") "output/Objects/Features/family_P_rare.rds"
       else                 "output/Objects/Features/family_P.rds"
  if (!file.exists(f))
    stop("missing ", f, " -- run scripts/25_build_family_P.R ",
         if (arm == "P_rare") "rare" else "native", " first")
  d <- readRDS(f)
  X <- d$X
  # G3: a resolution degenerate for ANY row is dropped from the grid before
  # gating, never imputed.
  if (length(d$drop_resolutions)) {
    pat <- paste0("^res(", paste(format(d$drop_resolutions, trim = TRUE), collapse = "|"), ")_")
    gone <- grep(pat, colnames(X), value = TRUE)
    cat(sprintf("  G3: dropping %d columns at degenerate resolution(s) %s\n",
                length(gone), paste(d$drop_resolutions, collapse = ", ")))
    X <- X[, setdiff(colnames(X), gone), drop = FALSE]
  }
  if (arm == "P_abs") {
    gone <- grep(paste0("_(", paste(ABS_DROP_STEMS, collapse = "|"), ")$"),
                 colnames(X), value = TRUE)
    cat(sprintf("  P_abs: dropping %d size-determined columns: %s\n",
                length(gone), paste(gone, collapse = ", ")))
    X <- X[, setdiff(colnames(X), gone), drop = FALSE]
  }
  keep <- apply(X, 1, function(z) all(is.finite(z)))
  if (!all(keep))
    cat(sprintf("  %d row(s) dropped for non-finite features: %s\n",
                sum(!keep), paste(rownames(X)[!keep], collapse = ", ")))
  list(X = X[keep, , drop = FALSE],
       g = as.integer(d$cohort[keep] == "Sigdel"),
       ids = d$ids[keep], variant = d$variant)
}

DESC <- c(P      = "immNephila PAGA abstraction, 3 CPM resolutions",
          P_abs  = "family P minus the 9 size-determined community scalars",
          P_rare = "family P on graphs rarefied to 20,000 templates")

rows <- list(); det <- list()
for (nm in ARMS) {
  cat(sprintf("\n=== %s: %s ===\n", nm, DESC[[nm]]))
  d <- load_arm(nm)
  cat(sprintf("  %d rows x %d features (Sanders %d / Sigdel %d)\n",
              nrow(d$X), ncol(d$X), sum(d$g == 0), sum(d$g == 1)))
  stopifnot(all(is.finite(d$X)))
  gg <- cohort_gate(d$X, d$g, family = nm, label = "cohort",
                    k = 5L, reps = 20L, n_perm = N_PERM, perm_reps = 5L,
                    feature_perm = 2000L, seed = 42L,
                    n_cores = max(1L, parallel::detectCores() - 2L), verbose = TRUE)
  det[[nm]] <- gg
  rows[[nm]] <- tibble(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), family = nm, label = "cohort",
    description = DESC[[nm]],
    n = gg$n, n_features = gg$n_features, n_pos = gg$n_pos,
    auc = round(gg$auc, 4), ci_lo = round(gg$ci_lo, 4), ci_hi = round(gg$ci_hi, 4),
    p_perm = signif(gg$p_perm, 3), mc_se = signif(gg$mc_se, 3),
    null_mean = round(gg$null_mean, 4),
    max_feature = gg$max_feature, max_feature_auc = round(gg$max_feature_auc, 4),
    max_feature_p = signif(gg$max_feature_p, 3),
    null_max_q95 = round(gg$null_max_q95, 4),
    single_oof = round(gg$single_oof, 4),
    single_raw = gg$single_raw, single_fwer = gg$single_fwer, single_fail = gg$single_fail,
    verdict = gg$verdict, target = NA_character_, calibrated = NA,
    reason = gg$reason, k = gg$k, reps = gg$reps, n_perm = gg$n_perm,
    perm_reps = gg$perm_reps, seed = gg$seed)
  cat(sprintf("  -> AUC %.4f [%.3f, %.3f] p=%.3g | single in-fold %.4f | %s\n",
              gg$auc, gg$ci_lo, gg$ci_hi, gg$p_perm, gg$single_oof, gg$verdict))
}

new <- bind_rows(rows)
# MERGE, do not overwrite. Running this script for a subset of arms (e.g. just
# P,P_abs) previously replaced the whole detail file and silently dropped the
# arms from an earlier run -- the registry survived because its writer merges
# with prev, but the detail object did not. Same pattern as
# 09_cohort_gate.R:234, modifyList(prev_detail, detail).
DETF <- file.path(OUT, "family_P_gate_detail.rds")
prev_det <- if (file.exists(DETF)) readRDS(DETF) else list()
saveRDS(modifyList(prev_det, det), DETF)

prev <- prev %>% filter(!(paste(family, label) %in% paste(new$family, new$label)))
reg  <- bind_rows(prev %>% mutate(across(everything(), as.character)),
                  new  %>% mutate(across(everything(), as.character)))
num <- c("n","n_features","n_pos","auc","ci_lo","ci_hi","p_perm","mc_se","null_mean",
         "single_oof","max_feature_auc","max_feature_p","null_max_q95",
         "k","reps","n_perm","perm_reps","seed")
reg <- reg %>%
  mutate(across(any_of(num), as.numeric),
         across(any_of(c("single_raw","single_fwer","single_fail","calibrated")), as.logical)) %>%
  arrange(match(family, c("T","D","depth","V","J","K3","N","N_noraw",
                          "P","P_abs","P_rare","O_self","O_land","ALL")), label)
write_csv(reg, REG)

cat("\n================ G2 / PHASE 1 GATE ================\n")
for (nm in names(det)) {
  gg <- det[[nm]]
  cat(sprintf("  %-7s %4d feat | n %3d | AUC %.4f [%.3f, %.3f] | single %.4f | %s\n",
              nm, gg$n_features, gg$n, gg$auc, gg$ci_lo, gg$ci_hi, gg$single_oof, gg$verdict))
  cat(sprintf("          %s\n", gg$reason))
}
passed <- names(det)[vapply(det, function(z) identical(z$verdict, "PASS"), logical(1))]
if (length(passed)) {
  cat(sprintf("\n  PASS: %s -> an outcome model is permitted on %s.\n",
              paste(passed, collapse = ", "), paste(passed, collapse = " / ")))
  cat("  Pre-stated expectation stands: a PASS here is permission to estimate,\n")
  cat("  not evidence of signal. G10 binds the increment: Delta >= +0.04,\n")
  cat("  one-sided p <= 0.05, bootstrap lower bound > 0.\n")
  if ("P_rare" %in% passed)
    cat("  G13: P_rare's row set is OUTCOME-SELECTED. Any increment on it must\n  state that in the same sentence as its estimate.\n")
} else {
  cat("\n  NO ARM PASSES. No outcome AUC is computed for family P at all.\n")
  cat("  Computing one and caveating it is how 0.808 happened.\n")
}
cat(sprintf("\nwrote %s\n     %s\n", REG, file.path(OUT, "family_P_gate_detail.rds")))
