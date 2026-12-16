#!/usr/bin/env Rscript
# =============================================================================
# 31_gate_O_self.R -- Phase 2, family O_self through the NESTED cohort gate.
#
# Pre-registered 2026-11-23 (output/Summaries/Design/PREREG_FAMILY_O_T030.md,
# config frozen_spec.transport). Parameters are READ FROM THE CONFIG so the
# spec and the code cannot drift.
#
# PRECONDITIONS, all asserted rather than assumed:
#   * abort A' and abort B' cleared at the operative rung (top_k 500, thr 0.30)
#   * G9 PASSED: nested-V still FAILS, nested-K3 still PASSES
#   * the standing registry's T/V/J/K3 calibration still holds
# Any of these failing stops the script before a number exists.
#
# TWO-STAGE REPS RULE, fixed in advance (P2.7):
#   Stage 1: reps = 2.  If |auc - thr| > 3 * sd_rep / sqrt(2)  -> record, stop.
#   Stage 2: reps = 5, reusing stage 1's cache -> record regardless.
# At reps = 2 the SE is ~0.0145 for a family in family N's position, and N
# landed +0.0201 above threshold -- a 1.4-sigma call. The rule stops a verdict
# being read off noise.
#
# Usage: Rscript scripts/31_gate_O_self.R [n_perm]
#        O_VERIFY=1  also run the slow direct projection and check it agrees
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(glmnet)
  library(pROC); library(tibble); library(yaml); library(digest)
  library(igraph); library(immApex); library(immNephila); library(stringdist)
})
source("R/core/utils.R")
source("R/pipeline/06c_increment.R")
source("R/core/gate_nested.R")
source("R/core/family_O.R")

a      <- commandArgs(trailingOnly = TRUE)
N_PERM <- if (length(a) >= 1) as.integer(a[1]) else 200L
SEED   <- 42L
NCORE  <- max(1L, min(20L, parallel::detectCores() - 2L))
OUT    <- "output/Summaries/Gates"
REG    <- file.path(OUT, "cohort_gate_registry.csv")
CACHE  <- "output/Objects/NestedCache/O_self"
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

cfg <- yaml::read_yaml("config/config.yml")
tr  <- cfg$frozen_spec$transport
gc0 <- cfg$frozen_spec$cohort_gate
stopifnot("frozen_spec.transport missing" = !is.null(tr))
TOPK   <- 500L                       # the rung abort A' selected
THR    <- tr$graph_threshold         # 0.30
PTHR   <- tr$projection_threshold    # 0.20
MARGIN <- tr$r_star_margin           # 3
K_CAP  <- tr$k_cap                   # 5000
FAIL_AUC <- gc0$fail_auc; FAIL_SF <- gc0$fail_single_feature_auc
COND_AUC <- gc0$conditional_auc; K <- gc0$k
message(sprintf("spec: thr %.2f | proj %.2f | top_k %d | margin %.1f | K cap %d",
                THR, PTHR, TOPK, MARGIN, K_CAP))

# ======================================================= preconditions ======
ab <- file.path(OUT, sprintf("phase2_abortB_top%d_t%03d.rds", TOPK, round(THR*100)))
if (!file.exists(ab)) stop("abort B' has not been run at this rung: ", ab)
AB <- readRDS(ab)
if (!identical(AB$verdict, "CLEAR"))
  stop("abort B' verdict is '", AB$verdict, "'. Family O is not built.")
if (!isTRUE(AB$rule_satisfied))
  stop("abort B' cleared on a partition that does not satisfy the r* rule.")
RSTAR <- AB$rstar
message(sprintf("abort B' CLEAR: frac_far %.4f | r* %.6g | K %d | m %.3f",
                AB$frac_far, RSTAR, AB$K, AB$m))

g9f <- file.path(OUT, "g9_nested_calibration.rds")
if (!file.exists(g9f)) stop("G9 has not been run. It blocks every nested verdict.")
G9 <- readRDS(g9f)
if (!identical(G9$g9, "PASS"))
  stop("G9 is '", G9$g9, "': the nested estimator does not reproduce a known verdict.")
FAIL_AUC_N <- G9$fail_auc_nested
message(sprintf("G9 PASS: shrinkage_hat %.4f -> fail_auc_nested %.4f (and %.2f)",
                G9$shrinkage_hat, FAIL_AUC_N, FAIL_AUC))

prev <- read_csv(REG, col_types = cols(.default = col_character()))
cal  <- prev %>% filter(!is.na(target), target != "NA")
if (!all(c("T","V","J","K3") %in% cal$family))
  stop("standing calibration rows missing from the registry")
if (!all(as.logical(cal$calibrated)))
  stop("CALIBRATION FAILED in the standing registry; fix that before gating anything new")
message(sprintf("standing calibration OK (%s)", paste(cal$family, collapse = "/")))

# =============================================================== units ======
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L, nrow(fr$working) == 151L)
IDS   <- c(san$sample_id, fr$working$sample_id)
GROUP <- c(rep(0L, nrow(san)), rep(1L, nrow(fr$working)))

pull  <- readRDS("output/Objects/family_O_pull_top2000.rds")
stopifnot(setequal(pull$res$sample_id, IDS))
pulls <- o_pull_topk(pull, TOPK)
names(pulls) <- vapply(pulls, function(p) p$sample_id, character(1))
pulls <- pulls[IDS]                       # fixed gate order
VALID <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
q_sorted <- sort(unique(unlist(lapply(pulls, function(p) p$seqs), use.names = FALSE)))
q_sorted <- q_sorted[grepl(VALID, q_sorted)]
message(sprintf("units %d | query union %s unique sequences",
                length(IDS), format(length(q_sorted), big.mark = ",")))

# ============================================ precomputed neighbourhood =====
NBF <- sprintf("output/Objects/family_O_neighbourhood_top%d_p%03d.rds",
               TOPK, round(PTHR * 100))
if (file.exists(NBF)) {
  nb <- readRDS(NBF)
  message(sprintf("neighbourhood cached: %s edges at threshold %.2f",
                  format(nb$n_edges, big.mark = ","), nb$threshold))
} else {
  message(sprintf("building the all-pairs neighbourhood at %.2f (once) ...", PTHR))
  t0 <- proc.time()[3]
  nb <- build_query_neighbourhood(q_sorted, threshold = PTHR)
  message(sprintf("  %s edges in %.1f min", format(nb$n_edges, big.mark = ","),
                  (proc.time()[3] - t0) / 60))
  saveRDS(nb, NBF)
}
stopifnot(nb$n == length(q_sorted), isTRUE(all.equal(nb$threshold, PTHR)))

# -------- verification: the lookup must agree with the direct search --------
if (nzchar(Sys.getenv("O_VERIFY", ""))) {
  message("VERIFY: lookup vs the direct stringdist projection on one fold ...")
  fo <- make_cv_folds(GROUP, "repeated_stratified_kfold", k = K, reps = 1L, seed = SEED)
  tri <- which(fo$assignments[[1]] != 1L)
  qp  <- lapply(pulls, function(p) match(p$seqs, q_sorted))
  inr <- logical(length(q_sorted))
  for (s in IDS[tri]) inr[qp[[s]]] <- TRUE
  ref_seqs <- q_sorted[inr]
  fast <- project_from_neighbourhood(nb, inr)
  t0 <- proc.time()[3]
  slow <- project_onto_reference(q_sorted, ref_seqs, threshold = PTHR, nthread = NCORE)
  message(sprintf("  direct search %.1f s", proc.time()[3] - t0))
  agree_na <- mean(is.na(fast) == is.na(slow))
  both <- !is.na(fast) & !is.na(slow)
  # tie-breaks legitimately differ, so compare the DISTANCE achieved, not the index
  df <- stringdist::stringdist(q_sorted[both], ref_seqs[fast[both]], method = "lv") /
          pmax(nchar(q_sorted[both]), nchar(ref_seqs[fast[both]]))
  ds <- stringdist::stringdist(q_sorted[both], ref_seqs[slow[both]], method = "lv") /
          pmax(nchar(q_sorted[both]), nchar(ref_seqs[slow[both]]))
  cat(sprintf("\n  matched-or-not agreement   %.4f\n", agree_na))
  cat(sprintf("  identical index            %.4f\n", mean(fast[both] == slow[both])))
  cat(sprintf("  max |distance difference|  %.3g  <- must be 0: same nearest distance\n",
              max(abs(df - ds))))
  if (agree_na < 1 || max(abs(df - ds)) > 1e-12)
    stop("the neighbourhood lookup does not reproduce the direct projection")
  cat("  VERIFIED: the lookup is exact.\n")
  rm(slow, fast); gc(verbose = FALSE)
}

# ================================================================ gate ======
fz <- make_O_self_featurizer(pulls, nb = nb, q_sorted = q_sorted,
                             threshold = THR, rstar = RSTAR, seed = SEED)

# screen_X: one n x p matrix, needed only for the DESCRIPTIVE per-feature
# screen. Built on an all-rows reference, which is leaky -- as scr$max_auc
# already is in the standing gate (utils.R:3731). The verdict reads single_oof.
message("building screen_X on an all-rows reference (descriptive only) ...")
flat <- fz(train_idx = seq_along(IDS), ids = IDS, fold_tag = "ALLROWS")
message(sprintf("  %s", flat$diagnostics$note))

run_stage <- function(reps) {
  cohort_gate_nested(
    featurize = fz, ids = IDS, group = GROUP, family = "O_self", label = "cohort",
    k = K, reps = reps, n_perm = N_PERM, perm_scheme = "within_fold",
    screen_X = flat$X, seed = SEED,
    fail_auc = FAIL_AUC, fail_auc_shrunk = FAIL_AUC_N,
    fail_single_feature_auc = FAIL_SF, conditional_auc = COND_AUC,
    cache_dir = CACHE, n_cores = NCORE, strict_p_names = TRUE)
}

cat("\n=============== STAGE 1: reps = 2 ===============\n")
g <- run_stage(2L)
thr_eff <- min(FAIL_AUC, FAIL_AUC_N)
margin  <- abs(g$auc - thr_eff)
need    <- 3 * g$sd_rep / sqrt(2)
cat(sprintf("\n  AUC %.4f | binding threshold %.4f | margin %.4f vs 3*sd/sqrt(2) = %.4f\n",
            g$auc, thr_eff, margin, need))
stage <- 1L
if (margin <= need) {
  cat("  margin is inside the noise -> STAGE 2\n")
  cat("\n=============== STAGE 2: reps = 5 ===============\n")
  g <- run_stage(5L); stage <- 2L
} else {
  cat("  margin clears the noise -> verdict recorded at stage 1\n")
}

# ============================================================= registry =====
row <- tibble(
  timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  family = "O_self", label = "cohort",
  description = sprintf("transport, 11 self features on a per-fold reference (thr %.2f, top_k %d)",
                        THR, TOPK),
  n = g$n, n_features = g$n_features, n_pos = g$n_pos,
  auc = round(g$auc, 4), ci_lo = round(g$ci_lo, 4), ci_hi = round(g$ci_hi, 4),
  p_perm = signif(g$p_perm, 3), mc_se = signif(g$mc_se, 3),
  null_mean = round(g$null_mean, 4),
  max_feature = g$max_feature, max_feature_auc = round(g$max_feature_auc, 4),
  max_feature_p = signif(g$max_feature_p, 3),
  null_max_q95 = round(g$null_max_q95, 4),
  single_oof = round(g$single_oof, 4),
  single_raw = g$single_raw, single_fwer = g$single_fwer, single_fail = g$single_fail,
  verdict = g$verdict, target = NA_character_, calibrated = NA,
  reason = g$reason, k = g$k, reps = g$reps, n_perm = g$n_perm,
  perm_reps = g$perm_reps, seed = g$seed,
  # the field that stops a nested AUC being read against a non-nested threshold
  estimator = g$estimator, sd_rep = round(g$sd_rep, 4),
  perm_scheme = g$perm_scheme, fail_auc_shrunk = round(FAIL_AUC_N, 4),
  stage = stage)

prev <- prev %>% filter(!(paste(family, label) %in% paste(row$family, row$label)))
reg  <- bind_rows(prev %>% mutate(across(everything(), as.character)),
                  row  %>% mutate(across(everything(), as.character)))
num <- c("n","n_features","n_pos","auc","ci_lo","ci_hi","p_perm","mc_se","null_mean",
         "single_oof","max_feature_auc","max_feature_p","null_max_q95",
         "k","reps","n_perm","perm_reps","seed","sd_rep","fail_auc_shrunk","stage")
reg <- reg %>%
  mutate(across(any_of(num), as.numeric),
         across(any_of(c("single_raw","single_fwer","single_fail","calibrated")), as.logical)) %>%
  arrange(match(family, c("T","D","depth","V","J","K3","N","N_noraw",
                          "P","P_abs","P_rare","O_self","O_land","ALL")), label)
write_csv(reg, REG)

DETF <- file.path(OUT, "family_O_gate_detail.rds")
prev_det <- if (file.exists(DETF)) readRDS(DETF) else list()
saveRDS(modifyList(prev_det, list(O_self = g, screen = flat)), DETF)

# ============================================================== report ======
cat("\n================ G7 / FAMILY O GATE ================\n")
cat(sprintf("  O_self  %d feat | n %d | NESTED AUC %.4f [%.3f, %.3f] | p %.3g\n",
            g$n_features, g$n, g$auc, g$ci_lo, g$ci_hi, g$p_perm))
cat(sprintf("          single in-fold %.4f | sd_rep %.4f | stage %d | reps %d\n",
            g$single_oof, g$sd_rep, stage, g$reps))
cat(sprintf("          thresholds: pre-registered %.2f, shrinkage-corrected %.4f\n",
            FAIL_AUC, FAIL_AUC_N))
cat(sprintf("  VERDICT: %s\n          %s\n", g$verdict, g$reason))

cat("\n---- per-fold reference stability (G17 / the verification list) ----\n")
fd <- bind_rows(lapply(names(g$fold_diagnostics), function(nm) {
  d <- g$fold_diagnostics[[nm]]
  tibble(fold = nm, n_train = d$n_train, n_ref_nodes = d$n_ref_nodes,
         n_ref_edges = d$n_ref_edges, n_components = d$n_components,
         K = d$K, K_giant = d$K_giant, n_other = d$n_other, m = d$m,
         frac_far = d$frac_far, proj_rate = d$proj_rate,
         mass_unmatched = d$median_mass_unmatched, secs = d$secs)
}))
print(as.data.frame(fd %>% mutate(across(where(is.numeric), ~round(.x, 4)))))
write_csv(fd, file.path(OUT, "family_O_fold_diagnostics.csv"))

rng <- function(z) if (all(is.finite(z))) max(z)/min(z) else NA_real_
cat(sprintf("\n  n_ref_nodes range %.2fx (G17 wants < 2x)\n", rng(fd$n_ref_nodes)))
cat(sprintf("  m = K_giant/n_other range %.2fx (G17 wants < 2x)\n", rng(fd$m)))
cat(sprintf("  frac_far max %.4f (every fold must stay under 0.50)\n", max(fd$frac_far)))
cat(sprintf("  median mass_unmatched max %.4f (G6 wants <= 0.25)\n", max(fd$mass_unmatched)))
g17 <- rng(fd$m) < 2 && rng(fd$n_ref_nodes) < 2
g6  <- max(fd$mass_unmatched) <= 0.25
g5f <- max(fd$frac_far) <= 0.50
cat(sprintf("\n  G17 fold stability  %s\n  G6  coverage        %s\n  G5' per-fold geom   %s\n",
            if (g17) "OK" else "VIOLATED",
            if (g6) "OK" else "VIOLATED -- the arm is not reportable",
            if (g5f) "OK" else "VIOLATED"))

if (identical(g$verdict, "FAIL")) {
  cat("\n  No outcome AUC is computed for a failed family.\n")
  cat("  Computing one and caveating it is how 0.808 happened.\n")
  cat("  O_land is NOT run: it was pre-registered to run only if O_self passes.\n")
} else {
  cat(sprintf("\n  O_self is %s. O_land may now run (pre-stated to FAIL on reference\n", g$verdict))
  cat("  composition at 74% Sigdel; per G8 that FAIL is uninformative).\n")
}
cat("\nwrote cohort_gate_registry.csv, family_O_gate_detail.rds,\n")
cat("      family_O_fold_diagnostics.csv\n")
flush(stdout())
