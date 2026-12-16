#!/usr/bin/env Rscript
# =============================================================================
# 39_gate_O_land.R -- Phase 2, family O_land through the NESTED cohort gate.
#
# O_land runs ONLY because O_self PASSED. That precondition is asserted from
# the registry, not assumed.
#
# PRE-STATED, in config frozen_spec.transport$o_land_prestated:
#   "fail_on_reference_composition_uninformative"
# The nested training fold is 80% of 151 Sigdel + 80% of 54 Sanders = 74%
# Sigdel, so a "distance from me to the training patients" feature is
# mechanically smaller for a Sigdel patient for a reason about cohort SIZES.
# Under G8 a FAIL here is uninformative about repertoire geometry.
#
# WHY IT IS RUN RATHER THAN ASSERTED. Phase 4b put six pre-stated expectations
# on the record and two did not land: one direction was refuted outright, and
# in the one that was half right the mechanism named was a composition/depth
# story that turned out to operate by a different route entirely. G8 is a
# composition argument of that same class, so it is measured. The run also
# answers the question the assertion cannot: a PASS would mean the composition
# argument is wrong and the arm is usable.
#
# G8 IS TESTED DIRECTLY, not just invoked. The featurizer returns the full
# patient-to-patient OT matrix, which is label-free, and the cohort-composition
# analysis runs AFTERWARDS, outside the gate, because the cohort label IS the
# gate's label and assert_featurize_blind() forbids it in the closure.
#
# Usage: Rscript scripts/39_gate_O_land.R [n_perm]
#        O_LAND_PROBE=1  build one fold, time the transport, extrapolate, exit
#        O_LAND_BATCH=n  Sinkhorn batch size (default 256)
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
BATCH  <- as.integer(Sys.getenv("O_LAND_BATCH", "256"))
PROBE  <- nzchar(Sys.getenv("O_LAND_PROBE", ""))
OUT    <- "output/Summaries/Gates"
REG    <- file.path(OUT, "cohort_gate_registry.csv")
CACHE  <- "output/Objects/NestedCache/O_land"
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

cfg <- yaml::read_yaml("config/config.yml")
tr  <- cfg$frozen_spec$transport
gc0 <- cfg$frozen_spec$cohort_gate
TOPK <- 500L
THR  <- tr$graph_threshold
PTHR <- tr$projection_threshold
FAIL_AUC <- gc0$fail_auc; FAIL_SF <- gc0$fail_single_feature_auc
COND_AUC <- gc0$conditional_auc; K <- gc0$k
NFEAT_EXPECT <- tr$o_land_n_features
stopifnot("frozen_spec declares 12 O_land features" = NFEAT_EXPECT == 12L)

# ======================================================= preconditions ======
ab <- file.path(OUT, sprintf("phase2_abortB_top%d_t%03d.rds", TOPK, round(THR*100)))
AB <- readRDS(ab)
if (!identical(AB$verdict, "CLEAR")) stop("abort B' is not CLEAR.")
if (!isTRUE(AB$rule_satisfied)) stop("abort B' cleared on a partition failing r*.")
RSTAR <- AB$rstar

g9f <- file.path(OUT, "g9_nested_calibration.rds")
G9  <- readRDS(g9f)
if (!identical(G9$g9, "PASS")) stop("G9 is '", G9$g9, "'.")
FAIL_AUC_N <- G9$fail_auc_nested

prev <- read_csv(REG, col_types = cols(.default = col_character()))
cal  <- prev %>% filter(!is.na(target), target != "NA")
if (!all(as.logical(cal$calibrated)))
  stop("CALIBRATION FAILED in the standing registry.")
# --- the precondition that makes this arm eligible at all ---
osf <- prev %>% filter(family == "O_self", label == "cohort")
if (nrow(osf) != 1L)
  stop("O_self has no registry row. O_land runs only if O_self passes.")
if (!identical(osf$verdict[1], "PASS"))
  stop("O_self verdict is '", osf$verdict[1],
       "'. O_land was pre-registered to run only on an O_self PASS.")
message(sprintf("O_self PASS at nested AUC %s -> O_land is eligible", osf$auc[1]))
message(sprintf("G9 PASS: shrinkage %.4f -> thresholds %.2f and %.4f",
                G9$shrinkage_hat, FAIL_AUC, FAIL_AUC_N))

# --- epsilon, fixed once from the all-data reference ---
epsf <- "output/Objects/o_land_epsilon.rds"
if (!file.exists(epsf))
  stop("epsilon has not been derived. Run scripts/39a_o_land_epsilon.R first.")
EP  <- readRDS(epsf)
EPS <- EP$epsilon
stopifnot("epsilon must clear the underflow guard" = EPS >= EP$guard,
          "epsilon must come from the operative rung" =
            EP$top_k == TOPK && isTRUE(all.equal(EP$threshold, THR)))
message(sprintf("epsilon %.4f (= 0.05 x median positive cost %g); guard %.6f; K %d",
                EPS, EP$med_positive, EP$guard, EP$K))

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
pulls <- pulls[IDS]
q_sorted <- sort(unique(unlist(lapply(pulls, function(p) p$seqs), use.names = FALSE)))
q_sorted <- q_sorted[grepl(tr$seq_filter, q_sorted)]

NBF <- sprintf("output/Objects/family_O_neighbourhood_top%d_p%03d.rds",
               TOPK, round(PTHR * 100))
if (!file.exists(NBF)) stop("the query neighbourhood is missing: ", NBF)
nb <- readRDS(NBF)
stopifnot(nb$n == length(q_sorted), isTRUE(all.equal(nb$threshold, PTHR)))
message(sprintf("units %d (%d Sanders / %d Sigdel) | union %s seqs | nb %s edges",
                length(IDS), sum(GROUP == 0), sum(GROUP == 1),
                format(length(q_sorted), big.mark = ","),
                format(nb$n_edges, big.mark = ",")))

fz <- make_O_land_featurizer(pulls, nb = nb, q_sorted = q_sorted,
                             epsilon = EPS, threshold = THR, rstar = RSTAR,
                             seed = SEED, batch_size = BATCH)

# =============================================== probe: measure, not guess ===
if (PROBE) {
  cat("\n=============== PROBE: one fold, real timing ===============\n")
  fo  <- make_cv_folds(GROUP, "repeated_stratified_kfold", k = K, reps = 1L, seed = SEED)
  tri <- which(fo$assignments[[1]] != 1L)
  in_ref <- logical(length(q_sorted))
  qpos <- lapply(pulls, function(p) match(p$seqs, q_sorted))
  names(qpos) <- names(pulls)
  for (s in IDS[tri]) in_ref[qpos[[s]]] <- TRUE
  t0 <- proc.time()[3]
  ref <- build_fold_reference(q_sorted[in_ref], threshold = THR,
                              rstar = RSTAR, seed = SEED)
  t_ref <- proc.time()[3] - t0
  cat(sprintf("  reference: %s nodes | K %s | m %.2f | frac_far %.4f | %.1f min\n",
              format(ref$n_nodes, big.mark = ","), format(ref$K, big.mark = ","),
              ref$m, ref$frac_far, t_ref / 60))
  cat(sprintf("  epsilon %.4f vs this fold's guard %.6f\n", EPS, max(ref$C) / 700))
  node_of <- project_from_neighbourhood(nb, in_ref)
  A <- lapply(IDS, function(s) o_mass_vector(pulls[[s]]$counts,
                                             node_of[qpos[[s]]], ref))
  names(A) <- IDS
  cat(sprintf("  patients with zero matched mass: %d\n",
              sum(vapply(A, is.null, logical(1)))))
  # cohort-STRATIFIED subsample: the first 54 ids are all Sanders, so
  # seq_len(NP) would time one cohort only and convergence may differ by cohort.
  NP  <- 48L
  sub <- c(IDS[GROUP == 0L][seq_len(NP / 2)], IDS[GROUP == 1L][seq_len(NP / 2)])
  cat(sprintf("\n  timing %d patients (%d/%d Sanders/Sigdel, %d pairs) at batch_size %d ...\n",
              NP, NP / 2, NP / 2, choose(NP, 2), BATCH))
  t1 <- proc.time()[3]
  nnc <- 0L
  Dp <- withCallingHandlers(
    as.matrix(immNephila::cohort_ot_matrix(
      A[sub], ref$C, method = "sinkhorn", epsilon = EPS,
      max_iter = 5000L, debias = TRUE, parallel = FALSE,
      batch_size = BATCH, tol = 1e-6)),
    warning = function(w) {
      if (grepl("did not converge", conditionMessage(w))) {
        nnc <<- nnc + 1L; invokeRestart("muffleWarning") }})
  t_ot <- proc.time()[3] - t1
  np   <- choose(NP, 2)
  full <- choose(length(IDS), 2)
  per  <- t_ot / np
  cat(sprintf("  %.1f s for %d pairs -> %.4f s/pair | unconverged batches %d\n",
              t_ot, np, per, nnc))
  cat(sprintf("  distance summary: min %.5g med %.5g max %.5g | any negative %s\n",
              min(Dp[upper.tri(Dp)]), median(Dp[upper.tri(Dp)]),
              max(Dp[upper.tri(Dp)]), any(Dp[upper.tri(Dp)] < 0)))
  # debias = TRUE costs n self-solves on top of the pairs, so the per-pair
  # figure above absorbs 48 self-solves that the full run spreads over 20,910
  # pairs instead of 1,128. The extrapolation is therefore an OVER-estimate.
  est_ot  <- per * full
  est_fold <- t_ref + est_ot
  cat(sprintf("\n  EXTRAPOLATION to %s pairs: OT %.1f min | fold %.1f min (over-estimate)\n",
              format(full, big.mark = ","), est_ot / 60, est_fold / 60))
  cat(sprintf("  stage 1 (reps 2, k 5) = 10 folds -> %.1f h\n", 10 * est_fold / 3600))
  cat(sprintf("  stage 2 (reps 5, k 5) = 25 folds -> %.1f h total\n",
              25 * est_fold / 3600))
  cat("\n  PROBE ONLY: nothing was written. Set O_LAND_PROBE= to run the gate.\n")
  flush(stdout()); quit(save = "no", status = 0)
}

# ================================================================ gate ======
message("building screen_X on an all-rows reference (descriptive only) ...")
flat <- fz(train_idx = seq_along(IDS), ids = IDS, fold_tag = "ALLROWS")
message(sprintf("  %s", flat$diagnostics$note))
stopifnot("the featurizer must return the 12 pre-registered columns" =
            ncol(flat$X) == NFEAT_EXPECT)

run_stage <- function(reps) {
  cohort_gate_nested(
    featurize = fz, ids = IDS, group = GROUP, family = "O_land", label = "cohort",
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
  family = "O_land", label = "cohort",
  description = sprintf("transport, 12 order statistics of the OT distance vector to training patients (thr %.2f, top_k %d, eps %.3f)",
                        THR, TOPK, EPS),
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
saveRDS(modifyList(prev_det, list(O_land = g, O_land_screen = flat)), DETF)

# ============================================================== report ======
cat("\n================ G7 / G8 -- FAMILY O_land ================\n")
cat(sprintf("  O_land  %d feat | n %d | NESTED AUC %.4f [%.3f, %.3f] | p %.3g\n",
            g$n_features, g$n, g$auc, g$ci_lo, g$ci_hi, g$p_perm))
cat(sprintf("          single in-fold %.4f | sd_rep %.4f | stage %d | reps %d\n",
            g$single_oof, g$sd_rep, stage, g$reps))
cat(sprintf("          thresholds: pre-registered %.2f, shrinkage-corrected %.4f\n",
            FAIL_AUC, FAIL_AUC_N))
cat(sprintf("  VERDICT: %s\n          %s\n", g$verdict, g$reason))

cat("\n---- per-fold stability (G17) and geometry ----\n")
fd <- bind_rows(lapply(names(g$fold_diagnostics), function(nm) {
  d <- g$fold_diagnostics[[nm]]
  tibble(fold = nm, n_train = d$n_train, n_ref_nodes = d$n_ref_nodes,
         K = d$K, K_giant = d$K_giant, n_other = d$n_other, m = d$m,
         frac_far = d$frac_far, proj_rate = d$proj_rate,
         n_not_converged = d$n_not_converged,
         secs_ref = d$secs_ref, secs_ot = d$secs_ot)
}))
print(as.data.frame(fd %>% mutate(across(where(is.numeric), ~round(.x, 4)))))
write_csv(fd, file.path(OUT, "family_O_land_fold_diagnostics.csv"))
rng <- function(z) if (all(is.finite(z))) max(z)/min(z) else NA_real_
cat(sprintf("\n  n_ref_nodes range %.2fx | m range %.2fx (G17 wants < 2x)\n",
            rng(fd$n_ref_nodes), rng(fd$m)))
cat(sprintf("  frac_far max %.4f (every fold under 0.50)\n", max(fd$frac_far)))
cat(sprintf("  unconverged Sinkhorn batches, total %d\n", sum(fd$n_not_converged)))

# ======================= G8 TESTED, not merely invoked =====================
# The composition claim is that a Sigdel patient is mechanically closer to the
# training set because the training set is 74% Sigdel. That is a statement
# about WHO the neighbours are, and it is checkable directly.
cat("\n================ G8: is composition the mechanism? ================\n")
cat("The pre-stated reason for a FAIL is cohort composition, not geometry.\n")
cat("These probes read the per-fold OT matrix, which the featurizer returns\n")
cat("label-free; the cohort label enters only here, outside the gate.\n\n")
coh <- setNames(ifelse(GROUP == 1L, "Sigdel", "Sanders"), IDS)
probe <- bind_rows(lapply(names(g$fold_diagnostics), function(nm) {
  d <- g$fold_diagnostics[[nm]]
  if (is.null(d$D)) return(NULL)
  D <- d$D; trn <- d$train_ids
  tr_sig <- trn[coh[trn] == "Sigdel"]; tr_san <- trn[coh[trn] == "Sanders"]
  own <- vapply(IDS, function(s) {
    v <- D[s, setdiff(trn, s)]
    mean(coh[names(sort(v))[seq_len(min(5L, length(v)))]] == coh[s])
  }, numeric(1))
  d_sig <- vapply(IDS, function(s) mean(D[s, setdiff(tr_sig, s)]), numeric(1))
  d_san <- vapply(IDS, function(s) mean(D[s, setdiff(tr_san, s)]), numeric(1))
  tibble(fold = nm,
         frac_train_sigdel = length(tr_sig) / length(trn),
         own_cohort_in_5nn_sigdel = mean(own[coh == "Sigdel"]),
         own_cohort_in_5nn_sanders = mean(own[coh == "Sanders"]),
         auc_d_to_sigdel  = as.numeric(pROC::auc(pROC::roc(GROUP, d_sig,
                              direction = "<", levels = c(0, 1), quiet = TRUE))),
         auc_d_to_sanders = as.numeric(pROC::auc(pROC::roc(GROUP, d_san,
                              direction = "<", levels = c(0, 1), quiet = TRUE))),
         auc_difference   = as.numeric(pROC::auc(pROC::roc(GROUP, d_sig - d_san,
                              direction = "<", levels = c(0, 1), quiet = TRUE))))
}))
if (nrow(probe)) {
  print(as.data.frame(probe %>% mutate(across(where(is.numeric), ~round(.x, 4)))))
  write_csv(probe, file.path(OUT, "family_O_land_composition_probe.csv"))
  cat(sprintf("\n  training folds are %.1f%% Sigdel, as pre-stated (74%%)\n",
              100 * mean(probe$frac_train_sigdel)))
  cat(sprintf("  own cohort among the 5 nearest training patients:\n"))
  cat(sprintf("    a Sigdel patient  %.3f   a Sanders patient  %.3f   (0.5 = no clustering)\n",
              mean(probe$own_cohort_in_5nn_sigdel),
              mean(probe$own_cohort_in_5nn_sanders)))
  cat(sprintf("  mean distance to Sigdel training patients  -> cohort AUC %.4f\n",
              mean(probe$auc_d_to_sigdel)))
  cat(sprintf("  mean distance to Sanders training patients -> cohort AUC %.4f\n",
              mean(probe$auc_d_to_sanders)))
  cat(sprintf("  the DIFFERENCE of the two                  -> cohort AUC %.4f\n",
              mean(probe$auc_difference)))
  cat("\n  Read it this way: if the difference feature separates cohorts far\n")
  cat("  better than the 12 pre-registered order statistics do, then the\n")
  cat("  cohort signal is in WHICH patients are near, which the pre-registered\n")
  cat("  features deliberately discard by pooling over all training patients.\n")
}

if (identical(g$verdict, "FAIL")) {
  cat("\n  G8: this FAIL was pre-stated and is UNINFORMATIVE about repertoire\n")
  cat("  geometry. No outcome AUC is computed for a failed family.\n")
} else {
  cat("\n  O_land did NOT fail. The pre-stated composition argument is wrong,\n")
  cat("  and G8's 'uninformative' clause does not apply to a PASS.\n")
}
cat("\nwrote cohort_gate_registry.csv, family_O_gate_detail.rds,\n")
cat("      family_O_land_fold_diagnostics.csv, family_O_land_composition_probe.csv\n")
flush(stdout())
