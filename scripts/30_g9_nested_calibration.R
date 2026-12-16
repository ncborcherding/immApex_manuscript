#!/usr/bin/env Rscript
# =============================================================================
# 30_g9_nested_calibration.R -- G9.  BLOCKS EVERY NESTED VERDICT.
#
# A nested estimate is biased DOWNWARD: 164 training rows instead of 205, and a
# noisier per-fold basis.  For a predictive claim that is conservative.  For a
# CONTAMINATION GATE IT IS ANTI-CONSERVATIVE -- it makes FAIL harder to reach,
# so a contaminated family can clear 0.70 purely because the estimator was
# weaker.  Applying 0.70 unchanged is the failure mode that lets family O
# through.  This script measures the shrinkage before family O is judged.
#
# Three brackets, each a nested run AND a non-nested comparator ON THE SAME
# FEATURE DEFINITION at the same k, reps and seed, so the difference isolates
# the ESTIMATOR rather than the feature recipe:
#
#   V    vocabulary from training rows only, then CLR   -- must still FAIL
#   K3   3-mer vocabulary from training rows            -- must still PASS
#   NPCA family N through a per-fold PCA                -- THE MISSING BRACKET
#
# WHY NPCA EXISTS.  The two real brackets sit at ~0.99 and ~0.50, and V is so
# far above threshold that it bounds shrinkage only weakly.  No family in this
# registry can be nested NEAR 0.70 -- except family N, which landed at 0.7201.
# Injecting a synthetic cross-patient fitted step into family N (per-fold PCA,
# no biology) measures the nested-vs-non-nested gap RIGHT AT THRESHOLD, which
# is the only place the number matters.
#
# A CORRECTION TO THE PLAN'S FORMULA.  P2.7 wrote
#     shrinkage_hat = max(0, 0.9951 - auc_nested(V))
# but 0.9951 was measured with a COHORT-SPLIT vocabulary (genes present in >=50%
# of samples in BOTH cohorts), which uses the label the gate is trying to
# recover and so cannot be a nested featurizer.  The nested V here selects its
# vocabulary on POOLED training prevalence.  Comparing a pooled-vocabulary
# nested AUC against a cohort-split non-nested AUC conflates the estimator
# change with a definition change.  Both are reported; the SHRUNK THRESHOLD USES
# THE LARGER (more conservative) estimate.
#
# Usage: Rscript scripts/30_g9_nested_calibration.R [reps] [n_perm]
#        G9_ONLY=V,NPCA to run a subset
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(glmnet)
  library(pROC); library(tibble); library(yaml); library(digest)
})
source("R/core/utils.R")
source("R/pipeline/06c_increment.R")   # auc_by_rep
source("R/core/gate_nested.R")

a      <- commandArgs(trailingOnly = TRUE)
REPS   <- if (length(a) >= 1) as.integer(a[1]) else 5L
N_PERM <- if (length(a) >= 2) as.integer(a[2]) else 200L
SEED   <- 42L
NCORE  <- max(1L, min(20L, parallel::detectCores() - 2L))
OUT    <- "output/Summaries/Gates"
CACHE  <- "output/Objects/NestedCache"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

cfg  <- yaml::read_yaml("config/config.yml")
gcfg <- cfg$frozen_spec$cohort_gate %||% list()
FAIL_AUC <- gcfg$fail_auc %||% 0.70
FAIL_SF  <- gcfg$fail_single_feature_auc %||% 0.70
COND_AUC <- gcfg$conditional_auc %||% 0.60
K        <- gcfg$k %||% 5L

# ---------------------------------------------------------------- units ------
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L, nrow(sig) == 151L)
IDS   <- c(san$sample_id, sig$sample_id)
GROUP <- c(rep(0L, nrow(san)), rep(1L, nrow(sig)))
stopifnot(!anyDuplicated(IDS))
message(sprintf("units: %d (Sanders %d / Sigdel %d) | k=%d reps=%d n_perm=%d cores=%d",
                length(IDS), sum(GROUP == 0), sum(GROUP == 1), K, REPS, N_PERM, NCORE))

# ================================================== featurizer factories ====
# Each is built by a FACTORY so its closure is a function-call environment and
# assert_featurize_blind()'s closure scan can actually run. A featurizer defined
# at top level would have globalenv() as its closure, where GROUP legitimately
# lives, and only its formals could be checked.

# ---- V: pooled training prevalence, then CLR --------------------------------
make_V_feat <- function(FR) {
  function(train_idx, ids, fold_tag) {
    prev <- colMeans(FR[train_idx, , drop = FALSE] > 0)
    voc  <- which(prev >= 0.5)
    M    <- FR[, voc, drop = FALSE]
    M    <- M / rowSums(M)
    # pseudo-count from TRAINING rows only
    tp   <- M[train_idx, , drop = FALSE]
    eps  <- min(tp[tp > 0]) / 2
    M[M <= 0] <- eps
    X <- log(M) - rowMeans(log(M))          # CLR
    rownames(X) <- ids; colnames(X) <- colnames(FR)[voc]
    list(X = X, p_names = colnames(X),
         diagnostics = list(n_voc = length(voc),
                            note = sprintf("%d genes", length(voc))))
  }
}

# ---- K3: 3-mer vocabulary from training rows, renormalised ------------------
make_K3_feat <- function(XK) {
  function(train_idx, ids, fold_tag) {
    prev <- colMeans(XK[train_idx, , drop = FALSE] > 0)
    voc  <- which(prev >= 0.5)
    M    <- XK[, voc, drop = FALSE]
    rs   <- rowSums(M); rs[rs <= 0] <- 1
    M    <- M / rs
    rownames(M) <- ids; colnames(M) <- colnames(XK)[voc]
    list(X = M, p_names = colnames(M),
         diagnostics = list(n_voc = length(voc),
                            note = sprintf("%d 3-mers", length(voc))))
  }
}

# ---- NPCA: family N through a PCA fitted on training rows only -------------
make_NPCA_feat <- function(XN, npc = 10L) {
  function(train_idx, ids, fold_tag) {
    tr  <- XN[train_idx, , drop = FALSE]
    med <- apply(tr, 2, function(z) stats::median(z[is.finite(z)]))
    med[!is.finite(med)] <- 0
    Z <- XN
    for (j in seq_len(ncol(Z))) Z[!is.finite(Z[, j]), j] <- med[j]
    tr <- Z[train_idx, , drop = FALSE]
    mu <- colMeans(tr)
    sv <- apply(tr, 2, stats::sd); sv[!is.finite(sv) | sv < 1e-12] <- 1
    trs <- sweep(sweep(tr, 2, mu, "-"), 2, sv, "/")
    pc  <- stats::prcomp(trs, center = FALSE, scale. = FALSE)
    kk  <- min(npc, ncol(pc$rotation))
    Zs  <- sweep(sweep(Z, 2, mu, "-"), 2, sv, "/")
    X   <- Zs %*% pc$rotation[, seq_len(kk), drop = FALSE]
    colnames(X) <- paste0("PC", seq_len(kk)); rownames(X) <- ids
    list(X = X, p_names = colnames(X),
         diagnostics = list(
           var_explained = sum(pc$sdev[seq_len(kk)]^2) / sum(pc$sdev^2),
           note = sprintf("%d PCs, %.1f%% var", kk,
                          100 * sum(pc$sdev[seq_len(kk)]^2) / sum(pc$sdev^2))))
  }
}

# ================================================================= inputs ====
# V gene fractions over EVERY gene, no selection. Selection is the featurizer's
# job and must happen inside the fold. Built without the cohort label.
build_gene_fracs <- function(gene_col = "v") {
  D   <- readRDS("output/Objects/Features/vjl_counts.rds")
  agg <- as.data.table(D$agg)
  agg[, sid := ifelse(cohort == "Sanders", sub("-EV$", "", sample_id),
                      sub("_D0$", "", sample_id))]
  agg <- agg[sid %in% IDS]
  b <- agg[, .(n = sum(n)), by = c("sid", gene_col)]
  b[, frac := n / sum(n), by = sid]
  M <- dcast(b, as.formula(paste("sid ~", gene_col)), value.var = "frac", fill = 0)
  FRm <- as.matrix(M[, -1]); rownames(FRm) <- M$sid
  ord <- match(IDS, rownames(FRm)); stopifnot(!anyNA(ord))
  FRm[ord, , drop = FALSE]
}

BR <- list()
ONLY <- Sys.getenv("G9_ONLY", "")

BR$V <- list(
  desc = "V-gene usage, vocabulary from training rows, CLR",
  target = "FAIL", registry_nonnested = 0.9951, n_perm = N_PERM,
  strict = FALSE,
  make = function() make_V_feat(build_gene_fracs("v")))

BR$K3 <- list(
  desc = "CDR3 3-mers, vocabulary from training rows",
  target = "PASS", registry_nonnested = 0.4973,
  n_perm = max(50L, N_PERM %/% 4L), strict = FALSE,
  make = function() {
    d <- readRDS("output/Objects/Features/kmer3_trimmed.rds")
    ord <- match(IDS, d$ids); stopifnot(!anyNA(ord))
    make_K3_feat(d$X[ord, , drop = FALSE])
  })

BR$NPCA <- list(
  desc = "family N through a per-fold PCA (synthetic fitted step)",
  target = NA_character_, registry_nonnested = 0.7201, n_perm = N_PERM,
  strict = TRUE,
  make = function() {
    d <- readRDS("output/Objects/Features/family_N.rds")
    ord <- match(IDS, d$ids); stopifnot(!anyNA(ord))
    make_NPCA_feat(d$X[ord, , drop = FALSE], npc = 10L)
  })

if (nzchar(ONLY)) BR <- BR[strsplit(ONLY, ",")[[1]]]

# =================================================================== run =====
res <- list()
for (nm in names(BR)) {
  sp <- BR[[nm]]
  cat(sprintf("\n================ bracket %s ================\n%s\n", nm, sp$desc))
  fz <- sp$make()

  # ---- non-nested comparator: the SAME recipe with every row as training ----
  # This is the leaky version on purpose. It is the comparator that isolates the
  # estimator: identical features, identical k/reps/seed, one global fit.
  flat <- fz(train_idx = seq_along(IDS), ids = IDS, fold_tag = "ALLROWS")
  message(sprintf("  non-nested comparator: %d features (%s)",
                  length(flat$p_names), flat$diagnostics$note))
  gn <- cohort_gate(flat$X, GROUP, family = paste0(nm, "_flat"), label = "cohort",
                    k = K, reps = REPS, n_perm = sp$n_perm, perm_reps = 5L,
                    seed = SEED, fail_auc = FAIL_AUC,
                    fail_single_feature_auc = FAIL_SF,
                    conditional_auc = COND_AUC, n_cores = NCORE)
  message(sprintf("  -> non-nested AUC %.4f [%.3f, %.3f] p=%.3g | %s",
                  gn$auc, gn$ci_lo, gn$ci_hi, gn$p_perm, gn$verdict))

  # ---- nested ---------------------------------------------------------------
  gs <- cohort_gate_nested(
          featurize = fz, ids = IDS, group = GROUP,
          family = paste0(nm, "_nested"), label = "cohort",
          k = K, reps = REPS, n_perm = sp$n_perm,
          perm_scheme = "within_fold",
          screen_X = flat$X,            # descriptive only; verdict reads single_oof
          seed = SEED, fail_auc = FAIL_AUC,
          fail_single_feature_auc = FAIL_SF, conditional_auc = COND_AUC,
          cache_dir = file.path(CACHE, nm), n_cores = NCORE,
          strict_p_names = sp$strict)
  message(sprintf("  -> NESTED AUC %.4f [%.3f, %.3f] p=%.3g | single %.3f | sd_rep %.4f | %s",
                  gs$auc, gs$ci_lo, gs$ci_hi, gs$p_perm, gs$single_oof,
                  gs$sd_rep, gs$verdict))

  res[[nm]] <- list(bracket = nm, desc = sp$desc, target = sp$target,
                    nonnested = gn, nested = gs,
                    registry_nonnested = sp$registry_nonnested,
                    shrink_clean = gn$auc - gs$auc,
                    shrink_vs_registry = sp$registry_nonnested - gs$auc,
                    target_ok = if (is.na(sp$target)) NA
                                else identical(gs$verdict, sp$target))
}

# ================================================================ verdict ====
cat("\n==================== G9 CALIBRATION ====================\n")
cat(sprintf("%-6s %-9s %-9s %-9s %-9s %-9s %-7s %s\n", "brack", "registry",
            "non-nest", "NESTED", "shrink", "sd_rep", "target", "verdict"))
for (nm in names(res)) {
  r <- res[[nm]]
  cat(sprintf("%-6s %-9.4f %-9.4f %-9.4f %-+9.4f %-9.4f %-7s %s%s\n", nm,
              r$registry_nonnested, r$nonnested$auc, r$nested$auc,
              r$shrink_clean, r$nested$sd_rep,
              ifelse(is.na(r$target), "-", r$target), r$nested$verdict,
              if (is.na(r$target_ok)) "" else if (r$target_ok) "  OK" else "  *** MISMATCH ***"))
}

# shrinkage_hat: the plan's formula and the clean one, larger (more
# conservative) wins. Only brackets ABOVE threshold inform a downward
# correction of a FAIL threshold; a bracket at 0.50 cannot.
infor <- Filter(function(r) r$nested$auc >= 0.60, res)
cand <- unlist(lapply(infor, function(r)
  c(clean = max(0, r$shrink_clean), registry = max(0, r$shrink_vs_registry))))
shrink_hat <- if (length(cand)) max(cand, na.rm = TRUE) else 0
fail_auc_nested <- FAIL_AUC - shrink_hat

cat(sprintf("\n  informative brackets (nested AUC >= 0.60): %s\n",
            if (length(infor)) paste(names(infor), collapse = ", ") else "none"))
if (length(cand)) {
  cat("  shrinkage candidates:\n")
  for (i in seq_along(cand))
    cat(sprintf("    %-18s %+.4f\n", names(cand)[i], cand[i]))
}
cat(sprintf("\n  shrinkage_hat                   %.4f  (max, most conservative)\n", shrink_hat))
cat(sprintf("  fail_auc                        %.2f   (pre-registered)\n", FAIL_AUC))
cat(sprintf("  fail_auc_nested                 %.4f  (0.70 - shrinkage_hat)\n", fail_auc_nested))
cat("  Family O FAILS if EITHER threshold fires. Both go in `reason`.\n")

ok_V  <- if (!is.null(res$V))  isTRUE(res$V$target_ok)  else NA
ok_K3 <- if (!is.null(res$K3)) isTRUE(res$K3$target_ok) else NA
g9 <- if (isTRUE(ok_V) && isTRUE(ok_K3)) "PASS" else
      if (is.na(ok_V) || is.na(ok_K3)) "INCOMPLETE" else "FAIL"
cat(sprintf("\n  G9: %s", g9))
if (identical(g9, "PASS")) {
  cat("  -- nested-V still FAILS and nested-K3 still PASSES.\n")
  cat("     Nested verdicts are readable.\n")
} else if (identical(g9, "FAIL")) {
  cat("  -- THE NESTED ESTIMATOR DOES NOT REPRODUCE A KNOWN VERDICT.\n")
  cat("     G9 blocks every nested verdict. Family O is not gated.\n")
} else {
  cat("  -- run both V and K3 brackets before reading any nested verdict.\n")
}

saveRDS(list(brackets = res, shrinkage_hat = shrink_hat,
             fail_auc = FAIL_AUC, fail_auc_nested = fail_auc_nested,
             g9 = g9, k = K, reps = REPS, n_perm = N_PERM, seed = SEED),
        file.path(OUT, "g9_nested_calibration.rds"))
write_csv(bind_rows(lapply(res, function(r) tibble(
  bracket = r$bracket, desc = r$desc,
  registry_nonnested = r$registry_nonnested,
  auc_nonnested = round(r$nonnested$auc, 4), auc_nested = round(r$nested$auc, 4),
  shrink_clean = round(r$shrink_clean, 4),
  shrink_vs_registry = round(r$shrink_vs_registry, 4),
  sd_rep = round(r$nested$sd_rep, 4),
  single_oof_nested = round(r$nested$single_oof, 4),
  p_nested = signif(r$nested$p_perm, 3),
  n_features_nested = r$nested$n_features,
  p_names_vary = isTRUE(r$nested$p_names_vary),
  verdict_nonnested = r$nonnested$verdict, verdict_nested = r$nested$verdict,
  target = r$target, target_ok = r$target_ok))),
  file.path(OUT, "g9_nested_calibration.csv"))
cat(sprintf("\nwrote %s\n     %s\n",
            file.path(OUT, "g9_nested_calibration.rds"),
            file.path(OUT, "g9_nested_calibration.csv")))
flush(stdout())
