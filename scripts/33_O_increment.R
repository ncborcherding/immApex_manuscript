#!/usr/bin/env Rscript
# =============================================================================
# 33_O_increment.R -- Phase 3, the outcome question for family O
#
#   Delta_O = C(depth + D + O) - C(depth + D)
#
# The SAME estimand as the topology and ESM increments, unchanged, so the three
# are comparable: MAXF 7, lambda.1se, alpha 0.5, k 5, reps 20, seed 42, and
# DEPTH_COLS prepended and UNPENALISED in both arms by construction.
# Family O enters as other_cols with topo_cols = character(0): it is not
# topology, so it gets no depth residualisation. Pattern: 18_esm_increment.R.
#
# ------------------------------------------------------------------ THE GAP --
# The plan's Phase 3 assumed a FIXED feature matrix. Family O has none: every
# feature is defined against a reference graph. So Phase 3 needs a decision the
# plan never made, and it is recorded here BEFORE the number exists.
#
# Three candidate references were measured. The criterion is abort B's own:
# frac_far <= 0.50, or the cost carries no geometry and the features are
# meaningless whatever their AUC.
#
#   (c) FIXED, external, Sanders-only       25,907 nodes  m 0.97  frac_far 0.7558
#       INADMISSIBLE. Cheapest and most comparable -- one build, a fixed
#       matrix, reps 20 for free -- and it fails outright. At the fixed r* a
#       3.6x smaller graph yields 689 communities against 349 islands and 98.2%
#       of finite costs are one value. Re-tuning r* to rescue it would be a
#       post-hoc cascade: change the reference, then change the resolution to
#       make the change work. Not done.
#
#   (a) NESTED, Sigdel-training only        55,995 nodes  m 2.46  frac_far 0.4948
#       Admissible by 0.005. Too close to the line to stake a verdict on.
#
#   (b) NESTED, Sanders + Sigdel-training   80,220 nodes  m 2.67  frac_far 0.4704
#       CHOSEN. Real margin under the line, and it sits almost exactly where
#       the GATED pipeline's fold references sat (75,551-76,197 nodes, m
#       2.50-2.73, frac_far 0.4646-0.4894), so the gated verdict transfers.
#       The 54 Sanders patients are not in the outcome unit and carry no Sigdel
#       outcome, so their sequences leak nothing; the Sigdel part is training
#       rows only. Costs 100 reference builds, run in parallel.
#
# PRE-STATED EXPECTATION, before the number exists: NO OUTCOME SIGNAL. A
# cohort-gate PASS says the features cannot separate the two cohorts. It says
# nothing about rejection. Delta_T was +0.0022 at p = 0.154 and Delta_E was
# null; nothing here predicts otherwise.
#
# Usage: Rscript scripts/33_O_increment.R [n_perm] [reps] [cores]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(glmnet); library(pROC); library(mgcv)
  library(parallel); library(digest); library(igraph); library(immApex)
  library(immNephila); library(tibble)
})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")
source("R/core/family_O.R")

a      <- commandArgs(trailingOnly = TRUE)
N_PERM <- if (length(a) >= 1) as.integer(a[1]) else 1000L
REPS   <- if (length(a) >= 2) as.integer(a[2]) else 20L
RCORE  <- if (length(a) >= 3) as.integer(a[3]) else 8L      # reference builds
PERM_REPS <- 5L; SEED <- 42L; MAXF <- 7L; N_BOOT <- 2000L
NCORE  <- max(1L, detectCores() - 2L)
THR    <- 0.30; PTHR <- 0.20; TOPK <- 500L; RSTAR <- 2.05353e-4
OUT    <- "output/Summaries/Gates"
RCACHE <- "output/Objects/OIncrementCache"
dir.create(RCACHE, recursive = TRUE, showWarnings = FALSE)

# ======================================================= preconditions ======
assert_gate_passed("O_self"); assert_gate_passed("depth"); assert_gate_passed("D")
for (bad in c("T", "N", "P", "P_abs", "P_rare", "V", "J")) {
  r <- tryCatch({ assert_gate_passed(bad); "ALLOWED" }, error = function(e) "blocked")
  if (!identical(r, "blocked")) stop("a FAILED family is not blocked: ", bad)
}
message("gate: O_self, depth, D eligible. T/N/P/P_abs/P_rare/V/J blocked.")
g9 <- readRDS(file.path(OUT, "g9_nested_calibration.rds"))
stopifnot("G9 must have passed" = identical(g9$g9, "PASS"))

# =============================================================== units ======
fr   <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig  <- fr$working; meta <- fr$meta
uni  <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
SAN  <- (uni %>% filter(tissue == "PBMC", timepoint == 0))$sample_id
stopifnot(length(SAN) == 54L, nrow(sig) == 151L)
df <- sig
y  <- as.integer(df$outcome == "NonStable")
message(sprintf("n = %d (%d events, %.1f%%) | no depth floor, so no outcome-selected subset",
                nrow(df), sum(y), 100 * mean(y)))
message(sprintf("features: %d depth (forced, unpenalised), %d family D, %d family O",
                length(meta$depth), length(meta$dfeat), length(O_SELF_NAMES)))

pull  <- readRDS("output/Objects/family_O_pull_top2000.rds")
pulls <- o_pull_topk(pull, TOPK)
names(pulls) <- vapply(pulls, function(p) p$sample_id, character(1))
VALID <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
q <- sort(unique(unlist(lapply(pulls, function(p) p$seqs), use.names = FALSE)))
q <- q[grepl(VALID, q)]
qpos <- lapply(pulls, function(p) match(p$seqs, q))
nb <- readRDS(sprintf("output/Objects/family_O_neighbourhood_top%d_p%03d.rds",
                      TOPK, round(PTHR * 100)))
stopifnot(nb$n == length(q))

# =========================================== nested references, in parallel ==
folds <- make_cv_folds(y, "repeated_stratified_kfold", k = 5, reps = REPS, seed = SEED)
jobs <- list()
for (r in seq_len(folds$reps)) {
  asg <- folds$assignments[[r]]
  for (kk in sort(unique(asg)))
    jobs[[length(jobs) + 1]] <- list(r = r, kk = kk, tr = which(asg != kk))
}
message(sprintf("\n%d nested references (k=5 x reps=%d) on %d cores ...",
                length(jobs), folds$reps, RCORE))

one_ref <- function(j) {
  ids <- c(SAN, df$sample_id[j$tr])      # Sanders carry no Sigdel outcome
  key <- digest(list("O_incr_b", THR, RSTAR, TOPK, sort(ids)))
  cf  <- file.path(RCACHE, sprintf("%s.rds", key))
  if (file.exists(cf)) return(readRDS(cf))
  t0 <- proc.time()[3]
  seqs <- sort(unique(unlist(lapply(pulls[ids], function(p) p$seqs), use.names = FALSE)))
  seqs <- seqs[grepl(VALID, seqs)]
  ref  <- build_fold_reference(seqs, threshold = THR, rstar = RSTAR, seed = SEED)
  inr  <- logical(length(q)); for (s in ids) inr[qpos[[s]]] <- TRUE
  node <- project_from_neighbourhood(nb, inr)
  X <- t(vapply(df$sample_id, function(s) {
    p <- pulls[[s]]; o_self_one(p$seqs, p$counts, node[qpos[[s]]], ref)
  }, numeric(length(O_SELF_NAMES))))
  rownames(X) <- df$sample_id; colnames(X) <- O_SELF_NAMES
  # the graph is NOT cached: 42M edges x 100 folds would be ~100 GB on disk
  out <- list(r = j$r, kk = j$kk, X = X, secs = unname(proc.time()[3] - t0),
              diag = list(n_ref_nodes = ref$n_nodes, n_ref_edges = ref$n_edges,
                          n_components = ref$n_components, K = ref$K,
                          K_giant = ref$K_giant, n_other = ref$n_other,
                          m = ref$m, frac_far = ref$frac_far,
                          mu_test = median(X[j$kk_te, "mass_unmatched"])))
  saveRDS(out, cf); out
}
# attach the test index so coverage can be measured on held-out rows, which is
# the G6 quantity -- the gate logged the all-rows median and it read 0.000
for (i in seq_along(jobs)) {
  asg <- folds$assignments[[jobs[[i]]$r]]
  jobs[[i]]$kk_te <- which(asg == jobs[[i]]$kk)
}
t0 <- proc.time()[3]
refs <- mclapply(jobs, function(j) tryCatch(one_ref(j), error = function(e)
                   list(r = j$r, kk = j$kk, err = conditionMessage(e))),
                 mc.cores = RCORE, mc.preschedule = FALSE)
message(sprintf("references done in %.1f min", (proc.time()[3] - t0) / 60))
bad <- Filter(function(z) !is.null(z$err), refs)
if (length(bad)) { for (b in bad) message(sprintf("  FAILED r%02d_k%02d: %s", b$r, b$kk, b$err))
                   stop(length(bad), " reference builds failed") }

OL <- vector("list", folds$reps)
for (z in refs) { if (is.null(OL[[z$r]])) OL[[z$r]] <- list()
                  OL[[z$r]][[as.character(z$kk)]] <- z$X }
fdiag <- bind_rows(lapply(refs, function(z) bind_cols(
  tibble(fold = sprintf("r%02d_k%02d", z$r, z$kk), secs = z$secs),
  as_tibble(z$diag))))
write_csv(fdiag, file.path(OUT, "O_increment_fold_diagnostics.csv"))
cat("\n---- nested reference per outcome fold ----\n")
print(as.data.frame(fdiag %>% summarise(
  across(c(n_ref_nodes, K, m, frac_far, mu_test, secs),
         list(min = min, med = median, max = max)))) )
cat(sprintf("\n  frac_far max %.4f (abort B line 0.50) -> %s\n", max(fdiag$frac_far),
            if (max(fdiag$frac_far) <= 0.5) "every fold carries geometry" else "VIOLATED"))
cat(sprintf("  G6 median mass_unmatched on TEST rows, max over folds %.4f (limit 0.25) -> %s\n",
            max(fdiag$mu_test), if (max(fdiag$mu_test) <= 0.25) "SATISFIED" else "VIOLATED"))
cat(sprintf("  G17 stability: n_ref_nodes %.3fx, m %.3fx\n",
            max(fdiag$n_ref_nodes)/min(fdiag$n_ref_nodes), max(fdiag$m)/min(fdiag$m)))

# ======================================= fold cache with a per-fold O block ==
# build_fold_cache() shape exactly, so oof_predictions() runs UNCHANGED. The
# only difference is that the family O columns come from that fold's reference
# instead of from a fixed df. Residualisation and imputation are copied
# verbatim; topo_cols is empty, as for families D and E.
build_fold_cache_nested <- function(df, folds, other_cols, OL) {
  lapply(seq_len(folds$reps), function(r) {
    asg <- folds$assignments[[r]]
    lapply(sort(unique(asg)), function(kk) {
      te <- which(asg == kk); tr <- which(asg != kk)
      rr <- residualize_in_fold(df, character(0), tr, te)
      XO <- OL[[r]][[as.character(kk)]]
      Xtr <- cbind(as.matrix(df[tr, c(DEPTH_COLS, other_cols), drop = FALSE]),
                   XO[tr, , drop = FALSE], rr$train)
      Xte <- cbind(as.matrix(df[te, c(DEPTH_COLS, other_cols), drop = FALSE]),
                   XO[te, , drop = FALSE], rr$test)
      med <- apply(Xtr, 2, function(z) stats::median(z, na.rm = TRUE))
      med[!is.finite(med)] <- 0
      for (j in seq_len(ncol(Xtr))) {
        Xtr[!is.finite(Xtr[, j]), j] <- med[j]
        Xte[!is.finite(Xte[, j]), j] <- med[j]
      }
      list(tr = tr, te = te, Xtr = Xtr, Xte = Xte)
    })
  })
}
cache <- build_fold_cache_nested(df, folds, meta$dfeat, OL)
stopifnot(identical(colnames(cache[[1]][[1]]$Xtr),
                    c(DEPTH_COLS, meta$dfeat, O_SELF_NAMES)))

ARMS <- list(D = meta$dfeat, DO = c(meta$dfeat, O_SELF_NAMES))
P <- lapply(ARMS, function(s) oof_predictions(cache, y, s, MAXF, SEED))
obs <- vapply(P, function(p) mean(auc_by_rep(p, y), na.rm = TRUE), numeric(1))
d_obs <- obs[["DO"]] - obs[["D"]]
cat(sprintf("\n  C(depth + D)        = %.4f\n", obs[["D"]]))
cat(sprintf("  C(depth + D + O)    = %.4f\n", obs[["DO"]]))
cat(sprintf("  Delta_O             = %+.4f\n", d_obs))

# ========================================================= permutation null ==
# The folds of reps 1..PERM_REPS are IDENTICAL to the point estimate's, because
# make_cv_folds seeds on seed + 1000*r -- so the reference cache is reused and
# the null costs no reference builds. Legitimate because the features never see
# y: under any permuted label the matrices are bit-identical.
pf <- list(reps = PERM_REPS, k = folds$k,
           assignments = folds$assignments[seq_len(PERM_REPS)])
pc <- cache[seq_len(PERM_REPS)]
one_perm <- function(i) {
  set.seed(SEED + 7919L * i); yp <- sample(y)
  mean(auc_by_rep(oof_predictions(pc, yp, ARMS$DO, MAXF, SEED + i), yp), na.rm = TRUE) -
  mean(auc_by_rep(oof_predictions(pc, yp, ARMS$D,  MAXF, SEED + i), yp), na.rm = TRUE)
}
message(sprintf("\npermutation null: %d x %d reps (cache reused) ...", N_PERM, PERM_REPS))
null <- unlist(mclapply(seq_len(N_PERM), one_perm, mc.cores = NCORE))
p <- (1 + sum(null >= d_obs, na.rm = TRUE)) / (1 + sum(is.finite(null)))
cat(sprintf("\n  null mean %+.4f  sd %.4f | one-sided p = %.4f (MC SE %.4f)\n",
            mean(null, na.rm = TRUE), sd(null, na.rm = TRUE), p,
            sqrt(p * (1 - p) / N_PERM)))

# ============================================================== bootstrap ====
# G10's third criterion, which the earlier increment drivers did not compute.
# Percentile bootstrap over PATIENTS on the pooled out-of-fold predictions:
# it is the interval for the delta given those predictions, not a bootstrap of
# the whole pipeline, and it is labelled as such.
pool <- lapply(P, function(p) rowMeans(p, na.rm = TRUE))
set.seed(SEED)
bs <- vapply(seq_len(N_BOOT), function(b) {
  idx <- sample(length(y), replace = TRUE)
  if (length(unique(y[idx])) < 2L) return(NA_real_)
  a1 <- tryCatch(as.numeric(pROC::auc(pROC::roc(y[idx], pool$DO[idx], quiet = TRUE,
                                                direction = "<"))), error = function(e) NA_real_)
  a0 <- tryCatch(as.numeric(pROC::auc(pROC::roc(y[idx], pool$D[idx], quiet = TRUE,
                                                direction = "<"))), error = function(e) NA_real_)
  a1 - a0
}, numeric(1))
ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
cat(sprintf("  bootstrap delta 95%% CI [%+.4f, %+.4f] over %d resamples\n",
            ci[1], ci[2], sum(is.finite(bs))))

# ================================================================ verdict ====
cat("\n================ PHASE 3 / G10 ================\n")
c1 <- d_obs >= 0.04; c2 <- p <= 0.05; c3 <- ci[1] > 0
cat(sprintf("  Delta_O >= +0.04          %-6s (%+.4f)\n", c1, d_obs))
cat(sprintf("  one-sided p <= 0.05       %-6s (%.4f)\n", c2, p))
cat(sprintf("  bootstrap lower bound > 0 %-6s (%+.4f)\n", c3, ci[1]))
crit <- c1 && c2 && c3
cat(sprintf("\n  %s\n", if (crit) "CLEARS the pre-stated bar on all three criteria"
            else "FAILS the pre-stated bar. Below it is NULL, not 'trending'."))
cat(sprintf("\n  for comparison: Delta_T (topology) +0.0022 at p = 0.154\n"))
cat(sprintf("                  family O cohort gate PASSED at nested AUC 0.5121\n"))
if (!crit) cat("\n  No adjusted or subgroup re-analysis follows a null increment.\n")

saveRDS(list(obs = obs, delta = d_obs, p = p, null = null, boot = bs, ci = ci,
             n = nrow(df), events = sum(y), reps = REPS, n_perm = N_PERM,
             reference = "sanders_plus_sigdel_train", threshold = THR,
             rstar = RSTAR, top_k = TOPK, fold_diagnostics = fdiag,
             criteria = c(delta = c1, p = c2, boot = c3), clears = crit,
             features = list(depth = meta$depth, D = meta$dfeat, O = O_SELF_NAMES)),
        file.path(OUT, "O_increment.rds"))
cat(sprintf("\nwrote %s\n", file.path(OUT, "O_increment.rds")))
flush(stdout())
