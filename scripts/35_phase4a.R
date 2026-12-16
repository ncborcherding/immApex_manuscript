#!/usr/bin/env Rscript
# =============================================================================
# 35_phase4a.R -- Phase 4a, the Sanders longitudinal arm
#
# Pre-registered 2026-11-24, output/Summaries/Design/PREREG_PHASE4A.md, before
# any Phase 4a number existed. Three arms, with the labels the data's temporal
# order forces rather than the labels the plan used:
#
#   4a-P  Sanders PBMC tp0        n 54  21/33  PROGNOSTIC    O_self features
#   4a-D  Sanders PBMC tp0 -> tp3 n 47  18/29  DIAGNOSTIC    transport features
#   4a-X  Sanders PBMC tp0 -> tp6 n 36  16/20  POST-OUTCOME  transport features
#
# Sanders holds exactly one outcome, status_3mo, the 3-month protocol biopsy.
# So a tp3 draw is CONCURRENT with the label (diagnostic, G12) and a tp6 draw
# POSTDATES it by three months, after the tp3 result changed management
# (post-outcome, G22). Only tp0 precedes its own outcome (G23).
#
# G11 binds all three: A SIGN CHECK WITH A CI, NEVER A POINT ESTIMATE. Four
# hard Reject events at tp3 is the reason. The primary statistic is a signed,
# pinned per-feature AUC with two CIs and BH within arm. The multivariate
# number is secondary and is itself a sign check.
#
# ONE COMMON FOLD SYSTEM over the 54 Sanders patients, stratified on L1, and
# each arm's folds are its restriction. That makes one reference per (rep, fold)
# serve all three arms and makes the three arms directly comparable: the same
# patients are held out at the same time. Recorded as a refinement of section 3
# of the pre-registration, decided before any feature was computed.
#
# Usage: Rscript scripts/35_phase4a.R {features|analyse} [reps] [cores]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(parallel)
  library(igraph); library(immApex); library(immNephila); library(digest)
  library(pROC); library(glmnet); library(tidyr)
})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")
source("R/core/family_O.R")

a      <- commandArgs(trailingOnly = TRUE)
STAGE  <- a[1]
if (is.na(STAGE) || !STAGE %in% c("features", "analyse"))
  stop("usage: 35_phase4a.R {features|analyse} [reps] [cores]")
REPS   <- if (length(a) >= 2) as.integer(a[2]) else 5L
RCORE  <- if (length(a) >= 3) as.integer(a[3]) else 6L
SEED   <- 42L; K_FOLD <- 5L; TOPK <- 500L; THR <- 0.30; PTHR <- 0.20
RSTAR  <- 2.05353e-4; MAXF <- 7L; N_BOOT <- 2000L
VALID_AA <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
SUF    <- Sys.getenv("P4A_SUF", "")
if (nzchar(SUF)) message("SMOKE RUN: every artifact tagged ", SUF)
OUT    <- "output/Summaries/Gates"
FCACHE <- "output/Objects/Phase4aCache"
FEATF  <- sprintf("output/Objects/phase4a_features%s.rds", SUF)
RESF   <- sprintf("output/Objects/phase4a_results%s.rds", SUF)
tag    <- function(f) sub("\\.csv$", sprintf("%s.csv", SUF), f)
dir.create(FCACHE, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

TFEAT <- c("total_wasserstein", "persistent_fraction", "short_range_fraction",
           "long_range_fraction", "flow_entropy", "max_flow", "n_active_flows",
           "max_flow_community", "flow_concentration")
NUIS  <- c("mass_unmatched_pre", "mass_unmatched_post", "d_log_nodes")
LFEAT <- c(TFEAT, NUIS)                      # 12, the BH family (pre-registered)

# ===================================================== the reference decision ==
# Only the features stage needs the decision: the analyse stage reads the spec
# back out of the features artifact, so a feature set can never be analysed
# against a reference decision it was not built under.
if (STAGE == "features") {
  dec <- readRDS("output/Objects/phase4a_reference_decision.rds")
  if (is.na(dec$chosen))
    stop("the pre-registered rule found NEITHER candidate admissible. ",
         "4a-D and 4a-X do not run; Phase 4a reports a measured impossibility.")
  EPS <- dec$epsilon
  SRT <- 1                                    # pre-registered, not the default
  USE_FU_IN_REF <- !identical(dec$chosen, "(i) tp0 only")
  say("reference: %s | epsilon %g | short_range_threshold %g", dec$chosen, EPS, SRT)
}

# ================================================================== units ====
sm <- read_csv("output/Objects/sanders_sample_metadata_current.csv",
               show_col_types = FALSE) %>%
      filter(tissue == "PBMC", !is_event_draw, !is_off_schedule,
             timepoint %in% c(0, 3, 6))
lab <- sm %>% filter(timepoint == 0) %>%
       transmute(sample_id,
                 y   = as.integer(status_3mo %in% c("Borderline", "Reject")),
                 rej = as.integer(status_3mo == "Reject")) %>%
       arrange(sample_id)
stopifnot(nrow(lab) == 54L, sum(lab$y) == 21L, sum(lab$rej) == 6L)
SAN0 <- lab$sample_id
HAS3 <- (sm %>% filter(timepoint == 3))$sample_id
HAS6 <- (sm %>% filter(timepoint == 6))$sample_id
stopifnot(length(HAS3) == 47L, length(HAS6) == 36L)

nodes <- read_csv(file.path(OUT, "phase4a_node_counts.csv"), show_col_types = FALSE)
nd <- nodes %>% select(sample_id, timepoint, nodes) %>%
      pivot_wider(names_from = timepoint, values_from = nodes, names_prefix = "n")
dln <- function(ids, tp) log10(nd[[paste0("n", tp)]][match(ids, nd$sample_id)]) -
                         log10(nd$n0[match(ids, nd$sample_id)])

base <- readRDS("output/Objects/family_O_pull_top2000.rds")
p4a  <- readRDS("output/Objects/family_O_pull_phase4a_top2000.rds")
fr   <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
SIG  <- fr$working$sample_id
trim <- function(s, c0) { j <- seq_len(min(TOPK, length(s))); list(seqs = s[j], counts = c0[j]) }
pulls <- list()
for (i in seq_len(nrow(base$res)))
  pulls[[base$res$sample_id[i]]] <- trim(base$res$seqs[[i]], base$res$cnts[[i]])
for (i in seq_len(nrow(p4a$res)))
  pulls[[p4a$res$unit_id[i]]] <- trim(p4a$res$seqs[[i]], p4a$res$cnts[[i]])
uid <- function(s, tp) if (tp == 0) s else sprintf("%s@%d", s, tp)

q <- sort(unique(unlist(lapply(pulls[c(SIG, SAN0, uid(HAS3, 3), uid(HAS6, 6))],
                               function(p) p$seqs), use.names = FALSE)))
q <- q[grepl(VALID_AA, q)]
qpos <- lapply(pulls, function(p) match(p$seqs, q))
nb <- readRDS(sprintf("output/Objects/family_O_nb_phase4a_top%d_p%03d.rds",
                      TOPK, round(PTHR * 100)))
stopifnot(nb$n == length(q))

# =============================== ONE fold system over the 54, L1-stratified ==
folds <- make_cv_folds(lab$y, "repeated_stratified_kfold", k = K_FOLD,
                       reps = REPS, seed = SEED)
stopifnot(length(folds$assignments) == REPS)

# ====================================================== STAGE features =======
mass_vec <- function(u, node, ref) {
  p <- pulls[[u]]; ni <- node[qpos[[u]]]; ok <- !is.na(ni)
  mu <- 1 - sum(p$counts[ok]) / sum(p$counts)
  if (!any(ok)) return(list(a = NULL, mu = 1))
  a <- numeric(ref$K)
  av <- tapply(p$counts[ok], ref$membership[ni[ok]], sum)
  a[as.integer(names(av))] <- as.numeric(av)
  list(a = a / sum(a), mu = mu)
}

if (STAGE == "features") {
  jobs <- list()
  for (r in seq_len(REPS)) {
    asg <- folds$assignments[[r]]
    for (kk in sort(unique(asg)))
      jobs[[length(jobs) + 1L]] <- list(r = r, kk = kk,
                                        tr = SAN0[asg != kk], te = SAN0[asg == kk])
  }
  say("\n%d nested references (k=%d x reps=%d) on %d cores ...",
      length(jobs), K_FOLD, REPS, RCORE)

  one_fold <- function(j) {
    ids <- c(SIG, j$tr)
    if (USE_FU_IN_REF)
      ids <- c(ids, uid(intersect(j$tr, HAS3), 3), uid(intersect(j$tr, HAS6), 6))
    key <- digest(list("p4a_v1", THR, RSTAR, TOPK, EPS, SRT, sort(ids)))
    cf  <- file.path(FCACHE, sprintf("%s.rds", key))
    if (file.exists(cf)) return(readRDS(cf))
    t0 <- proc.time()[3]
    seqs <- sort(unique(unlist(lapply(pulls[ids], function(p) p$seqs), use.names = FALSE)))
    seqs <- seqs[grepl(VALID_AA, seqs)]
    ref  <- build_fold_reference(seqs, threshold = THR, rstar = RSTAR, seed = SEED)
    inr  <- logical(length(q)); for (s in ids) inr[qpos[[s]]] <- TRUE
    node <- project_from_neighbourhood(nb, inr)

    # ---- 4a-P: the already-gated O_self set on the tp0 draws ----
    XP <- t(vapply(SAN0, function(s)
      o_self_one(pulls[[s]]$seqs, pulls[[s]]$counts, node[qpos[[s]]], ref),
      numeric(length(O_SELF_NAMES))))
    rownames(XP) <- SAN0; colnames(XP) <- O_SELF_NAMES

    # ---- 4a-D / 4a-X: longitudinal transport, pre -> post ----
    arm_feats <- function(ids_arm, tp) {
      t(vapply(ids_arm, function(s) {
        pre  <- mass_vec(s, node, ref)
        post <- mass_vec(uid(s, tp), node, ref)
        if (is.null(pre$a) || is.null(post$a))
          return(setNames(c(rep(NA_real_, length(TFEAT)), pre$mu, post$mu),
                          c(TFEAT, "mass_unmatched_pre", "mass_unmatched_post")))
        lt <- immNephila::longitudinal_transport(
                pre$a, post$a, ref$C, method = "sinkhorn", epsilon = EPS,
                debias = TRUE, decompose = TRUE, short_range_threshold = SRT)
        # the plan is K x K and its indices ARE the communities, so identity
        # membership is the correct argument; node-level membership would
        # silently truncate to the first K nodes
        tf <- immNephila::transport_features(lt, membership = seq_len(ref$K))
        setNames(c(tf[TFEAT], pre$mu, post$mu),
                 c(TFEAT, "mass_unmatched_pre", "mass_unmatched_post"))
      }, numeric(length(TFEAT) + 2L)))
    }
    XD <- arm_feats(HAS3, 3); XX <- arm_feats(HAS6, 6)
    rownames(XD) <- HAS3; rownames(XX) <- HAS6

    te3 <- intersect(j$te, HAS3); te6 <- intersect(j$te, HAS6)
    out <- list(r = j$r, kk = j$kk, te = j$te, XP = XP, XD = XD, XX = XX,
                secs = unname(proc.time()[3] - t0),
                diag = list(n_ref_nodes = ref$n_nodes, n_ref_edges = ref$n_edges,
                            n_components = ref$n_components, K = ref$K,
                            K_giant = ref$K_giant, m = ref$m,
                            frac_far = ref$frac_far,
                            g6_tp0 = median(XP[j$te, "mass_unmatched"]),
                            g6_tp3 = if (length(te3)) median(XD[te3, "mass_unmatched_post"]) else NA_real_,
                            g6_tp6 = if (length(te6)) median(XX[te6, "mass_unmatched_post"]) else NA_real_,
                            n_te = length(j$te), n_te3 = length(te3), n_te6 = length(te6),
                            ev_te = sum(lab$y[match(j$te, lab$sample_id)]),
                            ev_te3 = sum(lab$y[match(te3, lab$sample_id)]),
                            ev_te6 = sum(lab$y[match(te6, lab$sample_id)])))
    saveRDS(out, cf); out
  }
  t0 <- proc.time()[3]
  res <- mclapply(jobs, function(j) tryCatch(one_fold(j), error = function(e)
           list(r = j$r, kk = j$kk, err = conditionMessage(e))),
         mc.cores = RCORE, mc.preschedule = FALSE)
  say("references done in %.1f min", (proc.time()[3] - t0) / 60)
  # A child killed by the OS returns NULL, and NULL$err is NULL, so an
  # err-only filter would drop it silently and the run would look complete with
  # folds missing. Check both, and check the count.
  dead <- which(vapply(res, function(z) !is.list(z) || is.null(z$r), logical(1)))
  if (length(dead)) { say("  %d fold job(s) returned nothing (killed, not an R error): %s",
                          length(dead), paste(dead, collapse = ", "))
                      stop(length(dead), " fold jobs died") }
  bad <- Filter(function(z) !is.null(z$err), res)
  if (length(bad)) { for (b in bad) say("  FAILED r%02d_k%02d: %s", b$r, b$kk, b$err)
                     stop(length(bad), " folds failed") }
  stopifnot("every (rep, fold) must be present exactly once" =
              length(res) == length(jobs) &&
              !anyDuplicated(vapply(res, function(z) sprintf("%d_%d", z$r, z$kk), character(1))))
  say("all %d fold jobs returned | reference build+solve %.1f-%.1f min each",
      length(res), min(vapply(res, function(z) z$secs, numeric(1)))/60,
      max(vapply(res, function(z) z$secs, numeric(1)))/60)
  saveRDS(list(res = res, folds = folds, lab = lab, dec = dec,
               spec = list(reps = REPS, k = K_FOLD, eps = EPS, srt = SRT,
                           thr = THR, pthr = PTHR, topk = TOPK, rstar = RSTAR,
                           seed = SEED, use_fu_in_ref = USE_FU_IN_REF)),
          FEATF)

  fd <- bind_rows(lapply(res, function(z) bind_cols(
    tibble(fold = sprintf("r%02d_k%02d", z$r, z$kk), secs = z$secs),
    as_tibble(z$diag))))
  write_csv(fd, file.path(OUT, tag("phase4a_fold_diagnostics.csv")))
  cat("\n---------------- per-fold reference, the G21 / G6 table ----------------\n")
  print(as.data.frame(fd %>% summarise(across(
    c(n_ref_nodes, K, m, frac_far, g6_tp0, g6_tp3, g6_tp6, secs),
    list(min = ~min(., na.rm = TRUE), med = ~median(., na.rm = TRUE),
         max = ~max(., na.rm = TRUE))))))
  cat(sprintf("\n  G21 frac_far max %.4f (line 0.50) -> %s\n", max(fd$frac_far),
              if (max(fd$frac_far) <= 0.5) "every fold carries geometry" else "VIOLATED"))
  cat(sprintf("  G6  median mass_unmatched on HELD-OUT rows, max over folds: tp0 %.4f tp3 %.4f tp6 %.4f (limit 0.25)\n",
              max(fd$g6_tp0), max(fd$g6_tp3, na.rm = TRUE), max(fd$g6_tp6, na.rm = TRUE)))
  cat(sprintf("  stability: n_ref_nodes %.3fx, K %.3fx, m %.3fx\n",
              max(fd$n_ref_nodes)/min(fd$n_ref_nodes), max(fd$K)/min(fd$K),
              max(fd$m)/min(fd$m)))
  cat(sprintf("  held-out events per fold: all %d-%d | tp3 %d-%d | tp6 %d-%d\n",
              min(fd$ev_te), max(fd$ev_te), min(fd$ev_te3), max(fd$ev_te3),
              min(fd$ev_te6), max(fd$ev_te6)))
  quit(save = "no")
}

# ====================================================== STAGE analyse =======
FE   <- readRDS(FEATF)
res  <- FE$res; folds <- FE$folds; REPS <- FE$spec$reps
stopifnot(identical(FE$lab$sample_id, SAN0))
y_all <- setNames(lab$y, lab$sample_id)

# ---- out-of-fold features: each patient's value from the fold that held it out
# Averaged over reps. The across-rep sd is kept as a stability diagnostic: a
# feature whose held-out value swings with the fold partition is not measuring
# a stable property of the patient.
oof_mat <- function(slot, ids) {
  cn  <- colnames(res[[1]][[slot]])
  acc <- array(NA_real_, c(length(ids), length(cn), REPS),
               dimnames = list(ids, cn, NULL))
  for (z in res) {
    te <- intersect(z$te, ids)
    if (length(te)) acc[te, , z$r] <- z[[slot]][te, , drop = FALSE]
  }
  miss <- mean(!is.finite(acc))
  if (miss > 0) message(sprintf(
    "  %s: %.3f%% of (patient, feature, rep) cells non-finite", slot, 100 * miss))
  # A systematic failure is a broken pipeline, not a result. A stray Sinkhorn
  # non-convergence is not, and must not silently become an abort either.
  if (miss > 0.02) stop(sprintf(
    "%s: %.1f%% of held-out feature cells are non-finite. Fix the pipeline before reading anything.",
    slot, 100 * miss))
  list(mean = apply(acc, c(1, 2), function(v) mean(v, na.rm = TRUE)),
       sd   = apply(acc, c(1, 2), function(v) stats::sd(v, na.rm = TRUE)),
       miss = miss, raw = acc)
}

# ---- the signed, pinned per-feature statistic. G11's object. ---------------
assert_pinned_direction("<", "phase 4a sign check")
sign_check <- function(x, yv, nboot = N_BOOT, seed = SEED) {
  ok <- is.finite(x); x <- x[ok]; yv <- yv[ok]
  if (length(unique(yv)) < 2L || stats::var(x) <= 0)
    return(tibble(n = length(yv), auc = NA_real_, dl_lo = NA_real_, dl_hi = NA_real_,
                  bs_lo = NA_real_, bs_hi = NA_real_, p = NA_real_,
                  sign_established = FALSE))
  r  <- pROC::roc(yv, x, direction = "<", levels = c(0, 1), quiet = TRUE)
  a  <- as.numeric(pROC::auc(r))
  dl <- suppressWarnings(as.numeric(pROC::ci.auc(r, method = "delong")))
  set.seed(seed)
  bs <- vapply(seq_len(nboot), function(b) {
    i <- sample(length(yv), replace = TRUE)
    if (length(unique(yv[i])) < 2L || stats::var(x[i]) <= 0) return(NA_real_)
    as.numeric(pROC::auc(pROC::roc(yv[i], x[i], direction = "<",
                                   levels = c(0, 1), quiet = TRUE)))
  }, numeric(1))
  bq <- stats::quantile(bs, c(.025, .975), na.rm = TRUE)
  p  <- suppressWarnings(stats::wilcox.test(x[yv == 1L], x[yv == 0L])$p.value)
  tibble(n = length(yv), auc = a, dl_lo = dl[1], dl_hi = dl[3],
         bs_lo = bq[[1]], bs_hi = bq[[2]], p = p,
         # a sign is established only if BOTH CIs exclude 0.5
         sign_established = (dl[1] > 0.5 | dl[3] < 0.5) &
                            (bq[[1]] > 0.5 | bq[[2]] < 0.5))
}

arm_table <- function(X, feats, yv, depth_col, arm) {
  tb <- bind_rows(lapply(feats, function(f) bind_cols(
    tibble(arm = arm, feature = f), sign_check(X[, f], yv))))
  tb$q_bh <- stats::p.adjust(tb$p, method = "BH")
  tb$rho_depth <- vapply(feats, function(f)
    suppressWarnings(stats::cor(X[, f], X[, depth_col], method = "spearman",
                                use = "complete.obs")), numeric(1))
  tb$g20_depth_renamed <- abs(tb$rho_depth) >= 0.90
  tb$sign <- ifelse(is.na(tb$auc), NA_character_,
                    ifelse(tb$auc > 0.5, "+", ifelse(tb$auc < 0.5, "-", "0")))
  tb
}

show_arm <- function(tb, label, binding, n, ev, depth_auc) {
  cat(sprintf("\n================ %s  (%s) ================\n", label, binding))
  cat(sprintf("  n = %d, %d Non-Stable | G19 depth-alone pinned AUC %.4f -> %s\n",
              n, ev, depth_auc,
              if (depth_auc >= 0.70) "FIRES: the arm reports depth" else "does not fire"))
  cat(sprintf("  %-22s %5s %7s %16s %16s %8s %8s %7s %s\n", "feature", "sign",
              "AUC", "DeLong 95%", "bootstrap 95%", "p", "q(BH)", "rho_dep", ""))
  for (i in seq_len(nrow(tb))) with(tb[i, ], cat(sprintf(
    "  %-22s %5s %7.4f  [%.3f, %.3f]  [%.3f, %.3f] %8.4f %8.4f %+7.3f %s%s\n",
    feature, sign, auc, dl_lo, dl_hi, bs_lo, bs_hi, p, q_bh, rho_depth,
    if (isTRUE(sign_established)) "SIGN" else "", if (isTRUE(g20_depth_renamed)) " G20" else "")))
  k <- sum(tb$sign_established & tb$q_bh <= 0.05, na.rm = TRUE)
  cat(sprintf("\n  -> %d of %d features establish a sign at BH q <= 0.05. %s\n",
              k, nrow(tb),
              if (k == 0L) "NULL under G11." else "Reported WITH its CI, never as a point estimate."))
  invisible(k)
}

# ---- the multivariate sign check. A VERBATIM copy of oof_predictions() with
# DEPTH_COLS replaced by a `forced` argument, because 06c_increment.R holds the
# frozen estimand and is not edited. Same move as gate_nested.R vs utils.R.
oof_predictions_forced <- function(cache, y, penalized, forced, max_features,
                                   seed = 42L, alpha = 0.5,
                                   lambda_rule = "lambda.1se") {
  P <- matrix(NA_real_, nrow = length(y), ncol = length(cache))
  for (r in seq_along(cache)) for (kk in seq_along(cache[[r]])) {
    fd <- cache[[r]][[kk]]; tr <- fd$tr; te <- fd$te; ytr <- y[tr]
    if (length(unique(ytr)) < 2L) next
    avail <- penalized[penalized %in% colnames(fd$Xtr)]
    if (length(avail)) {
      v <- apply(fd$Xtr[, avail, drop = FALSE], 2, var)
      avail <- avail[is.finite(v) & v > 1e-10]
    }
    if (length(avail) > max_features) {
      pv <- vapply(avail, function(f) tryCatch(
        stats::wilcox.test(fd$Xtr[, f] ~ ytr)$p.value, error = function(e) 1), numeric(1))
      avail <- avail[order(pv)][seq_len(max_features)]
    }
    cols <- c(forced, avail)
    Xtr <- fd$Xtr[, cols, drop = FALSE]; Xte <- fd$Xte[, cols, drop = FALSE]
    if (length(avail) == 0L) {
      dtr <- as.data.frame(Xtr); dtr$.y <- ytr
      fit <- tryCatch(stats::glm(.y ~ ., data = dtr, family = stats::binomial()),
                      error = function(e) NULL)
      if (is.null(fit)) next
      P[te, r] <- as.numeric(stats::predict(fit, newdata = as.data.frame(Xte),
                                            type = "response")); next
    }
    pf <- c(rep(0, length(forced)), rep(1, length(avail)))
    set.seed(seed + 1000L * r + kk)
    fit <- tryCatch(glmnet::cv.glmnet(Xtr, ytr, family = "binomial", alpha = alpha,
             penalty.factor = pf, nfolds = 5, standardize = TRUE),
             error = function(e) NULL)
    if (is.null(fit)) next
    P[te, r] <- as.numeric(stats::predict(fit, newx = Xte, s = lambda_rule,
                                          type = "response"))
  }
  P
}

mv_cache <- function(slot, ids, extra) {
  lapply(seq_len(REPS), function(r) {
    zz <- Filter(function(z) z$r == r, res)
    lapply(zz, function(z) {
      te <- intersect(z$te, ids); tr <- setdiff(ids, z$te)
      X  <- cbind(z[[slot]][ids, , drop = FALSE], extra[ids, , drop = FALSE])
      med <- apply(X[match(tr, ids), , drop = FALSE], 2,
                   function(v) stats::median(v, na.rm = TRUE))
      med[!is.finite(med)] <- 0
      for (j in seq_len(ncol(X))) X[!is.finite(X[, j]), j] <- med[j]
      list(tr = match(tr, ids), te = match(te, ids),
           Xtr = X[match(tr, ids), , drop = FALSE],
           Xte = X[match(te, ids), , drop = FALSE])
    })
  })
}

# ---- the multivariate secondary, as an INCREMENT with a permutation null.
#
# WHY NOT THE ACROSS-REP INTERVAL THE PRE-REGISTRATION ASKED FOR. Section 5 of
# PREREG_PHASE4A.md said the multivariate number is reportable only if its
# across-rep 95% interval excludes 0.5. A smoke run of this script on fabricated
# rnorm() features -- no relationship to the outcome at all -- returned AUC
# 0.3490 with an interval of [0.3245, 0.3736] and declared a sign established.
# The across-rep SE measures how reproducible the estimate is across fold
# PARTITIONS of the same 47 patients, not whether the estimate could be 0.5. The
# reps are near-perfectly correlated, so the interval is absurdly narrow. That is
# the same class of error as the headline it replaced: an interval that does not
# carry the uncertainty it appears to.
#
# It also had a second defect: the forced depth terms are real data, so a
# "multivariate" number on noise features was mostly fitting depth (4a-P read
# 0.5896 on noise).
#
# Both are fixed by the project's own standing estimand, which differences the
# depth arm out by construction:
#     Delta = C(forced depth + transport) - C(forced depth)
# with the outcome permuted OUTSIDE all preprocessing and selection inside the
# loop, exactly as 06c_increment.R does it.
#
# CRITERION, changed here and recorded BEFORE any real Phase 4a number exists,
# on the strength of a noise run rather than a result: one-sided permutation
# p <= 0.05 AND bootstrap lower bound > 0. G10's +0.04 effect floor is NOT
# imposed -- it was calibrated for the 151-patient Sigdel increment and at
# n = 47 would make the arm vacuous -- but Delta is reported against it anyway
# so the two are comparable.
mv_increment <- function(slot, ids, extra, penalized, forced, label,
                         n_perm = 500L) {
  cache <- mv_cache(slot, ids, extra)
  yv <- y_all[ids]
  one <- function(yy, pen) mean(auc_by_rep(
    oof_predictions_forced(cache, yy, pen, forced, MAXF, SEED), yy), na.rm = TRUE)
  a0 <- one(yv, character(0))          # depth only: the glm branch, nothing tuned
  a1 <- one(yv, penalized)
  d  <- a1 - a0
  nul <- vapply(seq_len(n_perm), function(b) {
    set.seed(SEED + 7919L * b); yp <- sample(yv)
    one(yp, penalized) - one(yp, character(0))
  }, numeric(1))
  nul <- nul[is.finite(nul)]
  pv  <- (1 + sum(nul >= d)) / (1 + length(nul))
  mcse <- sqrt(pv * (1 - pv) / length(nul))
  # percentile bootstrap over PATIENTS on the rep-pooled OOF predictions. It
  # does not propagate the refitting variance, and is labelled as such.
  P0 <- oof_predictions_forced(cache, yv, character(0), forced, MAXF, SEED)
  P1 <- oof_predictions_forced(cache, yv, penalized,    forced, MAXF, SEED)
  p0 <- rowMeans(P0, na.rm = TRUE); p1 <- rowMeans(P1, na.rm = TRUE)
  ok <- is.finite(p0) & is.finite(p1)
  set.seed(SEED)
  bs <- vapply(seq_len(N_BOOT), function(b) {
    i <- sample(which(ok), replace = TRUE)
    if (length(unique(yv[i])) < 2L) return(NA_real_)
    au <- function(v) as.numeric(pROC::auc(pROC::roc(yv[i], v[i], direction = "<",
                                   levels = c(0, 1), quiet = TRUE)))
    au(p1) - au(p0)
  }, numeric(1))
  bq <- stats::quantile(bs, c(.025, .975), na.rm = TRUE)
  cat(sprintf("\n  %s  (%s forced, unpenalised) | n %d, %d events\n",
              label, paste(forced, collapse = " + "), length(ids), sum(yv)))
  cat(sprintf("    C(depth)            = %.4f\n", a0))
  cat(sprintf("    C(depth + transport) = %.4f\n", a1))
  cat(sprintf("    Delta                = %+.4f | null mean %+.4f sd %.4f | one-sided p = %.4f (MC SE %.4f)\n",
              d, mean(nul), stats::sd(nul), pv, mcse))
  cat(sprintf("    bootstrap 95%% CI     = [%+.4f, %+.4f] over %d patient resamples\n",
              bq[[1]], bq[[2]], N_BOOT))
  ok2 <- pv <= 0.05 && bq[[1]] > 0
  cat(sprintf("    -> p <= 0.05 %-5s | bootstrap lower > 0 %-5s | %s\n",
              pv <= 0.05, bq[[1]] > 0,
              if (ok2) "a sign is established" else "NULL. This was pre-stated."))
  cat(sprintf("    for comparison with Phase 3's bar: Delta >= +0.04 is %s\n", d >= 0.04))
  tibble(arm = label, c_depth = a0, c_depth_x = a1, delta = d,
         null_mean = mean(nul), null_sd = stats::sd(nul), p_perm = pv,
         mc_se = mcse, bs_lo = bq[[1]], bs_hi = bq[[2]],
         sign_established = ok2, ge_004 = d >= 0.04,
         n = length(ids), n_events = sum(yv), n_perm = length(nul))
}

# =============================================================== assemble ====
OP <- oof_mat("XP", SAN0); OD <- oof_mat("XD", HAS3); OX <- oof_mat("XX", HAS6)

depthP <- cbind(log_n_nodes = log10(nd$n0[match(SAN0, nd$sample_id)]),
                log_n_edges = NA_real_)
nde <- read_csv(file.path(OUT, "phase4a_node_counts.csv"), show_col_types = FALSE) %>%
       select(sample_id, timepoint, edges) %>%
       pivot_wider(names_from = timepoint, values_from = edges, names_prefix = "e")
depthP[, "log_n_edges"] <- log10(pmax(nde$e0[match(SAN0, nde$sample_id)], 1))
rownames(depthP) <- SAN0
mkdepth <- function(ids, tp) {
  m <- cbind(d_log_nodes = log10(nd[[paste0("n", tp)]][match(ids, nd$sample_id)]) -
                           log10(nd$n0[match(ids, nd$sample_id)]),
             d_log_edges = log10(pmax(nde[[paste0("e", tp)]][match(ids, nde$sample_id)], 1)) -
                           log10(pmax(nde$e0[match(ids, nde$sample_id)], 1)))
  rownames(m) <- ids; m
}
depthD <- mkdepth(HAS3, 3); depthX <- mkdepth(HAS6, 6)

XP <- cbind(OP$mean, depthP)
XD <- cbind(OD$mean, depthD)
XX <- cbind(OX$mean, depthX)

cat("\n########################  PHASE 4a  ########################\n")
cat(sprintf("reference: %s | epsilon %g | short_range_threshold %g | reps %d, k %d\n",
            FE$dec$chosen, FE$spec$eps, FE$spec$srt, REPS, K_FOLD))
fd <- read_csv(file.path(OUT, tag("phase4a_fold_diagnostics.csv")), show_col_types = FALSE)
cat(sprintf("G21 frac_far max %.4f (line 0.50) -> %s\n", max(fd$frac_far),
            if (max(fd$frac_far) <= 0.5) "every fold carries geometry" else "VIOLATED"))
cat(sprintf("G6  held-out median mass_unmatched, max over folds: tp0 %.4f tp3 %.4f tp6 %.4f (limit 0.25) -> %s\n",
            max(fd$g6_tp0), max(fd$g6_tp3, na.rm = TRUE), max(fd$g6_tp6, na.rm = TRUE),
            if (max(c(fd$g6_tp0, fd$g6_tp3, fd$g6_tp6), na.rm = TRUE) <= 0.25)
              "SATISFIED" else "VIOLATED -- the arm is not reportable"))

tP <- arm_table(XP, O_SELF_NAMES, y_all[SAN0], "log_n_nodes", "4a-P")
tD <- arm_table(XD, LFEAT,        y_all[HAS3], "d_log_nodes", "4a-D")
tX <- arm_table(XX, LFEAT,        y_all[HAS6], "d_log_nodes", "4a-X")

g19P <- sign_check(XP[, "log_n_nodes"], y_all[SAN0])$auc
g19D <- sign_check(XD[, "d_log_nodes"], y_all[HAS3])$auc
g19X <- sign_check(XX[, "d_log_nodes"], y_all[HAS6])$auc

kP <- show_arm(tP, "4a-P  Sanders PBMC tp0", "PROGNOSTIC -- the only arm whose draw precedes its outcome",
               54L, 21L, g19P)
kD <- show_arm(tD, "4a-D  Sanders PBMC tp0 -> tp3", "DIAGNOSTIC -- the tp3 draw is concurrent with the biopsy (G12)",
               47L, 18L, g19D)
kX <- show_arm(tX, "4a-X  Sanders PBMC tp0 -> tp6", "POST-OUTCOME -- the draw postdates the label (G22)",
               36L, 16L, g19X)

cat("\n======== secondary: the multivariate increment, depth differenced out ========\n")
cat("  Delta = C(forced depth + transport) - C(forced depth). Pre-stated to be\n")
cat("  uninformative at 18 events. That pre-statement is not a hedge to be\n")
cat("  revised after the number. The criterion was CHANGED from the\n")
cat("  pre-registration's across-rep interval, before any real number existed,\n")
cat("  because that interval declared a sign on fabricated noise. See the comment\n")
cat("  above mv_increment() and the pre-registration addendum.\n")
N_PERM_MV <- as.integer(Sys.getenv("P4A_NPERM", "500"))
mv <- bind_rows(
  mv_increment("XP", SAN0, depthP, O_SELF_NAMES, c("log_n_nodes", "log_n_edges"), "4a-P", N_PERM_MV),
  mv_increment("XD", HAS3, depthD, c(TFEAT, NUIS[1:2]), c("d_log_nodes", "d_log_edges"), "4a-D", N_PERM_MV),
  mv_increment("XX", HAS6, depthX, c(TFEAT, NUIS[1:2]), c("d_log_nodes", "d_log_edges"), "4a-X", N_PERM_MV))

# ============================= 4d: the timing gate, on real draw times ======
cat("\n================ 4d: the timing gate (F15), evaluable at last ================\n")
cat("  F15 is permanently unevaluable in Sigdel: all 50 at-rejection draws carry\n")
cat("  timepoint = NA. In Sanders the draw time is known, so the gate runs here\n")
cat("  for the first time on real times rather than a scheduled-vs-scheduled proxy.\n")
BOTH <- intersect(HAS3, HAS6)
tm <- bind_rows(
  tibble(sample_id = HAS3, tp = 3L) %>% bind_cols(as_tibble(OD$mean[HAS3, TFEAT, drop = FALSE])),
  tibble(sample_id = HAS6, tp = 6L) %>% bind_cols(as_tibble(OX$mean[HAS6, TFEAT, drop = FALSE])))
yt <- as.integer(tm$tp == 6L)
tn <- sm %>% filter(timepoint > 0) %>% transmute(sample_id, tp = as.integer(timepoint),
                                                 time_numeric)
tm <- tm %>% left_join(tn, by = c("sample_id", "tp"))
cat(sprintf("\n  unpaired: %d tp3 deltas vs %d tp6 deltas | paired subset: %d patients with both\n",
            length(HAS3), length(HAS6), length(BOTH)))
cat(sprintf("  exact follow-up time: tp3 %.2f-%.2f months (med %.2f) | tp6 %.2f-%.2f (med %.2f)\n",
            min(tm$time_numeric[tm$tp == 3]), max(tm$time_numeric[tm$tp == 3]),
            median(tm$time_numeric[tm$tp == 3]), min(tm$time_numeric[tm$tp == 6]),
            max(tm$time_numeric[tm$tp == 6]), median(tm$time_numeric[tm$tp == 6])))
cat(sprintf("\n  %-22s %7s %16s %8s | %8s %8s\n", "feature", "AUC(tp6)",
            "DeLong 95%", "q(BH)", "rho_time", "p_time"))
tt <- bind_rows(lapply(TFEAT, function(f) {
  s <- sign_check(tm[[f]], yt)
  ct <- suppressWarnings(stats::cor.test(tm[[f]], tm$time_numeric, method = "spearman"))
  bind_cols(tibble(feature = f), s, tibble(rho_time = unname(ct$estimate),
                                           p_time = ct$p.value))
}))
tt$q_bh <- stats::p.adjust(tt$p, method = "BH")
for (i in seq_len(nrow(tt))) with(tt[i, ], cat(sprintf(
  "  %-22s %7.4f  [%.3f, %.3f] %8.4f | %+8.3f %8.4f %s\n",
  feature, auc, dl_lo, dl_hi, q_bh, rho_time, p_time,
  if (max(auc, 1 - auc) >= 0.70) "<-- TIMING DOMINATES" else "")))
tmv <- {
  Xt <- as.matrix(tm[, TFEAT, drop = FALSE])
  Xt[!is.finite(Xt)] <- 0
  f <- make_cv_folds(yt, "repeated_stratified_kfold", k = 5, reps = 20, seed = SEED)
  mean(auc_by_rep(gate_oof_auc(Xt, yt, f, max_features = MAXF, seed = SEED), yt),
       na.rm = TRUE)
}
cat(sprintf("\n  multivariate, transport features alone -> which follow-up month: AUC %.4f\n", tmv))
cat(sprintf(paste0("  CAVEAT, stated with the number: the unpaired form puts the same patient\n",
                   "  in both classes for the %d patients with both draws, so it is optimistic.\n",
                   "  The paired within-patient test below has no such defect.\n"), length(BOTH)))
cat(sprintf("\n  ---- paired, within patient (n = %d with both tp3 and tp6) ----\n", length(BOTH)))
cat(sprintf("  %-22s %10s %10s %9s %8s %8s\n", "feature", "med tp3", "med tp6",
            "n tp6>tp3", "p(signed)", "q(BH)"))
tpr <- bind_rows(lapply(TFEAT, function(f) {
  a <- OD$mean[BOTH, f]; b <- OX$mean[BOTH, f]
  ok <- is.finite(a) & is.finite(b)
  w <- suppressWarnings(stats::wilcox.test(b[ok], a[ok], paired = TRUE))
  tibble(feature = f, med3 = median(a[ok]), med6 = median(b[ok]),
         n_up = sum(b[ok] > a[ok]), n_pair = sum(ok), p = w$p.value)
}))
tpr$q_bh <- stats::p.adjust(tpr$p, method = "BH")
for (i in seq_len(nrow(tpr))) with(tpr[i, ], cat(sprintf(
  "  %-22s %10.4f %10.4f %4d/%-4d %8.4f %8.4f %s\n", feature, med3, med6,
  n_up, n_pair, p, q_bh, if (q_bh <= 0.05) "<-- TIMING MOVES IT" else "")))
cat(sprintf("\n  paired: %d of %d features move with the follow-up month at BH q <= 0.05\n",
            sum(tpr$q_bh <= 0.05), nrow(tpr)))
cat(sprintf("  F15 rule: timing separates the deltas at AUC >= 0.70 -> %s\n",
            if (max(tmv, max(pmax(tt$auc, 1 - tt$auc))) >= 0.70) "THE GATE FIRES" else "the gate does not fire"))

# =================================================================== write ===
write_csv(bind_rows(tP, tD, tX), file.path(OUT, tag("phase4a_sign_checks.csv")))
write_csv(mv, file.path(OUT, tag("phase4a_multivariate.csv")))
write_csv(tt, file.path(OUT, tag("phase4a_timing_gate.csv")))
write_csv(tpr, file.path(OUT, tag("phase4a_timing_paired.csv")))
stab <- bind_rows(
  tibble(arm = "4a-P", feature = colnames(OP$sd), med_sd_rep = apply(OP$sd, 2, median, na.rm = TRUE)),
  tibble(arm = "4a-D", feature = colnames(OD$sd), med_sd_rep = apply(OD$sd, 2, median, na.rm = TRUE)),
  tibble(arm = "4a-X", feature = colnames(OX$sd), med_sd_rep = apply(OX$sd, 2, median, na.rm = TRUE)))
write_csv(stab, file.path(OUT, tag("phase4a_feature_stability.csv")))
saveRDS(list(tP = tP, tD = tD, tX = tX, mv = mv, tt = tt, tpr = tpr, tmv = tmv, stab = stab,
             g19 = c(P = g19P, D = g19D, X = g19X), k = c(P = kP, D = kD, X = kX),
             XP = XP, XD = XD, XX = XX, dec = FE$dec, spec = FE$spec),
        RESF)
cat(sprintf("\nwrote %s\n      %s\n      %s\n      %s\n",
            file.path(OUT, tag("phase4a_sign_checks.csv")),
            file.path(OUT, tag("phase4a_multivariate.csv")),
            file.path(OUT, tag("phase4a_timing_gate.csv")),
            RESF))
