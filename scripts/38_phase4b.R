#!/usr/bin/env Rscript
# =============================================================================
# 38_phase4b.R -- Phase 4b, the Sigdel diagnostic longitudinal arm
#
# Pre-registered in output/Summaries/Design/PREREG_PHASE4B.md before any
# Phase 4b transport feature existed. Two arms:
#
#   4b-M  depth-matched, 25 AR + 25 STA   PRIMARY    sign checks interpretable
#   4b-F  all working pairs, 35 + 42      SECONDARY  increment only (G25)
#
# DIAGNOSTIC, never prediction (G12, F16). The plan's 93 pairs are NOT
# available: 16 belong to the sealed 38 (G27).
#
# THREE CONFOUNDS, all measured before this script was written:
#   prep      NOT a confound. All four cells are `standard`.
#   depth     SEVERE and one-sided. Requiring an at-rejection draw selects AR
#             patients with shallow D0 (21,946 vs 78,950 nodes, p < 1e-4), so
#             in the unmatched 77 the D0 depth reads group at 0.7163 and
#             d_log_nodes at 0.6741. 4b-M removes both (0.4736 / 0.5152).
#   interval  UNMEASURABLE. At-rejection draws carry timepoint NA. The source
#             paper's Table 1 gives STA 6.1 +/- 0.7 months (median 6.0) against
#             AR 5.9 +/- 5.1 (median 3.6, range 0-17). G26 binds.
#
# ONE fold system over the 77, outcome-stratified, with 4b-M as its restriction,
# so one reference per (rep, fold) serves both arms and they stay comparable.
#
# Usage: Rscript scripts/38_phase4b.R {features|analyse} [reps] [cores]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(parallel)
  library(igraph); library(immApex); library(immNephila); library(digest)
  library(pROC); library(glmnet); library(tidyr)
})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")
source("R/core/family_O.R")

a     <- commandArgs(trailingOnly = TRUE)
STAGE <- a[1]
if (is.na(STAGE) || !STAGE %in% c("features", "analyse"))
  stop("usage: 38_phase4b.R {features|analyse} [reps] [cores]")
REPS  <- if (length(a) >= 2) as.integer(a[2]) else 5L
RCORE <- if (length(a) >= 3) as.integer(a[3]) else 4L
SEED  <- 42L; K_FOLD <- 5L; TOPK <- 500L; THR <- 0.30; PTHR <- 0.20
RSTAR <- 2.05353e-4; MAXF <- 7L; N_BOOT <- 2000L; SRT <- 1
VALID_AA <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
SUF   <- Sys.getenv("P4B_SUF", "")
if (nzchar(SUF)) message("SMOKE RUN: every artifact tagged ", SUF)
OUT    <- "output/Summaries/Gates"
FCACHE <- "output/Objects/Phase4bCache"
FEATF  <- sprintf("output/Objects/phase4b_features%s.rds", SUF)
RESF   <- sprintf("output/Objects/phase4b_results%s.rds", SUF)
tag    <- function(f) sub("\\.csv$", sprintf("%s.csv", SUF), f)
dir.create(FCACHE, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

TFEAT <- c("total_wasserstein", "persistent_fraction", "short_range_fraction",
           "long_range_fraction", "flow_entropy", "max_flow", "n_active_flows",
           "max_flow_community", "flow_concentration")
NUIS  <- c("mass_unmatched_pre", "mass_unmatched_post", "d_log_nodes")
LFEAT <- c(TFEAT, NUIS)                      # 12, the BH family (pre-registered)

# ============================================================== the roster ===
RO  <- readRDS("output/Objects/phase4b_roster.rds")
rst <- RO$full %>% arrange(sample_id)
ALL77 <- rst$sample_id
M50   <- rst$sample_id[rst$arm_M]
y_all <- setNames(rst$y, rst$sample_id)
stopifnot(length(ALL77) == 77L, sum(rst$y) == 35L,
          length(M50) == 50L, sum(y_all[M50]) == 25L,
          "prep must be constant over all four cells" =
            length(unique(c(rst$prep_d0, rst$prep_fu))) == 1L)
depth_all <- as.matrix(rst[, c("d_log_nodes", "d_log_edges")])
rownames(depth_all) <- rst$sample_id

# ========================================================= the abort check ===
if (STAGE == "features") {
  dec <- readRDS("output/Objects/phase4b_reference_decision.rds")
  if (!isTRUE(dec$tab$admissible))
    stop("the Phase 4b reference is INADMISSIBLE at frac_far ", dec$tab$frac_far,
         ". Phase 4b does not run; report a measured impossibility.")
  # Addendum A of the pre-registration decides what the reference is MADE OF.
  # (A) D0-only is the pre-stated preference, because it removes the
  # composition asymmetry whereby a held-out AR patient's at-rejection draw
  # would project onto a reference other at-rejection draws helped build.
  rc <- readRDS("output/Objects/phase4b_refchoice.rds")
  if (is.na(rc$chosen))
    stop("Addendum A found NEITHER reference option admissible. ",
         "Phase 4b does not run; report a measured impossibility.")
  USE_FU_IN_REF <- !identical(rc$chosen, "(A) D0-only")
  EPS <- dec$eps
  say("reference: %s | follow-up draws in reference: %s | frac_far %.4f | epsilon %g | srt %g",
      rc$chosen, USE_FU_IN_REF, dec$tab$frac_far, EPS, SRT)
}

# =================================================================== pulls ===
# Only the features stage needs the repertoires, the query union and the
# neighbourhood. The analyse stage reads its features back out of the artifact,
# so loading a 120k-sequence neighbourhood there is waste and would couple
# analyse to a file it never reads.
if (STAGE == "features") {
base <- readRDS("output/Objects/family_O_pull_top2000.rds")
p4b  <- readRDS("output/Objects/family_O_pull_phase4b_top2000.rds")
fr   <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
SIG  <- fr$working$sample_id
SAN0 <- (base$units %>% filter(cohort == "Sanders"))$sample_id
stopifnot(length(SIG) == 151L, length(SAN0) == 54L, all(ALL77 %in% SIG))

trim <- function(s, c0) { j <- seq_len(min(TOPK, length(s))); list(seqs = s[j], counts = c0[j]) }
pulls <- list()
for (i in seq_len(nrow(base$res)))
  pulls[[base$res$sample_id[i]]] <- trim(base$res$seqs[[i]], base$res$cnts[[i]])
for (i in seq_len(nrow(p4b$res)))
  pulls[[p4b$res$unit_id[i]]] <- trim(p4b$res$seqs[[i]], p4b$res$cnts[[i]])
fuid <- function(s) sprintf("%s@fu", s)

q <- sort(unique(unlist(lapply(pulls[c(SIG, SAN0, fuid(ALL77))],
                               function(p) p$seqs), use.names = FALSE)))
q <- q[grepl(VALID_AA, q)]
qpos <- lapply(pulls, function(p) match(p$seqs, q))
nb <- readRDS(sprintf("output/Objects/family_O_nb_phase4b_top%d_p%03d.rds",
                      TOPK, round(PTHR * 100)))
stopifnot(nb$n == length(q))
}

# =============================== ONE fold system over the 77, stratified =====
folds <- make_cv_folds(rst$y, "repeated_stratified_kfold", k = K_FOLD,
                       reps = REPS, seed = SEED)
stopifnot(length(folds$assignments) == REPS)

mass_vec <- function(u, node, ref) {
  p <- pulls[[u]]; ni <- node[qpos[[u]]]; ok <- !is.na(ni)
  mu <- 1 - sum(p$counts[ok]) / sum(p$counts)
  if (!any(ok)) return(list(a = NULL, mu = 1))
  a <- numeric(ref$K)
  av <- tapply(p$counts[ok], ref$membership[ni[ok]], sum)
  a[as.integer(names(av))] <- as.numeric(av)
  list(a = a / sum(a), mu = mu)
}

# ====================================================== STAGE features =======
if (STAGE == "features") {
  jobs <- list()
  for (r in seq_len(REPS)) {
    asg <- folds$assignments[[r]]
    for (kk in sort(unique(asg)))
      jobs[[length(jobs) + 1L]] <- list(r = r, kk = kk,
        tr = ALL77[asg != kk], te = ALL77[asg == kk])
  }
  say("\n%d nested references (k=%d x reps=%d) on %d cores ...",
      length(jobs), K_FOLD, REPS, RCORE)

  one_fold <- function(j) {
    # The test patients are Sigdel, so BOTH their D0 and their follow-up draw
    # must leave the reference. Sanders tp0 carries no Phase 4b outcome and
    # stays in, which keeps the reference large and stable.
    ids <- c(setdiff(SIG, j$te), SAN0)
    if (USE_FU_IN_REF) ids <- c(ids, fuid(j$tr))
    key <- digest(list("p4b_v1", THR, RSTAR, TOPK, EPS, SRT, sort(ids)))
    cf  <- file.path(FCACHE, sprintf("%s.rds", key))
    if (file.exists(cf)) return(readRDS(cf))
    t0 <- proc.time()[3]
    seqs <- sort(unique(unlist(lapply(pulls[ids], function(p) p$seqs), use.names = FALSE)))
    seqs <- seqs[grepl(VALID_AA, seqs)]
    ref  <- build_fold_reference(seqs, threshold = THR, rstar = RSTAR, seed = SEED)
    inr  <- logical(length(q)); for (s in ids) inr[qpos[[s]]] <- TRUE
    node <- project_from_neighbourhood(nb, inr)

    X <- t(vapply(ALL77, function(s) {
      pre  <- mass_vec(s, node, ref)
      post <- mass_vec(fuid(s), node, ref)
      if (is.null(pre$a) || is.null(post$a))
        return(setNames(c(rep(NA_real_, length(TFEAT)), pre$mu, post$mu),
                        c(TFEAT, "mass_unmatched_pre", "mass_unmatched_post")))
      lt <- immNephila::longitudinal_transport(
              pre$a, post$a, ref$C, method = "sinkhorn", epsilon = EPS,
              debias = TRUE, decompose = TRUE, short_range_threshold = SRT)
      # the plan is K x K and its indices ARE the communities, so identity
      # membership is correct; node-level membership truncates to the first K
      tf <- immNephila::transport_features(lt, membership = seq_len(ref$K))
      setNames(c(tf[TFEAT], pre$mu, post$mu),
               c(TFEAT, "mass_unmatched_pre", "mass_unmatched_post"))
    }, numeric(length(TFEAT) + 2L)))
    rownames(X) <- ALL77

    teM <- intersect(j$te, M50)
    out <- list(r = j$r, kk = j$kk, te = j$te, X = X,
                secs = unname(proc.time()[3] - t0),
                diag = list(n_ref_nodes = ref$n_nodes, n_ref_edges = ref$n_edges,
                            n_components = ref$n_components, K = ref$K,
                            K_giant = ref$K_giant, m = ref$m,
                            frac_far = ref$frac_far,
                            g6_d0 = median(X[j$te, "mass_unmatched_pre"]),
                            g6_fu = median(X[j$te, "mass_unmatched_post"]),
                            n_te = length(j$te), n_teM = length(teM),
                            ev_te = sum(y_all[j$te]),
                            ev_teM = if (length(teM)) sum(y_all[teM]) else 0L))
    saveRDS(out, cf); out
  }
  t0 <- proc.time()[3]
  res <- mclapply(jobs, function(j) tryCatch(one_fold(j), error = function(e)
           list(r = j$r, kk = j$kk, err = conditionMessage(e))),
         mc.cores = RCORE, mc.preschedule = FALSE)
  say("references done in %.1f min", (proc.time()[3] - t0) / 60)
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
  saveRDS(list(res = res, folds = folds, rst = rst, dec = dec, rc = rc,
               spec = list(reps = REPS, k = K_FOLD, eps = EPS, srt = SRT,
                           thr = THR, pthr = PTHR, topk = TOPK, rstar = RSTAR,
                           seed = SEED, caliper = RO$caliper,
                           reference = rc$chosen,
                           use_fu_in_ref = USE_FU_IN_REF)), FEATF)
  fd <- bind_rows(lapply(res, function(z) bind_cols(
    tibble(fold = sprintf("r%02d_k%02d", z$r, z$kk), secs = z$secs),
    as_tibble(z$diag))))
  write_csv(fd, file.path(OUT, tag("phase4b_fold_diagnostics.csv")))
  cat("\n---------------- per-fold reference, the G21 / G6 table ----------------\n")
  print(as.data.frame(fd %>% summarise(across(
    c(n_ref_nodes, K, m, frac_far, g6_d0, g6_fu, secs),
    list(min = ~min(., na.rm = TRUE), med = ~median(., na.rm = TRUE),
         max = ~max(., na.rm = TRUE))))))
  cat(sprintf("\n  G21 frac_far max %.4f (line 0.50) -> %s\n", max(fd$frac_far),
      if (max(fd$frac_far) <= 0.5) "every fold carries geometry" else "VIOLATED"))
  cat(sprintf("  G6  median mass_unmatched on HELD-OUT rows, max over folds: D0 %.4f FU %.4f (limit 0.25)\n",
      max(fd$g6_d0), max(fd$g6_fu)))
  cat(sprintf("  stability: n_ref_nodes %.3fx, K %.3fx, m %.3fx\n",
      max(fd$n_ref_nodes)/min(fd$n_ref_nodes), max(fd$K)/min(fd$K), max(fd$m)/min(fd$m)))
  cat(sprintf("  held-out events per fold: all %d-%d | matched %d-%d\n",
      min(fd$ev_te), max(fd$ev_te), min(fd$ev_teM), max(fd$ev_teM)))
  quit(save = "no")
}

# ====================================================== STAGE analyse =======
FE   <- readRDS(FEATF)
res  <- FE$res; folds <- FE$folds; REPS <- FE$spec$reps
stopifnot(identical(FE$rst$sample_id, ALL77))

oof_mat <- function(ids) {
  cn  <- colnames(res[[1]]$X)
  acc <- array(NA_real_, c(length(ids), length(cn), REPS),
               dimnames = list(ids, cn, NULL))
  for (z in res) {
    te <- intersect(z$te, ids)
    if (length(te)) acc[te, , z$r] <- z$X[te, , drop = FALSE]
  }
  miss <- mean(!is.finite(acc))
  if (miss > 0) message(sprintf(
    "  %.3f%% of (patient, feature, rep) cells non-finite", 100 * miss))
  if (miss > 0.02) stop(sprintf(
    "%.1f%% of held-out feature cells are non-finite. Fix the pipeline first.",
    100 * miss))
  list(mean = apply(acc, c(1, 2), function(v) mean(v, na.rm = TRUE)),
       sd   = apply(acc, c(1, 2), function(v) stats::sd(v, na.rm = TRUE)),
       miss = miss, raw = acc)
}

assert_pinned_direction("<", "phase 4b sign check")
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
         sign_established = (dl[1] > 0.5 | dl[3] < 0.5) &
                            (bq[[1]] > 0.5 | bq[[2]] < 0.5))
}

arm_table <- function(X, feats, yv, arm) {
  tb <- bind_rows(lapply(feats, function(f) bind_cols(
    tibble(arm = arm, feature = f), sign_check(X[, f], yv))))
  tb$q_bh <- stats::p.adjust(tb$p, method = "BH")
  tb$rho_depth <- vapply(feats, function(f)
    suppressWarnings(stats::cor(X[, f], X[, "d_log_nodes"], method = "spearman",
                                use = "complete.obs")), numeric(1))
  tb$g20_depth_renamed <- abs(tb$rho_depth) >= 0.90
  tb$sign <- ifelse(is.na(tb$auc), NA_character_,
                    ifelse(tb$auc > 0.5, "+", ifelse(tb$auc < 0.5, "-", "0")))
  tb
}

show_arm <- function(tb, label, binding, n, ev, depth_auc, interpretable) {
  cat(sprintf("\n================ %s  (%s) ================\n", label, binding))
  cat(sprintf("  n = %d, %d AR | G19 depth-delta-alone pinned AUC %.4f -> %s\n",
              n, ev, depth_auc,
              if (depth_auc >= 0.70) "FIRES: the arm reports depth" else "does not fire"))
  if (!interpretable)
    cat("  G25: these univariate numbers are NOT interpretable. Read the increment only.\n")
  cat(sprintf("  %-22s %5s %7s %16s %16s %8s %8s %7s %s\n", "feature", "sign",
              "AUC", "DeLong 95%", "bootstrap 95%", "p", "q(BH)", "rho_dep", ""))
  for (i in seq_len(nrow(tb))) with(tb[i, ], cat(sprintf(
    "  %-22s %5s %7.4f  [%.3f, %.3f]  [%.3f, %.3f] %8.4f %8.4f %+7.3f %s%s\n",
    feature, sign, auc, dl_lo, dl_hi, bs_lo, bs_hi, p, q_bh, rho_depth,
    if (isTRUE(sign_established)) "SIGN" else "", if (isTRUE(g20_depth_renamed)) " G20" else "")))
  # d_log_nodes is the forced depth term and a KNOWN artifact in 4b-F, where it
  # reads 0.674 by construction. Counting it among "features establishing a
  # sign" would let the artifact be read as a result, so it is reported apart
  # from the transport features rather than inside the same tally.
  hit <- tb$sign_established & tb$q_bh <= 0.05 & !is.na(tb$q_bh)
  k   <- sum(hit & tb$feature != "d_log_nodes")
  kd  <- sum(hit & tb$feature == "d_log_nodes")
  cat(sprintf("\n  -> %d of %d TRANSPORT/COVERAGE features establish a sign at BH q <= 0.05. %s\n",
              k, sum(tb$feature != "d_log_nodes"),
              if (k == 0L) "NULL under G11." else
              if (interpretable) "Reported WITH its CI, never as a point estimate." else
                "NOT a finding: G25 makes this arm's univariate numbers uninterpretable."))
  if (kd > 0L)
    cat("     d_log_nodes ALSO clears BH. That is the depth artifact detecting\n",
        "    itself, not a result, and it is excluded from the count above.\n", sep = "")
  invisible(k)
}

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
        stats::wilcox.test(fd$Xtr[ytr == 1L, f], fd$Xtr[ytr == 0L, f])$p.value,
        error = function(e) 1), numeric(1))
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

mv_cache <- function(ids, extra) {
  lapply(seq_len(REPS), function(r) {
    zz <- Filter(function(z) z$r == r, res)
    lapply(zz, function(z) {
      te <- intersect(z$te, ids); tr <- setdiff(ids, z$te)
      X  <- cbind(z$X[ids, , drop = FALSE], extra[ids, , drop = FALSE])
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

# Same estimand and same criterion as Phase 4a. The across-rep interval is NOT
# used: it declared a sign on fabricated noise in Phase 4a and is void.
mv_increment <- function(ids, extra, penalized, forced, label, n_perm) {
  cache <- mv_cache(ids, extra)
  yv <- y_all[ids]
  one <- function(yy, pen) mean(auc_by_rep(
    oof_predictions_forced(cache, yy, pen, forced, MAXF, SEED), yy), na.rm = TRUE)
  a0 <- one(yv, character(0)); a1 <- one(yv, penalized); d <- a1 - a0
  nul <- vapply(seq_len(n_perm), function(b) {
    set.seed(SEED + 7919L * b); yp <- sample(yv)
    one(yp, penalized) - one(yp, character(0))
  }, numeric(1))
  nul <- nul[is.finite(nul)]
  pv   <- (1 + sum(nul >= d)) / (1 + length(nul))
  mcse <- sqrt(pv * (1 - pv) / length(nul))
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
  ok2 <- pv <= 0.05 && bq[[1]] > 0
  cat(sprintf("\n  %s  (%s forced, unpenalised) | n %d, %d events\n",
              label, paste(forced, collapse = " + "), length(ids), sum(yv)))
  cat(sprintf("    C(depth)             = %.4f\n", a0))
  cat(sprintf("    C(depth + transport) = %.4f\n", a1))
  cat(sprintf("    Delta                = %+.4f | null mean %+.4f sd %.4f | one-sided p = %.4f (MC SE %.4f)\n",
              d, mean(nul), stats::sd(nul), pv, mcse))
  cat(sprintf("    bootstrap 95%% CI     = [%+.4f, %+.4f] over %d patient resamples\n",
              bq[[1]], bq[[2]], N_BOOT))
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
O <- oof_mat(ALL77)
XF <- cbind(O$mean, depth_all[ALL77, , drop = FALSE])
XM <- XF[M50, , drop = FALSE]

cat("\n########################  PHASE 4b  ########################\n")
cat(sprintf("reference: %s | epsilon %g | srt %g | reps %d, k %d\n",
            FE$spec$reference %||% "(unrecorded)", FE$spec$eps, FE$spec$srt,
            REPS, K_FOLD))
cat("DIAGNOSTIC (G12/F16). The 16 sealed pairs stay sealed (G27): n is 77 and 50, never 93.\n")
fd <- read_csv(file.path(OUT, tag("phase4b_fold_diagnostics.csv")), show_col_types = FALSE)
cat(sprintf("G21 frac_far max %.4f (line 0.50) -> %s\n", max(fd$frac_far),
            if (max(fd$frac_far) <= 0.5) "every fold carries geometry" else "VIOLATED"))
cat(sprintf("G6  held-out median mass_unmatched, max over folds: D0 %.4f FU %.4f (limit 0.25) -> %s\n",
            max(fd$g6_d0), max(fd$g6_fu),
            if (max(c(fd$g6_d0, fd$g6_fu)) <= 0.25) "SATISFIED" else
              "VIOLATED -- the arm is not reportable"))
cat(sprintf("\nG26, the confound that cannot be fixed: the AR second draw is at rejection\n"))
cat(sprintf("  (median 3.6 months, range 0-17, SD 5.1) and the STA second draw is at\n"))
cat(sprintf("  6 months (median 6.0, range 5-9, SD 0.7). Per-patient times do not exist\n"))
cat(sprintf("  in this dataset, so no estimate below is timing-controlled.\n"))

g19M <- sign_check(XM[, "d_log_nodes"], y_all[M50])$auc
g19F <- sign_check(XF[, "d_log_nodes"], y_all[ALL77])$auc
tM <- arm_table(XM, LFEAT, y_all[M50],   "4b-M")
tF <- arm_table(XF, LFEAT, y_all[ALL77], "4b-F")
kM <- show_arm(tM, "4b-M  Sigdel D0 -> second draw, DEPTH-MATCHED",
               sprintf("PRIMARY, caliper %.2f log10 on D0 nodes", FE$spec$caliper),
               50L, 25L, g19M, TRUE)
kF <- show_arm(tF, "4b-F  Sigdel D0 -> second draw, ALL WORKING PAIRS",
               "SECONDARY, increment only (G25)", 77L, 35L, g19F, FALSE)

cat("\n======== secondary: the multivariate increment, depth differenced out ========\n")
N_PERM_MV <- as.integer(Sys.getenv("P4B_NPERM", "500"))
mv <- bind_rows(
  mv_increment(M50,   depth_all, c(TFEAT, NUIS[1:2]),
               c("d_log_nodes", "d_log_edges"), "4b-M", N_PERM_MV),
  mv_increment(ALL77, depth_all, c(TFEAT, NUIS[1:2]),
               c("d_log_nodes", "d_log_edges"), "4b-F", N_PERM_MV))

# --------- expectation 4 (G28): is total_wasserstein smaller in AR? ---------
cat("\n================ G28: the pre-stated temporal artifact ================\n")
cat("Expectation 4 of the pre-registration: total_wasserstein will be SMALLER in\n")
cat("AR because the AR interval is a median 2.4 months shorter. Less elapsed time\n")
cat("means less repertoire change. If AR < STA is observed it is confounded.\n")
cat("This is a DESCRIPTIVE direction check with no uncertainty attached, and a\n")
cat("noise run cannot validate it: on fabricated features the direction is\n")
cat("arbitrary. It is read only alongside the sign check above.\n")
for (nm in c("4b-M", "4b-F")) {
  X <- if (nm == "4b-M") XM else XF; ids <- rownames(X); yv <- y_all[ids]
  tw <- X[, "total_wasserstein"]
  cat(sprintf("  %s  median total_wasserstein: AR %.5f | STA %.5f -> AR is %s\n",
      nm, median(tw[yv == 1L]), median(tw[yv == 0L]),
      if (median(tw[yv == 1L]) < median(tw[yv == 0L]))
        "SMALLER, as pre-stated. CONFOUNDED with interval, not reported as biology."
      else "larger, against the pre-stated direction."))
}

write_csv(bind_rows(tM, tF), file.path(OUT, tag("phase4b_sign_checks.csv")))
write_csv(mv, file.path(OUT, tag("phase4b_multivariate.csv")))
write_csv(as_tibble(O$sd, rownames = "sample_id"),
          file.path(OUT, tag("phase4b_feature_stability.csv")))
saveRDS(list(tM = tM, tF = tF, mv = mv, XF = XF, XM = XM, O = O,
             g19 = c(M = g19M, F = g19F), fd = fd), RESF)
cat(sprintf("\nwrote %s\n      %s\n      %s\n",
            file.path(OUT, tag("phase4b_sign_checks.csv")),
            file.path(OUT, tag("phase4b_multivariate.csv")), RESF))
