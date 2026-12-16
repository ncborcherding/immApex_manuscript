# ---------------------------------------------------------------------------
# Aim C: the controlled position test in liver
#
# Pre-registered in output/Summaries/Allo/PREREG_savage_contrast.md. Read that
# first. Every constant here is fixed there and none of it is tuned.
#
# The question Savage_2020 can answer and no other cohort in this project can:
# is the network position of an alloreactive clone specific to the donor, or is
# it a property of any clone that expanded in an MLR? Each patient gives a
# donor-stimulated and a third-party-stimulated MLR from one blood draw, one
# sort and one sequencing run, so the two arms differ in the stimulator alone.
#
# Three design choices carry the whole analysis, and each one fixes a specific
# failure of the first attempt.
#
# 1. DEPTH MATCHING REPLACES RAREFACTION. Within (patient, subset) the two arms
#    differ in clone count by up to 33-fold. theta* is 82 percent node count
#    (R2 = 0.822, construction map), so graphs of unequal node count sit at
#    unequal theta* and their degree distributions are not comparable. Draw N =
#    min(clones) uniformly from each arm and both graphs land on the same
#    theta*. Uniform over clones, not over templates, so the draw does not
#    enrich for abundant clones and therefore not for reactive ones.
#
# 2. CONDITIONAL LOGISTIC REPLACES 1:1 MATCHING. match_controls() discarded
#    every reactive clone whose stratum could not supply a control, which is
#    exactly the confounded case, and still left residual abundance at AUC
#    0.523. A conditional likelihood stratified on the same bands uses every
#    clone in every informative stratum and spends one parameter, not a sample.
#
# 3. ONE CONSTRUCTION, ONE TARGET, ONE FEATURE. The first attempt tested 52
#    constructions at n = 5, where the exact signed-rank floor is p = 0.0312.
#    BH over 52 cells could never reach q = 0.05, so the criterion was
#    unreachable whatever the data showed. Fixing the construction in advance
#    is what makes the test exist.
#
# The label is computed at FULL depth and never rarefied. It is Savage's
# published quantity and it needs all the depth it has. Rarefaction chooses
# which clones are nodes; it does not get to choose which clones are reactive.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table); library(survival); library(igraph)
})

# Pre-registered and not tunable ---------------------------------------------
CONTRAST_SPEC     <- data.table(construction_id = "levenshtein|length|none",
                                dist_type = "levenshtein", normalize = "length",
                                blocking = "none")
CONTRAST_K        <- 4L      # nearest the percolation crossing, giant 0.473
CONTRAST_MIN_EV   <- 10L     # 10 informative events per model parameter, 1 param
CONTRAST_LEN_BIN  <- 3L
CONTRAST_USE_V    <- FALSE   # construction does not block on V
CONTRAST_SEED     <- 42L
CONTRAST_FEATURES <- c("degree", "kcore", "clust", "comp_frac")
CONTRAST_PRIMARY  <- "degree"
CONTRAST_ALPHA    <- 0.025
CONTRAST_MIN_DB   <- 0.20    # log-OR per pooled-pair SD, OR 1.22
CONTRAST_MIN_N    <- 6L      # 1/2^n <= alpha

#' (patient, subset) cells holding both MLR arms
#' @export
contrast_cells <- function(manifest_dir = "output/Manifests") {
  p <- labeled_pairs("savage", manifest_dir)
  w <- dcast(p, patient + subset ~ arm,
             value.var = c("path_stim", "path_unstim", "n_templates_stim"))
  w <- w[!is.na(path_stim_Donor) & !is.na(path_stim_ThirdParty)]
  w[, cell_id := sprintf("savage|%s|%s", patient, subset)]
  w[]
}

#' Label both arms of one cell at full depth
#' @export
label_cell <- function(cell, fold = ALLO_FOLD_BY_COHORT[["Savage"]]) {
  one <- function(ps, pu) {
    S <- read_adaptive_merged(ps); U <- read_adaptive_merged(pu)
    if (is.null(S) || is.null(U) || !nrow(S) || !nrow(U)) return(NULL)
    call_alloreactive(S, U, rule = "diffabund", fold = fold)
  }
  D  <- one(cell$path_stim_Donor,      cell$path_unstim_Donor)
  TP <- one(cell$path_stim_ThirdParty, cell$path_unstim_ThirdParty)
  if (is.null(D) || is.null(TP)) return(NULL)
  list(Donor = D, ThirdParty = TP)
}

#' Draw a common node count from each arm
#'
#' Uniform without replacement over clones. The RNG is restored on exit so a
#' caller's stream is untouched.
#' @export
match_node_count <- function(arms, seed = CONTRAST_SEED) {
  old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit({ if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv) }, add = TRUE)
  set.seed(seed)
  N <- min(vapply(arms, nrow, 1L))
  lapply(arms, function(d) {
    idx <- if (nrow(d) <= N) seq_len(nrow(d)) else sort(sample.int(nrow(d), N))
    copy(d[idx])
  })
}

#' Label-blind network position for every node
#'
#' Built on all N matched nodes, not on the analysis subset, because a clone's
#' degree is the count of its real neighbours in the repertoire. Features are
#' read at theta* for the target degree, so every graph carries the same mean
#' degree by construction.
#' @export
cell_features <- function(d, spec = CONTRAST_SPEC, k_target = CONTRAST_K) {
  b <- build_edges_cached(d, spec, k_max = max(8L, 2L * k_target),
                          theta_ladder = c(0.35, 0.55, 0.75, 0.90))
  if (is.null(b)) return(NULL)
  ts <- solve_theta_star(b$edges$dist, b$n_nodes, k_target)
  if (!ts$reached) return(NULL)
  E <- b$edges[dist <= ts$theta]
  n <- b$n_nodes
  g <- igraph::make_empty_graph(n, directed = FALSE)
  if (nrow(E)) g <- igraph::add_edges(g, as.vector(t(as.matrix(E[, .(from, to)]))))
  comp <- igraph::components(g)
  lc <- igraph::transitivity(g, type = "local", isolates = "zero")
  out <- copy(d)
  out[, `:=`(degree    = igraph::degree(g),
             kcore     = igraph::coreness(g),
             clust     = ifelse(is.nan(lc), 0, lc),
             comp_frac = comp$csize[comp$membership] / n,
             theta     = ts$theta,
             n_nodes   = n)]
  out[]
}

#' Conditional-logistic fit for one arm
#'
#' One parameter. Strata are exact on log2 abundance band crossed with a 3-aa
#' length band, so the conditional likelihood keeps only strata holding both a
#' reactive and a non-reactive clone. That informative set is reported, because
#' it and not the raw reactive count is the effective sample size.
#' @export
fit_arm <- function(a, feature, center, scale) {
  if (is.null(a) || !nrow(a)) return(NULL)
  x <- a[[feature]]
  a <- copy(a)[, z := (x - center) / scale]
  s <- a[, .(nr = sum(reactive), nn = sum(!reactive)), by = stratum]
  inf <- s[nr > 0 & nn > 0]$stratum
  a <- a[stratum %in% inf]
  if (!nrow(a)) return(data.table(beta = NA_real_, se = NA_real_,
                                  n_events = 0L, n_strata = 0L, ok = FALSE))
  fit <- tryCatch(survival::clogit(reactive ~ z + strata(stratum), data = a),
                  error = function(e) NULL, warning = function(w) NULL)
  if (is.null(fit) || !is.finite(coef(fit)[["z"]])) {
    return(data.table(beta = NA_real_, se = NA_real_, n_events = sum(a$reactive),
                      n_strata = uniqueN(a$stratum), ok = FALSE))
  }
  data.table(beta = unname(coef(fit)[["z"]]),
             se = unname(sqrt(diag(vcov(fit)))[["z"]]),
             n_events = sum(a$reactive), n_strata = uniqueN(a$stratum), ok = TRUE)
}

#' Both arms of one cell, every feature
#'
#' z is standardised across the two arms POOLED, so beta_donor and
#' beta_thirdparty share one scale and their difference means something.
#' @export
fit_cell <- function(fd, ftp, features = CONTRAST_FEATURES,
                     min_events = CONTRAST_MIN_EV, use_v = CONTRAST_USE_V,
                     len_bin = CONTRAST_LEN_BIN, permute = FALSE, perm_seed = 1L) {
  ad  <- fd[passes_floor  == TRUE]
  atp <- ftp[passes_floor == TRUE]
  if (!nrow(ad) || !nrow(atp)) return(NULL)
  assign_strata(ad,  n_bins = 10L, len_bin = len_bin, use_v = use_v)
  assign_strata(atp, n_bins = 10L, len_bin = len_bin, use_v = use_v)

  if (permute) {
    old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
    on.exit({ if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv) }, add = TRUE)
    set.seed(perm_seed)
    ad[,  reactive := sample(reactive), by = stratum]
    atp[, reactive := sample(reactive), by = stratum]
  }

  rbindlist(lapply(features, function(f) {
    pooled <- c(ad[[f]], atp[[f]])
    sc <- stats::sd(pooled); if (!is.finite(sc) || sc == 0) sc <- 1
    ct <- mean(pooled)
    bd  <- fit_arm(ad,  f, ct, sc)
    btp <- fit_arm(atp, f, ct, sc)
    if (is.null(bd) || is.null(btp)) return(NULL)
    data.table(feature = f,
               beta_donor = bd$beta, se_donor = bd$se,
               ev_donor = bd$n_events, st_donor = bd$n_strata, ok_donor = bd$ok,
               beta_tp = btp$beta, se_tp = btp$se,
               ev_tp = btp$n_events, st_tp = btp$n_strata, ok_tp = btp$ok,
               d_beta = bd$beta - btp$beta,
               min_events = min(bd$n_events, btp$n_events),
               passes_floor_ev = min(bd$n_events, btp$n_events) >= min_events,
               sd_pooled = sc)
  }))
}

#' Every cell at one seed
#' @export
run_contrast_cells <- function(cells, labels, seed = CONTRAST_SEED,
                               permute = FALSE, perm_seed = 1L,
                               spec = CONTRAST_SPEC, k_target = CONTRAST_K) {
  rbindlist(lapply(seq_len(nrow(cells)), function(i) {
    cid <- cells$cell_id[i]
    arms <- labels[[cid]]
    if (is.null(arms)) return(NULL)
    m <- match_node_count(arms, seed = seed)
    fd  <- cell_features(m$Donor,      spec, k_target)
    ftp <- cell_features(m$ThirdParty, spec, k_target)
    if (is.null(fd) || is.null(ftp)) return(NULL)
    r <- fit_cell(fd, ftp, permute = permute, perm_seed = perm_seed)
    if (is.null(r) || !nrow(r)) return(NULL)
    cbind(data.table(cell_id = cid, patient = cells$patient[i],
                     subset = cells$subset[i], seed = seed,
                     n_nodes = fd$n_nodes[1],
                     theta_donor = fd$theta[1], theta_tp = ftp$theta[1]), r)
  }))
}

#' Patient-level statistic and the pre-registered test
#'
#' d_beta is averaged over available subsets within patient, simple mean, so
#' the deeper library does not dominate. The test is the exact one-sided
#' signed-rank on the per-patient values, n = patients, never n = cells.
#' @export
contrast_test <- function(cellres, feature = CONTRAST_PRIMARY,
                          min_events = CONTRAST_MIN_EV, alpha = CONTRAST_ALPHA,
                          min_db = CONTRAST_MIN_DB, min_n = CONTRAST_MIN_N) {
  f_want <- feature
  ev_min <- min_events
  r <- cellres[feature == f_want & ok_donor == TRUE & ok_tp == TRUE &
               min_events >= ev_min]
  if (!nrow(r)) return(NULL)
  pp <- r[, .(d_beta = mean(d_beta), beta_donor = mean(beta_donor),
              beta_tp = mean(beta_tp), n_cells = .N,
              min_events = min(min_events)), by = patient]
  n <- nrow(pp)
  wt <- if (n >= 2L) stats::wilcox.test(pp$d_beta, alternative = "greater",
                                       exact = TRUE) else NULL
  data.table(feature = feature, n_patients = n, n_cells = nrow(r),
             estimable = n >= min_n,
             median_d_beta = stats::median(pp$d_beta),
             n_positive = sum(pp$d_beta > 0),
             median_beta_donor = stats::median(pp$beta_donor),
             median_beta_tp = stats::median(pp$beta_tp),
             p_one_sided = if (is.null(wt)) NA_real_ else unname(wt$p.value),
             p_floor = 1 / 2^n,
             crit_effect = stats::median(pp$d_beta) >= min_db,
             crit_p = if (is.null(wt)) FALSE else unname(wt$p.value) <= alpha,
             crit_donor_pos = stats::median(pp$beta_donor) > 0)
}

#' Build the matched graphs once per seed and keep them
#'
#' Graph construction dominates the cost and does not depend on the label, so
#' the permutation null must reuse these rather than rebuild 32 graphs per
#' draw. Rebuilding them made a 200-draw null a three-hour job for no reason.
#' @export
build_contrast_features <- function(cells, labels, seed = CONTRAST_SEED,
                                    spec = CONTRAST_SPEC, k_target = CONTRAST_K) {
  setNames(lapply(seq_len(nrow(cells)), function(i) {
    arms <- labels[[cells$cell_id[i]]]
    if (is.null(arms)) return(NULL)
    m <- match_node_count(arms, seed = seed)
    fd  <- cell_features(m$Donor,      spec, k_target)
    ftp <- cell_features(m$ThirdParty, spec, k_target)
    if (is.null(fd) || is.null(ftp)) return(NULL)
    list(Donor = fd, ThirdParty = ftp)
  }), cells$cell_id)
}

#' Fit every cell from pre-built features
#' @export
contrast_from_features <- function(FE, cells, seed = CONTRAST_SEED,
                                   permute = FALSE, perm_seed = 1L, ...) {
  rbindlist(lapply(seq_len(nrow(cells)), function(i) {
    cid <- cells$cell_id[i]
    f <- FE[[cid]]
    if (is.null(f)) return(NULL)
    r <- fit_cell(f$Donor, f$ThirdParty, permute = permute, perm_seed = perm_seed, ...)
    if (is.null(r) || !nrow(r)) return(NULL)
    cbind(data.table(cell_id = cid, patient = cells$patient[i],
                     subset = cells$subset[i], seed = seed,
                     n_nodes = f$Donor$n_nodes[1],
                     theta_donor = f$Donor$theta[1], theta_tp = f$ThirdParty$theta[1]), r)
  }))
}
