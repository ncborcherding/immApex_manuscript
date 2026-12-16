# =============================================================================
# R/core/family_O.R -- transport features against a per-fold reference graph
#
# IN THIS REPO, NOT THE PACKAGE, until the arm has a verdict.
#
# Pre-registered 2026-11-23 in output/Summaries/Design/PREREG_FAMILY_O_T030.md
# and config.yml frozen_spec.transport. Parameters are READ FROM THE CONFIG, not
# written here, so the spec and the code cannot drift apart.
#
# WHY THIS ROUTES AROUND immNephila's OWN REFERENCE BUILDER.
#   build_reference_graph(filter_v = TRUE) is broken for this use: transport.R:196
#   matches on sequence alone while nodes are (seq, v) pairs, and
#   map_repertoire_distribution():383 matches vertex_attr("cdr3_aa"), which then
#   holds duplicates, so match() sends all of a sequence's mass to one arbitrary
#   V-gene node. We collapse by amino_acid alone with filter_v = FALSE.
#   With filter_v = FALSE the package's own path reduces to
#     immApex::buildNetwork(input.sequences, threshold, dist_type = "levenshtein",
#                           normalize = "maxlen", output = "edges", weight = "dist")
#   which is called directly here. assert_reference_matches_package() checks the
#   two agree, so the equivalence is verified rather than asserted.
#
#   map_repertoire_distribution() matches by EXACT STRING EQUALITY
#   (transport.R:383). Measured mass coverage that way: 3.6% at a top-1000
#   union. That is the class of number this project exists not to publish, so
#   project_onto_reference() does a nearest-reference-node projection instead.
# =============================================================================

#' Collapse a patient's pull to its top-k rarefied clonotypes
#' @keywords internal
o_pull_topk <- function(pull, top_k) {
  res <- pull$res
  lapply(seq_len(nrow(res)), function(i) {
    s <- res$seqs[[i]]; c0 <- res$cnts[[i]]
    j <- seq_len(min(top_k, length(s)))
    list(sample_id = res$sample_id[i], seqs = s[j], counts = c0[j])
  })
}

#' Build a reference graph from training patients only
#'
#' @param train_ids sample ids of the TRAINING patients
#' @param pulls output of o_pull_topk(): per-patient rarefied top-k clonotypes
#' @param threshold graph threshold (0.30, pre-registered)
#' @param rstar CPM resolution, chosen ONCE on the all-data reference and held
#'   fixed in every fold. Re-tuning per fold would make folds incomparable.
#' @return the reference plus everything the featurizer needs from it
#' @export
build_fold_reference <- function(seqs, threshold = 0.30,
                                 rstar = 2.05353e-4, seed = 42L,
                                 verbose = FALSE) {
  # `seqs` arrives already sorted and alphabet-filtered, so graph node i is
  # seqs[i] and the ordering is reproducible across folds and runs.
  n <- length(seqs)
  if (n < 100L) stop("reference has ", n, " sequences; something is wrong.")

  e <- immApex::buildNetwork(input.sequences = seqs, threshold = threshold,
                             dist_type = "levenshtein", normalize = "maxlen",
                             output = "edges", weight = "dist")
  g <- igraph::make_empty_graph(n, directed = FALSE)
  if (!is.null(e) && nrow(e) > 0L) {
    fr <- as.integer(e$from); to <- as.integer(e$to)
    ok <- fr != to
    el <- unique(cbind(pmin(fr[ok], to[ok]), pmax(fr[ok], to[ok])))
    g  <- igraph::add_edges(g, as.vector(t(el)))
  }
  igraph::V(g)$name <- seqs
  igraph::E(g)$weight <- 1            # weight_mode "binary": geodesic = hop count

  fc    <- igraph::components(g)
  giant <- which.max(fc$csize)

  cm  <- immNephila::detect_communities(g, method = "leiden", resolution = rstar,
                                        objective = "cpm", n_iterations = 10,
                                        seed = seed)
  mem <- match(cm$membership, sort(unique(cm$membership)))
  K   <- length(unique(mem))
  giant_comms <- sort(unique(mem[fc$membership == giant]))
  K_giant <- length(giant_comms)
  n_other <- K - K_giant

  # coarse cost; the dense K x K is the representation `coarse = TRUE` exists for
  C <- immNephila::compute_graph_distances(g, coarse = TRUE, membership = mem)
  far <- max(C)
  frac_far <- mean(C == far)

  # community-level reference quantities the features weight by
  csize <- as.numeric(table(mem))
  el2   <- igraph::as_edgelist(g, names = FALSE)
  ci    <- mem[el2[, 1]]; cj <- mem[el2[, 2]]; inter <- ci != cj
  cg    <- igraph::make_empty_graph(K, directed = FALSE)
  if (any(inter)) cg <- igraph::add_edges(cg, as.vector(t(unique(
    cbind(pmin(ci[inter], cj[inter]), pmax(ci[inter], cj[inter]))))))
  cdeg <- igraph::degree(cg)

  list(seqs = seqs, membership = mem, K = K, K_giant = K_giant,
       n_other = n_other, m = K_giant / max(1L, n_other),
       giant_comms = giant_comms, C = C, far = far, frac_far = frac_far,
       comm_size = csize, comm_degree = cdeg,
       n_nodes = n, n_edges = igraph::ecount(g), n_components = fc$no,
       giant_nodes = max(fc$csize), rstar = rstar, threshold = threshold)
}

#' All-pairs neighbourhood of the query union, computed ONCE
#'
#' Every fold reference is a SUBSET of the query union: the union is all 205
#' patients' top-k sequences and a fold reference is the training patients'.
#' So the nearest reference neighbour of a query, in any fold, is its nearest
#' neighbour within that subset -- readable from one all-pairs neighbour list
#' instead of a fresh fuzzy search per fold.
#'
#' Measured: the per-fold stringdist search costs 560 s. This precomputation
#' costs ~5 min once and reduces each fold to a vectorised lookup.
#'
#' Rows are sorted by (query, distance, neighbour index), so the FIRST matching
#' row per query is the nearest neighbour, ties broken by the smallest index --
#' deterministic, which `amatch`'s internal tie-break is not.
#' @export
build_query_neighbourhood <- function(q_sorted, threshold = 0.20) {
  e <- immApex::buildNetwork(input.sequences = q_sorted, threshold = threshold,
                             dist_type = "levenshtein", normalize = "maxlen",
                             output = "edges", weight = "dist")
  if (is.null(e) || nrow(e) == 0L)
    return(list(i = integer(0), j = integer(0), d = numeric(0),
                n = length(q_sorted), threshold = threshold, n_edges = 0L))
  dcol <- if ("dist" %in% names(e)) "dist" else "distance"
  fr <- as.integer(e$from); to <- as.integer(e$to); dd <- as.numeric(e[[dcol]])
  ok <- fr != to & is.finite(dd) & dd <= threshold
  fr <- fr[ok]; to <- to[ok]; dd <- dd[ok]
  i <- c(fr, to); j <- c(to, fr); d <- c(dd, dd)
  o <- order(i, d, j)
  list(i = i[o], j = j[o], d = d[o], n = length(q_sorted),
       threshold = threshold, n_edges = length(fr))
}

#' Project every query onto a fold reference, by lookup
#'
#' @param nb output of build_query_neighbourhood()
#' @param in_ref logical over the query union: is this sequence in the reference
#' @return integer over the query union: the index INTO THE REFERENCE
#'   (1..sum(in_ref)), or NA when nothing lies within the threshold
#' @export
project_from_neighbourhood <- function(nb, in_ref) {
  stopifnot(length(in_ref) == nb$n)
  out <- rep(NA_integer_, nb$n)
  # a query that is itself in the reference maps to itself: the distance-0 case
  out[in_ref] <- which(in_ref)
  if (length(nb$i)) {
    need <- !in_ref
    keep <- which(need[nb$i] & in_ref[nb$j])
    if (length(keep)) {
      first <- keep[!duplicated(nb$i[keep])]      # rows are (i, d, j)-sorted
      out[nb$i[first]] <- nb$j[first]
    }
  }
  rank_in_ref <- integer(nb$n)
  rank_in_ref[which(in_ref)] <- seq_len(sum(in_ref))
  res <- rep(NA_integer_, nb$n)
  got <- !is.na(out)
  res[got] <- rank_in_ref[out[got]]
  res
}

#' Nearest-reference-node projection
#'
#' Exact string equality covers 3.6% of a repertoire's mass at this reference
#' size, so every query sequence is mapped to its NEAREST reference sequence
#' within `threshold` normalised Levenshtein. Exact matches are the distance-0
#' case and are taken first, for free.
#'
#' Blocked by (query length, reference length) with the EXACT normalised bound
#' lv <= threshold * max(Lq, Lr). Since lv >= |Lq - Lr|, any block with
#' |Lq - Lr| above that bound is pruned without a single comparison.
#'
#' @return integer vector over `q_seqs`: the reference index, or NA if nothing
#'   lies within the threshold
#' @export
project_onto_reference <- function(q_seqs, ref_seqs, threshold = 0.20,
                                   nthread = 1L) {
  best_idx <- match(q_seqs, ref_seqs)
  best_d   <- ifelse(is.na(best_idx), Inf, 0)
  need     <- which(is.na(best_idx))
  if (!length(need)) return(best_idx)

  qn <- nchar(q_seqs); rn <- nchar(ref_seqs)
  r_by_len <- split(seq_along(ref_seqs), rn)
  for (lq in sort(unique(qn[need]))) {
    qi <- need[qn[need] == lq]
    if (!length(qi)) next
    for (lrc in names(r_by_len)) {
      lr <- as.integer(lrc)
      mx <- max(lq, lr)
      md <- floor(threshold * mx)
      if (abs(lq - lr) > md || md < 1L) next
      ri <- r_by_len[[lrc]]
      am <- stringdist::amatch(q_seqs[qi], ref_seqs[ri], method = "lv",
                               maxDist = md, nthread = nthread)
      hit <- which(!is.na(am))
      if (!length(hit)) next
      d <- stringdist::stringdist(q_seqs[qi[hit]], ref_seqs[ri[am[hit]]],
                                  method = "lv", nthread = nthread) / mx
      upd <- hit[d < best_d[qi[hit]]]
      if (length(upd)) {
        best_d[qi[upd]]   <- d[match(upd, hit)]
        best_idx[qi[upd]] <- ri[am[upd]]
      }
    }
  }
  best_idx
}

#' The 11 O_self features for one patient
#'
#' Composition-free of other patients: no patient-to-patient transport. Every
#' feature is a function of a normalised mass vector `a` over the SHARED
#' reference's communities plus fixed reference quantities, so none scales with
#' the patient's own sequencing depth -- the patient has no graph of their own,
#' and every patient contributes exactly top_k sequences.
#' @keywords internal
o_self_one <- function(seqs, counts, node_idx, ref) {
  tot <- sum(counts)
  ok  <- !is.na(node_idx)
  n_matched      <- sum(ok)
  frac_unmatched <- 1 - n_matched / length(seqs)                  # rows
  mass_unmatched <- 1 - (if (tot > 0) sum(counts[ok]) / tot else 0)  # mass
  if (!n_matched) {
    return(c(mass_unmatched = 1, frac_unmatched = 1, log1p_n_matched = 0,
             ref_dispersion = NA_real_, ref_self_entropy = NA_real_,
             ref_self_gini = NA_real_, max_community_mass = NA_real_,
             mass_on_giant = NA_real_, mass_wtd_comm_size = NA_real_,
             mass_wtd_degree = NA_real_, n_comm_occupied_eff = NA_real_))
  }
  # mass over communities, normalised over MATCHED mass: `a` sums to 1, which
  # is what makes every feature below scale-free in depth. The unmatched part
  # is not thrown away -- it is the first two nuisance features.
  a <- numeric(ref$K)
  cm <- ref$membership[node_idx[ok]]
  a[] <- 0
  av <- tapply(counts[ok], cm, sum)
  a[as.integer(names(av))] <- as.numeric(av)
  a <- a / sum(a)

  H <- immNephila:::shannon_entropy(a)      # log2
  c(mass_unmatched      = mass_unmatched,
    frac_unmatched      = frac_unmatched,
    log1p_n_matched     = log1p(n_matched),
    # the genuinely transport-flavoured scalar: one quadratic form, no Sinkhorn
    ref_dispersion      = as.numeric(crossprod(a, ref$C %*% a)),
    ref_self_entropy    = H,
    ref_self_gini       = immNephila:::gini_coefficient(a),
    max_community_mass  = max(a),
    mass_on_giant       = sum(a[ref$giant_comms]),
    mass_wtd_comm_size  = sum(a * ref$comm_size) / ref$n_nodes,
    mass_wtd_degree     = sum(a * ref$comm_degree),
    # PRE-REGISTERED as exp(shannon_entropy(a)). shannon_entropy() is log2, so
    # the effective COUNT is 2^H; exp(H) is not an effective count of anything.
    # 2^H is used and the deviation recorded. Monotone in H either way, so this
    # column is rank-identical to ref_self_entropy and PERFECTLY REDUNDANT with
    # it under any rank statistic -- flagged, not silently dropped, because the
    # pre-registration declared 11 features.
    n_comm_occupied_eff = 2^H)
}

O_SELF_NAMES <- c("mass_unmatched", "frac_unmatched", "log1p_n_matched",
                  "ref_dispersion", "ref_self_entropy", "ref_self_gini",
                  "max_community_mass", "mass_on_giant", "mass_wtd_comm_size",
                  "mass_wtd_degree", "n_comm_occupied_eff")

#' Featurizer factory for the nested gate
#'
#' Returns function(train_idx, ids, fold_tag). The LABEL IS NEVER IN SCOPE: the
#' closure holds only the pulls, the precomputed neighbourhood and the
#' pre-registered spec. assert_featurize_blind() scans this closure, which is
#' why this is a factory rather than a top-level function.
#' @export
make_O_self_featurizer <- function(pulls, nb, q_sorted, threshold = 0.30,
                                   rstar = 2.05353e-4, seed = 42L,
                                   verbose = FALSE) {
  sid   <- vapply(pulls, function(p) p$sample_id, character(1))
  qpos  <- lapply(pulls, function(p) match(p$seqs, q_sorted))
  names(qpos) <- sid
  function(train_idx, ids, fold_tag) {
    tr_ids  <- ids[train_idx]
    in_ref  <- logical(length(q_sorted))
    for (s in tr_ids) in_ref[qpos[[s]]] <- TRUE
    ref     <- build_fold_reference(q_sorted[in_ref], threshold = threshold,
                                    rstar = rstar, seed = seed, verbose = verbose)
    node_of <- project_from_neighbourhood(nb, in_ref)
    X <- t(vapply(ids, function(s) {
      p <- pulls[[which(sid == s)]]
      o_self_one(p$seqs, p$counts, node_of[qpos[[s]]], ref)
    }, numeric(length(O_SELF_NAMES))))
    rownames(X) <- ids; colnames(X) <- O_SELF_NAMES
    list(X = X, p_names = O_SELF_NAMES,
         diagnostics = list(
           n_ref_nodes = ref$n_nodes, n_ref_edges = ref$n_edges,
           n_components = ref$n_components, K = ref$K, K_giant = ref$K_giant,
           n_other = ref$n_other, m = ref$m, frac_far = ref$frac_far,
           proj_rate = mean(!is.na(node_of)),
           median_mass_unmatched = stats::median(X[, "mass_unmatched"]),
           note = sprintf("ref %s nodes | K %s m %.2f frac_far %.3f | mass_unmatched med %.3f",
                          format(ref$n_nodes, big.mark = ","),
                          format(ref$K, big.mark = ","), ref$m, ref$frac_far,
                          stats::median(X[, "mass_unmatched"]))))
  }
}

#' Free correctness check: does the direct build reproduce the package's?
#' @export
assert_reference_matches_package <- function(ref, threshold = 0.30) {
  g2 <- immNephila::build_reference_graph(
          data.frame(cdr3_aa = ref$seqs, sample_id = "x", count = 1L),
          seq_col = "cdr3_aa", sample_col = "sample_id", count_col = "count",
          method = "normalized_levenshtein", threshold = threshold,
          weight_mode = "binary", filter_v = FALSE, verbose = FALSE)
  list(n_nodes_match = igraph::vcount(g2) == ref$n_nodes,
       n_edges_match = igraph::ecount(g2) == ref$n_edges,
       pkg_nodes = igraph::vcount(g2), pkg_edges = igraph::ecount(g2),
       own_nodes = ref$n_nodes, own_edges = ref$n_edges)
}

# =============================================================================
# O_land -- the landmark-free patient-to-patient arm.
#
# PRE-REGISTERED as 12 features (config frozen_spec.transport$o_land_n_features)
# and PRE-STATED TO FAIL on reference composition: the nested training fold is
# 80% of 151 Sigdel + 80% of 54 Sanders = 74% Sigdel, so "distance from me to
# the training patients" is mechanically smaller for a Sigdel patient for a
# reason about cohort SIZES, not repertoire biology. Under G8 that FAIL is
# uninformative about geometry and is reported as such.
#
# Why order statistics and not L landmarks: landmark j is a different patient
# in every fold, so no column has cross-fold meaning, max_feature becomes
# uninterpretable, and the "is O just T again" table has no stable rows. Order
# statistics are invariant to training-fold permutation and every column means
# the same thing in every fold, which is what strict_p_names = TRUE requires.
# =============================================================================

#' Community mass vector for one patient on a given reference
#'
#' Exactly the `a` of o_self_one(): mass over communities, normalised over
#' MATCHED mass, so it sums to 1 and every downstream quantity is depth-free.
#' Returns NULL when the patient matched no reference node.
#' @export
o_mass_vector <- function(counts, node_idx, ref) {
  ok <- !is.na(node_idx)
  if (!any(ok)) return(NULL)
  a  <- numeric(ref$K)
  cm <- ref$membership[node_idx[ok]]
  av <- tapply(counts[ok], cm, sum)
  a[as.integer(names(av))] <- as.numeric(av)
  s <- sum(a)
  if (!(s > 0)) return(NULL)
  a / s
}

O_LAND_NAMES <- c("ot_mean", "ot_sd", "ot_min", "ot_q05", "ot_q10", "ot_q25",
                  "ot_q50", "ot_q75", "ot_q90", "ot_max",
                  "ot_mean_near5", "ot_mean_near20")

#' The 12 pre-registered order statistics of one patient's OT distance vector
#'
#' `v` holds the Sinkhorn divergences from one patient to the TRAINING patients,
#' self already excluded.
#' @export
o_land_order_stats <- function(v) {
  v  <- v[is.finite(v)]
  sv <- sort(v)
  n  <- length(sv)
  qq <- stats::quantile(v, c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90),
                        names = FALSE, type = 7)
  c(ot_mean        = mean(v),
    ot_sd          = stats::sd(v),
    ot_min         = sv[1],
    ot_q05         = qq[1],
    ot_q10         = qq[2],
    ot_q25         = qq[3],
    ot_q50         = qq[4],
    ot_q75         = qq[5],
    ot_q90         = qq[6],
    ot_max         = sv[n],
    ot_mean_near5  = mean(sv[seq_len(min(5L,  n))]),
    ot_mean_near20 = mean(sv[seq_len(min(20L, n))]))
}

#' Featurizer factory for O_land
#'
#' THE LABEL IS NEVER IN SCOPE. assert_featurize_blind() scans this closure, so
#' the cohort probe that G8 asks for cannot live here: the full OT matrix is
#' returned in `diagnostics$D` instead (a matrix of distances, label-free) and
#' the labelled composition analysis is done afterwards, outside the gate.
#'
#' `epsilon` is FIXED by the caller from the all-data t030 reference and is the
#' same number in every fold. Passing NULL is forbidden ("Do not attempt" #7):
#' a per-fold 5%-of-median choice makes distances incomparable across folds,
#' and order statistics pooled over folds would average incomparable units.
#' @export
make_O_land_featurizer <- function(pulls, nb, q_sorted, epsilon,
                                   threshold = 0.30, rstar = 2.05353e-4,
                                   seed = 42L, batch_size = 256L,
                                   max_iter = 5000L, tol = 1e-6,
                                   keep_matrix = TRUE, verbose = FALSE) {
  stopifnot("epsilon must be a fixed number, never NULL" =
              is.numeric(epsilon) && length(epsilon) == 1L && is.finite(epsilon))
  sid  <- vapply(pulls, function(p) p$sample_id, character(1))
  qpos <- lapply(pulls, function(p) match(p$seqs, q_sorted))
  names(qpos) <- sid
  function(train_idx, ids, fold_tag) {
    tr_ids <- ids[train_idx]
    in_ref <- logical(length(q_sorted))
    for (s in tr_ids) in_ref[qpos[[s]]] <- TRUE
    t0  <- proc.time()[3]
    ref <- build_fold_reference(q_sorted[in_ref], threshold = threshold,
                                rstar = rstar, seed = seed, verbose = verbose)
    t_ref   <- proc.time()[3] - t0
    node_of <- project_from_neighbourhood(nb, in_ref)

    guard <- max(ref$C) / 700
    if (epsilon < guard)
      stop(sprintf("fold %s: epsilon %.4g is below the kernel underflow guard %.4g",
                   fold_tag, epsilon, guard))

    A <- lapply(ids, function(s) o_mass_vector(pulls[[which(sid == s)]]$counts,
                                               node_of[qpos[[s]]], ref))
    names(A) <- ids
    nmatch <- vapply(A, is.null, logical(1))
    if (any(nmatch))
      stop(sprintf("fold %s: %d patient(s) matched no reference node: %s",
                   fold_tag, sum(nmatch), paste(ids[nmatch], collapse = ", ")))

    t1 <- proc.time()[3]
    nnc <- 0L
    D <- withCallingHandlers(
      as.matrix(immNephila::cohort_ot_matrix(
        A, ref$C, method = "sinkhorn", epsilon = epsilon,
        max_iter = max_iter, debias = TRUE, parallel = FALSE,
        batch_size = batch_size, tol = tol)),
      warning = function(w) {
        if (grepl("did not converge", conditionMessage(w))) {
          nnc <<- nnc + 1L; invokeRestart("muffleWarning")
        }
      })
    t_ot <- proc.time()[3] - t1
    stopifnot(identical(rownames(D), ids))

    is_tr <- colnames(D) %in% tr_ids
    X <- t(vapply(ids, function(s) {
      o_land_order_stats(D[s, is_tr & colnames(D) != s])
    }, numeric(length(O_LAND_NAMES))))
    rownames(X) <- ids; colnames(X) <- O_LAND_NAMES

    list(X = X, p_names = O_LAND_NAMES,
         diagnostics = list(
           n_train = length(tr_ids), train_ids = tr_ids,
           n_ref_nodes = ref$n_nodes, n_ref_edges = ref$n_edges,
           n_components = ref$n_components, K = ref$K, K_giant = ref$K_giant,
           n_other = ref$n_other, m = ref$m, frac_far = ref$frac_far,
           proj_rate = mean(!is.na(node_of)),
           epsilon = epsilon, guard = guard,
           n_not_converged = nnc,
           secs_ref = t_ref, secs_ot = t_ot,
           secs = t_ref + t_ot,
           # label-free, so the G8 composition probe can run outside the gate
           D = if (keep_matrix) D else NULL,
           note = sprintf(paste("ref %s nodes | K %s m %.2f frac_far %.3f |",
                                "OT %.1f min (%s pairs) | ref %.1f min%s"),
                          format(ref$n_nodes, big.mark = ","),
                          format(ref$K, big.mark = ","), ref$m, ref$frac_far,
                          t_ot / 60,
                          format(choose(length(ids), 2), big.mark = ","),
                          t_ref / 60,
                          if (nnc > 0) sprintf(" | %d BATCHES UNCONVERGED", nnc) else "")))
  }
}
