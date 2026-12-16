# ==============================================================================
# CONSTRUCTION GRID AND THE LABELED-ASSORTATIVITY BENCHMARK
# ==============================================================================
# WHERE THE BENCHMARK GRAPH IS BUILT, AND WHY
#
# The benchmark asks one thing: are alloreactive clones neighbours of each other
# in sequence-similarity space, beyond what their V gene, CDR3 length and
# abundance already imply.
#
# The obvious design is to build on the whole rarefied library and score each
# labelled clone by the reactive fraction of its neighbours. It does not work,
# and the arithmetic says so before any data is touched. A sample carries about
# 86 reactive clones and 86 matched controls out of roughly 3,000, so a node of
# degree 5 has 5 * 172/3000 = 0.29 labelled neighbours on average. Almost every
# node would score at the background rate and the benchmark would return no
# signal whether or not the biology is there. Taking the induced subgraph on
# labelled nodes is worse: at mean degree 4 it retains about 20 of 6,000 edges.
#
# So the benchmark graph is built on the LABELLED CLONES ONLY, reactive plus
# their matched controls. Every neighbour is then informative, and the node set
# is label-balanced 1:1 by construction.
#
# This costs nothing in rigour because the null holds the graph FIXED and
# permutes only the labels, within (V gene x CDR3 length x abundance decile)
# strata. Degree, clustering, component structure and every other topological
# property are identical under the null, so an excess of same-label edges
# cannot come from any of them. It can only come from reactive clones being
# more similar in sequence to each other than matched controls are.
#
# The full-repertoire graph is still built, for theta* and percolation position.
# Those are repertoire statistics and belong to the construction map, not to the
# benchmark. Blind network features for Phase 2 also come from the full graph.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

# theta_max starting points, measured not guessed. On one rarefied Sanders
# library at normalize="length" and threshold 0.35, mean degree came out at
# 109.6 for levenshtein, 114.1 for damerau, 26.5 for hamming, 17.7 for sw and
# 1.3 for nw. The alignment metrics need a far higher nominal threshold for the
# same connectivity, so starting them at 0.35 wastes three rebuilds each.
# build_edges_cached() still escalates if a start proves too low.
THETA_START <- c(levenshtein = 0.35, damerau = 0.35, hamming = 0.40,
                 sw = 0.55, nw = 0.90)

#' The construction grid
#'
#' @param full Include the alignment metrics and every normalisation
#' @return data.table, one row per construction
#' @export
construction_grid <- function(full = TRUE) {
  g <- data.table::CJ(
    dist_type = if (full) c("levenshtein", "damerau", "hamming", "nw", "sw")
                else c("levenshtein", "hamming"),
    normalize = c("none", "length", "maxlen"),
    blocking  = c("none", "v_family", "v_gene", "v_gene_j_gene"),
    sorted = FALSE)
  g[, dist_mat := "BLOSUM62"]
  # normalize is meaningless for an alignment score that is already scaled, and
  # immApex ignores it there, so those rows would be exact duplicates.
  g <- g[!(dist_type %in% c("nw", "sw") & normalize != "none")]
  g[, construction_id := sprintf("%s|%s|%s", dist_type, normalize, blocking)]
  g[]
}

#' Fast rank AUC with an explicit direction
#'
#' Higher score means more likely reactive. The direction is fixed here and is
#' never inferred from the data, which is how an AUC below 0.5 silently becomes
#' one above it.
#'
#' @param score Numeric scores
#' @param pos Logical, TRUE for the positive class
#' @return AUC, or NA when either class is empty
#' @export
auc_fast <- function(score, pos) {
  ok <- is.finite(score)
  score <- score[ok]; pos <- pos[ok]
  n1 <- sum(pos); n0 <- sum(!pos)
  if (n1 < 1L || n0 < 1L) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Leave-itself-out neighbourhood label score
#'
#' score(i) = reactive fraction among i's neighbours. A node has no self-edge,
#' so its own label never enters its own score.
#'
#' AN ISOLATED NODE GETS A CONSTANT, AND THE CONSTANT MUST NOT DEPEND ON ITS
#' OWN LABEL. The first version of this used the leave-itself-out background,
#' (tot - lab_i) / (n - 1), which looks like the careful choice and is the
#' opposite. With 86 reactive and 86 controls it hands every isolated reactive
#' node 85/171 = 0.497 and every isolated control 86/171 = 0.503, so each
#' isolated reactive node ranks below each isolated control with certainty. In
#' a V-blocked graph where most nodes are isolated that one trick drove the
#' observed AUC to 0.14, purely as arithmetic.
#'
#' The fixed-graph null absorbed the bias, so z and the permutation p stayed
#' valid throughout, but the AUC itself was not readable. Isolated nodes now
#' take the same constant whatever their label, so they tie, and a tie
#' contributes exactly 0.5: no information, which is the truth about a node
#' with no neighbours.
#'
#' @param A Sparse symmetric adjacency
#' @param lab Logical label vector
#' @return Numeric score per node
#' @export
neighbour_label_score <- function(A, lab) {
  deg <- Matrix::rowSums(A)
  nr  <- as.numeric(A %*% as.numeric(lab))
  ifelse(deg > 0, nr / pmax(deg, 1), mean(lab))
}

#' Benchmark one construction on one labelled sample
#'
#' @param E Edge list from build_edges_cached()
#' @param n_nodes Node count of the labelled graph
#' @param lab Logical, TRUE = alloreactive
#' @param stratum Matching stratum per node, for the null
#' @param k_target Target mean degree
#' @param n_perm Permutations
#' @param seed RNG seed
#' @return One-row data.table
#' @export
benchmark_sample <- function(E, n_nodes, lab, stratum, k_target = 4,
                             n_perm = 1000L, seed = 42L) {
  na_row <- data.table(theta = NA_real_, k_realized = NA_real_, n_edges = 0L,
                       auc = NA_real_, auc_null_mean = NA_real_,
                       auc_null_sd = NA_real_, delta_auc = NA_real_,
                       z = NA_real_, p_perm = NA_real_,
                       assortativity = NA_real_, frac_isolated = NA_real_,
                       frac_edges_within_stratum = NA_real_, reached = FALSE)

  # DROP EDGES THAT JOIN MATCHED STRATUM-MATES, BEFORE SOLVING FOR theta*.
  #
  # V gene is both a matching variable and a blocking variable, and that
  # combination turns the benchmark graph into a graph of the matching. Measured
  # on 32R CD8, levenshtein, length-normalised, at mean degree 4: with V-gene
  # blocking 133 of 271 edges joined stratum-mates and 91 of those joined a
  # reactive clone to its own matched control. A size-2 stratum whose pair is
  # connected gives the reactive node a neighbourhood score of 0 and its control
  # a score of 1, with certainty. Mean score came out 0.337 against 0.667 and
  # the AUC fell to 0.14, none of it biology. Unblocked, only 4.6 percent of
  # edges were stratum-internal and the AUC sat at 0.477.
  #
  # A clone and its matched control are similar in V gene, length and abundance
  # BECAUSE THEY WERE MATCHED. Their sequence similarity is partly induced, so
  # an edge between them carries no evidence about whether alloreactive clones
  # resemble one another. The question is whether a reactive clone resembles
  # reactive clones from OTHER strata, and that is what remains after the drop.
  #
  # The null stays exact: stratum membership is fixed, labels move only within
  # stratum, so dropping stratum-internal edges is label-independent and the
  # observed and permuted graphs are the same graph.
  keep_e <- stratum[E$from] != stratum[E$to]
  Ei <- E[keep_e]
  frac_within <- 1 - mean(keep_e)
  if (!nrow(Ei)) return(na_row)

  st <- solve_theta_star(Ei$dist, n_nodes, k_target)
  if (!st$reached || st$n_edges < 10L) return(na_row)

  sub <- Ei[dist <= st$theta]
  A <- Matrix::sparseMatrix(i = c(sub$from, sub$to), j = c(sub$to, sub$from),
                            x = 1, dims = c(n_nodes, n_nodes))
  A <- Matrix::drop0(A); A@x[] <- 1                      # simple graph

  obs <- auc_fast(neighbour_label_score(A, lab), lab)

  # Null: the graph is fixed, only labels move, and they move only within a
  # stratum. So V gene, CDR3 length and abundance decile are held as well.
  keep <- stats::ave(seq_along(stratum), stratum, FUN = length) > 1L
  idx_by_stratum <- split(seq_len(n_nodes), stratum)
  set.seed(seed)
  nullv <- vapply(seq_len(n_perm), function(b) {
    pl <- lab
    for (ix in idx_by_stratum) if (length(ix) > 1L) pl[ix] <- sample(lab[ix])
    auc_fast(neighbour_label_score(A, pl), pl)
  }, numeric(1))
  nullv <- nullv[is.finite(nullv)]
  if (!length(nullv)) return(na_row)

  deg <- Matrix::rowSums(A)
  data.table(
    theta = st$theta, k_realized = st$k_realized, n_edges = st$n_edges,
    auc = obs, auc_null_mean = mean(nullv), auc_null_sd = stats::sd(nullv),
    # The headline effect size. Raw AUC still carries design-induced offsets
    # that differ by blocking scheme, so it is never compared across
    # constructions; the excess over the matched null is.
    delta_auc = obs - mean(nullv),
    z = (obs - mean(nullv)) / max(stats::sd(nullv), 1e-9),
    # one-sided, +1 so an observed value never gets p = 0
    p_perm = (1 + sum(nullv >= obs)) / (1 + length(nullv)),
    assortativity = {
      sl <- lab[sub$from] == lab[sub$to]
      mean(sl) - mean(outer(lab, lab, "==")[lower.tri(diag(n_nodes))])
    },
    frac_isolated = mean(deg == 0),
    frac_edges_within_stratum = frac_within, reached = TRUE)
}
