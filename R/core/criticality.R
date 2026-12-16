# ==============================================================================
# DEPTH-ADAPTIVE THRESHOLDS AND PERCOLATION POSITION
# ==============================================================================
# A fixed distance threshold does NOT mean the same thing across constructions
# or across samples. Measured on one rarefied Sanders library, 4,794 nodes, at
# the pipeline's own normalize="length" and threshold 0.35:
#
#   hamming      mean degree  26.5
#   levenshtein  mean degree 109.6
#   damerau      mean degree 114.1
#   sw           mean degree  17.7
#   nw           mean degree   1.3
#
# Two metrics at the same nominal threshold sit 80-fold apart in connectivity,
# because an alignment score and an edit count are not the same quantity. Any
# comparison of topology at a fixed threshold is therefore partly a comparison
# of where on the percolation curve each construction happened to land.
#
# The fix is to compare at matched connectivity instead. For a target mean
# degree k, solve for the per-sample threshold
#
#     theta*(s) = min { theta : <k>(G_theta(s)) >= k },   <k> = 2|E| / |V|
#
# and report theta*(s) itself as a repertoire statistic: it measures how
# tightly the repertoire packs sequence space, which is the quantity of
# interest, and it is comparable across depths once samples are rarefied.
#
# The solve is exact and needs ONE build. buildNetwork(weight = "dist") returns
# every edge with its distance, and filtering that list at theta reproduces a
# direct build at theta exactly (verified: 984 edges both ways). So one build at
# a generous theta_max yields every threshold below it for free.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(immApex)
})

#' Mean degree of a thresholded edge list
#' @param dists Edge distances
#' @param n_nodes Node count
#' @param theta Threshold
#' @return Mean degree, 2|E| / |V|
#' @export
mean_degree_at <- function(dists, n_nodes, theta) {
  if (n_nodes < 1L) return(NA_real_)
  2 * sum(dists <= theta) / n_nodes
}

#' Solve for the threshold giving a target mean degree
#'
#' Exact, not a bisection: the m-th smallest edge distance is the smallest
#' threshold admitting m edges. Ties mean the realised degree can overshoot the
#' target, so the realised value is returned rather than assumed.
#'
#' @param dists Edge distances from a build at theta_max
#' @param n_nodes Node count
#' @param k_target Target mean degree
#' @return List: theta, k_realized, n_edges, reached
#' @export
solve_theta_star <- function(dists, n_nodes, k_target) {
  out <- list(theta = NA_real_, k_realized = NA_real_, n_edges = NA_integer_,
              reached = FALSE)
  if (!length(dists) || n_nodes < 2L) return(out)
  m <- ceiling(k_target * n_nodes / 2)
  if (m < 1L) m <- 1L
  # theta_max did not reach the target: the caller must escalate, never
  # silently report the densest graph it happened to build.
  if (length(dists) < m) {
    out$k_realized <- 2 * length(dists) / n_nodes
    out$n_edges <- length(dists)
    out$theta <- max(dists)
    return(out)
  }
  sd <- sort(dists, method = "radix")
  theta <- sd[m]
  n_e <- sum(sd <= theta)
  list(theta = theta, k_realized = 2 * n_e / n_nodes,
       n_edges = as.integer(n_e), reached = TRUE)
}

#' Build a network once at a threshold generous enough to cover every target
#'
#' theta_max is escalated until the build admits the largest requested mean
#' degree, because the nominal scale differs by metric: nw needs a far higher
#' nominal threshold than levenshtein for the same connectivity.
#'
#' @param d Clone table with `aa`, `v_gene`, `j_gene`
#' @param spec One row of the construction grid
#' @param k_max Largest target mean degree that must be reachable
#' @param theta_ladder Thresholds to try in order
#' @return List: edges (data.table of from/to/dist), n_nodes, theta_max, escalations
#' @export
build_edges_cached <- function(d, spec, k_max = 16,
                               theta_ladder = c(0.35, 0.55, 0.75, 0.90, 0.99)) {
  n <- nrow(d)
  if (n < 50L) return(NULL)
  dd <- data.table::copy(d)
  dd[, cid := as.character(seq_len(.N))]

  # Blocking is expressed through the column handed to buildNetwork, so a
  # family-level block is a relabelled V column rather than a second code path.
  v_col <- NULL; j_col <- NULL; f_v <- FALSE; f_j <- FALSE
  if (spec$blocking %in% c("v_gene", "v_gene_j_gene")) {
    v_col <- "v_gene"; f_v <- TRUE
  } else if (spec$blocking == "v_family") {
    dd[, v_block := sub("-.*$", "", v_gene)]
    v_col <- "v_block"; f_v <- TRUE
  }
  if (spec$blocking == "v_gene_j_gene") { j_col <- "j_gene"; f_j <- TRUE }

  esc <- 0L; e <- NULL; th <- NA_real_
  for (tm in theta_ladder) {
    e <- tryCatch(
      suppressWarnings(immApex::buildNetwork(
        input.data = dd, seq_col = "aa", v_col = v_col, j_col = j_col,
        filter.v = f_v, filter.j = f_j,
        threshold = tm, dist_type = spec$dist_type,
        dist_mat = if (spec$dist_type %in% c("nw", "sw")) spec$dist_mat else NULL,
        normalize = spec$normalize, output = "edges", weight = "dist",
        ids = dd$cid)),
      error = function(err) NULL)
    th <- tm
    if (is.null(e) || !nrow(e)) { esc <- esc + 1L; next }
    if (2 * nrow(e) / n >= k_max) break
    esc <- esc + 1L
  }
  if (is.null(e) || !nrow(e)) return(NULL)
  E <- data.table::as.data.table(e)
  data.table::setnames(E, c("from", "to", "dist"))
  E[, `:=`(from = as.integer(from), to = as.integer(to), dist = as.numeric(dist))]
  list(edges = E, n_nodes = n, theta_max = th, escalations = esc,
       k_at_max = 2 * nrow(E) / n)
}

#' Percolation position of a thresholded graph
#'
#' Reports where a threshold sits relative to the giant-component transition.
#' The Molloy-Reed criterion puts criticality at <k^2>/<k> = 2, so the ratio is
#' reported directly: below 1 is subcritical, far above is the hairball regime
#' where every metric is a size proxy.
#'
#' @param E Edge list
#' @param n_nodes Node count
#' @param theta Threshold
#' @return One-row data.table
#' @export
percolation_position <- function(E, n_nodes, theta) {
  sub <- E[dist <= theta]
  if (!nrow(sub)) {
    return(data.table(theta = theta, n_edges = 0L, mean_degree = 0,
                      molloy_reed = NA_real_, giant_frac = 1 / n_nodes,
                      n_components = n_nodes, mean_clustering = NA_real_))
  }
  deg <- tabulate(c(sub$from, sub$to), nbins = n_nodes)
  mr  <- mean(deg^2) / mean(deg)
  g   <- igraph::graph_from_edgelist(as.matrix(sub[, .(from, to)]), directed = FALSE)
  g   <- igraph::add_vertices(g, n_nodes - igraph::vcount(g))
  comp <- igraph::components(g)
  data.table(theta = theta, n_edges = nrow(sub), mean_degree = 2 * nrow(sub) / n_nodes,
             molloy_reed = mr, giant_frac = max(comp$csize) / n_nodes,
             n_components = comp$no,
             mean_clustering = igraph::transitivity(g, type = "average"))
}
