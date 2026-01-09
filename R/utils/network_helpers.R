# ==============================================================================
# NETWORK HELPER FUNCTIONS
# ==============================================================================
#
# Core utility functions for TCR network analysis
#
# ==============================================================================

#' Safe density calculation for graphs
#' @param g igraph object
#' @return Edge density or 0 if graph is too small
safe_density <- function(g) {
  if (igraph::vcount(g) > 1) igraph::edge_density(g) else 0
}

#' Calculate fraction of nodes in giant component
#' @param g igraph object
#' @return Fraction of nodes in largest component
giant_component_fraction <- function(g) {
  if (igraph::vcount(g) == 0) return(0)
  comp <- igraph::components(g)
  max(comp$csize) / igraph::vcount(g)
}

#' Compute assortativity for binary node attribute
#' @param g igraph object
#' @param node_flag Named vector of binary node attributes
#' @return Assortativity coefficient or NA
compute_assortativity <- function(g, node_flag) {
  if(igraph::vcount(g) == 0 || is.null(node_flag) || length(node_flag) == 0) {
    return(NA_real_)
  }

  vertex_names <- igraph::V(g)$name
  if(!is.null(names(node_flag))) {
    node_types <- node_flag[vertex_names]
  } else if(length(node_flag) == igraph::vcount(g)) {
    node_types <- node_flag
  } else {
    return(NA_real_)
  }

  # Convert to integer (0 and 1) - igraph requires non-negative integers
  node_types_int <- as.integer(node_types)
  node_types_int[is.na(node_types_int)] <- 0L

  if(all(node_types_int == 0) || all(node_types_int == 1)) {
    return(NA_real_)
  }

  tryCatch({
    igraph::assortativity_nominal(g, types = node_types_int, directed = FALSE)
  }, error = function(e) NA_real_)
}

#' Create mixing matrix for node types
#' @param g igraph object
#' @param node_types Named vector of node type labels
#' @return Tibble with edge type counts and fractions
mixing_matrix_df <- function(g, node_types) {
  if(igraph::vcount(g) == 0 || igraph::ecount(g) == 0) {
    return(tibble::tibble(from = character(), to = character(),
                          count = integer(), frac = numeric()))
  }

  vertex_names <- igraph::V(g)$name
  if(!is.null(names(node_types))) {
    types <- node_types[vertex_names]
  } else if(length(node_types) == igraph::vcount(g)) {
    types <- node_types
    names(types) <- vertex_names
  } else {
    return(tibble::tibble(from = character(), to = character(),
                          count = integer(), frac = numeric()))
  }

  el <- igraph::as_edgelist(g, names = TRUE)
  from_types <- types[el[,1]]
  to_types <- types[el[,2]]

  edge_type_pairs <- data.frame(
    from = pmin(from_types, to_types),
    to = pmax(from_types, to_types),
    stringsAsFactors = FALSE
  )

  mixing <- edge_type_pairs %>%
    dplyr::count(from, to, name = "count") %>%
    dplyr::mutate(frac = count / sum(count))

  all_types <- unique(c(from_types, to_types))
  all_types <- all_types[!is.na(all_types)]

  if(length(all_types) > 0) {
    all_combos <- expand.grid(from = all_types, to = all_types,
                              stringsAsFactors = FALSE) %>%
      dplyr::filter(from <= to) %>%
      tibble::as_tibble()
    mixing <- all_combos %>%
      dplyr::left_join(mixing, by = c("from", "to")) %>%
      dplyr::mutate(
        count = tidyr::replace_na(count, 0L),
        frac = tidyr::replace_na(frac, 0)
      )
  }

  mixing
}

#' Extract nodes from various network object formats
#' @param network_obj Network object (data.frame, list with edges, or igraph)
#' @return Character vector of unique node names
extract_network_nodes <- function(network_obj) {
  if(is.null(network_obj)) {
    return(character(0))
  }

  # Handle different network formats
  edges <- NULL

  if(is.data.frame(network_obj)) {
    edges <- network_obj
  } else if(inherits(network_obj, "igraph")) {
    return(igraph::V(network_obj)$name)
  } else if(is.list(network_obj)) {
    if("edges" %in% names(network_obj)) {
      edges <- network_obj$edges
    } else if("edge_list" %in% names(network_obj)) {
      edges <- network_obj$edge_list
    }
  }

  if(is.null(edges) || nrow(edges) == 0) {
    return(character(0))
  }

  # Find the column names for source/target
  from_col <- NULL
  to_col <- NULL

  if("from" %in% colnames(edges) && "to" %in% colnames(edges)) {
    from_col <- "from"
    to_col <- "to"
  } else if("source" %in% colnames(edges) && "target" %in% colnames(edges)) {
    from_col <- "source"
    to_col <- "target"
  } else if("V1" %in% colnames(edges) && "V2" %in% colnames(edges)) {
    from_col <- "V1"
    to_col <- "V2"
  } else if(ncol(edges) >= 2) {
    from_col <- colnames(edges)[1]
    to_col <- colnames(edges)[2]
  }

  if(is.null(from_col) || is.null(to_col)) {
    return(character(0))
  }

  nodes <- unique(c(edges[[from_col]], edges[[to_col]]))
  return(as.character(nodes))
}

#' Bootstrap graph metrics with confidence intervals
#' @param g igraph object
#' @param B Number of bootstrap iterations
#' @param seed Random seed
#' @return Tibble with metric estimates and CIs
bootstrap_graph_metrics <- function(g, B = 200, seed = 1) {
  set.seed(seed)
  if (igraph::vcount(g) == 0) {
    return(tibble::tibble(metric = character(), mean = numeric(),
                          lwr = numeric(), upr = numeric()))
  }

  vnames <- igraph::V(g)$name
  Tm <- replicate(B, {
    keep <- unique(sample(vnames, length(vnames), replace = TRUE))
    gs <- igraph::induced_subgraph(g, vids = keep)
    c(
      density          = safe_density(gs),
      mean_degree      = if (igraph::vcount(gs) > 0) mean(igraph::degree(gs)) else 0,
      global_clust     = if (igraph::vcount(gs) > 2) igraph::transitivity(gs, type="global") else 0,
      giant_comp_frac  = giant_component_fraction(gs),
      n_components     = igraph::components(gs)$no
    )
  })

  df <- tibble::as_tibble(t(Tm))
  dplyr::summarise_all(df, ~stats::quantile(., probs = c(0.5, 0.025, 0.975), na.rm = TRUE)) |>
    tidyr::pivot_longer(dplyr::everything(), names_to = c("metric",".stat"), names_sep = "_") |>
    tidyr::pivot_wider(names_from = ".stat", values_from = value) |>
    dplyr::rename(mean = `50%`, lwr = `2.5%`, upr = `97.5%`)
}

#' Test sensitivity to similarity threshold
#' @param edgelist Edge list data frame
#' @param weight_col Name of weight column
#' @param thresholds Vector of thresholds to test
#' @return Tibble with network metrics at each threshold
threshold_sensitivity <- function(edgelist, weight_col = "weight",
                                   thresholds = seq(0, 0.3, by = 0.05)) {
  purrr::map_dfr(thresholds, function(th) {
    e2 <- edgelist
    if (weight_col %in% names(edgelist)) {
      e2 <- dplyr::filter(edgelist, .data[[weight_col]] <= th)
    }
    g <- igraph::graph_from_data_frame(e2, directed = FALSE)
    tibble::tibble(
      threshold = th,
      n_nodes = igraph::vcount(g),
      n_edges = igraph::ecount(g),
      giant_comp_frac = giant_component_fraction(g),
      density = safe_density(g)
    )
  })
}

#' Helper function for Cliff's delta effect size
#' @param x First numeric vector
#' @param y Second numeric vector
#' @return List with delta estimate
cliff.delta <- function(x, y) {
  nx <- length(x)
  ny <- length(y)

  mat <- outer(x, y, FUN = function(a, b) sign(a - b))
  delta <- sum(mat) / (nx * ny)

  return(list(estimate = delta))
}

#' Helper function for correlation test p-value matrix
#' @param mat Numeric matrix
#' @param conf.level Confidence level
#' @return List with p-value matrix
cor.mtest <- function(mat, conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  for(i in 1:(n-1)) {
    for(j in (i+1):n) {
      tmp <- cor.test(mat[,i], mat[,j], method = "spearman")
      p.mat[i,j] <- p.mat[j,i] <- tmp$p.value
    }
  }
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
  return(list(p = p.mat))
}
