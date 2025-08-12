#' Calculate comprehensive network statistics
#'
#' @param edges   Data frame with at least two columns: `from`, `to`.
#'                A third column called `weight` is recognised (optional).
#' @param directed Logical. Treat edges as directed?
#' @param label_vectors Named list whose elements are character vectors of
#'                node IDs (e.g. list(CD4 = cd4_ids, Expanded = exp_ids)).
#'                Nodes may belong to several labels.  Default = NULL.
#' @param ego     Logical.  If TRUE, add ego-network metrics (size, density,
#'                transitivity) for every node.  Default = FALSE.
#'
#' @return A list with four tibbles:
#'   * node_metrics   – one row per node
#'   * label_summary  – one row per biological label (optional)
#'   * graph_summary  – one row
#'   * ego_metrics    – one row per node (only if ego = TRUE)
#'
calculate_network_metrics <- function(edges,
                                      directed      = FALSE,
                                      label_vectors = NULL,
                                      ego           = FALSE,
                                      resolution    = 1) {
  
  ## ── Input hygiene ──────────────────────────────────────────────────────
  if (!is.data.frame(edges)) edges <- as.data.frame(edges)
  if (nrow(edges) == 0L)
    return(list(node_metrics  = tibble(),
                graph_summary = tibble()
    ))
  
  # standardise column names
  names(edges)[1:2] <- c("from", "to")
  
  g <- igraph::graph_from_data_frame(edges, directed = directed)
  
  if ("dist" %in% names(edges))
    igraph::E(g)$weight <- edges$dist
  
  ## ── Node-level metrics ─────────────────────────────────────────────────
  deg     <- igraph::degree(g, mode = "all")
  #btwn    <- igraph::betweenness(g, directed = directed, cutoff = 4)
  pr      <- igraph::page_rank(g)$vector
  eig     <- igraph::eigen_centrality(g, directed = directed)$vector
  #clos    <- igraph::closeness(g, mode = "all", normalized = TRUE, cutoff = 4)
  clcoef  <- igraph::transitivity(g, type = "local")
  
  # community detection (works for weighted graphs too)
  comm    <- igraph::cluster_louvain(igraph::as_undirected(g), resolution = resolution)
  comm_id <- igraph::membership(comm)
  
  node_tbl <- tibble::tibble(
    node_id          = names(deg),
    degree           = deg,
    #betweenness      = btwn,
    #closeness        = clos,
    pagerank         = pr,
    eigen_centrality = eig,
    clust_coef       = ifelse(is.nan(clcoef), NA, clcoef),
    community_id     = comm_id
  )
  
  # Add biological labels 
  if (!is.null(label_vectors)) {
    label_long <- purrr::imap_dfr(
      label_vectors,
      ~ tibble(node_id = .x, label = .y)      # .y is the name, .x the vector
    )
    label_long$node_id <- as.character(label_long$node_id)
    node_tbl <- dplyr::left_join(node_tbl, label_long,
                                 by = "node_id") |>
      tidyr::pivot_wider(names_from  = label,
                         values_from = label,
                         values_fill = FALSE,
                         values_fn   = \(x) TRUE) |>
      dplyr::mutate(dplyr::across(-dplyr::all_of(colnames(node_tbl)),
                                  \(x) tidyr::replace_na(x, FALSE)))
  }
  
  node_constraints <- igraph::constraint(g)
  # Ego the interesting bits
  unique.labels <- unique(unlist(label_vectors))
  if (length(unique.labels) > 0) {
    # Get the actual vertex objects/IDs for the nodes of interest
    nodes_of_interest_names <- names(V(g)[name %in% unique.labels])
    
    # Iterate through the node names, not a list of graphs
    ego_summary <- purrr::map_dfr(nodes_of_interest_names, ~{
      # .x is now the node name (e.g., "receptor123")
      
      # Create the ego graph for THIS node only
      ego_graph_single <- igraph::make_ego_graph(g, order = 1, nodes = .x)[[1]]
      
      alters <- neighbors(g, .x)
      alters_names <- names(alters)
      
      interesting_alters_count <- sum(alters_names %in% unique.labels)
      total_alters_count <- length(alters_names)
      
      homophily_ratio <- if (total_alters_count > 0) {
        interesting_alters_count / total_alters_count
      } else {
        NA_real_
      }
      
      # Build the summary tibble for this single node
      tibble::tibble(
        node_id           = .x,
        ego_size          = igraph::vcount(ego_graph_single),
        ego_edges         = igraph::ecount(ego_graph_single),
        ego_density       = igraph::edge_density(ego_graph_single, loops = FALSE),
        constraint        = node_constraints[.x],
        homophily_ratio   = homophily_ratio,
        ties_among_alters = igraph::ecount(ego_graph_single) - (igraph::vcount(ego_graph_single) - 1)
      )
    })
  }

  node_tbl <- left_join(node_tbl, ego_summary)
  
  # Cluster-level metrics
  cluster_summary <- tibble::tibble(
    community_id = igraph::sizes(comm) %>% names() %>% as.numeric(),
    n_nodes = igraph::sizes(comm) %>% as.integer()
  ) %>%
    dplyr::mutate(
      metrics = purrr::map(community_id, function(id) {
        cluster_nodes <- which(igraph::membership(comm) == id)
        subgraph <- igraph::induced_subgraph(g, cluster_nodes)

        tibble::tibble(
          n_edges = igraph::ecount(subgraph),
          density = igraph::edge_density(subgraph, loops = FALSE)
        )
      })
    ) %>%
    tidyr::unnest(metrics)

  # Graph-level metrics 
  comp      <- igraph::components(g)
  assortlab <- if (!is.null(label_vectors) && length(label_vectors) == 1L) {
    igraph::assortativity_nominal(
      g,
      factor(node_tbl[[names(label_vectors)[1]]]))
  } else NA_real_
  
  graph_tbl <- tibble::tibble(
    n_vert              = igraph::vcount(g),
    n_edge              = igraph::ecount(g),
    density             = igraph::edge_density(g, loops = FALSE),
    mean_degree         = mean(deg),
    sd_degree           = stats::sd(deg),
    global_clust_coef   = igraph::transitivity(g, type = "global"),
    mean_local_clust    = mean(clcoef, na.rm = TRUE),
    #avg_path_len        = igraph::mean_distance(g, directed = directed),
    #diameter            = igraph::diameter(g, directed = directed),
    n_components        = comp$no,
    giant_comp_fraction = max(comp$csize) / igraph::vcount(g),
    modularity_louvain  = igraph::modularity(comm),
    assortativity_label = assortlab
  )
  
  # Return
  list(
    node_metrics  = node_tbl,
    graph_summary = graph_tbl,
    cluster_summary = cluster_summary
  )
}
