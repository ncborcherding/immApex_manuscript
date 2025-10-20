suppressPackageStartupMessages( {
  library(igraph)
  library(tibble)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stats)
})

#' @title Calculate Comprehensive Network Statistics
#' @description Calculates a suite of node, cluster, and graph-level metrics 
#'              for a given network edgelist.
#'
#' @param edges A data frame with at least two columns representing network edges.
#'              Column names `from` and `to` are expected. A `weight` column is
#'              used if present.
#' @param directed Logical. If `TRUE`, the graph is treated as directed. 
#'                 Default is `FALSE`.
#' @param label_vectors A named list where each element is a character vector of
#'                      node IDs belonging to a specific category (e.g., 
#'                      `list(CD4 = c("node1", "node2"), Expanded = c("node2", "node3"))`).
#'                      Default is `NULL`.
#' @param heavy_metrics Logical. If `TRUE`, calculates computationally expensive 
#'                      metrics like betweenness, closeness, and diameter. 
#'                      Recommended to keep as `FALSE` for very large graphs.
#'                      Default is `FALSE`.
#' @param resolution Numeric. The resolution parameter for the Louvain community 
#'                   detection algorithm. Higher values lead to more communities.
#'                   Default is 1.
#'
#' @return A list containing three tibbles:
#'   * `node_metrics`: Metrics for each individual node.
#'   * `graph_summary`: Metrics for the entire graph.
#'   * `cluster_summary`: Metrics for each detected community.

calculate_network_metrics <- function(edges,
                                      directed = FALSE,
                                      label_vectors = NULL,
                                      heavy_metrics = FALSE,
                                      resolution = 1) {
  
  # --- 1. Input Validation and Graph Creation ---
  if (!is.data.frame(edges) || ncol(edges) < 2) {
    stop("`edges` must be a data frame with at least two columns.")
  }
  
  if (nrow(edges) == 0L) {
    warning("Input `edges` is empty. Returning empty tibbles.")
    return(list(
      node_metrics = tibble::tibble(),
      graph_summary = tibble::tibble(),
      cluster_summary = tibble::tibble()
    ))
  }
  
  # Standardise column names and create igraph object
  edges_df <- as.data.frame(edges)
  names(edges_df)[1:2] <- c("from", "to")
  g <- igraph::graph_from_data_frame(edges_df, directed = directed)
  
  # --- 2. Node-Level Metrics ---
  deg <- igraph::degree(g, mode = "all")
  pr <- igraph::page_rank(g)$vector
  eig <- igraph::eigen_centrality(g, directed = directed)$vector
  clcoef <- igraph::transitivity(g, type = "local")
  
  # Community detection
  comm <- igraph::cluster_louvain(igraph::as_undirected(g), resolution = resolution)
  
  node_tbl <- tibble::tibble(
    node_id = names(deg),
    degree = deg,
    pagerank = pr,
    eigen_centrality = eig,
    clust_coef = ifelse(is.nan(clcoef), 0, clcoef), # Replace NaN with 0
    community_id = igraph::membership(comm)
  )
  
  # Add heavy metrics if requested
  if (heavy_metrics) {
    btwn <- igraph::betweenness(g, directed = directed)
    clos <- igraph::closeness(g, mode = "all", normalized = TRUE)
    heavy_node_tbl <- tibble::tibble(
      node_id = names(btwn),
      betweenness = btwn,
      closeness = clos
    )
    node_tbl <- dplyr::left_join(node_tbl, heavy_node_tbl, by = "node_id")
  }
  
  # --- 3. Add Biological Labels and Homophily Metrics ---
  if (!is.null(label_vectors)) {
    # Add boolean columns for each label
    label_long <- purrr::imap_dfr(label_vectors, ~ tibble::tibble(node_id = .x, label = .y))
    node_tbl <- dplyr::left_join(node_tbl, label_long, by = "node_id") |>
      tidyr::pivot_wider(
        names_from = label,
        values_from = label,
        values_fill = FALSE,
        values_fn = \(x) TRUE
      ) |>
      dplyr::mutate(dplyr::across(-dplyr::all_of(colnames(node_tbl)), \(x) tidyr::replace_na(x, FALSE)))
    
    # Calculate homophily and constraint for labeled nodes
    labeled_nodes <- unique(unlist(label_vectors))
    nodes_in_graph <- intersect(labeled_nodes, igraph::V(g)$name)
    
    if(length(nodes_in_graph) > 0) {
      node_constraints <- igraph::constraint(g, nodes = nodes_in_graph)
      
      homophily_summary <- purrr::map_dfr(nodes_in_graph, ~{
        alters <- igraph::neighbors(g, .x)
        total_alters <- length(alters)
        if (total_alters > 0) {
          interesting_alters <- sum(alters$name %in% labeled_nodes)
          homophily_ratio <- interesting_alters / total_alters
        } else {
          homophily_ratio <- NA_real_
        }
        tibble::tibble(node_id = .x, homophily_ratio = homophily_ratio)
      })
      
      labeled_nodes_tbl <- tibble::tibble(node_id = names(node_constraints), constraint = node_constraints) |>
        dplyr::left_join(homophily_summary, by = "node_id")
      
      node_tbl <- dplyr::left_join(node_tbl, labeled_nodes_tbl, by = "node_id")
    }
  }
  
  # --- 4. Cluster-Level Metrics ---
  cluster_summary <- tibble::tibble(
    community_id = igraph::sizes(comm) |> names() |> as.numeric(),
    n_nodes = igraph::sizes(comm) |> as.integer()
  ) |>
    dplyr::mutate(
      metrics = purrr::map(community_id, function(id) {
        cluster_nodes <- which(igraph::membership(comm) == id)
        subgraph <- igraph::induced_subgraph(g, cluster_nodes)
        tibble::tibble(
          n_edges = igraph::ecount(subgraph),
          density = igraph::edge_density(subgraph, loops = FALSE)
        )
      })
    ) |>
    tidyr::unnest(metrics)
  
  # --- 5. Graph-Level Metrics ---
  comp <- igraph::components(g)
  
  graph_tbl <- tibble::tibble(
    n_vert = igraph::vcount(g),
    n_edge = igraph::ecount(g),
    density = igraph::edge_density(g, loops = FALSE),
    mean_degree = mean(deg),
    sd_degree = stats::sd(deg),
    global_clust_coef = igraph::transitivity(g, type = "global"),
    mean_local_clust = mean(clcoef, na.rm = TRUE),
    n_components = comp$no,
    giant_comp_fraction = max(comp$csize) / igraph::vcount(g),
    modularity_louvain = igraph::modularity(comm)
  )
  
  # Add heavy graph metrics if requested
  if (heavy_metrics) {
    graph_tbl$avg_path_len <- igraph::mean_distance(g, directed = directed)
    graph_tbl$diameter <- igraph::diameter(g, directed = directed)
  }
  
  # --- 6. Return Results ---
  list(
    node_metrics = node_tbl,
    graph_summary = graph_tbl,
    cluster_summary = cluster_summary
  )
}


step04_quantify_networks <- function(cfg) {
  
  # Define the types of networks to process
  network_types <- c("Subjects", "Runs")
  
  for (type in network_types) {
    log_message(paste("--- Quantifying", type, "level networks ---"))
    
    # Define input and output directories based on the type
    network_dir <- file.path(cfg$paths$processed_dir, "Networks", type)
    metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", type)
    
    # Create the output directory if it doesn't already exist
    if (!dir.exists(metrics_dir)) {
      log_message(paste("Creating directory:", metrics_dir))
      dir.create(metrics_dir, recursive = TRUE)
    }
    
    # Get a list of all network files to be processed
    network_files <- list.files(network_dir, 
                                pattern = "_CloneNetwork\\.rds$", 
                                full.names = TRUE)
    
    if (length(network_files) == 0) {
      log_message(paste("No network files found in", network_dir))
      next # Skip to the next type if no files are found
    }
    
    # Loop through each network file to calculate and save metrics
    for (file_path in network_files) {
      
      # Construct a clean name for the output file
      base_name <- tools::file_path_sans_ext(basename(file_path))
      output_filename <- paste0(gsub("_CloneNetwork", "", base_name), "_NetworkMetrics.rds")
      output_path <- file.path(metrics_dir, output_filename)
      
      # Skip the file if its metrics have already been calculated
      if (file.exists(output_path)) {
        log_message(paste("Skipping", basename(file_path), "-> Metrics file already exists."))
        next
      }
      
      # Read the network edgelist from the RDS file
      edgelist <- readRDS(file_path)
      
      # Ensure the edgelist is not empty before proceeding
      if (is.null(edgelist) || nrow(edgelist) == 0) {
        log_message(paste("Skipping", basename(file_path), "-> Edgelist is empty."))
        next
      }
      
      # Calculate the network metrics using the provided function
      log_message(paste("Calculating metrics for", basename(file_path)))
      network_metrics <- calculate_network_metrics(edges = edgelist, 
                                                   directed = FALSE) # Assuming undirected graphs
      
      # Save the calculated metrics to the new directory
      log_message(paste("Saving metrics to", output_filename))
      saveRDS(network_metrics, output_path)
      
      # Clean up memory before the next iteration
      rm(edgelist, network_metrics)
      gc()
    }
  }
  
  log_message("--- Network quantification complete. ---")
}
