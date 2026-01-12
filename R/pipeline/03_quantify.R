# ==============================================================================
# PIPELINE STEP 03: NETWORK QUANTIFICATION
# ==============================================================================
#
# This module handles:
# - Loading networks from disk
# - Calculating comprehensive network metrics (30+ features)
# - Computing DRTC-specific metrics
# - Temporal comparison metrics between timepoints
#
# Depends on: R/core/utils.R, igraph
# Inputs: Network .rds files
# Outputs: Metrics .rds files in Metrics/Stratified/
#
# ==============================================================================

# ==============================================================================
# MAIN QUANTIFICATION FUNCTION
# ==============================================================================

#' Quantify all networks with comprehensive metrics
#'
#' Loads each network, calculates graph-level and node-level metrics,
#' including DRTC-specific measures and temporal comparisons.
#'
#' @param cfg Configuration list from load_config()
#' @param network_results Results from run_networks() (optional, for drtc_clones)
#' @param force Recalculate even if metrics exist
#' @param skip_expensive Skip computationally expensive metrics (betweenness, etc.)
#' @return List with status information
#' @export
run_quantify <- function(cfg, network_results = NULL, force = FALSE, skip_expensive = TRUE) {
  log_message("STEP 03: NETWORK QUANTIFICATION")
  log_message("═══════════════════════════════════════════════════════")

  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
  metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", "Stratified")
  dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)

  network_files <- list.files(network_dir, pattern = "\\.rds$", full.names = TRUE)
  log_message(sprintf("Found %d networks to quantify", length(network_files)))

  # Collect all node-level metrics
  all_node_metrics <- list()
  n_processed <- 0
  n_skipped <- 0

  for (net_file in network_files) {
    base_name <- tools::file_path_sans_ext(basename(net_file))
    output_file <- file.path(metrics_dir, paste0(base_name, "_Metrics.rds"))

    # Parse identifiers from filename
    parsed <- stringr::str_match(base_name, "(.+)_tp(\\d+)_(\\w+)_Network")
    patient <- parsed[2]
    timepoint <- as.numeric(parsed[3])
    tissue <- parsed[4]

    # Check for existing metrics
    if (!force && file.exists(output_file)) {
      metrics <- tryCatch(readRDS(output_file), error = function(e) NULL)
      if (!is.null(metrics) && !is.null(metrics$node_metrics)) {
        nm <- metrics$node_metrics %>%
          mutate(sample_id = patient, timepoint = timepoint, tissue = tissue)
        all_node_metrics[[base_name]] <- nm
      }
      n_skipped <- n_skipped + 1
      next
    }

    # Load network
    network_obj <- readRDS(net_file)

    # Try to load previous timepoint for temporal comparison
    previous_network <- load_previous_network(cfg, patient, timepoint, tissue)

    # Calculate metrics
    metrics <- calculate_enhanced_network_metrics(
      network_obj = network_obj,
      previous_network = previous_network,
      skip_expensive = skip_expensive
    )

    if (!is.null(metrics)) {
      saveRDS(metrics, output_file)
      n_processed <- n_processed + 1

      # Collect node metrics
      if (!is.null(metrics$node_metrics)) {
        nm <- metrics$node_metrics %>%
          mutate(sample_id = patient, timepoint = timepoint, tissue = tissue)
        all_node_metrics[[base_name]] <- nm
      }
    }

    # Clean up memory
    rm(network_obj, previous_network, metrics)
    gc()
  }

  # Save combined node-level metrics
  if (length(all_node_metrics) > 0) {
    combined_node_metrics <- bind_rows(all_node_metrics)
    node_metrics_path <- file.path(cfg$paths$processed_dir, "Metrics", "node_level_metrics.rds")
    saveRDS(combined_node_metrics, node_metrics_path)
    log_message(sprintf("Saved combined node metrics: %d nodes across %d networks",
                        nrow(combined_node_metrics), length(all_node_metrics)))
  }

  log_message(sprintf("Quantification complete: %d processed, %d skipped",
                      n_processed, n_skipped))

  list(
    n_processed = n_processed,
    n_skipped = n_skipped,
    node_metrics_path = file.path(cfg$paths$processed_dir, "Metrics", "node_level_metrics.rds")
  )
}

# ==============================================================================
# CORE METRIC CALCULATION
# ==============================================================================

#' Calculate comprehensive network metrics
#'
#' Computes 30+ network metrics including:
#' - Basic: node count, edge count, density
#' - Structure: modularity, clustering, components
#' - Centrality: betweenness, PageRank, eigenvector
#' - DRTC: fraction, connectivity, enrichment
#' - Temporal: node turnover, edge Jaccard
#'
#' @param network_obj Network object (list with edges, node_meta, drtc_labels, metadata)
#' @param previous_network Previous timepoint network for temporal metrics
#' @param skip_expensive Skip O(V*E) computations like betweenness
#' @return List with node_metrics, graph_metrics, cluster_metrics
calculate_enhanced_network_metrics <- function(network_obj,
                                               previous_network = NULL,
                                               skip_expensive = TRUE) {

  edges <- network_obj$edges
  drtc_labels <- network_obj$drtc_labels
  metadata <- network_obj$metadata

  if (is.null(edges) || nrow(edges) == 0) {
    return(NULL)
  }

  # Build igraph object
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  n_vertices <- igraph::vcount(g)
  vertex_names <- igraph::V(g)$name

  # Attach V gene metadata
  if (!is.null(network_obj$node_meta)) {
    nm <- network_obj$node_meta
    if ("amino_acid" %in% names(nm)) {
      nm <- nm %>% rename(id = amino_acid) %>% distinct(id, v)
    }
    nm <- nm %>% group_by(id) %>% slice(1) %>% ungroup()
    Vv <- nm$v[match(vertex_names, nm$id)]
    igraph::V(g)$v <- Vv
  }

  # --- Basic Network Metrics ---
  deg <- as.numeric(igraph::degree(g))
  pr <- tryCatch({
    as.numeric(igraph::page_rank(g)$vector)
  }, error = function(e) rep(NA_real_, n_vertices))

  eig <- tryCatch({
    as.numeric(igraph::eigen_centrality(g)$vector)
  }, error = function(e) rep(NA_real_, n_vertices))

  clcoef <- as.numeric(igraph::transitivity(g, type = "local"))
  clcoef[is.nan(clcoef)] <- 0

  # Community detection
  comm <- igraph::cluster_louvain(g, resolution = 1.0)

  # Node-level metrics
  v_attr <- igraph::V(g)$v
  if (is.null(v_attr)) v_attr <- rep(NA_character_, n_vertices)

  node_metrics <- tibble::tibble(
    node_id = vertex_names,
    degree = deg,
    pagerank = pr,
    eigen_centrality = eig,
    clust_coef = clcoef,
    community_id = as.integer(igraph::membership(comm)),
    v = as.character(v_attr)
  )

  # --- Expensive Metrics ---
  if (!skip_expensive) {
    betw <- as.numeric(igraph::betweenness(g, normalized = TRUE))
    node_metrics$betweenness <- betw

    constraint_vals <- tryCatch({
      as.numeric(igraph::constraint(g))
    }, error = function(e) rep(NA_real_, n_vertices))
    node_metrics$constraint <- constraint_vals
  } else {
    betw <- rep(NA_real_, n_vertices)
    node_metrics$betweenness <- NA_real_
    node_metrics$constraint <- NA_real_
  }

  # K-core (fast)
  kcore <- as.numeric(igraph::coreness(g))
  node_metrics$kcore <- kcore

  # --- DRTC Integration ---
  node_metrics <- annotate_drtc_nodes(node_metrics, drtc_labels, vertex_names, v_attr)

  # --- Graph-level Metrics ---
  comp <- igraph::components(g)

  graph_metrics <- tibble::tibble(
    n_nodes = n_vertices,
    n_edges = igraph::ecount(g),
    density = safe_density(g),
    mean_degree = mean(deg),
    sd_degree = sd(deg),
    global_clust_coef = if (n_vertices > 2) igraph::transitivity(g, type = "global") else NA_real_,
    mean_local_clust = mean(clcoef, na.rm = TRUE),
    n_components = comp$no,
    giant_comp_frac = giant_component_fraction(g),
    modularity = igraph::modularity(comm),
    n_communities = length(unique(igraph::membership(comm)))
  )

  # Add expensive graph metrics
  if (!skip_expensive) {
    graph_metrics$mean_betweenness <- mean(betw, na.rm = TRUE)
    graph_metrics$max_betweenness <- max(betw, na.rm = TRUE)
    graph_metrics$betweenness_centralization <- calculate_betweenness_centralization(betw, n_vertices)

    if (n_vertices <= 1000) {
      graph_metrics$global_efficiency <- tryCatch({
        igraph::global_efficiency(g)
      }, error = function(e) NA_real_)
    } else {
      graph_metrics$global_efficiency <- NA_real_
    }
  } else {
    graph_metrics$mean_betweenness <- NA_real_
    graph_metrics$max_betweenness <- NA_real_
    graph_metrics$betweenness_centralization <- NA_real_
    graph_metrics$global_efficiency <- NA_real_
  }

  # K-core graph metrics
  graph_metrics$max_kcore <- max(kcore, na.rm = TRUE)
  graph_metrics$mean_kcore <- mean(kcore, na.rm = TRUE)
  graph_metrics$frac_in_max_core <- sum(kcore == max(kcore)) / n_vertices

  # Path metrics
  path_metrics <- calculate_path_metrics(g)
  graph_metrics <- bind_cols(graph_metrics, path_metrics)

  # Degree distribution metrics
  deg_freq <- table(deg) / length(deg)
  graph_metrics$degree_variance <- var(deg, na.rm = TRUE)
  graph_metrics$degree_cv <- if (mean(deg) > 0) sd(deg) / mean(deg) else NA_real_
  graph_metrics$degree_entropy <- -sum(deg_freq * log2(deg_freq + 1e-10))

  # DRTC graph-level metrics
  graph_metrics <- add_drtc_graph_metrics(graph_metrics, g, drtc_labels, node_metrics, vertex_names)

  # Temporal metrics
  if (!is.null(previous_network)) {
    temporal_metrics <- calculate_temporal_metrics(g, previous_network)
    graph_metrics <- bind_cols(graph_metrics, temporal_metrics)
  }

  # Add metadata
  if (!is.null(metadata) && nrow(metadata) > 0) {
    meta_cols <- c("sample_id", "timepoint", "tissue", "status_3mo",
                   "hla_mismatch_cat", "hla_mismatch_num", "induction")
    available_cols <- intersect(meta_cols, names(metadata))
    if (length(available_cols) > 0) {
      graph_metrics <- bind_cols(
        graph_metrics,
        metadata %>% select(all_of(available_cols)) %>% slice(1)
      )
    }
  }

  # Cluster-level metrics
  cluster_metrics <- calculate_cluster_metrics(g, comm, node_metrics, drtc_labels)

  list(
    node_metrics = node_metrics,
    graph_metrics = graph_metrics,
    cluster_metrics = cluster_metrics
  )
}

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Load previous timepoint network for temporal comparison
#' @param cfg Configuration
#' @param patient Patient ID
#' @param timepoint Current timepoint
#' @param tissue Tissue type
#' @return Previous network or NULL
load_previous_network <- function(cfg, patient, timepoint, tissue) {
  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
  pattern <- paste0("^", patient, "_tp\\d+_", tissue, "_Network\\.rds$")
  patient_files <- list.files(network_dir, pattern = pattern, full.names = TRUE)

  available_tps <- as.integer(stringr::str_extract(basename(patient_files), "(?<=_tp)\\d+"))
  prev_tp <- if (any(available_tps < timepoint)) max(available_tps[available_tps < timepoint]) else NA

  if (is.finite(prev_tp)) {
    prev_file <- file.path(network_dir, sprintf("%s_tp%02d_%s_Network.rds", patient, prev_tp, tissue))
    if (file.exists(prev_file)) {
      return(tryCatch(readRDS(prev_file), error = function(e) NULL))
    }
  }

  NULL
}

#' Annotate node metrics with DRTC status
#' @param node_metrics Node metrics tibble
#' @param drtc_labels DRTC label lists
#' @param vertex_names Network vertex names
#' @param v_attr V gene attributes
#' @return Updated node_metrics
annotate_drtc_nodes <- function(node_metrics, drtc_labels, vertex_names, v_attr) {
  node_metrics$CD8_DRTC <- FALSE
  node_metrics$CD4_DRTC <- FALSE

  if (is.null(drtc_labels) || length(drtc_labels) == 0) {
    return(node_metrics)
  }

  for (drtc_type in names(drtc_labels)) {
    lbl <- drtc_labels[[drtc_type]]

    if (is.data.frame(lbl) && all(c("v", "amino_acid") %in% names(lbl)) && !all(is.na(v_attr))) {
      # Match by V gene + amino acid
      key_lbl <- paste(lbl$v, lbl$amino_acid, sep = ":")
      key_vtx <- paste(v_attr, vertex_names, sep = ":")
      hit <- key_vtx %in% key_lbl
    } else {
      # Fall back to amino acid only
      drtc_seqs <- if (is.data.frame(lbl)) lbl$amino_acid else lbl
      hit <- vertex_names %in% drtc_seqs
    }

    col_name <- gsub("_DRTC$", "", drtc_type)
    col_name <- paste0(col_name, "_DRTC")
    node_metrics[[col_name]] <- hit
  }

  node_metrics
}

#' Calculate betweenness centralization
#' @param betw Betweenness values
#' @param n_vertices Number of vertices
#' @return Centralization value
calculate_betweenness_centralization <- function(betw, n_vertices) {
  if (all(is.na(betw))) return(NA_real_)

  max_betw <- max(betw, na.rm = TRUE)
  sum_diff <- sum(max_betw - betw, na.rm = TRUE)
  theoretical_max <- (n_vertices - 1) * (n_vertices - 2) / 2

  if (theoretical_max > 0) sum_diff / theoretical_max else NA_real_
}

#' Calculate path-based metrics
#' @param g igraph object
#' @return Tibble with path metrics
calculate_path_metrics <- function(g) {
  if (igraph::is_connected(g)) {
    tibble::tibble(
      avg_path_length = igraph::mean_distance(g, directed = FALSE),
      diameter = igraph::diameter(g, directed = FALSE)
    )
  } else {
    gc_nodes <- which(igraph::components(g)$membership ==
                        which.max(igraph::components(g)$csize))
    if (length(gc_nodes) > 1) {
      gc_subgraph <- igraph::induced_subgraph(g, gc_nodes)
      tibble::tibble(
        avg_path_length = igraph::mean_distance(gc_subgraph, directed = FALSE),
        diameter = igraph::diameter(gc_subgraph, directed = FALSE)
      )
    } else {
      tibble::tibble(avg_path_length = NA_real_, diameter = NA_real_)
    }
  }
}

#' Add DRTC graph-level metrics
#' @param graph_metrics Existing graph metrics
#' @param g igraph object
#' @param drtc_labels DRTC labels
#' @param node_metrics Node metrics tibble
#' @param vertex_names Vertex names
#' @return Updated graph_metrics
add_drtc_graph_metrics <- function(graph_metrics, g, drtc_labels, node_metrics, vertex_names) {
  if (is.null(drtc_labels) || length(drtc_labels) == 0) {
    return(graph_metrics)
  }

  n_vertices <- igraph::vcount(g)

  for (drtc_type in names(drtc_labels)) {
    drtc_data <- drtc_labels[[drtc_type]]
    drtc_seqs <- if (is.data.frame(drtc_data)) unique(drtc_data$amino_acid) else unique(drtc_data)
    drtc_nodes <- intersect(drtc_seqs, vertex_names)

    graph_metrics[[paste0(drtc_type, "_fraction")]] <- length(drtc_nodes) / n_vertices

    if (length(drtc_nodes) > 1) {
      drtc_subgraph <- igraph::induced_subgraph(g, drtc_nodes)
      graph_metrics[[paste0(drtc_type, "_connectivity")]] <- igraph::edge_density(drtc_subgraph)
    }
  }

  # Assortativity and mixing
  if (all(c("CD8_DRTC", "CD4_DRTC") %in% names(node_metrics))) {
    drtc_union <- setNames(node_metrics$CD8_DRTC | node_metrics$CD4_DRTC, node_metrics$node_id)
    graph_metrics$assortativity_drtc <- compute_assortativity(g, drtc_union)

    mix <- mixing_matrix_df(g, ifelse(drtc_union, "DRTC", "Non-DRTC"))
    graph_metrics$mix_drtc_drtc <- mix %>% filter(from == "DRTC", to == "DRTC") %>% pull(frac) %>% first()
    graph_metrics$mix_drtc_nond <- mix %>% filter(from == "DRTC", to == "Non-DRTC") %>% pull(frac) %>% first()
  }

  graph_metrics
}

#' Calculate temporal comparison metrics
#' @param g Current igraph
#' @param previous_network Previous network object
#' @return Tibble with temporal metrics
calculate_temporal_metrics <- function(g, previous_network) {
  prev_g <- igraph::graph_from_data_frame(previous_network$edges, directed = FALSE)

  prev_nodes <- igraph::V(prev_g)$name
  curr_nodes <- igraph::V(g)$name

  nodes_gained <- setdiff(curr_nodes, prev_nodes)
  nodes_lost <- setdiff(prev_nodes, curr_nodes)
  nodes_stable <- intersect(curr_nodes, prev_nodes)

  prev_edges <- apply(igraph::as_edgelist(prev_g), 1, function(x) paste(sort(x), collapse = "-"))
  curr_edges <- apply(igraph::as_edgelist(g), 1, function(x) paste(sort(x), collapse = "-"))

  tibble::tibble(
    node_turnover = (length(nodes_gained) + length(nodes_lost)) / (length(prev_nodes) + length(curr_nodes)),
    node_retention = length(nodes_stable) / length(prev_nodes),
    edge_jaccard = length(intersect(curr_edges, prev_edges)) / length(union(curr_edges, prev_edges))
  )
}

#' Calculate cluster-level metrics
#' @param g igraph object
#' @param comm Community object
#' @param node_metrics Node metrics
#' @param drtc_labels DRTC labels
#' @return Cluster metrics tibble
calculate_cluster_metrics <- function(g, comm, node_metrics, drtc_labels) {
  cluster_metrics <- tibble::tibble(
    community_id = as.numeric(names(igraph::sizes(comm))),
    n_nodes = as.integer(igraph::sizes(comm))
  ) %>%
    mutate(
      metrics = map(community_id, function(id) {
        cluster_nodes <- which(igraph::membership(comm) == id)
        subgraph <- igraph::induced_subgraph(g, cluster_nodes)
        tibble::tibble(
          n_edges = igraph::ecount(subgraph),
          density = safe_density(subgraph)
        )
      })
    ) %>%
    unnest(metrics)

  # Add DRTC enrichment if available
  if (!is.null(drtc_labels) && "CD8_DRTC" %in% names(node_metrics)) {
    node_metrics$DRTC_any <- node_metrics$CD8_DRTC |
      (if ("CD4_DRTC" %in% names(node_metrics)) node_metrics$CD4_DRTC else FALSE)

    if (any(node_metrics$DRTC_any)) {
      drtc_enrichment <- map_dfr(unique(node_metrics$community_id), function(cid) {
        cm <- filter(node_metrics, community_id == cid)
        n_comm <- nrow(cm)
        total_n <- nrow(node_metrics)
        drtc_tot <- sum(node_metrics$DRTC_any)
        drtc_in <- sum(cm$DRTC_any)

        p_val <- phyper(q = drtc_in - 1, m = drtc_tot, n = total_n - drtc_tot,
                        k = n_comm, lower.tail = FALSE)

        tibble::tibble(
          community_id = cid,
          DRTC_count = drtc_in,
          DRTC_enrichment_p = p_val
        )
      })

      cluster_metrics <- cluster_metrics %>%
        left_join(drtc_enrichment, by = "community_id")
    }
  }

  cluster_metrics
}
