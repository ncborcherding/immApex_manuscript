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
# Outputs: Metrics .rds files in Metrics/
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
#' @return List with status information
#' @export
run_quantify <- function(cfg, network_results = NULL, force = FALSE) {
  log_message("STEP 03: NETWORK QUANTIFICATION")
  log_message("═══════════════════════════════════════════════════════")

  network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics")
  dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)

  # Get quantification parameters from config (with defaults for backwards compatibility)
  quant_cfg <- cfg$quantification %||% list()
  skip_expensive <- quant_cfg$skip_expensive %||% TRUE
  max_nodes_efficiency <- quant_cfg$max_nodes_for_efficiency %||% 500

  max_nodes_paths <- quant_cfg$max_nodes_for_paths %||% 5000
  use_weights <- quant_cfg$use_edge_weights %||% TRUE

  # Optional subsetting of which networks to quantify. Defaults to all .rds,
  # which is the primary cohort's behaviour. The external cohort narrows this to
  # its baseline stratum, since the other timepoints are not analyzable.
  include_pattern <- quant_cfg$include_pattern %||% "\\.rds$"

  # Node-level metrics are only consumed by the primary cohort's analyses, and
  # accumulating them holds every node of every network in memory for the whole
  # loop. External cohorts can switch this off.
  collect_node_metrics <- quant_cfg$collect_node_metrics %||% TRUE

  network_files <- list.files(network_dir, pattern = include_pattern, full.names = TRUE)
  log_message(sprintf("Found %d networks to quantify (pattern: %s)",
                      length(network_files), include_pattern))

  log_message(sprintf("  skip_expensive=%s, use_weights=%s, collect_node_metrics=%s",
                      skip_expensive, use_weights, collect_node_metrics))

  # Optimize Louvain resolution via bootstrap stability (if configured)
  resolution_cfg <- cfg$network$resolution_optimization %||% list()
  if (isTRUE(resolution_cfg$enabled %||% TRUE)) {
    res_candidates <- resolution_cfg$candidates %||% c(0.5, 0.75, 1.0, 1.25, 1.5, 2.0)
    res_n_boot <- resolution_cfg$n_bootstrap %||% 50
    res_max_nets <- resolution_cfg$max_networks %||% 30
    res_seed <- cfg$modeling$random_seed %||% 42
    res_cache_path <- file.path(metrics_dir, "louvain_resolution_optimization.rds")

    # Check for valid cached resolution optimization result
    cached_valid <- FALSE
    if (!force && file.exists(res_cache_path)) {
      cached_result <- tryCatch(readRDS(res_cache_path), error = function(e) NULL)
      if (!is.null(cached_result) && !is.null(cached_result$optimal_resolution) &&
          !is.null(cached_result$stability_summary)) {
        # Verify parameters match current config
        cached_candidates <- sort(cached_result$stability_summary$resolution)
        config_candidates <- sort(res_candidates)
        candidates_match <- length(cached_candidates) == length(config_candidates) &&
          all(abs(cached_candidates - config_candidates) < 1e-6)
        bootstrap_match <- identical(as.integer(cached_result$n_bootstrap),
                                     as.integer(res_n_boot))

        if (candidates_match && bootstrap_match) {
          cached_valid <- TRUE
          resolution_result <- cached_result
          optimal_resolution <- cached_result$optimal_resolution
          log_message(sprintf(
            "  Reusing cached resolution optimization: %.2f (mean NMI = %.4f, %d networks, %d bootstraps)",
            optimal_resolution,
            max(cached_result$stability_summary$mean_nmi),
            cached_result$n_graphs_tested,
            cached_result$n_bootstrap
          ))
        } else {
          log_message("  Cached resolution optimization found but parameters differ — re-running")
        }
      }
    }

    if (!cached_valid) {
      log_message("  Running Louvain resolution optimization...")
      resolution_result <- optimize_louvain_resolution(
        network_files,
        resolution_candidates = res_candidates,
        n_bootstrap = res_n_boot,
        max_networks = res_max_nets,
        seed = res_seed
      )
      optimal_resolution <- resolution_result$optimal_resolution

      # Save resolution optimization results
      saveRDS(resolution_result, res_cache_path)
    }
  } else {
    optimal_resolution <- cfg$network$community_resolution %||% 1.0
    log_message(sprintf("  Using fixed Louvain resolution: %.2f", optimal_resolution))
  }

  # Collect all node-level metrics
  all_node_metrics <- list()
  n_processed <- 0
  n_skipped <- 0

  for (net_file in network_files) {
    base_name <- tools::file_path_sans_ext(basename(net_file))
    output_file <- file.path(metrics_dir, paste0(base_name, "_Metrics.rds"))

    # Parse identifiers from filename.
    # Primary cohort: "01R_tp00_PBMC_Network". External cohorts may use another
    # convention (e.g. "AR_001_D0_Network"), in which case the primary pattern
    # returns NA for every field. That would silently stamp sample_id = NA onto
    # the node metrics and quietly disable load_previous_network(), so fall back
    # to a generic "<id>_<tag>_Network" parse. graph_metrics is unaffected either
    # way: it is rebuilt fresh below and takes its identifiers from
    # network_obj$metadata.
    parsed <- stringr::str_match(base_name, "(.+)_tp(\\d+)_(\\w+)_Network")
    patient <- parsed[2]
    timepoint <- as.numeric(parsed[3])
    tissue <- parsed[4]

    parsed_from_filename <- !is.na(patient)

    if (!parsed_from_filename) {
      alt <- stringr::str_match(base_name, "^(.+)_([A-Za-z0-9]+)_Network$")
      patient <- alt[2]
      tag <- alt[3]
      timepoint <- if (is.na(tag)) {
        NA_real_
      } else if (identical(tag, "D0")) {
        0
      } else if (grepl("^\\d+M$", tag)) {
        as.numeric(sub("M$", "", tag))
      } else {
        NA_real_   # e.g. an at-event draw with no scheduled timepoint
      }
      tissue <- NA_character_  # taken from network_obj$metadata when needed
    }

    # Check for existing metrics
    if (!force && file.exists(output_file)) {
      metrics <- tryCatch(readRDS(output_file), error = function(e) {
        log_warning(sprintf("Corrupted cache, will recompute: %s", basename(output_file)))
        NULL
      })
      if (!is.null(metrics) && !is.null(metrics$node_metrics)) {
        if (isTRUE(collect_node_metrics)) {
          nm <- metrics$node_metrics %>%
            mutate(sample_id = patient, timepoint = timepoint, tissue = tissue)
          all_node_metrics[[base_name]] <- nm
        }
        n_skipped <- n_skipped + 1
        next
      }
      # Corrupted or incomplete cache: fall through to recompute
    }

    # Load network
    network_obj <- tryCatch(readRDS(net_file), error = function(e) {
      log_warning(sprintf("Could not load network: %s (%s)", basename(net_file), e$message))
      NULL
    })
    if (is.null(network_obj)) next

    # Try to load previous timepoint for temporal comparison
    previous_network <- load_previous_network(cfg, patient, timepoint, tissue)

    # Calculate metrics with config-driven parameters
    metrics <- calculate_enhanced_network_metrics(
      network_obj = network_obj,
      previous_network = previous_network,
      skip_expensive = skip_expensive,
      max_nodes_efficiency = max_nodes_efficiency,
      max_nodes_paths = max_nodes_paths,
      use_weights = use_weights,
      resolution = optimal_resolution
    )

    if (!is.null(metrics)) {
      saveRDS(metrics, output_file)
      n_processed <- n_processed + 1

      # Collect node metrics
      if (isTRUE(collect_node_metrics) && !is.null(metrics$node_metrics)) {
        # When the filename parse succeeded, use it, so the primary cohort's
        # node metrics are bit-identical to previous runs. Only fall back to the
        # network object's own metadata for cohorts whose naming the primary
        # pattern does not describe.
        nm_id <- patient; nm_tp <- timepoint; nm_tis <- tissue
        if (!parsed_from_filename) {
          net_meta <- network_obj$metadata
          if (!is.null(net_meta$sample_id)) nm_id  <- net_meta$sample_id[1]
          if (!is.null(net_meta$timepoint)) nm_tp  <- net_meta$timepoint[1]
          if (!is.null(net_meta$tissue))    nm_tis <- net_meta$tissue[1]
        }
        nm <- metrics$node_metrics %>%
          mutate(sample_id = nm_id, timepoint = nm_tp, tissue = nm_tis)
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
#' - Weighted metrics: strength, weighted clustering, weighted PageRank
#' - DRTC: fraction, connectivity, enrichment
#' - Temporal: node turnover, edge Jaccard
#'
#' @param network_obj Network object (list with edges, node_meta, drtc_labels, metadata)
#' @param previous_network Previous timepoint network for temporal metrics
#' @param skip_expensive Skip O(V*E) computations like betweenness
#' @param max_nodes_efficiency Max nodes for global efficiency calculation
#' @param max_nodes_paths Max nodes for path length/diameter calculation
#' @param use_weights Use edge weights (similarity) for applicable metrics
#' @param resolution Louvain community detection resolution (default: 1.0)
#' @return List with node_metrics, graph_metrics, cluster_metrics
calculate_enhanced_network_metrics <- function(network_obj,
                                               previous_network = NULL,
                                               skip_expensive = TRUE,
                                               max_nodes_efficiency = 500,
                                               max_nodes_paths = 5000,
                                               use_weights = TRUE,
                                               resolution = 1.0) {

  edges <- network_obj$edges
  viral_labels <- network_obj$viral_labels
  metadata <- network_obj$metadata

  # DRTC labels come from the per-patient sidecar, not from the network object.
  # The labels embedded in the 297 cached graphs are the pre-2026-11-18 set, in
  # which every clone present anywhere in the MLR sort was called donor-reactive
  # with no filter at all. The sidecars hold the differential-abundance calls
  # from scripts/08_relabel_drtc.R. Labels are a property of the patient, not of
  # the graph, so keeping them in one place makes a redefinition cheap and stops
  # a stale copy surviving inside a cached object.
  drtc_patient <- if (!is.null(metadata) && nrow(metadata) > 0 &&
                      "sample_id" %in% names(metadata)) metadata$sample_id[1] else NULL
  drtc_labels <- if (!is.null(drtc_patient)) {
    load_drtc_labels(drtc_patient, fallback = network_obj$drtc_labels)
  } else {
    network_obj$drtc_labels
  }

  if (is.null(edges) || nrow(edges) == 0) {
    return(NULL)
  }

  # Build igraph object with edge weights
  # Convert distance to similarity: similarity = 1 - distance
  # This makes closer sequences have higher weights
  if ("dist" %in% names(edges) && use_weights) {
    edges$weight <- 1 - edges$dist
    edges$weight <- pmax(edges$weight, 0.01)
  }

  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  n_vertices <- igraph::vcount(g)
  vertex_names <- igraph::V(g)$name

  # Check if weights were successfully added
  has_weights <- use_weights && !is.null(igraph::E(g)$weight)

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

  # --- Basic Network Metrics (unweighted) ---
  deg <- as.numeric(igraph::degree(g))

  # --- Weighted Metrics ---
  if (has_weights) {
    # Strength = sum of edge weights (weighted degree)
    strength <- as.numeric(igraph::strength(g, weights = igraph::E(g)$weight))

    # Weighted PageRank
    pr <- tryCatch({
      as.numeric(igraph::page_rank(g, weights = igraph::E(g)$weight)$vector)
    }, error = function(e) rep(NA_real_, n_vertices))

    # Weighted eigenvector centrality
    eig <- tryCatch({
      as.numeric(igraph::eigen_centrality(g, weights = igraph::E(g)$weight)$vector)
    }, error = function(e) rep(NA_real_, n_vertices))

    # Weighted local clustering (Barrat et al. formula)
    clcoef_weighted <- tryCatch({
      as.numeric(igraph::transitivity(g, type = "weighted", weights = igraph::E(g)$weight))
    }, error = function(e) rep(NA_real_, n_vertices))
    clcoef_weighted[is.nan(clcoef_weighted)] <- 0
  } else {
    strength <- deg
    pr <- tryCatch({
      as.numeric(igraph::page_rank(g)$vector)
    }, error = function(e) rep(NA_real_, n_vertices))

    eig <- tryCatch({
      as.numeric(igraph::eigen_centrality(g)$vector)
    }, error = function(e) rep(NA_real_, n_vertices))

    clcoef_weighted <- rep(NA_real_, n_vertices)
  }

  # Unweighted local clustering (always compute for comparison)
  clcoef <- as.numeric(igraph::transitivity(g, type = "local"))
  clcoef[is.nan(clcoef)] <- 0

  # Community detection (weighted if available)
  # Resolution is determined by bootstrap optimization in run_quantify()
  set.seed(42)  # Reproducible community detection
  if (has_weights) {
    comm <- igraph::cluster_louvain(g, weights = igraph::E(g)$weight, resolution = resolution)
  } else {
    comm <- igraph::cluster_louvain(g, resolution = resolution)
  }

  # Node-level metrics
  v_attr <- igraph::V(g)$v
  if (is.null(v_attr)) v_attr <- rep(NA_character_, n_vertices)

  node_metrics <- tibble::tibble(
    node_id = vertex_names,
    degree = deg,
    strength = strength,
    pagerank = pr,
    eigen_centrality = eig,
    clust_coef = clcoef,
    clust_coef_weighted = clcoef_weighted,
    community_id = as.integer(igraph::membership(comm)),
    v = as.character(v_attr)
  )

  # --- Expensive Metrics ---
  if (!skip_expensive) {
    # Weighted betweenness: the graph is built with similarity weights (1-dist)
    # for community detection, but betweenness uses raw distance (edges$dist)
    # because shorter path = lower distance cost in shortest-path algorithms
    if (has_weights) {
      betw <- as.numeric(igraph::betweenness(g, weights = edges$dist, normalized = TRUE))
    } else {
      betw <- as.numeric(igraph::betweenness(g, normalized = TRUE))
    }
    node_metrics$betweenness <- betw

    constraint_vals <- tryCatch({
      if (has_weights) {
        as.numeric(igraph::constraint(g, weights = igraph::E(g)$weight))
      } else {
        as.numeric(igraph::constraint(g))
      }
    }, error = function(e) rep(NA_real_, n_vertices))
    node_metrics$constraint <- constraint_vals
  } else {
    betw <- rep(NA_real_, n_vertices)
    node_metrics$betweenness <- NA_real_
    node_metrics$constraint <- NA_real_
  }

  # K-core (unweighted, no weighted equivalent)
  kcore <- as.numeric(igraph::coreness(g))
  node_metrics$kcore <- kcore

  # --- DRTC Integration ---
  node_metrics <- annotate_drtc_nodes(node_metrics, drtc_labels, vertex_names, v_attr)

  # --- Viral Specificity Integration (EBV/CMV via VDJdb) ---
  node_metrics <- annotate_viral_nodes(node_metrics, viral_labels, vertex_names, v_attr)

  # --- Graph-level Metrics ---
  comp <- igraph::components(g)

  graph_metrics <- tibble::tibble(
    n_nodes = n_vertices,
    n_edges = igraph::ecount(g),
    density = safe_density(g),
    mean_degree = mean(deg),
    sd_degree = sd(deg),
    mean_strength = mean(strength),
    sd_strength = sd(strength),
    mean_edge_weight = if (has_weights) mean(igraph::E(g)$weight) else NA_real_,
    global_clust_coef = if (n_vertices > 2) igraph::transitivity(g, type = "global") else NA_real_,
    mean_local_clust = mean(clcoef, na.rm = TRUE),
    mean_local_clust_weighted = if (has_weights) mean(clcoef_weighted, na.rm = TRUE) else NA_real_,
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

    if (n_vertices <= max_nodes_efficiency) {
      graph_metrics$global_efficiency <- tryCatch({
        if (has_weights) {
          # For efficiency, use distance (shorter = better)
          igraph::global_efficiency(g, weights = edges$dist)
        } else {
          igraph::global_efficiency(g)
        }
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

  # Path metrics (with size threshold)
  path_metrics <- calculate_path_metrics(g, max_nodes = max_nodes_paths,
                                         weights = if (has_weights) edges$dist else NULL)
  graph_metrics <- bind_cols(graph_metrics, path_metrics)

  # Degree distribution metrics
  deg_freq <- table(deg) / length(deg)
  graph_metrics$degree_variance <- var(deg, na.rm = TRUE)
  graph_metrics$degree_cv <- if (mean(deg) > 0) sd(deg) / mean(deg) else NA_real_
  graph_metrics$degree_entropy <- -sum(deg_freq * log2(deg_freq + 1e-10))

  # Strength distribution metrics (weighted)
  if (has_weights) {
    graph_metrics$strength_variance <- var(strength, na.rm = TRUE)
    graph_metrics$strength_cv <- if (mean(strength) > 0) sd(strength) / mean(strength) else NA_real_
  } else {
    graph_metrics$strength_variance <- NA_real_
    graph_metrics$strength_cv <- NA_real_
  }

  # DRTC graph-level metrics
  graph_metrics <- add_drtc_graph_metrics(graph_metrics, g, drtc_labels, node_metrics, vertex_names)

  # Viral specificity graph-level metrics (EBV/CMV via VDJdb)
  graph_metrics <- add_viral_graph_metrics(graph_metrics, g, viral_labels, node_metrics, vertex_names)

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

  # Roll the per-community hypergeometric DRTC enrichment up to graph level.
  # calculate_cluster_metrics() has always computed DRTC_enrichment_p/_p_adj and
  # nothing downstream ever read them, so the test this pipeline runs on every
  # network was discarded unread. These four columns are what it was for.
  graph_metrics <- bind_cols(graph_metrics, summarize_drtc_enrichment(cluster_metrics))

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
  network_dir <- file.path(cfg$paths$processed_dir, "Networks")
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
#' @param max_nodes Maximum nodes before skipping (expensive for large graphs)
#' @param weights Optional edge weights (distance, not similarity)
#' @return Tibble with path metrics
calculate_path_metrics <- function(g, max_nodes = 5000, weights = NULL) {
  n_v <- igraph::vcount(g)

  # Skip for very large networks - mean_distance is O(V*E) or worse
  if (n_v > max_nodes) {
    return(tibble::tibble(avg_path_length = NA_real_, diameter = NA_real_))
  }

  if (igraph::is_connected(g)) {
    tibble::tibble(
      avg_path_length = igraph::mean_distance(g, directed = FALSE, weights = weights),
      diameter = igraph::diameter(g, directed = FALSE, weights = weights)
    )
  } else {
    # For disconnected graphs, path metrics are computed on the largest
    # connected component only (path length is undefined across components)
    gc_nodes <- which(igraph::components(g)$membership ==
                        which.max(igraph::components(g)$csize))
    if (length(gc_nodes) > 1 && length(gc_nodes) <= max_nodes) {
      gc_subgraph <- igraph::induced_subgraph(g, gc_nodes)
      # Get weights for the subgraph edges if provided
      gc_weights <- if (!is.null(weights)) igraph::E(gc_subgraph)$weight else NULL
      tibble::tibble(
        avg_path_length = igraph::mean_distance(gc_subgraph, directed = FALSE, weights = gc_weights),
        diameter = igraph::diameter(gc_subgraph, directed = FALSE, weights = gc_weights)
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
    # Consume the node flags annotate_drtc_nodes() already set on the v:amino_acid
    # key. Re-deriving them here from amino_acid alone used a LOOSER match than the
    # flags this function is meant to summarise, so the two could disagree for the
    # same sample. One key, one place.
    if (drtc_type %in% names(node_metrics)) {
      drtc_nodes <- node_metrics$node_id[which(node_metrics[[drtc_type]])]
    } else {
      drtc_data <- drtc_labels[[drtc_type]]
      drtc_seqs <- if (is.data.frame(drtc_data)) unique(drtc_data$amino_acid) else unique(drtc_data)
      drtc_nodes <- intersect(drtc_seqs, vertex_names)
    }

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
    graph_metrics$mix_drtc_drtc <- mix_frac(mix, "DRTC", "DRTC")
    graph_metrics$mix_drtc_nond <- mix_frac(mix, "DRTC", "Non-DRTC")
  }

  graph_metrics
}

#' Annotate node metrics with viral specificity status (EBV/CMV from VDJdb)
#'
#' Mirrors annotate_drtc_nodes() pattern exactly. Uses V-gene + CDR3 composite
#' key to match network nodes against VDJdb viral clone lists.
#'
#' @param node_metrics Node metrics tibble
#' @param viral_labels Viral label lists from network object
#' @param vertex_names Network vertex names (CDR3 sequences)
#' @param v_attr V gene attributes for vertices
#' @return Updated node_metrics with EBV_viral and CMV_viral boolean columns
annotate_viral_nodes <- function(node_metrics, viral_labels, vertex_names, v_attr) {
  node_metrics$EBV_viral <- FALSE
  node_metrics$CMV_viral <- FALSE

  if (is.null(viral_labels) || length(viral_labels) == 0) {
    return(node_metrics)
  }

  for (viral_type in names(viral_labels)) {
    lbl <- viral_labels[[viral_type]]

    if (is.data.frame(lbl) && all(c("v", "amino_acid") %in% names(lbl)) && !all(is.na(v_attr))) {
      # Match by V gene + amino acid (same as DRTC pattern)
      key_lbl <- paste(lbl$v, lbl$amino_acid, sep = ":")
      key_vtx <- paste(v_attr, vertex_names, sep = ":")
      hit <- key_vtx %in% key_lbl
    } else {
      # Fall back to amino acid only
      viral_seqs <- if (is.data.frame(lbl)) lbl$amino_acid else lbl
      hit <- vertex_names %in% viral_seqs
    }

    col_name <- viral_type
    node_metrics[[col_name]] <- hit
  }

  node_metrics
}


#' Add viral specificity graph-level metrics
#'
#' Mirrors add_drtc_graph_metrics() pattern. Computes fraction, connectivity,
#' assortativity, and mixing for viral-annotated nodes.
#'
#' @param graph_metrics Existing graph metrics tibble
#' @param g igraph object
#' @param viral_labels Viral labels from network object
#' @param node_metrics Node metrics tibble (with EBV_viral, CMV_viral columns)
#' @param vertex_names Vertex names
#' @return Updated graph_metrics with viral columns
add_viral_graph_metrics <- function(graph_metrics, g, viral_labels, node_metrics, vertex_names) {
  # Initialize all viral columns with NA
  graph_metrics$EBV_viral_fraction <- NA_real_
  graph_metrics$CMV_viral_fraction <- NA_real_
  graph_metrics$EBV_viral_connectivity <- NA_real_
  graph_metrics$CMV_viral_connectivity <- NA_real_
  graph_metrics$assortativity_viral <- NA_real_
  graph_metrics$mix_viral_viral <- NA_real_
  graph_metrics$mix_viral_nonv <- NA_real_

  n_vertices <- igraph::vcount(g)

  if (is.null(viral_labels) || length(viral_labels) == 0) {
    # Set fractions to 0 when no viral data (not NA — we know there are no matches)
    graph_metrics$EBV_viral_fraction <- 0
    graph_metrics$CMV_viral_fraction <- 0
    return(graph_metrics)
  }

  for (viral_type in c("EBV_viral", "CMV_viral")) {
    if (viral_type %in% names(viral_labels)) {
      # Consume the node flags annotate_viral_nodes() already set. It keys on
      # v:amino_acid whenever the V attribute is available; re-deriving the node
      # set here from amino_acid alone is a LOOSER match, so the same CDR3 carried
      # by a different V gene was counted as viral. That made this function use two
      # different definitions of "viral node" in adjacent lines: the loose one for
      # fraction and connectivity, the strict flags for assortativity and mixing.
      # Identical defect to the DRTC one fixed in add_drtc_graph_metrics(); it was
      # fixed there and missed here. One key, one place.
      viral_nodes <- if (viral_type %in% names(node_metrics)) {
        node_metrics$node_id[which(node_metrics[[viral_type]])]
      } else {
        viral_data <- viral_labels[[viral_type]]
        viral_seqs <- if (is.data.frame(viral_data)) unique(viral_data$amino_acid) else unique(viral_data)
        intersect(viral_seqs, vertex_names)
      }

      graph_metrics[[paste0(viral_type, "_fraction")]] <- length(viral_nodes) / n_vertices

      if (length(viral_nodes) > 1) {
        viral_subgraph <- igraph::induced_subgraph(g, viral_nodes)
        graph_metrics[[paste0(viral_type, "_connectivity")]] <- igraph::edge_density(viral_subgraph)
      } else {
        # Edge density over fewer than two nodes has no denominator: there is no
        # pair that could be connected. The DRTC block already leaves this NA. The
        # viral block used to write 0, which reads as "these clones are present and
        # unconnected" when the truth is "there are not enough of them to ask".
        # Two conventions for one quantity is how a 0 ends up in a model.
        graph_metrics[[paste0(viral_type, "_connectivity")]] <- NA_real_
      }
    } else {
      graph_metrics[[paste0(viral_type, "_fraction")]] <- 0
      graph_metrics[[paste0(viral_type, "_connectivity")]] <- NA_real_
    }
  }

  # Assortativity and mixing (if viral nodes exist)
  if (all(c("EBV_viral", "CMV_viral") %in% names(node_metrics))) {
    viral_union <- node_metrics$EBV_viral | node_metrics$CMV_viral
    viral_union_named <- setNames(viral_union, node_metrics$node_id)

    # Assortativity and mixing have DIFFERENT domains of definition, so they must
    # not share a guard. Nominal assortativity divides by the variance of the type
    # distribution, so it is undefined when every vertex carries the same label;
    # compute_assortativity() already returns NA in exactly that case, which makes
    # the old `sum(viral_union) >= 2` redundant for it. A mixing fraction has no
    # such problem: the denominator is the edge count, which is known whenever the
    # graph has edges. Gating mixing on >= 2 viral nodes discarded 48 networks that
    # have exactly one viral node and a perfectly well defined viral-to-non-viral
    # edge fraction, and forced 38 more with no viral nodes to NA instead of 0.
    # The tryCatch that used to wrap the assortativity call swallowed the
    # 0-based-types error and is why assortativity_viral was 0/297 non-NA.
    graph_metrics$assortativity_viral <- compute_assortativity(g, viral_union_named)

    # mix_frac() is order-insensitive. The old filter(from == "Viral",
    # to == "Non-Viral") could never match, because mixing_matrix_df() keys rows
    # with pmin/pmax and "Non-Viral" sorts first -- hence mix_viral_nonv 0/297.
    mix <- mixing_matrix_df(g, ifelse(viral_union, "Viral", "Non-Viral"))
    graph_metrics$mix_viral_viral <- mix_frac(mix, "Viral", "Viral")
    graph_metrics$mix_viral_nonv <- mix_frac(mix, "Viral", "Non-Viral")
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
  
  # Use cached edge keys if available, otherwise compute
  if (!is.null(previous_network$edge_keys)) {
    prev_edges <- previous_network$edge_keys
  } else {
    prev_el <- igraph::as_edgelist(prev_g)
    prev_edges <- paste(pmin(prev_el[,1], prev_el[,2]), pmax(prev_el[,1], prev_el[,2]), sep = "-")
  }
  
  curr_el <- igraph::as_edgelist(g)
  curr_edges <- paste(pmin(curr_el[,1], curr_el[,2]), pmax(curr_el[,1], curr_el[,2]), sep = "-")
  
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
      total_n <- nrow(node_metrics)
      drtc_tot <- sum(node_metrics$DRTC_any)
      
      drtc_enrichment <- node_metrics %>%
        group_by(community_id) %>%
        summarise(
          n_comm = n(),
          DRTC_count = sum(DRTC_any),
          .groups = "drop"
        ) %>%
        mutate(
          DRTC_enrichment_p = phyper(
            q = DRTC_count - 1,
            m = drtc_tot,
            n = total_n - drtc_tot,
            k = n_comm,
            lower.tail = FALSE
          )
        ) %>%
        # Apply BH correction across communities within this network
        mutate(DRTC_enrichment_p_adj = p.adjust(DRTC_enrichment_p, method = "BH")) %>%
        select(community_id, DRTC_count, DRTC_enrichment_p, DRTC_enrichment_p_adj)

      cluster_metrics <- cluster_metrics %>%
        left_join(drtc_enrichment, by = "community_id")
    }
  }

  cluster_metrics
}
