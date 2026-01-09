# ==============================================================================
# PUBLICATION-QUALITY NETWORK VISUALIZATIONS
# ==============================================================================
#
# Creates figure-ready network plots for TCR repertoire analysis
#
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
  library(ggraph)
  library(tidygraph)
  library(patchwork)
  library(viridis)
  library(scales)
})

# ==============================================================================
# CORE NETWORK PLOTTING FUNCTIONS
# ==============================================================================

#' Create a publication-quality network plot
#'
#' @param network_obj Network object (edge list or igraph)
#' @param drtc_nodes Character vector of DRTC node names (optional)
#' @param layout Layout algorithm: "fr" (Fruchterman-Reingold), "kk" (Kamada-Kawai),
#'               "stress", "nicely", or "backbone"
#' @param node_size_by How to size nodes: "degree", "betweenness", "fixed", or "pagerank"
#' @param highlight_drtc Whether to highlight DRTC nodes
#' @param title Plot title
#' @param color_communities Whether to color by community detection
#' @param max_nodes Maximum nodes to display (samples if larger)
#' @param edge_alpha Edge transparency
#' @param show_labels Whether to show node labels (only for small networks)
#' @return ggplot object
plot_network <- function(
    network_obj,
    drtc_nodes = NULL,
    layout = "fr",
    node_size_by = "degree",
    highlight_drtc = TRUE,
    title = "",
    color_communities = TRUE,
    max_nodes = 2000,
    edge_alpha = 0.15,
    show_labels = FALSE
) {

  # Convert to igraph if needed
  if(is.data.frame(network_obj)) {
    # Assume it's an edge list
    if("from" %in% colnames(network_obj) && "to" %in% colnames(network_obj)) {
      g <- igraph::graph_from_data_frame(network_obj, directed = FALSE)
    } else if("source" %in% colnames(network_obj) && "target" %in% colnames(network_obj)) {
      edges <- network_obj %>% rename(from = source, to = target)
      g <- igraph::graph_from_data_frame(edges, directed = FALSE)
    } else {
      g <- igraph::graph_from_data_frame(network_obj[, 1:2], directed = FALSE)
    }
  } else if(is.list(network_obj) && "edges" %in% names(network_obj)) {
    g <- igraph::graph_from_data_frame(network_obj$edges, directed = FALSE)
  } else if(inherits(network_obj, "igraph")) {
    g <- network_obj
  } else {
    stop("Unrecognized network format")
  }

  # Subsample if too large
  if(igraph::vcount(g) > max_nodes) {
    message(sprintf("Network has %d nodes, subsampling to %d for visualization",
                    igraph::vcount(g), max_nodes))
    # Keep nodes with highest degree
    deg <- igraph::degree(g)
    keep_nodes <- names(sort(deg, decreasing = TRUE))[1:max_nodes]
    g <- igraph::induced_subgraph(g, vids = keep_nodes)
  }

  # Calculate node metrics
  V(g)$degree <- igraph::degree(g)
  V(g)$betweenness <- igraph::betweenness(g, normalized = TRUE)
  V(g)$pagerank <- igraph::page_rank(g)$vector

  # Community detection
  if(color_communities && igraph::vcount(g) > 1) {
    communities <- igraph::cluster_louvain(g)
    V(g)$community <- as.character(igraph::membership(communities))
  } else {
    V(g)$community <- "1"
  }

  # Mark DRTC nodes
  if(!is.null(drtc_nodes) && highlight_drtc) {
    V(g)$is_drtc <- V(g)$name %in% drtc_nodes
  } else {
    V(g)$is_drtc <- FALSE
  }

  # Determine node size
  if(node_size_by == "degree") {
    V(g)$node_size <- scales::rescale(V(g)$degree, to = c(0.5, 4))
  } else if(node_size_by == "betweenness") {
    V(g)$node_size <- scales::rescale(V(g)$betweenness, to = c(0.5, 4))
  } else if(node_size_by == "pagerank") {
    V(g)$node_size <- scales::rescale(V(g)$pagerank, to = c(0.5, 4))
  } else {
    V(g)$node_size <- 1
  }

  # Convert to tidygraph
  tg <- tidygraph::as_tbl_graph(g)

  # Select layout
  layout_fn <- switch(layout,
    "fr" = "fr",
    "kk" = "kk",
    "stress" = "stress",
    "nicely" = "nicely",
    "backbone" = "backbone",
    "fr"  # default
  )

  # Build the plot
  p <- ggraph(tg, layout = layout_fn) +
    geom_edge_link(alpha = edge_alpha, color = "grey60", width = 0.3)

  # Add nodes - different styling based on DRTC status
  if(highlight_drtc && any(V(g)$is_drtc)) {
    p <- p +
      # Non-DRTC nodes
      geom_node_point(
        aes(size = node_size, fill = community),
        data = . %>% filter(!is_drtc),
        shape = 21,
        color = "grey30",
        stroke = 0.2,
        alpha = 0.7
      ) +
      # DRTC nodes (highlighted)
      geom_node_point(
        aes(size = node_size * 1.5),
        data = . %>% filter(is_drtc),
        shape = 21,
        fill = "#E74C3C",
        color = "black",
        stroke = 0.5,
        alpha = 0.9
      )
  } else {
    p <- p +
      geom_node_point(
        aes(size = node_size, fill = community),
        shape = 21,
        color = "grey30",
        stroke = 0.2,
        alpha = 0.7
      )
  }

  # Add labels if requested (only practical for small networks)
  if(show_labels && igraph::vcount(g) <= 50) {
    p <- p + geom_node_text(aes(label = name), repel = TRUE, size = 2)
  }

  # Styling
  n_communities <- length(unique(V(g)$community))

  p <- p +
    scale_size_identity() +
    scale_fill_viridis_d(option = "turbo", guide = "none") +
    labs(title = title) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      plot.margin = margin(5, 5, 5, 5),
      legend.position = "none"
    )

  return(p)
}


#' Create network comparison panel across timepoints
#'
#' @param patient_id Patient identifier
#' @param network_dir Directory containing network RDS files
#' @param tissue "PBMC" or "Kidney"
#' @param drtc_clones List of DRTC clone information (optional)
#' @param timepoints Vector of timepoints to include
#' @param layout Layout algorithm
#' @return patchwork object
plot_patient_timeline <- function(
    patient_id,
    network_dir,
    tissue = "PBMC",
    drtc_clones = NULL,
    timepoints = c(0, 3, 6, 12),
    layout = "fr"
) {

  plots <- list()

  for(tp in timepoints) {
    # Find network file
    pattern <- sprintf("%s_tp%d_%s_Network", patient_id, tp, tissue)
    files <- list.files(network_dir, pattern = pattern, full.names = TRUE)

    if(length(files) == 0) {
      # Create placeholder for missing timepoint
      p <- ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "No data",
                 size = 4, color = "grey50") +
        labs(title = sprintf("%d mo", tp)) +
        theme_void() +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      plots[[as.character(tp)]] <- p
      next
    }

    # Load network
    network_obj <- readRDS(files[1])

    # Get DRTC nodes if available
    drtc_nodes <- NULL
    if(!is.null(drtc_clones)) {
      key <- paste(patient_id, tp, tissue, sep = "_")
      if(key %in% names(drtc_clones)) {
        drtc_nodes <- drtc_clones[[key]]
      }
    }

    # Create plot
    p <- plot_network(
      network_obj,
      drtc_nodes = drtc_nodes,
      layout = layout,
      title = sprintf("%d mo", tp),
      max_nodes = 1500,
      edge_alpha = 0.1
    )

    plots[[as.character(tp)]] <- p
  }

  # Combine with patchwork
  combined <- wrap_plots(plots, nrow = 1)

  return(combined)
}


#' Create representative patient comparison figure
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param n_stable Number of stable patients to include
#' @param n_reject Number of reject patients to include
#' @param tissue Tissue type ("PBMC" or "Kidney")
#' @param output_path Path to save figure
#' @param width Figure width in inches
#' @param height Figure height in inches
#' @return ggplot object (invisibly)
create_representative_network_figure <- function(
    cfg,
    unified_df,
    n_stable = 2,
    n_reject = 2,
    tissue = "PBMC",
    output_path = NULL,
    width = 14,
    height = 10
) {

  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")

  # Load DRTC clones if available
  drtc_path <- file.path(cfg$paths$processed_dir, "drtc_clones.rds")
  drtc_clones <- if(file.exists(drtc_path)) readRDS(drtc_path) else NULL

  # Select representative patients
  # Choose patients with data at all timepoints
  patient_coverage <- unified_df %>%
    filter(tissue == !!tissue) %>%
    group_by(sample_id, status_3mo) %>%
    summarise(
      n_timepoints = n_distinct(timepoint),
      mean_nodes = mean(n_nodes, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_timepoints >= 3)  # At least 3 timepoints

  # Select patients closest to median network size for each outcome
  stable_patients <- patient_coverage %>%
    filter(status_3mo == "Stable") %>%
    arrange(abs(mean_nodes - median(mean_nodes))) %>%
    slice_head(n = n_stable) %>%
    pull(sample_id)

  reject_patients <- patient_coverage %>%
    filter(status_3mo == "Reject") %>%
    arrange(abs(mean_nodes - median(mean_nodes))) %>%
    slice_head(n = n_reject) %>%
    pull(sample_id)

  message(sprintf("Selected stable patients: %s", paste(stable_patients, collapse = ", ")))
  message(sprintf("Selected reject patients: %s", paste(reject_patients, collapse = ", ")))

  # Create plots for each patient
  all_plots <- list()

  # Stable patients
  for(i in seq_along(stable_patients)) {
    pid <- stable_patients[i]
    p <- plot_patient_timeline(
      pid, network_dir, tissue = tissue,
      drtc_clones = drtc_clones
    ) +
      plot_annotation(
        title = sprintf("Stable - Patient %s", pid),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
      )
    all_plots[[paste0("stable_", i)]] <- p
  }

  # Reject patients
  for(i in seq_along(reject_patients)) {
    pid <- reject_patients[i]
    p <- plot_patient_timeline(
      pid, network_dir, tissue = tissue,
      drtc_clones = drtc_clones
    ) +
      plot_annotation(
        title = sprintf("Reject - Patient %s", pid),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
      )
    all_plots[[paste0("reject_", i)]] <- p
  }

  # Combine all patient timelines
  n_rows <- n_stable + n_reject
  final_figure <- wrap_plots(all_plots, ncol = 1) +
    plot_annotation(
      title = sprintf("TCR Network Evolution - %s", tissue),
      subtitle = "Network structure across post-transplant timepoints (0, 3, 6, 12 months)",
      caption = "Node size: degree centrality | Colors: community membership | Red nodes: Donor-reactive T cells (DRTCs)",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        plot.caption = element_text(hjust = 0.5, size = 8, color = "grey50")
      )
    )

  # Save if path provided
  if(!is.null(output_path)) {
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    ggsave(output_path, final_figure, width = width, height = height, dpi = 300)
    message(sprintf("Figure saved to: %s", output_path))
  }

  invisible(final_figure)
}


#' Create PBMC vs Kidney comparison for a single patient
#'
#' @param patient_id Patient identifier
#' @param timepoint Timepoint to visualize
#' @param network_dir Directory containing network files
#' @param drtc_clones DRTC clone list (optional)
#' @param layout Layout algorithm
#' @return patchwork object
plot_tissue_comparison <- function(
    patient_id,
    timepoint,
    network_dir,
    drtc_clones = NULL,
    layout = "fr"
) {

  plots <- list()

  for(tissue in c("PBMC", "Kidney")) {
    pattern <- sprintf("%s_tp%d_%s_Network", patient_id, timepoint, tissue)
    files <- list.files(network_dir, pattern = pattern, full.names = TRUE)

    if(length(files) == 0) {
      p <- ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "No data",
                 size = 4, color = "grey50") +
        labs(title = tissue) +
        theme_void() +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    } else {
      network_obj <- readRDS(files[1])

      drtc_nodes <- NULL
      if(!is.null(drtc_clones)) {
        key <- paste(patient_id, timepoint, tissue, sep = "_")
        if(key %in% names(drtc_clones)) {
          drtc_nodes <- drtc_clones[[key]]
        }
      }

      p <- plot_network(
        network_obj,
        drtc_nodes = drtc_nodes,
        layout = layout,
        title = tissue,
        max_nodes = 1500
      )
    }

    plots[[tissue]] <- p
  }

  combined <- wrap_plots(plots, nrow = 1) +
    plot_annotation(
      title = sprintf("Patient %s - %d months post-transplant", patient_id, timepoint),
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
    )

  return(combined)
}


#' Create comprehensive tissue comparison figure
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param n_patients Number of patients per outcome
#' @param timepoint Timepoint to show
#' @param output_path Path to save figure
#' @param width Figure width
#' @param height Figure height
#' @return ggplot object (invisibly)
create_tissue_comparison_figure <- function(
    cfg,
    unified_df,
    n_patients = 2,
    timepoint = 3,
    output_path = NULL,
    width = 12,
    height = 14
) {

  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")

  drtc_path <- file.path(cfg$paths$processed_dir, "drtc_clones.rds")
  drtc_clones <- if(file.exists(drtc_path)) readRDS(drtc_path) else NULL

  # Find patients with both tissues at this timepoint
  both_tissues <- unified_df %>%
    filter(timepoint == !!timepoint) %>%
    group_by(sample_id, status_3mo) %>%
    summarise(
      has_pbmc = any(tissue == "PBMC"),
      has_kidney = any(tissue == "Kidney"),
      .groups = "drop"
    ) %>%
    filter(has_pbmc & has_kidney)

  stable_patients <- both_tissues %>%
    filter(status_3mo == "Stable") %>%
    slice_head(n = n_patients) %>%
    pull(sample_id)

  reject_patients <- both_tissues %>%
    filter(status_3mo == "Reject") %>%
    slice_head(n = n_patients) %>%
    pull(sample_id)

  all_plots <- list()

  # Stable patients
  for(pid in stable_patients) {
    p <- plot_tissue_comparison(pid, timepoint, network_dir, drtc_clones)
    all_plots[[paste0("stable_", pid)]] <- p
  }

  # Reject patients
  for(pid in reject_patients) {
    p <- plot_tissue_comparison(pid, timepoint, network_dir, drtc_clones)
    all_plots[[paste0("reject_", pid)]] <- p
  }

  final_figure <- wrap_plots(all_plots, ncol = 1) +
    plot_annotation(
      title = sprintf("PBMC vs Kidney Networks at %d Months", timepoint),
      subtitle = "Comparison of peripheral blood and kidney biopsy TCR networks",
      caption = "Node size: degree | Colors: community | Red: DRTCs",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        plot.caption = element_text(hjust = 0.5, size = 8, color = "grey50")
      )
    )

  if(!is.null(output_path)) {
    ggsave(output_path, final_figure, width = width, height = height, dpi = 300)
    message(sprintf("Figure saved to: %s", output_path))
  }

  invisible(final_figure)
}


#' Create network metrics summary panel alongside network visualizations
#'
#' @param patient_id Patient identifier
#' @param unified_df Unified metrics dataframe
#' @param tissue Tissue type
#' @return ggplot object
plot_patient_metrics_panel <- function(patient_id, unified_df, tissue = "PBMC") {

  patient_data <- unified_df %>%
    filter(sample_id == patient_id, tissue == !!tissue) %>%
    arrange(timepoint)

  if(nrow(patient_data) == 0) {
    return(ggplot() +
             annotate("text", x = 0.5, y = 0.5, label = "No data") +
             theme_void())
  }

  # Reshape for plotting
  metrics_long <- patient_data %>%
    select(timepoint, n_nodes, n_edges, modularity, density, mean_degree,
           global_clustering, drtc_fraction) %>%
    pivot_longer(-timepoint, names_to = "metric", values_to = "value") %>%
    mutate(
      metric = factor(metric, levels = c("n_nodes", "n_edges", "modularity",
                                          "density", "mean_degree",
                                          "global_clustering", "drtc_fraction"),
                      labels = c("Nodes", "Edges", "Modularity", "Density",
                                 "Mean Degree", "Clustering", "DRTC Fraction"))
    )

  p <- ggplot(metrics_long, aes(x = timepoint, y = value)) +
    geom_line(color = "#3498DB", linewidth = 1) +
    geom_point(color = "#3498DB", size = 2) +
    facet_wrap(~metric, scales = "free_y", ncol = 2) +
    scale_x_continuous(breaks = c(0, 3, 6, 12)) +
    labs(
      title = sprintf("Patient %s - %s", patient_id, tissue),
      x = "Months post-transplant",
      y = "Value"
    ) +
    theme_bw(base_size = 9) +
    theme(
      strip.background = element_rect(fill = "grey95"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )

  return(p)
}


#' Create a complete figure panel with networks and metrics
#'
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @param patient_id Patient to visualize
#' @param tissue Tissue type
#' @param output_path Output file path
#' @param width Figure width
#' @param height Figure height
#' @return Combined figure (invisibly)
create_patient_detail_figure <- function(
    cfg,
    unified_df,
    patient_id,
    tissue = "PBMC",
    output_path = NULL,
    width = 16,
    height = 8
) {

  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")

  drtc_path <- file.path(cfg$paths$processed_dir, "drtc_clones.rds")
  drtc_clones <- if(file.exists(drtc_path)) readRDS(drtc_path) else NULL

  # Network timeline
  network_panel <- plot_patient_timeline(
    patient_id, network_dir, tissue = tissue,
    drtc_clones = drtc_clones
  )

  # Metrics panel
  metrics_panel <- plot_patient_metrics_panel(patient_id, unified_df, tissue)

  # Get patient outcome for title
  outcome <- unified_df %>%
    filter(sample_id == patient_id) %>%
    pull(status_3mo) %>%
    unique() %>%
    na.omit() %>%
    first()

  # Combine
  combined <- (network_panel / metrics_panel) +
    plot_layout(heights = c(2, 1)) +
    plot_annotation(
      title = sprintf("Patient %s (%s) - %s", patient_id, outcome, tissue),
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )
    )

  if(!is.null(output_path)) {
    ggsave(output_path, combined, width = width, height = height, dpi = 300)
    message(sprintf("Figure saved to: %s", output_path))
  }

  invisible(combined)
}


# ==============================================================================
# MAIN VISUALIZATION FUNCTION
# ==============================================================================

#' Generate all publication-quality network figures
#'
#' @param cfg Configuration list
#' @param unified_df Unified metrics dataframe
#' @param output_dir Output directory for figures
#' @return List of generated figure paths
generate_publication_network_figures <- function(
    cfg,
    unified_df,
    output_dir = NULL
) {

  if(is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$viz_dir, "NetworkFigures")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  figure_paths <- list()

  message("Generating publication network figures...")

  # Figure 1: PBMC network evolution (Stable vs Reject)
  message("  Creating PBMC timeline comparison...")
  tryCatch({
    create_representative_network_figure(
      cfg, unified_df,
      n_stable = 2, n_reject = 2,
      tissue = "PBMC",
      output_path = file.path(output_dir, "Fig_PBMC_network_evolution.pdf"),
      width = 14, height = 10
    )
    figure_paths$pbmc_evolution <- file.path(output_dir, "Fig_PBMC_network_evolution.pdf")
  }, error = function(e) message("    Failed: ", e$message))

  # Figure 2: Kidney network evolution (Stable vs Reject)
  message("  Creating Kidney timeline comparison...")
  tryCatch({
    create_representative_network_figure(
      cfg, unified_df,
      n_stable = 2, n_reject = 2,
      tissue = "Kidney",
      output_path = file.path(output_dir, "Fig_Kidney_network_evolution.pdf"),
      width = 14, height = 10
    )
    figure_paths$kidney_evolution <- file.path(output_dir, "Fig_Kidney_network_evolution.pdf")
  }, error = function(e) message("    Failed: ", e$message))

  # Figure 3: PBMC vs Kidney comparison at 3 months
  message("  Creating tissue comparison figure...")
  tryCatch({
    create_tissue_comparison_figure(
      cfg, unified_df,
      n_patients = 2,
      timepoint = 3,
      output_path = file.path(output_dir, "Fig_tissue_comparison_3mo.pdf"),
      width = 12, height = 14
    )
    figure_paths$tissue_comparison <- file.path(output_dir, "Fig_tissue_comparison_3mo.pdf")
  }, error = function(e) message("    Failed: ", e$message))

  message(sprintf("Figures saved to: %s", output_dir))

  return(figure_paths)
}
