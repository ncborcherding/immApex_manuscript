# ==============================================================================
# PIPELINE STEP 04: UNIFY DATA AND ANALYZE OVERLAP
# ==============================================================================
#
# This module handles:
# - Building unified analysis dataframe from all metrics
# - Adding size-normalized metrics
# - Analyzing PBMC-Kidney tissue clone overlap
#
# Depends on: R/core/utils.R
# Inputs: Metrics .rds files
# Outputs: unified_graph_metrics.csv, tissue_overlap_metrics.csv
#
# ==============================================================================

# ==============================================================================
# MAIN UNIFY FUNCTION
# ==============================================================================

#' Build unified analysis dataframe and analyze tissue overlap
#'
#' Combines all network metrics into a single analysis-ready dataframe,
#' adds size-normalized metrics, and analyzes PBMC-Kidney clone overlap.
#'
#' @param cfg Configuration list from load_config()
#' @param import_results Results from run_import() (for metadata)
#' @return List with unified_df and overlap_results
#' @export
run_unify <- function(cfg, import_results) {
  log_message("STEP 04: UNIFY DATA AND ANALYZE OVERLAP")
  log_message("═══════════════════════════════════════════════════════")

  # Build unified dataframe
  log_message("[1/2] Building unified analysis dataframe...")
  unified_df <- build_unified_dataframe(cfg, import_results)

  # Analyze tissue overlap
  log_message("[2/2] Analyzing PBMC-Kidney clone overlap...")
  overlap_results <- analyze_tissue_overlap(cfg, unified_df)

  list(
    unified_df = unified_df,
    overlap_results = overlap_results
  )
}

# ==============================================================================
# UNIFIED DATAFRAME CONSTRUCTION
# ==============================================================================

#' Build unified analysis dataframe from all metric files
#' @param cfg Configuration
#' @param import_results Import results (for metadata)
#' @return Unified tibble with all metrics
build_unified_dataframe <- function(cfg, import_results) {

  metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics")
  metric_files <- list.files(metrics_dir, pattern = "_Metrics\\.rds$", full.names = TRUE)

  if (length(metric_files) == 0) {
    log_warning("No metric files found")
    return(tibble())
  }

  # Collect all graph-level metrics
  all_graph_metrics <- purrr::map_dfr(metric_files, function(f) {
    metrics <- readRDS(f)
    if (!is.null(metrics$graph_metrics)) {
      metrics$graph_metrics %>%
        mutate(metric_file = basename(f))
    } else {
      NULL
    }
  })

  log_message(sprintf("  Collected metrics from %d networks", nrow(all_graph_metrics)))

  # Fix status assignment using metadata
  if (!is.null(import_results$metadata$meta)) {
    meta <- import_results$metadata$meta

    # Check for status_3mo or status column in metadata
    status_col <- if ("status_3mo" %in% colnames(meta)) "status_3mo" else if ("status" %in% colnames(meta)) "status" else NULL

    if (!is.null(status_col) && "sample_id" %in% colnames(meta)) {
      patient_status <- meta %>%
        select(sample_id, !!sym(status_col)) %>%
        distinct(sample_id, .keep_all = TRUE) %>%
        rename(status_from_meta = !!sym(status_col))

      all_graph_metrics <- all_graph_metrics %>%
        left_join(patient_status, by = "sample_id") %>%
        mutate(
          # Use metadata status, fall back to existing status_3mo if present
          status_3mo = if ("status_3mo" %in% names(.)) {
            coalesce(status_from_meta, as.character(status_3mo))
          } else {
            status_from_meta
          }
        ) %>%
        select(-status_from_meta)
    }
  }

  # Convert to ordered factor (only if status_3mo exists)
  status_levels <- cfg$factors$status_levels %||% c("Stable", "Borderline", "Reject")
  if ("status_3mo" %in% colnames(all_graph_metrics)) {
    all_graph_metrics$status_3mo <- factor(all_graph_metrics$status_3mo, levels = status_levels)
  } else {
    log_warning("status_3mo column not found - clinical status information unavailable")
  }

  # Fix HLA mismatch categories
  if ("hla_mismatch_num" %in% colnames(all_graph_metrics)) {
    hla_levels <- cfg$factors$hla_mismatch_levels %||% c("0", "1-2", "3-4", "5-6")

    all_graph_metrics <- all_graph_metrics %>%
      mutate(
        hla_mismatch_cat = case_when(
          hla_mismatch_num == 0 ~ "0",
          hla_mismatch_num %in% c(1, 2) ~ "1-2",
          hla_mismatch_num %in% c(3, 4) ~ "3-4",
          hla_mismatch_num >= 5 ~ "5-6",
          TRUE ~ NA_character_
        ),
        hla_mismatch_cat = factor(hla_mismatch_cat, levels = hla_levels)
      )
  }

  # Add size-normalized metrics
  log_message("  Adding size-normalized metrics...")

  metrics_to_normalize <- cfg$size_normalization$metrics_to_normalize %||%
    c("modularity", "density", "mean_degree", "global_clust_coef",
      "n_communities", "giant_comp_frac", "mean_local_clust",
      "mean_betweenness", "degree_entropy", "global_efficiency")

  all_graph_metrics <- add_size_normalized_metrics(
    all_graph_metrics,
    metrics = metrics_to_normalize,
    size_col = cfg$size_normalization$size_column %||% "n_nodes",
    n_bins = cfg$size_normalization$n_size_bins %||% 5
  )

  # Log size normalization info
  if ("log_n_nodes" %in% colnames(all_graph_metrics)) {
    resid_cols <- grep("_resid$", colnames(all_graph_metrics), value = TRUE)
    log_message(sprintf("    Residualized metrics: %d columns", length(resid_cols)))
    log_message(sprintf("    Size categories: %s",
                        paste(levels(all_graph_metrics$size_category), collapse = ", ")))
  }

  # Save unified dataframe
  output_dir <- cfg$paths$summary_dir
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(all_graph_metrics, file.path(output_dir, "unified_graph_metrics.rds"))
  write_csv(all_graph_metrics, file.path(output_dir, "unified_graph_metrics.csv"))

  log_message(sprintf("  Unified dataframe: %d observations, %d variables",
                      nrow(all_graph_metrics), ncol(all_graph_metrics)))

  all_graph_metrics
}

# ==============================================================================
# TISSUE OVERLAP ANALYSIS
# ==============================================================================

#' Analyze clone overlap between PBMC and Kidney networks
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @return Tibble with overlap statistics
analyze_tissue_overlap <- function(cfg, unified_df) {

  network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  output_dir <- file.path(cfg$paths$summary_dir, "TissueOverlap")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Get unique patient-timepoint combinations
  patient_timepoints <- unified_df %>%
    distinct(sample_id, timepoint) %>%
    filter(!is.na(sample_id), !is.na(timepoint))

  log_message(sprintf("  Analyzing %d patient-timepoint combinations",
                      nrow(patient_timepoints)))

  # Calculate overlap for each combination
  overlap_results <- purrr::pmap_dfr(patient_timepoints, function(sample_id, timepoint) {
    calculate_tissue_overlap(cfg, sample_id, timepoint, network_dir)
  })

  if (nrow(overlap_results) == 0) {
    log_warning("No valid overlap comparisons found")
    return(NULL)
  }

  # Add clinical metadata
  metadata_cols <- c("sample_id", "status_3mo", "induction", "hla_mismatch_num")
  available_cols <- intersect(metadata_cols, colnames(unified_df))

  if (length(available_cols) > 1) {
    patient_meta <- unified_df %>%
      select(all_of(available_cols)) %>%
      distinct()

    overlap_results <- overlap_results %>%
      left_join(patient_meta, by = "sample_id")
  }

  # Save results
  saveRDS(overlap_results, file.path(output_dir, "tissue_overlap_metrics.rds"))
  write_csv(overlap_results, file.path(output_dir, "tissue_overlap_metrics.csv"))

  # Generate summary
  generate_overlap_summary(overlap_results, output_dir)

  log_message(sprintf("  Overlap analysis: %d comparisons", nrow(overlap_results)))

  overlap_results
}

#' Calculate overlap for a single patient-timepoint
#' @param cfg Configuration
#' @param sample_id Patient ID
#' @param timepoint Timepoint
#' @param network_dir Network directory
#' @return Tibble with overlap metrics or NULL
calculate_tissue_overlap <- function(cfg, sample_id, timepoint, network_dir) {

  pbmc_file <- file.path(network_dir,
                         sprintf("%s_tp%02d_PBMC_Network.rds", sample_id, timepoint))
  kidney_file <- file.path(network_dir,
                           sprintf("%s_tp%02d_Kidney_Network.rds", sample_id, timepoint))

  if (!file.exists(pbmc_file) || !file.exists(kidney_file)) {
    return(NULL)
  }

  pbmc_net <- tryCatch(readRDS(pbmc_file), error = function(e) NULL)
  kidney_net <- tryCatch(readRDS(kidney_file), error = function(e) NULL)

  if (is.null(pbmc_net) || is.null(kidney_net)) {
    return(NULL)
  }

  pbmc_nodes <- extract_network_nodes(pbmc_net)
  kidney_nodes <- extract_network_nodes(kidney_net)

  if (length(pbmc_nodes) == 0 || length(kidney_nodes) == 0) {
    return(NULL)
  }

  # Calculate overlap metrics
  shared_nodes <- intersect(pbmc_nodes, kidney_nodes)
  pbmc_only <- setdiff(pbmc_nodes, kidney_nodes)
  kidney_only <- setdiff(kidney_nodes, pbmc_nodes)
  all_nodes <- union(pbmc_nodes, kidney_nodes)

  tibble::tibble(
    sample_id = sample_id,
    timepoint = timepoint,
    n_pbmc_nodes = length(pbmc_nodes),
    n_kidney_nodes = length(kidney_nodes),
    n_shared = length(shared_nodes),
    n_pbmc_only = length(pbmc_only),
    n_kidney_only = length(kidney_only),
    jaccard_similarity = jaccard_similarity(pbmc_nodes, kidney_nodes),
    sorensen_dice = sorensen_dice(pbmc_nodes, kidney_nodes),
    overlap_coefficient = length(shared_nodes) / min(length(pbmc_nodes), length(kidney_nodes)),
    frac_pbmc_shared = length(shared_nodes) / length(pbmc_nodes),
    frac_kidney_shared = length(shared_nodes) / length(kidney_nodes),
    frac_kidney_unique = length(kidney_only) / length(kidney_nodes)
  )
}

#' Generate summary statistics for overlap analysis
#' @param overlap_results Overlap results tibble
#' @param output_dir Output directory
#' @return Summary tibble
generate_overlap_summary <- function(overlap_results, output_dir) {

  # Overall summary
  overall_summary <- overlap_results %>%
    summarise(
      n_comparisons = n(),
      mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
      sd_jaccard = sd(jaccard_similarity, na.rm = TRUE),
      mean_sorensen = mean(sorensen_dice, na.rm = TRUE),
      mean_kidney_unique_frac = mean(frac_kidney_unique, na.rm = TRUE)
    )

  # Summary by timepoint
  timepoint_summary <- overlap_results %>%
    group_by(timepoint) %>%
    summarise(
      n = n(),
      mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
      se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(n()),
      mean_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
      .groups = "drop"
    )

  # Summary by status if available
  status_summary <- NULL
  if ("status_3mo" %in% names(overlap_results)) {
    status_summary <- overlap_results %>%
      filter(!is.na(status_3mo)) %>%
      group_by(status_3mo) %>%
      summarise(
        n = n(),
        mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
        se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(n()),
        mean_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
        .groups = "drop"
      )
  }

  # Save summaries
  write_csv(overall_summary, file.path(output_dir, "overlap_summary_overall.csv"))
  write_csv(timepoint_summary, file.path(output_dir, "overlap_summary_by_timepoint.csv"))
  if (!is.null(status_summary)) {
    write_csv(status_summary, file.path(output_dir, "overlap_summary_by_status.csv"))
  }

  list(
    overall = overall_summary,
    by_timepoint = timepoint_summary,
    by_status = status_summary
  )
}
