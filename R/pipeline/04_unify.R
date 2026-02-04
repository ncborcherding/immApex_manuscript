# ==============================================================================
# PIPELINE STEP 04: UNIFY DATA AND ANALYZE OVERLAP
# ==============================================================================
#
# This module handles:
# - Building unified analysis dataframe from all metrics
# - Adding size-normalized metrics
# - Analyzing PBMC-Kidney tissue clone overlap
# - Sample tracking and summarization
# - Sankey diagrams for sample flow visualization
#
# Depends on: R/core/utils.R, ggsankey (optional)
# Inputs: Metrics .rds files
# Outputs: unified_graph_metrics.csv, tissue_overlap_metrics.csv, sample_summary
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
  log_message("[1/3] Building unified analysis dataframe...")
  unified_df <- build_unified_dataframe(cfg, import_results)

  # Analyze tissue overlap
  log_message("[2/3] Analyzing PBMC-Kidney clone overlap...")
  overlap_results <- analyze_tissue_overlap(cfg, unified_df)

  # Generate sample summary and Sankey diagrams
  log_message("[3/3] Generating sample summary and flow diagrams...")
  sample_summary <- generate_sample_summary(cfg, unified_df)

  list(
    unified_df = unified_df,
    overlap_results = overlap_results,
    sample_summary = sample_summary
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

  # ===========================================================================
  # MERGE HLA DATA FROM IMPORT RESULTS
  # ===========================================================================
  if (!is.null(import_results$metadata$hla_data)) {
    hla_data <- import_results$metadata$hla_data

    # Standardize column names
    hla_df <- hla_data %>%
      dplyr::rename_with(tolower) %>%
      dplyr::rename_with(~gsub(" ", "_", .x))

    # Check if sample_id exists
    if ("sample_id" %in% names(hla_df)) {
      log_message("  Merging HLA data...")

      # Check for hla_mismatch column (may have quotes or different formats)
      hla_mm_col <- grep("hla.*mismatch|mismatch", names(hla_df), value = TRUE, ignore.case = TRUE)[1]

      if (!is.na(hla_mm_col)) {
        # Extract numeric mismatch value (handle various formats like "\"5/6\"")
        hla_df <- hla_df %>%
          dplyr::mutate(
            hla_mismatch_num = suppressWarnings({
              # Remove quotes, extract first number or X/6 format
              raw_val <- gsub('[\\"\\s]', '', .data[[hla_mm_col]])
              # Handle "5/6" format - extract the first number
              if (any(grepl("/", raw_val))) {
                as.numeric(gsub("/.*", "", raw_val))
              } else {
                as.numeric(raw_val)
              }
            })
          )

        # Select relevant columns for merge
        hla_merge_cols <- c("sample_id", "hla_mismatch_num")

        # Add individual HLA typing columns if available
        hla_typing_cols <- c("recipa1", "recipa2", "recipb1", "recipb2",
                             "recipdr1", "recipdr2", "donora1", "donora2",
                             "donorb1", "donorb2", "donordr1", "donordr2")
        available_typing <- intersect(hla_typing_cols, names(hla_df))
        hla_merge_cols <- c(hla_merge_cols, available_typing)

        hla_for_merge <- hla_df %>%
          dplyr::select(dplyr::any_of(hla_merge_cols)) %>%
          dplyr::distinct(sample_id, .keep_all = TRUE)

        # Merge with main dataframe
        all_graph_metrics <- all_graph_metrics %>%
          dplyr::left_join(hla_for_merge, by = "sample_id")

        n_with_hla <- sum(!is.na(all_graph_metrics$hla_mismatch_num))
        log_message(sprintf("    HLA data merged: %d/%d observations have HLA mismatch data",
                            n_with_hla, nrow(all_graph_metrics)))
      } else {
        log_message("  HLA data found but no mismatch column identified")
      }
    } else {
      log_warning("HLA data found but missing sample_id column")
    }
  }

  # Fix HLA mismatch categories (now should work after merge)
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

    log_message(sprintf("    HLA mismatch categories: %s",
                        paste(table(all_graph_metrics$hla_mismatch_cat), collapse = ", ")))
  }

  # Add size-normalized metrics
  log_message("  Adding size-normalized metrics...")

  metrics_to_normalize <- cfg$size_normalization$metrics_to_normalize %||%
    c("modularity", "density", "mean_degree", "global_clust_coef",
      "n_communities", "giant_comp_frac", "mean_local_clust",
      "mean_betweenness", "degree_entropy", "global_efficiency")

  # Get residualization method from config
  resid_method <- cfg$size_normalization$residualization_method %||% "auto"
  gam_knots <- cfg$size_normalization$gam_knots %||% 5

  log_message(sprintf("    Residualization method: %s", resid_method))

  all_graph_metrics <- add_size_normalized_metrics(
    all_graph_metrics,
    metrics = metrics_to_normalize,
    size_col = cfg$size_normalization$size_column %||% "n_nodes",
    n_bins = cfg$size_normalization$n_size_bins %||% 5,
    method = resid_method,
    gam_k = gam_knots
  )

  # Log size normalization info
  if ("log_n_nodes" %in% colnames(all_graph_metrics)) {
    resid_cols <- grep("_resid$", colnames(all_graph_metrics), value = TRUE)
    log_message(sprintf("    Residualized metrics: %d columns", length(resid_cols)))
    log_message(sprintf("    Size categories: %s",
                        paste(levels(all_graph_metrics$size_category), collapse = ", ")))
  }

  # ===========================================================================
  # GENERATE RESIDUALIZATION DIAGNOSTICS (if enabled)
  # ===========================================================================
  generate_diagnostics <- cfg$size_normalization$generate_diagnostics %||% TRUE

  if (generate_diagnostics) {
    log_message("  Generating size normalization diagnostics...")

    # Original diagnostic function
    diagnostics <- tryCatch({
      generate_residualization_diagnostics(
        df = all_graph_metrics,
        metrics = metrics_to_normalize,
        cfg = cfg
      )
    }, error = function(e) {
      log_warning(sprintf("Diagnostic generation failed: %s", e$message))
      NULL
    })

    if (!is.null(diagnostics$summary)) {
      log_message("    Residualization effectiveness summary:")
      effective_count <- sum(diagnostics$summary$residualization_effective, na.rm = TRUE)
      total_count <- nrow(diagnostics$summary)
      log_message(sprintf("      %d/%d metrics effectively normalized", effective_count, total_count))
    }

    # Comprehensive visualization of ALL residualized metrics
    log_message("  Generating comprehensive residual metrics visualization...")
    resid_viz <- tryCatch({
      visualize_all_residual_metrics(
        df = all_graph_metrics,
        cfg = cfg
      )
    }, error = function(e) {
      log_warning(sprintf("Residual visualization failed: %s", e$message))
      NULL
    })

    if (!is.null(resid_viz$figures)) {
      log_message(sprintf("    Generated %d visualization figures", length(resid_viz$figures)))
    }
  }

  # ===========================================================================
  # COMPUTE NULL MODEL Z-SCORES (if enabled)
  # Uses cached version with optional parallel processing
  # ===========================================================================
  null_model_cfg <- cfg$null_model
  compute_zscores <- null_model_cfg$enabled %||% FALSE

  if (compute_zscores) {
    log_message("  Computing null model Z-scores (with caching)...")
    all_graph_metrics <- tryCatch({
      add_null_model_zscores_cached(
        unified_df = all_graph_metrics,
        cfg = cfg,
        n_sim = null_model_cfg$n_simulations %||% 30,
        null_model = null_model_cfg$null_model_type %||% "erdos_renyi",
        parallel = null_model_cfg$parallel %||% FALSE,
        n_workers = null_model_cfg$n_workers,
        large_network_threshold = null_model_cfg$large_network_threshold %||% 5000,
        subsample_target_nodes = null_model_cfg$subsample_target_nodes %||% 5000,
        seed = cfg$modeling$seed %||% 42
      )
    }, error = function(e) {
      log_warning(sprintf("Null model Z-score computation failed: %s", e$message))
      all_graph_metrics
    })

    z_cols <- grep("^z_", colnames(all_graph_metrics), value = TRUE)
    if (length(z_cols) > 0) {
      log_message(sprintf("    Added %d Z-score columns", length(z_cols)))
    }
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


# ==============================================================================
# SAMPLE TRACKING AND SUMMARY
# ==============================================================================

#' Generate comprehensive sample summary with visualizations
#'
#' Creates sample tracking tables and Sankey diagrams showing sample flow
#' by tissue, diagnosis, and timepoint.
#'
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @return List with summary tables and figure paths
#' @export
generate_sample_summary <- function(cfg, unified_df) {

  output_dir <- file.path(cfg$paths$summary_dir, "SampleSummary")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(tables = list(), figures = list())

  # Get sample summary config parameters
  summary_cfg <- cfg$sample_summary
  generate_sankey <- summary_cfg$generate_sankey %||% TRUE
  min_timepoints_complete <- summary_cfg$min_timepoints_complete %||% 3
  min_tissues_complete <- summary_cfg$min_tissues_complete %||% 2

  # ===========================================================================
  # 1. Basic Sample Counts
  # ===========================================================================

  # By Tissue
  tissue_summary <- unified_df %>%
    dplyr::group_by(tissue) %>%
    dplyr::summarise(
      n_observations = dplyr::n(),
      n_patients = dplyr::n_distinct(sample_id),
      .groups = "drop"
    )

  results$tables$by_tissue <- tissue_summary
  write.csv(tissue_summary, file.path(output_dir, "summary_by_tissue.csv"), row.names = FALSE)
  log_message(sprintf("    Tissue summary: %s",
                      paste(sprintf("%s=%d", tissue_summary$tissue, tissue_summary$n_observations),
                            collapse = ", ")))

  # By Timepoint
  timepoint_summary <- unified_df %>%
    dplyr::group_by(timepoint) %>%
    dplyr::summarise(
      n_observations = dplyr::n(),
      n_patients = dplyr::n_distinct(sample_id),
      .groups = "drop"
    )

  results$tables$by_timepoint <- timepoint_summary
  write.csv(timepoint_summary, file.path(output_dir, "summary_by_timepoint.csv"), row.names = FALSE)

  # By Diagnosis (status_3mo)
  if ("status_3mo" %in% names(unified_df)) {
    diagnosis_summary <- unified_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(status_3mo) %>%
      dplyr::summarise(
        n_observations = dplyr::n(),
        n_patients = dplyr::n_distinct(sample_id),
        .groups = "drop"
      )

    results$tables$by_diagnosis <- diagnosis_summary
    write.csv(diagnosis_summary, file.path(output_dir, "summary_by_diagnosis.csv"), row.names = FALSE)
  }

  # ===========================================================================
  # 2. Cross-tabulations
  # ===========================================================================

  # Tissue x Timepoint
  tissue_timepoint <- unified_df %>%
    dplyr::group_by(tissue, timepoint) %>%
    dplyr::summarise(
      n_observations = dplyr::n(),
      n_patients = dplyr::n_distinct(sample_id),
      .groups = "drop"
    )

  results$tables$tissue_x_timepoint <- tissue_timepoint
  write.csv(tissue_timepoint, file.path(output_dir, "summary_tissue_x_timepoint.csv"), row.names = FALSE)

  # Tissue x Diagnosis
  if ("status_3mo" %in% names(unified_df)) {
    tissue_diagnosis <- unified_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(tissue, status_3mo) %>%
      dplyr::summarise(
        n_observations = dplyr::n(),
        n_patients = dplyr::n_distinct(sample_id),
        .groups = "drop"
      )

    results$tables$tissue_x_diagnosis <- tissue_diagnosis
    write.csv(tissue_diagnosis, file.path(output_dir, "summary_tissue_x_diagnosis.csv"), row.names = FALSE)
  }

  # Timepoint x Diagnosis
  if ("status_3mo" %in% names(unified_df)) {
    timepoint_diagnosis <- unified_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(timepoint, status_3mo) %>%
      dplyr::summarise(
        n_observations = dplyr::n(),
        n_patients = dplyr::n_distinct(sample_id),
        .groups = "drop"
      )

    results$tables$timepoint_x_diagnosis <- timepoint_diagnosis
    write.csv(timepoint_diagnosis, file.path(output_dir, "summary_timepoint_x_diagnosis.csv"), row.names = FALSE)
  }

  # ===========================================================================
  # 3. Summary Visualizations
  # ===========================================================================

  # Heatmap: Tissue x Timepoint
  tryCatch({
    p_heatmap <- ggplot2::ggplot(tissue_timepoint,
                                   ggplot2::aes(x = factor(timepoint),
                                                y = tissue,
                                                fill = n_patients)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.5) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("n=%d", n_patients)),
                         size = 4, color = "white") +
      ggplot2::scale_fill_viridis_c(option = "D") +
      ggplot2::labs(
        title = "Sample Distribution: Tissue × Timepoint",
        subtitle = "Number of patients per combination",
        x = "Timepoint (months post-transplant)",
        y = "Tissue",
        fill = "Patients"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "sample_heatmap_tissue_timepoint.pdf")
    save_plot(path, p_heatmap, width = 10, height = 6)
    results$figures$heatmap_tissue_tp <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate tissue x timepoint heatmap: %s", e$message))
  })

  # Bar plot: Samples by Diagnosis
  if ("status_3mo" %in% names(unified_df)) {
    tryCatch({
      p_diag <- ggplot2::ggplot(diagnosis_summary,
                                 ggplot2::aes(x = status_3mo,
                                              y = n_patients,
                                              fill = status_3mo)) +
        ggplot2::geom_col(alpha = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = n_patients),
                           vjust = -0.5, size = 5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "Patient Distribution by Clinical Outcome",
          subtitle = "3-month post-transplant diagnosis",
          x = "Clinical Outcome",
          y = "Number of Patients"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      path <- file.path(output_dir, "sample_barplot_diagnosis.pdf")
      save_plot(path, p_diag, width = 8, height = 6)
      results$figures$barplot_diagnosis <- path

    }, error = function(e) NULL)
  }

  # ===========================================================================
  # 4. Sankey Diagram (Sample Flow)
  # ===========================================================================

  if (generate_sankey) {
    results$figures$sankey <- generate_sankey_diagram(unified_df, output_dir, cfg)
  }

  # ===========================================================================
  # 5. Complete Sample Tracking Table
  # ===========================================================================

  # Per-patient summary
  patient_summary <- unified_df %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarise(
      n_timepoints = dplyr::n_distinct(timepoint),
      timepoints = paste(sort(unique(timepoint)), collapse = ", "),
      n_tissues = dplyr::n_distinct(tissue),
      tissues = paste(sort(unique(tissue)), collapse = ", "),
      status_3mo = dplyr::first(status_3mo),
      induction = dplyr::first(induction),
      hla_mismatch = dplyr::first(hla_mismatch_num),
      .groups = "drop"
    )

  results$tables$patient_summary <- patient_summary
  write.csv(patient_summary, file.path(output_dir, "patient_tracking.csv"), row.names = FALSE)

  # Use config parameters for completeness check
  log_message(sprintf("    Patient tracking: %d patients, %d complete records",
                      nrow(patient_summary),
                      sum(patient_summary$n_timepoints >= min_timepoints_complete &
                          patient_summary$n_tissues >= min_tissues_complete)))

  results
}


#' Generate Sankey diagram showing sample flow
#'
#' Creates a Sankey/alluvial diagram showing how samples flow through
#' tissue, timepoint, and diagnosis categories.
#'
#' @param unified_df Unified metrics dataframe
#' @param output_dir Output directory
#' @param cfg Configuration list (optional, for custom colors)
#' @return Path to saved figure or NULL
#' @export
generate_sankey_diagram <- function(unified_df, output_dir, cfg = NULL) {
  
  # Check if ggsankey is available
  if (!requireNamespace("ggsankey", quietly = TRUE)) {
    log_message("    Note: ggsankey not installed - using alternative flow visualization")
    return(generate_alluvial_alternative(unified_df, output_dir, cfg))
  }
  
  tryCatch({
    # --- PREPARATION: Handle Induction Stratum ---
    # If 'induction' column is missing, create a placeholder so the flow structure holds
    plot_df <- unified_df
    if (!"induction" %in% names(plot_df)) {
      plot_df$induction <- "All Induction"
    }
    
    # --- DATA PROCESSING ---
    sankey_data <- plot_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::mutate(
        # 1. ORGANIZE TIMEPOINTS: Force chronological factor levels
        timepoint_label = factor(
          paste0("Month ", timepoint),
          levels = c("Month 0", "Month 3", "Month 6", "Month 12")
        ),
        
        # 2. ORGANIZE OUTCOMES: Force specific clinical order (Stable -> Borderline -> Reject)
        status_3mo = factor(
          status_3mo, 
          levels = c("Stable", "Borderline", "Reject")
        ),
        
        # Ensure other columns are characters or factors as needed
        tissue = as.character(tissue),
        induction = as.character(induction)
      ) %>%
      # Count with Induction included
      dplyr::count(tissue, induction, timepoint_label, status_3mo, name = "n")
    
    
    
    # --- FORMATTING: Convert to Long ---
    # Flow: Tissue -> Induction -> Timepoint -> Diagnosis
    sankey_long <- sankey_data %>%
      ggsankey::make_long(tissue, induction, timepoint_label, status_3mo, value = n)
    
    # --- FIX ORDER: Re-apply Factor Levels to the Node Column ---
    # make_long() resets factors to characters. We must re-level the 'node' column here
    # to force the specific vertical sorting order.
    
    # 1. Define the specific order for every possible node
    desired_order <- c(
      # Tissues
      "PBMC", "Kidney",
      
      # Induction (Dynamic: alphabetical or specific)
      sort(unique(as.character(plot_df$induction))), 
      
      # Timepoints (Chronological)
      "Month 12", "Month 6", "Month 3", "Month 0",
      
      # Outcomes (Clinical Severity)
      "Reject", "Borderline", "Stable"
    )
    
    # 2. Apply this order to the 'node' column
    sankey_long <- sankey_long %>%
      dplyr::mutate(
        node = factor(node, levels = desired_order)
      )
    
    # --- SUMMARIZE DATA: Add Numbers to Labels ---
    # Calculate total N per node to append to the label
    node_counts <- sankey_long %>%
      dplyr::group_by(node) %>%
      dplyr::summarise(total_n = sum(value)) %>%
      dplyr::ungroup()
    
    # Join counts back to the long data
    sankey_long <- sankey_long %>%
      dplyr::left_join(node_counts, by = "node") %>%
      dplyr::mutate(
        label_with_n = paste0(node, "\n(n=", total_n, ")")
      )
    
    # --- COLORS ---
    # Get colors from unified config system
    tissue_cols <- get_colors("tissue", cfg)
    timepoint_cols <- get_colors("timepoint", cfg)
    outcome_cols <- get_colors("outcome", cfg)
    sankey_cols <- get_colors("sankey", cfg)
    
    # Attempt to get induction colors (returns NULL if not defined in config)
    induction_cols <- tryCatch(get_colors("induction", cfg), error = function(e) NULL)
    
    # Define base colors using config (with fallbacks)
    base_sankey_colors <- c(
      # Tissues
      "PBMC" = sankey_cols[["PBMC"]] %||% tissue_cols[["PBMC"]], 
      "Kidney" = sankey_cols[["Kidney"]] %||% tissue_cols[["Kidney"]],
      
      # Timepoints
      "Month 0"  = timepoint_cols[["0"]],
      "Month 3"  = timepoint_cols[["3"]],
      "Month 6"  = timepoint_cols[["6"]],
      "Month 12" = timepoint_cols[["12"]],
      
      # Diagnoses
      "Stable"     = sankey_cols[["Stable"]] %||% outcome_cols[["Stable"]],
      "Borderline" = sankey_cols[["Borderline"]] %||% outcome_cols[["Borderline"]],
      "Reject"     = sankey_cols[["Reject"]] %||% outcome_cols[["Reject"]]
    )
    
    # Merge Induction colors if they exist
    sankey_colors <- c(base_sankey_colors, induction_cols)
    
    p_sankey <- ggplot2::ggplot(sankey_long,
                                ggplot2::aes(x = x,
                                             next_x = next_x,
                                             node = node,
                                             next_node = next_node,
                                             fill = factor(node),
                                             label = label_with_n)) + # Use label with counts
      ggsankey::geom_sankey(flow.alpha = 0.6, node.color = "gray30") +
      ggsankey::geom_sankey_label(size = 3, color = "white", fill = "gray40") +
      ggplot2::scale_fill_manual(values = sankey_colors, na.value = "gray70") +
      ggplot2::labs(
        title = "Sample Flow: Tissue → Induction → Timepoint → Clinical Outcome",
        subtitle = "TCR repertoire sample tracking including induction stratum",
        x = NULL
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "none",
        axis.text.y = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank()
      )
    
    path <- file.path(output_dir, "sample_flow_sankey.pdf")
    save_plot(path, p_sankey, width = 16, height = 10) # Increased width slightly for extra stratum
    log_message("    Generated Sankey diagram with counts and induction")
    
    return(path)
    
  }, error = function(e) {
    log_warning(sprintf("Sankey diagram generation failed: %s", e$message))
    return(generate_alluvial_alternative(unified_df, output_dir, cfg))
  })
}


#' Alternative flow visualization without ggsankey
#'
#' Creates an alternative visualization when ggsankey is not available.
#'
#' @param unified_df Unified metrics dataframe
#' @param output_dir Output directory
#' @param cfg Configuration list (optional, for custom colors)
#' @return Path to saved figure or NULL
generate_alluvial_alternative <- function(unified_df, output_dir, cfg = NULL) {

  tryCatch({
    # Create grouped bar chart as alternative

    flow_data <- unified_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(tissue, timepoint, status_3mo) %>%
      dplyr::summarise(n = dplyr::n_distinct(sample_id), .groups = "drop") %>%
      dplyr::mutate(timepoint_label = paste0("Month ", timepoint))

    p_flow <- ggplot2::ggplot(flow_data,
                               ggplot2::aes(x = timepoint_label,
                                            y = n,
                                            fill = status_3mo)) +
      ggplot2::geom_col(position = "dodge", alpha = 0.8) +
      ggplot2::facet_wrap(~tissue, ncol = 1) +
      ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
      ggplot2::labs(
        title = "Sample Distribution: Tissue × Timepoint × Outcome",
        subtitle = "Number of patients in each category",
        x = "Timepoint",
        y = "Number of Patients",
        fill = "Outcome"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "sample_flow_barplot.pdf")
    save_plot(path, p_flow, width = 12, height = 10)
    log_message("    Generated alternative flow visualization (grouped bar chart)")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Alternative flow visualization failed: %s", e$message))
    return(NULL)
  })
}
