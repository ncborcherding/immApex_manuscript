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
# SUPPLEMENTAL TABLE 2 CLINICAL DATA
# ==============================================================================

#' Load and clean SupplementalTable2 clinical data
#'
#' Reads SupplementalTable2.xlsx, standardizes sample IDs (mapping EV##R -> R##
#' and ##R -> R## where needed), cleans inconsistent values, categorizes
#' etiologies, and bins PRA classes.
#'
#' @param xlsx_path Path to SupplementalTable2.xlsx
#' @param cfg Configuration list
#' @param unified_sample_ids Character vector of sample_ids in unified dataframe
#'   (used for ID mapping verification)
#' @return Cleaned tibble with clinical parameters, or NULL if file not found
load_supplemental_table2 <- function(xlsx_path, cfg, unified_sample_ids = NULL) {
  if (is.null(xlsx_path) || !file.exists(xlsx_path)) {
    log_warning("SupplementalTable2 not found - skipping clinical parameter merge")
    return(NULL)
  }

  log_message("  Loading SupplementalTable2 clinical data...")
  raw <- readxl::read_excel(xlsx_path, sheet = 1)

  # Standardize column names: lowercase, spaces/hyphens -> underscore, remove parens
  names(raw) <- tolower(trimws(gsub("[[:space:]]+", "_", names(raw))))
  names(raw) <- gsub("-", "_", names(raw))
  names(raw) <- gsub("[()]", "", names(raw))

  # Identify the subject ID column
  id_col <- grep("subject|patient|sample", names(raw), value = TRUE, ignore.case = TRUE)[1]
  if (is.na(id_col)) {
    log_warning("Cannot find subject ID column in SupplementalTable2")
    return(NULL)
  }

  # Rename ID column
  raw <- dplyr::rename(raw, raw_id = dplyr::all_of(id_col))

  # ---------------------------------------------------------------------------
  # Map sample IDs to unified dataframe format
  # SupplementalTable2 uses: "01R", "EV 01R", "EV 12", "70 R"

  # Unified dataframe uses:  "01R", "R01",    "R12",  "R70"
  # ---------------------------------------------------------------------------
  raw <- raw %>%
    dplyr::mutate(
      # Step 1: Remove all whitespace
      sample_id = gsub("[[:space:]]+", "", raw_id),
      # Step 2: Map EV##R or EV## to R## (zero-padded 2 digits)
      sample_id = dplyr::if_else(
        grepl("^EV", sample_id),
        paste0("R", sprintf("%02d", as.integer(sub("R$", "", sub("^EV", "", sample_id))))),
        sample_id
      )
    )

  # Step 3: For remaining ##R IDs not in unified, try R## mapping
  if (!is.null(unified_sample_ids)) {
    raw <- raw %>%
      dplyr::mutate(
        sample_id = dplyr::if_else(
          !(sample_id %in% unified_sample_ids) & grepl("^[0-9]+R$", sample_id),
          paste0("R", sub("R$", "", sample_id)),
          sample_id
        )
      )
    n_matched <- sum(raw$sample_id %in% unified_sample_ids)
    log_message(sprintf("    ID mapping: %d/%d patients matched to unified dataframe",
                        n_matched, nrow(raw)))
  }

  # ---------------------------------------------------------------------------
  # Standardize etiology column name
  # ---------------------------------------------------------------------------
  etiology_col <- grep("etiology", names(raw), value = TRUE, ignore.case = TRUE)[1]
  if (!is.na(etiology_col) && etiology_col != "etiology") {
    raw <- dplyr::rename(raw, etiology = dplyr::all_of(etiology_col))
  }

  # ---------------------------------------------------------------------------
  # Standardize status column name
  # ---------------------------------------------------------------------------
  status_col <- grep("status", names(raw), value = TRUE, ignore.case = TRUE)[1]
  if (!is.na(status_col) && status_col != "status_supp") {
    raw <- dplyr::rename(raw, status_supp = dplyr::all_of(status_col))
  }

  # ---------------------------------------------------------------------------
  # Clean and transform clinical parameters
  # ---------------------------------------------------------------------------
  clinical <- raw %>%
    dplyr::mutate(
      # Clean Prior Transplant: "No"/"NO" -> "No"
      prior_transplant = dplyr::case_when(
        toupper(prior_transplant) == "NO" ~ "No",
        toupper(prior_transplant) == "YES" ~ "Yes",
        TRUE ~ prior_transplant
      ),
      # Clean Pre-Tx DSA: "no"/"No" -> "No"
      pre_tx_dsa = dplyr::case_when(
        toupper(pre_tx_dsa) == "NO" ~ "No",
        toupper(pre_tx_dsa) == "YES" ~ "Yes",
        TRUE ~ pre_tx_dsa
      ),
      # Clean Donor Type: "No"/"NO" -> "No"
      donor_type = dplyr::case_when(
        toupper(donor_type) == "NO" ~ "No",
        toupper(donor_type) == "YES" ~ "Yes",
        TRUE ~ donor_type
      ),
      # Clean Race: "Decline***" -> "Decline"
      race = gsub("\\*+$", "", race),
      # Categorize etiology of renal disease
      etiology_category = dplyr::case_when(
        etiology %in% c("SLE", "IgA nephropathy", "FSGS",
                         "chronic glomerulonephritis",
                         "chronic glomerulonephritis/SLE",
                         "membranous glomerulonephritis",
                         "membranous nephropathy") ~ "Immune-Reactive",
        etiology %in% c("HTN", "HTN/NSAIDs") ~ "Hypertension",
        etiology %in% c("DM II", "HTN, DM II") ~ "Diabetes",
        etiology == "PKD" ~ "PKD",
        TRUE ~ "Other"  # Agenesis, RAS, Unknown, Alports, Thin basement membrane
      ),
      # Bin PRA classes
      pra_class_i_cat = dplyr::case_when(
        pra_class_i == 0 ~ "0",
        pra_class_i <= 20 ~ "1-20",
        pra_class_i <= 80 ~ "21-80",
        pra_class_i > 80 ~ "81-100",
        TRUE ~ NA_character_
      ),
      pra_class_ii_cat = dplyr::case_when(
        pra_class_ii == 0 ~ "0",
        pra_class_ii <= 20 ~ "1-20",
        pra_class_ii <= 80 ~ "21-80",
        pra_class_ii > 80 ~ "81-100",
        TRUE ~ NA_character_
      )
    )

  # Apply factor levels from config
  etiology_levels <- cfg$factors$etiology_levels %||%
    c("Immune-Reactive", "Hypertension", "Diabetes", "PKD", "Other")
  clinical$etiology_category <- factor(clinical$etiology_category, levels = etiology_levels)

  pra_levels <- cfg$factors$pra_levels %||% c("0", "1-20", "21-80", "81-100")
  clinical$pra_class_i_cat <- factor(clinical$pra_class_i_cat, levels = pra_levels)
  clinical$pra_class_ii_cat <- factor(clinical$pra_class_ii_cat, levels = pra_levels)

  clinical$prior_transplant <- factor(clinical$prior_transplant,
                                       levels = cfg$factors$prior_transplant_levels %||% c("No", "Yes"))
  clinical$donor_type <- factor(clinical$donor_type,
                                 levels = cfg$factors$donor_type_levels %||% c("No", "Yes"))
  clinical$pre_tx_dsa <- factor(clinical$pre_tx_dsa,
                                 levels = cfg$factors$pre_tx_dsa_levels %||% c("No", "Yes"))

  log_message(sprintf("    Loaded %d patients with clinical data", nrow(clinical)))
  log_message(sprintf("    Etiology categories: %s",
                      paste(names(table(clinical$etiology_category)),
                            table(clinical$etiology_category),
                            sep = "=", collapse = ", ")))

  clinical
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
        dplyr::mutate(metric_file = basename(f))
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
        dplyr::select(sample_id, dplyr::all_of(status_col)) %>%
        dplyr::distinct(sample_id, .keep_all = TRUE) %>%
        dplyr::rename(status_from_meta = dplyr::all_of(status_col))

      has_existing_status <- "status_3mo" %in% colnames(all_graph_metrics)
      all_graph_metrics <- all_graph_metrics %>%
        dplyr::left_join(patient_status, by = "sample_id") %>%
        dplyr::mutate(
          status_3mo = if (has_existing_status) {
            dplyr::coalesce(status_from_meta, as.character(status_3mo))
          } else {
            status_from_meta
          }
        ) %>%
        dplyr::select(-status_from_meta)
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
      dplyr::mutate(
        hla_mismatch_cat = dplyr::case_when(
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

  # ===========================================================================
  # MERGE SUPPLEMENTAL TABLE 2 CLINICAL DATA
  # ===========================================================================
  supp2_path <- cfg$paths$supplemental_table2 %||% NULL
  if (!is.null(supp2_path)) {
    unified_ids <- unique(all_graph_metrics$sample_id)
    clinical_data <- load_supplemental_table2(supp2_path, cfg, unified_ids)

    if (!is.null(clinical_data) && nrow(clinical_data) > 0) {
      log_message("  Merging SupplementalTable2 clinical data...")

      # Select columns for merge (avoid duplicating existing columns)
      clinical_merge_cols <- c("sample_id", "age", "etiology_category", "etiology",
                                "race", "prior_transplant", "donor_type",
                                "pra_class_i", "pra_class_ii",
                                "pra_class_i_cat", "pra_class_ii_cat",
                                "pre_tx_dsa")
      available_merge <- intersect(clinical_merge_cols, names(clinical_data))

      # Remove columns already in all_graph_metrics (except sample_id)
      existing_cols <- intersect(available_merge, names(all_graph_metrics))
      existing_cols <- setdiff(existing_cols, "sample_id")
      if (length(existing_cols) > 0) {
        log_message(sprintf("    Skipping existing columns: %s",
                            paste(existing_cols, collapse = ", ")))
        available_merge <- setdiff(available_merge, existing_cols)
      }

      clinical_for_merge <- clinical_data %>%
        dplyr::select(dplyr::all_of(available_merge)) %>%
        dplyr::distinct(sample_id, .keep_all = TRUE)

      all_graph_metrics <- all_graph_metrics %>%
        dplyr::left_join(clinical_for_merge, by = "sample_id")

      n_with_clinical <- sum(!is.na(all_graph_metrics$etiology_category))
      log_message(sprintf("    Clinical data merged: %d/%d observations matched",
                          n_with_clinical, nrow(all_graph_metrics)))
    }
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

  # ===========================================================================
  # COMPUTE PATIENT-LEVEL VIRAL STATUS (if viral columns present)
  # ===========================================================================
  if ("EBV_viral_fraction" %in% colnames(all_graph_metrics)) {
    log_message("  Computing patient-level viral status...")
    all_graph_metrics <- tryCatch({
      compute_and_join_patient_viral_status(all_graph_metrics)
    }, error = function(e) {
      log_warning(sprintf("Patient viral status computation failed: %s", e$message))
      all_graph_metrics
    })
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
# PATIENT-LEVEL VIRAL STATUS COMPUTATION
# ==============================================================================

#' Compute patient-level viral status and join back to unified dataframe
#'
#' Aggregates per-network viral fractions to patient-level summaries:
#' mean/max EBV and CMV fractions, positivity flags, and composite burden score.
#'
#' @param df Unified dataframe containing EBV_viral_fraction, CMV_viral_fraction columns
#' @return Dataframe with patient-level viral columns joined
compute_and_join_patient_viral_status <- function(df) {

  # Compute patient-level viral summaries

  patient_viral <- df %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarise(
      mean_EBV_fraction = mean(EBV_viral_fraction, na.rm = TRUE),
      mean_CMV_fraction = mean(CMV_viral_fraction, na.rm = TRUE),
      max_EBV_fraction = max(EBV_viral_fraction, na.rm = TRUE),
      max_CMV_fraction = max(CMV_viral_fraction, na.rm = TRUE),
      n_samples_EBV_pos = sum(EBV_viral_fraction > 0, na.rm = TRUE),
      n_samples_CMV_pos = sum(CMV_viral_fraction > 0, na.rm = TRUE),
      n_total_samples = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      # Binary positivity flags
      EBV_positive = n_samples_EBV_pos > 0,
      CMV_positive = n_samples_CMV_pos > 0,
      # Composite burden score (average of mean EBV + CMV fractions)
      viral_burden_score = (mean_EBV_fraction + mean_CMV_fraction) / 2,
      # Handle Inf/-Inf from max() on empty vectors
      max_EBV_fraction = ifelse(is.infinite(max_EBV_fraction), NA_real_, max_EBV_fraction),
      max_CMV_fraction = ifelse(is.infinite(max_CMV_fraction), NA_real_, max_CMV_fraction)
    )

  # Report summary
  n_ebv_pos <- sum(patient_viral$EBV_positive, na.rm = TRUE)
  n_cmv_pos <- sum(patient_viral$CMV_positive, na.rm = TRUE)
  n_total <- nrow(patient_viral)
  log_message(sprintf("    Patient viral status: %d/%d EBV+, %d/%d CMV+",
                      n_ebv_pos, n_total, n_cmv_pos, n_total))
  log_message(sprintf("    Mean viral burden score: %.4f",
                      mean(patient_viral$viral_burden_score, na.rm = TRUE)))

  # Join patient-level summaries back to unified df
  # Only select new columns (avoid duplicating sample_id)
  viral_cols <- c("sample_id", "mean_EBV_fraction", "mean_CMV_fraction",
                  "max_EBV_fraction", "max_CMV_fraction",
                  "n_samples_EBV_pos", "n_samples_CMV_pos",
                  "EBV_positive", "CMV_positive", "viral_burden_score")

  df <- df %>%
    dplyr::left_join(
      patient_viral %>% dplyr::select(dplyr::all_of(viral_cols)),
      by = "sample_id"
    )

  log_message(sprintf("    Added %d patient-level viral columns", length(viral_cols) - 1))

  df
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
    dplyr::distinct(sample_id, timepoint) %>%
    dplyr::filter(!is.na(sample_id), !is.na(timepoint))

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
      dplyr::select(dplyr::all_of(available_cols)) %>%
      dplyr::distinct()

    overlap_results <- overlap_results %>%
      dplyr::left_join(patient_meta, by = "sample_id")
  }

  # Save results
  saveRDS(overlap_results, file.path(output_dir, "tissue_overlap_metrics.rds"))
  write_csv(overlap_results, file.path(output_dir, "tissue_overlap_metrics.csv"))

  # Generate summary
  generate_overlap_summary(overlap_results, output_dir)

  # DRTC-specific tissue overlap sub-analysis
  log_message("  Analyzing DRTC-specific tissue overlap...")
  drtc_overlap <- tryCatch({
    analyze_drtc_tissue_overlap(cfg, unified_df, overlap_results)
  }, error = function(e) {
    log_warning(sprintf("DRTC tissue overlap failed: %s", e$message))
    NULL
  })

  # Venn diagrams for clonal overlap by time and status
  log_message("  Generating Venn diagrams for clonal overlap...")
  venn_figures <- tryCatch({
    generate_overlap_venn_diagrams(cfg, unified_df)
  }, error = function(e) {
    log_warning(sprintf("Venn diagram generation failed: %s", e$message))
    list()
  })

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

#' Calculate DRTC-specific tissue overlap for a single patient-timepoint
#'
#' Extracts CD4 and CD8 DRTC clones from PBMC and Kidney networks and
#' computes overlap metrics for each subset.
#'
#' @param cfg Configuration
#' @param sample_id Patient ID
#' @param timepoint Timepoint
#' @param network_dir Network directory
#' @return Tibble with DRTC-specific overlap metrics or NULL
#' @keywords internal
calculate_drtc_tissue_overlap <- function(cfg, sample_id, timepoint, network_dir) {

  pbmc_file <- file.path(network_dir,
                         sprintf("%s_tp%02d_PBMC_Network.rds", sample_id, timepoint))
  kidney_file <- file.path(network_dir,
                           sprintf("%s_tp%02d_Kidney_Network.rds", sample_id, timepoint))

  if (!file.exists(pbmc_file) || !file.exists(kidney_file)) return(NULL)

  pbmc_net <- tryCatch(readRDS(pbmc_file), error = function(e) NULL)
  kidney_net <- tryCatch(readRDS(kidney_file), error = function(e) NULL)

  if (is.null(pbmc_net) || is.null(kidney_net)) return(NULL)

  # Helper to extract DRTC clone identifiers (amino_acid) from network
  extract_drtc_nodes <- function(net, drtc_type) {
    if (is.null(net$drtc_labels) || is.null(net$drtc_labels[[drtc_type]])) {
      return(character(0))
    }
    drtc_df <- net$drtc_labels[[drtc_type]]
    if (is.null(drtc_df) || nrow(drtc_df) == 0) return(character(0))

    # Get network nodes
    all_nodes <- extract_network_nodes(net)
    # DRTC clones that are present in this network
    drtc_ids <- unique(drtc_df$amino_acid)
    intersect(drtc_ids, all_nodes)
  }

  results <- list()

  for (drtc_type in c("CD4_DRTC", "CD8_DRTC")) {
    pbmc_drtc <- extract_drtc_nodes(pbmc_net, drtc_type)
    kidney_drtc <- extract_drtc_nodes(kidney_net, drtc_type)

    shared <- intersect(pbmc_drtc, kidney_drtc)
    type_label <- gsub("_DRTC", "", drtc_type)

    results[[drtc_type]] <- tibble::tibble(
      sample_id = sample_id,
      timepoint = timepoint,
      drtc_type = type_label,
      n_pbmc_drtc = length(pbmc_drtc),
      n_kidney_drtc = length(kidney_drtc),
      n_shared_drtc = length(shared),
      jaccard_drtc = if (length(union(pbmc_drtc, kidney_drtc)) > 0)
        length(shared) / length(union(pbmc_drtc, kidney_drtc)) else NA_real_,
      frac_pbmc_drtc_shared = if (length(pbmc_drtc) > 0)
        length(shared) / length(pbmc_drtc) else NA_real_,
      frac_kidney_drtc_shared = if (length(kidney_drtc) > 0)
        length(shared) / length(kidney_drtc) else NA_real_
    )
  }

  dplyr::bind_rows(results)
}

#' Analyze DRTC-specific tissue overlap across all patients and timepoints
#'
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @param overlap_results Existing overlap results for metadata join
#' @return Tibble with DRTC overlap metrics
#' @keywords internal
analyze_drtc_tissue_overlap <- function(cfg, unified_df, overlap_results = NULL) {

  network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  output_dir <- file.path(cfg$paths$summary_dir, "TissueOverlap")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  patient_timepoints <- unified_df %>%
    dplyr::distinct(sample_id, timepoint) %>%
    dplyr::filter(!is.na(sample_id), !is.na(timepoint))

  log_message(sprintf("  Analyzing DRTC tissue overlap for %d patient-timepoint combinations",
                      nrow(patient_timepoints)))

  drtc_overlap <- purrr::pmap_dfr(patient_timepoints, function(sample_id, timepoint) {
    calculate_drtc_tissue_overlap(cfg, sample_id, timepoint, network_dir)
  })

  if (nrow(drtc_overlap) == 0) {
    log_warning("No DRTC overlap comparisons found")
    return(NULL)
  }

  # Add clinical metadata
  metadata_cols <- c("sample_id", "status_3mo", "induction")
  available_cols <- intersect(metadata_cols, colnames(unified_df))
  if (length(available_cols) > 1) {
    patient_meta <- unified_df %>%
      dplyr::select(dplyr::all_of(available_cols)) %>%
      dplyr::distinct()
    drtc_overlap <- drtc_overlap %>%
      dplyr::left_join(patient_meta, by = "sample_id")
  }

  saveRDS(drtc_overlap, file.path(output_dir, "drtc_tissue_overlap_metrics.rds"))
  write.csv(drtc_overlap, file.path(output_dir, "drtc_tissue_overlap_metrics.csv"), row.names = FALSE)

  # Generate DRTC overlap visualizations
  generate_drtc_overlap_visualizations(drtc_overlap, output_dir)

  drtc_overlap
}

#' Generate DRTC tissue overlap visualizations (CD4/CD8 fractions over time)
#' @param drtc_overlap DRTC overlap dataframe
#' @param output_dir Output directory
#' @return List of figure paths
#' @keywords internal
generate_drtc_overlap_visualizations <- function(drtc_overlap, output_dir) {

  figures <- list()

  if ("status_3mo" %in% names(drtc_overlap)) {
    drtc_overlap <- drtc_overlap %>%
      dplyr::mutate(status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")))
  }

  # 1. CD4 and CD8 DRTC shared fraction over time, faceted by type
  tryCatch({
    plot_data <- drtc_overlap %>%
      dplyr::filter(!is.na(jaccard_drtc))

    if (nrow(plot_data) > 5) {
      p <- ggplot2::ggplot(plot_data,
                            ggplot2::aes(x = factor(timepoint), y = jaccard_drtc, fill = drtc_type)) +
        ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA, position = ggplot2::position_dodge(width = 0.8)) +
        ggplot2::geom_jitter(ggplot2::aes(color = drtc_type),
                              position = ggplot2::position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                              alpha = 0.5, size = 2) +
        ggplot2::scale_fill_manual(values = c("CD4" = "#009E73", "CD8" = "#D55E00"), name = "DRTC Type") +
        ggplot2::scale_color_manual(values = c("CD4" = "#009E73", "CD8" = "#D55E00"), guide = "none") +
        ggplot2::labs(
          title = "CD4 & CD8 DRTC Tissue Overlap Over Time",
          subtitle = "Jaccard similarity of DRTC clones between PBMC and Kidney",
          x = "Months Post-Transplant",
          y = "DRTC Jaccard Similarity"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "drtc_tissue_overlap_by_time.pdf")
      save_plot(path, p, width = 10, height = 7)
      figures$drtc_by_time <- path
    }
  }, error = function(e) log_warning(sprintf("DRTC overlap by time failed: %s", e$message)))

  # 2. DRTC overlap stratified by status and time
  if ("status_3mo" %in% names(drtc_overlap)) {
    tryCatch({
      plot_data <- drtc_overlap %>% dplyr::filter(!is.na(jaccard_drtc), !is.na(status_3mo))

      if (nrow(plot_data) > 10) {
        for (dtype in c("CD4", "CD8")) {
          type_data <- plot_data %>% dplyr::filter(drtc_type == dtype)
          if (nrow(type_data) < 5) next

          # Test for time x outcome interaction (same as overlap_trajectory_by_outcome)
          interaction_p_drtc <- tryCatch({
            model <- lm(jaccard_drtc ~ timepoint * status_3mo,
                        data = type_data %>% dplyr::filter(!is.na(status_3mo)))
            anova(model)["timepoint:status_3mo", "Pr(>F)"]
          }, error = function(e) NA)

          # Trajectory plot with individual lines and group means
          p <- ggplot2::ggplot(type_data,
                                ggplot2::aes(x = timepoint, y = jaccard_drtc,
                                             color = status_3mo, group = sample_id)) +
            ggplot2::geom_line(alpha = 0.3, linewidth = 0.5) +
            ggplot2::geom_point(alpha = 0.5, size = 1.5) +
            ggplot2::stat_summary(ggplot2::aes(group = status_3mo), fun = mean,
                                  geom = "line", linewidth = 2) +
            ggplot2::stat_summary(ggplot2::aes(group = status_3mo, fill = status_3mo),
                                  fun.data = ggplot2::mean_se, geom = "ribbon", alpha = 0.15, color = NA) +
            ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
            ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
            ggplot2::labs(
              title = sprintf("%s DRTC Tissue Overlap Trajectories", dtype),
              subtitle = sprintf("Time × Outcome interaction p = %.4f | Individual trajectories with group means (± SE)", interaction_p_drtc %||% NA),
              x = "Months Post-Transplant",
              y = "Jaccard Similarity (PBMC-Kidney DRTC Overlap)",
              color = "Status"
            ) +
            theme_tcr()

          path <- file.path(output_dir, sprintf("%s_drtc_overlap_trajectory.pdf", tolower(dtype)))
          save_plot(path, p, width = 10, height = 7)
          figures[[paste0(tolower(dtype), "_drtc_trajectory")]] <- path
        }
      }
    }, error = function(e) log_warning(sprintf("DRTC overlap trajectories failed: %s", e$message)))
  }

  # 3. Shared DRTC clone counts by type over time
  tryCatch({
    plot_data <- drtc_overlap %>%
      dplyr::filter(!is.na(n_shared_drtc))

    if (nrow(plot_data) > 5) {
      p <- ggplot2::ggplot(plot_data,
                            ggplot2::aes(x = factor(timepoint), y = n_shared_drtc, fill = drtc_type)) +
        ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA, position = ggplot2::position_dodge(width = 0.8)) +
        ggplot2::geom_jitter(ggplot2::aes(color = drtc_type),
                              position = ggplot2::position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                              alpha = 0.5, size = 2) +
        ggplot2::scale_fill_manual(values = c("CD4" = "#009E73", "CD8" = "#D55E00"), name = "DRTC Type") +
        ggplot2::scale_color_manual(values = c("CD4" = "#009E73", "CD8" = "#D55E00"), guide = "none") +
        ggplot2::labs(
          title = "Shared DRTC Clone Counts Between Tissues Over Time",
          subtitle = "Number of DRTC clones shared between PBMC and Kidney",
          x = "Months Post-Transplant",
          y = "Number of Shared DRTC Clones"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "drtc_shared_clone_counts_by_time.pdf")
      save_plot(path, p, width = 10, height = 7)
      figures$drtc_shared_counts <- path
    }
  }, error = function(e) log_warning(sprintf("DRTC shared counts plot failed: %s", e$message)))

  log_message(sprintf("    Generated %d DRTC overlap visualizations", length(figures)))
  figures
}

#' Generate Venn diagrams for clonal overlap by time and status
#'
#' Creates Venn diagrams showing PBMC/Kidney clone overlap for total clones,
#' CD4 DRTC, and CD8 DRTC, stratified by timepoint and clinical status.
#'
#' @param cfg Configuration
#' @param unified_df Unified metrics dataframe
#' @return List of figure paths
#' @keywords internal
generate_overlap_venn_diagrams <- function(cfg, unified_df) {

  if (!requireNamespace("ggVennDiagram", quietly = TRUE) &&
      !requireNamespace("VennDiagram", quietly = TRUE)) {
    log_warning("Neither ggVennDiagram nor VennDiagram package available - skipping Venn diagrams")
    return(list())
  }

  network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  output_dir <- file.path(cfg$paths$summary_dir, "TissueOverlap", "venn_diagrams")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  figures <- list()

  # Get unique patient-timepoint combinations with status
  patient_data <- unified_df %>%
    dplyr::filter(!is.na(status_3mo), !is.na(timepoint)) %>%
    dplyr::distinct(sample_id, timepoint, status_3mo)

  timepoints <- sort(unique(patient_data$timepoint))
  statuses <- c("Stable", "Borderline", "Reject")

  use_ggvenn <- requireNamespace("ggVennDiagram", quietly = TRUE)

  for (tp in timepoints) {
    for (status in statuses) {
      tryCatch({
        patients <- patient_data %>%
          dplyr::filter(timepoint == tp, status_3mo == status) %>%
          dplyr::pull(sample_id)

        if (length(patients) < 1) next

        # Collect clones across patients for this stratum
        all_pbmc_clones <- character(0)
        all_kidney_clones <- character(0)
        cd4_pbmc_clones <- character(0)
        cd4_kidney_clones <- character(0)
        cd8_pbmc_clones <- character(0)
        cd8_kidney_clones <- character(0)

        for (pid in patients) {
          pbmc_file <- file.path(network_dir,
                                 sprintf("%s_tp%02d_PBMC_Network.rds", pid, tp))
          kidney_file <- file.path(network_dir,
                                   sprintf("%s_tp%02d_Kidney_Network.rds", pid, tp))

          if (!file.exists(pbmc_file) || !file.exists(kidney_file)) next

          pbmc_net <- tryCatch(readRDS(pbmc_file), error = function(e) NULL)
          kidney_net <- tryCatch(readRDS(kidney_file), error = function(e) NULL)

          if (is.null(pbmc_net) || is.null(kidney_net)) next

          # Total clones
          pbmc_nodes <- extract_network_nodes(pbmc_net)
          kidney_nodes <- extract_network_nodes(kidney_net)
          # Prefix with patient ID to avoid cross-patient false matches
          all_pbmc_clones <- c(all_pbmc_clones, paste0(pid, ":", pbmc_nodes))
          all_kidney_clones <- c(all_kidney_clones, paste0(pid, ":", kidney_nodes))

          # CD4 DRTC clones
          if (!is.null(pbmc_net$drtc_labels$CD4_DRTC)) {
            cd4_ids <- intersect(pbmc_net$drtc_labels$CD4_DRTC$amino_acid, pbmc_nodes)
            cd4_pbmc_clones <- c(cd4_pbmc_clones, paste0(pid, ":", cd4_ids))
          }
          if (!is.null(kidney_net$drtc_labels$CD4_DRTC)) {
            cd4_ids <- intersect(kidney_net$drtc_labels$CD4_DRTC$amino_acid, kidney_nodes)
            cd4_kidney_clones <- c(cd4_kidney_clones, paste0(pid, ":", cd4_ids))
          }

          # CD8 DRTC clones
          if (!is.null(pbmc_net$drtc_labels$CD8_DRTC)) {
            cd8_ids <- intersect(pbmc_net$drtc_labels$CD8_DRTC$amino_acid, pbmc_nodes)
            cd8_pbmc_clones <- c(cd8_pbmc_clones, paste0(pid, ":", cd8_ids))
          }
          if (!is.null(kidney_net$drtc_labels$CD8_DRTC)) {
            cd8_ids <- intersect(kidney_net$drtc_labels$CD8_DRTC$amino_acid, kidney_nodes)
            cd8_kidney_clones <- c(cd8_kidney_clones, paste0(pid, ":", cd8_ids))
          }
        }

        # Generate Venn diagrams for each clone type
        venn_sets <- list(
          "Total Clones" = list(PBMC = all_pbmc_clones, Kidney = all_kidney_clones),
          "CD4 DRTC" = list(PBMC = cd4_pbmc_clones, Kidney = cd4_kidney_clones),
          "CD8 DRTC" = list(PBMC = cd8_pbmc_clones, Kidney = cd8_kidney_clones)
        )

        for (venn_name in names(venn_sets)) {
          sets <- venn_sets[[venn_name]]
          if (length(sets$PBMC) == 0 && length(sets$Kidney) == 0) next

          safe_name <- gsub(" ", "_", tolower(venn_name))
          filename <- sprintf("venn_T%d_%s_%s.pdf", tp, tolower(status), safe_name)

          if (use_ggvenn) {
            venn_list <- list(PBMC = sets$PBMC, Kidney = sets$Kidney)
            p_venn <- ggVennDiagram::ggVennDiagram(venn_list, label = "count",
                                                     label_alpha = 0, edge_size = 1) +
              ggplot2::scale_fill_viridis_c(option = "D") +
              ggplot2::labs(
                title = sprintf("%s: T%d - %s", venn_name, tp, status),
                subtitle = sprintf("PBMC: %d | Kidney: %d | Shared: %d",
                                   length(sets$PBMC), length(sets$Kidney),
                                   length(intersect(sets$PBMC, sets$Kidney)))
              ) +
              ggplot2::theme_void() +
              ggplot2::theme(
                plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
                plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 10)
              )

            path <- file.path(output_dir, filename)
            save_plot(path, p_venn, width = 7, height = 6)
            figures[[paste0(safe_name, "_T", tp, "_", status)]] <- path
          } else {
            # Fallback: use VennDiagram
            path <- file.path(output_dir, filename)
            grDevices::pdf(path, width = 7, height = 6)
            grid::grid.newpage()
            vd <- VennDiagram::draw.pairwise.venn(
              area1 = length(sets$PBMC), area2 = length(sets$Kidney),
              cross.area = length(intersect(sets$PBMC, sets$Kidney)),
              category = c("PBMC", "Kidney"),
              fill = c("#0072B2", "#CC79A7"), alpha = 0.5,
              cat.pos = c(-30, 30), cat.dist = c(0.05, 0.05),
              main = sprintf("%s: T%d - %s", venn_name, tp, status)
            )
            grDevices::dev.off()
            figures[[paste0(safe_name, "_T", tp, "_", status)]] <- path
          }
        }
      }, error = function(e) {
        log_warning(sprintf("Venn diagram for T%d %s failed: %s", tp, status, e$message))
      })
    }
  }

  log_message(sprintf("  Generated %d Venn diagrams", length(figures)))
  figures
}

#' Generate summary statistics for overlap analysis
#'
#' Creates comprehensive summaries of PBMC-Kidney clone overlap including:
#' - Overall summary across all comparisons
#' - Timepoint-specific summaries with statistical tests
#' - Clinical outcome stratified summaries
#' - Timepoint × Outcome interaction analysis
#' - Visualizations for overlap dynamics
#'
#' @param overlap_results Overlap results tibble
#' @param output_dir Output directory
#' @return List with summary tibbles and figure paths
generate_overlap_summary <- function(overlap_results, output_dir) {

  results <- list()

  # ===========================================================================
  # 1. OVERALL SUMMARY
  # ===========================================================================
  overall_summary <- overlap_results %>%
    dplyr::summarise(
      n_comparisons = n(),
      n_patients = n_distinct(sample_id),
      # Jaccard similarity
      mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
      sd_jaccard = sd(jaccard_similarity, na.rm = TRUE),
      median_jaccard = median(jaccard_similarity, na.rm = TRUE),
      iqr_jaccard = IQR(jaccard_similarity, na.rm = TRUE),
      # Sorensen-Dice
      mean_sorensen = mean(sorensen_dice, na.rm = TRUE),
      sd_sorensen = sd(sorensen_dice, na.rm = TRUE),
      # Overlap coefficient
      mean_overlap_coef = mean(overlap_coefficient, na.rm = TRUE),
      sd_overlap_coef = sd(overlap_coefficient, na.rm = TRUE),
      # Directional metrics
      mean_frac_pbmc_shared = mean(frac_pbmc_shared, na.rm = TRUE),
      mean_frac_kidney_shared = mean(frac_kidney_shared, na.rm = TRUE),
      mean_kidney_unique_frac = mean(frac_kidney_unique, na.rm = TRUE),
      # Size metrics
      mean_pbmc_nodes = mean(n_pbmc_nodes, na.rm = TRUE),
      mean_kidney_nodes = mean(n_kidney_nodes, na.rm = TRUE),
      mean_shared_nodes = mean(n_shared, na.rm = TRUE)
    )

  results$overall <- overall_summary
  write_csv(overall_summary, file.path(output_dir, "overlap_summary_overall.csv"))

  # ===========================================================================
  # 2. TIMEPOINT-SPECIFIC SUMMARY WITH STATISTICS
  # ===========================================================================
  timepoint_summary <- overlap_results %>%
    dplyr::group_by(timepoint) %>%
    dplyr::summarise(
      n = n(),
      n_patients = n_distinct(sample_id),
      # Jaccard
      mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
      se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(n()),
      median_jaccard = median(jaccard_similarity, na.rm = TRUE),
      # Sorensen
      mean_sorensen = mean(sorensen_dice, na.rm = TRUE),
      se_sorensen = sd(sorensen_dice, na.rm = TRUE) / sqrt(n()),
      # Directional
      mean_pbmc_shared = mean(frac_pbmc_shared, na.rm = TRUE),
      mean_kidney_shared = mean(frac_kidney_shared, na.rm = TRUE),
      mean_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
      se_kidney_unique = sd(frac_kidney_unique, na.rm = TRUE) / sqrt(n()),
      # Shared count
      mean_n_shared = mean(n_shared, na.rm = TRUE),
      .groups = "drop"
    )

  # Test for temporal trend in overlap (Spearman correlation)
  temporal_cor_jaccard <- cor.test(overlap_results$timepoint,
                                    overlap_results$jaccard_similarity,
                                    method = "spearman")
  temporal_cor_kidney_unique <- cor.test(overlap_results$timepoint,
                                          overlap_results$frac_kidney_unique,
                                          method = "spearman")

  timepoint_summary <- timepoint_summary %>%
    dplyr::mutate(
      temporal_trend_jaccard_rho = temporal_cor_jaccard$estimate,
      temporal_trend_jaccard_p = temporal_cor_jaccard$p.value,
      temporal_trend_kidney_unique_rho = temporal_cor_kidney_unique$estimate,
      temporal_trend_kidney_unique_p = temporal_cor_kidney_unique$p.value
    )

  results$by_timepoint <- timepoint_summary
  write_csv(timepoint_summary, file.path(output_dir, "overlap_summary_by_timepoint.csv"))

  # ===========================================================================
  # 3. CLINICAL OUTCOME SUMMARY
  # ===========================================================================
  status_summary <- NULL
  if ("status_3mo" %in% names(overlap_results)) {
    status_summary <- overlap_results %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(status_3mo) %>%
      dplyr::summarise(
        n = dplyr::n(),
        n_patients = dplyr::n_distinct(sample_id),
        # Jaccard
        mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
        se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(dplyr::n()),
        median_jaccard = median(jaccard_similarity, na.rm = TRUE),
        # Sorensen
        mean_sorensen = mean(sorensen_dice, na.rm = TRUE),
        # Directional
        mean_pbmc_shared = mean(frac_pbmc_shared, na.rm = TRUE),
        mean_kidney_shared = mean(frac_kidney_shared, na.rm = TRUE),
        mean_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
        se_kidney_unique = sd(frac_kidney_unique, na.rm = TRUE) / sqrt(dplyr::n()),
        .groups = "drop"
      )

    # Test for outcome differences
    kw_jaccard <- kruskal.test(jaccard_similarity ~ status_3mo,
                                data = overlap_results %>% dplyr::filter(!is.na(status_3mo)))
    kw_kidney_unique <- kruskal.test(frac_kidney_unique ~ status_3mo,
                                      data = overlap_results %>% dplyr::filter(!is.na(status_3mo)))

    status_summary <- status_summary %>%
      dplyr::mutate(
        kw_jaccard_p = kw_jaccard$p.value,
        kw_kidney_unique_p = kw_kidney_unique$p.value
      )

    results$by_status <- status_summary
    write_csv(status_summary, file.path(output_dir, "overlap_summary_by_status.csv"))
  }

  # ===========================================================================
  # 4. TIMEPOINT × OUTCOME INTERACTION ANALYSIS
  # ===========================================================================
  if ("status_3mo" %in% names(overlap_results)) {
    tp_status_summary <- overlap_results %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::group_by(timepoint, status_3mo) %>%
      dplyr::summarise(
        n = n(),
        mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
        se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(n()),
        mean_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
        se_kidney_unique = sd(frac_kidney_unique, na.rm = TRUE) / sqrt(n()),
        mean_n_shared = mean(n_shared, na.rm = TRUE),
        .groups = "drop"
      )

    # Test for interaction effect using linear model
    interaction_test_jaccard <- tryCatch({
      model <- lm(jaccard_similarity ~ timepoint * status_3mo,
                  data = overlap_results %>% dplyr::filter(!is.na(status_3mo)))
      anova(model)["timepoint:status_3mo", "Pr(>F)"]
    }, error = function(e) NA)

    interaction_test_kidney_unique <- tryCatch({
      model <- lm(frac_kidney_unique ~ timepoint * status_3mo,
                  data = overlap_results %>% dplyr::filter(!is.na(status_3mo)))
      anova(model)["timepoint:status_3mo", "Pr(>F)"]
    }, error = function(e) NA)

    tp_status_summary <- tp_status_summary %>%
      dplyr::mutate(
        interaction_p_jaccard = interaction_test_jaccard,
        interaction_p_kidney_unique = interaction_test_kidney_unique
      )

    results$by_timepoint_status <- tp_status_summary
    write_csv(tp_status_summary, file.path(output_dir, "overlap_summary_by_timepoint_status.csv"))

    # ===========================================================================
    # 5. PAIRWISE OUTCOME COMPARISONS AT EACH TIMEPOINT (BH-corrected)
    # ===========================================================================
    timepoints <- unique(overlap_results$timepoint)
    pairwise_results <- list()

    for (tp in timepoints) {
      tp_data <- overlap_results %>%
        dplyr::filter(timepoint == tp, !is.na(status_3mo))

      if (nrow(tp_data) >= 10 && length(unique(tp_data$status_3mo)) >= 2) {
        # Pairwise Wilcoxon tests for Jaccard
        pw_jaccard <- tryCatch({
          pairwise.wilcox.test(tp_data$jaccard_similarity, tp_data$status_3mo,
                               p.adjust.method = "none")
        }, error = function(e) NULL)

        # Pairwise Wilcoxon tests for kidney unique fraction
        pw_kidney <- tryCatch({
          pairwise.wilcox.test(tp_data$frac_kidney_unique, tp_data$status_3mo,
                               p.adjust.method = "none")
        }, error = function(e) NULL)

        if (!is.null(pw_jaccard)) {
          pairwise_results[[as.character(tp)]] <- list(
            timepoint = tp,
            jaccard_pvals = as.data.frame(as.table(pw_jaccard$p.value)),
            kidney_unique_pvals = if (!is.null(pw_kidney)) as.data.frame(as.table(pw_kidney$p.value)) else NULL
          )
        }
      }
    }

    # Compile pairwise results and apply BH correction across all timepoints
    if (length(pairwise_results) > 0) {
      all_pairwise <- purrr::map_dfr(pairwise_results, function(x) {
        if (!is.null(x$jaccard_pvals)) {
          x$jaccard_pvals %>%
            dplyr::filter(!is.na(Freq)) %>%
            dplyr::mutate(
              timepoint = x$timepoint,
              metric = "jaccard_similarity"
            ) %>%
            dplyr::rename(group1 = Var1, group2 = Var2, p_value = Freq)
        }
      })

      if (nrow(all_pairwise) > 0) {
        all_pairwise <- all_pairwise %>%
          dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))

        results$pairwise_by_timepoint <- all_pairwise
        write_csv(all_pairwise, file.path(output_dir, "overlap_pairwise_by_timepoint.csv"))
      }
    }
  }

  # ===========================================================================
  # 6. GENERATE COMPREHENSIVE OVERLAP VISUALIZATIONS
  # ===========================================================================
  log_message("  Generating overlap visualizations...")
  results$figures <- generate_overlap_visualizations(overlap_results, output_dir, results)

  results
}

#' Generate comprehensive overlap visualizations
#'
#' Creates a suite of visualizations for PBMC-Kidney clone overlap analysis:
#' - Jaccard similarity by timepoint
#' - Jaccard similarity by outcome
#' - Timepoint × Outcome heatmap
#' - Temporal trajectories by outcome
#' - Kidney-unique fraction dynamics
#' - Overlap coefficient comparisons
#'
#' @param overlap_results Overlap results tibble
#' @param output_dir Output directory
#' @param summary_results Summary statistics from generate_overlap_summary
#' @return List of figure paths
#' @keywords internal
generate_overlap_visualizations <- function(overlap_results, output_dir, summary_results) {

  figures <- list()

  # Ensure status order
  if ("status_3mo" %in% names(overlap_results)) {
    overlap_results <- overlap_results %>%
      dplyr::mutate(status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")))
  }

  # ===========================================================================
  # 1. JACCARD SIMILARITY BY TIMEPOINT
  # ===========================================================================
  tryCatch({
    cor_result <- cor.test(overlap_results$timepoint, overlap_results$jaccard_similarity,
                           method = "spearman")

    p_tp_jaccard <- ggplot2::ggplot(overlap_results,
                                     ggplot2::aes(x = factor(timepoint), y = jaccard_similarity)) +
      ggplot2::geom_violin(fill = "#3498db", alpha = 0.5) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
      ggplot2::stat_summary(fun = mean, geom = "point", shape = 18, size = 4, color = "red") +
      ggplot2::labs(
        title = "PBMC-Kidney Clone Overlap by Timepoint",
        subtitle = sprintf("Spearman rho = %.3f, p = %.4f | n = %d comparisons",
                          cor_result$estimate, cor_result$p.value, nrow(overlap_results)),
        x = "Months Post-Transplant",
        y = "Jaccard Similarity"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "overlap_jaccard_by_timepoint.pdf")
    save_plot(path, p_tp_jaccard, width = 9, height = 6)
    figures$jaccard_by_timepoint <- path
  }, error = function(e) log_warning(sprintf("Jaccard by timepoint plot failed: %s", e$message)))

  # ===========================================================================
  # 2. JACCARD SIMILARITY BY CLINICAL OUTCOME
  # ===========================================================================
  if ("status_3mo" %in% names(overlap_results)) {
    tryCatch({
      outcome_data <- overlap_results %>% dplyr::filter(!is.na(status_3mo))
      kw_result <- kruskal.test(jaccard_similarity ~ status_3mo, data = outcome_data)

      p_outcome_jaccard <- ggplot2::ggplot(outcome_data,
                                            ggplot2::aes(x = status_3mo, y = jaccard_similarity,
                                                         fill = status_3mo)) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "PBMC-Kidney Clone Overlap by Clinical Outcome",
          subtitle = sprintf("Kruskal-Wallis p = %.4f | Higher overlap = more clonal sharing",
                            kw_result$p.value),
          x = "Clinical Outcome (3 months)",
          y = "Jaccard Similarity"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        pvals <- get_bh_corrected_pvalues(outcome_data, "jaccard_similarity", "status_3mo")
        y_max <- max(outcome_data$jaccard_similarity, na.rm = TRUE)
        y_range <- diff(range(outcome_data$jaccard_similarity, na.rm = TRUE))

        comparisons <- list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
        for (i in seq_along(comparisons)) {
          match_idx <- which((pvals$group1 == comparisons[[i]][1] & pvals$group2 == comparisons[[i]][2]) |
                             (pvals$group1 == comparisons[[i]][2] & pvals$group2 == comparisons[[i]][1]))
          if (length(match_idx) > 0) {
            p_outcome_jaccard <- p_outcome_jaccard + ggsignif::geom_signif(
              comparisons = list(comparisons[[i]]),
              annotations = sprintf("p=%.3f", pvals$p_adj[match_idx]),
              y_position = y_max + (i * 0.08 * y_range),
              textsize = 3.2, tip_length = 0.02
            )
          }
        }
      }

      path <- file.path(output_dir, "overlap_jaccard_by_outcome.pdf")
      save_plot(path, p_outcome_jaccard, width = 8, height = 7)
      figures$jaccard_by_outcome <- path
    }, error = function(e) log_warning(sprintf("Jaccard by outcome plot failed: %s", e$message)))

    # ===========================================================================
    # 3. TIMEPOINT × OUTCOME HEATMAP
    # ===========================================================================
    tryCatch({
      heatmap_data <- overlap_results %>%
        dplyr::filter(!is.na(status_3mo)) %>%
        dplyr::group_by(timepoint, status_3mo) %>%
        dplyr::summarise(
          mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
          n = dplyr::n(),
          .groups = "drop"
        )

      p_heatmap <- ggplot2::ggplot(heatmap_data,
                                    ggplot2::aes(x = factor(timepoint), y = status_3mo,
                                                 fill = mean_jaccard)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.8) +
        ggplot2::geom_text(
          ggplot2::aes(label = sprintf("%.3f\n(n=%d)", mean_jaccard, n)),
          color = "white", size = 4, fontface = "bold"
        ) +
        ggplot2::scale_fill_viridis_c(option = "D", name = "Mean Jaccard") +
        ggplot2::labs(
          title = "PBMC-Kidney Overlap: Timepoint × Outcome",
          subtitle = "Mean Jaccard similarity by clinical outcome and timepoint",
          x = "Months Post-Transplant",
          y = "Clinical Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "overlap_heatmap_timepoint_outcome.pdf")
      save_plot(path, p_heatmap, width = 10, height = 6)
      figures$heatmap_timepoint_outcome <- path
    }, error = function(e) log_warning(sprintf("Heatmap plot failed: %s", e$message)))

    # ===========================================================================
    # 4. TEMPORAL TRAJECTORIES BY OUTCOME
    # ===========================================================================
    tryCatch({
      # Test for interaction
      interaction_p <- tryCatch({
        model <- lm(jaccard_similarity ~ timepoint * status_3mo,
                    data = overlap_results %>% dplyr::filter(!is.na(status_3mo)))
        anova(model)["timepoint:status_3mo", "Pr(>F)"]
      }, error = function(e) NA)

      trajectory_data <- overlap_results %>%
        dplyr::filter(!is.na(status_3mo)) %>%
        dplyr::group_by(status_3mo, timepoint) %>%
        dplyr::summarise(
          mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
          se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(dplyr::n()),
          n = dplyr::n(),
          .groups = "drop"
        )

      p_trajectory <- ggplot2::ggplot(trajectory_data,
                                       ggplot2::aes(x = timepoint, y = mean_jaccard,
                                                    color = status_3mo, group = status_3mo)) +
        ggplot2::geom_line(linewidth = 1.5) +
        ggplot2::geom_point(size = 4) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = mean_jaccard - se_jaccard, ymax = mean_jaccard + se_jaccard),
          width = 0.3, linewidth = 0.8
        ) +
        # Add individual points with jitter
        ggplot2::geom_jitter(
          data = overlap_results %>% dplyr::filter(!is.na(status_3mo)),
          ggplot2::aes(x = timepoint, y = jaccard_similarity),
          alpha = 0.25, width = 0.2, size = 1.5
        ) +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "PBMC-Kidney Overlap Trajectories by Outcome",
          subtitle = sprintf("Time × Outcome interaction p = %.4f | Mean ± SE", interaction_p %||% NA),
          x = "Months Post-Transplant",
          y = "Jaccard Similarity",
          color = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(output_dir, "overlap_trajectory_by_outcome.pdf")
      save_plot(path, p_trajectory, width = 10, height = 7)
      figures$trajectory_by_outcome <- path
    }, error = function(e) log_warning(sprintf("Trajectory plot failed: %s", e$message)))

    # ===========================================================================
    # 5. KIDNEY-UNIQUE FRACTION DYNAMICS
    # ===========================================================================
    tryCatch({
      interaction_p_ku <- tryCatch({
        model <- lm(frac_kidney_unique ~ timepoint * status_3mo,
                    data = overlap_results %>% dplyr::filter(!is.na(status_3mo)))
        anova(model)["timepoint:status_3mo", "Pr(>F)"]
      }, error = function(e) NA)

      p_kidney_unique <- ggplot2::ggplot(overlap_results %>% dplyr::filter(!is.na(status_3mo)),
                                          ggplot2::aes(x = factor(timepoint), y = frac_kidney_unique,
                                                       fill = status_3mo)) +
        ggplot2::geom_boxplot(position = ggplot2::position_dodge(width = 0.8), alpha = 0.7, outlier.shape = NA) +
        ggplot2::geom_point(
          position = ggplot2::position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
          alpha = 0.4, size = 1.5
        ) +
        ggplot2::scale_fill_manual(values = OUTCOME_COLORS) +
        ggplot2::labs(
          title = "Kidney-Unique Clone Fraction Over Time",
          subtitle = sprintf("Time × Outcome interaction p = %.4f | Higher = more kidney-specific clones",
                            interaction_p_ku %||% NA),
          x = "Months Post-Transplant",
          y = "Fraction of Kidney Clones Unique to Kidney",
          fill = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(output_dir, "overlap_kidney_unique_dynamics.pdf")
      save_plot(path, p_kidney_unique, width = 11, height = 7)
      figures$kidney_unique_dynamics <- path
    }, error = function(e) log_warning(sprintf("Kidney unique plot failed: %s", e$message)))
  }

  # ===========================================================================
  # 6. OVERLAP METRICS COMPARISON
  # ===========================================================================
  tryCatch({
    # Compare different overlap metrics
    overlap_long <- overlap_results %>%
      dplyr::select(sample_id, timepoint, jaccard_similarity, sorensen_dice, overlap_coefficient) %>%
      tidyr::pivot_longer(
        cols = c(jaccard_similarity, sorensen_dice, overlap_coefficient),
        names_to = "metric",
        values_to = "value"
      ) %>%
      dplyr::mutate(metric = dplyr::case_when(
        metric == "jaccard_similarity" ~ "Jaccard Similarity",
        metric == "sorensen_dice" ~ "Sorensen-Dice",
        metric == "overlap_coefficient" ~ "Overlap Coefficient"
      ))

    p_metrics <- ggplot2::ggplot(overlap_long,
                                  ggplot2::aes(x = factor(timepoint), y = value, fill = metric)) +
      ggplot2::geom_boxplot(position = ggplot2::position_dodge(width = 0.8), alpha = 0.7) +
      ggplot2::scale_fill_brewer(palette = "Set2") +
      ggplot2::labs(
        title = "Comparison of Overlap Metrics",
        subtitle = "Multiple measures of PBMC-Kidney clone sharing",
        x = "Months Post-Transplant",
        y = "Overlap Score",
        fill = "Metric"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, "overlap_metrics_comparison.pdf")
    save_plot(path, p_metrics, width = 11, height = 7)
    figures$metrics_comparison <- path
  }, error = function(e) log_warning(sprintf("Metrics comparison plot failed: %s", e$message)))

  # ===========================================================================
  # 7. SHARED CLONE COUNTS
  # ===========================================================================
  tryCatch({
    p_shared_counts <- ggplot2::ggplot(overlap_results,
                                        ggplot2::aes(x = factor(timepoint), y = n_shared)) +
      ggplot2::geom_violin(fill = "#27ae60", alpha = 0.5) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
      ggplot2::scale_y_log10() +
      ggplot2::labs(
        title = "Shared Clone Counts by Timepoint",
        subtitle = "Number of clones present in both PBMC and Kidney",
        x = "Months Post-Transplant",
        y = "Number of Shared Clones (log scale)"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "overlap_shared_clone_counts.pdf")
    save_plot(path, p_shared_counts, width = 9, height = 6)
    figures$shared_counts <- path
  }, error = function(e) log_warning(sprintf("Shared counts plot failed: %s", e$message)))

  # ===========================================================================
  # 8. PBMC vs KIDNEY SIZE RELATIONSHIP WITH OVERLAP
  # ===========================================================================
  tryCatch({
    # Compute shared axis limits for 1:1 correlation display
    all_sizes <- c(overlap_results$n_pbmc_nodes, overlap_results$n_kidney_nodes)
    all_sizes <- all_sizes[all_sizes > 0]
    axis_min <- min(all_sizes, na.rm = TRUE) * 0.8
    axis_max <- max(all_sizes, na.rm = TRUE) * 1.2

    # Prepare aesthetics based on available columns
    has_status <- "status_3mo" %in% names(overlap_results)
    has_timepoint <- "timepoint" %in% names(overlap_results)

    plot_data <- overlap_results
    if (has_timepoint) {
      plot_data$tp_label <- factor(paste0("T", plot_data$timepoint),
                                    levels = paste0("T", sort(unique(plot_data$timepoint))))
    }

    p_size_overlap <- ggplot2::ggplot(plot_data,
                                       ggplot2::aes(x = n_pbmc_nodes, y = n_kidney_nodes,
                                                    color = if (has_status) status_3mo else jaccard_similarity,
                                                    shape = if (has_timepoint) tp_label else NULL)) +
      ggplot2::geom_point(alpha = 0.75, size = 3.5) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::scale_x_log10(labels = scales::comma, limits = c(axis_min, axis_max)) +
      ggplot2::scale_y_log10(labels = scales::comma, limits = c(axis_min, axis_max)) +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = "Network Size vs Clone Overlap",
        subtitle = "1:1 line shows equal PBMC and Kidney network sizes",
        x = "PBMC Clonotypes (log scale)",
        y = "Kidney Clonotypes (log scale)"
      ) +
      theme_tcr()

    # Add color scale based on available data
    if (has_status) {
      p_size_overlap <- p_size_overlap +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS, name = "Status")
    } else {
      p_size_overlap <- p_size_overlap +
        ggplot2::scale_color_viridis_c(option = "C", name = "Jaccard\nSimilarity")
    }

    # Add shape scale for timepoints
    if (has_timepoint) {
      tp_shapes <- c("T0" = 16, "T3" = 17, "T6" = 15, "T12" = 18)
      avail_tps <- levels(plot_data$tp_label)
      p_size_overlap <- p_size_overlap +
        ggplot2::scale_shape_manual(values = tp_shapes[avail_tps], name = "Timepoint")
    }

    path <- file.path(output_dir, "overlap_size_relationship.pdf")
    save_plot(path, p_size_overlap, width = 9, height = 9)
    figures$size_overlap <- path
  }, error = function(e) log_warning(sprintf("Size overlap plot failed: %s", e$message)))

  log_message(sprintf("    Generated %d overlap visualizations", length(figures)))

  figures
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
      hla_mismatch = if ("hla_mismatch_num" %in% names(unified_df)) dplyr::first(hla_mismatch_num) else NA_integer_,
      .groups = "drop"
    )

  results$tables$patient_summary <- patient_summary
  write.csv(patient_summary, file.path(output_dir, "patient_tracking.csv"), row.names = FALSE)

  # Use config parameters for completeness check
  log_message(sprintf("    Patient tracking: %d patients, %d complete records",
                      nrow(patient_summary),
                      sum(patient_summary$n_timepoints >= min_timepoints_complete &
                          patient_summary$n_tissues >= min_tissues_complete)))

  # ===========================================================================
  # 6. Sequence-Level Summary Visualizations
  # ===========================================================================
  results$figures$sequence_level <- generate_sequence_level_visualizations(
    unified_df, output_dir, cfg
  )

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


# ==============================================================================
# SEQUENCE-LEVEL SUMMARY VISUALIZATIONS
# ==============================================================================

#' Generate sequence-level summary visualizations
#'
#' Creates individual visualizations summarizing sequence-level information
#' stratified by tissue, clinical outcome, timepoint, and other variables.
#' Each visualization includes appropriate statistical testing with BH correction.
#' These serve as high-yield introductory figures before network analyses.
#'
#' @param unified_df Unified metrics dataframe
#' @param output_dir Output directory for figures
#' @param cfg Configuration list
#' @return List with paths to generated figures
#' @export
generate_sequence_level_visualizations <- function(unified_df, output_dir, cfg = NULL) {

  log_message("  Generating sequence-level summary visualizations...")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list()

  # Get color palettes
  outcome_cols <- get_colors("outcome", cfg)
  tissue_cols <- get_colors("tissue", cfg)
  timepoint_cols <- get_colors("timepoint", cfg)

  # ===========================================================================
  # 1. SIZE BY OUTCOME (with stats)
  # ===========================================================================
  results$size_by_outcome <- generate_size_by_outcome_plot(
    unified_df, output_dir, outcome_cols, cfg
  )

  # ===========================================================================
  # 2. SIZE BY TISSUE (with stats)
  # ===========================================================================
  results$size_by_tissue <- generate_size_by_tissue_plot(
    unified_df, output_dir, tissue_cols, cfg
  )

  # ===========================================================================
  # 3. SIZE-DENSITY RELATIONSHIP
  # ===========================================================================
  results$size_density <- generate_size_density_plot(
    unified_df, output_dir, outcome_cols, cfg
  )

  # ===========================================================================
  # 4. SIZE BY TISSUE × OUTCOME (with stats)
  # ===========================================================================
  results$size_tissue_outcome <- generate_size_tissue_outcome_plot(
    unified_df, output_dir, outcome_cols, tissue_cols, cfg
  )

  # ===========================================================================
  # 5. KEY TOPOLOGY METRICS BY OUTCOME (individual plots with stats)
  # ===========================================================================
  topology_metrics <- c("modularity", "mean_degree", "degree_entropy", "giant_comp_frac")
  for (metric in topology_metrics) {
    results[[paste0("topology_", metric)]] <- generate_metric_by_outcome_plot(
      unified_df, output_dir, metric, outcome_cols, cfg
    )
  }

  # ===========================================================================
  # 6. KEY TOPOLOGY METRICS BY TISSUE (individual plots with stats)
  # ===========================================================================
  for (metric in topology_metrics) {
    results[[paste0("tissue_", metric)]] <- generate_metric_by_tissue_plot(
      unified_df, output_dir, metric, tissue_cols, cfg
    )
  }

  # ===========================================================================
  # 7. TEMPORAL TRAJECTORIES (individual metrics)
  # ===========================================================================
  results$trajectory_size <- generate_trajectory_plot(
    unified_df, output_dir, "n_nodes", "Network Size", outcome_cols, cfg
  )
  results$trajectory_modularity <- generate_trajectory_plot(
    unified_df, output_dir, "modularity", "Modularity", outcome_cols, cfg
  )

  # ===========================================================================
  # 8. INDIVIDUAL PATIENT TRAJECTORIES (spaghetti plot)
  # ===========================================================================
  results$spaghetti_pbmc <- generate_spaghetti_plot(
    unified_df, output_dir, "PBMC", outcome_cols, cfg
  )
  results$spaghetti_kidney <- generate_spaghetti_plot(
    unified_df, output_dir, "Kidney", outcome_cols, cfg
  )

  # ===========================================================================
  # 9. PBMC VS KIDNEY CORRELATION
  # ===========================================================================
  results$tissue_correlation <- generate_tissue_correlation_plot(
    unified_df, output_dir, cfg

  )

  # ===========================================================================
  # 10. TISSUE RATIO OVER TIME
  # ===========================================================================
  results$tissue_ratio <- generate_tissue_ratio_plot(
    unified_df, output_dir, outcome_cols, cfg
  )

  # ===========================================================================
  # 11. COHORT CHARACTERISTICS
  # ===========================================================================
  results$cohort_outcome_dist <- generate_outcome_distribution_plot(
    unified_df, output_dir, outcome_cols, cfg
  )
  results$cohort_completeness <- generate_completeness_plot(
    unified_df, output_dir, outcome_cols, cfg
  )
  results$cohort_induction <- generate_induction_plot(
    unified_df, output_dir, outcome_cols, cfg
  )
  results$cohort_hla <- generate_hla_distribution_plot(
    unified_df, output_dir, outcome_cols, cfg
  )

  # ===========================================================================
  # 12. SAMPLE DISTRIBUTION HEATMAP
  # ===========================================================================
  results$sample_heatmap <- generate_sample_distribution_heatmap(
    unified_df, output_dir, cfg
  )

  n_generated <- sum(!sapply(results, is.null))
  log_message(sprintf("    Generated %d sequence-level visualizations", n_generated))

  results
}


# ==============================================================================
# INDIVIDUAL VISUALIZATION FUNCTIONS WITH STATISTICAL TESTING
# ==============================================================================

#' Ensure status_3mo is properly ordered as factor
#' @param df Data frame containing status_3mo column
#' @param cfg Configuration (optional, for custom levels)
#' @return Data frame with ordered status_3mo factor
#' @keywords internal
ensure_status_order <- function(df, cfg = NULL) {
  status_levels <- cfg$factors$status_levels %||% c("Stable", "Borderline", "Reject")
  if ("status_3mo" %in% colnames(df)) {
    df$status_3mo <- factor(df$status_3mo, levels = status_levels)
  }
  df
}

#' Generate size by outcome plot with BH-corrected statistics
#' @keywords internal
generate_size_by_outcome_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    plot_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(n_nodes)) %>%
      ensure_status_order(cfg)

    # Get BH-corrected p-values
    pvals <- get_bh_corrected_pvalues(plot_df, "n_nodes", "status_3mo")

    # Calculate y positions for significance bars
    y_max <- max(plot_df$n_nodes, na.rm = TRUE)
    y_range <- diff(range(plot_df$n_nodes, na.rm = TRUE))

    # Build base plot
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = status_3mo, y = n_nodes, fill = status_3mo)) +
      ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
      ggplot2::stat_summary(fun = median, geom = "crossbar",
                            width = 0.3, color = "black", linewidth = 0.6) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::scale_y_log10(labels = scales::comma) +
      ggplot2::labs(
        title = "Network Size by Clinical Outcome",
        subtitle = sprintf("Kruskal-Wallis with BH-corrected pairwise comparisons (n=%d)", nrow(plot_df)),
        x = "Clinical Outcome",
        y = "Number of Clonotypes (log scale)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add significance annotations using ggsignif
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      comparisons <- list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
      annotations <- sapply(seq_len(nrow(pvals)), function(i) {
        sprintf("p=%.3f%s", pvals$p_adj[i], pvals$label[i])
      })

      for (i in seq_along(comparisons)) {
        y_pos <- log10(y_max) + (i * 0.15)
        p <- p + ggsignif::geom_signif(
          comparisons = list(comparisons[[i]]),
          annotations = annotations[i],
          y_position = y_pos,
          textsize = 3.5,
          tip_length = 0.02
        )
      }
    }

    path <- file.path(output_dir, "size_by_outcome.pdf")
    save_plot(path, p, width = 5, height = 7)
    log_message("    Generated: size_by_outcome.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Size by outcome plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate size by tissue plot with statistics
#' @keywords internal
generate_size_by_tissue_plot <- function(unified_df, output_dir, tissue_cols, cfg) {
  tryCatch({
    plot_df <- unified_df %>%
      dplyr::filter(!is.na(tissue), !is.na(n_nodes))

    # Wilcoxon test for 2-group comparison
    pbmc_vals <- plot_df$n_nodes[plot_df$tissue == "PBMC"]
    kidney_vals <- plot_df$n_nodes[plot_df$tissue == "Kidney"]
    test_result <- wilcox.test(pbmc_vals, kidney_vals, exact = FALSE)
    effect <- cohens_d(pbmc_vals, kidney_vals)

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = tissue, y = n_nodes, fill = tissue)) +
      ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
      ggplot2::stat_summary(fun = median, geom = "crossbar",
                            width = 0.3, color = "black", linewidth = 0.6) +
      ggplot2::scale_fill_manual(values = tissue_cols) +
      ggplot2::scale_y_log10(labels = scales::comma) +
      ggplot2::labs(
        title = "Network Size by Tissue Type",
        subtitle = sprintf("Wilcoxon p=%.3f, Cohen's d=%.2f (n=%d)",
                          test_result$p.value, effect, nrow(plot_df)),
        x = "Tissue",
        y = "Number of Clonotypes (log scale)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add significance annotation
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      y_max <- max(plot_df$n_nodes, na.rm = TRUE)
      sig_label <- ifelse(test_result$p.value < 0.001, "***",
                   ifelse(test_result$p.value < 0.01, "**",
                   ifelse(test_result$p.value < 0.05, "*", "ns")))

      p <- p + ggsignif::geom_signif(
        comparisons = list(c("PBMC", "Kidney")),
        annotations = sprintf("p=%.3f%s", test_result$p.value, sig_label),
        y_position = log10(y_max) + 0.15,
        textsize = 4,
        tip_length = 0.02
      )
    }

    path <- file.path(output_dir, "size_by_tissue.pdf")
    save_plot(path, p, width = 3.5, height = 7)
    log_message("    Generated: size_by_tissue.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Size by tissue plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate size-density relationship plot
#' @keywords internal
generate_size_density_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    plot_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(n_nodes), !is.na(density)) %>%
      ensure_status_order(cfg)

    # Calculate correlation
    cor_test <- cor.test(log10(plot_df$n_nodes), plot_df$density, method = "spearman")

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = n_nodes, y = density, color = status_3mo)) +
      ggplot2::geom_point(alpha = 0.6, size = 2.5) +
      ggplot2::geom_smooth(method = "loess", se = TRUE, alpha = 0.2, linewidth = 1) +
      ggplot2::scale_color_manual(values = outcome_cols) +
      ggplot2::scale_x_log10(labels = scales::comma) +
      ggplot2::annotate(
        "text", x = Inf, y = Inf,
        label = sprintf("Spearman rho=%.2f\np=%.2e", cor_test$estimate, cor_test$p.value),
        hjust = 1.1, vjust = 1.5, size = 4
      ) +
      ggplot2::labs(
        title = "Size-Density Relationship",
        subtitle = "Larger networks tend to be sparser",
        x = "Network Size (log scale)",
        y = "Edge Density",
        color = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, "size_density_relationship.pdf")
    save_plot(path, p, width = 9, height = 7)
    log_message("    Generated: size_density_relationship.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Size-density plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate size by tissue and outcome plot with stats
#' @keywords internal
generate_size_tissue_outcome_plot <- function(unified_df, output_dir, outcome_cols, tissue_cols, cfg) {
  tryCatch({
    plot_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(tissue), !is.na(n_nodes)) %>%
      ensure_status_order(cfg)

    # Run two-way test
    kruskal_result <- kruskal.test(n_nodes ~ interaction(tissue, status_3mo), data = plot_df)

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = status_3mo, y = n_nodes, fill = status_3mo)) +
      ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.2, alpha = 0.4, size = 1.2) +
      ggplot2::facet_wrap(~tissue) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::scale_y_log10(labels = scales::comma) +
      ggplot2::labs(
        title = "Network Size by Tissue and Clinical Outcome",
        subtitle = sprintf("Kruskal-Wallis (tissue × outcome interaction): p=%.3f", kruskal_result$p.value),
        x = "Clinical Outcome",
        y = "Number of Clonotypes (log scale)"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, "size_by_tissue_outcome.pdf")
    save_plot(path, p, width = 10, height = 6)
    log_message("    Generated: size_by_tissue_outcome.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Size tissue outcome plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate metric by outcome plot with BH-corrected statistics
#' @keywords internal
generate_metric_by_outcome_plot <- function(unified_df, output_dir, metric, outcome_cols, cfg) {
  tryCatch({
    if (!metric %in% colnames(unified_df)) {
      log_warning(sprintf("Metric '%s' not found in data", metric))
      return(NULL)
    }

    metric_labels <- c(
      modularity = "Modularity (Community Structure)",
      mean_degree = "Mean Degree (Connectivity)",
      degree_entropy = "Degree Entropy (Diversity)",
      giant_comp_frac = "Giant Component Fraction (Cohesion)",
      density = "Edge Density",
      n_communities = "Number of Communities",
      global_clust_coef = "Global Clustering Coefficient"
    )

    metric_title <- metric_labels[metric]
    if (is.na(metric_title)) metric_title <- gsub("_", " ", tools::toTitleCase(metric))

    plot_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(.data[[metric]])) %>%
      ensure_status_order(cfg)

    if (nrow(plot_df) < 10) {
      log_warning(sprintf("Insufficient data for %s by outcome", metric))
      return(NULL)
    }

    # Get BH-corrected p-values
    pvals <- get_bh_corrected_pvalues(plot_df, metric, "status_3mo")

    # Kruskal-Wallis overall test
    kw_test <- kruskal.test(reformulate("status_3mo", metric), data = plot_df)

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = status_3mo, y = .data[[metric]], fill = status_3mo)) +
      ggplot2::geom_violin(alpha = 0.6, trim = FALSE, scale = "width") +
      ggplot2::geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::labs(
        title = sprintf("%s by Clinical Outcome", metric_title),
        subtitle = sprintf("Kruskal-Wallis p=%.3f, n=%d | BH-corrected pairwise tests",
                          kw_test$p.value, nrow(plot_df)),
        x = "Clinical Outcome",
        y = metric_title
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add significance annotations
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      comparisons <- list(c("Stable", "Borderline"), c("Borderline", "Reject"), c("Stable", "Reject"))
      y_max <- max(plot_df[[metric]], na.rm = TRUE)
      y_range <- diff(range(plot_df[[metric]], na.rm = TRUE))

      for (i in seq_along(comparisons)) {
        # Find matching row in pvals
        match_idx <- which((pvals$group1 == comparisons[[i]][1] & pvals$group2 == comparisons[[i]][2]) |
                           (pvals$group1 == comparisons[[i]][2] & pvals$group2 == comparisons[[i]][1]))
        if (length(match_idx) > 0) {
          annotation <- sprintf("p=%.3f%s", pvals$p_adj[match_idx], pvals$label[match_idx])
          y_pos <- y_max + (i * 0.08 * y_range)

          p <- p + ggsignif::geom_signif(
            comparisons = list(comparisons[[i]]),
            annotations = annotation,
            y_position = y_pos,
            textsize = 3.2,
            tip_length = 0.02
          )
        }
      }
    }

    path <- file.path(output_dir, sprintf("%s_by_outcome.pdf", metric))
    save_plot(path, p, width = 8, height = 7)
    log_message(sprintf("    Generated: %s_by_outcome.pdf", metric))

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Metric by outcome plot failed for %s: %s", metric, e$message))
    return(NULL)
  })
}


#' Generate metric by tissue plot with statistics
#' @keywords internal
generate_metric_by_tissue_plot <- function(unified_df, output_dir, metric, tissue_cols, cfg) {
  tryCatch({
    if (!metric %in% colnames(unified_df)) return(NULL)

    metric_labels <- c(
      modularity = "Modularity",
      mean_degree = "Mean Degree",
      degree_entropy = "Degree Entropy",
      giant_comp_frac = "Giant Component Fraction",
      density = "Edge Density"
    )

    metric_title <- metric_labels[metric]
    if (is.na(metric_title)) metric_title <- gsub("_", " ", tools::toTitleCase(metric))

    plot_df <- unified_df %>%
      dplyr::filter(!is.na(tissue), !is.na(.data[[metric]]))

    if (nrow(plot_df) < 10) return(NULL)

    # Wilcoxon test
    pbmc_vals <- plot_df[[metric]][plot_df$tissue == "PBMC"]
    kidney_vals <- plot_df[[metric]][plot_df$tissue == "Kidney"]
    test_result <- wilcox.test(pbmc_vals, kidney_vals, exact = FALSE)
    effect <- cohens_d(pbmc_vals, kidney_vals)

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = tissue, y = .data[[metric]], fill = tissue)) +
      ggplot2::geom_violin(alpha = 0.6, trim = FALSE, scale = "width") +
      ggplot2::geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
      ggplot2::scale_fill_manual(values = tissue_cols) +
      ggplot2::labs(
        title = sprintf("%s by Tissue Type", metric_title),
        subtitle = sprintf("Wilcoxon p=%.3f, Cohen's d=%.2f (n=%d)",
                          test_result$p.value, effect, nrow(plot_df)),
        x = "Tissue",
        y = metric_title
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    # Add significance annotation
    if (requireNamespace("ggsignif", quietly = TRUE)) {
      y_max <- max(plot_df[[metric]], na.rm = TRUE)
      y_range <- diff(range(plot_df[[metric]], na.rm = TRUE))
      sig_label <- ifelse(test_result$p.value < 0.001, "***",
                   ifelse(test_result$p.value < 0.01, "**",
                   ifelse(test_result$p.value < 0.05, "*", "ns")))

      p <- p + ggsignif::geom_signif(
        comparisons = list(c("PBMC", "Kidney")),
        annotations = sprintf("p=%.3f%s", test_result$p.value, sig_label),
        y_position = y_max + (0.08 * y_range),
        textsize = 4,
        tip_length = 0.02
      )
    }

    path <- file.path(output_dir, sprintf("%s_by_tissue.pdf", metric))
    save_plot(path, p, width = 7, height = 7)
    log_message(sprintf("    Generated: %s_by_tissue.pdf", metric))

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Metric by tissue plot failed for %s: %s", metric, e$message))
    return(NULL)
  })
}


#' Generate temporal trajectory plot for a metric
#' @keywords internal
generate_trajectory_plot <- function(unified_df, output_dir, metric, metric_label, outcome_cols, cfg) {
  tryCatch({
    if (!metric %in% colnames(unified_df)) return(NULL)

    plot_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(timepoint), !is.na(.data[[metric]])) %>%
      ensure_status_order(cfg)

    if (nrow(plot_df) < 20) return(NULL)

    # Summarize by outcome and timepoint
    trajectory_data <- plot_df %>%
      dplyr::group_by(status_3mo, timepoint) %>%
      dplyr::summarise(
        mean_val = mean(.data[[metric]], na.rm = TRUE),
        se_val = sd(.data[[metric]], na.rm = TRUE) / sqrt(dplyr::n()),
        n = dplyr::n(),
        .groups = "drop"
      )

    # Test for time × outcome interaction using Kruskal-Wallis at each timepoint
    timepoints <- unique(plot_df$timepoint)
    pval_by_tp <- sapply(timepoints, function(tp) {
      tp_data <- plot_df %>% dplyr::filter(timepoint == tp)
      if (nrow(tp_data) < 10) return(NA)
      kruskal.test(reformulate("status_3mo", metric), data = tp_data)$p.value
    })
    names(pval_by_tp) <- timepoints

    # BH correction across timepoints
    pval_adj <- p.adjust(pval_by_tp, method = "BH")

    # Create annotation string
    sig_tps <- names(pval_adj)[pval_adj < 0.05 & !is.na(pval_adj)]
    if (length(sig_tps) > 0) {
      annot_text <- sprintf("Significant at months: %s (BH-corrected)", paste(sig_tps, collapse = ", "))
    } else {
      annot_text <- "No significant timepoint differences (BH-corrected)"
    }

    p <- ggplot2::ggplot(trajectory_data, ggplot2::aes(
      x = factor(timepoint), y = mean_val,
      color = status_3mo, group = status_3mo
    )) +
      ggplot2::geom_line(linewidth = 1.2) +
      ggplot2::geom_point(size = 3.5) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
        width = 0.15, linewidth = 0.8
      ) +
      ggplot2::scale_color_manual(values = outcome_cols) +
      ggplot2::labs(
        title = sprintf("%s Trajectories by Clinical Outcome", metric_label),
        subtitle = annot_text,
        x = "Months Post-Transplant",
        y = sprintf("Mean %s (± SE)", metric_label),
        color = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, sprintf("trajectory_%s.pdf", metric))
    save_plot(path, p, width = 9, height = 7)
    log_message(sprintf("    Generated: trajectory_%s.pdf", metric))

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Trajectory plot failed for %s: %s", metric, e$message))
    return(NULL)
  })
}


#' Generate individual patient trajectory (spaghetti) plot
#' @keywords internal
generate_spaghetti_plot <- function(unified_df, output_dir, tissue_type, outcome_cols, cfg) {
  tryCatch({
    plot_df <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(timepoint), tissue == tissue_type) %>%
      ensure_status_order(cfg)

    if (nrow(plot_df) < 20) return(NULL)

    # Count patients per outcome
    patient_counts <- plot_df %>%
      dplyr::distinct(sample_id, status_3mo) %>%
      dplyr::count(status_3mo)

    count_str <- paste(sprintf("%s: n=%d", patient_counts$status_3mo, patient_counts$n), collapse = ", ")

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(
      x = factor(timepoint), y = n_nodes,
      group = sample_id, color = status_3mo
    )) +
      ggplot2::geom_line(alpha = 0.35, linewidth = 0.6) +
      ggplot2::geom_point(alpha = 0.5, size = 1.5) +
      ggplot2::stat_summary(
        ggplot2::aes(group = status_3mo),
        fun = median, geom = "line", linewidth = 2.5
      ) +
      ggplot2::stat_summary(
        ggplot2::aes(group = status_3mo),
        fun = median, geom = "point", size = 4
      ) +
      ggplot2::scale_color_manual(values = outcome_cols) +
      ggplot2::scale_y_log10(labels = scales::comma) +
      ggplot2::labs(
        title = sprintf("Individual Patient Trajectories (%s)", tissue_type),
        subtitle = sprintf("Thin lines = individual patients, thick lines = median | %s", count_str),
        x = "Months Post-Transplant",
        y = "Number of Clonotypes (log scale)",
        color = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, sprintf("spaghetti_%s.pdf", tolower(tissue_type)))
    save_plot(path, p, width = 9, height = 7)
    log_message(sprintf("    Generated: spaghetti_%s.pdf", tolower(tissue_type)))

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Spaghetti plot failed for %s: %s", tissue_type, e$message))
    return(NULL)
  })
}


#' Generate sample distribution heatmap
#' @keywords internal
generate_sample_distribution_heatmap <- function(unified_df, output_dir, cfg) {
  tryCatch({
    heatmap_data <- unified_df %>%
      dplyr::filter(!is.na(status_3mo), !is.na(timepoint)) %>%
      ensure_status_order(cfg) %>%
      dplyr::group_by(status_3mo, timepoint) %>%
      dplyr::summarise(
        median_size = median(n_nodes, na.rm = TRUE),
        n = dplyr::n(),
        .groups = "drop"
      )

    p <- ggplot2::ggplot(heatmap_data, ggplot2::aes(
      x = factor(timepoint), y = status_3mo, fill = log10(median_size)
    )) +
      ggplot2::geom_tile(color = "white", linewidth = 0.8) +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("n=%d\nMedian: %.0f", n, median_size)),
        size = 3.5, color = "white", fontface = "bold"
      ) +
      ggplot2::scale_fill_viridis_c(option = "D", name = "log10(Median Size)") +
      ggplot2::labs(
        title = "Sample Distribution by Outcome and Timepoint",
        subtitle = "Cell values show sample count (n) and median network size",
        x = "Months Post-Transplant",
        y = "Clinical Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "right")

    path <- file.path(output_dir, "sample_distribution_heatmap.pdf")
    save_plot(path, p, width = 9, height = 6)
    log_message("    Generated: sample_distribution_heatmap.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Sample distribution heatmap failed: %s", e$message))
    return(NULL)
  })
}


#' Generate PBMC vs Kidney correlation plot
#' @keywords internal
generate_tissue_correlation_plot <- function(unified_df, output_dir, cfg) {
  tryCatch({
    wide_data <- unified_df %>%
      dplyr::filter(!is.na(tissue)) %>%
      dplyr::select(sample_id, timepoint, tissue, n_nodes, status_3mo) %>%
      tidyr::pivot_wider(
        names_from = tissue,
        values_from = n_nodes
      ) %>%
      dplyr::filter(!is.na(PBMC), !is.na(Kidney)) %>%
      ensure_status_order(cfg)

    if (nrow(wide_data) < 10) {
      log_warning("Insufficient paired tissue data for correlation")
      return(NULL)
    }

    # Correlation test
    cor_test <- cor.test(log10(wide_data$PBMC), log10(wide_data$Kidney), method = "pearson")

    # Get outcome colors
    outcome_cols <- get_colors("outcome", cfg)

    p <- ggplot2::ggplot(wide_data, ggplot2::aes(x = PBMC, y = Kidney)) +
      ggplot2::geom_point(ggplot2::aes(color = status_3mo), alpha = 0.7, size = 3) +
      ggplot2::geom_smooth(method = "lm", se = TRUE, color = "#2C3E50", fill = "gray80") +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::scale_x_log10(labels = scales::comma) +
      ggplot2::scale_y_log10(labels = scales::comma) +
      ggplot2::scale_color_manual(values = outcome_cols) +
      ggplot2::annotate(
        "text", x = Inf, y = -Inf,
        label = sprintf("Pearson r = %.2f\np = %.2e\nn = %d",
                       cor_test$estimate, cor_test$p.value, nrow(wide_data)),
        hjust = 1.1, vjust = -0.5, size = 4
      ) +
      ggplot2::labs(
        title = "PBMC vs Kidney Network Size Correlation",
        subtitle = "Dashed line shows y=x (equal sizes); solid line shows linear fit",
        x = "PBMC Clonotypes (log scale)",
        y = "Kidney Clonotypes (log scale)",
        color = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, "tissue_correlation.pdf")
    save_plot(path, p, width = 8, height = 7)
    log_message("    Generated: tissue_correlation.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Tissue correlation plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate tissue ratio over time plot
#' @keywords internal
generate_tissue_ratio_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    ratio_data <- unified_df %>%
      dplyr::filter(!is.na(tissue)) %>%
      dplyr::select(sample_id, timepoint, tissue, status_3mo, n_nodes) %>%
      tidyr::pivot_wider(
        names_from = tissue,
        values_from = n_nodes
      ) %>%
      dplyr::filter(!is.na(PBMC), !is.na(Kidney), !is.na(status_3mo)) %>%
      dplyr::mutate(ratio = log2(Kidney / PBMC)) %>%
      ensure_status_order(cfg)

    if (nrow(ratio_data) < 10) {
      log_warning("Insufficient paired tissue data for ratio plot")
      return(NULL)
    }

    # Test if ratio differs by outcome at each timepoint (BH-corrected)
    timepoints <- unique(ratio_data$timepoint)
    pvals <- sapply(timepoints, function(tp) {
      tp_data <- ratio_data %>% dplyr::filter(timepoint == tp)
      if (nrow(tp_data) < 6) return(NA)
      kruskal.test(ratio ~ status_3mo, data = tp_data)$p.value
    })
    names(pvals) <- timepoints
    pvals_adj <- p.adjust(pvals, method = "BH")

    # Build annotation
    sig_tps <- names(pvals_adj)[pvals_adj < 0.05 & !is.na(pvals_adj)]
    if (length(sig_tps) > 0) {
      annot <- sprintf("Significant outcome effect at months: %s (BH-corrected)",
                       paste(sig_tps, collapse = ", "))
    } else {
      annot <- "No significant outcome differences at any timepoint"
    }

    p <- ggplot2::ggplot(ratio_data, ggplot2::aes(
      x = factor(timepoint), y = ratio, fill = status_3mo
    )) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
      ggplot2::geom_boxplot(alpha = 0.7, position = ggplot2::position_dodge(width = 0.75)) +
      ggplot2::geom_point(
        position = ggplot2::position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
        alpha = 0.4, size = 1.5
      ) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::annotate(
        "text", x = -Inf, y = Inf,
        label = "Positive = Kidney > PBMC\nNegative = PBMC > Kidney",
        hjust = -0.05, vjust = 1.2, size = 3, color = "gray40"
      ) +
      ggplot2::labs(
        title = "Kidney/PBMC Size Ratio Over Time",
        subtitle = annot,
        x = "Months Post-Transplant",
        y = "log2(Kidney / PBMC)",
        fill = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, "tissue_ratio_temporal.pdf")
    save_plot(path, p, width = 10, height = 7)
    log_message("    Generated: tissue_ratio_temporal.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Tissue ratio plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate outcome distribution plot
#' @keywords internal
generate_outcome_distribution_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    outcome_counts <- unified_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      ensure_status_order(cfg) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      dplyr::count(status_3mo) %>%
      dplyr::mutate(
        pct = n / sum(n) * 100,
        label = sprintf("%s\nn=%d (%.0f%%)", status_3mo, n, pct)
      )

    total_n <- sum(outcome_counts$n)

    # Bar chart (more interpretable than pie)
    p <- ggplot2::ggplot(outcome_counts, ggplot2::aes(x = status_3mo, y = n, fill = status_3mo)) +
      ggplot2::geom_col(alpha = 0.85, width = 0.7) +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("n=%d\n(%.1f%%)", n, pct)),
        vjust = -0.3, size = 4.5, fontface = "bold"
      ) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
      ggplot2::labs(
        title = "Patient Distribution by Clinical Outcome",
        subtitle = sprintf("Total patients: n=%d", total_n),
        x = "Clinical Outcome at 3 Months",
        y = "Number of Patients"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    path <- file.path(output_dir, "cohort_outcome_distribution.pdf")
    save_plot(path, p, width = 8, height = 6)
    log_message("    Generated: cohort_outcome_distribution.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Outcome distribution plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate sample completeness plot
#' @keywords internal
generate_completeness_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    completeness_data <- unified_df %>%
      dplyr::group_by(sample_id) %>%
      dplyr::summarise(
        n_timepoints = dplyr::n_distinct(timepoint),
        n_tissues = dplyr::n_distinct(tissue),
        status_3mo = dplyr::first(status_3mo),
        .groups = "drop"
      ) %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      ensure_status_order(cfg)

    # Chi-squared test for association between completeness and outcome
    chi_test <- tryCatch({
      tbl <- table(completeness_data$n_timepoints, completeness_data$status_3mo)
      chisq.test(tbl, simulate.p.value = TRUE, B = 2000)
    }, error = function(e) NULL)

    chi_text <- if (!is.null(chi_test)) {
      sprintf("Chi-squared p=%.3f (simulated)", chi_test$p.value)
    } else {
      ""
    }

    p <- ggplot2::ggplot(completeness_data, ggplot2::aes(x = factor(n_timepoints), fill = status_3mo)) +
      ggplot2::geom_bar(position = "stack", alpha = 0.85) +
      ggplot2::geom_text(
        stat = "count",
        ggplot2::aes(label = ggplot2::after_stat(count)),
        position = ggplot2::position_stack(vjust = 0.5),
        size = 3.5, color = "white", fontface = "bold"
      ) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::labs(
        title = "Sample Completeness by Outcome",
        subtitle = sprintf("Number of timepoints sampled per patient | %s", chi_text),
        x = "Number of Timepoints",
        y = "Number of Patients",
        fill = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    path <- file.path(output_dir, "cohort_completeness.pdf")
    save_plot(path, p, width = 8, height = 6)
    log_message("    Generated: cohort_completeness.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Completeness plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate induction therapy distribution plot
#' @keywords internal
generate_induction_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    if (!"induction" %in% colnames(unified_df)) {
      log_message("    Skipping induction plot: column not found")
      return(NULL)
    }

    induction_data <- unified_df %>%
      dplyr::filter(!is.na(induction), !is.na(status_3mo)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      ensure_status_order(cfg)

    if (nrow(induction_data) < 10) return(NULL)

    # Fisher's exact or chi-squared test
    tbl <- table(induction_data$induction, induction_data$status_3mo)
    stat_test <- tryCatch({
      if (min(dim(tbl)) >= 2) {
        fisher.test(tbl, simulate.p.value = TRUE, B = 2000)
      } else {
        NULL
      }
    }, error = function(e) NULL)

    stat_text <- if (!is.null(stat_test)) {
      sprintf("Fisher's exact p=%.3f (simulated)", stat_test$p.value)
    } else {
      ""
    }

    induction_counts <- induction_data %>%
      dplyr::count(induction, status_3mo)

    p <- ggplot2::ggplot(induction_counts, ggplot2::aes(x = induction, y = n, fill = status_3mo)) +
      ggplot2::geom_col(position = "dodge", alpha = 0.85) +
      ggplot2::geom_text(
        ggplot2::aes(label = n),
        position = ggplot2::position_dodge(width = 0.9),
        vjust = -0.3, size = 3.5
      ) +
      ggplot2::scale_fill_manual(values = outcome_cols) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
      ggplot2::labs(
        title = "Induction Therapy Distribution by Outcome",
        subtitle = stat_text,
        x = "Induction Type",
        y = "Number of Patients",
        fill = "Outcome"
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        legend.position = "bottom"
      )

    path <- file.path(output_dir, "cohort_induction.pdf")
    save_plot(path, p, width = 9, height = 6)
    log_message("    Generated: cohort_induction.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("Induction plot failed: %s", e$message))
    return(NULL)
  })
}


#' Generate HLA mismatch distribution plot
#' @keywords internal
generate_hla_distribution_plot <- function(unified_df, output_dir, outcome_cols, cfg) {
  tryCatch({
    if (!any(c("hla_mismatch_num", "hla_mismatch_cat") %in% colnames(unified_df))) {
      log_message("    Skipping HLA plot: columns not found")
      return(NULL)
    }

    hla_data <- unified_df %>%
      dplyr::filter(!is.na(status_3mo)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE) %>%
      ensure_status_order(cfg)

    # Use categorical if available, otherwise numeric
    if ("hla_mismatch_cat" %in% colnames(hla_data)) {
      hla_data <- hla_data %>%
        dplyr::filter(!is.na(hla_mismatch_cat))

      if (nrow(hla_data) < 10) return(NULL)

      # Kruskal-Wallis test (treating categories as ordinal)
      hla_data$hla_numeric <- as.numeric(factor(hla_data$hla_mismatch_cat))
      kw_test <- kruskal.test(hla_numeric ~ status_3mo, data = hla_data)

      hla_counts <- hla_data %>%
        dplyr::count(hla_mismatch_cat, status_3mo)

      p <- ggplot2::ggplot(hla_counts, ggplot2::aes(x = hla_mismatch_cat, y = n, fill = status_3mo)) +
        ggplot2::geom_col(position = "dodge", alpha = 0.85) +
        ggplot2::geom_text(
          ggplot2::aes(label = n),
          position = ggplot2::position_dodge(width = 0.9),
          vjust = -0.3, size = 3.5
        ) +
        ggplot2::scale_fill_manual(values = outcome_cols) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
        ggplot2::labs(
          title = "HLA Mismatch Distribution by Outcome",
          subtitle = sprintf("Kruskal-Wallis p=%.3f", kw_test$p.value),
          x = "HLA Mismatch Category",
          y = "Number of Patients",
          fill = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

    } else {
      hla_data <- hla_data %>%
        dplyr::filter(!is.na(hla_mismatch_num))

      if (nrow(hla_data) < 10) return(NULL)

      kw_test <- kruskal.test(hla_mismatch_num ~ status_3mo, data = hla_data)

      p <- ggplot2::ggplot(hla_data, ggplot2::aes(x = factor(hla_mismatch_num), fill = status_3mo)) +
        ggplot2::geom_bar(position = "stack", alpha = 0.85) +
        ggplot2::scale_fill_manual(values = outcome_cols) +
        ggplot2::labs(
          title = "HLA Mismatch Distribution by Outcome",
          subtitle = sprintf("Kruskal-Wallis p=%.3f", kw_test$p.value),
          x = "Number of HLA Mismatches",
          y = "Number of Patients",
          fill = "Outcome"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")
    }

    path <- file.path(output_dir, "cohort_hla_mismatch.pdf")
    save_plot(path, p, width = 9, height = 6)
    log_message("    Generated: cohort_hla_mismatch.pdf")

    return(path)

  }, error = function(e) {
    log_warning(sprintf("HLA distribution plot failed: %s", e$message))
    return(NULL)
  })
}
