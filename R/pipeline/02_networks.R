# ==============================================================================
# PIPELINE STEP 02: NETWORK CONSTRUCTION
# ==============================================================================
#
# This module handles:
# - Building patient-timepoint-tissue stratified TCR networks
# - Extracting and storing DRTC (Donor-Reactive T Cell) clone labels
# - Annotating networks with DRTC status
#
# Depends on: R/core/utils.R, immApex package
# Inputs: Processed repertoires, metadata
# Outputs: Network objects (.rds files in Networks/)
#
# ==============================================================================

# ==============================================================================
# MAIN NETWORK BUILDING FUNCTION
# ==============================================================================

#' Build stratified TCR networks for all patient-timepoint-tissue combinations
#'
#' Creates sequence similarity networks using edit distance with V-gene filtering.
#' Networks are stratified by patient, timepoint, and tissue type.
#' Supports parallel processing via future package.
#'
#' @param cfg Configuration list from load_config()
#' @param import_results Results from run_import()
#' @param force Rebuild networks even if they exist
#' @param parallel Use parallel processing (requires future plan to be set)
#' @return List with drtc_clones (for downstream use)
#' @export
run_networks <- function(cfg, import_results, force = FALSE, parallel = FALSE) {
  log_message("STEP 02: NETWORK CONSTRUCTION")
  log_message("═══════════════════════════════════════════════════════")

  meta <- import_results$metadata$meta
  drtc_meta <- import_results$metadata$drtc_meta
  repertoire_list <- import_results$repertoire_list

  # Create output directories
  network_dir <- file.path(cfg$paths$processed_dir, "Networks")
  drtc_dir <- file.path(cfg$paths$processed_dir, "DRTC")
  dir.create(network_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(drtc_dir, recursive = TRUE, showWarnings = FALSE)

  # Step 1: Extract DRTC clone lists
  log_message("[1/3] Extracting DRTC clone lists...")
  drtc_clones <- extract_drtc_clones(drtc_meta, repertoire_list, drtc_dir)
  log_message(sprintf("  Extracted DRTC clones for %d patients", length(drtc_clones)))

  # Step 2: Extract viral-specific clone lists (EBV/CMV via VDJdb)
  log_message("[2/3] Extracting viral-specific clone lists...")
  viral_dir <- file.path(cfg$paths$processed_dir, "Viral")
  dir.create(viral_dir, recursive = TRUE, showWarnings = FALSE)
  vdjdb_ref <- import_results$vdjdb_ref
  viral_clones <- if (!is.null(vdjdb_ref) && nrow(vdjdb_ref) > 0) {
    extract_viral_clones(vdjdb_ref, repertoire_list, viral_dir)
  } else {
    log_message("  VDJdb reference not available - skipping viral extraction")
    list()
  }
  log_message(sprintf("  Extracted viral clones for %d samples", length(viral_clones)))

  # Step 3: Build networks for each combination
  log_message("[3/3] Building stratified networks...")

  patient_ids <- unique(meta$sample_id)
  timepoints <- cfg$filters$time_keep
  tissues <- c("PBMC", "Kidney")

  # Create job list for all combinations
  jobs <- expand.grid(
    patient = patient_ids,
    timepoint = timepoints,
    tissue = tissues,
    stringsAsFactors = FALSE
  )

  # Filter to jobs that need processing
  jobs$network_file <- file.path(
    network_dir,
    sprintf("%s_tp%02d_%s_Network.rds", jobs$patient, jobs$timepoint, jobs$tissue)
  )
  jobs$exists <- file.exists(jobs$network_file)

  if (!force) {
    jobs_to_run <- jobs[!jobs$exists, ]
    n_skipped <- sum(jobs$exists)
  } else {
    jobs_to_run <- jobs
    n_skipped <- 0
  }

  log_message(sprintf("  %d networks to build, %d already exist", nrow(jobs_to_run), n_skipped))

  if (nrow(jobs_to_run) == 0) {
    log_message("Network building complete: 0 built, all cached")
    return(list(drtc_clones = drtc_clones, viral_clones = viral_clones))
  }

  # Build networks (parallel or sequential)
  if (parallel && requireNamespace("future.apply", quietly = TRUE)) {
    log_message("  Using parallel processing...")

    results <- future.apply::future_lapply(
      seq_len(nrow(jobs_to_run)),
      function(i) {
        job <- jobs_to_run[i, ]
        patient_meta <- meta[meta$sample_id == job$patient, ]
        subset_meta <- patient_meta[
          patient_meta$timepoint == job$timepoint &
          patient_meta$tissue == job$tissue, ]

        if (nrow(subset_meta) == 0) return(NULL)

        network <- build_single_network(
          cfg = cfg,
          subset_meta = subset_meta,
          repertoire_list = repertoire_list,
          drtc_clones = drtc_clones,
          viral_clones = viral_clones,
          patient = job$patient
        )

        if (!is.null(network)) {
          saveRDS(network, job$network_file)
          return(TRUE)
        }
        return(FALSE)
      },
      future.seed = TRUE
    )

    n_built <- sum(unlist(results), na.rm = TRUE)

  } else {
    # Sequential processing
    n_built <- 0

    for (i in seq_len(nrow(jobs_to_run))) {
      job <- jobs_to_run[i, ]

      if (i %% 10 == 0 || i == nrow(jobs_to_run)) {
        log_progress(i, nrow(jobs_to_run),
                     sprintf("%s_tp%02d_%s", job$patient, job$timepoint, job$tissue))
      }

      patient_meta <- meta %>% filter(sample_id == job$patient)
      subset_meta <- patient_meta %>%
        filter(timepoint == job$timepoint, tissue == job$tissue)

      if (nrow(subset_meta) == 0) next

      network <- build_single_network(
        cfg = cfg,
        subset_meta = subset_meta,
        repertoire_list = repertoire_list,
        drtc_clones = drtc_clones,
        viral_clones = viral_clones,
        patient = job$patient
      )

      if (!is.null(network)) {
        saveRDS(network, job$network_file)
        n_built <- n_built + 1
      }
    }
  }

  log_message(sprintf("Network building complete: %d built, %d skipped (already exist)",
                      n_built, n_skipped))

  list(drtc_clones = drtc_clones, viral_clones = viral_clones)
}

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Extract DRTC clone lists from DRTC samples
#' @param drtc_meta DRTC sample metadata
#' @param repertoire_list All repertoires
#' @param drtc_dir Output directory for DRTC files
#' @return Named list of DRTC clones by patient and type
extract_drtc_clones <- function(drtc_meta, repertoire_list, drtc_dir) {
  drtc_clones <- list()

  if (is.null(drtc_meta) || nrow(drtc_meta) == 0) {
    return(drtc_clones)
  }

  # Ensure cell_subset column exists
  if (!"cell_subset" %in% names(drtc_meta)) {
    drtc_meta$cell_subset <- NA_character_
  }

  for (i in seq_len(nrow(drtc_meta))) {
    drtc_file <- drtc_meta$file_name[i]
    drtc_sample <- drtc_meta$sample_id[i]
    drtc_type <- drtc_meta$cell_subset[i]

    if (is.na(drtc_type)) {
      # Infer from filename
      drtc_type <- case_when(
        grepl("CD8|cd8", drtc_file) ~ "CD8",
        grepl("CD4|cd4", drtc_file) ~ "CD4",
        TRUE ~ "Unknown"
      )
    }

    if (drtc_file %in% names(repertoire_list)) {
      drtc_rep <- repertoire_list[[drtc_file]]

      # Store both V gene and amino acid for precise matching
      if (!drtc_sample %in% names(drtc_clones)) {
        drtc_clones[[drtc_sample]] <- list()
      }

      drtc_clones[[drtc_sample]][[drtc_type]] <- drtc_rep %>%
        select(any_of(c("v", "amino_acid"))) %>%
        distinct() %>%
        arrange(v, amino_acid)

      # Save DRTC clone list
      saveRDS(
        drtc_rep,
        file.path(drtc_dir, paste0(drtc_sample, "_", drtc_type, ".rds"))
      )
    }
  }

  drtc_clones
}

#' Extract viral-specific clone lists from VDJdb for all repertoires
#'
#' Matches repertoire clones against VDJdb reference using V-gene + CDR3
#' composite key (same strategy as DRTC clone extraction).
#'
#' @param vdjdb_ref VDJdb reference tibble from load_vdjdb_reference()
#' @param repertoire_list Named list of all processed repertoires
#' @param viral_dir Output directory for saving per-sample viral clone RDS files
#' @return Named list of viral clones keyed by repertoire file name.
#'   Each entry is list(EBV = tibble(v, amino_acid), CMV = tibble(v, amino_acid))
extract_viral_clones <- function(vdjdb_ref, repertoire_list, viral_dir) {
  viral_clones <- list()

  if (is.null(vdjdb_ref) || nrow(vdjdb_ref) == 0) {
    return(viral_clones)
  }

  # Pre-compute VDJdb lookup keys by antigen type
  ebv_entries <- vdjdb_ref %>% dplyr::filter(antigen_type == "EBV")
  cmv_entries <- vdjdb_ref %>% dplyr::filter(antigen_type == "CMV")

  ebv_keys <- paste(ebv_entries$v_std, ebv_entries$cdr3_beta, sep = ":")
  cmv_keys <- paste(cmv_entries$v_std, cmv_entries$cdr3_beta, sep = ":")

  # Process each repertoire file
  for (file_name in names(repertoire_list)) {
    rep_data <- repertoire_list[[file_name]]

    if (is.null(rep_data) || nrow(rep_data) == 0) next
    if (!all(c("v", "amino_acid") %in% names(rep_data))) next

    # Create composite lookup key: v:amino_acid
    rep_keys <- paste(rep_data$v, rep_data$amino_acid, sep = ":")

    # Match against EBV and CMV separately
    ebv_hits <- rep_keys %in% ebv_keys
    cmv_hits <- rep_keys %in% cmv_keys

    ebv_clones_df <- rep_data[ebv_hits, ] %>%
      dplyr::select(dplyr::any_of(c("v", "amino_acid"))) %>%
      dplyr::distinct()

    cmv_clones_df <- rep_data[cmv_hits, ] %>%
      dplyr::select(dplyr::any_of(c("v", "amino_acid"))) %>%
      dplyr::distinct()

    if (nrow(ebv_clones_df) > 0 || nrow(cmv_clones_df) > 0) {
      # Extract patient ID from file name (e.g., "01R-PBMC-00PreTx_TCRB.tsv" -> "01R")
      patient_id <- stringr::str_extract(file_name, "^[^-]+")

      if (!patient_id %in% names(viral_clones)) {
        viral_clones[[patient_id]] <- list()
      }

      # Accumulate across files for same patient (merge EBV/CMV)
      if (nrow(ebv_clones_df) > 0) {
        viral_clones[[patient_id]]$EBV <- dplyr::bind_rows(
          viral_clones[[patient_id]]$EBV, ebv_clones_df
        ) %>% dplyr::distinct()
      }
      if (nrow(cmv_clones_df) > 0) {
        viral_clones[[patient_id]]$CMV <- dplyr::bind_rows(
          viral_clones[[patient_id]]$CMV, cmv_clones_df
        ) %>% dplyr::distinct()
      }

      # Save per-file viral clones
      saveRDS(
        list(EBV = ebv_clones_df, CMV = cmv_clones_df),
        file.path(viral_dir, paste0(file_name, "_viral.rds"))
      )
    }
  }

  # Log summary
  n_patients_ebv <- sum(sapply(viral_clones, function(x) !is.null(x$EBV) && nrow(x$EBV) > 0))
  n_patients_cmv <- sum(sapply(viral_clones, function(x) !is.null(x$CMV) && nrow(x$CMV) > 0))
  log_message(sprintf("  VDJdb matches: %d patients with EBV TCRs, %d with CMV TCRs",
                      n_patients_ebv, n_patients_cmv))

  viral_clones
}


#' Build a single network for one patient-timepoint-tissue combination
#' @param cfg Configuration
#' @param subset_meta Metadata for this combination
#' @param repertoire_list All repertoires
#' @param drtc_clones DRTC clone lists
#' @param viral_clones Viral clone lists from VDJdb
#' @param patient Patient ID
#' @return Network object or NULL
build_single_network <- function(cfg, subset_meta, repertoire_list, drtc_clones, viral_clones = list(), patient) {

  # Gather repertoires for this combination
  file_names <- subset_meta$file_name
  subset_reps <- repertoire_list[intersect(file_names, names(repertoire_list))]

  if (length(subset_reps) == 0) {
    return(NULL)
  }

  # Combine repertoires
  combined_rep <- bind_rows(subset_reps, .id = "source_file") %>%
    distinct(amino_acid, v, .keep_all = TRUE)

  if (nrow(combined_rep) < cfg$network$min_network_nodes) {
    return(NULL)
  }

  # Build network using immApex
  tryCatch({
    network_edges <- immApex::buildNetwork(
      input.data = combined_rep,
      seq_col = "amino_acid",
      v_col = "v",
      filter.v = cfg$network$filter_v_gene,
      normalize = cfg$network$distance_normalization,
      ids = combined_rep$amino_acid,
      # Distance threshold (default 0.3) reflects domain intuition for TCRbeta
      # CDR3 similarity; not formally validated but consistent with published
      # approaches for TCR network construction (e.g., Dash et al. 2017)
      threshold = cfg$network$distance_threshold
    )

    if (is.null(network_edges) || nrow(network_edges) == 0) {
      return(NULL)
    }

    # Create node metadata
    node_meta <- combined_rep %>%
      distinct(amino_acid, v)

    # Package network with DRTC labels
    drtc_labels <- NULL
    if (patient %in% names(drtc_clones)) {
      drtc_labels <- list()
      if ("CD8" %in% names(drtc_clones[[patient]])) {
        drtc_labels$CD8_DRTC <- drtc_clones[[patient]]$CD8
      }
      if ("CD4" %in% names(drtc_clones[[patient]])) {
        drtc_labels$CD4_DRTC <- drtc_clones[[patient]]$CD4
      }
    }

    # Package viral labels (parallel to DRTC labels)
    viral_labels <- NULL
    if (patient %in% names(viral_clones)) {
      viral_labels <- list()
      if (!is.null(viral_clones[[patient]]$EBV) && nrow(viral_clones[[patient]]$EBV) > 0) {
        viral_labels$EBV_viral <- viral_clones[[patient]]$EBV
      }
      if (!is.null(viral_clones[[patient]]$CMV) && nrow(viral_clones[[patient]]$CMV) > 0) {
        viral_labels$CMV_viral <- viral_clones[[patient]]$CMV
      }
    }

    # Pre-compute edge keys for faster temporal comparison
    edge_keys <- paste(
      pmin(network_edges$from, network_edges$to),
      pmax(network_edges$from, network_edges$to),
      sep = "-"
    )

    list(
      edges = network_edges,
      edge_keys = edge_keys,
      node_meta = node_meta,
      drtc_labels = drtc_labels,
      viral_labels = viral_labels,
      metadata = subset_meta
    )

  }, error = function(e) {
    log_warning(sprintf("Network building failed for %s: %s", patient, e$message))
    NULL
  })
}

#' Get network file path for a specific combination
#' @param cfg Configuration
#' @param patient Patient ID
#' @param timepoint Timepoint
#' @param tissue Tissue type
#' @return File path
get_network_path <- function(cfg, patient, timepoint, tissue) {
  file.path(
    cfg$paths$processed_dir, "Networks",
    sprintf("%s_tp%02d_%s_Network.rds", patient, timepoint, tissue)
  )
}

#' Load a network from disk
#' @param cfg Configuration
#' @param patient Patient ID
#' @param timepoint Timepoint
#' @param tissue Tissue type
#' @return Network object or NULL
load_network <- function(cfg, patient, timepoint, tissue) {
  path <- get_network_path(cfg, patient, timepoint, tissue)
  if (file.exists(path)) {
    readRDS(path)
  } else {
    NULL
  }
}

#' List all available networks
#' @param cfg Configuration
#' @return Tibble with network info
list_networks <- function(cfg) {
  network_dir <- file.path(cfg$paths$processed_dir, "Networks")

  if (!dir.exists(network_dir)) {
    return(tibble(
      file_name = character(),
      patient = character(),
      timepoint = numeric(),
      tissue = character()
    ))
  }

  files <- list.files(network_dir, pattern = "\\.rds$")

  tibble(file_name = files) %>%
    mutate(
      parsed = str_match(file_name, "(.+)_tp(\\d+)_(\\w+)_Network\\.rds"),
      patient = parsed[, 2],
      timepoint = as.numeric(parsed[, 3]),
      tissue = parsed[, 4]
    ) %>%
    select(-parsed)
}
