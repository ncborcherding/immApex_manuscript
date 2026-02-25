# ==============================================================================
# PIPELINE STEP 01: DATA IMPORT AND PREPROCESSING
# ==============================================================================
#
# This module handles:
# - Reading raw TCR repertoire files (.tsv.gz)
# - Parsing sample metadata from filenames and supplementary files
# - Loading HLA typing data
# - Initial quality control
#
# Depends on: R/core/utils.R
# Inputs: Raw TCR files, metadata Excel file
# Outputs: Processed repertoires list, metadata objects
#
# ==============================================================================

# ==============================================================================
# MAIN IMPORT FUNCTION
# ==============================================================================

#' Run unified data import and preprocessing
#'
#' Discovers and processes all TCR repertoire files, extracts metadata,
#' and loads HLA information.
#'
#' @param cfg Configuration list from load_config()
#' @param force Rerun even if processed files exist
#' @return List with:
#'   - meta: Sample metadata tibble
#'   - drtc_meta: DRTC sample metadata
#'   - repertoire_list: Named list of processed repertoires
#' @export
run_import <- function(cfg, force = FALSE) {
  log_message("STEP 01: DATA IMPORT AND PREPROCESSING")
  log_message("═══════════════════════════════════════════════════════")

  # Output paths
  processed_dir <- file.path(cfg$paths$processed_dir, "Processed")
  dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

  metadata_file <- file.path(processed_dir, "metadata_objects.rds")
  repertoire_index_file <- file.path(processed_dir, "repertoire_index.rds")

  # Check for existing processed data
  if (!force && file.exists(metadata_file) && file.exists(repertoire_index_file)) {
    log_message("Loading existing processed data...")
    metadata_obj <- readRDS(metadata_file)
    rep_index <- readRDS(repertoire_index_file)

    # Load repertoires from index
    repertoire_list <- load_repertoires_from_index(rep_index, processed_dir)

    log_message(sprintf("Loaded %d repertoires from cache", length(repertoire_list)))
    return(list(
      metadata = metadata_obj,
      repertoire_list = repertoire_list
    ))
  }

  # Step 1: Discover files
  log_message("[1/5] Discovering repertoire files...")
  all_files <- discover_repertoire_files(cfg)
  log_message(sprintf("Found %d repertoire files", length(all_files)))

  # Step 2: Process metadata
  log_message("[2/5] Processing metadata...")
  metadata_obj <- process_metadata(cfg, all_files)

  # Step 3: Process repertoire files
  log_message("[3/5] Processing repertoire files...")
  repertoire_list <- process_repertoire_files(cfg, all_files, processed_dir)

  # Step 4: Save processed data
  log_message("[4/5] Saving processed data...")
  saveRDS(metadata_obj, metadata_file)

  # Save index for lazy loading
  rep_index <- create_repertoire_index(names(repertoire_list), processed_dir)
  saveRDS(rep_index, repertoire_index_file)

  # Step 5: Load VDJdb reference for viral TCR annotation (if configured)
  vdjdb_ref <- NULL
  viral_enabled <- !is.null(cfg$viral) && isTRUE(cfg$viral$enabled)
  if (viral_enabled) {
    log_message("[5/5] Loading VDJdb viral reference database...")
    vdjdb_path <- cfg$viral$vdjdb_path %||% "data/VDJdb/vdjdb.txt"
    min_score <- cfg$viral$vdjdb_min_score %||% 1
    antigens <- cfg$viral$antigens %||% c("EBV", "CMV", "HCMV")
    vdjdb_ref <- load_vdjdb_reference(
      vdjdb_path = vdjdb_path,
      min_score = min_score,
      antigens = antigens
    )
  } else {
    log_message("  VDJdb viral annotation: disabled (set viral.enabled: TRUE in config)")
  }

  # Print summary
  log_message("═══════════════════════════════════════════════════════")
  log_message("IMPORT SUMMARY")
  log_message(sprintf("  Total files processed: %d", length(repertoire_list)))
  log_message(sprintf("  Unique patients: %d", length(unique(metadata_obj$meta$sample_id))))
  log_message(sprintf("  Timepoints: %s", paste(sort(unique(metadata_obj$meta$timepoint)), collapse = ", ")))
  log_message(sprintf("  Tissues: %s", paste(unique(metadata_obj$meta$tissue), collapse = ", ")))
  if (!is.null(vdjdb_ref)) {
    log_message(sprintf("  VDJdb reference: %d entries loaded", nrow(vdjdb_ref)))
  }
  log_message("═══════════════════════════════════════════════════════")

  list(
    metadata = metadata_obj,
    repertoire_list = repertoire_list,
    vdjdb_ref = vdjdb_ref
  )
}

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Discover all repertoire files matching criteria
#' @param cfg Configuration
#' @return Character vector of file paths
discover_repertoire_files <- function(cfg) {
  data_dir <- cfg$paths$data_dir
  exclude_patterns <- cfg$filters$exclude_patterns

  all_files <- list.files(data_dir, pattern = "\\.tsv\\.gz$",
                          full.names = TRUE, recursive = TRUE)

  # Apply exclusion filters
  for (pattern in exclude_patterns) {
    all_files <- all_files[!grepl(pattern, all_files, ignore.case = TRUE)]
  }

  all_files
}

#' Process metadata from files and supplementary sources
#' @param cfg Configuration
#' @param all_files Vector of file paths
#' @return List with meta and drtc_meta tibbles
process_metadata <- function(cfg, all_files) {
  # Parse metadata from filenames
  file_meta <- parse_filename_metadata(cfg, all_files)

  # Load HLA data if available
  hla_data <- NULL
  if (!is.null(cfg$paths$supplemental_xlsx) && file.exists(cfg$paths$supplemental_xlsx)) {
    hla_data <- load_hla_data(cfg$paths$supplemental_xlsx)
  }
  # Rename first column to sample_id (safe: checks hla_data is non-NULL)
  if (!is.null(hla_data) && ncol(hla_data) > 0) {
    first_col <- names(hla_data)[1]
    hla_data <- dplyr::rename(hla_data, sample_id = dplyr::all_of(first_col))
  }

  # Merge metadata
  meta <- file_meta
  if (!is.null(hla_data)) {
    meta <- merge_hla_data(meta, hla_data)
  }
  

  # Separate DRTC samples
  drtc_meta <- meta %>%
    filter(grepl("DRTC|drtc", file_name, ignore.case = TRUE))

  # Main samples (non-DRTC)
  main_meta <- meta %>%
    filter(!grepl("DRTC|drtc", file_name, ignore.case = TRUE))

  # Apply timepoint filter
  if (!is.null(cfg$filters$time_keep)) {
    main_meta <- main_meta %>%
      filter(timepoint %in% cfg$filters$time_keep)
  }

  list(
    meta = main_meta,
    drtc_meta = drtc_meta,
    hla_data = hla_data
  )
}

#' Parse metadata from filename patterns
#' @param file_paths Vector of file paths
#' @return Tibble with parsed metadata
parse_filename_metadata <- function(cfg,file_paths) {
  
  manuscript_meta <- read.delim(cfg$paths$sample_overview)
  
  if("sample_tags" %in% colnames(manuscript_meta)) {
    tags <- str_split(manuscript_meta$sample_tags, "\\|", simplify = TRUE)[, 2:5]
    tags <- as.data.frame(apply(tags, 2, function(x) {
      str_split(x, ":", simplify = TRUE)[, 2]
    }))
    colnames(tags) <- c("timePoint", "tissue", "status", "induction")
    tags$file_name <- paste0(manuscript_meta$sample_name, ".tsv.gz")
  }
  

  tags <- tags %>%
    mutate(
      sample_id = str_extract(file_name, "^[A-Z0-9]+"),
      timePoint = if_else(timePoint %in% c("CD4", "CD8"), "PreTx", timePoint),
      time_numeric = case_when(
        str_detect(timePoint, "PreTx|Baseline") ~ 0,
        str_detect(timePoint, "day") ~ as.numeric(str_extract(timePoint, "[\\d\\.]+")) / 30.44,
        str_detect(timePoint, "Week|week") ~ as.numeric(str_extract(timePoint, "[\\d\\.]+")) / 4.348,
        str_detect(timePoint, "Month|month|mo") ~ as.numeric(str_extract(timePoint, "[\\d\\.]+")),
        TRUE ~ NA_real_
      ),
      timepoint = sapply(time_numeric, function(x) {
        if(is.na(x)) return(NA_real_)
        available <- cfg$filters$time_keep
        available[which.min(abs(available - x))]
      }),
      # Standardize tissue names: map biopsy/graft specimens to "Kidney"
      # since all solid tissue samples are kidney allograft biopsies in this cohort
      tissue = case_when(
        str_detect(tissue, "PBMC|Peripheral|Blood") ~ "PBMC",
        str_detect(tissue, "Kidney|Biopsy|Graft") ~ "Kidney",
        TRUE ~ tissue
      ),
      # Rename status to status_3mo for consistency with downstream pipeline
      status_3mo = status
    ) %>%
    dplyr::select(file_name, sample_id, tissue, induction, time_numeric, timepoint, status_3mo)

  return(tags)
}

#' Load HLA typing data from Excel file
#' @param xlsx_path Path to HLA Excel file
#' @return Tibble with HLA data
load_hla_data <- function(xlsx_path) {
  tryCatch({
    # Read HLA sheet
    hla_raw <- readxl::read_excel(xlsx_path, sheet = 1)

    # Standardize column names
    names(hla_raw) <- tolower(names(hla_raw))

    # Extract relevant columns
    hla_data <- hla_raw %>%
      select(matches("patient|sample|id|study"), matches("hla|mismatch|induction|status|recip|donor"))

    hla_data
  }, error = function(e) {
    log_warning(sprintf("Could not load HLA data: %s", e$message))
    NULL
  })
}

#' Merge HLA data with sample metadata
#' @param meta Sample metadata
#' @param hla_data HLA typing data
#' @return Merged tibble
merge_hla_data <- function(meta, hla_data) {
  # Find common ID column
  meta_id_col <- intersect(c("sample_id", "patient_id", "id"), names(meta))[1]
  hla_id_col <- intersect(c("sample_id", "patient_id", "id", "patient"), names(hla_data))[1]

  if (is.na(meta_id_col) || is.na(hla_id_col)) {
    log_warning("Could not find matching ID columns for HLA merge")
    return(meta)
  }

  merged <- meta %>%
    left_join(hla_data, by = setNames(hla_id_col, meta_id_col))

  merged
}

#' Process all repertoire files
#' @param cfg Configuration
#' @param all_files Vector of file paths
#' @param processed_dir Output directory
#' @return Named list of processed repertoires
process_repertoire_files <- function(cfg, all_files, processed_dir) {
  repertoire_list <- list()

  for (i in seq_along(all_files)) {
    file_path <- all_files[i]
    file_name <- basename(file_path)

    if (i %% 10 == 0 || i == length(all_files)) {
      log_progress(i, length(all_files), file_name)
    }

    tryCatch({
      # Read repertoire
      rep_data <- read_repertoire_file(file_path, cfg)

      if (!is.null(rep_data) && nrow(rep_data) >= cfg$filters$min_clones) {
        # Save individual processed file
        output_path <- file.path(processed_dir, paste0(tools::file_path_sans_ext(file_name), ".rds"))
        saveRDS(rep_data, output_path)

        repertoire_list[[file_name]] <- rep_data
      }
    }, error = function(e) {
      log_warning(sprintf("Failed to process %s: %s", file_name, e$message))
    })
  }

  repertoire_list
}

#' Read and preprocess a single repertoire file
#' @param file_path Path to TSV file
#' @param cfg Configuration
#' @return Tibble with processed repertoire
read_repertoire_file <- function(file_path, cfg) {
  # Read TSV
  rep_data <- suppressWarnings(readr::read_tsv(file_path, show_col_types = FALSE, skip = 22))
    
    
  rep_data <- janitor::clean_names(rep_data) 
  
  if(!"amino_acid" %in% colnames(rep_data)) {
    # Try to find CDR3 amino acid column with various names
    cdr3_cols <- c("aminoacid", "cdr3_aa", "cdr3_amino_acid", "junction_aa", "cdr3aa")
    for(col in cdr3_cols) {
      if(col %in% colnames(rep_data)) {
        rep_data <- rep_data %>% rename(amino_acid = !!sym(col))
        break
      }
    }
  }
  
  # Add count if missing
  if(!"count" %in% colnames(rep_data)) {
    rep_data$count <- 1
  }
  
  rep_data <- rep_data %>%
    mutate(
      v = if_else(is.na(v_gene_name), v_gene_name_ties, v_gene_name),
      j = if_else(is.na(j_gene_name), j_gene_name_ties, j_gene_name)
    ) %>%
    mutate(
      v = str_split(v, ",") %>%
        lapply(function(genes) {
          base_genes <- str_replace_all(genes, "TCRBV", "TRBV")
          base_genes <- str_extract(base_genes, "TRBV[0-9]{2}")
          base_genes <- str_replace(base_genes, "TRBV0([1-9])", "TRBV\\1")
          paste(unique(base_genes), collapse = ",")
        }) %>%
        unlist(),
      j = str_split(j, ",") %>%
        lapply(function(genes) {
          base_genes <- str_replace_all(genes, "TCRBJ", "TRBJ")
          base_genes <- str_extract(base_genes, "TRBJ[0-9]{2}")
          base_genes <- str_replace(base_genes, "TRBJ0([1-9])", "TRBJ\\1")
          paste(unique(base_genes), collapse = ",")
        }) %>%
        unlist()
    ) %>%
    mutate(
      v = str_remove(v, ",.*"),
      j = str_remove(j, ",.*")
    )
  
  
  # CDR3 quality filters: retain only productive TCRbeta sequences within

  # physiological CDR3 length range (5-25 aa). Exclude sequences with stop
  # codons (*), frameshifts (_), or ambiguous residues (X).
  rep_data <- rep_data %>%
    filter(
      !is.na(amino_acid),
      amino_acid != "",
      nchar(amino_acid) >= 5,
      nchar(amino_acid) <= 25,
      !str_detect(amino_acid, "\\*|_|X"),
      count >= 1
    ) %>%
    mutate(
      # Standardize V gene
      v = str_trim(v),
      v = case_when(
        str_detect(v, "^TRBV") ~ v,
        str_detect(v, "^TRB") ~ v,
        str_detect(v, "^BV") ~ str_replace(v, "^BV", "TRBV"),
        str_detect(v, "^V") ~ str_replace(v, "^V", "TRBV"),
        TRUE ~ paste0("TRBV", v)
      ),
      # Truncate to V-gene family level (e.g., TRBV12) to increase network
      # connectivity; allele-level resolution fragments the network excessively
      v = str_extract(v, "TRBV[0-9\\-]+"),

      # Clean J gene if present
      j = if("j" %in% colnames(.)) {
        j_clean <- str_trim(j)
        j_clean <- case_when(
          str_detect(j_clean, "^TRBJ") ~ j_clean,
          str_detect(j_clean, "^TRB") ~ j_clean,
          str_detect(j_clean, "^BJ") ~ str_replace(j_clean, "^BJ", "TRBJ"),
          str_detect(j_clean, "^J") ~ str_replace(j_clean, "^J", "TRBJ"),
          TRUE ~ paste0("TRBJ", j_clean)
        )
        str_extract(j_clean, "TRBJ[0-9\\-]+")
      } else {
        NA_character_
      }
    ) %>%
    group_by(amino_acid, v) %>%
    summarise(
      count = sum(count, na.rm = TRUE),
      j = if("j" %in% colnames(.)) first(na.omit(j)) else NA_character_,
      .groups = "drop"
    ) %>%
    mutate(
      frequency = count / sum(count),
      cdr3_length = nchar(amino_acid)
    ) %>%
    arrange(desc(count))

  rep_data
}

#' Create repertoire index for lazy loading
#' @param file_names Vector of file names
#' @param processed_dir Directory with processed files
#' @return Tibble with index
create_repertoire_index <- function(file_names, processed_dir) {
  tibble(
    file_name = file_names,
    processed_path = file.path(processed_dir, paste0(tools::file_path_sans_ext(file_names), ".rds"))
  ) %>%
    mutate(exists = file.exists(processed_path))
}

#' Load repertoires from index
#' @param rep_index Index tibble
#' @param processed_dir Directory with processed files
#' @return Named list of repertoires
load_repertoires_from_index <- function(rep_index, processed_dir) {
  repertoire_list <- list()

  for (i in seq_len(nrow(rep_index))) {
    if (rep_index$exists[i]) {
      repertoire_list[[rep_index$file_name[i]]] <- readRDS(rep_index$processed_path[i])
    }
  }

  repertoire_list
}

# ==============================================================================
# QC FUNCTIONS
# ==============================================================================

#' Generate QC report for imported data
#' @param cfg Configuration
#' @param import_results Results from run_import()
#' @return QC summary tibble
run_qc_report <- function(cfg, import_results) {
  log_message("Generating QC report...")

  meta <- import_results$metadata$meta
  rep_list <- import_results$repertoire_list

  # Calculate per-sample statistics
  qc_stats <- map_dfr(names(rep_list), function(fname) {
    rep_data <- rep_list[[fname]]
    tibble(
      file_name = fname,
      n_clones = nrow(rep_data),
      n_unique_cdr3 = n_distinct(rep_data$amino_acid),
      n_vgenes = n_distinct(rep_data$v),
      total_reads = if ("reads" %in% names(rep_data)) sum(rep_data$reads, na.rm = TRUE) else NA,
      mean_cdr3_length = mean(nchar(rep_data$amino_acid), na.rm = TRUE)
    )
  })

  # Join with metadata
  qc_stats <- qc_stats %>%
    left_join(meta %>% select(file_name, sample_id, timepoint, tissue, status),
              by = "file_name")

  # Save QC report
  qc_dir <- file.path(cfg$paths$summary_dir, "QC")
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

  write_csv(qc_stats, file.path(qc_dir, "sample_qc_stats.csv"))

  # Flag low-quality samples
  low_quality <- qc_stats %>%
    filter(n_clones < cfg$filters$min_clones |
             (total_reads < cfg$filters$min_reads & !is.na(total_reads)))

  if (nrow(low_quality) > 0) {
    log_warning(sprintf("%d samples below quality thresholds", nrow(low_quality)))
    write_csv(low_quality, file.path(qc_dir, "low_quality_samples.csv"))
  }

  log_message(sprintf("QC report saved to: %s", qc_dir))

  qc_stats
}
