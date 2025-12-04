################################################################################
# STREAMLINED DATA IMPORT & PREPROCESSING
# Single unified module for loading and preparing all data
# Updated to work with enhanced config.yml parameters
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(janitor)
  library(readxl)
  library(readr)
  library(purrr)
})

#' Utility: Log messages with timestamp
log_message <- function(msg) {
  cat(sprintf("[%s] %s\n", Sys.time(), msg))
}

################################################################################
# CORE PROCESSING FUNCTIONS
################################################################################

#' Process a single TCR repertoire file
#' @param file_path Path to the repertoire TSV file
#' @param cfg Configuration list (optional, for filtering parameters)
#' @return Cleaned and standardized data frame
process_repertoire_file <- function(file_path, cfg = NULL) {
  
  tryCatch({
    # Read file (handles both .tsv and .tsv.gz)
    rep_data <- read_tsv(file_path, show_col_types = FALSE) %>%
      janitor::clean_names()
    
    # Standardize column names - ensure amino_acid exists
    # Handle various input formats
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
    
    # Clean and filter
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
    
    return(rep_data)
    
  }, error = function(e) {
    warning(sprintf("Error processing %s: %s", basename(file_path), e$message))
    return(NULL)
  })
}

################################################################################
# UNIFIED IMPORT FUNCTION
################################################################################

#' Complete data import and preprocessing
#' Combines metadata parsing, repertoire processing, and data integration
#' @param cfg Configuration list from config.yml
#' @return List with metadata and processed repertoires
step01_unified_import <- function(cfg) {
  
  log_message("═══════════════════════════════════════════════════════")
  log_message("UNIFIED DATA IMPORT & PREPROCESSING")
  log_message("═══════════════════════════════════════════════════════")
  
  # Create output directories
  dir.create(cfg$paths$processed_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(cfg$paths$processed_dir, "Processed", "Runs"), 
             recursive = TRUE, showWarnings = FALSE)
  
  # ========== PART 1: FILE DISCOVERY ==========
  log_message("\n[1/4] Discovering repertoire files...")
  
  all_files <- list.files(cfg$paths$data_dir, 
                          pattern = "\\.tsv(\\.gz)?$",
                          full.names = FALSE)
  
  # Apply exclusion filters
  if(length(cfg$filters$exclude_patterns) > 0) {
    exclude_pattern <- paste(cfg$filters$exclude_patterns, collapse = "|")
    all_files <- all_files[!grepl(exclude_pattern, all_files, ignore.case = TRUE)]
  }
  
  log_message(sprintf("Found %d repertoire files", length(all_files)))
  
  # ========== PART 2: METADATA PROCESSING ==========
  log_message("\n[2/4] Processing metadata...")
  
  # Parse file names
  meta_df <- tibble(file_name = all_files) %>%
    mutate(
      base = str_remove(file_name, "\\.tsv(\\.gz)?$"),
      sample_id = str_extract(base, "^[0-9]{2}R|^R[0-9]{2}|^[A-Z]{2}[0-9]{3}"),
      assay = if_else(str_detect(base, "DRTC|DonorReactive"), "DRTCs", "TCRB"),
      cell_subset = if_else(assay == "DRTCs", str_extract(base, "CD4|CD8"), "All")
    ) %>%
    arrange(sample_id, assay, cell_subset)
  
  # Load sample overview (manuscript tags)
  if(file.exists(cfg$paths$sample_overview)) {
    manuscript_meta <- read_tsv(cfg$paths$sample_overview, show_col_types = FALSE)
    
    if("sample_tags" %in% colnames(manuscript_meta)) {
      tags <- str_split(manuscript_meta$sample_tags, "\\|", simplify = TRUE)[, 2:5]
      tags <- as.data.frame(apply(tags, 2, function(x) {
        str_split(x, ":", simplify = TRUE)[, 2]
      }))
      colnames(tags) <- c("timePoint", "tissue", "status", "induction")
      tags$file_name <- paste0(manuscript_meta$sample_name, ".tsv.gz")
      
      meta_df <- meta_df %>% left_join(tags, by = "file_name")
    }
    
    # Parse timepoints
    meta_df <- meta_df %>%
      mutate(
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
        # Standardize tissue names - CRITICAL: use PBMC/Kidney consistently
        tissue = case_when(
          str_detect(tissue, "PBMC|Peripheral|Blood") ~ "PBMC",
          str_detect(tissue, "Kidney|Biopsy|Graft") ~ "Kidney",
          TRUE ~ tissue
        )
      )
  }
  
  # Load supplemental clinical/HLA data
  if(file.exists(cfg$paths$supplemental_xlsx)) {
    supp <- read_excel(cfg$paths$supplemental_xlsx)
    supp <- supp[, -which(colSums(is.na(supp)) == nrow(supp))]
    colnames(supp) <- janitor::make_clean_names(colnames(supp))
    colnames(supp)[1] <- "sample_id"
    
    # Get factor levels from config (with defaults if not specified)
    hla_levels <- if(!is.null(cfg$factors$hla_mismatch_levels)) {
      cfg$factors$hla_mismatch_levels
    } else {
      c("0", "1-2", "3-4", "5-6")
    }
    
    supp <- supp %>%
      mutate(
        hla_mismatch_num = as.numeric(str_extract(hla_mismatch, "\\d+")),
        hla_mismatch_cat = cut(hla_mismatch_num,
                               breaks = c(-Inf, 0, 2, 4, Inf),
                               labels = hla_levels),
        across(where(is.character), ~case_when(
          . %in% c("NO", "No", "no") ~ "No",
          . %in% c("YES", "Yes", "yes") ~ "Yes",
          TRUE ~ .
        ))
      )
    
    meta_df <- meta_df %>% left_join(supp, by = "sample_id")
  }
  
  # Get status levels from config (with defaults)
  status_levels <- if(!is.null(cfg$factors$status_levels)) {
    cfg$factors$status_levels
  } else {
    c("Stable", "Borderline", "Reject")
  }
  
  # Final metadata cleanup
  meta_df <- meta_df %>%
    mutate(
      status_3mo = if("status" %in% colnames(.)) {
        factor(status, levels = status_levels)
      } else {
        NA
      },
      induction = if("induction" %in% colnames(.)) tolower(induction) else NA_character_,
      pt_tp_tissue_id = if(all(c("sample_id", "timepoint", "tissue") %in% colnames(.))) {
        paste(sample_id, timepoint, tissue, sep = "_")
      } else {
        NA_character_
      }
    )
  
  # Save metadata
  saveRDS(meta_df, file.path(cfg$paths$processed_dir, "integrated_metadata.rds"))
  write_csv(meta_df, file.path(cfg$paths$processed_dir, "integrated_metadata.csv"))
  
  log_message(sprintf("Processed metadata for %d files from %d patients",
                      nrow(meta_df), n_distinct(meta_df$sample_id)))
  
  # ========== PART 3: PROCESS REPERTOIRE FILES ==========
  log_message("\n[3/4] Processing repertoire files...")
  
  file_paths <- file.path(cfg$paths$data_dir, all_files)
  n_processed <- 0
  n_failed <- 0
  
  # Get progress interval from config
  progress_interval <- if(!is.null(cfg$logging$progress_interval)) {
    cfg$logging$progress_interval
  } else {
    10
  }
  
  for(i in seq_along(file_paths)) {
    file_path <- file_paths[i]
    file_name <- all_files[i]
    
    output_file <- file.path(cfg$paths$processed_dir, "Processed", "Runs",
                             paste0(file_name, ".rds"))
    
    # Skip if already processed
    if(file.exists(output_file)) {
      n_processed <- n_processed + 1
      next
    }
    
    if(i %% progress_interval == 0 || i == length(file_paths)) {
      log_message(sprintf("  [%d/%d] Processing files...", i, length(file_paths)))
    }
    
    processed_data <- process_repertoire_file(file_path, cfg)
    
    if(!is.null(processed_data) && nrow(processed_data) > 0) {
      saveRDS(processed_data, output_file)
      n_processed <- n_processed + 1
    } else {
      n_failed <- n_failed + 1
    }
    
    if(i %% progress_interval == 0) gc()
  }
  
  log_message(sprintf("Processing complete: %d succeeded, %d failed", 
                      n_processed, n_failed))
  
  # ========== PART 4: LOAD INTO MEMORY ==========
  log_message("\n[4/4] Loading processed repertoires...")
  
  processed_files <- list.files(
    file.path(cfg$paths$processed_dir, "Processed", "Runs"),
    pattern = "\\.rds$",
    full.names = TRUE
  )
  
  rep_list <- lapply(processed_files, function(f) {
    tryCatch(readRDS(f), error = function(e) NULL)
  })
  
  names(rep_list) <- str_remove(basename(processed_files), "\\.rds$")
  rep_list <- rep_list[!sapply(rep_list, is.null)]
  
  saveRDS(rep_list, file.path(cfg$paths$processed_dir, "repertoire_list.rds"))
  
  log_message(sprintf("Loaded %d repertoires into memory", length(rep_list)))
  
  # ========== SUMMARY ==========
  log_message("\n═══════════════════════════════════════════════════════")
  log_message("IMPORT SUMMARY")
  log_message("═══════════════════════════════════════════════════════")
  
  total_clones <- sum(sapply(rep_list, nrow))
  drtc_files <- str_detect(names(rep_list), "DRTC")
  
  cat(sprintf("✓ Patients: %d\n", n_distinct(meta_df$sample_id)))
  cat(sprintf("✓ Total samples: %d\n", nrow(meta_df)))
  cat(sprintf("✓ Repertoires loaded: %d\n", length(rep_list)))
  cat(sprintf("  - TCRB samples: %d\n", sum(!drtc_files)))
  cat(sprintf("  - DRTC samples: %d\n", sum(drtc_files)))
  cat(sprintf("✓ Total unique clones: %s\n", format(total_clones, big.mark = ",")))
  
  if("tissue" %in% colnames(meta_df) && "timepoint" %in% colnames(meta_df)) {
    cat("\nBy tissue:\n")
    print(table(meta_df$tissue))
    cat("\nBy timepoint:\n")
    print(table(meta_df$timepoint))
  }
  
  if("status_3mo" %in% colnames(meta_df)) {
    cat("\nBy clinical outcome:\n")
    print(table(meta_df$status_3mo, useNA = "ifany"))
  }
  
  log_message("═══════════════════════════════════════════════════════\n")
  
  # Prepare return object with DRTC separation
  drtc_meta <- meta_df %>% filter(assay == "DRTCs")
  
  list(
    meta = list(
      meta = meta_df,
      drtc_meta = drtc_meta
    ),
    rep_list = rep_list
  )
}

################################################################################
# QUALITY CONTROL
################################################################################

#' Generate QC report for imported data
#' @param import_results Results from step01_unified_import
#' @param cfg Configuration list
#' @return List with QC statistics
generate_import_qc <- function(import_results, cfg) {
  
  log_message("Generating QC report...")
  
  qc_dir <- file.path(cfg$paths$summary_dir, "QC")
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
  
  meta <- import_results$meta$meta
  rep_list <- import_results$rep_list
  
  # Sample sizes
  sample_sizes <- tibble(
    file_name = names(rep_list),
    n_clones = sapply(rep_list, nrow),
    n_total_reads = sapply(rep_list, function(x) sum(x$count, na.rm = TRUE))
  ) %>%
    left_join(meta %>% select(file_name, sample_id, tissue, timepoint, assay),
              by = "file_name")
  
  write_csv(sample_sizes, file.path(qc_dir, "sample_sizes.csv"))
  
  # Check for samples below minimum thresholds
  min_clones <- if(!is.null(cfg$filters$min_clones)) cfg$filters$min_clones else 100
  min_reads <- if(!is.null(cfg$filters$min_reads)) cfg$filters$min_reads else 1000
  
  low_quality <- sample_sizes %>%
    filter(n_clones < min_clones | n_total_reads < min_reads)
  
  if(nrow(low_quality) > 0) {
    log_message(sprintf("WARNING: %d samples below quality thresholds", nrow(low_quality)))
    write_csv(low_quality, file.path(qc_dir, "low_quality_samples.csv"))
  }
  
  # Summary statistics
  qc_summary <- list(
    n_patients = n_distinct(meta$sample_id),
    n_samples = nrow(meta),
    n_repertoires = length(rep_list),
    median_clones = median(sample_sizes$n_clones),
    median_reads = median(sample_sizes$n_total_reads),
    n_low_quality = nrow(low_quality)
  )
  
  # Write QC summary
  sink(file.path(qc_dir, "qc_summary.txt"))
  cat("QC SUMMARY\n")
  cat("==========\n\n")
  cat(sprintf("Patients: %d\n", qc_summary$n_patients))
  cat(sprintf("Samples: %d\n", qc_summary$n_samples))
  cat(sprintf("Repertoires loaded: %d\n", qc_summary$n_repertoires))
  cat(sprintf("Median clones per sample: %d\n", qc_summary$median_clones))
  cat(sprintf("Median reads per sample: %d\n", qc_summary$median_reads))
  cat(sprintf("Low quality samples: %d\n", qc_summary$n_low_quality))
  sink()
  
  log_message(sprintf("QC report saved to: %s", qc_dir))
  
  list(
    sample_sizes = sample_sizes,
    low_quality = low_quality,
    summary = qc_summary
  )
}
