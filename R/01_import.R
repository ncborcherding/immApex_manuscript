# Step 01: Import metadata and repertoires (fast, cached)
suppressMessages({
  library(dplyr)
  library(janitor)
  library(readxl)
  library(stringr)
})

process_meta <- function(cfg) {
  all_files <- list.files(cfg$paths$data_dir, full.names = FALSE)
  if (length(cfg$filters$exclude_patterns)) {
    pat <- paste(cfg$filters$exclude_patterns, collapse = "|")
    all_files <- all_files[!grepl(pat, all_files)]
  }
  file_paths <- file.path(cfg$paths$data_dir, all_files)
  
  
  meta_df <- tibble(file_name = all_files) |>
    mutate(base = str_remove(file_name, ".tsv.gz$"),
           sample_id = str_extract(base, "^[0-9]{2}R|^R[0-9]{2}"),
           assay = if_else(str_detect(base, "DRTC"), "DRTCs", "TCRB"),
           cell_subset = if_else(assay == "DRTCs", str_extract(base, "CD4|CD8"), "All")) |>
    select(file_name, sample_id, cell_subset, assay) |>
    arrange(sample_id, assay, cell_subset)
  
  
  # Manuscript tags
  manuscript_meta <- read.delim(cfg$paths$sample_overview, check.names = FALSE)
  tags <- str_split(manuscript_meta$sample_tags, "\\|", simplify = TRUE)[, 2:5]
  tags <- as.data.frame(apply(tags, 2, function(x) str_split(x, ":", simplify = TRUE)[, 2]))
  colnames(tags) <- c("timePoint", "tissue", "status", "induction")
  tags$file_name <- paste0(manuscript_meta$sample_name, ".tsv.gz")
  
  
  meta_df <- meta_df |>
    left_join(tags, by = "file_name") |>
    mutate(timePoint = if_else(timePoint %in% c("CD4", "CD8"), "PreTx", timePoint),
           time_numeric = case_when(
             str_detect(timePoint, "PreTx") ~ 0,
             str_detect(timePoint, "day") ~ as.numeric(str_extract(timePoint, "[\\d\\.]+")) / 30.44,
             str_detect(timePoint, "Week") ~ as.numeric(str_extract(timePoint, "[\\d\\.]+")) / 4.348,
             str_detect(timePoint, "Month") ~ as.numeric(str_extract(timePoint, "[\\d\\.]+")),
             TRUE ~ NA_real_
           ))
  
  
  # Supplemental table
  supp <- readxl::read_xlsx(cfg$paths$supplemental_xlsx)
  supp <- supp[,-which(colSums(is.na(supp)) == nrow(supp))]
  colnames(supp) <- janitor::make_clean_names(colnames(supp))
  colnames(supp)[1] <- "sample_id"
  supp <- supp |>  
    mutate(hla_mismatch = as.numeric(str_extract(hla_mismatch, "\\d+")))
  
  
  meta_df <- meta_df |> left_join(supp, by = "sample_id")
  meta_df[meta_df == "NO"] <- "No"
  saveRDS(meta_df, file.path(cfg$paths$processed_dir, "Overall_MetaData.rds"))
  
  list(meta = meta_df, file_paths = file_paths)
}


step01_import <- function(cfg) {
  log_message("Reading metadata…")
  meta_list <- process_meta(cfg)
  
  
  log_message("Processing repertoires...")
  for(file in meta_list$file_paths) {
    sample.name <- basename(file)
    
    # Cleaning Data
    processed.data <- suppressWarnings(process_repertoire_file(file))
    saveRDS(processed.data, 
            file.path(cfg$paths$processed_dir, "Processed", "Runs",  paste0(sample.name, ".rds")))
  }
  
  log_message("Loading all processed repertoires...")
  processed.files <- list.files(file.path(cfg$paths$processed_dir, "Processed", "Runs"), 
                                full.names = TRUE)
  rep_list <- lapply(processed.files, readRDS)
  names(rep_list) <- basename(processed.files)
  
  saveRDS(rep_list, file.path(cfg$paths$processed_dir, "Overall_RepertoireList.rds"))

  list(meta = meta_list$meta, rep_list = rep_list)
}