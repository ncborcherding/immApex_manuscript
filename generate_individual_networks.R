# temp_script.R

# Load libraries and source files
library(dplyr)
library(stringr)
library(purrr)
library(readr)
library(rlang)
library(tidyr)
library(Rcpp)
library(immApex) # This should have buildNetwork
source("./R/utils.R")
source("./R/calculate_network_metrics.R")

# The qmd file has this absolute path, which is a problem
# Rcpp::sourceCpp("~/Documents/GitHub/ImmApex/src/fastEditEdges.cpp")
# I will have to assume this is not strictly necessary for the network generation, or that it is part of the package.

# Load data
message("Loading data...")
meta_df <- readRDS("output/ProcessedData/Overall_MetaData.rds")
repertoire.list <- readRDS("output/ProcessedData/Overall_RepertoireList.rds")
message("Data loaded.")

# The function definition from the qmd
process_and_save_network <- function(sample_id,
                                     meta_data,
                                     repertoire_data) {

  message(paste("Processing sample:", sample_id))
  # 1. Subset Data for the current sample
  subset_samples <- meta_data %>%
    filter(sample_id == !!sample_id, time_numeric %in% c(0, 3, 6, 12)) %>%
    pull(file_name)

  if (length(subset_samples) == 0) {
    message("No matching samples found for ID: ", sample_id)
    return(NULL)
  }

  subset_df <- bind_rows(repertoire_data[subset_samples],
                         .id = "file_name") %>%
    left_join(meta_data, by = "file_name")


  subset_df <- subset_df[subset_df$v != "NA",]
  subset_df <- subset_df[subset_df$j != "NA",]
  subset_df$prior_transplant[subset_df$prior_transplant == "NO"] <- "No"
  subset_df$v <- sub(",.*", "", subset_df$v)

  low.v <- names(which(table(subset_df$v) <= 50))
  if(length(low.v) > 0) {
    subset_df <- subset_df[!subset_df$v %in% low.v,]
  }

  # 2. Summarise Clones
  clone_summary <- subset_df %>%
    mutate(is_drtc = (assay == "DRTCs")) %>%
    group_by(aminoAcid, v) %>%
    summarise(
      count = sum(count, na.rm = TRUE),
      copy = sum(copy, na.rm = TRUE),
      copyNormalized = sum(copyNormalized, na.rm = TRUE),
      subset_set = list(sort(unique(cell_subset))),
      tissue_set = list(sort(unique(tissue))),
      cell_subset = collapse_one(cell_subset),
      timePoint = collapse_one(timePoint),
      tissue = collapse_one(tissue),
      cnt_t0 = sum(count[time_numeric == 0], na.rm = TRUE),
      cnt_t6 = sum(count[time_numeric == 6], na.rm = TRUE),
      drtc_present = any(is_drtc),
      all_drtc = all(is_drtc),
      .groups = "drop"
    ) %>%
    mutate(
      cell_subset_summary = map_chr(subset_set, summarise_cell_subset),
      tissue_summary = map_chr(tissue_set, summarise_tissue),
      expansion_ratio = cnt_t6 / (cnt_t0 + 1), # The +1 prevents division by zero
      expanded = expansion_ratio > 1.5,
      drtc_status = case_when(
        drtc_present & all_drtc ~ "DRTC only",
        drtc_present & "Mixed",
        TRUE ~ "Never DRTC"
      )
    ) %>%
    select(-subset_set, -tissue_set, -cnt_t0, -cnt_t6) %>%
    relocate(tissue_summary, cell_subset_summary, .after = tissue)

  # Remove subset_df as it's no longer needed
  rm(subset_df)

  # 3. Build Network
  # This is the key call. I am hoping buildNetwork is in immApex.
  network <- buildNetwork(clone_summary,
                          seq_col = "aminoAcid",
                          v_col = "v",
                          filter.v = TRUE,
                          threshold = 3)

  # 4. Create Label Vectors
  label_vectors <- list(
      Expanded = which(clone_summary$expanded),
      DRTC = which(clone_summary$drtc_present),
      PBMC = which(clone_summary$tissue_summary == "PBMC"),
      Kidney = which(clone_summary$tissue_summary == "Kidney"),
      Mixed.Tissue = which(clone_summary$tissue_summary == "Mixed"),
      DRTC.PBMC = which(clone_summary$tissue_summary == "PBMC" & clone_summary$drtc_present),
      DRTC.Kidney = which(clone_summary$tissue_summary == "Kidney" & clone_summary$drtc_present),
      DRTC.Mixed.Tissue = which(clone_summary$tissue_summary == "Mixed" & clone_summary$drtc_present),
      DRTC.Expanded = which(clone_summary$expanded & clone_summary$drtc_present),
      CD4 = which(clone_summary$cell_subset_summary == "CD4"),
      CD8 = which(clone_summary$cell_subset_summary == "CD8"),
      # Corrected logic for combined groups
      CD4.PBMC = which(clone_summary$cell_subset_summary == "CD4" & clone_summary$tissue_summary == "PBMC"),
      CD8.PBMC = which(clone_summary$cell_subset_summary == "CD8" & clone_summary$tissue_summary == "PBMC"),
      CD4.Kidney = which(clone_summary$cell_subset_summary == "CD4" & clone_summary$tissue_summary == "Kidney"),
      CD8.Kidney = which(clone_summary$cell_subset_summary == "CD8" & clone_summary$tissue_summary == "Kidney"),
      CD4.Mixed = which(clone_summary$cell_subset_summary == "CD4" & clone_summary$tissue_summary == "Mixed"),
      CD8.Mixed = which(clone_summary$cell_subset_summary == "CD8" & clone_summary$tissue_summary == "Mixed"),
      CD4.Expanded = which(clone_summary$cell_subset_summary == "CD4" & clone_summary$expanded),
      CD8.Expanded = which(clone_summary$cell_subset_summary == "CD8" & clone_summary$expanded)
  )
  # Remove any categories that have zero members
  label_vectors <- keep(label_vectors, ~ length(.x) > 0)

  # 5. Summarize Network
  network_summary <- calculate_network_metrics(network,
                                               label_vectors = label_vectors)
  network_summary[[2]]$n_clones <- nrow(clone_summary)
  network_summary[[2]]$n_runs <- length(subset_samples)

  # 6. Save Results
  # I need to create the directory first
  if (!dir.exists("output/ProcessedData/individualNetworks")) {
      dir.create("output/ProcessedData/individualNetworks", recursive = TRUE)
  }
  out <- list(clone_summary = clone_summary,
              edge_list = network,
              network_summary = network_summary) # Named the list element for clarity

  saveRDS(out, paste0("output/ProcessedData/individualNetworks/", sample_id, ".rds"))

  # 7. Clean up large intermediate objects before exiting the function
  rm(clone_summary, network, label_vectors, network_summary, out)

  # Explicitly call garbage collector to free up memory
  gc()

  return(paste0(sample_id, ".rds"))
}


all_sample_ids <- unique(meta_df$sample_id)
# There are no files, so I don't need to check for already done.
# already_done <- stringr::str_remove(list.files("output/ProcessedData/individualNetworks/"), ".rds")
# all_sample_ids <- setdiff(all_sample_ids, already_done)
processed_files <- map(all_sample_ids, ~ process_and_save_network(
                       sample_id = .x,
                       meta_data = meta_df,
                       repertoire_data = repertoire.list))
message("Finished processing all samples.")
