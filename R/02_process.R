# Step 02: Build universal clone summary and global edge list

clean_and_join <- function(meta_df, rep_list, cfg) {
  rep_df <- dplyr::bind_rows(rep_list, .id = "file_name") %>%
    mutate(file_name = stringr::str_remove_all(file_name, ".rds")) %>%
    left_join(meta_df, by = "file_name") %>%
    filter(v != "NA", j != "NA", time_numeric %in% cfg$filters$time_keep) %>%
    mutate(prior_transplant = if_else(prior_transplant == "NO", "No", prior_transplant),
           v = sub(",.*", "", v))
  rep_df
}


make_clone_summary <- function(rep_df) {
  # collapse across AA/V/J and carry meta as unique semi-colon strings
  cs <- rep_df %>%
    mutate(is_drtc = assay == "DRTCs") %>%
    group_by(aminoAcid, v, j) %>%
    summarise(
      count = sum(count, na.rm = TRUE),
      copy = sum(copy, na.rm = TRUE),
      copyNormalized = sum(copyNormalized, na.rm = TRUE),
      across(c(sample_id, cell_subset, timePoint, tissue, status, induction,
               etiology_of_renal_disease, prior_transplant, hla_mismatch),
             collapse_unique),
      drtc_present = any(is_drtc),
      drtc_sample_ids = collapse_unique(sample_id[is_drtc]),
      drtc_n_patients = n_distinct(sample_id[is_drtc]),
      non_drtc_n_patients = n_distinct(sample_id[!is_drtc]),
      clone_obs = n(),
      .groups = "drop"
    ) %>%
    mutate(drtc_status = case_when(
      drtc_present & drtc_n_patients == clone_obs ~ "DRTC only",
      drtc_present & drtc_n_patients < clone_obs ~ "Mixed",
      TRUE ~ "Never DRTC"
    ))
  
  
  cs[cs == ""] <- NA_character_
  cs[cs == "NA"] <- NA_character_
  cs
}


step02_process <- function(cfg, in1) {
  rep_df <- clean_and_join(in1$meta, in1$rep_list, cfg)
  clone_summary <- make_clone_summary(rep_df)
  saveRDS(clone_summary, file.path(cfg$paths$processed_dir, "Overall_CloneSummary.rds"))
  invisible(list(rep_df = rep_df, clone_summary = clone_summary))
}