#!/usr/bin/env Rscript
# Diagnose whether the efb6e04 rewrite of compute_patient_deltas changes
# any per-patient delta values. Runs OLD (row-order alignment after
# arrange(sample_id)) and NEW (explicit inner_join by sample_id) on the
# same cached unified dataframe and compares row-by-row.

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
})

unified_df <- readr::read_csv("output/Summaries/unified_graph_metrics.csv",
                              show_col_types = FALSE)

# Same metric universe both methods use
all_metrics <- grep("(_resid|^delta_)", names(unified_df), value = TRUE)
all_metrics <- setdiff(all_metrics, grep("^delta_", all_metrics, value = TRUE))

cat(sprintf("[diag] unified_df: %d rows, %d resid metrics\n",
            nrow(unified_df), length(all_metrics)))

for (tiss in c("PBMC", "Kidney")) {
  cat(sprintf("\n========== %s ==========\n", tiss))

  tp0_data <- unified_df |>
    filter(timepoint == 0, tissue == tiss, !is.na(status_3mo)) |>
    distinct(sample_id, .keep_all = TRUE)
  tp3_data <- unified_df |>
    filter(timepoint == 3, tissue == tiss, !is.na(status_3mo)) |>
    distinct(sample_id, .keep_all = TRUE)

  paired_ids <- intersect(tp0_data$sample_id, tp3_data$sample_id)
  cat(sprintf("[diag] paired patients: %d\n", length(paired_ids)))

  available_metrics <- intersect(all_metrics, names(tp0_data))
  available_metrics <- intersect(available_metrics, names(tp3_data))

  # ----- OLD method: arrange(sample_id), subtract by row position --------
  tp0_old <- tp0_data |> filter(sample_id %in% paired_ids) |> arrange(sample_id)
  tp3_old <- tp3_data |> filter(sample_id %in% paired_ids) |> arrange(sample_id)

  cat(sprintf("[diag] OLD row counts: tp0=%d, tp3=%d\n",
              nrow(tp0_old), nrow(tp3_old)))
  cat(sprintf("[diag] OLD sample_id order identical between tp0/tp3? %s\n",
              identical(tp0_old$sample_id, tp3_old$sample_id)))
  if (!identical(tp0_old$sample_id, tp3_old$sample_id)) {
    mismatch_pos <- which(tp0_old$sample_id != tp3_old$sample_id)
    cat(sprintf("  -> %d positions mismatched. First 5: tp0=%s vs tp3=%s\n",
                length(mismatch_pos),
                paste(head(tp0_old$sample_id[mismatch_pos], 5), collapse = ","),
                paste(head(tp3_old$sample_id[mismatch_pos], 5), collapse = ",")))
  }

  delta_old <- tibble(sample_id = tp0_old$sample_id)
  for (m in available_metrics) {
    delta_old[[paste0("delta_", m)]] <- tp3_old[[m]] - tp0_old[[m]]
  }

  # ----- NEW method: explicit inner_join by sample_id --------------------
  tp0_new <- tp0_data |> filter(sample_id %in% paired_ids)
  tp3_new <- tp3_data |> filter(sample_id %in% paired_ids)
  tp0_sel <- tp0_new |>
    select(all_of(c("sample_id", available_metrics))) |>
    rename_with(\(x) paste0(x, "_tp0"), .cols = all_of(available_metrics))
  tp3_sel <- tp3_new |>
    select(all_of(c("sample_id", available_metrics))) |>
    rename_with(\(x) paste0(x, "_tp3"), .cols = all_of(available_metrics))
  joined <- inner_join(tp0_sel, tp3_sel, by = "sample_id")

  delta_new <- tibble(sample_id = joined$sample_id)
  for (m in available_metrics) {
    delta_new[[paste0("delta_", m)]] <-
      joined[[paste0(m, "_tp3")]] - joined[[paste0(m, "_tp0")]]
  }

  # ----- compare --------------------------------------------------------
  # Reorder NEW to OLD order so positions line up
  delta_new <- delta_new[match(delta_old$sample_id, delta_new$sample_id), ]

  delta_cols <- setdiff(names(delta_old), "sample_id")
  diff_summary <- sapply(delta_cols, function(c) {
    a <- delta_old[[c]]; b <- delta_new[[c]]
    sum(abs(a - b) > 1e-9, na.rm = TRUE)
  })
  n_diff_metrics <- sum(diff_summary > 0)

  cat(sprintf("[diag] metrics with at least one differing delta: %d / %d\n",
              n_diff_metrics, length(delta_cols)))
  if (n_diff_metrics > 0) {
    bad <- sort(diff_summary[diff_summary > 0], decreasing = TRUE)
    cat("[diag] top mismatched metrics (count of differing patients):\n")
    print(head(bad, 10))

    # Show some actual mismatched values for the worst metric
    worst <- names(bad)[1]
    rows_diff <- which(abs(delta_old[[worst]] - delta_new[[worst]]) > 1e-9)
    cat(sprintf("[diag] sample of mismatches in %s:\n", worst))
    print(tibble(
      sample_id = delta_old$sample_id[rows_diff],
      old_delta = delta_old[[worst]][rows_diff],
      new_delta = delta_new[[worst]][rows_diff]
    ) |> head(8))
  } else {
    cat("[diag] OLD and NEW deltas are identical for this tissue.\n")
  }

  # Spot-check the two features that mattered
  for (feat in c("delta_strength_variance_resid", "delta_degree_variance_resid")) {
    if (feat %in% names(delta_old)) {
      n_diff <- sum(abs(delta_old[[feat]] - delta_new[[feat]]) > 1e-9, na.rm = TRUE)
      cat(sprintf("[diag] %s: %d patients differ between OLD and NEW\n",
                  feat, n_diff))
    }
  }
}

cat("\n[diag] DONE\n")
