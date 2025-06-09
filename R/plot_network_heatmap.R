plot_network_heatmap <- function(data, metric_cols = 4:68) {
  # Prepare heatmap matrix
  heatmap_matrix <- data[, metric_cols] %>%
    as.data.frame() %>%
    mutate_all(as.numeric) %>%
    scale(center = TRUE, scale = TRUE) %>%
    as.matrix()
  
  rownames(heatmap_matrix) <- data$repertoire
  
  # Annotation dataframe
  anno_df <- data %>%
    select(sample_id, timePoint, induction, status) %>%
    mutate(across(everything(), as.character)) %>%
    as.data.frame()
  rownames(anno_df) <- data$repertoire
  
  # Define levels
  time_levels <- unique(anno_df$timePoint)
  induction_levels <- unique(anno_df$induction)
  sample_levels <- unique(anno_df$sample_id)
  status_levels <- unique(anno_df$status)
  
  # Define annotation colors
  anno_colors <- list(
    sample_id = setNames(
      colorRampPalette(brewer.pal(12, "Paired"))(length(sample_levels)), sample_levels
    ),
    timePoint = setNames(
      viridis_pal(option = "inferno")(length(time_levels)), time_levels
    ),
    induction = setNames(
      c("firebrick", "forestgreen", "steelblue")[seq_along(induction_levels)],
      induction_levels
    ),
    status = setNames(
      viridis_pal()(length(status_levels)), status_levels
    )
  )
  
  heatmap_matrix[is.na(heatmap_matrix)] <- 0
  # Build heatmap
  ht <- Heatmap(
    t(heatmap_matrix),
    name = "Metric",
    col = viridis_pal()(50),
    top_annotation = HeatmapAnnotation(df = anno_df, col = anno_colors),
    show_row_names = FALSE,
    show_column_names = FALSE,
    column_names_gp = gpar(fontsize = 8),
    clustering_distance_rows = "euclidean",
    clustering_method_rows = "ward.D2",
    clustering_distance_columns = "euclidean",
    clustering_method_columns = "ward.D2",
    heatmap_legend_param = list(title = "Value", direction = "horizontal"),
    column_title = "Network Metrics",
    row_title = "Samples"
  )

  return(ht)
}