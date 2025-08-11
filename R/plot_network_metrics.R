# This file will contain functions to visualize network metrics.

plot_network_violin <- function(data,
                                metric_col,
                                x_var,
                                levels = NULL,
                                filter_var = NULL,
                                filter_keep = NULL,
                                facet_by = NULL,
                                p_method = "kruskal.test",
                                hide_ns = FALSE) {

  ## 1 ─ copy data -----------------------------------------------------------
  d <- data

  ## 2 ─ optional sub-setting on another variable (time, etc.) ---------------
  if (!is.null(filter_var) && !is.null(filter_keep)) {
    d <- d %>% dplyr::filter(.data[[filter_var]] %in% filter_keep)
  }

  ## 3 ─ remove rows where x_var or metric_col is NA -------------------------
  d <- d %>% dplyr::filter(!is.na(.data[[x_var]]) & !is.na(.data[[metric_col]]))

  ## 4 ─ make the grouping variable a factor in display order ----------------
  if(is.null(levels)) {
      d <- d %>% dplyr::mutate(.x_fac = factor(.data[[x_var]], levels = sort(unique(.data[[x_var]]))))
  } else {
      if(all(levels %in% d[[x_var]])) {
          d <- d %>% dplyr::mutate(.x_fac = factor(.data[[x_var]], levels = levels))
      } else {
          message("Not all provided levels are present in x_var. Ordering alphabetically.")
          d <- d %>% dplyr::mutate(.x_fac = factor(.data[[x_var]], levels = sort(unique(.data[[x_var]]))))
      }
  }

  ## 5 ─ build comparison list -----------------------------------------------
  cmp_list <- utils::combn(levels(d$.x_fac), 2, simplify = FALSE)

  ## 6 ─ base plot -----------------------------------------------------------
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .x_fac, y = .data[[metric_col]], fill = .x_fac)) +
    ggplot2::geom_violin(alpha = .4) +
    ggplot2::geom_boxplot(width = .10, outlier.shape = NA) +
    viridis::scale_fill_viridis(discrete = TRUE, guide = "none") +
    ggplot2::labs(x = x_var,
         y = metric_col)

  ## 7 ─ add Stats -----------------------------------------------------------
  p <- p +
        ggpubr::stat_compare_means(comparisons  = cmp_list,
                           bracket.size = 0.4,
                           hide.ns      = hide_ns)

  # Calculating placement of overall stat
  build <- ggplot2::ggplot_build(p)
  label_y_global <- max(build$layout$panel_params[[1]]$y.range)

  p <- p +
        ggpubr::stat_compare_means(method      = p_method,
                           label.y     = label_y_global * 1.1) # Adjust y-position

  ## 8 ─ facet (if specified) --------------------------------------------------
  if (!is.null(facet_by)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[facet_by]]))
  }

  p
}

plot_bootstrap_metrics_violin <- function(rep_list,
                                          meta_df,
                                          x_var,
                                          levels = NULL,
                                          filter_var = NULL,
                                          filter_keep = NULL,
                                          p_method = "kruskal.test",
                                          hide_ns = FALSE,
                                          n_boot = 100) {

  ## 1 ─ Perform bootstrapping to get distributions --------------------------
  message("Running bootstrap_network with return_dist = TRUE...")
  # Note: this might take a while depending on n_boot and data size
  bootstrap_results <- bootstrap_network(rep_list, n_boot = n_boot, return_dist = TRUE)

  ## 2 ─ Reshape data and merge with metadata --------------------------------
  bootstrap_long <- bootstrap_results %>%
    tidyr::pivot_longer(cols = -c(repertoire, replicate),
                        names_to = "metric",
                        values_to = "value") %>%
    dplyr::left_join(meta_df, by = c("repertoire" = "file_name"))

  ## 3 ─ optional sub-setting on another variable (time, etc.) ---------------
  if (!is.null(filter_var) && !is.null(filter_keep)) {
    bootstrap_long <- bootstrap_long %>% dplyr::filter(.data[[filter_var]] %in% filter_keep)
  }

  ## 4 ─ remove rows where x_var or value is NA ------------------------------
  bootstrap_long <- bootstrap_long %>% dplyr::filter(!is.na(.data[[x_var]]) & !is.na(value))

  ## 5 ─ make the grouping variable a factor in display order ----------------
  if(is.null(levels)) {
      bootstrap_long <- bootstrap_long %>% dplyr::mutate(.x_fac = factor(.data[[x_var]], levels = sort(unique(.data[[x_var]]))))
  } else {
      if(all(levels %in% bootstrap_long[[x_var]])) {
          bootstrap_long <- bootstrap_long %>% dplyr::mutate(.x_fac = factor(.data[[x_var]], levels = levels))
      } else {
          message("Not all provided levels are present in x_var. Ordering alphabetically.")
          bootstrap_long <- bootstrap_long %>% dplyr::mutate(.x_fac = factor(.data[[x_var]], levels = sort(unique(.data[[x_var]]))))
      }
  }

  ## 6 ─ build comparison list -----------------------------------------------
  cmp_list <- utils::combn(levels(bootstrap_long$.x_fac), 2, simplify = FALSE)

  ## 7 ─ base plot -----------------------------------------------------------
  p <- ggplot2::ggplot(bootstrap_long, ggplot2::aes(x = .x_fac, y = value, fill = .x_fac)) +
    ggplot2::geom_violin(alpha = 0.4, trim = FALSE) +
    ggplot2::geom_boxplot(width = 0.1, outlier.shape = NA) +
    viridis::scale_fill_viridis(discrete = TRUE, guide = "none") +
    ggplot2::labs(x = x_var, y = "Value") +
    ggplot2::facet_wrap(~ metric, scales = "free_y") # Facet by metric

  ## 8 ─ add Stats -----------------------------------------------------------
    p <- p +
      ggpubr::stat_compare_means(comparisons  = cmp_list,
                                 bracket.size = 0.4,
                                 hide.ns      = hide_ns) +
      ggpubr::stat_compare_means(method = p_method)

  p
}
