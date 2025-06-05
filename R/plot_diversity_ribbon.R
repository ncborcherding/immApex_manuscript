
plot_diversity_ribbon <- function(data,
                                  hill_order   = "q0",
                                  group_var    = NULL,
                                  x_var        = NULL,
                                  facet_by     = NULL,
                                  time_keep    = NULL,
                                  levels       = NULL,
                                  n_boot_label = "Median") {
  
  # --- 2. Build the data processing pipeline ---
  d_prep <- data %>%
    # Filter for the specified Hill order
    filter(hill_order == {{ hill_order }})
  
  # --- 3. Apply optional time filter correctly ---
  if (!is.null(time_keep)) {
    d_prep <- d_prep %>%
      filter(.data[[x_var]] %in% time_keep)
  }
  
  # --- 4. Summarise data, grouping by all relevant variables ---
  d_summary <- d_prep %>%
    # Group by the main, x-axis, and (if provided) faceting variables
    group_by(
      .data[[group_var]],
      .data[[x_var]],
      if (!is.null(facet_by)) .data[[facet_by]]
    ) %>%
    summarise(
      med     = median(median, na.rm = TRUE),
      ymin    = median(lwr_95, na.rm = TRUE),
      ymax    = median(upr_95, na.rm = TRUE),
      .groups = "drop"
    )
  
  # --- 5. Create the plot ---
  p <- ggplot(
    d_summary,
    aes(
      x = .data[[x_var]], y = med,
      colour = .data[[group_var]], fill = .data[[group_var]], group = .data[[group_var]]
    )
  ) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax), alpha = 0.25, colour = NA) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    scale_x_continuous(breaks = sort(unique(pull(d_summary, .data[[x_var]])))) +
    labs(
      x        = "Months post-transplant",
      y        = glue("{n_boot_label} Hill diversity ({hill_order})"),
      colour   = as_label(group_var), # as_label creates a clean title
      fill     = as_label(group_var)
    ) +
    scale_color_viridis(discrete = TRUE) + 
    scale_fill_viridis(discrete = TRUE) + 
    .dmrTheme()
  
  # --- 6. Add faceting using the correct ggplot2 syntax ---
  if (!is.null(facet_by)) {
    
    colnames(d_summary)[grep("is.null", colnames(d_summary))] <- facet_by
    
    if (is.null(levels)) {
      d_summary[[facet_by]] <- factor(d_summary[[facet_by]], 
                                      levels = sort(unique(d_summary[[facet_by]])))
    } else {
      if (all(levels %in% d_summary[[facet_by]])) {
        d_summary[[facet_by]] <- factor(d_summary[[facet_by]], levels = levels)
      } else {
        message("Not all levels are in the facet_by column, ordering alphabetically")
        d_summary[[facet_by]] <- factor(d_summary[[facet_by]], 
                                        levels = sort(unique(d_summary[[facet_by]])))
      }
    }
    
    p <- p + facet_wrap(~ d_summary[[facet_by]])
  }
  
  return(p)
}
