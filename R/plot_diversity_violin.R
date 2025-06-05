plot_diversity_violin <- function(data,
                                  hill_order   = "q0",
                                  x_var       = NULL, 
                                  levels      = NULL, 
                                  filter_var  = NULL,      
                                  filter_keep = NULL,      
                                  facet_by    = NULL,      
                                  p_method    = "kruskal.test") {
  
  
  ## 1 ─ filter to chosen Hill order -----------------------------------------
  d <- data %>%
    # Filter for the specified Hill order
    filter(hill_order == {{ hill_order }})
  
  
  ## 2 ─ optional sub-setting on another variable (time, etc.) ---------------
  if (!is.null(filter_keep)) {
    d <- d %>% filter(.data[[filter_var]] %in% filter_keep)
  }
  
  ## 3 ─ remove rows where x_var is NA ---------------------------------------
  d <- d %>% filter(!is.na(.data[[x_var]]))
  
  ## 4 ─ make the grouping variable a factor in display order ----------------
  if(is.null(levels)) {
    d <- d %>% mutate(.x_fac = factor(.data[[x_var]], levels = sort(unique(.data[[x_var]]))))
  } else {
    if(all(levels %in% d[,x_var])) {
      d <- d %>% mutate(.x_fac = factor(.data[[x_var]], levels = levels))
    } else {
      message("Not all levels are in the x_var, ordering aplabetically")
      d <- d %>% mutate(.x_fac = factor(.data[[x_var]], levels = sort(unique(.data[[x_var]]))))
    }
  }
  
  ## 5 ─ build comparison list (may be empty) --------------------------------
  levs <- levels(d$.x_fac)
  cmp_list <- utils::combn(levels(d$.x_fac), 2, simplify = FALSE)
  
  ## 6 ─ base plot -----------------------------------------------------------
  p <- ggplot(d, aes(x = .x_fac, y = median, fill = .x_fac)) +
    geom_violin(alpha = .4) +
    geom_boxplot(width = .10, outlier.shape = NA) +
    scale_fill_viridis_d(guide = "none") +
    labs(x = x_var,
         y = glue("Hill diversity ({hill_order})")) +
    .dmrTheme()
  
  ## 7 ─ add Stats -----------------------------------------------------------
  p <- p + 
        stat_compare_means(data         = d,          
                           comparisons  = cmp_list,
                           bracket.size = 0.4,
                           hide.ns      = hide_ns) 
  
  # Calculating placement of overall stat
  build <- ggplot_build(p)
  label_y_global <- max(build$layout$panel_params[[1]]$y.range)
  
  p <- p +
        stat_compare_means(data        = d,           
                           method      = p_method,
                           label.y     = label_y_global)
  
  ## 8 ─ facet (if specified) --------------------------------------------------
  if (!is.null(facet_by)) {
    p <- p + facet_wrap(vars(.data[[facet_by]]))
  }
  
  p
}
