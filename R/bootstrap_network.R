# ──────────────────────────────────────────────────────────────────────────────
#  Helper: default network metrics
# ──────────────────────────────────────────────────────────────────────────────
net_stats_default <- function(edges, directed = FALSE) {
  g <- igraph::graph_from_data_frame(edges, directed = directed)
  
  # local measures ------------------------------------------------------------
  deg  <- igraph::degree(g)
  btwn <- igraph::betweenness(g)
  lcc  <- igraph::transitivity(g, type = "local")
  
  # helper to replace NaN with NA
  fix_nan <- \(x) { x[is.nan(x)] <- NA_real_; x }
  
  lcc <- fix_nan(lcc)
  
  tibble::tibble(
    n_vert  = igraph::vcount(g),
    n_edge  = igraph::ecount(g),
    density = igraph::edge_density(g, loops = FALSE),
    
    mean_degree = mean(deg),
    sd_degree   = sd(deg),
    
    mean_btwn = mean(btwn),
    sd_btwn   = sd(btwn),
    
    mean_clust_coef = if (all(is.na(lcc))) NA_real_ else mean(lcc, na.rm = TRUE),
    sd_clust_coef   = if (all(is.na(lcc))) NA_real_ else sd(lcc,  na.rm = TRUE),
    
    avg_path_len = if (igraph::ecount(g) > 0) igraph::mean_distance(g) else NA_real_,
    diameter     = if (igraph::ecount(g) > 0) igraph::diameter(g)      else NA_integer_,
    
    n_comp          = igraph::components(g)$no,
    giant_comp_frac = max(igraph::components(g)$csize) / igraph::vcount(g)
  )
}


# ──────────────────────────────────────────────────────────────────────────────
#  Bootstrap network summary
# ──────────────────────────────────────────────────────────────────────────────
bootstrap_network <- function(rep_list,
                              n_boot      = 100L,
                              seq_col     = "aminoAcid",
                              v_col       = "v",
                              filter.v    = TRUE,
                              stats_fun   = net_stats_default,
                              return_dist = FALSE) {
  
  stopifnot(is.list(rep_list), length(rep_list) > 0)
  
  ## Rarefaction depth
  n_obs  <- vapply(rep_list, nrow, integer(1))
  min_n  <- min(n_obs)
  n_reps <- length(rep_list)
  
  ## One bootstrap for one repertoire -----------------------------------------
  boot_one <- function(tbl) {
    replicate(n_boot, {
      ## 1. draw with replacement
      sub <- tbl[sample.int(nrow(tbl), size = min_n, replace = TRUE), , drop = FALSE]
      
      ## 2. build edge list
      el  <- buildNetwork(sub,
                          seq_col  = seq_col,
                          v_col    = v_col,
                          filter.v = filter.v)
      
      ## 3. compute metrics
      stats_fun(el)
    }, simplify = FALSE) |>
      dplyr::bind_rows()
  }
  
  draws <- lapply(rep_list, boot_one)
  
  ## --------------------------------------------------------------------------
  ## Output
  ## --------------------------------------------------------------------------
  if (return_dist) {
    ## long-format distribution (one row per replicate × repertoire × metric)
    purrr::imap_dfr(draws, \(df, nm) dplyr::mutate(df,
                                                   repertoire = nm,
                                                   replicate  = seq_len(nrow(df))))
  } else {
    ## classical collapsed summary (one row per repertoire)
    purrr::imap_dfr(draws, \(df, nm) {
      df |>
        dplyr::summarise(
          dplyr::across(
            where(is.numeric),
            list(
              mean   = mean,
              median = median,
              sd     = sd,
              lwr_95 = \(x) quantile(x, .025, na.rm = TRUE),
              upr_95 = \(x) quantile(x, .975, na.rm = TRUE)
            ),
            .names = "{.col}_{.fn}"
          ),
          .groups = "drop"
        ) |>
        dplyr::mutate(
          repertoire = nm,
          n_obs      = n_obs[[nm]],
          rarefy_to  = min_n,
          .before = 1          # keep the ID columns at the front
        )
    })
  }
}
