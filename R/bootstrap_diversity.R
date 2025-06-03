bootstrap_diversity <- function(rep_list,
                                column         = "count",   
                                metric         = "shannon",     
                                n_boot         = 1000L,         
                                return_dist    = FALSE) {
  stopifnot(is.list(rep_list), length(rep_list) > 0)
  
  # 1. Resolve the diversity function
  metric_fun <- 
    if (is.character(metric)) {
      .div.registry[[metric]] %||% 
        stop("Unknown metric ‘", metric, "’.")
    } else if (is.function(metric)) {
      metric
    } else {
      stop("`metric` must be a function or a name in `.div.registry`.")
    }
  
  # 2. Basic checks and repertoire sizes
  has_col <- vapply(rep_list, \(x) column %in% names(x), logical(1))
  if (!all(has_col)) {
    bad <- paste(names(rep_list)[!has_col], collapse = ", ")
    stop("Column ‘", column, "’ missing in: ", bad)
  }
  
  n_obs   <- vapply(rep_list, nrow, integer(1))
  min_n   <- min(n_obs)                         # rarefaction depth
  n_reps  <- length(rep_list)
  
  # 3. Internal helper – *draw without materialising* each row 
  boot_one <- function(tbl) {
    ## Pre-tabulate to avoid sampling the full vector every time
    tab  <- table(tbl[[column]])
    keys <- names(tab)
    p    <- as.numeric(tab)
    
    vapply(seq_len(n_boot), function(i) {
      samp <- sample(keys, size = min_n, replace = TRUE, prob = p)
      metric_fun(as.numeric(table(samp)))
    }, numeric(1))
  }
  draws   <- lapply(rep_list, boot_one)
  
  # 4. Tidy output
  if (return_dist) {
    tibble::tibble(
      repertoire = rep(names(rep_list), each = n_boot),
      replicate  = rep(seq_len(n_boot),  times = n_reps),
      diversity  = unlist(draws, use.names = FALSE)
    )
  } else {
    tibble::tibble(
      repertoire = names(rep_list),
      n_obs      = n_obs,
      rarefy_to  = min_n,
      mean       = vapply(draws, mean,    numeric(1)),
      median     = vapply(draws, median,  numeric(1)),
      sd         = vapply(draws, sd,      numeric(1)),
      lwr_95     = vapply(draws, \(x) quantile(x, .025), numeric(1)),
      upr_95     = vapply(draws, \(x) quantile(x, .975), numeric(1))
    )
  }
}
