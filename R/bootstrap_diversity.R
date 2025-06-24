bootstrap_diversity <- function(rep_list,
                                seq_col,
                                count_col = "count",
                                qs = c(0, 1, 2),
                                n_boot = 500L,
                                rarefy_to = NULL,
                                s_param = 0.30,
                                return_dist = FALSE) {
  
  # ---------------------------------------------------------------------------
  # 1. Input Validation and Checks
  # ---------------------------------------------------------------------------
  stopifnot(is.list(rep_list), length(rep_list) > 0)
  stopifnot(is.character(seq_col), length(seq_col) == 1)
  stopifnot(is.character(count_col), length(count_col) == 1)
  
  # Check that required columns exist in all repertoires
  for (rep_name in names(rep_list)) {
    if (!seq_col %in% names(rep_list[[rep_name]])) {
      stop("Sequence column '", seq_col, "' missing in repertoire: ", rep_name)
    }
    if (!count_col %in% names(rep_list[[rep_name]])) {
      stop("Count column '", count_col, "' missing in repertoire: ", rep_name)
    }
  }
  
  # Determine rarefaction depth if not specified
  if (is.null(rarefy_to)) {
    total_counts <- sapply(rep_list, function(df) sum(df[[count_col]]))
    rarefy_to <- min(total_counts)
    message("`rarefy_to` not set. Using smallest repertoire size: ", rarefy_to)
  }
  
  # ---------------------------------------------------------------------------
  # 2. Internal Helper Functions
  # ---------------------------------------------------------------------------
  
  # Calculates the full similarity matrix (Z) for a set of sequences.
  .calculate_similarity_matrix <- function(sequences) {
    Z_matrix <- outer(
      sequences,
      sequences,
      FUN = Vectorize(function(s1, s2) {
        s_param^adist(s1, s2)
      })
    )
    return(Z_matrix)
  }
  
  # Calculates diversity for a given frequency vector 'p', matrix 'Z', and order 'q'.
  .calculate_diversity_q <- function(p, Z, q) {
    if (is.null(dim(p))) p <- matrix(p, ncol = 1)
    Zp <- Z %*% p
    
    if (q == 1) {
      Zp[Zp == 0] <- .Machine$double.eps
      return(as.numeric(exp(-sum(p * log(Zp)))))
    } else {
      sum_val <- sum(p * Zp^(q - 1))
      return(as.numeric(sum_val^(1 / (1 - q))))
    }
  }
  
  # ---------------------------------------------------------------------------
  # 3. Main Bootstrap Loop
  # ---------------------------------------------------------------------------
  
  # Use lapply to iterate over each repertoire in the input list.
  all_results <- lapply(names(rep_list), function(rep_name) {
    
    message("Processing: ", rep_name)
    rep_df <- rep_list[[rep_name]]
    
    # Expand the repertoire into a vector of individual sequences for efficient sampling.
    # This is done only once per repertoire.
    expanded_seqs <- rep(rep_df[[seq_col]], times = rep_df[[count_col]])
    
    # Use replicate() to perform the n_boot iterations for this repertoire.
    boot_replicates <- replicate(n_boot, {
      
      # a. Create a bootstrap sample by rarefying.
      boot_sample_seqs <- sample(expanded_seqs, size = rarefy_to, replace = TRUE)
      
      # b. Get unique sequences and frequencies (p vector) from the sample.
      sample_counts <- as.data.frame(table(boot_sample_seqs), stringsAsFactors = FALSE)
      colnames(sample_counts) <- c("seq", "count")
      
      p_vector <- sample_counts$count / sum(sample_counts$count)
      unique_seqs <- sample_counts$seq
      
      # c. Calculate similarity matrices.
      Z_identity <- diag(length(unique_seqs))
      Z_class <- .calculate_similarity_matrix(unique_seqs)
      
      # d. Calculate diversity for all q values for both types.
      sapply(qs, function(q) {
        c(
          Traditional = .calculate_diversity_q(p_vector, Z_identity, q),
          Class = .calculate_diversity_q(p_vector, Z_class, q)
        )
      })
    }, simplify = "array") # Produces a [diversity_type, q, replicate] array
    
    # e. Tidy the results for this repertoire into a long-format data frame.
    results_df <- as.data.frame.table(boot_replicates, responseName = "diversity")
    colnames(results_df)[1:3] <- c("diversity_type", "q_value", "replicate")
    results_df$repertoire <- rep_name
    results_df$q_value <- paste0("q", qs)[as.numeric(results_df$q_value)]
    
    return(results_df)
  })
  
  # ---------------------------------------------------------------------------
  # 4. Final Output Formatting
  # ---------------------------------------------------------------------------
  
  # Combine results from all repertoires into one data frame.
  final_results_long <- do.call(rbind, all_results)
  
  if (return_dist) {
    # Return the full distribution if requested.
    return(tibble::as_tibble(final_results_long))
    
  } else {
    # Otherwise, calculate and return summary statistics.
    summary_stats <- final_results_long %>%
      group_by(repertoire, diversity_type, q_value) %>%
      summarize(
        mean = mean(diversity),
        median = median(diversity),
        sd = sd(diversity),
        lwr_95 = quantile(diversity, 0.025, na.rm = TRUE),
        upr_95 = quantile(diversity, 0.975, na.rm = TRUE),
        .groups = "drop"
      )
    return(summary_stats)
  }
}
