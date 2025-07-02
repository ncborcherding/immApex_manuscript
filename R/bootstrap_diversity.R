# -----------------------------------------------------------------------------
# C++ Source Code for On-the-Fly Zp Vector Calculation
# -----------------------------------------------------------------------------
# This C++ code calculates the (Zp) vector directly without creating the
# full similarity matrix. 

cpp_code_zp <- '
#include <Rcpp.h>
#include <string>
#include <vector>
#include <cmath> // For std::pow

// Basic Levenshtein distance function. For this to be truly fast on huge
// datasets, this part could also be optimized, but it is a robust start.
static inline int levenshtein_dist(const std::string &s1, const std::string &s2) {
    const std::size_t len1 = s1.size(), len2 = s2.size();
    std::vector<int> col(len2 + 1), prevCol(len2 + 1);

    for (std::size_t i = 0; i < prevCol.size(); i++) {
        prevCol[i] = i;
    }

    for (std::size_t i = 0; i < len1; i++) {
        col[0] = i + 1;
        for (std::size_t j = 0; j < len2; j++) {
            col[j + 1] = std::min({ prevCol[j + 1] + 1, col[j] + 1, prevCol[j] + (s1[i] == s2[j] ? 0 : 1) });
        }
        prevCol = col;
    }
    return prevCol[len2];
}

// [[Rcpp::export]]
Rcpp::NumericVector calculate_zp_cpp(Rcpp::CharacterVector unique_seqs,
                                     Rcpp::NumericVector p_vector,
                                     double s_param) {
    int n = unique_seqs.size();
    std::vector<std::string> seqs(n);
    for(int i = 0; i < n; ++i) {
        seqs[i] = Rcpp::as<std::string>(unique_seqs[i]);
    }

    Rcpp::NumericVector zp_vector(n);

    // This can be parallelized with OpenMP for an even greater speed boost
    // by adding #include <omp.h> and #pragma omp parallel for
    for (int i = 0; i < n; ++i) {
        double zp_i = 0.0;
        for (int j = 0; j < n; ++j) {
            int dist = levenshtein_dist(seqs[i], seqs[j]);
            double similarity = std::pow(s_param, dist);
            zp_i += similarity * p_vector[j];
        }
        zp_vector[i] = zp_i;
    }

    return zp_vector;
}
'

# Compile the C++ code on the fly. 
sourceCpp(code = cpp_code_zp)



bootstrap_diversity <- function(rep_list,
                                seq_col,
                                count_col = "count",
                                qs = c(0, 1, 2),
                                n_boot = 500L,
                                rarefy_to = NULL,
                                s_param = 0.30,
                                return_dist = FALSE) {
  
  # --- Input Validation and Setup ---
  stopifnot(is.list(rep_list), length(rep_list) > 0)
  if (is.null(rarefy_to)) {
    total_counts <- sapply(rep_list, function(df) sum(df[[count_col]]))
    rarefy_to <- min(total_counts)
    message("`rarefy_to` not set. Using smallest repertoire size: ", rarefy_to)
  }
  
  .calculate_traditional_diversity_q <- function(p, q) {
    if (q == 1) {
      p_nonzero <- p[p > 0]
      return(exp(-sum(p_nonzero * log(p_nonzero))))
    } else {
      return(sum(p^q)^(1 / (1 - q)))
    }
  }
  
  .calculate_class_diversity_q <- function(p, Zp, q) {
    if (q == 1) {
      Zp[Zp == 0] <- .Machine$double.eps
      return(as.numeric(exp(-sum(p * log(Zp)))))
    } else {
      sum_val <- sum(p * Zp^(q - 1))
      return(as.numeric(sum_val^(1 / (1 - q))))
    }
  }
  
  # --- Main Loop Over Repertoires ---
  all_results <- lapply(names(rep_list), function(rep_name) {
    
    message("--- Processing repertoire: ", rep_name, " ---")
    rep_df <- rep_list[[rep_name]]
    
    # Efficiently get probabilities for sampling unique sequences
    orig_probs <- rep_df[[count_col]] / sum(rep_df[[count_col]])
    unique_seqs_orig <- rep_df[[seq_col]]
    
    message("Running ", n_boot, " bootstrap replicates...")
    boot_replicates <- replicate(n_boot, {
      
      # i. EFFICIENT bootstrap sampling using probabilities
      boot_indices <- sample.int(n = length(unique_seqs_orig),
                                 size = rarefy_to,
                                 replace = TRUE,
                                 prob = orig_probs)
      
      # Get counts and sequences for the bootstrap sample
      boot_counts_table <- table(boot_indices)
      
      # Match sampled indices back to original sequences
      sampled_indices <- as.numeric(names(boot_counts_table))
      unique_seqs_in_sample <- unique_seqs_orig[sampled_indices]
      sample_counts <- as.numeric(boot_counts_table)
      
      # ii. Calculate proportion vector
      p_vector <- sample_counts / rarefy_to
      
      # iii. Calculate Traditional Diversity 
      trad_divs <- vapply(qs, function(q) .calculate_traditional_diversity_q(p_vector, q), numeric(1))
      
      # iv. Calculate Class Diversity 
      Zp_vector <- calculate_zp_cpp(unique_seqs_in_sample, p_vector, s_param)
      class_divs <- vapply(qs, function(q) .calculate_class_diversity_q(p_vector, Zp_vector, q), numeric(1))
      
      # v. Combine results for this replicate.
      rbind(Traditional = trad_divs, Class = class_divs)
    }, simplify = "array")
    
    # Tidy results...
    results_df <- as.data.frame.table(boot_replicates, responseName = "diversity")
    colnames(results_df)[1:3] <- c("diversity_type", "q_idx", "replicate")
    results_df$repertoire <- rep_name
    results_df$q_value <- paste0("q", qs[as.numeric(results_df$q_idx)])
    results_df$q_idx <- NULL
    
    return(results_df)
  })
  
  # --- Final Output Formatting ---
  final_results_long <- do.call(rbind, all_results)
  message("\n--- Bootstrap analysis complete ---")
  
  if (return_dist) {
    return(tibble::as_tibble(final_results_long))
  } else {
    # Ensure dplyr is loaded
    if (!requireNamespace("dplyr", quietly = TRUE)) {
      stop("Package 'dplyr' needed for summarization. Please install it.")
    }
    summary_stats <- final_results_long %>%
      dplyr::group_by(repertoire, diversity_type, q_value) %>%
      dplyr::summarize(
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
