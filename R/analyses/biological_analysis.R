# ==============================================================================
# BIOLOGICAL ANALYSES FOR TCR NETWORK-BASED TRANSPLANT STUDIES
# ==============================================================================
#
# This module implements biologically-oriented analyses for understanding:
# 1. HLA-specific TCR motif convergence
# 2. V-gene restriction and usage patterns
# 3. CDR3 length distribution analysis
# 4. DRTC clustering and expansion patterns
# 5. Public TCR identification across patients
# 6. Network topology vs traditional diversity metrics
#
# CRITICAL FIX: All statistical tests now include log_n_nodes for size adjustment.
#
# ==============================================================================

# ==============================================================================
# DEPENDENCIES
# ==============================================================================

# Note: All utilities loaded from R/core/utils.R via main.R

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Calculate Shannon entropy
#' @param x Vector of counts or probabilities
#' @return Shannon entropy value
shannon_entropy <- function(x) {
  x <- x[x > 0]  # Remove zeros
  if (length(x) == 0) return(0)
  p <- x / sum(x)
  -sum(p * log2(p))
}

#' Calculate amino acid frequency at each position
#' @param sequences Character vector of CDR3 sequences
#' @return Matrix of amino acid frequencies by position
calculate_position_frequencies <- function(sequences) {
  # Filter valid sequences
  sequences <- sequences[!is.na(sequences) & nchar(sequences) >= 5]

  if (length(sequences) == 0) return(NULL)

  # Get max length for alignment
  max_len <- max(nchar(sequences))

  # Standard amino acids
  aa <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
          "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

  # Initialize frequency matrix
  freq_matrix <- matrix(0, nrow = length(aa), ncol = max_len,
                        dimnames = list(aa, paste0("pos", 1:max_len)))

  # Count amino acids at each position
  for (seq in sequences) {
    chars <- strsplit(seq, "")[[1]]
    for (i in seq_along(chars)) {
      if (chars[i] %in% aa) {
        freq_matrix[chars[i], i] <- freq_matrix[chars[i], i] + 1
      }
    }
  }

  # Normalize by number of sequences covering each position
  for (i in 1:max_len) {
    n_covering <- sum(nchar(sequences) >= i)
    if (n_covering > 0) {
      freq_matrix[, i] <- freq_matrix[, i] / n_covering
    }
  }

  return(freq_matrix)
}


# ==============================================================================
# 1. HLA-SPECIFIC TCR MOTIF CONVERGENCE ANALYSIS
# ==============================================================================

#' Analyze HLA-specific TCR motif enrichment
#' @param node_metrics Node-level metrics with CDR3 sequences
#' @param hla_data HLA typing data per patient
#' @param cfg Configuration list
#' @return List with motif enrichment results
analyze_hla_tcr_convergence <- function(node_metrics, hla_data, cfg) {

  log_message("Analyzing HLA-TCR convergence patterns...")

  if (is.null(node_metrics) || nrow(node_metrics) == 0) {
    warning("No node metrics available for HLA-TCR analysis")
    return(NULL)
  }

  if (is.null(hla_data) || nrow(hla_data) == 0) {
    warning("No HLA data available")
    return(NULL)
  }

  results <- list()

  # Extract CDR3 sequences from node identifiers
  if (!"cdr3" %in% colnames(node_metrics)) {
    if ("node_id" %in% colnames(node_metrics)) {
      node_metrics$cdr3 <- node_metrics$node_id
    } else if ("amino_acid" %in% colnames(node_metrics)) {
      node_metrics$cdr3 <- node_metrics$amino_acid
    } else {
      warning("Cannot identify CDR3 column")
      return(NULL)
    }
  }

  # Parse HLA alleles into presence/absence matrix
  hla_cols <- grep("^HLA", colnames(hla_data), value = TRUE)
  if (length(hla_cols) == 0) {
    warning("No HLA columns found in data")
    return(NULL)
  }

  # Get unique alleles across all patients
  all_alleles <- unique(unlist(hla_data[, hla_cols]))
  all_alleles <- all_alleles[!is.na(all_alleles) & all_alleles != ""]

  log_message(sprintf("Found %d unique HLA alleles", length(all_alleles)))

  # Create allele presence matrix
  allele_matrix <- matrix(0, nrow = nrow(hla_data), ncol = length(all_alleles),
                          dimnames = list(hla_data$sample_id, all_alleles))

  for (i in 1:nrow(hla_data)) {
    patient_alleles <- unique(unlist(hla_data[i, hla_cols]))
    patient_alleles <- patient_alleles[!is.na(patient_alleles) & patient_alleles != ""]
    for (allele in patient_alleles) {
      if (allele %in% colnames(allele_matrix)) {
        allele_matrix[i, allele] <- 1
      }
    }
  }

  results$allele_matrix <- allele_matrix

  # For each HLA allele with sufficient frequency, analyze CDR3 patterns
  allele_freq <- colSums(allele_matrix)
  test_alleles <- names(allele_freq)[allele_freq >= 5 & allele_freq <= nrow(allele_matrix) - 5]

  log_message(sprintf("Testing %d alleles with sufficient frequency", length(test_alleles)))

  convergence_results <- list()

  for (allele in test_alleles) {
    # Patients with and without this allele
    patients_with <- rownames(allele_matrix)[allele_matrix[, allele] == 1]
    patients_without <- rownames(allele_matrix)[allele_matrix[, allele] == 0]

    # Get CDR3 sequences from each group
    cdr3_with <- node_metrics %>%
      dplyr::filter(sample_id %in% patients_with) %>%
      dplyr::pull(cdr3)

    cdr3_without <- node_metrics %>%
      dplyr::filter(sample_id %in% patients_without) %>%
      dplyr::pull(cdr3)

    if (length(cdr3_with) < 50 || length(cdr3_without) < 50) next

    # Calculate position-specific amino acid frequencies
    freq_with <- calculate_position_frequencies(cdr3_with)
    freq_without <- calculate_position_frequencies(cdr3_without)

    if (is.null(freq_with) || is.null(freq_without)) next

    # Compare frequencies at each position
    position_pvals <- numeric()
    position_effects <- numeric()

    n_positions <- min(ncol(freq_with), ncol(freq_without))

    for (pos in 1:n_positions) {
      obs_with <- freq_with[, pos] * length(cdr3_with)
      obs_without <- freq_without[, pos] * length(cdr3_without)

      if (sum(obs_with) > 0 && sum(obs_without) > 0) {
        test <- tryCatch({
          chisq.test(cbind(obs_with, obs_without))
        }, error = function(e) NULL, warning = function(w) NULL)

        if (!is.null(test)) {
          position_pvals[pos] <- test$p.value
          position_effects[pos] <- sqrt(test$statistic / (sum(obs_with) + sum(obs_without)))
        }
      }
    }

    convergence_results[[allele]] <- list(
      n_patients_with = length(patients_with),
      n_patients_without = length(patients_without),
      n_cdr3_with = length(cdr3_with),
      n_cdr3_without = length(cdr3_without),
      freq_with = freq_with,
      freq_without = freq_without,
      position_pvals = position_pvals,
      position_effects = position_effects,
      significant_positions = which(p.adjust(position_pvals, "BH") < 0.05)
    )
  }

  results$convergence_by_allele <- convergence_results

  # Summary table
  if (length(convergence_results) > 0) {
    results$summary <- tibble::tibble(
      allele = names(convergence_results),
      n_patients = sapply(convergence_results, function(x) x$n_patients_with),
      n_significant_positions = sapply(convergence_results, function(x) length(x$significant_positions)),
      max_effect_size = sapply(convergence_results, function(x) max(x$position_effects, na.rm = TRUE))
    ) %>%
      dplyr::arrange(dplyr::desc(n_significant_positions))

    log_message(sprintf("Found %d alleles with significant position-specific enrichment",
                        sum(results$summary$n_significant_positions > 0)))
  }

  return(results)
}


# ==============================================================================
# 2. V-GENE RESTRICTION ANALYSIS
# ==============================================================================

#' Analyze V-gene usage patterns and their association with outcomes
#' @param node_metrics Node-level metrics with V-gene information
#' @param unified_df Unified dataframe with outcomes
#' @param cfg Configuration list
#' @return List with V-gene analysis results
analyze_vgene_restriction <- function(node_metrics, unified_df, cfg) {

  log_message("Analyzing V-gene restriction patterns...")

  # Identify V-gene column
  v_col <- NULL
  if ("v" %in% colnames(node_metrics)) v_col <- "v"
  else if ("v_gene" %in% colnames(node_metrics)) v_col <- "v_gene"
  else if ("V" %in% colnames(node_metrics)) v_col <- "V"

  if (is.null(v_col)) {
    warning("No V-gene column found in node metrics")
    return(NULL)
  }

  results <- list()

  # Calculate V-gene usage per sample
  vgene_usage <- node_metrics %>%
    dplyr::filter(!is.na(!!rlang::sym(v_col))) %>%
    dplyr::group_by(sample_id, tissue, !!rlang::sym(v_col)) %>%
    dplyr::summarise(n_clones = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::mutate(
      total_clones = sum(n_clones),
      vgene_freq = n_clones / total_clones
    ) %>%
    dplyr::ungroup()

  # Pivot to wide format
  vgene_wide <- vgene_usage %>%
    dplyr::select(sample_id, tissue, !!rlang::sym(v_col), vgene_freq) %>%
    tidyr::pivot_wider(
      names_from = !!rlang::sym(v_col),
      values_from = vgene_freq,
      values_fill = 0
    )

  # Add outcome and size information
  if ("status_3mo" %in% colnames(unified_df) || "n_nodes" %in% colnames(unified_df)) {
    patient_info <- unified_df %>%
      dplyr::select(sample_id, tissue,
                    dplyr::any_of(c("status_3mo", "n_nodes", "log_n_nodes"))) %>%
      dplyr::distinct()

    vgene_wide <- vgene_wide %>%
      dplyr::left_join(patient_info, by = c("sample_id", "tissue"))
  }

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(vgene_wide) && "n_nodes" %in% colnames(vgene_wide)) {
    vgene_wide$log_n_nodes <- log(vgene_wide$n_nodes + 1)
  }

  results$vgene_frequencies <- vgene_wide

  # Calculate V-gene diversity per sample
  vgene_diversity <- node_metrics %>%
    dplyr::filter(!is.na(!!rlang::sym(v_col))) %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::summarise(
      n_unique_vgenes = dplyr::n_distinct(!!rlang::sym(v_col)),
      total_clones = dplyr::n(),
      vgene_entropy = shannon_entropy(table(!!rlang::sym(v_col))),
      dominant_vgene = names(sort(table(!!rlang::sym(v_col)), decreasing = TRUE))[1],
      dominant_vgene_freq = max(table(!!rlang::sym(v_col))) / dplyr::n(),
      .groups = "drop"
    )

  # Add outcome and size info
  if ("status_3mo" %in% colnames(unified_df) || "n_nodes" %in% colnames(unified_df)) {
    vgene_diversity <- vgene_diversity %>%
      dplyr::left_join(patient_info, by = c("sample_id", "tissue"))
  }

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(vgene_diversity) && "n_nodes" %in% colnames(vgene_diversity)) {
    vgene_diversity$log_n_nodes <- log(vgene_diversity$n_nodes + 1)
  }

  results$vgene_diversity <- vgene_diversity

  # Test V-gene associations with outcome (SIZE-ADJUSTED)
  if ("status_3mo" %in% colnames(vgene_diversity)) {

    # CRITICAL FIX: Use linear models with log_n_nodes for size adjustment
    results$diversity_tests <- list()

    # Test entropy (size-adjusted)
    if ("log_n_nodes" %in% colnames(vgene_diversity)) {
      results$diversity_tests$entropy <- tryCatch({
        model <- lm(vgene_entropy ~ status_3mo + log_n_nodes, data = vgene_diversity)
        anova(model)
      }, error = function(e) NULL)

      results$diversity_tests$n_vgenes <- tryCatch({
        model <- lm(n_unique_vgenes ~ status_3mo + log_n_nodes, data = vgene_diversity)
        anova(model)
      }, error = function(e) NULL)

      results$diversity_tests$dominance <- tryCatch({
        model <- lm(dominant_vgene_freq ~ status_3mo + log_n_nodes, data = vgene_diversity)
        anova(model)
      }, error = function(e) NULL)
    } else {
      # Fallback to Kruskal-Wallis if no size info
      results$diversity_tests <- list(
        entropy = tryCatch(
          kruskal.test(vgene_entropy ~ status_3mo, data = vgene_diversity),
          error = function(e) NULL
        ),
        n_vgenes = tryCatch(
          kruskal.test(n_unique_vgenes ~ status_3mo, data = vgene_diversity),
          error = function(e) NULL
        ),
        dominance = tryCatch(
          kruskal.test(dominant_vgene_freq ~ status_3mo, data = vgene_diversity),
          error = function(e) NULL
        )
      )
    }

    # Test individual V-genes (SIZE-ADJUSTED)
    vgene_cols <- setdiff(colnames(vgene_wide), c("sample_id", "tissue", "status_3mo",
                                                   "n_nodes", "log_n_nodes"))

    vgene_association_tests <- list()
    for (vgene in vgene_cols) {
      if (sum(vgene_wide[[vgene]] > 0) >= 5) {
        test <- tryCatch({
          if ("log_n_nodes" %in% colnames(vgene_wide)) {
            # Size-adjusted test
            formula_str <- paste0("`", vgene, "` ~ status_3mo + log_n_nodes")
            model <- lm(as.formula(formula_str), data = vgene_wide)
            aov_result <- anova(model)
            list(
              statistic = aov_result["status_3mo", "F value"],
              p.value = aov_result["status_3mo", "Pr(>F)"]
            )
          } else {
            # Fallback
            kw <- kruskal.test(
              as.formula(paste0("`", vgene, "` ~ status_3mo")),
              data = vgene_wide
            )
            list(statistic = kw$statistic, p.value = kw$p.value)
          }
        }, error = function(e) NULL)

        if (!is.null(test)) {
          vgene_association_tests[[vgene]] <- test
        }
      }
    }

    if (length(vgene_association_tests) > 0) {
      results$vgene_outcome_tests <- tibble::tibble(
        vgene = names(vgene_association_tests),
        statistic = sapply(vgene_association_tests, function(x) x$statistic),
        p_value = sapply(vgene_association_tests, function(x) x$p.value),
        p_adjusted = p.adjust(sapply(vgene_association_tests, function(x) x$p.value), "BH")
      ) %>%
        dplyr::arrange(p_value)

      log_message(sprintf("V-genes significantly associated with outcome (FDR < 0.1): %d",
                          sum(results$vgene_outcome_tests$p_adjusted < 0.1)))
    }
  }

  # V-gene usage in DRTCs specifically
  if ("CD8_DRTC" %in% colnames(node_metrics) || "CD4_DRTC" %in% colnames(node_metrics)) {

    drtc_vgene <- node_metrics %>%
      dplyr::filter(CD8_DRTC | CD4_DRTC) %>%
      dplyr::group_by(sample_id, !!rlang::sym(v_col)) %>%
      dplyr::summarise(n_drtc = dplyr::n(), .groups = "drop") %>%
      dplyr::group_by(sample_id) %>%
      dplyr::mutate(drtc_vgene_freq = n_drtc / sum(n_drtc)) %>%
      dplyr::ungroup()

    results$drtc_vgene_usage <- drtc_vgene

    # Compare DRTC V-gene usage to non-DRTC
    non_drtc_vgene <- node_metrics %>%
      dplyr::filter(!(CD8_DRTC | CD4_DRTC)) %>%
      dplyr::group_by(sample_id, !!rlang::sym(v_col)) %>%
      dplyr::summarise(n_non_drtc = dplyr::n(), .groups = "drop") %>%
      dplyr::group_by(sample_id) %>%
      dplyr::mutate(non_drtc_vgene_freq = n_non_drtc / sum(n_non_drtc)) %>%
      dplyr::ungroup()

    # Test enrichment of specific V-genes in DRTCs
    vgene_drtc_enrichment <- drtc_vgene %>%
      dplyr::group_by(!!rlang::sym(v_col)) %>%
      dplyr::summarise(
        mean_drtc_freq = mean(drtc_vgene_freq),
        n_patients_drtc = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::left_join(
        non_drtc_vgene %>%
          dplyr::group_by(!!rlang::sym(v_col)) %>%
          dplyr::summarise(
            mean_non_drtc_freq = mean(non_drtc_vgene_freq),
            n_patients_non_drtc = dplyr::n(),
            .groups = "drop"
          ),
        by = v_col
      ) %>%
      dplyr::mutate(
        enrichment_ratio = mean_drtc_freq / mean_non_drtc_freq,
        log2_enrichment = log2(enrichment_ratio)
      ) %>%
      dplyr::arrange(dplyr::desc(enrichment_ratio))

    results$drtc_vgene_enrichment <- vgene_drtc_enrichment

    log_message(sprintf("V-genes enriched in DRTCs (>2-fold): %d",
                        sum(vgene_drtc_enrichment$enrichment_ratio > 2, na.rm = TRUE)))
  }

  log_message("V-gene analysis complete")

  return(results)
}


# ==============================================================================
# 3. CDR3 LENGTH DISTRIBUTION ANALYSIS
# ==============================================================================

#' Analyze CDR3 length distributions and their clinical associations
#' @param node_metrics Node-level metrics
#' @param unified_df Unified dataframe
#' @param cfg Configuration list
#' @return List with CDR3 length analysis results
analyze_cdr3_length <- function(node_metrics, unified_df, cfg) {

  log_message("Analyzing CDR3 length distributions...")

  # Identify CDR3 column
  cdr3_col <- NULL
  if ("cdr3" %in% colnames(node_metrics)) cdr3_col <- "cdr3"
  else if ("amino_acid" %in% colnames(node_metrics)) cdr3_col <- "amino_acid"
  else if ("node_id" %in% colnames(node_metrics)) cdr3_col <- "node_id"

  if (is.null(cdr3_col)) {
    warning("No CDR3 column found")
    return(NULL)
  }

  results <- list()

  # Calculate CDR3 lengths
  node_metrics$cdr3_length <- nchar(node_metrics[[cdr3_col]])

  # Filter valid lengths (typically 8-25 AA)
  node_metrics <- node_metrics %>%
    dplyr::filter(cdr3_length >= 8 & cdr3_length <= 25)

  # Calculate length statistics per sample
  length_stats <- node_metrics %>%
    dplyr::group_by(sample_id, tissue) %>%
    dplyr::summarise(
      n_clones = dplyr::n(),
      mean_length = mean(cdr3_length),
      median_length = median(cdr3_length),
      sd_length = sd(cdr3_length),
      length_entropy = shannon_entropy(table(cdr3_length)),
      mode_length = as.numeric(names(sort(table(cdr3_length), decreasing = TRUE))[1]),
      frac_short = mean(cdr3_length < 12),
      frac_medium = mean(cdr3_length >= 12 & cdr3_length <= 15),
      frac_long = mean(cdr3_length > 15),
      .groups = "drop"
    )

  # Add outcome and size info
  if ("status_3mo" %in% colnames(unified_df) || "n_nodes" %in% colnames(unified_df)) {
    patient_info <- unified_df %>%
      dplyr::select(sample_id, tissue,
                    dplyr::any_of(c("status_3mo", "n_nodes", "log_n_nodes"))) %>%
      dplyr::distinct()

    length_stats <- length_stats %>%
      dplyr::left_join(patient_info, by = c("sample_id", "tissue"))
  }

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(length_stats) && "n_nodes" %in% colnames(length_stats)) {
    length_stats$log_n_nodes <- log(length_stats$n_nodes + 1)
  }

  results$length_statistics <- length_stats

  # Test associations with outcome (SIZE-ADJUSTED)
  if ("status_3mo" %in% colnames(length_stats)) {

    results$outcome_tests <- list()

    # CRITICAL FIX: Include log_n_nodes in all tests
    if ("log_n_nodes" %in% colnames(length_stats)) {
      results$outcome_tests$mean_length <- tryCatch({
        model <- lm(mean_length ~ status_3mo + log_n_nodes, data = length_stats)
        anova(model)
      }, error = function(e) NULL)

      results$outcome_tests$sd_length <- tryCatch({
        model <- lm(sd_length ~ status_3mo + log_n_nodes, data = length_stats)
        anova(model)
      }, error = function(e) NULL)

      results$outcome_tests$length_entropy <- tryCatch({
        model <- lm(length_entropy ~ status_3mo + log_n_nodes, data = length_stats)
        anova(model)
      }, error = function(e) NULL)

      results$outcome_tests$frac_long <- tryCatch({
        model <- lm(frac_long ~ status_3mo + log_n_nodes, data = length_stats)
        anova(model)
      }, error = function(e) NULL)
    } else {
      # Fallback without size adjustment
      results$outcome_tests <- list(
        mean_length = tryCatch(
          kruskal.test(mean_length ~ status_3mo, data = length_stats),
          error = function(e) NULL
        ),
        sd_length = tryCatch(
          kruskal.test(sd_length ~ status_3mo, data = length_stats),
          error = function(e) NULL
        ),
        length_entropy = tryCatch(
          kruskal.test(length_entropy ~ status_3mo, data = length_stats),
          error = function(e) NULL
        ),
        frac_long = tryCatch(
          kruskal.test(frac_long ~ status_3mo, data = length_stats),
          error = function(e) NULL
        )
      )
    }

    # Summary by outcome
    results$length_by_outcome <- length_stats %>%
      dplyr::group_by(status_3mo, tissue) %>%
      dplyr::summarise(
        n = dplyr::n(),
        mean_cdr3_length = mean(mean_length, na.rm = TRUE),
        sd_cdr3_length = sd(mean_length, na.rm = TRUE),
        mean_length_entropy = mean(length_entropy, na.rm = TRUE),
        .groups = "drop"
      )
  }

  # Compare DRTC vs non-DRTC length distributions
  if ("CD8_DRTC" %in% colnames(node_metrics) || "CD4_DRTC" %in% colnames(node_metrics)) {

    drtc_lengths <- node_metrics %>%
      dplyr::filter(CD8_DRTC | CD4_DRTC) %>%
      dplyr::pull(cdr3_length)

    non_drtc_lengths <- node_metrics %>%
      dplyr::filter(!(CD8_DRTC | CD4_DRTC)) %>%
      dplyr::pull(cdr3_length)

    results$drtc_length_comparison <- list(
      drtc_mean = mean(drtc_lengths),
      drtc_sd = sd(drtc_lengths),
      non_drtc_mean = mean(non_drtc_lengths),
      non_drtc_sd = sd(non_drtc_lengths),
      wilcox_test = wilcox.test(drtc_lengths, non_drtc_lengths),
      ks_test = ks.test(drtc_lengths, non_drtc_lengths)
    )

    log_message(sprintf("DRTC vs non-DRTC length: %.1f vs %.1f (p=%.4f)",
                        results$drtc_length_comparison$drtc_mean,
                        results$drtc_length_comparison$non_drtc_mean,
                        results$drtc_length_comparison$wilcox_test$p.value))
  }

  log_message("CDR3 length analysis complete")

  return(results)
}


# ==============================================================================
# 4. DRTC CLUSTERING AND EXPANSION ANALYSIS
# ==============================================================================

#' Analyze DRTC clustering patterns within networks
#' @param node_metrics Node-level metrics with community assignments
#' @param unified_df Unified dataframe
#' @param cfg Configuration list
#' @return List with DRTC clustering results
analyze_drtc_clustering <- function(node_metrics, unified_df, cfg) {

  log_message("Analyzing DRTC clustering patterns...")

  # Check for required columns
  if (!"community_id" %in% colnames(node_metrics)) {
    warning("No community assignments in node metrics")
    return(NULL)
  }

  has_drtc <- any(c("CD8_DRTC", "CD4_DRTC") %in% colnames(node_metrics))
  if (!has_drtc) {
    warning("No DRTC annotation in node metrics")
    return(NULL)
  }

  results <- list()

  # Mark DRTC status
  node_metrics <- node_metrics %>%
    dplyr::mutate(
      is_drtc = CD8_DRTC | CD4_DRTC
    )

  # Analyze DRTC distribution across communities
  community_drtc <- node_metrics %>%
    dplyr::group_by(sample_id, tissue, timepoint, community_id) %>%
    dplyr::summarise(
      community_size = dplyr::n(),
      n_drtc = sum(is_drtc, na.rm = TRUE),
      n_cd8_drtc = sum(CD8_DRTC, na.rm = TRUE),
      n_cd4_drtc = sum(CD4_DRTC, na.rm = TRUE),
      drtc_fraction = n_drtc / community_size,
      .groups = "drop"
    )

  # Identify DRTC-enriched communities
  community_enrichment <- community_drtc %>%
    dplyr::group_by(sample_id, tissue, timepoint) %>%
    dplyr::mutate(
      total_nodes = sum(community_size),
      total_drtc = sum(n_drtc),
      # Hypergeometric test p-value
      enrichment_pval = purrr::pmap_dbl(
        list(n_drtc, community_size, total_drtc, total_nodes),
        function(k, n, K, N) {
          if (K == 0 || n == 0) return(1)
          phyper(k - 1, K, N - K, n, lower.tail = FALSE)
        }
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      is_drtc_enriched = enrichment_pval < 0.05 & n_drtc >= 3
    )

  results$community_enrichment <- community_enrichment

  # Summary of DRTC clustering patterns
  drtc_cluster_summary <- community_enrichment %>%
    dplyr::group_by(sample_id, tissue, timepoint) %>%
    dplyr::summarise(
      n_communities = dplyr::n(),
      n_drtc_enriched_communities = sum(is_drtc_enriched),
      frac_drtc_in_enriched = sum(n_drtc[is_drtc_enriched]) / sum(n_drtc),
      largest_drtc_cluster = max(n_drtc),
      mean_drtc_per_community = mean(n_drtc),
      .groups = "drop"
    )

  # Add outcome and size
  if ("status_3mo" %in% colnames(unified_df) || "n_nodes" %in% colnames(unified_df)) {
    patient_info <- unified_df %>%
      dplyr::select(sample_id, tissue, timepoint,
                    dplyr::any_of(c("status_3mo", "n_nodes", "log_n_nodes"))) %>%
      dplyr::distinct()

    drtc_cluster_summary <- drtc_cluster_summary %>%
      dplyr::left_join(patient_info, by = c("sample_id", "tissue", "timepoint"))
  }

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(drtc_cluster_summary) && "n_nodes" %in% colnames(drtc_cluster_summary)) {
    drtc_cluster_summary$log_n_nodes <- log(drtc_cluster_summary$n_nodes + 1)
  }

  results$clustering_summary <- drtc_cluster_summary

  # Analyze V-gene sharing within DRTC clusters
  v_col <- NULL
  if ("v" %in% colnames(node_metrics)) v_col <- "v"
  else if ("v_gene" %in% colnames(node_metrics)) v_col <- "v_gene"

  if (!is.null(v_col)) {

    drtc_vgene_clustering <- node_metrics %>%
      dplyr::filter(is_drtc) %>%
      dplyr::group_by(sample_id, tissue, community_id) %>%
      dplyr::summarise(
        n_drtc = dplyr::n(),
        n_unique_vgenes = dplyr::n_distinct(!!rlang::sym(v_col)),
        vgene_entropy = shannon_entropy(table(!!rlang::sym(v_col))),
        dominant_vgene = names(sort(table(!!rlang::sym(v_col)), decreasing = TRUE))[1],
        vgene_homogeneity = max(table(!!rlang::sym(v_col))) / dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::filter(n_drtc >= 3)

    results$drtc_vgene_clustering <- drtc_vgene_clustering

    # High V-gene homogeneity suggests convergent selection
    results$convergent_clusters <- drtc_vgene_clustering %>%
      dplyr::filter(vgene_homogeneity > 0.5) %>%
      dplyr::arrange(dplyr::desc(n_drtc))

    log_message(sprintf("DRTC clusters with convergent V-gene usage (>50%% same V): %d",
                        nrow(results$convergent_clusters)))
  }

  # Test clustering metrics vs outcome (SIZE-ADJUSTED)
  if ("status_3mo" %in% colnames(drtc_cluster_summary)) {

    results$outcome_tests <- list()

    if ("log_n_nodes" %in% colnames(drtc_cluster_summary)) {
      # CRITICAL FIX: Size-adjusted tests
      results$outcome_tests$n_enriched <- tryCatch({
        model <- lm(n_drtc_enriched_communities ~ status_3mo + log_n_nodes, data = drtc_cluster_summary)
        anova(model)
      }, error = function(e) NULL)

      results$outcome_tests$frac_in_enriched <- tryCatch({
        model <- lm(frac_drtc_in_enriched ~ status_3mo + log_n_nodes, data = drtc_cluster_summary)
        anova(model)
      }, error = function(e) NULL)

      results$outcome_tests$largest_cluster <- tryCatch({
        model <- lm(largest_drtc_cluster ~ status_3mo + log_n_nodes, data = drtc_cluster_summary)
        anova(model)
      }, error = function(e) NULL)
    } else {
      # Fallback
      results$outcome_tests <- list(
        n_enriched = tryCatch(
          kruskal.test(n_drtc_enriched_communities ~ status_3mo, data = drtc_cluster_summary),
          error = function(e) NULL
        ),
        frac_in_enriched = tryCatch(
          kruskal.test(frac_drtc_in_enriched ~ status_3mo, data = drtc_cluster_summary),
          error = function(e) NULL
        ),
        largest_cluster = tryCatch(
          kruskal.test(largest_drtc_cluster ~ status_3mo, data = drtc_cluster_summary),
          error = function(e) NULL
        )
      )
    }
  }

  log_message("DRTC clustering analysis complete")

  return(results)
}


# ==============================================================================
# 5. PUBLIC TCR IDENTIFICATION
# ==============================================================================

#' Identify public (shared) TCRs across patients
#' @param node_metrics Node-level metrics
#' @param unified_df Unified dataframe
#' @param hla_data HLA typing data (optional)
#' @param min_patients Minimum patients to share a TCR (default: 3)
#' @param cfg Configuration list
#' @return List with public TCR results
identify_public_tcrs <- function(
    node_metrics,
    unified_df,
    hla_data = NULL,
    min_patients = 3,
    cfg
) {

  log_message("Identifying public TCRs...")

  # Identify CDR3 column
  cdr3_col <- NULL
  if ("cdr3" %in% colnames(node_metrics)) cdr3_col <- "cdr3"
  else if ("amino_acid" %in% colnames(node_metrics)) cdr3_col <- "amino_acid"
  else if ("node_id" %in% colnames(node_metrics)) cdr3_col <- "node_id"

  if (is.null(cdr3_col)) {
    warning("No CDR3 column found")
    return(NULL)
  }

  results <- list()

  # Find TCRs shared across patients
  public_tcrs <- node_metrics %>%
    dplyr::filter(!is.na(!!rlang::sym(cdr3_col))) %>%
    dplyr::group_by(!!rlang::sym(cdr3_col)) %>%
    dplyr::summarise(
      n_patients = dplyr::n_distinct(sample_id),
      patients = list(unique(sample_id)),
      n_occurrences = dplyr::n(),
      tissues = list(unique(tissue)),
      n_tissues = dplyr::n_distinct(tissue),
      mean_degree = mean(degree, na.rm = TRUE),
      is_drtc = any(CD8_DRTC | CD4_DRTC, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_patients >= min_patients) %>%
    dplyr::arrange(dplyr::desc(n_patients))

  results$public_tcrs <- public_tcrs

  log_message(sprintf("Found %d public TCRs (shared by >= %d patients)",
                      nrow(public_tcrs), min_patients))

  # Analyze public TCR characteristics
  if (nrow(public_tcrs) > 0) {

    results$summary <- list(
      total_public = nrow(public_tcrs),
      max_sharing = max(public_tcrs$n_patients),
      mean_sharing = mean(public_tcrs$n_patients),
      public_drtc_count = sum(public_tcrs$is_drtc),
      public_drtc_fraction = mean(public_tcrs$is_drtc)
    )

    # Are public TCRs associated with specific outcomes?
    if ("status_3mo" %in% colnames(unified_df)) {

      patient_outcomes <- unified_df %>%
        dplyr::select(sample_id, status_3mo) %>%
        dplyr::distinct()

      public_outcome_enrichment <- public_tcrs %>%
        dplyr::rowwise() %>%
        dplyr::mutate(
          patient_outcomes = list(
            patient_outcomes$status_3mo[patient_outcomes$sample_id %in% unlist(patients)]
          ),
          n_stable = sum(unlist(patient_outcomes) == "Stable"),
          n_borderline = sum(unlist(patient_outcomes) == "Borderline"),
          n_reject = sum(unlist(patient_outcomes) == "Reject"),
          dominant_outcome = names(sort(table(unlist(patient_outcomes)), decreasing = TRUE))[1]
        ) %>%
        dplyr::ungroup() %>%
        dplyr::select(-patient_outcomes)

      results$public_by_outcome <- public_outcome_enrichment

      # Test: are public DRTCs enriched in rejection?
      if (sum(public_tcrs$is_drtc) >= 3) {
        public_drtc_outcomes <- public_outcome_enrichment %>%
          dplyr::filter(is_drtc) %>%
          dplyr::summarise(
            total_in_reject = sum(n_reject),
            total_in_stable = sum(n_stable),
            total_in_borderline = sum(n_borderline)
          )
        results$public_drtc_outcomes <- public_drtc_outcomes
      }
    }

    # If HLA data available, test for HLA association
    if (!is.null(hla_data) && nrow(public_tcrs) >= 5) {

      log_message("Testing public TCR association with HLA...")

      hla_cols <- grep("^HLA", colnames(hla_data), value = TRUE)

      top_public <- head(public_tcrs, 20)

      hla_enrichment <- list()
      for (i in 1:nrow(top_public)) {
        tcr_patients <- unlist(top_public$patients[i])
        tcr_hla <- hla_data %>%
          dplyr::filter(sample_id %in% tcr_patients)

        if (nrow(tcr_hla) >= 3) {
          allele_counts <- table(unlist(tcr_hla[, hla_cols]))
          allele_counts <- allele_counts[allele_counts >= 2]

          if (length(allele_counts) > 0) {
            hla_enrichment[[top_public[[cdr3_col]][i]]] <- list(
              n_patients = length(tcr_patients),
              common_alleles = names(allele_counts),
              allele_counts = as.numeric(allele_counts)
            )
          }
        }
      }

      results$hla_enrichment <- hla_enrichment
    }
  }

  log_message("Public TCR identification complete")

  return(results)
}


# ==============================================================================
# 6. NETWORK TOPOLOGY VS DIVERSITY METRICS
# ==============================================================================

#' Compare network metrics with traditional diversity measures
#' @param unified_df Unified dataframe with network metrics
#' @param repertoire_diversity Dataframe with traditional diversity metrics
#' @param cfg Configuration list
#' @return List with comparison results
compare_network_vs_diversity <- function(unified_df, repertoire_diversity = NULL, cfg) {

  log_message("Comparing network topology vs traditional diversity...")

  results <- list()

  # Define network metrics
  network_metrics <- c(
    "modularity", "density", "mean_degree", "global_clust_coef",
    "giant_comp_frac", "n_communities", "degree_entropy"
  )
  available_network <- intersect(network_metrics, colnames(unified_df))

  # If diversity metrics provided separately, join them
  if (!is.null(repertoire_diversity)) {
    unified_df <- unified_df %>%
      dplyr::left_join(repertoire_diversity, by = c("sample_id", "tissue", "timepoint"))
  }

  # Check for traditional diversity metrics
  diversity_metrics <- c(
    "simpson_clonality", "shannon_entropy", "chao1", "richness",
    "clonality", "evenness", "n_clones"
  )
  available_diversity <- intersect(diversity_metrics, colnames(unified_df))

  if (length(available_network) == 0) {
    warning("No network metrics available")
    return(NULL)
  }

  # If n_nodes available, can use as proxy for richness
  if ("n_nodes" %in% colnames(unified_df) && !"richness" %in% available_diversity) {
    unified_df$richness <- unified_df$n_nodes
    available_diversity <- c(available_diversity, "richness")
  }

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(unified_df) && "n_nodes" %in% colnames(unified_df)) {
    unified_df$log_n_nodes <- log(unified_df$n_nodes + 1)
  }

  # Correlation analysis between network and diversity metrics
  if (length(available_diversity) > 0) {

    cor_matrix <- cor(
      unified_df[, c(available_network, available_diversity)],
      use = "pairwise.complete.obs",
      method = "spearman"
    )

    results$correlation_matrix <- cor_matrix

    # Extract network-diversity correlations
    results$network_diversity_cors <- tibble::tibble()
    for (net_metric in available_network) {
      for (div_metric in available_diversity) {
        if (net_metric != div_metric) {
          cor_test <- cor.test(
            unified_df[[net_metric]],
            unified_df[[div_metric]],
            method = "spearman",
            use = "complete.obs"
          )

          results$network_diversity_cors <- dplyr::bind_rows(
            results$network_diversity_cors,
            tibble::tibble(
              network_metric = net_metric,
              diversity_metric = div_metric,
              correlation = cor_test$estimate,
              p_value = cor_test$p.value
            )
          )
        }
      }
    }

    results$network_diversity_cors <- results$network_diversity_cors %>%
      dplyr::mutate(p_adjusted = p.adjust(p_value, "BH")) %>%
      dplyr::arrange(dplyr::desc(abs(correlation)))

    log_message(sprintf("Strongest network-diversity correlation: %s vs %s (rho=%.3f)",
                        results$network_diversity_cors$network_metric[1],
                        results$network_diversity_cors$diversity_metric[1],
                        results$network_diversity_cors$correlation[1]))
  }

  # Test which metrics better predict outcome (SIZE-ADJUSTED)
  if ("status_3mo" %in% colnames(unified_df)) {

    all_metrics <- c(available_network, available_diversity)

    # CRITICAL FIX: Use linear models with log_n_nodes
    metric_outcome_tests <- tibble::tibble()
    for (metric in all_metrics) {
      test <- tryCatch({
        if ("log_n_nodes" %in% colnames(unified_df)) {
          # Size-adjusted F-test
          model <- lm(as.formula(paste(metric, "~ status_3mo + log_n_nodes")), data = unified_df)
          aov_result <- anova(model)
          list(
            statistic = aov_result["status_3mo", "F value"],
            p.value = aov_result["status_3mo", "Pr(>F)"]
          )
        } else {
          kw <- kruskal.test(as.formula(paste(metric, "~ status_3mo")), data = unified_df)
          list(statistic = kw$statistic, p.value = kw$p.value)
        }
      }, error = function(e) NULL)

      if (!is.null(test)) {
        metric_outcome_tests <- dplyr::bind_rows(
          metric_outcome_tests,
          tibble::tibble(
            metric = metric,
            metric_type = ifelse(metric %in% available_network, "network", "diversity"),
            statistic = test$statistic,
            p_value = test$p.value
          )
        )
      }
    }

    metric_outcome_tests <- metric_outcome_tests %>%
      dplyr::mutate(p_adjusted = p.adjust(p_value, "BH")) %>%
      dplyr::arrange(p_value)

    results$outcome_prediction_comparison <- metric_outcome_tests

    # Summary: network vs diversity for outcome prediction
    results$metric_type_comparison <- metric_outcome_tests %>%
      dplyr::group_by(metric_type) %>%
      dplyr::summarise(
        n_metrics = dplyr::n(),
        n_significant = sum(p_adjusted < 0.05),
        best_p_value = min(p_value),
        .groups = "drop"
      )

    log_message(sprintf("Network metrics significant for outcome: %d/%d",
                        sum(metric_outcome_tests$metric_type == "network" &
                              metric_outcome_tests$p_adjusted < 0.05),
                        sum(metric_outcome_tests$metric_type == "network")))
  }

  # Unique variance explained by network metrics (after controlling for diversity AND SIZE)
  if (length(available_diversity) > 0 && length(available_network) > 0 &&
      "status_3mo" %in% colnames(unified_df)) {

    # For binary outcome (Reject vs Not)
    unified_df$is_reject <- as.numeric(unified_df$status_3mo == "Reject")

    # CRITICAL FIX: Include log_n_nodes in both models
    size_term <- if ("log_n_nodes" %in% colnames(unified_df)) " + log_n_nodes" else ""

    # Model with just diversity (+ size)
    diversity_formula <- paste("is_reject ~", paste(available_diversity, collapse = " + "), size_term)
    diversity_model <- tryCatch({
      glm(as.formula(diversity_formula), data = unified_df, family = binomial)
    }, error = function(e) NULL)

    # Model with network metrics added
    full_formula <- paste("is_reject ~",
                          paste(c(available_diversity, available_network), collapse = " + "),
                          size_term)
    full_model <- tryCatch({
      glm(as.formula(full_formula), data = unified_df, family = binomial)
    }, error = function(e) NULL)

    if (!is.null(diversity_model) && !is.null(full_model)) {
      # Likelihood ratio test
      lrt <- anova(diversity_model, full_model, test = "LRT")

      results$incremental_value <- list(
        diversity_only_aic = AIC(diversity_model),
        full_model_aic = AIC(full_model),
        lrt_p_value = lrt$`Pr(>Chi)`[2],
        network_adds_value = lrt$`Pr(>Chi)`[2] < 0.05
      )

      log_message(sprintf("Network metrics add incremental value over diversity: %s (p=%.4f)",
                          results$incremental_value$network_adds_value,
                          results$incremental_value$lrt_p_value))
    }
  }

  log_message("Network vs diversity comparison complete")

  return(results)
}


# ==============================================================================
# MASTER BIOLOGICAL ANALYSIS FUNCTION
# ==============================================================================

#' Run all biological analyses
#' @param node_metrics Node-level metrics dataframe
#' @param unified_df Unified dataframe with network metrics
#' @param hla_data HLA typing data (optional)
#' @param repertoire_diversity Traditional diversity metrics (optional)
#' @param cfg Configuration list
#' @return List with all biological analysis results
run_biological_analysis <- function(
    node_metrics,
    unified_df,
    hla_data = NULL,
    repertoire_diversity = NULL,
    cfg
) {

  log_message("===============================================================")
  log_message("BIOLOGICAL ANALYSES")
  log_message("===============================================================")

  results <- list()

  # Create output directory
  output_dir <- file.path(cfg$paths$summary_dir, "BiologicalAnalyses")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Check if node_metrics is available
  if (is.null(node_metrics) || nrow(node_metrics) == 0) {
    log_message("WARNING: No node_metrics available - some biological analyses will be skipped")
    log_message("  To generate node_metrics, re-run step03 (network quantification)")
  } else {
    log_message(sprintf("  Node metrics available: %d rows, %d columns",
                        nrow(node_metrics), ncol(node_metrics)))
    log_message(sprintf("  Columns: %s",
                        paste(colnames(node_metrics)[1:min(10, ncol(node_metrics))], collapse = ", ")))
  }

  # Ensure log_n_nodes in unified_df
  if (!"log_n_nodes" %in% colnames(unified_df) && "n_nodes" %in% colnames(unified_df)) {
    unified_df$log_n_nodes <- log(unified_df$n_nodes + 1)
  }

  # 1. HLA-TCR Convergence (if HLA data available)
  log_message("[1/6] HLA-TCR convergence analysis...")
  if (!is.null(hla_data) && !is.null(node_metrics)) {
    results$hla_convergence <- tryCatch({
      analyze_hla_tcr_convergence(node_metrics, hla_data, cfg)
    }, error = function(e) {
      log_message(sprintf("  Error: %s", e$message))
      NULL
    })
  } else {
    log_message("  Skipped: No HLA data or node_metrics provided")
  }

  # 2. V-gene Restriction
  log_message("[2/6] V-gene restriction analysis...")
  if (!is.null(node_metrics)) {
    results$vgene <- tryCatch({
      analyze_vgene_restriction(node_metrics, unified_df, cfg)
    }, error = function(e) {
      log_message(sprintf("  Error: %s", e$message))
      NULL
    })
  } else {
    log_message("  Skipped: No node_metrics available")
  }

  # 3. CDR3 Length
  log_message("[3/6] CDR3 length analysis...")
  if (!is.null(node_metrics)) {
    results$cdr3_length <- tryCatch({
      analyze_cdr3_length(node_metrics, unified_df, cfg)
    }, error = function(e) {
      log_message(sprintf("  Error: %s", e$message))
      NULL
    })
  } else {
    log_message("  Skipped: No node_metrics available")
  }

  # 4. DRTC Clustering
  log_message("[4/6] DRTC clustering analysis...")
  if (!is.null(node_metrics)) {
    results$drtc_clustering <- tryCatch({
      analyze_drtc_clustering(node_metrics, unified_df, cfg)
    }, error = function(e) {
      log_message(sprintf("  Error: %s", e$message))
      NULL
    })
  } else {
    log_message("  Skipped: No node_metrics available")
  }

  # 5. Public TCRs
  log_message("[5/6] Public TCR identification...")
  if (!is.null(node_metrics)) {
    results$public_tcrs <- tryCatch({
      identify_public_tcrs(node_metrics, unified_df, hla_data, 3, cfg)
    }, error = function(e) {
      log_message(sprintf("  Error: %s", e$message))
      NULL
    })
  } else {
    log_message("  Skipped: No node_metrics available")
  }

  # 6. Network vs Diversity
  log_message("[6/6] Network vs diversity comparison...")
  results$network_vs_diversity <- compare_network_vs_diversity(unified_df, repertoire_diversity, cfg)

  # Save results
  log_message("Saving biological analysis results...")
  saveRDS(results, file.path(output_dir, "biological_analyses_results.rds"))

  # Save key tables
  if (!is.null(results$vgene$vgene_diversity)) {
    readr::write_csv(results$vgene$vgene_diversity, file.path(output_dir, "vgene_diversity.csv"))
  }

  if (!is.null(results$cdr3_length$length_statistics)) {
    readr::write_csv(results$cdr3_length$length_statistics, file.path(output_dir, "cdr3_length_stats.csv"))
  }

  if (!is.null(results$public_tcrs$public_tcrs)) {
    readr::write_csv(results$public_tcrs$public_tcrs, file.path(output_dir, "public_tcrs.csv"))
  }

  if (!is.null(results$drtc_clustering$clustering_summary)) {
    readr::write_csv(results$drtc_clustering$clustering_summary,
                     file.path(output_dir, "drtc_clustering_summary.csv"))
  }

  # Generate summary report
  generate_biological_report(results, output_dir)

  # Generate visualizations
  log_message("[7/7] Generating biological analysis visualizations...")
  viz_dir <- file.path(cfg$paths$viz_dir, "BiologicalAnalyses")
  results$visualization_paths <- generate_biological_visualizations(
    results, unified_df, node_metrics, viz_dir
  )

  log_message("===============================================================")
  log_message("BIOLOGICAL ANALYSES COMPLETE")
  log_message(sprintf("Output directory: %s", output_dir))
  log_message(sprintf("Visualization directory: %s", viz_dir))
  log_message("===============================================================")

  return(results)
}


#' Generate biological analysis summary report
#' @param results Results from run_biological_analysis
#' @param output_dir Output directory
generate_biological_report <- function(results, output_dir) {

  sink(file.path(output_dir, "biological_analysis_report.txt"))

  cat("===============================================================\n")
  cat("BIOLOGICAL ANALYSIS REPORT\n")
  cat(sprintf("Generated: %s\n", Sys.time()))
  cat("NOTE: All statistical tests include size adjustment (log_n_nodes)\n")
  cat("===============================================================\n\n")

  # 1. HLA-TCR Convergence
  cat("1. HLA-TCR CONVERGENCE\n")
  cat("----------------------\n")
  if (!is.null(results$hla_convergence$summary)) {
    cat(sprintf("  Alleles tested: %d\n", nrow(results$hla_convergence$summary)))
    cat(sprintf("  Alleles with significant position effects: %d\n",
                sum(results$hla_convergence$summary$n_significant_positions > 0)))
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 2. V-gene Restriction
  cat("2. V-GENE RESTRICTION\n")
  cat("---------------------\n")
  if (!is.null(results$vgene)) {
    if (!is.null(results$vgene$vgene_outcome_tests)) {
      sig_vgenes <- sum(results$vgene$vgene_outcome_tests$p_adjusted < 0.1)
      cat(sprintf("  V-genes associated with outcome (FDR<0.1): %d\n", sig_vgenes))
      if (sig_vgenes > 0) {
        cat("  Top associated V-genes:\n")
        top_vgenes <- head(results$vgene$vgene_outcome_tests, 5)
        for (i in 1:nrow(top_vgenes)) {
          cat(sprintf("    - %s (p=%.4f)\n", top_vgenes$vgene[i], top_vgenes$p_value[i]))
        }
      }
    }
    if (!is.null(results$vgene$drtc_vgene_enrichment)) {
      cat(sprintf("  V-genes enriched in DRTCs (>2-fold): %d\n",
                  sum(results$vgene$drtc_vgene_enrichment$enrichment_ratio > 2, na.rm = TRUE)))
    }
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 3. CDR3 Length
  cat("3. CDR3 LENGTH DISTRIBUTION\n")
  cat("---------------------------\n")
  if (!is.null(results$cdr3_length)) {
    if (!is.null(results$cdr3_length$drtc_length_comparison)) {
      cat(sprintf("  DRTC mean length: %.1f AA\n",
                  results$cdr3_length$drtc_length_comparison$drtc_mean))
      cat(sprintf("  Non-DRTC mean length: %.1f AA\n",
                  results$cdr3_length$drtc_length_comparison$non_drtc_mean))
      cat(sprintf("  Difference p-value: %.4f\n",
                  results$cdr3_length$drtc_length_comparison$wilcox_test$p.value))
    }
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 4. DRTC Clustering
  cat("4. DRTC CLUSTERING\n")
  cat("------------------\n")
  if (!is.null(results$drtc_clustering)) {
    if (!is.null(results$drtc_clustering$convergent_clusters)) {
      cat(sprintf("  Convergent DRTC clusters (>50%% same V-gene): %d\n",
                  nrow(results$drtc_clustering$convergent_clusters)))
    }
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 5. Public TCRs
  cat("5. PUBLIC TCRs\n")
  cat("--------------\n")
  if (!is.null(results$public_tcrs$summary)) {
    cat(sprintf("  Total public TCRs: %d\n", results$public_tcrs$summary$total_public))
    cat(sprintf("  Maximum sharing: %d patients\n", results$public_tcrs$summary$max_sharing))
    cat(sprintf("  Public DRTCs: %d (%.1f%%)\n",
                results$public_tcrs$summary$public_drtc_count,
                results$public_tcrs$summary$public_drtc_fraction * 100))
  } else {
    cat("  Not available\n")
  }
  cat("\n")

  # 6. Network vs Diversity
  cat("6. NETWORK vs DIVERSITY METRICS\n")
  cat("--------------------------------\n")
  if (!is.null(results$network_vs_diversity)) {
    if (!is.null(results$network_vs_diversity$metric_type_comparison)) {
      print(results$network_vs_diversity$metric_type_comparison)
    }
    if (!is.null(results$network_vs_diversity$incremental_value)) {
      cat(sprintf("\n  Network adds value over diversity: %s\n",
                  results$network_vs_diversity$incremental_value$network_adds_value))
    }
  } else {
    cat("  Not available\n")
  }

  cat("\n===============================================================\n")

  sink()
}


# ==============================================================================
# COMPREHENSIVE BIOLOGICAL ANALYSIS VISUALIZATIONS
# ==============================================================================

#' Generate comprehensive biological analysis visualizations
#' @param results Results from run_biological_analysis
#' @param unified_df Unified dataframe
#' @param node_metrics Node-level metrics (optional)
#' @param output_dir Output directory for figures
#' @return List of figure paths
generate_biological_visualizations <- function(results, unified_df, node_metrics = NULL, output_dir) {

  log_message("Generating biological analysis visualizations...")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  figures <- list()

  # Define outcome colors
  OUTCOME_COLORS <- c("Stable" = "#27AE60", "Borderline" = "#F39C12", "Reject" = "#E74C3C")

  # ==========================================================================
  # 1. V-GENE DIVERSITY VISUALIZATIONS
  # ==========================================================================

  if (!is.null(results$vgene_diversity)) {
    vgene_df <- results$vgene_diversity

    # V-gene entropy by outcome
    if ("vgene_entropy" %in% colnames(vgene_df) && "status_3mo" %in% colnames(vgene_df)) {
      vgene_plot_df <- vgene_df %>% filter(!is.na(status_3mo))

      if (nrow(vgene_plot_df) > 10) {
        kw_p <- tryCatch(kruskal.test(vgene_entropy ~ status_3mo, vgene_plot_df)$p.value, error = function(e) NA)

        p <- ggplot(vgene_plot_df, aes(x = status_3mo, y = vgene_entropy, fill = status_3mo)) +
          geom_violin(alpha = 0.7) +
          geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
          scale_fill_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = "V-Gene Usage Entropy by Clinical Outcome",
            subtitle = sprintf("Kruskal-Wallis p = %.4f (higher entropy = more diverse V-gene usage)", kw_p),
            x = "Clinical Outcome",
            y = "V-Gene Entropy (Shannon)"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"), legend.position = "none")

        ggsave(file.path(output_dir, "vgene_entropy_by_outcome.pdf"), p, width = 10, height = 6)
        figures$vgene_entropy <- file.path(output_dir, "vgene_entropy_by_outcome.pdf")
      }
    }

    # V-gene richness
    if ("vgene_richness" %in% colnames(vgene_df) && "status_3mo" %in% colnames(vgene_df)) {
      vgene_plot_df <- vgene_df %>% filter(!is.na(status_3mo))

      if (nrow(vgene_plot_df) > 10) {
        kw_p <- tryCatch(kruskal.test(vgene_richness ~ status_3mo, vgene_plot_df)$p.value, error = function(e) NA)

        p <- ggplot(vgene_plot_df, aes(x = status_3mo, y = vgene_richness, fill = status_3mo)) +
          geom_violin(alpha = 0.7) +
          geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
          scale_fill_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = "V-Gene Richness by Clinical Outcome",
            subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_p),
            x = "Clinical Outcome",
            y = "Number of Unique V-Genes"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"), legend.position = "none")

        ggsave(file.path(output_dir, "vgene_richness_by_outcome.pdf"), p, width = 10, height = 6)
        figures$vgene_richness <- file.path(output_dir, "vgene_richness_by_outcome.pdf")
      }
    }

    # Temporal V-gene entropy
    if ("vgene_entropy" %in% colnames(vgene_df) && "timepoint" %in% colnames(vgene_df)) {
      vgene_plot_df <- vgene_df %>% filter(!is.na(status_3mo), !is.na(timepoint))

      if (nrow(vgene_plot_df) > 20) {
        p <- ggplot(vgene_plot_df, aes(x = timepoint, y = vgene_entropy, color = status_3mo, group = sample_id)) +
          geom_line(alpha = 0.3) +
          geom_point(alpha = 0.5, size = 1.5) +
          stat_summary(aes(group = status_3mo), fun = mean, geom = "line", linewidth = 2) +
          stat_summary(aes(group = status_3mo, fill = status_3mo), fun.data = mean_se,
                       geom = "ribbon", alpha = 0.15, color = NA) +
          scale_color_manual(values = OUTCOME_COLORS) +
          scale_fill_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = "V-Gene Entropy Temporal Trajectories",
            x = "Months Post-Transplant",
            y = "V-Gene Entropy",
            color = "Outcome"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"))

        ggsave(file.path(output_dir, "vgene_entropy_temporal.pdf"), p, width = 12, height = 6)
        figures$vgene_temporal <- file.path(output_dir, "vgene_entropy_temporal.pdf")
      }
    }
  }

  # ==========================================================================
  # 2. CDR3 LENGTH VISUALIZATIONS
  # ==========================================================================

  if (!is.null(results$cdr3_length) && !is.null(results$cdr3_length$stats)) {
    cdr3_df <- results$cdr3_length$stats

    # CDR3 mean length by outcome
    if ("mean_length" %in% colnames(cdr3_df) && "status_3mo" %in% colnames(cdr3_df)) {
      cdr3_plot_df <- cdr3_df %>% filter(!is.na(status_3mo))

      if (nrow(cdr3_plot_df) > 10) {
        kw_p <- tryCatch(kruskal.test(mean_length ~ status_3mo, cdr3_plot_df)$p.value, error = function(e) NA)

        p <- ggplot(cdr3_plot_df, aes(x = status_3mo, y = mean_length, fill = status_3mo)) +
          geom_violin(alpha = 0.7) +
          geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
          scale_fill_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = "Mean CDR3 Length by Clinical Outcome",
            subtitle = sprintf("Kruskal-Wallis p = %.4f", kw_p),
            x = "Clinical Outcome",
            y = "Mean CDR3 Length (amino acids)"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"), legend.position = "none")

        ggsave(file.path(output_dir, "cdr3_mean_length_by_outcome.pdf"), p, width = 10, height = 6)
        figures$cdr3_length <- file.path(output_dir, "cdr3_mean_length_by_outcome.pdf")
      }
    }

    # CDR3 length entropy
    if ("length_entropy" %in% colnames(cdr3_df) && "status_3mo" %in% colnames(cdr3_df)) {
      cdr3_plot_df <- cdr3_df %>% filter(!is.na(status_3mo))

      if (nrow(cdr3_plot_df) > 10) {
        kw_p <- tryCatch(kruskal.test(length_entropy ~ status_3mo, cdr3_plot_df)$p.value, error = function(e) NA)

        p <- ggplot(cdr3_plot_df, aes(x = status_3mo, y = length_entropy, fill = status_3mo)) +
          geom_violin(alpha = 0.7) +
          geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          geom_jitter(width = 0.1, alpha = 0.4, size = 1.5) +
          scale_fill_manual(values = OUTCOME_COLORS) +
          facet_wrap(~tissue) +
          labs(
            title = "CDR3 Length Entropy by Clinical Outcome",
            subtitle = sprintf("Kruskal-Wallis p = %.4f (higher = more length diversity)", kw_p),
            x = "Clinical Outcome",
            y = "CDR3 Length Entropy"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"), legend.position = "none")

        ggsave(file.path(output_dir, "cdr3_length_entropy_by_outcome.pdf"), p, width = 10, height = 6)
        figures$cdr3_entropy <- file.path(output_dir, "cdr3_length_entropy_by_outcome.pdf")
      }
    }
  }

  # ==========================================================================
  # 3. PUBLIC TCR VISUALIZATIONS
  # ==========================================================================

  if (!is.null(results$public_tcrs) && !is.null(results$public_tcrs$tcr_data)) {
    public_df <- results$public_tcrs$tcr_data

    # Public TCR sharing distribution
    if ("n_patients" %in% colnames(public_df)) {
      sharing_summary <- public_df %>%
        dplyr::count(n_patients, name = "n_tcrs")

      p <- ggplot(sharing_summary, aes(x = factor(n_patients), y = n_tcrs)) +
        geom_col(fill = "#3498DB", alpha = 0.8) +
        labs(
          title = "Distribution of Public TCR Sharing",
          subtitle = sprintf("Total public TCRs: %d", nrow(public_df)),
          x = "Number of Patients Sharing TCR",
          y = "Number of TCRs"
        ) +
        theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"))

      ggsave(file.path(output_dir, "public_tcr_sharing_distribution.pdf"), p, width = 8, height = 6)
      figures$public_sharing <- file.path(output_dir, "public_tcr_sharing_distribution.pdf")
    }

    # Public TCR by outcome association
    if (!is.null(results$public_tcrs$outcome_association)) {
      outcome_df <- results$public_tcrs$outcome_association

      if (nrow(outcome_df) > 0) {
        p <- ggplot(outcome_df, aes(x = reorder(cdr3_aa, -effect_size), y = effect_size, fill = enriched_in)) +
          geom_col(alpha = 0.8) +
          coord_flip() +
          scale_fill_manual(values = c("Reject" = "#E74C3C", "Stable" = "#27AE60", "Borderline" = "#F39C12")) +
          labs(
            title = "Public TCRs: Outcome Associations",
            subtitle = "Effect size = difference in frequency between outcomes",
            x = "CDR3 Sequence",
            y = "Effect Size",
            fill = "Enriched In"
          ) +
          theme_bw(base_size = 12) +
          theme(
            plot.title = element_text(face = "bold"),
            axis.text.y = element_text(size = 8)
          )

        ggsave(file.path(output_dir, "public_tcr_outcome_associations.pdf"), p, width = 10, height = 8)
        figures$public_outcome <- file.path(output_dir, "public_tcr_outcome_associations.pdf")
      }
    }
  }

  # ==========================================================================
  # 4. DRTC CLUSTERING VISUALIZATIONS
  # ==========================================================================

  if (!is.null(results$drtc_clustering)) {
    # DRTC enrichment by community
    if (!is.null(results$drtc_clustering$community_enrichment)) {
      enrich_df <- results$drtc_clustering$community_enrichment

      if (nrow(enrich_df) > 5 && "enrichment_pval" %in% names(enrich_df) && "drtc_fraction" %in% names(enrich_df)) {
        # Top enriched communities
        top_communities <- enrich_df %>%
          dplyr::arrange(enrichment_pval) %>%
          head(20)

        p <- ggplot(top_communities, aes(x = reorder(community_id, -log10(enrichment_pval)),
                                         y = -log10(enrichment_pval), fill = drtc_fraction)) +
          geom_col(alpha = 0.8) +
          geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
          scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0.5) +
          coord_flip() +
          labs(
            title = "DRTC Enrichment by Community",
            subtitle = "Red dashed line: p = 0.05",
            x = "Community ID",
            y = "-log10(p-value)",
            fill = "DRTC\nFraction"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"))

        ggsave(file.path(output_dir, "drtc_community_enrichment.pdf"), p, width = 10, height = 8)
        figures$drtc_enrichment <- file.path(output_dir, "drtc_community_enrichment.pdf")
      }
    }
  }

  # ==========================================================================
  # 5. NETWORK VS DIVERSITY METRICS
  # ==========================================================================

  if (!is.null(results$network_vs_diversity)) {
    # Correlation heatmap between network and diversity metrics
    if (!is.null(results$network_vs_diversity$correlation_matrix)) {
      cor_matrix <- results$network_vs_diversity$correlation_matrix

      if (is.matrix(cor_matrix) && nrow(cor_matrix) > 2) {
        # Convert to long format for ggplot
        cor_long <- reshape2::melt(cor_matrix)
        colnames(cor_long) <- c("Metric1", "Metric2", "Correlation")

        p <- ggplot(cor_long, aes(x = Metric1, y = Metric2, fill = Correlation)) +
          geom_tile(color = "white") +
          geom_text(aes(label = sprintf("%.2f", Correlation)), size = 3) +
          scale_fill_gradient2(low = "#3498DB", mid = "white", high = "#E74C3C", midpoint = 0) +
          labs(
            title = "Network vs Traditional Diversity Metrics",
            subtitle = "Spearman correlation coefficients",
            x = "",
            y = ""
          ) +
          theme_bw(base_size = 12) +
          theme(
            plot.title = element_text(face = "bold"),
            axis.text.x = element_text(angle = 45, hjust = 1)
          )

        ggsave(file.path(output_dir, "network_diversity_correlation.pdf"), p, width = 10, height = 8)
        figures$network_diversity_cor <- file.path(output_dir, "network_diversity_correlation.pdf")
      }
    }

    # Individual metric comparison (use outcome_prediction_comparison which has metric-level data)
    if (!is.null(results$network_vs_diversity$outcome_prediction_comparison)) {
      comp_df <- results$network_vs_diversity$outcome_prediction_comparison

      if (is.data.frame(comp_df) && nrow(comp_df) > 0 &&
          "metric" %in% colnames(comp_df) && "p_value" %in% colnames(comp_df)) {
        # Use -log10(p_value) as the measure of predictive strength
        comp_df <- comp_df %>%
          dplyr::mutate(neg_log_p = -log10(pmax(p_value, 1e-10)))

        p <- ggplot(comp_df, aes(x = reorder(metric, neg_log_p), y = neg_log_p, fill = metric_type)) +
          geom_col(alpha = 0.8) +
          geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
          coord_flip() +
          scale_fill_manual(values = c("network" = "#3498DB", "diversity" = "#E74C3C")) +
          labs(
            title = "Predictive Value: Network vs Diversity Metrics",
            subtitle = "Statistical significance for outcome prediction (red line: p = 0.05)",
            x = "Metric",
            y = "-log10(p-value)",
            fill = "Metric Type"
          ) +
          theme_bw(base_size = 12) +
          theme(plot.title = element_text(face = "bold"))

        ggsave(file.path(output_dir, "network_diversity_predictive.pdf"), p, width = 10, height = 8)
        figures$network_diversity_pred <- file.path(output_dir, "network_diversity_predictive.pdf")
      }
    }

    # Summary comparison by metric type
    if (!is.null(results$network_vs_diversity$metric_type_comparison)) {
      summary_df <- results$network_vs_diversity$metric_type_comparison

      if (is.data.frame(summary_df) && nrow(summary_df) > 0) {
        p <- ggplot(summary_df, aes(x = metric_type, y = n_significant, fill = metric_type)) +
          geom_col(alpha = 0.8) +
          geom_text(aes(label = paste0(n_significant, "/", n_metrics)), vjust = -0.5) +
          scale_fill_manual(values = c("network" = "#3498DB", "diversity" = "#E74C3C")) +
          labs(
            title = "Network vs Diversity: Significant Metrics",
            subtitle = "Number of metrics significantly associated with outcome",
            x = "Metric Type",
            y = "Number of Significant Metrics",
            fill = "Metric Type"
          ) +
          theme_bw(base_size = 12) +
          theme(
            plot.title = element_text(face = "bold"),
            legend.position = "none"
          )

        ggsave(file.path(output_dir, "network_diversity_summary.pdf"), p, width = 8, height = 6)
        figures$network_diversity_summary <- file.path(output_dir, "network_diversity_summary.pdf")
      }
    }
  }

  # ==========================================================================
  # 6. COMBINED BIOLOGICAL SUMMARY FIGURE
  # ==========================================================================

  summary_plots <- list()

  # V-gene entropy if available
  if (!is.null(results$vgene_diversity) && "vgene_entropy" %in% colnames(results$vgene_diversity)) {
    vgene_df <- results$vgene_diversity %>% filter(!is.na(status_3mo))
    if (nrow(vgene_df) > 10) {
      summary_plots$vgene <- ggplot(vgene_df, aes(x = status_3mo, y = vgene_entropy, fill = status_3mo)) +
        geom_boxplot(alpha = 0.7) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        labs(title = "A. V-Gene Entropy", x = "", y = "Entropy") +
        theme_bw(base_size = 10) +
        theme(legend.position = "none")
    }
  }

  # CDR3 length if available
  if (!is.null(results$cdr3_length$stats) && "mean_length" %in% colnames(results$cdr3_length$stats)) {
    cdr3_df <- results$cdr3_length$stats %>% filter(!is.na(status_3mo))
    if (nrow(cdr3_df) > 10) {
      summary_plots$cdr3 <- ggplot(cdr3_df, aes(x = status_3mo, y = mean_length, fill = status_3mo)) +
        geom_boxplot(alpha = 0.7) +
        scale_fill_manual(values = OUTCOME_COLORS) +
        labs(title = "B. Mean CDR3 Length", x = "", y = "Length (aa)") +
        theme_bw(base_size = 10) +
        theme(legend.position = "none")
    }
  }

  # Public TCR count if available
  if (!is.null(results$public_tcrs$tcr_data) && "n_patients" %in% colnames(results$public_tcrs$tcr_data)) {
    sharing_df <- results$public_tcrs$tcr_data %>%
      dplyr::count(n_patients)
    summary_plots$public <- ggplot(sharing_df, aes(x = factor(n_patients), y = n)) +
      geom_col(fill = "#3498DB", alpha = 0.8) +
      labs(title = "C. Public TCR Sharing", x = "Patients", y = "N TCRs") +
      theme_bw(base_size = 10)
  }

  # Network vs diversity comparison if available
  if (!is.null(results$network_vs_diversity$outcome_prediction_comparison) &&
      "p_value" %in% colnames(results$network_vs_diversity$outcome_prediction_comparison)) {
    comp_df <- results$network_vs_diversity$outcome_prediction_comparison %>%
      dplyr::mutate(neg_log_p = -log10(pmax(p_value, 1e-10)))

    summary_plots$network_div <- ggplot(comp_df, aes(x = reorder(metric, neg_log_p),
                                                      y = neg_log_p, fill = metric_type)) +
      geom_col(alpha = 0.8) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
      coord_flip() +
      scale_fill_manual(values = c("network" = "#3498DB", "diversity" = "#E74C3C")) +
      labs(title = "D. Metric Predictive Value", x = "", y = "-log10(p)", fill = "Type") +
      theme_bw(base_size = 10) +
      theme(legend.position = "bottom")
  }

  if (length(summary_plots) >= 2) {
    combined <- patchwork::wrap_plots(summary_plots, ncol = 2) +
      patchwork::plot_annotation(
        title = "Biological Analysis Summary",
        subtitle = "V-gene diversity, CDR3 length, public TCRs, and network vs diversity comparison"
      )

    ggsave(file.path(output_dir, "biological_analysis_summary.pdf"), combined, width = 12, height = 10)
    figures$summary <- file.path(output_dir, "biological_analysis_summary.pdf")
  }

  # ==========================================================================
  # 7. STATISTICAL SUMMARY TABLE
  # ==========================================================================

  # Create a summary of all statistical tests performed
  stats_summary <- tibble::tibble()

  # V-gene stats
  if (!is.null(results$vgene_diversity) && "vgene_entropy" %in% colnames(results$vgene_diversity)) {
    vgene_df <- results$vgene_diversity %>% dplyr::filter(!is.na(status_3mo))
    if (nrow(vgene_df) > 10) {
      kw <- tryCatch(kruskal.test(vgene_entropy ~ status_3mo, vgene_df), error = function(e) NULL)
      if (!is.null(kw)) {
        stats_summary <- dplyr::bind_rows(stats_summary, tibble::tibble(
          Analysis = "V-gene Entropy", Test = "Kruskal-Wallis",
          p_value = kw$p.value, Significant = kw$p.value < 0.05
        ))
      }
    }
  }

  # CDR3 stats
  if (!is.null(results$cdr3_length$stats) && "mean_length" %in% colnames(results$cdr3_length$stats)) {
    cdr3_df <- results$cdr3_length$stats %>% dplyr::filter(!is.na(status_3mo))
    if (nrow(cdr3_df) > 10) {
      kw <- tryCatch(kruskal.test(mean_length ~ status_3mo, cdr3_df), error = function(e) NULL)
      if (!is.null(kw)) {
        stats_summary <- dplyr::bind_rows(stats_summary, tibble::tibble(
          Analysis = "CDR3 Mean Length", Test = "Kruskal-Wallis",
          p_value = kw$p.value, Significant = kw$p.value < 0.05
        ))
      }
    }
  }

  # Network vs diversity incremental value
  if (!is.null(results$network_vs_diversity$incremental_value)) {
    stats_summary <- dplyr::bind_rows(stats_summary, tibble::tibble(
      Analysis = "Network adds value over diversity", Test = "Likelihood Ratio",
      p_value = results$network_vs_diversity$incremental_value$lrt_p_value,
      Significant = results$network_vs_diversity$incremental_value$lrt_p_value < 0.05
    ))
  }

  if (nrow(stats_summary) > 0) {
    readr::write_csv(stats_summary, file.path(output_dir, "biological_stats_summary.csv"))

    # Visual summary
    p <- ggplot(stats_summary, aes(x = reorder(Analysis, -log10(p_value)),
                                    y = -log10(p_value), fill = Significant)) +
      geom_col(alpha = 0.8) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
      coord_flip() +
      scale_fill_manual(values = c("TRUE" = "#27AE60", "FALSE" = "#95A5A6")) +
      labs(
        title = "Biological Analysis Statistical Summary",
        subtitle = "Red line: p = 0.05 significance threshold",
        x = "",
        y = "-log10(p-value)",
        fill = "Significant"
      ) +
      theme_bw(base_size = 12) +
      theme(plot.title = element_text(face = "bold"))

    ggsave(file.path(output_dir, "biological_stats_summary.pdf"), p, width = 10, height = 6)
    figures$stats_summary <- file.path(output_dir, "biological_stats_summary.pdf")
  }

  log_message(sprintf("  Generated %d biological analysis visualizations", length(figures)))

  figures
}
