# ==============================================================================
# PIPELINE STEP 07: HLA MISMATCH ANALYSIS (COMPREHENSIVE)
# ==============================================================================
#
# This module provides comprehensive HLA analysis including:
#
# BASIC ANALYSIS:
# - Recipient zygosity effects on baseline TCR diversity
# - Donor-recipient mismatch effects on network dynamics
# - Locus-specific and allele-specific effects
# - Mismatch signature analysis
#
# ADVANCED ANALYSIS:
# - Allele-specific effects for heterozygotes vs homozygotes at baseline
# - Proper repeated measures handling with mixed-effects models
# - Longitudinal mismatch effects at PBMC timepoints 3, 6, 12
# - HLA feature extraction for predictive modeling
#
# HYPOTHESIS 1: HLA Diversity → TCR Diversity
#   - Homozygous HLA individuals should have LESS diverse TCR repertoires
#   - Unless specific alleles drive diversity (allele-specific effects)
#   - Test at baseline (timepoint 0) before transplant effects
#
# HYPOTHESIS 2: Donor-Recipient Mismatch → Clonal Dynamics
#   - Specific mismatches may drive stronger alloimmune responses
#   - Locus-specific effects (A vs B vs DR)
#   - Dosage effects (0, 1, or 2 mismatches per locus)
#
# KEY METHODOLOGICAL NOTE:
#   Proper mismatch calculation requires comparing ALL combinations:
#   - donor_a1 vs recip_a1, recip_a2
#   - donor_a2 vs recip_a1, recip_a2
#   A mismatch occurs when a donor allele is NOT present in the recipient
#
# Depends on: R/core/utils.R, lme4, lmerTest
# Inputs: unified_graph_metrics.rds, hla_data from metadata
# Outputs: HLA analysis results and visualizations
#
# ==============================================================================

# ==============================================================================
# METRIC DEFINITIONS FOR HLA ANALYSIS
# ==============================================================================
# Define all metrics used across HLA analyses in one place for consistency.
# Prioritizes size-normalized (residual) and z-score metrics over raw metrics.
# ==============================================================================

#' Get comprehensive list of network metrics for HLA analysis
#'
#' Returns a list of available metrics organized by type. This function ensures
#' consistency across all HLA analysis functions and prioritizes size-normalized
#' metrics to avoid confounding with sequencing depth.
#'
#' @param df Optional dataframe to filter by available columns
#' @return List with metric vectors by category
#' @noRd
get_hla_analysis_metrics <- function(df = NULL) {
  # Size-normalized residual metrics (PREFERRED - remove sequencing depth confounding)
  resid_metrics <- c(
    "modularity_resid", "density_resid", "mean_degree_resid",
    "degree_entropy_resid", "giant_comp_frac_resid",
    "global_clust_coef_resid", "mean_local_clust_resid",
    "mean_local_clust_weighted_resid", "degree_cv_resid",
    "mean_betweenness_resid", "max_betweenness_resid",
    "betweenness_centralization_resid", "global_efficiency_resid",
    "avg_path_length_resid", "diameter_resid",
    "mean_strength_resid", "sd_strength_resid"
  )

  # Z-score metrics from null model comparison (how network differs from random)
  z_metrics <- c(
    "z_modularity", "z_transitivity", "z_mean_path_length",
    "z_mean_local_clustering", "z_n_communities", "z_giant_comp_frac"
  )

  # Raw metrics (use with caution - confounded with sequencing depth)
  raw_metrics <- c(
    "modularity", "density", "mean_degree", "n_nodes", "n_edges",
    "degree_entropy", "giant_comp_frac", "n_communities",
    "global_clust_coef", "mean_local_clust", "avg_path_length"
  )

  # DRTC (Donor-Reactive T Cell) metrics - biological signal
  drtc_metrics <- c(
    "CD8_DRTC_fraction", "CD4_DRTC_fraction",
    "CD8_DRTC_connectivity", "CD4_DRTC_connectivity",
    "assortativity_drtc",
    # Residualized DRTC
    "CD8_DRTC_fraction_resid", "CD4_DRTC_fraction_resid",
    "CD8_DRTC_connectivity_resid", "CD4_DRTC_connectivity_resid",
    "assortativity_drtc_resid"
  )

  # Combine all metrics (ordered by preference)
  all_metrics <- c(resid_metrics, z_metrics, raw_metrics, drtc_metrics)

  # Filter by available columns if dataframe provided
  if (!is.null(df)) {
    resid_metrics <- intersect(resid_metrics, names(df))
    z_metrics <- intersect(z_metrics, names(df))
    raw_metrics <- intersect(raw_metrics, names(df))
    drtc_metrics <- intersect(drtc_metrics, names(df))
    all_metrics <- intersect(all_metrics, names(df))
  }

  list(
    resid = resid_metrics,
    z_score = z_metrics,
    raw = raw_metrics,
    drtc = drtc_metrics,
    all = all_metrics,
    # Combined preferred metrics (normalized only)
    preferred = c(resid_metrics, z_metrics, drtc_metrics)
  )
}

# ==============================================================================
# MAIN ENTRY POINT
# ==============================================================================

#' Run comprehensive HLA mismatch analysis
#'
#' Analyzes TCR network dynamics as a function of HLA genetics including:
#' - Recipient zygosity effects on baseline TCR diversity
#' - Donor-recipient mismatch effects on network dynamics
#' - Locus-specific and allele-specific effects
#'
#' @param cfg Configuration list with paths
#' @param unified_df Unified network metrics dataframe
#' @param hla_data HLA typing data (from metadata import)
#' @return List containing analysis results and figure paths
#' @export
run_hla_analysis <- function(cfg, unified_df, hla_data) {

  log_message("STEP 07: HLA MISMATCH ANALYSIS")
  log_message("═══════════════════════════════════════════════════════════════")

  # Validate inputs
  if (is.null(hla_data) || nrow(hla_data) == 0) {
    log_warning("No HLA data available - skipping HLA analysis")
    return(list(status = "skipped", reason = "No HLA data"))
  }

  # Create output directory
  hla_dir <- file.path(cfg$paths$viz_dir, "hla_analysis")
  dir.create(hla_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(
    status = "completed",
    figures = list(),
    statistics = list()
  )

  # ===========================================================================
  # 1. PREPARE HLA DATA
  # ===========================================================================
  log_message("[1/5] Preparing HLA data...")

  hla_processed <- prepare_hla_data(hla_data)

  if (is.null(hla_processed) || nrow(hla_processed) == 0) {
    log_warning("Failed to process HLA data")
    return(list(status = "failed", reason = "HLA data processing failed"))
  }

  log_message(sprintf("  Processed HLA data for %d patients", nrow(hla_processed)))

  # Merge with unified network metrics
  # First, remove any HLA columns that already exist in unified_df to avoid conflicts
  existing_hla_cols <- intersect(names(unified_df), names(hla_processed))
  existing_hla_cols <- setdiff(existing_hla_cols, "sample_id")  # Keep sample_id

  if (length(existing_hla_cols) > 0) {
    log_message(sprintf("  Note: Replacing existing HLA columns: %s",
                        paste(existing_hla_cols, collapse = ", ")))
    unified_df <- unified_df %>%
      dplyr::select(-dplyr::any_of(existing_hla_cols))
  }

  analysis_df <- unified_df %>%
    dplyr::left_join(hla_processed, by = "sample_id") %>%
    dplyr::filter(!is.na(total_mismatches))

  if (nrow(analysis_df) == 0) {
    log_warning("No observations with HLA data after merge")
    return(list(status = "failed", reason = "No observations with valid HLA data"))
  }

  log_message(sprintf("  Merged data: %d observations from %d patients",
                      nrow(analysis_df), length(unique(analysis_df$sample_id))))

  results$hla_processed <- hla_processed
  results$n_patients <- length(unique(analysis_df$sample_id))

  # ===========================================================================
  # 2. HYPOTHESIS 1: RECIPIENT ZYGOSITY → TCR DIVERSITY
  # ===========================================================================
  log_message("[2/5] Testing Hypothesis 1: Recipient HLA zygosity effects...")

  zygosity_results <- analyze_recipient_zygosity(
    analysis_df, hla_processed, hla_dir
  )

  results$zygosity <- zygosity_results
  results$figures <- c(results$figures, zygosity_results$figures)
  results$statistics$zygosity <- zygosity_results$statistics

  # ===========================================================================
  # 3. HYPOTHESIS 2: DONOR-RECIPIENT MISMATCH EFFECTS
  # ===========================================================================
  log_message("[3/5] Testing Hypothesis 2: Donor-recipient mismatch effects...")

  mismatch_results <- analyze_mismatch_effects(
    analysis_df, hla_processed, hla_dir
  )

  results$mismatch <- mismatch_results
  results$figures <- c(results$figures, mismatch_results$figures)
  results$statistics$mismatch <- mismatch_results$statistics

  # ===========================================================================
  # 4. LOCUS-SPECIFIC AND ALLELE-SPECIFIC ANALYSIS
  # ===========================================================================
  log_message("[4/5] Analyzing locus-specific and allele-specific effects...")

  locus_results <- analyze_locus_specific_effects(
    analysis_df, hla_processed, hla_dir
  )

  results$locus_specific <- locus_results
  results$figures <- c(results$figures, locus_results$figures)
  results$statistics$locus <- locus_results$statistics

  # ===========================================================================
  # 5. SPECIFIC MISMATCH COMBINATIONS
  # ===========================================================================
  log_message("[5/5] Identifying high-risk mismatch combinations...")

  specific_results <- analyze_specific_mismatches(
    analysis_df, hla_processed, hla_dir
  )

  results$specific_mismatches <- specific_results
  results$figures <- c(results$figures, specific_results$figures)
  results$statistics$specific <- specific_results$statistics

  # ===========================================================================
  # SUMMARY
  # ===========================================================================
  log_message("─────────────────────────────────────────────────────────────────")
  log_message("HLA Analysis Summary:")
  log_message(sprintf("  Patients analyzed: %d", results$n_patients))
  log_message(sprintf("  Figures generated: %d", length(results$figures)))

  # Key findings summary
  if (!is.null(results$statistics$zygosity$overall_p)) {
    log_message(sprintf("  Zygosity effect (baseline diversity): p = %.4f",
                        results$statistics$zygosity$overall_p))
  }
  if (!is.null(results$statistics$mismatch$total_mismatch_p)) {
    log_message(sprintf("  Total mismatch effect: p = %.4f",
                        results$statistics$mismatch$total_mismatch_p))
  }

  log_message("═══════════════════════════════════════════════════════════════")

  # Save results - use hla_dir which we already created
  results_path <- file.path(hla_dir, "hla_analysis_results.rds")
  tryCatch({
    saveRDS(results, results_path)
    log_message(sprintf("Results saved: %s", basename(results_path)))
  }, error = function(e) {
    log_warning(sprintf("Could not save results: %s", e$message))
  })

  results
}


# ==============================================================================
# DATA PREPARATION
# ==============================================================================

#' Prepare and validate HLA data
#'
#' Processes raw HLA typing data and calculates:
#' - Recipient zygosity per locus
#' - Proper donor-recipient mismatch counts (all pairwise comparisons)
#' - Mismatch direction (donor allele not in recipient)
#'
#' @param hla_data Raw HLA data tibble
#' @return Processed HLA data with calculated fields
prepare_hla_data <- function(hla_data) {

  # Standardize column names
  hla_df <- hla_data %>%
    dplyr::rename_with(tolower) %>%
    dplyr::rename_with(~gsub(" ", "_", .x))

  # Log available columns
  log_message(sprintf("    Available HLA columns: %s", paste(names(hla_df), collapse = ", ")))

  # Define minimum required columns (A and B loci are essential)
  min_required <- c("sample_id", "recipa1", "recipa2", "recipb1", "recipb2",
                    "donora1", "donora2", "donorb1", "donorb2")

  # Check minimum columns
  missing_min <- setdiff(min_required, names(hla_df))
  if (length(missing_min) > 0) {
    log_warning(sprintf("Missing essential HLA columns: %s", paste(missing_min, collapse = ", ")))
    return(NULL)
  }

  # Check which DR columns are available
  has_recip_dr <- all(c("recipdr1", "recipdr2") %in% names(hla_df))
  has_donor_dr <- all(c("donordr1", "donordr2") %in% names(hla_df))
  has_full_dr <- has_recip_dr && has_donor_dr

  if (!has_full_dr) {
    log_message("    Note: DR locus data incomplete - DR analysis will be limited")
    # Add placeholder DR columns if missing
    if (!has_recip_dr) {
      hla_df$recipdr1 <- NA_integer_
      hla_df$recipdr2 <- NA_integer_
    }
    if (!has_donor_dr) {
      hla_df$donordr1 <- NA_integer_
      hla_df$donordr2 <- NA_integer_
    }
  }

  # Calculate recipient zygosity (homozygous = same allele at both positions)
  hla_df <- hla_df %>%
    dplyr::mutate(
      # Recipient zygosity per locus
      recip_a_homozygous = (recipa1 == recipa2),
      recip_b_homozygous = (recipb1 == recipb2),
      recip_dr_homozygous = dplyr::if_else(
        !is.na(recipdr1) & !is.na(recipdr2),
        recipdr1 == recipdr2,
        NA
      ),

      # Count homozygous loci
      recip_homozygous_count = recip_a_homozygous + recip_b_homozygous +
        dplyr::coalesce(as.numeric(recip_dr_homozygous), 0),

      # Zygosity category
      recip_zygosity = dplyr::case_when(
        recip_homozygous_count == 0 ~ "Fully Heterozygous",
        recip_homozygous_count == 3 ~ "Fully Homozygous",
        TRUE ~ "Partially Homozygous"
      )
    )

  # Calculate donor zygosity
  hla_df <- hla_df %>%
    dplyr::mutate(
      donor_a_homozygous = (donora1 == donora2),
      donor_b_homozygous = (donorb1 == donorb2),
      donor_dr_homozygous = dplyr::if_else(
        !is.na(donordr1) & !is.na(donordr2),
        donordr1 == donordr2,
        NA
      )
    )

  # ===========================================================================
  # PROPER MISMATCH CALCULATION
  # A mismatch occurs when a DONOR allele is NOT present in the RECIPIENT
  # Must check: donor_a1 vs (recip_a1 AND recip_a2)
  #             donor_a2 vs (recip_a1 AND recip_a2)
  # ===========================================================================

  # Check if DQ columns exist BEFORE the mutate (exists() doesn't work inside dplyr)
  has_dq_columns <- all(c("donordq1", "donordq2", "recipdq1", "recipdq2") %in% names(hla_df))

  hla_df <- hla_df %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      # HLA-A mismatches (donor alleles not in recipient) - CLASS I
      donor_a1_mismatch = !(donora1 %in% c(recipa1, recipa2)),
      donor_a2_mismatch = !(donora2 %in% c(recipa1, recipa2)),
      a_mismatches = as.integer(donor_a1_mismatch) + as.integer(donor_a2_mismatch),

      # HLA-B mismatches - CLASS I
      donor_b1_mismatch = !(donorb1 %in% c(recipb1, recipb2)),
      donor_b2_mismatch = !(donorb2 %in% c(recipb1, recipb2)),
      b_mismatches = as.integer(donor_b1_mismatch) + as.integer(donor_b2_mismatch),

      # HLA-DR mismatches (if available) - CLASS II
      dr_mismatches = dplyr::if_else(
        !is.na(donordr1) & !is.na(donordr2) & !is.na(recipdr1) & !is.na(recipdr2),
        as.integer(!(donordr1 %in% c(recipdr1, recipdr2))) +
          as.integer(!(donordr2 %in% c(recipdr1, recipdr2))),
        NA_integer_
      )
    ) %>%
    dplyr::ungroup()

  # Handle HLA-DQ mismatches separately (columns may not exist)
  if (has_dq_columns) {
    log_message("    HLA-DQ columns found - calculating DQ mismatches")
    hla_df <- hla_df %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        dq_mismatches = dplyr::if_else(
          !is.na(donordq1) & !is.na(donordq2) & !is.na(recipdq1) & !is.na(recipdq2),
          as.integer(!(donordq1 %in% c(recipdq1, recipdq2))) +
            as.integer(!(donordq2 %in% c(recipdq1, recipdq2))),
          NA_integer_
        )
      ) %>%
      dplyr::ungroup()
  } else {
    log_message("    HLA-DQ columns not found - DQ mismatches set to NA")
    hla_df$dq_mismatches <- NA_integer_
  }

  # Calculate total mismatches AND Class I vs Class II split
  # Class I: HLA-A and HLA-B (involved in CD8+ T cell responses)
  # Class II: HLA-DR and HLA-DQ (involved in CD4+ T cell responses, chronic rejection)
  hla_df <- hla_df %>%
    dplyr::mutate(
      # Class I mismatches (A + B)
      class_I_mismatches = a_mismatches + b_mismatches,

      # Class II mismatches (DR + DQ if available)
      class_II_mismatches = dplyr::coalesce(dr_mismatches, 0L) +
                            dplyr::coalesce(dq_mismatches, 0L),

      # Total mismatches (for backward compatibility)
      total_mismatches = class_I_mismatches + class_II_mismatches,

      # Mismatch categories for analysis
      mismatch_category = dplyr::case_when(
        total_mismatches == 0 ~ "Perfect Match (0)",
        total_mismatches <= 2 ~ "Low (1-2)",
        total_mismatches <= 4 ~ "Moderate (3-4)",
        TRUE ~ "High (5-6)"
      ),
      mismatch_category = factor(mismatch_category,
                                  levels = c("Perfect Match (0)", "Low (1-2)",
                                             "Moderate (3-4)", "High (5-6)")),

      # Class-specific categories
      class_I_category = dplyr::case_when(
        class_I_mismatches == 0 ~ "0",
        class_I_mismatches <= 2 ~ "1-2",
        TRUE ~ "3-4"
      ) %>% factor(levels = c("0", "1-2", "3-4")),

      class_II_category = dplyr::case_when(
        class_II_mismatches == 0 ~ "0",
        class_II_mismatches == 1 ~ "1",
        TRUE ~ "2+"
      ) %>% factor(levels = c("0", "1", "2+")),

      # Per-locus mismatch categories (0, 1, or 2)
      a_mismatch_cat = factor(a_mismatches, levels = c(0, 1, 2)),
      b_mismatch_cat = factor(b_mismatches, levels = c(0, 1, 2)),
      dr_mismatch_cat = dplyr::if_else(
        !is.na(dr_mismatches),
        as.character(dr_mismatches),
        NA_character_
      ) %>% factor(levels = c("0", "1", "2"))
    )

  # Create specific mismatch identifiers for allele-level analysis
  hla_df <- hla_df %>%
    dplyr::mutate(
      # Identify which specific donor alleles are mismatched
      mismatched_donor_a_alleles = paste(
        ifelse(donor_a1_mismatch, paste0("A", donora1), ""),
        ifelse(donor_a2_mismatch, paste0("A", donora2), ""),
        sep = ","
      ) %>% gsub("^,|,$", "", .) %>% gsub(",,", ",", .),

      mismatched_donor_b_alleles = paste(
        ifelse(donor_b1_mismatch, paste0("B", donorb1), ""),
        ifelse(donor_b2_mismatch, paste0("B", donorb2), ""),
        sep = ","
      ) %>% gsub("^,|,$", "", .) %>% gsub(",,", ",", .),

      # Combined mismatch string for identification
      mismatch_signature = paste(mismatched_donor_a_alleles,
                                  mismatched_donor_b_alleles,
                                  sep = "|") %>%
        gsub("^\\||\\|$", "", .)
    )

  # Log summary statistics
  log_message(sprintf("    Zygosity distribution:"))
  log_message(sprintf("      Fully heterozygous: %d (%.1f%%)",
                      sum(hla_df$recip_zygosity == "Fully Heterozygous"),
                      100 * mean(hla_df$recip_zygosity == "Fully Heterozygous")))
  log_message(sprintf("      Partially homozygous: %d (%.1f%%)",
                      sum(hla_df$recip_zygosity == "Partially Homozygous"),
                      100 * mean(hla_df$recip_zygosity == "Partially Homozygous")))
  log_message(sprintf("      Fully homozygous: %d (%.1f%%)",
                      sum(hla_df$recip_zygosity == "Fully Homozygous"),
                      100 * mean(hla_df$recip_zygosity == "Fully Homozygous")))

  log_message(sprintf("    Mismatch distribution:"))
  log_message(sprintf("      Total mismatches: median = %.0f, range = %.0f-%.0f",
                      median(hla_df$total_mismatches, na.rm = TRUE),
                      min(hla_df$total_mismatches, na.rm = TRUE),
                      max(hla_df$total_mismatches, na.rm = TRUE)))
  log_message(sprintf("      Class I (A+B): median = %.0f, range = %.0f-%.0f",
                      median(hla_df$class_I_mismatches, na.rm = TRUE),
                      min(hla_df$class_I_mismatches, na.rm = TRUE),
                      max(hla_df$class_I_mismatches, na.rm = TRUE)))
  log_message(sprintf("      Class II (DR+DQ): median = %.0f, range = %.0f-%.0f",
                      median(hla_df$class_II_mismatches, na.rm = TRUE),
                      min(hla_df$class_II_mismatches, na.rm = TRUE),
                      max(hla_df$class_II_mismatches, na.rm = TRUE)))

  hla_df
}


# ==============================================================================
# HYPOTHESIS 1: RECIPIENT ZYGOSITY ANALYSIS
# ==============================================================================

#' Analyze recipient HLA zygosity effects on TCR diversity
#'
#' Tests whether homozygous HLA individuals have less diverse TCR repertoires
#' at baseline (timepoint 0), using zygosity as a dosage variable.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @param output_dir Output directory for figures
#' @return List with statistics and figure paths
analyze_recipient_zygosity <- function(analysis_df, hla_processed, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Focus on baseline (timepoint 0) for diversity hypothesis
  baseline_df <- analysis_df %>%
    dplyr::filter(timepoint == 0)

  if (nrow(baseline_df) < 10) {
    log_warning("  Insufficient baseline data for zygosity analysis")
    return(results)
  }

  log_message(sprintf("    Baseline samples: %d", nrow(baseline_df)))

  # Diversity metrics to test - including size-normalized (residual) and z-score versions
  # Raw metrics (for comparison, but may be confounded with sequencing depth)
  raw_metrics <- c("n_nodes", "n_edges", "degree_entropy", "n_communities",
                   "modularity", "mean_degree", "density", "giant_comp_frac",
                   "global_clust_coef", "mean_local_clust")

  # Size-normalized residual metrics (preferred)
  resid_metrics <- c("modularity_resid", "density_resid", "mean_degree_resid",
                     "degree_entropy_resid", "giant_comp_frac_resid",
                     "global_clust_coef_resid", "mean_local_clust_resid",
                     "mean_betweenness_resid", "degree_cv_resid")

  # Z-score metrics from null model comparison
  z_metrics <- c("z_modularity", "z_transitivity", "z_mean_path_length",
                 "z_mean_local_clustering", "z_n_communities", "z_giant_comp_frac")

  # DRTC metrics
  drtc_metrics <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction",
                    "CD8_DRTC_connectivity", "CD4_DRTC_connectivity",
                    "assortativity_drtc")

  # Combine all candidate metrics (prioritizing normalized versions)
  diversity_metrics <- c(resid_metrics, z_metrics, raw_metrics, drtc_metrics)
  available_metrics <- intersect(diversity_metrics, names(baseline_df))

  log_message(sprintf("    Available metrics for analysis: %d", length(available_metrics)))

  # ===========================================================================
  # 1. Overall zygosity effect (categorical: Fully Het vs Partially vs Fully Hom)
  # ===========================================================================

  for (metric in available_metrics) {
    tryCatch({
      # Kruskal-Wallis test
      kw_test <- kruskal.test(as.formula(paste(metric, "~ recip_zygosity")),
                               data = baseline_df)

      # Effect size (eta-squared approximation)
      n_total <- nrow(baseline_df)
      eta_sq <- (kw_test$statistic - length(unique(baseline_df$recip_zygosity)) + 1) /
                (n_total - length(unique(baseline_df$recip_zygosity)))
      eta_sq <- max(0, eta_sq)  # Ensure non-negative

      results$statistics[[paste0("zygosity_", metric)]] <- list(
        test = "Kruskal-Wallis",
        statistic = kw_test$statistic,
        p_value = kw_test$p.value,
        eta_squared = eta_sq
      )

      # Create visualization
      p <- ggplot2::ggplot(baseline_df,
                            ggplot2::aes(x = recip_zygosity,
                                         y = .data[[metric]],
                                         fill = recip_zygosity)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 2) +
        # Use dosage colors from config for zygosity (0=hetero, 1=partial, 2=homo)
        dosage_cols <- get_colors("hla_dosage", cfg)
        ggplot2::scale_fill_manual(values = c(
          "Fully Heterozygous" = dosage_cols["0"],
          "Partially Homozygous" = dosage_cols["1"],
          "Fully Homozygous" = dosage_cols["2"]
        )) +
        ggplot2::labs(
          title = sprintf("Baseline %s by Recipient HLA Zygosity",
                          gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Hypothesis: Homozygous HLA → Less TCR Diversity\nKruskal-Wallis p = %.4f, η² = %.3f",
                             kw_test$p.value, eta_sq),
          x = "Recipient HLA Zygosity",
          y = gsub("_", " ", tools::toTitleCase(metric)),
          caption = "Baseline (timepoint 0) only"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        signif_layers <- add_bh_corrected_comparisons(
          baseline_df, metric, "recip_zygosity"
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) {
            p <- p + layer
          }
        }
      }

      path <- file.path(output_dir, sprintf("zygosity_baseline_%s.pdf", metric))
      save_plot(path, p, width = 9, height = 7)
      results$figures[[paste0("zygosity_", metric)]] <- path

    }, error = function(e) {
      log_warning(sprintf("    Zygosity analysis for %s failed: %s", metric, e$message))
    })
  }

  # ===========================================================================
  # 2. Dosage analysis: Number of homozygous loci (0, 1, 2, 3)
  # ===========================================================================

  if ("recip_homozygous_count" %in% names(baseline_df)) {
    for (metric in available_metrics[1:min(4, length(available_metrics))]) {
      tryCatch({
        # Linear trend test
        cor_test <- cor.test(baseline_df$recip_homozygous_count,
                              baseline_df[[metric]],
                              method = "spearman")

        results$statistics[[paste0("dosage_", metric)]] <- list(
          test = "Spearman correlation",
          rho = cor_test$estimate,
          p_value = cor_test$p.value
        )

        p <- ggplot2::ggplot(baseline_df,
                              ggplot2::aes(x = factor(recip_homozygous_count),
                                           y = .data[[metric]])) +
          dosage_cols <- get_colors("hla_dosage", cfg)
          ggplot2::geom_violin(fill = dosage_cols["0"], alpha = 0.5) +
          ggplot2::geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 2) +
          ggplot2::geom_smooth(ggplot2::aes(x = recip_homozygous_count,
                                             y = .data[[metric]]),
                               method = "lm", se = TRUE, color = dosage_cols["2"],
                               linetype = "dashed") +
          ggplot2::labs(
            title = sprintf("HLA Homozygosity Dosage Effect on %s",
                            gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("Spearman ρ = %.3f, p = %.4f",
                               cor_test$estimate, cor_test$p.value),
            x = "Number of Homozygous HLA Loci (0-3)",
            y = gsub("_", " ", tools::toTitleCase(metric)),
            caption = "Baseline (timepoint 0) only"
          ) +
          theme_tcr()

        path <- file.path(output_dir, sprintf("zygosity_dosage_%s.pdf", metric))
        save_plot(path, p, width = 9, height = 7)
        results$figures[[paste0("dosage_", metric)]] <- path

      }, error = function(e) NULL)
    }
  }

  # ===========================================================================
  # 3. Locus-specific zygosity effects
  # ===========================================================================

  for (locus in c("a", "b", "dr")) {
    zyg_col <- paste0("recip_", locus, "_homozygous")
    if (!zyg_col %in% names(baseline_df)) next

    for (metric in available_metrics[1:min(3, length(available_metrics))]) {
      tryCatch({
        valid_df <- baseline_df %>% dplyr::filter(!is.na(.data[[zyg_col]]))
        if (nrow(valid_df) < 10) next

        # Wilcoxon test
        wt <- wilcox.test(as.formula(paste(metric, "~", zyg_col)), data = valid_df)

        # Cohen's d
        het_vals <- valid_df[[metric]][!valid_df[[zyg_col]]]
        hom_vals <- valid_df[[metric]][valid_df[[zyg_col]]]
        d <- cohens_d(het_vals, hom_vals)

        results$statistics[[paste0("locus_", locus, "_", metric)]] <- list(
          test = "Wilcoxon",
          p_value = wt$p.value,
          cohens_d = d
        )

        p <- ggplot2::ggplot(valid_df,
                              ggplot2::aes(x = factor(.data[[zyg_col]],
                                                       labels = c("Heterozygous", "Homozygous")),
                                           y = .data[[metric]],
                                           fill = .data[[zyg_col]])) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 2) +
          # Use boolean colors (TRUE=homozygous, FALSE=heterozygous)
          bool_cols <- get_colors("boolean", cfg)
          ggplot2::scale_fill_manual(values = c("TRUE" = bool_cols["FALSE"], "FALSE" = bool_cols["TRUE"])) +
          ggplot2::labs(
            title = sprintf("HLA-%s Zygosity Effect on %s",
                            toupper(locus), gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("Wilcoxon p = %.4f, Cohen's d = %.3f", wt$p.value, d),
            x = sprintf("HLA-%s Zygosity", toupper(locus)),
            y = gsub("_", " ", tools::toTitleCase(metric))
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(output_dir, sprintf("zygosity_locus_%s_%s.pdf", locus, metric))
        save_plot(path, p, width = 8, height = 6)
        results$figures[[paste0("locus_", locus, "_", metric)]] <- path

      }, error = function(e) NULL)
    }
  }

  # Store overall p-value for summary
  if (length(available_metrics) > 0 &&
      !is.null(results$statistics[[paste0("zygosity_", available_metrics[1])]])) {
    results$statistics$overall_p <- results$statistics[[paste0("zygosity_", available_metrics[1])]]$p_value
  }

  log_message(sprintf("    Generated %d zygosity figures", length(results$figures)))

  results
}


# ==============================================================================
# HYPOTHESIS 2: DONOR-RECIPIENT MISMATCH EFFECTS
# ==============================================================================

#' Analyze donor-recipient mismatch effects on network dynamics
#'
#' Tests whether total and locus-specific mismatches affect TCR network
#' dynamics over time post-transplant.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @param output_dir Output directory
#' @return List with statistics and figure paths
analyze_mismatch_effects <- function(analysis_df, hla_processed, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Key network metrics - including size-normalized (residual) and z-score versions
  # Raw metrics
  raw_metrics <- c("modularity", "density", "mean_degree", "n_nodes", "degree_entropy",
                   "giant_comp_frac", "n_communities", "global_clust_coef")

  # Size-normalized residual metrics (preferred)
  resid_metrics <- c("modularity_resid", "density_resid", "mean_degree_resid",
                     "degree_entropy_resid", "giant_comp_frac_resid",
                     "global_clust_coef_resid", "mean_local_clust_resid",
                     "mean_betweenness_resid")

  # Z-score metrics from null model
  z_metrics <- c("z_modularity", "z_transitivity", "z_mean_path_length",
                 "z_mean_local_clustering", "z_n_communities", "z_giant_comp_frac")

  # DRTC metrics
  drtc_metrics <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction",
                    "CD8_DRTC_connectivity", "CD4_DRTC_connectivity")

  # Combine all (prioritizing normalized versions)
  metrics <- c(resid_metrics, z_metrics, raw_metrics, drtc_metrics)
  available_metrics <- intersect(metrics, names(analysis_df))

  if (length(available_metrics) == 0) {
    log_warning("  No network metrics available for mismatch analysis")
    return(results)
  }

  log_message(sprintf("    Available metrics for mismatch analysis: %d", length(available_metrics)))

  # ===========================================================================
  # 1. Total mismatch effects (categorical and continuous)
  # ===========================================================================

  for (metric in available_metrics) {
    tryCatch({
      # Mixed model with total mismatches (accounting for repeated measures)
      mm_formula <- as.formula(paste(metric, "~ total_mismatches + tissue + timepoint + (1|sample_id)"))
      mm <- tryCatch({
        lme4::lmer(mm_formula, data = analysis_df, REML = FALSE)
      }, error = function(e) NULL)

      if (!is.null(mm)) {
        anova_result <- car::Anova(mm, type = "III")
        mm_p <- tryCatch(anova_result["total_mismatches", "Pr(>Chisq)"], error = function(e) NA)

        results$statistics[[paste0("total_mm_", metric)]] <- list(
          test = "Mixed model (LME4)",
          p_value = mm_p
        )
      }

      # Correlation with total mismatches (simple)
      cor_test <- cor.test(analysis_df$total_mismatches, analysis_df[[metric]],
                            method = "spearman", use = "complete.obs")

      results$statistics[[paste0("total_mm_cor_", metric)]] <- list(
        test = "Spearman correlation",
        rho = cor_test$estimate,
        p_value = cor_test$p.value
      )

      # Categorical mismatch plot
      p <- ggplot2::ggplot(analysis_df,
                            ggplot2::aes(x = mismatch_category,
                                         y = .data[[metric]],
                                         fill = mismatch_category)) +
        ggplot2::geom_violin(alpha = 0.7) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
        ggplot2::scale_fill_viridis_d(option = "D", end = 0.9) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s by Total HLA Mismatch",
                          gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Mixed model p = %.4f | Spearman ρ = %.3f",
                             mm_p %||% NA, cor_test$estimate),
          x = "Total Donor-Recipient Mismatches",
          y = gsub("_", " ", tools::toTitleCase(metric))
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none",
                       axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

      path <- file.path(output_dir, sprintf("mismatch_total_%s.pdf", metric))
      save_plot(path, p, width = 12, height = 7)
      results$figures[[paste0("total_", metric)]] <- path

      # Continuous scatter plot with trend
      p_scatter <- ggplot2::ggplot(analysis_df,
                                    ggplot2::aes(x = total_mismatches,
                                                 y = .data[[metric]])) +
        ggplot2::geom_jitter(ggplot2::aes(color = status_3mo),
                             width = 0.2, alpha = 0.5, size = 2) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black") +
        ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s vs Total HLA Mismatch",
                          gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Spearman ρ = %.3f, p = %.4f",
                             cor_test$estimate, cor_test$p.value),
          x = "Total HLA Mismatches (0-6)",
          y = gsub("_", " ", tools::toTitleCase(metric)),
          color = "Outcome"
        ) +
        theme_tcr()

      path <- file.path(output_dir, sprintf("mismatch_scatter_%s.pdf", metric))
      save_plot(path, p_scatter, width = 12, height = 6)
      results$figures[[paste0("scatter_", metric)]] <- path

    }, error = function(e) {
      log_warning(sprintf("    Total mismatch analysis for %s failed: %s", metric, e$message))
    })
  }

  # ===========================================================================
  # 2. Temporal dynamics by mismatch level
  # ===========================================================================

  for (metric in available_metrics[1:min(3, length(available_metrics))]) {
    tryCatch({
      # Time x Mismatch interaction
      int_formula <- as.formula(paste(metric, "~ timepoint * mismatch_category + tissue + (1|sample_id)"))
      int_model <- tryCatch({
        lme4::lmer(int_formula, data = analysis_df, REML = FALSE)
      }, error = function(e) NULL)

      int_p <- NA
      if (!is.null(int_model)) {
        anova_int <- car::Anova(int_model, type = "III")
        int_p <- tryCatch(anova_int["timepoint:mismatch_category", "Pr(>Chisq)"],
                          error = function(e) NA)
      }

      p <- ggplot2::ggplot(analysis_df,
                            ggplot2::aes(x = timepoint, y = .data[[metric]],
                                         color = mismatch_category,
                                         group = sample_id)) +
        ggplot2::geom_line(alpha = 0.2) +
        ggplot2::stat_summary(ggplot2::aes(group = mismatch_category),
                              fun = mean, geom = "line", linewidth = 2) +
        ggplot2::stat_summary(ggplot2::aes(group = mismatch_category,
                                           fill = mismatch_category),
                              fun.data = mean_se, geom = "ribbon",
                              alpha = 0.2, color = NA) +
        ggplot2::scale_color_viridis_d(option = "D", end = 0.9) +
        ggplot2::scale_fill_viridis_d(option = "D", end = 0.9) +
        ggplot2::facet_wrap(~tissue) +
        ggplot2::labs(
          title = sprintf("%s Trajectories by HLA Mismatch Level",
                          gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Time x Mismatch interaction p = %.4f", int_p %||% NA),
          x = "Months Post-Transplant",
          y = gsub("_", " ", tools::toTitleCase(metric)),
          color = "Mismatch"
        ) +
        theme_tcr()

      path <- file.path(output_dir, sprintf("mismatch_temporal_%s.pdf", metric))
      save_plot(path, p, width = 14, height = 6)
      results$figures[[paste0("temporal_", metric)]] <- path

    }, error = function(e) NULL)
  }

  # ===========================================================================
  # 3. Mismatch x Outcome interaction
  # ===========================================================================

  tryCatch({
    # Does mismatch level modify outcome associations?
    int_df <- analysis_df %>%
      dplyr::group_by(mismatch_category, status_3mo) %>%
      dplyr::summarise(
        mean_mod = mean(modularity, na.rm = TRUE),
        se_mod = sd(modularity, na.rm = TRUE) / sqrt(dplyr::n()),
        n = dplyr::n(),
        .groups = "drop"
      )

    p <- ggplot2::ggplot(int_df,
                          ggplot2::aes(x = mismatch_category, y = mean_mod,
                                       color = status_3mo, group = status_3mo)) +
      ggplot2::geom_point(size = 4) +
      ggplot2::geom_line(linewidth = 1.5) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_mod - se_mod,
                                          ymax = mean_mod + se_mod),
                             width = 0.2) +
      ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
      ggplot2::labs(
        title = "HLA Mismatch x Clinical Outcome Interaction",
        subtitle = "Does mismatch level modify the outcome-modularity relationship?",
        x = "Total HLA Mismatches",
        y = "Mean Modularity (± SE)",
        color = "Outcome"
      ) +
      theme_tcr()

    path <- file.path(output_dir, "mismatch_outcome_interaction.pdf")
    save_plot(path, p, width = 10, height = 7)
    results$figures$outcome_interaction <- path

  }, error = function(e) NULL)

  # ===========================================================================
  # 4. CLASS I vs CLASS II COMPARISON
  # Class I (HLA-A, B): CD8+ T cell responses
  # Class II (HLA-DR, DQ): CD4+ T cell responses, chronic rejection driver
  # ===========================================================================

  log_message("  Comparing Class I vs Class II mismatch effects...")

  if ("class_I_mismatches" %in% names(analysis_df) && "class_II_mismatches" %in% names(analysis_df)) {
    for (metric in available_metrics[1:min(3, length(available_metrics))]) {
      tryCatch({
        # Model with both Class I and Class II (to compare effect sizes)
        class_formula <- as.formula(paste(
          metric, "~ class_I_mismatches + class_II_mismatches + tissue + timepoint + (1|sample_id)"
        ))

        class_model <- tryCatch({
          lme4::lmer(class_formula, data = analysis_df, REML = FALSE)
        }, error = function(e) NULL)

        if (!is.null(class_model)) {
          # Extract coefficients
          if (requireNamespace("lmerTest", quietly = TRUE)) {
            model_summary <- summary(lmerTest::as_lmerModLmerTest(class_model))
            coef_table <- as.data.frame(model_summary$coefficients)

            class_I_effect <- coef_table["class_I_mismatches", "Estimate"]
            class_I_p <- coef_table["class_I_mismatches", "Pr(>|t|)"]
            class_II_effect <- coef_table["class_II_mismatches", "Estimate"]
            class_II_p <- coef_table["class_II_mismatches", "Pr(>|t|)"]
          } else {
            model_summary <- summary(class_model)
            coef_table <- as.data.frame(model_summary$coefficients)
            class_I_effect <- coef_table["class_I_mismatches", "Estimate"]
            class_II_effect <- coef_table["class_II_mismatches", "Estimate"]
            class_I_p <- class_II_p <- NA
          }

          results$statistics[[paste0("class_comparison_", metric)]] <- list(
            test = "Mixed model: Class I vs Class II",
            class_I_effect = class_I_effect,
            class_I_p = class_I_p,
            class_II_effect = class_II_effect,
            class_II_p = class_II_p,
            ratio = abs(class_II_effect / class_I_effect)
          )

          log_message(sprintf("      %s: Class I effect=%.4f (p=%.4f), Class II effect=%.4f (p=%.4f)",
                              metric, class_I_effect, class_I_p %||% NA,
                              class_II_effect, class_II_p %||% NA))
        }

        # Correlation comparison
        cor_I <- cor.test(analysis_df$class_I_mismatches, analysis_df[[metric]],
                          method = "spearman", use = "complete.obs")
        cor_II <- cor.test(analysis_df$class_II_mismatches, analysis_df[[metric]],
                           method = "spearman", use = "complete.obs")

        # Create comparison plot
        class_long <- analysis_df %>%
          dplyr::select(sample_id, tissue, status_3mo,
                        dplyr::all_of(metric),
                        class_I_mismatches, class_II_mismatches) %>%
          tidyr::pivot_longer(
            cols = c(class_I_mismatches, class_II_mismatches),
            names_to = "class",
            values_to = "n_mismatches"
          ) %>%
          dplyr::mutate(
            class = dplyr::case_when(
              class == "class_I_mismatches" ~ "Class I (A+B)",
              class == "class_II_mismatches" ~ "Class II (DR+DQ)"
            )
          )

        p_class <- ggplot2::ggplot(class_long,
                                    ggplot2::aes(x = n_mismatches, y = .data[[metric]])) +
          ggplot2::geom_jitter(ggplot2::aes(color = status_3mo),
                               width = 0.15, alpha = 0.4, size = 1.5) +
          ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 1) +
          ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
          ggplot2::facet_grid(tissue ~ class, scales = "free_x") +
          ggplot2::labs(
            title = sprintf("Class I vs Class II HLA Mismatch Effects on %s",
                            gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("Class I ρ=%.3f (p=%.3f) | Class II ρ=%.3f (p=%.3f)",
                               cor_I$estimate, cor_I$p.value,
                               cor_II$estimate, cor_II$p.value),
            x = "Number of Mismatches",
            y = gsub("_", " ", tools::toTitleCase(metric)),
            color = "Outcome"
          ) +
          theme_tcr()

        path <- file.path(output_dir, sprintf("class_I_vs_II_%s.pdf", metric))
        save_plot(path, p_class, width = 12, height = 8)
        results$figures[[paste0("class_comparison_", metric)]] <- path

      }, error = function(e) {
        log_warning(sprintf("    Class comparison for %s failed: %s", metric, e$message))
      })
    }

    # Summary effect size comparison plot
    tryCatch({
      effect_data <- purrr::map_dfr(names(results$statistics), function(stat_name) {
        if (!grepl("^class_comparison_", stat_name)) return(NULL)
        stat <- results$statistics[[stat_name]]
        metric <- gsub("class_comparison_", "", stat_name)

        tibble::tibble(
          metric = metric,
          class = c("Class I (A+B)", "Class II (DR+DQ)"),
          effect = c(stat$class_I_effect, stat$class_II_effect),
          p_value = c(stat$class_I_p, stat$class_II_p)
        )
      })

      if (nrow(effect_data) > 0) {
        p_effect_summary <- ggplot2::ggplot(effect_data,
                                             ggplot2::aes(x = metric, y = effect,
                                                         fill = class)) +
          ggplot2::geom_col(position = "dodge", alpha = 0.8) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
          # Use HLA class colors from config
          hla_class_cols <- get_colors("hla_class", cfg)
          ggplot2::scale_fill_manual(values = c("Class I (A+B)" = hla_class_cols["Class I"],
                                                "Class II (DR+DQ)" = hla_class_cols["Class II"])) +
          ggplot2::coord_flip() +
          ggplot2::labs(
            title = "HLA Class I vs Class II Effects on Network Metrics",
            subtitle = "Class II (DR+DQ) often has stronger effects on chronic rejection",
            x = "Network Metric",
            y = "Effect Size (regression coefficient)",
            fill = "HLA Class"
          ) +
          theme_tcr()

        path <- file.path(output_dir, "class_I_vs_II_summary.pdf")
        save_plot(path, p_effect_summary, width = 10, height = 6)
        results$figures$class_summary <- path
      }
    }, error = function(e) NULL)
  }

  # Store key p-value for summary
  if ("total_mm_modularity" %in% names(results$statistics)) {
    results$statistics$total_mismatch_p <- results$statistics$total_mm_modularity$p_value
  }

  log_message(sprintf("    Generated %d mismatch figures", length(results$figures)))

  results
}


# ==============================================================================
# LOCUS-SPECIFIC ANALYSIS
# ==============================================================================

#' Analyze locus-specific HLA mismatch effects
#'
#' Tests whether mismatches at specific loci (A, B, DR) have differential
#' effects on network dynamics.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @param output_dir Output directory
#' @return List with statistics and figure paths
analyze_locus_specific_effects <- function(analysis_df, hla_processed, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Metrics for locus-specific analysis - include normalized versions
  raw_metrics <- c("modularity", "density", "mean_degree", "degree_entropy")
  resid_metrics <- c("modularity_resid", "density_resid", "mean_degree_resid", "degree_entropy_resid")
  z_metrics <- c("z_modularity", "z_transitivity", "z_mean_local_clustering")

  metrics <- c(resid_metrics, z_metrics, raw_metrics)
  available_metrics <- intersect(metrics, names(analysis_df))

  loci <- c("a", "b", "dr")

  log_message(sprintf("    Available metrics for locus analysis: %d", length(available_metrics)))

  # ===========================================================================
  # 1. Compare locus effects on same metric
  # ===========================================================================

  for (metric in available_metrics) {
    tryCatch({
      # Prepare long format for locus comparison
      locus_long <- analysis_df %>%
        dplyr::select(sample_id, timepoint, tissue, status_3mo,
                      dplyr::all_of(metric),
                      a_mismatches, b_mismatches, dr_mismatches) %>%
        tidyr::pivot_longer(
          cols = c(a_mismatches, b_mismatches, dr_mismatches),
          names_to = "locus",
          values_to = "n_mismatches"
        ) %>%
        dplyr::mutate(
          locus = gsub("_mismatches", "", locus) %>% toupper(),
          n_mismatches = factor(n_mismatches, levels = c(0, 1, 2))
        ) %>%
        dplyr::filter(!is.na(n_mismatches))

      # Locus x Mismatch interaction
      locus_p <- tryCatch({
        lm_model <- lm(as.formula(paste(metric, "~ locus * n_mismatches")), data = locus_long)
        anova(lm_model)["locus:n_mismatches", "Pr(>F)"]
      }, error = function(e) NA)

      results$statistics[[paste0("locus_interaction_", metric)]] <- list(
        test = "ANOVA (Locus x Mismatch interaction)",
        p_value = locus_p
      )

      # Faceted plot by locus
      p <- ggplot2::ggplot(locus_long,
                            ggplot2::aes(x = n_mismatches,
                                         y = .data[[metric]],
                                         fill = locus)) +
        ggplot2::geom_violin(alpha = 0.6) +
        ggplot2::geom_boxplot(width = 0.2, fill = "white",
                              outlier.shape = NA, position = position_dodge(0.9)) +
        ggplot2::facet_wrap(~locus) +
        ggplot2::scale_fill_manual(values = get_colors("hla_locus", cfg)) +
        ggplot2::labs(
          title = sprintf("Locus-Specific Mismatch Effects on %s",
                          gsub("_", " ", tools::toTitleCase(metric))),
          subtitle = sprintf("Locus x Mismatch interaction p = %.4f", locus_p %||% NA),
          x = "Number of Mismatches at Locus (0, 1, or 2)",
          y = gsub("_", " ", tools::toTitleCase(metric)),
          fill = "HLA Locus"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "bottom")

      path <- file.path(output_dir, sprintf("locus_specific_%s.pdf", metric))
      save_plot(path, p, width = 12, height = 7)
      results$figures[[paste0("locus_", metric)]] <- path

    }, error = function(e) {
      log_warning(sprintf("    Locus-specific analysis for %s failed: %s", metric, e$message))
    })
  }

  # ===========================================================================
  # 2. Dosage effect per locus (0 vs 1 vs 2 mismatches)
  # ===========================================================================

  for (locus in loci) {
    mm_col <- paste0(locus, "_mismatches")
    if (!mm_col %in% names(analysis_df)) next

    for (metric in available_metrics[1:min(2, length(available_metrics))]) {
      tryCatch({
        # Jonckheere-Terpstra trend test (or simple Kruskal-Wallis)
        valid_df <- analysis_df %>% dplyr::filter(!is.na(.data[[mm_col]]))

        kw_test <- kruskal.test(as.formula(paste(metric, "~", mm_col)), data = valid_df)
        cor_test <- cor.test(valid_df[[mm_col]], valid_df[[metric]], method = "spearman")

        results$statistics[[paste0(locus, "_dosage_", metric)]] <- list(
          kruskal_p = kw_test$p.value,
          spearman_rho = cor_test$estimate,
          spearman_p = cor_test$p.value
        )

        p <- ggplot2::ggplot(valid_df,
                              ggplot2::aes(x = factor(.data[[mm_col]]),
                                           y = .data[[metric]],
                                           fill = factor(.data[[mm_col]]))) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1.5) +
          ggplot2::scale_fill_manual(values = get_colors("hla_dosage", cfg)) +
          ggplot2::labs(
            title = sprintf("HLA-%s Mismatch Dosage Effect on %s",
                            toupper(locus), gsub("_", " ", tools::toTitleCase(metric))),
            subtitle = sprintf("KW p = %.4f | Spearman ρ = %.3f (p = %.4f)",
                               kw_test$p.value, cor_test$estimate, cor_test$p.value),
            x = sprintf("HLA-%s Mismatches (Dosage: 0, 1, or 2)", toupper(locus)),
            y = gsub("_", " ", tools::toTitleCase(metric)),
            caption = "Each additional mismatch represents a 'dose' of antigenic difference"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        # Add pairwise comparisons
        if (requireNamespace("ggsignif", quietly = TRUE)) {
          signif_layers <- add_bh_corrected_comparisons(
            valid_df, metric, mm_col,
            comparisons = list(c("0", "1"), c("1", "2"), c("0", "2"))
          )
          if (!is.null(signif_layers)) {
            for (layer in signif_layers) {
              p <- p + layer
            }
          }
        }

        path <- file.path(output_dir, sprintf("locus_%s_dosage_%s.pdf", locus, metric))
        save_plot(path, p, width = 9, height = 7)
        results$figures[[paste0(locus, "_dosage_", metric)]] <- path

      }, error = function(e) NULL)
    }
  }

  # ===========================================================================
  # 3. Heatmap: Locus combinations
  # ===========================================================================

  tryCatch({
    # Create summary by A x B mismatch combination
    combo_summary <- analysis_df %>%
      dplyr::group_by(a_mismatches, b_mismatches) %>%
      dplyr::summarise(
        mean_mod = mean(modularity, na.rm = TRUE),
        mean_density = mean(density, na.rm = TRUE),
        n = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::filter(n >= 3)  # Minimum sample size

    if (nrow(combo_summary) >= 4) {
      p <- ggplot2::ggplot(combo_summary,
                            ggplot2::aes(x = factor(a_mismatches),
                                         y = factor(b_mismatches),
                                         fill = mean_mod)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.5) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f\n(n=%d)", mean_mod, n)),
                           size = 4) +
        ggplot2::scale_fill_viridis_c(option = "D") +
        ggplot2::labs(
          title = "Network Modularity by HLA-A x HLA-B Mismatch Combination",
          subtitle = "Identifying high-risk mismatch patterns",
          x = "HLA-A Mismatches",
          y = "HLA-B Mismatches",
          fill = "Mean\nModularity"
        ) +
        theme_tcr() +
        ggplot2::coord_equal()

      path <- file.path(output_dir, "locus_combination_heatmap.pdf")
      save_plot(path, p, width = 9, height = 8)
      results$figures$combination_heatmap <- path
    }

  }, error = function(e) NULL)

  log_message(sprintf("    Generated %d locus-specific figures", length(results$figures)))

  results
}


# ==============================================================================
# SPECIFIC MISMATCH ANALYSIS
# ==============================================================================

#' Identify specific high-risk mismatch combinations
#'
#' Analyzes whether specific donor alleles (when mismatched) are associated
#' with particularly strong network changes or poor outcomes.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @param output_dir Output directory
#' @return List with statistics and figure paths
analyze_specific_mismatches <- function(analysis_df, hla_processed, output_dir) {

  results <- list(figures = list(), statistics = list())

  # ===========================================================================
  # 1. Identify most common mismatched alleles
  # ===========================================================================

  # Count frequency of each mismatched donor allele
  tryCatch({
    # Extract all mismatched alleles from the mismatch signature column
    all_mismatches <- analysis_df %>%
      dplyr::filter(!is.na(mismatch_signature), mismatch_signature != "") %>%
      dplyr::pull(mismatch_signature) %>%
      strsplit(",|\\|") %>%
      unlist() %>%
      .[. != ""]

    if (length(all_mismatches) > 0) {
      mismatch_freq <- table(all_mismatches) %>%
        as.data.frame() %>%
        dplyr::rename(allele = all_mismatches, freq = Freq) %>%
        dplyr::arrange(dplyr::desc(freq)) %>%
        head(20)

      results$statistics$common_mismatches <- mismatch_freq

      # Plot most common mismatched alleles
      p <- ggplot2::ggplot(mismatch_freq,
                            ggplot2::aes(x = reorder(allele, freq),
                                         y = freq)) +
        ggplot2::geom_col(fill = get_colors("hla_dosage", cfg)["2"], alpha = 0.8) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Most Frequently Mismatched Donor Alleles",
          subtitle = "Alleles present in donor but not recipient",
          x = "Donor Allele",
          y = "Frequency (number of donor-recipient pairs)"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "common_mismatched_alleles.pdf")
      save_plot(path, p, width = 10, height = 8)
      results$figures$common_alleles <- path
    }

  }, error = function(e) {
    log_warning(sprintf("    Common mismatch analysis failed: %s", e$message))
  })

  # ===========================================================================
  # 2. Allele-specific effects on network metrics
  # ===========================================================================

  # For each common mismatched allele, compare network metrics
  # when that allele IS vs IS NOT mismatched

  common_alleles <- c("A2", "A1", "A3", "B7", "B8", "B44")  # Common alleles to test

  for (allele in common_alleles) {
    tryCatch({
      # Create binary variable: is this allele mismatched?
      analysis_df <- analysis_df %>%
        dplyr::mutate(
          has_mismatch = grepl(allele, mismatch_signature, fixed = TRUE)
        )

      # Need sufficient samples in both groups
      n_with <- sum(analysis_df$has_mismatch, na.rm = TRUE)
      n_without <- sum(!analysis_df$has_mismatch, na.rm = TRUE)

      if (n_with < 10 || n_without < 10) next

      # Test modularity difference
      wt <- wilcox.test(modularity ~ has_mismatch, data = analysis_df)
      d <- cohens_d(
        analysis_df$modularity[analysis_df$has_mismatch],
        analysis_df$modularity[!analysis_df$has_mismatch]
      )

      results$statistics[[paste0("allele_", allele)]] <- list(
        n_with_mismatch = n_with,
        n_without_mismatch = n_without,
        wilcox_p = wt$p.value,
        cohens_d = d
      )

      # Only plot if marginally significant or large effect
      if (wt$p.value < 0.2 || abs(d) > 0.3) {
        p <- ggplot2::ggplot(analysis_df,
                              ggplot2::aes(x = factor(has_mismatch,
                                                       labels = c("Not Mismatched", "Mismatched")),
                                           y = modularity,
                                           fill = has_mismatch)) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1.5) +
          # Use boolean colors (TRUE=mismatch present)
          bool_cols <- get_colors("boolean", cfg)
          ggplot2::scale_fill_manual(values = c("TRUE" = bool_cols["FALSE"], "FALSE" = bool_cols["TRUE"])) +
          ggplot2::labs(
            title = sprintf("Effect of %s Mismatch on Network Modularity", allele),
            subtitle = sprintf("Wilcoxon p = %.4f, Cohen's d = %.3f (n = %d vs %d)",
                               wt$p.value, d, n_with, n_without),
            x = sprintf("%s Status", allele),
            y = "Network Modularity"
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none")

        path <- file.path(output_dir, sprintf("allele_effect_%s.pdf", allele))
        save_plot(path, p, width = 8, height = 6)
        results$figures[[paste0("allele_", allele)]] <- path
      }

    }, error = function(e) NULL)
  }

  # ===========================================================================
  # 3. Mismatch signature clustering
  # ===========================================================================

  tryCatch({
    # Group patients by their mismatch pattern
    signature_summary <- analysis_df %>%
      dplyr::filter(!is.na(mismatch_signature), mismatch_signature != "") %>%
      dplyr::group_by(mismatch_signature) %>%
      dplyr::summarise(
        n_patients = dplyr::n_distinct(sample_id),
        mean_mod = mean(modularity, na.rm = TRUE),
        mean_density = mean(density, na.rm = TRUE),
        reject_rate = mean(status_3mo == "Reject", na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::filter(n_patients >= 2) %>%
      dplyr::arrange(dplyr::desc(reject_rate))

    if (nrow(signature_summary) >= 5) {
      results$statistics$signature_summary <- signature_summary

      # Plot top signatures by rejection rate
      top_signatures <- signature_summary %>% head(15)

      p <- ggplot2::ggplot(top_signatures,
                            ggplot2::aes(x = reorder(mismatch_signature, reject_rate),
                                         y = reject_rate)) +
        ggplot2::geom_col(ggplot2::aes(fill = mean_mod), alpha = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("n=%d", n_patients)),
                           hjust = -0.1, size = 3) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_viridis_c(option = "D") +
        ggplot2::labs(
          title = "Mismatch Signatures by Rejection Rate",
          subtitle = "Identifying high-risk mismatch combinations",
          x = "Mismatch Signature (Donor Alleles Not in Recipient)",
          y = "Rejection Rate",
          fill = "Mean\nModularity"
        ) +
        theme_tcr() +
        ggplot2::scale_y_continuous(labels = scales::percent)

      path <- file.path(output_dir, "mismatch_signature_outcomes.pdf")
      save_plot(path, p, width = 12, height = 8)
      results$figures$signature_outcomes <- path
    }

  }, error = function(e) NULL)

  # ===========================================================================
  # 4. Bidirectional mismatch analysis (GVH vs HVG direction)
  # ===========================================================================

  # Note: Current analysis focuses on GVH direction (donor alleles in recipient)
  # For HVG direction, we would need to also calculate recipient alleles not in donor

  tryCatch({
    # Calculate HVG direction mismatches
    hla_hvg <- hla_processed %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        # Recipient alleles NOT in donor (HVG direction)
        recip_a1_mismatch_hvg = !(recipa1 %in% c(donora1, donora2)),
        recip_a2_mismatch_hvg = !(recipa2 %in% c(donora1, donora2)),
        a_mismatches_hvg = recip_a1_mismatch_hvg + recip_a2_mismatch_hvg,

        recip_b1_mismatch_hvg = !(recipb1 %in% c(donorb1, donorb2)),
        recip_b2_mismatch_hvg = !(recipb2 %in% c(donorb1, donorb2)),
        b_mismatches_hvg = recip_b1_mismatch_hvg + recip_b2_mismatch_hvg,

        total_mismatches_hvg = a_mismatches_hvg + b_mismatches_hvg
      ) %>%
      dplyr::ungroup() %>%
      dplyr::select(sample_id, a_mismatches_hvg, b_mismatches_hvg, total_mismatches_hvg)

    # Merge with analysis data
    analysis_hvg <- analysis_df %>%
      dplyr::left_join(hla_hvg, by = "sample_id")

    if ("total_mismatches_hvg" %in% names(analysis_hvg)) {
      # Compare GVH vs HVG mismatch effects
      cor_gvh <- cor.test(analysis_hvg$total_mismatches, analysis_hvg$modularity,
                          method = "spearman", use = "complete.obs")
      cor_hvg <- cor.test(analysis_hvg$total_mismatches_hvg, analysis_hvg$modularity,
                          method = "spearman", use = "complete.obs")

      results$statistics$direction <- list(
        gvh_rho = cor_gvh$estimate,
        gvh_p = cor_gvh$p.value,
        hvg_rho = cor_hvg$estimate,
        hvg_p = cor_hvg$p.value
      )

      # Bidirectional comparison plot
      direction_df <- analysis_hvg %>%
        dplyr::select(sample_id, modularity, total_mismatches, total_mismatches_hvg) %>%
        tidyr::pivot_longer(
          cols = c(total_mismatches, total_mismatches_hvg),
          names_to = "direction",
          values_to = "n_mismatches"
        ) %>%
        dplyr::mutate(
          direction = dplyr::case_when(
            direction == "total_mismatches" ~ "GVH (Donor→Recipient)",
            direction == "total_mismatches_hvg" ~ "HVG (Recipient→Donor)"
          )
        )

      p <- ggplot2::ggplot(direction_df,
                            ggplot2::aes(x = n_mismatches, y = modularity)) +
        ggplot2::geom_jitter(alpha = 0.3, width = 0.2) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, color = get_colors("model", cfg)["Network-Only"]) +
        ggplot2::facet_wrap(~direction) +
        ggplot2::labs(
          title = "Mismatch Direction Effects on Network Modularity",
          subtitle = sprintf("GVH: ρ=%.3f (p=%.4f) | HVG: ρ=%.3f (p=%.4f)",
                             cor_gvh$estimate, cor_gvh$p.value,
                             cor_hvg$estimate, cor_hvg$p.value),
          x = "Total Mismatches",
          y = "Network Modularity",
          caption = "GVH = Graft vs Host (donor alleles foreign to recipient)\nHVG = Host vs Graft (recipient alleles foreign to donor)"
        ) +
        theme_tcr()

      path <- file.path(output_dir, "mismatch_direction_comparison.pdf")
      save_plot(path, p, width = 12, height = 6)
      results$figures$direction_comparison <- path
    }

  }, error = function(e) {
    log_warning(sprintf("    Bidirectional analysis failed: %s", e$message))
  })

  log_message(sprintf("    Generated %d specific mismatch figures", length(results$figures)))

  results
}


# ==============================================================================
# SUMMARY VISUALIZATIONS
# ==============================================================================

#' Create HLA analysis summary dashboard
#'
#' Generates a comprehensive summary of all HLA analysis findings.
#'
#' @param results Full HLA analysis results
#' @param output_dir Output directory
#' @return Path to summary figure
create_hla_summary <- function(results, output_dir) {

  # Compile key statistics
  summary_stats <- list(
    n_patients = results$n_patients,
    zygosity_p = results$statistics$zygosity$overall_p,
    mismatch_p = results$statistics$mismatch$total_mismatch_p
  )

  # This would create a multi-panel summary figure

  # For now, just save the statistics

  summary_path <- file.path(output_dir, "hla_analysis_summary.txt")

  sink(summary_path)
  cat("HLA Analysis Summary\n")
  cat("====================\n\n")
  cat(sprintf("Patients analyzed: %d\n", summary_stats$n_patients))
  cat(sprintf("\nHypothesis 1 (Zygosity → Diversity):\n"))
  cat(sprintf("  Overall p-value: %.4f\n", summary_stats$zygosity_p %||% NA))
  cat(sprintf("\nHypothesis 2 (Mismatch → Dynamics):\n"))
  cat(sprintf("  Total mismatch p-value: %.4f\n", summary_stats$mismatch_p %||% NA))
  sink()

  summary_path
}


# ==============================================================================
# ==============================================================================
# ADVANCED HLA ANALYSIS
# ==============================================================================
# ==============================================================================
#
# Extended analyses including:
# - Allele-specific analysis for heterozygotes vs homozygotes at baseline
# - Proper repeated measures handling for longitudinal data
# - Mismatch effects on peripheral blood at timepoints 3, 6, 12
# - Summary of alleles associated with differential network quantifications
#
# ==============================================================================

#' Analyze allele-specific effects on network characteristics
#'
#' Compares heterozygotes vs homozygotes at each locus at baseline (timepoint 0)
#' and identifies alleles associated with differential network quantifications.
#'
#' @param analysis_df Merged analysis dataframe (from run_hla_analysis)
#' @param hla_processed Processed HLA data
#' @param output_dir Output directory
#' @param cfg Configuration list (optional, for analysis parameters)
#' @return List with allele-specific analysis results
#' @export
analyze_allele_specific_effects <- function(analysis_df, hla_processed, output_dir, cfg = NULL) {

  log_message("  Analyzing allele-specific effects...")

  results <- list(figures = list(), statistics = list())

  # Get config parameters or use defaults
  hla_adv_cfg <- cfg$hla_advanced
  baseline_timepoint <- hla_adv_cfg$baseline_timepoint %||% 0
  min_allele_freq <- hla_adv_cfg$min_allele_frequency %||% 5

  # Focus on baseline for initial diversity assessment
  baseline_df <- analysis_df %>%
    dplyr::filter(timepoint == baseline_timepoint)

  if (nrow(baseline_df) < 10) {
    log_warning("    Insufficient baseline data for allele-specific analysis")
    return(results)
  }

  # Metrics to analyze - including size-normalized (residual) and z-score versions
  # Raw metrics
  raw_metrics <- c("n_nodes", "degree_entropy", "n_communities",
                   "modularity", "mean_degree", "density")

  # Size-normalized residual metrics (preferred)
  resid_metrics <- c("modularity_resid", "density_resid", "mean_degree_resid",
                     "degree_entropy_resid", "giant_comp_frac_resid",
                     "global_clust_coef_resid")

  # Z-score metrics from null model
  z_metrics <- c("z_modularity", "z_transitivity", "z_mean_local_clustering",
                 "z_n_communities", "z_giant_comp_frac")

  # DRTC metrics
  drtc_metrics <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction")

  # Combine (prioritizing normalized versions)
  diversity_metrics <- c(resid_metrics, z_metrics, raw_metrics, drtc_metrics)
  available_metrics <- intersect(diversity_metrics, names(baseline_df))

  log_message(sprintf("    Available metrics for allele-specific analysis: %d", length(available_metrics)))

  # ===========================================================================
  # 1. LOCUS-SPECIFIC HETEROZYGOTE VS HOMOZYGOTE ANALYSIS
  # ===========================================================================

  loci <- c("a", "b", "dr")

  allele_effects_summary <- list()

  for (locus in loci) {
    zyg_col <- paste0("recip_", locus, "_homozygous")
    if (!zyg_col %in% names(baseline_df)) next

    for (metric in available_metrics) {
      tryCatch({
        # Split by zygosity status
        het_df <- baseline_df %>% dplyr::filter(!.data[[zyg_col]])
        hom_df <- baseline_df %>% dplyr::filter(.data[[zyg_col]])

        if (nrow(het_df) < 3 || nrow(hom_df) < 3) next

        # Wilcoxon test
        wt <- wilcox.test(het_df[[metric]], hom_df[[metric]])

        # Effect size
        d <- cohens_d(het_df[[metric]], hom_df[[metric]])

        # Store results
        key <- paste0(locus, "_", metric)
        allele_effects_summary[[key]] <- list(
          locus = toupper(locus),
          metric = metric,
          n_het = nrow(het_df),
          n_hom = nrow(hom_df),
          mean_het = mean(het_df[[metric]], na.rm = TRUE),
          mean_hom = mean(hom_df[[metric]], na.rm = TRUE),
          p_value = wt$p.value,
          cohens_d = d,
          direction = ifelse(mean(het_df[[metric]], na.rm = TRUE) >
                               mean(hom_df[[metric]], na.rm = TRUE),
                             "Het > Hom", "Hom > Het")
        )

      }, error = function(e) NULL)
    }
  }

  # Convert to dataframe
  if (length(allele_effects_summary) > 0) {
    allele_effects_df <- do.call(rbind, lapply(allele_effects_summary, as.data.frame))

    # Apply BH correction across all tests
    allele_effects_df$p_adj <- p.adjust(allele_effects_df$p_value, method = "BH")

    # Add significance labels
    allele_effects_df$significance <- dplyr::case_when(
      allele_effects_df$p_adj < 0.001 ~ "***",
      allele_effects_df$p_adj < 0.01 ~ "**",
      allele_effects_df$p_adj < 0.05 ~ "*",
      allele_effects_df$p_adj < 0.1 ~ ".",
      TRUE ~ "ns"
    )

    results$statistics$locus_effects <- allele_effects_df

    # Save summary
    write.csv(allele_effects_df,
              file.path(output_dir, "allele_locus_effects_summary.csv"),
              row.names = FALSE)

    log_message(sprintf("    Locus effects: %d significant (p<0.05) out of %d tests",
                        sum(allele_effects_df$p_adj < 0.05), nrow(allele_effects_df)))
  }

  # ===========================================================================
  # 2. SPECIFIC ALLELE FREQUENCY ANALYSIS
  # ===========================================================================

  # Identify unique alleles at each locus and their associations
  log_message("    Analyzing individual allele associations...")

  allele_associations <- list()

  for (locus in c("a", "b")) {
    col1 <- paste0("recip", locus, "1")
    col2 <- paste0("recip", locus, "2")

    if (!all(c(col1, col2) %in% names(baseline_df))) next

    # Get all unique alleles
    all_alleles <- unique(c(baseline_df[[col1]], baseline_df[[col2]]))
    all_alleles <- all_alleles[!is.na(all_alleles)]

    for (allele in all_alleles) {
      # Create binary: has this allele (at least once) vs doesn't have it
      baseline_df <- baseline_df %>%
        dplyr::mutate(
          has_allele = (.data[[col1]] == allele) | (.data[[col2]] == allele)
        )

      n_with <- sum(baseline_df$has_allele, na.rm = TRUE)
      n_without <- sum(!baseline_df$has_allele, na.rm = TRUE)

      if (n_with < min_allele_freq || n_without < min_allele_freq) next

      for (metric in available_metrics[1:min(3, length(available_metrics))]) {
        tryCatch({
          wt <- wilcox.test(baseline_df[[metric]] ~ baseline_df$has_allele)

          with_mean <- mean(baseline_df[[metric]][baseline_df$has_allele], na.rm = TRUE)
          without_mean <- mean(baseline_df[[metric]][!baseline_df$has_allele], na.rm = TRUE)

          key <- paste0(toupper(locus), allele, "_", metric)
          allele_associations[[key]] <- list(
            allele = paste0(toupper(locus), allele),
            locus = toupper(locus),
            metric = metric,
            n_with = n_with,
            n_without = n_without,
            mean_with = with_mean,
            mean_without = without_mean,
            p_value = wt$p.value,
            effect = with_mean - without_mean
          )

        }, error = function(e) NULL)
      }
    }
  }

  if (length(allele_associations) > 0) {
    allele_assoc_df <- do.call(rbind, lapply(allele_associations, as.data.frame))
    allele_assoc_df$p_adj <- p.adjust(allele_assoc_df$p_value, method = "BH")

    # Sort by effect size
    allele_assoc_df <- allele_assoc_df %>%
      dplyr::arrange(p_adj)

    results$statistics$allele_associations <- allele_assoc_df

    # Save
    write.csv(allele_assoc_df,
              file.path(output_dir, "individual_allele_associations.csv"),
              row.names = FALSE)

    # Report significant findings
    sig_alleles <- allele_assoc_df %>% dplyr::filter(p_adj < 0.1)
    if (nrow(sig_alleles) > 0) {
      log_message(sprintf("    Significant allele associations (FDR<0.1): %d",
                          nrow(sig_alleles)))
      for (i in 1:min(5, nrow(sig_alleles))) {
        log_message(sprintf("      %s: %s effect=%.3f, p_adj=%.4f",
                            sig_alleles$allele[i], sig_alleles$metric[i],
                            sig_alleles$effect[i], sig_alleles$p_adj[i]))
      }
    }
  }

  results
}


#' Analyze mismatch effects with proper repeated measures handling
#'
#' Uses mixed-effects models to account for repeated measurements from
#' the same patient across timepoints. Focuses on peripheral blood at
#' timepoints 3, 6, and 12.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @param output_dir Output directory
#' @param cfg Configuration list (optional, for analysis parameters)
#' @return List with longitudinal analysis results
#' @export
analyze_longitudinal_mismatch_effects <- function(analysis_df, hla_processed, output_dir, cfg = NULL) {

  log_message("  Analyzing longitudinal mismatch effects with mixed models...")

  results <- list(figures = list(), statistics = list())

  # Get config parameters or use defaults
  hla_adv_cfg <- cfg$hla_advanced
  longitudinal_tissue <- hla_adv_cfg$longitudinal_tissue %||% "PBMC"
  longitudinal_timepoints <- hla_adv_cfg$longitudinal_timepoints %||% c(3, 6, 12)

  # Filter to specified tissue at relevant timepoints
  pbmc_df <- analysis_df %>%
    dplyr::filter(
      tissue == longitudinal_tissue,
      timepoint %in% longitudinal_timepoints
    )

  if (nrow(pbmc_df) < 20) {
    log_warning(sprintf("    Insufficient %s longitudinal data", longitudinal_tissue))
    return(results)
  }

  log_message(sprintf("    Analyzing %d %s observations at timepoints %s",
                      nrow(pbmc_df), longitudinal_tissue,
                      paste(longitudinal_timepoints, collapse = ", ")))

  # Metrics to analyze - including size-normalized (residual) and z-score versions
  # Raw metrics
  raw_metrics <- c("modularity", "density", "mean_degree", "n_nodes",
                   "degree_entropy", "giant_comp_frac")

  # Size-normalized residual metrics (preferred)
  resid_metrics <- c("modularity_resid", "density_resid", "mean_degree_resid",
                     "degree_entropy_resid", "giant_comp_frac_resid",
                     "global_clust_coef_resid")

  # Z-score metrics from null model
  z_metrics <- c("z_modularity", "z_transitivity", "z_mean_path_length",
                 "z_mean_local_clustering", "z_giant_comp_frac")

  # DRTC metrics
  drtc_metrics <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction",
                    "CD8_DRTC_connectivity", "CD4_DRTC_connectivity")

  # Combine (prioritizing normalized versions)
  metrics <- c(resid_metrics, z_metrics, raw_metrics, drtc_metrics)
  available_metrics <- intersect(metrics, names(pbmc_df))

  log_message(sprintf("    Available metrics for longitudinal analysis: %d", length(available_metrics)))

  # ===========================================================================
  # 1. MIXED MODEL: Mismatch main effect + Time interaction
  # ===========================================================================

  mixed_model_results <- list()

  for (metric in available_metrics) {
    tryCatch({
      # Model 1: Total mismatch effect with random intercept for patient
      formula_main <- as.formula(paste(
        metric, "~ total_mismatches + factor(timepoint) + (1|sample_id)"
      ))

      model_main <- lme4::lmer(formula_main, data = pbmc_df, REML = FALSE)

      # Model 2: Mismatch x Time interaction
      formula_int <- as.formula(paste(
        metric, "~ total_mismatches * factor(timepoint) + (1|sample_id)"
      ))

      model_int <- lme4::lmer(formula_int, data = pbmc_df, REML = FALSE)

      # Compare models
      anova_compare <- anova(model_main, model_int)
      interaction_p <- anova_compare$`Pr(>Chisq)`[2]

      # Extract coefficients
      if (requireNamespace("lmerTest", quietly = TRUE)) {
        model_summary <- summary(lmerTest::as_lmerModLmerTest(model_main))
        coef_table <- as.data.frame(model_summary$coefficients)
        mismatch_effect <- coef_table["total_mismatches", "Estimate"]
        mismatch_p <- coef_table["total_mismatches", "Pr(>|t|)"]
      } else {
        model_summary <- summary(model_main)
        coef_table <- as.data.frame(model_summary$coefficients)
        mismatch_effect <- coef_table["total_mismatches", "Estimate"]
        mismatch_p <- NA
      }

      mixed_model_results[[metric]] <- list(
        metric = metric,
        mismatch_effect = mismatch_effect,
        mismatch_p = mismatch_p,
        interaction_p = interaction_p,
        aic_main = AIC(model_main),
        aic_interaction = AIC(model_int),
        interaction_significant = interaction_p < 0.05,
        n_obs = nrow(pbmc_df),
        n_patients = length(unique(pbmc_df$sample_id))
      )

    }, error = function(e) {
      log_warning(sprintf("    Mixed model for %s failed: %s", metric, e$message))
    })
  }

  if (length(mixed_model_results) > 0) {
    # Convert to dataframe
    mixed_df <- do.call(rbind, lapply(mixed_model_results, function(x) {
      data.frame(
        metric = x$metric,
        mismatch_effect = x$mismatch_effect,
        mismatch_p = x$mismatch_p,
        interaction_p = x$interaction_p,
        interaction_significant = x$interaction_significant,
        stringsAsFactors = FALSE
      )
    }))

    # BH correction
    mixed_df$mismatch_p_adj <- p.adjust(mixed_df$mismatch_p, method = "BH")
    mixed_df$interaction_p_adj <- p.adjust(mixed_df$interaction_p, method = "BH")

    results$statistics$mixed_models <- mixed_df

    # Save
    write.csv(mixed_df,
              file.path(output_dir, "longitudinal_mixed_model_results.csv"),
              row.names = FALSE)

    log_message(sprintf("    Significant mismatch effects (p_adj<0.05): %d/%d metrics",
                        sum(mixed_df$mismatch_p_adj < 0.05, na.rm = TRUE),
                        nrow(mixed_df)))
  }

  # ===========================================================================
  # 2. PER-LOCUS LONGITUDINAL EFFECTS
  # ===========================================================================

  locus_effects <- list()

  for (locus in c("a", "b", "dr")) {
    mm_col <- paste0(locus, "_mismatches")
    if (!mm_col %in% names(pbmc_df)) next

    for (metric in available_metrics[1:min(3, length(available_metrics))]) {
      tryCatch({
        formula_locus <- as.formula(paste(
          metric, "~", mm_col, "+ factor(timepoint) + (1|sample_id)"
        ))

        model_locus <- lme4::lmer(formula_locus, data = pbmc_df, REML = FALSE)

        if (requireNamespace("lmerTest", quietly = TRUE)) {
          model_summary <- summary(lmerTest::as_lmerModLmerTest(model_locus))
          coef_table <- as.data.frame(model_summary$coefficients)
          if (mm_col %in% rownames(coef_table)) {
            effect <- coef_table[mm_col, "Estimate"]
            p_val <- coef_table[mm_col, "Pr(>|t|)"]
          } else {
            effect <- NA
            p_val <- NA
          }
        } else {
          effect <- NA
          p_val <- NA
        }

        locus_effects[[paste0(locus, "_", metric)]] <- list(
          locus = toupper(locus),
          metric = metric,
          effect = effect,
          p_value = p_val
        )

      }, error = function(e) NULL)
    }
  }

  if (length(locus_effects) > 0) {
    locus_df <- do.call(rbind, lapply(locus_effects, as.data.frame))
    locus_df$p_adj <- p.adjust(locus_df$p_value, method = "BH")

    results$statistics$locus_longitudinal <- locus_df

    write.csv(locus_df,
              file.path(output_dir, "locus_longitudinal_effects.csv"),
              row.names = FALSE)
  }

  # ===========================================================================
  # 3. TIME-SPECIFIC MISMATCH EFFECTS
  # ===========================================================================

  timepoint_effects <- list()

  for (tp in c(3, 6, 12)) {
    tp_df <- pbmc_df %>% dplyr::filter(timepoint == tp)

    if (nrow(tp_df) < 10) next

    for (metric in available_metrics[1:min(3, length(available_metrics))]) {
      tryCatch({
        cor_test <- cor.test(tp_df$total_mismatches, tp_df[[metric]],
                              method = "spearman")

        timepoint_effects[[paste0("tp", tp, "_", metric)]] <- list(
          timepoint = tp,
          metric = metric,
          rho = cor_test$estimate,
          p_value = cor_test$p.value,
          n = nrow(tp_df)
        )

      }, error = function(e) NULL)
    }
  }

  if (length(timepoint_effects) > 0) {
    tp_df <- do.call(rbind, lapply(timepoint_effects, as.data.frame))
    tp_df$p_adj <- p.adjust(tp_df$p_value, method = "BH")

    results$statistics$timepoint_effects <- tp_df

    write.csv(tp_df,
              file.path(output_dir, "timepoint_specific_effects.csv"),
              row.names = FALSE)

    log_message(sprintf("    Timepoint-specific effects computed for tp 3, 6, 12"))
  }

  results
}


#' Extract HLA-derived features for predictive modeling
#'
#' Creates modeling-ready features from HLA analysis, including
#' interaction terms and derived variables.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @return Dataframe with HLA features per patient
#' @export
extract_hla_model_features <- function(analysis_df, hla_processed) {

  log_message("  Extracting HLA features for modeling...")

  # Get unique patients
  patient_ids <- unique(analysis_df$sample_id)

  # Base HLA features
  hla_features <- hla_processed %>%
    dplyr::filter(sample_id %in% patient_ids) %>%
    dplyr::select(
      sample_id,
      # Mismatch counts
      total_mismatches, a_mismatches, b_mismatches,
      dplyr::any_of("dr_mismatches"),
      # Zygosity features
      recip_homozygous_count,
      dplyr::any_of(c("recip_a_homozygous", "recip_b_homozygous", "recip_dr_homozygous"))
    )

  # Add derived features

  # 1. Mismatch dosage categories
  hla_features <- hla_features %>%
    dplyr::mutate(
      # High vs low mismatch
      high_mismatch = as.integer(total_mismatches >= 4),
      # Any A mismatch
      any_a_mismatch = as.integer(a_mismatches > 0),
      # Any B mismatch
      any_b_mismatch = as.integer(b_mismatches > 0),
      # Full A mismatch (both alleles)
      full_a_mismatch = as.integer(a_mismatches == 2),
      full_b_mismatch = as.integer(b_mismatches == 2)
    )

  # 2. Homozygosity features
  hla_features <- hla_features %>%
    dplyr::mutate(
      # Any homozygosity
      any_homozygous = as.integer(recip_homozygous_count > 0),
      # Fully heterozygous
      fully_heterozygous = as.integer(recip_homozygous_count == 0)
    )

  # 3. Calculate network change features (baseline to month 3)
  network_changes <- analysis_df %>%
    dplyr::filter(tissue == "PBMC", timepoint %in% c(0, 3)) %>%
    dplyr::group_by(sample_id, timepoint) %>%
    dplyr::summarise(
      modularity = mean(modularity, na.rm = TRUE),
      density = mean(density, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      id_cols = sample_id,
      names_from = timepoint,
      values_from = c(modularity, density),
      names_prefix = "tp"
    ) %>%
    dplyr::mutate(
      modularity_change = modularity_tp3 - modularity_tp0,
      density_change = density_tp3 - density_tp0
    ) %>%
    dplyr::select(sample_id, modularity_change, density_change)

  # Merge
  hla_features <- hla_features %>%
    dplyr::left_join(network_changes, by = "sample_id")

  log_message(sprintf("    Extracted %d HLA features for %d patients",
                      ncol(hla_features) - 1, nrow(hla_features)))

  hla_features
}


#' Run extended HLA analysis
#'
#' Wrapper function that runs all advanced HLA analyses including
#' allele-specific effects and longitudinal mixed models.
#'
#' @param cfg Configuration
#' @param unified_df Unified dataframe
#' @param hla_results Results from basic HLA analysis (run_hla_analysis)
#' @return Extended HLA analysis results
#' @export
run_hla_advanced_analysis <- function(cfg, unified_df, hla_results) {

  log_message("")
  log_message("═══════════════════════════════════════════════════════════════")
  log_message("ADVANCED HLA ANALYSIS")
  log_message("═══════════════════════════════════════════════════════════════")

  if (is.null(hla_results) || hla_results$status != "completed") {
    log_warning("Basic HLA analysis not completed - skipping advanced analysis")
    return(list(status = "skipped"))
  }

  output_dir <- file.path(cfg$paths$viz_dir, "hla_analysis", "advanced")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(status = "completed", figures = list(), statistics = list())

  # Get analysis_df and hla_processed from basic results
  # These should be available if run_hla_analysis was successful
  hla_processed <- hla_results$hla_processed

  # Merge unified_df with HLA data (same as in run_hla_analysis)
  existing_hla_cols <- intersect(names(unified_df), names(hla_processed))
  existing_hla_cols <- setdiff(existing_hla_cols, "sample_id")

  if (length(existing_hla_cols) > 0) {
    analysis_df <- unified_df %>%
      dplyr::select(-dplyr::any_of(existing_hla_cols)) %>%
      dplyr::left_join(hla_processed, by = "sample_id") %>%
      dplyr::filter(!is.na(total_mismatches))
  } else {
    analysis_df <- unified_df %>%
      dplyr::left_join(hla_processed, by = "sample_id") %>%
      dplyr::filter(!is.na(total_mismatches))
  }

  # 1. Allele-specific analysis
  allele_results <- analyze_allele_specific_effects(analysis_df, hla_processed, output_dir, cfg)
  results$allele_specific <- allele_results
  results$statistics <- c(results$statistics, allele_results$statistics)

  # 2. Longitudinal analysis with mixed models
  longitudinal_results <- analyze_longitudinal_mismatch_effects(analysis_df, hla_processed, output_dir, cfg)
  results$longitudinal <- longitudinal_results
  results$statistics <- c(results$statistics, longitudinal_results$statistics)

  # 3. Extract HLA features for modeling
  results$model_features <- extract_hla_model_features(analysis_df, hla_processed)

  # Save model features
  write.csv(results$model_features,
            file.path(output_dir, "hla_model_features.csv"),
            row.names = FALSE)

  log_message("Advanced HLA analysis completed")
  log_message("═══════════════════════════════════════════════════════════════")

  results
}
