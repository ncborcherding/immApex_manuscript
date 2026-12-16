# ==============================================================================
# PIPELINE STEP 07: COMPREHENSIVE HLA MISMATCH ANALYSIS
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
# - Class I vs Class II HLA comparison
# - Bidirectional mismatch analysis (GVH vs HVG direction)
#
# HYPOTHESIS 1: HLA Diversity → TCR Diversity
#   Mechanism: Each HLA allele presents a distinct peptide repertoire.
#   Homozygous individuals present fewer unique peptides, restricting
#   the range of positively-selected TCRs during thymic development.
#   - Homozygous HLA individuals should have LESS diverse TCR repertoires
#   - Unless specific alleles drive diversity (allele-specific effects)
#   - Test at baseline (timepoint 0) before transplant effects
#
# HYPOTHESIS 2: Donor-Recipient Mismatch → Clonal Dynamics
#   Mechanism: Mismatched donor HLA alleles present novel peptide:HLA
#   complexes that activate alloreactive T cells, driving clonal expansion
#   detectable as network structure changes (density, modularity shifts).
#   - Specific mismatches may drive stronger alloimmune responses
#   - Locus-specific effects (A vs B vs DR)
#   - Dosage effects (0, 1, or 2 mismatches per locus)
#
# DESIGN CHOICE: Mismatch direction is GVH (graft-versus-host) only.
#   GVH mismatches (donor alleles foreign to recipient) directly drive
#   recipient T-cell alloreactivity, which is what TCR network metrics capture.
#   HVG direction is less relevant for peripheral TCR repertoire changes.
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

# Set global seed for reproducibility
HLA_ANALYSIS_SEED <- 42

# ==============================================================================
# METRIC DEFINITIONS FOR HLA ANALYSIS
# ==============================================================================

#' Get comprehensive list of network metrics for HLA analysis
#'
#' Delegates to the canonical get_metric_definitions() from utils.R.
#' Prioritizes size-normalized metrics to avoid confounding with sequencing depth.
#'
#' @param df Optional dataframe to filter by available columns
#' @return List with metric vectors by category
#' @noRd
get_hla_analysis_metrics <- function(df = NULL) {
  defs <- get_metric_definitions(df)

  resid_metrics <- defs$resid
  raw_metrics <- defs$raw
  drtc_metrics <- c(defs$drtc, defs$drtc_resid)
  all_metrics <- defs$all

  list(
    resid = resid_metrics,
    raw = raw_metrics,
    drtc = drtc_metrics,
    all = all_metrics,
    # Combined preferred metrics (normalized only)
    preferred = c(resid_metrics, drtc_metrics)
  )
}

# ==============================================================================
# FOCUSED HLA IMPACT ANALYSIS (3 well-powered tests)
# ==============================================================================

#' Analyze HLA impact with 3 well-powered statistical tests
#'
#' Consolidates HLA analysis into exactly 3 tests to maximize statistical power
#' given the sample size (~54 patients):
#'
#' 1. Kruskal-Wallis: composite mismatch load vs metric residuals (all metrics)
#' 2. Wilcoxon: binary recipient zygosity (Any Homozygous vs Heterozygous)
#'    vs metric residuals at baseline (timepoint 0)
#' 3. Spearman: mismatch load vs CD8_DRTC_fraction
#'
#' All p-values are BH-corrected within each test family.
#'
#' @param analysis_df Analysis dataframe with HLA and metric columns
#' @param hla_processed Processed HLA data
#' @param cfg Configuration list
#' @param output_dir Output directory for results
#' @return List with results from all 3 tests
#' @export
analyze_hla_impact <- function(analysis_df, hla_processed, cfg, output_dir) {

  log_message("  Running focused HLA impact analysis (3 tests)...")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  metrics_info <- get_hla_analysis_metrics(analysis_df)
  resid_metrics <- metrics_info$resid

  results <- list()

  # =========================================================================
  # TEST 1: Kruskal-Wallis - composite mismatch load vs metric residuals
  # =========================================================================
  log_message("    Test 1: Kruskal-Wallis (mismatch load vs metrics)...")

  if ("total_mismatches" %in% names(analysis_df) && length(resid_metrics) > 0) {
    kw_results <- purrr::map_dfr(resid_metrics, function(metric) {
      df_test <- analysis_df %>%
        dplyr::filter(!is.na(.data[[metric]]), !is.na(total_mismatches))

      if (nrow(df_test) < 10 || length(unique(df_test$total_mismatches)) < 2) {
        return(tibble::tibble(metric = metric, kw_statistic = NA_real_,
                              kw_p = NA_real_, n = nrow(df_test)))
      }

      kw <- tryCatch(
        kruskal.test(as.formula(paste(metric, "~ factor(total_mismatches)")),
                     data = df_test),
        error = function(e) NULL
      )

      tibble::tibble(
        metric = metric,
        kw_statistic = if (!is.null(kw)) kw$statistic else NA_real_,
        kw_p = if (!is.null(kw)) kw$p.value else NA_real_,
        n = nrow(df_test)
      )
    })

    if (nrow(kw_results) > 0) {
      kw_results$kw_p_adj <- p.adjust(kw_results$kw_p, method = "BH")
    }
    results$kruskal_wallis <- kw_results
  }

  # =========================================================================
  # TEST 2: Wilcoxon - binary zygosity vs metrics at baseline
  # =========================================================================
  log_message("    Test 2: Wilcoxon (zygosity vs baseline metrics)...")

  zygo_col <- if ("recip_homozygous_count" %in% names(analysis_df)) {
    "recip_homozygous_count"
  } else NULL

  if (!is.null(zygo_col) && length(resid_metrics) > 0) {
    baseline_df <- analysis_df %>%
      dplyr::filter(timepoint == 0) %>%
      dplyr::mutate(
        zygosity_binary = ifelse(.data[[zygo_col]] > 0,
                                  "Any Homozygous", "Heterozygous")
      )

    if (nrow(baseline_df) >= 10 &&
        length(unique(baseline_df$zygosity_binary)) == 2) {

      wilcox_results <- purrr::map_dfr(resid_metrics, function(metric) {
        df_test <- baseline_df %>%
          dplyr::filter(!is.na(.data[[metric]]))

        if (nrow(df_test) < 10) {
          return(tibble::tibble(metric = metric, wilcox_W = NA_real_,
                                wilcox_p = NA_real_, n = nrow(df_test)))
        }

        wt <- tryCatch(
          wilcox.test(as.formula(paste(metric, "~ zygosity_binary")),
                      data = df_test),
          error = function(e) NULL
        )

        tibble::tibble(
          metric = metric,
          wilcox_W = if (!is.null(wt)) wt$statistic else NA_real_,
          wilcox_p = if (!is.null(wt)) wt$p.value else NA_real_,
          n = nrow(df_test)
        )
      })

      if (nrow(wilcox_results) > 0) {
        wilcox_results$wilcox_p_adj <- p.adjust(wilcox_results$wilcox_p, method = "BH")
      }
      results$zygosity_wilcoxon <- wilcox_results
    }
  }

  # =========================================================================
  # TEST 3: Spearman - mismatch load vs CD8_DRTC_fraction
  # =========================================================================
  log_message("    Test 3: Spearman (mismatch load vs DRTC fraction)...")

  if ("total_mismatches" %in% names(analysis_df) &&
      "CD8_DRTC_fraction" %in% names(analysis_df)) {

    drtc_df <- analysis_df %>%
      dplyr::filter(!is.na(total_mismatches), !is.na(CD8_DRTC_fraction))

    if (nrow(drtc_df) >= 10) {
      spearman_test <- tryCatch({
        cor.test(drtc_df$total_mismatches, drtc_df$CD8_DRTC_fraction,
                 method = "spearman", exact = FALSE)
      }, error = function(e) NULL)

      results$spearman_drtc <- tibble::tibble(
        metric_x = "total_mismatches",
        metric_y = "CD8_DRTC_fraction",
        rho = if (!is.null(spearman_test)) spearman_test$estimate else NA_real_,
        p_value = if (!is.null(spearman_test)) spearman_test$p.value else NA_real_,
        n = nrow(drtc_df)
      )
    }
  }

  # Save combined results
  tryCatch({
    if (!is.null(results$kruskal_wallis)) {
      readr::write_csv(results$kruskal_wallis,
                       file.path(output_dir, "hla_kruskal_wallis_results.csv"))
    }
    if (!is.null(results$zygosity_wilcoxon)) {
      readr::write_csv(results$zygosity_wilcoxon,
                       file.path(output_dir, "hla_zygosity_wilcoxon_results.csv"))
    }
    if (!is.null(results$spearman_drtc)) {
      readr::write_csv(results$spearman_drtc,
                       file.path(output_dir, "hla_spearman_drtc_results.csv"))
    }
  }, error = function(e) {
    log_warning(sprintf("Failed to save HLA impact results: %s", e$message))
  })

  log_message("    Focused HLA analysis complete")
  results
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
#' - Class I vs Class II comparison
#' - Mismatch signature analysis
#'
#' After all HLA-specific analyses, this function also evaluates whether combining
#' TCR network features with HLA features improves predictive performance compared
#' to TCR-only models (from Step 6). This uses the same benchmarking framework
#' (Random Forest, XGBoost, Elastic Net) to ensure fair comparison.
#'
#' @param cfg Configuration list with paths
#' @param unified_df Unified network metrics dataframe
#' @param hla_data HLA typing data (from metadata import)
#' @param run_predictions Whether to run TCR+HLA combined model comparison (default TRUE)
#' @param run_tissue_stratified Whether to run tissue-stratified analysis (default TRUE)
#' @return List containing analysis results and figure paths
#' @export
run_hla_analysis <- function(cfg, unified_df, hla_data,
                              run_predictions = TRUE,
                              run_tissue_stratified = TRUE) {

  set.seed(HLA_ANALYSIS_SEED)

  log_message("STEP 07: HLA MISMATCH ANALYSIS")
  log_message("═══════════════════════════════════════════════════════════════")

  # Validate inputs
  if (is.null(hla_data) || nrow(hla_data) == 0) {
    log_warning("No HLA data available - skipping HLA analysis")
    return(list(status = "skipped", reason = "No HLA data"))
  }

  # Create output directories
  hla_dir <- file.path(cfg$paths$viz_dir, "HLA_Analysis")
  summary_dir <- file.path(cfg$paths$summary_dir, "HLA_Analysis")
  dir.create(hla_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(
    status = "completed",
    output_dirs = list(viz = hla_dir, summary = summary_dir),
    figures = list(),
    statistics = list()
  )

  # ===========================================================================
  # 1. PREPARE HLA DATA
  # ===========================================================================
  log_message("[1/8] Preparing HLA data...")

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

  # Add log_n_nodes if missing
  if (!"log_n_nodes" %in% names(analysis_df)) {
    analysis_df <- analysis_df %>%
      dplyr::mutate(log_n_nodes = log10(n_nodes + 1))
  }

  # Ensure categorical timepoint factor for mixed-effects models
  if (!"timepoint_factor" %in% names(analysis_df)) {
    analysis_df$timepoint_factor <- factor(analysis_df$timepoint)
  }

  # Ensure numeric types for key variables used in models and correlations
  # (factors/characters from metadata cause "non-numeric argument" errors)
  numeric_cols <- c("total_mismatches", "a_mismatches", "b_mismatches",
                    "dr_mismatches", "class_I_mismatches", "class_II_mismatches",
                    "recip_homozygous_count", "timepoint",
                    "antigenic_load", "mismatch_diversity",
                    "has_homozygous_donor_mismatch", "donor_homozygous_count",
                    "a_unique_foreign", "b_unique_foreign", "dr_unique_foreign")
  for (col in intersect(numeric_cols, names(analysis_df))) {
    if (!is.numeric(analysis_df[[col]])) {
      analysis_df[[col]] <- as.numeric(as.character(analysis_df[[col]]))
    }
  }

  log_message(sprintf("  Merged data: %d observations from %d patients",
                      nrow(analysis_df), length(unique(analysis_df$sample_id))))

  results$hla_processed <- hla_processed
  results$n_patients <- length(unique(analysis_df$sample_id))

  # ===========================================================================
  # 1b. FOCUSED HLA IMPACT (3 well-powered tests)
  # ===========================================================================
  log_message("[1b/8] Running focused HLA impact analysis (3 well-powered tests)...")

  hla_impact_results <- analyze_hla_impact(
    analysis_df, hla_processed, cfg, summary_dir
  )
  results$statistics$hla_impact <- hla_impact_results

  # ===========================================================================
  # 2. HYPOTHESIS 1: RECIPIENT ZYGOSITY → TCR DIVERSITY
  # ===========================================================================
  log_message("[2/8] Testing Hypothesis 1: Recipient HLA zygosity effects...")

  zygosity_results <- analyze_recipient_zygosity(
    analysis_df, hla_processed, cfg, hla_dir
  )

  results$zygosity <- zygosity_results
  results$figures <- c(results$figures, zygosity_results$figures)
  results$statistics$zygosity <- zygosity_results$statistics

  # ===========================================================================
  # 3. HYPOTHESIS 2: DONOR-RECIPIENT MISMATCH EFFECTS
  # ===========================================================================
  log_message("[3/8] Testing Hypothesis 2: Donor-recipient mismatch effects...")

  mismatch_results <- analyze_mismatch_effects(
    analysis_df, hla_processed, cfg, hla_dir
  )

  results$mismatch <- mismatch_results
  results$figures <- c(results$figures, mismatch_results$figures)
  results$statistics$mismatch <- mismatch_results$statistics

  # ===========================================================================
  # 4. LOCUS-SPECIFIC AND ALLELE-SPECIFIC ANALYSIS
  # ===========================================================================
  log_message("[4/8] Analyzing locus-specific and allele-specific effects...")

  locus_results <- analyze_locus_specific_effects(
    analysis_df, hla_processed, cfg, hla_dir
  )

  results$locus_specific <- locus_results
  results$figures <- c(results$figures, locus_results$figures)
  results$statistics$locus <- locus_results$statistics

  # ===========================================================================
  # 5. SPECIFIC MISMATCH COMBINATIONS
  # ===========================================================================
  log_message("[5/8] Identifying high-risk mismatch combinations...")

  specific_results <- analyze_specific_mismatches(
    analysis_df, hla_processed, cfg, hla_dir
  )

  results$specific_mismatches <- specific_results
  results$figures <- c(results$figures, specific_results$figures)
  results$statistics$specific <- specific_results$statistics

  # ===========================================================================
  # 6. ADVANCED ANALYSIS (Allele-specific, Longitudinal)
  # ===========================================================================
  log_message("[6/8] Running advanced HLA analysis...")

  advanced_results <- run_advanced_hla_analysis(
    analysis_df, hla_processed, cfg, hla_dir, summary_dir
  )

  results$advanced <- advanced_results
  results$figures <- c(results$figures, advanced_results$figures)
  results$statistics$advanced <- advanced_results$statistics

  # ===========================================================================
  # 7. EXTRACT HLA FEATURES FOR MODELING
  # ===========================================================================
  log_message("[7/8] Extracting HLA features for predictive modeling...")

  results$model_features <- extract_hla_model_features(analysis_df, hla_processed)

  if (!is.null(results$model_features) && nrow(results$model_features) > 0) {
    readr::write_csv(results$model_features,
                     file.path(summary_dir, "hla_model_features.csv"))
    log_message(sprintf("  Extracted %d HLA features for %d patients",
                        ncol(results$model_features) - 1,
                        nrow(results$model_features)))
  }

  # ===========================================================================
  # 8. TCR + HLA COMBINED MODEL COMPARISON
  # ===========================================================================
  if (run_predictions) {
    log_message("[8/8] Evaluating TCR + HLA combined model vs TCR-only...")

    combined_model_results <- tryCatch({
      evaluate_tcr_hla_combined_model(
        cfg = cfg,
        unified_df = unified_df,
        hla_processed = hla_processed,
        output_dir = hla_dir,
        summary_dir = summary_dir
      )
    }, error = function(e) {
      log_warning(sprintf("  TCR+HLA model comparison failed: %s", e$message))
      list(status = "failed", reason = e$message)
    })

    results$combined_model <- combined_model_results
    if (!is.null(combined_model_results$figures)) {
      results$figures <- c(results$figures, combined_model_results$figures)
    }
    results$statistics$combined_model <- combined_model_results$statistics
  } else {
    log_message("[8/8] Skipping TCR+HLA combined model comparison (run_predictions=FALSE)")
    results$combined_model <- list(status = "skipped", reason = "run_predictions=FALSE")
  }

  # ===========================================================================
  # SAVE RESULTS
  # ===========================================================================
  save_hla_results(results, summary_dir)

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

  # Combined model summary
  if (!is.null(results$combined_model) && results$combined_model$status == "completed") {
    n_match <- results$combined_model$n_matched %||% "?"
    log_message(sprintf("  TCR-only AUC (full cohort): %.3f", results$combined_model$tcr_only_auc_full %||% NA))
    log_message(sprintf("  TCR-only AUC (matched, n=%s): %.3f", n_match, results$combined_model$tcr_only_auc))
    log_message(sprintf("  TCR+HLA AUC  (matched, n=%s): %.3f", n_match, results$combined_model$combined_auc))
    if (!is.null(results$combined_model$delong_p)) {
      sig_str <- if (!is.na(results$combined_model$delong_p) && results$combined_model$delong_p < 0.05) " *" else ""
      log_message(sprintf("  DeLong test p-value: %.4f%s", results$combined_model$delong_p, sig_str))
    }
    if (!is.null(results$combined_model$statistics$permutation_test$p_value) &&
        !is.na(results$combined_model$statistics$permutation_test$p_value)) {
      log_message(sprintf("  Permutation test p: %.4f",
                          results$combined_model$statistics$permutation_test$p_value))
    }
  }

  log_message(sprintf("  Results saved to: %s", summary_dir))
  log_message(sprintf("  Visualizations saved to: %s", hla_dir))
  log_message("═══════════════════════════════════════════════════════════════")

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

  # Check if DQ columns exist BEFORE the mutate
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

  # ===========================================================================
  # DONOR ZYGOSITY-AWARE MISMATCH METRICS
  # ===========================================================================
  # A homozygous donor (e.g., A2/A2) mismatched at 2 positions contributes
  # only 1 unique foreign antigen, whereas a heterozygous donor (A2/A3)
  # mismatched at 2 positions contributes 2 unique foreign antigens.
  # This "antigenic load" is immunologically distinct from raw mismatch count.
  # ===========================================================================

  hla_df <- hla_df %>%
    dplyr::mutate(
      # Donor zygosity count (how many loci have homozygous donor)
      donor_homozygous_count = as.integer(donor_a_homozygous) +
        as.integer(donor_b_homozygous) +
        dplyr::coalesce(as.integer(donor_dr_homozygous), 0L),

      # Per-locus: unique foreign antigens (accounts for donor zygosity)
      # If donor is homozygous (A2/A2), both mismatches are the same antigen → 1 unique
      # If donor is heterozygous (A2/A3), each mismatch is a different antigen → up to 2
      a_unique_foreign = dplyr::case_when(
        a_mismatches == 0 ~ 0L,
        a_mismatches == 1 ~ 1L,
        a_mismatches == 2 & donor_a_homozygous ~ 1L,   # Both donor alleles same → 1 antigen
        a_mismatches == 2 & !donor_a_homozygous ~ 2L,   # Different donor alleles → 2 antigens
        TRUE ~ NA_integer_
      ),
      b_unique_foreign = dplyr::case_when(
        b_mismatches == 0 ~ 0L,
        b_mismatches == 1 ~ 1L,
        b_mismatches == 2 & donor_b_homozygous ~ 1L,
        b_mismatches == 2 & !donor_b_homozygous ~ 2L,
        TRUE ~ NA_integer_
      ),
      dr_unique_foreign = dplyr::case_when(
        is.na(dr_mismatches) ~ NA_integer_,
        dr_mismatches == 0 ~ 0L,
        dr_mismatches == 1 ~ 1L,
        dr_mismatches == 2 & dplyr::coalesce(donor_dr_homozygous, FALSE) ~ 1L,
        dr_mismatches == 2 & !dplyr::coalesce(donor_dr_homozygous, FALSE) ~ 2L,
        TRUE ~ NA_integer_
      ),

      # Total antigenic load (unique foreign antigens across all loci)
      antigenic_load = a_unique_foreign + b_unique_foreign +
        dplyr::coalesce(dr_unique_foreign, 0L),

      # Mismatch complexity: ratio of unique antigens to raw mismatches
      # Higher values = more diverse foreign antigens (potentially more immunogenic)
      # Lower values = redundant mismatches from homozygous donors
      mismatch_diversity = dplyr::if_else(
        total_mismatches > 0,
        antigenic_load / total_mismatches,
        NA_real_
      ),

      # Binary: any donor-homozygous mismatch (2 raw mismatches but only 1 antigen)
      has_homozygous_donor_mismatch = as.integer(
        (a_mismatches == 2 & donor_a_homozygous) |
        (b_mismatches == 2 & donor_b_homozygous) |
        (dplyr::coalesce(dr_mismatches, 0L) == 2 &
         dplyr::coalesce(donor_dr_homozygous, FALSE))
      )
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
#' @param cfg Configuration list for colors
#' @param output_dir Output directory for figures
#' @return List with statistics and figure paths
analyze_recipient_zygosity <- function(analysis_df, hla_processed, cfg, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Focus on baseline (timepoint 0) for diversity hypothesis
  baseline_df <- analysis_df %>%
    dplyr::filter(timepoint == 0)

  if (nrow(baseline_df) < 10) {
    log_warning("  Insufficient baseline data for zygosity analysis")
    return(results)
  }

  log_message(sprintf("    Baseline samples: %d", nrow(baseline_df)))

  # Get metrics
  metrics_list <- get_hla_analysis_metrics(baseline_df)
  available_metrics <- metrics_list$preferred

  if (length(available_metrics) == 0) {
    available_metrics <- metrics_list$all
  }

  log_message(sprintf("    Available metrics for zygosity analysis: %d", length(available_metrics)))

  # Get colors from config
  dosage_cols <- get_colors("hla_dosage", cfg)

  # ===========================================================================
  # 1. Overall zygosity effect (categorical)
  # ===========================================================================

  zygosity_results <- list()

  for (metric in available_metrics[1:min(20, length(available_metrics))]) {
    tryCatch({
      # Kruskal-Wallis test
      kw_test <- kruskal.test(as.formula(paste(metric, "~ recip_zygosity")),
                               data = baseline_df)

      # Effect size (eta-squared approximation)
      n_total <- nrow(baseline_df)
      eta_sq <- (kw_test$statistic - length(unique(baseline_df$recip_zygosity)) + 1) /
                (n_total - length(unique(baseline_df$recip_zygosity)))
      eta_sq <- max(0, eta_sq)  # Ensure non-negative

      zygosity_results[[metric]] <- list(
        test = "Kruskal-Wallis",
        statistic = kw_test$statistic,
        p_value = kw_test$p.value,
        eta_squared = eta_sq
      )

    }, error = function(e) NULL)
  }

  # Store statistics
  if (length(zygosity_results) > 0) {
    results$statistics <- zygosity_results
    p_values <- sapply(zygosity_results, function(x) x$p_value)
    results$statistics$overall_p <- min(p_values, na.rm = TRUE)
    results$statistics$n_significant <- sum(p_values < 0.05, na.rm = TRUE)

    log_message(sprintf("    Zygosity effects: %d/%d metrics significant (p<0.05)",
                        results$statistics$n_significant, length(p_values)))
  }

  # ===========================================================================
  # 2. Visualization - Zygosity violin plot
  # ===========================================================================

  # Use a key metric for main visualization
  plot_metric <- if ("modularity_resid" %in% names(baseline_df)) "modularity_resid" else
    if ("modularity" %in% names(baseline_df)) "modularity" else available_metrics[1]

  tryCatch({
    if (!is.null(plot_metric) && plot_metric %in% names(baseline_df)) {
      p <- ggplot2::ggplot(baseline_df,
                            ggplot2::aes(x = recip_zygosity,
                                         y = .data[[plot_metric]],
                                         fill = recip_zygosity)) +
        ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.1, alpha = 0.5, size = 2) +
        ggplot2::scale_fill_manual(values = c(
          "Fully Heterozygous" = dosage_cols["0"],
          "Partially Homozygous" = dosage_cols["1"],
          "Fully Homozygous" = dosage_cols["2"]
        )) +
        ggplot2::labs(
          title = sprintf("Baseline %s by Recipient HLA Zygosity",
                          gsub("_", " ", tools::toTitleCase(plot_metric))),
          subtitle = sprintf("Hypothesis: Homozygous HLA → Less TCR Diversity (n=%d)",
                             nrow(baseline_df)),
          x = "Recipient HLA Zygosity",
          y = gsub("_", " ", tools::toTitleCase(plot_metric)),
          caption = "Baseline (timepoint 0) only"
        ) +
        theme_tcr() +
        ggplot2::theme(legend.position = "none")

      # Add BH-corrected pairwise comparisons
      if (requireNamespace("ggsignif", quietly = TRUE)) {
        signif_layers <- add_bh_corrected_comparisons(
          baseline_df, plot_metric, "recip_zygosity"
        )
        if (!is.null(signif_layers)) {
          for (layer in signif_layers) {
            p <- p + layer
          }
        }
      }

      path <- file.path(output_dir, "zygosity_effect.pdf")
      save_plot(path, p, width = 9, height = 7)
      results$figures$zygosity_main <- path
    }
  }, error = function(e) {
    log_warning(sprintf("    Zygosity plot failed: %s", e$message))
  })

  # ===========================================================================
  # 3. Dosage analysis: Number of homozygous loci (0, 1, 2, 3)
  # ===========================================================================

  if ("recip_homozygous_count" %in% names(baseline_df)) {
    for (metric in available_metrics[1:min(3, length(available_metrics))]) {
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
  # 4. Locus-specific zygosity effects
  # ===========================================================================

  bool_cols <- get_colors("boolean", cfg)

  for (locus in c("a", "b", "dr")) {
    zyg_col <- paste0("recip_", locus, "_homozygous")
    if (!zyg_col %in% names(baseline_df)) next

    for (metric in available_metrics[1:min(2, length(available_metrics))]) {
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
          ggplot2::scale_fill_manual(values = c("TRUE" = bool_cols["FALSE"],
                                                "FALSE" = bool_cols["TRUE"])) +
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
#' @param cfg Configuration list for colors
#' @param output_dir Output directory
#' @return List with statistics and figure paths
analyze_mismatch_effects <- function(analysis_df, hla_processed, cfg, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Get metrics
  metrics_list <- get_hla_analysis_metrics(analysis_df)
  available_metrics <- metrics_list$preferred

  if (length(available_metrics) == 0) {
    available_metrics <- metrics_list$all
  }

  log_message(sprintf("    Available metrics for mismatch analysis: %d", length(available_metrics)))

  # Get colors from config
  outcome_cols <- get_colors("outcome", cfg)
  hla_class_cols <- get_colors("hla_class", cfg)
  tissue_cols <- get_colors("tissue", cfg)

  # Use config-defined mismatch colors (colorblind-friendly)
  mismatch_cols <- get_colors("hla_mismatch", cfg)
  viridis_mismatch_cols <- c(
    "Perfect Match (0)" = unname(mismatch_cols["0"]),
    "Low (1-2)"         = unname(mismatch_cols["1-2"]),
    "Moderate (3-4)"    = unname(mismatch_cols["3-4"]),
    "High (5-6)"        = unname(mismatch_cols["5-6"])
  )

  # ===========================================================================
  # 1. Total mismatch effects (categorical and continuous) - TISSUE-SPECIFIC

  # ===========================================================================

  # Get unique tissues for stratified analysis
  tissues <- unique(analysis_df$tissue)
  log_message(sprintf("    Performing tissue-specific mismatch analysis for: %s",
                      paste(tissues, collapse = ", ")))

  for (metric in available_metrics[1:min(10, length(available_metrics))]) {
    tryCatch({
      # Overall mixed model with total mismatches (accounting for repeated measures)
      mm_formula <- as.formula(paste(metric, "~ total_mismatches + tissue + timepoint_factor + (1|sample_id)"))
      mm <- tryCatch({
        lme4::lmer(mm_formula, data = analysis_df, REML = FALSE)
      }, error = function(e) NULL)

      mm_p <- NA
      if (!is.null(mm)) {
        anova_result <- tryCatch(car::Anova(mm, type = "III"), error = function(e) NULL)
        if (!is.null(anova_result) && "total_mismatches" %in% rownames(anova_result)) {
          mm_p <- tryCatch(anova_result["total_mismatches", "Pr(>Chisq)"], error = function(e) NA)
        }
      }

      # Overall correlation
      cor_test <- cor.test(analysis_df$total_mismatches, analysis_df[[metric]],
                            method = "spearman", use = "complete.obs")

      results$statistics[[paste0("total_mm_", metric)]] <- list(
        test = "Mixed model (LME4)",
        p_value = mm_p,
        spearman_rho = cor_test$estimate,
        spearman_p = cor_test$p.value
      )

      # TISSUE-SPECIFIC trend tests
      tissue_trends <- list()
      for (tis in tissues) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tis)
        if (nrow(tissue_df) >= 10) {
          tis_cor <- tryCatch({
            cor.test(tissue_df$total_mismatches, tissue_df[[metric]],
                     method = "spearman", use = "complete.obs")
          }, error = function(e) NULL)

          # Jonckheere-Terpstra trend test for ordered categories
          jt_p <- tryCatch({
            if (requireNamespace("DescTools", quietly = TRUE)) {
              jt_test <- DescTools::JonckheereTerpstraTest(
                tissue_df[[metric]],
                as.numeric(tissue_df$mismatch_category),
                alternative = "two.sided"
              )
              jt_test$p.value
            } else {
              NA
            }
          }, error = function(e) NA)

          tissue_trends[[tis]] <- list(
            tissue = tis,
            spearman_rho = tis_cor$estimate,
            spearman_p = tis_cor$p.value,
            jt_trend_p = jt_p,
            n = nrow(tissue_df)
          )
        }
      }
      results$statistics[[paste0("total_mm_", metric, "_tissue_trends")]] <- tissue_trends

      # Create SEPARATE plots for each tissue (no faceting)
      for (tis in tissues) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tis)
        if (nrow(tissue_df) < 10) next

        # Get tissue-specific statistics
        tis_trend <- tissue_trends[[tis]]
        tis_subtitle <- if (!is.null(tis_trend)) {

          sprintf("Spearman ρ = %.3f (p = %.4f), n = %d",
                  tis_trend$spearman_rho, tis_trend$spearman_p, tis_trend$n)
        } else {
          sprintf("n = %d", nrow(tissue_df))
        }

        # Categorical mismatch plot with viridis colors and pairwise comparisons
        p <- ggplot2::ggplot(tissue_df,
                              ggplot2::aes(x = mismatch_category,
                                           y = .data[[metric]],
                                           fill = mismatch_category)) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
          ggplot2::scale_fill_manual(values = viridis_mismatch_cols) +
          ggplot2::labs(
            title = sprintf("%s by Total HLA Mismatch (%s)",
                            gsub("_", " ", tools::toTitleCase(metric)), tis),
            subtitle = tis_subtitle,
            x = "Total Donor-Recipient Mismatches",
            y = gsub("_", " ", tools::toTitleCase(metric))
          ) +
          theme_tcr() +
          ggplot2::theme(legend.position = "none",
                         axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

        # Add pairwise statistical comparisons with BH correction
        if (requireNamespace("ggsignif", quietly = TRUE)) {
          signif_layers <- add_bh_corrected_comparisons(
            tissue_df, metric, "mismatch_category",
            comparisons = list(
              c("Perfect Match (0)", "Low (1-2)"),
              c("Low (1-2)", "Moderate (3-4)"),
              c("Moderate (3-4)", "High (5-6)"),
              c("Perfect Match (0)", "High (5-6)")
            )
          )
          if (!is.null(signif_layers)) {
            for (layer in signif_layers) {
              p <- p + layer
            }
          }
        }

        path <- file.path(output_dir, sprintf("mismatch_total_%s_%s.pdf", metric, tis))
        save_plot(path, p, width = 10, height = 8)
        results$figures[[paste0("total_", metric, "_", tis)]] <- path

        # Continuous scatter plot for this tissue
        p_scatter <- ggplot2::ggplot(tissue_df,
                                      ggplot2::aes(x = total_mismatches,
                                                   y = .data[[metric]])) +
          ggplot2::geom_jitter(ggplot2::aes(color = status_3mo),
                               width = 0.2, alpha = 0.5, size = 2) +
          ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black") +
          ggplot2::scale_color_manual(values = outcome_cols) +
          ggplot2::labs(
            title = sprintf("%s vs Total HLA Mismatch (%s)",
                            gsub("_", " ", tools::toTitleCase(metric)), tis),
            subtitle = tis_subtitle,
            x = "Total HLA Mismatches (0-6)",
            y = gsub("_", " ", tools::toTitleCase(metric)),
            color = "Outcome"
          ) +
          theme_tcr()

        path <- file.path(output_dir, sprintf("mismatch_scatter_%s_%s.pdf", metric, tis))
        save_plot(path, p_scatter, width = 9, height = 6)
        results$figures[[paste0("scatter_", metric, "_", tis)]] <- path
      }

    }, error = function(e) {
      log_warning(sprintf("    Total mismatch analysis for %s failed: %s", metric, e$message))
    })
  }

  # ===========================================================================
  # 2. Temporal dynamics by mismatch level - TISSUE-SPECIFIC
  # ===========================================================================

  for (metric in available_metrics[1:min(3, length(available_metrics))]) {
    tryCatch({
      # Tissue-specific Time x Mismatch interactions
      tissue_int_results <- list()

      for (tis in tissues) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tis)
        if (nrow(tissue_df) >= 20) {
          tis_int_p <- tryCatch({
            int_model <- lme4::lmer(
              as.formula(paste(metric, "~ timepoint * mismatch_category + (1|sample_id)")),
              data = tissue_df, REML = FALSE
            )
            anova_int <- car::Anova(int_model, type = "III")
            if ("timepoint:mismatch_category" %in% rownames(anova_int)) {
              anova_int["timepoint:mismatch_category", "Pr(>Chisq)"]
            } else NA
          }, error = function(e) NA)

          tissue_int_results[[tis]] <- tis_int_p
        }
      }

      # Overall interaction model
      int_formula <- as.formula(paste(metric, "~ timepoint * mismatch_category + tissue + (1|sample_id)"))
      int_model <- tryCatch({
        lme4::lmer(int_formula, data = analysis_df, REML = FALSE)
      }, error = function(e) NULL)

      int_p <- NA
      if (!is.null(int_model)) {
        anova_int <- tryCatch(car::Anova(int_model, type = "III"), error = function(e) NULL)
        if (!is.null(anova_int) && "timepoint:mismatch_category" %in% rownames(anova_int)) {
          int_p <- tryCatch(anova_int["timepoint:mismatch_category", "Pr(>Chisq)"],
                            error = function(e) NA)
        }
      }

      results$statistics[[paste0("temporal_interaction_", metric)]] <- list(
        overall_p = int_p,
        tissue_specific = tissue_int_results
      )

      # Create SEPARATE temporal plots for each tissue (no faceting)
      for (tis in tissues) {
        tissue_df <- analysis_df %>% dplyr::filter(tissue == tis)
        if (nrow(tissue_df) < 15) next

        # Get tissue-specific interaction p-value
        tis_int_p <- tissue_int_results[[tis]]
        tis_subtitle <- if (!is.null(tis_int_p) && !is.na(tis_int_p)) {
          sprintf("Time × Mismatch interaction p = %.4f (n = %d)", tis_int_p, nrow(tissue_df))
        } else {
          sprintf("n = %d", nrow(tissue_df))
        }

        p <- ggplot2::ggplot(tissue_df,
                              ggplot2::aes(x = timepoint, y = .data[[metric]],
                                           color = mismatch_category,
                                           group = sample_id)) +
          ggplot2::geom_line(alpha = 0.2) +
          ggplot2::stat_summary(ggplot2::aes(group = mismatch_category),
                                fun = mean, geom = "line", linewidth = 2) +
          ggplot2::stat_summary(ggplot2::aes(group = mismatch_category,
                                             fill = mismatch_category),
                                fun.data = ggplot2::mean_se, geom = "ribbon",
                                alpha = 0.2, color = NA) +
          ggplot2::scale_color_manual(values = viridis_mismatch_cols) +
          ggplot2::scale_fill_manual(values = viridis_mismatch_cols) +
          ggplot2::labs(
            title = sprintf("%s Trajectories by HLA Mismatch Level (%s)",
                            gsub("_", " ", tools::toTitleCase(metric)), tis),
            subtitle = tis_subtitle,
            x = "Months Post-Transplant",
            y = gsub("_", " ", tools::toTitleCase(metric)),
            color = "Mismatch"
          ) +
          theme_tcr()

        path <- file.path(output_dir, sprintf("mismatch_temporal_%s_%s.pdf", metric, tis))
        save_plot(path, p, width = 10, height = 6)
        results$figures[[paste0("temporal_", metric, "_", tis)]] <- path
      }

    }, error = function(e) NULL)
  }

  # ===========================================================================
  # 3. Mismatch x Outcome interaction - SEPARATE plots per tissue (for ALL metrics)
  # ===========================================================================

  # Generate interaction plots for multiple key metrics
  interaction_metrics <- available_metrics[1:min(5, length(available_metrics))]

  for (metric in interaction_metrics) {
    for (tis in tissues) {
      tryCatch({
        # Does mismatch level modify outcome associations?
        int_df <- analysis_df %>%
          dplyr::filter(!is.na(status_3mo), tissue == tis) %>%
          dplyr::group_by(mismatch_category, status_3mo) %>%
          dplyr::summarise(
            mean_val = mean(.data[[metric]], na.rm = TRUE),
            se_val = sd(.data[[metric]], na.rm = TRUE) / sqrt(dplyr::n()),
            n = dplyr::n(),
            .groups = "drop"
          )

        if (nrow(int_df) > 4) {
          metric_label <- gsub("_", " ", tools::toTitleCase(metric))
          total_n <- sum(int_df$n)

          p <- ggplot2::ggplot(int_df,
                                ggplot2::aes(x = mismatch_category, y = mean_val,
                                             color = status_3mo, group = status_3mo)) +
            ggplot2::geom_point(size = 4) +
            ggplot2::geom_line(linewidth = 1.5) +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_val - se_val,
                                                ymax = mean_val + se_val),
                                   width = 0.2) +
            ggplot2::scale_color_manual(values = outcome_cols) +
            ggplot2::labs(
              title = sprintf("HLA Mismatch × Clinical Outcome: %s (%s)", metric_label, tis),
              subtitle = sprintf("Does mismatch level modify the outcome relationship? (n = %d)", total_n),
              x = "Total HLA Mismatches",
              y = sprintf("Mean %s (± SE)", metric_label),
              color = "Outcome"
            ) +
            theme_tcr() +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

          path <- file.path(output_dir, sprintf("mismatch_outcome_interaction_%s_%s.pdf", metric, tis))
          save_plot(path, p, width = 10, height = 7)
          results$figures[[paste0("outcome_interaction_", metric, "_", tis)]] <- path
        }

      }, error = function(e) NULL)
    }
  }

  # ===========================================================================
  # 4. CLASS I vs CLASS II COMPARISON
  # ===========================================================================

  log_message("  Comparing Class I vs Class II mismatch effects...")

  if ("class_I_mismatches" %in% names(analysis_df) && "class_II_mismatches" %in% names(analysis_df)) {
    for (metric in available_metrics[1:min(3, length(available_metrics))]) {
      tryCatch({
        # Model with both Class I and Class II
        class_formula <- as.formula(paste(
          metric, "~ class_I_mismatches + class_II_mismatches + tissue + timepoint_factor + (1|sample_id)"
        ))

        class_model <- tryCatch({
          lme4::lmer(class_formula, data = analysis_df, REML = FALSE)
        }, error = function(e) NULL)

        if (!is.null(class_model)) {
          # Extract coefficients
          model_summary <- summary(class_model)
          coef_table <- as.data.frame(model_summary$coefficients)

          class_I_effect <- coef_table["class_I_mismatches", "Estimate"]
          class_II_effect <- coef_table["class_II_mismatches", "Estimate"]

          results$statistics[[paste0("class_comparison_", metric)]] <- list(
            test = "Mixed model: Class I vs Class II",
            class_I_effect = class_I_effect,
            class_II_effect = class_II_effect,
            ratio = abs(class_II_effect / class_I_effect)
          )

          log_message(sprintf("      %s: Class I effect=%.4f, Class II effect=%.4f",
                              metric, class_I_effect, class_II_effect))
        }

        # Correlation comparison
        cor_I <- cor.test(analysis_df$class_I_mismatches, analysis_df[[metric]],
                          method = "spearman", use = "complete.obs")
        cor_II <- cor.test(analysis_df$class_II_mismatches, analysis_df[[metric]],
                           method = "spearman", use = "complete.obs")

        # Create SEPARATE comparison plots for each tissue (no faceting)
        for (tis in tissues) {
          tissue_df <- analysis_df %>% dplyr::filter(tissue == tis)
          if (nrow(tissue_df) < 10) next

          # Tissue-specific correlations
          tis_cor_I <- tryCatch({
            cor.test(tissue_df$class_I_mismatches, tissue_df[[metric]],
                     method = "spearman", use = "complete.obs")
          }, error = function(e) list(estimate = NA, p.value = NA))

          tis_cor_II <- tryCatch({
            cor.test(tissue_df$class_II_mismatches, tissue_df[[metric]],
                     method = "spearman", use = "complete.obs")
          }, error = function(e) list(estimate = NA, p.value = NA))

          class_long <- tissue_df %>%
            dplyr::select(sample_id, status_3mo,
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
            ggplot2::scale_color_manual(values = outcome_cols) +
            ggplot2::facet_wrap(~class, scales = "free_x") +
            ggplot2::labs(
              title = sprintf("Class I vs Class II HLA Mismatch Effects on %s (%s)",
                              gsub("_", " ", tools::toTitleCase(metric)), tis),
              subtitle = sprintf("Class I ρ=%.3f (p=%.3f) | Class II ρ=%.3f (p=%.3f), n=%d",
                                 tis_cor_I$estimate, tis_cor_I$p.value,
                                 tis_cor_II$estimate, tis_cor_II$p.value, nrow(tissue_df)),
              x = "Number of Mismatches",
              y = gsub("_", " ", tools::toTitleCase(metric)),
              color = "Outcome"
            ) +
            theme_tcr()

          path <- file.path(output_dir, sprintf("class_I_vs_II_%s_%s.pdf", metric, tis))
          save_plot(path, p_class, width = 12, height = 6)
          results$figures[[paste0("class_comparison_", metric, "_", tis)]] <- path
        }

      }, error = function(e) {
        log_warning(sprintf("    Class comparison for %s failed: %s", metric, e$message))
      })
    }

    # Summary effect size comparison plot
    tryCatch({
      effect_data <- purrr::map_dfr(names(results$statistics), function(stat_name) {
        if (!grepl("^class_comparison_", stat_name)) return(NULL)
        stat <- results$statistics[[stat_name]]
        if (is.null(stat$class_I_effect)) return(NULL)
        metric_name <- gsub("class_comparison_", "", stat_name)

        tibble::tibble(
          metric = metric_name,
          class = c("Class I (A+B)", "Class II (DR+DQ)"),
          effect = c(stat$class_I_effect, stat$class_II_effect)
        )
      })

      if (!is.null(effect_data) && nrow(effect_data) > 0) {
        p_effect_summary <- ggplot2::ggplot(effect_data,
                                             ggplot2::aes(x = metric, y = effect,
                                                         fill = class)) +
          ggplot2::geom_col(position = "dodge", alpha = 0.8) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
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
  if (!is.null(results$statistics$total_mm_modularity_resid)) {
    results$statistics$total_mismatch_p <- results$statistics$total_mm_modularity_resid$p_value
  } else if (length(results$statistics) > 0) {
    first_stat <- names(results$statistics)[grepl("^total_mm_", names(results$statistics))][1]
    if (!is.null(first_stat)) {
      results$statistics$total_mismatch_p <- results$statistics[[first_stat]]$p_value
    }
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
#' @param cfg Configuration list for colors
#' @param output_dir Output directory
#' @return List with statistics and figure paths
analyze_locus_specific_effects <- function(analysis_df, hla_processed, cfg, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Get metrics
  metrics_list <- get_hla_analysis_metrics(analysis_df)
  available_metrics <- metrics_list$preferred[1:min(10, length(metrics_list$preferred))]

  if (length(available_metrics) == 0) {
    available_metrics <- metrics_list$all[1:min(10, length(metrics_list$all))]
  }

  # Get colors from config
  locus_cols <- get_colors("hla_locus", cfg)
  dosage_cols <- get_colors("hla_dosage", cfg)
  viridis_dosage_cols <- c(
    "0" = unname(dosage_cols["0"]),
    "1" = unname(dosage_cols["1"]),
    "2" = unname(dosage_cols["2"])
  )

  loci <- c("a", "b", "dr")
  tissues <- unique(analysis_df$tissue)

  log_message(sprintf("    Available metrics for locus analysis: %d", length(available_metrics)))

  # ===========================================================================
  # 1. Compare locus effects on same metric with tissue-specific tests
  # ===========================================================================

  for (metric in available_metrics[1:min(5, length(available_metrics))]) {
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

      # Overall Locus x Mismatch interaction
      locus_p <- tryCatch({
        lm_model <- lm(as.formula(paste(metric, "~ locus * n_mismatches")), data = locus_long)
        anova(lm_model)["locus:n_mismatches", "Pr(>F)"]
      }, error = function(e) NA)

      # Tissue-specific locus tests
      tissue_locus_results <- list()
      for (tis in tissues) {
        tissue_df <- locus_long %>% dplyr::filter(tissue == tis)
        if (nrow(tissue_df) >= 20) {
          tis_locus_p <- tryCatch({
            lm_model <- lm(as.formula(paste(metric, "~ locus * n_mismatches")), data = tissue_df)
            anova(lm_model)["locus:n_mismatches", "Pr(>F)"]
          }, error = function(e) NA)
          tissue_locus_results[[tis]] <- tis_locus_p
        }
      }

      results$statistics[[paste0("locus_interaction_", metric)]] <- list(
        test = "ANOVA (Locus x Mismatch interaction)",
        p_value = locus_p,
        tissue_specific = tissue_locus_results
      )

      # Create SEPARATE locus-specific plots for each tissue (no faceting by tissue)
      for (tis in tissues) {
        tissue_locus_df <- locus_long %>% dplyr::filter(tissue == tis)
        if (nrow(tissue_locus_df) < 20) next

        # Get tissue-specific p-value
        tis_locus_p <- tissue_locus_results[[tis]]
        tis_subtitle <- if (!is.null(tis_locus_p) && !is.na(tis_locus_p)) {
          sprintf("Locus × Mismatch interaction p = %.4f (n = %d)", tis_locus_p, nrow(tissue_locus_df))
        } else {
          sprintf("n = %d", nrow(tissue_locus_df))
        }

        # Collect all raw p-values across loci for joint BH correction
        all_raw_p <- c()
        all_comp_info <- list()
        for (loc in unique(tissue_locus_df$locus)) {
          loc_df <- tissue_locus_df %>% dplyr::filter(locus == loc)
          for (comp in list(c("0", "1"), c("1", "2"), c("0", "2"))) {
            x_vals <- loc_df[[metric]][loc_df$n_mismatches == comp[1]]
            y_vals <- loc_df[[metric]][loc_df$n_mismatches == comp[2]]
            x_vals <- x_vals[!is.na(x_vals)]
            y_vals <- y_vals[!is.na(y_vals)]
            raw_p <- if (length(x_vals) >= 2 && length(y_vals) >= 2) {
              tryCatch(wilcox.test(x_vals, y_vals)$p.value, error = function(e) NA)
            } else NA
            all_raw_p <- c(all_raw_p, raw_p)
            all_comp_info[[length(all_comp_info) + 1]] <- list(locus = loc, comp = comp)
          }
        }
        # BH correction across ALL locus-comparison pairs
        adj_p_all <- p.adjust(all_raw_p, method = "BH")

        # Create SEPARATE plot per locus (enables clean pairwise annotations)
        for (loc in sort(unique(tissue_locus_df$locus))) {
          loc_df <- tissue_locus_df %>% dplyr::filter(locus == loc)
          if (nrow(loc_df) < 10) next

          p <- ggplot2::ggplot(loc_df,
                                ggplot2::aes(x = n_mismatches,
                                             y = .data[[metric]],
                                             fill = n_mismatches)) +
            ggplot2::geom_violin(alpha = 0.6) +
            ggplot2::geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1.5) +
            ggplot2::scale_fill_manual(values = viridis_dosage_cols, name = "Mismatches") +
            ggplot2::labs(
              title = sprintf("HLA-%s Mismatch Effects on %s (%s)",
                              loc, gsub("_", " ", tools::toTitleCase(metric)), tis),
              subtitle = tis_subtitle,
              x = sprintf("HLA-%s Mismatches (0, 1, or 2)", loc),
              y = gsub("_", " ", tools::toTitleCase(metric))
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none")

          # Add BH-corrected pairwise comparisons for this locus
          if (requireNamespace("ggsignif", quietly = TRUE)) {
            loc_comps <- list(c("0", "1"), c("1", "2"), c("0", "2"))
            # Get the adjusted p-values for this locus
            loc_adj_p <- vapply(loc_comps, function(comp) {
              idx <- which(sapply(all_comp_info, function(x) x$locus == loc && identical(x$comp, comp)))
              if (length(idx) == 1) adj_p_all[idx] else NA_real_
            }, numeric(1))

            signif_layers <- tryCatch({
              y_range <- range(loc_df[[metric]], na.rm = TRUE)
              y_span <- diff(y_range)
              layers <- list()
              for (ci in seq_along(loc_comps)) {
                adj_p_val <- loc_adj_p[ci]
                if (is.na(adj_p_val)) next
                y_pos <- y_range[2] + y_span * (0.05 + (ci - 1) * 0.10)
                p_label <- if (adj_p_val < 0.001) sprintf("p=%.1e***", adj_p_val)
                           else if (adj_p_val < 0.01) sprintf("p=%.3f**", adj_p_val)
                           else if (adj_p_val < 0.05) sprintf("p=%.3f*", adj_p_val)
                           else if (adj_p_val < 0.1) sprintf("p=%.3f.", adj_p_val)
                           else sprintf("p=%.2f", adj_p_val)
                layers[[ci]] <- ggsignif::geom_signif(
                  comparisons = list(loc_comps[[ci]]),
                  annotations = p_label,
                  y_position = y_pos,
                  textsize = 3.2, tip_length = 0.02, vjust = 0.2
                )
              }
              layers
            }, error = function(e) NULL)

            if (!is.null(signif_layers)) {
              for (layer in signif_layers) {
                p <- p + layer
              }
            }
          }

          path <- file.path(output_dir, sprintf("locus_%s_%s_%s.pdf", loc, metric, tis))
          save_plot(path, p, width = 8, height = 7)
          results$figures[[paste0("locus_", loc, "_", metric, "_", tis)]] <- path
        }
      }

    }, error = function(e) {
      log_warning(sprintf("    Locus-specific analysis for %s failed: %s", metric, e$message))
    })
  }

  # ===========================================================================
  # 2. Dosage effect per locus (0 vs 1 vs 2 mismatches) with pairwise comparisons
  # ===========================================================================

  for (locus in loci) {
    mm_col <- paste0(locus, "_mismatches")
    if (!mm_col %in% names(analysis_df)) next

    for (metric in available_metrics[1:min(2, length(available_metrics))]) {
      tryCatch({
        valid_df <- analysis_df %>% dplyr::filter(!is.na(.data[[mm_col]]))

        # Overall Kruskal-Wallis test
        kw_test <- kruskal.test(as.formula(paste(metric, "~", mm_col)), data = valid_df)

        # Spearman correlation (trend test)
        cor_test <- cor.test(valid_df[[mm_col]], valid_df[[metric]], method = "spearman")

        # Tissue-specific trend tests
        tissue_trends <- list()
        for (tis in tissues) {
          tissue_df <- valid_df %>% dplyr::filter(tissue == tis)
          if (nrow(tissue_df) >= 10) {
            tis_cor <- tryCatch({
              cor.test(tissue_df[[mm_col]], tissue_df[[metric]], method = "spearman")
            }, error = function(e) NULL)

            tissue_trends[[tis]] <- list(
              spearman_rho = tis_cor$estimate,
              spearman_p = tis_cor$p.value,
              n = nrow(tissue_df)
            )
          }
        }

        # Pairwise Wilcoxon tests with BH correction
        pairwise_results <- list()
        for (comp in list(c(0, 1), c(1, 2), c(0, 2))) {
          comp_df <- valid_df %>% dplyr::filter(.data[[mm_col]] %in% comp)
          if (length(unique(comp_df[[mm_col]])) == 2) {
            wilcox_p <- tryCatch({
              wilcox.test(as.formula(paste(metric, "~", mm_col)), data = comp_df)$p.value
            }, error = function(e) NA)
            pairwise_results[[paste(comp, collapse = " vs ")]] <- wilcox_p
          }
        }

        # BH correction for pairwise tests
        if (length(pairwise_results) > 0) {
          p_values <- unlist(pairwise_results)
          p_adj <- p.adjust(p_values, method = "BH")
          pairwise_results$p_adjusted <- as.list(p_adj)
        }

        results$statistics[[paste0(locus, "_dosage_", metric)]] <- list(
          kruskal_p = kw_test$p.value,
          spearman_rho = cor_test$estimate,
          spearman_p = cor_test$p.value,
          tissue_trends = tissue_trends,
          pairwise_comparisons = pairwise_results
        )

        # Create SEPARATE dosage plots for each tissue (no faceting)
        for (tis in tissues) {
          tissue_df <- valid_df %>% dplyr::filter(tissue == tis)
          if (nrow(tissue_df) < 10) next

          # Get tissue-specific statistics
          tis_trend <- tissue_trends[[tis]]
          tis_subtitle <- if (!is.null(tis_trend)) {
            sprintf("Spearman ρ = %.3f (p = %.4f), n = %d",
                    tis_trend$spearman_rho, tis_trend$spearman_p, tis_trend$n)
          } else {
            sprintf("n = %d", nrow(tissue_df))
          }

          p <- ggplot2::ggplot(tissue_df,
                                ggplot2::aes(x = factor(.data[[mm_col]]),
                                             y = .data[[metric]],
                                             fill = factor(.data[[mm_col]]))) +
            ggplot2::geom_violin(alpha = 0.7) +
            ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
            ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1.5) +
            ggplot2::scale_fill_manual(values = viridis_dosage_cols, name = "Mismatches") +
            ggplot2::labs(
              title = sprintf("HLA-%s Mismatch Dosage Effect on %s (%s)",
                              toupper(locus), gsub("_", " ", tools::toTitleCase(metric)), tis),
              subtitle = tis_subtitle,
              x = sprintf("HLA-%s Mismatches (Dosage: 0, 1, or 2)", toupper(locus)),
              y = gsub("_", " ", tools::toTitleCase(metric)),
              caption = "Each additional mismatch represents a 'dose' of antigenic difference"
            ) +
            theme_tcr() +
            ggplot2::theme(legend.position = "none")

          # Add pairwise comparisons with BH correction
          if (requireNamespace("ggsignif", quietly = TRUE)) {
            signif_layers <- add_bh_corrected_comparisons(
              tissue_df, metric, mm_col,
              comparisons = list(c("0", "1"), c("1", "2"), c("0", "2"))
            )
            if (!is.null(signif_layers)) {
              for (layer in signif_layers) {
                p <- p + layer
              }
            }
          }

          path <- file.path(output_dir, sprintf("locus_%s_dosage_%s_%s.pdf", locus, metric, tis))
          save_plot(path, p, width = 10, height = 8)
          results$figures[[paste0(locus, "_dosage_", metric, "_", tis)]] <- path
        }

      }, error = function(e) NULL)
    }
  }

  # ===========================================================================
  # 3. Heatmap: Locus combinations (for ALL key metrics)
  # ===========================================================================

  # Get gradient colors from config
  gradient_cols <- tryCatch({
    cfg$visualization$gradients$sequential
  }, error = function(e) {
    list(low = "#440154", mid = "#21908C", high = "#FDE725")  # viridis fallback
  })

  # Generate SEPARATE heatmaps for each tissue and metric
  heatmap_metrics <- available_metrics[1:min(5, length(available_metrics))]

  for (metric in heatmap_metrics) {
    for (tis in tissues) {
      tryCatch({
        # Create summary by A x B mismatch combination for this tissue
        combo_summary <- analysis_df %>%
          dplyr::filter(tissue == tis) %>%
          dplyr::group_by(a_mismatches, b_mismatches) %>%
          dplyr::summarise(
            mean_val = mean(.data[[metric]], na.rm = TRUE),
            n = dplyr::n(),
            .groups = "drop"
          ) %>%
          dplyr::filter(n >= 2)  # Minimum sample size (lower threshold for tissue-specific)

        if (nrow(combo_summary) >= 4) {
          metric_label <- gsub("_", " ", tools::toTitleCase(metric))
          total_n <- sum(combo_summary$n)

          p <- ggplot2::ggplot(combo_summary,
                                ggplot2::aes(x = factor(a_mismatches),
                                             y = factor(b_mismatches),
                                             fill = mean_val)) +
            ggplot2::geom_tile(color = "white", linewidth = 0.5) +
            ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f\n(n=%d)", mean_val, n)),
                               size = 4) +
            viridis::scale_fill_viridis(
              option = "D",
              name = metric_label
            ) +
            ggplot2::labs(
              title = sprintf("%s by HLA-A × HLA-B Mismatch (%s)", metric_label, tis),
              subtitle = sprintf("Identifying high-risk mismatch patterns (n = %d)", total_n),
              x = "HLA-A Mismatches",
              y = "HLA-B Mismatches",
              fill = sprintf("Mean\n%s", metric_label)
            ) +
            theme_tcr() +
            ggplot2::coord_equal()

          path <- file.path(output_dir, sprintf("locus_combination_heatmap_%s_%s.pdf", metric, tis))
          save_plot(path, p, width = 9, height = 8)
          results$figures[[paste0("combination_heatmap_", metric, "_", tis)]] <- path
        }

      }, error = function(e) NULL)
    }
  }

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
#' @param cfg Configuration list for colors
#' @param output_dir Output directory
#' @return List with statistics and figure paths
analyze_specific_mismatches <- function(analysis_df, hla_processed, cfg, output_dir) {

  results <- list(figures = list(), statistics = list())

  # Get colors
  dosage_cols <- get_colors("hla_dosage", cfg)
  bool_cols <- get_colors("boolean", cfg)
  model_cols <- get_colors("model", cfg)

  # ===========================================================================
  # 1. Identify most common mismatched alleles
  # ===========================================================================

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
        ggplot2::geom_col(fill = dosage_cols["2"], alpha = 0.8) +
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

  common_alleles <- c("A2", "A1", "A3", "B7", "B8", "B44")  # Common alleles to test

  for (allele in common_alleles) {
    tryCatch({
      # Create binary variable: is this allele mismatched?
      analysis_df_temp <- analysis_df %>%
        dplyr::mutate(
          has_mismatch = grepl(allele, mismatch_signature, fixed = TRUE)
        )

      # Need sufficient samples in both groups
      n_with <- sum(analysis_df_temp$has_mismatch, na.rm = TRUE)
      n_without <- sum(!analysis_df_temp$has_mismatch, na.rm = TRUE)

      if (n_with < 10 || n_without < 10) next

      # Test modularity difference
      wt <- wilcox.test(modularity ~ has_mismatch, data = analysis_df_temp)
      d <- cohens_d(
        analysis_df_temp$modularity[analysis_df_temp$has_mismatch],
        analysis_df_temp$modularity[!analysis_df_temp$has_mismatch]
      )

      results$statistics[[paste0("allele_", allele)]] <- list(
        n_with_mismatch = n_with,
        n_without_mismatch = n_without,
        wilcox_p = wt$p.value,
        cohens_d = d
      )

      # Only plot if marginally significant or large effect
      if (wt$p.value < 0.2 || abs(d) > 0.3) {
        p <- ggplot2::ggplot(analysis_df_temp,
                              ggplot2::aes(x = factor(has_mismatch,
                                                       labels = c("Not Mismatched", "Mismatched")),
                                           y = modularity,
                                           fill = has_mismatch)) +
          ggplot2::geom_violin(alpha = 0.7) +
          ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.3, size = 1.5) +
          ggplot2::scale_fill_manual(values = c("TRUE" = bool_cols["FALSE"],
                                                "FALSE" = bool_cols["TRUE"])) +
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
      dplyr::filter(!is.na(status_3mo)) %>%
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

      gradient_cols <- cfg$visualization$gradients$sequential

      p <- ggplot2::ggplot(top_signatures,
                            ggplot2::aes(x = reorder(mismatch_signature, reject_rate),
                                         y = reject_rate)) +
        ggplot2::geom_col(ggplot2::aes(fill = mean_mod), alpha = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("n=%d", n_patients)),
                           hjust = -0.1, size = 3) +
        ggplot2::coord_flip() +
        viridis::scale_fill_viridis(
          option = "D",
          name = "Mean Modularity"
        ) +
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

  tryCatch({
    # Calculate HVG direction mismatches
    hla_hvg <- hla_processed %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        # Recipient alleles NOT in donor (HVG direction)
        recip_a1_mismatch_hvg = !(recipa1 %in% c(donora1, donora2)),
        recip_a2_mismatch_hvg = !(recipa2 %in% c(donora1, donora2)),
        a_mismatches_hvg = as.integer(recip_a1_mismatch_hvg) + as.integer(recip_a2_mismatch_hvg),

        recip_b1_mismatch_hvg = !(recipb1 %in% c(donorb1, donorb2)),
        recip_b2_mismatch_hvg = !(recipb2 %in% c(donorb1, donorb2)),
        b_mismatches_hvg = as.integer(recip_b1_mismatch_hvg) + as.integer(recip_b2_mismatch_hvg),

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
        ggplot2::geom_smooth(method = "lm", se = TRUE, color = model_cols["Network-Only"]) +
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
# ADVANCED ANALYSIS
# ==============================================================================

#' Run advanced HLA analysis components
#'
#' Includes allele-specific effects, longitudinal analysis with mixed models,
#' and feature extraction for modeling.
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @param cfg Configuration list
#' @param viz_dir Visualization output directory
#' @param summary_dir Summary output directory
#' @return List with advanced analysis results
run_advanced_hla_analysis <- function(analysis_df, hla_processed, cfg, viz_dir, summary_dir) {

  results <- list(figures = list(), statistics = list())

  # ===========================================================================
  # 1. Allele-specific analysis at baseline
  # ===========================================================================

  log_message("    Analyzing allele-specific effects...")

  tryCatch({
    baseline_df <- analysis_df %>%
      dplyr::filter(timepoint == 0)

    if (nrow(baseline_df) >= 10) {
      metrics_list <- get_hla_analysis_metrics(baseline_df)
      key_metrics <- metrics_list$preferred[1:min(5, length(metrics_list$preferred))]

      allele_results <- list()

      # Test each locus for allele-specific effects
      for (locus in c("a", "b")) {
        allele_col <- paste0("recip", locus, "1")
        if (!allele_col %in% names(baseline_df)) next

        # Get allele frequencies
        allele_counts <- table(c(baseline_df[[paste0("recip", locus, "1")]],
                                  baseline_df[[paste0("recip", locus, "2")]]))
        common_alleles <- names(allele_counts[allele_counts >= 5])

        if (length(common_alleles) < 2) next

        for (metric in key_metrics) {
          for (allele in common_alleles) {
            tryCatch({
              has_allele <- baseline_df[[paste0("recip", locus, "1")]] == allele |
                baseline_df[[paste0("recip", locus, "2")]] == allele

              if (sum(has_allele) >= 5 && sum(!has_allele) >= 5) {
                test_result <- wilcox.test(
                  baseline_df[[metric]][has_allele],
                  baseline_df[[metric]][!has_allele]
                )

                allele_results[[paste0(toupper(locus), "_", allele, "_", metric)]] <- list(
                  locus = toupper(locus),
                  allele = allele,
                  metric = metric,
                  p_value = test_result$p.value,
                  n_with = sum(has_allele),
                  n_without = sum(!has_allele)
                )
              }
            }, error = function(e) NULL)
          }
        }
      }

      results$statistics$allele_specific <- allele_results
    }
  }, error = function(e) {
    log_warning(sprintf("    Allele-specific analysis failed: %s", e$message))
  })

  # ===========================================================================
  # 2. Longitudinal analysis with mixed models
  # ===========================================================================

  log_message("    Running longitudinal mismatch analysis...")

  tryCatch({
    longitudinal_tissue <- cfg$hla$longitudinal_tissue %||% "PBMC"
    timepoints <- cfg$hla$longitudinal_timepoints %||% c(3, 6, 12)

    pbmc_df <- analysis_df %>%
      dplyr::filter(tissue == longitudinal_tissue, timepoint %in% timepoints)

    if (nrow(pbmc_df) >= 20) {
      metrics_list <- get_hla_analysis_metrics(pbmc_df)
      available_metrics <- metrics_list$preferred[1:min(10, length(metrics_list$preferred))]

      longitudinal_results <- list()

      # Test mismatch × time interaction
      for (metric in available_metrics) {
        tryCatch({
          formula_str <- paste0(metric, " ~ total_mismatches * timepoint + log_n_nodes + (1|sample_id)")
          model <- lme4::lmer(as.formula(formula_str), data = pbmc_df, REML = FALSE)

          anova_result <- tryCatch(car::Anova(model, type = 3), error = function(e) NULL)
          interaction_term <- "total_mismatches:timepoint"

          if (!is.null(anova_result) && interaction_term %in% rownames(anova_result)) {
            longitudinal_results[[paste0("interaction_", metric)]] <- list(
              metric = metric,
              p_interaction = anova_result[interaction_term, "Pr(>Chisq)"]
            )
          }
        }, error = function(e) NULL)
      }

      results$statistics$longitudinal <- longitudinal_results

      # Timepoint-specific effects
      timepoint_effects <- list()
      for (tp in timepoints) {
        tp_df <- pbmc_df %>% dplyr::filter(timepoint == tp)

        for (metric in available_metrics[1:min(3, length(available_metrics))]) {
          tryCatch({
            cor_test <- cor.test(tp_df$total_mismatches, tp_df[[metric]], method = "spearman")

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

        readr::write_csv(tp_df, file.path(summary_dir, "timepoint_specific_effects.csv"))
        log_message(sprintf("    Saved timepoint-specific effects for %d metric-timepoint combinations",
                            nrow(tp_df)))
      }
    }
  }, error = function(e) {
    log_warning(sprintf("    Longitudinal analysis failed: %s", e$message))
  })

  results
}


# ==============================================================================
# FEATURE EXTRACTION FOR MODELING
# ==============================================================================

#' Extract HLA-derived features for predictive modeling
#'
#' Creates modeling-ready features from HLA analysis. Uses ONLY non-redundant
#' features to avoid multicollinearity:
#' - Locus-level mismatches (A, B, DR) are the base features
#' - total_mismatches and class-level are excluded (linear combos of locus counts)
#' - recip_homozygous_count is included (independent of mismatch counts)
#'
#' @param analysis_df Merged analysis dataframe
#' @param hla_processed Processed HLA data
#' @return Dataframe with HLA features per patient
#' @export
extract_hla_model_features <- function(analysis_df, hla_processed) {

  # Get unique patients
  patient_ids <- unique(analysis_df$sample_id)

  # Select NON-REDUNDANT features only
  # Locus-level mismatches (A, B, DR) are the atomic units
  # total_mismatches = a + b + dr (redundant)
  # class_I = a + b, class_II = dr + dq (redundant)
  hla_features <- hla_processed %>%
    dplyr::filter(sample_id %in% patient_ids) %>%
    dplyr::select(
      sample_id,
      # Locus-level mismatches (non-redundant basis)
      a_mismatches, b_mismatches,
      dplyr::any_of("dr_mismatches"),
      # Zygosity (independent of mismatch counts)
      recip_homozygous_count,
      # Donor zygosity-aware metrics (antigenic load)
      dplyr::any_of(c("antigenic_load", "mismatch_diversity",
                       "has_homozygous_donor_mismatch", "donor_homozygous_count"))
    ) %>%
    dplyr::distinct(sample_id, .keep_all = TRUE)

  # Ensure numeric
  for (col in setdiff(names(hla_features), "sample_id")) {
    if (!is.numeric(hla_features[[col]])) {
      hla_features[[col]] <- as.numeric(as.character(hla_features[[col]]))
    }
  }

  hla_features
}


# ==============================================================================
# OUTPUT FUNCTIONS
# ==============================================================================

#' Save HLA analysis results
#'
#' @param results Analysis results
#' @param output_dir Output directory
save_hla_results <- function(results, output_dir) {

  # Save full results object
  results_path <- file.path(output_dir, "hla_analysis_results.rds")
  tryCatch({
    saveRDS(results, results_path)
    log_message(sprintf("  Results saved: %s", basename(results_path)))
  }, error = function(e) {
    log_warning(sprintf("  Could not save results: %s", e$message))
  })

  # Create summary statistics table
  tryCatch({
    summary_stats <- list()

    # Zygosity summary
    if (!is.null(results$statistics$zygosity)) {
      summary_stats$zygosity_overall_p <- results$statistics$zygosity$overall_p
      summary_stats$zygosity_n_significant <- results$statistics$zygosity$n_significant
    }

    # Mismatch summary
    if (!is.null(results$statistics$mismatch$total_mismatch_p)) {
      summary_stats$total_mismatch_p <- results$statistics$mismatch$total_mismatch_p
    }

    # Combined model summary
    if (!is.null(results$combined_model) && results$combined_model$status == "completed") {
      summary_stats$tcr_only_auc_full <- results$combined_model$tcr_only_auc_full
      summary_stats$tcr_only_auc_matched <- results$combined_model$tcr_only_auc
      summary_stats$hla_only_auc <- results$combined_model$hla_only_auc
      summary_stats$tcr_hla_auc <- results$combined_model$combined_auc
      summary_stats$n_matched <- results$combined_model$n_matched
      summary_stats$auc_improvement <- results$combined_model$auc_improvement
      summary_stats$delong_p <- results$combined_model$delong_p
      summary_stats$permutation_p <- results$combined_model$statistics$permutation_test$p_value
      summary_stats$hla_significant <- results$combined_model$delong_significant
      summary_stats$perfect_separation <- results$combined_model$perfect_separation
    }

    # Write summary
    if (length(summary_stats) > 0) {
      summary_df <- tibble::as_tibble(summary_stats)
      readr::write_csv(summary_df, file.path(output_dir, "hla_analysis_summary.csv"))
    }
  }, error = function(e) NULL)
}


# ==============================================================================
# TCR + HLA COMBINED MODEL EVALUATION
# ==============================================================================

#' Evaluate TCR + HLA combined model vs TCR-only
#'
#' Uses a weighted average ensemble approach to evaluate whether HLA features
#' add predictive value beyond TCR network features:
#'
#' 1. Loads TCR-only model and features from Step 6
#' 2. Evaluates each HLA feature individually (univariate screening)
#' 3. Uses all 8 non-redundant HLA features (locus-level mismatches,
#'    zygosity-aware metrics, antigenic load, mismatch diversity)
#' 4. Excludes patients without HLA data (no imputation for large missingness)
#' 5. Trains a WEIGHTED AVERAGE ENSEMBLE with domain-specific sub-models:
#'    - TCR sub-model: Elastic net (alpha=0.5, lambda.min) on network features
#'    - HLA sub-model: Logistic regression on 1-2 HLA features ranked by
#'      univariate Wilcoxon p-value computed on TRAINING rows only
#'    - Combination: weighted average of predicted probabilities, weight FIXED
#'      a priori and never searched on the evaluation set
#'    All sub-models trained with repeated stratified k-fold CV. Single-patient
#'    hold-out is not used here because it leaks the training base rate.
#' 6. Uses a label-permutation test that re-runs the whole pipeline, plus DeLong
#' 7. Reports feature-level evaluation before model integration. The conclusion
#'    about whether HLA adds anything rests on those univariate tests.
#'
#' @param cfg Configuration list
#' @param unified_df Unified network metrics dataframe
#' @param hla_processed Processed HLA data with mismatch calculations
#' @param output_dir Visualization output directory
#' @param summary_dir Summary/data output directory
#' @return List with comparison results
#' @export
evaluate_tcr_hla_combined_model <- function(cfg, unified_df, hla_processed,
                                             output_dir, summary_dir) {

  results <- list(
    status = "completed",
    figures = list(),
    statistics = list()
  )

  # ===========================================================================
  # 1. LOAD TCR-ONLY BASELINE FROM STEP 6
  # ===========================================================================
  log_message("  Loading TCR-only prediction results from Step 6...")

  possible_paths <- c(
    file.path(cfg$paths$summary_dir, "PredictiveModels", "prediction_results.rds"),
    file.path(cfg$paths$summary_dir, "ModelBenchmarking", "benchmarking_results.rds"),
    file.path(cfg$paths$summary_dir, "PredictiveModels", "benchmarking_results.rds")
  )

  tcr_baseline <- NULL
  baseline_type <- NULL
  for (path in possible_paths) {
    if (file.exists(path)) {
      tcr_baseline <- tryCatch({
        readRDS(path)
      }, error = function(e) NULL)
      if (!is.null(tcr_baseline)) {
        log_message(sprintf("    Loaded from: %s", path))
        baseline_type <- if (grepl("prediction_results", path)) "legacy_glmnet" else "benchmarking"
        break
      }
    }
  }

  if (is.null(tcr_baseline)) {
    log_warning("  Step 6 prediction results not found - skipping TCR+HLA comparison")
    log_message("  Note: Run Step 6 (predictions) first to enable this comparison")
    results$status <- "skipped"
    results$reason <- "Step 6 prediction results not available"
    return(results)
  }

  # Extract TCR-only baseline information based on results type
  if (baseline_type == "legacy_glmnet") {
    tcr_only_auc <- tcr_baseline$evaluation$cv_auc
    tcr_model_name <- "Elastic Net (glmnet)"
    tcr_features <- tcr_baseline$model$features
    tcr_predictions <- data.frame(
      .row = 1:length(tcr_baseline$model$cv_predictions),
      sample_id = tcr_baseline$model$sample_ids,
      outcome = factor(ifelse(tcr_baseline$model$y_true == 1, "NonStable", "Stable"),
                       levels = c("Stable", "NonStable")),
      .pred_NonStable = tcr_baseline$model$cv_predictions,
      .pred_Stable = 1 - tcr_baseline$model$cv_predictions,
      stringsAsFactors = FALSE
    )

    log_message("    Using legacy Elastic Net (glmnet) model from Step 6")

  } else {
    if (is.null(tcr_baseline$best_model) || tcr_baseline$status != "completed") {
      log_warning("  Step 6 benchmarking did not complete successfully")
      results$status <- "failed"
      results$reason <- "Step 6 benchmarking incomplete"
      return(results)
    }

    tcr_only_auc <- tcr_baseline$evaluation$metrics$auc
    tcr_model_name <- tcr_baseline$best_model$model_name
    tcr_features <- tcr_baseline$model_data$features
    tcr_predictions <- tcr_baseline$best_model$cv_predictions

    log_message(sprintf("    Using %s model from Step 6 benchmarking", tcr_model_name))
  }

  log_message(sprintf("    TCR-only baseline AUC (full cohort): %.3f", tcr_only_auc))
  log_message(sprintf("    TCR features (%d): %s",
                      length(tcr_features), paste(tcr_features, collapse = ", ")))

  results$tcr_only_auc_full <- tcr_only_auc
  results$tcr_model_name <- tcr_model_name
  results$tcr_features <- tcr_features
  results$tcr_predictions <- tcr_predictions

  # DEFECT 1. The cached Step 6 prediction vector used to be stored already
  # flipped. The flip is gone from Step 6, so the cache will be regenerated
  # unflipped. Assume neither orientation. Score it in both and log the result.
  cached_orientation <- tryCatch({
    diagnose_prediction_orientation(
      as.integer(tcr_predictions$outcome == "NonStable"),
      tcr_predictions$.pred_NonStable
    )
  }, error = function(e) NULL)
  results$statistics$cached_tcr_orientation <- cached_orientation
  if (!is.null(cached_orientation) && !is.na(cached_orientation$auc_natural)) {
    log_message(sprintf("    Cached Step 6 predictions: natural AUC %.3f, reversed %.3f, auto %.3f (auto direction '%s')",
                        cached_orientation$auc_natural, cached_orientation$auc_reversed,
                        cached_orientation$auc_auto, cached_orientation$auto_direction))
    if (isTRUE(cached_orientation$anti_predictive)) {
      log_warning("    Cached Step 6 predictions are anti-predictive in the natural direction. Reported downstream as-is, not flipped.")
    }
  } else {
    log_warning("    Could not score the orientation of the cached Step 6 predictions")
  }

  # ===========================================================================
  # 2. PREPARE NON-REDUNDANT HLA FEATURES (avoid multicollinearity)
  # ===========================================================================
  log_message("  Preparing HLA features (non-redundant set)...")

  # Use NON-REDUNDANT HLA features to avoid multicollinearity:
  # total_mismatches = a + b + dr (redundant), class_I = a + b (redundant)
  # Keep: locus-level (A, B, DR) + zygosity + donor zygosity-aware metrics
  hla_feature_names <- c("a_mismatches", "b_mismatches", "dr_mismatches",
                         "recip_homozygous_count",
                         "antigenic_load", "mismatch_diversity",
                         "has_homozygous_donor_mismatch", "donor_homozygous_count")

  available_hla_features <- intersect(hla_feature_names, names(hla_processed))

  if (length(available_hla_features) == 0) {
    log_warning("  No HLA features available in processed data")
    results$status <- "failed"
    results$reason <- "No HLA features available"
    return(results)
  }

  log_message(sprintf("    Non-redundant HLA features (%d): %s",
                      length(available_hla_features),
                      paste(available_hla_features, collapse = ", ")))

  # ===========================================================================
  # 3. BUILD MATCHED COHORT (only patients with HLA data - no imputation)
  # ===========================================================================
  log_message("  Building matched cohort (patients with HLA data only)...")

  # Use timepoint 0, PBMC only - matching Step 6's data preparation exactly

  # This is critical: Step 6 trains on pre-transplant PBMC data only.
  # Averaging across all timepoints/tissues inflates TCR-only performance
  # because post-transplant features carry outcome signal, creating
  # an unfair comparison where TCR-only appears artificially strong.
  base_data <- unified_df %>%
    dplyr::filter(!is.na(status_3mo),
                  timepoint == 0,
                  tissue == "PBMC") %>%
    dplyr::mutate(
      outcome = factor(
        dplyr::if_else(status_3mo == "Stable", "Stable", "NonStable"),
        levels = c("Stable", "NonStable")
      )
    ) %>%
    dplyr::distinct(sample_id, .keep_all = TRUE)

  log_message(sprintf("    Full cohort (tp0 PBMC): %d patients", nrow(base_data)))

  # Verify TCR features exist
  missing_tcr <- setdiff(tcr_features, names(base_data))
  if (length(missing_tcr) > 0) {
    log_warning(sprintf("    Missing TCR features: %s", paste(missing_tcr, collapse = ", ")))
    tcr_features <- intersect(tcr_features, names(base_data))
  }

  # Merge HLA features (NO imputation - only keep patients with actual data)
  hla_for_merge <- hla_processed %>%
    dplyr::select(sample_id, dplyr::any_of(available_hla_features)) %>%
    dplyr::distinct(sample_id, .keep_all = TRUE)

  combined_data <- base_data %>%
    dplyr::inner_join(hla_for_merge, by = "sample_id")

  # Verify merge
  hla_in_data <- intersect(available_hla_features, names(combined_data))
  if (length(hla_in_data) == 0) {
    log_warning("  HLA features could not be merged - check sample_id matching")
    results$status <- "failed"
    results$reason <- "HLA feature merge failed"
    return(results)
  }
  available_hla_features <- hla_in_data

  # Drop any remaining NAs in HLA features
  complete_idx <- complete.cases(combined_data[, available_hla_features, drop = FALSE])
  combined_data <- combined_data[complete_idx, ]

  n_matched <- nrow(combined_data)
  log_message(sprintf("    Matched cohort: %d patients with complete HLA data", n_matched))
  log_message(sprintf("    Outcome distribution: %d Stable, %d NonStable",
                      sum(combined_data$outcome == "Stable"),
                      sum(combined_data$outcome == "NonStable")))

  if (n_matched < 20) {
    log_warning("  Too few patients with HLA data for reliable model comparison")
    results$status <- "failed"
    results$reason <- "Insufficient matched patients"
    return(results)
  }

  # ===========================================================================
  # ENSEMBLE ARCHITECTURE NOTE
  # ===========================================================================
  # The weighted average ensemble trains TCR and HLA sub-models INDEPENDENTLY,
  # then combines their out-of-fold predictions via a simple weighted average.
  # Each sub-model handles its own regularization; the combination step has
  # only 1 tunable parameter (weight), avoiding EPV concerns entirely.
  n_events <- min(sum(combined_data$outcome == "Stable"),
                  sum(combined_data$outcome == "NonStable"))
  log_message(sprintf("    Minority class size: %d events", n_events))
  log_message(sprintf("    Ensemble: weighted average of TCR (%d features) and HLA (%d features) sub-models",
                      length(tcr_features), length(available_hla_features)))

  # ===========================================================================
  # 4. UNIVARIATE HLA FEATURE EVALUATION
  # ===========================================================================
  log_message("  Evaluating individual HLA feature associations...")

  outcome_var <- "outcome"
  y_binary <- as.integer(combined_data[[outcome_var]] == "NonStable")

  univariate_results <- list()
  for (feat in available_hla_features) {
    tryCatch({
      feat_vals <- combined_data[[feat]]

      # Wilcoxon test
      wt <- wilcox.test(feat_vals ~ combined_data[[outcome_var]])

      # Point-biserial correlation (Spearman rank)
      cor_test <- cor.test(feat_vals, y_binary, method = "spearman")

      # Univariate logistic regression
      glm_fit <- glm(y_binary ~ feat_vals, family = binomial)
      glm_summary <- summary(glm_fit)
      glm_p <- glm_summary$coefficients[2, 4]
      glm_or <- exp(coef(glm_fit)[2])

      univariate_results[[feat]] <- list(
        feature = feat,
        wilcox_p = wt$p.value,
        spearman_rho = unname(cor_test$estimate),
        spearman_p = cor_test$p.value,
        logistic_p = glm_p,
        odds_ratio = glm_or,
        mean_stable = mean(feat_vals[combined_data[[outcome_var]] == "Stable"], na.rm = TRUE),
        mean_nonstable = mean(feat_vals[combined_data[[outcome_var]] == "NonStable"], na.rm = TRUE)
      )

      log_message(sprintf("    %s: Wilcoxon p=%.4f, OR=%.2f, rho=%.3f",
                          feat, wt$p.value, glm_or, unname(cor_test$estimate)))

    }, error = function(e) {
      log_warning(sprintf("    Univariate test for %s failed: %s", feat, e$message))
    })
  }

  results$statistics$univariate_hla <- univariate_results

  # Save univariate results
  if (length(univariate_results) > 0) {
    univ_df <- do.call(rbind, lapply(univariate_results, function(x) {
      data.frame(feature = x$feature, wilcox_p = x$wilcox_p,
                 spearman_rho = x$spearman_rho, logistic_p = x$logistic_p,
                 odds_ratio = x$odds_ratio, mean_stable = x$mean_stable,
                 mean_nonstable = x$mean_nonstable, stringsAsFactors = FALSE)
    }))
    univ_df$p_adj <- p.adjust(univ_df$wilcox_p, method = "BH")
    readr::write_csv(univ_df, file.path(summary_dir, "hla_univariate_evaluation.csv"))
    log_message(sprintf("    Significant HLA features (unadjusted p<0.05): %d/%d",
                        sum(univ_df$wilcox_p < 0.05), nrow(univ_df)))
  }

  # ===========================================================================
  # HLA FEATURE RANKING IS NOW DONE INSIDE EACH TRAINING FOLD
  # ===========================================================================
  # DEFECT 2 (selection leak). The previous version ranked the 8 HLA features by
  # whole-cohort univariate Wilcoxon p-value here, before any resampling, and
  # then used that ranking in every fold. The ranking saw the held-out labels, so
  # the held-out patient helped choose its own predictor. The ranking now happens
  # on training rows only, inside each fold, in rank_hla_features_in_fold().
  #
  # The whole-cohort univariate table above is still computed and reported. It is
  # a descriptive association test, not a model input.
  all_hla_features <- available_hla_features

  # Record the whole-cohort ranking for reporting only. It no longer feeds any model.
  if (length(univariate_results) > 0) {
    hla_pvals_cohort <- sapply(univariate_results, function(x) x$wilcox_p)
    results$hla_univariate_ranking <- names(sort(hla_pvals_cohort))
  } else {
    results$hla_univariate_ranking <- all_hla_features
  }

  # ===========================================================================
  # NEGATIVE CONCLUSION RESTS ON THE UNIVARIATE TESTS
  # ===========================================================================
  # The published claim "HLA adds nothing" previously rested on auc_improvement
  # being exactly 0.000. That was arithmetic, not evidence. The grid picked w=1.0,
  # so the ensemble vector was bit-identical to the TCR vector and the difference
  # had to be zero. The claim now rests on the BH-adjusted univariate tests, which
  # are well powered for a single-feature effect and do not depend on any ensemble.
  hla_univariate_verdict <- list(
    n_features_tested = length(univariate_results),
    min_wilcox_p = NA_real_,
    min_wilcox_p_adj = NA_real_,
    n_significant_unadjusted = NA_integer_,
    n_significant_bh = NA_integer_,
    conclusion = NA_character_
  )
  if (exists("univ_df", inherits = FALSE) && is.data.frame(univ_df) && nrow(univ_df) > 0) {
    hla_univariate_verdict$min_wilcox_p <- min(univ_df$wilcox_p, na.rm = TRUE)
    hla_univariate_verdict$min_wilcox_p_adj <- min(univ_df$p_adj, na.rm = TRUE)
    hla_univariate_verdict$n_significant_unadjusted <- sum(univ_df$wilcox_p < 0.05, na.rm = TRUE)
    hla_univariate_verdict$n_significant_bh <- sum(univ_df$p_adj < 0.05, na.rm = TRUE)
    hla_univariate_verdict$conclusion <- if (hla_univariate_verdict$n_significant_bh > 0) {
      sprintf("%d of %d HLA features associate with outcome after BH correction (min adjusted p = %.4f).",
              hla_univariate_verdict$n_significant_bh, nrow(univ_df),
              hla_univariate_verdict$min_wilcox_p_adj)
    } else {
      sprintf("No HLA feature associates with 3-month outcome after BH correction (min adjusted p = %.3f, %d features, n = %d).",
              hla_univariate_verdict$min_wilcox_p_adj, nrow(univ_df), n_matched)
    }
    log_message(sprintf("    HLA univariate verdict: %s", hla_univariate_verdict$conclusion))
  }
  results$hla_univariate_verdict <- hla_univariate_verdict
  results$statistics$hla_univariate_verdict <- hla_univariate_verdict

  # ===========================================================================
  # 5. WEIGHTED AVERAGE ENSEMBLE: TCR and HLA sub-models trained separately
  # ===========================================================================
  # Architecture:
  # - TCR sub-model: Elastic net (alpha=0.5, lambda.min) on network features
  # - HLA sub-model: Logistic regression on HLA features ranked inside the fold
  # - Ensemble: ensemble_pred = w * tcr_pred + (1-w) * hla_pred with w FIXED
  #   a priori, not searched.
  #
  # DEFECT 1 (direction). Every AUC below is computed with direction = "<" so a
  # higher predicted probability always means the NonStable class. No orientation
  # is ever chosen using the outcome labels.
  #
  # DEFECT 2 (base-rate leak). The single-patient hold-out loop is gone. In
  # leave-one-out the training class balance is pi_(i) = (S - y_i) / (n - 1), an
  # affine function of the held-out label, so the training base rate alone
  # anti-ranks that label. At n=37 the shift is larger than at n=54, so this
  # module was more exposed, not less. Measured here: permuted labels through the
  # old loop returned AUC 1.0000 with sd 0.0000 in all 150 permutations, meaning
  # the reported 0.776 sat below its own null. Repeated stratified k-fold holds
  # the training class balance roughly constant and removes the dependence.
  log_message("  Training weighted average ensemble (TCR + HLA sub-models)...")

  n_samples <- nrow(combined_data)
  y_vec <- as.integer(combined_data[[outcome_var]] == "NonStable")

  # RESIDUAL LIMITATION. tcr_features is the feature set Step 6 selected on its
  # own full cohort and cached. This module cannot re-select it inside a fold
  # without refitting Step 6, so the TCR sub-model still inherits whatever
  # selection Step 6 performed. The HLA side is now clean. Flagged so the
  # TCR-only number here is not read as fully nested.
  results$tcr_feature_selection_inherited_from_step6 <- TRUE

  # Raw feature matrices. Imputation happens inside each fold from training rows
  # only. Whole-cohort median imputation would leak the held-out rows.
  X_tcr_full <- as.matrix(combined_data[, tcr_features, drop = FALSE])
  X_hla_full <- as.matrix(combined_data[, all_hla_features, drop = FALSE])

  cv_spec <- resolve_cv_scheme(cfg)
  log_message(sprintf("    CV scheme: %s (k=%s, reps=%s)",
                      cv_spec$scheme, cv_spec$k, cv_spec$reps))
  log_message(sprintf("    TCR sub-model: Elastic net (alpha=0.5, lambda.min) on %d features",
                      ncol(X_tcr_full)))
  log_message(sprintf("    HLA sub-model: Logistic regression on features ranked inside each training fold (%d candidates)",
                      ncol(X_hla_full)))

  # ---------------------------------------------------------------------------
  # S4: ENSEMBLE WEIGHT IS FIXED A PRIORI
  # ---------------------------------------------------------------------------
  # The old code maximised AUC over an 11-point weight grid on the very
  # out-of-fold predictions it then reported. Selecting on the evaluation set is
  # leakage whether or not models are refit, and it is what drove w to 1.0 and
  # forced auc_improvement to exactly 0.
  #
  # Two repairs were available: nest the grid inside the resampling, or fix the
  # weight a priori. We fix it. With 15 events, choosing one of 11 weights on an
  # inner split of about 30 patients is noise fitting, and nesting would require
  # an inner CV per outer fold, which makes the label-permutation test in S5
  # computationally infeasible at a useful number of permutations. A fixed,
  # pre-specified w = 0.5 gives each sub-model equal say and involves no outcome
  # information at all, so the ensemble is an honest pre-specified model and the
  # ensemble-minus-TCR difference is free to be negative.
  best_weight <- cfg$modeling$hla_ensemble_weight %||% 0.5
  best_weight <- max(0, min(1, as.numeric(best_weight)))
  log_message(sprintf("    Ensemble weight FIXED a priori: w=%.2f (TCR) / %.2f (HLA). Not searched.",
                      best_weight, 1 - best_weight))
  results$ensemble_weight_source <- "fixed_a_priori"

  # ---------------------------------------------------------------------------
  # Rank HLA features using TRAINING rows only
  # ---------------------------------------------------------------------------
  rank_hla_features_in_fold <- function(train_rows, y_train) {
    n_ev_train <- min(sum(y_train == 1), sum(y_train == 0))
    max_by_epv <- max(1, floor(n_ev_train / 5) - length(tcr_features))
    n_take <- max(1, min(max_by_epv, 2, length(all_hla_features)))
    pvals <- vapply(all_hla_features, function(f) {
      v <- X_hla_full[train_rows, f]
      a <- v[y_train == 1]; b <- v[y_train == 0]
      a <- a[!is.na(a)]; b <- b[!is.na(b)]
      if (length(a) < 2 || length(b) < 2) return(1)
      if (length(unique(c(a, b))) < 2) return(1)
      p <- suppressWarnings(tryCatch(stats::wilcox.test(a, b)$p.value,
                                     error = function(e) NA_real_))
      if (is.na(p)) 1 else p
    }, numeric(1))
    names(sort(pvals))[seq_len(n_take)]
  }

  # ---------------------------------------------------------------------------
  # One full pass of the ensemble pipeline over a given label vector
  # ---------------------------------------------------------------------------
  # Everything that can see labels lives inside this function: fold construction,
  # HLA feature ranking, imputation, both sub-model fits. The permutation test in
  # S5 calls it on shuffled labels, so the null absorbs every one of those steps.
  run_ensemble_cv <- function(y_in, fold_seed, weight) {
    folds <- make_cv_folds(y_in, scheme = cv_spec$scheme, k = cv_spec$k,
                           reps = cv_spec$reps, seed = fold_seed)
    n_rep <- folds$reps
    tcr_mat <- matrix(NA_real_, nrow = n_samples, ncol = n_rep)
    hla_mat <- matrix(NA_real_, nrow = n_samples, ncol = n_rep)
    tcr_feats <- list()
    hla_coefs <- list()

    for (r in seq_len(n_rep)) {
      assign_r <- folds$assignments[[r]]
      for (kk in sort(unique(assign_r))) {
        test_idx  <- which(assign_r == kk)
        train_idx <- which(assign_r != kk)
        y_train   <- y_in[train_idx]
        if (length(unique(y_train)) < 2) next

        # --- TCR sub-model: elastic net, training-row imputation ---
        Xt_tr <- X_tcr_full[train_idx, , drop = FALSE]
        Xt_te <- X_tcr_full[test_idx, , drop = FALSE]
        med_t <- apply(Xt_tr, 2, stats::median, na.rm = TRUE)
        for (j in seq_len(ncol(Xt_tr))) {
          if (is.na(med_t[j])) med_t[j] <- 0
          Xt_tr[is.na(Xt_tr[, j]), j] <- med_t[j]
          Xt_te[is.na(Xt_te[, j]), j] <- med_t[j]
        }

        set.seed(fold_seed + 1000L * r + kk)
        tcr_fit <- tryCatch({
          glmnet::cv.glmnet(
            x = Xt_tr, y = y_train,
            family = "binomial", alpha = 0.5,
            nfolds = min(5, length(y_train) - 1),
            type.measure = "deviance"
          )
        }, error = function(e) NULL)

        if (!is.null(tcr_fit)) {
          tcr_mat[test_idx, r] <- as.numeric(
            predict(tcr_fit, newx = Xt_te, s = "lambda.min", type = "response"))
          cf_t <- as.vector(coef(tcr_fit, s = "lambda.min"))[-1]
          tcr_feats[[length(tcr_feats) + 1]] <- tcr_features[cf_t != 0]
        }

        # --- HLA sub-model: rank inside the fold, then unpenalized logistic ---
        fold_hla <- rank_hla_features_in_fold(train_idx, y_train)
        Xh_tr <- X_hla_full[train_idx, fold_hla, drop = FALSE]
        Xh_te <- X_hla_full[test_idx, fold_hla, drop = FALSE]
        med_h <- apply(Xh_tr, 2, stats::median, na.rm = TRUE)
        for (j in seq_len(ncol(Xh_tr))) {
          if (is.na(med_h[j])) med_h[j] <- 0
          Xh_tr[is.na(Xh_tr[, j]), j] <- med_h[j]
          Xh_te[is.na(Xh_te[, j]), j] <- med_h[j]
        }

        hla_train_df <- data.frame(y = y_train, Xh_tr, check.names = FALSE)
        hla_test_df  <- data.frame(Xh_te, check.names = FALSE)
        hla_fit <- tryCatch({
          suppressWarnings(glm(y ~ ., data = hla_train_df, family = binomial))
        }, error = function(e) NULL)

        if (!is.null(hla_fit) && isTRUE(hla_fit$converged)) {
          hla_mat[test_idx, r] <- as.numeric(
            predict(hla_fit, newdata = hla_test_df, type = "response"))
          cf_h <- coef(hla_fit)[-1]
          names(cf_h) <- fold_hla
          hla_coefs[[length(hla_coefs) + 1]] <- cf_h
        }
      }
    }

    ens_mat <- weight * tcr_mat + (1 - weight) * hla_mat

    # Per-repeat AUC with the direction pinned. This is the estimator validated
    # as unbiased on this cohort. The pooled value from averaged predictions is
    # reported alongside it, never instead of it.
    rep_auc <- function(mat) {
      vapply(seq_len(n_rep), function(r) {
        ok <- !is.na(mat[, r])
        if (sum(ok) < 10 || length(unique(y_in[ok])) < 2) return(NA_real_)
        if (!is.finite(stats::sd(mat[ok, r])) || stats::sd(mat[ok, r]) <= 0) return(NA_real_)
        as.numeric(pROC::auc(pROC::roc(y_in[ok], mat[ok, r],
                                       quiet = TRUE, direction = "<")))
      }, numeric(1))
    }
    avg <- function(mat) {
      v <- rowMeans(mat, na.rm = TRUE)
      v[is.nan(v)] <- NA_real_
      v
    }

    list(
      tcr = avg(tcr_mat), hla = avg(hla_mat), ens = avg(ens_mat),
      tcr_rep_auc = rep_auc(tcr_mat),
      hla_rep_auc = rep_auc(hla_mat),
      ens_rep_auc = rep_auc(ens_mat),
      tcr_fold_features = tcr_feats,
      hla_fold_coefs = hla_coefs,
      scheme = folds$scheme, k = folds$k, reps = folds$reps
    )
  }

  # ---------------------------------------------------------------------------
  # S5: pre-generate every permutation BEFORE the first model fit
  # ---------------------------------------------------------------------------
  # The fitting functions call set.seed internally. A loop that draws its shuffle
  # inside the loop body re-draws the same permutation every iteration, which is
  # how a null can come back with sd exactly 0.
  n_perms <- as.integer(cfg$modeling$hla_permutations %||% 200)
  set.seed(HLA_ANALYSIS_SEED + 77L)
  perm_label_list <- lapply(seq_len(n_perms), function(i) sample(y_vec))
  n_unique_perms <- length(unique(lapply(perm_label_list, paste, collapse = "")))
  log_message(sprintf("    Pre-generated %d label permutations (%d distinct) before any model fit",
                      n_perms, n_unique_perms))

  # ---------------------------------------------------------------------------
  # Observed run
  # ---------------------------------------------------------------------------
  obs_cv <- run_ensemble_cv(y_vec, HLA_ANALYSIS_SEED, best_weight)

  tcr_oof_preds      <- obs_cv$tcr
  hla_oof_preds      <- obs_cv$hla
  ensemble_oof_preds <- obs_cv$ens
  tcr_fold_features  <- obs_cv$tcr_fold_features

  results$cv_scheme <- obs_cv$scheme
  results$cv_k      <- obs_cv$k
  results$cv_reps   <- obs_cv$reps

  # Figure captions used to say LOPO-CV. They must say what actually ran.
  cv_label <- if (identical(obs_cv$scheme, "loo")) {
    "LOPO-CV"
  } else {
    sprintf("repeated stratified %dx%d-fold CV", obs_cv$reps, obs_cv$k)
  }

  # Features used by the HLA sub-model in a majority of folds. This is a
  # selection-stability summary for reporting, not a pre-selected input.
  n_hla_fits <- length(obs_cv$hla_fold_coefs)
  if (n_hla_fits > 0) {
    hla_sel_counts <- table(factor(unlist(lapply(obs_cv$hla_fold_coefs, names)),
                                   levels = all_hla_features))
    selected_hla_features <- names(hla_sel_counts)[hla_sel_counts >= 0.5 * n_hla_fits]
    if (length(selected_hla_features) == 0) {
      selected_hla_features <- names(sort(hla_sel_counts, decreasing = TRUE))[1]
    }
    # Pad every fold's coefficient vector onto that common set. A fold that did
    # not rank a feature into its model gave it zero weight.
    hla_fold_coefs <- lapply(obs_cv$hla_fold_coefs, function(cf) {
      out <- stats::setNames(rep(0, length(selected_hla_features)), selected_hla_features)
      shared <- intersect(names(cf), selected_hla_features)
      if (length(shared) > 0) out[shared] <- cf[shared]
      out
    })
    results$hla_selection_frequency <- as.list(hla_sel_counts / n_hla_fits)
    log_message(sprintf("    HLA features ranked into the model in >=50%% of %d folds: %s",
                        n_hla_fits, paste(selected_hla_features, collapse = ", ")))
  } else {
    selected_hla_features <- all_hla_features[1]
    hla_fold_coefs <- list()
    results$hla_selection_frequency <- list()
    log_warning("    No HLA sub-model converged in any fold")
  }

  # ---------------------------------------------------------------------------
  # Calculate AUCs for all three models
  # ---------------------------------------------------------------------------
  calc_pooled_auc <- function(preds, y, name) {
    valid <- !is.na(preds)
    if (sum(valid) < 15) {
      log_warning(sprintf("    %s: too few valid predictions (%d)", name, sum(valid)))
      return(list(auc = NA_real_, auc_ci = c(NA, NA, NA), roc = NULL, preds = preds))
    }
    # Guard against degenerate predictions (near-constant from over-regularization)
    # When all predictions have sd < 0.01, the model is effectively an intercept-only
    # model and any AUC is numerical noise, not real discrimination.
    pred_sd <- sd(preds[valid], na.rm = TRUE)
    if (!is.na(pred_sd) && pred_sd < 0.01) {
      log_warning(sprintf("    %s: predictions are near-constant (sd=%.2e) — model is degenerate (intercept-only)",
                          name, pred_sd))
      return(list(auc = NA_real_, auc_ci = c(NA, NA, NA), roc = NULL, preds = preds))
    }
    roc_obj <- tryCatch(pROC::roc(y[valid], preds[valid], quiet = TRUE, direction = "<"),
                         error = function(e) NULL)
    if (is.null(roc_obj)) return(list(auc = NA_real_, auc_ci = c(NA, NA, NA),
                                       roc = NULL, preds = preds))
    auc_val <- as.numeric(pROC::auc(roc_obj))
    auc_ci <- tryCatch(as.numeric(pROC::ci.auc(roc_obj)), error = function(e) c(NA, NA, NA))
    log_message(sprintf("    %s pooled AUC (averaged predictions): %.3f (95%% CI: %.3f - %.3f)",
                        name, auc_val, auc_ci[1], auc_ci[3]))
    list(auc = auc_val, auc_ci = auc_ci, roc = roc_obj, preds = preds)
  }

  tcr_result <- calc_pooled_auc(tcr_oof_preds, y_vec, "TCR-only")
  hla_result <- calc_pooled_auc(hla_oof_preds, y_vec, "HLA-only")
  ensemble_result <- calc_pooled_auc(ensemble_oof_preds, y_vec, "Ensemble (TCR+HLA)")

  tcr_matched_auc <- tcr_result$auc
  hla_only_auc <- hla_result$auc
  combined_auc <- ensemble_result$auc

  # Report the per-repeat mean and sd alongside the pooled value. The pooled
  # value averages predictions first and hides the sampling spread.
  report_rep <- function(rep_auc, name) {
    m <- mean(rep_auc, na.rm = TRUE)
    s <- stats::sd(rep_auc, na.rm = TRUE)
    log_message(sprintf("    %s per-repeat AUC: %s", name,
                        paste(sprintf("%.3f", rep_auc), collapse = ", ")))
    log_message(sprintf("    %s per-repeat mean %.4f (sd %.4f)", name, m, s))
    list(mean = m, sd = s, values = rep_auc)
  }
  tcr_rep_stats <- report_rep(obs_cv$tcr_rep_auc, "TCR-only")
  hla_rep_stats <- report_rep(obs_cv$hla_rep_auc, "HLA-only")
  ens_rep_stats <- report_rep(obs_cv$ens_rep_auc, "Ensemble (TCR+HLA)")

  results$per_rep_auc_tcr      <- tcr_rep_stats$values
  results$per_rep_auc_hla      <- hla_rep_stats$values
  results$per_rep_auc_ensemble <- ens_rep_stats$values
  results$tcr_only_auc_rep_mean      <- tcr_rep_stats$mean
  results$tcr_only_auc_rep_sd        <- tcr_rep_stats$sd
  results$hla_only_auc_rep_mean      <- hla_rep_stats$mean
  results$hla_only_auc_rep_sd        <- hla_rep_stats$sd
  results$combined_auc_rep_mean      <- ens_rep_stats$mean
  results$combined_auc_rep_sd        <- ens_rep_stats$sd
  results$auc_improvement_rep_mean   <- ens_rep_stats$mean - tcr_rep_stats$mean

  # DEFECT 1 diagnostic. Direction is pinned everywhere, so an anti-predictive
  # model must show up as an AUC below 0.5 rather than being flipped into one
  # above it.
  results$statistics$orientation_tcr <-
    diagnose_prediction_orientation(y_vec, tcr_oof_preds)
  results$statistics$orientation_hla <-
    diagnose_prediction_orientation(y_vec, hla_oof_preds)
  results$statistics$orientation_ensemble <-
    diagnose_prediction_orientation(y_vec, ensemble_oof_preds)
  for (nm in c("tcr", "hla", "ensemble")) {
    od <- results$statistics[[paste0("orientation_", nm)]]
    if (!is.null(od) && !is.na(od$auc_natural)) {
      log_message(sprintf("    Orientation %s: natural %.3f, reversed %.3f, auto %.3f (auto direction '%s'), anti-predictive %s",
                          nm, od$auc_natural, od$auc_reversed, od$auc_auto,
                          od$auto_direction, od$anti_predictive))
    }
  }

  # The old grid drove w to 1.0, which made the ensemble vector bit-identical to
  # the TCR vector and the DeLong test a comparison of a curve with itself.
  ensemble_identical_to_tcr <- isTRUE(all.equal(tcr_oof_preds, ensemble_oof_preds))
  results$ensemble_identical_to_tcr <- ensemble_identical_to_tcr
  if (ensemble_identical_to_tcr) {
    log_warning("    Ensemble predictions are identical to TCR-only. The model comparison below is vacuous.")
  }

  # Create prediction dataframes in standard format
  make_pred_df <- function(preds, y, ids) {
    data.frame(
      .row = seq_along(preds),
      sample_id = ids,
      outcome = factor(ifelse(y == 1, "NonStable", "Stable"),
                        levels = c("Stable", "NonStable")),
      .pred_NonStable = preds,
      .pred_Stable = 1 - preds,
      stringsAsFactors = FALSE
    )
  }

  sample_ids <- combined_data$sample_id
  tcr_pred_df <- make_pred_df(tcr_oof_preds, y_vec, sample_ids)
  hla_pred_df <- make_pred_df(hla_oof_preds, y_vec, sample_ids)
  ensemble_pred_df <- make_pred_df(ensemble_oof_preds, y_vec, sample_ids)

  # Log HLA model coefficients (average across folds)
  if (length(hla_fold_coefs) > 0) {
    avg_coefs <- Reduce(`+`, hla_fold_coefs) / length(hla_fold_coefs)
    names(avg_coefs) <- selected_hla_features
    n_hla_valid <- sum(!is.na(hla_oof_preds))
    n_folds_converged <- length(hla_fold_coefs)
    log_message(sprintf("    HLA logistic regression coefficients (mean across %d converged folds):",
                        n_folds_converged))
    log_message(sprintf("      %d valid OOF predictions out of %d patients",
                        n_hla_valid, n_samples))
    for (k in order(abs(avg_coefs), decreasing = TRUE)) {
      log_message(sprintf("      %s: %.6f", selected_hla_features[k], avg_coefs[k]))
    }
  }

  # Check for near-perfect separation
  perfect_separation <- (!is.na(tcr_matched_auc) && tcr_matched_auc >= 0.95) ||
                        (!is.na(combined_auc) && combined_auc >= 0.99)

  # Store results
  results$tcr_only_auc <- tcr_matched_auc
  results$hla_only_auc <- hla_only_auc
  results$combined_auc <- combined_auc
  results$combined_model_name <- sprintf("Weighted Average Ensemble (fixed a priori w=%.2f TCR + %.2f HLA)",
                                          best_weight, 1 - best_weight)
  results$combined_features <- c(tcr_features, selected_hla_features)
  results$hla_features_added <- selected_hla_features
  results$all_hla_features <- all_hla_features
  results$auc_improvement <- if (!is.na(combined_auc) && !is.na(tcr_matched_auc)) {
    combined_auc - tcr_matched_auc
  } else NA_real_
  results$n_matched <- n_matched
  results$tcr_matched_predictions <- tcr_pred_df
  results$hla_only_predictions <- hla_pred_df
  results$combined_predictions <- ensemble_pred_df
  results$perfect_separation <- perfect_separation
  results$ensemble_weight <- best_weight

  # Create model result objects for downstream compatibility
  tcr_only_matched <- list(auc = tcr_matched_auc, predictions = tcr_pred_df,
                            roc = tcr_result$roc)
  hla_only_model <- list(auc = hla_only_auc, predictions = hla_pred_df,
                          roc = hla_result$roc)
  combined_model <- list(auc = combined_auc, predictions = ensemble_pred_df,
                          roc = ensemble_result$roc,
                          features = c(tcr_features, selected_hla_features),
                          coefficients = NULL,
                          feature_selection_frequency = NULL,
                          ensemble_weight = best_weight)

  # ===========================================================================
  # 5b. S5: LABEL-PERMUTATION TEST OVER THE WHOLE PIPELINE
  # ===========================================================================
  # The old test shuffled the HLA sub-model's OOF PREDICTION VECTOR with the
  # weight frozen. It never permuted labels, never rebuilt folds, never re-ran
  # feature ranking and never refit a model, so every leak it was supposed to
  # detect lived upstream of the step it permuted. Its p-value was 1.000 by
  # construction.
  #
  # The test now permutes the OUTCOME LABELS and re-runs run_ensemble_cv() end to
  # end on each permutation: fold construction, in-fold HLA ranking, in-fold
  # imputation, both sub-model fits, and the fixed-weight combination. Whatever
  # the procedure can extract from pure noise therefore shows up in the null.
  # The test statistic is the per-repeat mean AUC, the estimator validated here.
  log_message(sprintf("  Running label-permutation test over the full pipeline (%d permutations)...",
                      n_perms))

  perm_tcr_auc <- rep(NA_real_, n_perms)
  perm_hla_auc <- rep(NA_real_, n_perms)
  perm_ens_auc <- rep(NA_real_, n_perms)
  perm_auc_deltas <- rep(NA_real_, n_perms)

  for (perm_i in seq_len(n_perms)) {
    y_perm <- perm_label_list[[perm_i]]
    perm_cv <- tryCatch(
      run_ensemble_cv(y_perm, HLA_ANALYSIS_SEED + 10000L * perm_i, best_weight),
      error = function(e) NULL
    )
    if (is.null(perm_cv)) next
    perm_tcr_auc[perm_i] <- mean(perm_cv$tcr_rep_auc, na.rm = TRUE)
    perm_hla_auc[perm_i] <- mean(perm_cv$hla_rep_auc, na.rm = TRUE)
    perm_ens_auc[perm_i] <- mean(perm_cv$ens_rep_auc, na.rm = TRUE)
    perm_auc_deltas[perm_i] <- perm_ens_auc[perm_i] - perm_tcr_auc[perm_i]

    if (perm_i %% 50 == 0) {
      log_message(sprintf("      ... %d/%d permutations done", perm_i, n_perms))
    }
  }

  obs_tcr_stat <- tcr_rep_stats$mean
  obs_hla_stat <- hla_rep_stats$mean
  obs_ens_stat <- ens_rep_stats$mean
  observed_delta <- results$auc_improvement_rep_mean

  perm_p_one_sided <- function(null_vals, observed) {
    ok <- !is.na(null_vals)
    if (sum(ok) < 20 || is.na(observed)) return(NA_real_)
    (sum(null_vals[ok] >= observed) + 1) / (sum(ok) + 1)
  }
  null_summary <- function(null_vals, observed, label) {
    ok <- !is.na(null_vals)
    p <- perm_p_one_sided(null_vals, observed)
    out <- list(
      observed = observed,
      p_value = p,
      n_permutations = sum(ok),
      null_mean = if (any(ok)) mean(null_vals[ok]) else NA_real_,
      null_sd = if (any(ok)) stats::sd(null_vals[ok]) else NA_real_,
      null_median = if (any(ok)) stats::median(null_vals[ok]) else NA_real_,
      null_q025 = if (any(ok)) unname(stats::quantile(null_vals[ok], 0.025)) else NA_real_,
      null_q975 = if (any(ok)) unname(stats::quantile(null_vals[ok], 0.975)) else NA_real_
    )
    out$below_own_null <- !is.na(observed) && !is.na(out$null_median) &&
      observed < out$null_median
    log_message(sprintf("    %s: observed %.4f, null mean %.4f (sd %.4f, median %.4f), p = %s%s",
                        label, observed, out$null_mean, out$null_sd, out$null_median,
                        ifelse(is.na(p), "NA", sprintf("%.4f", p)),
                        ifelse(isTRUE(out$below_own_null), "  [observed BELOW its own null]", "")))
    out
  }

  perm_tcr_summary <- null_summary(perm_tcr_auc, obs_tcr_stat, "TCR-only AUC vs permuted null")
  perm_hla_summary <- null_summary(perm_hla_auc, obs_hla_stat, "HLA-only AUC vs permuted null")
  perm_ens_summary <- null_summary(perm_ens_auc, obs_ens_stat, "Ensemble AUC vs permuted null")
  perm_delta_summary <- null_summary(perm_auc_deltas, observed_delta,
                                     "Ensemble minus TCR delta vs permuted null")

  # Field names kept for the report writers. p_value stays the delta test.
  results$statistics$permutation_test <- list(
    observed_delta = observed_delta,
    p_value = perm_delta_summary$p_value,
    n_permutations = perm_delta_summary$n_permutations,
    null_mean = perm_delta_summary$null_mean,
    null_sd = perm_delta_summary$null_sd,
    test_type = "label_permutation_full_pipeline",
    statistic = "per_repeat_mean_auc",
    tcr = perm_tcr_summary,
    hla = perm_hla_summary,
    ensemble = perm_ens_summary,
    delta = perm_delta_summary,
    null_auc_tcr = perm_tcr_auc,
    null_auc_hla = perm_hla_auc,
    null_auc_ensemble = perm_ens_auc
  )
  results$permutation_p_tcr      <- perm_tcr_summary$p_value
  results$permutation_p_hla      <- perm_hla_summary$p_value
  results$permutation_p_ensemble <- perm_ens_summary$p_value

  # ===========================================================================
  # 6. DeLong TEST (ensemble vs TCR-only)
  # ===========================================================================
  log_message("  Comparing models using DeLong test...")

  delong_result <- compare_models_delong_direct(
    tcr_predictions = tcr_only_matched$predictions,
    combined_predictions = combined_model$predictions,
    outcome_var = outcome_var
  )

  results$delong_p <- delong_result$p_value
  results$delong_significant <- !is.na(delong_result$p_value) && delong_result$p_value < 0.05
  results$statistics$delong <- delong_result

  if (!is.na(delong_result$p_value)) {
    sig_str <- if (delong_result$p_value < 0.05) " (significant)" else " (not significant)"
    log_message(sprintf("    DeLong test (Ensemble vs TCR-only): p=%.4f%s",
                        delong_result$p_value, sig_str))
  }

  auc_delta <- results$auc_improvement
  pct_delta <- if (!is.na(tcr_matched_auc) && tcr_matched_auc > 0 && !is.na(auc_delta)) {
    100 * auc_delta / tcr_matched_auc
  } else NA_real_
  log_message(sprintf("    AUC improvement: %+.3f (%+.1f%%)",
                      ifelse(is.na(auc_delta), 0, auc_delta),
                      ifelse(is.na(pct_delta), 0, pct_delta)))

  # ===========================================================================
  # 8. GENERATE COMPARISON VISUALIZATIONS
  # ===========================================================================
  log_message("  Generating comparison visualizations...")

  # 8a. ROC Curve Comparison (matched cohort) - all 3 models
  roc_comparison_path <- file.path(output_dir, "tcr_vs_tcr_hla_roc_comparison.pdf")
  tryCatch({
    model_cols <- get_colors("model", cfg)
    tcr_col <- unname(model_cols["Network-Only"])
    comb_col <- unname(model_cols["Combined"])
    hla_col <- unname(model_cols["HLA-Only"])
    if (is.null(tcr_col) || is.na(tcr_col)) tcr_col <- "#D55E00"
    if (is.null(comb_col) || is.na(comb_col)) comb_col <- "#2C3E50"
    if (is.null(hla_col) || is.na(hla_col)) hla_col <- "#E69F00"

    # Build ROC curves for each model
    tcr_y <- as.integer(tcr_only_matched$predictions$outcome == "NonStable")
    tcr_roc <- pROC::roc(tcr_y, tcr_only_matched$predictions$.pred_NonStable, quiet = TRUE, direction = "<")
    comb_y <- as.integer(combined_model$predictions$outcome == "NonStable")
    comb_roc <- pROC::roc(comb_y, combined_model$predictions$.pred_NonStable, quiet = TRUE, direction = "<")

    roc_list <- list(
      list(roc = tcr_roc, name = "TCR-only", auc = tcr_matched_auc, color = tcr_col)
    )

    # Add HLA-only if available
    if (!is.null(hla_only_model) && !is.null(hla_only_model$predictions) && !is.na(hla_only_auc)) {
      hla_y <- as.integer(hla_only_model$predictions$outcome == "NonStable")
      hla_roc <- pROC::roc(hla_y, hla_only_model$predictions$.pred_NonStable, quiet = TRUE, direction = "<")
      roc_list <- c(roc_list, list(
        list(roc = hla_roc, name = "HLA-only", auc = hla_only_auc, color = hla_col)
      ))
    }

    roc_list <- c(roc_list, list(
      list(roc = comb_roc, name = "TCR+HLA", auc = combined_auc, color = comb_col)
    ))

    # Build plot data
    roc_plot_data <- do.call(rbind, lapply(roc_list, function(r) {
      data.frame(
        specificity = r$roc$specificities,
        sensitivity = r$roc$sensitivities,
        model = sprintf("%s (AUC=%.3f)", r$name, r$auc),
        stringsAsFactors = FALSE
      )
    }))
    roc_plot_data <- roc_plot_data[order(roc_plot_data$model,
                                         1 - roc_plot_data$specificity,
                                         roc_plot_data$sensitivity), ]

    color_map <- setNames(
      sapply(roc_list, `[[`, "color"),
      sapply(roc_list, function(r) sprintf("%s (AUC=%.3f)", r$name, r$auc))
    )

    # Build subtitle with test results
    sub_parts <- sprintf("Matched cohort (n=%d), %s", n_matched, cv_label)
    if (!is.na(delong_result$p_value)) {
      sub_parts <- paste0(sub_parts, sprintf(" | DeLong p=%.3f", delong_result$p_value))
    }

    p_roc <- ggplot2::ggplot(roc_plot_data,
                              ggplot2::aes(x = 1 - specificity, y = sensitivity,
                                           color = model)) +
      ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                            color = "grey50", linewidth = 0.5) +
      ggplot2::scale_color_manual(values = color_map) +
      ggplot2::labs(
        title = "ROC Curve Comparison: TCR-only vs HLA-only vs TCR+HLA",
        subtitle = sub_parts,
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)",
        color = "Model"
      ) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_tcr() +
      ggplot2::theme(legend.position = c(0.65, 0.25))

    save_plot(roc_comparison_path, p_roc, width = 7, height = 7)
    results$figures$roc_comparison <- roc_comparison_path
    log_message("    Created ROC comparison plot (3 models)")
  }, error = function(e) {
    log_warning(sprintf("    ROC comparison plot failed: %s", e$message))
  })

  # 8b. Univariate HLA feature evaluation plot
  univ_eval_path <- file.path(output_dir, "hla_univariate_evaluation.pdf")
  tryCatch({
    if (length(univariate_results) > 0) {
      univ_plot_df <- do.call(rbind, lapply(univariate_results, function(x) {
        data.frame(
          feature = x$feature,
          odds_ratio = x$odds_ratio,
          wilcox_p = x$wilcox_p,
          stringsAsFactors = FALSE
        )
      }))

      feature_cols <- get_colors("feature", cfg)
      hla_color <- unname(feature_cols["HLA"])
      if (is.null(hla_color) || is.na(hla_color)) hla_color <- "#E69F00"

      p_univ <- ggplot2::ggplot(univ_plot_df,
                                 ggplot2::aes(x = reorder(feature, odds_ratio),
                                              y = odds_ratio)) +
        ggplot2::geom_col(fill = hla_color, alpha = 0.8) +
        ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
        ggplot2::geom_text(ggplot2::aes(
          label = sprintf("p=%.3f", wilcox_p)),
          hjust = ifelse(univ_plot_df$odds_ratio > 1, -0.1, 1.1), size = 3.5) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "HLA Feature Associations with Non-Stable Outcome",
          subtitle = sprintf("Univariate logistic regression (n=%d)", n_matched),
          x = "HLA Feature",
          y = "Odds Ratio (per unit increase)"
        ) +
        theme_tcr()

      save_plot(univ_eval_path, p_univ, width = 9, height = 5)
      results$figures$univariate_evaluation <- univ_eval_path
      log_message("    Created univariate HLA evaluation plot")
    }
  }, error = function(e) {
    log_warning(sprintf("    Univariate evaluation plot failed: %s", e$message))
  })

  # 8c. HLA Feature Contribution
  hla_contrib_path <- file.path(output_dir, "hla_feature_contribution.pdf")
  tryCatch({
    plot_hla_feature_contribution(
      combined_results = combined_model,
      hla_features = selected_hla_features,
      output_path = hla_contrib_path,
      cfg = cfg
    )
    results$figures$hla_contribution <- hla_contrib_path
    log_message("    Created HLA feature contribution plot")
  }, error = function(e) {
    log_warning(sprintf("    HLA contribution plot failed: %s", e$message))
  })

  # 8d. Precision-Recall Curve Comparison
  pr_comparison_path <- file.path(output_dir, "tcr_vs_tcr_hla_pr_comparison.pdf")
  tryCatch({
    model_cols <- get_colors("model", cfg)
    tcr_color <- unname(model_cols["Network-Only"])
    combined_color <- unname(model_cols["Combined"])
    if (is.null(tcr_color) || is.na(tcr_color)) tcr_color <- "#0072B2"
    if (is.null(combined_color) || is.na(combined_color)) combined_color <- "#D55E00"

    # Build PR data from predictions
    tcr_preds_df <- tcr_only_matched$predictions
    comb_preds_df <- combined_model$predictions
    tcr_y <- as.integer(tcr_preds_df$outcome == "NonStable")
    comb_y <- as.integer(comb_preds_df$outcome == "NonStable")

    # Calculate PR curves using multiple thresholds
    calc_pr_curve <- function(y_true, y_pred) {
      thresholds <- sort(unique(c(0, y_pred, 1)))
      pr_data <- lapply(thresholds, function(thr) {
        predicted_pos <- y_pred >= thr
        tp <- sum(predicted_pos & y_true == 1)
        fp <- sum(predicted_pos & y_true == 0)
        fn <- sum(!predicted_pos & y_true == 1)
        precision <- if ((tp + fp) > 0) tp / (tp + fp) else 1
        recall <- if ((tp + fn) > 0) tp / (tp + fn) else 0
        data.frame(recall = recall, precision = precision, threshold = thr)
      })
      do.call(rbind, pr_data)
    }

    tcr_pr <- calc_pr_curve(tcr_y, tcr_preds_df$.pred_NonStable)
    tcr_pr$model <- "TCR-only"
    comb_pr <- calc_pr_curve(comb_y, comb_preds_df$.pred_NonStable)
    comb_pr$model <- "TCR+HLA"

    pr_parts <- list(tcr_pr, comb_pr)

    # Add HLA-only if available
    if (!is.null(hla_only_model) && !is.null(hla_only_model$predictions)) {
      hla_only_color <- unname(model_cols["HLA-Only"])
      if (is.null(hla_only_color) || is.na(hla_only_color)) hla_only_color <- "#E69F00"
      hla_preds_df <- hla_only_model$predictions
      hla_y <- as.integer(hla_preds_df$outcome == "NonStable")
      hla_pr <- calc_pr_curve(hla_y, hla_preds_df$.pred_NonStable)
      hla_pr$model <- "HLA-only"
      pr_parts <- list(tcr_pr, hla_pr, comb_pr)
    }

    # Calculate AUPRC (using trapezoidal rule)
    calc_auprc <- function(pr_df) {
      pr_df <- pr_df[order(pr_df$recall), ]
      pr_df <- pr_df[!duplicated(pr_df$recall), ]
      n <- nrow(pr_df)
      if (n < 2) return(NA_real_)
      sum(diff(pr_df$recall) * (pr_df$precision[-1] + pr_df$precision[-n]) / 2)
    }

    tcr_auprc <- calc_auprc(tcr_pr)
    comb_auprc <- calc_auprc(comb_pr)

    pr_all <- do.call(rbind, pr_parts)
    prevalence <- mean(tcr_y)

    # Build color/label maps dynamically
    pr_color_vals <- c("TCR-only" = tcr_color, "TCR+HLA" = combined_color)
    pr_label_vals <- c(
      "TCR-only" = sprintf("TCR-only (AUPRC=%.3f)", tcr_auprc),
      "TCR+HLA" = sprintf("TCR+HLA (AUPRC=%.3f)", comb_auprc)
    )

    if (!is.null(hla_only_model) && !is.null(hla_only_model$predictions)) {
      hla_auprc <- calc_auprc(hla_pr)
      pr_color_vals <- c(pr_color_vals, "HLA-only" = hla_only_color)
      pr_label_vals <- c(pr_label_vals,
                          "HLA-only" = sprintf("HLA-only (AUPRC=%.3f)", hla_auprc))
      results$statistics$hla_only_auprc <- hla_auprc
    }

    p_pr <- ggplot2::ggplot(pr_all, ggplot2::aes(x = recall, y = precision,
                                                    color = model)) +
      ggplot2::geom_line(linewidth = 1.2) +
      ggplot2::geom_hline(yintercept = prevalence, linetype = "dashed",
                           color = "grey50", linewidth = 0.5) +
      ggplot2::annotate("text", x = 0.95, y = prevalence + 0.03,
                         label = sprintf("Baseline (%.0f%%)", prevalence * 100),
                         hjust = 1, size = 3.5, color = "grey50") +
      ggplot2::scale_color_manual(values = pr_color_vals, labels = pr_label_vals) +
      ggplot2::labs(
        title = "Precision-Recall Curve Comparison",
        subtitle = sprintf("Matched cohort (n=%d), %s", n_matched, cv_label),
        x = "Recall (Sensitivity)",
        y = "Precision (PPV)",
        color = "Model"
      ) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_tcr() +
      ggplot2::theme(legend.position = c(0.3, 0.2))

    save_plot(pr_comparison_path, p_pr, width = 7, height = 6)
    results$figures$pr_comparison <- pr_comparison_path
    results$statistics$tcr_auprc <- tcr_auprc
    results$statistics$combined_auprc <- comb_auprc
    log_message(sprintf("    Created PR comparison plot (AUPRC: TCR=%.3f, TCR+HLA=%.3f)",
                        tcr_auprc, comb_auprc))
  }, error = function(e) {
    log_warning(sprintf("    PR comparison plot failed: %s", e$message))
  })

  # 8e. Calibration Plot
  cal_path <- file.path(output_dir, "tcr_vs_tcr_hla_calibration.pdf")
  tryCatch({
    model_cols <- get_colors("model", cfg)
    tcr_color <- unname(model_cols["Network-Only"])
    combined_color <- unname(model_cols["Combined"])
    if (is.null(tcr_color) || is.na(tcr_color)) tcr_color <- "#0072B2"
    if (is.null(combined_color) || is.na(combined_color)) combined_color <- "#D55E00"

    # Create calibration data (bin predictions and compare to observed rate)
    make_calibration <- function(preds_df, model_name, n_bins = 5) {
      preds_df$y_true <- as.integer(preds_df$outcome == "NonStable")
      preds_df$bin <- cut(preds_df$.pred_NonStable,
                           breaks = seq(0, 1, length.out = n_bins + 1),
                           include.lowest = TRUE)
      cal <- preds_df %>%
        dplyr::group_by(bin) %>%
        dplyr::summarise(
          mean_predicted = mean(.pred_NonStable, na.rm = TRUE),
          observed_rate = mean(y_true, na.rm = TRUE),
          n = dplyr::n(),
          .groups = "drop"
        ) %>%
        dplyr::mutate(model = model_name)
      cal
    }

    tcr_cal <- make_calibration(tcr_only_matched$predictions, "TCR-only")
    comb_cal <- make_calibration(combined_model$predictions, "TCR+HLA")
    cal_parts <- list(tcr_cal, comb_cal)
    cal_color_vals <- c("TCR-only" = tcr_color, "TCR+HLA" = combined_color)

    # Add HLA-only calibration if available
    if (!is.null(hla_only_model) && !is.null(hla_only_model$predictions)) {
      hla_only_color <- unname(model_cols["HLA-Only"])
      if (is.null(hla_only_color) || is.na(hla_only_color)) hla_only_color <- "#E69F00"
      hla_cal <- make_calibration(hla_only_model$predictions, "HLA-only")
      cal_parts <- list(tcr_cal, hla_cal, comb_cal)
      cal_color_vals <- c(cal_color_vals, "HLA-only" = hla_only_color)
    }

    cal_all <- do.call(rbind, cal_parts)

    p_cal <- ggplot2::ggplot(cal_all, ggplot2::aes(x = mean_predicted,
                                                      y = observed_rate,
                                                      color = model)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                            color = "grey50") +
      ggplot2::geom_point(ggplot2::aes(size = n), alpha = 0.8) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::scale_color_manual(values = cal_color_vals) +
      ggplot2::scale_size_continuous(range = c(2, 6), name = "Patients per bin") +
      ggplot2::labs(
        title = "Calibration Plot Comparison",
        subtitle = sprintf("Matched cohort (n=%d), %s, 5 bins", n_matched, cv_label),
        x = "Mean Predicted Probability",
        y = "Observed Event Rate",
        color = "Model"
      ) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_tcr()

    save_plot(cal_path, p_cal, width = 7, height = 6)
    results$figures$calibration <- cal_path
    log_message("    Created calibration plot")
  }, error = function(e) {
    log_warning(sprintf("    Calibration plot failed: %s", e$message))
  })

  # 8f. Predicted Probability Distribution (Beeswarm/Jitter)
  prob_dist_path <- file.path(output_dir, "tcr_vs_tcr_hla_pred_distributions.pdf")
  tryCatch({
    # Config uses "Reject" not "NonStable" — try both with NA guard
    outcome_cols <- get_colors("outcome", cfg)
    stable_color <- unname(outcome_cols["Stable"])
    nonstable_color <- unname(outcome_cols["NonStable"]) %||%
      unname(outcome_cols["Reject"])
    if (is.null(stable_color) || is.na(stable_color)) stable_color <- "#009E73"
    if (is.null(nonstable_color) || is.na(nonstable_color)) nonstable_color <- "#D55E00"

    tcr_pred_df <- tcr_only_matched$predictions %>%
      dplyr::mutate(model = "TCR-only")
    comb_pred_df <- combined_model$predictions %>%
      dplyr::mutate(model = "TCR+HLA")

    pred_parts <- list(
      tcr_pred_df[, c("outcome", ".pred_NonStable", "model")],
      comb_pred_df[, c("outcome", ".pred_NonStable", "model")]
    )

    # Include HLA-only model if available
    model_levels <- c("TCR-only", "HLA-only", "TCR+HLA")
    if (!is.null(hla_only_model) && !is.null(hla_only_model$predictions)) {
      hla_pred_df <- hla_only_model$predictions %>%
        dplyr::mutate(model = "HLA-only")
      pred_parts <- c(pred_parts, list(
        hla_pred_df[, c("outcome", ".pred_NonStable", "model")]
      ))
    } else {
      model_levels <- c("TCR-only", "TCR+HLA")
    }

    pred_all <- do.call(rbind, pred_parts)
    pred_all$model <- factor(pred_all$model, levels = model_levels)

    pred_all$outcome_label <- ifelse(pred_all$outcome == "NonStable",
                                      "Non-Stable", "Stable")
    pred_all$outcome_label <- factor(pred_all$outcome_label,
                                      levels = c("Stable", "Non-Stable"))
    outcome_colors_plot <- c("Stable" = stable_color, "Non-Stable" = nonstable_color)
    dodge_width <- 0.75

    p_dist <- ggplot2::ggplot(pred_all,
                               ggplot2::aes(x = model, y = .pred_NonStable,
                                             fill = outcome_label,
                                             color = outcome_label)) +
      ggplot2::geom_violin(position = ggplot2::position_dodge(width = dodge_width),
                            alpha = 0.2, draw_quantiles = c(0.5),
                            scale = "width", width = 0.7) +
      ggplot2::geom_boxplot(position = ggplot2::position_dodge(width = dodge_width),
                             width = 0.15, alpha = 0.4, outlier.shape = NA,
                             color = "grey30", show.legend = FALSE) +
      ggplot2::geom_point(position = ggplot2::position_jitterdodge(
                             jitter.width = 0.08, dodge.width = dodge_width),
                           size = 1.8, alpha = 0.6, shape = 16) +
      ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
      ggplot2::scale_fill_manual(values = outcome_colors_plot, name = "True Outcome") +
      ggplot2::scale_color_manual(values = outcome_colors_plot, name = "True Outcome") +
      ggplot2::labs(
        title = "Predicted Probability Distribution by Outcome",
        subtitle = sprintf("Matched cohort (n=%d), %s", n_matched, cv_label),
        x = "Model",
        y = "Predicted P(Non-Stable)"
      ) +
      ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      theme_tcr() +
      ggplot2::theme(legend.position = "bottom")

    save_plot(prob_dist_path, p_dist, width = 8, height = 6)
    results$figures$pred_distributions <- prob_dist_path
    log_message("    Created prediction distribution plot")
  }, error = function(e) {
    log_warning(sprintf("    Prediction distribution plot failed: %s", e$message))
  })

  # 8g. Feature Selection Stability (TCR elastic net + HLA logistic regression)
  feat_stability_path <- file.path(output_dir, "feature_selection_stability.pdf")
  tryCatch({
    if (length(tcr_fold_features) > 0 || length(hla_fold_coefs) > 0) {
      n_folds_total <- max(length(tcr_fold_features), length(hla_fold_coefs))

      # Count how often each TCR feature was selected across folds
      all_tcr_selected <- unlist(tcr_fold_features)
      tcr_freq <- table(factor(all_tcr_selected, levels = tcr_features))
      tcr_freq_df <- data.frame(
        feature = names(tcr_freq),
        n_folds_selected = as.integer(tcr_freq),
        pct_folds_selected = 100 * as.integer(tcr_freq) / n_folds_total,
        feature_type = "TCR",
        stringsAsFactors = FALSE
      )

      # Count how often each HLA feature had non-zero coefficient in logistic regression
      hla_selected_per_fold <- lapply(hla_fold_coefs, function(coefs) {
        selected_hla_features[coefs != 0]
      })
      all_hla_selected <- unlist(hla_selected_per_fold)
      hla_freq <- table(factor(all_hla_selected, levels = selected_hla_features))
      hla_freq_df <- data.frame(
        feature = names(hla_freq),
        n_folds_selected = as.integer(hla_freq),
        pct_folds_selected = 100 * as.integer(hla_freq) / n_folds_total,
        feature_type = "HLA",
        stringsAsFactors = FALSE
      )

      freq_df <- rbind(tcr_freq_df, hla_freq_df)

      feature_cols <- get_colors("feature", cfg)
      tcr_feat_color <- unname(feature_cols["TCR"])
      hla_feat_color <- unname(feature_cols["HLA"])
      if (is.null(tcr_feat_color) || is.na(tcr_feat_color)) tcr_feat_color <- "#0072B2"
      if (is.null(hla_feat_color) || is.na(hla_feat_color)) hla_feat_color <- "#E69F00"

      p_stab <- ggplot2::ggplot(freq_df,
                                  ggplot2::aes(x = reorder(feature, pct_folds_selected),
                                               y = pct_folds_selected,
                                               fill = feature_type)) +
        ggplot2::geom_col(alpha = 0.85) +
        ggplot2::geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
        ggplot2::scale_fill_manual(
          values = c("TCR" = tcr_feat_color, "HLA" = hla_feat_color),
          name = "Feature Type"
        ) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Feature Selection Stability Across CV Folds",
          subtitle = sprintf("Weighted Average Ensemble (%d folds, fixed a priori w=%.2f/%.2f)\nTCR: elastic net | HLA: logistic regression, features ranked inside each fold (%d stable)",
                              n_folds_total, best_weight, 1 - best_weight, length(selected_hla_features)),
          x = "Feature",
          y = "% of Folds Selected"
        ) +
        theme_tcr()

      save_plot(feat_stability_path, p_stab, width = 9, height = 6)
      results$figures$feature_stability <- feat_stability_path
      log_message("    Created feature selection stability plot")
    }
  }, error = function(e) {
    log_warning(sprintf("    Feature stability plot failed: %s", e$message))
  })

  # 8h. Model Performance Summary Table (visual)
  summary_path <- file.path(output_dir, "tcr_vs_tcr_hla_summary.pdf")
  tryCatch({
    model_cols <- get_colors("model", cfg)
    tcr_color <- unname(model_cols["Network-Only"])
    combined_color <- unname(model_cols["Combined"])
    hla_only_color <- unname(model_cols["HLA-Only"])
    if (is.null(tcr_color) || is.na(tcr_color)) tcr_color <- "#0072B2"
    if (is.null(combined_color) || is.na(combined_color)) combined_color <- "#D55E00"
    if (is.null(hla_only_color) || is.na(hla_only_color)) hla_only_color <- "#E69F00"

    bar_data <- data.frame(
      model = c("TCR-only", "TCR+HLA", if (!is.na(hla_only_auc)) "HLA-only"),
      auc = c(tcr_matched_auc, combined_auc, if (!is.na(hla_only_auc)) hla_only_auc),
      stringsAsFactors = FALSE
    )
    bar_data$model <- factor(bar_data$model,
                              levels = c("HLA-only", "TCR-only", "TCR+HLA"))
    bar_colors <- c("TCR-only" = tcr_color, "TCR+HLA" = combined_color,
                     "HLA-only" = hla_only_color)

    # Build subtitle with key stats
    sub_parts <- sprintf("Matched cohort (n=%d)", n_matched)
    if (!is.na(delong_result$p_value)) {
      sub_parts <- paste0(sub_parts, sprintf(" | DeLong p=%.3f", delong_result$p_value))
    }
    if (!is.null(results$statistics$permutation_test$p_value) &&
        !is.na(results$statistics$permutation_test$p_value)) {
      sub_parts <- paste0(sub_parts, sprintf(" | Perm p=%.3f",
                                              results$statistics$permutation_test$p_value))
    }

    p_summary <- ggplot2::ggplot(bar_data, ggplot2::aes(x = model, y = auc, fill = model)) +
      ggplot2::geom_col(alpha = 0.85, width = 0.6) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", auc)),
                          vjust = -0.5, size = 4.5, fontface = "bold") +
      ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
      ggplot2::scale_fill_manual(values = bar_colors) +
      ggplot2::scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2)) +
      ggplot2::labs(
        title = sprintf("Model Performance Comparison (%s AUC)", cv_label),
        subtitle = sub_parts,
        x = "Model",
        y = "AUC"
      ) +
      theme_tcr() +
      ggplot2::theme(legend.position = "none")

    save_plot(summary_path, p_summary, width = 7, height = 6)
    results$figures$summary <- summary_path
    log_message("    Created model comparison summary plot")
  }, error = function(e) {
    log_warning(sprintf("    Summary plot failed: %s", e$message))
  })

  # 8i. Ensemble Contribution Scatter (TCR pred vs Ensemble pred)
  ens_scatter_path <- file.path(output_dir, "ensemble_contribution_scatter.pdf")
  tryCatch({
    model_cols <- get_colors("model", cfg)
    # Config uses "Reject" not "NonStable" — try both with NA guard
    outcome_cols_i <- get_colors("outcome", cfg)
    stable_col_i <- unname(outcome_cols_i["Stable"])
    nonstable_col_i <- unname(outcome_cols_i["NonStable"]) %||%
      unname(outcome_cols_i["Reject"])
    if (is.null(stable_col_i) || is.na(stable_col_i)) stable_col_i <- "#0072B2"
    if (is.null(nonstable_col_i) || is.na(nonstable_col_i)) nonstable_col_i <- "#D55E00"

    scatter_df <- data.frame(
      tcr_pred = tcr_oof_preds,
      ensemble_pred = ensemble_oof_preds,
      outcome = combined_data[[outcome_var]],
      stringsAsFactors = FALSE
    )
    scatter_df <- scatter_df[!is.na(scatter_df$tcr_pred) &
                              !is.na(scatter_df$ensemble_pred), ]

    if (nrow(scatter_df) > 0) {
      p_ens_scatter <- ggplot2::ggplot(scatter_df,
                                        ggplot2::aes(x = tcr_pred, y = ensemble_pred,
                                                      color = outcome)) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                              color = "grey50", linewidth = 0.5) +
        ggplot2::geom_point(size = 3, alpha = 0.7) +
        ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted",
                            color = "grey70", linewidth = 0.3) +
        ggplot2::geom_vline(xintercept = 0.5, linetype = "dotted",
                            color = "grey70", linewidth = 0.3) +
        ggplot2::scale_color_manual(
          values = c("Stable" = stable_col_i, "NonStable" = nonstable_col_i),
          labels = c("Stable" = "Stable", "NonStable" = "Non-Stable"),
          name = "True Outcome"
        ) +
        ggplot2::annotate("text", x = 0.15, y = 0.95,
                           label = "HLA increases\nprediction", size = 3,
                           color = "grey50", fontface = "italic") +
        ggplot2::annotate("text", x = 0.85, y = 0.05,
                           label = "HLA decreases\nprediction", size = 3,
                           color = "grey50", fontface = "italic") +
        ggplot2::labs(
          title = "Ensemble Contribution: Effect of HLA Features",
          subtitle = sprintf("Points on diagonal = HLA adds no contribution (fixed a priori w=%.2f/%.2f)\nn=%d patients",
                              best_weight, 1 - best_weight, nrow(scatter_df)),
          x = "TCR-only Prediction",
          y = "Ensemble Prediction (TCR + HLA)"
        ) +
        ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
        theme_tcr()

      save_plot(ens_scatter_path, p_ens_scatter, width = 7, height = 6.5)
      results$figures$ensemble_contribution_scatter <- ens_scatter_path
      log_message("    Created ensemble contribution scatter plot")
    }
  }, error = function(e) {
    log_warning(sprintf("    Ensemble contribution scatter plot failed: %s", e$message))
  })

  # 8j. HLA Coefficient Distribution Across CV Folds
  hla_coef_path <- file.path(output_dir, "hla_coefficient_distribution.pdf")
  tryCatch({
    if (length(hla_fold_coefs) > 0) {
      coef_matrix <- do.call(rbind, hla_fold_coefs)
      coef_means <- colMeans(coef_matrix, na.rm = TRUE)
      coef_sds <- apply(coef_matrix, 2, sd, na.rm = TRUE)
      coef_df <- data.frame(
        feature = selected_hla_features,
        mean_coef = coef_means,
        sd_coef = coef_sds,
        stringsAsFactors = FALSE
      )
      # Clean feature names
      coef_df$feature_clean <- gsub("_", " ", coef_df$feature)
      coef_df <- coef_df[order(abs(coef_df$mean_coef), decreasing = TRUE), ]
      coef_df$feature_clean <- factor(coef_df$feature_clean,
                                        levels = coef_df$feature_clean)
      coef_df$direction <- ifelse(coef_df$mean_coef > 0, "Positive", "Negative")

      p_hla_coef <- ggplot2::ggplot(coef_df,
                                      ggplot2::aes(x = feature_clean, y = mean_coef,
                                                    fill = direction)) +
        ggplot2::geom_col(alpha = 0.85, width = 0.6) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = mean_coef - sd_coef,
                        ymax = mean_coef + sd_coef),
          width = 0.2, linewidth = 0.5
        ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "solid",
                            color = "grey30") +
        ggplot2::scale_fill_manual(
          values = c("Positive" = "#D55E00", "Negative" = "#0072B2"),
          name = "Direction"
        ) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "HLA Feature Coefficients (Logistic Regression)",
          subtitle = sprintf("Mean ± SD across %d CV folds\nNote: ensemble weight fixed a priori at w=%.2f → HLA contribution weighted at %.0f%%",
                              length(hla_fold_coefs), best_weight, (1 - best_weight) * 100),
          x = "HLA Feature",
          y = "Coefficient (log-odds)"
        ) +
        theme_tcr()

      # Also create a violin/box version showing fold-level distribution
      coef_long <- data.frame(
        fold = rep(seq_along(hla_fold_coefs), each = length(selected_hla_features)),
        feature = rep(selected_hla_features, times = length(hla_fold_coefs)),
        coefficient = as.vector(t(coef_matrix)),
        stringsAsFactors = FALSE
      )
      coef_long$feature_clean <- gsub("_", " ", coef_long$feature)
      coef_long$feature_clean <- factor(coef_long$feature_clean,
                                          levels = levels(coef_df$feature_clean))

      p_hla_coef_violin <- ggplot2::ggplot(coef_long,
                                            ggplot2::aes(x = feature_clean,
                                                          y = coefficient)) +
        ggplot2::geom_violin(fill = "#E69F00", alpha = 0.3) +
        ggplot2::geom_boxplot(width = 0.15, fill = "#E69F00", alpha = 0.5,
                               outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.05, size = 0.8, alpha = 0.3) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                            color = "grey50") +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "HLA Coefficient Distribution Across CV Folds",
          subtitle = sprintf("%d folds, %d HLA features",
                              length(hla_fold_coefs), length(selected_hla_features)),
          x = "HLA Feature",
          y = "Coefficient (log-odds)"
        ) +
        theme_tcr()

      save_plot(hla_coef_path, p_hla_coef, width = 7, height = 5)
      results$figures$hla_coefficient_plot <- hla_coef_path

      # Save violin version too
      hla_coef_violin_path <- file.path(output_dir, "hla_coefficient_violin.pdf")
      save_plot(hla_coef_violin_path, p_hla_coef_violin, width = 7, height = 5)
      results$figures$hla_coefficient_violin <- hla_coef_violin_path

      log_message(sprintf("    Created HLA coefficient plots (%d features, %d folds)",
                          length(selected_hla_features), length(hla_fold_coefs)))
    }
  }, error = function(e) {
    log_warning(sprintf("    HLA coefficient distribution plot failed: %s", e$message))
  })

  # 8k. Confusion Matrices — individual plots (TCR-only, HLA-only, TCR+HLA)
  tryCatch({
    build_cm <- function(pred_df, model_name, threshold = 0.5) {
      pred_df$pred_class <- ifelse(pred_df$.pred_NonStable >= threshold,
                                    "Non-Stable", "Stable")
      pred_df$true_class <- ifelse(pred_df$outcome == "NonStable",
                                    "Non-Stable", "Stable")
      cm_table <- table(
        Predicted = factor(pred_df$pred_class, levels = c("Stable", "Non-Stable")),
        Actual = factor(pred_df$true_class, levels = c("Stable", "Non-Stable"))
      )
      cm_df <- as.data.frame(cm_table)
      names(cm_df) <- c("Predicted", "Actual", "Count")
      tp <- cm_table["Non-Stable", "Non-Stable"]
      tn <- cm_table["Stable", "Stable"]
      fp <- cm_table["Non-Stable", "Stable"]
      fn <- cm_table["Stable", "Non-Stable"]
      sensitivity <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
      specificity <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
      ppv <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
      npv <- if ((tn + fn) > 0) tn / (tn + fn) else NA_real_
      accuracy <- (tp + tn) / sum(cm_table)
      list(cm_df = cm_df, model = model_name,
           sensitivity = sensitivity, specificity = specificity,
           ppv = ppv, npv = npv, accuracy = accuracy,
           n = sum(cm_table))
    }

    plot_cm <- function(cm, file_path) {
      cm_df <- cm$cm_df
      cm_df$Label <- sprintf("%d\n(%.0f%%)", cm_df$Count,
                              100 * cm_df$Count / cm$n)
      metrics_text <- sprintf(
        "Sens=%.0f%%  Spec=%.0f%%  PPV=%.0f%%  NPV=%.0f%%  Acc=%.0f%%",
        cm$sensitivity * 100, cm$specificity * 100,
        cm$ppv * 100, cm$npv * 100, cm$accuracy * 100
      )
      p <- ggplot2::ggplot(cm_df, ggplot2::aes(x = Actual, y = Predicted)) +
        ggplot2::geom_tile(ggplot2::aes(fill = Count),
                            color = "white", linewidth = 2) +
        ggplot2::geom_text(ggplot2::aes(label = Label),
                            size = 6, fontface = "bold") +
        ggplot2::scale_fill_gradient(low = "white", high = "#0072B2",
                                      guide = "none") +
        ggplot2::scale_y_discrete(limits = rev(c("Stable", "Non-Stable"))) +
        ggplot2::labs(
          x = "Actual", y = "Predicted"
        ) +
        theme_tcr() +
        ggplot2::theme(
          panel.grid = ggplot2::element_blank(),
          axis.text = ggplot2::element_text(size = 11)
        )
      save_plot(file_path, p, width = 5.5, height = 5)
    }

    # TCR-only
    cm_tcr <- build_cm(tcr_only_matched$predictions, "TCR-only")
    cm_tcr_path <- file.path(output_dir, "confusion_matrix_tcr_only.pdf")
    plot_cm(cm_tcr, cm_tcr_path)
    results$figures$cm_tcr_only <- cm_tcr_path

    # HLA-only
    if (!is.null(hla_only_model) && !is.null(hla_only_model$predictions) &&
        !is.na(hla_only_auc)) {
      cm_hla <- build_cm(hla_only_model$predictions, "HLA-only")
      cm_hla_path <- file.path(output_dir, "confusion_matrix_hla_only.pdf")
      plot_cm(cm_hla, cm_hla_path)
      results$figures$cm_hla_only <- cm_hla_path
    }

    # TCR+HLA Ensemble
    cm_ens <- build_cm(combined_model$predictions, "TCR+HLA")
    cm_ens_path <- file.path(output_dir, "confusion_matrix_ensemble.pdf")
    plot_cm(cm_ens, cm_ens_path)
    results$figures$cm_ensemble <- cm_ens_path

    log_message("    Created individual confusion matrix plots")
  }, error = function(e) {
    log_warning(sprintf("    Confusion matrix plots failed: %s", e$message))
  })

  # ===========================================================================
  # 9. SAVE COMPARISON RESULTS
  # ===========================================================================
  comparison_output <- list(
    tcr_only_matched = list(
      model = "Elastic Net (glmnet)",
      auc = tcr_matched_auc,
      auc_rep_mean = results$tcr_only_auc_rep_mean,
      auc_rep_sd = results$tcr_only_auc_rep_sd,
      n_features = length(tcr_features),
      features = tcr_features,
      n_patients = n_matched
    ),
    tcr_only_full_cohort = list(
      model = tcr_model_name,
      auc = tcr_only_auc,
      note = "Original Step 6 AUC on full cohort (for reference)"
    ),
    hla_only = list(
      model = sprintf("Logistic Regression (features ranked inside each fold, %d stable)",
                      length(selected_hla_features)),
      auc = hla_only_auc,
      auc_rep_mean = results$hla_only_auc_rep_mean,
      auc_rep_sd = results$hla_only_auc_rep_sd,
      n_features = length(selected_hla_features),
      features = selected_hla_features,
      n_patients = n_matched
    ),
    tcr_hla_ensemble = list(
      model = sprintf("Weighted Average Ensemble (fixed a priori w=%.2f TCR + %.2f HLA)", best_weight, 1 - best_weight),
      auc = combined_auc,
      auc_rep_mean = results$combined_auc_rep_mean,
      auc_rep_sd = results$combined_auc_rep_sd,
      n_tcr_features = length(tcr_features),
      n_hla_features = length(selected_hla_features),
      tcr_features = tcr_features,
      hla_features = selected_hla_features,
      n_patients = n_matched,
      ensemble_weight = best_weight,
      ensemble_weight_source = "fixed_a_priori"
    ),
    comparison = list(
      auc_improvement = results$auc_improvement,
      auc_improvement_rep_mean = results$auc_improvement_rep_mean,
      delong_p_value = delong_result$p_value,
      delong_significant = results$delong_significant,
      permutation_p = results$statistics$permutation_test$p_value,
      permutation_p_tcr = results$permutation_p_tcr,
      permutation_p_hla = results$permutation_p_hla,
      permutation_p_ensemble = results$permutation_p_ensemble,
      ensemble_identical_to_tcr = results$ensemble_identical_to_tcr,
      perfect_separation = perfect_separation,
      method = "Weighted Average Ensemble, fixed a priori weight, label permutation + DeLong",
      cv_scheme = results$cv_scheme,
      cv_k = results$cv_k,
      cv_reps = results$cv_reps,
      ensemble_weight = best_weight
    ),
    univariate_hla = univariate_results,
    hla_univariate_verdict = hla_univariate_verdict,
    permutation_test = results$statistics$permutation_test,
    orientation = list(
      cached_step6 = results$statistics$cached_tcr_orientation,
      tcr = results$statistics$orientation_tcr,
      hla = results$statistics$orientation_hla,
      ensemble = results$statistics$orientation_ensemble
    )
  )

  saveRDS(comparison_output, file.path(summary_dir, "tcr_hla_model_comparison.rds"))

  perm_p_val <- if (!is.null(results$statistics$permutation_test$p_value)) {
    results$statistics$permutation_test$p_value
  } else NA_real_

  summary_df <- tibble::tibble(
    model = c("TCR-only (matched)", "HLA-only", "Ensemble (TCR+HLA)"),
    algorithm = c("Elastic Net (alpha=0.5, lambda.min)",
                  sprintf("Logistic Regression (in-fold ranking, %d stable)", length(selected_hla_features)),
                  sprintf("Weighted Average (fixed a priori w=%.2f/%.2f)", best_weight, 1 - best_weight)),
    n_patients = rep(n_matched, 3),
    cv_scheme = rep(results$cv_scheme %||% NA_character_, 3),
    cv_auc = c(tcr_matched_auc, hla_only_auc, combined_auc),
    cv_auc_rep_mean = c(results$tcr_only_auc_rep_mean,
                        results$hla_only_auc_rep_mean,
                        results$combined_auc_rep_mean),
    cv_auc_rep_sd = c(results$tcr_only_auc_rep_sd,
                      results$hla_only_auc_rep_sd,
                      results$combined_auc_rep_sd),
    permuted_null_mean = c(perm_tcr_summary$null_mean,
                           perm_hla_summary$null_mean,
                           perm_ens_summary$null_mean),
    permuted_null_sd = c(perm_tcr_summary$null_sd,
                         perm_hla_summary$null_sd,
                         perm_ens_summary$null_sd),
    permutation_p_vs_own_null = c(perm_tcr_summary$p_value,
                                  perm_hla_summary$p_value,
                                  perm_ens_summary$p_value),
    n_features = c(length(tcr_features), length(selected_hla_features),
                   length(tcr_features) + length(selected_hla_features)),
    n_hla_features = c(0, length(selected_hla_features), length(selected_hla_features)),
    hla_features = c("", paste(selected_hla_features, collapse = ", "),
                      paste(selected_hla_features, collapse = ", ")),
    delong_p = c(NA_real_, NA_real_, delong_result$p_value),
    permutation_p = c(NA_real_, NA_real_, perm_p_val),
    near_perfect_separation = rep(perfect_separation, 3)
  )
  readr::write_csv(summary_df, file.path(summary_dir, "tcr_hla_model_comparison.csv"))

  # The headline claim. It rests on the univariate tests, not on the ensemble
  # arithmetic, and the discrimination numbers are reported against their own
  # permuted nulls so a value below its null cannot be read as performance.
  log_message("  ---- TCR + HLA conclusion ----")
  log_message(sprintf("    %s", hla_univariate_verdict$conclusion %||% "univariate verdict unavailable"))
  log_message(sprintf("    TCR-only  per-repeat mean AUC %.4f (sd %.4f) vs permuted null %.4f",
                      results$tcr_only_auc_rep_mean, results$tcr_only_auc_rep_sd,
                      perm_tcr_summary$null_mean))
  log_message(sprintf("    HLA-only  per-repeat mean AUC %.4f (sd %.4f) vs permuted null %.4f",
                      results$hla_only_auc_rep_mean, results$hla_only_auc_rep_sd,
                      perm_hla_summary$null_mean))
  log_message(sprintf("    Ensemble  per-repeat mean AUC %.4f (sd %.4f) vs permuted null %.4f",
                      results$combined_auc_rep_mean, results$combined_auc_rep_sd,
                      perm_ens_summary$null_mean))
  log_message("  TCR + HLA model comparison completed")

  results
}


#' Train model with LOPO-CV using Elastic Net (glmnet)
#'
#' Trains an Elastic Net model using Leave-One-Patient-Out cross-validation.
#'
#' @param data Patient-level data with features
#' @param features Vector of feature names
#' @param outcome Outcome variable name
#' @return List with AUC, predictions, coefficients, and model details
#' @noRd
# UNREFERENCED. No caller anywhere in the repo. Kept in place, but it still
# carries the contaminated pattern: single-patient hold-out plus whole-cohort
# handling. Do not revive it without the S1/S2 repairs applied above.
train_combined_model_lopo <- function(data, features, outcome) {

  set.seed(HLA_ANALYSIS_SEED)

  log_message(sprintf("    Using Elastic Net (glmnet) with %d features", length(features)))

  # Prepare feature matrix
  X <- as.matrix(data[, features, drop = FALSE])
  y <- as.integer(data[[outcome]] == "NonStable")  # 1 = NonStable, 0 = Stable
  sample_ids <- data$sample_id

  n_samples <- nrow(X)
  n_features <- ncol(X)

  log_message(sprintf("    Training with %d samples, %d features", n_samples, n_features))
  log_message(sprintf("    Features: %s", paste(features, collapse = ", ")))

  # Handle NAs globally first
  for (j in 1:ncol(X)) {
    if (any(is.na(X[, j]))) {
      med_val <- median(X[, j], na.rm = TRUE)
      if (!is.na(med_val)) {
        X[is.na(X[, j]), j] <- med_val
      } else {
        X[is.na(X[, j]), j] <- 0
      }
    }
  }

  # Initialize prediction storage
  cv_predictions <- numeric(n_samples)
  cv_predictions[] <- NA
  cv_fold_features <- list()  # Track selected features per fold

  # LOPO cross-validation with Elastic Net
  for (i in 1:n_samples) {
    train_idx <- setdiff(1:n_samples, i)
    X_train <- X[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    X_test <- X[i, , drop = FALSE]

    # Fit elastic net (alpha = 0.5 for elastic net balance)
    # Use deviance (not AUC) for lambda selection - more stable for small n
    # Use lambda.min (matching Step 6's approach)
    set.seed(HLA_ANALYSIS_SEED + i)
    fit <- tryCatch({
      glmnet::cv.glmnet(
        x = X_train,
        y = y_train,
        family = "binomial",
        alpha = 0.5,  # Elastic net (balance between L1 and L2)
        nfolds = min(5, length(y_train) - 1),
        type.measure = "deviance"
      )
    }, error = function(e) NULL)

    if (!is.null(fit)) {
      cv_predictions[i] <- predict(fit, newx = X_test,
                                    s = "lambda.min", type = "response")[1]

      # Track which features were selected (non-zero coefficients)
      coefs <- as.vector(coef(fit, s = "lambda.min"))[-1]  # Exclude intercept
      selected_feats <- features[coefs != 0]
      cv_fold_features[[i]] <- selected_feats
    }
  }

  # Calculate AUC
  valid_idx <- !is.na(cv_predictions)
  if (sum(valid_idx) < 10) {
    log_warning("    Too many failed predictions")
    return(list(auc = NA, predictions = NULL))
  }

  roc_obj <- tryCatch({
    pROC::roc(y[valid_idx], cv_predictions[valid_idx], quiet = TRUE, direction = "<")
  }, error = function(e) NULL)

  if (is.null(roc_obj)) {
    return(list(auc = NA, predictions = NULL))
  }

  auc_val <- as.numeric(pROC::auc(roc_obj))
  auc_ci <- tryCatch(pROC::ci.auc(roc_obj), error = function(e) c(NA, NA, NA))

  log_message(sprintf("    AUC: %.3f (95%% CI: %.3f - %.3f)",
                      auc_val, auc_ci[1], auc_ci[3]))

  # Fit final model on all data for coefficient extraction
  final_model <- tryCatch({
    glmnet::cv.glmnet(
      x = X, y = y,
      family = "binomial",
      alpha = 0.5,
      nfolds = 5,
      type.measure = "deviance"
    )
  }, error = function(e) NULL)

  # Extract coefficients
  coefficients_df <- NULL
  if (!is.null(final_model)) {
    coefs <- as.matrix(coef(final_model, s = "lambda.min"))
    coefficients_df <- data.frame(
      feature = rownames(coefs),
      coefficient = as.vector(coefs),
      stringsAsFactors = FALSE
    ) %>%
      dplyr::filter(feature != "(Intercept)", coefficient != 0) %>%
      dplyr::arrange(dplyr::desc(abs(coefficient)))

    # Log HLA feature coefficients
    hla_coefs <- coefficients_df %>%
      dplyr::filter(feature %in% c("a_mismatches", "b_mismatches",
                                    "dr_mismatches", "recip_homozygous_count",
                                    "antigenic_load", "mismatch_diversity",
                                    "has_homozygous_donor_mismatch",
                                    "donor_homozygous_count"))
    if (nrow(hla_coefs) > 0) {
      log_message("    HLA feature coefficients:")
      for (i in 1:nrow(hla_coefs)) {
        log_message(sprintf("      %s: %.4f", hla_coefs$feature[i], hla_coefs$coefficient[i]))
      }
    } else {
      log_message("    Note: No HLA features had non-zero coefficients in final model")
    }
  }

  # Feature selection frequency across folds
  if (length(cv_fold_features) > 0) {
    feature_freq <- table(unlist(cv_fold_features))
    feature_freq_df <- data.frame(
      feature = names(feature_freq),
      n_folds_selected = as.vector(feature_freq),
      pct_folds_selected = as.vector(feature_freq) / n_samples * 100,
      stringsAsFactors = FALSE
    ) %>%
      dplyr::arrange(dplyr::desc(n_folds_selected))

    log_message(sprintf("    Features selected in >50%% of folds: %d",
                        sum(feature_freq_df$pct_folds_selected > 50)))
  } else {
    feature_freq_df <- NULL
  }

  # Create predictions dataframe matching tidymodels format
  predictions_df <- data.frame(
    .row = 1:n_samples,
    sample_id = sample_ids,
    outcome = factor(ifelse(y == 1, "NonStable", "Stable"),
                     levels = c("Stable", "NonStable")),
    .pred_NonStable = cv_predictions,
    .pred_Stable = 1 - cv_predictions,
    stringsAsFactors = FALSE
  )

  list(
    auc = auc_val,
    auc_ci_lower = auc_ci[1],
    auc_ci_upper = auc_ci[3],
    predictions = predictions_df,
    roc = roc_obj,
    features = features,
    model_type = "Elastic Net (glmnet)",
    final_model = final_model,
    coefficients = coefficients_df,
    feature_selection_frequency = feature_freq_df
  )
}


#' Compare models using DeLong test with direct predictions
#'
#' @param tcr_predictions TCR-only CV predictions (tidymodels format)
#' @param combined_predictions TCR+HLA CV predictions dataframe
#' @param outcome_var Name of outcome variable
#' @return List with DeLong test results
#' @noRd
compare_models_delong_direct <- function(tcr_predictions, combined_predictions, outcome_var) {

  result <- list(
    p_value = NA,
    z_statistic = NA,
    roc_tcr = NULL,
    roc_combined = NULL
  )

  tryCatch({
    if (is.null(tcr_predictions) || is.null(combined_predictions)) {
      log_warning("    CV predictions not available for DeLong test")
      return(result)
    }

    # Align by row index
    tcr_preds <- tcr_predictions %>%
      dplyr::arrange(.row) %>%
      dplyr::distinct(.row, .keep_all = TRUE)

    combined_preds <- combined_predictions %>%
      dplyr::arrange(.row) %>%
      dplyr::distinct(.row, .keep_all = TRUE)

    # Get common rows
    common_rows <- intersect(tcr_preds$.row, combined_preds$.row)
    if (length(common_rows) < 20) {
      log_warning(sprintf("    Only %d common observations - DeLong test may be unreliable",
                          length(common_rows)))
    }

    tcr_aligned <- tcr_preds %>% dplyr::filter(.row %in% common_rows) %>% dplyr::arrange(.row)
    combined_aligned <- combined_preds %>% dplyr::filter(.row %in% common_rows) %>% dplyr::arrange(.row)

    # Determine outcome column
    outcome_col <- intersect(c("outcome", "Outcome", outcome_var), names(tcr_aligned))
    if (length(outcome_col) == 0) {
      factor_cols <- names(tcr_aligned)[sapply(tcr_aligned, is.factor)]
      outcome_col <- setdiff(factor_cols, c(".pred_class"))
    }
    outcome_col <- outcome_col[1]

    # Build ROC curves
    roc_tcr <- pROC::roc(
      tcr_aligned[[outcome_col]],
      tcr_aligned$.pred_NonStable,
      levels = c("Stable", "NonStable"),
      direction = "<",
      quiet = TRUE
    )

    roc_combined <- pROC::roc(
      combined_aligned$outcome,
      combined_aligned$.pred_NonStable,
      levels = c("Stable", "NonStable"),
      direction = "<",
      quiet = TRUE
    )

    # Run DeLong test
    delong_test <- pROC::roc.test(roc_tcr, roc_combined, method = "delong")

    result$p_value <- delong_test$p.value
    result$z_statistic <- delong_test$statistic
    result$roc_tcr <- roc_tcr
    result$roc_combined <- roc_combined

  }, error = function(e) {
    log_warning(sprintf("    DeLong test failed: %s", e$message))
  })

  result
}


#' Plot ROC comparison for TCR vs TCR+HLA
#'
#' @param tcr_predictions TCR-only CV predictions
#' @param combined_predictions Combined CV predictions
#' @param tcr_auc TCR-only AUC
#' @param combined_auc Combined AUC
#' @param delong_p DeLong test p-value
#' @param outcome_var Outcome variable name
#' @param output_path Output file path
#' @param cfg Configuration list
#' @noRd
# UNREFERENCED. No caller anywhere in the repo. It assumes the contaminated
# LOPO prediction vectors and is kept only so nothing silently breaks.
plot_tcr_hla_roc_comparison <- function(tcr_predictions, combined_predictions,
                                         tcr_auc, combined_auc, delong_p,
                                         outcome_var, output_path, cfg) {

  # Get colors from config
  model_colors <- get_colors("model", cfg)
  tcr_color <- unname(model_colors["Network-Only"]) %||% "#D55E00"
  combined_color <- unname(model_colors["Combined"]) %||% "#2C3E50"

  # Determine outcome column for TCR predictions
  outcome_col <- intersect(c("outcome", "Outcome", outcome_var), names(tcr_predictions))
  if (length(outcome_col) == 0) {
    factor_cols <- names(tcr_predictions)[sapply(tcr_predictions, is.factor)]
    outcome_col <- setdiff(factor_cols, c(".pred_class"))
  }
  outcome_col <- outcome_col[1]

  # Build ROC objects
  roc_tcr <- pROC::roc(tcr_predictions[[outcome_col]], tcr_predictions$.pred_NonStable,
                       levels = c("Stable", "NonStable"), direction = "<", quiet = TRUE)
  roc_combined <- pROC::roc(combined_predictions$outcome, combined_predictions$.pred_NonStable,
                             levels = c("Stable", "NonStable"), direction = "<", quiet = TRUE)

  # Create ROC dataframe for plotting
  roc_df <- rbind(
    data.frame(
      FPR = 1 - roc_tcr$specificities,
      TPR = roc_tcr$sensitivities,
      Model = sprintf("TCR-only (AUC = %.3f)", tcr_auc)
    ),
    data.frame(
      FPR = 1 - roc_combined$specificities,
      TPR = roc_combined$sensitivities,
      Model = sprintf("TCR+HLA (AUC = %.3f)", combined_auc)
    )
  )
  roc_df <- roc_df[order(roc_df$Model, roc_df$FPR, roc_df$TPR), ]

  # P-value annotation
  p_annotation <- if (!is.na(delong_p)) {
    sprintf("DeLong p = %.4f", delong_p)
  } else {
    "DeLong test N/A"
  }

  # Create plot
  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = FPR, y = TPR, color = Model)) +
    ggplot2::geom_step(direction = "vh", linewidth = 1.2) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    ggplot2::scale_color_manual(values = setNames(c(tcr_color, combined_color),
                                                   unique(roc_df$Model))) +
    ggplot2::annotate("text", x = 0.75, y = 0.15, label = p_annotation, size = 4) +
    ggplot2::labs(
      title = "TCR-only vs TCR+HLA Combined Model",
      subtitle = "Leave-One-Patient-Out Cross-Validation",
      x = "False Positive Rate (1 - Specificity)",
      y = "True Positive Rate (Sensitivity)",
      color = "Model"
    ) +
    theme_tcr() +
    ggplot2::theme(
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold")
    )

  # Save
  save_plot(output_path, p, width = 8, height = 6)

  invisible(NULL)
}


#' Plot HLA feature contribution
#'
#' Shows the individual contribution of each HLA feature to the model.
#'
#' @param combined_results Results from combined model training
#' @param hla_features Vector of HLA feature names
#' @param output_path Output file path
#' @param cfg Configuration list
#' @noRd
plot_hla_feature_contribution <- function(combined_results, hla_features,
                                           output_path, cfg) {

  # Get colors
  hla_colors <- get_colors("hla_locus", cfg)
  default_color <- "#ff7f0e"

  # Map features to colors
  feature_color_map <- c(
    "total_mismatches" = hla_colors["total"] %||% default_color,
    "a_mismatches" = hla_colors["A"] %||% "#e41a1c",
    "b_mismatches" = hla_colors["B"] %||% "#377eb8",
    "dr_mismatches" = hla_colors["DR"] %||% "#4daf4a",
    "class_I_mismatches" = hla_colors["ClassI"] %||% "#984ea3",
    "class_II_mismatches" = hla_colors["ClassII"] %||% "#ff7f00",
    "recip_homozygous_count" = hla_colors["zygosity"] %||% "#a65628",
    "antigenic_load" = hla_colors["antigenic"] %||% "#e7298a",
    "mismatch_diversity" = hla_colors["diversity"] %||% "#66a61e",
    "has_homozygous_donor_mismatch" = hla_colors["donor_zyg"] %||% "#e6ab02",
    "donor_homozygous_count" = hla_colors["donor_zyg"] %||% "#e6ab02"
  )

  # Create feature descriptions
  feature_labels <- c(
    "total_mismatches" = "Total HLA Mismatches",
    "a_mismatches" = "HLA-A Mismatches",
    "b_mismatches" = "HLA-B Mismatches",
    "dr_mismatches" = "HLA-DR Mismatches",
    "class_I_mismatches" = "Class I Mismatches\n(A + B)",
    "class_II_mismatches" = "Class II Mismatches\n(DR + DQ)",
    "recip_homozygous_count" = "Recipient\nHomozygous Loci",
    "antigenic_load" = "Antigenic Load\n(Weighted Mismatches)",
    "mismatch_diversity" = "Mismatch Diversity\n(Loci with Mismatches)",
    "has_homozygous_donor_mismatch" = "Has Homozygous\nDonor Mismatch",
    "donor_homozygous_count" = "Donor Homozygous\nMismatch Count"
  )

  # Get actual features that were used
  used_hla_features <- intersect(hla_features, combined_results$features)

  if (length(used_hla_features) == 0) {
    log_warning("    No HLA features found in model")
    return(invisible(NULL))
  }

  # Create summary dataframe
  summary_df <- data.frame(
    feature = used_hla_features,
    label = sapply(used_hla_features, function(f) feature_labels[f] %||% f),
    color = sapply(used_hla_features, function(f) feature_color_map[f] %||% default_color),
    stringsAsFactors = FALSE
  )

  # Create a simple visualization showing which HLA features were included
  p <- ggplot2::ggplot(summary_df, ggplot2::aes(x = 1, y = reorder(label, seq_along(label)),
                                                  fill = feature)) +
    ggplot2::geom_tile(width = 0.8, height = 0.8, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = feature), hjust = 0.5, size = 3.5) +
    ggplot2::scale_fill_manual(values = setNames(summary_df$color, summary_df$feature)) +
    ggplot2::labs(
      title = "HLA Features in Ensemble",
      subtitle = sprintf("%d HLA features in logistic regression sub-model", length(used_hla_features)),
      x = NULL,
      y = NULL
    ) +
    theme_tcr() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold")
    )

  # Save
  save_plot(output_path, p, width = 6, height = 4)

  invisible(NULL)
}


#' Plot model comparison summary
#'
#' @param tcr_only_auc TCR-only model AUC
#' @param combined_auc Combined model AUC
#' @param tcr_model TCR model algorithm name
#' @param combined_model Combined model algorithm name
#' @param hla_features HLA features added
#' @param delong_p DeLong test p-value
#' @param output_path Output file path
#' @param cfg Configuration list
#' @noRd
# UNREFERENCED. No caller anywhere in the repo. It assumes the contaminated
# LOPO AUCs and is kept only so nothing silently breaks.
plot_model_comparison_summary <- function(tcr_only_auc, combined_auc,
                                           tcr_model, combined_model,
                                           hla_features, delong_p,
                                           output_path, cfg) {

  # Get colors
  model_colors <- get_colors("model", cfg)
  tcr_color <- unname(model_colors["Network-Only"]) %||% "#D55E00"
  combined_color <- unname(model_colors["Combined"]) %||% "#2C3E50"

  # Create summary dataframe
  summary_df <- data.frame(
    Model = c("TCR-only", "TCR + HLA"),
    AUC = c(tcr_only_auc, combined_auc),
    Algorithm = c(tcr_model, combined_model)
  )

  # AUC improvement
  improvement <- combined_auc - tcr_only_auc
  improvement_pct <- (improvement / tcr_only_auc) * 100

  # Significance annotation
  sig_label <- if (!is.na(delong_p)) {
    if (delong_p < 0.001) "p < 0.001 ***"
    else if (delong_p < 0.01) sprintf("p = %.3f **", delong_p)
    else if (delong_p < 0.05) sprintf("p = %.3f *", delong_p)
    else sprintf("p = %.3f (ns)", delong_p)
  } else {
    "DeLong test N/A"
  }

  # Create bar plot
  p1 <- ggplot2::ggplot(summary_df, ggplot2::aes(x = Model, y = AUC, fill = Model)) +
    ggplot2::geom_col(alpha = 0.8, width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", AUC)),
                       vjust = -0.5, size = 5, fontface = "bold") +
    ggplot2::scale_fill_manual(values = c("TCR-only" = tcr_color, "TCR + HLA" = combined_color)) +
    ggplot2::ylim(0, max(combined_auc, tcr_only_auc) * 1.15) +
    ggplot2::labs(
      title = "Model Performance Comparison",
      y = "Cross-Validated AUC",
      x = NULL
    ) +
    theme_tcr() +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold")
    )

  # Add annotation with improvement and significance
  annotation_text <- sprintf(
    "AUC Improvement: +%.3f (+%.1f%%)\n%s\nHLA Features Added: %d",
    improvement, improvement_pct, sig_label, length(hla_features)
  )

  p1 <- p1 + ggplot2::annotate(
    "text", x = 1.5, y = max(combined_auc, tcr_only_auc) * 1.08,
    label = annotation_text, size = 3.5, hjust = 0.5
  )

  # Save
  save_plot(output_path, p1, width = 6, height = 6)

  invisible(NULL)
}
