# ==============================================================================
# TCR NETWORK ANALYSIS PIPELINE - MAIN ORCHESTRATION SCRIPT
# ==============================================================================
#
# This is the single entry point for the TCR network analysis pipeline.
# It sources all modules and provides clean interfaces to run analyses.
#
# Usage:
#   source("R/main.R")
#   results <- run_pipeline("config/config.yml")
#
#   # Or run specific steps:
#   results <- run_pipeline("config/config.yml", steps = c("import", "networks", "statistics"))
#
# ==============================================================================

cat("================================================================\n")
cat("TCR Network Analysis Pipeline\n")
cat("================================================================\n")

# ==============================================================================
# SOURCE CORE UTILITIES FIRST
# ==============================================================================

# Get the directory where main.R is located
main_dir <- if (exists("ofile") && !is.null(ofile)) {
  dirname(ofile)
} else if (rstudioapi::isAvailable() && !is.null(rstudioapi::getSourceEditorContext()$path)) {
  dirname(rstudioapi::getSourceEditorContext()$path)
} else {
  "R"
}

# Set working directory to project root (parent of R directory)
# Only change if not already in correct location
project_root <- if (main_dir == "R") {
  getwd()  # Assume already in project root
} else {
  dirname(main_dir)  # Go up one level from R/
}
if (dir.exists(project_root) && dir.exists(file.path(project_root, "R"))) {
  setwd(project_root)
}

# Source core utilities
cat("Loading core utilities...\n")
source(file.path(main_dir, "core", "utils.R"))

# Loading the required packages
load_required_packages()

# ==============================================================================
# SOURCE ALL PIPELINE MODULES
# ==============================================================================

cat("Loading pipeline modules...\n")

pipeline_files <- list.files(
  file.path(main_dir, "pipeline"),
  pattern = "\\.R$",
  full.names = TRUE
)

for (f in sort(pipeline_files)) {
  cat(sprintf("  Sourcing: %s\n", basename(f)))
  source(f)
}

cat("All modules loaded.\n")
cat("================================================================\n\n")

# ==============================================================================
# MAIN PIPELINE FUNCTION
# ==============================================================================

#' Run the TCR network analysis pipeline
#'
#' @param config_path Path to configuration YAML file
#' @param steps Character vector of steps to run, or "all" for complete pipeline
#'   Available steps: import, networks, quantify, unify, statistics,
#'   predictions, visualizations, hla, clinical, biology
#' @param force Logical; if TRUE, re-run steps even if cached results exist
#' @return List containing results from all executed steps
#'
#' @examples
#' # Run complete pipeline
#' results <- run_pipeline("config/config.yml")
#'
#' # Run specific steps
#' results <- run_pipeline("config/config.yml", steps = c("import", "statistics"))
#'
#' # Force re-run of all steps
#' results <- run_pipeline("config/config.yml", force = TRUE)
#'
run_pipeline <- function(
    config_path = "config/config.yml",
    steps = "all",
    force = FALSE
) {

  # ==========================================================================
  # LOAD CONFIGURATION
  # ==========================================================================

  log_message("================================================================")
  log_message("TCR NETWORK ANALYSIS PIPELINE")
  log_message("================================================================")

  cfg <- load_config(config_path)
  log_message(sprintf("Configuration loaded from: %s", config_path))

  # Create output directories
  for (dir_name in c("data_dir", "summary_dir", "viz_dir")) {
    if (!is.null(cfg$paths[[dir_name]])) {
      dir.create(cfg$paths[[dir_name]], recursive = TRUE, showWarnings = FALSE)
    }
  }

  # Define available steps and their order
  all_steps <- c(
    "import",       # 01: Data import
    "networks",     # 02: Network construction
    "quantify",     # 03: Metric calculation
    "unify",        # 04: Unified dataframe
    "statistics",   # 05: Statistical tests
    "predictions",  # 06: ML predictions
    "hla",          # 07: HLA analysis
    "visualizations" # 08: Visualizations
  )

  # Determine which steps to run
  if (identical(steps, "all")) {
    run_steps <- all_steps
  } else {
    run_steps <- intersect(steps, all_steps)
    unknown_steps <- setdiff(steps, all_steps)
    if (length(unknown_steps) > 0) {
      warning(sprintf("Unknown steps ignored: %s", paste(unknown_steps, collapse = ", ")))
    }
  }

  log_message(sprintf("Steps to run: %s", paste(run_steps, collapse = " -> ")))

  # ==========================================================================
  # INITIALIZE RESULTS CONTAINER
  # ==========================================================================

  results <- list(
    config = cfg,
    steps_run = run_steps,
    start_time = Sys.time()
  )

  # ==========================================================================
  # STEP 1: DATA IMPORT
  # ==========================================================================

  if ("import" %in% run_steps) {
    log_message("")
    log_message("STEP 1: DATA IMPORT")
    log_message("-------------------")
    results$import <- run_import(cfg, force = force)
  }

  # ==========================================================================
  # STEP 2: NETWORK CONSTRUCTION
  # ==========================================================================

  if ("networks" %in% run_steps) {
    log_message("")
    log_message("STEP 2: NETWORK CONSTRUCTION")
    log_message("----------------------------")

    if (is.null(results$import)) {
      # Try to load cached import results
      import_cache <- file.path(cfg$paths$data_dir, "import_results.rds")
      if (file.exists(import_cache)) {
        log_message("Loading cached import results...")
        results$import <- readRDS(import_cache)
      } else {
        stop("Network construction requires import results. Run 'import' step first.")
      }
    }

    results$networks <- run_networks(cfg, results$import, force = force)
  }

  # ==========================================================================
  # STEP 3: METRIC QUANTIFICATION
  # ==========================================================================

  if ("quantify" %in% run_steps) {
    log_message("")
    log_message("STEP 3: METRIC QUANTIFICATION")
    log_message("-----------------------------")

    if (is.null(results$networks)) {
      # Try to load cached network results
      network_cache <- file.path(cfg$paths$data_dir, "network_results.rds")
      if (file.exists(network_cache)) {
        log_message("Loading cached network results...")
        results$networks <- readRDS(network_cache)
      } else {
        stop("Quantification requires network results. Run 'networks' step first.")
      }
    }

    results$quantify <- run_quantify(cfg, results$networks, force = force)
  }

  # ==========================================================================
  # STEP 4: UNIFIED DATAFRAME
  # ==========================================================================

  if ("unify" %in% run_steps) {
    log_message("")
    log_message("STEP 4: UNIFIED DATAFRAME + TISSUE OVERLAP")
    log_message("------------------------------------------")

    if (is.null(results$import)) {
      import_cache <- file.path(cfg$paths$data_dir, "import_results.rds")
      if (file.exists(import_cache)) {
        results$import <- readRDS(import_cache)
      }
    }

    results$unify <- run_unify(cfg, results$import)
  }

  # ==========================================================================
  # STEP 5: STATISTICAL ANALYSIS
  # ==========================================================================

  if ("statistics" %in% run_steps) {
    log_message("")
    log_message("STEP 5: STATISTICAL ANALYSIS")
    log_message("----------------------------")

    unified_df <- get_unified_df(results, cfg)

    results$statistics <- run_statistics(cfg, unified_df, run_sensitivity = TRUE)
  }

  # ==========================================================================
  # STEP 6: PREDICTIVE MODELING
  # ==========================================================================
  #
  # Workflow:
  # 1. MODEL BENCHMARKING (PRIMARY): Compare RF, XGBoost, Elastic Net
  #    - Select best model type based on CV performance
  #    - Fine-tune best model with Bayesian optimization
  #    - Generate final ROC curves and evaluation
  #
  # 2. SIMPLE MODEL (LEGACY): Quick elastic net for comparison
  #
  # 3. ROBUSTNESS ANALYSIS: Test generalizability across subgroups
  # ==========================================================================

  if ("predictions" %in% run_steps) {
    log_message("")
    log_message("STEP 6: PREDICTIVE MODELING")
    log_message("---------------------------")

    unified_df <- get_unified_df(results, cfg)

    # =========================================================================
    # STEP 6a: MODEL BENCHMARKING (PRIMARY WORKFLOW)
    # This is the main prediction pipeline:
    # - Compares multiple model types (RF, XGBoost, Elastic Net)
    # - Selects best model based on CV-AUC
    # - Fine-tunes selected model with Bayesian optimization
    # - Generates final ROC, PR curves, and comprehensive evaluation
    # =========================================================================
    log_message("")
    log_message("STEP 6a: MODEL BENCHMARKING & SELECTION")
    log_message("---------------------------------------")
    results$benchmarking <- tryCatch({
      run_predictive_benchmarking(cfg, unified_df, hla_results = results$hla)
    }, error = function(e) {
      log_warning(sprintf("Model benchmarking failed: %s", e$message))
      list(status = "failed", reason = e$message)
    })

    # =========================================================================
    # STEP 6b: SIMPLE ELASTIC NET (LEGACY/COMPARISON)
    # Quick single-model approach for comparison with benchmarked model
    # =========================================================================
    log_message("")
    log_message("STEP 6b: SIMPLE ELASTIC NET (for comparison)")
    log_message("---------------------------------------------")
    results$predictions <- tryCatch({
      run_predictions(cfg, unified_df)
    }, error = function(e) {
      log_warning(sprintf("Simple prediction failed: %s", e$message))
      list(status = "failed", reason = e$message)
    })

    # =========================================================================
    # STEP 6c: ROBUSTNESS ANALYSIS
    # Test generalizability across induction therapy subgroups
    # =========================================================================
    log_message("")
    log_message("STEP 6c: ROBUSTNESS ANALYSIS")
    log_message("----------------------------")
    results$robustness <- tryCatch({
      run_robustness_analysis(cfg, unified_df)
    }, error = function(e) {
      log_warning(sprintf("Robustness analysis failed: %s", e$message))
      list(status = "failed", reason = e$message)
    })
  }

  # ==========================================================================
  # STEP 7: HLA ANALYSIS
  # ==========================================================================

  if ("hla" %in% run_steps) {
    log_message("")
    log_message("STEP 7: HLA MISMATCH ANALYSIS")
    log_message("-----------------------------")

    unified_df <- get_unified_df(results, cfg)

    # Get HLA data from import results
    hla_data <- NULL

    # First try from current results
    if (!is.null(results$import$metadata$hla_data)) {
      hla_data <- results$import$metadata$hla_data
    }

    # If not found, try loading from cache
    if (is.null(hla_data)) {
      import_cache <- file.path(cfg$paths$data_dir, "import_results.rds")
      if (file.exists(import_cache)) {
        log_message("Loading HLA data from cached import results...")
        import_results <- readRDS(import_cache)
        hla_data <- import_results$metadata$hla_data
      }
    }

    # If still not found, check if HLA columns are already in unified_df
    if (is.null(hla_data) && any(grepl("^(recip|donor)[ab]", names(unified_df)))) {
      log_message("Extracting HLA data from unified dataframe...")
      hla_cols <- c("sample_id", grep("^(recip|donor)", names(unified_df), value = TRUE),
                    grep("hla", names(unified_df), value = TRUE, ignore.case = TRUE))
      hla_cols <- intersect(hla_cols, names(unified_df))
      if (length(hla_cols) > 1) {
        hla_data <- unified_df %>%
          dplyr::select(dplyr::all_of(hla_cols)) %>%
          dplyr::distinct(sample_id, .keep_all = TRUE)
      }
    }

    if (!is.null(hla_data) && nrow(hla_data) > 0) {
      results$hla <- run_hla_analysis(cfg, unified_df, hla_data)

      # Run advanced HLA analysis (allele-specific, longitudinal mixed models)
      if (results$hla$status == "completed") {
        log_message("")
        log_message("STEP 7b: ADVANCED HLA ANALYSIS")
        log_message("------------------------------")
        results$hla_advanced <- tryCatch({
          run_hla_advanced_analysis(cfg, unified_df, results$hla)
        }, error = function(e) {
          log_warning(sprintf("Advanced HLA analysis failed: %s", e$message))
          list(status = "failed", reason = e$message)
        })

        # Evaluate HLA contribution to predictive model (if benchmarking was run)
        if (!is.null(results$benchmarking) && results$benchmarking$status == "completed") {
          log_message("")
          log_message("STEP 7c: HLA FEATURE CONTRIBUTION")
          log_message("----------------------------------")
          results$hla_contribution <- tryCatch({
            evaluate_hla_contribution(cfg, unified_df, results$hla, results$benchmarking)
          }, error = function(e) {
            log_warning(sprintf("HLA contribution evaluation failed: %s", e$message))
            list(status = "failed", reason = e$message)
          })
        }
      }
    } else {
      log_warning("HLA data not available - skipping HLA analysis")
      results$hla <- list(status = "skipped", reason = "No HLA data available")
    }
  }

  # ==========================================================================
  # STEP 8: VISUALIZATIONS
  # ==========================================================================

  if ("visualizations" %in% run_steps) {
    log_message("")
    log_message("STEP 8: VISUALIZATIONS")
    log_message("----------------------")

    unified_df <- get_unified_df(results, cfg)

    # Get statistics results if available
    stat_results <- if (!is.null(results$statistics)) {
      results$statistics
    } else {
      # Try possible cache locations
      stats_cache <- file.path(cfg$paths$summary_dir, "StatisticalTests", "all_statistical_tests.rds")
      if (file.exists(stats_cache)) {
        readRDS(stats_cache)
      } else NULL
    }

    # Get prediction results if available
    prediction_results <- if (!is.null(results$predictions)) {
      results$predictions
    } else {
      pred_cache <- file.path(cfg$paths$summary_dir, "PredictiveModels", "prediction_results.rds")
      if (file.exists(pred_cache)) readRDS(pred_cache) else NULL
    }

    # Run standard visualizations (with prediction results)
    results$visualizations <- run_visualizations(cfg, unified_df, stat_results, prediction_results)

    # Generate benchmarking visualizations (if available)
    if (!is.null(results$benchmarking) && results$benchmarking$status == "completed") {
      log_message("  Generating model benchmarking visualizations...")
      bench_viz_dir <- file.path(cfg$paths$viz_dir, "benchmarking")
      results$visualizations$benchmarking <- tryCatch({
        generate_benchmarking_figures(results$benchmarking, bench_viz_dir)
      }, error = function(e) {
        log_warning(sprintf("Benchmarking visualizations failed: %s", e$message))
        list()
      })
    }

    # Generate advanced HLA visualizations (if available)
    if (!is.null(results$hla_advanced) && results$hla_advanced$status == "completed") {
      log_message("  Generating advanced HLA visualizations...")
      hla_adv_viz_dir <- file.path(cfg$paths$viz_dir, "hla_analysis", "advanced_viz")
      results$visualizations$hla_advanced <- tryCatch({
        generate_advanced_hla_figures(
          results$hla,
          results$hla_advanced,
          results$hla_contribution,
          hla_adv_viz_dir
        )
      }, error = function(e) {
        log_warning(sprintf("Advanced HLA visualizations failed: %s", e$message))
        list()
      })
    }

  }

  # ==========================================================================
  # FINALIZE
  # ==========================================================================

  results$end_time <- Sys.time()
  results$duration <- difftime(results$end_time, results$start_time, units = "mins")

  log_message("")
  log_message("================================================================")
  log_message("PIPELINE COMPLETE")
  log_message(sprintf("Total time: %.1f minutes", as.numeric(results$duration)))
  log_message("================================================================")

  # Save complete results
  results_path <- file.path(cfg$paths$summary_dir, "complete_analysis_results.rds")
  saveRDS(results, results_path)
  log_message(sprintf("Results saved to: %s", results_path))

  return(invisible(results))
}


# ==============================================================================
# HELPER: GET UNIFIED DATAFRAME
# ==============================================================================

#' Get the unified dataframe from results or cache
#' @param results Pipeline results list
#' @param cfg Configuration list
#' @return Unified dataframe
get_unified_df <- function(results, cfg) {

  # First try from results
  if (!is.null(results$unify$unified_df)) {
    return(results$unify$unified_df)
  }

  # Then try cache
  unified_cache <- file.path(cfg$paths$summary_dir, "unified_graph_metrics.csv")
  if (file.exists(unified_cache)) {
    log_message("Loading cached unified dataframe...")
    df <- readr::read_csv(unified_cache, show_col_types = FALSE)

    # Ensure log_n_nodes exists
    if (!"log_n_nodes" %in% colnames(df) && "n_nodes" %in% colnames(df)) {
      df$log_n_nodes <- log(df$n_nodes + 1)
    }

    return(df)
  }

  stop("Unified dataframe not available. Run 'unify' step first.")
}


# ==============================================================================
# CONVENIENCE FUNCTIONS
# ==============================================================================

#' Run quick analysis (import + statistics + visualizations)
#' @param config_path Path to configuration file
#' @return Analysis results
run_quick_analysis <- function(config_path = "config/config.yml") {
  run_pipeline(config_path, steps = c("import", "unify", "statistics", "visualizations"))
}


#' Run complete analysis from scratch
#' @param config_path Path to configuration file
#' @return Analysis results
run_complete_analysis <- function(config_path = "config/config.yml") {
  run_pipeline(config_path, steps = "all", force = TRUE)
}


#' List available pipeline steps
#' @return Character vector of step names with descriptions
list_steps <- function() {
  cat("\nAvailable pipeline steps:\n")
  cat("-------------------------\n")
  cat("  import         - Import and preprocess TCR repertoire files\n")
  cat("  networks       - Build stratified networks (per patient-timepoint-tissue)\n")
  cat("  quantify       - Calculate network metrics (30+ features)\n")
  cat("  unify          - Create unified analysis dataframe + tissue overlap\n")
  cat("  statistics     - Run statistical comparisons + sensitivity analysis\n")
  cat("  predictions    - Train predictive models including:\n")
  cat("                   * Elastic net with LOOCV\n")
  cat("                   * Robustness analysis (induction-controlled)\n")
  cat("                   * Model benchmarking (RF, XGBoost, Elastic Net via tidymodels)\n")
  cat("                   * Bayesian hyperparameter optimization\n")
  cat("  hla            - HLA mismatch analysis including:\n")
  cat("                   * Zygosity effects on TCR diversity\n")
  cat("                   * Locus-specific mismatch effects\n")
  cat("                   * Advanced: Allele-specific analysis\n")
  cat("                   * Advanced: Longitudinal mixed-effects models\n")
  cat("                   * HLA feature contribution evaluation\n")
  cat("  visualizations - Generate comprehensive visualizations\n")
  cat("\n")
  cat("Usage examples:\n")
  cat("  run_pipeline('config/config.yml')                      # All steps\n")
  cat("  run_pipeline('config/config.yml', steps = c('import', 'statistics'))\n")
  cat("  run_pipeline('config/config.yml', steps = 'hla')       # HLA analysis only\n")
  cat("  run_quick_analysis('config/config.yml')                # Quick workflow\n")
  cat("\n")
}


# ==============================================================================
# PRINT STARTUP MESSAGE
# ==============================================================================

cat("\n")
cat("Pipeline ready. Available commands:\n")
cat("  run_pipeline()           - Run the complete analysis pipeline\n")
cat("  run_quick_analysis()     - Quick analysis (import -> stats -> viz)\n")
cat("  list_steps()             - Show available pipeline steps\n")
cat("\n")
