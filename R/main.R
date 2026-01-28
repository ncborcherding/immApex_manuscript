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
} else if (rstudioapi::isAvailable()) {
  dirname(rstudioapi::getSourceEditorContext()$path)
} else {
  "R"
}

setwd(substring(main_dir, 1, nchar(main_dir)-2))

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

# ==============================================================================
# SOURCE ALL ANALYSIS MODULES
# ==============================================================================

cat("Loading analysis modules...\n")

analysis_files <- list.files(
  file.path(main_dir, "analyses"),
  pattern = "\\.R$",
  full.names = TRUE
)

for (f in sort(analysis_files)) {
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
    "visualizations", # 07: Visualizations
    "hla",          # HLA-specific analysis
    "clinical",     # Clinical monitoring
    "biology"       # Biological analyses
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

    results$statistics <- run_statistics(cfg, results$unify$unified_df, run_sensitivity = TRUE)
  }

  # ==========================================================================
  # STEP 6: PREDICTIVE MODELING
  # ==========================================================================

  if ("predictions" %in% run_steps) {
    log_message("")
    log_message("STEP 6: PREDICTIVE MODELING")
    log_message("---------------------------")

    unified_df <- get_unified_df(results, cfg)

    results$predictions <- run_predictions(cfg, unified_df)
  }

  # ==========================================================================
  # STEP 7: VISUALIZATIONS
  # ==========================================================================

  if ("visualizations" %in% run_steps) {
    log_message("")
    log_message("STEP 7: VISUALIZATIONS")
    log_message("----------------------")

    unified_df <- get_unified_df(results, cfg)

    # Get statistics results if available
    stat_results <- if (!is.null(results$statistics)) {
      results$statistics
    } else {
      stats_cache <- file.path(cfg$paths$summary_dir, "statistical_results.rds")
      if (file.exists(stats_cache)) readRDS(stats_cache) else NULL
    }

    # Run standard visualizations
    results$visualizations <- run_visualizations(cfg, unified_df, stat_results)

    # Run extended comprehensive visualizations
    log_message("Running extended visualizations...")
    results$extended_visualizations <- run_extended_visualizations(cfg, unified_df, stat_results)
  }

  # ==========================================================================
  # HLA-SPECIFIC ANALYSIS
  # ==========================================================================

  if ("hla" %in% run_steps) {
    log_message("")
    log_message("HLA-SPECIFIC ANALYSIS")
    log_message("---------------------")

    unified_df <- get_unified_df(results, cfg)

    results$hla <- run_hla_analysis(cfg, unified_df)
  }

  # ==========================================================================
  # CLINICAL MONITORING
  # ==========================================================================

  if ("clinical" %in% run_steps) {
    log_message("")
    log_message("CLINICAL MONITORING")
    log_message("-------------------")

    unified_df <- get_unified_df(results, cfg)

    # Get overlap results if available
    overlap_results <- if (!is.null(results$unify$overlap_results)) {
      results$unify$overlap_results
    } else {
      overlap_cache <- file.path(cfg$paths$summary_dir, "tissue_overlap.csv")
      if (file.exists(overlap_cache)) readr::read_csv(overlap_cache, show_col_types = FALSE) else NULL
    }

    results$clinical <- run_clinical_monitoring(unified_df, overlap_results, cfg)
  }

  # ==========================================================================
  # BIOLOGICAL ANALYSES
  # ==========================================================================

  if ("biology" %in% run_steps) {
    log_message("")
    log_message("BIOLOGICAL ANALYSES")
    log_message("-------------------")

    unified_df <- results$unify$unified_df

    # Get node metrics if available (check multiple possible locations)
    node_metrics <- NULL
    node_cache_paths <- c(
      file.path(cfg$paths$processed_dir, "Metrics", "node_level_metrics.rds"),
      file.path(cfg$paths$data_dir, "node_metrics.rds"),
      file.path(cfg$paths$data_dir, "node_level_metrics.rds")
    )
    for (node_path in node_cache_paths) {
      if (file.exists(node_path)) {
        log_message(sprintf("Loading node metrics from: %s", node_path))
        node_metrics <- readRDS(node_path)
        break
      }
    }
    if (is.null(node_metrics)) {
      log_message("WARNING: No node_metrics found. Run 'quantify' step to generate them.")
      log_message(sprintf("  Searched: %s", paste(node_cache_paths, collapse = ", ")))
    }

    # Get HLA data if available
    hla_data <- tryCatch({
      readxl::read_excel(cfg$paths$supplemental_xlsx) %>%
        janitor::clean_names()
    }, error = function(e) NULL)

    results$biology <- run_biological_analysis(
      node_metrics = node_metrics,
      unified_df = unified_df,
      hla_data = hla_data,
      cfg = cfg
    )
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

#' Run only extended analyses (HLA, clinical, biological)
#' @param config_path Path to configuration file
#' @return Analysis results
run_extended_analyses <- function(config_path = "config/config.yml") {
  run_pipeline(config_path, steps = c("hla", "clinical", "biology"))
}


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
  cat("  import        - Import and preprocess TCR repertoire files\n")
  cat("  networks      - Build stratified networks (per patient-timepoint-tissue)\n")
  cat("  quantify      - Calculate network metrics (30+ features)\n")
  cat("  unify         - Create unified analysis dataframe + tissue overlap\n")
  cat("  statistics    - Run statistical comparisons + sensitivity analysis\n")
  cat("  predictions   - Train predictive models (elastic net, CV-validated)\n")
  cat("  visualizations - Generate comprehensive visualizations\n")
  cat("  hla           - HLA allele-specific analysis (size-adjusted)\n")
  cat("  clinical      - Clinical monitoring analyses (EPV-limited, CV-validated)\n")
  cat("  biology       - Biological analyses (V-gene, CDR3, public TCRs)\n")
  cat("\n")
  cat("Usage examples:\n")
  cat("  run_pipeline('config/config.yml')                      # All steps\n")
  cat("  run_pipeline('config/config.yml', steps = c('import', 'statistics'))\n")
  cat("  run_extended_analyses('config/config.yml')             # HLA + clinical + biology\n")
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
cat("  run_extended_analyses()  - Extended analyses (HLA, clinical, biology)\n")
cat("  list_steps()             - Show available pipeline steps\n")
cat("\n")
