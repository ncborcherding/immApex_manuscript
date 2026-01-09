################################################################################
# MASTER EXECUTION SCRIPT
# TCR Network Analysis Pipeline - Complete Analysis Workflow
################################################################################

# Set working directory (adjust as needed)
# setwd("~/Documents/GitHub/immApex_manuscript")

# Source all analysis scripts
source("R/00_streamlined_import.R")      # Import & preprocessing
source("R/01_optimized_pipeline.R")      # Network analysis + enhancements
source("R/02_hla_specific_analysis.R")   # HLA-specific tests
source("R/04_clinical_monitoring.R")     # Clinical monitoring analyses
source("R/05_biological_analyses.R")     # Biological analyses
source("R/06_network_visualization.R")   # Publication network figures
source("R/07_size_diagnostic_figures.R") # Size normalization diagnostics

# Source utility functions
for(util_file in c("parallel_utils.R", "size_normalization.R",
                    "network_helpers.R", "statistical_helpers.R")) {
  util_path <- file.path("R/utils", util_file)
  if(file.exists(util_path)) source(util_path)
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(yaml)
  library(readxl)
})

################################################################################
# WRAPPER FUNCTIONS FOR COMPLETE ANALYSIS
################################################################################

#' Run complete analysis from start to finish
#' @param config_path Path to config.yml file
#' @param steps_to_run Either "all" or vector of step names to run
#' @param skip_existing Skip steps with existing output files
#' @return List containing all analysis results
run_complete_analysis <- function(config_path = "config/config.yml",
                                  steps_to_run = "all",
                                  skip_existing = TRUE) {
  
  message("╔════════════════════════════════════════════════════════╗")
  message("║   TCR NETWORK ANALYSIS - COMPLETE PIPELINE             ║")
  message("╚════════════════════════════════════════════════════════╝")
  
  # Load configuration
  cfg <- yaml::read_yaml(config_path)
  log_message(sprintf("Loaded config from: %s", config_path))
  
  # Create all output directories
  for(dir_path in c(cfg$paths$processed_dir, cfg$paths$viz_dir, cfg$paths$summary_dir)) {
    dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  }
  
  # Track results
  results <- list()
  
  # ========== STEP 1: Import and Preprocess Data ==========
  if(steps_to_run == "all" || "import" %in% steps_to_run) {
    
    log_message("\n[STEP 1/8] Importing and preprocessing repertoires...")
    import_results <- step01_unified_import(cfg)
    
    results$metadata <- import_results$meta
    results$repertoires <- import_results$rep_list
    
    # Generate QC report
    if(steps_to_run == "all" || "qc" %in% steps_to_run) {
      results$qc <- generate_import_qc(import_results, cfg)
    }
    
  } else {
    # Load cached data
    log_message("\n[STEP 1/8] Loading cached preprocessed data...")
    
    if(file.exists(file.path(cfg$paths$processed_dir, "integrated_metadata.rds"))) {
      meta_obj <- readRDS(file.path(cfg$paths$processed_dir, "integrated_metadata.rds"))
      results$metadata <- list(
        meta = meta_obj,
        drtc_meta = meta_obj %>% filter(assay == "DRTCs")
      )
    }
    
    if(file.exists(file.path(cfg$paths$processed_dir, "repertoire_list.rds"))) {
      results$repertoires <- readRDS(file.path(cfg$paths$processed_dir, "repertoire_list.rds"))
    }
  }
  
  # ========== STEP 2: Build Networks & Extract DRTC Labels ==========
  if(steps_to_run == "all" || "networks" %in% steps_to_run) {
    log_message("\n[STEP 2/8] Building stratified networks and extracting DRTC labels...")
    
    # This function builds networks for each patient-timepoint-tissue AND
    # extracts DRTC clone lists for network annotation
    results$drtc_clones <- step02_build_stratified_networks(
      cfg, 
      results$metadata, 
      results$repertoires
    )
    
    saveRDS(results$drtc_clones,
            file.path(cfg$paths$processed_dir, "drtc_clones.rds"))
    
  } else if(file.exists(file.path(cfg$paths$processed_dir, "drtc_clones.rds"))) {
    log_message("\n[STEP 2/8] Loading cached DRTC clone lists...")
    results$drtc_clones <- readRDS(file.path(cfg$paths$processed_dir, "drtc_clones.rds"))
  }
  
  # ========== STEP 3: Quantify Networks ==========
  if(steps_to_run == "all" || "quantify" %in% steps_to_run) {
    log_message("\n[STEP 3/8] Quantifying network metrics (with enhanced metrics)...")
    
    # DRTC labels are embedded in network objects (from step 2)
    step03_quantify_all_networks(cfg, results$drtc_clones)
  }
  
  # ========== STEP 4: Build Unified Dataframe ==========
  if(steps_to_run == "all" || "unify" %in% steps_to_run) {
    log_message("\n[STEP 4/8] Building unified analysis dataframe...")
    results$unified_df <- step04_build_unified_dataframe(cfg, results)
  } else if(file.exists(file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds"))) {
    results$unified_df <- readRDS(file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds"))
  }
  
  # ========== STEP 4b: Tissue Overlap Analysis ==========
  if(steps_to_run == "all" || "overlap" %in% steps_to_run) {
    log_message("\n[STEP 4b/8] Analyzing PBMC-Kidney clone overlap...")
    results$tissue_overlap <- tryCatch({
      step04b_tissue_overlap_analysis(cfg, results$unified_df)
    }, error = function(e) {
      log_message(sprintf("  Tissue overlap analysis skipped: %s", e$message))
      NULL
    })
  }
  
  # ========== STEP 5: Statistical Comparisons ==========
  if(steps_to_run == "all" || "statistics" %in% steps_to_run) {
    log_message("\n[STEP 5/8] Running statistical comparisons...")
    results$statistics <- step05_statistical_analysis(cfg, results$unified_df)
  }
  
  # ========== STEP 5b: Sensitivity Analysis ==========
  if(steps_to_run == "all" || "sensitivity" %in% steps_to_run) {
    log_message("\n[STEP 5b/8] Running sensitivity analysis...")
    results$sensitivity <- tryCatch({
      step05b_sensitivity_analysis(
        cfg, 
        results$unified_df,
        results$statistics
      )
    }, error = function(e) {
      log_message(sprintf("  Sensitivity analysis skipped: %s", e$message))
      NULL
    })
  }
  
  # ========== STEP 6: Visualizations ==========
  if(steps_to_run == "all" || "visualize" %in% steps_to_run) {
    log_message("\n[STEP 6/8] Creating visualizations...")
    viz_results <- step06_robust_visualization(
      cfg,
      results$unified_df,
      statistical_results = results$statistics,
      pred_results = results$predictions  # May be NULL if predict step hasn't run yet
    )
  }
  
  # ========== STEP 7: Predictive Modeling ==========
  if(steps_to_run == "all" || "predict" %in% steps_to_run) {
    log_message("\n[STEP 7/8] Running predictive modeling...")
    results$predictions <- tryCatch({
      step07_predictive_modeling(cfg, results$unified_df)
    }, error = function(e) {
      log_message(sprintf("  Predictive modeling failed: %s", e$message))
      NULL
    })
  }
  
  # ========== STEP 8: HLA-Specific Analysis ==========
  if(steps_to_run == "all" || "hla" %in% steps_to_run) {
    log_message("\n[STEP 8/11] Running HLA-specific analysis...")
    results$hla_analysis <- tryCatch({
      run_hla_specific_analysis(cfg, results$unified_df)
    }, error = function(e) {
      log_message(sprintf("  HLA analysis skipped: %s", e$message))
      NULL
    })
  }

  # ========== STEP 9: Clinical Monitoring Analysis ==========
  if(steps_to_run == "all" || "clinical" %in% steps_to_run) {
    log_message("\n[STEP 9/11] Running clinical monitoring analysis...")
    results$clinical_monitoring <- tryCatch({
      run_clinical_monitoring_analysis(
        results$unified_df,
        results$tissue_overlap,
        cfg
      )
    }, error = function(e) {
      log_message(sprintf("  Clinical monitoring analysis skipped: %s", e$message))
      NULL
    })
  }

  # ========== STEP 10: Biological Analyses ==========
  if(steps_to_run == "all" || "biology" %in% steps_to_run) {
    log_message("\n[STEP 10/11] Running biological analyses...")

    # Load node metrics if available
    node_metrics_path <- file.path(cfg$paths$processed_dir, "Metrics", "node_level_metrics.rds")
    node_metrics <- if(file.exists(node_metrics_path)) {
      readRDS(node_metrics_path)
    } else {
      NULL
    }

    # Load HLA data if available
    hla_data <- tryCatch({
      if(!is.null(cfg$paths$supplemental_xlsx) && file.exists(cfg$paths$supplemental_xlsx)) {
        readxl::read_xlsx(cfg$paths$supplemental_xlsx)
      } else {
        NULL
      }
    }, error = function(e) NULL)

    results$biological <- tryCatch({
      run_biological_analyses(
        node_metrics = node_metrics,
        unified_df = results$unified_df,
        hla_data = hla_data,
        repertoire_diversity = NULL,
        cfg = cfg
      )
    }, error = function(e) {
      log_message(sprintf("  Biological analyses skipped: %s", e$message))
      NULL
    })
  }

  # ========== STEP 11: Generate Final Report ==========
  if(steps_to_run == "all" || "report" %in% steps_to_run) {
    log_message("\n[STEP 11/11] Generating comprehensive summary report...")
    tryCatch({
      generate_final_report(cfg, results)
    }, error = function(e) {
      log_message(sprintf("  Report generation skipped: %s", e$message))
    })
  }
  
  log_message("\n╔════════════════════════════════════════════════════════╗")
  log_message("║   ANALYSIS COMPLETE!                                   ║")
  log_message("╚════════════════════════════════════════════════════════╝")
  
  # Print summary
  print_analysis_summary(cfg, results)
  
  # Save complete results object
  saveRDS(results, file.path(cfg$paths$summary_dir, "complete_analysis_results.rds"))
  
  invisible(results)
}

#' Run specific analysis steps
#' @param config_path Path to config.yml
#' @param steps Vector of step names: "import", "qc", "networks", "quantify",
#'              "unify", "overlap", "statistics", "sensitivity", "visualize",
#'              "predict", "hla", "clinical", "biology", "report"
run_selected_steps <- function(config_path = "config/config.yml",
                               steps = c("statistics", "visualize")) {
  run_complete_analysis(config_path, steps_to_run = steps)
}

#' Run new clinical and biological analyses only
#' @param config_path Path to config.yml
run_extended_analyses <- function(config_path = "config/config.yml") {
  run_complete_analysis(config_path,
                        steps_to_run = c("clinical", "biology", "report"))
}

#' Quick analysis - skip network building, just run stats and viz
run_quick_analysis <- function(config_path = "config/config.yml") {
  run_complete_analysis(config_path, 
                        steps_to_run = c("statistics", "sensitivity", "visualize", "predict"))
}

#' Print summary of analysis results
print_analysis_summary <- function(cfg, results) {
  
  cat("\n")
  cat("═══════════════════════════════════════════════════════════\n")
  cat("                    ANALYSIS SUMMARY                        \n")
  cat("═══════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$metadata)) {
    cat(sprintf("✓ Patients analyzed: %d\n", 
                n_distinct(results$metadata$meta$sample_id)))
    cat(sprintf("✓ Total samples: %d\n", 
                nrow(results$metadata$meta)))
    cat(sprintf("✓ DRTC samples: %d\n", 
                nrow(results$metadata$drtc_meta)))
  }
  
  if(!is.null(results$unified_df)) {
    cat(sprintf("✓ Networks quantified: %d\n", nrow(results$unified_df)))
    
    outcome_dist <- table(results$unified_df$status_3mo)
    cat("\n  Outcome distribution:\n")
    for(outcome in names(outcome_dist)) {
      cat(sprintf("    - %s: %d\n", outcome, outcome_dist[outcome]))
    }
  }
  
  if(!is.null(results$predictions)) {
    cat("\n✓ Predictive Model Performance:\n")
    if(!is.null(results$predictions$rf_performance)) {
      acc <- results$predictions$rf_performance$overall["Accuracy"]
      cat(sprintf("    Random Forest Accuracy: %.2f%%\n", acc * 100))
    }
    if(!is.null(results$predictions$auc_reject)) {
      cat(sprintf("    AUC (Reject vs Not): %.3f\n", results$predictions$auc_reject))
    }
  }
  
  if(!is.null(results$tissue_overlap)) {
    cat("\n✓ Tissue Overlap Analysis:\n")
    cat(sprintf("    Mean Jaccard similarity: %.3f\n", 
                mean(results$tissue_overlap$jaccard_similarity, na.rm = TRUE)))
  }
  
  if(!is.null(results$sensitivity)) {
    cat("\n✓ Sensitivity Analysis: Complete\n")
  }

  if(!is.null(results$clinical_monitoring)) {
    cat("\n✓ Clinical Monitoring Analysis:\n")
    if(!is.null(results$clinical_monitoring$pretx_risk)) {
      cat(sprintf("    Pre-Tx Risk Model AUC: %.3f\n",
                  results$clinical_monitoring$pretx_risk$auc))
    }
    if(!is.null(results$clinical_monitoring$early_warning_model)) {
      cat(sprintf("    Early Warning Model AUC: %.3f\n",
                  results$clinical_monitoring$early_warning_model$auc))
    }
  }

  if(!is.null(results$biological)) {
    cat("\n✓ Biological Analyses:\n")
    if(!is.null(results$biological$public_tcrs)) {
      cat(sprintf("    Public TCRs identified: %d\n",
                  results$biological$public_tcrs$summary$total_public))
    }
    if(!is.null(results$biological$vgene$vgene_outcome_tests)) {
      n_sig <- sum(results$biological$vgene$vgene_outcome_tests$p_adjusted < 0.1)
      cat(sprintf("    V-genes associated with outcome: %d\n", n_sig))
    }
  }

  cat("\n═══════════════════════════════════════════════════════════\n")
  cat("OUTPUT LOCATIONS:\n")
  cat(sprintf("  Networks: %s\n", file.path(cfg$paths$processed_dir, "Networks/Stratified/")))
  cat(sprintf("  Metrics: %s\n", file.path(cfg$paths$processed_dir, "Metrics/Stratified/")))
  cat(sprintf("  Statistics: %s\n", file.path(cfg$paths$summary_dir, "StatisticalTests/")))
  cat(sprintf("  Predictions: %s\n", file.path(cfg$paths$summary_dir, "PredictiveModels/")))
  cat(sprintf("  Clinical Monitoring: %s\n", file.path(cfg$paths$summary_dir, "ClinicalMonitoring/")))
  cat(sprintf("  Biological Analyses: %s\n", file.path(cfg$paths$summary_dir, "BiologicalAnalyses/")))
  cat(sprintf("  Visualizations: %s\n", cfg$paths$viz_dir))
  cat("═══════════════════════════════════════════════════════════\n\n")
}

#' Generate comprehensive final report
generate_final_report <- function(cfg, results) {
  
  report_file <- file.path(cfg$paths$summary_dir, "final_analysis_report.txt")
  
  sink(report_file)
  
  cat("═══════════════════════════════════════════════════════════════════\n")
  cat("TCR NETWORK ANALYSIS - COMPREHENSIVE REPORT\n")
  cat(sprintf("Generated: %s\n", Sys.time()))
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  # Section 1: Data Overview
  cat("1. DATA OVERVIEW\n")
  cat("─────────────────────────────────────────────────────────────────────\n\n")
  
  if(!is.null(results$metadata)) {
    cat(sprintf("Patients: %d\n", n_distinct(results$metadata$meta$sample_id)))
    cat(sprintf("Total samples: %d\n", nrow(results$metadata$meta)))
    cat(sprintf("DRTC samples: %d\n", nrow(results$metadata$drtc_meta)))
    
    cat("\nSamples by tissue:\n")
    print(table(results$metadata$meta$tissue))
    
    cat("\nSamples by timepoint:\n")
    print(table(results$metadata$meta$timepoint))
    
    cat("\nSamples by clinical outcome:\n")
    print(table(results$metadata$meta$status_3mo, useNA = "ifany"))
  }
  
  # Section 2: Network Summary
  cat("\n\n2. NETWORK CHARACTERISTICS\n")
  cat("─────────────────────────────────────────────────────────────────────\n\n")
  
  if(!is.null(results$unified_df)) {
    cat("Network metrics summary by outcome:\n")
    summary_stats <- results$unified_df %>%
      group_by(status_3mo) %>%
      summarise(
        n = n(),
        mean_nodes = mean(n_nodes, na.rm = TRUE),
        mean_modularity = mean(modularity, na.rm = TRUE),
        mean_density = mean(density, na.rm = TRUE),
        mean_degree = mean(mean_degree, na.rm = TRUE),
        .groups = "drop"
      )
    print(summary_stats)
  }
  
  # Section 3: Statistical Findings
  cat("\n\n3. STATISTICAL FINDINGS\n")
  cat("─────────────────────────────────────────────────────────────────────\n\n")
  
  if(!is.null(results$statistics)) {
    cat("Key analyses performed:\n")
    cat("  ✓ Temporal dynamics (mixed-effects models)\n")
    cat("  ✓ Tissue comparisons (PBMC vs Kidney)\n")
    cat("  ✓ Clinical outcome differences\n")
    cat("  ✓ HLA mismatch associations\n")
    cat("  ✓ DRTC enrichment analyses\n")
  }
  
  # Section 4: Predictive Modeling
  cat("\n\n4. PREDICTIVE MODELING\n")
  cat("─────────────────────────────────────────────────────────────────────\n\n")
  
  if(!is.null(results$predictions)) {
    if(!is.null(results$predictions$rf_performance)) {
      cat("Random Forest Classification Performance:\n")
      print(results$predictions$rf_performance$overall)
      
      cat("\n\nTop Important Features:\n")
      if(!is.null(results$predictions$rf_importance)) {
        print(head(results$predictions$rf_importance, 10))
      }
    }
  }
  
  # Section 5: Sensitivity Analysis
  cat("\n\n5. SENSITIVITY ANALYSIS\n")
  cat("─────────────────────────────────────────────────────────────────────\n\n")
  
  if(!is.null(results$sensitivity)) {
    if(!is.null(results$sensitivity$bootstrap)) {
      cat("Bootstrap Stability:\n")
      cat(sprintf("  Metric: %s\n", results$sensitivity$bootstrap$metric))
      cat(sprintf("  95%% CI: [%.4f, %.4f]\n", 
                  results$sensitivity$bootstrap$ci_lower,
                  results$sensitivity$bootstrap$ci_upper))
    }
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("END OF REPORT\n")
  cat("═══════════════════════════════════════════════════════════════════\n")
  
  sink()
  
  log_message(sprintf("Final report saved to: %s", report_file))
}

################################################################################
# UTILITY FUNCTIONS
################################################################################

#' Compare two specific networks
compare_two_networks <- function(network1_path, network2_path) {
  
  net1 <- readRDS(network1_path)
  net2 <- readRDS(network2_path)
  
  g1 <- igraph::graph_from_data_frame(net1$edges, directed = FALSE)
  g2 <- igraph::graph_from_data_frame(net2$edges, directed = FALSE)
  
  nodes1 <- igraph::V(g1)$name
  nodes2 <- igraph::V(g2)$name
  
  # Node overlap
  shared_nodes <- intersect(nodes1, nodes2)
  jaccard_nodes <- length(shared_nodes) / length(union(nodes1, nodes2))
  
  # Edge overlap
  edges1 <- igraph::as_edgelist(g1) %>% 
    apply(1, function(x) paste(sort(x), collapse = "-"))
  edges2 <- igraph::as_edgelist(g2) %>%
    apply(1, function(x) paste(sort(x), collapse = "-"))
  
  shared_edges <- intersect(edges1, edges2)
  jaccard_edges <- length(shared_edges) / length(union(edges1, edges2))
  
  cat("\nNetwork Comparison:\n")
  cat(sprintf("  Network 1: %d nodes, %d edges\n", igraph::vcount(g1), igraph::ecount(g1)))
  cat(sprintf("  Network 2: %d nodes, %d edges\n", igraph::vcount(g2), igraph::ecount(g2)))
  cat(sprintf("  Shared nodes: %d (Jaccard: %.3f)\n", 
              length(shared_nodes), jaccard_nodes))
  cat(sprintf("  Shared edges: %d (Jaccard: %.3f)\n", 
              length(shared_edges), jaccard_edges))
  
  list(
    node_jaccard = jaccard_nodes,
    edge_jaccard = jaccard_edges,
    shared_nodes = shared_nodes,
    shared_edges = shared_edges
  )
}

#' Explore a specific patient's networks
explore_patient_networks <- function(patient_id, cfg, results = NULL) {
  
  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
  
  # Find all networks for this patient
  patient_files <- list.files(network_dir, 
                              pattern = paste0("^", patient_id, "_"), 
                              full.names = TRUE)
  
  if(length(patient_files) == 0) {
    message(sprintf("No networks found for patient: %s", patient_id))
    return(NULL)
  }
  
  # Load and summarize each network
  summaries <- lapply(patient_files, function(f) {
    net <- readRDS(f)
    g <- igraph::graph_from_data_frame(net$edges, directed = FALSE)
    
    # Parse filename
    parts <- stringr::str_match(basename(f), "(.+)_tp(\\d+)_(\\w+)_Network")
    
    tibble::tibble(
      file = basename(f),
      patient = parts[2],
      timepoint = as.numeric(parts[3]),
      tissue = parts[4],
      n_nodes = igraph::vcount(g),
      n_edges = igraph::ecount(g),
      density = igraph::edge_density(g),
      modularity = igraph::modularity(igraph::cluster_louvain(g))
    )
  })
  
  summary_df <- dplyr::bind_rows(summaries)
  
  # Add metadata if available
  if(!is.null(results$metadata)) {
    patient_meta <- results$metadata$meta %>%
      dplyr::filter(sample_id == patient_id) %>%
      dplyr::select(sample_id, status_3mo, hla_mismatch_cat, induction) %>%
      dplyr::distinct()
    
    summary_df <- summary_df %>%
      dplyr::left_join(patient_meta, by = c("patient" = "sample_id"))
  }
  
  list(
    metrics = summary_df,
    metadata = if(!is.null(results$metadata)) patient_meta else NULL
  )
}
