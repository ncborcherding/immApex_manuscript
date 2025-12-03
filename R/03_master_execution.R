################################################################################
# MASTER EXECUTION SCRIPT
################################################################################
setwd("~/Documents/GitHub/immApex_manuscript")
# Source all analysis scripts
source("R/00_streamlined_import.R")      # Import & preprocessing
source("R/01_optimized_pipeline.R")      # Network analysis
# source("02_hla_specific_analysis.R")   # HLA-specific tests
# source("03_master_execution.R")        # This file

suppressPackageStartupMessages({
  library(tidyverse)
  library(yaml)
  library(readxl)
})

################################################################################
# NOTE: Import functions are in 00_streamlined_import.R
# Main functions available:
# - step01_unified_import() - Complete import and preprocessing
# - generate_import_qc() - Quality control report
################################################################################

################################################################################
# WRAPPER FUNCTIONS FOR COMPLETE ANALYSIS
################################################################################

#' Run complete analysis from start to finish
run_complete_analysis <- function(config_path = "config/config.yml",
                                  steps_to_run = "all",
                                  skip_existing = TRUE) {
  
  message("╔════════════════════════════════════════════════════════╗")
  message("║   TCR NETWORK ANALYSIS - COMPLETE PIPELINE            ║")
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
    log_message("\n[STEP 3/8] Quantifying network metrics...")
    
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
  
  # ========== STEP 5: Statistical Comparisons ==========
  if(steps_to_run == "all" || "statistics" %in% steps_to_run) {
    log_message("\n[STEP 5/8] Running statistical comparisons...")
    results$statistics <- step05_statistical_analysis(cfg, results$unified_df)
  }
  
  
  # ========== STEP 6: Visualizations ==========
  if(steps_to_run == "all" || "visualize" %in% steps_to_run) {
    log_message("\n[STEP 6/8] Creating visualizations...")
    viz_results <- step06_robust_visualization(
      cfg,
      results$unified_df,
      statistical_results = results$statistics,  # Results from step05_statistical_analysis
      pred_results = results$predictions
    )
  }
  
  # ========== STEP 7: Predictive Modeling ==========
  if(steps_to_run == "all" || "predict" %in% steps_to_run) {
    log_message("\n[STEP 7/8] Running predictive modeling...")
    results$predictions <- step07_predictive_modeling(cfg, results$unified_df)
  }
  
  # ========== STEP 8: HLA-Specific Analysis ==========
  if(steps_to_run == "all" || "hla" %in% steps_to_run) {
    log_message("\n[STEP 8/8] Running HLA-specific analysis...")
    results$hla_analysis <- run_hla_specific_analysis(cfg, results$unified_df)
  }
  
  # ========== Generate Final Report ==========
  if(steps_to_run == "all" || "report" %in% steps_to_run) {
    log_message("\n[FINAL] Generating comprehensive summary report...")
    generate_final_report(cfg, results)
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
  }
  
  if(!is.null(results$hla_analysis)) {
    n_sig_alleles <- sum(results$hla_analysis$allele_results$significant, na.rm = TRUE)
    cat(sprintf("\n✓ Significant HLA allele associations: %d\n", n_sig_alleles))
  }
  
  cat("\n")
  cat("═══════════════════════════════════════════════════════════\n")
  cat("Output directories:\n")
  cat(sprintf("  • Networks: %s\n", 
              file.path(cfg$paths$processed_dir, "Networks")))
  cat(sprintf("  • Metrics: %s\n", 
              file.path(cfg$paths$processed_dir, "Metrics")))
  cat(sprintf("  • Visualizations: %s\n", cfg$paths$viz_dir))
  cat(sprintf("  • Statistical tests: %s\n", 
              file.path(cfg$paths$summary_dir, "StatisticalTests")))
  cat(sprintf("  • Predictive models: %s\n", 
              file.path(cfg$paths$summary_dir, "PredictiveModels")))
  cat("═══════════════════════════════════════════════════════════\n\n")
}

################################################################################
# INTERACTIVE ANALYSIS FUNCTIONS
################################################################################

#' Explore specific patient's temporal network evolution
explore_patient_networks <- function(patient_id, cfg, results) {
  
  log_message(sprintf("Exploring patient: %s", patient_id))
  
  # Get all networks for this patient
  network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
  patient_files <- list.files(
    network_dir,
    pattern = paste0("^", patient_id, "_"),
    full.names = TRUE
  )
  
  if(length(patient_files) == 0) {
    stop(sprintf("No networks found for patient %s", patient_id))
  }
  
  # Load all networks
  patient_networks <- map(patient_files, readRDS) %>%
    set_names(basename(patient_files))
  
  # Get patient metadata
  patient_meta <- results$metadata$meta %>%
    filter(sample_id == patient_id)
  
  cat("\nPatient Information:\n")
  cat(sprintf("  Sample ID: %s\n", patient_id))
  cat(sprintf("  3-month status: %s\n", unique(patient_meta$status_3mo)))
  cat(sprintf("  HLA mismatch: %s\n", unique(patient_meta$hla_mismatch_cat)))
  cat(sprintf("  Induction: %s\n", unique(patient_meta$induction)))
  cat(sprintf("\n  Available networks: %d\n", length(patient_networks)))
  
  # Get network metrics
  patient_metrics <- results$unified_df %>%
    filter(sample_id == patient_id) %>%
    arrange(timepoint, tissue)
  
  if(nrow(patient_metrics) > 0) {
    cat("\nNetwork Metrics Summary:\n")
    print(patient_metrics %>%
            select(timepoint, tissue, modularity, density, 
                   mean_degree, n_communities) %>%
            knitr::kable())
  }
  
  invisible(list(
    networks = patient_networks,
    metadata = patient_meta,
    metrics = patient_metrics
  ))
}

#' Generate comprehensive final report
generate_final_report <- function(cfg, results) {
  
  report_file <- file.path(cfg$paths$summary_dir, "FINAL_ANALYSIS_REPORT.txt")
  
  sink(report_file)
  
  cat("═══════════════════════════════════════════════════════════════════\n")
  cat("       TCR NETWORK ANALYSIS - FINAL COMPREHENSIVE REPORT           \n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  cat(sprintf("Generated: %s\n\n", Sys.time()))
  
  cat("═══════════════════════════════════════════════════════════════════\n")
  cat("1. DATA SUMMARY\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$metadata)) {
    cat(sprintf("Total patients: %d\n", n_distinct(results$metadata$meta$sample_id)))
    cat(sprintf("Total samples: %d\n", nrow(results$metadata$meta)))
    cat(sprintf("DRTC samples: %d\n", nrow(results$metadata$drtc_meta)))
    
    if("tissue" %in% colnames(results$metadata$meta)) {
      cat("\nSamples by tissue:\n")
      print(table(results$metadata$meta$tissue))
    }
    
    if("timepoint" %in% colnames(results$metadata$meta)) {
      cat("\nSamples by timepoint:\n")
      print(table(results$metadata$meta$timepoint))
    }
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("2. CLINICAL OUTCOMES\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$unified_df) && "status_3mo" %in% colnames(results$unified_df)) {
    cat("3-month outcome distribution:\n")
    print(table(results$unified_df$status_3mo))
    
    if("hla_mismatch_cat" %in% colnames(results$unified_df)) {
      cat("\n\nOutcomes by HLA mismatch:\n")
      print(table(results$unified_df$status_3mo, results$unified_df$hla_mismatch_cat))
    }
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("3. NETWORK CHARACTERISTICS\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$unified_df)) {
    cat("Network metrics summary:\n")
    summary_stats <- results$unified_df %>%
      group_by(status_3mo) %>%
      summarise(
        n = n(),
        mean_modularity = mean(modularity, na.rm = TRUE),
        mean_density = mean(density, na.rm = TRUE),
        mean_degree = mean(mean_degree, na.rm = TRUE)
      )
    print(summary_stats)
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("4. STATISTICAL FINDINGS\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$statistics)) {
    cat("Key statistical tests performed:\n")
    cat("  ✓ Overall outcome differences (ANOVA)\n")
    cat("  ✓ Tissue-specific differences (Mixed models)\n")
    cat("  ✓ Temporal dynamics (Longitudinal mixed models)\n")
    cat("  ✓ HLA mismatch associations\n")
    cat("  ✓ DRTC enrichment analyses\n")
    
    cat("\nSee detailed results in: output/Summaries/StatisticalTests/\n")
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("5. PREDICTIVE MODELING RESULTS\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$predictions)) {
    if(!is.null(results$predictions$rf_performance)) {
      cat("Random Forest Classification Performance:\n")
      print(results$predictions$rf_performance$overall)
      
      cat("\n\nTop 10 Most Important Features:\n")
      print(head(results$predictions$rf_importance, 10))
    }
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("6. HLA-SPECIFIC FINDINGS\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  if(!is.null(results$hla_analysis)) {
    n_sig <- sum(results$hla_analysis$allele_results$significant, na.rm = TRUE)
    cat(sprintf("Significant HLA allele associations found: %d\n", n_sig))
    
    if("allele_classification" %in% names(results$hla_analysis)) {
      cat("\nProtective alleles identified:\n")
      protective <- results$hla_analysis$allele_classification %>%
        filter(classification == "Protective")
      if(nrow(protective) > 0) {
        print(head(protective %>% select(allele, locus, n_significant, min_p_adj), 5))
      } else {
        cat("  None identified\n")
      }
      
      cat("\nRisk alleles identified:\n")
      risk <- results$hla_analysis$allele_classification %>%
        filter(classification == "Risk")
      if(nrow(risk) > 0) {
        print(head(risk %>% select(allele, locus, n_significant, min_p_adj), 5))
      } else {
        cat("  None identified\n")
      }
    }
  }
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("7. OUTPUT FILES\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  cat("Networks:\n")
  cat(sprintf("  %s\n", file.path(cfg$paths$processed_dir, "Networks/Stratified/")))
  
  cat("\nMetrics:\n")
  cat(sprintf("  %s\n", file.path(cfg$paths$processed_dir, "Metrics/Stratified/")))
  
  cat("\nUnified dataframe:\n")
  cat(sprintf("  %s\n", file.path(cfg$paths$summary_dir, "unified_graph_metrics.csv")))
  
  cat("\nStatistical tests:\n")
  cat(sprintf("  %s\n", file.path(cfg$paths$summary_dir, "StatisticalTests/")))
  
  cat("\nPredictive models:\n")
  cat(sprintf("  %s\n", file.path(cfg$paths$summary_dir, "PredictiveModels/")))
  
  cat("\nVisualizations:\n")
  cat(sprintf("  %s\n", cfg$paths$viz_dir))
  
  cat("\nHLA analysis:\n")
  cat(sprintf("  %s\n", file.path(cfg$paths$summary_dir, "HLA_Analysis/")))
  
  cat("\n═══════════════════════════════════════════════════════════════════\n")
  cat("ANALYSIS COMPLETE\n")
  cat("═══════════════════════════════════════════════════════════════════\n\n")
  
  sink()
  
  log_message(sprintf("\nFinal report saved to: %s", report_file))
  
  # Also create an HTML version if rmarkdown is available
  if(requireNamespace("rmarkdown", quietly = TRUE)) {
    # You could add rmarkdown report generation here
  }
}

#' Compare two specific networks
compare_two_networks <- function(network1_path, network2_path) {
  
  net1 <- readRDS(network1_path)
  net2 <- readRDS(network2_path)
  
  g1 <- graph_from_data_frame(net1$edges, directed = FALSE)
  g2 <- graph_from_data_frame(net2$edges, directed = FALSE)
  
  nodes1 <- V(g1)$name
  nodes2 <- V(g2)$name
  
  # Node overlap
  shared_nodes <- intersect(nodes1, nodes2)
  jaccard_nodes <- length(shared_nodes) / length(union(nodes1, nodes2))
  
  # Edge overlap
  edges1 <- as_edgelist(g1) %>% 
    apply(1, function(x) paste(sort(x), collapse = "-"))
  edges2 <- as_edgelist(g2) %>%
    apply(1, function(x) paste(sort(x), collapse = "-"))
  
  shared_edges <- intersect(edges1, edges2)
  jaccard_edges <- length(shared_edges) / length(union(edges1, edges2))
  
  cat("\nNetwork Comparison:\n")
  cat(sprintf("  Network 1: %d nodes, %d edges\n", vcount(g1), ecount(g1)))
  cat(sprintf("  Network 2: %d nodes, %d edges\n", vcount(g2), ecount(g2)))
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

#' Generate patient-specific report
generate_patient_report <- function(patient_id, cfg, results, output_file = NULL) {
  
  if(is.null(output_file)) {
    output_file <- file.path(cfg$paths$summary_dir, 
                             sprintf("Patient_%s_Report.html", patient_id))
  }
  
  # Would use rmarkdown here to generate a comprehensive HTML report
  # For now, just create a text summary
  
  patient_info <- explore_patient_networks(patient_id, cfg, results)
  
  sink(str_replace(output_file, "\\.html$", ".txt"))
  
  cat("═══════════════════════════════════════════════════════════\n")
  cat(sprintf("           PATIENT REPORT: %s\n", patient_id))
  cat("═══════════════════════════════════════════════════════════\n\n")
  
  # Demographics and outcomes
  cat("CLINICAL INFORMATION\n")
  cat("────────────────────\n")
  meta <- patient_info$metadata[1,]
  cat(sprintf("3-month status: %s\n", meta$status_3mo))
  cat(sprintf("HLA mismatch: %s\n", meta$hla_mismatch_cat))
  cat(sprintf("Induction therapy: %s\n", meta$induction))
  
  # Network summary
  cat("\n\nNETWORK CHARACTERISTICS\n")
  cat("────────────────────────\n")
  print(patient_info$metrics %>%
          select(timepoint, tissue, modularity, density, mean_degree))
  
  cat("\n\nDRTC INFORMATION\n")
  cat("────────────────\n")
  if(patient_id %in% names(results$drtc_clones)) {
    for(drtc_type in names(results$drtc_clones[[patient_id]])) {
      n_drtc <- length(results$drtc_clones[[patient_id]][[drtc_type]])
      cat(sprintf("%s clones: %d\n", drtc_type, n_drtc))
    }
  } else {
    cat("No DRTC data available\n")
  }
  
  cat("\n═══════════════════════════════════════════════════════════\n")
  
  sink()
  
  log_message(sprintf("Patient report saved to: %s", output_file))
}

