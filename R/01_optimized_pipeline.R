################################################################################
# OPTIMIZED TCR NETWORK ANALYSIS PIPELINE
# Focus: Temporal, Tissue, Clinical, and HLA-associated network changes
# Key addition: Integration of donor-reactive T cells (DRTCs)
################################################################################
  
suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
  library(lme4)
  library(lmerTest)
  library(MuMIn)
  library(caret)
  library(randomForest)
  library(ggplot2)
  library(patchwork)
})

extract_p_values <- function(test_list, comparison_name) {
  
  # Check if test_list is valid
  if(is.null(test_list) || length(test_list) == 0) {
    warning(sprintf("Empty test list for comparison: %s", comparison_name))
    return(tibble(
      comparison = character(),
      feature = character(),
      term = character(),
      p_value = numeric()
    ))
  }
  
  # Extract p-values from each feature's test results
  all_pvals <- map_dfr(names(test_list), function(feat) {
    
    test <- test_list[[feat]]
    
    # Skip if test is NULL (failed to run)
    if(is.null(test)) {
      return(NULL)
    }
    
    # Initialize result
    result <- NULL
    
    # --- STRUCTURE 1: Simple ANOVA table ---
    # Used by: outcome, tissue, drtc comparisons
    if("anova" %in% names(test)) {
      
      tryCatch({
        anova_df <- as.data.frame(test$anova)
        
        if(nrow(anova_df) > 0 && "Pr(>F)" %in% colnames(anova_df)) {
          result <- tibble(
            comparison = comparison_name,
            feature = feat,
            term = rownames(anova_df),
            p_value = anova_df$`Pr(>F)`
          )
        }
      }, error = function(e) {
        warning(sprintf("Failed to extract ANOVA for %s in %s: %s", 
                        feat, comparison_name, e$message))
      })
    }
    
    # --- STRUCTURE 2: Temporal comparison (linear + nonlinear) ---
    # Used by: temporal comparisons
    else if("linear_time" %in% names(test)) {
      
      tryCatch({
        # Extract from linear model
        linear_anova <- as.data.frame(test$linear_time$anova)
        
        if(nrow(linear_anova) > 0 && "Pr(>F)" %in% colnames(linear_anova)) {
          linear_result <- tibble(
            comparison = comparison_name,
            feature = feat,
            term = rownames(linear_anova),
            p_value = linear_anova$`Pr(>F)`,
            model_type = "linear"
          )
          
          result <- linear_result
        }
        
        # Also extract from nonlinear model if present
        if("nonlinear_time" %in% names(test)) {
          nonlinear_anova <- as.data.frame(test$nonlinear_time$anova)
          
          if(nrow(nonlinear_anova) > 0 && "Pr(>F)" %in% colnames(nonlinear_anova)) {
            nonlinear_result <- tibble(
              comparison = comparison_name,
              feature = feat,
              term = rownames(nonlinear_anova),
              p_value = nonlinear_anova$`Pr(>F)`,
              model_type = "nonlinear"
            )
            
            # Combine both models
            if(!is.null(result)) {
              result <- bind_rows(result, nonlinear_result)
            } else {
              result <- nonlinear_result
            }
          }
        }
      }, error = function(e) {
        warning(sprintf("Failed to extract temporal results for %s: %s", 
                        feat, e$message))
      })
    }
    
    # --- STRUCTURE 3: HLA comparison (categorical + continuous) ---
    # Used by: HLA comparisons
    else if("categorical" %in% names(test) || "continuous" %in% names(test)) {
      
      tryCatch({
        # Extract from continuous model (preferred)
        if("continuous" %in% names(test)) {
          cont_anova <- as.data.frame(test$continuous$anova)
          
          if(nrow(cont_anova) > 0 && "Pr(>F)" %in% colnames(cont_anova)) {
            continuous_result <- tibble(
              comparison = comparison_name,
              feature = feat,
              term = rownames(cont_anova),
              p_value = cont_anova$`Pr(>F)`,
              model_type = "continuous"
            )
            
            result <- continuous_result
          }
        }
        
        # Also extract from categorical model
        if("categorical" %in% names(test)) {
          cat_anova <- as.data.frame(test$categorical$anova)
          
          if(nrow(cat_anova) > 0 && "Pr(>F)" %in% colnames(cat_anova)) {
            categorical_result <- tibble(
              comparison = comparison_name,
              feature = feat,
              term = rownames(cat_anova),
              p_value = cat_anova$`Pr(>F)`,
              model_type = "categorical"
            )
            
            # Combine both models
            if(!is.null(result)) {
              result <- bind_rows(result, categorical_result)
            } else {
              result <- categorical_result
            }
          }
        }
      }, error = function(e) {
        warning(sprintf("Failed to extract HLA results for %s: %s", 
                        feat, e$message))
      })
    }
    
    return(result)
  })
  
  # Return combined results
  if(nrow(all_pvals) > 0) {
    return(all_pvals)
  } else {
    warning(sprintf("No p-values extracted for comparison: %s", comparison_name))
    return(tibble(
      comparison = character(),
      feature = character(),
      term = character(),
      p_value = numeric()
    ))
  }
}
  
#' Utility: Log messages with timestamp
log_message <- function(msg) {
cat(sprintf("[%s] %s\n", Sys.time(), msg))
}

################################################################################
# NOTE: Data import and preprocessing is now handled by step01_unified_import()
# This pipeline expects preprocessed data to be available
################################################################################

################################################################################
# STEP 2: BUILD STRATIFIED NETWORKS AND EXTRACT DRTC LABELS
# This function does two things:
# 1. Builds patient-timepoint-tissue stratified networks
# 2. Extracts DRTC clone lists for network annotation
# Returns: drtc_clones object (used for downstream quantification)
################################################################################

step02_build_stratified_networks <- function(cfg, metadata_obj, repertoire_list) {
  log_message("═══════════════════════════════════════════════════════")
  log_message("BUILDING STRATIFIED NETWORKS + EXTRACTING DRTC LABELS")
  log_message("═══════════════════════════════════════════════════════")
    
    meta <- metadata_obj$meta
    drtc_meta <- metadata_obj$drtc_meta
    drtc_meta$drtc_type <- drtc_meta$cell_subset
    
    # Create output directories
    dir.create(file.path(cfg$paths$processed_dir, "Networks", "Stratified"), 
               recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(cfg$paths$processed_dir, "DRTC", "Clones"), 
               recursive = TRUE, showWarnings = FALSE)
    
    # Load DRTC repertoires and extract clone lists
    # Store both V gene and amino acid for each DRTC clone
    # This is important because:
    # 1. Different V genes can have the same CDR3 amino acid sequence
    # 2. Networks are built with V gene filtering (only clones with same V can connect)
    # 3. Storing V gene allows more precise tracking and analysis
    drtc_clones <- list()
    for(i in seq_len(nrow(drtc_meta))) {
      drtc_file <- drtc_meta$file_name[i]
      drtc_sample <- drtc_meta$sample_id[i]
      drtc_type <- drtc_meta$drtc_type[i]
      
      if(drtc_file %in% names(repertoire_list)) {
        drtc_rep <- repertoire_list[[drtc_file]]
        
        # Store both V gene and amino acid sequence for each DRTC clone
        drtc_clones[[drtc_sample]][[drtc_type]] <- drtc_rep %>%
          select(v, amino_acid) %>%
          distinct() %>%
          arrange(v, amino_acid)
        
        saveRDS(
          drtc_rep,
          file.path(cfg$paths$processed_dir, "DRTC", "Clones", 
                    paste0(drtc_sample, "_", drtc_type, ".rds"))
        )
      }
    }
    
    # Build networks for each patient-timepoint-tissue combination
    patient_ids <- unique(meta$sample_id)
    
    for(patient in patient_ids) {
      log_message(sprintf("Processing patient: %s", patient))
      
      patient_meta <- meta %>% filter(sample_id == patient)
      
      for(tp in cfg$filters$time_keep) {
        for(tissue in c("PBMC", "Kidney")) {
          
          # Get metadata for this specific combination
          subset_meta <- patient_meta %>%
            filter(timepoint == tp, tissue == !!tissue)
          
          if(nrow(subset_meta) == 0) next
          
          # Output file name
          network_file <- file.path(
            cfg$paths$processed_dir, "Networks", "Stratified",
            sprintf("%s_tp%02d_%s_Network.rds", patient, tp, tissue)
          )
          
          if(file.exists(network_file)) {
            log_message(sprintf("  Skipping %s (already exists)", basename(network_file)))
            next
          }
          
          # Gather repertoires
          file_names <- subset_meta$file_name
          subset_reps <- repertoire_list[file_names]
          
          if(length(subset_reps) == 0) next
          
          # Combine repertoires for this timepoint-tissue
          combined_rep <- bind_rows(subset_reps, .id = "source_file") %>%
            distinct(amino_acid, v, .keep_all = TRUE)
          
          
          # Build network
          log_message(sprintf("  Building network: %s", basename(network_file)))
          network <- immApex::buildNetwork(
            input.data = combined_rep,
            seq_col = "amino_acid",
            v_col = "v",
            filter.v = TRUE,
            ids = combined_rep$amino_acid,
            threshold = cfg$network$similarity_threshold
          )
          
          # Annotate with DRTC status
          if(patient %in% names(drtc_clones)) {
            drtc_labels <- list()
            
            if("CD8_DRTC" %in% names(drtc_clones[[patient]])) {
              drtc_labels$CD8_DRTC <- drtc_clones[[patient]]$CD8_DRTC
            }
            if("CD4_DRTC" %in% names(drtc_clones[[patient]])) {
              drtc_labels$CD4_DRTC <- drtc_clones[[patient]]$CD4_DRTC
            }
            
            network <- list(
              edges = network,
              drtc_labels = drtc_labels,
              metadata = subset_meta
            )
          } else {
            network <- list(
              edges = network,
              drtc_labels = NULL,
              metadata = subset_meta
            )
          }
          
          saveRDS(network, network_file)
        }
      }
    }
    
    log_message("Network building complete")
    
    # Return DRTC clones for use in downstream quantification
    # (Networks themselves are saved to disk)
    log_message(sprintf("Returning DRTC clone lists for %d patients", 
                        length(drtc_clones)))
    return(drtc_clones)
  }
  
  ################################################################################
  # STEP 3: CALCULATE ENHANCED NETWORK METRICS
  # Loads networks from disk and calculates comprehensive metrics
  # Uses drtc_clones to compute DRTC-specific enrichment and connectivity metrics
  ################################################################################
  
  calculate_enhanced_network_metrics <- function(network_obj, 
                                                 previous_network = NULL,
                                                 heavy_metrics = FALSE) {
    
    edges <- network_obj$edges
    drtc_labels <- network_obj$drtc_labels
    metadata <- network_obj$metadata
    
    if(is.null(edges) || nrow(edges) == 0) {
      return(NULL)
    }
    
    # Build igraph object
    g <- graph_from_data_frame(edges, directed = FALSE)
    
    # --- Basic Network Metrics ---
    deg <- degree(g)
    pr <- page_rank(g)$vector
    eig <- eigen_centrality(g)$vector
    clcoef <- transitivity(g, type = "local")
    clcoef[is.nan(clcoef)] <- 0
    
    # Community detection
    comm <- cluster_louvain(g, resolution = 1.0)
    
    # Node-level metrics
    node_metrics <- tibble(
      node_id = names(deg),
      degree = deg,
      pagerank = pr,
      eigen_centrality = eig,
      clust_coef = clcoef,
      community_id = membership(comm)
    )
    
    # --- DRTC Integration ---
    if(!is.null(drtc_labels) && length(drtc_labels) > 0) {
      
      # Mark DRTC nodes (matching by both V gene and amino acid)
      for(drtc_type in names(drtc_labels)) {
        drtc_df <- drtc_labels[[drtc_type]]
        
        # Create identifier combining V gene and amino acid
        if(is.data.frame(drtc_df) && all(c("v", "amino_acid") %in% colnames(drtc_df))) {
          drtc_ids <- paste(drtc_df$v, drtc_df$amino_acid, sep = ":")
          node_ids <- paste(
            str_extract(node_metrics$node_id, "TRBV[0-9\\-]+"), 
            node_metrics$node_id, 
            sep = ":"
          )
          node_metrics[[drtc_type]] <- node_ids %in% drtc_ids
        } else {
          # Fallback for old format (just amino acid)
          node_metrics[[drtc_type]] <- node_metrics$node_id %in% drtc_df
        }
      }
      
      # Calculate DRTC enrichment in communities
      comm_drtc_enrichment <- map_dfr(unique(node_metrics$community_id), function(cid) {
        comm_nodes <- node_metrics %>% filter(community_id == cid)
        
        enrichment <- tibble(community_id = cid)
        
        for(drtc_type in names(drtc_labels)) {
          if(drtc_type %in% colnames(comm_nodes)) {
            n_drtc <- sum(comm_nodes[[drtc_type]])
            total_drtc <- sum(node_metrics[[drtc_type]])
            n_comm <- nrow(comm_nodes)
            total_nodes <- nrow(node_metrics)
            
            # Hypergeometric test for enrichment
            p_val <- phyper(
              q = n_drtc - 1,
              m = total_drtc,
              n = total_nodes - total_drtc,
              k = n_comm,
              lower.tail = FALSE
            )
            
            enrichment[[paste0(drtc_type, "_count")]] <- n_drtc
            enrichment[[paste0(drtc_type, "_enrichment_p")]] <- p_val
          }
        }
        enrichment
      })
      
      # DRTC network position metrics
      # Get all DRTC sequences (handling both dataframe and vector formats)
      drtc_all_nodes <- unique(unlist(lapply(drtc_labels, function(x) {
        if(is.data.frame(x) && "amino_acid" %in% colnames(x)) {
          x$amino_acid
        } else {
          x
        }
      })))
      
      drtc_in_network <- intersect(drtc_all_nodes, V(g)$name)
      
      if(length(drtc_in_network) > 0) {
        drtc_constraints <- constraint(g, nodes = drtc_in_network)
        
        # Homophily: fraction of neighbors that are also DRTC
        drtc_homophily <- map_dfr(drtc_in_network, function(node) {
          neighbors_list <- neighbors(g, node)
          n_neighbors <- length(neighbors_list)
          
          if(n_neighbors > 0) {
            n_drtc_neighbors <- sum(neighbors_list$name %in% drtc_all_nodes)
            homophily <- n_drtc_neighbors / n_neighbors
          } else {
            homophily <- NA_real_
          }
          
          tibble(node_id = node, drtc_homophily = homophily)
        })
        
        drtc_node_metrics <- tibble(
          node_id = names(drtc_constraints),
          drtc_constraint = drtc_constraints
        ) %>%
          left_join(drtc_homophily, by = "node_id")
        
        node_metrics <- node_metrics %>%
          left_join(drtc_node_metrics, by = "node_id")
      }
    }
    
    # --- Graph-level metrics ---
    comp <- components(g)
    
    graph_metrics <- tibble(
      n_nodes = vcount(g),
      n_edges = ecount(g),
      density = edge_density(g),
      mean_degree = mean(deg),
      sd_degree = sd(deg),
      global_clust_coef = transitivity(g, type = "global"),
      mean_local_clust = mean(clcoef, na.rm = TRUE),
      n_components = comp$no,
      giant_comp_frac = max(comp$csize) / vcount(g),
      modularity = modularity(comm),
      n_communities = length(unique(membership(comm)))
    )
    
    # DRTC graph-level metrics
    if(!is.null(drtc_labels) && length(drtc_labels) > 0) {
      for(drtc_type in names(drtc_labels)) {
        drtc_data <- drtc_labels[[drtc_type]]
        
        # Extract amino acid sequences (handling both formats)
        if(is.data.frame(drtc_data) && "amino_acid" %in% colnames(drtc_data)) {
          drtc_seqs <- unique(drtc_data$amino_acid)
        } else {
          drtc_seqs <- unique(drtc_data)
        }
        
        drtc_nodes <- intersect(drtc_seqs, V(g)$name)
        
        graph_metrics[[paste0(drtc_type, "_fraction")]] <- 
          length(drtc_nodes) / vcount(g)
        
        if(length(drtc_nodes) > 1) {
          drtc_subgraph <- induced_subgraph(g, drtc_nodes)
          graph_metrics[[paste0(drtc_type, "_connectivity")]] <- 
            edge_density(drtc_subgraph)
        }
      }
    }
    
    # --- Temporal metrics (if previous network provided) ---
    if(!is.null(previous_network)) {
      prev_g <- graph_from_data_frame(previous_network$edges, directed = FALSE)
      
      # Node turnover
      prev_nodes <- V(prev_g)$name
      curr_nodes <- V(g)$name
      
      nodes_gained <- setdiff(curr_nodes, prev_nodes)
      nodes_lost <- setdiff(prev_nodes, curr_nodes)
      nodes_stable <- intersect(curr_nodes, prev_nodes)
      
      graph_metrics$node_turnover <- (length(nodes_gained) + length(nodes_lost)) / 
        (length(prev_nodes) + length(curr_nodes))
      graph_metrics$node_retention <- length(nodes_stable) / length(prev_nodes)
      
      # Edge turnover
      prev_edges <- as_edgelist(prev_g) %>% 
        apply(1, function(x) paste(sort(x), collapse = "-"))
      curr_edges <- as_edgelist(g) %>%
        apply(1, function(x) paste(sort(x), collapse = "-"))
      
      edge_jaccard <- length(intersect(curr_edges, prev_edges)) / 
        length(union(curr_edges, prev_edges))
      
      graph_metrics$edge_jaccard <- edge_jaccard
    }
    
    # Add metadata
    graph_metrics <- bind_cols(
      graph_metrics,
      metadata %>% 
        select(sample_id, timepoint, tissue, status_3mo, 
               hla_mismatch_cat, hla_mismatch_num, induction) %>%
        slice(1)
    )
    
    # --- Cluster-level metrics ---
    cluster_metrics <- tibble(
      community_id = sizes(comm) %>% names() %>% as.numeric(),
      n_nodes = sizes(comm) %>% as.integer()
    ) %>%
      mutate(
        metrics = map(community_id, function(id) {
          cluster_nodes <- which(membership(comm) == id)
          subgraph <- induced_subgraph(g, cluster_nodes)
          tibble(
            n_edges = ecount(subgraph),
            density = edge_density(subgraph)
          )
        })
      ) %>%
      unnest(metrics)
    
    if(!is.null(drtc_labels) && length(drtc_labels) > 0) {
      cluster_metrics <- cluster_metrics %>%
        left_join(comm_drtc_enrichment, by = "community_id")
    }
    
    list(
      node_metrics = node_metrics,
      graph_metrics = graph_metrics,
      cluster_metrics = cluster_metrics
    )
  }
  
  step03_quantify_all_networks <- function(cfg, drtc_clones) {
    log_message("=== Quantifying all networks with DRTC integration ===")
    
    # Note: drtc_clones parameter is not directly used here because DRTC labels
    # are already embedded in each network object that was saved during step02.
    # This parameter is kept for potential future use or backward compatibility.
    
    network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
    metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", "Stratified")
    dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)
    
    network_files <- list.files(network_dir, pattern = "\\.rds$", full.names = TRUE)
    
    for(net_file in network_files) {
      base_name <- tools::file_path_sans_ext(basename(net_file))
      output_file <- file.path(metrics_dir, paste0(base_name, "_Metrics.rds"))
      
      if(file.exists(output_file)) {
        log_message(sprintf("Skipping %s (metrics exist)", basename(net_file)))
        next
      }
      
      # Parse patient, timepoint, tissue from filename
      parsed <- str_match(base_name, "(.+)_tp(\\d+)_(\\w+)_Network")
      patient <- parsed[2]
      timepoint <- as.numeric(parsed[3])
      tissue <- parsed[4]
      
      # Load current network
      network_obj <- readRDS(net_file)
      
      # Try to load previous timepoint for temporal comparison
      times <- sort(unique(cfg$filters$time_keep))
      prev_tp <- if (any(times < timepoint)) max(times[times < timepoint]) else NA_integer_
      previous_network <- NULL
      
      if (is.finite(prev_tp)) {
        prev_file <- file.path(
          network_dir,
          sprintf("%s_tp%02d_%s_Network.rds", patient, prev_tp, tissue)
        )
        if (file.exists(prev_file)) {
          # safely read; returns NULL on error
          previous_network <- tryCatch(readRDS(prev_file), error = function(e) NULL)
        }
      }
      
      log_message(sprintf("Calculating metrics: %s", basename(net_file)))
      
      metrics <- calculate_enhanced_network_metrics(
        network_obj = network_obj,
        previous_network = previous_network,
        heavy_metrics = FALSE
      )
      
      if(!is.null(metrics)) {
        saveRDS(metrics, output_file)
      }
      
      rm(network_obj, previous_network, metrics)
      gc()
    }
    
    log_message("Network quantification complete")
  }
  
  ################################################################################
  # STEP 4: BUILD UNIFIED ANALYSIS DATAFRAME
  ################################################################################
  
  step04_build_unified_dataframe <- function(cfg, results) {
    log_message("=== Building unified analysis dataframe ===")
    
    metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", "Stratified")
    metric_files <- list.files(metrics_dir, pattern = "_Metrics\\.rds$", 
                               full.names = TRUE)
    
    # Collect all graph-level metrics
    all_graph_metrics <- map_dfr(metric_files, function(f) {
      metrics <- readRDS(f)
      metrics$graph_metrics %>%
        mutate(metric_file = basename(f))
    })
    
    # Fixing issue with status
    meta <- results$metadata$meta
    subjects <- unique(all_graph_metrics$sample_id)
    all_graph_metrics$status_3mo <- as.character(all_graph_metrics$status_3mo)
    for(subject in subjects) {
      status.idx <- meta$status[meta$sample_id == subject][1]
      all_graph_metrics$status_3mo[all_graph_metrics$sample_id == subject] <- status.idx
    }
    
    all_graph_metrics$status_3mo <- as.factor(all_graph_metrics$status_3mo)
    
    #Fixing HLA_cat
    all_graph_metrics$hla_mismatch_cat <- as.factor(all_graph_metrics$hla_mismatch_num)
    
    
    # Save unified dataframe
    output_path <- file.path(cfg$paths$summary_dir, "unified_graph_metrics.rds")
    dir.create(cfg$paths$summary_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(all_graph_metrics, output_path)
    
    # Create CSV for easy viewing
    write_csv(all_graph_metrics, 
              file.path(cfg$paths$summary_dir, "unified_graph_metrics.csv"))
    
    log_message(sprintf("Unified dataframe created: %d observations", 
                        nrow(all_graph_metrics)))
    
    all_graph_metrics
  }
  
  ################################################################################
  # STEP 5: STATISTICAL COMPARISONS
  ################################################################################
  
  step05_statistical_comparisons <- function(cfg, unified_df) {
    log_message("=== Running statistical comparisons ===")
    
    results_dir <- file.path(cfg$paths$summary_dir, "StatisticalTests")
    dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Prepare data with network size control
    analysis_df <- unified_df %>%
      filter(!is.na(status_3mo)) %>%
      mutate(
        timepoint_fac = factor(timepoint),
        is_reject = status_3mo == "Reject",
        # Add log-transformed network size for controlling sequencing depth
        log_n_nodes = log(n_nodes + 1),  # +1 to avoid log(0)
        # Center network size for easier interpretation
        log_n_nodes_c = scale(log_n_nodes, scale = FALSE)[,1]
      )
    
    # Check if we have enough data
    if(nrow(analysis_df) < 20) {
      warning("Insufficient data for statistical modeling (n < 20)")
      return(NULL)
    }
    
    # ----- COMPARISON 1: Overall Outcome Differences -----
    log_message("Testing overall outcome differences...")
    
    outcome_tests <- list()
    
    network_features <- c("density", "modularity", "mean_degree", 
                          "global_clust_coef", "n_communities")
    
    for(feature in network_features) {
      if(feature %in% colnames(analysis_df)) {
        # FIXED: Now uses mixed model to account for repeated measures
        formula_str <- paste(feature, "~ status_3mo + timepoint + tissue + log_n_nodes_c + (1|sample_id)")
        
        tryCatch({
          model <- lmer(as.formula(formula_str), data = analysis_df)
          
          outcome_tests[[feature]] <- list(
            feature = feature,
            model_summary = summary(model),
            anova = anova(model),
            fixed_effects = fixef(model),
            # Add effect sizes
            marginal_r2 = MuMIn::r.squaredGLMM(model)[1],  # Fixed effects only
            conditional_r2 = MuMIn::r.squaredGLMM(model)[2]  # Fixed + Random
          )
        }, error = function(e) {
          log_message(sprintf("  Failed to fit model for %s: %s", feature, e$message))
          outcome_tests[[feature]] <- NULL
        })
      }
    }
    
    saveRDS(outcome_tests, file.path(results_dir, "outcome_comparisons.rds"))
    
    # ----- COMPARISON 2: Tissue-Specific Differences -----
    log_message("Testing tissue-specific differences...")
    
    tissue_tests <- list()
    
    for(feature in network_features) {
      if(feature %in% colnames(analysis_df)) {
        # Mixed model with tissue × outcome interaction
        formula_str <- paste(feature, "~ tissue * status_3mo + timepoint + log_n_nodes_c + (1|sample_id)")
        
        tryCatch({
          model <- lmer(as.formula(formula_str), data = analysis_df)
          tissue_tests[[feature]] <- list(
            feature = feature,
            model_summary = summary(model),
            anova = anova(model),
            fixed_effects = fixef(model),
            marginal_r2 = MuMIn::r.squaredGLMM(model)[1],
            conditional_r2 = MuMIn::r.squaredGLMM(model)[2]
          )
        }, error = function(e) {
          log_message(sprintf("  Failed to fit model for %s: %s", feature, e$message))
          tissue_tests[[feature]] <- NULL
        })
      }
    }
    
    saveRDS(tissue_tests, file.path(results_dir, "tissue_comparisons.rds"))
    
    # ----- COMPARISON 3: Temporal Dynamics -----
    log_message("Testing temporal changes...")
    
    temporal_tests <- list()
    
    for(feature in network_features) {
      if(feature %in% colnames(analysis_df)) {
        # Test both linear and non-linear time effects
        
        # Linear time
        formula_linear <- paste(feature, "~ timepoint * status_3mo + tissue + log_n_nodes_c + (1|sample_id)")
        
        # Non-linear time (timepoint as factor)
        formula_factor <- paste(feature, "~ factor(timepoint) * status_3mo + tissue + log_n_nodes_c + (1|sample_id)")
        
        tryCatch({
          model_linear <- lmer(as.formula(formula_linear), data = analysis_df)
          model_factor <- lmer(as.formula(formula_factor), data = analysis_df)
          
          # Compare models with likelihood ratio test
          model_comparison <- anova(model_linear, model_factor)
          
          temporal_tests[[feature]] <- list(
            feature = feature,
            linear_time = list(
              model_summary = summary(model_linear),
              anova = anova(model_linear),
              fixed_effects = fixef(model_linear)
            ),
            nonlinear_time = list(
              model_summary = summary(model_factor),
              anova = anova(model_factor),
              fixed_effects = fixef(model_factor)
            ),
            model_comparison = model_comparison,
            prefer_nonlinear = model_comparison$AIC[2] < model_comparison$AIC[1]
          )
        }, error = function(e) {
          log_message(sprintf("  Failed to fit model for %s: %s", feature, e$message))
          temporal_tests[[feature]] <- NULL
        })
      }
    }
    
    saveRDS(temporal_tests, file.path(results_dir, "temporal_comparisons.rds"))
    
    # ----- COMPARISON 4: HLA Mismatch Effects -----
    log_message("Testing HLA mismatch associations...")
    
    hla_tests <- list()
    
    # Test both categorical and continuous HLA
    for(feature in network_features) {
      if(feature %in% colnames(analysis_df) && 
         "hla_mismatch_num" %in% colnames(analysis_df)) {
        
        # Categorical HLA
        formula_cat <- paste(feature, "~ hla_mismatch_cat * status_3mo + timepoint + tissue + log_n_nodes_c + (1|sample_id)")
        
        # Continuous HLA (dose-response)
        formula_num <- paste(feature, "~ hla_mismatch_num * status_3mo + timepoint + tissue + log_n_nodes_c + (1|sample_id)")
        
        tryCatch({
          model_cat <- lmer(as.formula(formula_cat), data = analysis_df)
          model_num <- lmer(as.formula(formula_num), data = analysis_df)
          
          # Compare models
          model_comparison <- anova(model_cat, model_num)
          
          hla_tests[[feature]] <- list(
            feature = feature,
            categorical = list(
              model_summary = summary(model_cat),
              anova = anova(model_cat),
              fixed_effects = fixef(model_cat)
            ),
            continuous = list(
              model_summary = summary(model_num),
              anova = anova(model_num),
              fixed_effects = fixef(model_num)
            ),
            model_comparison = model_comparison,
            prefer_continuous = model_comparison$AIC[2] < model_comparison$AIC[1]
          )
        }, error = function(e) {
          log_message(sprintf("  Failed to fit HLA model for %s: %s", feature, e$message))
          hla_tests[[feature]] <- NULL
        })
      }
    }
    
    saveRDS(hla_tests, file.path(results_dir, "hla_comparisons.rds"))
    
    # ----- COMPARISON 5: DRTC Enrichment and Outcome -----
    # log_message("Testing DRTC associations with outcomes...")
    
    #drtc_features <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction", 
    #                   "CD8_DRTC_connectivity", "CD4_DRTC_connectivity")
    
    #drtc_tests <- list()
    
    #for(feature in drtc_features) {
    #  if(feature %in% colnames(analysis_df)) {
        
        # Check for zero-inflation
   #     n_zeros <- sum(analysis_df[[feature]] == 0, na.rm = TRUE)
   #     pct_zeros <- n_zeros / sum(!is.na(analysis_df[[feature]])) * 100
        
        # Main model: temporal dynamics by outcome
   #     formula_str <- paste(feature, "~ status_3mo * timepoint + tissue + log_n_nodes_c + (1|sample_id)")
        
   #     tryCatch({
   #       model <- lmer(as.formula(formula_str), data = analysis_df)
   #       
   #       Pr(>F)`,
   #       model_type = "continuous"
  #      )
  #      }
  #    }
  #  }
  #})
#}

    # Collect all p-values
    all_p_values <- bind_rows(
      extract_p_values(outcome_tests, "outcome"),
      extract_p_values(tissue_tests, "tissue"),
      extract_p_values(temporal_tests, "temporal"),
      extract_p_values(hla_tests, "hla"),
      #extract_p_values(drtc_tests, "drtc")
    ) %>%
      filter(!is.na(p_value)) %>%
      mutate(
        p_bonferroni = p.adjust(p_value, method = "bonferroni"),
        p_fdr = p.adjust(p_value, method = "BH"),
        sig_raw = p_value < 0.05,
        sig_bonferroni = p_bonferroni < 0.05,
        sig_fdr = p_fdr < 0.05
      )
    
    write_csv(all_p_values, file.path(results_dir, "all_p_values_corrected.csv"))
    
    log_message(sprintf("  Total tests: %d", nrow(all_p_values)))
    log_message(sprintf("  Significant (raw p<0.05): %d", sum(all_p_values$sig_raw)))
    log_message(sprintf("  Significant (FDR<0.05): %d", sum(all_p_values$sig_fdr)))
    log_message(sprintf("  Significant (Bonferroni<0.05): %d", sum(all_p_values$sig_bonferroni)))
    
    log_message("Statistical comparisons complete")
    
    list(
      outcome = outcome_tests,
      tissue = tissue_tests,
      temporal = temporal_tests,
      hla = hla_tests,
     # drtc = drtc_tests,
      corrected_p_values = all_p_values
    )
}

################################################################################
# STEP 6: PREDICTIVE MODELING
################################################################################

step06_predictive_modeling <- function(cfg, unified_df) {
  log_message("=== Building predictive models ===")
  
  models_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels")
  dir.create(models_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Prepare modeling data (use baseline + early timepoint)
  model_data <- unified_df %>%
    filter(timepoint %in% c(0, 3), !is.na(status_3mo)) %>%
    group_by(sample_id, tissue) %>%
    arrange(timepoint) %>%
    mutate(
      # Calculate change from baseline
      across(
        c(density, modularity, mean_degree, global_clust_coef),
        list(
          baseline = ~first(.),
          change = ~last(.) - first(.)
        ),
        .names = "{.col}_{.fn}"
      )
    ) %>%
    filter(timepoint == 3) %>%  # Use month 3 for prediction
    ungroup() %>%
    select(-timepoint) %>%
    mutate(outcome = as.factor(status_3mo))
  
  # Feature selection
  predictor_cols <- c(
    "density", "modularity", "mean_degree", "global_clust_coef",
    "n_communities", "giant_comp_frac",
    "density_baseline", "density_change",
    "modularity_baseline", "modularity_change",
    "mean_degree_baseline", "mean_degree_change",
    "hla_mismatch_num", "tissue"
  )
  
  # Add DRTC features if available
  drtc_cols <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction")
  drtc_cols_present <- intersect(drtc_cols, colnames(model_data))
  predictor_cols <- c(predictor_cols, drtc_cols_present)
  
  # Remove any columns not present
  predictor_cols <- intersect(predictor_cols, colnames(model_data))
  
  model_data_clean <- model_data %>%
    select(all_of(c("outcome", "sample_id", predictor_cols))) %>%
    drop_na()
  
  log_message(sprintf("Modeling data: %d samples, %d features", 
                      nrow(model_data_clean), length(predictor_cols)))
  
  if(nrow(model_data_clean) < 20) {
    log_message("Insufficient data for modeling (< 20 samples)")
    return(NULL)
  }
  
  # Train/test split (patient-level)
  set.seed(42)
  train_patients <- sample(unique(model_data_clean$sample_id), 
                           size = floor(0.7 * n_distinct(model_data_clean$sample_id)))
  
  train_data <- model_data_clean %>% filter(sample_id %in% train_patients)
  test_data <- model_data_clean %>% filter(!sample_id %in% train_patients)
  
  log_message(sprintf("Train: %d samples | Test: %d samples", 
                      nrow(train_data), nrow(test_data)))
  
  # ----- Model 1: Random Forest -----
  log_message("Training Random Forest...")
  
  rf_formula <- as.formula(paste("outcome ~", paste(predictor_cols, collapse = " + ")))
  
  rf_model <- randomForest(
    rf_formula,
    data = train_data %>% select(-sample_id),
    ntree = 500,
    importance = TRUE,
    na.action = na.omit
  )
  
  # Test set predictions
  rf_pred <- predict(rf_model, newdata = test_data)
  rf_conf_matrix <- confusionMatrix(rf_pred, test_data$outcome)
  
  # Feature importance
  rf_importance <- importance(rf_model) %>%
    as.data.frame() %>%
    rownames_to_column("feature") %>%
    arrange(desc(MeanDecreaseGini))
  
  saveRDS(list(
    model = rf_model,
    confusion_matrix = rf_conf_matrix,
    importance = rf_importance,
    train_patients = train_patients
  ), file.path(models_dir, "random_forest_model.rds"))
  
  # ----- Model 2: Logistic Regression (Binary: Reject vs. Stable) -----
  log_message("Training Logistic Regression (Reject vs. Stable)...")
  
  binary_data <- model_data_clean %>%
    filter(outcome %in% c("Reject", "Stable")) %>%
    mutate(outcome_binary = factor(outcome == "Reject", 
                                   levels = c(FALSE, TRUE),
                                   labels = c("Stable", "Reject")))
  
  if(nrow(binary_data) >= 20) {
    train_binary <- binary_data %>% filter(sample_id %in% train_patients)
    test_binary <- binary_data %>% filter(!sample_id %in% train_patients)
    
    glm_formula <- as.formula(paste("outcome_binary ~", 
                                    paste(predictor_cols, collapse = " + ")))
    
    glm_model <- glm(glm_formula, 
                     data = train_binary %>% select(-sample_id, -outcome),
                     family = binomial())
    
    glm_pred_prob <- predict(glm_model, newdata = test_binary, type = "response")
    glm_pred <- factor(ifelse(glm_pred_prob > 0.5, "Reject", "Stable"),
                       levels = c("Stable", "Reject"))
    
    glm_conf_matrix <- confusionMatrix(glm_pred, test_binary$outcome_binary)
    
    saveRDS(list(
      model = glm_model,
      confusion_matrix = glm_conf_matrix,
      model_summary = summary(glm_model)
    ), file.path(models_dir, "logistic_regression_model.rds"))
  }
  
  log_message("Predictive modeling complete")
  
  list(
    rf = rf_model,
    rf_importance = rf_importance,
    rf_performance = rf_conf_matrix,
    glm = if(exists("glm_model")) glm_model else NULL
  )
}

################################################################################
# STEP 7: COMPREHENSIVE VISUALIZATIONS
################################################################################

step07_create_visualizations <- function(cfg, unified_df, stat_results, pred_results) {
  log_message("=== Creating visualizations ===")
  
  viz_dir <- cfg$paths$viz_dir
  dir.create(viz_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Prepare data
  plot_df <- unified_df %>%
    filter(!is.na(status_3mo)) %>%
    mutate(
      timepoint_fac = factor(timepoint, levels = cfg$filters$time_keep),
      status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject"))
    )
  
  # ----- Plot 1: Temporal trajectories by outcome -----
  p1 <- ggplot(plot_df, aes(x = timepoint_fac, y = modularity, 
                            color = status_3mo, group = sample_id)) +
    geom_line(alpha = 0.3) +
    geom_smooth(aes(group = status_3mo), method = "loess", se = TRUE, size = 1) +
    facet_wrap(~tissue) +
    scale_color_manual(values = c("Stable" = "#FDE725", 
                                  "Borderline" = "#21908C", 
                                  "Reject" = "#440154")) +
    labs(title = "Network Modularity Over Time by Outcome",
         x = "Months Post-Transplant", y = "Modularity",
         color = "3-Month Status") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
  
  ggsave(file.path(viz_dir, "temporal_modularity_by_outcome.pdf"), 
         p1, width = 10, height = 6)
  
  # ----- Plot 2: Tissue comparison -----
  p2 <- ggplot(plot_df, aes(x = tissue, y = density, fill = status_3mo)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.3) +
    facet_wrap(~timepoint_fac, nrow = 1) +
    scale_fill_manual(values = c("Stable" = "#FDE725", 
                                 "Borderline" = "#21908C", 
                                 "Reject" = "#440154")) +
    labs(title = "Network Density: PBMC vs Kidney by Outcome",
         x = "Tissue", y = "Network Density", fill = "3-Month Status") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
  
  ggsave(file.path(viz_dir, "tissue_density_comparison.pdf"), 
         p2, width = 12, height = 5)
  
  # ----- Plot 3: HLA mismatch effects -----
  if("hla_mismatch_cat" %in% colnames(plot_df)) {
    p3 <- ggplot(plot_df %>% filter(!is.na(hla_mismatch_cat)), 
                 aes(x = hla_mismatch_cat, y = modularity, color = status_3mo)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.2, alpha = 0.5) +
      facet_grid(tissue ~ timepoint) +
      scale_color_manual(values = c("Stable" = "#FDE725", 
                                    "Borderline" = "#21908C", 
                                    "Reject" = "#440154")) +
      labs(title = "Network Modularity by HLA Mismatch",
           x = "HLA Mismatches", y = "Modularity",
           color = "3-Month Status") +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom")
    
    ggsave(file.path(viz_dir, "hla_mismatch_modularity.pdf"), 
           p3, width = 12, height = 8)
  }
  
  # ----- Plot 4: DRTC fraction by outcome -----
  if("CD8_DRTC_fraction" %in% colnames(plot_df)) {
    drtc_plot_df <- plot_df %>%
      select(sample_id, timepoint, tissue, status_3mo, 
             CD8_DRTC_fraction, CD4_DRTC_fraction) %>%
      pivot_longer(cols = contains("DRTC_fraction"),
                   names_to = "DRTC_type", values_to = "fraction") %>%
      filter(!is.na(fraction))
    
    p4 <- ggplot(drtc_plot_df, aes(x = status_3mo, y = fraction, fill = DRTC_type)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
      facet_grid(tissue ~ timepoint, scales = "free_y") +
      scale_fill_brewer(palette = "Set2") +
      labs(title = "Donor-Reactive T Cell Fraction by Outcome",
           x = "3-Month Status", y = "DRTC Fraction",
           fill = "DRTC Type") +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(viz_dir, "drtc_fraction_by_outcome.pdf"), 
           p4, width = 10, height = 8)
  }
  
  # ----- Plot 5: Feature importance from predictive model -----
  if(!is.null(pred_results) && "rf_importance" %in% names(pred_results)) {
    p5 <- ggplot(pred_results$rf_importance %>% slice(1:15),
                 aes(x = reorder(feature, MeanDecreaseGini), 
                     y = MeanDecreaseGini)) +
      geom_col(fill = "steelblue") +
      coord_flip() +
      labs(title = "Top 15 Features for Outcome Prediction",
           x = "Feature", y = "Mean Decrease in Gini") +
      theme_bw(base_size = 12)
    
    ggsave(file.path(viz_dir, "feature_importance.pdf"), 
           p5, width = 8, height = 6)
  }
  
  # ----- Plot 6: Baseline vs Change metrics -----
  change_df <- plot_df %>%
    filter(timepoint %in% c(0, 3)) %>%
    group_by(sample_id, tissue, status_3mo) %>%
    summarise(
      modularity_baseline = first(modularity),
      modularity_change = last(modularity) - first(modularity),
      .groups = "drop"
    ) %>%
    filter(!is.na(modularity_baseline), !is.na(modularity_change))
  
  p6 <- ggplot(change_df, aes(x = modularity_baseline, y = modularity_change,
                              color = status_3mo, shape = tissue)) +
    geom_point(size = 3, alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_color_manual(values = c("Stable" = "#FDE725", 
                                  "Borderline" = "#21908C", 
                                  "Reject" = "#440154")) +
    labs(title = "Baseline Modularity vs. Early Change (0-3 months)",
         x = "Baseline Modularity", y = "Change in Modularity",
         color = "3-Month Status", shape = "Tissue") +
    theme_bw(base_size = 12) +
    theme(legend.position = "right")
  
  ggsave(file.path(viz_dir, "baseline_vs_change.pdf"), 
         p6, width = 10, height = 6)
  
  log_message("Visualizations complete")
}
