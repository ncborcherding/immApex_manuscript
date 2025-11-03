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
  library(ggalluvial)
  library(ggeffects)
})

safe_density <- function(g) if (igraph::vcount(g) > 1) igraph::edge_density(g) else 0

giant_component_fraction <- function(g) {
  if (igraph::vcount(g) == 0) return(0)
  comp <- igraph::components(g)
  max(comp$csize) / igraph::vcount(g)
}

#' Compute assortativity for binary node attribute
compute_assortativity <- function(g, node_flag) {
  if(vcount(g) == 0 || is.null(node_flag) || length(node_flag) == 0) {
    return(NA_real_)
  }
  
  vertex_names <- V(g)$name
  if(!is.null(names(node_flag))) {
    node_types <- node_flag[vertex_names]
  } else if(length(node_flag) == vcount(g)) {
    node_types <- node_flag
  } else {
    return(NA_real_)
  }
  
  # Convert to integer (0 and 1) - igraph requires non-negative integers
  node_types_int <- as.integer(node_types)
  node_types_int[is.na(node_types_int)] <- 0L
  
  if(all(node_types_int == 0) || all(node_types_int == 1)) {
    return(NA_real_)
  }
  
  tryCatch({
    assortativity_nominal(g, types = node_types_int, directed = FALSE)
  }, error = function(e) NA_real_)
}

#' Create mixing matrix for node types
mixing_matrix_df <- function(g, node_types) {
  if(vcount(g) == 0 || ecount(g) == 0) {
    return(tibble(from = character(), to = character(), 
                  count = integer(), frac = numeric()))
  }
  
  vertex_names <- V(g)$name
  if(!is.null(names(node_types))) {
    types <- node_types[vertex_names]
  } else if(length(node_types) == vcount(g)) {
    types <- node_types
    names(types) <- vertex_names
  } else {
    return(tibble(from = character(), to = character(), 
                  count = integer(), frac = numeric()))
  }
  el <- as_edgelist(g, names = TRUE)
  from_types <- types[el[,1]]
  to_types <- types[el[,2]]
  
  edge_type_pairs <- data.frame(
    from = pmin(from_types, to_types),
    to = pmax(from_types, to_types),
    stringsAsFactors = FALSE
  )
  mixing <- edge_type_pairs %>%
    count(from, to, name = "count") %>%
    mutate(frac = count / sum(count))
  
  all_types <- unique(c(from_types, to_types))
  all_types <- all_types[!is.na(all_types)]
  
  if(length(all_types) > 0) {
    all_combos <- expand.grid(from = all_types, to = all_types, 
                              stringsAsFactors = FALSE) %>%
      filter(from <= to) %>%
      as_tibble()
    mixing <- all_combos %>%
      left_join(mixing, by = c("from", "to")) %>%
      mutate(count = replace_na(count, 0L), frac = replace_na(frac, 0))
  }
  mixing
}

bootstrap_graph_metrics <- function(g, B = 200, seed = 1) {
  set.seed(seed)
  if (igraph::vcount(g) == 0) return(tibble::tibble(metric = character(), mean = numeric(), lwr = numeric(), upr = numeric()))
  vnames <- igraph::V(g)$name
  Tm <- replicate(B, {
    keep <- unique(sample(vnames, length(vnames), replace = TRUE))
    gs <- igraph::induced_subgraph(g, vids = keep)
    c(
      density          = safe_density(gs),
      mean_degree      = if (igraph::vcount(gs) > 0) mean(igraph::degree(gs)) else 0,
      global_clust     = if (igraph::vcount(gs) > 2) igraph::transitivity(gs, type="global") else 0,
      giant_comp_frac  = giant_component_fraction(gs),
      n_components     = igraph::components(gs)$no
    )
  })
  df <- tibble::as_tibble(t(Tm))
  dplyr::summarise_all(df, ~stats::quantile(., probs = c(0.5, 0.025, 0.975), na.rm = TRUE)) |>
    tidyr::pivot_longer(dplyr::everything(), names_to = c("metric",".stat"), names_sep = "_") |>
    tidyr::pivot_wider(names_from = ".stat", values_from = value) |>
    dplyr::rename(mean = `50%`, lwr = `2.5%`, upr = `97.5%`)
}

threshold_sensitivity <- function(edgelist, weight_col = "weight", thresholds = 0:3) {
  purrr::map_dfr(thresholds, function(th) {
    e2 <- edgelist
    if (weight_col %in% names(edgelist)) e2 <- dplyr::filter(edgelist, .data[[weight_col]] <= th)
    g  <- igraph::graph_from_data_frame(e2, directed = FALSE)
    tibble::tibble(
      threshold = th,
      n_nodes = igraph::vcount(g),
      n_edges = igraph::ecount(g),
      giant_comp_frac = giant_component_fraction(g),
      density = safe_density(g)
    )
  })
}

# Consistent color mapping for outcomes
.outcome_cols <- c("Stable" = "#FDE725", "Borderline" = "#21908C", "Reject" = "#440154")

# Helper: try to save a plot with safe defaults
.save_plot <- function(path, p, width = 10, height = 6) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggsave(path, p, width = width, height = height, limitsize = FALSE)
}

# Helper: check columns
.has_cols <- function(df, cols) all(cols %in% colnames(df))

# Helper: partial effect plot from a fitted model (ggeffects)
.plot_partial_effect <- function(model, var, title_txt) {
  eff <- ggeffects::ggpredict(model, terms = paste0(var, " [all]"))
  ggplot(eff, aes(x = x, y = predicted, ymin = conf.low, ymax = conf.high)) +
    geom_ribbon(alpha = 0.2) + geom_line() +
    labs(title = title_txt, x = var, y = "Predicted value") +
    theme_bw(base_size = 11)
}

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
    if(is.null(test)) {
      return(NULL)
    }
    result <- NULL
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
    else if("linear_time" %in% names(test)) {
      tryCatch({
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
    else if("categorical" %in% names(test) || "continuous" %in% names(test)) {
      tryCatch({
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
# NOTE: Data import and preprocessing is handled by step01_unified_import()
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
            normalize = "length",
            ids = combined_rep$amino_acid,
            threshold = cfg$network$similarity_threshold
          )
          
          # Attach node metadata (v for each amino_acid) for downstream matching
          node_meta <- combined_rep %>% 
            dplyr::distinct(amino_acid, v)
          
          # Annotate with DRTC status
          if (patient %in% names(drtc_clones)) {
            drtc_labels <- list()
            if ("CD8" %in% names(drtc_clones[[patient]])) {
              drtc_labels$CD8_DRTC <- drtc_clones[[patient]]$CD8
            }
            if ("CD4" %in% names(drtc_clones[[patient]])) {
              drtc_labels$CD4_DRTC <- drtc_clones[[patient]]$CD4
            }
            
            network <- list(
              edges = network,
              node_meta = node_meta, 
              drtc_labels = drtc_labels,
              metadata = subset_meta
            )
          } else {
            network <- list(
              edges = network,
              node_meta = node_meta, 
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
    
    # Attach vertex metadata for V gene
    if (!is.null(network_obj$node_meta)) {
      nm <- network_obj$node_meta
      nm <- nm %>% dplyr::rename(id = amino_acid) %>% dplyr::distinct(id, v)
      # ensure 1:1 mapping by id; if multiple V per AA slipped in, keep first
      nm <- nm %>% dplyr::group_by(id) %>% dplyr::slice(1) %>% dplyr::ungroup()
      igraph::V(g)$id <- igraph::V(g)$name
      # fill vertex attribute 'v' by id
      Vv <- nm$v[match(igraph::V(g)$id, nm$id)]
      igraph::V(g)$v <- Vv
    }
    
    # --- Basic Network Metrics ---
    deg <- degree(g)
    pr <- page_rank(g)$vector
    eig <- eigen_centrality(g)$vector
    clcoef <- transitivity(g, type = "local")
    clcoef[is.nan(clcoef)] <- 0
    
    # Community detection
    comm <- cluster_louvain(g, resolution = 1.0)
    
    community_churn <- tibble::tibble()
    if (!is.null(previous_network)) {
      prev_g <- igraph::graph_from_data_frame(previous_network$edges, directed = FALSE)
      prev_comm <- igraph::cluster_louvain(prev_g) # use same algorithm
      prev_map <- igraph::membership(prev_comm)
      curr_map <- igraph::membership(comm)
      common <- intersect(names(prev_map), names(curr_map))
      if (length(common)) {
        community_churn <- tibble::tibble(
          node_id  = common,
          prev_comm = as.integer(prev_map[common]),
          curr_comm = as.integer(curr_map[common])
        )
      }
    }
    
    
    # Node-level metrics
    node_metrics <- tibble::tibble(
      node_id = names(deg),
      degree = deg,
      pagerank = pr,
      eigen_centrality = eig,
      clust_coef = clcoef,
      community_id = igraph::membership(comm),
      v = dplyr::coalesce(igraph::V(g)$v, NA_character_)
    )
    
    
    # --- DRTC Integration ---
    if(!is.null(drtc_labels) && length(drtc_labels) > 0) {
      # union of DRTC amino_acid sequences
      drtc_all_nodes <- unique(unlist(lapply(drtc_labels, function(x) {
        if (is.data.frame(x) && "amino_acid" %in% colnames(x)) x$amino_acid else x
      })))
      
      # mark nodes that are DRTC by (amino_acid) first
      drtc_by_aa <- setNames(igraph::V(g)$name %in% drtc_all_nodes, igraph::V(g)$name)
      
      # optionally refine to (v, aa) if both are present in labels & vertex attribute
      for (drtc_type in names(drtc_labels)) {
        lbl <- drtc_labels[[drtc_type]]
        if (is.data.frame(lbl) && all(c("v","amino_acid") %in% names(lbl)) && !all(is.na(igraph::V(g)$v))) {
          key_lbl <- paste(lbl$v, lbl$amino_acid, sep = ":")
          key_vtx <- paste(igraph::V(g)$v, igraph::V(g)$name, sep = ":")
          hit <- key_vtx %in% key_lbl
          # store a logical column per type in the node table later
          assign(paste0("flag_", drtc_type), setNames(hit, igraph::V(g)$name))
        } else {
          assign(paste0("flag_", drtc_type), drtc_by_aa)
        }
      }
      
      # Attach DRTC flags (if defined above)
      if (exists("flag_CD8_DRTC", inherits = FALSE)) {
        node_metrics$CD8_DRTC <- flag_CD8_DRTC[node_metrics$node_id]
      } else {
        node_metrics$CD8_DRTC <- FALSE
      }
      if (exists("flag_CD4_DRTC", inherits = FALSE)) {
        node_metrics$CD4_DRTC <- flag_CD4_DRTC[node_metrics$node_id]
      } else {
        node_metrics$CD4_DRTC <- FALSE
      }
      
      # Node-level metrics of homophily & constraint for union of DRTC nodes
      drtc_in_network <- names(drtc_by_aa)[drtc_by_aa]
      if (length(drtc_in_network) > 0) {
        drtc_constraints <- igraph::constraint(g, nodes = drtc_in_network)
        
        # homophily (neighbors also DRTC)
        drtc_homophily <- purrr::map_dfr(drtc_in_network, function(n) {
          nbr_ids <- igraph::as_ids(igraph::neighbors(g, n))
          n_neighbors <- length(nbr_ids)
          hom <- if (n_neighbors > 0) mean(nbr_ids %in% drtc_in_network) else NA_real_
          tibble::tibble(node_id = n, drtc_homophily = hom)
        })
        
        drtc_node_metrics <- tibble::tibble(
          node_id = names(drtc_constraints),
          drtc_constraint = drtc_constraints
        ) |>
          dplyr::left_join(drtc_homophily, by = "node_id")
      } else {
        drtc_node_metrics <- tibble::tibble(node_id = character(), drtc_constraint = numeric(), drtc_homophily = numeric())
      }
    }
    
    # Community-level DRTC enrichment (hypergeometric) per community
    comm_drtc_enrichment <- tibble::tibble()
    if (any(node_metrics$CD8_DRTC | node_metrics$CD4_DRTC)) {
      node_metrics$DRTC_any <- node_metrics$CD8_DRTC | node_metrics$CD4_DRTC
      comm_drtc_enrichment <- purrr::map_dfr(unique(node_metrics$community_id), function(cid) {
        cm <- dplyr::filter(node_metrics, community_id == cid)
        n_comm   <- nrow(cm)
        total_n  <- nrow(node_metrics)
        drtc_tot <- sum(node_metrics$DRTC_any)
        drtc_in  <- sum(cm$DRTC_any)
        p_val <- phyper(q = drtc_in - 1, m = drtc_tot, n = total_n - drtc_tot, k = n_comm, lower.tail = FALSE)
        tibble::tibble(
          community_id = cid,
          DRTC_count = drtc_in,
          DRTC_enrichment_p = p_val,
          CD8_DRTC_count = sum(cm$CD8_DRTC),
          CD4_DRTC_count = sum(cm$CD4_DRTC)
        )
      })
    }
    
    # --- Graph-level metrics ---
    comp <- components(g)
    
    graph_metrics <- tibble(
      n_nodes = igraph::vcount(g),
      n_edges = igraph::ecount(g),
      density = safe_density(g),
      mean_degree = mean(deg),
      sd_degree = stats::sd(deg),
      global_clust_coef = if (igraph::vcount(g) > 2) igraph::transitivity(g, type = "global") else NA_real_,
      mean_local_clust = mean(clcoef, na.rm = TRUE),
      n_components = comp$no,
      giant_comp_frac = giant_component_fraction(g),
      modularity = igraph::modularity(comm),
      n_communities = length(unique(igraph::membership(comm)))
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
    
    if (all(c("CD8_DRTC","CD4_DRTC") %in% names(node_metrics))) {
      drtc_union_flag <- setNames(node_metrics$CD8_DRTC | node_metrics$CD4_DRTC, node_metrics$node_id)
      graph_metrics$assortativity_drtc <- compute_assortativity(g, drtc_union_flag)
      mix <- mixing_matrix_df(g, ifelse(drtc_union_flag, "DRTC", "Non-DRTC"))
      graph_metrics$mix_drtc_drtc <- mix %>% dplyr::filter(from=="DRTC", to=="DRTC") %>% dplyr::pull(frac) %>% dplyr::first()
      graph_metrics$mix_drtc_nond <- mix %>% dplyr::filter(from=="DRTC", to=="Non-DRTC") %>% dplyr::pull(frac) %>% dplyr::first()
      graph_metrics$mix_nond_nond <- mix %>% dplyr::filter(from=="Non-DRTC", to=="Non-DRTC") %>% dplyr::pull(frac) %>% dplyr::first()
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
            density = safe_density(subgraph)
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
      cluster_metrics = cluster_metrics,
      community_churn = community_churn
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
      pattern <- paste0("^", patient, "_tp\\d+_", tissue, "_Network\\.rds$")
      patient_tissue_files <- list.files(network_dir, pattern = pattern, full.names = TRUE)
      available_tps <- stringr::str_match(basename(patient_tissue_files), "_tp(\\d+)_")[,2] |> as.integer()
      prev_tp <- if (any(available_tps < timepoint)) max(available_tps[available_tps < timepoint]) else NA_integer_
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
        formula_str <- paste(feature, "~ status_3mo + timepoint + tissue + log_n_nodes_c + (1|sample_id)")
        
        tryCatch({
          model <- lmer(as.formula(formula_str), data = analysis_df, REML = FALSE)
          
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
          model <- lmer(as.formula(formula_str), data = analysis_df, REML = FALSE)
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
          model_linear <- lmer(as.formula(formula_linear), data = analysis_df, REML = FALSE)
          model_factor <- lmer(as.formula(formula_factor), data = analysis_df, REML = FALSE)
          
          # Compare models with likelihood ratio test
          model_comparison <- anova(model_linear, model_factor)
          
          temporal_tests[[feature]] <- list(
            feature = feature,
            linear_time = list(
              model = model_linear,
              model_summary = summary(model_linear),
              anova = anova(model_linear),
              fixed_effects = fixef(model_linear)
            ),
            nonlinear_time = list(
              model = model_factor,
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
          model_cat <- lmer(as.formula(formula_cat), data = analysis_df, REML = FALSE)
          model_num <- lmer(as.formula(formula_num), data = analysis_df, REML = FALSE)
          
          # Compare models
          model_comparison <- anova(model_cat, model_num)
          
          hla_tests[[feature]] <- list(
            feature = feature,
            categorical = list(
              model = model_cat,
              model_summary = summary(model_cat),
              anova = anova(model_cat),
              fixed_effects = fixef(model_cat)
            ),
            continuous = list(
              model = model_num,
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
    log_message("Testing DRTC associations with outcomes...")
    
    drtc_features <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction", 
                       "CD8_DRTC_connectivity", "CD4_DRTC_connectivity")
    
    drtc_tests <- list()
    
    for(feature in drtc_features) {
      if(feature %in% colnames(analysis_df)) {
        
        # Check for zero-inflation
        n_zeros <- sum(analysis_df[[feature]] == 0, na.rm = TRUE)
        pct_zeros <- n_zeros / sum(!is.na(analysis_df[[feature]])) * 100
        
        # Main model: temporal dynamics by outcome
        formula_str <- paste(feature, "~ status_3mo * timepoint + tissue + log_n_nodes_c + (1|sample_id)")
        
        tryCatch({
          model <- lmer(as.formula(formula_str), data = analysis_df)
          
          drtc_tests[[feature]] <- list(
            feature = feature,
            model_summary = summary(model),
            anova = anova(model),
            fixed_effects = fixef(model),
            percent_zeros = pct_zeros
          )
          
          # If high zero-inflation, also test presence/absence
          if(pct_zeros > 30) {
            log_message(sprintf("  %s has %.1f%% zeros - testing presence/absence", 
                                feature, pct_zeros))
            
            analysis_df_binary <- analysis_df %>%
              mutate(has_drtc = .data[[feature]] > 0)
            
            formula_binary <- "has_drtc ~ status_3mo * timepoint + tissue + log_n_nodes_c + (1|sample_id)"
            model_binary <- glmer(as.formula(formula_binary), 
                                  data = analysis_df_binary,
                                  family = binomial())
            
            drtc_tests[[feature]]$binary_model <- list(
              model_summary = summary(model_binary),
              anova = anova(model_binary)
            )
          }
        }, error = function(e) {
          log_message(sprintf("  Failed to fit model for %s: %s", feature, e$message))
          drtc_tests[[feature]] <- NULL
        })
      }
    }
    
    saveRDS(drtc_tests, file.path(results_dir, "drtc_comparisons.rds"))

    # ----- Multiple Testing Correction -----
    log_message("Applying multiple testing correction...")
    
    # Collect all p-values
    all_p_values <- bind_rows(
      extract_p_values(outcome_tests, "outcome"),
      extract_p_values(tissue_tests, "tissue"),
      extract_p_values(temporal_tests, "temporal"),
      extract_p_values(hla_tests, "hla"),
      #extract_p_values(drtc_tests, "drtc")
    ) %>%
      filter(!is.na(p_value)) %>%
      dplyr::group_by(comparison, feature) %>%
      dplyr::mutate(
        p_bonferroni_within = p.adjust(p_value, method = "bonferroni"),
        p_fdr_within        = p.adjust(p_value, method = "BH")
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        sig_raw  = p_value < 0.05,
        sig_fdr  = p_fdr_within < 0.05,
        sig_bonf = p_bonferroni_within < 0.05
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
      drtc = drtc_tests,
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
  message("Creating visualizations…")
  viz_dir <- cfg$paths$viz_dir
  dir.create(viz_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ---------------------------------------------------------------------------
  # Prepare data
  # ---------------------------------------------------------------------------
  plot_df <- unified_df %>%
    filter(!is.na(status_3mo)) %>%
    mutate(
      timepoint_fac = factor(timepoint, levels = cfg$filters$time_keep),
      status_3mo    = factor(status_3mo, levels = c("Stable", "Borderline", "Reject"))
    )
  
  # ---------------------------------------------------------------------------
  # Plot 1: Temporal trajectories (Modularity) by outcome (existing, tightened)
  # ---------------------------------------------------------------------------
  if (.has_cols(plot_df, c("modularity", "status_3mo", "timepoint_fac", "sample_id", "tissue"))) {
    p1 <- ggplot(plot_df, aes(x = timepoint_fac, y = modularity,
                              color = status_3mo, group = sample_id)) +
      geom_line(alpha = 0.3) +
      geom_smooth(aes(group = status_3mo), method = "loess", se = TRUE, linewidth = 1) +
      facet_wrap(~ tissue) +
      scale_color_manual(values = .outcome_cols) +
      labs(title = "Network Modularity Over Time by Outcome",
           x = "Months Post-Transplant", y = "Modularity", color = "3-Month Status") +
      theme_bw(base_size = 12) + theme(legend.position = "bottom")
    .save_plot(file.path(viz_dir, "temporal_modularity_by_outcome.pdf"), p1, width = 10, height = 6)
  }
  
  # ---------------------------------------------------------------------------
  # Plot 2: Tissue comparison — density vs outcome across time (existing)
  # ---------------------------------------------------------------------------
  if (.has_cols(plot_df, c("density", "status_3mo", "timepoint_fac", "tissue"))) {
    p2 <- ggplot(plot_df, aes(x = tissue, y = density, fill = status_3mo)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      facet_wrap(~ timepoint_fac, nrow = 1) +
      scale_fill_manual(values = .outcome_cols) +
      labs(title = "Network Density: PBMC vs Kidney by Outcome",
           x = "Tissue", y = "Network Density", fill = "3-Month Status") +
      theme_bw(base_size = 12) + theme(legend.position = "bottom")
    .save_plot(file.path(viz_dir, "tissue_density_comparison.pdf"), p2, width = 12, height = 5)
  }
  
  # ---------------------------------------------------------------------------
  # Plot 3: HLA mismatch vs modularity (existing)
  # ---------------------------------------------------------------------------
  if (.has_cols(plot_df, c("hla_mismatch_cat", "modularity", "status_3mo", "tissue", "timepoint"))) {
    p3 <- ggplot(plot_df %>% filter(!is.na(hla_mismatch_cat)),
                 aes(x = hla_mismatch_cat, y = modularity, color = status_3mo)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.2, alpha = 0.5) +
      facet_grid(tissue ~ timepoint) +
      scale_color_manual(values = .outcome_cols) +
      labs(title = "Network Modularity by HLA Mismatch",
           x = "HLA Mismatches", y = "Modularity", color = "3-Month Status") +
      theme_bw(base_size = 11) + theme(legend.position = "bottom")
    .save_plot(file.path(viz_dir, "hla_mismatch_modularity.pdf"), p3, width = 12, height = 8)
  }
  
  # ---------------------------------------------------------------------------
  # Plot 4: DRTC fraction by outcome (existing)
  # ---------------------------------------------------------------------------
  drtc_frac_cols <- intersect(colnames(plot_df), c("CD8_DRTC_fraction", "CD4_DRTC_fraction"))
  if (length(drtc_frac_cols) > 0 && .has_cols(plot_df, c("status_3mo","tissue","timepoint"))) {
    drtc_plot_df <- plot_df %>%
      select(sample_id, timepoint, tissue, status_3mo, all_of(drtc_frac_cols)) %>%
      pivot_longer(cols = contains("DRTC_fraction"),
                   names_to = "DRTC_type", values_to = "fraction") %>%
      filter(!is.na(fraction))
    if (nrow(drtc_plot_df)) {
      p4 <- ggplot(drtc_plot_df, aes(x = status_3mo, y = fraction, fill = DRTC_type)) +
        geom_boxplot(outlier.shape = NA) +
        geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
        facet_grid(tissue ~ timepoint, scales = "free_y") +
        scale_fill_brewer(palette = "Set2") +
        labs(title = "Donor-Reactive T Cell Fraction by Outcome",
             x = "3-Month Status", y = "DRTC Fraction", fill = "DRTC Type") +
        theme_bw(base_size = 11) +
        theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
      .save_plot(file.path(viz_dir, "drtc_fraction_by_outcome.pdf"), p4, width = 10, height = 8)
    }
  }
  
  # ---------------------------------------------------------------------------
  # Plot 5: Feature importance from predictive model 
  # ---------------------------------------------------------------------------
  if (!is.null(pred_results) && "rf_importance" %in% names(pred_results)) {
    top_imp <- pred_results$rf_importance %>% dplyr::slice(1:min(15, n()))
    if (.has_cols(top_imp, c("feature","MeanDecreaseGini"))) {
      p5 <- ggplot(top_imp, aes(x = reorder(feature, MeanDecreaseGini), y = MeanDecreaseGini)) +
        geom_col() + coord_flip() +
        labs(title = "Top 15 Features for Outcome Prediction", x = "Feature", y = "Mean Decrease in Gini") +
        theme_bw(base_size = 12)
      .save_plot(file.path(viz_dir, "feature_importance.pdf"), p5, width = 8, height = 6)
    }
  }
  
  # ---------------------------------------------------------------------------
  # Plot 6: Baseline vs Change in modularity 
  # ---------------------------------------------------------------------------
  if (.has_cols(plot_df, c("modularity","timepoint","sample_id","tissue","status_3mo"))) {
    change_df <- plot_df %>%
      filter(timepoint %in% c(0, 3)) %>%
      group_by(sample_id, tissue, status_3mo) %>%
      summarize(
        modularity_baseline = first(modularity),
        modularity_change   = last(modularity) - first(modularity),
        .groups = "drop"
      ) %>%
      filter(!is.na(modularity_baseline), !is.na(modularity_change))
    if (nrow(change_df)) {
      p6 <- ggplot(change_df, aes(x = modularity_baseline, y = modularity_change,
                                  color = status_3mo, shape = tissue)) +
        geom_point(size = 3, alpha = 0.7) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        scale_color_manual(values = .outcome_cols) +
        labs(title = "Baseline Modularity vs. Early Change (0 → 3 months)",
             x = "Baseline Modularity", y = "Δ Modularity (3m - 0m)",
             color = "3-Month Status", shape = "Tissue") +
        theme_bw(base_size = 12) + theme(legend.position = "right")
      .save_plot(file.path(viz_dir, "baseline_vs_change.pdf"), p6, width = 10, height = 6)
    }
  }
  
  # ---------------------------------------------------------------------------
  # Multi-metric panels over time 
  # ---------------------------------------------------------------------------
  metrics_to_plot <- intersect(
    c("modularity","density","mean_degree","global_clust_coef","giant_comp_frac","n_communities"),
    colnames(plot_df)
  )
  if (length(metrics_to_plot)) {
    long_metrics <- plot_df %>%
      select(sample_id, tissue, timepoint, status_3mo, all_of(metrics_to_plot)) %>%
      pivot_longer(cols = all_of(metrics_to_plot), names_to = "metric", values_to = "value")
    pA <- ggplot(long_metrics, aes(x = factor(timepoint), y = value,
                                   group = sample_id, color = status_3mo)) +
      geom_line(alpha = 0.25) +
      geom_smooth(aes(group = status_3mo), method = "loess", se = TRUE, linewidth = 0.8) +
      facet_grid(metric ~ tissue, scales = "free_y") +
      scale_color_manual(values = .outcome_cols) +
      labs(title = "Network metrics over time by outcome", x = "Months", y = NULL, color = "3-Month Status") +
      theme_bw(base_size = 11) + theme(legend.position = "bottom")
    .save_plot(file.path(viz_dir, "metrics_over_time_panel.pdf"), pA, width = 12, height = 10)
  }
  
  # ---------------------------------------------------------------------------
  # Turnover metrics (node_turnover, node_retention, edge_jaccard) over time
  # ---------------------------------------------------------------------------
  turnover_cols <- intersect(c("node_turnover","node_retention","edge_jaccard"), colnames(plot_df))
  if (length(turnover_cols) && .has_cols(plot_df, c("sample_id","tissue","timepoint","status_3mo"))) {
    turn_df <- plot_df %>%
      select(sample_id, tissue, timepoint, status_3mo, all_of(turnover_cols)) %>%
      pivot_longer(cols = all_of(turnover_cols), names_to = "metric", values_to = "value") %>%
      distinct()
    if (nrow(turn_df)) {
      pC <- ggplot(turn_df, aes(x = factor(timepoint), y = value,
                                color = status_3mo, group = sample_id)) +
        geom_line(alpha = 0.3) + geom_point(alpha = 0.6) +
        facet_grid(metric ~ tissue, scales = "free_y") +
        scale_color_manual(values = .outcome_cols) +
        labs(title = "Network turnover metrics over time",
             x = "Months", y = NULL, color = "3-Month Status") +
        theme_bw(base_size = 11) + theme(legend.position = "bottom")
      .save_plot(file.path(viz_dir, "turnover_metrics.pdf"), pC, width = 12, height = 9)
    }
  }
  
  # ---------------------------------------------------------------------------
  # Community churn alluvial 
  # ---------------------------------------------------------------------------
  metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", "Stratified")
  churn_files <- list.files(metrics_dir, pattern = "_Metrics\\.rds$", full.names = TRUE)
  if (length(churn_files)) {
    churn_df <- purrr::map_dfr(churn_files, function(f){
       m <- readRDS(f)
      if (!is.null(m$community_churn) && nrow(m$community_churn)) {
        gm <- m$graph_metrics %>% slice(1) %>% select(sample_id, tissue, timepoint)
        m$community_churn %>% bind_cols(gm)
      } else tibble()
    })
    if (nrow(churn_df) && .has_cols(churn_df, c("prev_comm","curr_comm"))) {
      pB <- ggplot(churn_df, aes(axis1 = prev_comm, axis2 = curr_comm)) +
        ggalluvial::geom_alluvium(aes(fill = tissue), alpha = 0.6) +
        ggalluvial::geom_stratum(width = 0.15) +
        ggalluvial::geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
        facet_wrap(~ paste(sample_id, "tp", timepoint)) +
        labs(title = "Community assignment transitions (prev → current)", x = NULL, y = "Node count") +
        theme_bw(base_size = 10) + theme(legend.position = "bottom")
      .save_plot(file.path(viz_dir, "community_churn_alluvial.pdf"), pB, width = 12, height = 8)
    }
  }

  
  # ---------------------------------------------------------------------------
  # DRTC enrichment volcano-like dot plot (−log10 p) per community
  # ---------------------------------------------------------------------------
  {
    metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", "Stratified")
    cm_files <- list.files(metrics_dir, pattern = "_Metrics\\.rds$", full.names = TRUE)
    if (length(cm_files)) {
      volc_df <- purrr::map_dfr(cm_files, function(f){
        m <- readRDS(f)
        if (!is.null(m$cluster_metrics) && nrow(m$cluster_metrics)) {
          gm <- m$graph_metrics %>% slice(1) %>% select(sample_id, tissue, timepoint, status_3mo)
          pcols <- grep("_DRTC_enrichment_p$", names(m$cluster_metrics), value = TRUE)
          if (length(pcols)) {
            m$cluster_metrics %>%
              select(community_id, all_of(pcols)) %>%
              pivot_longer(cols = all_of(pcols), names_to = "drtc_type", values_to = "p") %>%
              mutate(logp = -log10(p + 1e-12)) %>%
              bind_cols(gm)
          } else tibble()
        } else tibble()
      })
      if (nrow(volc_df)) {
        pD <- ggplot(volc_df, aes(x = community_id, y = logp, color = tissue)) +
          geom_point(alpha = 0.7) +
          facet_grid(drtc_type ~ status_3mo, scales = "free_y") +
          labs(title = "Community-level DRTC enrichment (−log10 p)", x = "Community", y = "−log10 p") +
          theme_bw(base_size = 10) + theme(legend.position = "bottom")
        .save_plot(file.path(viz_dir, "drtc_enrichment_volcano.pdf"), pD, width = 12, height = 8)
      }
    }
  }
  
  # ---------------------------------------------------------------------------
  # Correlation heatmap among graph metrics (Spearman)
  # ---------------------------------------------------------------------------
  corr_candidates <- intersect(c("modularity","density","mean_degree","global_clust_coef",
                                 "giant_comp_frac","n_communities"), colnames(unified_df))
  if (length(corr_candidates) >= 3) {
    wide <- unified_df %>% select(all_of(corr_candidates)) %>% drop_na()
    if (nrow(wide) > 3) {
      cmat <- suppressWarnings(cor(wide, method = "spearman"))
      dfc <- as.data.frame(as.table(cmat))
      names(dfc) <- c("Var1","Var2","rho")
      pF <- ggplot(dfc, aes(Var1, Var2, fill = rho)) +
        geom_tile() +
        geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
        scale_fill_distiller(type = "div", direction = 1) +
        coord_equal() +
        labs(title = "Spearman correlations among network metrics", x = NULL, y = NULL, fill = "ρ") +
        theme_bw(base_size = 11) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      .save_plot(file.path(viz_dir, "metric_correlation_heatmap.pdf"), pF, width = 7, height = 6)
    }
  }
  
  # ---------------------------------------------------------------------------
  # Partial effects for HLA mismatch on a chosen feature (e.g., modularity)
  # ---------------------------------------------------------------------------
  if (!is.null(stat_results) && !is.null(stat_results$hla)) {
    # Try common feature names; adjust as needed
    feature_try <- intersect(c("modularity","density","mean_degree","global_clust_coef"), names(stat_results$hla))
    for (feat in feature_try) {
      hla_obj <- stat_results$hla[[feat]]
      if (is.list(hla_obj) && !is.null(hla_obj$continuous) && !is.null(hla_obj$continuous$model)) {
        pE <- .plot_partial_effect(hla_obj$continuous$model,
                                   var = "hla_mismatch_num",
                                   title_txt = paste("HLA mismatch effect on", feat))
        if (!is.null(pE)) {
          .save_plot(file.path(viz_dir, paste0("partial_hla_", feat, ".pdf")), pE, width = 6, height = 4)
        }
      }
    }
  }
  
  message("Visualizations complete.")
}
