################################################################################
# OPTIMIZED TCR NETWORK ANALYSIS PIPELINE
# Focus: Temporal, Tissue, Clinical, and HLA-associated network changes
# Key addition: Integration of donor-reactive T cells (DRTCs)
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
  library(lme4)
  library(broom)
  library(lme4)
  library(broom.mixed)
  library(lmerTest)
  library(effectsize)
  library(MuMIn)
  library(caret)
  library(randomForest)
  library(ggplot2)
  library(patchwork)
  library(ggalluvial)
  library(ggeffects)
  library(ggpubr)
  library(ggrepel)
  library(corrplot)
  library(viridis)
  library(scales)
  library(gridExtra)
  library(ggridges)
  library(ggsignif)
  library(emmeans)
})


# Helper function for Cliff's delta (if effectsize package not available)
cliff.delta <- function(x, y) {
  nx <- length(x)
  ny <- length(y)
  
  mat <- outer(x, y, FUN = function(a, b) sign(a - b))
  delta <- sum(mat) / (nx * ny)
  
  return(list(estimate = delta))
}

# Helper function for correlation test with p-values
cor.mtest <- function(mat, conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  for(i in 1:(n-1)) {
    for(j in (i+1):n) {
      tmp <- cor.test(mat[,i], mat[,j], method = "spearman")
      p.mat[i,j] <- p.mat[j,i] <- tmp$p.value
    }
  }
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
  return(list(p = p.mat))
}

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
    
    if(!is.null(drtc_labels) && length(drtc_labels) > 0 && nrow(comm_drtc_enrichment) > 0) {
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
  
  step05_statistical_analysis <- function(cfg, unified_df) {
    

    
    message("Starting integrated statistical analysis (Steps 5-6)...")
    
    # Initialize results storage
    results <- list(
      temporal = list(),
      tissue = list(),
      clinical = list(),
      hla = list(),
      drtc = list(),
      summary = list()
    )
    
    # Prepare data
    analysis_df <- unified_df %>%
      filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
      mutate(
        tissue = factor(tissue),
        status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")),
        timepoint_factor = factor(timepoint)
      )
    
    # Define metrics to analyze
    network_metrics <- c("modularity", "density", "mean_degree", 
                         "global_clust_coef", "giant_comp_frac", "n_communities")
    
    # Check which metrics are actually present
    available_metrics <- intersect(network_metrics, colnames(analysis_df))
    
    # Check for DRTC columns
    drtc_cols <- grep("DRTC", colnames(analysis_df), value = TRUE)
    
    # Check for HLA columns
    hla_cols <- grep("hla|HLA", colnames(analysis_df), value = TRUE)
    
    message(sprintf("Found %d network metrics, %d DRTC columns, %d HLA columns",
                    length(available_metrics), length(drtc_cols), length(hla_cols)))
    
    # ===========================================================================
    # TEMPORAL ANALYSIS (Mixed Effects Models)
    # ===========================================================================
    
    message("Performing temporal analysis with mixed effects models...")
    
    for(metric in available_metrics) {
      tryCatch({
        # Full model with interaction
        formula_full <- as.formula(paste0(
          metric, " ~ timepoint * status_3mo + tissue + (1|sample_id)"
        ))
        
        model_full <- lmer(formula_full, data = analysis_df, REML = FALSE)
        
        # Reduced model without interaction
        formula_reduced <- as.formula(paste0(
          metric, " ~ timepoint + status_3mo + tissue + (1|sample_id)"
        ))
        
        model_reduced <- lmer(formula_reduced, data = analysis_df, REML = FALSE)
        
        # Likelihood ratio test
        lrt <- anova(model_reduced, model_full)
        
        # Extract fixed effects
        fixed_effects <- tidy(model_full, effects = "fixed", conf.int = TRUE)
        
        # Calculate effect sizes
        eff_sizes <- tryCatch({
          standardize_parameters(model_full)
        }, error = function(e) NULL)
        
        # Get marginal means
        emm <- tryCatch({
          emmeans(model_full, ~ timepoint * status_3mo)
        }, error = function(e) NULL)
        
        # Store results
        results$temporal[[metric]] <- list(
          model = model_full,
          model_reduced = model_reduced,
          lrt = lrt,
          fixed_effects = fixed_effects,
          effect_sizes = eff_sizes,
          emmeans = emm,
          anova = anova(model_full),
          summary = summary(model_full)
        )
        
        message(sprintf("  - %s: p(interaction) = %.4f", 
                        metric, lrt$`Pr(>Chisq)`[2]))
        
      }, error = function(e) {
        message(sprintf("  - %s: Model failed - %s", metric, e$message))
        results$temporal[[metric]] <- list(error = e$message)
      })
    }
    
    # ===========================================================================
    # TISSUE COMPARISONS
    # ===========================================================================
    
    message("Performing tissue comparisons...")
    
    for(metric in available_metrics) {
      tryCatch({
        blood_vals <- analysis_df %>% 
          filter(tissue == "PBMC") %>% 
          pull(!!sym(metric))
        
        biopsy_vals <- analysis_df %>% 
          filter(tissue == "Kidney") %>% 
          pull(!!sym(metric))
        
        if(length(blood_vals) > 1 && length(biopsy_vals) > 1) {
          # Wilcoxon test
          wilcox_test <- wilcox.test(blood_vals, biopsy_vals)
          
          # T-test for comparison
          t_test <- t.test(blood_vals, biopsy_vals)
          
          # Calculate Cohen's d
          cohens_d <- (mean(blood_vals, na.rm = TRUE) - mean(biopsy_vals, na.rm = TRUE)) /
            sqrt((var(blood_vals, na.rm = TRUE) + var(biopsy_vals, na.rm = TRUE)) / 2)
          
          # Calculate other effect sizes
          cliff_delta <- tryCatch({
            cliff.delta(blood_vals, biopsy_vals)$estimate
          }, error = function(e) NA)
          
          results$tissue[[metric]] <- list(
            wilcox = wilcox_test,
            t_test = t_test,
            cohens_d = cohens_d,
            cliff_delta = cliff_delta,
            p.value = wilcox_test$p.value,
            blood_mean = mean(blood_vals, na.rm = TRUE),
            blood_sd = sd(blood_vals, na.rm = TRUE),
            biopsy_mean = mean(biopsy_vals, na.rm = TRUE),
            biopsy_sd = sd(biopsy_vals, na.rm = TRUE),
            n_blood = length(blood_vals),
            n_biopsy = length(biopsy_vals)
          )
          
          message(sprintf("  - %s: p = %.4f, Cohen's d = %.3f", 
                          metric, wilcox_test$p.value, cohens_d))
        }
      }, error = function(e) {
        message(sprintf("  - %s: Comparison failed - %s", metric, e$message))
        results$tissue[[metric]] <- list(error = e$message)
      })
    }
    
    # ===========================================================================
    # CLINICAL OUTCOME ANALYSIS
    # ===========================================================================
    
    message("Performing clinical outcome analysis...")
    
    for(metric in available_metrics) {
      tryCatch({
        # Kruskal-Wallis test across all groups
        kw_test <- kruskal.test(as.formula(paste(metric, "~ status_3mo")), 
                                data = analysis_df)
        
        # ANOVA for parametric comparison
        aov_test <- aov(as.formula(paste(metric, "~ status_3mo")), 
                        data = analysis_df)
        
        # Pairwise comparisons
        pairwise_wilcox <- pairwise.wilcox.test(
          analysis_df[[metric]], 
          analysis_df$status_3mo,
          p.adjust.method = "BH"
        )
        
        # Calculate group means and effect sizes
        group_stats <- analysis_df %>%
          group_by(status_3mo) %>%
          summarise(
            mean = mean(!!sym(metric), na.rm = TRUE),
            median = median(!!sym(metric), na.rm = TRUE),
            sd = sd(!!sym(metric), na.rm = TRUE),
            se = sd / sqrt(n()),
            n = n(),
            .groups = "drop"
          )
        
        # Calculate pairwise Cohen's d
        pairwise_d <- list()
        for(i in 1:2) {
          for(j in (i+1):3) {
            group1 <- levels(analysis_df$status_3mo)[i]
            group2 <- levels(analysis_df$status_3mo)[j]
            
            vals1 <- analysis_df %>% 
              filter(status_3mo == group1) %>% 
              pull(!!sym(metric))
            vals2 <- analysis_df %>% 
              filter(status_3mo == group2) %>% 
              pull(!!sym(metric))
            
            if(length(vals1) > 1 && length(vals2) > 1) {
              d <- (mean(vals1, na.rm = TRUE) - mean(vals2, na.rm = TRUE)) /
                sqrt((var(vals1, na.rm = TRUE) + var(vals2, na.rm = TRUE)) / 2)
              
              pairwise_d[[paste(group1, "vs", group2)]] <- d
            }
          }
        }
        
        results$clinical[[metric]] <- list(
          kruskal_wallis = kw_test,
          anova = summary(aov_test),
          pairwise_wilcox = pairwise_wilcox,
          group_stats = group_stats,
          pairwise_cohens_d = pairwise_d,
          p.value = kw_test$p.value
        )
        
        message(sprintf("  - %s: p = %.4f", metric, kw_test$p.value))
        
      }, error = function(e) {
        message(sprintf("  - %s: Analysis failed - %s", metric, e$message))
        results$clinical[[metric]] <- list(error = e$message)
      })
    }
    
    # ===========================================================================
    # HLA MISMATCH ANALYSIS (if HLA data available)
    # ===========================================================================
    
    if("hla_mismatch_num" %in% colnames(analysis_df)) {
      message("Performing HLA mismatch analysis...")
      
      for(metric in available_metrics) {
        tryCatch({
          # Linear model with HLA as continuous
          lm_continuous <- lm(as.formula(paste(metric, "~ hla_mismatch_num + tissue + status_3mo")), 
                              data = analysis_df)
          
          # Categorical analysis
          analysis_df$hla_category <- cut(analysis_df$hla_mismatch_num, 
                                          breaks = c(-Inf, 0, 3, Inf),
                                          labels = c("None", "Low", "High"))
          
          kw_categorical <- kruskal.test(as.formula(paste(metric, "~ hla_category")), 
                                         data = analysis_df)
          
          # Interaction with outcome
          lm_interaction <- lm(as.formula(paste(metric, "~ hla_mismatch_num * status_3mo + tissue")), 
                               data = analysis_df)
          
          # Correlation analysis
          cor_test <- cor.test(analysis_df$hla_mismatch_num, 
                               analysis_df[[metric]], 
                               method = "spearman")
          
          results$hla[[metric]] <- list(
            continuous = list(
              model = lm_continuous,
              summary = summary(lm_continuous),
              coefficients = tidy(lm_continuous, conf.int = TRUE)
            ),
            categorical = list(
              test = kw_categorical,
              p.value = kw_categorical$p.value
            ),
            interaction = list(
              model = lm_interaction,
              anova = anova(lm_interaction)
            ),
            correlation = cor_test
          )
          
          message(sprintf("  - %s: p(HLA effect) = %.4f, rho = %.3f", 
                          metric, 
                          summary(lm_continuous)$coefficients["hla_mismatch_num", "Pr(>|t|)"],
                          cor_test$estimate))
          
        }, error = function(e) {
          message(sprintf("  - %s: HLA analysis failed - %s", metric, e$message))
          results$hla[[metric]] <- list(error = e$message)
        })
      }
    }
    
    # ===========================================================================
    # DRTC ANALYSIS (if DRTC data available)
    # ===========================================================================
    
    if(length(drtc_cols) > 0) {
      message("Performing DRTC analysis...")
      
      # Analyze each DRTC metric
      for(drtc_col in drtc_cols) {
        tryCatch({
          # Check if column has valid data
          if(sum(!is.na(analysis_df[[drtc_col]])) < 10) {
            message(sprintf("  - %s: Insufficient data", drtc_col))
            next
          }
          
          # Association with outcome
          kw_outcome <- kruskal.test(as.formula(paste(drtc_col, "~ status_3mo")), 
                                     data = analysis_df)
          
          # Correlation with network metrics
          correlations <- list()
          for(metric in available_metrics) {
            cor_test <- cor.test(analysis_df[[drtc_col]], 
                                 analysis_df[[metric]], 
                                 method = "spearman",
                                 use = "complete.obs")
            correlations[[metric]] <- list(
              rho = cor_test$estimate,
              p.value = cor_test$p.value
            )
          }
          
          # Temporal dynamics
          if(length(unique(analysis_df$timepoint)) > 1) {
            temporal_model <- tryCatch({
              lmer(as.formula(paste(drtc_col, "~ timepoint * status_3mo + tissue + (1|sample_id)")), 
                   data = analysis_df)
            }, error = function(e) NULL)
          } else {
            temporal_model <- NULL
          }
          
          # Group statistics
          group_stats <- analysis_df %>%
            group_by(status_3mo) %>%
            summarise(
              mean = mean(!!sym(drtc_col), na.rm = TRUE),
              median = median(!!sym(drtc_col), na.rm = TRUE),
              sd = sd(!!sym(drtc_col), na.rm = TRUE),
              n = sum(!is.na(!!sym(drtc_col))),
              .groups = "drop"
            )
          
          results$drtc[[drtc_col]] <- list(
            outcome_test = kw_outcome,
            correlations = correlations,
            temporal_model = temporal_model,
            group_stats = group_stats
          )
          
          message(sprintf("  - %s: p(outcome) = %.4f", drtc_col, kw_outcome$p.value))
          
        }, error = function(e) {
          message(sprintf("  - %s: Analysis failed - %s", drtc_col, e$message))
          results$drtc[[drtc_col]] <- list(error = e$message)
        })
      }
    }
    
    # ===========================================================================
    # SUMMARY STATISTICS
    # ===========================================================================
    
    message("Computing summary statistics...")
    
    # Overall sample characteristics
    results$summary$sample_info <- analysis_df %>%
      group_by(tissue, status_3mo) %>%
      summarise(
        n_samples = n_distinct(sample_id),
        n_observations = n(),
        timepoints = paste(sort(unique(timepoint)), collapse = ", "),
        .groups = "drop"
      )
    
    # Metric ranges and distributions
    results$summary$metric_summary <- analysis_df %>%
      summarise(across(all_of(available_metrics),
                       list(
                         min = ~min(., na.rm = TRUE),
                         q25 = ~quantile(., 0.25, na.rm = TRUE),
                         median = ~median(., na.rm = TRUE),
                         mean = ~mean(., na.rm = TRUE),
                         q75 = ~quantile(., 0.75, na.rm = TRUE),
                         max = ~max(., na.rm = TRUE),
                         sd = ~sd(., na.rm = TRUE),
                         n_missing = ~sum(is.na(.))
                       ),
                       .names = "{.col}_{.fn}"))
    
    # P-value summary
    p_values <- list()
    
    # Collect all p-values
    if(length(results$temporal) > 0) {
      for(metric in names(results$temporal)) {
        if(!is.null(results$temporal[[metric]]$lrt)) {
          p_values[[paste0("temporal_", metric)]] <- results$temporal[[metric]]$lrt$`Pr(>Chisq)`[2]
        }
      }
    }
    
    if(length(results$tissue) > 0) {
      for(metric in names(results$tissue)) {
        if(!is.null(results$tissue[[metric]]$p.value)) {
          p_values[[paste0("tissue_", metric)]] <- results$tissue[[metric]]$p.value
        }
      }
    }
    
    if(length(results$clinical) > 0) {
      for(metric in names(results$clinical)) {
        if(!is.null(results$clinical[[metric]]$p.value)) {
          p_values[[paste0("clinical_", metric)]] <- results$clinical[[metric]]$p.value
        }
      }
    }
    
    # Apply FDR correction
    if(length(p_values) > 0) {
      p_values_vec <- unlist(p_values)
      p_adjusted <- p.adjust(p_values_vec, method = "BH")
      
      results$summary$p_values <- data.frame(
        test = names(p_values_vec),
        p_value = p_values_vec,
        p_adjusted = p_adjusted,
        significant_05 = p_adjusted < 0.05,
        significant_01 = p_adjusted < 0.01
      )
    }
    
    # ===========================================================================
    # SAVE RESULTS
    # ===========================================================================
    
    # Create output directory
    stats_dir <- file.path(cfg$paths$summary_dir, "statistical_results")
    dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Save complete results object
    saveRDS(results, file.path(stats_dir, "complete_statistical_results.rds"))
    
    # Save summary tables as CSV
    write.csv(results$summary$sample_info, 
              file.path(stats_dir, "sample_summary.csv"), 
              row.names = FALSE)
    
    if(!is.null(results$summary$p_values)) {
      write.csv(results$summary$p_values, 
                file.path(stats_dir, "p_value_summary.csv"), 
                row.names = FALSE)
    }
    
    message("Statistical analysis complete!")
    message(sprintf("Results saved to: %s", stats_dir))
    
    return(results)
  }

################################################################################
# STEP 06: COMPREHENSIVE VISUALIZATIONS
################################################################################

  step06_robust_visualization <- function(
    cfg,
    unified_df,
    statistical_results = NULL,  # Results from step05_statistical_analysis
    pred_results = NULL         # Optional predictive modeling results
  ) {
    

    
    # Create visualization directory structure
    viz_dir <- file.path(cfg$paths$viz_dir, "visualizations")
    dir.create(viz_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Create subdirectories
    dirs <- c("descriptive", "temporal", "tissue", "clinical", "statistical", "summary")
    for(d in dirs) {
      dir.create(file.path(viz_dir, d), recursive = TRUE, showWarnings = FALSE)
    }
    
    # Define consistent theme and colors
    theme_publication <- function(base_size = 11) {
      theme_bw(base_size = base_size) +
        theme(
          panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
          axis.text = element_text(color = "black"),
          legend.position = "right",
          strip.background = element_rect(fill = "gray95", color = "black"),
          plot.title = element_text(size = base_size * 1.2, face = "bold"),
          plot.subtitle = element_text(size = base_size * 0.9, color = "gray30")
        )
    }
    
    # Color palettes
    outcome_colors <- c("Stable" = "#2E7D32", "Borderline" = "#FFA726", "Reject" = "#C62828")
    tissue_colors <- c("PMBC" = "#1F77B4", "Kidney" = "#FF7F0E")
    
    # Prepare data
    plot_df <- unified_df %>%
      filter(!is.na(sample_id), !is.na(tissue), !is.na(timepoint)) %>%
      mutate(
        timepoint_factor = factor(timepoint),
        tissue = factor(tissue),
        status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject"))
      )
    
    # Identify available metrics
    network_metrics <- c("modularity", "density", "mean_degree", 
                         "global_clust_coef", "giant_comp_frac", "n_communities", 
                         "mean_local_clust", "n_components")
    available_metrics <- intersect(network_metrics, colnames(plot_df))
    
    # Check for special columns
    drtc_cols <- grep("DRTC", colnames(plot_df), value = TRUE)
    hla_available <- "hla_mismatch_num" %in% colnames(plot_df)
    
    ################################################################################
    # STEP 7: PREDICTIVE MODELING
    ################################################################################
    
    step07_predictive_modeling <- function(cfg, unified_df) {
      
      message("Starting predictive modeling...")
      
      library(caret)
      library(randomForest)
      library(pROC)
      
      # Prepare data - remove rows with missing outcome
      model_df <- unified_df %>%
        filter(!is.na(status_3mo)) %>%
        mutate(status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")))
      
      # Define features to use
      feature_cols <- c("modularity", "density", "mean_degree", "global_clust_coef", 
                        "giant_comp_frac", "n_communities")
      
      # Add DRTC features if available
      drtc_cols <- grep("DRTC_fraction|DRTC_connectivity", colnames(model_df), value = TRUE)
      feature_cols <- c(feature_cols, drtc_cols)
      
      # Keep only features that exist
      feature_cols <- intersect(feature_cols, colnames(model_df))
      
      # Remove rows with NA in features
      model_df <- model_df %>%
        select(sample_id, status_3mo, all_of(feature_cols)) %>%
        na.omit()
      
      message(sprintf("Using %d samples with %d features", nrow(model_df), length(feature_cols)))
      
      # Leave-one-patient-out cross-validation
      patients <- unique(model_df$sample_id)
      cv_folds <- groupKFold(model_df$sample_id, k = length(patients))
      
      ctrl <- trainControl(
        method = "cv",
        index = cv_folds,
        classProbs = TRUE,
        summaryFunction = multiClassSummary,
        savePredictions = "final"
      )
      
      # Train Random Forest
      set.seed(42)
      rf_model <- tryCatch({
        train(
          x = model_df[, feature_cols],
          y = model_df$status_3mo,
          method = "rf",
          trControl = ctrl,
          importance = TRUE,
          tuneGrid = expand.grid(mtry = 2:min(5, length(feature_cols)))
        )
      }, error = function(e) {
        message(sprintf("RF training failed: %s", e$message))
        NULL
      })
      
      results <- list()
      
      if(!is.null(rf_model)) {
        # Extract results
        results$rf_model <- rf_model
        results$rf_performance <- confusionMatrix(rf_model)
        results$rf_importance <- varImp(rf_model)$importance %>%
          as.data.frame() %>%
          rownames_to_column("feature") %>%
          arrange(desc(Overall))
        
        # ROC analysis for Reject vs. Not-Reject
        if("Reject" %in% colnames(rf_model$pred)) {
          results$roc_reject <- roc(
            response = rf_model$pred$obs == "Reject",
            predictor = rf_model$pred$Reject
          )
          results$auc_reject <- auc(results$roc_reject)
          message(sprintf("AUC for Reject: %.3f", results$auc_reject))
        }
        
        # Save outputs
        pred_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels")
        dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
        
        saveRDS(results, file.path(pred_dir, "rf_results.rds"))
        write.csv(results$rf_importance, file.path(pred_dir, "feature_importance.csv"), row.names = FALSE)
        
        message("Predictive modeling complete!")
      }
      
      results
    }
    
    message("Creating robust visualizations...")
    message(sprintf("Available: %d metrics, %d DRTC columns, HLA: %s",
                    length(available_metrics), length(drtc_cols), hla_available))
    
    # Initialize plot counter
    plots_created <- 0
    
    # ===========================================================================
    # SECTION 1: METRIC DISTRIBUTIONS WITH STATISTICAL TESTS
    # ===========================================================================
    
    message("Creating distribution plots...")
    
    for(metric in available_metrics) {
      tryCatch({
        # Create base plot
        p <- ggplot(plot_df, aes(x = status_3mo, y = !!sym(metric), fill = status_3mo)) +
          geom_violin(alpha = 0.7, draw_quantiles = c(0.25, 0.5, 0.75)) +
          geom_boxplot(width = 0.2, alpha = 0.9, outlier.shape = NA) +
          facet_grid(tissue ~ timepoint_factor, scales = "free_y") +
          scale_fill_manual(values = outcome_colors) +
          labs(
            title = sprintf("Distribution of %s", metric),
            subtitle = "Stratified by tissue and timepoint",
            y = metric,
            x = "3-Month Status"
          ) +
          theme_publication()
        
        # Add statistical annotations if results available
        if(!is.null(statistical_results) && 
           !is.null(statistical_results$clinical[[metric]])) {
          
          p_value <- statistical_results$clinical[[metric]]$p.value
          
          if(!is.null(p_value) && !is.na(p_value)) {
            sig_label <- case_when(
              p_value < 0.001 ~ "***",
              p_value < 0.01 ~ "**",
              p_value < 0.05 ~ "*",
              p_value < 0.1 ~ ".",
              TRUE ~ "ns"
            )
            
            p <- p + 
              labs(subtitle = sprintf("Stratified by tissue and timepoint (Kruskal-Wallis p = %s %s)",
                                      format.pval(p_value, digits = 3), sig_label))
          }
        }
        
        # Try to add pairwise comparisons if enough data
        if(nrow(plot_df) > 20) {
          p_with_stats <- tryCatch({
            p + stat_compare_means(
              comparisons = list(c("Stable", "Reject"), 
                                 c("Stable", "Borderline"),
                                 c("Borderline", "Reject")),
              method = "wilcox.test",
              label = "p.signif",
              size = 3
            )
          }, error = function(e) p)  # Return original plot if stats fail
          
          p <- p_with_stats
        }
        
        ggsave(file.path(viz_dir, "descriptive", paste0(metric, "_distribution.pdf")), 
               p, width = 14, height = 10)
        plots_created <- plots_created + 1
        
      }, error = function(e) {
        message(sprintf("  Warning: Could not create distribution plot for %s: %s", 
                        metric, e$message))
      })
    }
    
    # ===========================================================================
    # SECTION 2: TEMPORAL TRAJECTORIES
    # ===========================================================================
    
    message("Creating temporal trajectory plots...")
    
    for(metric in available_metrics) {
      tryCatch({
        # Calculate summary statistics
        temporal_summary <- plot_df %>%
          group_by(timepoint, status_3mo, tissue) %>%
          summarise(
            mean = mean(!!sym(metric), na.rm = TRUE),
            median = median(!!sym(metric), na.rm = TRUE),
            se = sd(!!sym(metric), na.rm = TRUE) / sqrt(n()),
            ci_lower = mean - 1.96 * se,
            ci_upper = mean + 1.96 * se,
            n = n(),
            .groups = "drop"
          )
        
        p <- ggplot(temporal_summary, aes(x = timepoint, group = status_3mo)) +
          geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper, fill = status_3mo), 
                      alpha = 0.2) +
          geom_line(aes(y = mean, color = status_3mo), size = 1.2) +
          geom_point(aes(y = mean, color = status_3mo), size = 2) +
          facet_wrap(~ tissue, scales = "free_y") +
          scale_color_manual(values = outcome_colors) +
          scale_fill_manual(values = outcome_colors) +
          labs(
            title = sprintf("Temporal Dynamics of %s", metric),
            x = "Time (months)",
            y = sprintf("%s (mean ± 95%% CI)", metric),
            color = "3-Month Status",
            fill = "3-Month Status"
          ) +
          theme_publication() +
          scale_x_continuous(breaks = unique(plot_df$timepoint))
        
        # Add interaction p-value if available
        if(!is.null(statistical_results) && 
           !is.null(statistical_results$temporal[[metric]]$lrt)) {
          p_int <- statistical_results$temporal[[metric]]$lrt$`Pr(>Chisq)`[2]
          if(!is.na(p_int)) {
            p <- p + 
              labs(subtitle = sprintf("Time × Outcome interaction: p = %s", 
                                      format.pval(p_int, digits = 3)))
          }
        }
        
        ggsave(file.path(viz_dir, "temporal", paste0(metric, "_trajectory.pdf")), 
               p, width = 12, height = 7)
        plots_created <- plots_created + 1
        
      }, error = function(e) {
        message(sprintf("  Warning: Could not create trajectory plot for %s: %s", 
                        metric, e$message))
      })
    }
    
    # ===========================================================================
    # SECTION 3: TISSUE COMPARISONS WITH EFFECT SIZES
    # ===========================================================================
    
    if(!is.null(statistical_results) && length(statistical_results$tissue) > 0) {
      message("Creating tissue comparison plots...")
      
      # Collect effect sizes
      effect_sizes <- map_dfr(names(statistical_results$tissue), function(feat) {
        test_result <- statistical_results$tissue[[feat]]
        if(is.null(test_result) || "error" %in% names(test_result)) return(NULL)
        
        tibble(
          feature = feat,
          cohens_d = test_result$cohens_d,
          p_value = test_result$p.value,
          blood_mean = test_result$blood_mean,
          biopsy_mean = test_result$biopsy_mean,
          blood_sd = test_result$blood_sd,
          biopsy_sd = test_result$biopsy_sd
        )
      })
      
      if(nrow(effect_sizes) > 0) {
        # Add significance labels
        effect_sizes <- effect_sizes %>%
          mutate(
            significance = case_when(
              p_value < 0.001 ~ "***",
              p_value < 0.01 ~ "**",
              p_value < 0.05 ~ "*",
              p_value < 0.1 ~ ".",
              TRUE ~ "ns"
            ),
            sig_color = case_when(
              p_value < 0.05 ~ "Significant",
              TRUE ~ "Not significant"
            )
          )
        
        # Create forest plot
        p <- ggplot(effect_sizes, aes(x = cohens_d, y = reorder(feature, cohens_d))) +
          geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
          geom_vline(xintercept = c(-0.2, 0.2), linetype = "dotted", alpha = 0.3) +
          geom_vline(xintercept = c(-0.5, 0.5), linetype = "dotted", alpha = 0.3) +
          geom_vline(xintercept = c(-0.8, 0.8), linetype = "dotted", alpha = 0.3) +
          geom_segment(aes(xend = 0, yend = feature), color = "gray70") +
          geom_point(aes(color = sig_color, size = abs(cohens_d))) +
          geom_text(aes(label = significance), hjust = -0.5, size = 4) +
          scale_color_manual(values = c("Significant" = "red", "Not significant" = "gray50")) +
          scale_size_continuous(range = c(3, 8)) +
          labs(
            title = "Effect Sizes: Blood vs Biopsy Tissue",
            subtitle = "Cohen's d with significance indicators",
            x = "Cohen's d (negative = lower in blood, positive = higher in blood)",
            y = "Network Metric",
            color = "Statistical Significance",
            size = "|Effect Size|"
          ) +
          theme_publication() +
          theme(legend.position = "bottom")
        
        # Add effect size labels
        p <- p +
          annotate("text", x = -0.2, y = 0.5, label = "Small", size = 3, alpha = 0.5) +
          annotate("text", x = -0.5, y = 0.5, label = "Medium", size = 3, alpha = 0.5) +
          annotate("text", x = -0.8, y = 0.5, label = "Large", size = 3, alpha = 0.5)
        
        ggsave(file.path(viz_dir, "tissue", "tissue_effect_sizes.pdf"),
               p, width = 10, height = 6 + nrow(effect_sizes) * 0.3)
        plots_created <- plots_created + 1
      }
    }
    
    # ===========================================================================
    # SECTION 4: HLA MISMATCH ANALYSIS (if available)
    # ===========================================================================
    
    if(hla_available) {
      message("Creating HLA mismatch visualizations...")
      
      # Check if we have enough HLA variation
      hla_values <- unique(plot_df$hla_mismatch_num)
      
      if(length(hla_values) > 1) {
        # HLA effects on metrics
        for(metric in available_metrics[1:min(3, length(available_metrics))]) {  # Top 3 metrics
          tryCatch({
            # Create plot with regression lines
            p <- ggplot(plot_df, aes(x = hla_mismatch_num, y = !!sym(metric))) +
              geom_point(aes(color = status_3mo), alpha = 0.5) +
              geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed") +
              geom_smooth(aes(color = status_3mo), method = "lm", se = FALSE, size = 0.8) +
              facet_wrap(~ tissue) +
              scale_color_manual(values = outcome_colors) +
              labs(
                title = sprintf("HLA Mismatch Effect on %s", metric),
                x = "Number of HLA Mismatches",
                y = metric,
                color = "3-Month Status"
              ) +
              theme_publication()
            
            # Add correlation if available
            if(!is.null(statistical_results) && 
               !is.null(statistical_results$hla[[metric]]$correlation)) {
              cor_result <- statistical_results$hla[[metric]]$correlation
              p <- p + 
                labs(subtitle = sprintf("Spearman ρ = %.3f, p = %s",
                                        cor_result$estimate,
                                        format.pval(cor_result$p.value, digits = 3)))
            }
            
            ggsave(file.path(viz_dir, "statistical", paste0("hla_", metric, ".pdf")),
                   p, width = 10, height = 6)
            plots_created <- plots_created + 1
            
          }, error = function(e) {
            message(sprintf("  Warning: Could not create HLA plot for %s: %s", 
                            metric, e$message))
          })
        }
        
        # HLA stratified by outcome
        tryCatch({
          # Only create if we have modularity
          if("modularity" %in% available_metrics) {
            # Group HLA values for better visualization
            plot_df_hla <- plot_df %>%
              mutate(hla_group = factor(hla_mismatch_num))
            
            # Check if we have enough data per group
            group_sizes <- plot_df_hla %>%
              group_by(hla_group, status_3mo) %>%
              summarise(n = n(), .groups = "drop")
            
            if(min(group_sizes$n) > 0) {
              p <- ggplot(plot_df_hla, aes(x = hla_group, y = modularity)) +
                geom_boxplot(aes(fill = status_3mo), position = position_dodge(0.8),
                             alpha = 0.7, outlier.shape = NA) +
                geom_point(aes(color = status_3mo), position = position_dodge(0.8),
                           alpha = 0.5, size = 1) +
                scale_fill_manual(values = outcome_colors) +
                scale_color_manual(values = outcome_colors) +
                labs(
                  title = "Modularity by HLA Mismatch and Outcome",
                  x = "Number of HLA Mismatches",
                  y = "Modularity",
                  fill = "3-Month Status",
                  color = "3-Month Status"
                ) +
                theme_publication()
              
              ggsave(file.path(viz_dir, "statistical", "hla_outcome_interaction.pdf"),
                     p, width = 10, height = 6)
              plots_created <- plots_created + 1
            }
          }
        }, error = function(e) {
          message(sprintf("  Warning: Could not create HLA interaction plot: %s", e$message))
        })
      }
    }
    
    # ===========================================================================
    # SECTION 5: DRTC ANALYSIS (if available)
    # ===========================================================================
    
    if(length(drtc_cols) > 0) {
      message("Creating DRTC visualizations...")
      
      # DRTC temporal dynamics
      tryCatch({
        drtc_long <- plot_df %>%
          select(sample_id, tissue, timepoint, status_3mo, all_of(drtc_cols)) %>%
          pivot_longer(cols = all_of(drtc_cols), 
                       names_to = "drtc_type", 
                       values_to = "value") %>%
          filter(!is.na(value))
        
        if(nrow(drtc_long) > 0) {
          # Clean DRTC names for better display
          drtc_long <- drtc_long %>%
            mutate(drtc_type = str_replace_all(drtc_type, "_", " "))
          
          p <- ggplot(drtc_long, aes(x = timepoint, y = value)) +
            geom_smooth(aes(color = status_3mo, fill = status_3mo), 
                        method = "loess", alpha = 0.2, se = TRUE) +
            geom_point(aes(color = status_3mo), alpha = 0.4, size = 0.8) +
            facet_wrap(~ drtc_type, scales = "free_y", ncol = 2) +
            scale_color_manual(values = outcome_colors) +
            scale_fill_manual(values = outcome_colors) +
            labs(
              title = "Donor-Reactive T Cell Dynamics",
              subtitle = "LOESS smoothed trajectories by outcome",
              x = "Time (months)",
              y = "DRTC Metric Value",
              color = "3-Month Status",
              fill = "3-Month Status"
            ) +
            theme_publication()
          
          ggsave(file.path(viz_dir, "temporal", "drtc_dynamics.pdf"),
                 p, width = 12, height = 4 * ceiling(length(unique(drtc_long$drtc_type))/2))
          plots_created <- plots_created + 1
        }
      }, error = function(e) {
        message(sprintf("  Warning: Could not create DRTC dynamics plot: %s", e$message))
      })
      
      # DRTC correlations with network metrics
      if(!is.null(statistical_results) && length(statistical_results$drtc) > 0) {
        tryCatch({
          # Extract correlations
          cor_data <- map_dfr(names(statistical_results$drtc), function(drtc_name) {
            if(is.null(statistical_results$drtc[[drtc_name]]$correlations)) return(NULL)
            
            map_dfr(names(statistical_results$drtc[[drtc_name]]$correlations), function(metric) {
              cor_info <- statistical_results$drtc[[drtc_name]]$correlations[[metric]]
              tibble(
                drtc = drtc_name,
                metric = metric,
                rho = cor_info$rho,
                p_value = cor_info$p.value
              )
            })
          })
          
          if(nrow(cor_data) > 0) {
            # Create heatmap
            cor_matrix <- cor_data %>%
              mutate(
                rho_display = ifelse(p_value < 0.05, rho, NA),
                sig_mark = case_when(
                  p_value < 0.001 ~ "***",
                  p_value < 0.01 ~ "**",
                  p_value < 0.05 ~ "*",
                  TRUE ~ ""
                )
              ) %>%
              select(drtc, metric, rho_display, sig_mark)
            
            # Reshape for heatmap
            cor_wide <- cor_matrix %>%
              select(drtc, metric, rho_display) %>%
              pivot_wider(names_from = metric, values_from = rho_display)
            
            # Create plot
            cor_long <- cor_matrix %>%
              filter(!is.na(rho_display))
            
            p <- ggplot(cor_long, aes(x = metric, y = drtc, fill = rho_display)) +
              geom_tile(color = "white") +
              geom_text(aes(label = sprintf("%.2f%s", rho_display, sig_mark)), 
                        size = 3) +
              scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                                   midpoint = 0, limits = c(-1, 1),
                                   na.value = "gray95") +
              labs(
                title = "DRTC-Network Metric Correlations",
                subtitle = "Spearman correlations (only p < 0.05 shown)",
                x = "Network Metric",
                y = "DRTC Measure",
                fill = "Spearman ρ"
              ) +
              theme_publication() +
              theme(axis.text.x = element_text(angle = 45, hjust = 1))
            
            ggsave(file.path(viz_dir, "statistical", "drtc_correlations.pdf"),
                   p, width = 8, height = 6)
            plots_created <- plots_created + 1
          }
        }, error = function(e) {
          message(sprintf("  Warning: Could not create DRTC correlation plot: %s", e$message))
        })
      }
    }
    
    # ===========================================================================
    # SECTION 6: SUMMARY DASHBOARD
    # ===========================================================================
    
    message("Creating summary dashboard...")
    
    tryCatch({
      # Select key visualizations for dashboard
      plots <- list()
      
      # Panel 1: Sample distribution
      p1 <- plot_df %>%
        count(status_3mo, tissue, timepoint) %>%
        ggplot(aes(x = factor(timepoint), y = n, fill = status_3mo)) +
        geom_col(position = "stack") +
        facet_wrap(~ tissue) +
        scale_fill_manual(values = outcome_colors) +
        labs(title = "Sample Distribution", x = "Timepoint", y = "Count") +
        theme_publication(base_size = 9)
      plots[[1]] <- p1
      
      # Panel 2: Key metric trajectory (if modularity available)
      if("modularity" %in% available_metrics) {
        p2 <- plot_df %>%
          group_by(timepoint, status_3mo) %>%
          summarise(
            mean = mean(modularity, na.rm = TRUE),
            se = sd(modularity, na.rm = TRUE) / sqrt(n()),
            .groups = "drop"
          ) %>%
          ggplot(aes(x = timepoint, y = mean, color = status_3mo)) +
          geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.1) +
          geom_line(size = 1) +
          geom_point(size = 2) +
          scale_color_manual(values = outcome_colors) +
          labs(title = "Modularity Trajectory", x = "Time (months)", y = "Mean ± SE") +
          theme_publication(base_size = 9)
        plots[[2]] <- p2
      }
      
      # Panel 3: Metric correlations
      if(length(available_metrics) >= 3) {
        cor_mat <- plot_df %>%
          select(all_of(available_metrics[1:min(5, length(available_metrics))])) %>%
          cor(use = "complete.obs", method = "spearman")
        
        cor_df <- as.data.frame(as.table(cor_mat)) %>%
          rename(Var1 = 1, Var2 = 2, value = 3)
        
        p3 <- ggplot(cor_df, aes(Var1, Var2, fill = value)) +
          geom_tile() +
          geom_text(aes(label = sprintf("%.2f", value)), size = 2.5) +
          scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                               midpoint = 0, limits = c(-1, 1)) +
          labs(title = "Metric Correlations", fill = "ρ") +
          theme_publication(base_size = 9) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1),
                axis.title = element_blank())
        plots[[3]] <- p3
      }
      
      # Panel 4: P-value summary (if available)
      if(!is.null(statistical_results$summary$p_values)) {
        p_summary <- statistical_results$summary$p_values %>%
          filter(p_adjusted < 0.1) %>%
          slice_head(n = 10) %>%
          mutate(
            test_clean = str_replace(test, "_", "\n"),
            neg_log_p = -log10(p_adjusted + 1e-10)
          )
        
        if(nrow(p_summary) > 0) {
          p4 <- ggplot(p_summary, aes(x = reorder(test_clean, neg_log_p), 
                                      y = neg_log_p)) +
            geom_col(fill = "steelblue") +
            geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
            coord_flip() +
            labs(title = "Top Significant Tests", 
                 x = NULL, 
                 y = "-log10(adjusted p-value)") +
            theme_publication(base_size = 9)
          plots[[4]] <- p4
        }
      }
      
      # Combine available plots
      if(length(plots) > 0) {
        combined <- wrap_plots(plots, ncol = 2) +
          plot_annotation(
            title = "TCR Network Analysis Summary",
            subtitle = sprintf("Analysis date: %s | %d samples | %d timepoints",
                               Sys.Date(), 
                               n_distinct(plot_df$sample_id),
                               n_distinct(plot_df$timepoint)),
            theme = theme(
              plot.title = element_text(size = 14, face = "bold"),
              plot.subtitle = element_text(size = 11)
            )
          )
        
        ggsave(file.path(viz_dir, "summary", "analysis_dashboard.pdf"),
               combined, width = 14, height = 10)
        plots_created <- plots_created + 1
      }
    }, error = function(e) {
      message(sprintf("  Warning: Could not create summary dashboard: %s", e$message))
    })
    
    # ===========================================================================
    # STATISTICAL SUMMARY TABLES
    # ===========================================================================
    
    message("Creating summary tables...")
    
    # Create summary statistics table
    summary_stats <- plot_df %>%
      group_by(status_3mo, tissue) %>%
      summarise(
        n_samples = n_distinct(sample_id),
        n_observations = n(),
        across(all_of(available_metrics),
               list(mean = ~mean(., na.rm = TRUE),
                    sd = ~sd(., na.rm = TRUE),
                    median = ~median(., na.rm = TRUE)),
               .names = "{.col}_{.fn}"),
        .groups = "drop"
      )
    
    write.csv(summary_stats, 
              file.path(viz_dir, "summary", "descriptive_statistics.csv"),
              row.names = FALSE)
    
    # Save p-value summary if available
    if(!is.null(statistical_results$summary$p_values)) {
      write.csv(statistical_results$summary$p_values,
                file.path(viz_dir, "summary", "statistical_tests_summary.csv"),
                row.names = FALSE)
    }
    
    # ===========================================================================
    # FINAL REPORT
    # ===========================================================================
    
    message("=" * 60)
    message("Visualization complete!")
    message(sprintf("Created %d plots", plots_created))
    message(sprintf("Output directory: %s", viz_dir))
    message("=" * 60)
    
    # Return summary
    return(list(
      output_dir = viz_dir,
      plots_created = plots_created,
      metrics_analyzed = available_metrics,
      drtc_analyzed = length(drtc_cols) > 0,
      hla_analyzed = hla_available
    ))
  }
  