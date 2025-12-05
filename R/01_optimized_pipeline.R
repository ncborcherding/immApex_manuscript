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
  library(broom.mixed)
  library(lmerTest)
  library(effectsize)
  library(MuMIn)
  library(caret)
  library(randomForest)
  library(pROC)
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
                                               heavy_metrics = FALSE,
                                               skip_expensive = TRUE) {  
  
  edges <- network_obj$edges
  drtc_labels <- network_obj$drtc_labels
  metadata <- network_obj$metadata
  
  if(is.null(edges) || nrow(edges) == 0) {
    return(NULL)
  }
  
  # Build igraph object
  g <- graph_from_data_frame(edges, directed = FALSE)
  n_vertices <- vcount(g)
  vertex_names <- V(g)$name  # Store vertex names for consistent indexing
  
  # Attach vertex metadata for V gene
  if (!is.null(network_obj$node_meta)) {
    nm <- network_obj$node_meta
    nm <- nm %>% dplyr::rename(id = amino_acid) %>% dplyr::distinct(id, v)
    nm <- nm %>% dplyr::group_by(id) %>% dplyr::slice(1) %>% dplyr::ungroup()
    igraph::V(g)$id <- vertex_names
    Vv <- nm$v[match(vertex_names, nm$id)]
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
    prev_comm <- igraph::cluster_louvain(prev_g)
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
  
  # Node-level metrics - use vertex_names for consistent ordering
  node_metrics <- tibble::tibble(
    node_id = vertex_names,
    degree = as.numeric(deg),           # Ensure numeric, drop names
    pagerank = as.numeric(pr),
    eigen_centrality = as.numeric(eig),
    clust_coef = as.numeric(clcoef),
    community_id = as.integer(igraph::membership(comm)),
    v = dplyr::coalesce(igraph::V(g)$v, NA_character_)
  )
  
  # --- ENHANCED NODE METRICS ---
  
  if (!skip_expensive) {
    # Betweenness centrality (expensive: O(V*E))
    betw <- igraph::betweenness(g, normalized = TRUE)
    node_metrics$betweenness <- as.numeric(betw)  # Direct assignment, same order as V(g)
    
    # Constraint (expensive for dense networks)
    constraint_vals <- tryCatch({
      as.numeric(igraph::constraint(g))
    }, error = function(e) rep(NA_real_, n_vertices))
    node_metrics$constraint <- constraint_vals
    
  } else {
    # Skip expensive metrics
    node_metrics$betweenness <- NA_real_
    node_metrics$constraint <- NA_real_
    betw <- rep(NA_real_, n_vertices)
    constraint_vals <- rep(NA_real_, n_vertices)
  }
  
  # K-core decomposition (relatively fast)
  kcore <- igraph::coreness(g)
  node_metrics$kcore <- as.numeric(kcore)  # Direct assignment
  
  # --- DRTC Integration ---
  if(!is.null(drtc_labels) && length(drtc_labels) > 0) {
    drtc_all_nodes <- unique(unlist(lapply(drtc_labels, function(x) {
      if (is.data.frame(x) && "amino_acid" %in% colnames(x)) x$amino_acid else x
    })))
    
    drtc_by_aa <- vertex_names %in% drtc_all_nodes
    names(drtc_by_aa) <- vertex_names
    
    for (drtc_type in names(drtc_labels)) {
      lbl <- drtc_labels[[drtc_type]]
      if (is.data.frame(lbl) && all(c("v","amino_acid") %in% names(lbl)) && !all(is.na(igraph::V(g)$v))) {
        key_lbl <- paste(lbl$v, lbl$amino_acid, sep = ":")
        key_vtx <- paste(igraph::V(g)$v, vertex_names, sep = ":")
        hit <- key_vtx %in% key_lbl
        assign(paste0("flag_", drtc_type), setNames(hit, vertex_names))
      } else {
        assign(paste0("flag_", drtc_type), drtc_by_aa)
      }
    }
    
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
    
    drtc_in_network <- names(drtc_by_aa)[drtc_by_aa]
    drtc_node_metrics <- tibble::tibble()
    
    if (length(drtc_in_network) > 0 && !skip_expensive) {
      drtc_constraints <- igraph::constraint(g, nodes = drtc_in_network)
      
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
    }
  }
  
  # Community-level DRTC enrichment
  comm_drtc_enrichment <- tibble::tibble()
  if ("CD8_DRTC" %in% names(node_metrics) && "CD4_DRTC" %in% names(node_metrics)) {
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
  }
  
  # --- Graph-level metrics ---
  comp <- components(g)
  
  graph_metrics <- tibble(
    n_nodes = n_vertices,
    n_edges = igraph::ecount(g),
    density = safe_density(g),
    mean_degree = mean(deg),
    sd_degree = stats::sd(deg),
    global_clust_coef = if (n_vertices > 2) igraph::transitivity(g, type = "global") else NA_real_,
    mean_local_clust = mean(clcoef, na.rm = TRUE),
    n_components = comp$no,
    giant_comp_frac = giant_component_fraction(g),
    modularity = igraph::modularity(comm),
    n_communities = length(unique(igraph::membership(comm)))
  )
  
  # --- ENHANCED GRAPH-LEVEL METRICS ---
  if (!skip_expensive) {
    graph_metrics$mean_betweenness <- mean(betw, na.rm = TRUE)
    graph_metrics$max_betweenness <- max(betw, na.rm = TRUE)
    
    # NOTE: centr_betw() recalculates betweenness - skip if we already have it
    # Use the formula: centralization = sum(max(betw) - betw) / theoretical_max
    # For speed, just report max betweenness instead of full centralization
    graph_metrics$betweenness_centralization <- tryCatch({
      max_betw <- max(betw)
      sum_diff <- sum(max_betw - betw)
      n <- n_vertices
      theoretical_max <- (n - 1) * (n - 2) / 2  # For star graph
      if (theoretical_max > 0) sum_diff / theoretical_max else NA_real_
    }, error = function(e) NA_real_)
    
    graph_metrics$mean_constraint <- mean(constraint_vals, na.rm = TRUE)
    
    # Global efficiency (VERY expensive for large graphs)
    if (n_vertices <= 1000) {  # Only calculate for smaller networks
      graph_metrics$global_efficiency <- tryCatch({
        igraph::global_efficiency(g)
      }, error = function(e) NA_real_)
    } else {
      graph_metrics$global_efficiency <- NA_real_
    }
  } else {
    graph_metrics$mean_betweenness <- NA_real_
    graph_metrics$max_betweenness <- NA_real_
    graph_metrics$betweenness_centralization <- NA_real_
    graph_metrics$mean_constraint <- NA_real_
    graph_metrics$global_efficiency <- NA_real_
  }
  
  # K-core metrics (fast)
  graph_metrics$max_kcore <- max(kcore, na.rm = TRUE)
  graph_metrics$mean_kcore <- mean(kcore, na.rm = TRUE)
  graph_metrics$frac_in_max_core <- sum(kcore == max(kcore)) / n_vertices
  
  # Average path length and diameter
  if(igraph::is_connected(g)) {
    graph_metrics$avg_path_length <- igraph::mean_distance(g, directed = FALSE)
    graph_metrics$diameter <- igraph::diameter(g, directed = FALSE)
  } else {
    gc_nodes <- which(igraph::components(g)$membership == 
                        which.max(igraph::components(g)$csize))
    if(length(gc_nodes) > 1) {
      gc_subgraph <- igraph::induced_subgraph(g, gc_nodes)
      graph_metrics$avg_path_length <- igraph::mean_distance(gc_subgraph, directed = FALSE)
      graph_metrics$diameter <- igraph::diameter(gc_subgraph, directed = FALSE)
    } else {
      graph_metrics$avg_path_length <- NA_real_
      graph_metrics$diameter <- NA_real_
    }
  }
  
  # Degree distribution properties (fast)
  graph_metrics$degree_variance <- var(deg, na.rm = TRUE)
  graph_metrics$degree_cv <- if(mean(deg, na.rm = TRUE) > 0) {
    sd(deg, na.rm = TRUE) / mean(deg, na.rm = TRUE)
  } else NA_real_
  
  deg_freq <- table(deg) / length(deg)
  graph_metrics$degree_entropy <- -sum(deg_freq * log2(deg_freq + 1e-10))
  
  # DRTC graph-level metrics
  if(!is.null(drtc_labels) && length(drtc_labels) > 0) {
    for(drtc_type in names(drtc_labels)) {
      drtc_data <- drtc_labels[[drtc_type]]
      
      if(is.data.frame(drtc_data) && "amino_acid" %in% colnames(drtc_data)) {
        drtc_seqs <- unique(drtc_data$amino_acid)
      } else {
        drtc_seqs <- unique(drtc_data)
      }
      
      drtc_nodes <- intersect(drtc_seqs, vertex_names)
      
      graph_metrics[[paste0(drtc_type, "_fraction")]] <- 
        length(drtc_nodes) / n_vertices
      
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
    
    prev_nodes <- V(prev_g)$name
    curr_nodes <- vertex_names
    
    nodes_gained <- setdiff(curr_nodes, prev_nodes)
    nodes_lost <- setdiff(prev_nodes, curr_nodes)
    nodes_stable <- intersect(curr_nodes, prev_nodes)
    
    graph_metrics$node_turnover <- (length(nodes_gained) + length(nodes_lost)) / 
      (length(prev_nodes) + length(curr_nodes))
    graph_metrics$node_retention <- length(nodes_stable) / length(prev_nodes)
    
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

  
calculate_enhanced_network_metrics <- function(network_obj, 
                                               previous_network = NULL,
                                               heavy_metrics = FALSE,
                                               skip_expensive = TRUE) {
  
  
  edges <- network_obj$edges
  drtc_labels <- network_obj$drtc_labels
  metadata <- network_obj$metadata
  
  if(is.null(edges) || nrow(edges) == 0) {
    return(NULL)
  }
  
  # Build igraph object
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  n_vertices <- igraph::vcount(g)
  vertex_names <- igraph::V(g)$name
  
  # Attach vertex metadata for V gene
  v_genes <- rep(NA_character_, n_vertices)  # Initialize with NAs
  if (!is.null(network_obj$node_meta)) {
    nm <- network_obj$node_meta
    if ("amino_acid" %in% colnames(nm) && "v" %in% colnames(nm)) {
      nm <- nm %>% 
        dplyr::rename(id = amino_acid) %>% 
        dplyr::distinct(id, v) %>%
        dplyr::group_by(id) %>% 
        dplyr::slice(1) %>% 
        dplyr::ungroup()
      igraph::V(g)$id <- vertex_names
      v_genes <- nm$v[match(vertex_names, nm$id)]
      v_genes[is.na(v_genes)] <- NA_character_
      igraph::V(g)$v <- v_genes
    }
  }
  
  # --- Basic Network Metrics ---
  # Ensure all are plain numeric vectors (drop names and classes)
  deg <- as.numeric(igraph::degree(g))
  pr <- as.numeric(igraph::page_rank(g)$vector)
  eig <- as.numeric(igraph::eigen_centrality(g)$vector)
  clcoef <- as.numeric(igraph::transitivity(g, type = "local"))
  clcoef[is.nan(clcoef)] <- 0
  
  # Community detection
  comm <- igraph::cluster_louvain(g, resolution = 1.0)
  comm_membership <- as.integer(igraph::membership(comm))
  
  # Community churn (temporal comparison)
  community_churn <- tibble::tibble()
  if (!is.null(previous_network) && !is.null(previous_network$edges) && nrow(previous_network$edges) > 0) {
    tryCatch({
      prev_g <- igraph::graph_from_data_frame(previous_network$edges, directed = FALSE)
      prev_comm <- igraph::cluster_louvain(prev_g)
      prev_map <- igraph::membership(prev_comm)
      curr_map <- igraph::membership(comm)
      common <- intersect(names(prev_map), names(curr_map))
      if (length(common) > 0) {
        community_churn <- tibble::tibble(
          node_id  = common,
          prev_comm = as.integer(prev_map[common]),
          curr_comm = as.integer(curr_map[common])
        )
      }
    }, error = function(e) {
      warning("Could not compute community churn: ", e$message)
    })
  }
  
  # --- Node-level metrics ---
  # Create tibble with explicit type conversions
  node_metrics <- tibble::tibble(
    node_id = vertex_names,
    degree = deg,
    pagerank = pr,
    eigen_centrality = eig,
    clust_coef = clcoef,
    community_id = comm_membership,
    v = v_genes
  )
  
  # --- ENHANCED NODE METRICS ---
  # K-core decomposition (relatively fast, always compute)
  kcore <- as.numeric(igraph::coreness(g))
  node_metrics$kcore <- kcore
  
  # Expensive metrics - compute unless skipped
  if (!skip_expensive) {
    # Betweenness centrality - O(V*E)
    betw <- tryCatch({
      as.numeric(igraph::betweenness(g, normalized = TRUE))
    }, error = function(e) {
      warning("Betweenness calculation failed: ", e$message)
      rep(NA_real_, n_vertices)
    })
    node_metrics$betweenness <- betw
    
    # Constraint (structural holes) - expensive for dense networks
    constraint_vals <- tryCatch({
      as.numeric(igraph::constraint(g))
    }, error = function(e) {
      warning("Constraint calculation failed: ", e$message)
      rep(NA_real_, n_vertices)
    })
    node_metrics$constraint <- constraint_vals
  } else {
    betw <- rep(NA_real_, n_vertices)
    constraint_vals <- rep(NA_real_, n_vertices)
    node_metrics$betweenness <- betw
    node_metrics$constraint <- constraint_vals
  }
  
  # --- DRTC Integration ---
  node_metrics$CD8_DRTC <- FALSE
  node_metrics$CD4_DRTC <- FALSE
  
  if (!is.null(drtc_labels) && length(drtc_labels) > 0) {
    # Get all DRTC sequences
    drtc_all_nodes <- unique(unlist(lapply(drtc_labels, function(x) {
      if (is.data.frame(x) && "amino_acid" %in% colnames(x)) {
        as.character(x$amino_acid)
      } else {
        as.character(x)
      }
    })))
    
    # Basic AA-based matching
    drtc_by_aa <- vertex_names %in% drtc_all_nodes
    
    # Process each DRTC type
    for (drtc_type in names(drtc_labels)) {
      lbl <- drtc_labels[[drtc_type]]
      flag_vec <- drtc_by_aa  # Default to AA-based matching
      
      # Try V+AA matching if possible
      if (is.data.frame(lbl) && all(c("v", "amino_acid") %in% names(lbl))) {
        if (!all(is.na(v_genes))) {
          key_lbl <- paste(lbl$v, lbl$amino_acid, sep = ":")
          key_vtx <- paste(v_genes, vertex_names, sep = ":")
          flag_vec <- key_vtx %in% key_lbl
        }
      }
      
      # Assign to appropriate column
      if (drtc_type == "CD8_DRTC") {
        node_metrics$CD8_DRTC <- flag_vec
      } else if (drtc_type == "CD4_DRTC") {
        node_metrics$CD4_DRTC <- flag_vec
      }
    }
  }
  
  # DRTC node-level metrics (homophily, constraint)
  drtc_node_metrics <- tibble::tibble()
  drtc_by_aa <- node_metrics$CD8_DRTC | node_metrics$CD4_DRTC
  drtc_in_network <- node_metrics$node_id[drtc_by_aa]
  
  if (length(drtc_in_network) > 0 && !skip_expensive) {
    tryCatch({
      drtc_constraints <- igraph::constraint(g, nodes = drtc_in_network)
      
      drtc_homophily <- purrr::map_dfr(drtc_in_network, function(n) {
        nbr_ids <- igraph::as_ids(igraph::neighbors(g, n))
        n_neighbors <- length(nbr_ids)
        hom <- if (n_neighbors > 0) mean(nbr_ids %in% drtc_in_network) else NA_real_
        tibble::tibble(node_id = n, drtc_homophily = hom)
      })
      
      drtc_node_metrics <- tibble::tibble(
        node_id = names(drtc_constraints),
        drtc_constraint = as.numeric(drtc_constraints)
      ) %>%
        dplyr::left_join(drtc_homophily, by = "node_id")
    }, error = function(e) {
      warning("DRTC node metrics failed: ", e$message)
    })
  }
  
  # Community-level DRTC enrichment
  comm_drtc_enrichment <- tibble::tibble()
  if (any(drtc_by_aa)) {
    node_metrics$DRTC_any <- drtc_by_aa
    
    tryCatch({
      comm_drtc_enrichment <- purrr::map_dfr(unique(node_metrics$community_id), function(cid) {
        cm <- dplyr::filter(node_metrics, community_id == cid)
        n_comm <- nrow(cm)
        total_n <- nrow(node_metrics)
        drtc_tot <- sum(node_metrics$DRTC_any)
        drtc_in <- sum(cm$DRTC_any)
        
        p_val <- if (drtc_tot > 0 && n_comm > 0) {
          stats::phyper(q = drtc_in - 1, m = drtc_tot, n = total_n - drtc_tot, 
                        k = n_comm, lower.tail = FALSE)
        } else {
          NA_real_
        }
        
        tibble::tibble(
          community_id = cid,
          DRTC_count = drtc_in,
          DRTC_enrichment_p = p_val,
          CD8_DRTC_count = sum(cm$CD8_DRTC),
          CD4_DRTC_count = sum(cm$CD4_DRTC)
        )
      })
    }, error = function(e) {
      warning("Community DRTC enrichment failed: ", e$message)
    })
  }
  
  # --- Graph-level metrics ---
  comp <- igraph::components(g)
  
  # Helper for safe density
  safe_density <- function(g) {
    if (igraph::vcount(g) > 1) igraph::edge_density(g) else 0
  }
  
  # Helper for giant component fraction
  giant_component_fraction <- function(g) {
    if (igraph::vcount(g) == 0) return(0)
    comp <- igraph::components(g)
    max(comp$csize) / igraph::vcount(g)
  }
  
  graph_metrics <- tibble::tibble(
    n_nodes = n_vertices,
    n_edges = igraph::ecount(g),
    density = safe_density(g),
    mean_degree = mean(deg, na.rm = TRUE),
    sd_degree = stats::sd(deg, na.rm = TRUE),
    global_clust_coef = if (n_vertices > 2) igraph::transitivity(g, type = "global") else NA_real_,
    mean_local_clust = mean(clcoef, na.rm = TRUE),
    n_components = comp$no,
    giant_comp_frac = giant_component_fraction(g),
    modularity = igraph::modularity(comm),
    n_communities = length(unique(comm_membership))
  )
  
  # --- ENHANCED GRAPH-LEVEL METRICS ---
  # K-core metrics (fast)
  graph_metrics$max_kcore <- max(kcore, na.rm = TRUE)
  graph_metrics$mean_kcore <- mean(kcore, na.rm = TRUE)
  graph_metrics$frac_in_max_core <- sum(kcore == max(kcore, na.rm = TRUE)) / n_vertices
  
  # Degree distribution properties (fast)
  graph_metrics$degree_variance <- stats::var(deg, na.rm = TRUE)
  graph_metrics$degree_cv <- if (mean(deg, na.rm = TRUE) > 0) {
    stats::sd(deg, na.rm = TRUE) / mean(deg, na.rm = TRUE)
  } else NA_real_
  
  deg_freq <- table(deg) / length(deg)
  graph_metrics$degree_entropy <- -sum(deg_freq * log2(deg_freq + 1e-10))
  
  # Expensive graph metrics
  if (!skip_expensive) {
    graph_metrics$mean_betweenness <- mean(betw, na.rm = TRUE)
    graph_metrics$max_betweenness <- max(betw, na.rm = TRUE)
    
    # Compute centralization from existing betweenness (avoid recalculating!)
    graph_metrics$betweenness_centralization <- tryCatch({
      if (all(is.na(betw))) {
        NA_real_
      } else {
        max_betw <- max(betw, na.rm = TRUE)
        sum_diff <- sum(max_betw - betw, na.rm = TRUE)
        theoretical_max <- (n_vertices - 1) * (n_vertices - 2) / 2
        if (theoretical_max > 0) sum_diff / theoretical_max else NA_real_
      }
    }, error = function(e) NA_real_)
    
    graph_metrics$mean_constraint <- mean(constraint_vals, na.rm = TRUE)
    
    # Global efficiency (very expensive - only for smaller networks)
    if (n_vertices <= 500) {
      graph_metrics$global_efficiency <- tryCatch({
        igraph::global_efficiency(g)
      }, error = function(e) NA_real_)
    } else {
      graph_metrics$global_efficiency <- NA_real_
    }
  } else {
    graph_metrics$mean_betweenness <- NA_real_
    graph_metrics$max_betweenness <- NA_real_
    graph_metrics$betweenness_centralization <- NA_real_
    graph_metrics$mean_constraint <- NA_real_
    graph_metrics$global_efficiency <- NA_real_
  }
  
  # Average path length and diameter
  tryCatch({
    if (igraph::is_connected(g)) {
      graph_metrics$avg_path_length <- igraph::mean_distance(g, directed = FALSE)
      graph_metrics$diameter <- igraph::diameter(g, directed = FALSE)
    } else {
      gc_idx <- which.max(comp$csize)
      gc_nodes <- which(comp$membership == gc_idx)
      if (length(gc_nodes) > 1) {
        gc_subgraph <- igraph::induced_subgraph(g, gc_nodes)
        graph_metrics$avg_path_length <- igraph::mean_distance(gc_subgraph, directed = FALSE)
        graph_metrics$diameter <- igraph::diameter(gc_subgraph, directed = FALSE)
      } else {
        graph_metrics$avg_path_length <- NA_real_
        graph_metrics$diameter <- NA_real_
      }
    }
  }, error = function(e) {
    graph_metrics$avg_path_length <<- NA_real_
    graph_metrics$diameter <<- NA_real_
  })
  
  # DRTC graph-level metrics
  if (!is.null(drtc_labels) && length(drtc_labels) > 0) {
    for (drtc_type in names(drtc_labels)) {
      drtc_data <- drtc_labels[[drtc_type]]
      
      if (is.data.frame(drtc_data) && "amino_acid" %in% colnames(drtc_data)) {
        drtc_seqs <- unique(as.character(drtc_data$amino_acid))
      } else {
        drtc_seqs <- unique(as.character(drtc_data))
      }
      
      drtc_nodes <- intersect(drtc_seqs, vertex_names)
      
      graph_metrics[[paste0(drtc_type, "_fraction")]] <- length(drtc_nodes) / n_vertices
      
      if (length(drtc_nodes) > 1) {
        drtc_subgraph <- igraph::induced_subgraph(g, drtc_nodes)
        graph_metrics[[paste0(drtc_type, "_connectivity")]] <- 
          igraph::edge_density(drtc_subgraph)
      } else {
        graph_metrics[[paste0(drtc_type, "_connectivity")]] <- NA_real_
      }
    }
  }
  
  # DRTC assortativity and mixing matrix
  if (any(drtc_by_aa)) {
    tryCatch({
      drtc_union_flag <- setNames(drtc_by_aa, node_metrics$node_id)
      
      # Assortativity
      node_types_int <- as.integer(drtc_union_flag)
      if (!all(node_types_int == 0) && !all(node_types_int == 1)) {
        graph_metrics$assortativity_drtc <- igraph::assortativity_nominal(
          g, types = node_types_int, directed = FALSE
        )
      } else {
        graph_metrics$assortativity_drtc <- NA_real_
      }
      
      # Mixing matrix
      type_labels <- ifelse(drtc_union_flag, "DRTC", "Non-DRTC")
      names(type_labels) <- node_metrics$node_id
      
      if (igraph::ecount(g) > 0) {
        el <- igraph::as_edgelist(g, names = TRUE)
        from_types <- type_labels[el[, 1]]
        to_types <- type_labels[el[, 2]]
        
        edge_pairs <- data.frame(
          from = pmin(from_types, to_types),
          to = pmax(from_types, to_types),
          stringsAsFactors = FALSE
        )
        
        mix <- edge_pairs %>%
          dplyr::count(from, to, name = "count") %>%
          dplyr::mutate(frac = count / sum(count))
        
        graph_metrics$mix_drtc_drtc <- mix %>% 
          dplyr::filter(from == "DRTC", to == "DRTC") %>% 
          dplyr::pull(frac) %>% 
          {if (length(.) == 0) 0 else .[1]}
        
        graph_metrics$mix_drtc_nond <- mix %>% 
          dplyr::filter(from == "DRTC", to == "Non-DRTC") %>% 
          dplyr::pull(frac) %>% 
          {if (length(.) == 0) 0 else .[1]}
        
        graph_metrics$mix_nond_nond <- mix %>% 
          dplyr::filter(from == "Non-DRTC", to == "Non-DRTC") %>% 
          dplyr::pull(frac) %>% 
          {if (length(.) == 0) 0 else .[1]}
      }
    }, error = function(e) {
      warning("DRTC assortativity/mixing failed: ", e$message)
      graph_metrics$assortativity_drtc <<- NA_real_
      graph_metrics$mix_drtc_drtc <<- NA_real_
      graph_metrics$mix_drtc_nond <<- NA_real_
      graph_metrics$mix_nond_nond <<- NA_real_
    })
  }
  
  # --- Temporal metrics (if previous network provided) ---
  if (!is.null(previous_network) && !is.null(previous_network$edges) && nrow(previous_network$edges) > 0) {
    tryCatch({
      prev_g <- igraph::graph_from_data_frame(previous_network$edges, directed = FALSE)
      
      prev_nodes <- igraph::V(prev_g)$name
      curr_nodes <- vertex_names
      
      nodes_gained <- setdiff(curr_nodes, prev_nodes)
      nodes_lost <- setdiff(prev_nodes, curr_nodes)
      nodes_stable <- intersect(curr_nodes, prev_nodes)
      
      total_nodes <- length(prev_nodes) + length(curr_nodes)
      graph_metrics$node_turnover <- if (total_nodes > 0) {
        (length(nodes_gained) + length(nodes_lost)) / total_nodes
      } else NA_real_
      
      graph_metrics$node_retention <- if (length(prev_nodes) > 0) {
        length(nodes_stable) / length(prev_nodes)
      } else NA_real_
      
      # Edge Jaccard
      prev_edges <- igraph::as_edgelist(prev_g) %>%
        apply(1, function(x) paste(sort(x), collapse = "-"))
      curr_edges <- igraph::as_edgelist(g) %>%
        apply(1, function(x) paste(sort(x), collapse = "-"))
      
      union_edges <- length(union(curr_edges, prev_edges))
      graph_metrics$edge_jaccard <- if (union_edges > 0) {
        length(intersect(curr_edges, prev_edges)) / union_edges
      } else NA_real_
      
    }, error = function(e) {
      warning("Temporal metrics failed: ", e$message)
      graph_metrics$node_turnover <<- NA_real_
      graph_metrics$node_retention <<- NA_real_
      graph_metrics$edge_jaccard <<- NA_real_
    })
  }
  
  # Add metadata
  if (!is.null(metadata) && nrow(metadata) > 0) {
    meta_cols <- c("sample_id", "timepoint", "tissue", "status_3mo", 
                   "hla_mismatch_cat", "hla_mismatch_num", "induction")
    available_cols <- intersect(meta_cols, colnames(metadata))
    
    if (length(available_cols) > 0) {
      meta_row <- metadata %>%
        dplyr::select(dplyr::any_of(available_cols)) %>%
        dplyr::slice(1)
      
      graph_metrics <- dplyr::bind_cols(graph_metrics, meta_row)
    }
  }
  
  # --- Cluster-level metrics ---
  cluster_metrics <- tibble::tibble(
    community_id = as.numeric(names(igraph::sizes(comm))),
    n_nodes = as.integer(igraph::sizes(comm))
  )
  
  # Add density for each cluster
  cluster_metrics <- cluster_metrics %>%
    dplyr::mutate(
      metrics = purrr::map(community_id, function(id) {
        cluster_nodes <- which(comm_membership == id)
        if (length(cluster_nodes) > 0) {
          subgraph <- igraph::induced_subgraph(g, cluster_nodes)
          tibble::tibble(
            n_edges = igraph::ecount(subgraph),
            density = safe_density(subgraph)
          )
        } else {
          tibble::tibble(n_edges = 0L, density = 0)
        }
      })
    ) %>%
    tidyr::unnest(metrics)
  
  # Add DRTC enrichment to clusters
  if (nrow(comm_drtc_enrichment) > 0) {
    cluster_metrics <- cluster_metrics %>%
      dplyr::left_join(comm_drtc_enrichment, by = "community_id")
  }
  
  # Return results
  list(
    node_metrics = node_metrics,
    graph_metrics = graph_metrics,
    cluster_metrics = cluster_metrics,
    community_churn = community_churn
  )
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
  # Step 4B: PBMC-KIDNEY TISSUE OVERLAP ANALYSIS
  ################################################################################
  
  #' Analyze clone overlap between PBMC and Kidney networks
  #' @param cfg Configuration list
  #' @param unified_df The unified graph metrics dataframe
  #' @return Tibble with overlap statistics per patient-timepoint
  step04b_tissue_overlap_analysis <- function(cfg, unified_df) {
    
    log_message("=== Analyzing PBMC-Kidney Clone Overlap ===")
    
    network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
    output_dir <- file.path(cfg$paths$summary_dir, "TissueOverlap")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Get unique patient-timepoint combinations
    patient_timepoints <- unified_df %>%
      dplyr::distinct(sample_id, timepoint) %>%
      dplyr::filter(!is.na(sample_id), !is.na(timepoint))
    
    log_message(sprintf("Analyzing %d patient-timepoint combinations", 
                        nrow(patient_timepoints)))
    
    # Calculate overlap for each patient-timepoint
    overlap_results <- purrr::pmap_dfr(patient_timepoints, function(sample_id, timepoint) {
      
      # Construct file paths
      pbmc_file <- file.path(network_dir, 
                             sprintf("%s_tp%02d_PBMC_Network.rds", sample_id, timepoint))
      kidney_file <- file.path(network_dir, 
                               sprintf("%s_tp%02d_Kidney_Network.rds", sample_id, timepoint))
      
      # Check if both files exist
      if(!file.exists(pbmc_file) || !file.exists(kidney_file)) {
        return(NULL)
      }
      
      # Load networks
      pbmc_net <- tryCatch(readRDS(pbmc_file), error = function(e) NULL)
      kidney_net <- tryCatch(readRDS(kidney_file), error = function(e) NULL)
      
      if(is.null(pbmc_net) || is.null(kidney_net)) {
        return(NULL)
      }
      
      # Extract node lists
      pbmc_nodes <- extract_network_nodes(pbmc_net)
      kidney_nodes <- extract_network_nodes(kidney_net)
      
      if(length(pbmc_nodes) == 0 || length(kidney_nodes) == 0) {
        return(NULL)
      }
      
      # Calculate overlap metrics
      shared_nodes <- intersect(pbmc_nodes, kidney_nodes)
      pbmc_only <- setdiff(pbmc_nodes, kidney_nodes)
      kidney_only <- setdiff(kidney_nodes, pbmc_nodes)
      all_nodes <- union(pbmc_nodes, kidney_nodes)
      
      # Jaccard similarity
      jaccard <- length(shared_nodes) / length(all_nodes)
      
      # Sorensen-Dice coefficient
      sorensen <- 2 * length(shared_nodes) / (length(pbmc_nodes) + length(kidney_nodes))
      
      # Overlap coefficient (Szymkiewicz-Simpson)
      overlap_coef <- length(shared_nodes) / min(length(pbmc_nodes), length(kidney_nodes))
      
      tibble::tibble(
        sample_id = sample_id,
        timepoint = timepoint,
        n_pbmc_nodes = length(pbmc_nodes),
        n_kidney_nodes = length(kidney_nodes),
        n_shared = length(shared_nodes),
        n_pbmc_only = length(pbmc_only),
        n_kidney_only = length(kidney_only),
        jaccard_similarity = jaccard,
        sorensen_dice = sorensen,
        overlap_coefficient = overlap_coef,
        frac_pbmc_shared = length(shared_nodes) / length(pbmc_nodes),
        frac_kidney_shared = length(shared_nodes) / length(kidney_nodes),
        frac_kidney_unique = length(kidney_only) / length(kidney_nodes)
      )
    })
    
    if(nrow(overlap_results) == 0) {
      log_message("WARNING: No valid overlap comparisons found")
      return(NULL)
    }
    
    # Add clinical metadata
    metadata_cols <- c("sample_id", "status_3mo", "induction", "hla_mismatch_num")
    available_cols <- intersect(metadata_cols, colnames(unified_df))
    
    if(length(available_cols) > 1) {
      patient_meta <- unified_df %>%
        dplyr::select(dplyr::all_of(available_cols)) %>%
        dplyr::distinct()
      
      overlap_results <- overlap_results %>%
        dplyr::left_join(patient_meta, by = "sample_id")
    }
    
    # Save results
    saveRDS(overlap_results, file.path(output_dir, "tissue_overlap_metrics.rds"))
    readr::write_csv(overlap_results, file.path(output_dir, "tissue_overlap_metrics.csv"))
    
    log_message(sprintf("Overlap analysis complete: %d comparisons", nrow(overlap_results)))
    
    # Generate summary statistics
    overlap_summary <- generate_overlap_summary(overlap_results, output_dir)
    
    overlap_results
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
  # STEP 5b: SENSITIVITY ANALYSIS
  ################################################################################
  
  #' Run comprehensive sensitivity analyses
  step05b_sensitivity_analysis <- function(cfg, unified_df, stat_results = NULL) {
    
    log_message("═══════════════════════════════════════════════════════")
    log_message("SENSITIVITY ANALYSIS")
    log_message("═══════════════════════════════════════════════════════")
    
    # Create output directory
    sens_dir <- file.path(cfg$paths$summary_dir, "SensitivityAnalysis")
    dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)
    
    results <- list()
    
    # ==========================================================================
    # 1. THRESHOLD SENSITIVITY
    # Tests how network metrics change with different edit distance thresholds
    # ==========================================================================
    
    log_message("[1/4] Testing threshold sensitivity...")
    
    # Note: threshold_sensitivity() function already exists in the codebase (line 165)
    # This extends it to test statistical conclusions
    
    results$threshold <- test_threshold_sensitivity(cfg, unified_df)
    
    # ==========================================================================
    # 2. NETWORK SIZE NORMALIZATION
    # Tests whether results hold after controlling for network size
    # ==========================================================================
    
    log_message("[2/4] Testing network size effects...")
    
    results$size_effects <- test_size_normalization(unified_df)
    
    # ==========================================================================
    # 3. BOOTSTRAP STABILITY
    # Tests stability of key findings via bootstrap resampling
    # ==========================================================================
    
    log_message("[3/4] Bootstrap stability testing...")
    
    results$bootstrap <- test_bootstrap_stability(unified_df, n_boot = 500)
    
    # ==========================================================================
    # 4. INFLUENTIAL OBSERVATIONS
    # Identifies patients with outsized influence on results
    # ==========================================================================
    
    log_message("[4/4] Checking for influential observations...")
    
    results$influential <- test_influential_observations(unified_df)
    
    # ==========================================================================
    # SAVE RESULTS
    # ==========================================================================
    
    saveRDS(results, file.path(sens_dir, "sensitivity_results.rds"))
    
    # Generate summary report
    generate_sensitivity_report(results, sens_dir)
    
    log_message("Sensitivity analysis complete")
    log_message(sprintf("Output directory: %s", sens_dir))
    
    results
  }
  
  
  # =============================================================================
  # THRESHOLD SENSITIVITY
  # =============================================================================
  
  #' Test sensitivity of results to edit distance threshold
  #' @param cfg Configuration list
  #' @param unified_df Unified dataframe
  #' @return Tibble with metrics across thresholds
  test_threshold_sensitivity <- function(cfg, unified_df) {
    
    # This would ideally rebuild networks at different thresholds
    
    # For now, we analyze how metrics correlate with network size
    # (a proxy for threshold effects)
    
    # Test correlation between n_nodes (affected by threshold) and key metrics
    metrics_to_test <- c("modularity", "density", "mean_degree", "global_clust_coef")
    available <- intersect(metrics_to_test, colnames(unified_df))
    
    if(!"n_nodes" %in% colnames(unified_df) || length(available) == 0) {
      return(tibble::tibble(
        metric = character(),
        cor_with_size = numeric(),
        p_value = numeric()
      ))
    }
    
    purrr::map_dfr(available, function(metric) {
      test <- cor.test(unified_df$n_nodes, unified_df[[metric]], 
                       method = "spearman", use = "complete.obs")
      tibble::tibble(
        metric = metric,
        cor_with_size = test$estimate,
        p_value = test$p.value,
        interpretation = dplyr::case_when(
          abs(test$estimate) > 0.7 ~ "Strong size dependence - interpret with caution",
          abs(test$estimate) > 0.4 ~ "Moderate size dependence - consider normalizing",
          TRUE ~ "Weak size dependence - likely robust"
        )
      )
    })
  }
  
  
  # =============================================================================
  # NETWORK SIZE NORMALIZATION
  # =============================================================================
  
  #' Test whether outcome associations hold after size adjustment
  #' @param unified_df Unified dataframe
  #' @return List with size-adjusted analysis results
  test_size_normalization <- function(unified_df) {
    
    if(!"n_nodes" %in% colnames(unified_df) || !"status_3mo" %in% colnames(unified_df)) {
      return(list(error = "Missing required columns"))
    }
    
    metrics_to_test <- c("modularity", "density", "mean_degree", "global_clust_coef")
    available <- intersect(metrics_to_test, colnames(unified_df))
    
    results <- list()
    
    for(metric in available) {
      
      # Unadjusted model
      formula_unadj <- as.formula(paste(metric, "~ status_3mo"))
      model_unadj <- tryCatch(
        lm(formula_unadj, data = unified_df),
        error = function(e) NULL
      )
      
      # Size-adjusted model
      formula_adj <- as.formula(paste(metric, "~ status_3mo + n_nodes"))
      model_adj <- tryCatch(
        lm(formula_adj, data = unified_df),
        error = function(e) NULL
      )
      
      if(!is.null(model_unadj) && !is.null(model_adj)) {
        
        # Extract p-values for status effect
        p_unadj <- tryCatch({
          anova(model_unadj)["status_3mo", "Pr(>F)"]
        }, error = function(e) NA)
        
        p_adj <- tryCatch({
          anova(model_adj)["status_3mo", "Pr(>F)"]
        }, error = function(e) NA)
        
        results[[metric]] <- tibble::tibble(
          metric = metric,
          p_unadjusted = p_unadj,
          p_size_adjusted = p_adj,
          sig_unadjusted = p_unadj < 0.05,
          sig_adjusted = p_adj < 0.05,
          conclusion = dplyr::case_when(
            is.na(p_unadj) | is.na(p_adj) ~ "Could not test",
            p_unadj < 0.05 & p_adj < 0.05 ~ "Robust to size adjustment",
            p_unadj < 0.05 & p_adj >= 0.05 ~ "Effect confounded by network size",
            p_unadj >= 0.05 & p_adj < 0.05 ~ "Effect revealed after size adjustment",
            TRUE ~ "No significant effect"
          )
        )
      }
    }
    
    dplyr::bind_rows(results)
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
      
      log_message("═══════════════════════════════════════════════════════")
      log_message("PREDICTIVE MODELING")
      log_message("═══════════════════════════════════════════════════════")
      
      # Load required packages
      suppressPackageStartupMessages({
        require(caret)
        require(randomForest)
        require(pROC)
      })
      
      # Create output directory
      pred_dir <- file.path(cfg$paths$summary_dir, "PredictiveModels")
      dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
      
      # Initialize results
      results <- list()
      
      # ==========================================================================
      # DATA PREPARATION
      # ==========================================================================
      
      log_message("[1/5] Preparing data...")
      
      # Filter to complete cases with valid outcome
      model_df <- unified_df %>%
        dplyr::filter(!is.na(status_3mo), !is.na(sample_id)) %>%
        dplyr::mutate(
          status_3mo = factor(status_3mo, levels = c("Stable", "Borderline", "Reject")),
          # Binary outcome for ROC analysis
          is_reject = factor(ifelse(status_3mo == "Reject", "Reject", "NotReject"),
                             levels = c("NotReject", "Reject"))
        )
      
      # Define candidate features
      network_features <- c(
        "modularity", "density", "mean_degree", "sd_degree",
        "global_clust_coef", "mean_local_clust",
        "giant_comp_frac", "n_components", "n_communities"
      )
      
      # Enhanced network features (from updated metrics)
      enhanced_features <- c(
        "mean_betweenness", "max_betweenness", "betweenness_centralization",
        "max_kcore", "mean_kcore", "frac_in_max_core",
        "avg_path_length", "diameter",
        "degree_variance", "degree_cv", "degree_entropy",
        "global_efficiency", "mean_constraint"
      )
      
      drtc_features <- c(
        "CD8_DRTC_fraction", "CD4_DRTC_fraction",
        "CD8_DRTC_connectivity", "CD4_DRTC_connectivity",
        "assortativity_drtc", "mix_drtc_drtc"
      )
      
      temporal_features <- c(
        "node_turnover", "node_retention", "edge_jaccard"
      )
      
      # Select features that exist in data
      all_candidate_features <- c(network_features, enhanced_features, drtc_features, temporal_features)
      available_features <- intersect(all_candidate_features, colnames(model_df))
      
      log_message(sprintf("  Available features: %d / %d candidates", 
                          length(available_features), length(all_candidate_features)))
      
      # Remove features with too many NAs (>30%)
      na_fracs <- sapply(model_df[, available_features], function(x) mean(is.na(x)))
      valid_features <- names(na_fracs)[na_fracs < 0.30]
      
      log_message(sprintf("  Features after NA filter: %d", length(valid_features)))
      
      if(length(valid_features) < 3) {
        log_message("ERROR: Insufficient features for modeling")
        return(list(error = "Insufficient features"))
      }
      
      # Prepare final modeling dataset
      model_data <- model_df %>%
        dplyr::select(sample_id, status_3mo, is_reject, timepoint, tissue, 
                      dplyr::all_of(valid_features)) %>%
        tidyr::drop_na(dplyr::all_of(valid_features))
      
      log_message(sprintf("  Final dataset: %d samples, %d features", 
                          nrow(model_data), length(valid_features)))
      
      results$n_samples <- nrow(model_data)
      results$n_features <- length(valid_features)
      results$features_used <- valid_features
      
      # ==========================================================================
      # CROSS-VALIDATION SETUP
      # ==========================================================================
      
      log_message("[2/5] Setting up cross-validation...")
      
      # Leave-one-patient-out cross-validation
      patients <- unique(model_data$sample_id)
      n_patients <- length(patients)
      
      # Create fold indices (group by patient)
      cv_folds <- caret::groupKFold(model_data$sample_id, k = n_patients)
      
      # Training control
      train_control <- caret::trainControl(
        method = "cv",
        index = cv_folds,
        classProbs = TRUE,
        summaryFunction = caret::multiClassSummary,
        savePredictions = "final",
        verboseIter = FALSE
      )
      
      # Binary outcome control (for Reject vs. NotReject)
      train_control_binary <- caret::trainControl(
        method = "cv",
        index = cv_folds,
        classProbs = TRUE,
        summaryFunction = caret::twoClassSummary,
        savePredictions = "final",
        verboseIter = FALSE
      )
      
      log_message(sprintf("  Cross-validation: Leave-one-patient-out (%d folds)", n_patients))
      
      # ==========================================================================
      # RANDOM FOREST - MULTICLASS
      # ==========================================================================
      
      log_message("[3/5] Training Random Forest (3-class)...")
      
      set.seed(42)
      
      rf_multiclass <- tryCatch({
        caret::train(
          x = model_data[, valid_features],
          y = model_data$status_3mo,
          method = "rf",
          trControl = train_control,
          tuneGrid = expand.grid(mtry = seq(2, min(6, length(valid_features)), by = 1)),
          importance = TRUE,
          ntree = 500
        )
      }, error = function(e) {
        log_message(sprintf("  ERROR: RF multiclass failed - %s", e$message))
        NULL
      })
      
      if(!is.null(rf_multiclass)) {
        results$rf_multiclass <- list(
          model = rf_multiclass,
          best_mtry = rf_multiclass$bestTune$mtry,
          cv_accuracy = max(rf_multiclass$results$Accuracy),
          cv_kappa = max(rf_multiclass$results$Kappa)
        )
        
        # Confusion matrix from CV predictions
        cv_preds <- rf_multiclass$pred %>%
          dplyr::filter(mtry == rf_multiclass$bestTune$mtry)
        
        results$rf_multiclass$confusion <- caret::confusionMatrix(
          cv_preds$pred, cv_preds$obs
        )
        
        # Variable importance
        var_imp <- caret::varImp(rf_multiclass)$importance
        var_imp$feature <- rownames(var_imp)
        var_imp <- var_imp %>%
          dplyr::arrange(dplyr::desc(Overall)) %>%
          dplyr::select(feature, dplyr::everything())
        
        results$rf_multiclass$importance <- var_imp
        
        log_message(sprintf("  CV Accuracy: %.3f, Kappa: %.3f", 
                            results$rf_multiclass$cv_accuracy,
                            results$rf_multiclass$cv_kappa))
      }
      
      # ==========================================================================
      # RANDOM FOREST - BINARY (Reject vs. Not)
      # ==========================================================================
      
      log_message("[4/5] Training Random Forest (Binary: Reject vs. Not)...")
      
      set.seed(42)
      
      rf_binary <- tryCatch({
        caret::train(
          x = model_data[, valid_features],
          y = model_data$is_reject,
          method = "rf",
          trControl = train_control_binary,
          tuneGrid = expand.grid(mtry = seq(2, min(6, length(valid_features)), by = 1)),
          metric = "ROC",
          importance = TRUE,
          ntree = 500
        )
      }, error = function(e) {
        log_message(sprintf("  ERROR: RF binary failed - %s", e$message))
        NULL
      })
      
      if(!is.null(rf_binary)) {
        results$rf_binary <- list(
          model = rf_binary,
          best_mtry = rf_binary$bestTune$mtry,
          cv_auc = max(rf_binary$results$ROC),
          cv_sensitivity = rf_binary$results$Sens[which.max(rf_binary$results$ROC)],
          cv_specificity = rf_binary$results$Spec[which.max(rf_binary$results$ROC)]
        )
        
        # ROC curve from CV predictions
        cv_preds_binary <- rf_binary$pred %>%
          dplyr::filter(mtry == rf_binary$bestTune$mtry)
        
        results$rf_binary$roc <- pROC::roc(
          response = cv_preds_binary$obs,
          predictor = cv_preds_binary$Reject,
          levels = c("NotReject", "Reject"),
          direction = "<"
        )
        
        results$rf_binary$auc <- pROC::auc(results$rf_binary$roc)
        results$rf_binary$ci <- pROC::ci.auc(results$rf_binary$roc)
        
        log_message(sprintf("  CV AUC: %.3f (95%% CI: %.3f - %.3f)", 
                            results$rf_binary$auc,
                            results$rf_binary$ci[1],
                            results$rf_binary$ci[3]))
      }
      
      # ==========================================================================
      # TIMEPOINT-SPECIFIC MODELS
      # ==========================================================================
      
      log_message("[5/5] Training timepoint-specific models...")
      
      timepoints <- sort(unique(model_data$timepoint))
      results$timepoint_models <- list()
      
      for(tp in timepoints) {
        
        tp_data <- model_data %>% dplyr::filter(timepoint == tp)
        
        if(nrow(tp_data) < 10 || length(unique(tp_data$status_3mo)) < 2) {
          log_message(sprintf("  Timepoint %d: Insufficient data, skipping", tp))
          next
        }
        
        # Simplified CV for smaller samples
        tp_patients <- unique(tp_data$sample_id)
        if(length(tp_patients) >= 5) {
          tp_folds <- caret::groupKFold(tp_data$sample_id, k = min(length(tp_patients), 10))
        } else {
          tp_folds <- caret::createFolds(tp_data$is_reject, k = 3)
        }
        
        tp_control <- caret::trainControl(
          method = "cv",
          index = tp_folds,
          classProbs = TRUE,
          summaryFunction = caret::twoClassSummary,
          savePredictions = "final"
        )
        
        tp_model <- tryCatch({
          caret::train(
            x = tp_data[, valid_features],
            y = tp_data$is_reject,
            method = "rf",
            trControl = tp_control,
            tuneGrid = data.frame(mtry = max(2, floor(sqrt(length(valid_features))))),
            metric = "ROC",
            ntree = 200
          )
        }, error = function(e) NULL)
        
        if(!is.null(tp_model)) {
          tp_auc <- max(tp_model$results$ROC, na.rm = TRUE)
          results$timepoint_models[[paste0("tp_", tp)]] <- list(
            timepoint = tp,
            n_samples = nrow(tp_data),
            cv_auc = tp_auc
          )
          log_message(sprintf("  Timepoint %d: AUC = %.3f (n=%d)", tp, tp_auc, nrow(tp_data)))
        }
      }
      
      # ==========================================================================
      # SAVE OUTPUTS
      # ==========================================================================
      
      log_message("Saving results...")
      
      # Save complete results object
      saveRDS(results, file.path(pred_dir, "predictive_modeling_results.rds"))
      
      # Save feature importance as CSV
      if(!is.null(results$rf_multiclass$importance)) {
        readr::write_csv(results$rf_multiclass$importance, 
                         file.path(pred_dir, "feature_importance.csv"))
      }
      
      # Save confusion matrix
      if(!is.null(results$rf_multiclass$confusion)) {
        sink(file.path(pred_dir, "confusion_matrix.txt"))
        print(results$rf_multiclass$confusion)
        sink()
      }
      
      # Create ROC plot
      if(!is.null(results$rf_binary$roc)) {
        pdf(file.path(pred_dir, "roc_curve.pdf"), width = 7, height = 7)
        plot(results$rf_binary$roc, 
             main = sprintf("ROC Curve: Reject vs. Not-Reject\nAUC = %.3f (95%% CI: %.3f - %.3f)",
                            results$rf_binary$auc,
                            results$rf_binary$ci[1],
                            results$rf_binary$ci[3]),
             col = "#C62828", lwd = 2)
        abline(a = 0, b = 1, lty = 2, col = "gray50")
        dev.off()
      }
      
      # Create feature importance plot
      if(!is.null(results$rf_multiclass$importance)) {
        imp_plot_data <- results$rf_multiclass$importance %>%
          dplyr::slice_head(n = 15) %>%
          dplyr::mutate(feature = factor(feature, levels = rev(feature)))
        
        p <- ggplot2::ggplot(imp_plot_data, 
                             ggplot2::aes(x = feature, y = Overall)) +
          ggplot2::geom_col(fill = "#2c5282") +
          ggplot2::coord_flip() +
          ggplot2::labs(
            title = "Random Forest Feature Importance",
            subtitle = sprintf("Top 15 features (CV Accuracy: %.1f%%)", 
                               results$rf_multiclass$cv_accuracy * 100),
            x = NULL,
            y = "Mean Decrease in Accuracy"
          ) +
          ggplot2::theme_bw(base_size = 11)
        
        ggplot2::ggsave(file.path(pred_dir, "feature_importance.pdf"), 
                        p, width = 8, height = 6)
      }
      
      # Summary report
      sink(file.path(pred_dir, "modeling_summary.txt"))
      cat("═══════════════════════════════════════════════════════\n")
      cat("PREDICTIVE MODELING SUMMARY\n")
      cat("═══════════════════════════════════════════════════════\n\n")
      cat(sprintf("Dataset: %d samples, %d features\n", results$n_samples, results$n_features))
      cat(sprintf("Cross-validation: Leave-one-patient-out (%d patients)\n\n", n_patients))
      
      cat("MULTICLASS CLASSIFICATION (Stable/Borderline/Reject):\n")
      if(!is.null(results$rf_multiclass)) {
        cat(sprintf("  Accuracy: %.3f\n", results$rf_multiclass$cv_accuracy))
        cat(sprintf("  Kappa: %.3f\n", results$rf_multiclass$cv_kappa))
      }
      
      cat("\nBINARY CLASSIFICATION (Reject vs. Not-Reject):\n")
      if(!is.null(results$rf_binary)) {
        cat(sprintf("  AUC: %.3f (95%% CI: %.3f - %.3f)\n", 
                    results$rf_binary$auc,
                    results$rf_binary$ci[1],
                    results$rf_binary$ci[3]))
        cat(sprintf("  Sensitivity: %.3f\n", results$rf_binary$cv_sensitivity))
        cat(sprintf("  Specificity: %.3f\n", results$rf_binary$cv_specificity))
      }
      
      cat("\nTIMEPOINT-SPECIFIC MODELS:\n")
      for(tp_name in names(results$timepoint_models)) {
        tp_info <- results$timepoint_models[[tp_name]]
        cat(sprintf("  Month %d: AUC = %.3f (n=%d)\n", 
                    tp_info$timepoint, tp_info$cv_auc, tp_info$n_samples))
      }
      
      cat("\nTOP 10 FEATURES:\n")
      if(!is.null(results$rf_multiclass$importance)) {
        top10 <- head(results$rf_multiclass$importance, 10)
        for(i in 1:nrow(top10)) {
          cat(sprintf("  %2d. %s (%.2f)\n", i, top10$feature[i], top10$Overall[i]))
        }
      }
      cat("\n═══════════════════════════════════════════════════════\n")
      sink()
      
      log_message("═══════════════════════════════════════════════════════")
      log_message("PREDICTIVE MODELING COMPLETE")
      log_message(sprintf("Output directory: %s", pred_dir))
      log_message("═══════════════════════════════════════════════════════")
      
      # Return for use in downstream analyses
      list(
        rf_performance = results$rf_multiclass$confusion,
        rf_importance = results$rf_multiclass$importance,
        auc_reject = results$rf_binary$auc,
        timepoint_aucs = results$timepoint_models,
        full_results = results
      )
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
            title = "Effect Sizes: PBMC vs Kidney Tissue",
            subtitle = "Cohen's d with significance indicators",
            x = "Cohen's d (negative = lower in PBMC, positive = higher in PBMC)",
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
  
  test_bootstrap_stability <- function(unified_df, n_boot = 500) {
    
    if(!"status_3mo" %in% colnames(unified_df)) {
      return(list(error = "Missing status_3mo column"))
    }
    
    # Focus on key metric
    if(!"modularity" %in% colnames(unified_df)) {
      return(list(error = "Missing modularity column"))
    }
    
    set.seed(42)
    
    # Bootstrap the Reject vs. Stable difference in modularity
    reject_vals <- unified_df$modularity[unified_df$status_3mo == "Reject"]
    stable_vals <- unified_df$modularity[unified_df$status_3mo == "Stable"]
    
    reject_vals <- reject_vals[!is.na(reject_vals)]
    stable_vals <- stable_vals[!is.na(stable_vals)]
    
    if(length(reject_vals) < 3 || length(stable_vals) < 3) {
      return(list(error = "Insufficient data for bootstrap"))
    }
    
    boot_diffs <- replicate(n_boot, {
      r_samp <- sample(reject_vals, length(reject_vals), replace = TRUE)
      s_samp <- sample(stable_vals, length(stable_vals), replace = TRUE)
      mean(r_samp) - mean(s_samp)
    })
    
    # Calculate statistics
    observed_diff <- mean(reject_vals) - mean(stable_vals)
    boot_ci <- quantile(boot_diffs, probs = c(0.025, 0.975))
    boot_se <- sd(boot_diffs)
    
    # P-value from bootstrap null
    p_boot <- mean(abs(boot_diffs) >= abs(observed_diff))
    
    list(
      metric = "modularity",
      comparison = "Reject vs Stable",
      observed_difference = observed_diff,
      bootstrap_se = boot_se,
      ci_lower = boot_ci[1],
      ci_upper = boot_ci[2],
      ci_excludes_zero = boot_ci[1] > 0 | boot_ci[2] < 0,
      bootstrap_p = p_boot,
      n_bootstrap = n_boot,
      interpretation = ifelse(boot_ci[1] > 0 | boot_ci[2] < 0,
                              "Effect is stable across bootstrap samples",
                              "Effect may be unstable - CI includes zero")
    )
  }
  
  
  # =============================================================================
  # INFLUENTIAL OBSERVATIONS
  # =============================================================================
  
  #' Identify influential patients/observations
  #' @param unified_df Unified dataframe
  #' @return Tibble with influence metrics per patient
  test_influential_observations <- function(unified_df) {
    
    if(!all(c("sample_id", "status_3mo", "modularity") %in% colnames(unified_df))) {
      return(tibble::tibble(error = "Missing required columns"))
    }
    
    patients <- unique(unified_df$sample_id)
    
    # Fit full model
    full_model <- tryCatch(
      lm(modularity ~ status_3mo, data = unified_df),
      error = function(e) NULL
    )
    
    if(is.null(full_model)) {
      return(tibble::tibble(error = "Could not fit model"))
    }
    
    full_coef <- coef(full_model)
    full_r2 <- summary(full_model)$r.squared
    
    # Leave-one-patient-out analysis
    influence_results <- purrr::map_dfr(patients, function(pt) {
      
      loo_data <- unified_df %>% dplyr::filter(sample_id != pt)
      
      loo_model <- tryCatch(
        lm(modularity ~ status_3mo, data = loo_data),
        error = function(e) NULL
      )
      
      if(is.null(loo_model)) {
        return(tibble::tibble(
          sample_id = pt,
          n_obs_removed = sum(unified_df$sample_id == pt),
          dfbeta_reject = NA_real_,
          delta_r2 = NA_real_
        ))
      }
      
      loo_coef <- coef(loo_model)
      loo_r2 <- summary(loo_model)$r.squared
      
      # Calculate influence metrics
      dfbeta_reject <- if("status_3moReject" %in% names(full_coef) & 
                          "status_3moReject" %in% names(loo_coef)) {
        full_coef["status_3moReject"] - loo_coef["status_3moReject"]
      } else {
        NA_real_
      }
      
      tibble::tibble(
        sample_id = pt,
        n_obs_removed = sum(unified_df$sample_id == pt),
        dfbeta_reject = dfbeta_reject,
        delta_r2 = full_r2 - loo_r2
      )
    })
    
    # Flag influential observations
    influence_results <- influence_results %>%
      dplyr::mutate(
        influential = abs(dfbeta_reject) > 2 * sd(dfbeta_reject, na.rm = TRUE) |
          abs(delta_r2) > 2 * sd(delta_r2, na.rm = TRUE)
      ) %>%
      dplyr::arrange(dplyr::desc(abs(dfbeta_reject)))
    
    influence_results
  }
  
  
  # =============================================================================
  # REPORT GENERATION
  # =============================================================================
  
  #' Generate sensitivity analysis report
  #' @param results List of sensitivity results
  #' @param output_dir Output directory
  generate_sensitivity_report <- function(results, output_dir) {
    
    sink(file.path(output_dir, "sensitivity_report.txt"))
    
    cat("═══════════════════════════════════════════════════════════════════\n")
    cat("SENSITIVITY ANALYSIS REPORT\n")
    cat("═══════════════════════════════════════════════════════════════════\n\n")
    
    # Threshold sensitivity
    cat("1. THRESHOLD/SIZE SENSITIVITY\n")
    cat("─────────────────────────────\n")
    if(!is.null(results$threshold) && nrow(results$threshold) > 0) {
      for(i in 1:nrow(results$threshold)) {
        row <- results$threshold[i,]
        cat(sprintf("   %s: r = %.3f (p = %.4f) - %s\n",
                    row$metric, row$cor_with_size, row$p_value, row$interpretation))
      }
    } else {
      cat("   Could not perform threshold sensitivity analysis\n")
    }
    
    # Size normalization
    cat("\n2. SIZE ADJUSTMENT EFFECTS\n")
    cat("─────────────────────────────\n")
    if(!is.null(results$size_effects) && is.data.frame(results$size_effects)) {
      for(i in 1:nrow(results$size_effects)) {
        row <- results$size_effects[i,]
        cat(sprintf("   %s: p(unadj) = %.4f, p(adj) = %.4f - %s\n",
                    row$metric, row$p_unadjusted, row$p_size_adjusted, row$conclusion))
      }
    } else {
      cat("   Could not perform size adjustment analysis\n")
    }
    
    # Bootstrap stability
    cat("\n3. BOOTSTRAP STABILITY\n")
    cat("─────────────────────────────\n")
    if(!is.null(results$bootstrap) && is.list(results$bootstrap) && !"error" %in% names(results$bootstrap)) {
      cat(sprintf("   Metric: %s\n", results$bootstrap$metric))
      cat(sprintf("   Comparison: %s\n", results$bootstrap$comparison))
      cat(sprintf("   Observed difference: %.4f\n", results$bootstrap$observed_difference))
      cat(sprintf("   Bootstrap SE: %.4f\n", results$bootstrap$bootstrap_se))
      cat(sprintf("   95%% CI: [%.4f, %.4f]\n", results$bootstrap$ci_lower, results$bootstrap$ci_upper))
      cat(sprintf("   Conclusion: %s\n", results$bootstrap$interpretation))
    } else {
      cat("   Could not perform bootstrap analysis\n")
    }
    
    # Influential observations
    cat("\n4. INFLUENTIAL OBSERVATIONS\n")
    cat("─────────────────────────────\n")
    if(!is.null(results$influential) && is.data.frame(results$influential) && 
       !"error" %in% colnames(results$influential)) {
      influential_pts <- results$influential %>% dplyr::filter(influential == TRUE)
      if(nrow(influential_pts) > 0) {
        cat(sprintf("   %d influential patient(s) identified:\n", nrow(influential_pts)))
        for(i in 1:nrow(influential_pts)) {
          cat(sprintf("      - %s (dfbeta = %.4f)\n", 
                      influential_pts$sample_id[i], influential_pts$dfbeta_reject[i]))
        }
        cat("   Consider re-running analyses excluding these patients\n")
      } else {
        cat("   No highly influential patients identified\n")
      }
    } else {
      cat("   Could not perform influence analysis\n")
    }
    
    cat("\n═══════════════════════════════════════════════════════════════════\n")
    
    sink()
  }
  
  generate_overlap_summary <- function(overlap_df, output_dir) {
    
    # Overall statistics
    overall_stats <- overlap_df %>%
      dplyr::summarise(
        n_comparisons = dplyr::n(),
        mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
        sd_jaccard = sd(jaccard_similarity, na.rm = TRUE),
        median_jaccard = median(jaccard_similarity, na.rm = TRUE),
        mean_frac_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
        sd_frac_kidney_unique = sd(frac_kidney_unique, na.rm = TRUE)
      )
    
    # By outcome (if available)
    if("status_3mo" %in% colnames(overlap_df)) {
      by_outcome <- overlap_df %>%
        dplyr::group_by(status_3mo) %>%
        dplyr::summarise(
          n = dplyr::n(),
          mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
          se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(dplyr::n()),
          mean_frac_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
          se_frac_kidney_unique = sd(frac_kidney_unique, na.rm = TRUE) / sqrt(dplyr::n()),
          .groups = "drop"
        )
      
      readr::write_csv(by_outcome, file.path(output_dir, "overlap_by_outcome.csv"))
    } else {
      by_outcome <- NULL
    }
    
    # By timepoint
    by_timepoint <- overlap_df %>%
      dplyr::group_by(timepoint) %>%
      dplyr::summarise(
        n = dplyr::n(),
        mean_jaccard = mean(jaccard_similarity, na.rm = TRUE),
        se_jaccard = sd(jaccard_similarity, na.rm = TRUE) / sqrt(dplyr::n()),
        mean_frac_kidney_unique = mean(frac_kidney_unique, na.rm = TRUE),
        .groups = "drop"
      )
    
    readr::write_csv(by_timepoint, file.path(output_dir, "overlap_by_timepoint.csv"))
    
    # Create visualization
    if("status_3mo" %in% colnames(overlap_df)) {
      p <- ggplot2::ggplot(overlap_df, 
                           ggplot2::aes(x = factor(timepoint), y = jaccard_similarity, 
                                        color = status_3mo, group = sample_id)) +
        ggplot2::geom_line(alpha = 0.3) +
        ggplot2::geom_point(alpha = 0.5) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo), 
                              fun = mean, geom = "line", size = 1.5) +
        ggplot2::stat_summary(ggplot2::aes(group = status_3mo), 
                              fun = mean, geom = "point", size = 3) +
        ggplot2::scale_color_manual(values = c("Stable" = "#2E7D32", 
                                               "Borderline" = "#FFA726", 
                                               "Reject" = "#C62828")) +
        ggplot2::labs(
          title = "PBMC-Kidney Clone Overlap Over Time",
          subtitle = "Individual trajectories with group means",
          x = "Months Post-Transplant",
          y = "Jaccard Similarity",
          color = "3-Month Status"
        ) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(legend.position = "bottom")
      
      ggplot2::ggsave(file.path(output_dir, "overlap_trajectories.pdf"), 
                      p, width = 10, height = 7)
    }
    
    list(
      overall = overall_stats,
      by_outcome = by_outcome,
      by_timepoint = by_timepoint
    )
  }
  
  
  #' Characterize clones shared between PBMC and kidney
  #' @param cfg Configuration list
  #' @param patient Patient ID
  #' @param timepoint Timepoint
  #' @return Tibble with properties of shared clones
  characterize_shared_clones <- function(cfg, patient, timepoint) {
    
    network_dir <- file.path(cfg$paths$processed_dir, "Networks", "Stratified")
    
    pbmc_file <- file.path(network_dir, 
                           sprintf("%s_tp%02d_PBMC_Network.rds", patient, timepoint))
    kidney_file <- file.path(network_dir, 
                             sprintf("%s_tp%02d_Kidney_Network.rds", patient, timepoint))
    
    if(!file.exists(pbmc_file) || !file.exists(kidney_file)) {
      return(NULL)
    }
    
    pbmc_net <- readRDS(pbmc_file)
    kidney_net <- readRDS(kidney_file)
    
    # Build graphs
    g_pbmc <- igraph::graph_from_data_frame(pbmc_net$edges, directed = FALSE)
    g_kidney <- igraph::graph_from_data_frame(kidney_net$edges, directed = FALSE)
    
    # Find shared nodes
    pbmc_nodes <- igraph::V(g_pbmc)$name
    kidney_nodes <- igraph::V(g_kidney)$name
    shared_nodes <- intersect(pbmc_nodes, kidney_nodes)
    
    if(length(shared_nodes) == 0) {
      return(tibble::tibble())
    }
    
    # Get properties in each compartment
    purrr::map_dfr(shared_nodes, function(node) {
      
      pbmc_degree <- igraph::degree(g_pbmc, node)
      kidney_degree <- igraph::degree(g_kidney, node)
      
      pbmc_clust <- igraph::transitivity(g_pbmc, type = "local", vids = node)
      kidney_clust <- igraph::transitivity(g_kidney, type = "local", vids = node)
      
      # Check DRTC status
      is_drtc <- FALSE
      drtc_type <- NA_character_
      
      if(!is.null(pbmc_net$drtc_labels)) {
        for(dtype in names(pbmc_net$drtc_labels)) {
          drtc_seqs <- if(is.data.frame(pbmc_net$drtc_labels[[dtype]])) {
            pbmc_net$drtc_labels[[dtype]]$amino_acid
          } else {
            pbmc_net$drtc_labels[[dtype]]
          }
          if(node %in% drtc_seqs) {
            is_drtc <- TRUE
            drtc_type <- dtype
            break
          }
        }
      }
      
      tibble::tibble(
        sample_id = patient,
        timepoint = timepoint,
        node_id = node,
        pbmc_degree = pbmc_degree,
        kidney_degree = kidney_degree,
        degree_ratio = kidney_degree / max(pbmc_degree, 1),
        pbmc_clust_coef = pbmc_clust,
        kidney_clust_coef = kidney_clust,
        is_drtc = is_drtc,
        drtc_type = drtc_type
      )
    })
  }