################################################################################
# HLA-SPECIFIC ALLELE ANALYSIS FOR TCR NETWORKS
# Analyzes network features associated with specific HLA alleles
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(ComplexHeatmap)
  library(circlize)
})

#' Parse HLA typing from metadata
#' Expects columns like HLA_A1, HLA_A2, HLA_B1, HLA_B2, HLA_DR1, HLA_DR2
parse_hla_alleles <- function(hla_data) {
  
  # Get all HLA columns
  hla_cols <- grep("^HLA_", colnames(hla_data), value = TRUE)
  
  hla_long <- hla_data %>%
    select(sample_id, all_of(hla_cols)) %>%
    pivot_longer(cols = -sample_id,
                 names_to = "locus_position",
                 values_to = "allele") %>%
    filter(!is.na(allele), allele != "") %>%
    mutate(
      locus = str_extract(locus_position, "HLA_[A-Z]+"),
      locus = str_remove(locus, "HLA_"),
      # Simplify to 2-digit resolution if needed
      allele_2digit = str_extract(allele, "^[^:]+:\\d{2}")
    )
  
  # Create allele presence matrix
  allele_matrix <- hla_long %>%
    distinct(sample_id, allele_2digit) %>%
    mutate(present = TRUE) %>%
    pivot_wider(names_from = allele_2digit,
                values_from = present,
                values_fill = FALSE)
  
  # Count alleles per locus
  locus_counts <- hla_long %>%
    group_by(sample_id, locus) %>%
    summarise(n_alleles = n_distinct(allele_2digit), .groups = "drop") %>%
    pivot_wider(names_from = locus,
                names_prefix = "n_",
                values_from = n_alleles,
                values_fill = 0)
  
  list(
    long_format = hla_long,
    allele_matrix = allele_matrix,
    locus_counts = locus_counts
  )
}

#' Test association between specific HLA alleles and network features
test_hla_allele_associations <- function(unified_df, hla_parsed, min_allele_freq = 5) {
  
  # Join network data with HLA allele matrix
  analysis_df <- unified_df %>%
    left_join(hla_parsed$allele_matrix, by = "sample_id")
  
  # Get allele columns that appear frequently enough
  allele_cols <- grep("^[A-Z]+:\\d{2}", colnames(analysis_df), value = TRUE)
  
  allele_counts <- analysis_df %>%
    summarise(across(all_of(allele_cols), ~sum(., na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "allele", values_to = "count") %>%
    filter(count >= min_allele_freq)
  
  frequent_alleles <- allele_counts$allele
  
  log_message(sprintf("Testing %d alleles with frequency >= %d", 
                      length(frequent_alleles), min_allele_freq))
  
  # Network features to test
  network_features <- c("density", "modularity", "mean_degree", 
                        "global_clust_coef", "n_communities")
  
  # Test each allele-feature combination
  results <- expand_grid(
    allele = frequent_alleles,
    feature = network_features
  ) %>%
    mutate(
      test_result = pmap(list(allele, feature), function(a, f) {
        
        # Skip if feature not present
        if(!f %in% colnames(analysis_df)) return(NULL)
        
        # Create formula
        formula_str <- paste0(f, " ~ ", a, " + timepoint + tissue + status_3mo + (1|sample_id)")
        
        tryCatch({
          model <- lmer(as.formula(formula_str), data = analysis_df)
          
          coef_summary <- summary(model)$coefficients
          allele_row <- grep(paste0("^", a, "TRUE"), rownames(coef_summary))
          
          if(length(allele_row) > 0) {
            tibble(
              estimate = coef_summary[allele_row, "Estimate"],
              std_error = coef_summary[allele_row, "Std. Error"],
              t_value = coef_summary[allele_row, "t value"],
              p_value = coef_summary[allele_row, "Pr(>|t|)"]
            )
          } else {
            NULL
          }
        }, error = function(e) NULL)
      })
    ) %>%
    filter(!map_lgl(test_result, is.null)) %>%
    unnest(test_result) %>%
    mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      significant = p_adj < 0.05,
      locus = str_extract(allele, "^[A-Z]+")
    )
  
  results
}

#' Create heatmap of HLA allele effects on network features
plot_hla_allele_heatmap <- function(allele_results, top_n = 30) {
  
  # Select most significant associations
  top_results <- allele_results %>%
    arrange(p_adj) %>%
    head(top_n)
  
  # Create matrix for heatmap
  effect_matrix <- top_results %>%
    select(allele, feature, estimate) %>%
    pivot_wider(names_from = feature, values_from = estimate) %>%
    column_to_rownames("allele") %>%
    as.matrix()
  
  # Significance matrix for marking
  sig_matrix <- top_results %>%
    select(allele, feature, significant) %>%
    pivot_wider(names_from = feature, values_from = significant) %>%
    column_to_rownames("allele") %>%
    as.matrix()
  
  # Color scale
  col_fun <- colorRamp2(
    c(min(effect_matrix, na.rm = TRUE), 0, max(effect_matrix, na.rm = TRUE)),
    c("blue", "white", "red")
  )
  
  # Create heatmap
  ht <- Heatmap(
    effect_matrix,
    name = "Effect\nSize",
    col = col_fun,
    
    # Mark significant associations
    cell_fun = function(j, i, x, y, width, height, fill) {
      if(!is.na(sig_matrix[i, j]) && sig_matrix[i, j]) {
        grid.text("*", x, y, gp = gpar(fontsize = 10))
      }
    },
    
    # Annotations
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 10),
    
    # Clustering
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    
    # Title
    column_title = "HLA Allele Effects on Network Features",
    heatmap_legend_param = list(title = "Effect Size")
  )
  
  ht
}

#' Compare networks between patients with/without specific high-risk alleles
compare_high_risk_alleles <- function(unified_df, hla_parsed, 
                                      high_risk_alleles) {
  
  # Mark patients with high-risk alleles
  analysis_df <- unified_df %>%
    left_join(hla_parsed$allele_matrix, by = "sample_id") %>%
    mutate(
      has_high_risk = rowSums(select(., all_of(high_risk_alleles)), na.rm = TRUE) > 0
    )
  
  # Compare network features
  network_features <- c("density", "modularity", "mean_degree", 
                        "global_clust_coef", "CD8_DRTC_fraction")
  
  comparison_results <- map_dfr(network_features, function(feat) {
    if(!feat %in% colnames(analysis_df)) return(NULL)
    
    # T-test at each timepoint-tissue combination
    analysis_df %>%
      group_by(timepoint, tissue) %>%
      summarise(
        feature = feat,
        mean_high_risk = mean(.data[[feat]][has_high_risk], na.rm = TRUE),
        mean_low_risk = mean(.data[[feat]][!has_high_risk], na.rm = TRUE),
        sd_high_risk = sd(.data[[feat]][has_high_risk], na.rm = TRUE),
        sd_low_risk = sd(.data[[feat]][!has_high_risk], na.rm = TRUE),
        
        # T-test
        t_test = list(t.test(.data[[feat]] ~ has_high_risk)),
        p_value = t_test[[1]]$p.value,
        
        .groups = "drop"
      ) %>%
      select(-t_test)
  })
  
  comparison_results
}

#' HLA-network interaction analysis
#' Tests whether network features interact with HLA to predict outcome
test_hla_network_interactions <- function(unified_df, hla_parsed) {
  
  # Join data
  analysis_df <- unified_df %>%
    left_join(hla_parsed$locus_counts, by = "sample_id") %>%
    filter(!is.na(status_3mo))
  
  network_features <- c("modularity", "CD8_DRTC_fraction")
  hla_features <- c("n_A", "n_B", "n_DR")
  
  # Test interactions
  interaction_results <- expand_grid(
    net_feat = network_features,
    hla_feat = hla_features
  ) %>%
    mutate(
      model_result = pmap(list(net_feat, hla_feat), function(nf, hf) {
        
        if(!nf %in% colnames(analysis_df) || !hf %in% colnames(analysis_df)) {
          return(NULL)
        }
        
        # Model with interaction
        formula_int <- paste0(
          "status_3mo ~ ", nf, " * ", hf, 
          " + timepoint + tissue + (1|sample_id)"
        )
        
        # Model without interaction (for comparison)
        formula_main <- paste0(
          "status_3mo ~ ", nf, " + ", hf, 
          " + timepoint + tissue + (1|sample_id)"
        )
        
        tryCatch({
          # Fit models
          model_int <- lmer(as.formula(formula_int), data = analysis_df)
          model_main <- lmer(as.formula(formula_main), data = analysis_df)
          
          # Likelihood ratio test
          lrt <- anova(model_main, model_int)
          
          tibble(
            interaction_p = lrt$`Pr(>Chisq)`[2],
            aic_interaction = AIC(model_int),
            aic_main = AIC(model_main),
            prefer_interaction = AIC(model_int) < AIC(model_main)
          )
        }, error = function(e) NULL)
      })
    ) %>%
    filter(!map_lgl(model_result, is.null)) %>%
    unnest(model_result) %>%
    mutate(p_adj = p.adjust(interaction_p, method = "BH"))
  
  interaction_results
}

#' Visualize HLA-stratified network trajectories
plot_hla_stratified_trajectories <- function(unified_df, hla_parsed, 
                                             stratify_by = "n_DR") {
  
  plot_df <- unified_df %>%
    left_join(hla_parsed$locus_counts, by = "sample_id") %>%
    filter(!is.na(.data[[stratify_by]]), !is.na(status_3mo))
  
  # Create HLA groups
  if(is.numeric(plot_df[[stratify_by]])) {
    plot_df <- plot_df %>%
      mutate(
        hla_group = cut(.data[[stratify_by]], 
                        breaks = quantile(.data[[stratify_by]], 
                                          probs = c(0, 0.33, 0.67, 1)),
                        labels = c("Low", "Medium", "High"),
                        include.lowest = TRUE)
      )
  } else {
    plot_df <- plot_df %>%
      mutate(hla_group = .data[[stratify_by]])
  }
  
  p <- ggplot(plot_df, 
              aes(x = factor(timepoint), y = modularity, 
                  color = hla_group, group = interaction(sample_id, hla_group))) +
    geom_line(alpha = 0.2) +
    geom_smooth(aes(group = hla_group), method = "loess", se = TRUE, size = 1.5) +
    facet_grid(tissue ~ status_3mo) +
    scale_color_brewer(palette = "Set1") +
    labs(
      title = sprintf("Network Modularity Trajectories by %s", stratify_by),
      x = "Months Post-Transplant",
      y = "Network Modularity",
      color = paste(stratify_by, "Level")
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  
  p
}

#' Identify protective vs. risk HLA alleles based on network features
identify_protective_risk_alleles <- function(allele_results, 
                                             outcome_direction = "reject") {
  
  # For features where higher values associate with better/worse outcomes
  # This is a simplification - you should validate these directions
  feature_directions <- tribble(
    ~feature, ~higher_is_worse,
    "density", FALSE,
    "modularity", FALSE,
    "mean_degree", FALSE,
    "CD8_DRTC_fraction", TRUE,
    "CD4_DRTC_fraction", TRUE
  )
  
  allele_summary <- allele_results %>%
    filter(significant) %>%
    left_join(feature_directions, by = "feature") %>%
    mutate(
      effect_direction = case_when(
        higher_is_worse & estimate > 0 ~ "Risk",
        higher_is_worse & estimate < 0 ~ "Protective",
        !higher_is_worse & estimate > 0 ~ "Protective",
        !higher_is_worse & estimate < 0 ~ "Risk",
        TRUE ~ "Neutral"
      )
    ) %>%
    group_by(allele, locus) %>%
    summarise(
      n_significant = n(),
      n_risk = sum(effect_direction == "Risk"),
      n_protective = sum(effect_direction == "Protective"),
      mean_effect = mean(abs(estimate)),
      min_p_adj = min(p_adj),
      .groups = "drop"
    ) %>%
    mutate(
      classification = case_when(
        n_risk > n_protective ~ "Risk",
        n_protective > n_risk ~ "Protective",
        TRUE ~ "Mixed"
      )
    ) %>%
    arrange(min_p_adj)
  
  allele_summary
}

################################################################################
# EXAMPLE WORKFLOW
################################################################################

run_hla_specific_analysis <- function(cfg, unified_df) {
  
  log_message("=== Running HLA-specific analysis ===")
  
  # Output directory
  hla_dir <- file.path(cfg$paths$summary_dir, "HLA_Analysis")
  dir.create(hla_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Load and parse HLA data
  hla_data <- read_excel(cfg$paths$supplemental_xlsx) %>%
    janitor::clean_names()
  
  hla_parsed <- parse_hla_alleles(hla_data)
  
  # Save parsed HLA data
  saveRDS(hla_parsed, file.path(hla_dir, "hla_parsed.rds"))
  
  # Test allele associations
  log_message("Testing HLA allele associations with network features...")
  allele_results <- test_hla_allele_associations(unified_df, hla_parsed)
  saveRDS(allele_results, file.path(hla_dir, "allele_associations.rds"))
  write_csv(allele_results, file.path(hla_dir, "allele_associations.csv"))
  
  # Create heatmap
  log_message("Creating HLA allele heatmap...")
  pdf(file.path(hla_dir, "hla_allele_heatmap.pdf"), width = 10, height = 12)
  hla_heatmap <- plot_hla_allele_heatmap(allele_results, top_n = 40)
  draw(hla_heatmap)
  dev.off()
  
  # Identify protective/risk alleles
  log_message("Identifying protective and risk alleles...")
  allele_classification <- identify_protective_risk_alleles(allele_results)
  write_csv(allele_classification, 
            file.path(hla_dir, "allele_classification.csv"))
  
  # Test HLA-network interactions
  log_message("Testing HLA-network interactions...")
  interaction_results <- test_hla_network_interactions(unified_df, hla_parsed)
  saveRDS(interaction_results, file.path(hla_dir, "hla_network_interactions.rds"))
  write_csv(interaction_results, 
            file.path(hla_dir, "hla_network_interactions.csv"))
  
  # Compare high-risk alleles (example: use top risk alleles)
  high_risk_alleles <- allele_classification %>%
    filter(classification == "Risk") %>%
    head(5) %>%
    pull(allele)
  
  if(length(high_risk_alleles) > 0) {
    log_message("Comparing high-risk vs. low-risk allele groups...")
    risk_comparison <- compare_high_risk_alleles(unified_df, hla_parsed, 
                                                 high_risk_alleles)
    write_csv(risk_comparison, 
              file.path(hla_dir, "high_risk_allele_comparison.csv"))
  }
  
  # Visualize HLA-stratified trajectories
  log_message("Creating HLA-stratified trajectory plots...")
  
  if("n_DR" %in% colnames(hla_parsed$locus_counts)) {
    p_dr <- plot_hla_stratified_trajectories(unified_df, hla_parsed, "n_DR")
    ggsave(file.path(hla_dir, "trajectories_by_DR_mismatch.pdf"),
           p_dr, width = 12, height = 8)
  }
  
  log_message("HLA-specific analysis complete!")
  
  list(
    allele_results = allele_results,
    allele_classification = allele_classification,
    interaction_results = interaction_results
  )
}

# Usage example:
# hla_results <- run_hla_specific_analysis(cfg, unified_df)