# TCR Network Analysis Pipeline for Solid Organ Transplant Monitoring

## Overview

This pipeline performs comprehensive analysis of T cell receptor (TCR) repertoire networks from kidney transplant patients. The hypothesis being tested is that network-based quantification of TCRb immune repertoires can be used to:

1. **Monitor clinical outcomes** (rejection vs stable graft function)
2. **Detect convergent selection pressure** driven by mismatched donor HLA molecules

### Key Analyses

* Temporal evolution of networks across timepoints (0, 3, 6, 12 months post-transplant)
* Tissue-specific differences (PBMC vs Kidney biopsy)
* Clinical outcome associations (Reject vs Borderline vs Stable at 3 months)
* HLA mismatch effects (both categorical and allele-specific)
* Donor-reactive T cell (DRTC) integration - CD4 and CD8 DRTCs mapped to networks
* **Predictive modeling** with proper cross-validation safeguards
* **Model benchmarking** comparing Random Forest, XGBoost, and Elastic Net

## File Structure

```
project/
├── config/
│   └── config.yml                      # Main configuration file
├── data/
│   └── Sanders_IA_2024/
│       ├── tsvs/                       # Raw TCR repertoire files (.tsv.gz)
│       ├── Sanders_IA_2024_sample_overview.tsv
│       └── HLA_TCR_Meta.xlsx           # Serological HLA typing data
├── R/
│   ├── main.R                          # Main orchestration script (entry point)
│   ├── core/
│   │   └── utils.R                     # ALL shared utilities (consolidated)
│   └── pipeline/
│       ├── 01_import.R                 # Data import and preprocessing
│       ├── 02_networks.R               # Network construction
│       ├── 03_quantify.R               # Metric calculation (30+ features)
│       ├── 04_unify.R                  # Unified dataframe + tissue overlap
│       ├── 05_statistics.R             # Statistical tests + sensitivity
│       ├── 06_predictions.R            # ML predictions + benchmarking
│       ├── 07_hla_analysis.R           # HLA mismatch analysis (advanced)
│       └── 08_visualizations.R         # Comprehensive visualizations
└── output/
    ├── Objects/                        # Processed data objects
    │   ├── Processed/                  # Metadata and repertoire index
    │   ├── Networks/                   # Network .rds files
    │   ├── Metrics/                    # Per-network metrics
    │   └── DRTC/                       # DRTC-related data
    ├── Summaries/                      # Analysis outputs
    └── Visuals/                        # Visualizations (PDFs/PNGs)
```

## Quick Start

```r
# Set working directory to project root
setwd("~/path/to/project")

# Source the main orchestration script
source("R/main.R")

# Run the complete pipeline
results <- run_pipeline("config/config.yml")

# Run specific steps
results <- run_pipeline("config/config.yml",
                        steps = c("import", "statistics", "visualizations"))

# Quick analysis workflow (import -> unify -> stats -> viz)
results <- run_quick_analysis("config/config.yml")

# List available steps
list_steps()
```

## Pipeline Steps

| Step | Name | Description |
|------|------|-------------|
| 1 | `import` | Import and preprocess TCR repertoire files, load HLA data |
| 2 | `networks` | Build stratified networks (per patient-timepoint-tissue) |
| 3 | `quantify` | Calculate network metrics (30+ features including DRTC) |
| 4 | `unify` | Create unified analysis dataframe + tissue overlap |
| 5 | `statistics` | Run statistical comparisons + sensitivity analysis |
| 6 | `predictions` | Predictive modeling with proper CV + model benchmarking |
| 7 | `hla` | HLA mismatch analysis (zygosity, locus-specific, advanced) |
| 8 | `visualizations` | Generate comprehensive visualizations |

## Key Features

### Size Normalization (Critical)

TCR repertoires span several orders of magnitude. **All statistical tests include `log(n_nodes)` as a covariate** to prevent confounding by network size.

```r
# All models use this form:
metric ~ predictor + log_n_nodes + covariates + (1|sample_id)
```

The pipeline includes:
- **Residualization**: Removes linear size effects from metrics
- **Null model Z-scores**: Compares metrics to random graphs with same N and E
- **Diagnostic plots**: Verifies normalization is effective

### ML Safeguards (Implemented)

- **Events Per Variable (EPV)** rule limits features
- **Feature selection INSIDE CV loop** to prevent leakage
- **Elastic net regularization** (appropriate for small n)
- **Leave-one-patient-out CV** for unbiased AUC estimation
- **Brier score** for calibration assessment
- **Model benchmarking** via tidymodels (RF, XGBoost, Elastic Net comparison)
- **Bayesian hyperparameter optimization**

### Consolidated Utilities

All shared functions are in `R/core/utils.R`:

**Logging**
- `log_message()`, `log_warning()`, `log_error()` - Timestamped logging
- `log_progress()` - Progress reporting

**Safe Model Wrappers**
- `safe_lmer()`, `safe_anova()`, `safe_emmeans()` - Error-handled model fitting
- `safe_kruskal()`, `safe_wilcox()` - Non-parametric tests

**Effect Sizes**
- `cohens_d()`, `cliff_delta()` - Effect size calculations
- `interpret_cohens_d()` - Effect size interpretation

**Size Normalization**
- `add_size_normalized_metrics()` - Residualize metrics for size
- `diagnose_size_correlations()` - Check size confounding
- `calculate_comprehensive_null_zscores()` - Null model Z-scores
- `generate_residualization_diagnostics()` - Diagnostic plots

**Visualization**
- `theme_tcr()` - Consistent ggplot theme
- `OUTCOME_COLORS`, `TISSUE_COLORS`, `HLA_MM_COLORS` - Colorblind-safe palettes
- `add_bh_corrected_comparisons()` - Proper BH-adjusted significance annotations
- `plot_violin_with_points()`, `plot_trajectories()`, `plot_roc_curve()` - Plot helpers

## Predictive Modeling

Located in `R/pipeline/06_predictions.R`:

1. **Elastic Net with LOOCV**
   - Binary outcome: Stable vs Non-Stable (Borderline + Reject)
   - Feature selection inside each CV fold (no leakage)
   - EPV-constrained feature count

2. **Robustness Analysis**
   - Induction therapy-controlled models
   - Sensitivity to confounders

3. **Model Benchmarking** (tidymodels)
   - Random Forest (ranger)
   - XGBoost (xgboost)
   - Elastic Net (glmnet)
   - Bayesian hyperparameter tuning
   - CV-AUC comparison across models

## HLA Analysis

Located in `R/pipeline/07_hla_analysis.R`:

1. **Basic HLA Analysis**
   - Categorical mismatch effects (0, 1-2, 3-4, 5-6)
   - Locus-specific effects (A, B, DR)
   - Zygosity effects on TCR diversity

2. **Advanced HLA Analysis**
   - Allele-specific associations
   - Longitudinal mixed-effects models
   - HLA feature contribution to prediction
   - Size-adjusted throughout

## Statistical Testing

| Comparison Type | Test | Multiple Testing |
|----------------|------|------------------|
| Group differences (3 groups) | Kruskal-Wallis | N/A |
| Pairwise comparisons | Wilcoxon rank-sum | Benjamini-Hochberg |
| Temporal dynamics | Mixed-effects (lme4) | LRT for interactions |
| Correlations | Spearman's rho | BH-adjusted |
| Tissue effects | Paired Wilcoxon / LME | N/A |

Effect sizes: Cohen's d, Cliff's delta, R-squared

## Configuration

`config/config.yml` controls all pipeline parameters:

```yaml
paths:
  data_dir: "data/Sanders_IA_2024/tsvs"
  supplemental_xlsx: "data/Sanders_IA_2024/HLA_TCR_Meta.xlsx"

filters:
  time_keep: [0, 3, 6, 12]
  min_clones: 100

network:
  distance_threshold: 0.3  # Normalized edit distance threshold
  filter_v_gene: TRUE

size_normalization:
  enabled: TRUE
  log_transform: TRUE
  always_include_covariate: TRUE

null_model:
  enabled: TRUE
  n_simulations: 100
  null_model_type: "erdos_renyi"

benchmarking:
  enabled: TRUE
  models: [random_forest, xgboost, elastic_net]
  tuning_method: "bayes"

factors:
  status_levels: ["Stable", "Borderline", "Reject"]
  hla_mismatch_levels: ["0", "1-2", "3-4", "5-6"]
```

## Network Metrics

### Basic
- Node count, edge count, density
- Modularity (Louvain)
- Global clustering coefficient
- Giant component fraction

### Advanced
- Betweenness centralization
- K-core decomposition
- Average path length, diameter
- Degree distribution entropy
- Global efficiency

### DRTC-Specific
- CD8/CD4 DRTC fraction
- DRTC connectivity (mean degree)
- DRTC community enrichment
- DRTC homophily (assortativity)

### Null Model Z-Scores
- Z_modularity, Z_transitivity, Z_path_length
- Compared to Erdos-Renyi random graphs with same N and E

## Dependencies

```r
# Core
library(tidyverse)
library(igraph)
library(lme4)
library(yaml)
library(readxl)

# Machine learning
library(caret)
library(glmnet)
library(pROC)

# Benchmarking (tidymodels)
library(tidymodels)
library(ranger)
library(xgboost)
library(finetune)  # Bayesian optimization

# Visualization
library(ggplot2)
library(ggpubr)
library(ggsignif)
library(corrplot)

# Network analysis
library(immApex)  # TCR network building

# Parallel processing
library(future)
library(future.apply)
```

## Output Files

### Processed Data (output/Objects/)
- `Processed/metadata_objects.rds` - Sample metadata
- `Processed/repertoire_index.rds` - Repertoire file index
- `Networks/*.rds` - Individual network objects
- `Metrics/*.rds` - Per-network metric files

### Analysis Results (output/Summaries/)
- `unified_graph_metrics.csv` - All network metrics with metadata
- `complete_analysis_results.rds` - Full results object
- `PredictiveModels/` - Model objects, ROC curves, feature importance
- `StatisticalTests/` - All comparison results

### Visualizations (output/Visuals/)
- Main manuscript figures
- Supplementary figures
- Diagnostic/QC plots
- Model benchmarking comparisons

## References

Based on data from:
- Sanders et al. (2024) Frontiers in Immunology. "Serial surveillance of kidney transplant recipients by T-cell receptor sequencing"
  https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1516772/full

Citation:
- Borcherding, Nicholas, et al. "Pre-transplant TCR Network Topology Predicts Kidney Allograft Rejection Independent of HLA Mismatch." bioRxiv (2026): 2026-05.
  https://www.biorxiv.org/content/10.64898/2026.05.04.722749v1.abstract

