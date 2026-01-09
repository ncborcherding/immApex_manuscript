# TCR Network Analysis Pipeline for Solid Organ Transplant Monitoring

## Overview

This pipeline performs comprehensive analysis of T cell receptor (TCR) repertoire
networks from kidney transplant patients. The hypothesis being tested is that
network-based quantification of TCRb immune repertoires can be used to:

1. **Monitor clinical outcomes** (rejection vs stable graft function)
2. **Detect convergent selection pressure** driven by mismatched donor HLA molecules

### Key Analyses

* Temporal evolution of networks across timepoints (0, 3, 6, 12 months post-transplant)
* Tissue-specific differences (PBMC vs Kidney biopsy)
* Clinical outcome associations (Reject vs Borderline vs Stable at 3 months)
* HLA mismatch effects (both categorical and allele-specific)
* Donor-reactive T cell (DRTC) integration - CD4 and CD8 DRTCs mapped to networks
* **Clinical monitoring analyses** (trajectory-based early warning, pre-transplant risk)
* **Biological analyses** (HLA-TCR convergence, V-gene restriction, public TCRs)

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
│   ├── 00_streamlined_import.R         # Data import and cleaning
│   ├── 01_optimized_pipeline.R         # Core network analysis
│   ├── 02_hla_specific_analysis.R      # HLA allele-specific tests
│   ├── 03_master_execution.R           # Main execution script
│   ├── 04_clinical_monitoring.R        # Clinical monitoring analyses
│   ├── 05_biological_analyses.R        # Biological analyses
│   ├── 06_network_visualization.R      # Publication network figures
│   ├── 07_size_diagnostic_figures.R    # Size normalization diagnostics
│   └── utils/
│       ├── network_helpers.R           # Network computation utilities
│       ├── parallel_utils.R            # Parallel processing utilities
│       ├── plot_helpers.R              # Visualization utilities
│       ├── size_normalization.R        # Repertoire size adjustment
│       └── statistical_helpers.R       # Statistical analysis utilities
├── scripts/
│   └── run_pipeline.R                  # User-facing execution script
├── tests/
│   └── testthat/
│       └── test_core_functions.R       # Unit tests
└── output/
    ├── Objects/
    │   ├── Networks/Stratified/        # Patient-timepoint-tissue networks
    │   ├── Metrics/Stratified/         # Network metrics
    │   ├── DRTC/Clones/                # DRTC clone lists
    │   └── Processed/                  # Cleaned repertoires
    ├── Summaries/
    │   ├── unified_graph_metrics.csv   # Main analysis dataframe
    │   ├── StatisticalTests/           # All comparison results
    │   ├── PredictiveModels/           # Random Forest & GLM
    │   ├── HLA_Analysis/               # HLA-specific results
    │   ├── ClinicalMonitoring/         # Clinical monitoring results
    │   └── BiologicalAnalyses/         # Biological analysis results
    └── Visuals/                        # All plots (PDFs)
```

## Quick Start

```r
# Set working directory to project root
setwd("~/path/to/project")

# Source and run the complete analysis
source("R/03_master_execution.R")
results <- run_complete_analysis("config/config.yml")

# Or run specific steps
results <- run_selected_steps(
  "config/config.yml",
  steps = c("statistics", "visualize", "clinical", "biology")
)

# Run only the new clinical and biological analyses
results <- run_extended_analyses("config/config.yml")
```

## Analysis Steps

The pipeline runs the following steps:

| Step | Name | Description |
|------|------|-------------|
| 1 | `import` | Import and preprocess TCR repertoire files |
| 2 | `networks` | Build stratified networks (per patient-timepoint-tissue) |
| 3 | `quantify` | Calculate network metrics (30+ features) |
| 4 | `unify` | Create unified analysis dataframe |
| 4b | `overlap` | Analyze PBMC-Kidney clone overlap |
| 5 | `statistics` | Run statistical comparisons |
| 5b | `sensitivity` | Bootstrap stability testing |
| 6 | `visualize` | Generate comprehensive visualizations |
| 7 | `predict` | Train predictive models (Random Forest, LOOCV) |
| 8 | `hla` | HLA allele-specific analysis |
| 9 | `clinical` | Clinical monitoring analyses |
| 10 | `biology` | Biological analyses |
| 11 | `report` | Generate summary report |

## Clinical Monitoring Analyses (New)

Located in `R/04_clinical_monitoring.R`:

### 1. Trajectory-Based Early Warning System
- Calculates patient-specific trajectory slopes for network metrics
- Identifies patients with concerning patterns (declining modularity, expanding DRTCs)
- Builds predictive model for early rejection detection

### 2. Pre-Transplant Risk Stratification
- Uses pre-transplant (timepoint 0) network features
- Builds Random Forest classifier with LOOCV
- Assigns risk categories (Low/Medium/High)

### 3. Tissue-Specific Divergence Analysis
- Tracks PBMC-Kidney overlap divergence from baseline
- Identifies patients with high kidney-specific burden
- Tests association with rejection

### 4. DRTC Network Dynamics Scoring
- Tracks CD8/CD4 DRTC expansion over time
- Calculates DRTC dynamics risk score
- Tests association with clinical outcomes

### 5. Personalized Monitoring Thresholds
- Calculates patient-specific reference ranges
- Flags deviations >2 SD from personal baseline
- Creates personalized alert system

## Biological Analyses (New)

Located in `R/05_biological_analyses.R`:

### 1. HLA-TCR Convergence Analysis
- Tests if specific HLA alleles drive convergent CDR3 motif selection
- Position-specific amino acid frequency analysis
- Chi-square tests for enrichment

### 2. V-Gene Restriction Analysis
- V-gene usage patterns and diversity metrics
- V-gene associations with clinical outcomes
- DRTC-specific V-gene enrichment

### 3. CDR3 Length Distribution
- Length statistics by outcome group
- DRTC vs non-DRTC length comparison
- Association with rejection

### 4. DRTC Clustering Analysis
- DRTC distribution across network communities
- Hypergeometric test for community enrichment
- V-gene homogeneity within DRTC clusters

### 5. Public TCR Identification
- TCRs shared across 3+ patients
- HLA association of public TCRs
- Public DRTC characterization

### 6. Network vs Diversity Comparison
- Correlation between network metrics and traditional diversity measures
- Incremental predictive value of network features

## Configuration

The `config/config.yml` file controls all analysis parameters:

```yaml
paths:
  data_dir: "data/Sanders_IA_2024/tsvs"
  supplemental_xlsx: "data/Sanders_IA_2024/HLA_TCR_Meta.xlsx"

filters:
  time_keep: [0, 3, 6, 12]
  min_clones: 100

network:
  similarity_threshold: 0.3      # Edit distance threshold
  filter_v_gene: TRUE            # Only connect same V-gene clones

factors:
  status_levels: ["Stable", "Borderline", "Reject"]
  hla_mismatch_levels: ["0", "1-2", "3-4", "5-6"]
```

## Repertoire Size Normalization

**Critical consideration**: TCR repertoires in this dataset span several orders of magnitude (hundreds to hundreds of thousands of clones). Many network metrics correlate with network size, which can confound comparisons.

### How Size is Handled

1. **All statistical models include `log(n_nodes)` as a covariate**
   ```r
   metric ~ timepoint * status_3mo + tissue + log_n_nodes + (1|sample_id)
   ```

2. **Size diagnostic tools** in `R/utils/size_normalization.R`:
   ```r
   # Check which metrics are affected by size
   diagnose_size_correlations(unified_df)

   # Add residualized (size-adjusted) metrics
   df_norm <- add_size_normalized_metrics(unified_df)

   # Test if findings survive size adjustment
   run_comprehensive_size_analysis(unified_df, "status_3mo")
   ```

3. **Diagnostic figures** in `R/07_size_diagnostic_figures.R`:
   ```r
   # Generate all size diagnostic figures
   generate_size_diagnostic_figures(
     unified_df,
     output_dir = "output/Visuals/SizeDiagnostics"
   )
   ```

### Key Outputs

- `Fig_size_diagnostic_summary.pdf` - Overview of size relationships
- `Fig_raw_vs_adjusted_comparison.pdf` - Before/after size adjustment
- `Fig_size_diagnostic_{metric}.pdf` - Per-metric detailed analysis
- `size_correlation_diagnostics.csv` - R² values for each metric
- `size_adjusted_associations.csv` - P-values before/after adjustment

## Network Metrics Computed

### Basic Metrics
- Node count, edge count, density
- Modularity (Louvain community detection)
- Global clustering coefficient
- Giant component fraction

### Advanced Metrics
- Betweenness centralization
- K-core decomposition
- Average path length, diameter
- Degree distribution entropy
- Global efficiency

### DRTC-Specific Metrics
- CD8/CD4 DRTC fraction in network
- DRTC connectivity (mean degree)
- DRTC community enrichment
- DRTC homophily

## Dependencies

```r
# Core packages
library(tidyverse)
library(igraph)
library(lme4)
library(yaml)
library(readxl)

# Machine learning
library(caret)
library(randomForest)
library(pROC)

# Visualization
library(ggplot2)
library(ComplexHeatmap)
library(ggpubr)

# Network analysis (custom)
library(immApex)  # TCR network building

# Parallel processing
library(future)
library(future.apply)
```

## Output Files

### Main Results
- `unified_graph_metrics.csv` - All network metrics with metadata
- `complete_analysis_results.rds` - Full results object

### Clinical Monitoring
- `trajectory_features.csv` - Patient trajectory features
- `pretx_risk_scores.csv` - Pre-transplant risk stratification
- `clinical_monitoring_report.txt` - Summary report

### Biological Analyses
- `public_tcrs.csv` - Shared TCRs across patients
- `vgene_diversity.csv` - V-gene usage patterns
- `drtc_clustering_summary.csv` - DRTC cluster analysis
- `biological_analysis_report.txt` - Summary report

### Predictive Models
- `feature_importance.csv` - Variable importance rankings
- `roc_curve.pdf` - ROC curve visualization
- `confusion_matrix.txt` - Model performance

## References

Based on data from:
- Sanders et al. (2024) Frontiers in Immunology. "Serial surveillance of kidney transplant recipients by T-cell receptor sequencing"
  https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1516772/full

## Authors

Analysis pipeline developed for TCR network-based transplant monitoring research.
