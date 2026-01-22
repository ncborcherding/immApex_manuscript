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
│   ├── main.R                          # Main orchestration script (entry point)
│   ├── core/
│   │   └── utils.R                     # ALL shared utilities (consolidated)
│   ├── pipeline/
│   │   ├── 01_import.R                 # Data import and preprocessing
│   │   ├── 02_networks.R               # Network construction
│   │   ├── 03_quantify.R               # Metric calculation (30+ features)
│   │   ├── 04_unify.R                  # Unified dataframe + tissue overlap
│   │   ├── 05_statistics.R             # Statistical tests + sensitivity
│   │   ├── 06_predictions.R            # ML predictions (EPV-limited)
│   │   └── 07_visualizations.R         # Comprehensive visualizations
│   └── analyses/
│       ├── hla_analysis.R              # HLA-specific (size-adjusted)
│       ├── clinical_monitoring.R       # Clinical monitoring (CV-validated)
│       └── biological_analysis.R       # Biological analyses (size-adjusted)
├── tests/
│   └── testthat/
│       └── test_core_functions.R       # Unit tests
└── output/
    ├── data/                           # Processed data objects
    ├── results/                        # Analysis outputs
    │   ├── StatisticalTests/           # All comparison results
    │   ├── PredictiveModels/           # Elastic net & GLM
    │   ├── HLA_Analysis/               # HLA-specific results
    │   ├── ClinicalMonitoring/         # Clinical monitoring summaries
    │   └── BiologicalAnalyses/         # Biological analysis results
    └── figures/                        # Visualizations (PDFs)
        ├── main/                       # Main manuscript figures
        ├── supplementary/              # Supplementary figures
        └── diagnostics/                # QC/diagnostic plots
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

# Run only extended analyses (HLA, clinical, biological)
results <- run_extended_analyses("config/config.yml")

# Quick analysis workflow
results <- run_quick_analysis("config/config.yml")

# List available steps
list_steps()
```

## Pipeline Steps

| Step | Name | Description |
|------|------|-------------|
| 1 | `import` | Import and preprocess TCR repertoire files |
| 2 | `networks` | Build stratified networks (per patient-timepoint-tissue) |
| 3 | `quantify` | Calculate network metrics (30+ features) |
| 4 | `unify` | Create unified dataframe + tissue overlap analysis |
| 5 | `statistics` | Run statistical comparisons + sensitivity analysis |
| 6 | `predictions` | Train predictive models (elastic net, CV-validated) |
| 7 | `visualizations` | Generate comprehensive visualizations |
| 8 | `hla` | HLA allele-specific analysis (size-adjusted) |
| 9 | `clinical` | Clinical monitoring analyses (EPV-limited) |
| 10 | `biology` | Biological analyses (size-adjusted) |

## Key Features

### Size Normalization (Critical)

TCR repertoires span several orders of magnitude. **All statistical tests include `log(n_nodes)` as a covariate** to prevent confounding by network size.

```r
# All models use this form:
metric ~ predictor + log_n_nodes + covariates + (1|sample_id)
```

Size-adjusted analyses are applied to:
- HLA allele associations
- Biological analyses (V-gene, CDR3 length)
- Clinical outcome comparisons

### ML Safeguards (Implemented)

- **Events Per Variable (EPV)** rule limits features to `min_events / 5`
- **Elastic net regularization** (more appropriate than RF for small n)
- **Cross-validation predictions** used for AUC (not training predictions)
- **Brier score** reported for calibration assessment
- **Calibration plots** generated for all predictive models

### Consolidated Utilities

All shared functions are in a single file (`R/core/utils.R`):
- `log_message()` - Timestamped logging
- `safe_lmer()`, `safe_anova()`, `safe_emmeans()` - Safe model wrappers
- `cohens_d()`, `cliff_delta()` - Effect size calculations
- `add_size_normalized_metrics()` - Size adjustment
- `theme_tcr()` - Consistent ggplot theme
- `OUTCOME_COLORS`, `TISSUE_COLORS` - Standard palettes

## Clinical Monitoring Analyses

Located in `R/analyses/clinical_monitoring.R`:

1. **Trajectory-Based Early Warning**
   - Patient-specific trajectory slopes
   - Concerning patterns detection
   - Regularized predictive model with patient-grouped CV

2. **Pre-Transplant Risk Stratification**
   - EPV-based feature selection
   - Elastic net with repeated 5-fold CV
   - Reports CV-AUC and Brier score
   - Risk categories (Low/Medium/High)

3. **Tissue-Specific Divergence**
   - PBMC-Kidney overlap divergence tracking
   - High kidney-specific burden identification

4. **DRTC Network Dynamics**
   - CD8/CD4 DRTC expansion tracking
   - DRTC dynamics risk score

5. **Personalized Monitoring**
   - Patient-specific reference ranges
   - Deviation alerting (>2 SD)

## Biological Analyses

Located in `R/analyses/biological_analysis.R`:

1. **HLA-TCR Convergence** - Position-specific CDR3 motif analysis
2. **V-Gene Restriction** - Usage patterns, outcome associations
3. **CDR3 Length Distribution** - Length statistics, DRTC comparison
4. **DRTC Clustering** - Community enrichment, V-gene homogeneity
5. **Public TCRs** - Shared TCRs across patients
6. **Network vs Diversity** - Incremental predictive value

## Statistical Testing

| Comparison Type | Test | Multiple Testing |
|----------------|------|------------------|
| Group differences (3 groups) | Kruskal-Wallis | N/A |
| Pairwise comparisons | Wilcoxon rank-sum | Benjamini-Hochberg |
| Temporal dynamics | Mixed-effects (lme4) | LRT for interactions |
| Correlations | Spearman's rho | BH-adjusted |
| Tissue effects | Paired Wilcoxon / LME | N/A |

Effect sizes: Cohen's d, Cliff's delta, R²

## Configuration

`config/config.yml`:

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
  size_column: "n_nodes"
  log_transform: TRUE
  always_include_covariate: TRUE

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
- DRTC homophily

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

# Visualization
library(ggplot2)
library(ComplexHeatmap)
library(ggpubr)
library(patchwork)

# Network analysis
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

### Predictive Models
- `feature_importance.csv` - Variable importance
- `roc_curve.pdf` - ROC visualization
- Calibration plots for all models

## References

Based on data from:
- Sanders et al. (2024) Frontiers in Immunology. "Serial surveillance of kidney transplant recipients by T-cell receptor sequencing"
  https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1516772/full

## Authors

Analysis pipeline developed for TCR network-based transplant monitoring research.
