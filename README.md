# TCR Network Analysis Pipeline

## Overview
This pipeline performs comprehensive analysis of T cell receptor (TCR) repertoire 
networks from transplant patients, with focus on:

* Temporal evolution of networks across timepoints (0, 3, 6, 12 months)
* Tissue-specific differences (PBMC vs Kidney)
* Clinical outcome associations (Reject vs Borderline vs Stable)
* HLA mismatch effects (both categorical and specific alleles)
* Donor-reactive T cell (DRTC) integration - CD4 and CD8 DRTCs mapped to networks

## File Structure

```
project/
├── config.yml                          # Main configuration file
├── data/
│   └── Sanders_IA_2024/
│       ├── tsvs/                      # Raw TCR repertoire files (.tsv.gz)
│       ├── Sanders_IA_2024_sample_overview.tsv
│       └── HLA_TCR_Meta.xlsx
├── scripts/
│   ├── 00_preprocessing.R             # Data import and cleaning
│   ├── 01_optimized_pipeline.R        # Core network analysis
│   ├── 02_hla_specific_analysis.R     # HLA allele-specific tests
│   └── 03_master_execution.R          # Main execution script
└── output/
    ├── Objects/
    │   ├── Networks/Stratified/       # Patient-timepoint-tissue networks
    │   ├── Metrics/Stratified/        # Network metrics
    │   ├── DRTC/Clones/              # DRTC clone lists
    │   └── Processed/                 # Cleaned repertoires
    ├── Summaries/
    │   ├── unified_graph_metrics.csv  # Main analysis dataframe
    │   ├── StatisticalTests/          # All comparison results
    │   ├── PredictiveModels/          # Random Forest & GLM
    │   └── HLA_Analysis/              # HLA-specific results
    └── Visuals/                       # All plots (PDFs)
    ```