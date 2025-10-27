# 1. Source all scripts
setwd("~/Documents/GitHub/immApex_manuscript")

source("R/00_preprocessing.R")
source("R/01_optimized_pipeline.R")
source("R/02_hla_specific_analysis.R")
source("R/03_master_execution.R")

cfg <- yaml::read_yaml("config/config.yml")

# 2. Run complete analysis
results <- run_complete_analysis("config.yml")

# Or run specific steps:
results <- run_complete_analysis(
  "config.yml",
  steps_to_run = c("import", "networks", "quantify", "statistics")
)

results <- run_complete_analysis(
  "config.yml",
  steps_to_run = c("import")
)