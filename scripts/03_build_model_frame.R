#!/usr/bin/env Rscript
# Assemble the Sigdel D0 modelling frame: depth + Family D + Family T(raw) + Family V.
# Writes the working-set and holdout frames separately so the holdout cannot be
# loaded by accident.

suppressPackageStartupMessages({ library(dplyr); library(readr) })

u   <- readRDS("output/Sigdel2022/Summaries/unified_graph_metrics.rds")
dD  <- readRDS("output/Sigdel2022/Summaries/family_D_diversity.rds")
man <- read.csv("output/Sigdel2022/Summaries/holdout_manifest.csv", comment.char = "#")

cand   <- readLines("output/Sigdel2022/Summaries/ExternalValidation/external_candidate_features.txt")
topo   <- sub("_resid$", "", cand)
dfeat  <- c("hill_q0","hill_q1","hill_q2","hill_qinf","simpson_clonality",
            "shannon_clonality","gini","d50","top10_cum_freq","cdr3_len_mean","cdr3_len_sd")

vfp <- "output/Sigdel2022/Summaries/family_V_viral.csv"
vfeat <- c("EBV_viral_fraction","CMV_viral_fraction","EBV_viral_connectivity",
           "CMV_viral_connectivity","mix_viral_viral")
if (file.exists(vfp)) {
  dV <- read_csv(vfp, show_col_types = FALSE) %>% select(sample_id, all_of(vfeat))
} else {
  warning("Family V not found; proceeding without it")
  dV <- tibble(sample_id = u$sample_id)
  vfeat <- character(0)
}

frame <- u %>%
  select(sample_id, outcome, n_nodes, n_edges, log_n_nodes, log_n_edges, all_of(topo)) %>%
  inner_join(dD %>% select(sample_id, all_of(dfeat)), by = "sample_id") %>%
  left_join(dV, by = "sample_id") %>%
  inner_join(man %>% select(sample_id, split), by = "sample_id") %>%
  mutate(y = as.integer(outcome == "NonStable"))

stopifnot(nrow(frame) == 189L)

wk <- frame %>% filter(split == "working")
ho <- frame %>% filter(split == "holdout")

stopifnot(nrow(wk) == 151L, sum(wk$y) == 73L,
          nrow(ho) ==  38L, sum(ho$y) == 18L)

meta <- list(topo = topo, dfeat = dfeat, vfeat = vfeat,
             depth = c("log_n_nodes","log_n_edges"))

saveRDS(list(working = wk, meta = meta), "output/Sigdel2022/Summaries/model_frame_working.rds")
saveRDS(list(holdout = ho, meta = meta), "output/Sigdel2022/Summaries/model_frame_HOLDOUT.rds")

cat(sprintf("working: %d rows, %d events\n", nrow(wk), sum(wk$y)))
cat(sprintf("holdout: %d rows, %d events  [SEALED]\n", nrow(ho), sum(ho$y)))
cat(sprintf("families: depth %d | D %d | T %d (raw) | V %d\n",
            length(meta$depth), length(dfeat), length(topo), length(vfeat)))
nas <- sapply(c(dfeat, vfeat, topo), function(f) mean(!is.finite(wk[[f]])))
if (any(nas > 0)) { cat("\nnon-finite fractions (>0):\n"); print(round(nas[nas > 0], 3)) } else cat("no non-finite values in working frame\n")
