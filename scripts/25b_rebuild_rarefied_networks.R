#!/usr/bin/env Rscript
# =============================================================================
# 25b_rebuild_rarefied_networks.R -- Phase 1, step 0
#
# Rebuild the 205 baseline networks from repertoires rarefied to a common
# template depth, for arm P_rare.  This is NOT depth residualisation: it removes
# the size gradient at the point where the graph is CONSTRUCTED, which is the
# construction that made family K3 pass the cohort gate at 0.4973 and E_wmean at
# 0.5008, where in-fold residualisation only got harmonised topology to 0.687
# and a CONDITIONAL verdict.
#
# Measured case for the arm, on 20 patients: rarefying to 20,000 templates
# collapses node count from median 55,904 (range 9,078-202,005, CV 0.775) to
# median 15,693 (range 9,132-19,731, CV 0.225) -- a 3.4x reduction in the size
# gradient the gate reads as cohort.
#
# Two consequences, pre-stated in the plan and carried by G13:
#   * n drops from 205 to about 175.  Any sample whose repertoire totals fewer
#     than DEPTH templates cannot be rarefied to DEPTH and is dropped.
#   * THAT SUBSET IS OUTCOME-SELECTED.  The same 20,000 floor cost the ESM gate
#     30 of 205 rows and dropped AR at 27.4% against STA at 11.5%, Fisher
#     p = 0.0219.  Harmless for a gate that reads no outcome; inherited by any
#     downstream increment, which must state it in the same sentence as its
#     estimate.
#
# WRITES TO A SEPARATE DIRECTORY.  NetworksRare/, never over the canonical
# networks, because every gated verdict in the registry was computed on those.
#
# Rarefaction uses immNephila::rarefy_counts(), a multivariate hypergeometric
# by sequential rhyper over the remaining pool.  The repo's seven duplicated
# rarefy_vec() copies build a length-`total` index pool, which is an 80M-element
# integer vector per call per core at this project's deepest samples.  The
# existing copies are left alone: replacing them would change seeded draws in
# artifacts that are already gated.  rarefy_counts() is used in new code only.
#
# Graph construction is the project's canonical recipe, read from config, so the
# only difference between a P network and a P_rare network is the count vector:
#   immApex::buildNetwork(threshold = 0.3, normalize = "length",
#                         filter.v = TRUE, ids = amino_acid)
#
# Usage: Rscript scripts/25b_rebuild_rarefied_networks.R [depth]
#        NTEST=k  builds only the k smallest units per cohort
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(parallel)
  library(immApex); library(immNephila)
})
source("R/core/utils.R")

a     <- commandArgs(trailingOnly = TRUE)
DEPTH <- if (length(a) >= 1) as.integer(a[1]) else 20000L
SEED  <- 42L
cfg   <- yaml::read_yaml("config/config.yml")
THR   <- cfg$network$distance_threshold          # 0.3
NORM  <- cfg$network$distance_normalization      # "length"
FILTV <- isTRUE(cfg$network$filter_v_gene)       # TRUE
MINN  <- cfg$network$min_network_nodes           # 10
stopifnot(!is.null(THR), !is.null(NORM))

SAN_OUT <- "output/Objects/NetworksRare"
SIG_OUT <- "output/Sigdel2022/Objects/NetworksRare"
dir.create(SAN_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SIG_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create("output/Summaries/Gates", recursive = TRUE, showWarnings = FALSE)

message(sprintf("depth %s | threshold %.2f | normalize %s | filter.v %s | seed %d",
                format(DEPTH, big.mark = ","), THR, NORM, FILTV, SEED))

# ------------------------------------------------------------------ units ----
# Sanders baseline files come from the metadata table, never from a filename
# pattern: filenames alone conflate 01R with R01, which are different patients.
sm  <- read_csv("output/Objects/sanders_sample_metadata_current.csv",
                show_col_types = FALSE)
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
sa  <- sm %>% filter(tissue == "PBMC", !is.na(timepoint), timepoint == 0,
                     sample_id %in% san$sample_id)
stopifnot("Sanders baseline must be 54 single-file units" =
            nrow(sa) == 54L && length(unique(sa$sample_id)) == 54L)

fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working
stopifnot(nrow(sig) == 151L)

units <- bind_rows(
  tibble(sample_id = sa$sample_id, cohort = "Sanders",
         src = file.path("output/Objects/Processed", sub("\\.gz$", ".rds", sa$file_name)),
         out = file.path(SAN_OUT, paste0(sa$sample_id, "_tp00_PBMC_Network.rds"))),
  tibble(sample_id = sig$sample_id, cohort = "Sigdel",
         src = file.path("output/Sigdel2022/Objects/Processed",
                         paste0(sig$sample_id, "_D0_TCRB.rds")),
         out = file.path(SIG_OUT, paste0(sig$sample_id, "_D0_Network.rds")))
)
miss <- units$src[!file.exists(units$src)]
if (length(miss)) stop("missing source repertoires:\n", paste(miss, collapse = "\n"))
message(sprintf("units: %d (Sanders %d, Sigdel %d)", nrow(units),
                sum(units$cohort == "Sanders"), sum(units$cohort == "Sigdel")))

NTEST <- suppressWarnings(as.integer(Sys.getenv("NTEST", "")))
if (!is.na(NTEST) && NTEST > 0L) {
  units <- units %>% group_by(cohort) %>% slice_head(n = NTEST) %>% ungroup()
  message(sprintf("SMOKE TEST: %d units, writing to the real directories", nrow(units)))
}

# ----------------------------------------------------------------- builder ---
one <- function(i) {
  t0  <- proc.time()[3]
  sid <- units$sample_id[i]
  d   <- readRDS(units$src[i]) %>% as_tibble()
  if (!all(c("amino_acid", "v", "count") %in% names(d)))
    return(tibble(sample_id = sid, status = "bad_columns"))
  # The clonotype is (amino_acid, v): that is what the canonical graph takes
  # distinct() over, so that is the level rarefaction has to act on. Counts are
  # summed within the key rather than kept-first, which is a no-op for these
  # single-file baseline units and correct if a unit ever gains a second file.
  d <- d %>%
    filter(!is.na(amino_acid), !is.na(v), !is.na(count), count > 0) %>%
    group_by(amino_acid, v) %>% summarise(count = sum(count), .groups = "drop") %>%
    arrange(desc(count), amino_acid, v)        # fixed order => reproducible draw
  tot <- sum(d$count)
  if (tot < DEPTH)
    return(tibble(sample_id = sid, status = "below_depth", templates = tot,
                  n_clono_native = nrow(d)))

  # seeded per sample, so one sample's draw does not depend on the others or on
  # the order mclapply happens to schedule them in
  cnt  <- immNephila::rarefy_counts(d$count, DEPTH,
                                    seed = SEED + sum(utf8ToInt(sid)))
  keep <- which(cnt > 0)
  rep_r <- d[keep, ] %>% mutate(count = cnt[keep])
  if (nrow(rep_r) < MINN)
    return(tibble(sample_id = sid, status = "below_min_nodes", templates = tot,
                  n_clono_native = nrow(d), n_clono_rare = nrow(rep_r)))

  e <- tryCatch(
    immApex::buildNetwork(input.data = as.data.frame(rep_r),
                          seq_col = "amino_acid", v_col = "v",
                          filter.v = FILTV, normalize = NORM,
                          ids = rep_r$amino_acid, threshold = THR),
    error = function(err) NULL)
  if (is.null(e) || nrow(e) == 0L)
    return(tibble(sample_id = sid, status = "no_edges", templates = tot,
                  n_clono_native = nrow(d), n_clono_rare = nrow(rep_r)))

  saveRDS(list(edges = e,
               node_meta = rep_r %>% distinct(amino_acid, v),
               metadata = tibble(sample_id = sid, cohort = units$cohort[i],
                                 rarefied_to = DEPTH, templates_native = tot,
                                 seed = SEED + sum(utf8ToInt(sid))),
               rarefaction = list(depth = DEPTH, method = "immNephila::rarefy_counts",
                                  n_clono_native = nrow(d), n_clono_rare = nrow(rep_r)),
               build = list(threshold = THR, normalize = NORM, filter_v = FILTV,
                            immApex = as.character(utils::packageVersion("immApex")))),
          units$out[i])

  tibble(sample_id = sid, status = "ok", templates = tot,
         n_clono_native = nrow(d), n_clono_rare = nrow(rep_r),
         n_nodes = length(unique(c(e$from, e$to))), n_edges = nrow(e),
         secs = unname(round(proc.time()[3] - t0, 2)))
}

NC <- max(1L, min(12L, parallel::detectCores() - 2L))
message(sprintf("building on %d cores ...", NC))
t0  <- proc.time()[3]
res <- bind_rows(mclapply(seq_len(nrow(units)),
                          function(i) tryCatch(one(i), error = function(e)
                            tibble(sample_id = units$sample_id[i],
                                   status = paste("error:", conditionMessage(e)))),
                          mc.cores = NC, mc.preschedule = FALSE))
res <- units %>% select(sample_id, cohort) %>% left_join(res, by = "sample_id")
message(sprintf("done in %.1f min", (proc.time()[3] - t0) / 60))

write_csv(res, sprintf("output/Summaries/Gates/rarefied_build_log_d%d.csv", DEPTH))

cat(sprintf("\n============ rarefied networks, depth %s ============\n",
            format(DEPTH, big.mark = ",")))
print(as.data.frame(res %>% count(cohort, status)))

ok <- res %>% filter(status == "ok")
cat(sprintf("\nbuilt %d of %d units\n", nrow(ok), nrow(units)))
if (nrow(ok)) {
  cv <- function(z) sd(z) / mean(z)
  cat("\nnode count, rarefied:\n")
  print(summary(ok$n_nodes))
  cat(sprintf("  CV %.3f\n", cv(ok$n_nodes)))
  cat("\nnative distinct clonotypes, same units:\n")
  print(summary(ok$n_clono_native))
  cat(sprintf("  CV %.3f  ->  reduction %.2fx\n",
              cv(ok$n_clono_native), cv(ok$n_clono_native) / cv(ok$n_nodes)))
  cat("\nby cohort:\n")
  print(as.data.frame(ok %>% group_by(cohort) %>%
    summarise(n = n(), nodes_med = median(n_nodes), nodes_cv = cv(n_nodes),
              edges_med = median(n_edges), secs_max = max(secs), .groups = "drop")))
}

drop <- res %>% filter(status != "ok")
if (nrow(drop)) {
  cat(sprintf("\n%d units dropped -- G13 applies, and the dropped set is\n", nrow(drop)))
  cat("OUTCOME-SELECTED. No outcome label is read here; the selection is\n")
  cat("recorded so any downstream increment states it with its estimate.\n")
  print(as.data.frame(drop %>% select(sample_id, cohort, status, templates)))
}
cat(sprintf("\nwrote %s\n     %s\n     %s\n", SAN_OUT, SIG_OUT,
            sprintf("output/Summaries/Gates/rarefied_build_log_d%d.csv", DEPTH)))
