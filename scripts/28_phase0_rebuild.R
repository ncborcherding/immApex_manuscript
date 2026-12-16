#!/usr/bin/env Rscript
# =============================================================================
# 28_phase0_rebuild.R -- Phase 0
#
# Repairs three Sanders networks that each merged two different draws into one
# graph, and ingests the 29 event-triggered draws that never entered the
# metadata. The root cause was one typo: cfg$filters$exclude_patterns spelled it
# "for_cause" with an underscore, so the two files that spell it with hyphens
# survived discovery, were nearest-neighbour binned into a scheduled slot, and
# were bind_rows()'d into the graph already there.
#
# The fix is a rule (R/pipeline/01_import.R), not three patches. This script
# snapshots the pre-state, deletes exactly the three affected graphs, re-runs
# import and network building, and checks G1.
#
# Pre-recorded expectation, from the merged graphs as they stand today:
#   29R_tp00_Kidney   5,069 nodes /    25,784 edges  -> MUST SHRINK
#   31R_tp06_PBMC    38,077       / 1,246,455        -> MUST SHRINK
#   26R_tp06_PBMC    17,466       /   224,499        -> MUST SHRINK
#
# Usage: Rscript scripts/28_phase0_rebuild.R [snapshot|rebuild|verify]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(digest); library(tibble); library(stringr)
})
a    <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(a) >= 1) a[1] else "snapshot"
SNAP <- "output/Summaries/Gates/phase0_prestate.rds"
dir.create("output/Summaries/Gates", recursive = TRUE, showWarnings = FALSE)

AFFECTED <- tibble::tribble(
  ~file,                                              ~sample_id, ~tissue,  ~timepoint,
  "output/Objects/Networks/29R_tp00_Kidney_Network.rds", "29R",   "Kidney", 0,
  "output/Objects/Networks/31R_tp06_PBMC_Network.rds",   "31R",   "PBMC",   6,
  "output/Objects/Networks/26R_tp06_PBMC_Network.rds",   "26R",   "PBMC",   6
)

net_dims <- function(f) {
  if (!file.exists(f)) return(c(n_meta = NA, n_nodes = NA, n_edges = NA))
  x <- readRDS(f)
  c(n_meta  = nrow(x$metadata),
    n_nodes = length(unique(c(x$edges$from, x$edges$to))),
    n_edges = nrow(x$edges))
}

# rows of unified_graph_metrics that Phase 0 must NOT touch
untouched_hash <- function() {
  u <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
  keep <- !(paste(u$sample_id, u$tissue, u$timepoint) %in%
              paste(AFFECTED$sample_id, AFFECTED$tissue, AFFECTED$timepoint))
  g <- u[keep, ] %>% arrange(sample_id, tissue, timepoint)
  gate <- u %>% filter(tissue == "PBMC", timepoint == 0) %>% arrange(sample_id)
  list(n_untouched = nrow(g), hash_untouched = digest(g, algo = "sha256"),
       n_gate = nrow(gate), hash_gate = digest(gate, algo = "sha256"))
}

lock_hash <- function() {
  f <- "output/Summaries/Transfer/locked_model_directionA.rds"
  if (!file.exists(f)) return(NA_character_)
  digest(readRDS(f), algo = "sha256")
}

# ---------------------------------------------------------------- snapshot ---
if (MODE == "snapshot") {
  cat("=============== PHASE 0 PRE-STATE ===============\n")
  d <- t(vapply(AFFECTED$file, net_dims, numeric(3)))
  rownames(d) <- basename(AFFECTED$file)
  print(d)
  stopifnot("all three must currently be merged (n_meta == 2)" = all(d[, "n_meta"] == 2))

  nets <- list.files("output/Objects/Networks", full.names = TRUE, pattern = "_Network.rds$")
  cat(sprintf("\nSanders networks on disk: %d\n", length(nets)))

  uh <- untouched_hash()
  lh <- lock_hash()
  cat(sprintf("unified_graph_metrics untouched rows: %d  sha256 %s\n",
              uh$n_untouched, substr(uh$hash_untouched, 1, 16)))
  cat(sprintf("gate unit (PBMC tp0) rows: %d  sha256 %s\n",
              uh$n_gate, substr(uh$hash_gate, 1, 16)))
  cat(sprintf("locked transfer model sha256: %s\n", substr(lh, 1, 16)))

  saveRDS(list(dims = d, n_networks = length(nets), untouched = uh,
               lock = lh, at = Sys.time()), SNAP)
  cat(sprintf("\nwrote %s\n", SNAP))
  quit(save = "no")
}

# ----------------------------------------------------------------- rebuild ---
if (MODE == "rebuild") {
  stopifnot("run snapshot first" = file.exists(SNAP))
  source("R/main.R")
  cfg <- load_config()

  cat("=============== DELETING THE THREE MERGED GRAPHS ===============\n")
  for (f in AFFECTED$file) {
    cat(sprintf("  %s\n", f)); stopifnot(file.exists(f)); file.remove(f)
  }

  cat("\n=============== IMPORT ===============\n")
  ir <- run_import(cfg, force = TRUE)   # metadata must be regenerated

  cat("\n=============== NETWORKS (force = FALSE) ===============\n")
  # force = FALSE is deliberate: only the three deleted units and the new
  # ev/os units are missing, so only those get built. force = TRUE would
  # rebuild all 327 and every downstream hash with them.
  run_networks(cfg, ir, force = FALSE, parallel = FALSE)
  cat("\nrebuild done\n")
  quit(save = "no")
}

# ------------------------------------------------------------------ verify ---
if (MODE == "verify") {
  pre <- readRDS(SNAP)
  ok <- TRUE
  say <- function(pass, msg) {
    cat(sprintf("  [%s] %s\n", if (pass) "PASS" else "FAIL", msg))
    if (!pass) ok <<- FALSE
  }
  cat("=============== G1 ===============\n")

  # G1.1 every network holds exactly one source draw.
  # Read from the CSV that 28b_network_meta_rows.R produces in short-lived
  # subprocesses.  An RDS cannot be partially deserialised, so nrow($metadata)
  # means loading the whole object; 326 of those in one session (the largest
  # 1.3 GB compressed) got the first verify run killed with no error message.
  nets <- list.files("output/Objects/Networks", full.names = TRUE, pattern = "_Network.rds$")
  MR <- "output/Summaries/Gates/phase0_network_meta_rows.csv"
  if (!file.exists(MR)) {
    stop("run the G1.1 sweep first:\n",
         "  ls output/Objects/Networks/*_Network.rds | xargs -n 1 -P 4 ",
         "Rscript scripts/28b_network_meta_rows.R > ", MR)
  }
  mr <- read_csv(MR, show_col_types = FALSE,
                 col_names = c("file", "n_meta", "n_nodes", "n_edges"))
  say(setequal(mr$file, nets),
      sprintf("the G1.1 sweep covers all %d networks on disk (swept %d)",
              length(nets), nrow(mr)))
  say(!any(is.na(mr$n_meta)),
      sprintf("every network deserialised (%d unreadable)", sum(is.na(mr$n_meta))))
  say(all(mr$n_meta == 1L, na.rm = TRUE),
      sprintf("all %d networks have nrow($metadata) == 1 (max %d)",
              nrow(mr), max(mr$n_meta, na.rm = TRUE)))
  if (any(mr$n_meta != 1L, na.rm = TRUE))
    print(as.data.frame(mr[which(mr$n_meta != 1L), ]))

  # G1.2 the three rebuilt units must be strictly smaller
  post <- t(vapply(AFFECTED$file, function(f) {
    i <- match(f, mr$file)
    if (is.na(i)) return(c(n_meta = NA_real_, n_nodes = NA_real_, n_edges = NA_real_))
    c(n_meta = mr$n_meta[i], n_nodes = mr$n_nodes[i], n_edges = mr$n_edges[i])
  }, numeric(3)))
  rownames(post) <- basename(AFFECTED$file)
  cat("\n  pre -> post:\n")
  for (i in seq_len(nrow(post))) {
    cat(sprintf("    %-34s %6.0f -> %6.0f nodes | %10.0f -> %10.0f edges\n",
                rownames(post)[i], pre$dims[i, "n_nodes"], post[i, "n_nodes"],
                pre$dims[i, "n_edges"], post[i, "n_edges"]))
  }
  say(all(post[, "n_nodes"] < pre$dims[, "n_nodes"]) &&
      all(post[, "n_edges"] < pre$dims[, "n_edges"]),
      "all three rebuilt units are strictly smaller")

  # G1.3 independent cross-check: family D was never merged
  fd <- readRDS("output/Summaries/family_D_diversity_sanders.rds")
  cat("\n  family D per-file richness for the surviving single sources:\n")
  chk <- fd %>% filter(sample_id %in% c("26R", "29R", "31R")) %>%
    select(any_of(c("sample_id", "tissue", "timepoint", "time_numeric",
                    "n_clonotypes", "hill_q0", "templates")))
  print(as.data.frame(chk))

  # G1.3b A CHEAP STANDING DETECTOR, applied to the NETWORKS.
  # A network's nodes are the non-isolated nodes of its edge list, so a
  # single-source graph can never hold more nodes than its source file holds
  # clonotypes. family_D_diversity_sanders.rds records n_clonotypes PER FILE at
  # RAW draw time with n_files == 1 on all 300 rows and zero duplicate keys, and
  # was never merged, so it is an independent reference costing one join.
  #
  # This runs against the node counts the G1.1 sweep MEASURED off the rebuilt
  # networks, not against unified_graph_metrics -- that summary has not been
  # recomputed and is checked separately below.
  #
  # It is a WEAK detector and does not replace G1.1. Against the pre-fix
  # artifact it fires on 31R PBMC tp6 (38,077 nodes vs 10,886 clonotypes) but
  # NOT on 29R (5,069 <= 5,612) or 26R (17,466 <= 17,569, margin 103). It is
  # here because it is free and catches the gross case.
  #
  # 37R is matched on raw time: tagged 5.6 Months, bins to tp6, the one
  # off-nominal draw schedule_window_months = 0.5 exists to ACCEPT and the only
  # patient in the cohort with that property.
  fd <- readRDS("output/Summaries/family_D_diversity_sanders.rds")
  fdk <- fd %>% dplyr::select(sample_id, tissue, timepoint, n_clonotypes)

  sched <- stringr::str_match(basename(mr$file),
                              "^(.+)_tp(\\d+)_([A-Za-z]+)_Network\\.rds$")
  netm <- tibble::tibble(file = mr$file, n_nodes = mr$n_nodes,
                         sample_id = sched[, 2],
                         timepoint = suppressWarnings(as.numeric(sched[, 3])),
                         tissue = sched[, 4]) %>%
    dplyr::filter(!is.na(sample_id))      # ev/os draws are not scheduled slots

  bound_check <- function(tb, what) {
    j1 <- tb %>% dplyr::inner_join(fdk, by = c("sample_id", "tissue", "timepoint"))
    rest <- tb %>% dplyr::anti_join(fdk, by = c("sample_id", "tissue", "timepoint"))
    j2 <- rest %>% dplyr::inner_join(
        fdk %>% dplyr::rename(raw_time = timepoint), by = c("sample_id", "tissue")) %>%
      dplyr::filter(abs(raw_time - timepoint) <= 0.6) %>%
      dplyr::group_by(sample_id, tissue, timepoint) %>%
      dplyr::slice_min(abs(raw_time - timepoint), n = 1, with_ties = FALSE) %>%
      dplyr::ungroup() %>% dplyr::select(dplyr::any_of(names(j1)))
    jj <- dplyr::bind_rows(j1, j2)
    say(nrow(jj) == nrow(tb),
        sprintf("%s: every row matches a per-file family D row (%d of %d)",
                what, nrow(jj), nrow(tb)))
    v <- jj %>% dplyr::filter(n_nodes > n_clonotypes)
    say(nrow(v) == 0L,
        sprintf("%s: no unit holds more nodes than its single source holds clonotypes (%d violation%s)",
                what, nrow(v), if (nrow(v) == 1L) "" else "s"))
    if (nrow(v))
      print(as.data.frame(v %>% dplyr::select(sample_id, tissue, timepoint,
                                              n_nodes, n_clonotypes)))
    invisible(v)
  }
  bound_check(netm, "rebuilt networks on disk")

  # G1.3c unified_graph_metrics has NOT been recomputed. P0.5 predicted exactly
  # three stale rows. Confirm the disagreement is those three and nothing else:
  # a fourth would mean the rebuild moved a unit it was not supposed to touch.
  u <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
  cmp <- u %>% dplyr::select(sample_id, tissue, timepoint, n_nodes_summary = n_nodes) %>%
    dplyr::inner_join(netm %>% dplyr::select(sample_id, tissue, timepoint,
                                             n_nodes_disk = n_nodes),
                      by = c("sample_id", "tissue", "timepoint")) %>%
    dplyr::filter(n_nodes_summary != n_nodes_disk)
  expected <- paste(AFFECTED$sample_id, AFFECTED$tissue, AFFECTED$timepoint)
  say(setequal(paste(cmp$sample_id, cmp$tissue, cmp$timepoint), expected),
      sprintf("unified_graph_metrics disagrees with disk on exactly the 3 predicted rows (%d found)",
              nrow(cmp)))
  if (nrow(cmp)) {
    cat("  stale summary rows, to be recomputed by the quantify step:\n")
    print(as.data.frame(cmp))
  }

  # G1.4 nothing else moved
  uh <- untouched_hash()
  say(identical(uh$n_untouched, pre$untouched$n_untouched) &&
      identical(uh$hash_untouched, pre$untouched$hash_untouched),
      sprintf("unified_graph_metrics rows outside the three affected cells unchanged (%d rows)",
              uh$n_untouched))
  say(identical(uh$hash_gate, pre$untouched$hash_gate),
      sprintf("gate unit (PBMC tp0, %d rows) hash unchanged", uh$n_gate))
  say(identical(lock_hash(), pre$lock), "locked transfer model hash unchanged")

  cat(sprintf("\n  non-scheduled networks built: %d\n",
              length(grep("_(ev|os)[0-9]{2}_", basename(nets)))))
  ing <- "output/Summaries/Gates/sanders_event_ingest_log.csv"
  if (file.exists(ing)) {
    il <- read_csv(ing, show_col_types = FALSE)
    cat("  ingest outcomes:\n"); print(as.data.frame(count(il, status)))
  }

  cat(sprintf("\n================ G1 %s ================\n",
              if (ok) "PASSES -- Phase 1 may proceed" else "FAILS -- STOP"))
  quit(save = "no", status = if (ok) 0L else 1L)
}

stop("mode must be snapshot | rebuild | verify")
