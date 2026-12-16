#!/usr/bin/env Rscript
# =============================================================================
# 23_build_family_N.R -- Phase 5, step 1
#
# Build family N: the immNephila feature set that is CHEAP enough to run on
# real repertoires. Per the plan, that is summarize_network() plus
# detect_communities() at three fixed resolutions, derived into fixed scalars.
#
# What is DELIBERATELY excluded, and why:
#
#   * metrics = "centrality".  summarize_network() computes betweenness and
#     closeness on the full graph.  Brandes is O(n*m); the median Sigdel
#     baseline graph is 47,985 nodes / 1,743,179 edges and the largest is
#     359,606 / 79,602,232.  That is not a feature extractor at this scale, it
#     is a week.  The four other metric blocks are kept in full.
#
#   * multires_paga_features().  Separately measured and separately reported.
#
# Graph construction matches the project's canonical graph for family T
# (03_quantify.R:310): graph_from_data_frame() on the stored edge list, so
# vertices are the non-isolated nodes.  Edge weights are NOT attached, because
# immNephila's own build_network() defaults to weight_mode = "binary" and
# because detect_communities() and every block of summarize_network() ignore
# weights anyway.  The one consequence is that igraph::modularity() is
# unweighted here, where family T's modularity was weighted.  Recorded, not
# silently differing.
#
# immNephila's community detection is unseeded in the installed 0.99.0 build
# (detect_communities() gained a `seed` argument in the working tree that the
# installed build does not have, both numbered 0.99.0).  set.seed() is called
# in the caller immediately before every community call, which is sufficient
# because the package draws from the global RNG.
#
# Unit: one row per patient, baseline draw (Sanders PBMC tp00, Sigdel D0).
# The 38 sealed Sigdel patients are excluded, as in 09_cohort_gate.R.
# No outcome label is read anywhere in this script.
#
# Usage: Rscript scripts/23_build_family_N.R [resolutions_csv]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(igraph); library(immNephila)
})

a    <- commandArgs(trailingOnly = TRUE)
RES  <- if (length(a) >= 1) as.numeric(strsplit(a[1], ",")[[1]]) else c(0.01, 0.05, 0.25)
SEED <- 42L
OUTD <- "output/Objects/Features"
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
dir.create("output/Summaries/Gates", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------ units ----
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L, nrow(sig) == 151L)

units <- bind_rows(
  tibble(sample_id = san$sample_id, cohort = "Sanders", n_edges_known = san$n_edges,
         file = file.path("output/Objects/Networks",
                          paste0(san$sample_id, "_tp00_PBMC_Network.rds"))),
  tibble(sample_id = sig$sample_id, cohort = "Sigdel",  n_edges_known = sig$n_edges,
         file = file.path("output/Sigdel2022/Objects/Networks",
                          paste0(sig$sample_id, "_D0_Network.rds")))
)
miss <- units$file[!file.exists(units$file)]
if (length(miss)) stop("missing network files:\n", paste(miss, collapse = "\n"))
message(sprintf("units: %d (Sanders %d, Sigdel %d) | all network files present",
                nrow(units), sum(units$cohort == "Sanders"), sum(units$cohort == "Sigdel")))

# smoke test path: NTEST=k keeps the k smallest graphs per cohort, writes nothing
NTEST <- suppressWarnings(as.integer(Sys.getenv("NTEST", "")))
if (!is.na(NTEST) && NTEST > 0L) {
  units <- units %>% group_by(cohort) %>% arrange(n_edges_known) %>%
    slice_head(n = NTEST) %>% ungroup()
  message(sprintf("SMOKE TEST: %d units", nrow(units)))
}

# --------------------------------------------------------------- features ----
# package internals, used so the derived scalars carry the PACKAGE's own
# definitions of entropy and Gini rather than a reimplementation
sh_ent <- immNephila:::shannon_entropy
gini   <- immNephila:::gini_coefficient

SUMM_COLS <- c("n_nodes", "n_edges", "density", "n_components",
               "largest_component_fraction", "mean_degree", "median_degree",
               "degree_entropy",                                     # basic
               "degree_gini", "degree_assortativity", "max_degree", "hub_count",
               "global_transitivity", "mean_local_transitivity",     # clustering
               # clustering_coefficient is dropped: summarize.R assigns it the
               # identical expression as global_transitivity, so it is an exact
               # duplicate column, not a second measurement.
               "n_communities", "modularity", "community_size_entropy",
               "community_size_gini")                                # community
RES_STEMS <- c("K", "Q", "size_entropy", "size_gini", "frac_largest")
FEAT <- c(SUMM_COLS,
          unlist(lapply(RES, function(r) sprintf("r%s_%s", sub("\\.", "", format(r)), RES_STEMS))))
NA_ROW <- setNames(rep(NA_real_, length(FEAT)), FEAT)

family_N <- function(f) {
  t0 <- proc.time()[3]
  x  <- readRDS(f)
  e  <- x$edges
  if (is.null(e) || nrow(e) == 0L) return(list(v = NA_ROW, log = c(n = 0, m = 0, secs = NA)))
  g  <- igraph::graph_from_data_frame(e[, c("from", "to")], directed = FALSE)
  rm(x, e); gc(verbose = FALSE)
  n <- igraph::vcount(g); m <- igraph::ecount(g)

  set.seed(SEED)
  s <- tryCatch(
    immNephila::summarize_network(
      g, metrics = c("basic", "degree", "clustering", "community"),
      community_method = "leiden", resolution = 1.0),
    error = function(err) NULL)

  v <- NA_ROW
  if (!is.null(s)) {
    flat <- c(s$basic, s$degree, s$clustering, s$community)
    flat <- flat[vapply(flat, function(z) is.numeric(z) && length(z) == 1L, logical(1))]
    hit  <- intersect(names(flat), SUMM_COLS)
    v[hit] <- unlist(flat[hit])
  }

  for (r in RES) {
    pre <- sprintf("r%s_", sub("\\.", "", format(r)))
    set.seed(SEED)
    cm <- tryCatch(
      immNephila::detect_communities(g, method = "leiden", resolution = r,
                                     objective = "cpm", n_iterations = 10),
      error = function(err) NULL)
    if (is.null(cm)) next
    sz <- as.numeric(cm$sizes)
    v[paste0(pre, "K")]            <- cm$n_communities
    v[paste0(pre, "Q")]            <- cm$modularity
    v[paste0(pre, "size_entropy")] <- sh_ent(sz)
    v[paste0(pre, "size_gini")]    <- gini(sz)
    v[paste0(pre, "frac_largest")] <- max(sz) / sum(sz)
  }

  rm(g); gc(verbose = FALSE)
  list(v = v, log = c(n = n, m = m, secs = unname(round(proc.time()[3] - t0, 2))))
}

# ------------------------------------------------- size-banded parallelism ---
# Loading an 80M-edge character edge list costs tens of GB.  Core count is set
# per band so peak memory stays well inside the 192 GB on this machine.
band_of <- function(m) ifelse(m >= 20e6, 1L, ifelse(m >= 5e6, 2L, ifelse(m >= 1e6, 3L, 4L)))
CORES   <- c(`1` = 4L, `2` = 10L, `3` = 16L, `4` = 20L)
units$band <- band_of(units$n_edges_known)
print(units %>% count(band) %>% mutate(cores = CORES[as.character(band)]))

res <- vector("list", nrow(units))
for (b in sort(unique(units$band))) {
  idx <- which(units$band == b)
  nc  <- min(CORES[[as.character(b)]], length(idx))
  message(sprintf("band %d: %d samples on %d cores (max %s edges) ...",
                  b, length(idx), nc, format(max(units$n_edges_known[idx]), big.mark = ",")))
  t0 <- proc.time()[3]
  out <- parallel::mclapply(units$file[idx], family_N, mc.cores = nc, mc.preschedule = FALSE)
  res[idx] <- out
  message(sprintf("band %d done in %.1f min", b, (proc.time()[3] - t0) / 60))
}

bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z$v), logical(1))
if (any(bad)) message(sprintf("WARNING: %d samples returned nothing: %s",
                              sum(bad), paste(units$sample_id[bad], collapse = ", ")))

X <- do.call(rbind, lapply(seq_len(nrow(units)), function(i)
  if (bad[i]) NA_ROW else res[[i]]$v))
rownames(X) <- units$sample_id
colnames(X) <- FEAT

lg <- do.call(rbind, lapply(seq_len(nrow(units)), function(i)
  if (bad[i]) c(n = NA_real_, m = NA_real_, secs = NA_real_) else res[[i]]$log))
log_df <- bind_cols(units %>% select(sample_id, cohort, band, n_edges_known),
                    as_tibble(lg))
log_df$edges_match <- log_df$m == log_df$n_edges_known

if (!is.na(NTEST) && NTEST > 0L) {
  cat("\n==== SMOKE TEST ====\n"); print(round(t(X), 4)); print(as.data.frame(log_df))
  cat(sprintf("\n%d features: %s\n", ncol(X), paste(FEAT, collapse = ", ")))
  quit(save = "no", status = 0)
}

saveRDS(list(X = X, ids = units$sample_id, cohort = units$cohort,
             resolutions = RES, seed = SEED, features = FEAT,
             excluded_blocks = "centrality (betweenness/closeness, O(n*m))",
             weighted = FALSE, built = Sys.time()),
        file.path(OUTD, "family_N.rds"))
write_csv(log_df, "output/Summaries/Gates/family_N_build_log.csv")

cat("\n==================== family N built ====================\n")
cat(sprintf("X: %d x %d\n", nrow(X), ncol(X)))
cat(sprintf("edge counts reproduce unified_graph_metrics: %d / %d\n",
            sum(log_df$edges_match, na.rm = TRUE), nrow(log_df)))
na_by_col <- colSums(!is.finite(X))
cat("\ncolumns with non-finite values:\n")
if (any(na_by_col > 0)) print(na_by_col[na_by_col > 0]) else cat("  none\n")
cat(sprintf("\nrows with any non-finite: %d\n", sum(!apply(X, 1, function(z) all(is.finite(z))))))
cat(sprintf("total feature time: %.1f min | slowest sample %s at %.0fs\n",
            sum(log_df$secs, na.rm = TRUE) / 60,
            log_df$sample_id[which.max(log_df$secs)], max(log_df$secs, na.rm = TRUE)))
cat(sprintf("\nwrote %s\n     %s\n", file.path(OUTD, "family_N.rds"),
            "output/Summaries/Gates/family_N_build_log.csv"))
