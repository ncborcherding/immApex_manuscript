#!/usr/bin/env Rscript
# =============================================================================
# 25_build_family_P.R -- Phase 1, step 1
#
# Build family P: immNephila's PAGA graph-abstraction features.  This is the
# part of the package family N did NOT contain.  multires_paga_features() was
# judged intractable on 2026-11-20 and never run on real data, so the PAGA
# abstraction has never been gated.  Seven of its twelve per-resolution scalars
# are quantities this project has never computed in any family.
#
# RESOLUTIONS ARE c(0.01, 0.05, 0.25), NOT the package default c(0.05, 0.5).
# Three reasons, all pre-registered in the plan:
#   (a) The question family P answers is whether the PAGA abstraction adds
#       anything OVER the community scalars family N already measured.  That is
#       only answerable on the same partitions: multires_paga_features()'s five
#       community scalars are, feature for feature, family N's r*_K / _Q /
#       _size_entropy / _size_gini / _frac_largest, from the same
#       detect_communities(objective = "cpm", n_iterations = 10) call.  A shared
#       grid buys a 15-feature exact-overlap correctness check for free.
#   (b) 0.5 is near-degenerate unweighted.  Family N measured mean K = 4,233 /
#       5,904 / 9,863 at 0.01/0.05/0.25 on median-37,522-node graphs, and CPM is
#       strictly degenerate at resolution >= max(w) = 1.0 unweighted.
#   (c) Three resolutions give 6 ARI/NMI features; two give 2.  The ARI/NMI
#       block is the only intrinsically multi-resolution part of family P.
#
# 42 features = 12 per resolution x 3 + 1 ARI + 1 NMI per resolution pair x 3.
# Bulk TRB is single-chain, so the 3 paired-chain features are absent.  The
# count is ASSERTED, not assumed.
#
# No edge weights.  igraph::cluster_leiden() picks up E(g)$weight automatically
# when present, and so does igraph::modularity() inside detect_communities(), so
# attaching weights would change both the partition and modularity's value and
# the 15-feature overlap check against family N would be lost.  Graph
# construction is byte-for-byte family N's (23_build_family_N.R:107).
#
# Degeneracy (G3): a resolution degenerate for ANY row is dropped from the grid
# before gating, never imputed.  degenerate <- k <= 1 || k >= n is itself a
# function of graph size, so NA-ness is a size-correlated indicator, and in-fold
# median imputation inside gate_oof_auc() would replace it with the training
# majority's value and inject the depth-linked batch signal the gate is looking
# for.  K and n are recorded per sample per resolution so the record is
# auditable rather than inferred from which columns came back NA.  That costs
# three extra Leiden runs per sample, which is a few percent of the total and
# is RNG-neutral because detect_communities(seed=) restores .Random.seed.
#
# Unit: one row per patient at the baseline draw (Sanders PBMC tp00, Sigdel D0).
# The 38 sealed Sigdel patients are excluded.  No outcome label is read here.
#
# Usage: Rscript scripts/25_build_family_P.R [native|rare] [resolutions_csv]
#        NTEST=k  keeps the k smallest graphs per cohort and writes nothing
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(igraph)
  library(immNephila)
})

a       <- commandArgs(trailingOnly = TRUE)
VARIANT <- if (length(a) >= 1) a[1] else "native"
RES     <- if (length(a) >= 2) as.numeric(strsplit(a[2], ",")[[1]]) else c(0.01, 0.05, 0.25)
stopifnot("variant must be native | rare" = VARIANT %in% c("native", "rare"))
SEED      <- 42L
PAGA_THR  <- 1.0     # package default: keep PAGA edges more connected than chance
OUTD      <- "output/Objects/Features"
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
dir.create("output/Summaries/Gates", recursive = TRUE, showWarnings = FALSE)

stopifnot("immNephila must be 0.99.1 or later" =
            utils::packageVersion("immNephila") >= "0.99.1")

TAG   <- if (VARIANT == "native") "P" else "P_rare"
SANND <- if (VARIANT == "native") "output/Objects/Networks" else "output/Objects/NetworksRare"
SIGND <- if (VARIANT == "native") { "output/Sigdel2022/Objects/Networks"
         } else { "output/Sigdel2022/Objects/NetworksRare" }

# ------------------------------------------------------------------ units ----
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L, nrow(sig) == 151L)

units <- bind_rows(
  tibble(sample_id = san$sample_id, cohort = "Sanders", n_edges_known = san$n_edges,
         file = file.path(SANND, paste0(san$sample_id, "_tp00_PBMC_Network.rds"))),
  tibble(sample_id = sig$sample_id, cohort = "Sigdel",  n_edges_known = sig$n_edges,
         file = file.path(SIGND, paste0(sig$sample_id, "_D0_Network.rds")))
)

# Banding and the edge cross-check must use the edge counts of the graphs this
# variant actually reads. unified_graph_metrics.csv describes the NATIVE graphs,
# so for the rarefied variant it would band every sample into the wrong tier and
# report every edges_match as FALSE.
if (VARIANT == "rare") {
  rl <- "output/Summaries/Gates/rarefied_build_log_d20000.csv"
  if (!file.exists(rl))
    stop("run scripts/25b_rebuild_rarefied_networks.R first (missing ", rl, ")")
  rlog <- read_csv(rl, show_col_types = FALSE) %>%
    filter(status == "ok") %>% select(sample_id, n_edges_rare = n_edges)
  units <- units %>% select(-n_edges_known) %>%
    left_join(rlog, by = "sample_id") %>%
    rename(n_edges_known = n_edges_rare)
}

# P_rare loses every sample whose repertoire sits below the rarefaction floor.
# That is expected (the 20,000 floor cost the ESM gate 30 of 205 rows) and the
# dropped set is OUTCOME-SELECTED (AR dropped at 27.4% vs STA 11.5%, Fisher
# p = 0.0219), so it is recorded here and carried by G13, never silently fixed.
present <- file.exists(units$file) & !is.na(units$n_edges_known)
if (VARIANT == "native") {
  if (any(!present)) stop("missing network files:\n",
                          paste(units$file[!present], collapse = "\n"))
} else {
  message(sprintf("rarefied networks present: %d of %d (dropped %d: %s)",
                  sum(present), nrow(units), sum(!present),
                  paste(units$sample_id[!present], collapse = ", ")))
  units <- units[present, ]
}
message(sprintf("units: %d (Sanders %d, Sigdel %d)", nrow(units),
                sum(units$cohort == "Sanders"), sum(units$cohort == "Sigdel")))

NTEST <- suppressWarnings(as.integer(Sys.getenv("NTEST", "")))
if (!is.na(NTEST) && NTEST > 0L) {
  units <- units %>% group_by(cohort) %>% arrange(n_edges_known) %>%
    slice_head(n = NTEST) %>% ungroup()
  message(sprintf("SMOKE TEST: %d units", nrow(units)))
}

# --------------------------------------------------------------- features ----
RES_LAB   <- format(RES, trim = TRUE, scientific = FALSE)
PER_RES   <- c("n_communities", "modularity", "community_size_entropy",
               "community_size_gini", "max_community_fraction",
               "paga_density", "paga_mean_connectivity", "paga_max_connectivity",
               "paga_n_edges", "inter_community_fraction",
               "community_degree_entropy", "mean_community_clustering")
PAIRS     <- utils::combn(length(RES), 2)
PAIR_LAB  <- paste0(RES_LAB[PAIRS[1, ]], "_", RES_LAB[PAIRS[2, ]])
FEAT      <- c(unlist(lapply(RES_LAB, function(r) paste0("res", r, "_", PER_RES))),
               paste0("ari_", PAIR_LAB), paste0("nmi_", PAIR_LAB))
N_FEAT    <- length(RES) * 12L + ncol(PAIRS) * 2L
stopifnot(length(FEAT) == N_FEAT)
NA_ROW    <- setNames(rep(NA_real_, N_FEAT), FEAT)

# family N's five community scalars under family N's own names, for the free
# correctness check: these must reproduce family_N.rds to Leiden's tolerance,
# because they come from the same seeded call on the same graph.
N_STEMS <- c(K = "n_communities", Q = "modularity",
             size_entropy = "community_size_entropy",
             size_gini = "community_size_gini",
             frac_largest = "max_community_fraction")

family_P <- function(f) {
  t0 <- proc.time()[3]
  x  <- readRDS(f)
  e  <- x$edges
  if (is.null(e) || nrow(e) == 0L)
    return(list(v = NA_ROW, log = tibble(n = 0L, m = 0L, secs = NA_real_),
                dg = tibble()))
  # identical to 23_build_family_N.R:107 -- no weights, vertices are the
  # non-isolated nodes of the stored edge list
  g <- igraph::graph_from_data_frame(e[, c("from", "to")], directed = FALSE)
  rm(x, e); gc(verbose = FALSE)
  n <- igraph::vcount(g); m <- igraph::ecount(g)

  # G3 record: K and degeneracy per resolution.  K comes out of the feature
  # vector itself (res<r>_n_communities IS k), so the common case costs nothing.
  # Only a level that came back degenerate loses its K -- the package sets every
  # feature at that level to NA -- and only then is one targeted
  # detect_communities() run to recover it.  That call is RNG-neutral, because
  # detect_communities(seed=) restores .Random.seed on exit, so it cannot
  # perturb anything.
  warns <- character(0)
  v <- withCallingHandlers(
    tryCatch(immNephila::multires_paga_features(
               g, resolutions = RES, method = "leiden", objective = "cpm",
               threshold = PAGA_THR, features_only = TRUE, seed = SEED),
             error = function(err) NULL),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")
    })

  dg <- bind_rows(lapply(seq_along(RES), function(i) {
    nmK <- sprintf("res%s_n_communities", RES_LAB[i])
    k   <- if (!is.null(v) && nmK %in% names(v)) v[[nmK]] else NA_real_
    if (is.finite(k))
      return(tibble(resolution = RES[i], n = n, K = as.integer(k),
                    degenerate = FALSE, recovered = FALSE, err = FALSE))
    cm <- tryCatch(immNephila::detect_communities(
            g, method = "leiden", resolution = RES[i], objective = "cpm",
            n_iterations = 10, seed = SEED), error = function(err) NULL)
    if (is.null(cm))
      return(tibble(resolution = RES[i], n = n, K = NA_integer_,
                    degenerate = NA, recovered = TRUE, err = TRUE))
    kk <- as.integer(cm$n_communities)
    tibble(resolution = RES[i], n = n, K = kk,
           degenerate = (kk <= 1L || kk >= n), recovered = TRUE, err = FALSE)
  }))
  dg$warning <- if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_

  out <- NA_ROW
  if (!is.null(v)) {
    stopifnot("multires_paga_features returned an unexpected length" =
                length(v) == N_FEAT)
    # name-matched, never positional
    hit <- intersect(names(v), FEAT)
    stopifnot("feature names do not match the declared set" =
                length(hit) == N_FEAT)
    out[hit] <- as.numeric(v[hit])
  }

  rm(g); gc(verbose = FALSE)
  list(v = out, dg = dg,
       log = tibble(n = n, m = m, secs = unname(round(proc.time()[3] - t0, 2))))
}

# ------------------------------------------------- size-banded parallelism ---
# Bands as 23_build_family_N.R:148-150.  Band 1 drops from 4 cores to 3:
# .paga_aggregate() holds a length-m triplet set while summing duplicate
# (i, j) pairs, which is ~2 GB at 79.6M edges, on top of the edge list itself.
band_of <- function(m) ifelse(m >= 20e6, 1L, ifelse(m >= 5e6, 2L, ifelse(m >= 1e6, 3L, 4L)))
CORES   <- c(`1` = 3L, `2` = 10L, `3` = 16L, `4` = 20L)
units$band <- band_of(units$n_edges_known)
print(units %>% count(band) %>% mutate(cores = CORES[as.character(band)]))

res_l <- vector("list", nrow(units))
for (b in sort(unique(units$band))) {
  idx <- which(units$band == b)
  nc  <- min(CORES[[as.character(b)]], length(idx))
  message(sprintf("band %d: %d samples on %d cores (max %s edges) ...", b,
                  length(idx), nc, format(max(units$n_edges_known[idx]), big.mark = ",")))
  t0  <- proc.time()[3]
  res_l[idx] <- parallel::mclapply(units$file[idx], family_P,
                                   mc.cores = nc, mc.preschedule = FALSE)
  message(sprintf("band %d done in %.1f min", b, (proc.time()[3] - t0) / 60))
}

bad <- vapply(res_l, function(z) inherits(z, "try-error") || is.null(z$v), logical(1))
if (any(bad)) message(sprintf("WARNING: %d samples returned nothing: %s",
                              sum(bad), paste(units$sample_id[bad], collapse = ", ")))

X <- do.call(rbind, lapply(seq_len(nrow(units)),
                           function(i) if (bad[i]) NA_ROW else res_l[[i]]$v))
rownames(X) <- units$sample_id; colnames(X) <- FEAT

log_df <- bind_cols(
  units %>% select(sample_id, cohort, band, n_edges_known),
  bind_rows(lapply(seq_len(nrow(units)), function(i)
    if (bad[i]) tibble(n = NA_integer_, m = NA_integer_, secs = NA_real_)
    else res_l[[i]]$log)))
log_df$edges_match <- log_df$m == log_df$n_edges_known

deg_df <- bind_rows(lapply(seq_len(nrow(units)), function(i)
  if (bad[i]) tibble() else res_l[[i]]$dg %>% mutate(sample_id = units$sample_id[i],
                                                     cohort = units$cohort[i])))

if (!is.na(NTEST) && NTEST > 0L) {
  cat("\n==== SMOKE TEST ====\n"); print(round(t(X), 4))
  print(as.data.frame(log_df)); print(as.data.frame(deg_df))
  cat(sprintf("\n%d features: %s\n", ncol(X), paste(FEAT, collapse = ", ")))
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------- G3 verdict ----
cat("\n=============== G3: degeneracy ===============\n")
g3 <- deg_df %>% group_by(resolution) %>%
  summarise(n_rows = n(), n_degenerate = sum(degenerate, na.rm = TRUE),
            K_min = min(K, na.rm = TRUE), K_med = median(K, na.rm = TRUE),
            K_max = max(K, na.rm = TRUE), .groups = "drop")
print(as.data.frame(g3))
DROP_RES <- g3$resolution[g3$n_degenerate > 0]
if (length(DROP_RES)) {
  cat(sprintf("\n  resolution(s) DROPPED from the grid: %s\n",
              paste(DROP_RES, collapse = ", ")))
  for (r in DROP_RES) {
    who <- deg_df %>% filter(resolution == r, degenerate) %>%
      select(sample_id, cohort, n, K)
    cat(sprintf("  forced by %d row(s) at resolution %s:\n", nrow(who), r))
    print(as.data.frame(who))
  }
} else cat("\n  no resolution is degenerate for any row; the full grid stands\n")

saveRDS(list(X = X, ids = units$sample_id, cohort = units$cohort,
             resolutions = RES, drop_resolutions = DROP_RES,
             degeneracy = deg_df, seed = SEED, paga_threshold = PAGA_THR,
             features = FEAT, variant = VARIANT, weighted = FALSE,
             immNephila = as.character(utils::packageVersion("immNephila")),
             built = Sys.time()),
        file.path(OUTD, sprintf("family_%s.rds", TAG)))
write_csv(log_df, sprintf("output/Summaries/Gates/family_%s_build_log.csv", TAG))
write_csv(deg_df, sprintf("output/Summaries/Gates/family_%s_degeneracy.csv", TAG))

cat(sprintf("\n==================== family %s built ====================\n", TAG))
cat(sprintf("X: %d x %d\n", nrow(X), ncol(X)))
cat(sprintf("edge counts reproduce %s: %d / %d\n",
            if (VARIANT == "native") "unified_graph_metrics" else "the rarefied build log",
            sum(log_df$edges_match, na.rm = TRUE), nrow(log_df)))
na_by_col <- colSums(!is.finite(X))
cat("\ncolumns with non-finite values:\n")
if (any(na_by_col > 0)) print(na_by_col[na_by_col > 0]) else cat("  none\n")
cat(sprintf("\nrows with any non-finite: %d\n",
            sum(!apply(X, 1, function(z) all(is.finite(z))))))
cat(sprintf("total feature time: %.1f min | slowest sample %s at %.0fs\n",
            sum(log_df$secs, na.rm = TRUE) / 60,
            log_df$sample_id[which.max(log_df$secs)], max(log_df$secs, na.rm = TRUE)))

# -------------------------------- free correctness check against family N ----
# The five community scalars per resolution come from the same seeded
# detect_communities() call on the same graph as family N, so they must
# reproduce family_N.rds.  If they do not, the partitions differ and the
# comparison that justifies running family P at this grid is void.
fn <- "output/Objects/Features/family_N.rds"
if (VARIANT == "native" && file.exists(fn)) {
  cat("\n=============== overlap check vs family N ===============\n")
  N <- readRDS(fn)
  ids <- intersect(rownames(X), rownames(N$X))
  worst <- 0
  for (i in seq_along(RES)) {
    pre_p <- sprintf("res%s_", RES_LAB[i])
    pre_n <- sprintf("r%s_", sub("\\.", "", format(RES[i])))
    for (s in names(N_STEMS)) {
      cp <- paste0(pre_p, N_STEMS[[s]]); cn <- paste0(pre_n, s)
      if (!(cp %in% colnames(X)) || !(cn %in% colnames(N$X))) next
      d <- max(abs(X[ids, cp] - N$X[ids, cn]), na.rm = TRUE)
      rel <- d / max(1, max(abs(N$X[ids, cn]), na.rm = TRUE))
      worst <- max(worst, rel)
      cat(sprintf("  %-34s vs %-22s  max |diff| %.6g  rel %.3g\n", cp, cn, d, rel))
    }
  }
  cat(sprintf("\n  worst relative difference across all %d shared scalars: %.3g -> %s\n",
              length(RES) * length(N_STEMS), worst,
              if (worst < 1e-6) "IDENTICAL partitions" else
              if (worst < 0.01) "within Leiden tolerance" else "PARTITIONS DIFFER -- comparison void"))
} else if (VARIANT == "native") {
  cat("\nfamily_N.rds not found; overlap check skipped\n")
}

cat(sprintf("\nwrote %s\n", file.path(OUTD, sprintf("family_%s.rds", TAG))))
