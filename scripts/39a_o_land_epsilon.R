#!/usr/bin/env Rscript
# =============================================================================
# 39a_o_land_epsilon.R -- fix epsilon ONCE for O_land, from the all-data
# threshold-0.30 reference, per config frozen_spec.transport$epsilon
# ("derive_from_alldata_t030_reference") and its floor rule.
#
# WHY THIS IS ITS OWN SCRIPT. O_self needed no epsilon: ref_dispersion is a
# quadratic form a' C a with no Sinkhorn in it. O_land is the FIRST family O
# arm that solves a transport problem, so epsilon becomes operative here and
# must be FIXED across folds -- "Do not attempt" #7 forbids epsilon = NULL,
# because a per-fold 5%-of-median choice makes distances incomparable between
# folds, which is exactly what order statistics across folds would average.
#
# The derivation rule used throughout this project, and the package's own
# epsilon = NULL behaviour made explicit: epsilon = 0.05 * median positive cost.
# The floor is the kernel underflow guard, epsilon >= max(C)/700.
#
# This also re-derives K, frac_far and the cost value set on the SAME reference
# abort B' measured, so it doubles as a free correctness check: if they do not
# agree, one of the two builds is not reproducible and nothing downstream runs.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(igraph); library(immApex)
  library(immNephila); library(yaml)
})
source("R/core/family_O.R")

OUT  <- "output/Summaries/Gates"
SEED <- 42L
cfg  <- yaml::read_yaml("config/config.yml")
tr   <- cfg$frozen_spec$transport
TOPK <- 500L
THR  <- tr$graph_threshold
stopifnot("graph_threshold must be 0.30 at the operative rung" =
            isTRUE(all.equal(THR, 0.30)))

AB <- readRDS(file.path(OUT, sprintf("phase2_abortB_top%d_t%03d.rds",
                                     TOPK, round(THR * 100))))
stopifnot("abort B' must be CLEAR" = identical(AB$verdict, "CLEAR"))
RSTAR <- AB$rstar
message(sprintf("abort B': K %d | frac_far %.4f | far %g | floor %.6f | r* %.6g",
                AB$K, AB$frac_far, AB$far, AB$epsilon_floor, RSTAR))

# ---------------------------------------------------- the same query union ---
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L, nrow(fr$working) == 151L)
IDS <- c(san$sample_id, fr$working$sample_id)

pull  <- readRDS("output/Objects/family_O_pull_top2000.rds")
stopifnot(setequal(pull$res$sample_id, IDS))
pulls <- o_pull_topk(pull, TOPK)
names(pulls) <- vapply(pulls, function(p) p$sample_id, character(1))
pulls <- pulls[IDS]
VALID <- tr$seq_filter
q <- sort(unique(unlist(lapply(pulls, function(p) p$seqs), use.names = FALSE)))
q <- q[grepl(VALID, q)]
message(sprintf("query union: %s unique sequences (abort B' reference had %s nodes)",
                format(length(q), big.mark = ","),
                format(length(AB$membership), big.mark = ",")))

# ------------------------------------------- rebuild the all-data reference ---
message("building the all-data t030 reference (once) ...")
t0  <- proc.time()[3]
ref <- build_fold_reference(q, threshold = THR, rstar = RSTAR, seed = SEED)
message(sprintf("  %s nodes | %s edges | K %s | K_giant %s | m %.3f | %.1f min",
                format(ref$n_nodes, big.mark = ","),
                format(ref$n_edges, big.mark = ","),
                format(ref$K, big.mark = ","), format(ref$K_giant, big.mark = ","),
                ref$m, (proc.time()[3] - t0) / 60))

# ------------------------------------------------- the correctness check -----
chk <- list(
  n_nodes   = ref$n_nodes == length(AB$membership),
  K         = ref$K == AB$K,
  K_giant   = ref$K_giant == AB$K_giant,
  far       = isTRUE(all.equal(ref$far, AB$far)),
  frac_far  = isTRUE(all.equal(round(ref$frac_far, 4), round(AB$frac_far, 4))),
  m         = isTRUE(all.equal(round(ref$m, 3), round(AB$m, 3))))
cat("\n---- free correctness check against abort B' ----\n")
for (nm in names(chk))
  cat(sprintf("  %-9s %s\n", nm, if (chk[[nm]]) "AGREES" else "DISAGREES"))
if (!all(unlist(chk)))
  stop("the rebuilt all-data reference does not reproduce abort B'. ",
       "One of the two builds is not reproducible; O_land does not run.")

# -------------------------------------------------------- derive epsilon -----
v     <- as.numeric(ref$C)
vals  <- sort(unique(v))
pos   <- v[v > 0]
medp  <- stats::median(pos)
EPS   <- 0.05 * medp
guard <- max(v) / 700

cat("\n---- epsilon, fixed once and never re-derived per fold ----\n")
cat(sprintf("  cost value set            %s\n", paste(vals, collapse = ", ")))
cat(sprintf("  max(C)                    %g\n", max(v)))
cat(sprintf("  median FINITE cost        %g\n", stats::median(v[v < max(v)])))
cat(sprintf("  median POSITIVE cost      %g   <- the derivation uses this\n", medp))
cat(sprintf("  epsilon = 0.05 * med pos  %.4f\n", EPS))
cat(sprintf("  underflow guard max(C)/700 %.6f\n", guard))
cat(sprintf("  frac_far                  %.4f\n", ref$frac_far))
stopifnot("epsilon must clear the Sinkhorn underflow guard" = EPS >= guard)
stopifnot("abort B' floor must agree" =
            isTRUE(all.equal(round(guard, 5), round(AB$epsilon_floor, 5))))
cat("  epsilon clears the guard.\n")

saveRDS(list(epsilon = EPS, med_positive = medp, max_cost = max(v),
             value_set = vals, guard = guard, frac_far = ref$frac_far,
             K = ref$K, K_giant = ref$K_giant, m = ref$m,
             n_nodes = ref$n_nodes, n_edges = ref$n_edges,
             rstar = RSTAR, threshold = THR, top_k = TOPK,
             derivation = "0.05 * median positive coarse cost, all-data t030 reference",
             checks = chk),
        "output/Objects/o_land_epsilon.rds")
cat("\nwrote output/Objects/o_land_epsilon.rds\n")
flush(stdout())
