#!/usr/bin/env Rscript
# =============================================================================
# 29_phase2_aborts.R -- Phase 2, step 0.  THE TWO ABORT GATES.
#
# These run BEFORE any family O infrastructure is written.  Both can kill
# Phase 2, and the point of running them first is that they cost under an hour
# where Phase 2 proper costs ~3 h for O_self stage 1 alone.
#
#   ABORT A (G4) -- reference build time.
#     Build one reference from the union at threshold 0.2 and time it.
#     If a per-fold build exceeds ~25 min, top_k drops 2000 -> 1000 and the
#     thinner reference is recorded.
#
#   ABORT B (G5) -- does the coarse cost contain any geometry?
#     Partition the reference at r* to land K ~ 2000, run
#     compute_graph_distances(coarse = TRUE), and report
#     mean(C == 2 * max(finite)).
#     IF THAT FRACTION EXCEEDS 0.5, PHASE 2 DOES NOT RUN.  The cost is then
#     mostly a constant, the Sinkhorn kernel is near-constant off-diagonal,
#     and "repertoire Wasserstein distance" collapses to a rescaled total
#     variation distance on clonotype frequencies.  Stated as an abort
#     condition in the plan, before any number existed.
#
# Recipe, all of it pre-registered in the plan and none of it chosen here:
#   top_k 2000 (not the frozen ESM 1000: that number makes a PER-PATIENT
#     vector depth-invariant and says nothing about reference richness; at
#     1000 the measured mass coverage was 3.6%)
#   collapse by amino_acid ALONE, filter_v = FALSE
#     build_reference_graph() is broken with filter_v = TRUE for this use:
#     transport.R:196 matches on sequence while nodes are (seq, v) pairs, so
#     map_repertoire_distribution() sends all of a sequence's mass to one
#     arbitrary V-gene node.  T and N use (amino_acid, v); O uses amino_acid.
#   threshold 0.20, not the package default 0.10 (312-node giant component out
#     of 40,000: no graph in the graph distance) and not the repo's 0.30
#     (~1e8 edges at this size)
#   weight_mode "binary", so compute_graph_distances()'s 1/weight edge length
#     is 1 and the geodesic is hop count -- comparable to family N's choice
#   Layer 1 rarefaction to 20,000 templates via immNephila::rarefy_counts(),
#     never the repo's rarefy_vec() copies (length-`total` index pool)
#
# Usage: Rscript scripts/29_phase2_aborts.R build   # union + reference, timed
#        Rscript scripts/29_phase2_aborts.R abort    # partition + coarse cost
#        TOPK=1000 ... to re-run abort A with the thinner reference
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(parallel)
  library(igraph); library(immApex); library(immNephila)
})

STAGE <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(STAGE) || !STAGE %in% c("union", "build", "abort"))
  stop("usage: 29_phase2_aborts.R {union|build|abort}")

TOPK   <- as.integer(Sys.getenv("TOPK", "2000"))
DEPTH  <- 20000L          # Layer 1
THR    <- as.numeric(Sys.getenv("THR", "0.20"))   # reference graph
MARGIN <- as.numeric(Sys.getenv("MARGIN", "3"))   # required K_giant / n_other
SEED   <- 42L
K_WANT <- 2000L           # target community count, P2.3
K_TOL  <- c(1600L, 2600L)
K_HARD <- 5000L           # stopifnot in the plan -- recorded, and reported
                          # when violated, never used to halt: whether the
                          # reference's component count exceeds it is one of
                          # the things these gates exist to measure.
K_DENSE <- 20000L         # how large a K this machine will materialise a
                          # dense cost for, purely to verify the closed form
                          # against the package (20000^2 * 8 = 3.0 GB)
OUT    <- "output/Summaries/Gates"
TOPK_MAX <- 2000L   # the pull depth; TOPK <= TOPK_MAX is a prefix of it
NTEST  <- suppressWarnings(as.integer(Sys.getenv("NTEST", "")))
SMOKE  <- !is.na(NTEST) && NTEST > 0L
SUF    <- if (SMOKE) sprintf("_NTEST%d", NTEST) else ""
THRTAG <- sprintf("_t%03d", round(THR * 100))
REF    <- sprintf("output/Objects/family_O_ref_alldata_top%d%s%s.rds",
                  TOPK, THRTAG, SUF)
PULL   <- sprintf("output/Objects/family_O_pull_top%d%s.rds", TOPK_MAX, SUF)
USZ    <- file.path("output/Summaries/Gates",
                    sprintf("phase2_union_sizes%s.csv", SUF))
if (SMOKE) { K_WANT <- 50L; K_TOL <- c(20L, 120L) }
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create("output/Objects", recursive = TRUE, showWarnings = FALSE)

say <- function(...) { message(sprintf(...)); }
VALID_AA <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"

# =============================================================== STAGE union ==
# Pull the per-patient top-TOPK_MAX once.  top_k 1000 is a PREFIX of top_k 2000
# under the fixed arrange(desc(count), amino_acid) ordering, so one pull serves
# both arms of abort A's fallback and the two union sizes are free.
if (STAGE == "union") {

say("=== union: top-%d per patient, depth %s ===",
    TOPK_MAX, format(DEPTH, big.mark = ","))

# ----------------------------------------------------------------- units ----
# Same resolution as every other arm: the 205-row gate unit.  Sanders baseline
# comes from the metadata table, never a filename pattern (01R vs R01).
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
         src = file.path("output/Objects/Processed",
                         sub("\\.gz$", ".rds", sa$file_name))),
  tibble(sample_id = sig$sample_id, cohort = "Sigdel",
         src = file.path("output/Sigdel2022/Objects/Processed",
                         paste0(sig$sample_id, "_D0_TCRB.rds")))
)
miss <- units$src[!file.exists(units$src)]
if (length(miss)) stop("missing source repertoires:\n", paste(miss, collapse = "\n"))
say("units: %d (Sanders %d, Sigdel %d)", nrow(units),
    sum(units$cohort == "Sanders"), sum(units$cohort == "Sigdel"))

# Smoke path.  NTEST units per cohort, every artifact NTEST-tagged so a smoke
# run can never be mistaken for the real one downstream.
if (SMOKE) {
  units <- units %>% group_by(cohort) %>% slice_head(n = NTEST) %>% ungroup()
  say("SMOKE TEST: %d units -> %s", nrow(units), PULL)
}

# ------------------------------------------------- per-patient top-k pull ----
# Rarefy to DEPTH, then take the top TOPK clonotypes.  Rarefaction is near
# inert for top-k SELECTION (it is close to multiplicative at high counts);
# its job is further down, in the per-patient mass vector.  It is done here
# anyway because the plan puts Layer 1 inside build_fold_reference(), and a
# reference whose recipe differs from the featurizer's is a defect waiting.
one <- function(i) {
  TOPK <- TOPK_MAX
  sid <- units$sample_id[i]
  d <- readRDS(units$src[i]) %>% as_tibble()
  if (!all(c("amino_acid", "count") %in% names(d)))
    return(tibble(sample_id = sid, status = "bad_columns"))
  d <- d %>%
    filter(!is.na(amino_acid), !is.na(count), count > 0,
           grepl(VALID_AA, amino_acid)) %>%
    group_by(amino_acid) %>% summarise(count = sum(count), .groups = "drop") %>%
    arrange(desc(count), amino_acid)          # fixed order => reproducible draw
  n_native <- nrow(d)
  tot <- sum(d$count)
  if (n_native == 0L) return(tibble(sample_id = sid, status = "empty"))
  # rarefy_counts() errors when depth > total, so equalise DOWN to DEPTH and
  # leave a shallower sample at its own depth.  Logged, not silent.
  dep <- min(DEPTH, tot)
  cnt <- immNephila::rarefy_counts(d$count, dep,
                                   seed = SEED + sum(utf8ToInt(sid)))
  d <- d[cnt > 0, ] %>% mutate(count = cnt[cnt > 0]) %>%
    arrange(desc(count), amino_acid) %>% slice_head(n = TOPK)
  tibble(sample_id = sid, cohort = units$cohort[i], status = "ok",
         templates = tot, below_depth = tot < DEPTH,
         n_clono_native = n_native, n_clono_rare = sum(cnt > 0),
         n_kept = nrow(d), seqs = list(d$amino_acid), cnts = list(d$count))
}

NC <- max(1L, min(12L, parallel::detectCores() - 2L))
say("pulling top-%d per patient on %d cores ...", TOPK, NC)
t0  <- proc.time()[3]
res <- bind_rows(mclapply(seq_len(nrow(units)), function(i)
  tryCatch(one(i), error = function(e)
    tibble(sample_id = units$sample_id[i],
           status = paste("error:", conditionMessage(e)))),
  mc.cores = NC, mc.preschedule = FALSE))
say("pull done in %.1f min", (proc.time()[3] - t0) / 60)
if (any(res$status != "ok")) {
  print(as.data.frame(res %>% filter(status != "ok") %>%
                        select(sample_id, status)))
  stop("every one of the 205 units must contribute to the reference")
}
res <- res %>% arrange(sample_id)

# -------------------------------------------------------------- the union ----
saveRDS(list(units = units, res = res,
             spec = list(top_k_max = TOPK_MAX, depth = DEPTH, seed = SEED,
                         collapse = "amino_acid", valid_aa = VALID_AA)),
        PULL)
say("wrote %s", PULL)

u_at <- function(k, ids = res$sample_id) {
  sel <- res$sample_id %in% ids
  dplyr::n_distinct(unlist(lapply(res$seqs[sel], function(z) z[seq_len(min(k, length(z)))]),
                           use.names = FALSE))
}
set.seed(SEED)
folds <- lapply(1:5, function(b) sample(res$sample_id, ceiling(0.8 * nrow(res))))

cat("\n============ union size, the quantity abort A turns on ============\n")
cat(sprintf("%-8s %14s %14s %14s\n", "top_k", "rows", "unique, 205", "unique, 164"))
tab <- lapply(c(500L, 1000L, 2000L), function(k) {
  n_all  <- u_at(k)
  n_rows <- sum(pmin(k, res$n_kept))
  n_fold <- vapply(folds, function(f) u_at(k, f), numeric(1))
  cat(sprintf("%-8d %14s %14s %14s\n", k,
              format(n_rows, big.mark = ","), format(n_all, big.mark = ","),
              format(round(median(n_fold)), big.mark = ",")))
  flush(stdout())
  tibble(top_k = k, n_rows = n_rows, n_unique_all = n_all,
         n_unique_fold = median(n_fold), pct_unique = 100 * n_all / n_rows)
}) %>% bind_rows()
write_csv(tab, USZ)

cat("\nThe plan assumed 164 x 2000 -> ~150k unique (46% unique).  P2.1's own\n")
cat("measurements say 85-92% unique at top-1000 and top-5000, so that figure\n")
cat("was an underestimate.  Abort A is read against the MEASURED union.\n")
cat(sprintf("\nmeasured cost basis: 58.9 s at 40,000 sequences, threshold 0.20,\n"))
cat("filter_v = FALSE.  n^2 projection for each top_k, per fold:\n")
for (r in seq_len(nrow(tab)))
  cat(sprintf("  top_k %-5d  %s unique  ->  %.1f min projected\n",
              tab$top_k[r], format(round(tab$n_unique_fold[r]), big.mark = ","),
              58.9 * (tab$n_unique_fold[r] / 40000)^2 / 60))
cat(sprintf("\nwrote %s\n", USZ))
flush(stdout())
}

# ============================================================== STAGE build ==
if (STAGE == "build") {

if (!file.exists(PULL)) stop("run the union stage first: ", PULL, " is missing")
pl  <- readRDS(PULL)
res <- pl$res
stopifnot(TOPK <= pl$spec$top_k_max)
say("=== abort A: reference build, top_k %d, threshold %.2f ===", TOPK, THR)

cohort_df <- tibble(
  sample_id = rep(res$sample_id, pmin(TOPK, res$n_kept)),
  cdr3_aa   = unlist(lapply(res$seqs, function(z) z[seq_len(min(TOPK, length(z)))]),
                     use.names = FALSE),
  count     = unlist(lapply(res$cnts, function(z) z[seq_len(min(TOPK, length(z)))]),
                     use.names = FALSE)
)
n_rows <- nrow(cohort_df)
n_uniq <- dplyr::n_distinct(cohort_df$cdr3_aa)
say("union: %s rows -> %s unique sequences (%.1f%% unique)",
    format(n_rows, big.mark = ","), format(n_uniq, big.mark = ","),
    100 * n_uniq / n_rows)
fold_u <- read_csv(USZ, show_col_types = FALSE) %>%
  filter(top_k == TOPK) %>% pull(n_unique_fold)
if (!length(fold_u)) fold_u <- n_uniq

# ------------------------------------------------ abort A: the timed build ---
say("building the reference graph on %s unique sequences ...",
    format(n_uniq, big.mark = ","))
gc(verbose = FALSE)
tA <- proc.time()[3]
g  <- immNephila::build_reference_graph(
        as.data.frame(cohort_df),
        seq_col = "cdr3_aa", sample_col = "sample_id", count_col = "count",
        method = "normalized_levenshtein", threshold = THR,
        weight_mode = "binary", filter_v = FALSE, verbose = TRUE)
secs_A <- unname(proc.time()[3] - tA)
say("reference built in %.1f min (%.0f s)", secs_A / 60, secs_A)

nn <- igraph::vcount(g); ne <- igraph::ecount(g)
deg <- igraph::degree(g)
cmp <- igraph::components(g)
say("reference: %s nodes, %s edges, mean degree %.1f",
    format(nn, big.mark = ","), format(ne, big.mark = ","), mean(deg))
say("isolated %s (%.1f%%) | components %s | giant %s (%.1f%%)",
    format(sum(deg == 0), big.mark = ","), 100 * mean(deg == 0),
    format(cmp$no, big.mark = ","), format(max(cmp$csize), big.mark = ","),
    100 * max(cmp$csize) / nn)

# A fold is a strict subset, so the all-data build time is already an upper
# bound on every fold build.  The n^2 scaling to the median fold union is
# reported beside it, not instead of it.
secs_fold <- secs_A * (fold_u[1] / n_uniq)^2

saveRDS(list(
  graph = g,
  units = res %>% select(-seqs, -cnts),
  spec  = list(top_k = TOPK, depth = DEPTH, threshold = THR,
               method = "normalized_levenshtein", weight_mode = "binary",
               filter_v = FALSE, collapse = "amino_acid", seed = SEED,
               immNephila = as.character(utils::packageVersion("immNephila")),
               immApex = as.character(utils::packageVersion("immApex"))),
  union = list(n_rows = n_rows, n_unique = n_uniq, fold_unique = fold_u[1]),
  build = list(secs = secs_A, n_nodes = nn, n_edges = ne,
               mean_degree = mean(deg), n_isolated = sum(deg == 0),
               n_components = cmp$no, giant = max(cmp$csize),
               secs_fold_n2 = secs_fold)
), REF)

cat("\n==================== ABORT A (G4) ====================\n")
cat(sprintf("  top_k                     %d\n", TOPK))
cat(sprintf("  union, all 205 patients   %s unique sequences\n",
            format(n_uniq, big.mark = ",")))
cat(sprintf("  union, 164-patient fold   %s unique\n",
            format(round(fold_u[1]), big.mark = ",")))
cat(sprintf("  all-data build            %.1f min  <- upper bound on any fold\n",
            secs_A / 60))
cat(sprintf("  per-fold, n^2 scaled      %.1f min\n", secs_fold / 60))
cat(sprintf("  reference                 %s nodes, %s edges, mean degree %.1f\n",
            format(nn, big.mark = ","), format(ne, big.mark = ","), mean(deg)))
cat(sprintf("  giant component           %s (%.1f%%) of %s components\n",
            format(max(cmp$csize), big.mark = ","),
            100 * max(cmp$csize) / nn, format(cmp$no, big.mark = ",")))
verdictA <- if (secs_fold / 60 <= 25) "CLEAR" else "EXCEEDS 25 min"
cat(sprintf("\n  rule: per-fold build > ~25 min  =>  top_k 2000 -> 1000\n"))
cat(sprintf("  ABORT A: %s (%.1f min per fold against the 25 min rule)\n",
            verdictA, secs_fold / 60))
cat(sprintf("\nwrote %s\n", REF))
flush(stdout())
}

# ============================================================== STAGE abort ==
if (STAGE == "abort") {

if (SMOKE) say("SMOKE TEST: %s, target K ~ %d", REF, K_WANT)
if (!file.exists(REF)) stop("run the build stage first: ", REF, " is missing")
ref <- readRDS(REF)
g   <- ref$graph
nn  <- igraph::vcount(g)
say("=== abort B: coarse cost geometry, %s-node reference ===",
    format(nn, big.mark = ","))
say("reference built in %.1f min, %s edges, %s components",
    ref$build$secs / 60, format(ref$build$n_edges, big.mark = ","),
    format(ref$build$n_components, big.mark = ","))

# ------------------------------------------------- K is floored, not tuned ---
# An isolated node is its own community under EVERY resolution, so
#     K >= number of connected components
# no matter what r* is.  The plan's "choose r* to land K ~ 2000" and its
# stopifnot(K <= 5000) are therefore reachable only if the reference has fewer
# than ~2000 components.  Whether it does is a fact about the reference that
# has to be measured, not a tuning target.
probe <- function(r) {
  t0 <- proc.time()[3]
  cm <- immNephila::detect_communities(g, method = "leiden", resolution = r,
                                       objective = "cpm", n_iterations = 10,
                                       seed = SEED)
  s <- unname(proc.time()[3] - t0)
  say("  res %-10.6g K %-9s (%.0f s)", r, format(cm$n_communities,
                                                 big.mark = ","), s)
  list(r = r, K = cm$n_communities, mem = cm$membership, secs = s)
}
Kof <- function(z) vapply(z, function(q) q$K, 1)
Rof <- function(z) vapply(z, function(q) q$r, 1)

# PRE-REGISTERED RULE (frozen_spec.transport.r_star_rule, 2026-11-23):
#   smallest CPM resolution with K_giant >= MARGIN * n_other, subject to
#   K <= K_HARD.  The margin is 3 rather than the bare 1 + sqrt(2) = 2.414 so
#   the gate is not decided inside the component projection's own uncertainty.
#
# frac_far = 1 - m^2/(m+1)^2 with m = K_giant / n_other, scale-free in n_other,
# so the rule is equivalent to a bound on the component count:
#   feasible  <=>  n_other <= K_HARD / (1 + MARGIN)
# which is checkable before any partition is computed.
gc_fine  <- igraph::components(g)
giant_id <- which.max(gc_fine$csize)
in_giant <- gc_fine$membership == giant_id
G_nodes  <- max(gc_fine$csize)
n_other_floor <- gc_fine$no - 1L           # >= one community per island
comp_limit    <- floor(K_HARD / (1 + MARGIN))
say("components %s | giant %s (%.1f%%) | n_other floor %s | limit %s",
    format(gc_fine$no, big.mark = ","), format(G_nodes, big.mark = ","),
    100 * G_nodes / nn, format(n_other_floor, big.mark = ","),
    format(comp_limit, big.mark = ","))
feasible_by_count <- n_other_floor <= comp_limit
say("component-count form of abort B: %s",
    if (feasible_by_count) "FEASIBLE, searching for r*" else
      sprintf("INFEASIBLE (%s > %s), no partition can clear it",
              format(n_other_floor, big.mark = ","),
              format(comp_limit, big.mark = ",")))

kg_of <- function(mem) {
  cm <- match(mem, sort(unique(mem)))
  length(unique(cm[in_giant]))
}
lad  <- list()
best <- NULL; floored <- !feasible_by_count
compliant <- function(z) z$m >= MARGIN && z$K <= K_HARD
shot <- function(r) {
  pr <- probe(r); pr$K_giant <- kg_of(pr$mem); pr$n_other <- pr$K - pr$K_giant
  pr$m <- pr$K_giant / max(1, pr$n_other)
  say("    K_giant %-8s n_other %-8s m %.4f  %s",
      format(pr$K_giant, big.mark = ","), format(pr$n_other, big.mark = ","),
      pr$m, if (compliant(pr)) "<- COMPLIES"
            else if (pr$K > K_HARD) "(over the K cap)"
            else "(m below the margin)")
  lad[[length(lad) + 1]] <<- pr
  pr
}
if (feasible_by_count) {
  # m and K both rise monotonically with r, so the compliant set is an interval
  # [r_m, r_K]: r_m where m first reaches MARGIN, r_K where K last sits under
  # the cap.  The spec asks for the SMALLEST compliant r, so bisect for r_m and
  # then check the cap there.  A geometric ladder alone is far too coarse --
  # at top_k 1000 it stepped over the window, reaching m = 2.9952 at r = 1e-4
  # and K = 5,569 at r = 1e-3.
  LAD <- c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 5e-1)
  lo <- NULL; hi <- NULL
  for (r in LAD) {
    pr <- shot(r)
    if (pr$m >= MARGIN) { hi <- pr; break }
    lo <- pr
  }
  if (is.null(hi)) {
    say("m never reaches %.2f across the ladder; no compliant r* exists", MARGIN)
  } else {
    # Bisect on log r for the smallest r with m >= MARGIN.  Tolerance is a
    # factor of 1.05 in r, well inside what moves the verdict.
    if (!is.null(lo)) {
      while (log(hi$r / lo$r) > log(1.05)) {
        pr <- shot(exp((log(lo$r) + log(hi$r)) / 2))
        if (pr$m >= MARGIN) hi <- pr else lo <- pr
      }
    }
    if (compliant(hi)) {
      best <- hi
      say("compliant r* found: m %.4f >= %.2f and K %s <= %s",
          hi$m, MARGIN, format(hi$K, big.mark = ","),
          format(K_HARD, big.mark = ","))
    } else {
      say("smallest r* meeting the margin has K = %s, OVER the %s cap",
          format(hi$K, big.mark = ","), format(K_HARD, big.mark = ","))
      say("the compliant interval is empty: m >= %.2f and K <= %s cannot hold",
          MARGIN, format(K_HARD, big.mark = ","))
    }
  }
}
if (is.null(best)) {
  floored <- TRUE
  # No partition satisfies the pre-registered rule.  Report on the probe with
  # the largest m that still respects the cap, so the reported frac_far is the
  # best an ADMISSIBLE partition reaches; if none respects the cap, say so.
  ok <- Filter(function(z) z$K <= K_HARD, lad)
  best <- if (length(ok)) ok[[which.max(vapply(ok, function(z) z$m, 1))]]
          else lad[[which.min(vapply(lad, function(z) z$K, 1))]]
  best$cap_violated <- best$K > K_HARD
  say("NO COMPLIANT r*. Reporting the best admissible probe: m %.4f, K %s%s",
      best$m, format(best$K, big.mark = ","),
      if (isTRUE(best$cap_violated)) " (NO probe respected the cap)" else "")
} else best$cap_violated <- FALSE

rstar <- best$r; mem <- best$mem; K <- best$K
K_floor <- gc_fine$no
say("r* = %.6g  ->  K = %s  (K_giant %s, n_other %s, m %.2f, %d probes)",
    rstar, format(K, big.mark = ","), format(best$K_giant, big.mark = ","),
    format(best$n_other, big.mark = ","), best$m, length(lad))
stopifnot("K cannot fall below the component count" = K >= K_floor)

sz <- as.integer(table(mem))
say("community size: min %d  median %.0f  max %s  | singletons %s",
    min(sz), median(sz), format(max(sz), big.mark = ","),
    format(sum(sz == 1), big.mark = ","))

# ---------------------------------------------- abort B: the coarse cost ----
# The coarse graph: one node per community, one edge per community pair joined
# by at least one fine edge.  compute_graph_distances(coarse = TRUE) replaces
# every infinite entry with 2 * max(finite), so the pre-registered statistic
#     mean(C == 2 * max(finite))
# is EXACTLY the fraction of ordered community pairs lying in different coarse
# components, which is  1 - sum(csize^2) / K^2.  Computed from the component
# structure so it is available at any K, then verified against the package's
# own matrix whenever K is small enough to materialise one.
cm_map <- match(mem, sort(unique(mem)))
el     <- igraph::as_edgelist(g, names = FALSE)
ci     <- cm_map[el[, 1]]; cj <- cm_map[el[, 2]]
inter  <- ci != cj
cg     <- igraph::make_empty_graph(K, directed = FALSE)
if (any(inter)) {
  ce <- unique(cbind(pmin(ci[inter], cj[inter]), pmax(ci[inter], cj[inter])))
  cg <- igraph::add_edges(cg, as.vector(t(ce)))
}
ccmp <- igraph::components(cg)
csz  <- as.numeric(ccmp$csize)
Kd   <- as.numeric(K)
n_far        <- Kd^2 - sum(csz^2)
frac_far     <- n_far / Kd^2
frac_far_off <- n_far / (Kd^2 - Kd)
say("coarse graph: %s components, giant %s, %s inter-community edges",
    format(ccmp$no, big.mark = ","), format(max(ccmp$csize), big.mark = ","),
    format(if (any(inter)) nrow(ce) else 0L, big.mark = ","))

# Verification against the package, when the dense cost fits.
ver <- sprintf("not attempted (K = %s exceeds the %s dense-cost limit)",
               format(K, big.mark = ","), format(K_DENSE, big.mark = ","))
fin_sum <- NULL; far <- NA_real_; eps_floor <- NA_real_
if (K <= K_DENSE) {
  say("materialising the dense coarse cost at K = %s ...",
      format(K, big.mark = ","))
  t0 <- proc.time()[3]
  C  <- immNephila::compute_graph_distances(g, coarse = TRUE, membership = mem)
  say("coarse cost in %.0f s", proc.time()[3] - t0)
  stopifnot(dim(C) == c(K, K))
  far  <- max(C)
  fin  <- C[C != far]
  n_pk <- sum(C == far)
  ver  <- if (identical(as.numeric(n_pk), n_far))
            sprintf("CONFIRMED (%s far entries, both routes agree)",
                    format(n_pk, big.mark = ","))
          else sprintf("MISMATCH: package %s, component structure %s",
                       format(n_pk, big.mark = ","),
                       format(n_far, big.mark = ","))
  if (length(fin)) fin_sum <- c(min = min(fin), med = median(fin),
                                max = max(fin))
  eps_floor <- far / 700
  rm(C); gc(verbose = FALSE)
}

# ------------------------- what the statistic is, exactly, and why it is ----
# A community never spans two fine components, and the communities of a
# CONNECTED fine subgraph always form a connected coarse graph: any fine path
# from a node of A to a node of B visits a sequence of communities, and
# consecutive ones are joined by a fine edge, hence by a coarse edge.  So
# coarse components and fine components are in bijection, and
#
#     mean(C == 2 * max(finite))  =  1 - sum_c (K_c)^2 / K^2
#
# where K_c is the number of communities inside fine component c.  The
# statistic is therefore a measure of the reference graph's FRAGMENTATION, and
# restricted to the giant component alone it is identically 0 -- by the
# argument above, not by measurement.  That makes a giant-component-only
# variant vacuous rather than a rescue, which is worth saying plainly before
# anyone proposes it.
#
# The consequence that matters: to get the statistic below 0.5 you need
#     K_giant^2 > 0.5 * K^2   <=>   K_giant > 2.414 * n_other
# where n_other counts the communities outside the giant component (one per
# isolated node).  That is a requirement on the PARTITION being fine enough,
# and it runs directly against the plan's K ~ 2000 target.
bijection <- identical(as.integer(ccmp$no),
                       as.integer(ref$build$n_components))
K_giant  <- best$K_giant
n_other  <- best$n_other
K_needed <- ceiling((1 + sqrt(2)) * n_other)   # K_giant > 2.414 * n_other
m_reached <- best$m

# ------------------------------- the best value any admissible partition ----
# frac_far = 1 - (K_giant^2 + n_other) / (K_giant + n_other)^2 falls
# monotonically in K_giant, so under a cap K <= Kc the best achievable value is
# at K_giant = Kc - n_other.  No search needed, and it separates "this fails"
# from "this fails at the partition I happened to pick".
#
# The trade-off that makes this the real finding: driving K_giant up is exactly
# abandoning the abstraction.  A giant of G nodes cut into K_giant communities
# has mean community size G / K_giant, and the dense cost is K^2 * 8 bytes --
# the quantity coarse = TRUE existed to avoid.
best_frac <- function(Kc) {
  if (Kc <= n_other) return(NA_real_)
  Kg <- Kc - n_other
  1 - (Kg^2 + n_other) / Kc^2
}
need_Kg  <- ceiling((1 + sqrt(2)) * n_other)   # K_giant > 2.414 * n_other
G_nodes  <- max(gc_fine$csize)
caps     <- c(5000, 20000, 50000)
cap_tab  <- lapply(caps, function(Kc) {
  bf <- best_frac(Kc)
  tibble(K_cap = Kc, feasible = Kc >= K_floor, best_frac_far = bf,
         K_giant_at_best = if (Kc > n_other) Kc - n_other else NA_real_,
         mean_comm_size = if (Kc > n_other) G_nodes / (Kc - n_other) else NA_real_,
         dense_cost_GB = Kc^2 * 8 / 2^30)
}) %>% bind_rows()

cat("\n==================== ABORT B (G5) ====================\n")
cat(sprintf("  reference         %s nodes, %s edges, threshold %.2f, top_k %d\n",
            format(nn, big.mark = ","),
            format(ref$build$n_edges, big.mark = ","),
            ref$spec$threshold, ref$spec$top_k))
cat(sprintf("  isolated nodes    %s (%.1f%%) | fine components %s\n",
            format(ref$build$n_isolated, big.mark = ","),
            100 * ref$build$n_isolated / nn,
            format(ref$build$n_components, big.mark = ",")))
cat(sprintf("  K floor           %s  (one community per component, any r)%s\n",
            format(K_floor, big.mark = ","),
            if (K_floor > K_HARD) "  <- VIOLATES stopifnot(K <= 5000)" else ""))
cat(sprintf("  r*                %.6g  ->  K = %s%s\n", rstar,
            format(K, big.mark = ","),
            if (floored) "   <- NO COMPLIANT r* EXISTS" else ""))
cat(sprintf("  rule              K_giant >= %.1f x n_other, K <= %s\n",
            MARGIN, format(K_HARD, big.mark = ",")))
cat(sprintf("  m reached         %.4f  (K_giant %s / n_other %s)%s\n",
            m_reached, format(K_giant, big.mark = ","),
            format(n_other, big.mark = ","),
            if (m_reached >= MARGIN && K <= K_HARD) "  <- complies"
            else if (K > K_HARD) sprintf("  <- K %s OVER the %s cap",
                                         format(K, big.mark = ","),
                                         format(K_HARD, big.mark = ","))
            else "  <- m BELOW the margin"))
cat(sprintf("  component form    n_other floor %s vs limit %s -> %s\n",
            format(n_other_floor, big.mark = ","),
            format(comp_limit, big.mark = ","),
            if (feasible_by_count) "FEASIBLE" else "INFEASIBLE"))
cat(sprintf("  mean comm size    %.1f nodes in the giant\n",
            G_nodes / max(1, K_giant)))
cat(sprintf("  closed form check 1 - m^2/(m+1)^2 = %.4f vs measured %.4f\n",
            1 - m_reached^2 / (m_reached + 1)^2, frac_far))
cat(sprintf("  coarse components %s (giant %s of %s communities)\n",
            format(ccmp$no, big.mark = ","),
            format(max(ccmp$csize), big.mark = ","),
            format(K, big.mark = ",")))
cat(sprintf("  verification      %s\n", ver))
if (!is.null(fin_sum))
  cat(sprintf("  finite distances  min %.3f  median %.3f  max %.3f | far %.3f\n",
              fin_sum[["min"]], fin_sum[["med"]], fin_sum[["max"]], far))
if (is.finite(eps_floor))
  cat(sprintf("  epsilon floor     max(C)/700 = %.4f\n", eps_floor))
cat(sprintf("\n  mean(C == 2*max(finite))        %.4f   <- the pre-registered stat\n",
            frac_far))
cat(sprintf("  same, off-diagonal only         %.4f\n", frac_far_off))
cat(sprintf("  closed form                     1 - sum_c K_c^2 / K^2, and\n"))
cat(sprintf("    coarse components == fine components   %s\n",
            if (bijection) "CONFIRMED (the bijection holds)" else "FALSE"))
cat(sprintf("    communities in the giant component     %s\n",
            format(K_giant, big.mark = ",")))
cat(sprintf("    communities elsewhere (one per island) %s\n",
            format(n_other, big.mark = ",")))
cat(sprintf("    to clear 0.5 the giant would need      > %s communities\n",
            format(K_needed, big.mark = ",")))
cat(sprintf("    giant component holds                  %s nodes\n",
            format(max(gc_fine$csize), big.mark = ",")))
cat(sprintf("    => mean community size needed          %.1f nodes\n",
            G_nodes / max(1, K_needed)))
cat("\n  best frac_far any admissible partition reaches, by cap on K:\n")
cat(sprintf("    %-9s %-9s %-10s %-9s %-11s %s\n", "K cap", "feasible",
            "best frac", "K_giant", "mean size", "dense cost"))
for (r in seq_len(nrow(cap_tab)))
  cat(sprintf("    %-9s %-9s %-10s %-9s %-11s %.2f GB\n",
              format(cap_tab$K_cap[r], big.mark = ","),
              if (cap_tab$feasible[r]) "yes" else "NO (K floor)",
              if (is.na(cap_tab$best_frac_far[r])) "-"
                else sprintf("%.4f", cap_tab$best_frac_far[r]),
              if (is.na(cap_tab$K_giant_at_best[r])) "-"
                else format(round(cap_tab$K_giant_at_best[r]), big.mark = ","),
              if (is.na(cap_tab$mean_comm_size[r])) "-"
                else sprintf("%.1f nodes", cap_tab$mean_comm_size[r]),
              cap_tab$dense_cost_GB[r]))
cat("  A cap that clears 0.5 only by driving mean community size toward 1 has\n")
cat("  abandoned the abstraction: coarse = TRUE exists to avoid that dense cost.\n")
rule_ok  <- !floored && !isTRUE(best$cap_violated)
verdictB <- if (!rule_ok) "PHASE 2 DOES NOT RUN (no compliant r*)"
            else if (frac_far > 0.5) "PHASE 2 DOES NOT RUN"
            else "CLEAR"
cat(sprintf("\n  rule: fraction > 0.5  =>  the cost carries no geometry\n"))
cat(sprintf("  ABORT B: %s (frac_far %.4f against the 0.50 rule)\n",
            verdictB, frac_far))
if (!rule_ok) {
  cat("\n  The 0.50 comparison above is NOT the verdict: no resolution satisfies\n")
  cat(sprintf("  the pre-registered rule (K_giant >= %.1f x n_other, K <= %s), and\n",
              MARGIN, format(K_HARD, big.mark = ",")))
  cat("  the pre-registration states that abort B then fails. A frac_far read off\n")
  cat("  a partition that breaks the cap is not an admissible measurement.\n")
}
if (rule_ok && frac_far > 0.5) {
  cat("\n  The cost is mostly a constant.  The Sinkhorn kernel is near-constant\n")
  cat("  off-diagonal, so the transport distance collapses to a rescaled total\n")
  cat("  variation distance on clonotype frequencies -- a quantity that needs\n")
  cat("  no graph and no reference, and that family D already measures.\n")
  cat("  Pre-registered as an abort, so it is an abort.\n")
  cat("\n  And it is not a tuning failure.  Restricted to the connected part the\n")
  cat("  statistic is identically 0 by construction, so the number above is a\n")
  cat("  measure of how fragmented the reference is, nothing else.  Clearing\n")
  cat(sprintf("  0.5 would need the giant component cut into > %s communities\n",
              format(K_needed, big.mark = ",")))
  cat(sprintf("  (mean size %.1f nodes), against the plan's K ~ 2,000 target and\n",
              max(gc_fine$csize) / max(1, K_needed)))
  cat("  its stopifnot(K <= 5000).  No admissible partition clears it.\n")
}
if (floored) {
  cat("\n  Separately, and independently of the 0.5 rule: the plan's coarse\n")
  cat(sprintf("  recipe is infeasible here.  K cannot go below %s, so\n",
              format(K_floor, big.mark = ",")))
  cat("  stopifnot(K <= 5000) and the K ~ 2000 target both fail on the\n")
  cat("  reference's component structure, not on tuning.\n")
}

saveRDS(list(rstar = rstar, K = K, K_floor = K_floor, floored = floored,
             ladder = lapply(lad, function(z) z[c("r", "K", "secs")]),
             sizes = sz, membership = mem,
             far = far, n_far = n_far, frac_far = frac_far,
             frac_far_offdiag = frac_far_off, verification = ver,
             coarse_components = ccmp$no, coarse_giant = max(ccmp$csize),
             finite_summary = fin_sum, epsilon_floor = eps_floor,
             bijection_holds = bijection, K_giant = K_giant, m = m_reached,
             rule_satisfied = rule_ok, cap_violated = isTRUE(best$cap_violated),
             margin_required = MARGIN, threshold = THR,
             n_other_floor = n_other_floor, component_limit = comp_limit,
             feasible_by_count = feasible_by_count,
             admissible_bounds = cap_tab, giant_component_nodes = G_nodes,
             n_other = n_other, K_giant_needed_to_clear = K_needed,
             giant_nodes = max(gc_fine$csize),
             verdict = verdictB),
        file.path(OUT, sprintf("phase2_abortB_top%d%s%s.rds", TOPK, THRTAG, SUF)))
cat(sprintf("\nwrote %s\n",
            file.path(OUT, sprintf("phase2_abortB_top%d%s%s.rds", TOPK, THRTAG, SUF))))
flush(stdout())
}
