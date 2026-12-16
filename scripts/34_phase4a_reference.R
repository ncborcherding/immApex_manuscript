#!/usr/bin/env Rscript
# =============================================================================
# 34_phase4a_reference.R -- Phase 4a, the reference decision, BEFORE any
# outcome number exists.
#
# Pre-registered 2026-11-24 in output/Summaries/Design/PREREG_PHASE4A.md.
# This script applies the rule in that document's section 3.1 and fills its
# addendum. It computes NO outcome association of any kind: the only labels it
# touches are used to count units, never to score a feature.
#
# The rule, restated so the code and the spec cannot drift:
#   admissible = median mass_unmatched <= 0.25 at BOTH timepoints
#                AND frac_far <= 0.50
#   both admissible  -> candidate (ii), for symmetry between the two
#                       timepoints being transported
#   one admissible   -> that one
#   neither          -> the arm does not run; Phase 4a reports a measured
#                       impossibility, as 4c does
#
# Why the Sigdel sequences are in BOTH candidates: Phase 3 measured a
# Sanders-only reference at frac_far 0.7558, INADMISSIBLE. Re-tuning r* or
# lowering the threshold to rescue it is banned as a post-hoc cascade (G24).
#
# Usage: Rscript scripts/34_phase4a_reference.R {pull|nb|measure}
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(parallel)
  library(igraph); library(immApex); library(immNephila)
})

source("R/core/family_O.R")

STAGE <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(STAGE) || !STAGE %in% c("pull", "nb", "measure"))
  stop("usage: 34_phase4a_reference.R {pull|nb|measure}")

TOPK_MAX <- 2000L
TOPK     <- 500L
DEPTH    <- 20000L
THR      <- 0.30      # reference graph, frozen_spec.transport
PTHR     <- 0.20      # projection, decoupled
RSTAR    <- 2.05353e-4
SEED     <- 42L
VALID_AA <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
OUT      <- "output/Summaries/Gates"
PULL4A   <- "output/Objects/family_O_pull_phase4a_top2000.rds"
NB4A     <- sprintf("output/Objects/family_O_nb_phase4a_top%d_p%03d.rds", TOPK, round(PTHR*100))
REF_II   <- "output/Objects/family_O_ref_phase4a_candii_t030.rds"
REF_I    <- "output/Objects/family_O_ref_phase4a_candi_t030.rds"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

# ================================================================== units ===
sm <- read_csv("output/Objects/sanders_sample_metadata_current.csv",
               show_col_types = FALSE) %>%
      filter(tissue == "PBMC", !is_event_draw, !is_off_schedule,
             timepoint %in% c(0, 3, 6))
stopifnot("Sanders PBMC slots must be 54 / 47 / 36" =
            identical(as.integer(table(sm$timepoint)), c(54L, 47L, 36L)))
sm <- sm %>%
  mutate(unit_id = ifelse(timepoint == 0, sample_id,
                          sprintf("%s@%d", sample_id, as.integer(timepoint))),
         src = file.path("output/Objects/Processed",
                         sub("\\.gz$", ".rds", file_name)))
stopifnot("every Sanders source repertoire must exist" = all(file.exists(sm$src)))

# =========================================================== STAGE pull =====
# The 54 tp0 draws are NOT re-pulled: they are in family_O_pull_top2000.rds
# under the plain sample_id, built with the identical recipe, and re-drawing
# them would change the gated baseline's sequences for no reason. Only the 83
# follow-up draws are pulled here.
#
# Seed deviation, recorded: the baseline pull keyed its rarefaction seed on
# sample_id alone. A follow-up draw of the same patient would then collide, so
# follow-up seeds key on unit_id, which carries the timepoint. Deterministic
# either way; the baseline entries keep the seeds they were built with.
if (STAGE == "pull") {
  fu <- sm %>% filter(timepoint > 0)
  say("=== pull: %d Sanders follow-up draws, top-%d at depth %s ===",
      nrow(fu), TOPK_MAX, format(DEPTH, big.mark = ","))

  one <- function(i) {
    uid <- fu$unit_id[i]
    d <- readRDS(fu$src[i]) %>% as_tibble()
    if (!all(c("amino_acid", "count") %in% names(d)))
      return(tibble(unit_id = uid, status = "bad_columns"))
    d <- d %>%
      filter(!is.na(amino_acid), !is.na(count), count > 0,
             grepl(VALID_AA, amino_acid)) %>%
      group_by(amino_acid) %>% summarise(count = sum(count), .groups = "drop") %>%
      arrange(desc(count), amino_acid)
    n_native <- nrow(d); tot <- sum(d$count)
    if (!n_native) return(tibble(unit_id = uid, status = "empty"))
    dep <- min(DEPTH, tot)
    cnt <- immNephila::rarefy_counts(d$count, dep,
                                     seed = SEED + sum(utf8ToInt(uid)))
    d <- d[cnt > 0, ] %>% mutate(count = cnt[cnt > 0]) %>%
      arrange(desc(count), amino_acid) %>% slice_head(n = TOPK_MAX)
    tibble(unit_id = uid, sample_id = fu$sample_id[i],
           timepoint = fu$timepoint[i], status = "ok",
           templates = tot, below_depth = tot < DEPTH,
           n_clono_native = n_native, n_clono_rare = sum(cnt > 0),
           n_kept = nrow(d), seqs = list(d$amino_acid), cnts = list(d$count))
  }
  NC <- max(1L, min(12L, detectCores() - 2L))
  t0 <- proc.time()[3]
  res <- bind_rows(mclapply(seq_len(nrow(fu)), function(i)
    tryCatch(one(i), error = function(e)
      tibble(unit_id = fu$unit_id[i],
             status = paste("error:", conditionMessage(e)))),
    mc.cores = NC, mc.preschedule = FALSE))
  say("pull done in %.1f min", (proc.time()[3] - t0) / 60)
  if (any(res$status != "ok")) {
    print(as.data.frame(res %>% filter(status != "ok")))
    stop("every follow-up draw must contribute")
  }
  res <- res %>% arrange(unit_id)
  saveRDS(list(res = res, units = fu,
               spec = list(top_k_max = TOPK_MAX, depth = DEPTH, seed = SEED,
                           seed_key = "unit_id", collapse = "amino_acid",
                           valid_aa = VALID_AA)), PULL4A)
  say("wrote %s", PULL4A)
  cat("\n---- depth by timepoint, the quantity d_log_nodes exists for ----\n")
  print(as.data.frame(res %>% group_by(timepoint) %>% summarise(
    n = n(), below_20k = sum(below_depth),
    med_templates = median(templates), med_clono_native = median(n_clono_native),
    med_kept = median(n_kept), .groups = "drop")))
  quit(save = "no")
}

# ================================================= shared: assemble pulls ====
base <- readRDS("output/Objects/family_O_pull_top2000.rds")
p4a  <- readRDS(PULL4A)
fr   <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
SIG  <- fr$working$sample_id
SAN0 <- (base$units %>% filter(cohort == "Sanders"))$sample_id
stopifnot(length(SIG) == 151L, length(SAN0) == 54L)

trim <- function(s, c0) { j <- seq_len(min(TOPK, length(s))); list(seqs = s[j], counts = c0[j]) }
pulls <- list()
for (i in seq_len(nrow(base$res)))
  pulls[[base$res$sample_id[i]]] <- trim(base$res$seqs[[i]], base$res$cnts[[i]])
for (i in seq_len(nrow(p4a$res)))
  pulls[[p4a$res$unit_id[i]]] <- trim(p4a$res$seqs[[i]], p4a$res$cnts[[i]])

FU3 <- (p4a$res %>% filter(timepoint == 3))$unit_id
FU6 <- (p4a$res %>% filter(timepoint == 6))$unit_id
stopifnot(length(FU3) == 47L, length(FU6) == 36L)

CAND_I  <- c(SIG, SAN0)                       # 205 units, already built
CAND_II <- c(SIG, SAN0, FU3, FU6)             # 288 units
ALLU    <- CAND_II                            # the query union is every draw

q <- sort(unique(unlist(lapply(pulls[ALLU], function(p) p$seqs), use.names = FALSE)))
q <- q[grepl(VALID_AA, q)]
qpos <- lapply(pulls, function(p) match(p$seqs, q))
say("query union: %s unique sequences over %d draws",
    format(length(q), big.mark = ","), length(ALLU))

# ============================================================= STAGE nb =====
if (STAGE == "nb") {
  t0 <- proc.time()[3]
  nb <- build_query_neighbourhood(q, threshold = PTHR)
  say("neighbourhood: %s edges in %.1f min",
      format(nb$n_edges, big.mark = ","), (proc.time()[3] - t0) / 60)
  saveRDS(nb, NB4A); say("wrote %s", NB4A)
  quit(save = "no")
}

# ======================================================== STAGE measure =====
nb <- readRDS(NB4A); stopifnot(nb$n == length(q))

# ---- candidate (ii): build it. candidate (i) is on disk from Phase 2/3. ----
if (!file.exists(REF_II)) {
  seqs <- sort(unique(unlist(lapply(pulls[CAND_II], function(p) p$seqs), use.names = FALSE)))
  seqs <- seqs[grepl(VALID_AA, seqs)]
  say("building candidate (ii): %s nodes ...", format(length(seqs), big.mark = ","))
  t0 <- proc.time()[3]
  r2 <- build_fold_reference(seqs, threshold = THR, rstar = RSTAR, seed = SEED)
  say("candidate (ii) built in %.1f min", (proc.time()[3] - t0) / 60)
  saveRDS(r2, REF_II)
} else r2 <- readRDS(REF_II)

# Candidate (i) is the 205-unit reference. The object on disk from
# 29_phase2_aborts.R holds the raw igraph and the build log, NOT
# build_fold_reference()'s output, so it carries no membership / C / frac_far.
# Rebuild it through the same function as candidate (ii) rather than
# reconstructing the fields by hand: the two candidates must be comparable, and
# build_fold_reference() is deterministic at seed 42.
if (!file.exists(REF_I)) {
  seqs <- sort(unique(unlist(lapply(pulls[CAND_I], function(p) p$seqs), use.names = FALSE)))
  seqs <- seqs[grepl(VALID_AA, seqs)]
  say("building candidate (i): %s nodes ...", format(length(seqs), big.mark = ","))
  t0 <- proc.time()[3]
  r1 <- build_fold_reference(seqs, threshold = THR, rstar = RSTAR, seed = SEED)
  say("candidate (i) built in %.1f min", (proc.time()[3] - t0) / 60)
  saveRDS(r1, REF_I)
} else r1 <- readRDS(REF_I)

# ---- G6 coverage, per timepoint, on each candidate ------------------------
cov_one <- function(ref, in_ref_units, label) {
  inr <- logical(length(q)); for (s in in_ref_units) inr[qpos[[s]]] <- TRUE
  stopifnot("reference node count must match the union membership" =
              sum(inr) == ref$n_nodes)
  node <- project_from_neighbourhood(nb, inr)
  mu <- function(ids) vapply(ids, function(s) {
    p <- pulls[[s]]; ni <- node[qpos[[s]]]; ok <- !is.na(ni)
    1 - sum(p$counts[ok]) / sum(p$counts)
  }, numeric(1))
  list(label = label, ref = ref, node = node, inr = inr,
       tp0 = mu(SAN0), tp3 = mu(FU3), tp6 = mu(FU6))
}
say("projecting onto candidate (i) ..."); c1 <- cov_one(r1, CAND_I,  "(i) tp0 only")
say("projecting onto candidate (ii) ..."); c2 <- cov_one(r2, CAND_II, "(ii) tp0 + follow-up")

cat("\n================ the reference decision, section 3.1 ================\n")
cat(sprintf("%-24s %10s %8s %7s %8s | %8s %8s %8s\n",
            "candidate", "nodes", "K", "m", "frac_far",
            "G6 tp0", "G6 tp3", "G6 tp6"))
rows <- list()
for (c0 in list(c1, c2)) {
  g <- c(median(c0$tp0, na.rm = TRUE), median(c0$tp3, na.rm = TRUE),
         median(c0$tp6, na.rm = TRUE))
  if (anyNA(g)) stop("a G6 coverage median is NA for ", c0$label,
                     " -- the projection failed, which is a defect, not a verdict")
  adm_far <- isTRUE(c0$ref$frac_far <= 0.50)
  adm_g6  <- isTRUE(all(g <= 0.25))
  cat(sprintf("%-24s %10s %8s %7.3f %8.4f | %8.4f %8.4f %8.4f  %s\n",
              c0$label, format(c0$ref$n_nodes, big.mark = ","),
              format(c0$ref$K, big.mark = ","), c0$ref$m, c0$ref$frac_far,
              g[1], g[2], g[3],
              if (adm_far && adm_g6) "ADMISSIBLE" else
                paste0("INADMISSIBLE (",
                       paste(c(if (!adm_far) "frac_far", if (!adm_g6) "G6"),
                             collapse = "+"), ")")))
  rows[[c0$label]] <- tibble(
    candidate = c0$label, n_nodes = c0$ref$n_nodes, K = c0$ref$K,
    K_giant = c0$ref$K_giant, n_other = c0$ref$n_other, m = c0$ref$m,
    frac_far = c0$ref$frac_far, n_components = c0$ref$n_components,
    g6_tp0 = g[1], g6_tp3 = g[2], g6_tp6 = g[3],
    admissible = adm_far && adm_g6)
}
tab <- bind_rows(rows)

adm <- tab %>% filter(admissible)
chosen <- if (nrow(adm) == 0L) NA_character_ else
          if (nrow(adm) == 2L) "(ii) tp0 + follow-up" else adm$candidate[1]
cat(sprintf("\n  -> %s\n", if (is.na(chosen))
      "NEITHER CANDIDATE IS ADMISSIBLE. Phase 4a 4a-D / 4a-X DO NOT RUN." else
      sprintf("CHOSEN: %s%s", chosen,
              if (nrow(adm) == 2L) "  (both admissible; symmetry rule)" else "")))

# ---- epsilon, fixed once, and the Sinkhorn cost measured, not guessed -----
ref <- if (identical(chosen, "(i) tp0 only")) r1 else r2
Cm  <- as.matrix(ref$C)
pos <- Cm[Cm > 0]
med_pos <- median(pos)
EPS <- 0.05 * med_pos
cat("\n================ epsilon and the Sinkhorn budget ================\n")
cat(sprintf("  coarse cost: %d distinct values %s | max %g | median positive %g\n",
            length(unique(as.vector(Cm))),
            paste(sprintf("%g", head(sort(unique(as.vector(Cm))), 8)), collapse = " "),
            max(Cm), med_pos))
cat(sprintf("  epsilon = 0.05 * median positive cost = %g | guard max(C)/700 = %g -> %s\n",
            EPS, max(Cm)/700, if (EPS >= max(Cm)/700) "OK" else "UNDERFLOW"))
stopifnot("epsilon must clear the kernel-underflow guard" = EPS >= max(Cm)/700)
cat(sprintf("  short_range_threshold = 1 (pre-registered); the default would be %g,\n", med_pos))
cat(sprintf("    which puts %.1f%% of finite-cost pairs on the short side\n",
            100 * mean(pos[pos < max(Cm)] <= med_pos)))

# one real solve, on a real pair, to size the run before committing to it
cv <- if (identical(chosen, "(i) tp0 only")) c1 else c2
mass <- function(uid) {
  p <- pulls[[uid]]; ni <- cv$node[qpos[[uid]]]; ok <- !is.na(ni)
  a <- numeric(ref$K)
  av <- tapply(p$counts[ok], ref$membership[ni[ok]], sum)
  a[as.integer(names(av))] <- as.numeric(av)
  a / sum(a)
}
sid1 <- sub("@.*", "", FU3[1])
t0 <- proc.time()[3]
lt <- immNephila::longitudinal_transport(mass(sid1), mass(FU3[1]), ref$C,
        method = "sinkhorn", epsilon = EPS, debias = TRUE,
        decompose = TRUE, short_range_threshold = 1)
el <- proc.time()[3] - t0
cat(sprintf("\n  one solve (%s tp0 -> tp3): %.1f s | converged %s | W %.4f | persist %.3f short %.3f long %.3f\n",
            sid1, el, lt$converged, lt$total_cost, lt$persistent_fraction,
            lt$short_range_fraction, lt$long_range_fraction))
cat(sprintf("  projected Sinkhorn budget: (47 + 36) x 25 folds = %d solves ~ %.1f core-hours\n",
            (47 + 36) * 25L, (47 + 36) * 25L * el / 3600))

tf <- immNephila::transport_features(lt, membership = seq_len(ref$K))
cat(sprintf("\n  transport_features() returns %d: %s\n", length(tf),
            paste(names(tf), collapse = ", ")))

write_csv(tab %>% mutate(chosen = candidate == chosen, epsilon = EPS,
                         short_range_threshold = 1, solve_secs = el),
          file.path(OUT, "phase4a_reference_decision.csv"))
saveRDS(list(tab = tab, chosen = chosen, epsilon = EPS, med_pos = med_pos,
             max_cost = max(Cm), solve_secs = el, feat_names = names(tf),
             g6 = list(cand_i = c1[c("tp0","tp3","tp6")],
                       cand_ii = c2[c("tp0","tp3","tp6")])),
        "output/Objects/phase4a_reference_decision.rds")
cat(sprintf("\nwrote %s\n     %s\n", file.path(OUT, "phase4a_reference_decision.csv"),
            "output/Objects/phase4a_reference_decision.rds"))
