#!/usr/bin/env Rscript
# =============================================================================
# 37_phase4b_reference.R -- Phase 4b, the reference abort check, BEFORE any
# outcome number exists.
#
# Pre-registered in output/Summaries/Design/PREREG_PHASE4B.md section 6.
# Computes NO outcome association. Labels are used only to count units.
#
#   abort B  frac_far = mean(C == 2*max(finite))  must be <= 0.50
#   G6       median mass_unmatched                must be <= 0.25
#
# If frac_far > 0.50 the coarse cost carries no geometry and Phase 4b does not
# run. Re-tuning r* or the threshold to rescue it is banned (G24).
#
# The all-data G6 number here will be VACUOUS, because an all-data reference
# contains every draw and each matches itself. It is reported for the record.
# The binding G6 test is per fold on held-out rows, in 38_phase4b.R.
#
# Usage: Rscript scripts/37_phase4b_reference.R {pull|nb|measure}
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(parallel)
  library(igraph); library(immApex); library(immNephila)
})
source("R/core/family_O.R")

STAGE <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(STAGE) || !STAGE %in% c("pull", "nb", "measure"))
  stop("usage: 37_phase4b_reference.R {pull|nb|measure}")

TOPK_MAX <- 2000L
TOPK     <- 500L
DEPTH    <- 20000L
THR      <- 0.30
PTHR     <- 0.20
RSTAR    <- 2.05353e-4
SEED     <- 42L
EPS      <- 0.10            # pre-registered, inherited from Phase 4a
VALID_AA <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
OUT      <- "output/Summaries/Gates"
PULL4B   <- "output/Objects/family_O_pull_phase4b_top2000.rds"
NB4B     <- sprintf("output/Objects/family_O_nb_phase4b_top%d_p%03d.rds", TOPK, round(PTHR*100))
REF4B    <- "output/Objects/family_O_ref_phase4b_t030.rds"
say <- function(...) message(sprintf(...))

# ================================================================== units ===
R  <- readRDS("output/Objects/phase4b_roster.rds")$full
bl <- read_csv("output/Sigdel2022/Summaries/sigdel_network_build_log.csv",
               show_col_types = FALSE) %>% filter(status == "built")
fu <- bl %>%
  filter(sample_id %in% R$sample_id,
         (group == "AR" & sample_tag == "AR") | (group == "STA" & sample_tag == "6M")) %>%
  transmute(sample_id, group, sample_tag,
            unit_id = sprintf("%s@fu", sample_id),
            src = processed_file)
stopifnot("one follow-up draw per Phase 4b patient" = nrow(fu) == nrow(R),
          "every Sigdel follow-up source must exist" = all(file.exists(fu$src)))

# =========================================================== STAGE pull =====
# The Sigdel D0 draws are NOT re-pulled. They are in family_O_pull_top2000.rds
# under the plain sample_id with the identical recipe, and re-drawing them would
# change the gated baseline's sequences for no reason.
# Seed deviation, same as Phase 4a: follow-up seeds key on unit_id, not
# sample_id, or a follow-up draw of the same patient would collide.
if (STAGE == "pull") {
  say("=== pull: %d Sigdel follow-up draws, top-%d at depth %s ===",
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
    cnt <- immNephila::rarefy_counts(d$count, dep, seed = SEED + sum(utf8ToInt(uid)))
    d <- d[cnt > 0, ] %>% mutate(count = cnt[cnt > 0]) %>%
      arrange(desc(count), amino_acid) %>% slice_head(n = TOPK_MAX)
    tibble(unit_id = uid, sample_id = fu$sample_id[i], group = fu$group[i],
           status = "ok", templates = tot, below_depth = tot < DEPTH,
           n_clono_native = n_native, n_clono_rare = sum(cnt > 0),
           n_kept = nrow(d), seqs = list(d$amino_acid), cnts = list(d$count))
  }
  NC <- max(1L, min(12L, detectCores() - 2L))
  t0 <- proc.time()[3]
  res <- bind_rows(mclapply(seq_len(nrow(fu)), function(i)
    tryCatch(one(i), error = function(e)
      tibble(unit_id = fu$unit_id[i], status = paste("error:", conditionMessage(e)))),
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
                           valid_aa = VALID_AA)), PULL4B)
  say("wrote %s", PULL4B)
  cat("\n---- depth of the follow-up draws, by group ----\n")
  print(as.data.frame(res %>% group_by(group) %>% summarise(
    n = n(), below_20k = sum(below_depth), med_templates = median(templates),
    med_clono_native = median(n_clono_native), med_kept = median(n_kept),
    .groups = "drop")))
  quit(save = "no")
}

# ================================================= shared: assemble pulls ====
base <- readRDS("output/Objects/family_O_pull_top2000.rds")
p4b  <- readRDS(PULL4B)
fr   <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
SIG  <- fr$working$sample_id
SAN0 <- (base$units %>% filter(cohort == "Sanders"))$sample_id
stopifnot(length(SIG) == 151L, length(SAN0) == 54L)

trim <- function(s, c0) { j <- seq_len(min(TOPK, length(s))); list(seqs = s[j], counts = c0[j]) }
pulls <- list()
for (i in seq_len(nrow(base$res)))
  pulls[[base$res$sample_id[i]]] <- trim(base$res$seqs[[i]], base$res$cnts[[i]])
for (i in seq_len(nrow(p4b$res)))
  pulls[[p4b$res$unit_id[i]]] <- trim(p4b$res$seqs[[i]], p4b$res$cnts[[i]])

D0_4B <- R$sample_id                       # 77 paired D0 draws
FU_4B <- p4b$res$unit_id                   # 77 paired follow-up draws
ALLU  <- c(SIG, SAN0, FU_4B)               # 282 units in the all-data reference
stopifnot(length(FU_4B) == 77L, all(D0_4B %in% SIG))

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
  saveRDS(nb, NB4B); say("wrote %s", NB4B)
  quit(save = "no")
}

# ======================================================== STAGE measure =====
nb <- readRDS(NB4B); stopifnot(nb$n == length(q))

if (!file.exists(REF4B)) {
  seqs <- sort(unique(unlist(lapply(pulls[ALLU], function(p) p$seqs), use.names = FALSE)))
  seqs <- seqs[grepl(VALID_AA, seqs)]
  say("building the Phase 4b all-data reference: %s nodes ...",
      format(length(seqs), big.mark = ","))
  t0 <- proc.time()[3]
  ref <- build_fold_reference(seqs, threshold = THR, rstar = RSTAR, seed = SEED)
  say("built in %.1f min", (proc.time()[3] - t0) / 60)
  saveRDS(ref, REF4B)
} else ref <- readRDS(REF4B)

inr <- logical(length(q)); for (s in ALLU) inr[qpos[[s]]] <- TRUE
stopifnot("reference node count must match the union membership" =
            sum(inr) == ref$n_nodes)
say("projecting ...")
node <- project_from_neighbourhood(nb, inr)
mu <- function(ids) vapply(ids, function(s) {
  p <- pulls[[s]]; ok <- !is.na(node[qpos[[s]]])
  1 - sum(p$counts[ok]) / sum(p$counts)
}, numeric(1))
g_d0 <- mu(D0_4B); g_fu <- mu(FU_4B)

Cm <- as.matrix(ref$C); pos <- Cm[Cm > 0]
med_pos <- median(pos); mx <- max(Cm)
guard <- mx / 700

cat("\n================ Phase 4b, the abort check (section 6) ================\n")
cat(sprintf("  nodes %s | edges %s | K %s | K_giant %s | components %s\n",
            format(ref$n_nodes, big.mark = ","), format(ref$n_edges, big.mark = ","),
            format(ref$K, big.mark = ","), format(ref$K_giant, big.mark = ","),
            format(ref$n_components, big.mark = ",")))
cat(sprintf("  mean coarse cost m %.4f | distinct cost values %s | max %g | median positive %g\n",
            ref$m, paste(sort(unique(as.vector(Cm))), collapse = ", "), mx, med_pos))
cat(sprintf("\n  abort B  frac_far %.4f  (line 0.50)  -> %s\n", ref$frac_far,
            if (ref$frac_far <= 0.50) "ADMISSIBLE, the cost carries geometry" else
              "INADMISSIBLE. PHASE 4b DOES NOT RUN."))
cat(sprintf("  G6       median mass_unmatched  D0 %.4f  FU %.4f  (limit 0.25)\n",
            median(g_d0), median(g_fu)))
cat("  NOTE: these G6 medians are VACUOUS. This reference contains every draw,\n")
cat("        so each matched itself. The binding test is per fold, held-out.\n")
cat(sprintf("\n  epsilon %.4f (pre-registered) | underflow guard max(C)/700 = %.5f -> %s\n",
            EPS, guard, if (EPS >= guard) "CLEARED" else "VIOLATED"))
stopifnot("epsilon must clear the Sinkhorn underflow guard" = EPS >= guard)

tab <- tibble(n_nodes = ref$n_nodes, n_edges = ref$n_edges, K = ref$K,
              K_giant = ref$K_giant, n_other = ref$n_other, m = ref$m,
              frac_far = ref$frac_far, n_components = ref$n_components,
              g6_d0_vacuous = median(g_d0), g6_fu_vacuous = median(g_fu),
              epsilon = EPS, guard = guard,
              admissible = ref$frac_far <= 0.50)
write_csv(tab, file.path(OUT, "phase4b_reference_decision.csv"))
saveRDS(list(tab = tab, g_d0 = g_d0, g_fu = g_fu, eps = EPS,
             med_pos = med_pos, max_cost = mx),
        "output/Objects/phase4b_reference_decision.rds")
cat(sprintf("\nwrote %s/phase4b_reference_decision.csv\n", OUT))
if (!tab$admissible) cat("\n  *** PHASE 4b STOPS HERE. Report a measured impossibility. ***\n")
