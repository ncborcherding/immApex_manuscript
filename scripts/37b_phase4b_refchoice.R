#!/usr/bin/env Rscript
# =============================================================================
# 37b_phase4b_refchoice.R -- apply Addendum A of PREREG_PHASE4B.md.
#
# The rule, restated so the code and the spec cannot drift:
#   preferred = (A) D0-only, because it removes the composition asymmetry
#   override  = (A) is abandoned ONLY on a gate failure:
#                 frac_far > 0.50, or median mass_unmatched > 0.25 on the
#                 held-out follow-up draws
#   both fail -> Phase 4b does not run; report a measured impossibility
#
# Option (A)'s all-data reference IS Phase 4a candidate (i), already on disk, so
# only coverage has to be computed. Option (B)'s all-data coverage is VACUOUS by
# construction, because that reference contains the draws being scored. Both are
# reported; the binding test is per fold, in 38_phase4b.R.
#
# Computes NO outcome association. Labels are used only to count units.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
  library(igraph); library(immApex); library(immNephila)
})
source("R/core/family_O.R")

TOPK <- 500L; THR <- 0.30; PTHR <- 0.20; EPS <- 0.10
VALID_AA <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
OUT   <- "output/Summaries/Gates"
REF_B <- "output/Objects/family_O_ref_phase4b_t030.rds"
REF_A <- "output/Objects/family_O_ref_phase4a_candi_t030.rds"
NB4B  <- sprintf("output/Objects/family_O_nb_phase4b_top%d_p%03d.rds", TOPK, round(PTHR*100))
say <- function(...) message(sprintf(...))
for (f in c(REF_B, REF_A, NB4B))
  if (!file.exists(f)) stop("missing prerequisite: ", f)

RO    <- readRDS("output/Objects/phase4b_roster.rds")$full %>% arrange(sample_id)
ALL77 <- RO$sample_id
base  <- readRDS("output/Objects/family_O_pull_top2000.rds")
p4b   <- readRDS("output/Objects/family_O_pull_phase4b_top2000.rds")
fr    <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
SIG   <- fr$working$sample_id
SAN0  <- (base$units %>% filter(cohort == "Sanders"))$sample_id

trim <- function(s, c0) { j <- seq_len(min(TOPK, length(s))); list(seqs = s[j], counts = c0[j]) }
pulls <- list()
for (i in seq_len(nrow(base$res)))
  pulls[[base$res$sample_id[i]]] <- trim(base$res$seqs[[i]], base$res$cnts[[i]])
for (i in seq_len(nrow(p4b$res)))
  pulls[[p4b$res$unit_id[i]]] <- trim(p4b$res$seqs[[i]], p4b$res$cnts[[i]])
fuid <- function(s) sprintf("%s@fu", s)

q <- sort(unique(unlist(lapply(pulls[c(SIG, SAN0, fuid(ALL77))],
                               function(p) p$seqs), use.names = FALSE)))
q <- q[grepl(VALID_AA, q)]
qpos <- lapply(pulls, function(p) match(p$seqs, q))
nb <- readRDS(NB4B); stopifnot(nb$n == length(q))

rA <- readRDS(REF_A); rB <- readRDS(REF_B)
y  <- setNames(RO$y, RO$sample_id)

cov_one <- function(ref, units, label) {
  inr <- logical(length(q)); for (s in units) inr[qpos[[s]]] <- TRUE
  if (sum(inr) != ref$n_nodes)
    stop(sprintf("%s: union membership %d != reference nodes %d", label,
                 sum(inr), ref$n_nodes))
  node <- project_from_neighbourhood(nb, inr)
  mu <- function(ids) vapply(ids, function(s) {
    p <- pulls[[s]]; ok <- !is.na(node[qpos[[s]]])
    1 - sum(p$counts[ok]) / sum(p$counts)
  }, numeric(1))
  list(label = label, ref = ref, d0 = mu(ALL77), fu = mu(fuid(ALL77)))
}

say("projecting onto (A) D0-only ...")
cA <- cov_one(rA, c(SIG, SAN0), "(A) D0-only")
say("projecting onto (B) D0 + follow-up ...")
cB <- cov_one(rB, c(SIG, SAN0, fuid(ALL77)), "(B) D0 + follow-up")

cat("\n============ Addendum A, the reference composition decision ============\n")
cat(sprintf("%-22s %10s %8s %7s %8s | %9s %9s %s\n", "option", "nodes", "K", "m",
            "frac_far", "G6 D0", "G6 FU", ""))
rows <- list()
for (c0 in list(cA, cB)) {
  gd <- median(c0$d0); gf <- median(c0$fu)
  if (anyNA(c(gd, gf)))
    stop("a coverage median is NA for ", c0$label,
         " -- the projection failed, which is a defect, not a verdict")
  ok_far <- isTRUE(c0$ref$frac_far <= 0.50)
  ok_g6  <- isTRUE(gf <= 0.25)
  vac    <- identical(c0$label, "(B) D0 + follow-up")
  cat(sprintf("%-22s %10s %8s %7.3f %8.4f | %9.4f %9.4f  %s%s\n",
              c0$label, format(c0$ref$n_nodes, big.mark = ","),
              format(c0$ref$K, big.mark = ","), c0$ref$m, c0$ref$frac_far,
              gd, gf,
              if (ok_far && ok_g6) "PASSES ITS GATES" else
                paste0("FAILS (", paste(c(if (!ok_far) "frac_far",
                                          if (!ok_g6) "G6"), collapse = "+"), ")"),
              if (vac) "   <- these coverage figures are VACUOUS" else ""))
  rows[[c0$label]] <- tibble(option = c0$label, n_nodes = c0$ref$n_nodes,
    K = c0$ref$K, K_giant = c0$ref$K_giant, m = c0$ref$m,
    frac_far = c0$ref$frac_far, n_components = c0$ref$n_components,
    g6_d0 = gd, g6_fu = gf, vacuous = vac, passes = ok_far && ok_g6)
}
tab <- bind_rows(rows)

okA <- tab$passes[tab$option == "(A) D0-only"]
okB <- tab$passes[tab$option == "(B) D0 + follow-up"]
chosen <- if (okA) "(A) D0-only" else if (okB) "(B) D0 + follow-up" else NA_character_
cat(sprintf("\n  -> %s\n", if (is.na(chosen))
      "NEITHER OPTION PASSES. PHASE 4b DOES NOT RUN." else
      sprintf("CHOSEN: %s%s", chosen,
              if (okA) "  (the pre-stated preference, and it passed)" else
                "  (A FAILED its gates; the asymmetry is reported with every coverage number)")))

# The composition asymmetry option (A) exists to remove, measured either way so
# the size of what is being avoided is on the record rather than asserted.
cat("\n---- the asymmetry option (A) removes, measured on option (B) ----\n")
for (c0 in list(cA, cB)) {
  a <- c0$fu[y[ALL77] == 1L]; s <- c0$fu[y[ALL77] == 0L]
  cat(sprintf("  %-22s follow-up mass_unmatched: AR med %.4f | STA med %.4f | Wilcoxon p %.4f\n",
              c0$label, median(a), median(s),
              suppressWarnings(stats::wilcox.test(a, s)$p.value)))
}
cat("  Under (A) neither group's follow-up draws are in the reference, so a\n")
cat("  difference here is a property of the repertoires. Under (B) the AR\n")
cat("  follow-ups are at-rejection draws that other at-rejection draws helped\n")
cat("  build, so a difference there is partly the reference looking at itself.\n")

write_csv(tab, file.path(OUT, "phase4b_refchoice.csv"))
saveRDS(list(tab = tab, chosen = chosen, eps = EPS,
             covA = cA[c("d0", "fu")], covB = cB[c("d0", "fu")]),
        "output/Objects/phase4b_refchoice.rds")
cat(sprintf("\nwrote %s/phase4b_refchoice.csv\n", OUT))
