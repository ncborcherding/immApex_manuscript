#!/usr/bin/env Rscript
# =============================================================================
# 26_family_P_report.R -- Phase 1, step 3
#
# Reads the family P gate result and answers the questions that decide whether
# the PAGA abstraction is new information:
#
#   1. Does family P carry cohort?                   (the gate verdict, G2)
#   2. Is family P family N renamed, as N was T?     (max |Spearman| vs N)
#   3. Is family P family T renamed?                 (max |Spearman| vs T)
#   4. How much of each feature is graph size?       (R^2 on log10 n_nodes)
#   5. Do the SEVEN GENUINELY NEW PAGA scalars carry anything, independently?
#   6. Does P_rare actually flatten the size gradient it exists to flatten?
#
# Question 5 is the one this phase exists for. Family N's 33 features were 24/33
# above |rho| 0.90 against family T, so family N inherited T's disqualification
# by construction. Family P's five community scalars per resolution are family
# N's, exactly, by design -- that is the correctness check, not a finding. The
# open question is the other seven: paga_density, paga_mean_connectivity,
# paga_max_connectivity, paga_n_edges, inter_community_fraction,
# community_degree_entropy, mean_community_clustering.
#
# Writes output/Summaries/Gates/family_P_report.rds. The prose write-up and the
# ledger rows are written separately, from these numbers.
#
# Usage: Rscript scripts/26_family_P_report.R
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
})
source("R/core/utils.R")

OUT <- "output/Summaries/Gates"
det <- readRDS(file.path(OUT, "family_P_gate_detail.rds"))
reg <- read_csv(file.path(OUT, "cohort_gate_registry.csv"), show_col_types = FALSE)

fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working; meta <- fr$meta
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
ids <- c(san$sample_id, sig$sample_id)

# the seven scalars this project has never computed in any family
NEW7 <- c("paga_density", "paga_mean_connectivity", "paga_max_connectivity",
          "paga_n_edges", "inter_community_fraction",
          "community_degree_entropy", "mean_community_clustering")
# the five that are family N's, under PAGA's names
SHARED5 <- c("n_communities", "modularity", "community_size_entropy",
             "community_size_gini", "max_community_fraction")

dP <- readRDS("output/Objects/Features/family_P.rds")
ordP <- match(ids, dP$ids); stopifnot(!anyNA(ordP))
XP  <- dP$X[ordP, , drop = FALSE]

# node counts for the size regression come from the build log, because family P
# has no n_nodes column of its own
blP <- read_csv(file.path(OUT, "family_P_build_log.csv"), show_col_types = FALSE)
nod <- setNames(blP$n, blP$sample_id)[ids]
stopifnot(!anyNA(nod))

stem_of <- function(cn) sub("^res[0-9.]+_", "", cn)

# ------------------------------------------------- 2/3. is P new vs N and T --
tcols <- intersect(meta$topo, intersect(names(san), names(sig)))
XT <- rbind(as.matrix(san[, tcols, drop = FALSE]), as.matrix(sig[, tcols, drop = FALSE]))

best_vs <- function(X, Y, nm) {
  sp <- suppressWarnings(cor(X, Y, method = "spearman", use = "pairwise.complete.obs"))
  tibble(feature = rownames(sp),
         !!paste0("best_", nm) := colnames(sp)[apply(abs(sp), 1, which.max)],
         !!paste0("max_abs_r_", nm) := round(apply(abs(sp), 1, max, na.rm = TRUE), 3))
}
bT <- best_vs(XP, XT, "T")

bN <- NULL
fN <- "output/Objects/Features/family_N.rds"
if (file.exists(fN)) {
  dN <- readRDS(fN)
  ordN <- match(ids, dN$ids)
  if (!anyNA(ordN)) bN <- best_vs(XP, dN$X[ordN, , drop = FALSE], "N")
}

# ---------------------------------------------- 4. how much of P is size -----
lK <- log10(nod + 1)
r2_size <- vapply(colnames(XP), function(j) {
  y <- XP[, j]; ok <- is.finite(y) & is.finite(lK)
  if (sum(ok) < 10L || stats::var(y[ok]) <= 0) return(NA_real_)
  suppressWarnings(summary(stats::lm(y[ok] ~ lK[ok]))$r.squared)
}, numeric(1))
sp_size <- vapply(colnames(XP), function(j)
  suppressWarnings(cor(XP[, j], nod, method = "spearman",
                       use = "pairwise.complete.obs")), numeric(1))

# ------------------------------------------------ 1. per-feature cohort AUC --
pf_tab <- function(g) {
  pf <- g$per_feature
  if (!is.data.frame(pf)) pf <- tibble(feature = names(pf), auc = as.numeric(pf))
  fcol <- intersect(c("feature", "name", "var"), names(pf))[1]
  acol <- intersect(c("cohort_auc", "auc", "auc_sym"), names(pf))[1]
  pf %>% transmute(feature = .data[[fcol]], cohort_auc = round(.data[[acol]], 4))
}

tab <- pf_tab(det$P) %>%
  left_join(bT, by = "feature") %>%
  { if (is.null(bN)) . else left_join(., bN, by = "feature") } %>%
  mutate(stem = stem_of(feature),
         block = ifelse(stem %in% NEW7, "new7",
                 ifelse(stem %in% SHARED5, "shared5", "other")),
         r2_log_nodes = round(r2_size[feature], 3),
         rho_nodes = round(sp_size[feature], 3)) %>%
  arrange(desc(cohort_auc))

# ------------------------------------------------------------------ print ----
cat("\n================ FAMILY P COHORT GATE ================\n")
for (nm in names(det)) {
  g <- det[[nm]]
  cat(sprintf("%-8s n=%-3d p=%-4d AUC %.4f [%.3f, %.3f] p=%.3g | single in-fold %.4f | %s\n",
              nm, g$n, g$n_features, g$auc, g$ci_lo, g$ci_hi, g$p_perm,
              g$single_oof, g$verdict))
  cat(sprintf("         %s\n", g$reason))
}
cat("\nreference: T FAIL 0.8334 | V FAIL 0.9951 | J FAIL 0.7046 | N FAIL 0.7201",
    "\n           D PASS 0.5283 | depth PASS 0.5675 | K3 PASS 0.4973 | E_wmean PASS 0.5008\n")
cat("noise floor: n_nodes alone reads cohort at 0.6497, and depth's single_oof is 0.6439,\n")
cat("so any feature roughly monotone in graph size inherits cohort AUC around 0.65.\n")

cat("\n---- per-feature cohort AUC, overlap with N and T, and size share ----\n")
print(as.data.frame(tab), row.names = FALSE)

cat("\n---- redundancy, by block ----\n")
rb <- tab %>% group_by(block) %>%
  summarise(n = n(),
            auc_med = round(median(cohort_auc, na.rm = TRUE), 4),
            auc_max = round(max(cohort_auc, na.rm = TRUE), 4),
            r2size_med = round(median(r2_log_nodes, na.rm = TRUE), 3),
            vsT_med = round(median(max_abs_r_T, na.rm = TRUE), 3),
            vsN_med = if ("max_abs_r_N" %in% names(tab))
                        round(median(max_abs_r_N, na.rm = TRUE), 3) else NA_real_,
            .groups = "drop")
print(as.data.frame(rb), row.names = FALSE)

if ("max_abs_r_N" %in% names(tab)) {
  cat("\n---- the correctness check: the 15 shared scalars must BE family N ----\n")
  sh <- tab %>% filter(block == "shared5") %>%
    select(feature, best_N, max_abs_r_N) %>% arrange(desc(max_abs_r_N))
  print(as.data.frame(sh), row.names = FALSE)
  cat(sprintf("  %d of %d shared scalars reach |rho| >= 0.999 against family N\n",
              sum(sh$max_abs_r_N >= 0.999), nrow(sh)))

  cat("\n---- the question this phase exists for: the seven NEW scalars ----\n")
  n7 <- tab %>% filter(block == "new7") %>%
    select(feature, cohort_auc, max_abs_r_N, max_abs_r_T, r2_log_nodes, rho_nodes) %>%
    arrange(desc(cohort_auc))
  print(as.data.frame(n7), row.names = FALSE)
  cat(sprintf("\n  of %d new scalars: %d reach cohort AUC 0.70, %d clear 0.65, %d clear 0.60\n",
              nrow(n7), sum(n7$cohort_auc >= 0.70), sum(n7$cohort_auc >= 0.65),
              sum(n7$cohort_auc >= 0.60)))
  cat(sprintf("  %d are below |rho| 0.70 against BOTH family N and family T, and below R^2 0.50 on size\n",
              sum(n7$max_abs_r_N < 0.70 & n7$max_abs_r_T < 0.70 & n7$r2_log_nodes < 0.50)))
  free <- n7 %>% filter(max_abs_r_N < 0.70, max_abs_r_T < 0.70, r2_log_nodes < 0.50)
  if (nrow(free)) { cat("  genuinely independent of N, T and size:\n")
                    print(as.data.frame(free), row.names = FALSE) }
}

# -------------------------------------- 6. did rarefaction flatten anything --
rl <- sprintf("%s/rarefied_build_log_d20000.csv", OUT)
rare_cmp <- NULL
if (file.exists(rl)) {
  rr <- read_csv(rl, show_col_types = FALSE) %>% filter(status == "ok")
  cv <- function(z) sd(z, na.rm = TRUE) / mean(z, na.rm = TRUE)
  rare_cmp <- tibble(
    quantity  = c("native distinct clonotypes", "rarefied graph nodes"),
    n         = nrow(rr),
    median    = c(median(rr$n_clono_native), median(rr$n_nodes)),
    min       = c(min(rr$n_clono_native), min(rr$n_nodes)),
    max       = c(max(rr$n_clono_native), max(rr$n_nodes)),
    CV        = round(c(cv(rr$n_clono_native), cv(rr$n_nodes)), 3))
  cat("\n---- G13 / P_rare: did rarefaction flatten the size gradient? ----\n")
  print(as.data.frame(rare_cmp), row.names = FALSE)
  cat(sprintf("  CV reduction %.2fx | %d of 205 units dropped at the 20,000-template floor\n",
              cv(rr$n_clono_native) / cv(rr$n_nodes), 205L - nrow(rr)))
  cat("  That subset is OUTCOME-SELECTED. No outcome label is read here.\n")
}

# ------------------------------------------------------------ build cost -----
cat(sprintf("\nbuild: %d samples, %.1f min of feature time, slowest %s at %.0fs (%s edges)\n",
            nrow(blP), sum(blP$secs, na.rm = TRUE) / 60,
            blP$sample_id[which.max(blP$secs)], max(blP$secs, na.rm = TRUE),
            format(blP$m[which.max(blP$secs)], big.mark = ",")))

saveRDS(list(tab = tab, by_block = rb, r2_size = r2_size, rho_size = sp_size,
             rare = rare_cmp, build = blP,
             verdicts = lapply(det, function(g) g[c("family","n","n_features","auc",
                                                    "ci_lo","ci_hi","p_perm",
                                                    "single_oof","verdict","reason")])),
        file.path(OUT, "family_P_report.rds"))
cat(sprintf("\nwrote %s\n", file.path(OUT, "family_P_report.rds")))
