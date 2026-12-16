#!/usr/bin/env Rscript
# =============================================================================
# 24_family_N_report.R -- Phase 5, step 2
#
# Reads the family N gate result and answers the three questions that decide
# whether immNephila is worth repairing:
#
#   1. Does family N carry cohort?            (the gate verdict)
#   2. Is the verdict a depth proxy?          (N_noraw, and R^2 on log n_nodes)
#   3. Is family N new information at all?    (max |Spearman| against family T)
#
# Plus the mandatory F8 re-derivation at the family N unit.
# Writes output/Summaries/Gates/family_N_report.rds. The prose write-up
# (PHASE5.md) and the ledger rows are written separately, from these numbers.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
})
source("R/core/utils.R")

OUT <- "output/Summaries/Gates"
d   <- readRDS("output/Objects/Features/family_N.rds")
det <- readRDS(file.path(OUT, "cohort_gate_detail.rds"))
reg <- read_csv(file.path(OUT, "cohort_gate_registry.csv"), show_col_types = FALSE)
stopifnot(all(c("N", "N_noraw") %in% names(det)))

fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working; meta <- fr$meta
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)

ids <- c(san$sample_id, sig$sample_id)
ord <- match(ids, d$ids); stopifnot(!anyNA(ord))
XN  <- d$X[ord, , drop = FALSE]
grp <- as.integer(d$cohort[ord] == "Sigdel")

# -------------------------------------------------- 1. is N new vs family T --
tcols <- intersect(meta$topo, intersect(names(san), names(sig)))
XT <- rbind(as.matrix(san[, tcols, drop = FALSE]), as.matrix(sig[, tcols, drop = FALSE]))
sp <- suppressWarnings(cor(XN, XT, method = "spearman", use = "pairwise.complete.obs"))
best <- tibble(
  feature   = rownames(sp),
  best_T    = colnames(sp)[apply(abs(sp), 1, which.max)],
  max_abs_r = round(apply(abs(sp), 1, max, na.rm = TRUE), 3))

# ------------------------------------------- 2. how much of N is graph size --
lK  <- log10(XN[, "n_nodes"] + 1)
r2_size <- vapply(colnames(XN), function(j) {
  y <- XN[, j]; ok <- is.finite(y) & is.finite(lK)
  if (sum(ok) < 10L || stats::var(y[ok]) <= 0) return(NA_real_)
  suppressWarnings(summary(stats::lm(y[ok] ~ lK[ok]))$r.squared)
}, numeric(1))

# ------------------------------------------------ 3. per-feature cohort AUC --
pf <- det$N$per_feature
if (is.data.frame(pf)) {
  pf <- pf %>% rename_with(~sub("^auc$", "cohort_auc", .x))
} else {
  pf <- tibble(feature = names(pf), cohort_auc = as.numeric(pf))
}
fcol <- intersect(c("feature", "name", "var"), names(pf))[1]
acol <- intersect(c("cohort_auc", "auc", "auc_sym"), names(pf))[1]
tab <- pf %>% transmute(feature = .data[[fcol]], cohort_auc = round(.data[[acol]], 4)) %>%
  left_join(best, by = "feature") %>%
  mutate(r2_log_nodes = round(r2_size[feature], 3)) %>%
  arrange(desc(cohort_auc))

# ------------------------------------------------------- F8 re-derivation ----
md <- read_csv("output/Sigdel2022/Summaries/sigdel_sample_metadata.csv", show_col_types = FALSE)
d0 <- md %>% filter(sample_tag == "D0", sample_id %in% sig$sample_id)
stopifnot(nrow(d0) == nrow(sig))
f8 <- list(prep = table(d0$prep), draw = table(d0$is_rejection_draw))

# ------------------------------------------------------------ build cost -----
bl <- read_csv(file.path(OUT, "family_N_build_log.csv"), show_col_types = FALSE)

# ------------------------------------------------------------------ print ----
gN <- det$N; gR <- det$N_noraw
cat("\n================ FAMILY N COHORT GATE ================\n")
for (g in list(gN, gR)) {
  cat(sprintf("%-8s n=%d p=%-4d AUC %.4f [%.3f, %.3f] p=%.3g | single in-fold %.3f | %s\n",
              g$family, g$n, g$n_features, g$auc, g$ci_lo, g$ci_hi, g$p_perm,
              g$single_oof, g$verdict))
  cat(sprintf("         %s\n", g$reason))
}
cat("\nreference verdicts: T FAIL 0.8334 | V FAIL 0.9951 | J FAIL 0.7046 | D PASS 0.5283 | depth PASS 0.5675 | K3 PASS 0.4973\n")

cat("\n---- per-feature cohort AUC, overlap with family T, and size share ----\n")
print(as.data.frame(tab), row.names = FALSE)

cat(sprintf("\nF8 at the family N unit (%d Sigdel working D0): prep %s | is_rejection_draw %s\n",
            nrow(d0), paste(names(f8$prep), f8$prep, sep = "=", collapse = ","),
            paste(names(f8$draw), f8$draw, sep = "=", collapse = ",")))
cat(sprintf("build: %d samples, %.1f min of feature time, slowest %s at %.0fs (%s edges)\n",
            nrow(bl), sum(bl$secs, na.rm = TRUE) / 60,
            bl$sample_id[which.max(bl$secs)], max(bl$secs, na.rm = TRUE),
            format(bl$m[which.max(bl$secs)], big.mark = ",")))

saveRDS(list(tab = tab, best = best, r2_size = r2_size, f8 = f8, build = bl),
        file.path(OUT, "family_N_report.rds"))
cat(sprintf("\nwrote %s\n", file.path(OUT, "family_N_report.rds")))
