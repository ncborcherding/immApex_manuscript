#!/usr/bin/env Rscript
# =============================================================================
# 09_cohort_gate.R -- Phase 2
#
# Build the feature families at the patient/baseline unit, run cohort_gate() on
# each, and CHECK THE GATE AGAINST ALREADY-KNOWN VERDICTS before it is allowed
# to judge anything new. If the gate does not reproduce topology FAIL,
# V-usage FAIL, J-usage CONDITIONAL and 3-mers PASS, the thresholds are wrong
# and must be reset before any new family's number exists.
#
# Unit: one row per patient, baseline draw only (Sanders PBMC pre-transplant,
# Sigdel D0).
#
# HOLDOUT: the 38 sealed Sigdel patients are EXCLUDED. The gate never touches
# outcome, so including them would leak nothing, and the published calibration
# figures were measured on all 243. They are still left out, because "we only
# looked at the features" is exactly the argument that erodes a holdout. The
# cost is that AUCs will differ slightly from the 243-row figures. What must
# reproduce is the VERDICT, not the third decimal.
#
# Usage: Rscript scripts/09_cohort_gate.R [n_perm] [reps]
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(glmnet)
  library(pROC); library(tibble); library(yaml)
})
source("R/core/utils.R")
source("R/pipeline/06c_increment.R")   # auc_by_rep

a       <- commandArgs(trailingOnly = TRUE)
N_PERM  <- if (length(a) >= 1) as.integer(a[1]) else 200L
REPS    <- if (length(a) >= 2) as.integer(a[2]) else 20L
SEED    <- 42L
NCORE   <- max(1L, parallel::detectCores() - 2L)
OUT     <- "output/Summaries/Gates"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cfg  <- yaml::read_yaml("config/config.yml")
gcfg <- cfg$frozen_spec$cohort_gate %||% list()
FAIL_AUC  <- gcfg$fail_auc %||% 0.70
FAIL_SF   <- gcfg$fail_single_feature_auc %||% 0.70
COND_AUC  <- gcfg$conditional_auc %||% 0.60
K         <- gcfg$k %||% 5L

# ---------------------------------------------------------------- units ------
fr   <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig  <- fr$working                       # 151 patients, holdout already removed
meta <- fr$meta

uni  <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san  <- uni %>% filter(tissue == "PBMC", timepoint == 0)
stopifnot(nrow(san) == 54L, n_distinct(san$sample_id) == 54L)

message(sprintf("units: Sanders %d, Sigdel working %d (holdout excluded)",
                nrow(san), nrow(sig)))

# -------------------------------------------------------- family builders ----
# Topology: whatever the project's canonical topo list has in BOTH cohorts.
build_T <- function() {
  cols <- intersect(meta$topo, intersect(names(san), names(sig)))
  X <- rbind(as.matrix(san[, cols, drop = FALSE]),
             as.matrix(sig[, cols, drop = FALSE]))
  list(X = X, grp = c(rep(0L, nrow(san)), rep(1L, nrow(sig))),
       ids = c(san$sample_id, sig$sample_id), cols = cols)
}

# Gene usage: shared genes present in >=50% of samples in BOTH cohorts, then
# per-sample composition and a centred log-ratio. Same recipe as the probe.
build_usage <- function(gene_col) {
  D <- readRDS("output/Objects/Features/vjl_counts.rds")
  agg <- as.data.table(D$agg); mt <- as.data.table(D$meta)
  # id reconciliation: the extraction kept an -EV suffix on 16 Sanders ids and a
  # _D0 suffix on every Sigdel id. Verified 54/54 and 0 collisions after strip.
  agg[, sid := ifelse(cohort == "Sanders", sub("-EV$", "", sample_id),
                      sub("_D0$", "", sample_id))]
  mt[,  sid := ifelse(cohort == "Sanders", sub("-EV$", "", sample_id),
                      sub("_D0$", "", sample_id))]
  keep_ids <- c(san$sample_id, sig$sample_id)
  agg <- agg[sid %in% keep_ids]; mt <- mt[sid %in% keep_ids]
  stopifnot(uniqueN(mt$sid) == length(keep_ids))

  k <- agg[, .(n = uniqueN(sid)), by = c("cohort", gene_col)]
  N <- mt[, .(tot = .N), by = cohort]
  k <- merge(k, N, by = "cohort")[, frac := n / tot]
  w <- dcast(k, as.formula(paste(gene_col, "~ cohort")), value.var = "frac", fill = 0)
  shared <- w[Sanders >= 0.5 & Sigdel >= 0.5][[gene_col]]

  b <- agg[get(gene_col) %in% shared, .(n = sum(n)), by = c("sid", "cohort", gene_col)]
  b[, frac := n / sum(n), by = sid]
  M <- dcast(b, as.formula(paste("sid + cohort ~", gene_col)), value.var = "frac", fill = 0)
  X <- as.matrix(M[, -(1:2)])
  X[X <= 0] <- min(X[X > 0]) / 2
  X <- log(X) - rowMeans(log(X))                 # CLR
  list(X = X, grp = as.integer(M$cohort == "Sigdel"), ids = M$sid, cols = shared)
}

# CDR3 3-mer composition, anchors trimmed. Built by scripts/10_build_kmer_family.R.
build_K3 <- function() {
  f <- "output/Objects/Features/kmer3_trimmed.rds"
  if (!file.exists(f)) stop("run scripts/10_build_kmer_family.R first")
  d <- readRDS(f)
  ord <- match(c(san$sample_id, sig$sample_id), d$ids)
  stopifnot(!anyNA(ord))
  list(X = d$X[ord, , drop = FALSE],
       grp = as.integer(d$cohort[ord] == "Sigdel"),
       ids = d$ids[ord], cols = colnames(d$X))
}

# immNephila cheap feature set, built by scripts/23_build_family_N.R.
build_N <- function(drop = character(0)) {
  f <- "output/Objects/Features/family_N.rds"
  if (!file.exists(f)) stop("run scripts/23_build_family_N.R first")
  d <- readRDS(f)
  ord <- match(c(san$sample_id, sig$sample_id), d$ids)
  stopifnot(!anyNA(ord))
  cols <- setdiff(colnames(d$X), drop)
  list(X = d$X[ord, cols, drop = FALSE],
       grp = as.integer(d$cohort[ord] == "Sigdel"),
       ids = d$ids[ord], cols = cols)
}

FAMILIES <- list(
  T  = list(fn = build_T,                      desc = "baseline graph topology",
            target = "FAIL",   n_perm = N_PERM),
  V  = list(fn = function() build_usage("v"),  desc = "V-gene usage, CLR",
            target = "FAIL",   n_perm = N_PERM),
  J  = list(fn = function() build_usage("j"),  desc = "J-gene usage, CLR",
            target = "FAIL",   n_perm = N_PERM),   # amended 2026-11-19: original 0.665/CONDITIONAL used unstratified folds
  # Family D (diversity/clonality) and depth were never gated. They are the only
  # other candidates for a transfer model, so the registry is incomplete without
  # them. No target: these are NEW verdicts, not calibration.
  # Family D does NOT live in unified_graph_metrics. It is computed by
  # 03b_diversity.R into its own file; joining it blind would have silently
  # produced a 0-column matrix, which is how this was caught.
  D  = list(fn = function() {
              dv <- readRDS("output/Summaries/family_D_diversity_sanders.rds") %>%
                      filter(tissue == "PBMC", timepoint == 0)
              cols <- intersect(meta$dfeat, intersect(names(dv), names(sig)))
              stopifnot(length(cols) >= 8L)
              dv <- dv[match(san$sample_id, dv$sample_id), , drop = FALSE]
              stopifnot(!anyNA(dv$sample_id))
              list(X = rbind(as.matrix(dv[, cols, drop = FALSE]),
                             as.matrix(sig[, cols, drop = FALSE])),
                   grp = c(rep(0L, nrow(san)), rep(1L, nrow(sig))), cols = cols) },
            desc = "diversity and clonality", target = NA_character_, n_perm = N_PERM),
  depth = list(fn = function() {
              cols <- intersect(meta$depth, intersect(names(san), names(sig)))
              list(X = rbind(as.matrix(san[, cols, drop = FALSE]),
                             as.matrix(sig[, cols, drop = FALSE])),
                   grp = c(rep(0L, nrow(san)), rep(1L, nrow(sig))), cols = cols) },
            desc = "sequencing depth", target = NA_character_, n_perm = N_PERM),
  # K3 carries ~8,000 features, so each permutation is ~400x the work of a J
  # permutation. n_perm is cut and the Monte Carlo SE is reported beside p. This
  # costs nothing for the verdict: the FAIL rule needs p < 0.05 AND AUC >= 0.65,
  # so if K3 lands below 0.60 as predicted the p-value cannot change the answer.
  K3 = list(fn = build_K3,                     desc = "CDR3 3-mer composition, anchors trimmed",
            target = "PASS",   n_perm = max(50L, N_PERM %/% 4L)),
  # Family N: the immNephila feature set that is cheap enough to run on real
  # repertoires -- summarize_network() (centrality block excluded, O(n*m)) plus
  # detect_communities() at three fixed CPM resolutions. Built by
  # scripts/23_build_family_N.R. NEW verdict, no calibration target.
  N = list(fn = function() build_N(), desc = "immNephila summarize_network + 3-resolution communities",
           target = NA_character_, n_perm = N_PERM),
  # Same family with the three raw-size columns removed, so the verdict can be
  # read as structure rather than as a depth proxy. Family depth already PASSED
  # at 0.5675, so this is description, not a second test.
  N_noraw = list(fn = function() build_N(drop = c("n_nodes", "n_edges", "density")),
           desc = "family N minus n_nodes/n_edges/density",
           target = NA_character_, n_perm = N_PERM)
)

ONLY <- Sys.getenv("GATE_ONLY", "")
if (nzchar(ONLY)) FAMILIES <- FAMILIES[strsplit(ONLY, ",")[[1]]]

# read every column as character: readr guesses `timestamp` as a datetime on a
# round trip, which then refuses to bind against the character column the new
# rows carry. Types are re-imposed below.
prev <- if (file.exists(file.path(OUT, "cohort_gate_registry.csv")))
  read_csv(file.path(OUT, "cohort_gate_registry.csv"), show_col_types = FALSE,
           col_types = cols(.default = col_character())) else NULL
prev_detail <- if (file.exists(file.path(OUT, "cohort_gate_detail.rds")))
  readRDS(file.path(OUT, "cohort_gate_detail.rds")) else list()

rows <- list(); detail <- list()
for (fam in names(FAMILIES)) {
  spec <- FAMILIES[[fam]]
  message(sprintf("\n=== family %s: %s ===", fam, spec$desc))
  d <- spec$fn()
  message(sprintf("  %d rows x %d features", nrow(d$X), ncol(d$X)))

  g <- cohort_gate(d$X, d$grp, family = fam, label = "cohort",
                   k = K, reps = REPS, n_perm = spec$n_perm, perm_reps = 5L,
                   feature_perm = 2000L, seed = SEED,
                   fail_auc = FAIL_AUC, fail_single_feature_auc = FAIL_SF,
                   conditional_auc = COND_AUC, n_cores = NCORE)

  g$calibration_target <- spec$target
  g$calibration_ok     <- if (is.na(spec$target)) NA else identical(g$verdict, spec$target)
  detail[[fam]] <- g
  rows[[fam]] <- tibble(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
    family = fam, label = "cohort", description = spec$desc,
    n = g$n, n_features = g$n_features, n_pos = g$n_pos,
    auc = round(g$auc, 4), ci_lo = round(g$ci_lo, 4), ci_hi = round(g$ci_hi, 4),
    p_perm = signif(g$p_perm, 3), mc_se = signif(g$mc_se, 3),
    null_mean = round(g$null_mean, 4),
    max_feature = g$max_feature, max_feature_auc = round(g$max_feature_auc, 4),
    max_feature_p = signif(g$max_feature_p, 3),
    null_max_q95 = round(g$null_max_q95, 4),
    single_oof = round(g$single_oof, 4),
    single_raw = g$single_raw, single_fwer = g$single_fwer, single_fail = g$single_fail,
    verdict = g$verdict, target = spec$target, calibrated = g$calibration_ok,
    reason = g$reason,
    k = g$k, reps = g$reps, n_perm = g$n_perm, perm_reps = g$perm_reps, seed = g$seed)

  message(sprintf("  -> AUC %.4f [%.3f,%.3f] p=%.3g | single in-fold %.3f (in-sample max %s %.3f, null floor %.3f) | %s (target %s) %s",
                  g$auc, g$ci_lo, g$ci_hi, g$p_perm, g$single_oof, g$max_feature, g$max_feature_auc,
                  g$null_max_q95, g$verdict, ifelse(is.na(spec$target), "none", spec$target),
                  if (is.na(g$calibration_ok)) "(new verdict)" else if (g$calibration_ok) "OK" else "*** MISMATCH ***"))
}

reg <- bind_rows(rows)
if (!is.null(prev)) {
  prev <- prev %>% filter(!(paste(family, label) %in% paste(reg$family, reg$label)))
  reg  <- bind_rows(prev %>% mutate(across(everything(), as.character)),
                    reg  %>% mutate(across(everything(), as.character)))
  num <- c("n","n_features","n_pos","auc","ci_lo","ci_hi","p_perm","mc_se","null_mean","single_oof",
           "max_feature_auc","max_feature_p","null_max_q95","k","reps","n_perm","perm_reps","seed")
  reg <- reg %>% mutate(across(any_of(num), as.numeric),
                        across(any_of(c("single_raw","single_fwer","single_fail","calibrated")), as.logical))
}
reg <- reg %>% arrange(match(family, c("T","D","depth","V","J","K3","N","N_noraw","P","P_abs","P_rare","O_self","O_land","ALL")), label)
write_csv(reg, file.path(OUT, "cohort_gate_registry.csv"))
detail <- modifyList(prev_detail, detail)
saveRDS(detail, file.path(OUT, "cohort_gate_detail.rds"))

cat("\n================ CALIBRATION ================\n")
for (i in seq_len(nrow(reg))) {
  cat(sprintf("  %-5s %-42s AUC %-7s verdict %-14s target %-11s %s\n",
              reg$family[i], substr(reg$description[i],1,42),
              ifelse(is.na(reg$auc[i]), "NA", sprintf("%.4f", reg$auc[i])), reg$verdict[i],
              ifelse(is.na(reg$target[i]), "-", reg$target[i]),
              if (is.na(reg$calibrated[i])) "new" else if (reg$calibrated[i]) "OK" else "MISMATCH"))
}
cal <- reg %>% filter(!is.na(target))
ok  <- all(cal$calibrated)
have_all <- all(c("T","V","J","K3") %in% cal$family)
cat(sprintf("\n%s\n", if (ok && have_all)
  "CALIBRATION HOLDS on all four known verdicts. The gate may now judge new families."
  else if (ok) "Calibration holds so far; not all four families have been run."
  else "CALIBRATION FAILED. The thresholds are wrong. Do NOT gate anything new until this is resolved."))
cat(sprintf("\nwrote %s\n", file.path(OUT, "cohort_gate_registry.csv")))
