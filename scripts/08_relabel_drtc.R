#!/usr/bin/env Rscript
# =============================================================================
# 08_relabel_drtc.R
#
# Apply Sanders et al.'s published donor-reactive-clone definition to all 108
# MLR sorts, which this pipeline never did. extract_drtc_clones() took every
# clone present anywhere in the 7-day culture, so "CD8_DRTC_fraction" meant
# "fraction of network nodes seen in the sort", bystanders included.
#
# Writes, per (patient, sort):
#   output/Objects/DRTC/<id>_<subset>_drtc_test.rds   full test table
#   output/Objects/DRTC/labels/<id>.rds               label lists for quantify
# and pooled:
#   output/Summaries/DRTC/drtc_definition_table.csv
#   output/Summaries/DRTC/drtc_yield.csv
#
# Does NOT rebuild networks. Verified: build_single_network() only packages
# drtc_labels, it never uses them to place a node or an edge. Run
# run_quantify(force = TRUE) afterwards.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(yaml); library(parallel)
})
source("R/core/utils.R")

cfg       <- yaml::read_yaml("config/config.yml")
MIN_CLONES <- cfg$drtc$min_drtc_clones %||% 5L
RULES      <- c(cfg$drtc$definition$zero_bulk_rule %||% "add_one_denominator",
                cfg$drtc$definition$zero_bulk_sensitivity %||% "drop")
DRTC_DIR   <- "output/Objects/DRTC"
LAB_DIR    <- file.path(DRTC_DIR, "labels")
OUT_DIR    <- "output/Summaries/DRTC"
dir.create(LAB_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

meta  <- fread("output/Objects/integrated_metadata.csv")
sorts <- list.files(DRTC_DIR, pattern = "^[^/]+_(CD4|CD8)\\.rds$", full.names = TRUE)
stopifnot(length(sorts) == 108L)   # 54 patients x 2 subsets, verified complete

jobs <- lapply(sorts, function(f) {
  b <- basename(f)
  list(file = f,
       patient = sub("_(CD4|CD8)\\.rds$", "", b),
       subset  = sub("^.*_(CD4|CD8)\\.rds$", "\\1", b))
})

message(sprintf("Applying the differential-abundance definition to %d sorts ...", length(jobs)))

run_one <- function(j) {
  bulk <- load_pretx_bulk(j$patient, meta)
  if (is.null(bulk)) {
    return(list(yield = data.table(patient = j$patient, subset = j$subset,
                                   rule = NA_character_, status = "no_matched_bulk")))
  }
  srt <- readRDS(j$file)
  n_sort_clones <- uniqueN(as.data.table(srt)[
    !is.na(amino_acid) & count > 0, .(amino_acid, v)])

  per_rule <- lapply(RULES, function(rule) {
    t <- drtc_differential_abundance(srt, bulk, cfg, zero_bulk_rule = rule)
    if (is.null(t) || nrow(t) == 0) return(NULL)
    t[, `:=`(patient = j$patient, subset = j$subset)]
    n_drtc <- sum(t$is_drtc)
    list(
      table = t,
      yield = data.table(
        patient = j$patient, subset = j$subset, rule = rule,
        n_sort_clones = n_sort_clones,
        n_testable    = nrow(t),
        n_drtc        = n_drtc,
        frac_of_sort  = n_drtc / n_sort_clones,
        n_drtc_sort_only = sum(t$is_drtc & t$n_bulk == 0),
        N_sort_templates = t$N_sort_templates[1],
        N_bulk_templates = t$N_bulk_templates[1],
        pi0              = t$pi0[1],
        viable           = n_drtc >= MIN_CLONES,
        status           = "ok"))
  })
  names(per_rule) <- RULES
  per_rule <- Filter(Negate(is.null), per_rule)
  if (!length(per_rule)) {
    return(list(yield = data.table(patient = j$patient, subset = j$subset,
                                   rule = NA_character_, status = "no_testable_clones")))
  }
  list(tables = lapply(per_rule, `[[`, "table"),
       yield  = rbindlist(lapply(per_rule, `[[`, "yield"), fill = TRUE),
       patient = j$patient, subset = j$subset)
}

res <- mclapply(jobs, function(j) tryCatch(run_one(j), error = function(e)
  list(yield = data.table(patient = j$patient, subset = j$subset,
                          rule = NA_character_, status = paste("error:", conditionMessage(e))))),
  mc.cores = max(1L, detectCores() - 2L))

yield <- rbindlist(lapply(res, `[[`, "yield"), fill = TRUE)
fwrite(yield, file.path(OUT_DIR, "drtc_yield.csv"))

# ---- persist the per-pair test tables (primary rule) and the label sidecars ----
PRIMARY <- RULES[1]
all_tab <- list()
by_patient <- split(res, vapply(res, function(r) r$patient %||% NA_character_, character(1)))

for (pid in names(by_patient)) {
  if (is.na(pid)) next
  labs <- list()
  for (r in by_patient[[pid]]) {
    if (is.null(r$tables)) next
    for (rule in names(r$tables)) {
      t <- r$tables[[rule]]
      saveRDS(t, file.path(DRTC_DIR, sprintf("%s_%s_drtc_test_%s.rds",
                                             r$patient, r$subset, rule)))
      if (rule == PRIMARY) all_tab[[length(all_tab) + 1L]] <- t
    }
    t <- r$tables[[PRIMARY]]
    d <- t[is_drtc == TRUE, .(v, amino_acid)]
    # Viability gate: below min_drtc_clones the sort yields NA, not 0. A fraction
    # computed on 0-4 clones is noise and encoding it as 0 is a silent lie.
    if (nrow(d) >= MIN_CLONES) {
      labs[[paste0(r$subset, "_DRTC")]] <- unique(d)
    }
  }
  saveRDS(labs, file.path(LAB_DIR, paste0(pid, ".rds")))
}

if (length(all_tab)) {
  comb <- rbindlist(all_tab, fill = TRUE)
  fwrite(comb[, .(patient, subset, amino_acid, v, n_sort, n_bulk,
                  freq_sort, freq_bulk, fold_change, pi0, p_binom, q_bh, is_drtc)],
         file.path(OUT_DIR, "drtc_definition_table.csv"))
}

# ------------------------------- report --------------------------------------
ok <- yield[status == "ok"]
cat("\n================ DRTC redefinition ================\n")
for (this_rule in RULES) {
  y <- ok[ok$rule == this_rule, ]
  if (!nrow(y)) next
  cat(sprintf("\n-- rule: %s --\n", this_rule))
  cat(sprintf("   pairs %d | viable (>=%d clones) %d (%.0f%%)\n",
              nrow(y), MIN_CLONES, sum(y$viable), 100 * mean(y$viable)))
  cat(sprintf("   DRTC as %% of sort clones: median %.1f%%  IQR %.1f-%.1f%%  range %.1f-%.1f%%\n",
              100 * median(y$frac_of_sort), 100 * quantile(y$frac_of_sort, .25),
              100 * quantile(y$frac_of_sort, .75), 100 * min(y$frac_of_sort),
              100 * max(y$frac_of_sort)))
  cat(sprintf("   sort-only share of DRTC: median %.0f%%\n",
              100 * median(y$n_drtc_sort_only / pmax(y$n_drtc, 1))))
  # F5: depth asymmetry as a confounder of the DRTC count itself
  rho <- suppressWarnings(cor(y$n_drtc, y$pi0, method = "spearman"))
  cat(sprintf("   F5  rho(n_drtc, pi0) = %+.3f  %s\n", rho,
              if (!is.na(rho) && abs(rho) > 0.5)
                "-> FIRES: report this correlation beside every raw fraction"
              else "-> ok"))
}

# F3: patient-level viability of the whole family
v <- ok[ok$rule == PRIMARY, ]
both <- v[, .(n_viable = sum(viable)), by = patient][n_viable == 2L]
cat(sprintf("\nF3  patients with BOTH sorts viable: %d of 54 %s\n",
            nrow(both), if (nrow(both) >= 30) "-> PASS" else "-> FAIL, DRTC is descriptive only"))

# F4: how far apart are the two rules?
w <- dcast(ok, patient + subset ~ rule, value.var = "n_drtc")
if (all(RULES %in% names(w))) {
  r1 <- w[[RULES[1]]]; r2 <- w[[RULES[2]]]
  cat(sprintf("F4  zero-bulk rule: median ratio %.1fx (primary/drop), range %.1f-%.1fx\n",
              median(r1 / pmax(r2, 1)), min(r1 / pmax(r2, 1)), max(r1 / pmax(r2, 1))))
  cat("    Any downstream conclusion that flips between these is NOT REPORTABLE.\n")
}
cat(sprintf("\nwrote %s and %s\n", file.path(OUT_DIR, "drtc_yield.csv"),
            file.path(OUT_DIR, "drtc_definition_table.csv")))
cat(sprintf("label sidecars: %d patients under %s\n", length(list.files(LAB_DIR)), LAB_DIR))
