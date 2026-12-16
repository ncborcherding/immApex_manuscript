#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Phase 0: lock the Sigdel D0 confirmatory holdout.
#
# Draws a 20% outcome-stratified holdout from the 189 Sigdel D0 patients and
# writes an immutable manifest. Nothing downstream may read the held-out ids
# until the primary increment is locked and written to the model ledger.
#
# This holdout is clean with respect to FUTURE decisions only. The size-floor
# sweep (c(0,1000,5000,7660)) and the max_features sweep (c(4,18)) already
# happened on these patients. Both are discarded by the approved plan, which is
# what makes a fresh holdout defensible, but it is not a holdout locked before
# anyone looked. That sentence belongs in Methods.
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr) })

HOLDOUT_SEED <- 20261117L
HOLDOUT_FRAC <- 0.20

root        <- normalizePath(".")
unified_rds <- "output/Sigdel2022/Summaries/unified_graph_metrics.rds"
manifest_fp <- "output/Sigdel2022/Summaries/holdout_manifest.csv"
ledger_fp   <- "output/Sigdel2022/Summaries/model_ledger.csv"

if (file.exists(manifest_fp)) {
  stop("Holdout manifest already exists at ", manifest_fp,
       ". Refusing to redraw. Delete it deliberately if you truly intend to re-randomise.")
}

u <- readRDS(unified_rds)

stopifnot(nrow(u) == 189L,
          all(u$timepoint == 0),
          all(u$prep == "standard"),
          !any(duplicated(u$sample_id)))

u$y <- as.integer(u$outcome == "NonStable")
stopifnot(sum(u$y) == 91L, sum(1L - u$y) == 98L)

set.seed(HOLDOUT_SEED)
pick <- function(ids, n) sort(sample(ids, n))

ar_ids  <- sort(u$sample_id[u$y == 1L])
sta_ids <- sort(u$sample_id[u$y == 0L])

n_ar_hold  <- round(length(ar_ids)  * HOLDOUT_FRAC)   # 18
n_sta_hold <- round(length(sta_ids) * HOLDOUT_FRAC)   # 20

hold_ids <- c(pick(ar_ids, n_ar_hold), pick(sta_ids, n_sta_hold))

manifest <- u %>%
  transmute(sample_id,
            group,
            outcome,
            n_nodes,
            split = ifelse(sample_id %in% hold_ids, "holdout", "working")) %>%
  arrange(split, sample_id)

commit <- tryCatch(system("git rev-parse HEAD", intern = TRUE)[1], error = function(e) NA_character_)

attr_lines <- c(
  sprintf("# Sigdel D0 confirmatory holdout, locked %s", Sys.Date()),
  sprintf("# seed=%d frac=%.2f commit=%s", HOLDOUT_SEED, HOLDOUT_FRAC, commit),
  "# Held-out ids must not be read until the primary increment is locked."
)
writeLines(attr_lines, manifest_fp)
suppressWarnings(
  write.table(manifest, manifest_fp, sep = ",", row.names = FALSE,
              qmethod = "double", append = TRUE)
)

tab <- table(manifest$split, manifest$group)
cat("\n--- holdout lock ---\n")
print(tab)
cat(sprintf("\nworking: n=%d (%d events)\nholdout: n=%d (%d events)\n",
            sum(manifest$split == "working"),
            sum(manifest$split == "working" & manifest$outcome == "NonStable"),
            sum(manifest$split == "holdout"),
            sum(manifest$split == "holdout" & manifest$outcome == "NonStable")))
cat(sprintf("seed=%d commit=%s\n", HOLDOUT_SEED, substr(commit, 1, 7)))
cat("manifest ->", manifest_fp, "\n")

if (!file.exists(ledger_fp)) {
  writeLines(paste(c("timestamp","family","estimand","seed","n","n_events",
                     "n_features","result","note"), collapse = ","), ledger_fp)
  cat("ledger   ->", ledger_fp, " (created, append-only)\n")
}
