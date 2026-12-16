#!/usr/bin/env Rscript
# =============================================================================
# 14_build_esm_corpus.R -- Phase 4 step 1
#
# One row per patient at baseline. Rarefy to 20,000 templates x 10 repeats, take
# the top K = 1,000 clonotypes in each draw, trim the conserved anchors.
#
# Fixed K is what makes the per-patient vector depth-invariant BY CONSTRUCTION,
# rather than by a correction applied afterwards. Trimming matters because the
# conserved C...F/W framework is where the assay artifact lives: trimming moved
# 3-mer cohort AUC from 0.574 to 0.468.
#
# Writes a long table of (sample_id, cohort, rep, seq, weight) plus the unique
# sequence vocabulary that gets embedded. A per-sequence embedding is a pure
# function of the string, so the cache is leakage-proof and shared across
# cohorts and folds. BANNED and not done anywhere here: any pooled codebook
# (k-means, Leiden, UMAP, Mal-ID cluster occupancy). Fitting across patients
# reintroduces the groupWeights leak in a new costume.
#
# Usage: Rscript scripts/14_build_esm_corpus.R [pilot|full]
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(parallel)
})
MODE  <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "pilot"
DEPTH <- 20000L; REPS <- 10L; TOPK <- 1000L; TRIM <- 3L; SEED <- 20261119L
NCORE <- max(1L, detectCores() - 2L)
OUT   <- "output/Objects/ESM"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds"); sig <- fr$working
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)

im <- fread("output/Objects/integrated_metadata.csv")
sa <- im[tissue == "PBMC" & grepl("PreTx", timePoint, ignore.case = TRUE) &
         sample_id %in% san$sample_id]
sa[, rds := file.path("output/Objects/Processed", sub("\\.gz$", ".rds", file_name))]
sa <- sa[file.exists(rds)]
sa_jobs <- lapply(seq_len(nrow(sa)), function(i)
  list(f = sa$rds[i], sid = sa$sample_id[i], co = "Sanders"))

sf  <- list.files("output/Sigdel2022/Objects/Processed", pattern = "_D0_TCRB\\.rds$", full.names = TRUE)
sid <- sub("_D0_TCRB\\.rds$", "", basename(sf))
ok  <- sid %in% sig$sample_id
si_jobs <- lapply(which(ok), function(i) list(f = sf[i], sid = sid[i], co = "Sigdel"))

if (MODE == "pilot") {
  set.seed(SEED)
  sa_jobs <- sa_jobs[sort(sample(length(sa_jobs), 20L))]
  si_jobs <- si_jobs[sort(sample(length(si_jobs), 20L))]
}
jobs <- c(sa_jobs, si_jobs)
message(sprintf("[%s] %d patients (Sanders %d, Sigdel %d) | depth %d x %d reps, top %d, trim %d",
                MODE, length(jobs), length(sa_jobs), length(si_jobs), DEPTH, REPS, TOPK, TRIM))

rarefy_vec <- function(cnt, d) {
  idx <- rep.int(seq_along(cnt), cnt)
  tabulate(idx[sample.int(length(idx), d)], nbins = length(cnt))
}

one <- function(j) {
  d <- as.data.table(readRDS(j$f))
  d <- d[!is.na(count) & count > 0 & !is.na(amino_acid) & nchar(amino_acid) >= 2L * TRIM + 3L]
  d <- d[, .(count = sum(count)), by = amino_acid]
  tot <- sum(d$count)
  if (tot < DEPTH) return(data.table(sample_id = j$sid, cohort = j$co,
                                     rep = NA_integer_, seq = NA_character_,
                                     weight = NA_real_, status = "below_depth"))
  out <- vector("list", REPS)
  for (r in seq_len(REPS)) {
    set.seed(SEED + 7919L * r + sum(utf8ToInt(j$sid)))
    cnt <- rarefy_vec(d$count, DEPTH)
    k   <- which(cnt > 0)
    o   <- k[order(cnt[k], decreasing = TRUE)][seq_len(min(TOPK, length(k)))]
    s   <- substr(d$amino_acid[o], 1L + TRIM, nchar(d$amino_acid[o]) - TRIM)
    w   <- cnt[o]
    keep <- nchar(s) >= 3L
    out[[r]] <- data.table(sample_id = j$sid, cohort = j$co, rep = r,
                           seq = s[keep], weight = w[keep] / sum(w[keep]),
                           status = "ok")
  }
  rbindlist(out)
}

t0 <- Sys.time()
res <- rbindlist(mclapply(jobs, function(j)
  tryCatch(one(j), error = function(e) NULL), mc.cores = NCORE), fill = TRUE)
message(sprintf("  built in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

bad <- res[status != "ok"]
if (nrow(bad)) message(sprintf("  %d patients below %d templates: %s",
                               nrow(bad), DEPTH, paste(bad$sample_id, collapse = ", ")))
res <- res[status == "ok"]
vocab <- sort(unique(res$seq))
message(sprintf("  rows %s | unique sequences %s (%.1f%% of rows)",
                format(nrow(res), big.mark = ","), format(length(vocab), big.mark = ","),
                100 * length(vocab) / nrow(res)))
message(sprintf("  length: median %d, range %d-%d", median(nchar(vocab)), min(nchar(vocab)), max(nchar(vocab))))

sfx <- if (MODE == "pilot") "_pilot" else ""
saveRDS(res, file.path(OUT, sprintf("corpus%s.rds", sfx)))
writeLines(vocab, file.path(OUT, sprintf("vocab%s.txt", sfx)))
message(sprintf("wrote %s and %s", file.path(OUT, sprintf("corpus%s.rds", sfx)),
                file.path(OUT, sprintf("vocab%s.txt", sfx))))
