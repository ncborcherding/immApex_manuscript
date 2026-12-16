#!/usr/bin/env Rscript
# =============================================================================
# 08b_drtc_depth_sensitivity.R
#
# F5 fired on the unrarefied run: the number of surviving DRTC correlates with
# pi0 = N_sort/(N_sort + N_bulk) at rho = +0.714 under the primary zero-bulk
# rule. That means the DRTC count is substantially a function of how deep the
# MLR sort was relative to the matched bulk, which is a property of the library
# rather than of the patient's alloreactive compartment.
#
# This runs the pre-declared fix: rarefy BOTH sides to a common depth, which
# forces pi0 = 0.5 and removes the asymmetry by construction, then re-measure.
#
# Writes output/Summaries/DRTC/drtc_depth_sensitivity.csv
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(yaml); library(parallel)
})
source("R/core/utils.R")

cfg   <- yaml::read_yaml("config/config.yml")
RULES <- c("add_one_denominator", "drop")
REPS  <- 10L
CAP   <- 20000L
SEED  <- 20261118L
OUT   <- "output/Summaries/DRTC"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

meta  <- fread("output/Objects/integrated_metadata.csv")
sorts <- list.files("output/Objects/DRTC", pattern = "^[^/]+_(CD4|CD8)\\.rds$",
                    full.names = TRUE)

# Multivariate hypergeometric subsample of a count vector, without replacement.
rarefy_vec <- function(cnt, depth) {
  idx <- rep.int(seq_along(cnt), cnt)
  tabulate(idx[sample.int(length(idx), depth)], nbins = length(cnt))
}

collapse <- function(x) {
  x <- as.data.table(x)
  x <- x[!is.na(amino_acid) & nchar(amino_acid) > 0 & !is.na(count) & count > 0]
  x[, .(count = sum(count)), by = .(amino_acid, v)]
}

one_pair <- function(f) {
  b  <- basename(f)
  pid <- sub("_(CD4|CD8)\\.rds$", "", b)
  sub <- sub("^.*_(CD4|CD8)\\.rds$", "\\1", b)
  bulk <- load_pretx_bulk(pid, meta); if (is.null(bulk)) return(NULL)

  s <- collapse(readRDS(f)); bk <- collapse(bulk)
  N_S <- sum(s$count); N_B <- sum(bk$count)
  D <- min(N_S, N_B, CAP)
  if (D < 1000) return(data.table(patient = pid, subset = sub, depth = D,
                                  status = "below_1000_templates"))

  out <- vector("list", REPS)
  for (r in seq_len(REPS)) {
    set.seed(SEED + 7919L * r + sum(utf8ToInt(paste0(pid, sub))))
    sr <- copy(s);  sr[, count := rarefy_vec(s$count,  D)]
    br <- copy(bk); br[, count := rarefy_vec(bk$count, D)]
    sr <- sr[count > 0]; br <- br[count > 0]
    row <- data.table(patient = pid, subset = sub, rep = r, depth = D)
    for (rule in RULES) {
      t <- drtc_differential_abundance(sr, br, cfg, zero_bulk_rule = rule)
      row[[paste0("n_drtc_", rule)]] <- if (is.null(t) || !nrow(t)) 0L else sum(t$is_drtc)
      row[[paste0("n_testable_", rule)]] <- if (is.null(t)) 0L else nrow(t)
    }
    row$n_sort_clones <- nrow(sr)
    row$pi0_rarefied  <- 0.5   # by construction
    row$pi0_raw       <- N_S / (N_S + N_B)
    out[[r]] <- row
  }
  rbindlist(out, fill = TRUE)
}

message(sprintf("Depth-matched DRTC sensitivity: %d pairs x %d repeats ...",
                length(sorts), REPS))
res <- rbindlist(mclapply(sorts, function(f)
  tryCatch(one_pair(f), error = function(e) NULL),
  mc.cores = max(1L, detectCores() - 2L)), fill = TRUE)
fwrite(res, file.path(OUT, "drtc_depth_sensitivity.csv"))

ok <- res[!is.na(rep)]
agg <- ok[, lapply(.SD, median), by = .(patient, subset, depth, pi0_raw),
          .SDcols = patterns("^n_drtc_|^n_sort_clones")]

cat("\n============ depth-matched DRTC sensitivity ============\n")
cat(sprintf("pairs %d | common depth: median %s, range %s-%s templates\n",
            nrow(agg), format(median(agg$depth), big.mark = ","),
            format(min(agg$depth), big.mark = ","), format(max(agg$depth), big.mark = ",")))
for (rule in RULES) {
  col <- paste0("n_drtc_", rule)
  frac <- agg[[col]] / agg$n_sort_clones
  rho  <- suppressWarnings(cor(agg[[col]], agg$pi0_raw, method = "spearman"))
  cat(sprintf("\n-- %s --\n", rule))
  cat(sprintf("   DRTC as %% of (rarefied) sort clones: median %.1f%%  IQR %.1f-%.1f%%\n",
              100 * median(frac), 100 * quantile(frac, .25), 100 * quantile(frac, .75)))
  cat(sprintf("   F5  rho(n_drtc, pi0_raw) after depth matching = %+.3f  %s\n", rho,
              if (!is.na(rho) && abs(rho) > 0.5) "-> STILL FIRES" else "-> resolved"))
}
r1 <- agg[[paste0("n_drtc_", RULES[1])]]; r2 <- agg[[paste0("n_drtc_", RULES[2])]]
cat(sprintf("\nF4  zero-bulk rule ratio after depth matching: median %.1fx (was 6.6x raw)\n",
            median(r1 / pmax(r2, 1))))
cat(sprintf("\nwrote %s\n", file.path(OUT, "drtc_depth_sensitivity.csv")))
