#!/usr/bin/env Rscript
# =============================================================================
# 21_depth_stability.R -- outcome-free choice of rarefaction depth for Family D
#
# THIS SCRIPT NEVER LOADS AN OUTCOME LABEL. That is the point. Choosing a
# rarefaction depth by sweeping it and keeping whichever value maximises an
# outcome metric is a researcher degree of freedom, and Phase 4 showed exactly
# what it buys: Delta_E was +0.0743 at 20,000 templates and +0.2227 at 2,500. A
# sweep-and-report would have produced a result three times stronger and equally
# false.
#
# The criterion is measurement RELIABILITY, which is a property of the feature
# and the depth, not of the biology:
#
#   ICC = var_between_patients / (var_between_patients + mean var_within_patient)
#
# var_within is the rarefaction-to-rarefaction variance for one patient, i.e.
# pure sampling noise. A feature is usable at a depth when between-patient
# differences are large relative to the noise in measuring them. ICC rises with
# depth and plateaus; the knee is the honest choice.
#
# Reported beside it: retention, which falls with depth. The decision is the
# trade of those two, declared BEFORE any outcome is computed.
#
# Usage: Rscript scripts/21_depth_stability.R [n_repeats]
# =============================================================================
suppressPackageStartupMessages({library(data.table); library(parallel)})
R_REP <- if (length(commandArgs(TRUE))) as.integer(commandArgs(TRUE)[1]) else 20L
DEPTHS <- c(500L, 1000L, 2500L, 5000L, 10000L, 20000L, 40000L)
SEED <- 20261119L
NCORE <- max(1L, detectCores() - 2L)
OUT <- "output/Summaries/DepthStability"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

hill <- function(p, q) { p <- p[p > 0]
  if (q == 1) exp(-sum(p * log(p))) else if (is.infinite(q)) 1/max(p) else sum(p^q)^(1/(1-q)) }
featurise <- function(cnt, aa) {
  k <- cnt > 0; cnt <- cnt[k]; aa <- aa[k]; p <- cnt/sum(cnt); n <- length(p)
  sp <- sort(p); mu <- sum(p*nchar(aa))
  c(hill_q0 = n, hill_q1 = hill(p,1), hill_q2 = hill(p,2), hill_qinf = hill(p,Inf),
    simpson_clonality = sqrt(sum(p^2)),
    shannon_clonality = if (n > 1) 1 + sum(p*log(p))/log(n) else NA_real_,
    gini = sum((2*seq_len(n) - n - 1) * sp)/(n*sum(sp)),
    d50 = sum(cumsum(sort(p, decreasing=TRUE)) <= 0.5)/n,
    top10_cum_freq = sum(sort(p, decreasing=TRUE)[seq_len(min(10,n))]),
    cdr3_len_mean = mu, cdr3_len_sd = sqrt(sum(p*(nchar(aa)-mu)^2))) }
rarefy_vec <- function(cnt, d) { i <- rep.int(seq_along(cnt), cnt); tabulate(i[sample.int(length(i), d)], nbins = length(cnt)) }

load_counts <- function(f) {
  d <- as.data.table(readRDS(f))
  d <- d[!is.na(amino_acid) & nchar(amino_acid) > 0 & !is.na(count) & count > 0]
  d[, .(count = sum(count)), by = amino_acid] }

COHORTS <- list(
  Sigdel = { f <- list.files("output/Sigdel2022/Objects/Processed", pattern="_D0_TCRB\\.rds$", full.names=TRUE)
             setNames(as.list(f), sub("_D0_TCRB\\.rds$","",basename(f))) },
  Sanders = { im <- fread("output/Objects/integrated_metadata.csv")
              s <- im[tissue=="PBMC" & grepl("PreTx", timePoint, ignore.case=TRUE)]
              p <- file.path("output/Objects/Processed", sub("\\.gz$",".rds", s$file_name))
              ok <- file.exists(p); setNames(as.list(p[ok]), s$sample_id[ok]) })

all_rows <- list()
for (co in names(COHORTS)) {
  files <- COHORTS[[co]]
  message(sprintf("\n=== %s: %d samples, %d depths x %d repeats ===", co, length(files), length(DEPTHS), R_REP))
  cts <- mclapply(files, function(f) tryCatch(load_counts(f), error=function(e) NULL), mc.cores = NCORE)
  cts <- Filter(Negate(is.null), cts)
  tot <- vapply(cts, function(d) sum(d$count), numeric(1))

  for (D in DEPTHS) {
    use <- names(cts)[tot >= D]
    if (length(use) < 10L) { message(sprintf("  depth %6s: only %d samples, skipped", format(D,big.mark=","), length(use))); next }
    res <- mclapply(use, function(sid) {
      d <- cts[[sid]]
      m <- vapply(seq_len(R_REP), function(r) {
        set.seed(SEED + 7919L*r + sum(utf8ToInt(sid)))
        featurise(rarefy_vec(d$count, D), d$amino_acid) }, numeric(11))
      list(mean = rowMeans(m, na.rm=TRUE), var = apply(m, 1, var, na.rm=TRUE))
    }, mc.cores = NCORE)
    M <- do.call(rbind, lapply(res, `[[`, "mean"))
    W <- do.call(rbind, lapply(res, `[[`, "var"))
    icc <- vapply(seq_len(ncol(M)), function(j) {
      vb <- var(M[,j], na.rm=TRUE); vw <- mean(W[,j], na.rm=TRUE)
      if (!is.finite(vb) || !is.finite(vw) || (vb+vw) <= 0) NA_real_ else vb/(vb+vw) }, numeric(1))
    names(icc) <- colnames(M)
    all_rows[[length(all_rows)+1L]] <- data.table(cohort=co, depth=D, retained=length(use),
                                                  total=length(cts), feature=names(icc), icc=icc)
    message(sprintf("  depth %6s: %3d/%3d retained | median ICC %.3f | n features ICC>0.8: %d/11",
                    format(D,big.mark=","), length(use), length(cts), median(icc,na.rm=TRUE), sum(icc>0.8,na.rm=TRUE)))
  }
}
res <- rbindlist(all_rows)
fwrite(res, file.path(OUT, "family_D_depth_icc.csv"))
cat(sprintf("\nwrote %s\n", file.path(OUT, "family_D_depth_icc.csv")))
