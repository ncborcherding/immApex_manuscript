#!/usr/bin/env Rscript
# =============================================================================
# 20_phase3b_delta.R -- Phase 3b, the diagnostic delta arm
#
#   AR  D0 -> at-rejection draw   (44 patients)
#   STA D0 -> scheduled 6M draw   (49 patients)
#   prep is standard on BOTH draws for EVERY patient. Verified, not assumed.
#
# F16, and it is load-bearing: this asks DOES THE REPERTOIRE CHANGE AT REJECTION,
# not does baseline predict it. It is never merged with the prognostic D0 result
# and never described as prediction.
#
# F15 is UNEVALUABLE here: all 50 at-rejection draws carry timepoint = NA and
# there is no clinical metadata, so time since transplant does not exist in these
# data. The Sanders proxy (scripts/19) puts scheduled-draw timing effects at
# AUC 0.476 to 0.649, below the 0.70 bar, but that compares scheduled to
# scheduled. The Sigdel AR draw is event-triggered, so timing and the biology of
# the rejection episode are inseparable by construction.
#
# Both draws are rarefied to a common per-patient depth before differencing.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(pROC); library(glmnet); library(parallel)
})
source("R/core/utils.R"); source("R/pipeline/06c_increment.R")
SEED <- 20261119L; REPS <- 10L; CAP <- 20000L; N_PERM <- 2000L
NCORE <- max(1L, detectCores() - 2L)

m <- fread("output/Sigdel2022/Summaries/sigdel_sample_metadata.csv")
d0 <- m[timepoint == 0, .(sample_id, group, prep0 = prep, f0 = file_name)]
ar <- m[is_rejection_draw == TRUE, .(sample_id, prep2 = prep, f2 = file_name)]
st <- m[timepoint == 6 & prep == "standard" & group == "STA", .(sample_id, prep2 = prep, f2 = file_name)]
pairs <- rbind(merge(d0[group == "AR"], ar, by = "sample_id"),
               merge(d0[group == "STA"], st, by = "sample_id"))
stopifnot(all(pairs$prep0 == "standard"), all(pairs$prep2 == "standard"))
cat(sprintf("pairs: %d (%d AR, %d STA), prep standard on both draws for every patient\n",
            nrow(pairs), sum(pairs$group == "AR"), sum(pairs$group == "STA")))

rds <- function(fn) file.path("output/Sigdel2022/Objects/Processed", sub("\\.tsv$", ".rds", fn))
pairs[, `:=`(p0 = rds(f0), p2 = rds(f2))]
pairs <- pairs[file.exists(p0) & file.exists(p2)]
cat(sprintf("both files present: %d\n", nrow(pairs)))

rarefy_vec <- function(cnt, d) { i <- rep.int(seq_along(cnt), cnt); tabulate(i[sample.int(length(i), d)], nbins = length(cnt)) }
hill <- function(p, q) { p <- p[p > 0]; if (q == 1) exp(-sum(p * log(p))) else if (is.infinite(q)) 1/max(p) else sum(p^q)^(1/(1-q)) }
featurise <- function(cnt, aa) {
  k <- cnt > 0; cnt <- cnt[k]; aa <- aa[k]; p <- cnt/sum(cnt)
  c(hill_q0 = length(p), hill_q1 = hill(p,1), hill_q2 = hill(p,2), hill_qinf = hill(p,Inf),
    simpson_clonality = sqrt(sum(p^2)), shannon_clonality = 1 + sum(p*log(p))/log(length(p)),
    gini = sum((2*seq_along(sort(p)) - length(p) - 1) * sort(p))/(length(p)*sum(p)),
    d50 = sum(cumsum(sort(p, decreasing=TRUE)) <= 0.5)/length(p),
    top10_cum_freq = sum(sort(p, decreasing=TRUE)[seq_len(min(10,length(p)))]),
    cdr3_len_mean = sum(p*nchar(aa)), cdr3_len_sd = sqrt(sum(p*(nchar(aa) - sum(p*nchar(aa)))^2)))
}
one <- function(i) {
  a <- as.data.table(readRDS(pairs$p0[i])); b <- as.data.table(readRDS(pairs$p2[i]))
  cl <- function(x) x[!is.na(amino_acid) & nchar(amino_acid) > 0 & !is.na(count) & count > 0][, .(count = sum(count)), by = amino_acid]
  a <- cl(a); b <- cl(b)
  D <- min(sum(a$count), sum(b$count), CAP)
  if (D < 1000) return(NULL)
  acc <- replicate(REPS, {
    set.seed(SEED + 7919L*i + sample.int(1e6,1))
    featurise(rarefy_vec(b$count, D), b$amino_acid) - featurise(rarefy_vec(a$count, D), a$amino_acid)
  })
  c(list(sample_id = pairs$sample_id[i], group = pairs$group[i], depth = D),
    as.list(rowMeans(acc)))
}
set.seed(SEED)
res <- rbindlist(lapply(mclapply(seq_len(nrow(pairs)), function(i)
  tryCatch(one(i), error = function(e) NULL), mc.cores = NCORE), as.data.table), fill = TRUE)
cat(sprintf("delta features built for %d patients (%d AR, %d STA) | common depth median %s\n",
            nrow(res), sum(res$group=="AR"), sum(res$group=="STA"), format(median(res$depth), big.mark=",")))

FE <- setdiff(names(res), c("sample_id","group","depth"))
X <- as.matrix(res[, ..FE]); X[!is.finite(X)] <- 0
y <- as.integer(res$group == "AR")
f <- make_cv_folds(y, "repeated_stratified_kfold", k = 5, reps = 20, seed = 42L)
auc <- suppressWarnings(mean(auc_by_rep(gate_oof_auc(X, y, f, max_features = 5L, seed = 42L), y), na.rm = TRUE))
null <- unlist(mclapply(seq_len(N_PERM), function(j) {
  set.seed(42L + 7919L*j); yp <- sample(y)
  fp <- make_cv_folds(yp, "repeated_stratified_kfold", k = 5, reps = 3, seed = 42L + j)
  suppressWarnings(mean(auc_by_rep(gate_oof_auc(X, yp, fp, max_features = 5L, seed = 42L + j), yp), na.rm = TRUE))
}, mc.cores = NCORE))
p <- (1 + sum(null >= auc, na.rm = TRUE)) / (1 + sum(is.finite(null)))

cat("\n================ PHASE 3b, DIAGNOSTIC ================\n")
cat(sprintf("  AR-at-rejection vs STA-at-6M, delta from D0, depth-matched within patient\n"))
cat(sprintf("  n = %d (%d events) | AUC %.4f | permutation p = %.4f (null mean %.4f)\n",
            nrow(res), sum(y), auc, p, mean(null, na.rm = TRUE)))
cat("\n  This is a DIAGNOSTIC contrast. It is not prediction, and it is never merged\n")
cat("  with the prognostic D0 result. F15 could not be evaluated: Sigdel records no\n")
cat("  draw time for the at-rejection samples, so the timing of the AR draw and the\n")
cat("  biology of the rejection episode cannot be separated in these data.\n")
saveRDS(list(delta = res, auc = auc, p = p, null = null, features = FE),
        "output/Sigdel2022/Summaries/phase3b_delta.rds")
