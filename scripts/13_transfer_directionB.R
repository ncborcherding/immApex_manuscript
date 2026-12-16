#!/usr/bin/env Rscript
# =============================================================================
# 13_transfer_directionB.R -- Phase 3 Direction B, Sanders -> Sigdel
#
# Train on 54 Sanders under L1 (21 vs 33), max_features = 2 fixed by EPV, test
# on the 151 Sigdel working rows. The sealed 38 are NOT needed and NOT touched:
# nothing was fitted on the 151 in this direction.
#
# PRE-COMMITTED ASYMMETRIC READING, written before the number exists:
#   AUC <= 0.5          -> expected. One line, no claim.
#   lower CI bound > 0.5 -> NOT evidence of signal. A training cohort whose own
#     corrected AUC is 0.404 with 0 of 30 features surviving BH cannot yield a
#     predictive model. A positive is evidence of a shared nuisance axis, and
#     the mandatory branch below runs: regress the transferred score on depth,
#     templates per clonotype and Family D PC1. Only the residual AUC is
#     reportable, as a nuisance result.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(glmnet); library(pROC); library(digest)
})
source("R/core/utils.R"); source("R/pipeline/06b_external_validation.R")
SEED <- 42L; MAXF <- 2L; OUT <- "output/Summaries/Transfer"

for (f in c("depth","D","K3")) assert_gate_passed(f)
message("gate: depth, D, K3 eligible; T, V, J barred\n")

uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types=FALSE)
san <- uni %>% filter(tissue=="PBMC", timepoint==0)
dv  <- readRDS("output/Summaries/family_D_diversity_sanders.rds") %>%
         filter(tissue=="PBMC", timepoint==0)
dv  <- dv[match(san$sample_id, dv$sample_id), , drop=FALSE]
fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working; meta <- fr$meta
k3  <- readRDS("output/Objects/Features/kmer3_trimmed.rds")

DEPTH <- meta$depth; DCOLS <- intersect(meta$dfeat, names(dv))
Xtr <- cbind(as.matrix(san[, DEPTH, drop=FALSE]), as.matrix(dv[, DCOLS, drop=FALSE]),
             k3$X[match(san$sample_id, k3$ids), , drop=FALSE])
ytr <- as.integer(san$status_3mo %in% c("Borderline","Reject"))
cat(sprintf("train: %d Sanders, %d events, %d candidate features (EPV %.1f at maxf %d)\n",
            nrow(Xtr), sum(ytr), ncol(Xtr), sum(ytr)/(MAXF+length(DEPTH)), MAXF))

med <- apply(Xtr,2,function(z) median(z[is.finite(z)],na.rm=TRUE)); med[!is.finite(med)] <- 0
for (j in seq_len(ncol(Xtr))) Xtr[!is.finite(Xtr[,j]),j] <- med[j]
ctr <- colMeans(Xtr); scl <- apply(Xtr,2,sd); scl[!is.finite(scl)|scl<1e-12] <- 1
Xs <- sweep(sweep(Xtr,2,ctr,"-"),2,scl,"/")
cand <- setdiff(colnames(Xs), DEPTH)
pv <- vapply(cand, function(f) tryCatch(wilcox.test(Xs[,f] ~ ytr)$p.value, error=function(e) 1), numeric(1))
sel <- cand[order(pv)][seq_len(MAXF)]
cols <- c(DEPTH, sel)
cat(sprintf("selected: %s\n", paste(sel, collapse=", ")))
set.seed(SEED)
fit <- cv.glmnet(Xs[,cols,drop=FALSE], ytr, family="binomial", alpha=0.5,
                 penalty.factor=c(rep(0,length(DEPTH)), rep(1,length(sel))),
                 nfolds=10, standardize=FALSE)
co <- as.matrix(coef(fit, s="lambda.1se"))

Xte <- cbind(as.matrix(sig[, DEPTH, drop=FALSE]), as.matrix(sig[, DCOLS, drop=FALSE]),
             k3$X[match(sig$sample_id, k3$ids), , drop=FALSE])[, cols, drop=FALSE]
for (j in seq_len(ncol(Xte))) Xte[!is.finite(Xte[,j]),j] <- med[cols][j]
Xts <- sweep(sweep(Xte,2,ctr[cols],"-"),2,scl[cols],"/")
p <- as.numeric(1/(1+exp(-(Xts %*% co[-1,1] + co[1,1]))))
yte <- as.integer(sig$outcome == "NonStable")

a <- auc_both_directions(yte, p); cal <- cox_calibration(yte, p)
cat(sprintf("\n--- Sanders -> Sigdel, n %d (%d events) ---\n", a$n, a$n_events))
cat(sprintf("  AUC natural %.4f [%.3f, %.3f]\n", a$auc_natural, a$ci_low, a$ci_high))
cat(sprintf("  AUC auto    %.4f (direction '%s')%s\n", a$auc_auto, a$auto_direction,
            if (!identical(a$auto_direction,"<")) "   <-- DIRECTION DISCREPANCY" else ""))
cat(sprintf("  calibration intercept %+.3f slope %+.3f | Brier skill %+.4f\n",
            cal$intercept, cal$slope, cal$brier_skill))

cat("\n================ F12 ================\n")
if (isTRUE(a$ci_low > 0.5)) {
  cat("  Lower CI above 0.5. This is NOT evidence of signal. Mandatory nuisance branch:\n")
  nz <- data.frame(score = qlogis(pmin(pmax(p,1e-6),1-1e-6)),
                   depth = sig$log_n_nodes,
                   tpc   = sig$total_templates / pmax(sig$n_clonotypes,1),
                   dpc1  = prcomp(scale(as.matrix(sig[, DCOLS, drop=FALSE])))$x[,1])
  r <- residuals(lm(score ~ depth + tpc + dpc1, data = nz))
  ar <- auc_both_directions(yte, r)
  cat(sprintf("  residual AUC after depth + templates/clonotype + D PC1: %.4f [%.3f, %.3f]\n",
              ar$auc_natural, ar$ci_low, ar$ci_high))
  cat("  Only the residual is reportable, as a nuisance result.\n")
} else {
  cat(sprintf("  AUC %.4f with lower CI %.3f, not above 0.5. Expected. One line, no claim.\n",
              a$auc_natural, a$ci_low))
}
saveRDS(list(auc=a, cal=cal, selected=sel, p=p), file.path(OUT,"directionB_results.rds"))
cat(sprintf("\nwrote %s\n", file.path(OUT,"directionB_results.rds")))
