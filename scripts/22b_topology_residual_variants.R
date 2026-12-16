#!/usr/bin/env Rscript
# =============================================================================
# 22b_topology_residual_variants.R -- post-processing of 22's replicate matrix.
# No network is rebuilt. Reads output/Summaries/DepthStability/topology_replicates.rds
#
# Three things 22 did not cover:
#
# 1. IS SIZE ITSELF THE BATCH AXIS AT MATCHED DEPTH? The pipeline residualises
#    on log10(n_nodes + 1) (add_size_normalized_metrics, size_col = "n_nodes"),
#    NOT on sequencing depth. The depth gate (cohort AUC 0.5675) therefore does
#    not speak to the regressor actually used. Measured here: cohort separability
#    of n_nodes and n_edges after rarefaction to a common template count.
#
# 2. THE PIPELINE'S method = "auto" FITS A QUADRATIC/GAM when the quadratic term
#    beats linear at p < 0.01 (determine_size_correction_method). Script 22 used
#    linear only, which is the weaker correction. Residual ICC is recomputed with
#    the quadratic term so the measurement matches the implementation.
#
# 3. HOW MUCH BETWEEN-PATIENT SIGNAL SURVIVES IN ABSOLUTE TERMS, as the ratio of
#    residual to raw between-patient SD. An ICC can hold up while the surviving
#    signal shrinks to nothing, and the ratio is what shows that.
#
# NO OUTCOME LABEL IS LOADED.
# =============================================================================
suppressPackageStartupMessages({library(data.table); library(pROC)})
source("R/core/utils.R")
OUT <- "output/Summaries/DepthStability"
RAW <- readRDS(file.path(OUT, "topology_replicates.rds"))
TOPO <- c("density","mean_degree","sd_degree","modularity","n_communities",
          "n_components","giant_comp_frac","global_clust_coef","mean_local_clust",
          "mean_local_clust_weighted","max_kcore","mean_kcore","frac_in_max_core",
          "degree_variance","degree_cv","degree_entropy","mean_strength",
          "sd_strength","mean_edge_weight","strength_variance","strength_cv")

icc_of <- function(val, pid) {
  ok <- is.finite(val); if (!any(ok)) return(c(vb=NA_real_, vw=NA_real_, icc=NA_real_))
  val <- val[ok]; pid <- pid[ok]
  mu <- tapply(val, pid, mean); vr <- tapply(val, pid, var)
  vb <- var(mu, na.rm=TRUE); vw <- mean(vr, na.rm=TRUE)
  if (!is.finite(vb) || !is.finite(vw) || (vb+vw) <= 0) return(c(vb=vb, vw=vw, icc=NA_real_))
  c(vb=vb, vw=vw, icc=vb/(vb+vw))
}

cat("\n======== 1. IS SIZE ITSELF A BATCH AXIS AT MATCHED DEPTH? ========\n")
for (D in sort(unique(RAW$depth))) {
  P <- RAW[depth==D, .(n_nodes=mean(n_nodes, na.rm=TRUE), n_edges=mean(n_edges, na.rm=TRUE),
                       cohort=cohort[1]), by=sample_id]
  g <- as.integer(P$cohort=="Sigdel")
  cat(sprintf("depth %6s (n=%d: %d Sigdel, %d Sanders)\n", format(D, big.mark=","),
              nrow(P), sum(g==1L), sum(g==0L)))
  cat(sprintf("  n_nodes  cohort AUC %.4f | median Sigdel %s  Sanders %s\n", auc_sym(g, P$n_nodes),
      format(round(median(P$n_nodes[g==1L])), big.mark=","), format(round(median(P$n_nodes[g==0L])), big.mark=",")))
  cat(sprintf("  n_edges  cohort AUC %.4f | median Sigdel %s  Sanders %s\n", auc_sym(g, P$n_edges),
      format(round(median(P$n_edges[g==1L])), big.mark=","), format(round(median(P$n_edges[g==0L])), big.mark=",")))
}

cat("\n======== 2+3. QUADRATIC RESIDUAL (method = \"auto\") AND SURVIVING SIGNAL ========\n")
res <- list()
for (co in unique(RAW$cohort)) for (D in sort(unique(RAW$depth))) {
  S <- RAW[cohort==co & depth==D]; if (!nrow(S)) next
  lK <- log10(S$n_nodes + 1)                       # the pipeline's own transform
  for (f in TOPO) {
    y <- S[[f]]; ok <- is.finite(y) & is.finite(lK)
    if (sum(ok) < 20L || var(y[ok]) < 1e-18) next
    m1 <- lm(y[ok] ~ lK[ok]); m2 <- lm(y[ok] ~ lK[ok] + I(lK[ok]^2))
    p_q <- tryCatch(anova(m1, m2)$`Pr(>F)`[2], error=function(e) NA_real_)
    auto <- if (!is.na(p_q) && p_q < 0.01) "quadratic" else "linear"
    r1 <- rep(NA_real_, length(y)); r1[ok] <- residuals(m1)
    r2 <- rep(NA_real_, length(y)); r2[ok] <- residuals(m2)
    a0 <- icc_of(y, S$sample_id); a1 <- icc_of(r1, S$sample_id); a2 <- icc_of(r2, S$sample_id)
    ra <- if (auto == "quadratic") a2 else a1
    res[[length(res)+1L]] <- data.table(cohort=co, depth=D, feature=f,
      auto_method=auto, p_quadratic=p_q, r2_lin=summary(m1)$r.squared, r2_quad=summary(m2)$r.squared,
      icc_raw=a0[["icc"]], icc_lin=a1[["icc"]], icc_quad=a2[["icc"]], icc_auto=ra[["icc"]],
      sd_between_raw=sqrt(a0[["vb"]]), sd_between_auto=sqrt(ra[["vb"]]),
      signal_kept=sqrt(ra[["vb"]])/sqrt(a0[["vb"]]))
  }
}
V <- rbindlist(res)
fwrite(V, file.path(OUT, "topology_residual_variants.csv"))
for (co in unique(V$cohort)) for (D in sort(unique(V$depth))) {
  S <- V[cohort==co & depth==D]; if (!nrow(S)) next
  cat(sprintf("\n-- %s, depth %s --  auto picks quadratic for %d/%d features\n",
              co, format(D, big.mark=","), sum(S$auto_method=="quadratic"), nrow(S)))
  cat(sprintf("   median: R2 lin %.3f quad %.3f | ICC raw %.3f -> auto %.3f | between-patient SD kept %.1f%%\n",
      median(S$r2_lin,na.rm=TRUE), median(S$r2_quad,na.rm=TRUE), median(S$icc_raw,na.rm=TRUE),
      median(S$icc_auto,na.rm=TRUE), 100*median(S$signal_kept,na.rm=TRUE)))
  print(S[order(-r2_lin)][, .(feature, auto=auto_method, r2_lin=round(r2_lin,3),
        icc_raw=round(icc_raw,3), icc_auto=round(icc_auto,3),
        pct_sd_kept=round(100*signal_kept,1))], nrows=25)
}
cat(sprintf("\nwrote %s\n", file.path(OUT, "topology_residual_variants.csv")))
