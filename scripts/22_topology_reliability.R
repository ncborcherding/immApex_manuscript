#!/usr/bin/env Rscript
# =============================================================================
# 22_topology_reliability.R -- is a size-residualised topology feature still a
#                              measurement, or is it the noise floor?
#
# THIS SCRIPT NEVER LOADS AN OUTCOME LABEL. Same rule as 21_depth_stability.R.
# It uses `cohort` as a label, which is the gate's own target, not an outcome.
#
# WHY. Topology features are ~65% size within a cohort (median R^2 0.649,
# degree_entropy 0.985). Residualising on size therefore keeps 1.5-35% of a
# feature's variance. Nothing has ever checked whether THAT REMAINDER IS
# REPRODUCIBLE. If it is not, residualisation produces a feature that is
# formally decontaminated and informationally empty, which would explain why
# modularity at cohort AUC 0.634 after residualisation still contributed
# nothing to prediction (Delta_T = +0.0022, p = 0.154).
#
# CRITICAL POINT ABOUT THE SIZE VARIABLE. After rarefaction to a fixed template
# count the sequencing depth N is constant by construction, so regressing on
# log N is degenerate. What still varies, and what the graph metrics actually
# depend on, is the surviving clonotype count K_m:
#
#   E[K_m] = sum_i [ 1 - C(N-n_i, m)/C(N, m) ]
#
# which is a function of the whole abundance vector, not of m. So the size axis
# post-rarefaction is log(n_nodes), and that is the primary regressor here.
# Using it is the STRONGEST form of the method: if residualisation fails with
# the correct size variable, it fails with any.
#
# WHAT IS MEASURED, per cohort and depth, from R independent rarefactions of
# each patient:
#   icc_raw     ICC of the feature             ) ICC = vb / (vb + vw)
#   icc_resid   ICC of the size-residual       ) vb between patients
#   r2_K        R^2 of feature on log(n_nodes) ) vw mean within patient
# and, pooled across cohorts on patient means:
#   cohort_auc_raw / cohort_auc_resid   does residualising remove the batch axis
#   slope_sigdel / slope_sanders        is the size->topology SLOPE cohort-specific
#
# The slope comparison is the decisive one for method choice. Residualising on a
# COMMON slope b_hat leaves
#   r_ij = alpha_j + (beta_j - b_hat) log K_ij + e_ij
# so the cohort intercept survives in full and a slope difference survives too.
#
# Usage: Rscript scripts/22_topology_reliability.R [n_repeats] [depths,csv]
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(igraph)
  library(parallel); library(immApex); library(yaml)
})
source("R/core/utils.R")

a      <- commandArgs(trailingOnly = TRUE)
R_REP  <- if (length(a) >= 1) as.integer(a[1]) else 12L
DEPTHS <- if (length(a) >= 2) as.integer(strsplit(a[2], ",")[[1]]) else c(5000L, 20000L)
PRIMARY_DEPTH <- max(DEPTHS)           # 20,000 is the depth the 0.687 number used
SEED   <- 20261119L
NCORE  <- max(1L, detectCores() - 2L)
OUT    <- "output/Summaries/DepthStability"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cfg <- yaml::read_yaml("config/config.yml")
RES <- tryCatch(readRDS("output/Objects/Metrics/louvain_resolution_optimization.rds")$optimal_resolution,
                error = function(e) cfg$network$community_resolution %||% 1.0)
THRESH <- cfg$network$distance_threshold %||% 0.3
NORM   <- cfg$network$distance_normalization %||% "length"
FILTV  <- cfg$network$filter_v_gene %||% TRUE
MIN_NODES <- cfg$network$min_network_nodes %||% 10L

message(sprintf("reps %d | depths %s | louvain resolution %.2f | threshold %.2f | cores %d",
                R_REP, paste(format(DEPTHS, big.mark=","), collapse=", "), RES, THRESH, NCORE))

# -------------------------------------------------------------- features -----
# The 21 canonical topology features, computed exactly as
# calculate_enhanced_network_metrics() does with skip_expensive = TRUE.
TOPO <- c("density","mean_degree","sd_degree","modularity","n_communities",
          "n_components","giant_comp_frac","global_clust_coef","mean_local_clust",
          "mean_local_clust_weighted","max_kcore","mean_kcore","frac_in_max_core",
          "degree_variance","degree_cv","degree_entropy","mean_strength",
          "sd_strength","mean_edge_weight","strength_variance","strength_cv")
NA_ROW <- setNames(rep(NA_real_, length(TOPO) + 2L), c(TOPO, "n_nodes", "n_edges"))

topo_metrics <- function(sub) {
  if (nrow(sub) < MIN_NODES) return(NA_ROW)
  ne <- tryCatch(immApex::buildNetwork(input.data = as.data.frame(sub), seq_col = "amino_acid",
                                       v_col = "v", filter.v = FILTV, normalize = NORM,
                                       ids = sub$amino_acid, threshold = THRESH),
                 error = function(e) NULL)
  if (is.null(ne) || nrow(ne) == 0) return(NA_ROW)
  ne$weight <- pmax(1 - ne$dist, 0.01)
  g  <- igraph::graph_from_data_frame(ne, directed = FALSE)
  nv <- igraph::vcount(g)
  w  <- igraph::E(g)$weight

  deg <- as.numeric(igraph::degree(g))
  st  <- as.numeric(igraph::strength(g, weights = w))
  cl  <- as.numeric(igraph::transitivity(g, type = "local"));    cl[is.nan(cl)] <- 0
  clw <- tryCatch(as.numeric(igraph::transitivity(g, type = "weighted", weights = w)),
                  error = function(e) rep(NA_real_, nv));         clw[is.nan(clw)] <- 0
  set.seed(42)   # the pipeline's own seed for community detection
  comm <- igraph::cluster_louvain(g, weights = w, resolution = RES)
  kc   <- as.numeric(igraph::coreness(g))
  dfq  <- table(deg) / length(deg)

  c(density                   = safe_density(g),
    mean_degree               = mean(deg),
    sd_degree                 = sd(deg),
    modularity                = igraph::modularity(comm),
    n_communities             = length(unique(igraph::membership(comm))),
    n_components              = igraph::components(g)$no,
    giant_comp_frac           = giant_component_fraction(g),
    global_clust_coef         = if (nv > 2) igraph::transitivity(g, type = "global") else NA_real_,
    mean_local_clust          = mean(cl, na.rm = TRUE),
    mean_local_clust_weighted = mean(clw, na.rm = TRUE),
    max_kcore                 = max(kc, na.rm = TRUE),
    mean_kcore                = mean(kc, na.rm = TRUE),
    frac_in_max_core          = sum(kc == max(kc)) / nv,
    degree_variance           = var(deg, na.rm = TRUE),
    degree_cv                 = if (mean(deg) > 0) sd(deg)/mean(deg) else NA_real_,
    degree_entropy            = -sum(dfq * log2(dfq + 1e-10)),
    mean_strength             = mean(st),
    sd_strength               = sd(st),
    mean_edge_weight          = mean(w),
    strength_variance         = var(st, na.rm = TRUE),
    strength_cv               = if (mean(st) > 0) sd(st)/mean(st) else NA_real_,
    n_nodes                   = nv,
    n_edges                   = igraph::ecount(g))
}

rarefy_keep <- function(cnt, m) {
  i <- rep.int(seq_along(cnt), cnt)
  tabulate(i[sample.int(length(i), m)], nbins = length(cnt)) > 0
}
load_cv <- function(f) {
  d <- as.data.table(readRDS(f))
  d <- d[!is.na(amino_acid) & nchar(amino_acid) > 0 & !is.na(v) & !is.na(count) & count > 0]
  d[, .(count = sum(count)), by = .(amino_acid, v)]
}

# ------------------------------------------------------------------ units ----
# Sigdel: the 151-patient working set. The sealed 38 stay sealed even for a
# feature-only measurement, for the same reason the cohort gate left them out.
fr <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig_f <- list.files("output/Sigdel2022/Objects/Processed", pattern = "_D0_TCRB\\.rds$", full.names = TRUE)
sig_id <- sub("_D0_TCRB\\.rds$", "", basename(sig_f))
keep <- sig_id %in% fr$working$sample_id
stopifnot(sum(keep) == nrow(fr$working))
im <- fread("output/Objects/integrated_metadata.csv")
sa <- im[tissue == "PBMC" & grepl("PreTx", timePoint, ignore.case = TRUE)]
sa_p <- file.path("output/Objects/Processed", sub("\\.gz$", ".rds", sa$file_name))
stopifnot(all(file.exists(sa_p)))
FILES <- list(Sigdel  = setNames(as.list(sig_f[keep]), sig_id[keep]),
              Sanders = setNames(as.list(sa_p), sa$sample_id))
message(sprintf("units: Sigdel %d, Sanders %d", length(FILES$Sigdel), length(FILES$Sanders)))

# -------------------------------------------------------- replicate matrix ---
rows <- list()
for (co in names(FILES)) {
  cts <- mclapply(FILES[[co]], function(f) tryCatch(load_cv(f), error = function(e) NULL),
                  mc.cores = NCORE)
  cts <- Filter(Negate(is.null), cts)
  tot <- vapply(cts, function(d) sum(d$count), numeric(1))
  for (D in DEPTHS) {
    use <- names(cts)[tot >= D]
    if (length(use) < 10L) { message(sprintf("  %s depth %s: %d samples, skipped", co, format(D, big.mark=","), length(use))); next }
    t0 <- proc.time()[3]
    res <- mclapply(use, function(sid) {
      d <- cts[[sid]]
      out <- vapply(seq_len(R_REP), function(r) {
        set.seed(SEED + 7919L * r + sum(utf8ToInt(sid)))
        topo_metrics(d[rarefy_keep(d$count, D)])
      }, numeric(length(NA_ROW)))
      data.table(sample_id = sid, rep = seq_len(R_REP), t(out))
    }, mc.cores = NCORE)
    bad <- !vapply(res, is.data.table, logical(1))
    if (any(bad)) message(sprintf("  %s depth %s: %d workers failed", co, format(D, big.mark=","), sum(bad)))
    dt <- rbindlist(res[!bad])
    dt[, `:=`(cohort = co, depth = D)]
    rows[[length(rows) + 1L]] <- dt
    message(sprintf("  %s depth %6s: %3d/%3d patients x %d reps in %.0fs | median n_nodes %s",
                    co, format(D, big.mark = ","), length(use), length(cts), R_REP,
                    proc.time()[3] - t0, format(round(median(dt$n_nodes, na.rm = TRUE)), big.mark = ",")))
  }
}
RAW <- rbindlist(rows, use.names = TRUE)
saveRDS(RAW, file.path(OUT, "topology_replicates.rds"))

# ------------------------------------------------------------------- ICC -----
icc_of <- function(val, pid) {
  ok <- is.finite(val); if (!any(ok)) return(c(vb = NA_real_, vw = NA_real_, icc = NA_real_))
  val <- val[ok]; pid <- pid[ok]
  mu <- tapply(val, pid, mean); vr <- tapply(val, pid, var)
  vb <- var(mu, na.rm = TRUE); vw <- mean(vr, na.rm = TRUE)
  if (!is.finite(vb) || !is.finite(vw) || (vb + vw) <= 0) return(c(vb = vb, vw = vw, icc = NA_real_))
  c(vb = vb, vw = vw, icc = vb / (vb + vw))
}

out <- list()
for (co in unique(RAW$cohort)) for (D in unique(RAW$depth)) {
  S <- RAW[cohort == co & depth == D]
  if (!nrow(S)) next
  lK <- log(S$n_nodes)
  for (f in TOPO) {
    y <- S[[f]]
    a_raw <- icc_of(y, S$sample_id)
    ok <- is.finite(y) & is.finite(lK)
    if (sum(ok) < 20L || var(y[ok]) < 1e-18) {
      out[[length(out)+1L]] <- data.table(cohort=co, depth=D, n_patients=uniqueN(S$sample_id),
        feature=f, icc_raw=a_raw[["icc"]], icc_resid=NA_real_, icc_resid2=NA_real_, r2_K=NA_real_,
        slope_logK=NA_real_, sd_between_raw=sqrt(a_raw[["vb"]]), sd_within_raw=sqrt(a_raw[["vw"]]),
        sd_between_resid=NA_real_, sd_within_resid=NA_real_)
      next
    }
    # primary: within-cohort common slope on log(n_nodes). Most generous version.
    m1 <- lm(y[ok] ~ lK[ok])
    r1 <- rep(NA_real_, length(y)); r1[ok] <- residuals(m1)
    a_r1 <- icc_of(r1, S$sample_id)
    # secondary: two size axes
    lE <- log(S$n_edges); ok2 <- ok & is.finite(lE)
    r2 <- rep(NA_real_, length(y))
    if (sum(ok2) >= 20L) r2[ok2] <- residuals(lm(y[ok2] ~ lK[ok2] + lE[ok2]))
    a_r2 <- icc_of(r2, S$sample_id)
    out[[length(out)+1L]] <- data.table(
      cohort=co, depth=D, n_patients=uniqueN(S$sample_id), feature=f,
      icc_raw=a_raw[["icc"]], icc_resid=a_r1[["icc"]], icc_resid2=a_r2[["icc"]],
      r2_K=summary(m1)$r.squared, slope_logK=unname(coef(m1)[2]),
      sd_between_raw=sqrt(a_raw[["vb"]]), sd_within_raw=sqrt(a_raw[["vw"]]),
      sd_between_resid=sqrt(a_r1[["vb"]]), sd_within_resid=sqrt(a_r1[["vw"]]))
  }
}
ICC <- rbindlist(out)
fwrite(ICC, file.path(OUT, "topology_reliability.csv"))

# ------------------------------------- does residualising remove the batch ---
# Patient means at the primary depth, pooled. The slope here is fit POOLED,
# which is what common-slope residualisation means when cohort is unknown or
# when you residualise before pooling.
P <- RAW[depth == PRIMARY_DEPTH, c(lapply(.SD, mean, na.rm = TRUE), .(cohort = cohort[1])),
         by = sample_id, .SDcols = c(TOPO, "n_nodes", "n_edges")]
grp <- as.integer(P$cohort == "Sigdel")
lKp <- log(P$n_nodes)
cmp <- rbindlist(lapply(TOPO, function(f) {
  y <- P[[f]]; ok <- is.finite(y) & is.finite(lKp)
  if (sum(ok) < 20L || var(y[ok]) < 1e-18)
    return(data.table(feature=f, cohort_auc_raw=NA_real_, cohort_auc_resid=NA_real_,
                      slope_sigdel=NA_real_, slope_sanders=NA_real_, p_interaction=NA_real_))
  rp <- rep(NA_real_, length(y)); rp[ok] <- residuals(lm(y[ok] ~ lKp[ok]))
  si <- ok & grp == 1L; sa <- ok & grp == 0L
  b1 <- if (sum(si) >= 10L) unname(coef(lm(y[si] ~ lKp[si]))[2]) else NA_real_
  b0 <- if (sum(sa) >= 10L) unname(coef(lm(y[sa] ~ lKp[sa]))[2]) else NA_real_
  pint <- tryCatch({
    fit <- lm(y[ok] ~ lKp[ok] * factor(grp[ok]))
    av <- anova(fit); av[["Pr(>F)"]][grep(":", rownames(av))[1]]
  }, error = function(e) NA_real_)
  data.table(feature=f, cohort_auc_raw=auc_sym(grp, y), cohort_auc_resid=auc_sym(grp, rp),
             slope_sigdel=b1, slope_sanders=b0, p_interaction=pint)
}))
fwrite(cmp, file.path(OUT, "topology_cohort_residual.csv"))

# ---------------------------------------------------------------- report -----
cat("\n================ TOPOLOGY RELIABILITY ================\n")
for (co in unique(ICC$cohort)) for (D in unique(ICC$depth)) {
  S <- ICC[cohort == co & depth == D]; if (!nrow(S)) next
  cat(sprintf("\n-- %s, depth %s, %d patients, %d reps --\n", co, format(D, big.mark=","), S$n_patients[1], R_REP))
  cat(sprintf("  median ICC raw %.3f -> residual %.3f | ICC>=0.8: %d/21 raw, %d/21 residual\n",
              median(S$icc_raw, na.rm=TRUE), median(S$icc_resid, na.rm=TRUE),
              sum(S$icc_raw >= 0.8, na.rm=TRUE), sum(S$icc_resid >= 0.8, na.rm=TRUE)))
  cat(sprintf("  median R^2 on log(n_nodes) post-rarefaction: %.3f | features >0.5: %d/21\n",
              median(S$r2_K, na.rm=TRUE), sum(S$r2_K > 0.5, na.rm=TRUE)))
  pr <- S[order(-icc_raw)][, .(feature, icc_raw=round(icc_raw,3), icc_resid=round(icc_resid,3),
                               icc_resid2=round(icc_resid2,3), r2_K=round(r2_K,3))]
  print(pr, nrows = 25)
}
cat("\n================ DOES RESIDUALISING REMOVE THE BATCH AXIS ================\n")
cat(sprintf("patient means at depth %s, pooled slope on log(n_nodes)\n", format(PRIMARY_DEPTH, big.mark=",")))
print(cmp[order(-cohort_auc_raw)][, .(feature, cohort_auc_raw=round(cohort_auc_raw,3),
      cohort_auc_resid=round(cohort_auc_resid,3), slope_sigdel=signif(slope_sigdel,3),
      slope_sanders=signif(slope_sanders,3), p_interaction=signif(p_interaction,2))], nrows = 25)
cat(sprintf("\nslope-difference test: %d/21 features have p_interaction < 0.05 (%d < 0.001)\n",
            sum(cmp$p_interaction < 0.05, na.rm=TRUE), sum(cmp$p_interaction < 0.001, na.rm=TRUE)))
cat(sprintf("median cohort AUC: raw %.3f -> residual %.3f | features >=0.70: %d raw, %d residual\n",
            median(cmp$cohort_auc_raw, na.rm=TRUE), median(cmp$cohort_auc_resid, na.rm=TRUE),
            sum(cmp$cohort_auc_raw >= 0.70, na.rm=TRUE), sum(cmp$cohort_auc_resid >= 0.70, na.rm=TRUE)))
cat(sprintf("\nwrote %s\n     %s\n     %s\n", file.path(OUT,"topology_reliability.csv"),
            file.path(OUT,"topology_cohort_residual.csv"), file.path(OUT,"topology_replicates.rds")))
