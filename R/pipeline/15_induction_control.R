# ---------------------------------------------------------------------------
# Gate 4: the induction positive control
#
# Pre-registered in output/Summaries/Allo/PREREG_g4_induction.md.
#
# Sanders records campath (alemtuzumab, depleting) and simulect (basiliximab,
# non-depleting), not the ATG the governing plan expected. The contrast is
# therefore depleting against non-depleting induction in two arms of real
# transplant patients, which is a cleaner control than treated against
# untreated would have been.
#
# The drug effect is carried by sequencing depth: campath drops 10.8-fold in
# templates from day 0 to 3 months while simulect rises, p = 1.7e-09, with no
# day-0 difference at all. Depth is the quantity that confounded every network
# analysis in this project, and here it is the biology rather than an artifact.
#
# That is why the floor is 5,000 templates and not the construction map's
# 10,000. At 10,000 the loss is arm-selected at Fisher p = 0.0014 and campath
# falls from 14 patients to 9 at 3 months, because the drug is what makes those
# libraries shallow. A floor that preferentially deletes the treated arm cannot
# test the treatment.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(data.table); library(igraph)})

G4_SPEC        <- CONTRAST_SPEC   # levenshtein|length|none, same as Aim C
G4_K           <- 4L
G4_TEMPLATE_FL <- 5000L
G4_NODE_FL     <- 1000L
G4_SEED        <- 42L
G4_ARMS        <- c("campath", "simulect")
G4_METRICS     <- c("giant_frac", "mean_clustering", "comp_per_node", "degree_cv")
G4_PRIMARY     <- "giant_frac"

#' Sanders PBMC bulk libraries joined to induction arm
#' @export
induction_libraries <- function(meta_path = "output/Objects/sanders_sample_metadata_current.csv",
                                manifest_dir = "output/Manifests") {
  m  <- fread(meta_path)
  mf <- fread(file.path(manifest_dir, "sanders_manifest.csv"))
  pt <- unique(m[, .(patient = sample_id, induction)])[induction %in% G4_ARMS]
  b  <- mf[patient %in% pt$patient & tissue == "PBMC" & sample_class != "MLR" &
           (is.na(subset) | subset == "") & !is.na(timepoint)]
  b  <- merge(b, pt, by = "patient")
  b[n_templates >= G4_TEMPLATE_FL][]
}

#' Sample-level network shape at theta*(k)
#'
#' Rarefied to a common template floor first, so the drug's depth signature is
#' deliberately removed and what remains is shape alone.
#' @export
induction_metrics <- function(lib, template_floor = G4_TEMPLATE_FL,
                              node_floor = G4_NODE_FL, seed = G4_SEED,
                              spec = G4_SPEC, k_target = G4_K, n_cores = 10L) {
  rbindlist(parallel::mclapply(seq_len(nrow(lib)), function(i) {
    d <- read_adaptive(lib$path[i])
    if (is.null(d) || !nrow(d)) return(NULL)
    r <- rarefy_clones(d, template_floor, seed = seed)
    if (is.null(r) || nrow(r) < node_floor) return(NULL)
    b <- build_edges_cached(r, spec, k_max = max(8L, 2L * k_target),
                            theta_ladder = c(0.35, 0.55, 0.75, 0.90))
    if (is.null(b)) return(NULL)
    ts <- solve_theta_star(b$edges$dist, b$n_nodes, k_target)
    if (!ts$reached) return(NULL)
    E <- b$edges[dist <= ts$theta]
    n <- b$n_nodes
    g <- igraph::make_empty_graph(n, directed = FALSE)
    if (nrow(E)) g <- igraph::add_edges(g, as.vector(t(as.matrix(E[, .(from, to)]))))
    cp  <- igraph::components(g)
    deg <- igraph::degree(g)
    data.table(patient = lib$patient[i], induction = lib$induction[i],
               timepoint = lib$timepoint[i],
               n_templates_raw = lib$n_templates[i], n_clones_raw = nrow(d),
               n_nodes = n, theta = ts$theta, mean_degree = mean(deg),
               giant_frac = max(cp$csize) / n,
               mean_clustering = igraph::transitivity(g, type = "average"),
               comp_per_node = cp$no / n,
               degree_cv = stats::sd(deg) / mean(deg))
  }, mc.cores = n_cores))
}

#' Arm effect on one metric at one timepoint, node count forced
#' @export
induction_test <- function(M, metric, tp) {
  s <- M[timepoint == tp & is.finite(get(metric))]
  if (uniqueN(s$induction) < 2L) return(NULL)
  f <- stats::lm(stats::reformulate(c("induction", "log(n_nodes)"), metric), data = s)
  co <- summary(f)$coefficients
  rn <- grep("^induction", rownames(co), value = TRUE)[1]
  data.table(metric = metric, timepoint = tp,
             n_campath  = nrow(s[induction == "campath"]),
             n_simulect = nrow(s[induction == "simulect"]),
             beta = co[rn, 1], se = co[rn, 2], p_raw = co[rn, 4],
             med_campath  = stats::median(s[induction == "campath"][[metric]]),
             med_simulect = stats::median(s[induction == "simulect"][[metric]]))
}

#' The whole gate: post timepoints in the BH family, day 0 as negative control
#' @export
run_induction_gate <- function(M, metrics = G4_METRICS, primary = G4_PRIMARY) {
  post <- rbindlist(lapply(metrics, function(mt)
    rbindlist(lapply(c(3, 6, 12), function(tp) induction_test(M, mt, tp)))))
  post[, q_bh := stats::p.adjust(p_raw, method = "BH")]
  d0 <- rbindlist(lapply(metrics, function(mt) induction_test(M, mt, 0)))
  setnames(d0, "p_raw", "p_d0")
  list(post = post[order(q_bh)], day0 = d0[, .(metric, p_d0,
         med_campath_d0 = med_campath, med_simulect_d0 = med_simulect)],
       gate = {
         hit <- post[q_bh <= 0.05]
         clean <- merge(hit, d0[, .(metric, p_d0)], by = "metric")[p_d0 > 0.05]
         data.table(n_hits = nrow(hit), n_hits_clean_at_d0 = nrow(clean),
                    verdict = if (nrow(clean) > 0) "PASS" else "FAIL",
                    best_q = if (nrow(post)) min(post$q_bh) else NA_real_)
       })
}

#' Arm separation by network shape against arm separation by raw depth
#'
#' Depth is not rarefied here. The comparison is the point: the drug is a depth
#' effect, and this measures how much of it survives once depth is removed.
#' @export
induction_increment <- function(M, lib, primary = G4_PRIMARY) {
  rbindlist(lapply(c(3, 6, 12), function(tp) {
    s <- M[timepoint == tp]
    l <- lib[timepoint == tp]
    pos_s <- s$induction == "campath"
    pos_l <- l$induction == "campath"
    # AUC is reported with campath as the positive class and the metric taken
    # as it is, so a value below 0.5 means campath sits lower. The *_abs
    # columns fold the direction away, because the gate asks whether the drug
    # is detectable at all, not which way the metric moves.
    a_net <- auc_fast(s[[primary]], pos_s)
    a_dep <- auc_fast(log(l$n_templates), pos_l)
    a_nod <- auc_fast(s$n_nodes, pos_s)
    data.table(timepoint = tp,
               auc_network = a_net, auc_network_abs = pmax(a_net, 1 - a_net),
               auc_depth   = a_dep, auc_depth_abs   = pmax(a_dep, 1 - a_dep),
               auc_nodes   = a_nod, auc_nodes_abs   = pmax(a_nod, 1 - a_nod),
               n_network = nrow(s), n_depth = nrow(l))
  }))
}
