# ==============================================================================
# PHASE 1: CONSTRUCTION SWEEP AGAINST A LABELLED BENCHMARK
# ==============================================================================
# Gap 1 from the project brief: no one has assessed whether different ways of
# constructing the network reveal different information. Until now the pipeline
# used one construction, levenshtein at normalised threshold 0.30 with V-gene
# blocking, chosen by intuition and never checked against anything.
#
# ON RAREFACTION, AND A DEPARTURE FROM THE PLAN
#
# The plan says rarefy every sample before construction. For the full-repertoire
# map that is done, because theta* and percolation position are size dependent.
# For the BENCHMARK graph it is not, and the reason is that rarefaction would
# destroy the thing being measured: the labels are called at full depth, so
# subsampling to 10,000 templates drops labelled clones from the node set.
#
# The guardrail is honoured a stronger way instead. The null permutes labels on
# a FIXED graph, so node count, degree and component structure are identical
# between observation and null. The z-score and permutation p are therefore
# size-robust by construction, which blanket rarefaction only approximates.
# Those are the primary readouts; raw AUC is descriptive and is not compared
# across samples. A sensitivity analysis restricted to samples clearing the
# 10,000-template floor is reported alongside.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

#' Stimulated / unstimulated pairs carrying an alloreactive label
#' @param cohort One of sanders, savage, fu
#' @param manifest_dir Where the manifests live
#' @return data.table of pairs
#' @export
labeled_pairs <- function(cohort, manifest_dir = "output/Manifests") {
  m <- fread(file.path(manifest_dir, sprintf("%s_manifest.csv", cohort)))
  if (cohort == "sanders") {
    s <- m[sample_class == "MLR" & subset %in% c("CD4", "CD8")]
    u <- m[tissue == "PBMC" & timepoint == 0 & (is.na(subset) | subset == "") &
           sample_class != "MLR"]
    p <- merge(s[, .(patient, subset, arm = "Donor", path_stim = path,
                     n_templates_stim = n_templates)],
               u[, .(patient, path_unstim = path, n_templates_unstim = n_templates)],
               by = "patient")
  } else if (cohort == "savage") {
    # Savage resequencing runs are SUMMED, so a sample is its merge group and
    # the group's paths collapse to one semicolon-joined field. Pairing on the
    # raw rows instead yields 38 pairs where 32 exist, because every two-run
    # group is counted twice.
    s <- m[sample_class == "MLR" & use == TRUE][
      , .(path = paste(path, collapse = ";"), n_templates = sum(n_templates)),
      by = .(subject, subset, mlr_target)]
    u <- m[sample_class == "Unstim" & month == 0 & use == TRUE][
      , .(path = paste(path, collapse = ";"), n_templates = sum(n_templates)),
      by = .(subject, subset)]
    p <- merge(s[, .(patient = as.character(subject), subset, arm = mlr_target,
                     path_stim = path, n_templates_stim = n_templates)],
               u[, .(patient = as.character(subject), subset,
                     path_unstim = path, n_templates_unstim = n_templates)],
               by = c("patient", "subset"))
  } else if (cohort == "fu") {
    s <- m[sample_class == "MLR"]
    u <- m[sample_class == "Unstim" & compartment == "LLN"]
    p <- merge(s[, .(patient, subset, origin, arm = allo_direction,
                     path_stim = path, n_templates_stim = n_templates)],
               u[, .(patient, subset, origin, path_unstim = path,
                     n_templates_unstim = n_templates)],
               by = c("patient", "subset", "origin"))
  } else stop("unknown cohort: ", cohort)
  p[, cohort := cohort]
  p[, pair_id := sprintf("%s|%s|%s|%s", cohort, patient, subset, arm)]
  p[]
}

#' Read one sample, summing templates across any resequencing runs
#'
#' `path` may hold several semicolon-joined files that are one library split
#' across runs. Sanders and Fu always pass a single path; Savage passes two for
#' five of its groups.
#'
#' @param paths Semicolon-joined file paths
#' @return Clone table with templates summed across runs
#' @export
read_adaptive_merged <- function(paths) {
  pv <- strsplit(paths, ";", fixed = TRUE)[[1]]
  if (length(pv) == 1L) return(read_adaptive(pv))
  d <- rbindlist(lapply(pv, read_adaptive))
  d[, .(templates = sum(templates), cdr3_len = cdr3_len[1L],
        j_gene = j_gene[1L], v_level = v_level[1L]), by = .(aa, v_gene)]
}

#' Label one pair and draw matched controls
#' @return data.table of labelled clones, or NULL when the pair is too thin
#' @export
prepare_labeled_set <- function(pair, fold, min_reactive = 30L,
                                abundance_bins = 10L, length_bin = 3L,
                                ratio = 1L, seed = 42L, use_v = TRUE) {
  S <- read_adaptive_merged(pair$path_stim)
  U <- read_adaptive_merged(pair$path_unstim)
  if (is.null(S) || is.null(U) || !nrow(S) || !nrow(U)) return(NULL)
  d <- call_alloreactive(S, U, rule = "diffabund", fold = fold)
  if (sum(d$reactive) < min_reactive) return(NULL)
  assign_strata(d, n_bins = abundance_bins, len_bin = length_bin, use_v = use_v)
  mc <- match_controls(d, ratio = ratio, seed = seed)
  if (is.null(mc) || !nrow(mc)) return(NULL)
  if (sum(mc$arm == "reactive") < min_reactive) return(NULL)
  mc[, lab := arm == "reactive"]
  mc[]
}

#' Sweep every construction on one labelled set
#' @export
sweep_one <- function(dlab, grid, k_targets = c(2, 4, 8, 16),
                      n_perm = 1000L, seed = 42L) {
  n <- nrow(dlab)
  res <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    spec <- grid[i]
    b <- build_edges_cached(dlab, spec, k_max = max(k_targets),
           theta_ladder = {
             st <- THETA_START[[spec$dist_type]]
             unique(c(st, pmin(st * c(1.5, 2.2, 2.8), 0.999)))
           })
    if (is.null(b)) next
    rk <- rbindlist(lapply(k_targets, function(k)
      cbind(data.table(k_target = k),
            benchmark_sample(b$edges, b$n_nodes, dlab$lab, dlab$stratum,
                             k_target = k, n_perm = n_perm, seed = seed))))
    res[[i]] <- cbind(spec[, .(construction_id, dist_type, normalize, blocking)],
                      rk, data.table(n_nodes = n, n_reactive = sum(dlab$lab),
                                     theta_max = b$theta_max,
                                     k_at_max = b$k_at_max))
  }
  rbindlist(res)
}

#' Combine per-sample z across patients, respecting within-patient clustering
#'
#' CD4 and CD8 from one patient are not independent, so z is averaged within
#' patient before Stouffer combination and n is the patient count, not the
#' sample count. Treating 108 samples as 108 independent tests would inflate
#' every z by about sqrt(2).
#'
#' @export
combine_z <- function(z, patient) {
  ok <- is.finite(z)
  if (!any(ok)) return(list(z = NA_real_, p = NA_real_, n_patients = 0L))
  zz <- data.table(z = z[ok], patient = patient[ok])[, .(z = mean(z)), by = patient]
  Z <- sum(zz$z) / sqrt(nrow(zz))
  list(z = Z, p = stats::pnorm(Z, lower.tail = FALSE), n_patients = nrow(zz))
}

#' Run the sweep over a cohort
#' @export
run_construction_sweep <- function(cohort, cfg, grid = construction_grid(),
                                   k_targets = c(2, 4, 8, 16), n_perm = 1000L,
                                   n_cores = 4L, out_dir = "output/Summaries/Allo",
                                   seed = 42L, use_v = TRUE, tag = "") {
  pairs <- labeled_pairs(cohort)
  fold  <- cfg$cohorts[[switch(cohort, sanders = "Sanders_IA_2024",
                               savage = "Savage_2020", fu = "Fu_2026")]]$allo_fold
  message(sprintf("[%s] %d candidate pairs, fold = %s", cohort, nrow(pairs), fold))

  res <- parallel::mclapply(seq_len(nrow(pairs)), function(i) {
    p <- pairs[i]
    dl <- tryCatch(prepare_labeled_set(p, fold = fold,
            min_reactive = cfg$labels$min_reactive_per_pair,
            abundance_bins = cfg$controls$abundance_bins,
            length_bin = cfg$controls$length_bin_width,
            ratio = cfg$controls$ratio, seed = seed, use_v = use_v),
            error = function(e) NULL)
    if (is.null(dl)) return(NULL)
    r <- tryCatch(sweep_one(dl, grid, k_targets, n_perm, seed),
                  error = function(e) NULL)
    if (is.null(r) || !nrow(r)) return(NULL)
    cbind(p[, .(cohort, pair_id, patient, subset, arm, n_templates_stim)], r)
  }, mc.cores = n_cores)

  out <- rbindlist(Filter(Negate(is.null), res))
  if (!nrow(out)) { warning("no pairs survived in ", cohort); return(out) }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(out, file.path(out_dir, sprintf("sweep_%s%s.csv", cohort, tag)))
  message(sprintf("[%s] %d pairs x %d constructions x %d k = %d rows",
                  cohort, uniqueN(out$pair_id), uniqueN(out$construction_id),
                  length(k_targets), nrow(out)))
  out[]
}

#' Rank constructions by the combined, cluster-aware z
#' @export
rank_constructions <- function(sweep) {
  sweep[reached == TRUE, {
    cz <- combine_z(z, patient)
    .(n_pairs = .N, n_patients = cz$n_patients,
      median_auc = stats::median(auc, na.rm = TRUE),
      median_null = stats::median(auc_null_mean, na.rm = TRUE),
      mean_z = mean(z, na.rm = TRUE), combined_z = cz$z, p_combined = cz$p,
      frac_pairs_sig = mean(p_perm <= 0.05, na.rm = TRUE),
      median_theta = stats::median(theta, na.rm = TRUE))
  }, by = .(construction_id, dist_type, normalize, blocking, k_target)][
    order(-combined_z)]
}

# ==============================================================================
# THE CONSTRUCTION MAP: theta* AND PERCOLATION POSITION ON FULL REPERTOIRES
# ==============================================================================
# Independent of the labelled benchmark and of its verdict. This is where
# rarefaction is applied, because theta* and percolation position are size
# dependent and the whole point is to compare samples at matched depth.
# ==============================================================================

#' Map one sample across thresholds and target degrees
#' @export
map_one_sample <- function(d, grid, k_targets = c(1, 2, 4, 8, 16),
                           fixed_thresholds = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35)) {
  out <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    spec <- grid[i]
    b <- build_edges_cached(d, spec, k_max = max(k_targets),
           theta_ladder = { st <- THETA_START[[spec$dist_type]]
                            unique(c(st, pmin(st * c(1.5, 2.2, 2.8), 0.999))) })
    if (is.null(b)) next
    # theta* arm: solve for the threshold at each target mean degree
    ad <- rbindlist(lapply(k_targets, function(k) {
      s <- solve_theta_star(b$edges$dist, b$n_nodes, k)
      if (!s$reached) return(NULL)
      cbind(data.table(arm = "theta_star", k_target = k),
            percolation_position(b$edges, b$n_nodes, s$theta))
    }))
    # fixed arm: the same thresholds every sample, which is what the pipeline
    # has always done, so the two can be compared directly
    fx <- rbindlist(lapply(fixed_thresholds[fixed_thresholds <= b$theta_max],
      function(th) cbind(data.table(arm = "fixed", k_target = NA_real_),
                         percolation_position(b$edges, b$n_nodes, th))))
    out[[i]] <- cbind(spec[, .(construction_id, dist_type, normalize, blocking)],
                      rbind(ad, fx, fill = TRUE),
                      data.table(n_nodes = b$n_nodes, theta_max = b$theta_max))
  }
  rbindlist(out, fill = TRUE)
}

#' Build the construction map over every labelled library of a cohort
#' @export
run_construction_map <- function(cohort, grid, template_floor = 10000L,
                                 n_cores = 12L, seed = 42L,
                                 out_dir = "output/Summaries/Allo") {
  m <- fread(sprintf("output/Manifests/%s_manifest.csv", cohort))
  mm <- m[(sample_class == "MLR" | grepl("DRTC", file)) & n_templates >= template_floor]
  if ("use" %in% names(mm)) mm <- mm[use == TRUE]
  message(sprintf("[%s] %d libraries clear the %d-template floor", cohort, nrow(mm), template_floor))
  res <- parallel::mclapply(seq_len(nrow(mm)), function(i) {
    d <- tryCatch(rarefy_clones(read_adaptive(mm$path[i]), floor = template_floor,
                                seed = seed), error = function(e) NULL)
    if (is.null(d) || nrow(d) < 100L) return(NULL)
    r <- tryCatch(map_one_sample(d, grid), error = function(e) NULL)
    if (is.null(r) || !nrow(r)) return(NULL)
    cbind(data.table(cohort = cohort, file = mm$file[i],
                     n_templates = mm$n_templates[i]), r)
  }, mc.cores = n_cores)
  out <- rbindlist(Filter(Negate(is.null), res), fill = TRUE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(out, file.path(out_dir, sprintf("map_%s.csv", cohort)))
  out[]
}
