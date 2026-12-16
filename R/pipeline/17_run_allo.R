# ---------------------------------------------------------------------------
# End-to-end driver for the allo analyses
#
# The plan's last verification item is that the pipeline reproduces every
# number in Table 1 from a clean output directory. This is that entry point.
#
# It is deliberately NOT wired into run_pipeline()'s step registry. That
# registry drives the Sigdel prediction arms, which are retired from this
# paper, and its config schema is built around cohort-level feature matrices
# rather than clone-level labels. Bolting the allo work onto it would mean
# maintaining a config contract for an analysis that no longer runs.
#
# Every step is seeded. Nothing here samples without a fixed seed, so a rerun
# must match to the digit. reconcile_allo() checks that rather than asserting
# it, and a mismatch is reported as a mismatch and not rounded away.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(data.table); library(yaml)})

GATE1_MIN_PAIRS <- 28L   # >= 42% of the 67 pairs that entered
MAP3_CONSTR <- "levenshtein|length|v_gene"   # the historical default

ALLO_STEPS <- c("manifests", "sweep", "map", "contrast", "induction",
                "figures", "reconcile")

#' Key scalars the paper rests on, recomputed and compared on a rerun
#'
#' The expected column is the value in the committed summaries. A rerun that
#' disagrees anywhere is a reproducibility failure, not a rounding question.
#' @export
allo_expectations <- function() {
  e <- data.table(
    k = c("gate1_cells", "gate1_best_q", "gate1_max_delta_auc", "gate1_n_p01",
          "aimc_patients", "aimc_cells", "aimc_median_dbeta_s42", "aimc_p_s42",
          "aimc_seeds_passing",
          "g4_libraries", "g4_hits_adjusted", "g4_best_q_adjusted",
          "g4_auc_depth_3mo", "g4_auc_network_3mo",
          "map_theta_r2", "map_fixed_degree_cv"),
    expected = c(73, 0.849, 0.016, 0,
                 7, 10, 0.1465, 0.0234,
                 0,
                 129, 1, 0.0238,
                 0.982, 0.589,
                 0.822, 0.472),
    tol = c(0, 0.002, 0.002, 0,
            0, 0, 0.002, 0.0005,
            0,
            0, 0, 0.002,
            0.002, 0.002,
            0.005, 0.005))
  setnames(e, "k", "key")
  e[]
}

#' Recompute the key scalars from a results directory
#' @export
allo_actuals <- function(sum_dir) {
  g <- function(f) file.path(sum_dir, f)
  out <- list()
  if (file.exists(g("sweep_sanders_log2bins.csv"))) {
    sw <- fread(g("sweep_sanders_log2bins.csv"))
    # Aggregation is rank_constructions(): z averaged within patient before
    # Stouffer, so n is patients and not pairs. A cell is "adequately covered"
    # at >= GATE1_MIN_PAIRS contributing pairs. Aggregating at pair level
    # instead gives 39 cells at p <= 0.01 and a max increment of 0.199, which
    # is what treating 67 non-independent pairs as 67 tests looks like.
    rk <- rank_constructions(sw)[n_pairs >= GATE1_MIN_PAIRS]
    rk[, q_bh := stats::p.adjust(p_combined, method = "BH")]
    da <- sw[reached == TRUE, .(d = mean(delta_auc, na.rm = TRUE)),
             by = .(construction_id, k_target)][
             paste(construction_id, k_target) %in% paste(rk$construction_id, rk$k_target)]
    out$gate1_cells <- nrow(rk)
    out$gate1_best_q <- min(rk$q_bh)
    out$gate1_max_delta_auc <- max(da$d, na.rm = TRUE)
    out$gate1_n_p01 <- sum(rk$p_combined <= 0.01)
  }
  if (file.exists(g("contrast_stability.csv"))) {
    st <- fread(g("contrast_stability.csv"))
    s42 <- st[seed == 42L]
    out$aimc_patients <- s42$n_patients
    out$aimc_cells <- s42$n_cells
    out$aimc_median_dbeta_s42 <- s42$median_d_beta
    out$aimc_p_s42 <- s42$p_one_sided
    out$aimc_seeds_passing <- sum(st$crit_effect & st$crit_p & st$crit_donor_pos)
  }
  if (file.exists(g("g4_induction_metrics.csv"))) {
    out$g4_libraries <- nrow(fread(g("g4_induction_metrics.csv")))
  }
  if (file.exists(g("g4_post_tests.csv"))) {
    pt <- fread(g("g4_post_tests.csv"))
    out$g4_hits_adjusted <- sum(pt$q_bh <= 0.05)
    out$g4_best_q_adjusted <- min(pt$q_bh)
  }
  if (file.exists(g("g4_increment.csv"))) {
    inc <- fread(g("g4_increment.csv"))[timepoint == 3]
    out$g4_auc_depth_3mo <- inc$auc_depth_abs
    out$g4_auc_network_3mo <- inc$auc_network_abs
  }
  if (file.exists(g("map_all.csv"))) {
    a <- fread(g("map_all.csv"))
    # MAP-3 tested the HISTORICAL DEFAULT construction, which blocks on V gene.
    # The unblocked construction fixed for Aim C and Gate 4 gives R2 = 0.564 at
    # the same target, so theta* is less size-determined without blocking but
    # still mostly size.
    d <- a[arm == "theta_star" & construction_id == MAP3_CONSTR & k_target == 4]
    out$map_theta_r2 <- summary(stats::lm(theta ~ log10(n_nodes), data = d))$r.squared
    f <- a[arm == "fixed" & construction_id == FIG_CONSTR & theta == 0.30]
    out$map_fixed_degree_cv <- stats::sd(f$mean_degree) / mean(f$mean_degree)
  }
  # `key` is a reserved argument of data.table(), so build then rename.
  res <- data.table(k = names(out), actual = as.numeric(unlist(out)))
  setnames(res, "k", "key")
  res[]
}

#' Compare a rerun against the committed numbers
#' @export
reconcile_allo <- function(sum_dir, out_file = NULL) {
  r <- merge(allo_expectations(), allo_actuals(sum_dir), by = "key", all.x = TRUE)
  r[, delta := actual - expected]
  r[, ok := !is.na(actual) & abs(delta) <= tol]
  r[, status := fifelse(is.na(actual), "MISSING", fifelse(ok, "match", "MISMATCH"))]
  setcolorder(r, c("key", "expected", "actual", "delta", "tol", "status"))
  if (!is.null(out_file)) fwrite(r, out_file)
  r[]
}

#' Run the allo analyses end to end
#'
#' @param config_path config/config_allo.yml
#' @param out_root Where results go. Point it somewhere fresh to verify a
#'   clean-room rerun without destroying the committed outputs.
#' @param steps Subset of ALLO_STEPS
#' @export
run_allo_pipeline <- function(config_path = "config/config_allo.yml",
                              out_root = "output", steps = ALLO_STEPS,
                              n_cores = 10L, seed = 42L, n_seeds = 20L) {
  cfg <- yaml::read_yaml(config_path)
  sum_dir <- file.path(out_root, "Summaries", "Allo")
  man_dir <- file.path(out_root, "Manifests")
  for (d in c(sum_dir, man_dir, file.path(out_root, "Figures")))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  t_all <- Sys.time()
  # step()'s `expr` is a promise forced in THIS frame, so `<<-` inside it skips
  # this frame and writes to the global environment. An explicit environment is
  # the reliable way to get a result back out.
  bucket <- new.env(parent = emptyenv())
  step <- function(nm, expr) {
    if (!nm %in% steps) return(invisible(NULL))
    t0 <- Sys.time()
    message(sprintf("[allo] %s ...", nm))
    force(expr)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    assign(nm, el, envir = bucket)
    message(sprintf("[allo] %s done in %.1f min", nm, el))
  }

  step("manifests", {
    run_import_sanders(); run_import_savage(); run_import_fu()
  })
  step("sweep", {
    grid <- construction_grid()
    for (ch in c("sanders", "savage", "fu"))
      run_construction_sweep(ch, cfg, grid = grid, n_cores = n_cores,
                             out_dir = sum_dir, seed = seed, tag = "_log2bins")
  })
  step("map", {
    # run_construction_map() is per cohort and reads that cohort's manifest.
    # map_all.csv is their concatenation, which is what the MAP gates read.
    grid <- construction_grid()
    mall <- rbindlist(lapply(c("sanders", "savage", "fu"), function(ch)
      run_construction_map(ch, grid, n_cores = n_cores, seed = seed,
                           out_dir = sum_dir)), fill = TRUE)
    fwrite(mall, file.path(sum_dir, "map_all.csv"))
  })
  step("contrast", {
    cells  <- contrast_cells(man_dir)
    labels <- setNames(lapply(seq_len(nrow(cells)), function(i) label_cell(cells[i])),
                       cells$cell_id)
    FE <- build_contrast_features(cells, labels, seed = seed)
    cr <- contrast_from_features(FE, cells, seed = seed)
    fwrite(cr, file.path(sum_dir, "contrast_cells_seed42.csv"))
    sds <- c(seed, 100L + seq_len(n_seeds - 1L))
    stab <- rbindlist(lapply(sds, function(s) {
      fe <- if (s == seed) FE else build_contrast_features(cells, labels, seed = s)
      tt <- contrast_test(contrast_from_features(fe, cells, seed = s), feature = "degree")
      if (is.null(tt)) NULL else cbind(data.table(seed = s), tt)
    }), fill = TRUE)
    fwrite(stab, file.path(sum_dir, "contrast_stability.csv"))
  })
  step("induction", {
    lib <- induction_libraries(manifest_dir = man_dir)
    M <- induction_metrics(lib, n_cores = n_cores)
    fwrite(M, file.path(sum_dir, "g4_induction_metrics.csv"))
    g <- run_induction_gate(M)
    fwrite(g$post, file.path(sum_dir, "g4_post_tests.csv"))
    fwrite(g$day0, file.path(sum_dir, "g4_day0_control.csv"))
    fwrite(induction_increment(M, lib), file.path(sum_dir, "g4_increment.csv"))
  })
  step("figures", build_allo_figures())
  step("reconcile", {
    assign("rec", reconcile_allo(sum_dir, file.path(sum_dir, "RECONCILE.csv")),
           envir = bucket)
    print(get("rec", envir = bucket))
  })
  rec <- if (exists("rec", envir = bucket)) get("rec", envir = bucket) else NULL
  message(sprintf("[allo] total %.1f min",
                  as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
  tm <- setdiff(ls(bucket), "rec")
  invisible(list(reconcile = rec, out_root = out_root,
                 timings = setNames(lapply(tm, get, envir = bucket), tm)))
}
