# ==============================================================================
# TCR NETWORK ANALYSIS - CONSOLIDATED UTILITIES
# ==============================================================================
#
# Single source for ALL shared utility functions across the pipeline.
# This file consolidates functions previously scattered across multiple files.
#
# Sections:
#   1. Package Loading
#   2. Logging & Messaging
#   3. Configuration Management
#   4. Safe Model Wrappers
#   5. Effect Size Calculations
#   6. Network Helper Functions
#   7. Size Normalization
#   8. Statistical Helpers
#   9. Visualization Helpers
#
# ==============================================================================

# ==============================================================================
# 1. PACKAGE LOADING
# ==============================================================================

#' Load all required packages with suppressed startup messages
#' @return NULL (invisible)
load_required_packages <- function() {
  suppressPackageStartupMessages({
    # Core packages
    library(tidyverse)
    library(igraph)
    library(lme4)
    library(yaml)
    library(readxl)
    library(dplyr)
    library(stringr)

    # Machine learning
    library(caret)
    library(glmnet)
    library(pROC)

    # Visualization
    library(ggplot2)
    library(ggpubr)
    library(corrplot)

    # Network analysis
    library(immApex)

    # Parallel processing
    library(future)
    library(future.apply)
  })

  invisible(NULL)
}

# ==============================================================================
# 2. LOGGING & MESSAGING
# ==============================================================================

#' Log a message with timestamp
#'
#' Single canonical definition for logging. Used throughout the pipeline
#' to provide consistent, timestamped output.
#'
#' @param msg Message to log
#' @param level Log level ("INFO", "WARNING", "ERROR")
#' @return NULL (invisible)
#' @export
log_message <- function(msg, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s: %s\n", timestamp, level, msg))
  invisible(NULL)
}

#' Log a warning message
#' @param msg Warning message
#' @return NULL (invisible)
log_warning <- function(msg) {
  log_message(msg, level = "WARNING")
}

#' Log an error message
#' @param msg Error message
#' @return NULL (invisible)
log_error <- function(msg) {
  log_message(msg, level = "ERROR")
}

#' Log a progress message (compact format)
#' @param current Current item number
#' @param total Total items
#' @param item_name Name of current item
#' @return NULL (invisible)
log_progress <- function(current, total, item_name = "") {
  pct <- round(100 * current / total, 1)
  if (item_name != "") {
    cat(sprintf("\r  [%d/%d] (%0.1f%%) %s", current, total, pct, item_name))
  } else {
    cat(sprintf("\r  [%d/%d] (%0.1f%%)", current, total, pct))
  }
  if (current == total) cat("\n")
  invisible(NULL)
}

# ==============================================================================
# 3. CONFIGURATION MANAGEMENT
# ==============================================================================

#' Load configuration from YAML file
#' @param config_path Path to config.yml
#' @return List with configuration parameters
load_config <- function(config_path = "config/config.yml") {
  if (!file.exists(config_path)) {
    stop(sprintf("Configuration file not found: %s", config_path))
  }

  cfg <- yaml::read_yaml(config_path)

  # Ensure required sections exist
  required_sections <- c("paths", "filters", "network", "factors")
  missing <- setdiff(required_sections, names(cfg))
  if (length(missing) > 0) {
    stop(sprintf("Missing required config sections: %s",
                 paste(missing, collapse = ", ")))
  }

  cfg
}

#' Create output directories from config
#' @param cfg Configuration list
#' @return NULL (invisible)
create_output_dirs <- function(cfg) {
  dirs <- c(
    cfg$paths$processed_dir,
    cfg$paths$viz_dir,
    cfg$paths$summary_dir,
    file.path(cfg$paths$processed_dir, "Networks"),
    file.path(cfg$paths$processed_dir, "Metrics"),
    file.path(cfg$paths$processed_dir, "DRTC"),
    file.path(cfg$paths$processed_dir, "Processed"),
    file.path(cfg$paths$summary_dir, "StatisticalTests"),
    file.path(cfg$paths$summary_dir, "PredictiveModels"),
    file.path(cfg$paths$summary_dir, "HLA_Analysis"),
    file.path(cfg$paths$summary_dir, "ClinicalMonitoring"),
    file.path(cfg$paths$summary_dir, "BiologicalAnalyses"),
    file.path(cfg$paths$viz_dir, "main"),
    file.path(cfg$paths$viz_dir, "supplementary"),
    file.path(cfg$paths$viz_dir, "diagnostics")
  )

  for (d in dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  invisible(NULL)
}

# ==============================================================================
# 4. SAFE MODEL WRAPPERS
# ==============================================================================

#' Backtick-quote a variable name for safe use in formula construction
#' @param x Character string (variable name)
#' @return Backtick-quoted string
#' @noRd
bt <- function(x) paste0("`", x, "`")

#' Safely fit a mixed-effects model
#'
#' Wrapper around lme4::lmer with error handling. Returns NULL on failure
#' instead of stopping execution.
#'
#' @param formula Model formula
#' @param data Data frame
#' @param REML Use REML estimation (default: TRUE)
#' @return lmerMod object or NULL on failure
safe_lmer <- function(formula, data, REML = TRUE) {
  tryCatch(
    withCallingHandlers(
      lme4::lmer(formula, data = data, REML = REML,
                 control = lme4::lmerControl(optimizer = "bobyqa")),
      warning = function(w) {
        # Suppress known benign lme4/model.matrix warnings
        if (grepl("model.matrix|no columns are assigned|response appeared", w$message)) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e) {
      log_message(sprintf("  Note: lmer model did not converge for: %s",
                          deparse(formula[[2]])))
      NULL
    }
  )
}

#' Safely run ANOVA on model
#' @param model Model object
#' @param type Type of ANOVA (1, 2, or 3)
#' @return ANOVA table or NULL
safe_anova <- function(model, type = 2) {
  if (is.null(model)) return(NULL)

  tryCatch({
    car::Anova(model, type = type)
  }, error = function(e) {
    tryCatch({
      stats::anova(model)
    }, error = function(e2) {
      warning(sprintf("ANOVA failed: %s", e2$message))
      NULL
    })
  })
}

#' Safely run emmeans contrasts
#' @param model Model object
#' @param specs Variable specification
#' @param ... Additional arguments to emmeans
#' @return emmeans object or NULL
safe_emmeans <- function(model, specs, ...) {
  if (is.null(model)) return(NULL)

  tryCatch({
    emmeans::emmeans(model, specs = specs, ...)
  }, error = function(e) {
    # Silently return NULL — emmeans failures are expected for certain
    # metric/model combinations (e.g. singular fits, single-level factors)
    NULL
  })
}

#' Extract p-value from ANOVA result for a specific term
#'
#' Handles different ANOVA result formats (car::Anova returns "Pr(>Chisq)" for
#' lmer models, "Pr(>F)" for lm models).
#'
#' @param anova_result ANOVA result object
#' @param term Name of the term (e.g., "status_3mo")
#' @return P-value or NA if not found
extract_anova_p <- function(anova_result, term) {
  if (is.null(anova_result) || !term %in% rownames(anova_result)) {
    return(NA)
  }

  # Check which p-value column exists
  p_cols <- c("Pr(>Chisq)", "Pr(>F)", "p.value", "Pr..Chisq.", "Pr..F.")
  for (p_col in p_cols) {
    if (p_col %in% colnames(anova_result)) {
      return(anova_result[term, p_col])
    }
  }

  NA
}

#' Safely run Kruskal-Wallis test
#' @param formula Formula (y ~ group)
#' @param data Data frame
#' @return Test result or NULL
safe_kruskal <- function(formula, data) {
  tryCatch({
    kruskal.test(formula, data = data)
  }, error = function(e) {
    warning(sprintf("Kruskal-Wallis failed: %s", e$message))
    NULL
  })
}

#' Safely run Wilcoxon test
#' @param x First group values
#' @param y Second group values
#' @param paired Paired test
#' @return Test result or NULL
safe_wilcox <- function(x, y, paired = FALSE) {
  tryCatch({
    wilcox.test(x, y, paired = paired, exact = FALSE)
  }, error = function(e) {
    warning(sprintf("Wilcoxon test failed: %s", e$message))
    NULL
  })
}

# ==============================================================================
# 5. EFFECT SIZE CALCULATIONS
# ==============================================================================

#' Calculate Cohen's d effect size
#' @param x Numeric vector for group 1
#' @param y Numeric vector for group 2
#' @return Cohen's d value
cohens_d <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  nx <- length(x)
  ny <- length(y)

  if (nx < 2 || ny < 2) return(NA_real_)

  mx <- mean(x)
  my <- mean(y)
  sx <- sd(x)
  sy <- sd(y)

  # Pooled standard deviation
  sp <- sqrt(((nx - 1) * sx^2 + (ny - 1) * sy^2) / (nx + ny - 2))

  if (sp == 0) return(NA_real_)

  (mx - my) / sp
}

#' Calculate Cohen's d with confidence interval
#'
#' Returns Cohen's d point estimate and confidence interval using the
#' non-central t-distribution approach. Uses pooled standard deviation
#' consistent with cohens_d().
#'
#' @param x Numeric vector for group 1
#' @param y Numeric vector for group 2
#' @param conf.level Confidence level (default: 0.95)
#' @return Named list with d, ci_lower, ci_upper, n1, n2
cohens_d_ci <- function(x, y, conf.level = 0.95) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  n1 <- length(x)
  n2 <- length(y)

  if (n1 < 2 || n2 < 2) {
    return(list(d = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                n1 = n1, n2 = n2))
  }

  m1 <- mean(x)
  m2 <- mean(y)
  s1 <- sd(x)
  s2 <- sd(y)

  # Pooled standard deviation (same as cohens_d)
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))

  if (sp == 0) {
    return(list(d = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                n1 = n1, n2 = n2))
  }

  d <- (m1 - m2) / sp

  # Non-central t-distribution approach for CI
  # t-statistic corresponding to d
  se_d <- sqrt(1/n1 + 1/n2)
  t_stat <- d / se_d
  df <- n1 + n2 - 2

  # Find non-centrality parameter CI using qt
  alpha <- 1 - conf.level
  ncp_lower <- tryCatch({
    suppressWarnings(qt(1 - alpha/2, df = df, ncp = t_stat, lower.tail = FALSE))
  }, error = function(e) NA_real_)
  ncp_upper <- tryCatch({
    suppressWarnings(qt(alpha/2, df = df, ncp = t_stat, lower.tail = FALSE))
  }, error = function(e) NA_real_)

  # Convert ncp back to d scale
  ci_lower <- ncp_lower * se_d
  ci_upper <- ncp_upper * se_d

  list(d = d, ci_lower = ci_lower, ci_upper = ci_upper, n1 = n1, n2 = n2)
}

#' Calculate Cliff's delta effect size
#' @param x First numeric vector
#' @param y Second numeric vector
#' @return List with delta estimate
cliff_delta <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  nx <- length(x)
  ny <- length(y)

  if (nx == 0 || ny == 0) return(list(estimate = NA_real_))

  mat <- outer(x, y, FUN = function(a, b) sign(a - b))
  delta <- sum(mat) / (nx * ny)

  list(estimate = delta)
}

#' Interpret effect size (Cohen's d)
#' @param d Cohen's d value
#' @return Character interpretation
interpret_cohens_d <- function(d) {
  d <- abs(d)
  case_when(
    is.na(d) ~ "unknown",
    d < 0.2 ~ "negligible",
    d < 0.5 ~ "small",
    d < 0.8 ~ "medium",
    TRUE ~ "large"
  )
}

# ==============================================================================
# 6. NETWORK HELPER FUNCTIONS
# ==============================================================================

#' Safe density calculation for graphs
#' @param g igraph object
#' @return Edge density or 0 if graph is too small
safe_density <- function(g) {
  if (igraph::vcount(g) > 1) igraph::edge_density(g) else 0
}

#' Calculate fraction of nodes in giant component
#' @param g igraph object
#' @return Fraction of nodes in largest component
giant_component_fraction <- function(g) {
  if (igraph::vcount(g) == 0) return(0)
  comp <- igraph::components(g)
  max(comp$csize) / igraph::vcount(g)
}

#' Compute assortativity for binary node attribute
#' @param g igraph object
#' @param node_flag Named vector of binary node attributes
#' @return Assortativity coefficient or NA
compute_assortativity <- function(g, node_flag) {
  if (igraph::vcount(g) == 0 || is.null(node_flag) || length(node_flag) == 0) {
    return(NA_real_)
  }

  vertex_names <- igraph::V(g)$name
  if (!is.null(names(node_flag))) {
    node_types <- node_flag[vertex_names]
  } else if (length(node_flag) == igraph::vcount(g)) {
    node_types <- node_flag
  } else {
    return(NA_real_)
  }

  node_types_int <- as.integer(node_types)
  node_types_int[is.na(node_types_int)] <- 0L

  if (all(node_types_int == 0) || all(node_types_int == 1)) {
    return(NA_real_)
  }

  # igraph::assortativity_nominal() requires 1-BASED type codes. Passing the 0/1
  # that as.integer() gives for a logical raises "Vertex types must not be
  # negative", which a blanket tryCatch used to swallow -- that is why
  # assortativity_drtc and assortativity_viral were 0/297 non-NA. The +1L is the
  # fix; the narrowed handler below keeps genuinely degenerate graphs returning NA
  # while letting a coding error surface instead of being silently absorbed.
  igraph::assortativity_nominal(g, types = node_types_int + 1L, directed = FALSE)
}

#' Two-sided exact binomial p-values, memoised over distinct (x, n)
#'
#' Deliberately delegates to stats::binom.test rather than reimplementing its
#' tail-counting rule, so there is no new numerical code to get wrong. The only
#' thing that can break is the memoisation mapping, which gate F1 checks.
#' A DRTC sort of ~1,940 testable clones collapses to ~258 distinct (x, n) pairs.
#'
#' @param x Integer vector of successes
#' @param n Integer vector of trials, same length as x
#' @param p0 Single null probability
#' @return Numeric vector of p-values, same length as x
binom_exact_p <- function(x, n, p0) {
  stopifnot(length(x) == length(n), length(p0) == 1, is.finite(p0), p0 > 0, p0 < 1)
  if (length(x) == 0) return(numeric(0))
  key <- paste(x, n, sep = "/")
  u   <- !duplicated(key)
  pu  <- vapply(which(u), function(i) stats::binom.test(x[i], n[i], p0)$p.value, numeric(1))
  pu[match(key, key[u])]
}

#' Resolve a patient's unstimulated pre-transplant PBMC bulk
#'
#' Goes through integrated_metadata.csv, never through filenames. The DRTC object
#' names lose the -EV marker during import, so `01R` and `R01` look related but
#' are different patients with different outcomes. A filename join finds 38 of 54
#' and silently merges pairs; the metadata join finds 54 of 54 and keeps them
#' apart.
#'
#' @param patient Patient key as it appears in integrated_metadata.csv
#' @param meta integrated_metadata.csv as a data.table
#' @param processed_dir Directory of processed repertoire objects
#' @return Repertoire tibble, or NULL when no matched bulk exists
load_pretx_bulk <- function(patient, meta, processed_dir = "output/Objects/Processed") {
  meta <- as.data.frame(meta)
  hit  <- which(meta$sample_id == patient &
                  meta$tissue == "PBMC" &
                  grepl("PreTx", meta$timePoint, ignore.case = TRUE))
  if (length(hit) == 0) return(NULL)
  if (length(hit) > 1) {
    warning(sprintf("load_pretx_bulk(): %d pre-Tx PBMC rows for %s; using the first.",
                    length(hit), patient), call. = FALSE)
  }
  r <- meta[hit, , drop = FALSE]
  # Processed objects drop the .gz: foo.tsv.gz -> foo.tsv.rds
  f <- file.path(processed_dir, sub("\\.gz$", ".rds", r$file_name[1]))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}

#' Read DRTC labels from their sidecar, not from the network object
#'
#' Labels used to live inside each of the 297 network .rds files, so redefining
#' them meant rewriting every graph. They are a property of the patient, not of
#' the graph, and build_single_network() only ever packaged them -- it never used
#' them to place a node or an edge. Keeping them in one sidecar per patient makes
#' a redefinition cheap and removes a class of stale-label bug.
#'
#' @param patient Patient key
#' @param labels_dir Sidecar directory
#' @param fallback Labels embedded in the network object, used with a warning
#' @return Named list of tibbles (CD4_DRTC, CD8_DRTC), or NULL
load_drtc_labels <- function(patient, labels_dir = "output/Objects/DRTC/labels",
                             fallback = NULL) {
  f <- file.path(labels_dir, paste0(patient, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  if (!is.null(fallback)) {
    warning(sprintf(
      "load_drtc_labels(): no sidecar for %s; falling back to the labels embedded in the network object. Those are the UNFILTERED pre-2026-11-18 set. Run scripts/08_relabel_drtc.R.",
      patient), call. = FALSE)
    return(fallback)
  }
  NULL
}

#' Call donor-reactive clones by differential abundance
#'
#' Implements the definition Sanders et al. published and this pipeline never
#' had: a clone is a DRTC if its combined count is at least `min_combined_count`,
#' a two-sided exact binomial rejects equal frequency in the two libraries at
#' BH-adjusted q < `bh_q`, and it is at least `min_fold` enriched in the sort.
#'
#' Until 2026-11-18 extract_drtc_clones() applied NO filter at all, so every
#' clone present anywhere in the 7-day MLR culture was called donor-reactive.
#'
#' Two things worth knowing about the null. pi0 is N_sort/(N_sort + N_bulk), not
#' 0.5: the sorts are shallower than the bulks (pi0 ~= 0.26 on 01R), so the test
#' is correctly asymmetric. And BH runs WITHIN this one (patient, sort) pair --
#' pooling it across patients would make every patient's labels a function of
#' every other patient's data, which is the leak that disqualifies
#' immSterna::groupWeights().
#'
#' @param sort_rep Repertoire tibble for one MLR sort (amino_acid, v, count)
#' @param bulk_rep Matched unstimulated pre-transplant PBMC repertoire
#' @param cfg Config list; reads cfg$drtc$definition
#' @param zero_bulk_rule Override for the sort-only clone rule
#' @return data.table, one row per testable clone, with is_drtc
drtc_differential_abundance <- function(sort_rep, bulk_rep, cfg,
                                        zero_bulk_rule = NULL) {
  d    <- cfg$drtc$definition %||% list()
  minc <- d$min_combined_count %||% 5L
  q_cut<- d$bh_q %||% 0.01
  fold <- d$min_fold %||% 2
  rule <- zero_bulk_rule %||% d$zero_bulk_rule %||% "add_one_denominator"

  tidy <- function(x, nm) {
    x <- data.table::as.data.table(x)
    x <- x[!is.na(amino_acid) & nchar(amino_acid) > 0 & !is.na(count) & count > 0]
    x <- x[, .(cnt = sum(count)), by = .(amino_acid, v)]
    data.table::setnames(x, "cnt", nm)
    x
  }
  s <- tidy(sort_rep, "n_sort")
  b <- tidy(bulk_rep, "n_bulk")
  N_S <- sum(s$n_sort); N_B <- sum(b$n_bulk)
  if (N_S == 0 || N_B == 0) return(NULL)

  m <- merge(s, b, by = c("amino_acid", "v"), all.x = TRUE)
  m[is.na(n_bulk), n_bulk := 0]
  m[, `:=`(comb = n_sort + n_bulk, pi0 = N_S / (N_S + N_B))]

  t <- m[comb >= minc]
  if (nrow(t) == 0) return(t[0])

  t[, p_binom := binom_exact_p(n_sort, comb, N_S / (N_S + N_B))]
  t[, q_bh := stats::p.adjust(p_binom, method = "BH")]

  t[, freq_sort := n_sort / N_S]
  # Sort-only clones (n_bulk == 0) are the most interesting class and the most
  # depth-sensitive. The binomial sees the raw zero; only the fold-change gets a
  # pseudocount, and the "drop" sensitivity excludes them entirely.
  t[, freq_bulk := if (rule == "add_one_denominator") (n_bulk + 1) / (N_B + 1) else n_bulk / N_B]
  t[, fold_change := freq_sort / freq_bulk]
  t[, is_drtc := q_bh < q_cut & is.finite(fold_change) & fold_change >= fold]
  if (rule == "drop") t[n_bulk == 0, is_drtc := FALSE]

  t[, `:=`(N_sort_templates = N_S, N_bulk_templates = N_B, zero_bulk_rule = rule)]
  t[]
}

#' Refuse a resampling scheme that degenerates to leave-one-out
#'
#' The published AUC of 0.808 came from a base-rate leak in LOOCV: with
#' pi_(i) = (S - y_i)/(n - 1), a predictor of nothing but the training base rate
#' anti-ranks the held-out label perfectly. The rule against LOOCV is in the
#' frozen spec, but a written rule gets ignored under deadline. This one stops.
#'
#' @param n Number of observations
#' @param k Number of CV folds
#' @param context Short string naming the call site, used in the error
#' @return TRUE invisibly
assert_no_loocv <- function(n, k, context = "") {
  if (!is.numeric(n) || !is.numeric(k) || length(n) != 1 || length(k) != 1) {
    stop("assert_no_loocv(): n and k must be single numbers.", call. = FALSE)
  }
  if (k >= n) {
    stop(sprintf(
      "LOOCV is banned in this project (k = %s with n = %s)%s. It carries a base-rate leak that produced the retracted AUC of 0.808. Use repeated stratified k-fold.",
      k, n, if (nzchar(context)) paste0(" in ", context) else ""), call. = FALSE)
  }
  invisible(TRUE)
}

#' Refuse an unpinned ROC direction
#'
#' pROC's direction = "auto" orients each curve to whichever side scores higher,
#' so an anti-predictive model is silently reported as its mirror image. That was
#' the other half of the 0.808 artifact. Call this wherever a direction reaches
#' pROC::roc().
#'
#' @param direction The direction argument about to be used
#' @param context Short string naming the call site
#' @return The validated direction, invisibly
assert_pinned_direction <- function(direction, context = "") {
  if (length(direction) != 1 || is.na(direction) || !direction %in% c("<", ">")) {
    stop(sprintf(
      "ROC direction must be pinned to '<' or '>', got %s%s. direction = 'auto' reports an anti-predictive model as its mirror image.",
      deparse(direction), if (nzchar(context)) paste0(" in ", context) else ""), call. = FALSE)
  }
  invisible(direction)
}

#' Roll per-community DRTC enrichment up to graph-level scalars
#'
#' calculate_cluster_metrics() runs a hypergeometric test per community with BH
#' correction and returns DRTC_count / DRTC_enrichment_p / DRTC_enrichment_p_adj.
#' Nothing consumed them, so the test ran on every network and was thrown away.
#' These are the graph-level features it was computing all along: is the
#' donor-reactive compartment concentrated in particular communities, or spread?
#'
#' @param cluster_metrics Tibble from calculate_cluster_metrics()
#' @param q_threshold BH-adjusted significance cut
#' @return One-row tibble, all NA_real_ when enrichment was not computed
summarize_drtc_enrichment <- function(cluster_metrics, q_threshold = 0.05) {
  blank <- tibble::tibble(
    n_drtc_enriched_communities    = NA_integer_,
    frac_drtc_enriched_communities = NA_real_,
    min_drtc_enrichment_q          = NA_real_,
    drtc_enrichment_size_weighted  = NA_real_
  )
  if (is.null(cluster_metrics) || nrow(cluster_metrics) == 0 ||
      !"DRTC_enrichment_p_adj" %in% names(cluster_metrics)) {
    return(blank)
  }
  q <- cluster_metrics$DRTC_enrichment_p_adj
  ok <- !is.na(q)
  if (!any(ok)) return(blank)

  sig <- ok & q < q_threshold
  sz  <- cluster_metrics$n_nodes
  tibble::tibble(
    n_drtc_enriched_communities    = as.integer(sum(sig)),
    frac_drtc_enriched_communities = sum(sig) / sum(ok),
    min_drtc_enrichment_q          = min(q[ok]),
    # Share of all clustered nodes that sit in a DRTC-enriched community. Less
    # sensitive to how finely the community detection happened to split.
    drtc_enrichment_size_weighted  = if (sum(sz[ok]) > 0) sum(sz[sig]) / sum(sz[ok]) else NA_real_
  )
}

#' Look up a mixing fraction without caring about label order
#'
#' `mixing_matrix_df()` canonicalises every edge with pmin/pmax, so its rows are
#' keyed in alphabetical order. A consumer that filters on `from == "Viral",
#' to == "Non-Viral"` therefore never matches, because "Non-Viral" sorts first --
#' which is why mix_viral_nonv was 0/297 while mix_drtc_nond worked by luck
#' ("DRTC" happens to sort before "Non-DRTC"). Always go through this helper.
#'
#' @param mix Tibble from mixing_matrix_df()
#' @param a,b Type labels, in either order
#' @return The matching fraction, or NA_real_ if the pair is absent
mix_frac <- function(mix, a, b) {
  # Two different NAs used to collapse into one here.
  #
  # An EMPTY matrix means the quantity was not measurable: no vertices, no edges,
  # or a type vector that did not align with the graph. That is NA.
  #
  # A pair ABSENT from a NON-EMPTY matrix means something else entirely. The graph
  # has edges, the denominator is known, and this pair accounts for none of them.
  # The fraction is 0. Returning NA there is the same silent lie as encoding an
  # unmeasured quantity as 0, just pointing the other way: it discards a real
  # measurement of zero and makes the column look unmeasurable. That is why
  # mix_viral_nonv read 211/297 instead of 297/297 after the key-order fix.
  if (is.null(mix) || nrow(mix) == 0) return(NA_real_)
  lo <- pmin(a, b); hi <- pmax(a, b)
  hit <- mix$from == lo & mix$to == hi
  if (!any(hit, na.rm = TRUE)) return(0)
  as.numeric(mix$frac[which(hit)[1]])
}

#' Create mixing matrix for node types
#' @param g igraph object
#' @param node_types Named vector of node type labels
#' @return Tibble with edge type counts and fractions
mixing_matrix_df <- function(g, node_types) {
  if (igraph::vcount(g) == 0 || igraph::ecount(g) == 0) {
    return(tibble::tibble(from = character(), to = character(),
                          count = integer(), frac = numeric()))
  }

  vertex_names <- igraph::V(g)$name
  if (!is.null(names(node_types))) {
    types <- node_types[vertex_names]
  } else if (length(node_types) == igraph::vcount(g)) {
    types <- node_types
    names(types) <- vertex_names
  } else {
    return(tibble::tibble(from = character(), to = character(),
                          count = integer(), frac = numeric()))
  }

  el <- igraph::as_edgelist(g, names = TRUE)
  from_types <- types[el[, 1]]
  to_types <- types[el[, 2]]

  edge_type_pairs <- data.frame(
    from = pmin(from_types, to_types),
    to = pmax(from_types, to_types),
    stringsAsFactors = FALSE
  )

  mixing <- edge_type_pairs %>%
    dplyr::count(from, to, name = "count") %>%
    dplyr::mutate(frac = count / sum(count))

  all_types <- unique(c(from_types, to_types))
  all_types <- all_types[!is.na(all_types)]

  if (length(all_types) > 0) {
    all_combos <- expand.grid(from = all_types, to = all_types,
                              stringsAsFactors = FALSE) %>%
      dplyr::filter(from <= to) %>%
      tibble::as_tibble()
    mixing <- all_combos %>%
      dplyr::left_join(mixing, by = c("from", "to")) %>%
      dplyr::mutate(
        count = tidyr::replace_na(count, 0L),
        frac = tidyr::replace_na(frac, 0)
      )
  }

  mixing
}

#' Optimize Louvain community detection resolution via bootstrap stability
#'
#' Runs Louvain at multiple resolution candidates, bootstrapping community
#' detection at each resolution to measure stability via normalized mutual
#' information (NMI). Selects the resolution with the highest mean NMI
#' across sampled networks.
#'
#' @param network_files Character vector of .rds network file paths
#' @param resolution_candidates Numeric vector of resolutions to test
#' @param n_bootstrap Number of bootstrap replicates per resolution (default: 50)
#' @param max_networks Maximum number of networks to sample for testing (default: 30)
#' @param seed Random seed for reproducibility
#' @return List with optimal_resolution, stability_summary, and per-resolution results
#' @noRd
optimize_louvain_resolution <- function(network_files,
                                         resolution_candidates = c(0.5, 0.75, 1.0, 1.25, 1.5, 2.0),
                                         n_bootstrap = 50,
                                         max_networks = 30,
                                         seed = 42) {
  set.seed(seed)

  # Sample a representative subset of networks
  if (length(network_files) > max_networks) {
    sampled_files <- sample(network_files, max_networks)
  } else {
    sampled_files <- network_files
  }

  # Load graphs from network files
  graphs <- list()
  for (f in sampled_files) {
    g <- tryCatch({
      net <- readRDS(f)
      if (inherits(net, "igraph")) {
        net
      } else if (is.list(net) && "edges" %in% names(net)) {
        edges <- net$edges
        if (nrow(edges) == 0) NULL
        else {
          edges$weight <- 1 - edges$dist
          edges$weight <- pmax(edges$weight, 0.01)
          igraph::graph_from_data_frame(
            edges[, c("from", "to", "weight")],
            directed = FALSE
          )
        }
      } else NULL
    }, error = function(e) NULL)

    if (!is.null(g) && igraph::vcount(g) >= 10) {
      graphs[[basename(f)]] <- g
    }
  }

  if (length(graphs) == 0) {
    log_warning("No valid graphs found for resolution optimization; using default 1.0")
    return(list(optimal_resolution = 1.0, stability_summary = NULL, note = "No valid graphs"))
  }

  log_message(sprintf("  Resolution optimization: testing %d resolutions on %d networks (%d bootstraps each)",
                      length(resolution_candidates), length(graphs), n_bootstrap))

  # For each resolution, compute bootstrap stability
  stability_results <- data.frame(
    resolution = numeric(),
    mean_nmi = numeric(),
    sd_nmi = numeric(),
    mean_n_communities = numeric()
  )

  for (res in resolution_candidates) {
    nmi_scores <- c()

    for (g in graphs) {
      has_weights <- !is.null(igraph::E(g)$weight)

      # Run Louvain n_bootstrap times with different seeds
      memberships <- list()
      for (b in seq_len(n_bootstrap)) {
        set.seed(seed + b)
        comm <- if (has_weights) {
          igraph::cluster_louvain(g, weights = igraph::E(g)$weight, resolution = res)
        } else {
          igraph::cluster_louvain(g, resolution = res)
        }
        memberships[[b]] <- igraph::membership(comm)
      }

      # Compute pairwise NMI between bootstrap replicates
      # Use a sample of pairs for efficiency
      n_pairs <- min(choose(n_bootstrap, 2), 100)
      pair_indices <- if (n_bootstrap <= 15) {
        t(utils::combn(n_bootstrap, 2))
      } else {
        matrix(c(sample(n_bootstrap, n_pairs, replace = TRUE),
                 sample(n_bootstrap, n_pairs, replace = TRUE)), ncol = 2)
      }

      pair_nmis <- sapply(seq_len(nrow(pair_indices)), function(idx) {
        i <- pair_indices[idx, 1]
        j <- pair_indices[idx, 2]
        if (i == j) return(1.0)
        tryCatch({
          igraph::compare(memberships[[i]], memberships[[j]], method = "nmi")
        }, error = function(e) NA_real_)
      })

      nmi_scores <- c(nmi_scores, mean(pair_nmis, na.rm = TRUE))
    }

    mean_n_comm <- mean(sapply(graphs, function(g) {
      set.seed(seed)
      has_w <- !is.null(igraph::E(g)$weight)
      comm <- if (has_w) {
        igraph::cluster_louvain(g, weights = igraph::E(g)$weight, resolution = res)
      } else {
        igraph::cluster_louvain(g, resolution = res)
      }
      length(unique(igraph::membership(comm)))
    }))

    stability_results <- rbind(stability_results, data.frame(
      resolution = res,
      mean_nmi = mean(nmi_scores, na.rm = TRUE),
      sd_nmi = sd(nmi_scores, na.rm = TRUE),
      mean_n_communities = mean_n_comm
    ))

    log_message(sprintf("    Resolution %.2f: mean NMI = %.4f (sd = %.4f), mean communities = %.1f",
                        res, mean(nmi_scores, na.rm = TRUE),
                        sd(nmi_scores, na.rm = TRUE), mean_n_comm))
  }

  # Select resolution with highest mean NMI
  optimal_idx <- which.max(stability_results$mean_nmi)
  optimal_res <- stability_results$resolution[optimal_idx]

  log_message(sprintf("  Optimal resolution: %.2f (mean NMI = %.4f)",
                      optimal_res, stability_results$mean_nmi[optimal_idx]))

  list(
    optimal_resolution = optimal_res,
    stability_summary = stability_results,
    n_graphs_tested = length(graphs),
    n_bootstrap = n_bootstrap
  )
}

#' Extract nodes from various network object formats
#' @param network_obj Network object
#' @return Character vector of unique node names
extract_network_nodes <- function(network_obj) {
  if (is.null(network_obj)) return(character(0))

  edges <- NULL

  if (is.data.frame(network_obj)) {
    edges <- network_obj
  } else if (inherits(network_obj, "igraph")) {
    return(igraph::V(network_obj)$name)
  } else if (is.list(network_obj)) {
    if ("edges" %in% names(network_obj)) {
      edges <- network_obj$edges
    } else if ("edge_list" %in% names(network_obj)) {
      edges <- network_obj$edge_list
    }
  }

  if (is.null(edges) || nrow(edges) == 0) return(character(0))

  from_col <- NULL
  to_col <- NULL

  if ("from" %in% colnames(edges) && "to" %in% colnames(edges)) {
    from_col <- "from"
    to_col <- "to"
  } else if ("source" %in% colnames(edges) && "target" %in% colnames(edges)) {
    from_col <- "source"
    to_col <- "target"
  } else if ("V1" %in% colnames(edges) && "V2" %in% colnames(edges)) {
    from_col <- "V1"
    to_col <- "V2"
  } else if (ncol(edges) >= 2) {
    from_col <- colnames(edges)[1]
    to_col <- colnames(edges)[2]
  }

  if (is.null(from_col) || is.null(to_col)) return(character(0))

  unique(c(edges[[from_col]], edges[[to_col]]))
}

#' Bootstrap graph metrics with confidence intervals
#' @param g igraph object
#' @param B Number of bootstrap iterations
#' @param seed Random seed
#' @return Tibble with metric estimates and CIs
bootstrap_graph_metrics <- function(g, B = 200, seed = 1) {
  set.seed(seed)
  if (igraph::vcount(g) == 0) {
    return(tibble::tibble(metric = character(), mean = numeric(),
                          lwr = numeric(), upr = numeric()))
  }

  vnames <- igraph::V(g)$name
  Tm <- replicate(B, {
    keep <- unique(sample(vnames, length(vnames), replace = TRUE))
    gs <- igraph::induced_subgraph(g, vids = keep)
    c(
      density = safe_density(gs),
      mean_degree = if (igraph::vcount(gs) > 0) mean(igraph::degree(gs)) else 0,
      global_clust = if (igraph::vcount(gs) > 2) igraph::transitivity(gs, type = "global") else 0,
      giant_comp_frac = giant_component_fraction(gs),
      n_components = igraph::components(gs)$no
    )
  })

  df <- tibble::as_tibble(t(Tm))
  dplyr::summarise_all(df, ~stats::quantile(., probs = c(0.5, 0.025, 0.975), na.rm = TRUE)) |>
    tidyr::pivot_longer(dplyr::everything(), names_to = c("metric", ".stat"), names_sep = "_") |>
    tidyr::pivot_wider(names_from = ".stat", values_from = value) |>
    dplyr::rename(mean = `50%`, lwr = `2.5%`, upr = `97.5%`)
}

# ==============================================================================
# 7. SIZE NORMALIZATION
# ==============================================================================

#' Determine whether linear or GAM correction is appropriate for a metric
#'
#' Uses an F-test comparing linear vs quadratic fits. If the quadratic term
#' significantly improves the fit (p < threshold), the relationship is non-linear
#' and GAM is recommended. Otherwise, linear correction suffices.
#'
#' @param metric_values Numeric vector of metric values
#' @param log_size_values Numeric vector of log-transformed network sizes
#' @param p_threshold P-value threshold for the quadratic F-test (default: 0.01)
#' @return Character string: "GAM" or "Linear" (or "Unknown" on error)
determine_size_correction_method <- function(metric_values, log_size_values,
                                              p_threshold = 0.01) {
  tryCatch({
    df_tmp <- data.frame(y = metric_values, x = log_size_values)
    df_tmp <- df_tmp[complete.cases(df_tmp), ]
    if (nrow(df_tmp) < 10) return("Unknown")
    lm_lin <- lm(y ~ x, data = df_tmp, na.action = na.exclude)
    lm_quad <- lm(y ~ x + I(x^2), data = df_tmp, na.action = na.exclude)
    f_test <- anova(lm_lin, lm_quad)
    if (!is.na(f_test$`Pr(>F)`[2]) && f_test$`Pr(>F)`[2] < p_threshold) "GAM" else "Linear"
  }, error = function(e) "Unknown")
}

#' Add size-normalized and residualized network metrics
#'
#' Creates additional columns for each metric:
#' 1. log_n_nodes - log-transformed network size
#' 2. {metric}_resid - residuals after regressing out size effects
#' 3. {metric}_scaled - z-scored within size bins
#'
#' @param df Data frame with network metrics
#' @param metrics Vector of metric column names to normalize
#' @param size_col Column name for network size (default: "n_nodes")
#' @param method Residualization method: "linear", "gam" (spline), or "auto"
#' @param gam_k Number of knots for GAM spline (default: 5)
#' @return Data frame with additional normalized columns (_resid suffix)
add_size_normalized_metrics <- function(
    df,
    metrics = c("modularity", "mean_degree", "global_clustering",
                "n_communities", "giant_comp_frac"),
    size_col = "n_nodes",
    method = "auto",
    gam_k = 5
) {

  if (!size_col %in% colnames(df)) {
    warning(sprintf("Size column '%s' not found", size_col))
    return(df)
  }

  # Check if mgcv is available for GAM
  has_mgcv <- requireNamespace("mgcv", quietly = TRUE)
  if (method %in% c("gam", "auto") && !has_mgcv) {
    warning("Package 'mgcv' not available. Falling back to linear residualization.")
    method <- "linear"
  }

  # Add log-transformed size
  df <- df %>%
    mutate(
      log_n_nodes = log10(.data[[size_col]] + 1),
      log_n_edges = if ("n_edges" %in% colnames(.)) log10(n_edges + 1) else NA_real_
    )

  # Create size categories for descriptive purposes
  df <- df %>%
    mutate(
      size_category = case_when(
        .data[[size_col]] < 500 ~ "small (<500)",
        .data[[size_col]] < 2000 ~ "medium (500-2k)",
        .data[[size_col]] < 10000 ~ "large (2k-10k)",
        TRUE ~ "very_large (>10k)"
      ),
      size_category = factor(size_category,
                             levels = c("small (<500)", "medium (500-2k)",
                                        "large (2k-10k)", "very_large (>10k)"))
    )

  # For each metric, create residualized version
  available_metrics <- intersect(metrics, colnames(df))

  for (metric in available_metrics) {
    if (sum(!is.na(df[[metric]])) < 10) next

    resid_col <- paste0(metric, "_resid")

    tryCatch({
      # Determine which method to use
      use_method <- method

      if (method == "auto") {
        # Test linearity: compare linear vs quadratic fit
        # If quadratic significantly better, use GAM
        lm_linear <- lm(as.formula(paste(metric, "~ log_n_nodes")),
                        data = df, na.action = na.exclude)
        lm_quad <- lm(as.formula(paste(metric, "~ log_n_nodes + I(log_n_nodes^2)")),
                      data = df, na.action = na.exclude)

        # Use F-test to compare models
        anova_result <- tryCatch(anova(lm_linear, lm_quad), error = function(e) NULL)

        if (!is.null(anova_result) && anova_result$`Pr(>F)`[2] < 0.01) {
          # Quadratic significantly better -> relationship is non-linear -> use GAM
          use_method <- "gam"
        } else {
          use_method <- "linear"
        }
      }

      if (use_method == "gam" && has_mgcv) {
        # Use GAM with smoothing spline for non-linear correction
        # s() creates a smooth function, k controls flexibility
        model <- mgcv::gam(
          as.formula(paste(metric, "~ s(log_n_nodes, k =", gam_k, ")")),
          data = df,
          na.action = na.exclude
        )
        df[[resid_col]] <- residuals(model)
        r2 <- summary(model)$r.sq
        attr(df, paste0(metric, "_size_r2")) <- r2
        attr(df, paste0(metric, "_method")) <- "gam"

      } else {
        # Linear residualization (original method)
        model <- lm(
          as.formula(paste(metric, "~ log_n_nodes")),
          data = df,
          na.action = na.exclude
        )
        df[[resid_col]] <- residuals(model)
        r2 <- summary(model)$r.squared
        attr(df, paste0(metric, "_size_r2")) <- r2
        attr(df, paste0(metric, "_method")) <- "linear"
      }

    }, error = function(e) {
      warning(sprintf("Could not residualize %s: %s", metric, e$message))
      df[[resid_col]] <<- NA_real_
    })

  }

  df
}

#' Calculate size-correlation diagnostics for all metrics
#' @param df Data frame with network metrics
#' @param metrics Metrics to check
#' @param size_col Size column name
#' @return Tibble with correlation statistics for each metric
diagnose_size_correlations <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "giant_comp_frac", 
                "n_communities", "global_clust_coef", "mean_local_clust", 
                "degree_entropy", "mean_betweenness", "diameter", 
                "avg_path_length", "max_kcore"),
    size_col = "n_nodes"
) {

  available <- intersect(metrics, colnames(df))

  if (!"log_n_nodes" %in% colnames(df)) {
    df$log_n_nodes <- log10(df[[size_col]] + 1)
  }

  purrr::map_dfr(available, function(metric) {
    vals <- df[[metric]]
    sizes <- df[[size_col]]
    log_sizes <- df$log_n_nodes

    cor_raw <- cor.test(vals, sizes, method = "spearman", use = "complete.obs")
    cor_log <- cor.test(vals, log_sizes, method = "spearman", use = "complete.obs")

    model <- lm(vals ~ log_sizes, na.action = na.exclude)
    r2 <- summary(model)$r.squared

    tibble(
      metric = metric,
      cor_spearman = cor_raw$estimate,
      cor_spearman_p = cor_raw$p.value,
      cor_spearman_log = cor_log$estimate,
      cor_spearman_log_p = cor_log$p.value,
      r_squared = r2,
      variance_explained_pct = r2 * 100,
      interpretation = case_when(
        r2 > 0.5 ~ "CRITICAL: >50% variance from size - must normalize",
        r2 > 0.25 ~ "HIGH: 25-50% variance from size - should normalize",
        r2 > 0.1 ~ "MODERATE: 10-25% variance from size - consider normalizing",
        TRUE ~ "LOW: <10% variance from size - likely robust"
      )
    )
  })
}

#' Test whether group differences survive size adjustment
#' @param df Data frame
#' @param metric Metric to test
#' @param group_var Grouping variable
#' @param size_col Size column
#' @param include_random Include random effect for sample_id
#' @return List with model comparison results
test_size_adjusted_association <- function(
    df,
    metric,
    group_var = "status_3mo",
    size_col = "n_nodes",
    include_random = TRUE
) {

  analysis_df <- df %>%
    filter(!is.na(.data[[metric]]), !is.na(.data[[group_var]]),
           !is.na(.data[[size_col]])) %>%
    mutate(log_size = log10(.data[[size_col]] + 1))

  if (nrow(analysis_df) < 20) {
    return(list(error = "Insufficient data"))
  }

  results <- list()

  # Model 1: Unadjusted
  if (include_random && "sample_id" %in% colnames(analysis_df)) {
    formula_unadj <- as.formula(paste(metric, "~", group_var, "+ (1|sample_id)"))
    model_unadj <- tryCatch(
      lme4::lmer(formula_unadj, data = analysis_df, REML = FALSE),
      error = function(e) {
        lm(as.formula(paste(metric, "~", group_var)), data = analysis_df)
      }
    )
  } else {
    formula_unadj <- as.formula(paste(metric, "~", group_var))
    model_unadj <- lm(formula_unadj, data = analysis_df)
  }

  # Model 2: Size-adjusted
  if (include_random && "sample_id" %in% colnames(analysis_df)) {
    formula_adj <- as.formula(paste(metric, "~", group_var, "+ log_size + (1|sample_id)"))
    model_adj <- tryCatch(
      lme4::lmer(formula_adj, data = analysis_df, REML = FALSE),
      error = function(e) {
        lm(as.formula(paste(metric, "~", group_var, "+ log_size")), data = analysis_df)
      }
    )
  } else {
    formula_adj <- as.formula(paste(metric, "~", group_var, "+ log_size"))
    model_adj <- lm(formula_adj, data = analysis_df)
  }

  # Extract p-values
  get_group_p <- function(model) {
    tryCatch({
      if (inherits(model, "lmerMod")) {
        anova_result <- car::Anova(model, type = 2)
        anova_result[group_var, "Pr(>Chisq)"]
      } else {
        anova_result <- anova(model)
        anova_result[group_var, "Pr(>F)"]
      }
    }, error = function(e) NA_real_)
  }

  p_unadj <- get_group_p(model_unadj)
  p_adj <- get_group_p(model_adj)

  results$summary <- tibble(
    metric = metric,
    group_var = group_var,
    n_obs = nrow(analysis_df),
    p_unadjusted = p_unadj,
    p_size_adjusted = p_adj,
    conclusion = case_when(
      is.na(p_unadj) | is.na(p_adj) ~ "Could not test",
      p_unadj < 0.05 & p_adj < 0.05 ~ "ROBUST: Effect survives size adjustment",
      p_unadj < 0.05 & p_adj >= 0.05 ~ "CONFOUNDED: Effect explained by size",
      p_unadj >= 0.05 & p_adj < 0.05 ~ "MASKED: Effect revealed after adjustment",
      TRUE ~ "NO EFFECT: Not significant either way"
    )
  )

  results$model_unadjusted <- model_unadj
  results$model_adjusted <- model_adj

  results
}

# ==============================================================================
# 8. STATISTICAL HELPERS
# ==============================================================================

#' Run multiple comparison correction
#' @param p_values Vector of p-values
#' @param method Correction method (default: "BH")
#' @return Vector of adjusted p-values
adjust_p_values <- function(p_values, method = "BH") {
  p.adjust(p_values, method = method)
}

#' Calculate Jaccard similarity between two sets
#' @param set1 Character vector
#' @param set2 Character vector
#' @return Jaccard similarity coefficient
jaccard_similarity <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  union_size <- length(union(set1, set2))

  if (union_size == 0) return(NA_real_)
  intersection / union_size
}

#' Calculate Sorensen-Dice coefficient between two sets
#' @param set1 Character vector
#' @param set2 Character vector
#' @return Sorensen-Dice coefficient
sorensen_dice <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  total <- length(set1) + length(set2)

  if (total == 0) return(NA_real_)
  2 * intersection / total
}

#' Extract pre-computed p-value from stat_results for a metric and comparison type
#'
#' Safely navigates the nested stat_results list to retrieve the correct p-value.
#' Returns NA if the path does not exist or stat_results is NULL.
#'
#' @param stat_results Statistical results list from run_statistics()
#' @param metric Metric name (e.g., "modularity")
#' @param analysis_type One of "clinical", "tissue", "temporal", "hla", "drtc"
#' @param tissue Optional tissue filter (e.g., "PBMC", "Kidney") for tissue-stratified results
#' @param p_field P-value field name (default: "mixed_p_value")
#' @return Numeric p-value or NA
extract_stat_p <- function(stat_results, metric, analysis_type,
                           tissue = NULL, p_field = "mixed_p_value") {
  if (is.null(stat_results)) return(NA_real_)

  # Navigate to the analysis type
  analysis <- stat_results[[analysis_type]]
  if (is.null(analysis)) return(NA_real_)

  # Navigate to the metric
  metric_results <- analysis[[metric]]
  if (is.null(metric_results)) return(NA_real_)

  # If tissue-stratified result requested

  if (!is.null(tissue)) {
    tissue_results <- metric_results$tissue_stratified[[tissue]]
    if (is.null(tissue_results)) return(NA_real_)
    p <- tissue_results[[p_field]]
    if (is.null(p)) p <- tissue_results$p_value
    return(if (is.null(p)) NA_real_ else as.numeric(p))
  }

  # Direct p-value extraction
  p <- metric_results[[p_field]]
  if (is.null(p)) return(NA_real_)
  as.numeric(p)
}

#' Get canonical network metric definitions
#'
#' Single source of truth for all network metric names used across the pipeline.
#' All modules (statistics, HLA, longitudinal, visualization) should call this
#' function rather than maintaining their own copies.
#'
#' @param df Optional dataframe — if provided, filters each category to columns
#'   actually present in the data
#' @return Named list with metric vectors by category:
#'   core, degree, strength, clustering, component, path, drtc, temporal,
#'   resid, drtc_resid, raw, preferred, all
#' @export
get_metric_definitions <- function(df = NULL) {
  # Core topology (fundamental network properties)
  core <- c("modularity", "density", "mean_degree", "giant_comp_frac",
            "n_nodes", "n_edges", "log_n_nodes", "log_n_edges")

  # Degree distribution
  degree <- c("sd_degree", "degree_variance", "degree_cv", "degree_entropy")

  # Strength/weight
  strength <- c("mean_strength", "sd_strength", "mean_edge_weight",
                "strength_variance", "strength_cv")

  # Clustering
  clustering <- c("global_clust_coef", "mean_local_clust", "mean_local_clust_weighted")

  # Component/community structure
  component <- c("n_components", "n_communities", "max_kcore",
                  "mean_kcore", "frac_in_max_core")

  # Path/distance
  path <- c("avg_path_length", "diameter")

  # DRTC (Donor-Reactive T-Cell) metrics
  drtc <- c("CD8_DRTC_fraction", "CD4_DRTC_fraction",
            "CD8_DRTC_connectivity", "CD4_DRTC_connectivity",
            "assortativity_drtc",
            "mix_drtc_drtc", "mix_drtc_nond")

  # Temporal/dynamic metrics
  temporal <- c("node_turnover", "node_retention", "edge_jaccard")

  # Size-adjusted residual metrics (preferred for modeling)
  resid <- c("modularity_resid", "density_resid", "mean_degree_resid",
             "degree_entropy_resid", "giant_comp_frac_resid",
             "global_clust_coef_resid", "mean_local_clust_resid",
             "mean_local_clust_weighted_resid", "degree_cv_resid",
             "mean_betweenness_resid", "max_betweenness_resid",
             "betweenness_centralization_resid", "global_efficiency_resid",
             "avg_path_length_resid", "diameter_resid",
             "mean_strength_resid", "sd_strength_resid",
             "sd_degree_resid", "n_components_resid", "n_communities_resid",
             "max_kcore_resid", "mean_kcore_resid", "frac_in_max_core_resid",
             "strength_variance_resid", "strength_cv_resid",
             "degree_variance_resid", "mean_edge_weight_resid")

  # Residualized DRTC
  # assortativity_drtc_resid removed: declared here and in 06_predictions.R but
  # never created as a column in unified_graph_metrics.csv.
  drtc_resid <- c("CD8_DRTC_fraction_resid", "CD4_DRTC_fraction_resid",
                   "CD8_DRTC_connectivity_resid", "CD4_DRTC_connectivity_resid")

  # Combine
  raw <- unique(c(core, degree, strength, clustering, component, path))
  preferred <- c(resid, drtc, drtc_resid)
  all <- unique(c(raw, drtc, temporal, resid, drtc_resid))

  # Filter by available columns if dataframe provided
  if (!is.null(df)) {
    cols <- names(df)
    core <- intersect(core, cols)
    degree <- intersect(degree, cols)
    strength <- intersect(strength, cols)
    clustering <- intersect(clustering, cols)
    component <- intersect(component, cols)
    path <- intersect(path, cols)
    drtc <- intersect(drtc, cols)
    temporal <- intersect(temporal, cols)
    resid <- intersect(resid, cols)
    drtc_resid <- intersect(drtc_resid, cols)
    raw <- intersect(raw, cols)
    preferred <- intersect(preferred, cols)
    all <- intersect(all, cols)
  }

  list(
    core = core, degree = degree, strength = strength,
    clustering = clustering, component = component, path = path,
    drtc = drtc, temporal = temporal,
    resid = resid, drtc_resid = drtc_resid,
    raw = raw, preferred = preferred, all = all
  )
}

#' Apply cross-metric BH correction to a results list
#'
#' Collects p-values across all metrics in a results list, applies BH correction,
#' and stores the adjusted values back into each metric's results.
#'
#' @param results Named list of per-metric results (e.g., stat_results$clinical)
#' @param p_field Source p-value field name (default: "mixed_p_value")
#' @param adjusted_field Name for the new adjusted p-value field
#' @return Modified results list with adjusted p-values added
apply_cross_metric_bh <- function(results, p_field = "mixed_p_value",
                                   adjusted_field = "mixed_p_bh_across_metrics") {
  if (is.null(results) || length(results) == 0) return(results)

  # Collect all p-values
  metrics <- names(results)
  p_values <- sapply(metrics, function(m) {
    if (is.null(results[[m]])) return(NA_real_)
    p <- results[[m]][[p_field]]
    if (is.null(p)) NA_real_ else as.numeric(p)
  })

  # Apply BH correction
  p_adjusted <- p.adjust(p_values, method = "BH")

  # Store back
  for (i in seq_along(metrics)) {
    if (!is.null(results[[metrics[i]]])) {
      results[[metrics[i]]][[adjusted_field]] <- p_adjusted[i]
    }
  }

  results
}

#' Compute a mixed-effects model p-value for a metric by a grouping variable
#'
#' Convenience wrapper for visualization code that needs mixed-effects p-values
#' for comparisons not covered by the main statistics module (e.g., induction,
#' clinical variables, PCA scores).
#'
#' @param df Data frame with repeated measures
#' @param metric Column name of the response variable
#' @param group_var Column name of the grouping variable
#' @param covariates Additional covariates to include (default: tissue + timepoint + log_n_nodes)
#' @param random_effect Random effect term (default: "sample_id")
#' @return Numeric p-value or NA
compute_mixed_p <- function(df, metric, group_var,
                            covariates = c("tissue", "timepoint", "log_n_nodes"),
                            random_effect = "sample_id",
                            fallback = TRUE) {
  # Validate required columns
  if (!metric %in% colnames(df) || !group_var %in% colnames(df)) {
    return(NA_real_)
  }

  # Remove rows with NA in metric or group_var
  valid_df <- df[!is.na(df[[metric]]) & !is.na(df[[group_var]]), , drop = FALSE]
  if (nrow(valid_df) < 5 || length(unique(valid_df[[group_var]])) < 2) {
    return(NA_real_)
  }

  # Try mixed model first
  mixed_p <- tryCatch({
    available_covs <- intersect(covariates, colnames(valid_df))
    re_col <- intersect(random_effect, colnames(valid_df))

    if (length(re_col) == 0) return(NA_real_)

    # Drop covariates that have fewer than 2 unique non-NA levels
    available_covs <- Filter(function(cv) {
      length(unique(na.omit(valid_df[[cv]]))) >= 2
    }, available_covs)

    # Verify random effect has > 1 level
    if (length(unique(na.omit(valid_df[[re_col]]))) < 2) return(NA_real_)

    # Build formula
    fixed_terms <- paste(c(group_var, available_covs), collapse = " + ")
    formula_str <- sprintf("%s ~ %s + (1|%s)", metric, fixed_terms, re_col)

    model <- safe_lmer(as.formula(formula_str), valid_df, REML = TRUE)
    if (is.null(model)) return(NA_real_)

    anova_result <- safe_anova(model, type = 3)
    if (is.null(anova_result) || !group_var %in% rownames(anova_result)) return(NA_real_)

    p_col <- if ("Pr(>Chisq)" %in% colnames(anova_result)) {
      "Pr(>Chisq)"
    } else if ("Pr(>F)" %in% colnames(anova_result)) {
      "Pr(>F)"
    } else {
      return(NA_real_)
    }

    as.numeric(anova_result[group_var, p_col])
  }, error = function(e) NA_real_)

  # If mixed model succeeded, return the result
  if (!is.na(mixed_p)) {
    attr(mixed_p, "test") <- "mixed"
    return(mixed_p)
  }

  # Fallback to Kruskal-Wallis when mixed model fails
  if (fallback) {
    kw_p <- tryCatch({
      kw <- kruskal.test(valid_df[[metric]] ~ factor(valid_df[[group_var]]))
      kw$p.value
    }, error = function(e) NA_real_)
    attr(kw_p, "test") <- "kw"
    return(kw_p)
  }

  NA_real_
}

#' Format p-value label from compute_mixed_p result
#'
#' Uses the "test" attribute to label as "Mixed-model p" or "KW p".
#' Returns "p = NA" when the value is NA.
#'
#' @param p_val Result from compute_mixed_p (with optional "test" attribute)
#' @param fmt sprintf format for the p-value (default "%.3f")
#' @return Character string like "Mixed-model p = 0.042" or "KW p = 0.123"
format_test_p <- function(p_val, fmt = "%.3f") {
  if (is.na(p_val)) return("p = NA")
  test_type <- attr(p_val, "test")
  label <- if (identical(test_type, "kw")) "KW p" else "Mixed-model p"
  sprintf(paste0(label, " = ", fmt), p_val)
}

#' Run Wilcoxon test with effect size
#' @param x Values for group 1
#' @param y Values for group 2
#' @param paired Whether test is paired
#' @return List with test results and effect size
wilcox_with_effect <- function(x, y, paired = FALSE) {
  test_result <- wilcox.test(x, y, paired = paired, exact = FALSE)

  nx <- length(x)
  ny <- length(y)
  U <- test_result$statistic
  r <- 1 - (2 * U) / (nx * ny)

  list(
    statistic = test_result$statistic,
    p_value = test_result$p.value,
    effect_size = r,
    effect_interpretation = case_when(
      abs(r) < 0.1 ~ "negligible",
      abs(r) < 0.3 ~ "small",
      abs(r) < 0.5 ~ "medium",
      TRUE ~ "large"
    )
  )
}

#' Generate summary statistics for a numeric variable by group
#' @param df Data frame
#' @param var_name Variable name
#' @param group_var Grouping variable name
#' @return Tibble with summary statistics
summarize_by_group <- function(df, var_name, group_var) {
  df %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::summarise(
      n = sum(!is.na(.data[[var_name]])),
      mean = mean(.data[[var_name]], na.rm = TRUE),
      sd = sd(.data[[var_name]], na.rm = TRUE),
      median = median(.data[[var_name]], na.rm = TRUE),
      q25 = quantile(.data[[var_name]], 0.25, na.rm = TRUE),
      q75 = quantile(.data[[var_name]], 0.75, na.rm = TRUE),
      min = min(.data[[var_name]], na.rm = TRUE),
      max = max(.data[[var_name]], na.rm = TRUE),
      .groups = "drop"
    )
}

#' Calculate pairwise comparisons with adjusted p-values
#' @param df Data frame
#' @param y_var Response variable name
#' @param group_var Grouping variable name
#' @param comparisons List of pairwise comparisons
#' @param method Statistical test method
#' @param p_adjust_method P-value adjustment method
#' @return Data frame with comparison results
calculate_adjusted_pairwise <- function(df, y_var, group_var,
                                        comparisons = NULL,
                                        method = "wilcox.test",
                                        p_adjust_method = "BH") {

  groups <- unique(df[[group_var]])
  groups <- groups[!is.na(groups)]

  if (is.null(comparisons)) {
    comparisons <- combn(groups, 2, simplify = FALSE)
  }

  results <- purrr::map_dfr(comparisons, function(pair) {
    x <- df[[y_var]][df[[group_var]] == pair[1]]
    y <- df[[y_var]][df[[group_var]] == pair[2]]

    x <- x[!is.na(x)]
    y <- y[!is.na(y)]

    if (length(x) < 2 || length(y) < 2) {
      return(tibble::tibble(
        group1 = pair[1],
        group2 = pair[2],
        n1 = length(x),
        n2 = length(y),
        p_value = NA_real_
      ))
    }

    test_result <- tryCatch({
      if (method == "wilcox.test") {
        wilcox.test(x, y, exact = FALSE)
      } else if (method == "t.test") {
        t.test(x, y)
      } else {
        wilcox.test(x, y, exact = FALSE)
      }
    }, error = function(e) NULL)

    tibble::tibble(
      group1 = as.character(pair[1]),
      group2 = as.character(pair[2]),
      n1 = length(x),
      n2 = length(y),
      p_value = if (!is.null(test_result)) test_result$p.value else NA_real_,
      effect_size = cohens_d(x, y)
    )
  })

  results$p_adjusted <- p.adjust(results$p_value, method = p_adjust_method)

  results$label <- case_when(
    is.na(results$p_adjusted) ~ "NA",
    results$p_adjusted < 0.001 ~ "***",
    results$p_adjusted < 0.01 ~ "**",
    results$p_adjusted < 0.05 ~ "*",
    results$p_adjusted < 0.1 ~ ".",
    TRUE ~ "ns"
  )

  results
}

#' Bootstrap confidence interval for a statistic
#' @param data Numeric vector
#' @param stat_fn Function to calculate statistic
#' @param n_boot Number of bootstrap iterations
#' @param conf_level Confidence level
#' @param seed Random seed
#' @return List with estimate, lower, and upper
bootstrap_ci <- function(data, stat_fn = mean, n_boot = 1000,
                         conf_level = 0.95, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  data <- data[!is.na(data)]
  if (length(data) == 0) return(list(estimate = NA, lower = NA, upper = NA))

  boot_stats <- replicate(n_boot, {
    boot_sample <- sample(data, length(data), replace = TRUE)
    stat_fn(boot_sample)
  })

  alpha <- 1 - conf_level
  list(
    estimate = stat_fn(data),
    lower = quantile(boot_stats, alpha / 2, na.rm = TRUE),
    upper = quantile(boot_stats, 1 - alpha / 2, na.rm = TRUE)
  )
}

#' Correlation test p-value matrix
#' @param mat Numeric matrix
#' @param conf.level Confidence level
#' @return List with p-value matrix
cor.mtest <- function(mat, conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      tmp <- cor.test(mat[, i], mat[, j], method = "spearman")
      p.mat[i, j] <- p.mat[j, i] <- tmp$p.value
    }
  }
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
  list(p = p.mat)
}

# ==============================================================================
# 9. VISUALIZATION HELPERS
# ==============================================================================

# ==============================================================================
# CUSTOM GGSIGNIF COMPARISONS (avoiding broken ggpubr stat_compare_means)
# ==============================================================================
#
# IMPORTANT: ggpubr's stat_compare_means p.adjust.method parameter is broken
# per the package authors. This helper function provides correct BH-adjusted
# pairwise comparisons using ggsignif instead.
#

#' Create properly BH-corrected comparison annotations for ggplot
#'
#' This function replaces the broken ggpubr::stat_compare_means p.adjust.method
#' with correctly calculated BH-adjusted p-values using ggsignif.
#'
#' @param data Data frame containing the data
#' @param y_var Name of the y variable (character)
#' @param group_var Name of the grouping variable (character)
#' @param comparisons List of comparison pairs, e.g., list(c("A", "B"), c("B", "C"))
#'   If NULL, all pairwise comparisons are made
#' @param test Statistical test function (default: wilcox.test)
#' @param p_adjust_method P-value adjustment method (default: "BH")
#' @param step_increase Vertical spacing between comparisons (default: 0.1)
#' @param textsize Size of annotation text (default: 3.5)
#' @param tip_length Length of bracket tips (default: 0.02)
#' @param y_position Starting y position for annotations (NULL = auto-calculate)
#' @return List of ggsignif layers to add to a ggplot
#' @export
add_bh_corrected_comparisons <- function(data, y_var, group_var,
                                          comparisons = NULL,
                                          test = wilcox.test,
                                          p_adjust_method = "BH",
                                          step_increase = 0.1,
                                          textsize = 3.5,
                                          tip_length = 0.02,
                                          y_position = NULL) {

  if (!requireNamespace("ggsignif", quietly = TRUE)) {
    warning("ggsignif package not available - skipping comparison annotations")
    return(NULL)
  }

  # Get groups
  groups <- unique(data[[group_var]])
  groups <- groups[!is.na(groups)]

  # Generate all pairwise comparisons if not specified
  if (is.null(comparisons)) {
    comparisons <- utils::combn(as.character(groups), 2, simplify = FALSE)
  }

  # Calculate all raw p-values
  raw_p_values <- sapply(comparisons, function(pair) {
    x <- data[[y_var]][data[[group_var]] == pair[1]]
    y <- data[[y_var]][data[[group_var]] == pair[2]]
    x <- x[!is.na(x)]
    y <- y[!is.na(y)]

    if (length(x) < 2 || length(y) < 2) return(NA)

    tryCatch({
      test(x, y)$p.value
    }, error = function(e) NA)
  })

  # Apply BH correction to ALL comparisons together
  adj_p_values <- p.adjust(raw_p_values, method = p_adjust_method)

  # Create annotation labels
  labels <- sapply(adj_p_values, function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return(sprintf("p=%.2e***", p))
    if (p < 0.01) return(sprintf("p=%.3f**", p))
    if (p < 0.05) return(sprintf("p=%.3f*", p))
    if (p < 0.1) return(sprintf("p=%.3f.", p))
    return(sprintf("p=%.3f", p))
  })

  # Calculate y positions if not specified
  if (is.null(y_position)) {
    y_range <- range(data[[y_var]], na.rm = TRUE)
    y_max <- y_range[2]
    y_span <- diff(y_range)
    y_position <- y_max + y_span * 0.05
  }

  # Create ggsignif layers for each comparison
  signif_layers <- list()
  for (i in seq_along(comparisons)) {
    y_pos <- y_position + (i - 1) * step_increase * diff(range(data[[y_var]], na.rm = TRUE))

    signif_layers[[i]] <- ggsignif::geom_signif(
      comparisons = list(comparisons[[i]]),
      annotations = labels[i],
      y_position = y_pos,
      textsize = textsize,
      tip_length = tip_length,
      vjust = 0.2
    )
  }

  signif_layers
}

#' Convenience function to get BH-corrected pairwise p-values
#'
#' Returns a data frame with all pairwise comparisons and BH-adjusted p-values.
#' Use this when you need the p-values for custom formatting.
#'
#' @param data Data frame
#' @param y_var Name of y variable
#' @param group_var Name of grouping variable
#' @param test Statistical test function (default: wilcox.test)
#' @param p_adjust_method Adjustment method (default: "BH")
#' @return Data frame with comparisons and adjusted p-values
#' @export
get_bh_corrected_pvalues <- function(data, y_var, group_var,
                                      test = wilcox.test,
                                      p_adjust_method = "BH") {

  groups <- unique(data[[group_var]])
  groups <- groups[!is.na(groups)]
  comparisons <- utils::combn(as.character(groups), 2, simplify = FALSE)

  results <- do.call(rbind, lapply(comparisons, function(pair) {
    x <- data[[y_var]][data[[group_var]] == pair[1]]
    y <- data[[y_var]][data[[group_var]] == pair[2]]
    x <- x[!is.na(x)]
    y <- y[!is.na(y)]

    raw_p <- tryCatch({
      test(x, y)$p.value
    }, error = function(e) NA)

    data.frame(
      group1 = pair[1],
      group2 = pair[2],
      n1 = length(x),
      n2 = length(y),
      p_raw = raw_p
    )
  }))

  # Apply BH correction
  results$p_adj <- p.adjust(results$p_raw, method = p_adjust_method)

  # Add significance labels
  results$label <- dplyr::case_when(
    is.na(results$p_adj) ~ "NA",
    results$p_adj < 0.001 ~ "***",
    results$p_adj < 0.01 ~ "**",
    results$p_adj < 0.05 ~ "*",
    results$p_adj < 0.1 ~ ".",
    TRUE ~ "ns"
  )

  results
}

# ==============================================================================
# COLOR PALETTES - Loaded from config for consistency across all visualizations
# ==============================================================================

# Default colors (used as fallback if config not loaded)
# Based on Wong, 2011 colorblind-friendly palette
.DEFAULT_COLORS <- list(
  outcome = c("Stable" = "#0072B2", "Borderline" = "#E69F00", "Reject" = "#D55E00"),
  tissue = c("PBMC" = "#0072B2", "Kidney" = "#CC79A7"),
  timepoint = c("0" = "#C6DBEF", "3" = "#6BAED6", "6" = "#2171B5", "12" = "#08306B"),
  induction = c("atg" = "#D55E00", "alemtuzumab" = "#D55E00", "basiliximab" = "#0072B2",
                "none" = "#009E73", "campath" = "#D55E00", "simulect" = "#0072B2",
                "solumedrol" = "#009E73"),
  hla_mismatch = c("0" = "#009E73", "1-2" = "#F0E442", "3-4" = "#E69F00", "5-6" = "#D55E00"),
  drtc = c("CD4" = "#009E73", "CD8" = "#D55E00"),
  hla_class = c("Class I" = "#0072B2", "Class II" = "#D55E00"),
  hla_locus = c("A" = "#E69F00", "B" = "#56B4E9", "DR" = "#009E73", "DQ" = "#CC79A7"),
  hla_dosage = c("0" = "#009E73", "1" = "#E69F00", "2" = "#D55E00"),
  binary_outcome = c("Stable" = "#0072B2", "Non-Stable" = "#D55E00"),
  risk_direction = c("Higher=More Risk" = "#D55E00", "Higher=Less Risk" = "#0072B2"),
  boolean = c("TRUE" = "#009E73", "FALSE" = "#CC79A7"),
  model = c("Network-Only" = "#D55E00", "Induction-Adjusted" = "#0072B2",
            "LOIO-CV" = "#009E73", "Combined" = "#2C3E50", "HLA-Only" = "#E69F00"),
  feature = c("Combined" = "#2C3E50", "Features" = "#D55E00", "Network" = "#0072B2",
              "Clinical" = "#009E73", "HLA" = "#E69F00", "Interaction" = "#CC79A7"),
  sankey = c("PBMC" = "#0072B2", "Kidney" = "#CC79A7", "Stable" = "#0072B2",
             "Borderline" = "#E69F00", "Reject" = "#D55E00"),
  etiology = c("Immune-Reactive" = "#D55E00", "Hypertension" = "#0072B2",
               "Diabetes" = "#E69F00", "PKD" = "#009E73", "Other" = "#CC79A7"),
  donor_type = c("No" = "#0072B2", "Yes" = "#D55E00"),
  prior_transplant = c("No" = "#0072B2", "Yes" = "#D55E00"),
  pre_tx_dsa = c("No" = "#0072B2", "Yes" = "#D55E00"),
  pra = c("0" = "#009E73", "1-20" = "#F0E442", "21-80" = "#E69F00", "81-100" = "#D55E00"),
  gradients = list(
    sequential = c(low = "#F7FBFF", mid = "#6BAED6", high = "#08306B"),
    diverging = c(low = "#D55E00", mid = "#F5F5F5", high = "#0072B2"),
    heatmap = c(low = "#FDE0DD", mid = "#FA9FB5", high = "#C51B8A"),
    performance = c(low = "#D55E00", mid = "#E69F00", high = "#009E73")
  )
)

#' Get color palette from config
#'
#' Retrieves color palettes from the config file. Falls back to defaults if
#' config not available or palette not defined.
#'
#' @param palette_name Name of the palette (e.g., "outcome", "tissue", "timepoint")
#' @param cfg Optional config object. If NULL, attempts to load from default path.
#' @return Named character vector of colors
#' @export
get_colors <- function(palette_name, cfg = NULL) {
  # Map palette names to config paths
  config_map <- list(
    outcome = "outcome_colors",
    tissue = "tissue_colors",
    timepoint = "timepoint_colors",
    induction = "induction_colors",
    hla_mismatch = "hla_mismatch_colors",
    drtc = "drtc_colors",
    hla_class = "hla_class_colors",
    hla_locus = "hla_locus_colors",
    hla_dosage = "hla_dosage_colors",
    binary_outcome = "binary_outcome_colors",
    risk_direction = "risk_direction_colors",
    boolean = "boolean_colors",
    model = "model_colors",
    feature = "feature_colors",
    sankey = "sankey_colors",
    etiology = "etiology_colors",
    donor_type = "donor_type_colors",
    prior_transplant = "prior_transplant_colors",
    pre_tx_dsa = "pre_tx_dsa_colors",
    pra = "pra_colors"
  )

  # Try to get from config
  if (!is.null(cfg) && !is.null(cfg$visualization)) {
    config_key <- config_map[[palette_name]]
    if (!is.null(config_key) && !is.null(cfg$visualization[[config_key]])) {
      colors <- unlist(cfg$visualization[[config_key]])
      return(colors)
    }
  }

  # Fall back to defaults
  if (palette_name %in% names(.DEFAULT_COLORS)) {
    return(.DEFAULT_COLORS[[palette_name]])
  }

  warning(sprintf("Unknown color palette: %s", palette_name))
  return(NULL)
}

#' Get gradient colors from config
#'
#' @param gradient_name Name of gradient ("sequential", "diverging", "heatmap", "performance")
#' @param cfg Optional config object
#' @return Named character vector with low, mid, high colors
#' @export
get_gradient <- function(gradient_name, cfg = NULL) {
  if (!is.null(cfg) && !is.null(cfg$visualization$gradients[[gradient_name]])) {
    return(unlist(cfg$visualization$gradients[[gradient_name]]))
  }

  if (gradient_name %in% names(.DEFAULT_COLORS$gradients)) {
    return(.DEFAULT_COLORS$gradients[[gradient_name]])
  }

  warning(sprintf("Unknown gradient: %s", gradient_name))
  return(.DEFAULT_COLORS$gradients$sequential)
}

# Legacy constants for backward compatibility - these now use defaults
# Scripts should migrate to using get_colors() with config
OUTCOME_COLORS <- .DEFAULT_COLORS$outcome
TISSUE_COLORS <- .DEFAULT_COLORS$tissue
HLA_MM_COLORS <- .DEFAULT_COLORS$hla_mismatch
INDUCTION_COLORS <- .DEFAULT_COLORS$induction
TIMEPOINT_COLORS <- .DEFAULT_COLORS$timepoint

#' Initialize color palettes from config
#'
#' Call this function after loading config to update the global color constants.
#' This ensures backward compatibility while allowing config-based colors.
#'
#' @param cfg Config object from load_config()
#' @return NULL (invisible), updates global color constants
#' @export
init_colors_from_config <- function(cfg) {
  if (is.null(cfg) || is.null(cfg$visualization)) {
    log_warning("Config visualization section not found, using default colors")
    return(invisible(NULL))
  }

  # Update global constants from config
  if (!is.null(cfg$visualization$outcome_colors)) {
    OUTCOME_COLORS <<- unlist(cfg$visualization$outcome_colors)
  }
  if (!is.null(cfg$visualization$tissue_colors)) {
    TISSUE_COLORS <<- unlist(cfg$visualization$tissue_colors)
  }
  if (!is.null(cfg$visualization$hla_mismatch_colors)) {
    HLA_MM_COLORS <<- unlist(cfg$visualization$hla_mismatch_colors)
  }
  if (!is.null(cfg$visualization$induction_colors)) {
    INDUCTION_COLORS <<- unlist(cfg$visualization$induction_colors)
  }
  if (!is.null(cfg$visualization$timepoint_colors)) {
    TIMEPOINT_COLORS <<- unlist(cfg$visualization$timepoint_colors)
  }

  log_message("Color palettes initialized from config")
  invisible(NULL)
}

#' Get viridis color scale for continuous variables
#' @param n Number of colors
#' @param option Viridis palette option (A-H, default "D" for viridis)
#' @return Vector of colors
get_viridis_colors <- function(n = 256, option = "D") {
 if (requireNamespace("viridisLite", quietly = TRUE)) {
   viridisLite::viridis(n, option = option)
 } else {
   # Fallback to basic gradient if viridis not available
   colorRampPalette(c("#440154", "#21908C", "#FDE725"))(n)
 }
}

#' Scale for continuous variables using viridis
#' @param ... Additional arguments passed to scale_color_viridis_c
#' @return ggplot2 scale
scale_color_viridis_tcr <- function(...) {
 if (requireNamespace("ggplot2", quietly = TRUE)) {
   ggplot2::scale_color_viridis_c(option = "D", ...)
 }
}

#' Scale for continuous fill using viridis
#' @param ... Additional arguments passed to scale_fill_viridis_c
#' @return ggplot2 scale
scale_fill_viridis_tcr <- function(...) {
 if (requireNamespace("ggplot2", quietly = TRUE)) {
   ggplot2::scale_fill_viridis_c(option = "D", ...)
 }
}

#' Custom ggplot2 theme for TCR analysis
#' @param base_size Base font size
#' @return ggplot2 theme
# ==============================================================================
# CROSS-VALIDATION FOLD CONSTRUCTION
# ==============================================================================

#' Build cross-validation folds
#'
#' Single-patient hold-out (leave-one-out) is UNSAFE for discrimination estimates in
#' this project and must not be the default. In LOOCV the training-set class balance
#' is an exactly decreasing affine function of the held-out label,
#'
#'   pi_(i) = (S - y_i) / (n - 1),   S = sum(y)
#'
#' so for n = 54, S = 21 it takes exactly two values: 0.3774 when the held-out patient
#' is an event and 0.3962 when a non-event. A predictor made of nothing but the
#' training base rate therefore anti-ranks the held-out label perfectly, giving a
#' natural-direction AUC of 0.000 and, after an auto-direction flip, 1.000. When the
#' genuine feature signal is weak relative to that 1/(n-1) shift, the base rate sets
#' the ordering while the real coefficients only set the spread. Measured on this
#' cohort: permuted labels through LOOCV returned AUC 0.705 (sd 0.155), and trimming
#' each training set to a FIXED class balance moved the permuted null to 0.4975.
#'
#' Smaller n means a larger shift, so small-n LOOCV is MORE exposed, not less.
#'
#' Stratified k-fold holds the training class balance roughly constant across folds,
#' which removes the dependence. Verified unbiased here: the permuted null for
#' repeated stratified 5x5-fold sits at 0.48 to 0.50.
#'
#' @param y Integer/numeric 0/1 outcome vector.
#' @param scheme "repeated_stratified_kfold" (default) or "loo" (deprecated).
#' @param k Folds per repeat.
#' @param reps Number of repeats.
#' @param seed Base seed. Fold assignment is deterministic given (seed, rep).
#' @param groups Optional grouping vector (e.g. patient id) to keep together.
#' @return list(scheme=, k=, reps=, assignments=list of integer fold-id vectors)
#' @export
make_cv_folds <- function(y, scheme = c("repeated_stratified_kfold", "loo"),
                          k = 5, reps = 5, seed = 42, groups = NULL) {
  scheme <- match.arg(scheme)
  y <- as.numeric(y)
  n <- length(y)

  if (scheme == "loo") {
    warning("CV scheme 'loo' is deprecated: single-patient hold-out leaks the training base rate. Use 'repeated_stratified_kfold'.",
            call. = FALSE)
    return(list(scheme = "loo", k = n, reps = 1L,
                assignments = list(seq_len(n))))
  }

  # Cap k so every fold can contain at least one event and one non-event.
  n_min_class <- min(sum(y == 1), sum(y == 0))
  k_eff <- max(2L, min(as.integer(k), as.integer(n_min_class)))
  if (k_eff != k) {
    log_message(sprintf("    CV folds capped at k=%d by minority-class size (%d)", k_eff, n_min_class))
  }

  assignments <- lapply(seq_len(reps), function(r) {
    set.seed(seed + 1000L * r)
    fold <- integer(n)
    if (is.null(groups)) {
      for (cl in c(0, 1)) {
        idx <- which(y == cl)
        fold[idx] <- sample(rep(seq_len(k_eff), length.out = length(idx)))
      }
    } else {
      # Keep all rows of a group in the same fold; stratify on the group's modal label.
      g <- as.character(groups)
      ug <- unique(g)
      gy <- vapply(ug, function(gg) as.numeric(stats::median(y[g == gg])), numeric(1))
      gfold <- integer(length(ug))
      for (cl in unique(round(gy))) {
        idx <- which(round(gy) == cl)
        gfold[idx] <- sample(rep(seq_len(k_eff), length.out = length(idx)))
      }
      names(gfold) <- ug
      fold <- gfold[g]
    }
    as.integer(fold)
  })

  list(scheme = scheme, k = k_eff, reps = as.integer(reps), assignments = assignments)
}


#' Resolve the CV scheme from config, defaulting to the safe one
#' @export
resolve_cv_scheme <- function(cfg) {
  raw <- cfg$modeling$cv_scheme %||% "repeated_stratified_kfold"
  # Historic configs say cv_method: "LOOCV". Honour it only if cv_scheme is absent
  # AND the caller explicitly opted in via allow_loocv.
  if (identical(tolower(raw), "loocv") || identical(tolower(raw), "loo")) {
    if (!isTRUE(cfg$modeling$allow_loocv)) {
      log_warning("  config requests LOOCV, which leaks the training base rate. Using repeated stratified k-fold instead. Set modeling.allow_loocv: TRUE to override.")
      return(list(scheme = "repeated_stratified_kfold",
                  k = cfg$modeling$cv_k %||% 5,
                  reps = cfg$modeling$cv_reps %||% 5))
    }
    return(list(scheme = "loo", k = NA_integer_, reps = 1L))
  }
  list(scheme = "repeated_stratified_kfold",
       k = cfg$modeling$cv_k %||% 5,
       reps = cfg$modeling$cv_reps %||% 5)
}


# ==============================================================================
# PREDICTION ORIENTATION DIAGNOSTICS
# ==============================================================================

#' Score predictions in both orientations and flag anti-predictive models
#'
#' The house scorer. Every discrimination metric in this project must be computed
#' with the ROC direction PINNED so that a higher predicted probability means the
#' event class. pROC's default `direction = "auto"` instead picks whichever
#' orientation yields AUC >= 0.5, which silently converts an anti-predictive model
#' into an apparently excellent one. That is how a natural-direction AUC of 0.192
#' came to be reported as 0.808 for the primary cohort.
#'
#' Note `direction = "auto"` is NOT the same as `max(auc, 1 - auc)`: auto compares
#' group medians and can itself return a value below 0.5. Both are reported here.
#'
#' @param y_true Outcome. Numeric 0/1, or a factor whose SECOND level is the event.
#' @param predictions Predicted probabilities or scores.
#' @return list with auc_natural (direction pinned to "<"), auc_reversed, auc_auto,
#'   auto_direction, ci_low, ci_high, cor_pred_outcome, mean_pred_event,
#'   mean_pred_nonevent, and anti_predictive.
#' @export
diagnose_prediction_orientation <- function(y_true, predictions) {
  empty <- list(n = 0L, n_events = 0L, auc_natural = NA_real_, auc_reversed = NA_real_,
                auc_auto = NA_real_, auto_direction = NA_character_,
                ci_low = NA_real_, ci_high = NA_real_, cor_pred_outcome = NA_real_,
                mean_pred_event = NA_real_, mean_pred_nonevent = NA_real_,
                anti_predictive = NA)

  if (is.factor(y_true)) y_true <- as.integer(y_true) - 1L
  y_true <- as.numeric(y_true)
  predictions <- as.numeric(predictions)

  ok <- !is.na(y_true) & !is.na(predictions)
  y <- y_true[ok]; p <- predictions[ok]
  if (length(y) < 3 || length(unique(y)) < 2) return(empty)

  # A constant predictor is not a measured chance performance, it is no model at all.
  if (stats::sd(p) == 0) {
    out <- empty
    out$n <- length(y); out$n_events <- sum(y == 1)
    out$mean_pred_event <- mean(p[y == 1]); out$mean_pred_nonevent <- mean(p[y == 0])
    attr(out, "note") <- "constant predictions: AUC not estimable"
    return(out)
  }

  r_nat  <- pROC::roc(y, p, quiet = TRUE, direction = "<")
  # Intentionally left on direction = "auto". This is the whole point of the
  # diagnostic: compare what auto would have reported against the pinned value.
  # Do not "fix" this call.
  r_auto <- pROC::roc(y, p, quiet = TRUE)
  a_nat  <- as.numeric(pROC::auc(r_nat))
  ci     <- tryCatch(as.numeric(pROC::ci.auc(r_nat)), error = function(e) c(NA, NA, NA))

  list(
    n                  = length(y),
    n_events           = sum(y == 1),
    auc_natural        = a_nat,
    auc_reversed       = 1 - a_nat,
    auc_auto           = as.numeric(pROC::auc(r_auto)),
    auto_direction     = r_auto$direction,
    ci_low             = ci[1],
    ci_high            = ci[3],
    cor_pred_outcome   = suppressWarnings(stats::cor(p, y)),
    mean_pred_event    = mean(p[y == 1]),
    mean_pred_nonevent = mean(p[y == 0]),
    anti_predictive    = a_nat < 0.5
  )
}


theme_tcr <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95"),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5)
    )
}

#' Save a plot with safe defaults
#' @param path Output file path
#' @param p ggplot object
#' @param width Plot width in inches
#' @param height Plot height in inches
save_plot <- function(path, p, width = 10, height = 6) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path, p, width = width, height = height, limitsize = FALSE)
}

#' Check if data frame has required columns
#' @param df Data frame
#' @param cols Vector of column names
#' @return Logical
has_required_cols <- function(df, cols) {
  all(cols %in% colnames(df))
}

#' Create violin plot with jittered points
#' @param df Data frame
#' @param x_var X-axis variable
#' @param y_var Y-axis variable
#' @param fill_var Fill variable (optional)
#' @param title_txt Plot title
#' @param x_lab X-axis label
#' @param y_lab Y-axis label
#' @return ggplot object
plot_violin_with_points <- function(df, x_var, y_var, fill_var = NULL,
                                    title_txt = "", x_lab = "", y_lab = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]]))

  if (!is.null(fill_var)) {
    p <- p + ggplot2::aes(fill = .data[[fill_var]])
  }

  p <- p +
    ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
    ggplot2::stat_summary(fun = median, geom = "crossbar",
                          width = 0.3, color = "black", linewidth = 0.5) +
    ggplot2::labs(title = title_txt, x = x_lab, y = y_lab) +
    theme_tcr()

  p
}

#' Create trajectory plot for temporal data
#' @param df Data frame with timepoint and metric columns
#' @param y_var Metric variable name
#' @param group_var Grouping variable
#' @param color_var Color variable
#' @param title_txt Plot title
#' @param y_lab Y-axis label
#' @return ggplot object
plot_trajectories <- function(df, y_var, group_var = "sample_id",
                              color_var = "status_3mo", title_txt = "", y_lab = "") {
  p <- ggplot2::ggplot(df, ggplot2::aes(
    x = timepoint, y = .data[[y_var]],
    group = .data[[group_var]], color = .data[[color_var]]
  )) +
    ggplot2::geom_line(alpha = 0.4) +
    ggplot2::geom_point(alpha = 0.6, size = 1.5) +
    ggplot2::stat_summary(
      ggplot2::aes(group = .data[[color_var]]),
      fun = mean, geom = "line",
      linewidth = 1.5, alpha = 0.9
    ) +
    ggplot2::labs(title = title_txt, x = "Timepoint (months)", y = y_lab) +
    ggplot2::scale_color_manual(values = OUTCOME_COLORS) +
    theme_tcr()

  p
}

#' Create ROC curve plot
#' @param roc_obj pROC roc object
#' @param title_txt Plot title
#' @param ci Show confidence interval
#' @return ggplot object
plot_roc_curve <- function(roc_obj, title_txt = "ROC Curve", ci = TRUE) {
  auc_val <- round(pROC::auc(roc_obj), 3)

  df <- data.frame(
    specificity = roc_obj$specificities,
    sensitivity = roc_obj$sensitivities
  )
  df <- df[order(1 - df$specificity, df$sensitivity), ]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = 1 - specificity, y = sensitivity)) +
    ggplot2::geom_step(direction = "vh", color = "#440154", linewidth = 1.2) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                         linetype = "dashed", color = "grey50") +
    ggplot2::annotate("text", x = 0.7, y = 0.3,
                      label = paste0("AUC = ", auc_val),
                      size = 5, fontface = "bold") +
    ggplot2::labs(
      title = title_txt,
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    ggplot2::coord_equal() +
    theme_tcr()

  if (ci && requireNamespace("pROC", quietly = TRUE)) {
    tryCatch({
      ci_obj <- pROC::ci.se(roc_obj, specificities = seq(0, 1, by = 0.05))
      ci_df <- data.frame(
        specificity = as.numeric(rownames(ci_obj)),
        lower = ci_obj[, 1],
        upper = ci_obj[, 3]
      )
      p <- p + ggplot2::geom_ribbon(
        data = ci_df,
        ggplot2::aes(x = 1 - specificity, y = NULL, ymin = lower, ymax = upper),
        alpha = 0.2, fill = "#440154"
      )
    }, error = function(e) NULL)
  }

  p
}

#' Create feature importance bar plot
#' @param importance_df Data frame with feature and importance columns
#' @param top_n Number of top features to show
#' @param title_txt Plot title
#' @return ggplot object
plot_feature_importance <- function(importance_df, top_n = 15,
                                    title_txt = "Feature Importance") {
  if ("MeanDecreaseGini" %in% colnames(importance_df)) {
    importance_df$importance <- importance_df$MeanDecreaseGini
  } else if (!"importance" %in% colnames(importance_df)) {
    importance_df$importance <- importance_df[[2]]
  }

  if (!"feature" %in% colnames(importance_df)) {
    importance_df$feature <- rownames(importance_df)
  }

  top_features <- importance_df %>%
    dplyr::arrange(dplyr::desc(importance)) %>%
    dplyr::slice_head(n = top_n)

  p <- ggplot2::ggplot(
    top_features,
    ggplot2::aes(x = stats::reorder(feature, importance), y = importance)
  ) +
    ggplot2::geom_col(fill = "#21908C", alpha = 0.8) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = title_txt, x = "Feature", y = "Importance") +
    theme_tcr()

  p
}

# ==============================================================================
# VDJDB VIRAL SPECIFICITY ANNOTATION
# ==============================================================================

#' Standardize VDJdb V-gene names to match pipeline format
#'
#' Pipeline uses family-level V-genes: TRBV19, TRBV10, TRBV20, etc.
#' VDJdb uses IMGT format: TRBV19*01, TRBV10-1*01, TRBV20S1, TRBV20/OR9-2*03
#' This function strips allele, sub-family, and alternate designations to
#' produce family-level V-gene identifiers.
#'
#' @param v Character vector of V-gene names from VDJdb
#' @return Character vector of standardized V-gene names (e.g., "TRBV19")
#' @export
standardize_vdjdb_vgene <- function(v) {
  v %>%
    stringr::str_trim() %>%
    # Remove allele designation (*01, *02, etc.)
    stringr::str_remove("\\*\\d+$") %>%
    # Remove OR haplotype suffixes (e.g., TRBV20/OR9-2)
    stringr::str_remove("/OR.*$") %>%
    # Remove S-suffix aliases (e.g., TRBV14S1 -> TRBV14)
    stringr::str_remove("S\\d+$") %>%
    # Remove sub-family dash designation (-1, -2, -3, etc.)
    stringr::str_remove("-\\d+$") %>%
    # Extract canonical TRBV + digits pattern
    stringr::str_extract("TRBV\\d+")
}


#' Load and filter VDJdb reference database for viral TCR annotation
#'
#' Reads the VDJdb flat file, filters for human TRB entries matching specified
#' viral antigens (EBV, CMV), and standardizes V-gene names to pipeline format.
#'
#' @param vdjdb_path Path to vdjdb.txt file
#' @param min_score Minimum VDJdb confidence score (0-3). Default 1 filters out
#'   purely computational predictions.
#' @param antigens Character vector of antigen species to include.
#'   Default: c("EBV", "CMV", "HCMV")
#' @param species Species filter. Default: "HomoSapiens"
#' @param gene TCR chain filter. Default: "TRB"
#' @return Tibble with columns: cdr3_beta, v_std, antigen_type, vdjdb_score,
#'   antigen_epitope. Returns NULL if file not found.
#' @export
load_vdjdb_reference <- function(vdjdb_path,
                                  min_score = 1,
                                  antigens = c("EBV", "CMV", "HCMV"),
                                  species = "HomoSapiens",
                                  gene = "TRB") {

  if (is.null(vdjdb_path) || !file.exists(vdjdb_path)) {
    log_warning(sprintf("VDJdb file not found at '%s' - viral annotations will be skipped",
                        vdjdb_path %||% "NULL"))
    return(NULL)
  }

  log_message(sprintf("Loading VDJdb reference from: %s", vdjdb_path))

  vdjdb_raw <- tryCatch(
    readr::read_tsv(vdjdb_path, show_col_types = FALSE, progress = FALSE),
    error = function(e) {
      log_warning(sprintf("Failed to read VDJdb file: %s", e$message))
      return(NULL)
    }
  )

  if (is.null(vdjdb_raw) || nrow(vdjdb_raw) == 0) {
    log_warning("VDJdb file is empty or unreadable")
    return(NULL)
  }

  # Filter for human TRB + target antigens + minimum confidence
  vdjdb <- vdjdb_raw %>%
    dplyr::filter(
      .data$gene == !!gene,
      .data$species == !!species,
      .data$antigen.species %in% !!antigens,
      .data$vdjdb.score >= !!min_score,
      !is.na(.data$cdr3),
      nchar(.data$cdr3) >= 5
    ) %>%
    dplyr::mutate(
      cdr3_beta = .data$cdr3,
      v_std = standardize_vdjdb_vgene(.data$v.segm),
      # Normalize antigen species names
      antigen_type = dplyr::case_when(
        stringr::str_detect(.data$antigen.species, "EBV") ~ "EBV",
        stringr::str_detect(.data$antigen.species, "CMV|HCMV") ~ "CMV",
        TRUE ~ .data$antigen.species
      ),
      antigen_epitope = .data$antigen.epitope
    ) %>%
    dplyr::filter(!is.na(v_std)) %>%
    dplyr::select(cdr3_beta, v_std, antigen_type,
                  vdjdb_score = .data$vdjdb.score, antigen_epitope) %>%
    dplyr::distinct(cdr3_beta, v_std, antigen_type, .keep_all = TRUE)

  n_ebv <- sum(vdjdb$antigen_type == "EBV")
  n_cmv <- sum(vdjdb$antigen_type == "CMV")
  log_message(sprintf("  VDJdb loaded: %d unique EBV TCRs, %d unique CMV TCRs (score >= %d)",
                      n_ebv, n_cmv, min_score))

  vdjdb
}


# ==============================================================================
# NULL MODEL NORMALIZATION (REMOVED)
# ==============================================================================
# Z-score based normalization (Erdos-Renyi null models) has been removed.
# Size normalization is handled by GAM/linear residualization in
# add_size_normalized_metrics() above.
# ==============================================================================


# Legacy stub for backwards compatibility - callers should be updated
calculate_null_model_zscores <- function(g, n_sim = 20) {

  warning("calculate_null_model_zscores() is deprecated. Z-score normalization has been removed. ",
          "Use GAM/linear residualization via add_size_normalized_metrics() instead.")
  c(z_density = NA_real_, z_transitivity = NA_real_, z_path_length = NA_real_)
}


#' @rdname calculate_null_model_zscores
#' @export
calculate_comprehensive_null_zscores <- function(g, n_sim = 100, null_model = "erdos_renyi",
                                                  metrics = c("modularity"), seed = NULL) {
  warning("calculate_comprehensive_null_zscores() is deprecated.")
  list(z_scores = setNames(rep(NA_real_, length(metrics)), paste0("z_", metrics)),
       observed = setNames(rep(NA_real_, length(metrics)), metrics),
       status = "deprecated")
}


#' @rdname calculate_null_model_zscores
calculate_null_model_metrics <- function(g, metrics) {
  setNames(as.list(rep(NA_real_, length(metrics))), metrics)
}


#' @rdname calculate_null_model_zscores
#' @export
add_null_model_zscores <- function(unified_df, cfg, network_dir = NULL,
                                    n_sim = 100, null_model = "erdos_renyi") {
  warning("add_null_model_zscores() is deprecated. Z-score normalization has been removed.")
  unified_df
}


# ==============================================================================
# 11. RESIDUALIZATION DIAGNOSTICS
# ==============================================================================

#' Generate diagnostic plots for size normalization
#'
#' Creates visualizations to demonstrate that residualization is working:
#' 1. Before/after correlation with size
#' 2. Linearity assessment (residual plots)
#' 3. Q-Q plots for normality
#' 4. Distribution comparison
#'
#' @param df Data frame with metrics and residualized versions
#' @param metrics Metrics to diagnose
#' @param output_dir Output directory for plots
#' @param cfg Configuration list (optional)
#' @return List of diagnostic results and figure paths
#' @export
generate_residualization_diagnostics <- function(
    df,
    metrics = c("modularity", "density", "mean_degree", "n_communities",
                "giant_comp_frac", "degree_entropy"),
    output_dir = NULL,
    cfg = NULL
) {

  log_message("Generating residualization diagnostics...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$summary_dir, "SizeNormalization")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  results <- list(
    diagnostics = list(),
    figures = list(),
    summary = NULL
  )

  # Filter to available metrics
  available_metrics <- intersect(metrics, colnames(df))

  if (!"log_n_nodes" %in% colnames(df)) {
    if ("n_nodes" %in% colnames(df)) {
      df$log_n_nodes <- log10(df$n_nodes + 1)
    } else {
      log_warning("No size column available for diagnostics")
      return(results)
    }
  }

  # Compute diagnostics for each metric
  diagnostic_summary <- purrr::map_dfr(available_metrics, function(metric) {
    resid_col <- paste0(metric, "_resid")

    if (!resid_col %in% colnames(df)) {
      return(NULL)
    }

    # Correlations before/after (Spearman rank)
    cor_before <- cor(df[[metric]], df$log_n_nodes, use = "complete.obs", method = "spearman")
    cor_after <- cor(df[[resid_col]], df$log_n_nodes, use = "complete.obs", method = "spearman")

    # Fit linear model and get diagnostics
    model <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)
    model_summary <- summary(model)

    # Breusch-Pagan test for heteroscedasticity (if lmtest available)
    bp_p <- tryCatch({
      if (requireNamespace("lmtest", quietly = TRUE)) {
        lmtest::bptest(model)$p.value
      } else NA_real_
    }, error = function(e) NA_real_)

    # Shapiro-Wilk test on residuals (sample if too large)
    resids <- residuals(model)
    sw_p <- tryCatch({
      if (length(resids) > 5000) {
        resids <- sample(resids[!is.na(resids)], 5000)
      }
      shapiro.test(resids)$p.value
    }, error = function(e) NA_real_)

    tibble::tibble(
      metric = metric,
      r_before = cor_before,
      r_after = cor_after,
      r2_size = model_summary$r.squared,
      pct_variance_explained = model_summary$r.squared * 100,
      slope = coef(model)[2],
      slope_p = model_summary$coefficients[2, 4],
      bp_test_p = bp_p,
      sw_test_p = sw_p,
      linearity_ok = bp_p > 0.05 | is.na(bp_p),
      normality_ok = sw_p > 0.01 | is.na(sw_p),
      residualization_effective = abs(cor_after) < 0.1
    )
  })

  results$summary <- diagnostic_summary

  # Save diagnostic summary
  write.csv(diagnostic_summary,
            file.path(output_dir, "residualization_diagnostics.csv"),
            row.names = FALSE)

  # ===========================================================================
  # DIAGNOSTIC FIGURE 1: Before/After Correlation Panel
  # ===========================================================================

  tryCatch({
    # Prepare data for plotting
    plot_data <- purrr::map_dfr(available_metrics[1:min(6, length(available_metrics))], function(metric) {
      resid_col <- paste0(metric, "_resid")
      if (!resid_col %in% colnames(df)) return(NULL)

      df %>%
        dplyr::select(log_n_nodes, raw = !!rlang::sym(metric), resid = !!rlang::sym(resid_col)) %>%
        dplyr::mutate(metric = metric) %>%
        tidyr::pivot_longer(cols = c(raw, resid), names_to = "type", values_to = "value") %>%
        dplyr::mutate(type = factor(type, levels = c("raw", "resid"),
                                    labels = c("Original", "Residualized")))
    })

    if (nrow(plot_data) > 0) {
      # Clean metric labels for facet rows
      plot_data <- plot_data %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        )

      # Colorblind-safe: Vermillion for Original, Blue for Residualized
      type_colors <- c("Original" = "#D55E00", "Residualized" = "#0072B2")

      p_before_after <- ggplot2::ggplot(plot_data,
                                         ggplot2::aes(x = log_n_nodes, y = value, color = type)) +
        ggplot2::geom_point(alpha = 0.2, size = 0.6, show.legend = FALSE) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, linewidth = 0.7) +
        ggplot2::facet_grid(metric_label ~ type, scales = "free_y") +
        ggplot2::scale_color_manual(values = type_colors) +
        ggplot2::labs(
          x = expression(log[10](Number~of~Nodes)),
          y = "Metric Value"
        ) +
        theme_tcr() +
        ggplot2::theme(
          strip.text = ggplot2::element_text(size = 9),
          strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          legend.position = "none"
        )

      path <- file.path(output_dir, "residualization_before_after.pdf")
      save_plot(path, p_before_after, width = 8, height = 10)
      results$figures$before_after <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate before/after plot: %s", e$message))
  })

  # ===========================================================================
  # DIAGNOSTIC FIGURE 2: Residual vs Fitted (Linearity Check)
  # ===========================================================================

  tryCatch({
    resid_fitted_data <- purrr::map_dfr(available_metrics[1:min(6, length(available_metrics))], function(metric) {
      model <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)

      tibble::tibble(
        metric = metric,
        fitted = fitted(model),
        residuals = residuals(model)
      )
    })

    if (nrow(resid_fitted_data) > 0) {
      # Clean metric labels
      resid_fitted_data <- resid_fitted_data %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        )

      p_resid_fitted <- ggplot2::ggplot(resid_fitted_data,
                                         ggplot2::aes(x = fitted, y = residuals)) +
        ggplot2::geom_point(alpha = 0.2, size = 0.6, color = "grey50") +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
        ggplot2::geom_smooth(method = "loess", se = TRUE, color = "#0072B2", linewidth = 0.7) +
        ggplot2::facet_wrap(~ metric_label, scales = "free", ncol = 3) +
        ggplot2::labs(
          x = "Fitted Values",
          y = "Residuals"
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          strip.text = ggplot2::element_text(size = 9)
        )

      path <- file.path(output_dir, "residualization_linearity_check.pdf")
      save_plot(path, p_resid_fitted, width = 10, height = 7)
      results$figures$linearity <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate linearity plot: %s", e$message))
  })

  # ===========================================================================
  # DIAGNOSTIC FIGURE 3: Correlation Heatmap Summary
  # ===========================================================================

  tryCatch({
    if (!is.null(diagnostic_summary) && nrow(diagnostic_summary) > 0) {
      heatmap_data <- diagnostic_summary %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label)
        ) %>%
        dplyr::select(metric_label, r_before, r_after) %>%
        tidyr::pivot_longer(cols = c(r_before, r_after),
                            names_to = "stage", values_to = "correlation") %>%
        dplyr::mutate(stage = factor(stage, levels = c("r_before", "r_after"),
                                     labels = c("Before", "After")))

      # Diverging gradient from config: Vermillion (negative) through white to Blue (positive)
      div_grad <- if (!is.null(cfg)) get_gradient("diverging", cfg) else
        c(low = "#D55E00", mid = "#F5F5F5", high = "#0072B2")

      # Text color for contrast
      heatmap_data <- heatmap_data %>%
        dplyr::mutate(text_color = ifelse(abs(correlation) > 0.5, "white", "grey20"))

      p_heatmap <- ggplot2::ggplot(heatmap_data,
                                    ggplot2::aes(x = stage, y = metric_label, fill = correlation)) +
        ggplot2::geom_tile(color = "white", linewidth = 1.5) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", correlation),
                                        color = text_color),
                          size = 4, fontface = "bold", show.legend = FALSE) +
        ggplot2::scale_color_identity() +
        ggplot2::scale_fill_gradient2(low = div_grad["low"], mid = div_grad["mid"],
                                       high = div_grad["high"],
                                       midpoint = 0, limits = c(-1, 1),
                                       name = "Correlation\nwith Size") +
        ggplot2::labs(
          x = "",
          y = ""
        ) +
        theme_tcr() +
        ggplot2::theme(
          axis.text.y = ggplot2::element_text(size = 10),
          panel.grid = ggplot2::element_blank(),
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          legend.position = "right"
        )

      path <- file.path(output_dir, "residualization_correlation_heatmap.pdf")
      save_plot(path, p_heatmap, width = 5, height = 6)
      results$figures$heatmap <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate heatmap: %s", e$message))
  })

  # ===========================================================================
  # DIAGNOSTIC FIGURE 4: Variance Explained Summary
  # ===========================================================================

  tryCatch({
    if (!is.null(diagnostic_summary) && nrow(diagnostic_summary) > 0) {
      # Clean metric labels
      diag_plot <- diagnostic_summary %>%
        dplyr::mutate(
          metric_label = gsub("_", " ", metric),
          metric_label = tools::toTitleCase(metric_label),
          # Colorblind-safe: Vermillion for high size-dependence, Blue for low
          high_dependence = pct_variance_explained > 25
        )

      p_variance <- ggplot2::ggplot(diag_plot,
                                     ggplot2::aes(x = reorder(metric_label, pct_variance_explained),
                                                 y = pct_variance_explained,
                                                 fill = high_dependence)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::geom_hline(yintercept = c(10, 25, 50), linetype = "dashed",
                           color = "grey50", linewidth = 0.4) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#D55E00", "FALSE" = "#0072B2"),
                                    labels = c("TRUE" = "> 25%", "FALSE" = "\u2264 25%"),
                                    name = "Size Dependence") +
        ggplot2::labs(
          x = "",
          y = "% Variance Explained by log(N)"
        ) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          legend.position = "bottom"
        )

      path <- file.path(output_dir, "residualization_variance_explained.pdf")
      save_plot(path, p_variance, width = 7, height = 5)
      results$figures$variance <- path
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate variance plot: %s", e$message))
  })

  log_message("  Diagnostic generation complete")

  results
}


#' @rdname calculate_null_model_zscores
#' @export
add_null_model_zscores_cached <- function(unified_df, cfg, network_dir = NULL,
                                           cache_dir = NULL, n_sim = 30,
                                           null_model = "erdos_renyi",
                                           parallel = FALSE, n_workers = NULL,
                                           large_network_threshold = 5000,
                                           subsample_target_nodes = 5000,
                                           seed = 42) {
  warning("add_null_model_zscores_cached() is deprecated. Z-score normalization has been removed.")
  unified_df
}

#' @rdname calculate_null_model_zscores
#' @export
clear_null_model_cache <- function(cfg = NULL, cache_dir = NULL) {
  invisible(NULL)
}

#' @rdname calculate_null_model_zscores
#' @export
get_null_model_cache_status <- function(cfg = NULL, cache_dir = NULL) {
  tibble::tibble(n_cached = 0, total_size_mb = 0, status_completed = 0)
}


# ==============================================================================
# 13. COMPREHENSIVE RESIDUAL METRICS VISUALIZATION
# ==============================================================================

#' Generate comprehensive residual effectiveness visualization
#'
#' Creates a multi-panel figure showing all metrics being residualized
#' with before/after comparisons and effectiveness assessment
#'
#' @param df Data frame with raw and residualized metrics
#' @param output_dir Output directory for figures
#' @param metrics Vector of metric names (will look for both raw and _resid versions)
#' @param cfg Configuration list (optional)
#' @return List with figure paths and summary statistics
#' @export
visualize_all_residual_metrics <- function(
    df,
    output_dir = NULL,
    metrics = NULL,
    cfg = NULL
) {

  log_message("Generating comprehensive residual metrics visualization...")

  if (is.null(output_dir)) {
    output_dir <- file.path(cfg$paths$summary_dir, "SizeNormalization")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Auto-detect metrics with residualized versions
  if (is.null(metrics)) {
    resid_cols <- grep("_resid$", colnames(df), value = TRUE)
    metrics <- gsub("_resid$", "", resid_cols)
  }

  # Filter to metrics that exist in both raw and residualized form
  available_metrics <- metrics[metrics %in% colnames(df) &
                                 paste0(metrics, "_resid") %in% colnames(df)]

  if (length(available_metrics) == 0) {
    log_warning("No residualized metrics found for visualization")
    return(list(figures = list(), summary = NULL))
  }

  log_message(sprintf("  Found %d metrics with residualized versions", length(available_metrics)))

  # Ensure log_n_nodes exists
  if (!"log_n_nodes" %in% colnames(df)) {
    if ("n_nodes" %in% colnames(df)) {
      df$log_n_nodes <- log10(df$n_nodes + 1)
    } else {
      log_warning("No size column available")
      return(list(figures = list(), summary = NULL))
    }
  }

  results <- list(figures = list(), summary = NULL)

  # ===========================================================================
  # SUMMARY STATISTICS
  # ===========================================================================

  summary_stats <- purrr::map_dfr(available_metrics, function(metric) {
    resid_col <- paste0(metric, "_resid")

    cor_before <- cor(df[[metric]], df$log_n_nodes, use = "complete.obs", method = "spearman")
    cor_after <- cor(df[[resid_col]], df$log_n_nodes, use = "complete.obs", method = "spearman")

    # Get the method used (stored as attribute)
    # Try attribute first, fall back to re-derivation from F-test
    method_used <- attr(df, paste0(metric, "_method"))
    if (is.null(method_used) || method_used == "unknown") {
      method_used <- determine_size_correction_method(df[[metric]], df$log_n_nodes)
    }

    # Linear model for baseline R2
    model_linear <- lm(as.formula(paste(metric, "~ log_n_nodes")), data = df, na.action = na.exclude)
    r2_linear <- summary(model_linear)$r.squared

    # Also fit quadratic to assess non-linearity
    model_quad <- tryCatch({
      lm(as.formula(paste(metric, "~ log_n_nodes + I(log_n_nodes^2)")), data = df, na.action = na.exclude)
    }, error = function(e) NULL)
    r2_quad <- if (!is.null(model_quad)) summary(model_quad)$r.squared else NA_real_

    # Non-linearity indicator: how much better is quadratic vs linear?
    nonlinearity <- if (!is.na(r2_quad)) (r2_quad - r2_linear) / r2_linear * 100 else NA_real_

    tibble::tibble(
      metric = metric,
      method = method_used,
      r_raw = cor_before,
      r_residualized = cor_after,
      r2_linear = r2_linear,
      r2_quadratic = r2_quad,
      pct_nonlinearity = nonlinearity,  # % improvement from quadratic term
      pct_variance_size = r2_linear * 100,
      correction_effective = abs(cor_after) < 0.1,
      cor_reduction_pct = if (abs(cor_before) > 0.001)
        (1 - abs(cor_after) / abs(cor_before)) * 100 else NA_real_
    )
  })

  results$summary <- summary_stats

  write.csv(summary_stats,
            file.path(output_dir, "all_residual_metrics_summary.csv"),
            row.names = FALSE)

  # ===========================================================================
  # FIGURE 1: Correlation Reduction Bar Chart
  # ===========================================================================

  tryCatch({
    plot_data <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      ) %>%
      dplyr::select(metric_label, r_raw, r_residualized) %>%
      tidyr::pivot_longer(cols = c(r_raw, r_residualized),
                          names_to = "type", values_to = "correlation") %>%
      dplyr::mutate(
        type = factor(type, levels = c("r_raw", "r_residualized"),
                      labels = c("Original", "Residualized"))
      )

    # Colorblind-safe: Vermillion for Original, Blue for Residualized
    type_colors <- c("Original" = "#D55E00", "Residualized" = "#0072B2")

    # Order by absolute original correlation
    metric_order <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      ) %>%
      dplyr::arrange(abs(r_raw)) %>%
      dplyr::pull(metric_label)
    plot_data$metric_label <- factor(plot_data$metric_label, levels = metric_order)

    p_correlation_bars <- ggplot2::ggplot(plot_data,
                                           ggplot2::aes(x = metric_label, y = correlation, fill = type)) +
      ggplot2::geom_bar(stat = "identity", position = "dodge", width = 0.7) +
      ggplot2::geom_hline(yintercept = c(-0.1, 0.1), linetype = "dashed", color = "grey50",
                          linewidth = 0.4) +
      ggplot2::scale_fill_manual(values = type_colors, name = "") +
      ggplot2::coord_flip() +
      ggplot2::labs(
        x = "",
        y = expression(Correlation~with~log[10](n[nodes]))
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "residual_correlation_comparison.pdf")
    save_plot(path, p_correlation_bars, width = 8, height = max(5, 0.35 * length(available_metrics)))
    results$figures$correlation_bars <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate correlation bar chart: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 2: Scatter Plot Grid (Before/After for All Metrics)
  # ===========================================================================

  tryCatch({
    # Prepare long-format data for all metrics
    scatter_data <- purrr::map_dfr(available_metrics, function(metric) {
      resid_col <- paste0(metric, "_resid")

      df %>%
        dplyr::select(log_n_nodes, raw = !!rlang::sym(metric), residualized = !!rlang::sym(resid_col)) %>%
        dplyr::mutate(metric = metric) %>%
        tidyr::pivot_longer(cols = c(raw, residualized),
                            names_to = "type", values_to = "value") %>%
        dplyr::mutate(type = factor(type, levels = c("raw", "residualized"),
                                    labels = c("Original", "Residualized")))
    })

    # Clean metric labels for facet strips
    scatter_data <- scatter_data %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      )

    # Calculate optimal number of rows/columns
    n_metrics <- length(available_metrics)
    n_cols <- min(4, n_metrics)
    n_rows <- ceiling(n_metrics / n_cols)

    # Colorblind-friendly palette from Wong (2011):
    # Vermillion for original (size-confounded), Blue for residualized (corrected)
    type_colors <- c("Original" = "#D55E00", "Residualized" = "#0072B2")

    # Use GAM smoother to show actual non-linear fit for Original,
    # and linear for Residualized (which should be flat)
    p_scatter_grid <- ggplot2::ggplot(scatter_data,
                                       ggplot2::aes(x = log_n_nodes, y = value, color = type)) +
      ggplot2::geom_point(alpha = 0.15, size = 0.5) +
      ggplot2::geom_smooth(data = dplyr::filter(scatter_data, type == "Original"),
                           method = "gam", formula = y ~ s(x, bs = "cs"),
                           se = FALSE, linewidth = 0.9) +
      ggplot2::geom_smooth(data = dplyr::filter(scatter_data, type == "Residualized"),
                           method = "lm", se = FALSE, linewidth = 0.9) +
      ggplot2::facet_wrap(~ metric_label, scales = "free_y", ncol = n_cols) +
      ggplot2::scale_color_manual(values = type_colors, name = "") +
      ggplot2::labs(
        x = expression(log[10](Number~of~Nodes)),
        y = "Metric Value"
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = 8)
      )

    path <- file.path(output_dir, "residual_scatter_grid.pdf")
    save_plot(path, p_scatter_grid, width = 12, height = max(8, n_rows * 2.5))
    results$figures$scatter_grid <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate scatter grid: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 3: Effectiveness Summary Heatmap
  # ===========================================================================

  tryCatch({
    heatmap_data <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label)
      ) %>%
      dplyr::select(metric_label, pct_variance_size, cor_reduction_pct, correction_effective) %>%
      dplyr::mutate(
        effectiveness_score = dplyr::case_when(
          correction_effective & pct_variance_size > 25 ~ "Effective (needed)",
          correction_effective & pct_variance_size <= 25 ~ "Effective (minor effect)",
          !correction_effective & pct_variance_size > 25 ~ "Needs attention",
          TRUE ~ "Low impact"
        ),
        metric_label = factor(metric_label,
                              levels = metric_label[order(pct_variance_size, decreasing = TRUE)])
      )

    # Colorblind-safe Wong (2011) palette for categories
    p_effectiveness <- ggplot2::ggplot(heatmap_data,
                                        ggplot2::aes(x = 1, y = metric_label, fill = effectiveness_score)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.8) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct_variance_size)),
                          size = 3.2, fontface = "bold") +
      ggplot2::scale_fill_manual(
        values = c(
          "Effective (needed)" = "#009E73",       # Bluish green
          "Effective (minor effect)" = "#56B4E9",  # Sky blue
          "Needs attention" = "#D55E00",            # Vermillion
          "Low impact" = "#D5D8DC"                  # Grey
        ),
        name = "Correction Status"
      ) +
      ggplot2::labs(
        x = "",
        y = ""
      ) +
      theme_tcr() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "residual_effectiveness_heatmap.pdf")
    save_plot(path, p_effectiveness, width = 5, height = max(5, 0.3 * length(available_metrics)))
    results$figures$effectiveness <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate effectiveness heatmap: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 4: Variance Explained by Size (Detailed)
  # ===========================================================================

  tryCatch({
    variance_data <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label),
        metric_label = factor(metric_label, levels = metric_label[order(pct_variance_size)]),
        fill_color = dplyr::case_when(
          pct_variance_size > 50 ~ "Critical (>50%)",
          pct_variance_size > 25 ~ "High (25-50%)",
          pct_variance_size > 10 ~ "Moderate (10-25%)",
          TRUE ~ "Low (<10%)"
        ),
        fill_color = factor(fill_color,
                             levels = c("Low (<10%)", "Moderate (10-25%)",
                                        "High (25-50%)", "Critical (>50%)"))
      )

    # Colorblind-safe Wong (2011) 4-level performance gradient
    p_variance <- ggplot2::ggplot(variance_data,
                                   ggplot2::aes(x = metric_label, y = pct_variance_size,
                                               fill = fill_color)) +
      ggplot2::geom_bar(stat = "identity", width = 0.7) +
      ggplot2::geom_hline(yintercept = c(10, 25, 50), linetype = "dashed",
                          color = "grey50", linewidth = 0.4) +
      ggplot2::scale_fill_manual(
        values = c(
          "Low (<10%)" = "#0072B2",       # Blue
          "Moderate (10-25%)" = "#E69F00", # Orange
          "High (25-50%)" = "#D55E00",     # Vermillion
          "Critical (>50%)" = "#CC79A7"    # Reddish purple
        ),
        name = "Size Dependence"
      ) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        x = "",
        y = expression("% Variance Explained by"~log(n[nodes]))
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "variance_explained_by_size.pdf")
    save_plot(path, p_variance, width = 8, height = max(5, 0.35 * length(available_metrics)))
    results$figures$variance <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate variance plot: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 5: Schematic — Linear vs GAM Residualization (Panel C)
  # ===========================================================================

  tryCatch({
    has_mgcv <- requireNamespace("mgcv", quietly = TRUE)
    has_cowplot <- requireNamespace("cowplot", quietly = TRUE)

    if (has_mgcv && has_cowplot) {
      set.seed(42)
      n_toy <- 150
      x_toy <- runif(n_toy, 1.5, 4.5)

      # --- Linear case: metric increases linearly with size ---
      y_linear <- 2.5 + 1.2 * x_toy + rnorm(n_toy, 0, 0.8)
      lm_fit <- lm(y_linear ~ x_toy)
      resid_linear <- residuals(lm_fit)
      r2_lin <- summary(lm_fit)$r.squared

      # --- Curvilinear case: non-monotonic relationship ---
      y_curvi <- 8.0 - 3.0 * x_toy + 0.6 * x_toy^2 + rnorm(n_toy, 0, 0.4)
      gam_fit <- mgcv::gam(y_curvi ~ s(x_toy, k = 5))
      resid_gam <- residuals(gam_fit)
      r2_gam <- summary(gam_fit)$r.sq

      toy_df <- data.frame(
        x = rep(x_toy, 4),
        y = c(y_linear, y_curvi, resid_linear, resid_gam),
        panel = factor(rep(c("linear_raw", "gam_raw", "linear_resid", "gam_resid"),
                           each = n_toy),
                       levels = c("linear_raw", "gam_raw", "linear_resid", "gam_resid"))
      )

      # Shared point aesthetics
      pt_color <- "grey50"
      pt_alpha <- 0.35
      pt_size <- 1.2
      line_lw <- 1.1

      # --- Top-left: Linear raw + fit ---
      p_lin_raw <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "linear_raw"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#D55E00",
                              linewidth = line_lw) +
        ggplot2::annotate("text", x = 1.7, y = max(y_linear) - 0.3,
                          label = paste0("R\u00B2 = ", sprintf("%.2f", r2_lin)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = NULL, y = "Metric Value") +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(5, 5, 2, 5)
        )

      # --- Top-right: Curvilinear raw + GAM fit ---
      # Predict GAM smooth for overlay
      x_pred <- seq(min(x_toy), max(x_toy), length.out = 200)
      gam_pred <- predict(gam_fit, newdata = data.frame(x_toy = x_pred))

      p_gam_raw <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "gam_raw"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_line(data = data.frame(x = x_pred, y = gam_pred),
                           ggplot2::aes(x = x, y = y),
                           color = "#0072B2", linewidth = line_lw) +
        ggplot2::annotate("text", x = 1.7, y = max(y_curvi) - 0.2,
                          label = paste0("R\u00B2 = ", sprintf("%.2f", r2_gam)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = NULL, y = NULL) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(5, 5, 2, 5)
        )

      # --- Bottom-left: Linear residuals ---
      r_resid_lin <- cor(resid_linear, x_toy)
      p_lin_resid <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "linear_resid"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey60",
                             linewidth = 0.5) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#D55E00",
                              linewidth = 0.8, linetype = "solid") +
        ggplot2::annotate("text", x = 1.7, y = max(resid_linear) - 0.2,
                          label = paste0("r \u2248 ", sprintf("%.3f", r_resid_lin)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = expression(log[10](n[nodes])), y = "Residual") +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(2, 5, 5, 5)
        )

      # --- Bottom-right: GAM residuals ---
      r_resid_gam <- cor(resid_gam, x_toy)
      p_gam_resid <- ggplot2::ggplot(
        dplyr::filter(toy_df, panel == "gam_resid"),
        ggplot2::aes(x = x, y = y)
      ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey60",
                             linewidth = 0.5) +
        ggplot2::geom_point(color = pt_color, alpha = pt_alpha, size = pt_size) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#0072B2",
                              linewidth = 0.8, linetype = "solid") +
        ggplot2::annotate("text", x = 1.7, y = max(resid_gam) - 0.1,
                          label = paste0("r \u2248 ", sprintf("%.3f", r_resid_gam)),
                          hjust = 0, size = 3.2, color = "grey30") +
        ggplot2::labs(x = expression(log[10](n[nodes])), y = NULL) +
        theme_tcr() +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.subtitle = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(2, 5, 5, 5)
        )

      # Assemble 2x2 grid with column labels
      p_schematic <- cowplot::plot_grid(
        cowplot::plot_grid(
          NULL, NULL,
          ncol = 2,
          labels = c("Linear Correction", "GAM Correction"),
          label_size = 10, label_fontface = "bold",
          label_x = 0.05, label_y = 0.9
        ),
        cowplot::plot_grid(p_lin_raw, p_gam_raw, ncol = 2, align = "h", axis = "tb"),
        cowplot::plot_grid(p_lin_resid, p_gam_resid, ncol = 2, align = "h", axis = "tb"),
        ncol = 1,
        rel_heights = c(0.08, 1, 1)
      )

      path <- file.path(output_dir, "size_correction_schematic.pdf")
      save_plot(path, p_schematic, width = 5, height = 4)
      results$figures$schematic <- path
    } else {
      log_warning("  Skipping schematic: requires 'mgcv' and 'cowplot' packages")
    }
  }, error = function(e) {
    log_warning(sprintf("Could not generate schematic: %s", e$message))
  })

  # ===========================================================================
  # FIGURE 6: Method Summary — Direction, Method, and Magnitude (Panel D)
  # ===========================================================================

  tryCatch({
    method_summary <- summary_stats %>%
      dplyr::mutate(
        metric_label = gsub("_", " ", metric),
        metric_label = tools::toTitleCase(metric_label),
        # Determine direction for clarity
        direction = ifelse(r_raw > 0, "Positive", "Negative"),
        # Standardize method labels (attribute stores lowercase, helper uppercase)
        method_display = dplyr::case_when(
          toupper(method) == "GAM" ~ "GAM",
          toupper(method) == "LINEAR" ~ "Linear",
          TRUE ~ "Unknown"
        ),
        method_display = factor(method_display, levels = c("Linear", "GAM", "Unknown"))
      ) %>%
      dplyr::arrange(abs(r_raw)) %>%
      dplyr::mutate(
        metric_label = factor(metric_label, levels = metric_label)
      )

    # Colorblind palette: Blue for Linear, Vermillion for GAM
    method_colors <- c("Linear" = "#0072B2", "GAM" = "#D55E00", "Unknown" = "#999999")

    p_method_summary <- ggplot2::ggplot(
      method_summary,
      ggplot2::aes(x = metric_label, y = r_raw, fill = method_display)
    ) +
      ggplot2::geom_bar(stat = "identity", width = 0.7) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.5, color = "grey30") +
      ggplot2::scale_fill_manual(values = method_colors, name = "Correction Method",
                                  drop = FALSE) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        x = "",
        y = expression(Spearman~italic(r)~with~log[10](n[nodes]))
      ) +
      theme_tcr() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )

    path <- file.path(output_dir, "size_correction_method_summary.pdf")
    save_plot(path, p_method_summary, width = 5,
              height = max(5, 0.3 * nrow(method_summary)))
    results$figures$method_summary <- path

  }, error = function(e) {
    log_warning(sprintf("Could not generate method summary: %s", e$message))
  })

  log_message("  Residual visualization complete")
  log_message(sprintf("  Generated %d figures in: %s", length(results$figures), output_dir))

  results
}



# =============================================================================
# PHASE 2 -- the cohort-prediction gate
#
# A feature family earns the right to be modelled against OUTCOME only if it
# cannot be used to recover WHICH COHORT a sample came from. Cohort is
# recoverable at AUC 0.9998 from 15 baseline graph features and 0.989 from the
# single V gene already logged as a v2/v4 calling artifact, so this is not a
# hypothetical.
#
# Deliberate deviation from the plan, stated rather than hidden: this does NOT
# reuse build_fold_cache() from 06c_increment.R. That function pre-materialises
# every (rep, fold) design matrix, which is right for ~30 topology columns and
# impossible for the 6,486-column k-mer family (20 reps x 5 folds x 2 matrices
# would be several GB). It also exists to residualise topology on depth, which a
# contamination probe must not do -- residualising on depth would hide exactly
# the depth-linked batch effect the gate is looking for. What IS reused verbatim
# is make_cv_folds() and the pinned-direction AUC.
#
# On direction: auc_sym() below symmetrises to max(a, 1-a). That is NOT the
# banned direction = "auto". The ban exists because picking a direction from the
# data inflates an estimate of a PREDICTIVE effect. Here the question is "does
# this column carry cohort information", and a column that separates cohorts
# backwards is just as contaminating as one that separates them forwards. The
# roc() call underneath is still pinned.
# =============================================================================

#' Symmetrised AUC: information content, not a signed effect
#' @keywords internal
auc_sym <- function(y, x) {
  ok <- is.finite(x)
  if (sum(ok) < 10L || length(unique(y[ok])) < 2L || stats::var(x[ok]) < 1e-12) {
    return(NA_real_)
  }
  a <- as.numeric(pROC::auc(pROC::roc(y[ok], x[ok], quiet = TRUE, direction = "<")))
  max(a, 1 - a)
}

#' Per-feature univariate screen, with a family-wise null for the maximum
#'
#' The plan's rule is "any single feature >= 0.70". Applied naively to a wide
#' matrix that rule is broken: the MAXIMUM of 6,486 null AUCs at n = 243 drifts
#' well above 0.70 by chance alone, which would fail a clean family. So the
#' observed maximum is also compared against a permutation null OF THE MAXIMUM.
#' Both numbers are returned and both are recorded; the calibration decides
#' which rule reproduces the known verdicts.
#' @keywords internal
per_feature_screen <- function(X, group, n_perm = 2000L, seed = 42L) {
  # AUC via the Mann-Whitney identity rather than pROC, for one reason that
  # matters and one that is just speed.
  #
  #   AUC = (sum of ranks of the positives - n1(n1+1)/2) / (n1 * n0)
  #
  # The ranks of a COLUMN do not change when the LABEL is permuted. So the rank
  # matrix is computed once and every permutation is a column-sum over the
  # permuted positive set. That turns 2,000 x 6,486 AUCs from ~13M pROC calls
  # into 2,000 matrix subsets. Ties get average ranks, which is what pROC's
  # trapezoidal AUC already assumes; verify_auc_identity() checks the agreement.
  group <- as.numeric(group)
  n1 <- sum(group == 1); n0 <- sum(group == 0)
  stopifnot(n1 > 0, n0 > 0)

  Xi <- X
  for (j in seq_len(ncol(Xi))) {
    z <- Xi[, j]
    if (anyNA(z) || any(!is.finite(z))) {
      m <- stats::median(z[is.finite(z)], na.rm = TRUE)
      if (!is.finite(m)) m <- 0
      z[!is.finite(z)] <- m
      Xi[, j] <- z
    }
  }
  R <- apply(Xi, 2, rank)
  if (is.null(dim(R))) R <- matrix(R, nrow = nrow(Xi))

  auc_all <- function(pos) {
    s <- colSums(R[pos, , drop = FALSE])
    a <- (s - n1 * (n1 + 1) / 2) / (n1 * n0)
    pmax(a, 1 - a)
  }

  obs <- auc_all(which(group == 1))
  names(obs) <- colnames(X)
  obs_max <- suppressWarnings(max(obs, na.rm = TRUE))
  if (!is.finite(obs_max)) obs_max <- NA_real_

  set.seed(seed)
  null_max <- vapply(seq_len(n_perm), function(i)
    max(auc_all(sample.int(nrow(R), n1))), numeric(1))

  p_max <- (1 + sum(null_max >= obs_max, na.rm = TRUE)) /
           (1 + sum(is.finite(null_max)))

  list(per_feature = obs,
       max_auc = obs_max,
       max_feature = if (all(is.na(obs))) NA_character_ else names(obs)[which.max(obs)],
       null_max_mean = mean(null_max, na.rm = TRUE),
       null_max_q95 = suppressWarnings(stats::quantile(null_max, 0.95, na.rm = TRUE, names = FALSE)),
       p_max = p_max,
       n_features = ncol(X))
}

#' Check the rank-sum AUC against pROC on real columns
#'
#' The optimisation above is only safe if it agrees with the pinned-direction
#' AUC used everywhere else. This is the check, not an assertion of faith.
#' @export
verify_auc_identity <- function(X, group, n_cols = 50L, tol = 1e-10, seed = 42L) {
  set.seed(seed)
  cols <- sample(seq_len(ncol(X)), min(n_cols, ncol(X)))
  fast <- per_feature_screen(X[, cols, drop = FALSE], group, n_perm = 1L, seed = seed)$per_feature
  slow <- vapply(cols, function(j) auc_sym(group, X[, j]), numeric(1))
  ok <- is.finite(fast) & is.finite(slow)
  d <- max(abs(fast[ok] - slow[ok]))
  list(max_abs_diff = d, n_compared = sum(ok), pass = isTRUE(d < tol))
}

#' Out-of-fold multivariate cohort AUC, selection inside every fold
#' @keywords internal
gate_oof_auc <- function(X, group, folds, alpha = 0.5, lambda_rule = "lambda.1se",
                         max_features = NULL, seed = 42L) {
  n <- length(group)
  P <- matrix(NA_real_, nrow = n, ncol = folds$reps)

  for (r in seq_len(folds$reps)) {
    asg <- folds$assignments[[r]]
    for (kk in sort(unique(asg))) {
      te <- which(asg == kk); tr <- which(asg != kk)
      ytr <- group[tr]
      if (length(unique(ytr)) < 2L) next

      Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]

      # in-fold median imputation (unsupervised)
      med <- apply(Xtr, 2, function(z) stats::median(z, na.rm = TRUE))
      med[!is.finite(med)] <- 0
      for (j in seq_len(ncol(Xtr))) {
        Xtr[!is.finite(Xtr[, j]), j] <- med[j]
        Xte[!is.finite(Xte[, j]), j] <- med[j]
      }

      v <- apply(Xtr, 2, stats::var)
      keep <- which(is.finite(v) & v > 1e-12)
      if (length(keep) < 1L) next
      Xtr <- Xtr[, keep, drop = FALSE]; Xte <- Xte[, keep, drop = FALSE]

      # selection uses the label, so it MUST live inside the permutation loop
      if (!is.null(max_features) && ncol(Xtr) > max_features) {
        u <- apply(Xtr, 2, function(z) auc_sym(ytr, z))
        sel <- order(u, decreasing = TRUE)[seq_len(max_features)]
        Xtr <- Xtr[, sel, drop = FALSE]; Xte <- Xte[, sel, drop = FALSE]
      }

      if (ncol(Xtr) == 1L) {
        d <- data.frame(.y = ytr, f1 = Xtr[, 1])
        fit <- tryCatch(stats::glm(.y ~ ., data = d, family = stats::binomial()),
                        error = function(e) NULL)
        if (is.null(fit)) next
        P[te, r] <- as.numeric(stats::predict(
          fit, newdata = data.frame(f1 = Xte[, 1]), type = "response"))
        next
      }

      set.seed(seed + 1000L * r + kk)
      nf <- max(3L, min(5L, floor(min(table(ytr)) / 2)))
      fit <- tryCatch(
        glmnet::cv.glmnet(Xtr, ytr, family = "binomial", alpha = alpha,
                          nfolds = nf, standardize = TRUE),
        error = function(e) NULL)
      if (is.null(fit)) next
      P[te, r] <- as.numeric(stats::predict(fit, newx = Xte, s = lambda_rule,
                                            type = "response"))
    }
  }
  P
}

#' The cohort-prediction gate
#'
#' @param X numeric matrix, one row per unit at the family's declared unit
#' @param group binary 0/1 label to be recovered (cohort, prep, is_rejection_draw)
#' @param family short family code recorded in the registry
#' @param label what `group` encodes
#' @return list with auc, ci, permutation p, the per-feature screen and a verdict
#' @export
cohort_gate <- function(X, group, family, label,
                        k = 5L, reps = 20L, n_perm = 200L, perm_reps = 5L,
                        feature_perm = 2000L, seed = 42L, alpha = 0.5,
                        max_features = NULL, lambda_rule = "lambda.1se",
                        fail_auc = 0.70, fail_single_feature_auc = 0.70,
                        conditional_auc = 0.60, n_cores = 1L, verbose = TRUE) {

  X <- as.matrix(X)
  group <- as.numeric(group)
  stopifnot(nrow(X) == length(group), length(unique(group)) == 2L)
  assert_no_loocv(length(group), k, context = sprintf("cohort_gate(%s/%s)", family, label))

  folds <- make_cv_folds(group, scheme = "repeated_stratified_kfold",
                         k = k, reps = reps, seed = seed)

  if (verbose) message(sprintf("  [%s/%s] n=%d (%d/%d), p=%d | point estimate ...",
                               family, label, nrow(X), sum(group == 1), sum(group == 0), ncol(X)))
  P <- gate_oof_auc(X, group, folds, alpha, lambda_rule, max_features, seed)
  per_rep <- auc_by_rep(P, group)
  auc_obs <- mean(per_rep, na.rm = TRUE)
  # spread ACROSS REPEATS is resampling noise, not sampling uncertainty; the
  # honest interval for an AUC at this n is the DeLong one on pooled OOF scores
  pooled <- rowMeans(P, na.rm = TRUE)
  ci <- tryCatch({
    rr <- pROC::roc(group[is.finite(pooled)], pooled[is.finite(pooled)],
                    quiet = TRUE, direction = "<")
    as.numeric(pROC::ci.auc(rr, method = "delong"))[c(1, 3)]
  }, error = function(e) c(NA_real_, NA_real_))

  if (verbose) message(sprintf("     AUC %.4f [%.3f, %.3f] | permutation null (%d x %d reps) ...",
                               auc_obs, ci[1], ci[2], n_perm, perm_reps))
  pf <- make_cv_folds(group, scheme = "repeated_stratified_kfold",
                      k = k, reps = perm_reps, seed = seed)
  one_perm <- function(i) {
    set.seed(seed + 7919L * i)
    yp <- sample(group)
    pfi <- make_cv_folds(yp, scheme = "repeated_stratified_kfold",
                         k = k, reps = perm_reps, seed = seed + i)
    mean(auc_by_rep(gate_oof_auc(X, yp, pfi, alpha, lambda_rule, max_features,
                                 seed + i), yp), na.rm = TRUE)
  }
  null <- if (n_cores > 1L) {
    unlist(parallel::mclapply(seq_len(n_perm), one_perm, mc.cores = n_cores))
  } else vapply(seq_len(n_perm), one_perm, numeric(1))
  p_perm <- (1 + sum(null >= auc_obs, na.rm = TRUE)) / (1 + sum(is.finite(null)))
  mc_se <- sqrt(p_perm * (1 - p_perm) / max(1L, n_perm))

  if (verbose) message("     per-feature screen ...")
  scr <- per_feature_screen(X, group, n_perm = feature_perm, seed = seed)

  # The single-feature THRESHOLD was calibrated on TCRBV11-02 at 0.989, and that
  # number came from selecting the best feature INSIDE each fold. An in-sample
  # maximum is a different estimator, and the gap between them grows with the
  # number of features: on 21-55 columns it is ~0.01-0.035, on 7,995 columns it
  # is 0.146 (SNY, 0.7436 in-sample vs 0.5979 in-fold). Judging an in-sample
  # maximum against an in-fold threshold therefore fails wide families purely for
  # being wide. The verdict uses the in-fold estimator, which is what the
  # threshold means. The in-sample screen and its family-wise null are KEPT, as
  # description: they name the feature and show where the family's noise floor
  # sits (K3's is 0.6986, essentially the threshold itself).
  if (verbose) message("     single-feature, selected in-fold ...")
  sf_folds <- make_cv_folds(group, scheme = "repeated_stratified_kfold",
                            k = k, reps = reps, seed = seed)
  single_oof <- suppressWarnings(mean(auc_by_rep(
    gate_oof_auc(X, group, sf_folds, alpha, lambda_rule, max_features = 1L, seed = seed),
    group), na.rm = TRUE))

  # ---- verdict ----------------------------------------------------------
  single_raw  <- isTRUE(scr$max_auc >= fail_single_feature_auc)      # descriptive
  single_fwer <- single_raw && isTRUE(scr$p_max < 0.05)              # descriptive
  single_fail <- isTRUE(single_oof >= fail_single_feature_auc)       # DECIDES
  fail <- isTRUE(auc_obs >= fail_auc) || single_fail ||
          (isTRUE(p_perm < 0.05) && isTRUE(auc_obs >= 0.65))
  verdict <- if (fail) "FAIL" else if (isTRUE(auc_obs >= conditional_auc)) "CONDITIONAL" else "PASS"

  reason <- paste(c(
    if (isTRUE(auc_obs >= fail_auc)) sprintf("multivariate AUC %.3f >= %.2f", auc_obs, fail_auc),
    if (single_fail) sprintf("best single feature selected in-fold AUC %.3f >= %.2f (in-sample max %s %.3f)",
                             single_oof, fail_single_feature_auc, scr$max_feature, scr$max_auc),
    if (single_raw && !single_fail) sprintf("in-sample max %s %.3f clears %.2f but in-fold it is %.3f, below it; selection artifact on %d features, null floor %.3f",
                             scr$max_feature, scr$max_auc, fail_single_feature_auc, single_oof,
                             ncol(X), scr$null_max_q95),
    if (isTRUE(p_perm < 0.05) && isTRUE(auc_obs >= 0.65)) sprintf("p=%.3g with AUC %.3f >= 0.65", p_perm, auc_obs)
  ), collapse = "; ")
  if (!nzchar(reason)) reason <- sprintf("multivariate AUC %.3f, p = %.3g", auc_obs, p_perm)

  list(family = family, label = label, n = nrow(X), n_features = ncol(X),
       n_pos = sum(group == 1), auc = auc_obs, ci_lo = ci[1], ci_hi = ci[2],
       p_perm = p_perm, mc_se = mc_se, null_mean = mean(null, na.rm = TRUE),
       max_feature = scr$max_feature, max_feature_auc = scr$max_auc,
       max_feature_p = scr$p_max, null_max_q95 = scr$null_max_q95,
       single_oof = single_oof,
       single_raw = single_raw, single_fwer = single_fwer, single_fail = single_fail,
       verdict = verdict, reason = reason,
       per_feature = scr$per_feature, per_rep = per_rep, null = null,
       k = k, reps = reps, n_perm = n_perm, perm_reps = perm_reps, seed = seed)
}

#' Hard stop for any modelling driver whose family has not cleared the gate
#'
#' A gate that only reports gets ignored under deadline. This one stops().
#' @export
assert_gate_passed <- function(family, label = "cohort",
                               registry = "output/Summaries/Gates/cohort_gate_registry.csv",
                               allow_conditional = FALSE) {
  if (!file.exists(registry)) {
    stop(sprintf("assert_gate_passed(%s): no gate registry at %s. Run the gate before modelling.",
                 family, registry), call. = FALSE)
  }
  reg <- utils::read.csv(registry, stringsAsFactors = FALSE)
  hit <- reg[reg$family == family & reg$label == label, , drop = FALSE]
  if (nrow(hit) == 0L) {
    stop(sprintf("assert_gate_passed(%s/%s): family is not in the registry. No outcome model may be fitted on an ungated family.",
                 family, label), call. = FALSE)
  }
  v <- hit$verdict[nrow(hit)]
  if (identical(v, "FAIL")) {
    stop(sprintf("assert_gate_passed(%s/%s): FAIL -- %s. No outcome AUC is computed for a failed family; computing it and caveating it is how 0.808 happened.",
                 family, label, hit$reason[nrow(hit)]), call. = FALSE)
  }
  if (identical(v, "CONDITIONAL") && !allow_conditional) {
    stop(sprintf("assert_gate_passed(%s/%s): CONDITIONAL -- within-cohort CV only, never transfer. Pass allow_conditional = TRUE if this call is a within-cohort fit.",
                 family, label), call. = FALSE)
  }
  invisible(v)
}
