# ==============================================================================
# 03b_diversity.R -- Family D: repertoire-intrinsic diversity and clonality
#
# The project computes no repertoire-intrinsic features. All 116 columns of
# unified_graph_metrics.csv are topology, DRTC, viral or clinical. Family D is
# the untested half of reviewer comment R2-2a (the clonal-expansion confound).
#
# Analysis unit matches the network node set exactly: one row per distinct
# (amino_acid, v) with summed counts, read from the cached per-sample tibbles.
# Family D and Family T therefore describe the same object, which is what makes
# the increment C(depth + D + T) - C(depth + D) interpretable.
#
# Separately, adaptive_header_check() validates the entropy/clonality math at
# Adaptive's OWN definition (productive rearrangements, nucleotide level, log2),
# where it reproduces the immunoSEQ v4 header to machine precision.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tibble)
})

#' Hill numbers and clonality summaries for one repertoire
#'
#' @param count integer/numeric vector of clone abundances, one per clonotype
#' @param cdr3_length optional numeric vector, same length as `count`
#' @return named numeric vector of 11 features
diversity_features <- function(count, cdr3_length = NULL) {
  count <- count[!is.na(count) & count > 0]
  R <- length(count)

  out <- c(hill_q0 = NA_real_, hill_q1 = NA_real_, hill_q2 = NA_real_,
           hill_qinf = NA_real_, simpson_clonality = NA_real_,
           shannon_clonality = NA_real_, gini = NA_real_, d50 = NA_real_,
           top10_cum_freq = NA_real_, cdr3_len_mean = NA_real_,
           cdr3_len_sd = NA_real_)

  if (R < 2L) return(out)

  p <- count / sum(count)

  # Hill numbers. Verified identical to immNephila::class_diversity(similarity = NULL).
  out["hill_q0"]   <- R
  out["hill_q1"]   <- exp(-sum(p * log(p)))
  out["hill_q2"]   <- 1 / sum(p^2)
  out["hill_qinf"] <- 1 / max(p)

  # Simpson clonality, sqrt(sum p^2). This is Sigdel et al.'s published
  # definition and the one Table 2 reports (STA 0.044, AR 0.037 at D0).
  out["simpson_clonality"] <- sqrt(sum(p^2))

  # Normalised Shannon clonality, 1 - H/log2(R). Adaptive's convention.
  H <- -sum(p * log2(p))
  out["shannon_clonality"] <- 1 - H / log2(R)

  # Gini coefficient of the abundance distribution.
  s <- sort(count)
  n <- length(s)
  out["gini"] <- (2 * sum(seq_len(n) * s) / (n * sum(s))) - (n + 1) / n

  # D50: smallest number of top clones covering >= 50% of templates,
  # expressed as a fraction of richness so it is comparable across depths.
  ps <- sort(p, decreasing = TRUE)
  out["d50"] <- which(cumsum(ps) >= 0.5)[1] / R

  out["top10_cum_freq"] <- sum(head(ps, 10L))

  if (!is.null(cdr3_length)) {
    L <- cdr3_length[!is.na(count) & count > 0]
    ok <- !is.na(L)
    if (any(ok)) {
      w  <- count[ok] / sum(count[ok])          # abundance-weighted
      mu <- sum(w * L[ok])
      out["cdr3_len_mean"] <- mu
      out["cdr3_len_sd"]   <- sqrt(sum(w * (L[ok] - mu)^2))
    }
  }

  out
}

#' Reproduce the immunoSEQ v4 header entropy/clonality from a raw Sanders file
#'
#' Adaptive computes on productive rearrangements at the NUCLEOTIDE level with
#' log2. This is a correctness gate on the math, not on the analysis unit.
#'
#' @return one-row tibble with header and recomputed values plus differences
adaptive_header_check <- function(file, header_lines = 22L) {
  con <- gzfile(file, "rt"); hdr <- readLines(con, n = header_lines); close(con)
  grab <- function(k) {
    hit <- grep(paste0("^#", k, "="), hdr, value = TRUE)
    if (!length(hit)) return(NA_real_)
    suppressWarnings(as.numeric(sub(paste0("^#", k, "="), "", hit[1])))
  }
  d <- read.delim(gzfile(file), skip = header_lines,
                  stringsAsFactors = FALSE, check.names = FALSE)
  cc <- grep("^count", names(d), value = TRUE)[1]
  pr <- d[d$sequenceStatus == "In", , drop = FALSE]
  x  <- pr[[cc]]; x <- x[!is.na(x) & x > 0]
  p  <- x / sum(x)
  H  <- -sum(p * log2(p))
  cl <- 1 - H / log2(length(x))

  tibble(
    file_name        = basename(file),
    hdr_entropy      = grab("entropy"),
    calc_entropy     = H,
    d_entropy        = H - grab("entropy"),
    hdr_clonality    = grab("clonality"),
    calc_clonality   = cl,
    d_clonality      = cl - grab("clonality"),
    hdr_tcfr         = grab("percentReceptor"),
    hdr_nucleated    = grab("estTotalNucleatedCells"),
    hdr_productive   = grab("estProductiveReceptors"),
    hdr_input_templ  = grab("VJ_est_input_templates"),
    n_productive_nt  = length(x)
  )
}

#' Family D features for every cached Sigdel D0 sample (one file = one patient)
run_diversity_sigdel <- function(
    processed_dir = "output/Sigdel2022/Objects/Processed",
    pattern = "_D0_TCRB\\.rds$") {

  files <- list.files(processed_dir, pattern = pattern, full.names = TRUE)
  message(sprintf("Family D | Sigdel: %d D0 samples", length(files)))

  res <- lapply(seq_along(files), function(i) {
    r <- readRDS(files[i])
    f <- diversity_features(r$count, r$cdr3_length)
    c(list(sample_id = sub("_D0_TCRB\\.rds$", "", basename(files[i])),
           n_clonotypes = nrow(r),
           total_templates = sum(r$count, na.rm = TRUE)),
      as.list(f))
  })
  bind_rows(lapply(res, as_tibble))
}

#' Family D features for Sanders, pooled to the network unit
#'
#' Sanders networks pool several files per patient x timepoint x tissue, so the
#' diversity unit must pool identically or Family D and Family T would describe
#' different objects.
run_diversity_sanders <- function(
    meta_rds  = "output/Objects/Processed/metadata_objects.rds",
    index_rds = "output/Objects/Processed/repertoire_index.rds") {

  mo  <- readRDS(meta_rds)
  idx <- readRDS(index_rds)
  meta <- mo$meta %>%
    select(file_name, sample_id, tissue, timepoint = time_numeric) %>%
    inner_join(idx %>% select(file_name, processed_path, exists), by = "file_name") %>%
    filter(exists)

  units <- meta %>% group_by(sample_id, timepoint, tissue) %>%
    summarise(paths = list(processed_path), n_files = n(), .groups = "drop")

  message(sprintf("Family D | Sanders: %d units from %d files",
                  nrow(units), nrow(meta)))

  res <- lapply(seq_len(nrow(units)), function(i) {
    reps <- lapply(units$paths[[i]], readRDS)
    pooled <- bind_rows(reps) %>%
      group_by(amino_acid, v) %>%
      summarise(count = sum(count),
                cdr3_length = dplyr::first(cdr3_length), .groups = "drop")
    f <- diversity_features(pooled$count, pooled$cdr3_length)
    c(list(sample_id = units$sample_id[i],
           timepoint = units$timepoint[i],
           tissue    = units$tissue[i],
           n_files   = units$n_files[i],
           n_clonotypes = nrow(pooled),
           total_templates = sum(pooled$count, na.rm = TRUE)),
      as.list(f))
  })
  bind_rows(lapply(res, as_tibble))
}
