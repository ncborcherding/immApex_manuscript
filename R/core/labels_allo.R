# ==============================================================================
# ALLOREACTIVE CLONE LABELS AND MATCHED CONTROLS
# ==============================================================================
#
# One label rule for all three cohorts, applied to raw sorted libraries.
#
# WHY THIS FILE EXISTS. The Sanders "DRTC" files are not curated reactive clone
# lists. 01R-CD8-DRTCs holds 6,774 productive rearrangements of which 3,100
# (45.8 percent) are singletons, at clonality 0.056. That is a raw CFSE-low
# sorted library. The earlier pipeline's extract_drtc_clones() took every clone
# in the file as donor-reactive, which labels a 1-template bystander the same
# as a 200-fold expanded responder. Every alloreactivity claim in this project
# depends on not doing that.
#
# THE RULE, as published by Savage et al. 2020 (AJT 20:538-545) and the Sykes
# group method it follows. A clone in the CFSE-low sample is donor-reactive if
# it is >= 5-fold expanded there relative to the matched unstimulated sample
# AND reaches >= 0.01 percent frequency in the CFSE-low sample. Expansion is a
# ratio, so the clone must be PRESENT in the unstimulated sample. That is
# `strict`, and it is the default and the primary definition.
#
# WHY NOT THE PERMISSIVE VARIANT. A clone sorted out of the CFSE-low gate did
# proliferate, so it is tempting to also call reactive any clone absent from
# the unstimulated sample, on the grounds that it expanded from below
# detection. Testing that on real data shows why it fails here. Savage subject
# 206 donor-MLR CD8 holds 662 templates in total, so a SINGLE template sits at
# frequency 0.0015 and clears both the 0.01 percent floor and any binomial
# detection floor. 122 of its 137 clones are absent from the unstimulated
# library and every one would be called reactive, giving a reactive fraction
# of 1.000. Across Fu the same branch called 53 to 93 percent of templates
# alloreactive, against published alloreactive precursor frequencies of
# roughly 1 to 10 percent.
#
# The error is circular. Justifying "absent means expanded" needs the clone
# frequency BEFORE stimulation, and the only number available is its frequency
# AFTER six days of antigen-driven proliferation in a small sorted library.
# Those are different quantities, and substituting one for the other converts
# shallow sequencing into signal. It is the depth confound again, one level
# down.
#
# The permissive variant is kept, off by default, behind an ABSOLUTE template
# floor rather than a frequency floor, because frequency in a 662-template
# library carries no information. It is a declared sensitivity analysis and is
# reported alongside the primary definition, never instead of it.
#
# THE PRIMARY RULE IS SANDERS'. Sanders et al. (Front Immunol 2025;16:1516772)
# define a DRTC as a clone "significantly, and at least 2-fold, more abundant
# in the MLR sort relative to the unstimulated pretransplant sample", where
# significant means BH-adjusted p < 0.01 from a differential-abundance test of
# the clone's proportion between the two libraries. Note they compare a SORTED
# CD4 or CD8 population against BULK pre-transplant PBMC. That mismatch is
# their design, not an oversight, and the test is what makes it survivable.
#
# The test is adopted here for all three cohorts because it fixes, properly,
# the failure the hand-built floor could not. Under the null a clone's
# templates in the stimulated library are Binomial(a + b, p0) with
#
#       p0 = N_stim / (N_stim + N_unstim)
#
# so the one-sided p-value P(X >= a) already accounts for both library depths.
# A clone absent from the unstimulated sample is called enriched only when the
# depths actually support that conclusion, which is exactly the inference the
# circular frequency argument above got wrong. Three templates out of 662 and
# three out of 42,521 are no longer treated alike.
#
# Fold thresholds stay at their published, per-cohort values: 2 for Sanders,
# 5 for Savage and Fu. They are not pooled.
#
# Fu et al. do not state their thresholds; they cite the same Sykes method. The
# defaults here are therefore Savage's, applied uniformly, with the parameters
# exposed so the sensitivity analysis is a loop and not a rewrite.
#
# Depends on: R/pipeline/00_harmonize.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Published defaults. Changing these changes every downstream number, so they
#' are named constants rather than inline literals.
ALLO_FOLD      <- 5      # fold expansion in CFSE-low vs unstimulated
ALLO_MIN_FREQ  <- 1e-4   # 0.01 percent of the CFSE-low sample
ALLO_POWER     <- 0.90   # detection power demanded of the unstimulated sample
ALLO_MIN_TEMPL <- 3L     # absolute templates in CFSE-low; a singleton is noise
ALLO_Q_MAX     <- 0.01   # BH-adjusted differential-abundance q, Sanders' value
ALLO_RULE      <- "diffabund"  # primary; "strict" and "permissive" are sensitivity

#' Published fold thresholds differ by cohort and are not interchangeable.
#' Sanders used 2-fold with a differential-abundance test; Savage used 5-fold
#' with a frequency floor and no test.
ALLO_FOLD_BY_COHORT <- c(Sanders = 2, Savage = 5, Fu = 5)


#' Minimum frequency detectable with a given power at a given depth
#'
#' @param n_templates Templates in the library the clone must be detectable in
#' @param power Detection probability demanded
#' @return Frequency floor
#' @export
detection_floor <- function(n_templates, power = ALLO_POWER) {
  if (any(n_templates <= 0)) stop("n_templates must be positive")
  1 - (1 - power)^(1 / n_templates)
}


#' Call alloreactive clones from a stimulated / unstimulated pair
#'
#' @param stim Clone table for the CFSE-low sorted sample, from read_adaptive()
#' @param unstim Clone table for the matched unstimulated sample
#' @param rule "diffabund" (primary: Sanders' BH-tested enrichment plus fold),
#'   "strict" (Savage's fold and frequency floor only) or "permissive"
#'   (also counts absent-from-unstimulated clones; sensitivity only)
#' @param fold Fold-expansion threshold
#' @param q_max BH-adjusted differential-abundance threshold, "diffabund" only
#' @param min_freq Minimum frequency in the stimulated sample
#' @param min_templates Absolute template floor in the stimulated sample
#' @param power Detection power demanded of the unstimulated sample
#' @param key Columns defining clone identity
#' @return data.table of stimulated clones with freq, fold and `reactive`
#' @export
call_alloreactive <- function(stim, unstim,
                              rule = ALLO_RULE,
                              fold = ALLO_FOLD,
                              q_max = ALLO_Q_MAX,
                              min_freq = ALLO_MIN_FREQ,
                              min_templates = ALLO_MIN_TEMPL,
                              power = ALLO_POWER,
                              key = c("aa", "v_gene")) {

  rule <- match.arg(rule, c("diffabund", "strict", "permissive"))

  n_stim   <- sum(stim$templates)
  n_unstim <- sum(unstim$templates)
  floor_u  <- detection_floor(n_unstim, power)

  s <- stim[, .(templates_stim = sum(templates)), by = key]
  u <- unstim[, .(templates_unstim = sum(templates)), by = key]
  d <- merge(s, u, by = key, all.x = TRUE)

  d[is.na(templates_unstim), templates_unstim := 0]
  d[, freq_stim   := templates_stim / n_stim]
  d[, freq_unstim := templates_unstim / n_unstim]

  d[, fold_change := fifelse(templates_unstim > 0, freq_stim / freq_unstim, NA_real_)]
  d[, expanded := !is.na(fold_change) & fold_change >= fold]
  d[, absent   := templates_unstim == 0]

  # The floor is a conjunction of a relative and an ABSOLUTE criterion. The
  # absolute one is what the published frequency rule silently assumes and
  # what shallow MLR libraries break: at 662 templates, 0.01 percent is 0.066
  # templates, so the frequency floor excludes nothing at all.
  d[, passes_floor := freq_stim >= min_freq & templates_stim >= min_templates]

  # Differential abundance. Under H0 the clone's share of its own templates
  # follows the libraries' depth ratio; enrichment in the stimulated library is
  # the upper tail. Vectorised, so this costs nothing at 200k clones.
  p0 <- n_stim / (n_stim + n_unstim)
  d[, n_total := templates_stim + templates_unstim]
  d[, p_enrich := stats::pbinom(templates_stim - 1, n_total, p0, lower.tail = FALSE)]
  d[, q_enrich := stats::p.adjust(p_enrich, method = "BH")]

  d[, reactive := switch(rule,
      diffabund  = passes_floor & expanded & q_enrich < q_max,
      strict     = passes_floor & expanded,
      permissive = passes_floor & (expanded | absent))]

  setattr(d, "n_stim", n_stim)
  setattr(d, "n_unstim", n_unstim)
  setattr(d, "detection_floor", floor_u)
  setattr(d, "rule", rule)
  setattr(d, "params", list(rule = rule, fold = fold, q_max = q_max,
                            min_freq = min_freq, min_templates = min_templates,
                            power = power))
  d[]
}


#' Summarise a label call, for the ledger
#'
#' @param d Output of call_alloreactive()
#' @return One-row data.table
#' @export
summarise_allo_call <- function(d) {
  data.table(
    n_stim_templates = attr(d, "n_stim"),
    n_unstim_templates = attr(d, "n_unstim"),
    detection_floor  = attr(d, "detection_floor"),
    n_clones_stim    = nrow(d),
    rule             = attr(d, "rule"),
    n_pass_floor     = sum(d$passes_floor),
    n_shared         = sum(d$templates_unstim > 0),
    n_absent         = sum(d$absent & d$passes_floor),
    n_expanded       = sum(d$expanded & d$passes_floor),
    n_sig            = sum(d$q_enrich < ALLO_Q_MAX & d$passes_floor),
    n_reactive       = sum(d$reactive),
    frac_reactive    = mean(d$reactive),
    frac_templates_reactive = sum(d$templates_stim[d$reactive]) / sum(d$templates_stim)
  )
}


# ------------------------------------------------------------------------------
# MATCHED CONTROLS
# ------------------------------------------------------------------------------
#
# Abundance is to this analysis what sequencing depth was to the last one.
# Alloreactive clones are DEFINED by expansion, so they are systematically the
# abundant clones, and any network feature monotone in abundance recovers the
# label for free. Controls are therefore drawn from the same culture, matched
# on V gene, CDR3 length and abundance decile, so that a difference between the
# arms cannot be any of those three.

#' Assign stratum keys for control matching
#'
#' @param d Clone table with v_gene, cdr3_len (or aa) and an abundance column
#' @param abundance_col Column to decile
#' @param n_bins Abundance bins
#' @param len_bin Width of the CDR3 length bin, in amino acids
#' @return d with a `stratum` column added by reference
#' @export
assign_strata <- function(d, abundance_col = "templates_stim",
                          n_bins = 10L, len_bin = 1L, use_v = TRUE) {
  if (!"cdr3_len" %in% names(d)) d[, cdr3_len := nchar(aa)]
  a <- d[[abundance_col]]
  # LOG2 BANDS, NOT QUANTILE BINS.
  #
  # Quantile binning fails on this distribution and fails silently. A typical
  # Sanders MLR library has 721 of 911 clones sitting at one template, so the
  # quantile breaks collapse: 10 requested bins became 4 real ones, and the top
  # one spanned 6 to 527 templates, an 88-fold range inside a single matching
  # stratum. Residual abundance then separated reactive clones from their own
  # matched controls at AUC 0.614, on the very axis the matching exists to
  # neutralise. A Wilcoxon on medians did not see it, because the imbalance
  # lives in the tail; an AUC does.
  #
  # Each band is one doubling, which ties the stratum to a fixed multiplicative
  # width instead of to the sample's own composition. Singletons pile into band
  # 0 and stay there, and the tail is split as finely as it actually is.
  d[, abund_bin := as.integer(floor(log2(pmax(a, 1))))]
  d[, len_bin := (cdr3_len %/% len_bin) * len_bin]
  # use_v = FALSE drops V gene from the stratum. Matching on V gene conditions
  # away V-level convergence, which is itself a documented feature of
  # allorecognition, so the unmatched variant is run as a declared sensitivity
  # analysis rather than assumed to be equivalent.
  d[, stratum := if (use_v) paste(v_gene, len_bin, abund_bin, sep = "|")
                 else paste(len_bin, abund_bin, sep = "|")]
  d[]
}


#' Draw stratum-matched controls for the reactive clones
#'
#' Sampling is without replacement within stratum. Reactive clones whose
#' stratum holds too few controls are DROPPED, not matched approximately, and
#' the drop is returned rather than hidden: an unmatched reactive clone is a
#' clone whose abundance has no non-reactive counterpart, which is exactly the
#' confounded case.
#'
#' @param d Output of call_alloreactive(), after assign_strata()
#' @param ratio Controls per reactive clone
#' @param seed RNG seed, applied locally
#' @return data.table of reactive and control clones with `arm`, plus a
#'   `dropped` attribute
#' @export
match_controls <- function(d, ratio = 1L, seed = 1L) {
  stopifnot("stratum" %in% names(d))

  old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit({ if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv) }, add = TRUE)
  set.seed(seed)

  pool <- d[reactive == FALSE & passes_floor == TRUE]
  case <- d[reactive == TRUE]

  need <- case[, .(n_need = .N * ratio), by = stratum]
  have <- pool[, .(n_have = .N), by = stratum]
  budget <- merge(need, have, by = "stratum", all.x = TRUE)
  budget[is.na(n_have), n_have := 0L]
  budget[, n_take := pmin(n_need, n_have)]

  # A reactive clone is kept only if its stratum could supply `ratio` controls.
  keep_strata <- budget[n_have >= n_need, stratum]
  dropped <- case[!stratum %in% keep_strata]
  case    <- case[stratum %in% keep_strata]

  take <- budget[stratum %in% keep_strata]
  ctrl <- pool[stratum %in% keep_strata][
    , .SD[sample.int(.N, size = take$n_take[match(.BY$stratum, take$stratum)])],
    by = stratum]

  out <- rbind(cbind(case, arm = "reactive"),
               cbind(ctrl, arm = "control"), fill = TRUE)
  setattr(out, "n_dropped", nrow(dropped))
  setattr(out, "dropped", dropped)
  out[]
}
