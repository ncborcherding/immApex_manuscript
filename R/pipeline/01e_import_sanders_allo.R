# ==============================================================================
# PIPELINE STEP 01e: SANDERS 2025 KIDNEY TRANSPLANT IMPORT (alloreactivity view)
# ==============================================================================
#
# Sanders et al., Front Immunol 2025;16:1516772. 631 TCRB libraries. This
# importer exists alongside 01_import.R rather than replacing it: 01_import.R
# serves the retired outcome-prediction pipeline, this one serves the
# alloreactive clone work and makes different, stricter commitments.
#
# TWO THINGS THAT WILL BITE ANYONE WHO SKIPS THIS COMMENT.
#
# 1. THREE PATIENT ID FORMS, THREE DIFFERENT PATIENT SETS. Files are named
#    `01R-...`, `R01-EV-...` and `R42-...`. These are NOT three spellings of
#    one cohort. Donor-reactive CD8 repertoire Jaccard between 01R and R01-EV
#    is 0.0005, against a between-patient baseline of 0.0003: no more overlap
#    than two strangers. Verified for 01/02/03/08. Matching only the
#    `NNR-CD8-DRTCs` suffix finds 24 patients and silently drops 30. There are
#    54. The ID form is part of the patient key and is never normalised away.
#
# 2. SANDERS COMPARES A SORTED POPULATION AGAINST A BULK ONE, ON PURPOSE.
#    Their DRTC definition compares the flow-sorted CD4 or CD8 MLR CFSE-low
#    population against unstimulated pre-transplant PBMC, which is bulk. A CD8
#    clone's measured fold change is therefore inflated by roughly 1/f_CD8.
#    That offset is multiplicative and constant within a sample, so it
#    preserves clone RANKING but makes the absolute fold change, and hence the
#    reactive fraction, non-comparable with Savage and Fu, which sort both
#    sides. Sanders' own 2-fold threshold and differential-abundance test are
#    calibrated to this design, so they are used as published. Absolute
#    reactive fractions are reported within cohort and never pooled.
#
# Spelling variants are enumerated, not guessed: PreTx appears as
# `PBMC-PreTx`, `PBMC-00-PreTx` and `PBMC-00PreTx`; timepoints as `3M`,
# `3-Month`, `-3-Month` and `--3-Month`; event draws as both `for_cause` and
# `for-cause`, which is the exact pair that cost this project three samples.
#
# Depends on: R/pipeline/00_harmonize.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Scheduled visit months. 2 weeks is carried as 0.5.
SANDERS_TIMEPOINTS <- c("PreTx" = 0, "2W" = 0.5, "3M" = 3, "6M" = 6, "12M" = 12)


#' Split a Sanders basename into patient ID and the rest
#'
#' The ID forms are tried longest-first so that `R01-EV` is never truncated to
#' `R01`.
#'
#' @param stem Basename without extension
#' @return list(patient, id_style, rest)
split_sanders_id <- function(stem) {
  m <- regmatches(stem, regexec("^(R[0-9]+-EV)-(.*)$", stem))[[1]]
  if (length(m)) return(list(patient = m[2], id_style = "RNN-EV", rest = m[3]))
  m <- regmatches(stem, regexec("^([0-9]+R)-(.*)$", stem))[[1]]
  if (length(m)) return(list(patient = m[2], id_style = "NNR", rest = m[3]))
  m <- regmatches(stem, regexec("^(R[0-9]+)-(.*)$", stem))[[1]]
  if (length(m)) return(list(patient = m[2], id_style = "RNN", rest = m[3]))
  stop("Unrecognised Sanders patient ID in: ", stem)
}


#' Normalise a Sanders timepoint token to months
#'
#' @param tok Raw token, e.g. "3M", "3-Month", "00PreTx", "2-week"
#' @return Numeric months, or NA for an unscheduled draw
normalize_sanders_timepoint <- function(tok) {
  t <- gsub("^-+", "", tok)
  t <- gsub("_", "-", t)
  if (grepl("pre-?tx", t, ignore.case = TRUE)) return(0)
  if (grepl("^0*([0-9]+)-?(week|W)$", t, ignore.case = TRUE)) {
    w <- as.numeric(sub("^0*([0-9]+).*$", "\\1", t))
    return(w / 4.345)
  }
  # A scheduled visit may carry its collection date, e.g. "3-Month-feb-14-19".
  # The month is kept and the date is dropped HERE, but the date is what makes
  # two draws distinguishable, so run_import_sanders() flags any
  # (patient, tissue, timepoint) that ends up with more than one library rather
  # than letting them be merged. That merge is precisely what corrupted three
  # Sanders networks before.
  if (grepl("^0*([0-9]+)-?(month|M)\\b", t, ignore.case = TRUE)) {
    return(as.numeric(sub("^0*([0-9]+).*$", "\\1", t)))
  }
  NA_real_
}


#' Parse one Sanders filename
#'
#' @param fn Basename, with or without .tsv.gz
#' @return One-row data.table
#' @export
parse_sanders_filename <- function(fn) {
  stem <- sub("\\.tsv(\\.gz)?$", "", fn)
  stem <- sub("_TCRB$", "", stem)
  sp <- split_sanders_id(stem)
  rest <- sp$rest

  out <- data.table(
    file = fn, patient = sp$patient, id_style = sp$id_style,
    sample_class = NA_character_, tissue = NA_character_,
    subset = NA_character_, timepoint = NA_real_,
    is_event_draw = FALSE, stimulated = NA, dated = FALSE
  )

  # ---- 1. DRTC, the alloreactive label --------------------------------------
  # Two suffix spellings: "-CD8-DRTCs" (NNR) and "-CD8-DRTC" (RNN, RNN-EV).
  m <- regmatches(rest, regexec("^(CD4|CD8)-DRTCs?$", rest))[[1]]
  if (length(m)) {
    out[, `:=`(sample_class = "MLR", tissue = "PBMC", subset = m[2],
               timepoint = 0, stimulated = TRUE)]
    return(out[])
  }

  # ---- 2. Everything else is tissue-timepoint -------------------------------
  tis <- NA_character_; tail <- rest
  for (pat in c("^Urine[-_ ]?[Pp]ellet", "^Urine", "^PBMC", "^[Kk]idney")) {
    if (grepl(pat, tail)) {
      tis <- switch(sub("^\\^", "", pat),
                    "Urine[-_ ]?[Pp]ellet" = "UrinePellet",
                    "Urine" = "Urine", "PBMC" = "PBMC", "[Kk]idney" = "Kidney")
      tail <- sub(pat, "", tail)
      break
    }
  }
  if (is.na(tis)) stop("Unknown Sanders tissue in: ", fn)
  tail <- sub("^-+", "", tail)

  # Event-triggered draw. Two independent markers, and for `for_cause` BOTH
  # spellings: the underscore-only version of this regex is the documented root
  # cause of three merged networks in the earlier phase of this project.
  # `at-Rejection` is a second marker the old filter never mentioned.
  if (grepl("for[_-]cause|at[_-]?Rejection", tail, ignore.case = TRUE)) {
    out[, `:=`(sample_class = "Bulk", tissue = tis, is_event_draw = TRUE,
               timepoint = NA_real_, stimulated = FALSE)]
    return(out[])
  }

  tp <- normalize_sanders_timepoint(tail)
  out[, dated := grepl("[0-9]{1,2}-[0-9]{2}$|[a-z]{3}-?[0-9]{1,2}-?[0-9]{2}$", tail,
                       ignore.case = TRUE)]
  if (is.na(tp)) {
    stop("Unparsed Sanders timepoint token '", tail, "' in ", fn,
         ". Add it to normalize_sanders_timepoint() deliberately.")
  }
  cls <- if (tis == "PBMC" && tp == 0) "Unstim" else "Bulk"
  out[, `:=`(sample_class = cls, tissue = tis, timepoint = tp,
             stimulated = FALSE)]
  out[]
}


#' Build the Sanders sample manifest
#'
#' @param data_dir Directory of .tsv.gz libraries
#' @param out_csv Optional output path
#' @param n_cores Workers
#' @return data.table manifest
#' @export
run_import_sanders <- function(data_dir, out_csv = NULL,
                               n_cores = max(1L, parallel::detectCores() - 1L)) {
  files <- list.files(data_dir, pattern = "\\.tsv(\\.gz)?$", full.names = TRUE)
  if (!length(files)) stop("No TSV files under ", data_dir)

  meta <- rbindlist(lapply(basename(files), parse_sanders_filename))
  if (nrow(meta) != length(files)) {
    stop("Sanders manifest has ", nrow(meta), " rows for ", length(files), " files")
  }
  if (anyNA(meta$sample_class)) {
    stop("Unassigned sample_class: ",
         paste(meta$file[is.na(meta$sample_class)], collapse = ", "))
  }

  depth <- summarise_many(files, n_cores = n_cores)
  man <- merge(meta, depth, by = "file", all.x = TRUE, sort = FALSE)
  man[, cohort := "Sanders_IA_2024"]
  man[, organ := "Kidney"]

  # Every DRTC patient must have exactly one unstimulated pre-transplant PBMC
  # to serve as the differential-abundance denominator.
  drtc <- unique(man[sample_class == "MLR", patient])
  den  <- man[sample_class == "Unstim", .N, by = patient]
  orphan <- setdiff(drtc, den$patient)
  if (length(orphan)) {
    stop("DRTC patients with no pre-transplant PBMC denominator: ",
         paste(orphan, collapse = ", "))
  }
  if (any(den[patient %in% drtc]$N > 1L)) {
    warning("Patients with more than one PreTx PBMC: ",
            paste(den[patient %in% drtc & N > 1L]$patient, collapse = ", "))
  }

  # Two libraries in one scheduled slot must never be silently combined.
  dup <- man[sample_class != "MLR" & !is_event_draw & !is.na(timepoint),
             .N, by = .(patient, tissue, timepoint)][N > 1L]
  if (nrow(dup)) {
    man[dup, on = .(patient, tissue, timepoint), slot_conflict := TRUE]
    man[is.na(slot_conflict), slot_conflict := FALSE]
    warning(nrow(dup), " scheduled slot(s) hold more than one library; flagged ",
            "slot_conflict, NOT merged:\n",
            paste(sprintf("  %s %s t=%s (n=%d)", dup$patient, dup$tissue,
                          dup$timepoint, dup$N), collapse = "\n"))
  } else {
    man[, slot_conflict := FALSE]
  }

  setorder(man, patient, sample_class, tissue, timepoint)
  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    fwrite(man, out_csv)
  }
  man[]
}
