# ==============================================================================
# PIPELINE STEP 01d: SAVAGE 2020 LIVER TRANSPLANT IMPORT
# ==============================================================================
#
# Savage et al., Am J Transplant 2020;20:538-545. ITN030ST, 8 liver transplant
# recipients randomised to immunosuppression withdrawal, 84 TCRB libraries.
#
# This cohort earns its place on one feature the other two lack: a matched
# THIRD-PARTY MLR from the same patient, same sort, same run. Donor-reactive
# clones can only be read against it. A change seen in both arms is repertoire
# turnover; a change seen only in the donor arm is alloreactivity. Savage used
# exactly that contrast and this import preserves it.
#
#   donorMLR_{CD4,CD8}       recipient T cells vs donor,    CFSE-low
#   3rdpartyMLR_{CD4,CD8}    recipient T cells vs HLA-mismatched third party
#   preTx_{CD4,CD8}          unstimulated pre-transplant, the denominator
#   {n}m_{CD4,CD8}           unstimulated circulating PBMC at n months
#
# Label definition from the paper, reproduced in R/core/labels_allo.R: a clone
# is donor-reactive if it is >= 5-fold expanded in the CFSE-low sample relative
# to the pre-transplant unstimulated sample AND reaches >= 0.01% frequency in
# the CFSE-low sample.
#
# Depends on: R/pipeline/00_harmonize.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Tolerance outcome, Savage Table S1. Tolerant means complete withdrawal
#' sustained >= 1 year without allograft dysfunction.
SAVAGE_TOLERANT    <- c("206", "186", "159")
SAVAGE_NONTOLERANT <- c("129", "166", "222", "036", "176")
SAVAGE_HCV         <- c("129", "166", "186")


#' Parse one Savage filename
#'
#' @param fn Basename, with or without .tsv
#' @return One-row data.table
#' @export
parse_savage_filename <- function(fn) {
  stem <- sub("\\.tsv$", "", fn)

  m <- regmatches(stem, regexec("^ITN030ST_([0-9]{3})_(.+)_(CD4|CD8)(_run2)?$", stem))[[1]]
  if (length(m) == 0L) stop("Unparseable Savage filename: ", fn)

  subject <- m[2]
  token   <- m[3]
  subset  <- m[4]
  run     <- if (nzchar(m[5])) 2L else 1L

  out <- data.table(
    file = fn, subject = subject, subset = subset, run = run,
    sample_class = NA_character_, month = NA_real_,
    mlr_target = NA_character_, stimulated = NA
  )

  if (token == "preTx") {
    out[, `:=`(sample_class = "Unstim", month = 0, stimulated = FALSE)]
  } else if (token == "donorMLR") {
    out[, `:=`(sample_class = "MLR", mlr_target = "Donor", stimulated = TRUE)]
  } else if (token == "3rdpartyMLR") {
    out[, `:=`(sample_class = "MLR", mlr_target = "ThirdParty", stimulated = TRUE)]
  } else if (grepl("^[0-9]+m$", token)) {
    # "036m" is 36 months, not 0.36. Leading zeros are cosmetic in this export.
    out[, `:=`(sample_class = "Unstim",
               month = as.numeric(sub("m$", "", token)),
               stimulated = FALSE)]
  } else {
    stop("Unknown Savage token '", token, "' in ", fn,
         ". Add it to parse_savage_filename() deliberately.")
  }
  out[]
}


#' Build the Savage sample manifest
#'
#' RESEQUENCED LIBRARIES ARE SUMMED, not deduplicated. Savage's methods do not
#' state a merge rule, so this was read off their own Supplementary Table S3
#' instead of guessed. All five `_run2` pairs reproduce the published template
#' count exactly when the two runs are ADDED and never when the deeper run is
#' taken alone:
#'
#'   129 pre-Tx CD4   100,578 + 27,027 = 127,605   published 127,605
#'   129 pre-Tx CD8    50,076 + 14,092 =  64,168   published  64,168
#'   176 donor CD4      2,075 +    277 =   2,352   published   2,352
#'   176 donor CD8      1,017 +    142 =   1,159   published   1,159
#'   222 46 mo CD8     36,556 + 12,581 =  49,137   published  49,137
#'
#' Rows therefore carry a `merge_group`, and read_savage_sample() sums every
#' run in a group. With that fix, 79 of 79 matchable libraries reconcile to
#' Supplementary Table S3 exactly.
#'
#' ONE MISLABELLED FILE. `ITN030ST_159_32m_CD4.tsv` holds the CD8 library.
#' Its 90,791 templates match the published 32-month CD8 count exactly, the
#' published CD4 count for that visit is 209,309, and no `_32m_CD8` file was
#' deposited. So subject 159's 32-month CD4 library is missing from the public
#' export and the file that bears its name is the CD8 one. The row is marked
#' `subset_suspect` and set `use = FALSE`; `subset_published` records what the
#' evidence says it is, so the call can be revisited without re-deriving it.
#'
#' @param data_dir Directory holding the sampleExport TSVs
#' @param out_csv Optional path to write the manifest
#' @return data.table manifest
#' @export
run_import_savage <- function(data_dir, out_csv = NULL, n_cores = max(1L, parallel::detectCores() - 1L)) {
  files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)
  if (!length(files)) stop("No TSV files under ", data_dir)

  meta <- rbindlist(lapply(basename(files), parse_savage_filename))
  if (nrow(meta) != length(files)) {
    stop("Savage manifest has ", nrow(meta), " rows for ", length(files), " files")
  }
  if (anyNA(meta$sample_class)) {
    stop("Savage files with unassigned sample_class: ",
         paste(meta$file[is.na(meta$sample_class)], collapse = ", "))
  }

  depth <- summarise_many(files, n_cores = n_cores)
  man <- merge(meta, depth, by = "file", all.x = TRUE, sort = FALSE)

  man[, cohort := "Savage_2020"]
  man[, organ := "Liver"]
  man[, tolerant := fifelse(subject %in% SAVAGE_TOLERANT, TRUE,
                     fifelse(subject %in% SAVAGE_NONTOLERANT, FALSE, NA))]
  man[, hcv := subject %in% SAVAGE_HCV]

  # Resequencing runs form a merge group and are SUMMED at read time.
  man[, merge_group := paste(subject, sample_class, mlr_target, month, subset, sep = "|")]
  man[, n_runs := .N, by = merge_group]
  man[, use := TRUE]
  if (any(man$n_runs > 1L)) {
    message("Savage: ", uniqueN(man[n_runs > 1L]$merge_group),
            " resequenced group(s); runs are summed by read_savage_sample()")
  }

  # Documented data defect, see the function header.
  man[, subset_suspect := FALSE]
  man[, subset_published := NA_character_]
  bad <- man$file == "ITN030ST_159_32m_CD4.tsv"
  if (any(bad)) {
    man[bad, `:=`(subset_suspect = TRUE, subset_published = "CD8", use = FALSE)]
    message("Savage: ITN030ST_159_32m_CD4.tsv holds the CD8 library ",
            "(90,791 templates == published CD8); excluded, use=FALSE")
  }

  setorder(man, subject, sample_class, month, subset, run)
  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    fwrite(man, out_csv)
  }
  man[]
}


#' Read one Savage sample, summing its resequencing runs
#'
#' Savage report the SUM of resequencing runs (see run_import_savage()), so a
#' sample is its whole merge group, not its deepest library.
#'
#' @param man Savage manifest
#' @param group A `merge_group` value
#' @param key Columns defining clone identity
#' @return Clone table, templates summed across runs
#' @export
read_savage_sample <- function(man, group, key = c("aa", "v_gene")) {
  rows <- man[merge_group == group & use == TRUE]
  if (!nrow(rows)) return(NULL)
  d <- rbindlist(lapply(rows$path, read_adaptive))
  cols <- c(key, "cdr3_len", "j_gene", "v_level")
  d[, .(templates = sum(templates), cdr3_len = cdr3_len[1L],
        j_gene = j_gene[1L], v_level = v_level[1L]), by = key]
}
