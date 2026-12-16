# ==============================================================================
# PIPELINE STEP 01c: FU 2026 LUNG TRANSPLANT IMPORT
# ==============================================================================
#
# Jiao/Fu et al., Am J Transplant 26(2026):2524-2535. 13 lung transplant
# recipients, 201 TCRB libraries. The cohort is here for one reason: it carries
# CFSE-MLR alloreactive labels in BOTH directions, with a matched unstimulated
# control from the same lymph node, in the same patient, on the same run.
#
#   HVG_MLR_R{4,8}L_LLN   recipient T cells proliferating against donor
#                         (host-versus-graft), CFSE-low, CD4 or CD8
#   GVH_MLR_D{4,8}L_LLN   donor T cells proliferating against recipient
#                         (graft-versus-host), CFSE-low
#   {R,D}{4,8}U_LLN       the matched UNSTIMULATED population, same LLN, same
#                         sort gate. This is the denominator and the control.
#
# A note on the filename grammar, which is exhaustively enumerated below rather
# than pattern-guessed. The earlier phase of this project lost three samples to
# a regex that matched "for_cause" but not "for-cause", so parse_fu_filename()
# asserts that every token it meets is one it knows, and run_import_fu()
# asserts that every file on disk produced a manifest row.
#
# Depends on: R/pipeline/00_harmonize.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------------------------
# CONTROLLED VOCABULARY
# ------------------------------------------------------------------------------

#' Compartment tokens seen in Fu filenames, mapped to canonical names.
#' Every distinct token in the 201 files is listed. An unlisted token is an
#' error, not a fallthrough.
FU_COMPARTMENTS <- c(
  "PBMC"              = "PBMC",
  "BAL"               = "BAL",
  "BW"                = "BW",
  "BAL+BW"            = "BAL_BW",
  "TBBx_FFPE"         = "TBBx",
  "Lung_Bx_FFPE"      = "LungBx",
  "Liver_Bx_FFPE"     = "LiverBx",
  "spleen"            = "Spleen",
  "LLN"               = "LLN",
  "Lung"              = "Lung",
  "Lung_piece"        = "Lung",
  "Lung_post_percoll" = "Lung",
  "Lung_dry_pc"       = "Lung",
  "Lung_dry_pc_resend" = "Lung",
  "Lung_snip_cells"   = "Lung"
)

#' Tissue-origin prefixes. Donor and Recipient tissue at POD0 are the
#' pre-transplant anchors; an absent prefix means a post-transplant sample of
#' mixed chimeric origin.
FU_ORIGINS <- c("D" = "Donor", "R" = "Recipient",
                "Donor" = "Donor", "Recipient" = "Recipient")


# ------------------------------------------------------------------------------
# FILENAME PARSER
# ------------------------------------------------------------------------------

#' Parse one Fu filename into structured metadata
#'
#' @param fn Basename, with or without .tsv
#' @return One-row data.table
#' @export
parse_fu_filename <- function(fn) {
  stem <- sub("\\.tsv$", "", fn)
  stem <- sub("_TCRB$", "", stem)

  # Patient block. "Pt1_and_Pt2" is a donor library shared by two recipients
  # who received lungs from one donor; it is pooled and must not be treated as
  # belonging to either patient alone.
  m <- regmatches(stem, regexec("^(Pt[0-9]+(?:_and_Pt[0-9]+)?)_lung_Tx_(.*)$", stem))[[1]]
  if (length(m) == 0L) stop("Unparseable Fu filename: ", fn)
  pt_block <- m[2]
  rest     <- m[3]

  patients <- unlist(strsplit(pt_block, "_and_", fixed = TRUE))
  pooled   <- length(patients) > 1L

  out <- data.table(
    file       = fn,
    patient    = patients[1],
    patient_all = paste(patients, collapse = "|"),
    pooled     = pooled,
    sample_class = NA_character_,
    pod        = NA_integer_,
    compartment = NA_character_,
    origin     = NA_character_,
    subset     = NA_character_,
    allo_direction = NA_character_,
    stimulated = NA,
    redo       = grepl("_redo$|_resend$", rest)
  )
  rest <- sub("_redo$", "", rest)

  # ---- 1. MLR, the alloreactive label ----------------------------------------
  # GVH_MLR_D8L_LLN : donor CD8 lymphocytes responding to recipient
  # HVG_MLR_R4L_LLN : recipient CD4 lymphocytes responding to donor
  mm <- regmatches(rest, regexec("^(GVH|HVG)_MLR_([DR])([48])L_(LLN)$", rest))[[1]]
  if (length(mm)) {
    out[, `:=`(sample_class = "MLR",
               allo_direction = mm[2],
               origin      = FU_ORIGINS[[mm[3]]],
               subset      = paste0("CD", mm[4]),
               compartment = FU_COMPARTMENTS[[mm[5]]],
               stimulated  = TRUE)]
    return(out[])
  }

  # ---- 2. Unstimulated sorted control ----------------------------------------
  # D4U_LLN, R8U_LLN, and the POD0 PBMC variants R4U_PBMC / R8U_PBMC.
  mm <- regmatches(rest, regexec("^(?:POD([0-9]+)_)?([DR])([48])U_(LLN|PBMC)$", rest))[[1]]
  if (length(mm)) {
    out[, `:=`(sample_class = "Unstim",
               pod         = if (nzchar(mm[2])) as.integer(mm[2]) else NA_integer_,
               origin      = FU_ORIGINS[[mm[3]]],
               subset      = paste0("CD", mm[4]),
               compartment = FU_COMPARTMENTS[[mm[5]]],
               stimulated  = FALSE)]
    return(out[])
  }

  # ---- 3. Bulk sample at a postoperative day ---------------------------------
  # POD0 samples prefixed D_/R_/Donor_/Recipient_ are the transplant-day tissue
  # anchors. Everything else is a post-transplant bulk library.
  mm <- regmatches(rest, regexec("^POD([0-9]+)_(.*)$", rest))[[1]]
  if (length(mm)) {
    pod  <- as.integer(mm[2])
    tail <- mm[3]
    org  <- NA_character_
    om <- regmatches(tail, regexec("^(D|R|Donor|Recipient)_(.*)$", tail))[[1]]
    if (length(om)) {
      org  <- FU_ORIGINS[[om[2]]]
      tail <- om[3]
    }
    if (!tail %in% names(FU_COMPARTMENTS)) {
      stop("Unknown Fu compartment token '", tail, "' in ", fn,
           ". Add it to FU_COMPARTMENTS deliberately.")
    }
    out[, `:=`(sample_class = "Bulk",
               pod         = pod,
               origin      = org,
               compartment = FU_COMPARTMENTS[[tail]],
               stimulated  = FALSE)]
    return(out[])
  }

  stop("Unparseable Fu sample token '", rest, "' in ", fn)
}


# ------------------------------------------------------------------------------
# IMPORT
# ------------------------------------------------------------------------------

#' Build the Fu sample manifest
#'
#' @param data_dir Directory holding the sampleExport TSVs
#' @param out_csv Optional path to write the manifest
#' @return data.table manifest, one row per file, with depth
#' @export
run_import_fu <- function(data_dir, out_csv = NULL, n_cores = max(1L, parallel::detectCores() - 1L)) {
  files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)
  if (!length(files)) stop("No TSV files under ", data_dir)

  meta <- rbindlist(lapply(basename(files), parse_fu_filename))

  # Coverage assertion: every file on disk produced exactly one row.
  if (nrow(meta) != length(files)) {
    stop("Fu manifest has ", nrow(meta), " rows for ", length(files), " files")
  }
  if (anyNA(meta$sample_class)) {
    stop("Fu files with unassigned sample_class: ",
         paste(meta$file[is.na(meta$sample_class)], collapse = ", "))
  }

  depth <- summarise_many(files, n_cores = n_cores)
  man <- merge(meta, depth, by = "file", all.x = TRUE, sort = FALSE)
  man[, cohort := "Fu_2026"]
  man[, organ := "Lung"]

  setorder(man, patient, sample_class, pod, compartment)
  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    fwrite(man, out_csv)
  }
  man[]
}
