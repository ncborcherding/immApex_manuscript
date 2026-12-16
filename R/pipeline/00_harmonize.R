# ==============================================================================
# PIPELINE STEP 00: CROSS-COHORT HARMONISATION
# ==============================================================================
#
# One reader for every Adaptive immunoSEQ export in this project. Three cohorts
# ship two different schemas and getting the template column wrong silently
# rescales every abundance-based analysis, which is the central confound of the
# alloreactivity work. So the mapping is asserted, not inferred.
#
#   Schema "v4b"    Sanders_IA_2024. 22 leading '#' comment lines. Template
#                   count is `count`; `copy` is raw reads and is NOT templates.
#                   Verified against Sanders_IA_2024_sample_overview.tsv:
#                   01R-PBMC-00PreTx sum(count) = 135662 = total_templates and
#                   productive sum(count) = 108174 = productive_templates.
#   Schema "export" Fu_2026, Savage_2020. No comment lines. Template count is
#                   `count (templates/reads)`.
#
# Both schemas agree on `aminoAcid`, `vGeneName`, `sequenceStatus` and the
# Adaptive gene naming (TCRBV01-01, ties as TCRBV03-01/03-02).
#
# Depends on: data.table
# Outputs: canonical per-sample clone tables
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------------------------
# SCHEMA DEFINITIONS
# ------------------------------------------------------------------------------

#' Canonical column names produced by read_adaptive()
ADAPTIVE_CANONICAL <- c("nt", "aa", "templates", "cdr3_len", "v_raw", "v_max",
                        "v_family", "j_max", "status")

#' Column mapping per schema. Names are canonical, values are on-disk.
ADAPTIVE_SCHEMAS <- list(
  v4b = c(
    nt        = "nucleotide",
    aa        = "aminoAcid",
    templates = "count",
    cdr3_len  = "cdr3Length",
    v_raw     = "vGeneName",
    v_max     = "vMaxResolved",
    v_family  = "vFamilyName",
    j_max     = "jMaxResolved",
    status    = "sequenceStatus"
  ),
  export = c(
    nt        = "nucleotide",
    aa        = "aminoAcid",
    templates = "count (templates/reads)",
    cdr3_len  = "cdr3Length",
    v_raw     = "vGeneName",
    v_max     = "vMaxResolved",
    v_family  = "vFamilyName",
    j_max     = "jMaxResolved",
    status    = "sequenceStatus"
  )
)


#' Detect which Adaptive schema a file uses
#'
#' Decided on the presence of the template column, which is the one that
#' differs and the one that matters. A file matching neither is an error rather
#' than a guess.
#'
#' @param header Character vector of on-disk column names
#' @return "v4b" or "export"
detect_adaptive_schema <- function(header) {
  if ("count (templates/reads)" %in% header) return("export")
  if ("count" %in% header && "copy" %in% header) return("v4b")
  stop("Unrecognised Adaptive schema. Header starts: ",
       paste(utils::head(header, 8), collapse = ", "))
}


#' Count leading '#' comment lines in a possibly gzipped file
#'
#' Sanders carries 22 metadata lines; the Fu and Savage exports carry none.
#'
#' @param path File path, optionally .gz
#' @param max_scan Give up after this many lines
#' @return Integer number of lines to skip
count_comment_lines <- function(path, max_scan = 200L) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  n <- 0L
  repeat {
    ln <- readLines(con, n = 1L, warn = FALSE)
    if (length(ln) == 0L) break
    if (!startsWith(ln, "#")) break
    n <- n + 1L
    if (n >= max_scan) stop("More than ", max_scan, " comment lines in ", path)
  }
  n
}


#' Read Adaptive metadata from the '#' header block
#'
#' Returns assay version, QC flag and template estimate where present. The
#' assay version matters: TCRB_v2 and TCRB_v4b call some V genes differently
#' and that difference is already logged as an artifact in this project
#' (TCRBV11-02). Carrying it on every sample makes it testable instead of
#' invisible.
#'
#' @param path File path
#' @return Named list, empty for schemas without a comment block
read_adaptive_meta <- function(path) {
  n <- count_comment_lines(path)
  if (n == 0L) return(list())
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  ln <- readLines(con, n = n, warn = FALSE)
  kv <- regmatches(ln, regexpr("^#([^=]+)=(.*)$", ln))
  keys <- sub("^#([^=]+)=.*$", "\\1", kv)
  vals <- sub("^#[^=]+=(.*)$", "\\1", kv)
  out <- as.list(vals)
  names(out) <- keys
  out
}


# ------------------------------------------------------------------------------
# GENE NAME NORMALISATION
# ------------------------------------------------------------------------------

#' Normalise an Adaptive gene call to a canonical gene-level string
#'
#' Adaptive writes TCRBV01-01, alleles as TCRBV01-01*01, and unresolved ties as
#' TCRBV03-01/03-02. This strips the allele, keeps the tie string intact as its
#' own level rather than silently picking the first member, and drops the
#' leading zeros so TCRBV01-01 becomes TRBV1-1.
#'
#' A tie is kept whole on purpose. Picking the first member would create
#' spurious agreement between two samples whose ties resolve differently, and
#' V-blocking is exactly where that would bite.
#'
#' @param x Character vector of Adaptive gene calls
#' @return Character vector, NA where the call was empty
normalize_adaptive_gene <- function(x) {
  x <- trimws(as.character(x))
  x[x == "" | x == "unresolved" | x == "NA"] <- NA_character_
  # drop allele suffix
  x <- sub("\\*[0-9]+$", "", x)
  # TCRBV -> TRBV, TCRBJ -> TRBJ, TCRBD -> TRBD
  x <- sub("^TCRB", "TRB", x)
  # strip leading zeros in each numeric field: TRBV01-01 -> TRBV1-1
  x <- gsub("(?<=[VDJ])0+(?=[0-9])", "", x, perl = TRUE)
  x <- gsub("(?<=-)0+(?=[0-9])", "", x, perl = TRUE)
  x <- gsub("(?<=/)0+(?=[0-9])", "", x, perl = TRUE)
  x
}


#' Resolve a usable V label with an explicit resolution level
#'
#' In Fu, 13.3 percent of productive rows (5,976 / 44,866 in the POD021 PBMC
#' sample) have an empty `vGeneName` because `vGeneNameTies` spans more than one
#' gene within a family, so `vMaxResolved` falls back to a family string like
#' TCRBV04. Dropping those rows loses real clones; blocking them alongside
#' resolved genes is wrong. Each row therefore carries the best available label
#' plus the level that label actually reached, and the construction sweep
#' decides what to do with each level rather than this function deciding.
#'
#' The level is read off the SHAPE of the resolved string, not off which column
#' supplied it. An Adaptive gene-level call always carries a dash (TCRBV04-02);
#' a family-level call never does. Trusting the source column instead labelled
#' those 5,976 rows "gene" and would have blocked TRBV4 against TRBV4-2.
#'
#' @param v_raw vGeneName column
#' @param v_max vMaxResolved column
#' @param v_family vFamilyName column
#' @return data.table with v_gene and v_level ("gene", "family", "none")
resolve_v_label <- function(v_raw, v_max, v_family) {
  g <- normalize_adaptive_gene(v_raw)
  m <- normalize_adaptive_gene(v_max)
  f <- normalize_adaptive_gene(v_family)
  lab <- fifelse(!is.na(g), g, fifelse(!is.na(m), m, f))
  is_gene <- !is.na(lab) & grepl("-", lab, fixed = TRUE)
  level <- fifelse(is.na(lab), "none", fifelse(is_gene, "gene", "family"))
  data.table(v_gene = lab, v_level = level)
}


# ------------------------------------------------------------------------------
# READER
# ------------------------------------------------------------------------------

#' Read one Adaptive file into canonical form
#'
#' @param path File path, optionally gzipped
#' @param productive_only Keep only sequenceStatus == "In"
#' @param collapse Collapse to unique (aa, v_gene) summing templates
#' @return data.table with aa, v_gene, v_level, j_gene, templates, cdr3_len
#' @export
read_adaptive <- function(path, productive_only = TRUE, collapse = TRUE) {
  skip <- count_comment_lines(path)

  # Read the header alone to pick the schema, then read ONLY the nine columns
  # this project uses. These exports carry 40+ columns and the deepest Fu
  # library holds 865k rows; reading all of them as character was the single
  # slowest step in the import.
  hdr <- names(fread(path, sep = "\t", skip = skip, nrows = 0L,
                     showProgress = FALSE))
  schema <- detect_adaptive_schema(hdr)
  map <- ADAPTIVE_SCHEMAS[[schema]]

  missing <- setdiff(unname(map), hdr)
  if (length(missing)) {
    stop("Schema '", schema, "' expects columns absent from ", basename(path),
         ": ", paste(missing, collapse = ", "))
  }

  out <- fread(path, sep = "\t", skip = skip, showProgress = FALSE,
               na.strings = c("", "NA"),
               select = unname(map),
               colClasses = list(character = setdiff(unname(map),
                                                     c(map[["templates"]], map[["cdr3_len"]])),
                                 numeric   = map[["templates"]],
                                 integer   = map[["cdr3_len"]]))
  setcolorder(out, unname(map))
  setnames(out, names(map))

  if (productive_only) out <- out[status == "In"]

  # An empty or stop-containing CDR3 cannot take part in a sequence network.
  out <- out[!is.na(aa) & aa != "" & !grepl("[*_]", aa)]
  out <- out[!is.na(templates) & templates > 0]

  out <- cbind(out, resolve_v_label(out$v_raw, out$v_max, out$v_family))
  out[, j_gene := normalize_adaptive_gene(j_max)]

  keep <- c("aa", "v_gene", "v_level", "j_gene", "templates", "cdr3_len", "nt")
  out <- out[, ..keep]

  if (collapse) {
    out <- out[, .(templates = sum(templates),
                   cdr3_len  = cdr3_len[1L],
                   n_nt      = .N),
               by = .(aa, v_gene, v_level, j_gene)]
  }

  setattr(out, "schema", schema)
  setattr(out, "source_file", path)
  out[]
}


#' Summarise a sample without holding its clone table
#'
#' @param path File path
#' @return One-row data.table of depth and composition
#' @export
summarise_adaptive <- function(path) {
  d <- read_adaptive(path, productive_only = TRUE, collapse = TRUE)
  meta <- read_adaptive_meta(path)
  data.table(
    file            = basename(path),
    path            = path,
    schema          = attr(d, "schema"),
    analysis_version = if (!is.null(meta$analysisVersion)) meta$analysisVersion else NA_character_,
    qc_flag         = if (!is.null(meta$qc_flags)) meta$qc_flags else NA_character_,
    n_clones        = nrow(d),
    n_templates     = sum(d$templates),
    max_freq        = if (nrow(d)) max(d$templates) / sum(d$templates) else NA_real_,
    frac_v_gene     = if (nrow(d)) mean(d$v_level == "gene") else NA_real_,
    median_cdr3_len = if (nrow(d)) stats::median(d$cdr3_len) else NA_real_
  )
}


# ------------------------------------------------------------------------------
# RAREFACTION
# ------------------------------------------------------------------------------

#' Rarefy a clone table to a fixed template floor, without replacement
#'
#' Rarefaction is the one harmonisation move that reliably removed the depth
#' confound in the earlier phase of this project, taking the node-count
#' coefficient of variation from 0.775 to 0.225. It is done without replacement
#' because sampling with replacement inflates singletons and so inflates exactly
#' the sparse periphery the network metrics read.
#'
#' @param d Clone table from read_adaptive()
#' @param floor Template floor
#' @param seed RNG seed, applied locally without touching the global stream
#' @return Rarefied clone table, or NULL if the sample is below the floor
#' @export
rarefy_clones <- function(d, floor, seed = 1L) {
  total <- sum(d$templates)
  if (total < floor) return(NULL)
  if (total == floor) return(copy(d))

  old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit({
    if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)

  # Draw `floor` templates without replacement from the multiset of clones.
  idx  <- rep.int(seq_len(nrow(d)), times = as.integer(d$templates))
  take <- sample.int(length(idx), size = floor, replace = FALSE)
  tab  <- tabulate(idx[take], nbins = nrow(d))

  out <- copy(d)
  out[, templates := tab]
  out <- out[templates > 0]
  out[]
}


#' Summarise many Adaptive files, in parallel where available
#'
#' Kept here rather than in each cohort's importer so every cohort pays the
#' same cost and reports the same columns.
#'
#' @param paths Character vector of file paths
#' @param n_cores Worker count; 1 forces serial
#' @return data.table, one row per file
#' @export
summarise_many <- function(paths, n_cores = max(1L, parallel::detectCores() - 1L)) {
  f <- function(p) tryCatch(summarise_adaptive(p),
                            error = function(e) {
                              data.table(file = basename(p), path = p,
                                         schema = NA_character_,
                                         error = conditionMessage(e))
                            })
  res <- if (n_cores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(paths, f, mc.cores = n_cores)
  } else {
    lapply(paths, f)
  }
  out <- rbindlist(res, fill = TRUE)
  if ("error" %in% names(out) && any(!is.na(out$error))) {
    stop("Failed to read ", sum(!is.na(out$error)), " file(s):\n",
         paste(out[!is.na(error), paste0("  ", file, ": ", error)], collapse = "\n"))
  }
  out[]
}
