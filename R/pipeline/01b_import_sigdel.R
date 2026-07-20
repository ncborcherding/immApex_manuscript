# ==============================================================================
# PIPELINE STEP 01b: SIGDEL 2022 EXTERNAL VALIDATION COHORT IMPORT
# ==============================================================================
#
# This module handles the second Adaptive-platform cohort used for external
# validation. It is kept separate from 01_import.R because:
#   - the files are an immunoSEQ v2 export (no header block, different column
#     names) whereas the primary cohort is v4
#   - there is one sample per patient-timepoint, no tissue stratification, and
#     no DRTC or HLA data
#   - outputs go to a separate directory tree so the primary cohort's cached
#     objects cannot be perturbed
#
# Repertoire cleaning is delegated to standardize_repertoire() in 01_import.R so
# both cohorts receive provably identical V/J standardization and CDR3 filters.
#
# Depends on: R/core/utils.R, R/pipeline/01_import.R, R/pipeline/02_networks.R
# Inputs: data/Sigdel2022/immuneAccessExport_*/ *.tsv
# Outputs: Sigdel metadata table, processed repertoires, network .rds files
#
# ==============================================================================

# ==============================================================================
# METADATA
# ==============================================================================

#' Parse Sigdel2022 sample metadata from filenames
#'
#' Filenames follow {GROUP}_{NNN}_{SAMPLE}_TCRB.tsv, e.g. "AR_001_D0_TCRB.tsv"
#' or "AR_008_6M_Clot_TCRbv4_TCRB.tsv". GROUP is AR (acute rejection) or STA
#' (stable). SAMPLE is either a timepoint (D0, 6M, 3M) or the token "AR",
#' denoting a draw taken at the time of the rejection episode.
#'
#' @param cfg Sigdel configuration from load_config()
#' @param file_paths Character vector of .tsv paths
#' @return Tibble of per-sample metadata
parse_sigdel_metadata <- function(cfg, file_paths) {
  group_map <- cfg$labels$group_map

  meta <- tibble(
    file_path = file_paths,
    file_name = basename(file_paths)
  ) %>%
    mutate(
      base       = str_remove(file_name, "_TCRB\\.tsv$"),
      group      = str_extract(base, "^[A-Z]+"),
      patient_no = str_extract(base, "(?<=_)\\d+(?=_)"),
      sample_id  = paste(group, patient_no, sep = "_"),
      # Everything after {GROUP}_{NNN}_ is the sample/timepoint token
      sample_tag = str_remove(base, "^[A-Z]+_\\d+_"),

      # "Clot" marks a clotted whole-blood prep rather than the standard draw.
      # Retained as a covariate rather than folded into tissue, since the prep
      # difference is a plausible technical confounder on network size.
      prep = if_else(str_detect(sample_tag, "Clot"), "clot", "standard"),

      # Draw taken at the rejection episode, not a scheduled timepoint
      is_rejection_draw = sample_tag == "AR",

      timepoint = case_when(
        sample_tag == "D0"                    ~ 0,
        str_detect(sample_tag, "^\\d+M")      ~ as.numeric(str_extract(sample_tag, "^\\d+")),
        TRUE                                  ~ NA_real_
      ),

      # NOTE: sample type is recorded as "Blood" pending confirmation of whether
      # the D0/6M draws are PBMC. Do not silently equate with the Sanders PBMC
      # stratum until that is confirmed.
      tissue = "Blood",

      outcome      = unname(unlist(group_map)[group]),
      label_source = cfg$labels$source
    ) %>%
    select(file_name, file_path, sample_id, group, sample_tag, timepoint,
           prep, is_rejection_draw, tissue, outcome, label_source)

  unmapped <- meta %>% filter(is.na(outcome))
  if (nrow(unmapped) > 0) {
    log_warning(sprintf("Sigdel: %d files with unmapped group: %s",
                        nrow(unmapped),
                        paste(unique(unmapped$group), collapse = ", ")))
  }

  meta
}

# ==============================================================================
# REPERTOIRE READING
# ==============================================================================

#' Read a single Sigdel2022 (immunoSEQ v2) repertoire file
#'
#' Normalizes the v2 column names onto the schema expected by
#' standardize_repertoire(), then applies the shared cleaning.
#'
#' @param file_path Path to a .tsv file
#' @param cfg Sigdel configuration
#' @return Cleaned repertoire tibble, or NULL on failure
read_sigdel_file <- function(file_path, cfg) {
  skip_n <- cfg$cohort$header_lines %||% 0

  rep_data <- suppressWarnings(
    readr::read_tsv(file_path, show_col_types = FALSE, skip = skip_n,
                    progress = FALSE)
  )
  rep_data <- janitor::clean_names(rep_data)

  # v2 uses `aminoAcid` -> amino_acid after cleaning; guard anyway
  if (!"amino_acid" %in% colnames(rep_data)) {
    for (col in c("aminoacid", "cdr3_aa", "cdr3_amino_acid", "junction_aa", "cdr3aa")) {
      if (col %in% colnames(rep_data)) {
        rep_data <- rep_data %>% rename(amino_acid = !!sym(col))
        break
      }
    }
  }
  if (!"amino_acid" %in% colnames(rep_data)) {
    log_warning(sprintf("Sigdel: no CDR3 column in %s", basename(file_path)))
    return(NULL)
  }

  # v2 count column: "count (templates/reads)" -> count_templates_reads
  if (!"count" %in% colnames(rep_data)) {
    count_cols <- c("count_templates_reads", "count_reads",
                    "estimated_number_genomes", "reads")
    hit <- intersect(count_cols, colnames(rep_data))
    rep_data$count <- if (length(hit) > 0) rep_data[[hit[1]]] else 1
  }

  # Restrict to productive rearrangements. The v4 path relies on the CDR3
  # character filters in standardize_repertoire(); v2 carries an explicit call,
  # so use it when present for a cleaner filter.
  if ("sequence_status" %in% colnames(rep_data)) {
    rep_data <- rep_data %>% filter(sequence_status == "In")
  }

  standardize_repertoire(rep_data)
}

# ==============================================================================
# MAIN ENTRY POINT
# ==============================================================================

#' Import the Sigdel2022 cohort and build its networks
#'
#' Processes each file independently and streams results to disk. Repertoires
#' are not held in memory simultaneously, since the cohort is ~22M rows.
#'
#' @param cfg Sigdel configuration from load_config("config/config_sigdel.yml")
#' @param force Rebuild networks that already exist
#' @param limit Optional integer, process only the first N files (for testing)
#' @return Tibble of per-sample metadata joined to network build results
#' @export
run_sigdel_networks <- function(cfg, force = FALSE, limit = NULL) {
  log_message("STEP 01b: SIGDEL 2022 COHORT IMPORT AND NETWORKS")
  log_message("═══════════════════════════════════════════════════════")

  processed_dir <- file.path(cfg$paths$processed_dir, "Processed")
  network_dir   <- file.path(cfg$paths$processed_dir, "Networks")
  summary_dir   <- cfg$paths$summary_dir
  for (d in c(processed_dir, network_dir, summary_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  # --- Discover and describe the cohort -------------------------------------
  all_files <- list.files(cfg$paths$data_dir, pattern = "\\.tsv$", full.names = TRUE)
  for (pattern in (cfg$filters$exclude_patterns %||% character(0))) {
    all_files <- all_files[!grepl(pattern, all_files, ignore.case = TRUE)]
  }
  log_message(sprintf("[1/3] Found %d repertoire files", length(all_files)))

  meta <- parse_sigdel_metadata(cfg, all_files)
  log_message(sprintf("  %d patients (%s)",
                      n_distinct(meta$sample_id),
                      paste(sprintf("%s: %d", names(table(meta$group)),
                                    tapply(meta$sample_id, meta$group,
                                           function(x) length(unique(x)))),
                            collapse = ", ")))

  write_csv(meta, file.path(summary_dir, "sigdel_sample_metadata.csv"))
  saveRDS(meta, file.path(cfg$paths$processed_dir, "sigdel_metadata.rds"))

  if (!is.null(limit)) {
    meta <- head(meta, limit)
    log_message(sprintf("  LIMIT set: processing first %d files only", nrow(meta)))
  }

  # --- Build one network per sample -----------------------------------------
  log_message("[2/3] Processing repertoires and building networks...")

  meta$network_file <- file.path(
    network_dir, paste0(meta$file_name %>% str_remove("_TCRB\\.tsv$"), "_Network.rds")
  )
  meta$processed_file <- file.path(
    processed_dir, paste0(meta$file_name %>% str_remove("\\.tsv$"), ".rds")
  )

  results <- vector("list", nrow(meta))

  for (i in seq_len(nrow(meta))) {
    row <- meta[i, ]
    log_progress(i, nrow(meta), row$file_name)

    if (!force && file.exists(row$network_file)) {
      results[[i]] <- tibble(file_name = row$file_name, status = "cached",
                             n_clones = NA_integer_, n_nodes = NA_integer_,
                             n_edges = NA_integer_, seconds = NA_real_)
      next
    }

    t0 <- Sys.time()
    res <- tryCatch({
      rep_data <- read_sigdel_file(row$file_path, cfg)

      if (is.null(rep_data) || nrow(rep_data) < cfg$filters$min_clones) {
        tibble(file_name = row$file_name, status = "too_few_clones",
               n_clones = if (is.null(rep_data)) 0L else nrow(rep_data),
               n_nodes = NA_integer_, n_edges = NA_integer_, seconds = NA_real_)
      } else {
        saveRDS(rep_data, row$processed_file)

        edges <- immApex::buildNetwork(
          input.data = rep_data,
          seq_col    = "amino_acid",
          v_col      = "v",
          filter.v   = cfg$network$filter_v_gene,
          normalize  = cfg$network$distance_normalization,
          ids        = rep_data$amino_acid,
          threshold  = cfg$network$distance_threshold
        )

        if (is.null(edges) || nrow(edges) == 0) {
          tibble(file_name = row$file_name, status = "no_edges",
                 n_clones = nrow(rep_data), n_nodes = 0L, n_edges = 0L,
                 seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
        } else {
          # edge_keys are deliberately NOT stored: they nearly double the on-disk
          # size (12 MB vs 7 MB per network) and are a one-line recompute via
          # paste(pmin(from, to), pmax(from, to), sep = "-").
          #
          # node_meta carries count and frequency so that node-level clonal
          # abundance is available for the clonal-expansion adjustment without
          # having to re-read the repertoire.
          network <- list(
            edges     = edges,
            node_meta = rep_data %>%
              distinct(amino_acid, v, .keep_all = TRUE) %>%
              select(any_of(c("amino_acid", "v", "count", "frequency", "cdr3_length"))),
            metadata  = row
          )
          saveRDS(network, row$network_file)

          tibble(file_name = row$file_name, status = "built",
                 n_clones = nrow(rep_data),
                 n_nodes  = n_distinct(c(edges$from, edges$to)),
                 n_edges  = nrow(edges),
                 seconds  = as.numeric(difftime(Sys.time(), t0, units = "secs")))
        }
      }
    }, error = function(e) {
      log_warning(sprintf("Sigdel: failed on %s: %s", row$file_name, e$message))
      tibble(file_name = row$file_name, status = paste0("error: ", e$message),
             n_clones = NA_integer_, n_nodes = NA_integer_,
             n_edges = NA_integer_, seconds = NA_real_)
    })

    results[[i]] <- res
  }

  build_log <- bind_rows(results)

  # --- Summarize -------------------------------------------------------------
  log_message("[3/3] Writing build log...")
  out <- meta %>% left_join(build_log, by = "file_name")
  write_csv(out, file.path(summary_dir, "sigdel_network_build_log.csv"))

  log_message("═══════════════════════════════════════════════════════")
  log_message("SIGDEL IMPORT SUMMARY")
  for (s in names(table(build_log$status))) {
    log_message(sprintf("  %-16s %d", s, sum(build_log$status == s)))
  }
  log_message(sprintf("  Patients: %d | Files: %d",
                      n_distinct(meta$sample_id), nrow(meta)))
  log_message("═══════════════════════════════════════════════════════")

  out
}
