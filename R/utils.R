suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(purrr)
  library(readr)
  library(data.table) # fast I/O
  library(rlang)
  library(tidyr)
  library(glue)
  library(igraph)
  library(viridis)
  library(ggplot2)
  library(immApex)
})


# ---- Logging ---------------------------------------------------------------
log_message <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste0(..., collapse = ""))
  message(msg)
}


# ---- Robust, fast TSV(.gz) reader ----------------------------------------
read_repertoire_tsv <- function(path) {
  # fread handles gz automatically; returns data.table
  dt <- data.table::fread(path, sep = "\t", showProgress = FALSE)
  as_tibble(dt)
}


# ---- Small helpers used throughout ---------------------------------------
collapse_unique <- function(x) {
  x <- unique(na.omit(x)); if (length(x) == 0) return(NA_character_)
  paste(x, collapse = "; ")
}


collapse_one <- function(x) {
  ux <- unique(na.omit(x))
  if (length(ux) == 0) return(NA_character_)
  if (length(ux) == 1) return(ux)
  paste0(ux[1], ";+") # mark ambiguity succinctly
}


summarise_cell_subset <- function(x) {
  u <- sort(unique(na.omit(unlist(x))))
  if (!length(u)) return(NA_character_)
  if (length(u) == 1) return(u)
  "Mixed"
}


summarise_tissue <- function(x) {
  u <- sort(unique(na.omit(unlist(x))))
  if (!length(u)) return(NA_character_)
  if (length(u) == 1) return(u)
  "Mixed"
}

# convert the raw time-point label to months (numeric)
to_months <- function(tp) {
  case_when(
    str_detect(tp, regex("^00?PreTx$", ignore_case = TRUE)) ~ 0,
    str_detect(tp, regex("^PreTx$",   ignore_case = TRUE))  ~ 0,
    str_detect(tp, "3-?Month")                              ~ 3,
    str_detect(tp, "3M")                                    ~ 3,
    str_detect(tp, "06?-?Month")                            ~ 6,
    str_detect(tp, "6-?Month")                              ~ 6,
    str_detect(tp, "6M")                                    ~ 6,
    str_detect(tp, "12-?Month")                             ~ 12,
    str_detect(tp, "12-?month")                             ~ 12,
    str_detect(tp, "12M")                                   ~ 12,
    TRUE                                                    ~ NA_real_
  )
}

# function to clean and process each file
process_repertoire_file <- function(path) {
  read_delim(path, delim = "\t", skip = 22, show_col_types = FALSE) %>%
    filter(sequenceStatus == "In", locus == "TCRB") %>% 
    mutate(
      v = if_else(is.na(vGeneName), vGeneNameTies, vGeneName),
      j = if_else(is.na(jGeneName), jGeneNameTies, jGeneName)
    ) %>%
    mutate(
      v = str_split(v, ",") %>%
        lapply(function(genes) {
          base_genes <- str_replace_all(genes, "TCRBV", "TRBV")
          base_genes <- str_extract(base_genes, "TRBV[0-9]{2}")
          base_genes <- str_replace(base_genes, "TRBV0([1-9])", "TRBV\\1")
          paste(unique(base_genes), collapse = ",")
        }) %>%
        unlist(),
      j = str_split(j, ",") %>%
        lapply(function(genes) {
          base_genes <- str_replace_all(genes, "TCRBJ", "TRBJ")
          base_genes <- str_extract(base_genes, "TRBJ[0-9]{2}")
          base_genes <- str_replace(base_genes, "TRBJ0([1-9])", "TRBJ\\1")
          paste(unique(base_genes), collapse = ",")
        }) %>%
        unlist()
    ) %>%
    filter(nchar(aminoAcid) >= 5 & nchar(aminoAcid) <= 30) %>%
    select(nucleotide, aminoAcid, v, j, copy, copyNormalized, count)
}

collapse_unique <- function(x) {
  out <- sort(unique(na.omit(x)))
  paste(out, collapse = ", ")
}

# Basic theme for ggplot modified from plotthis R package
.dmrTheme <- function(aspect.ratio = NULL, base_size = 12, font_family = NULL, ...) {
  text_size_scale <- base_size / 12
  args1 <- list(
    aspect.ratio = aspect.ratio,
    text = element_text(size = 12 * text_size_scale, family = font_family, color = "black"),
    plot.title = element_text(size = 14 * text_size_scale, family = font_family, colour = "black", vjust = 1),
    plot.subtitle = element_text(size = 13 * text_size_scale, family = font_family, hjust = 0, margin = margin(b = 3)),
    plot.background = element_rect(fill = "white", color = "white"),
    plot.margin = margin(5, 5, 5, 5),
    axis.line = element_blank(),
    axis.title = element_text(size = 13 * text_size_scale, family = font_family, colour = "black"),
    axis.text = element_text(size = 12 * text_size_scale, family = font_family, colour = "black"),
    strip.text = element_text(size = 12.5 * text_size_scale, family = font_family, colour = "black", hjust = 0.5, margin = margin(3, 3, 3, 3)),
    strip.background = element_rect(fill = "transparent", linetype = 0),
    strip.switch.pad.grid = unit(-1, "pt"),
    strip.switch.pad.wrap = unit(-1, "pt"),
    strip.placement = "outside",
    legend.title = element_text(size = 12 * text_size_scale, family = font_family, colour = "black", hjust = 0),
    legend.text = element_text(size = 11 * text_size_scale, family = font_family, colour = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"),
    legend.key.size = unit(10, "pt"),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    panel.border = element_rect(fill = "transparent", colour = "black", linewidth = 0.5)
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  do.call(what = theme, args = args)
}

collapse_one <- function(x) paste(sort(unique(x)), collapse = ", ")

summarise_cell_subset <- function(levels) {
  if      (setequal(levels, "All"))                               "ALL"
  else if (setequal(levels, c("All", "CD4")))                     "CD4"
  else if (setequal(levels, c("All", "CD8")))                     "CD8"
  else if (setequal(levels, "CD4"))                               "CD4"
  else if (setequal(levels, "CD8"))                               "CD8"
  else if (setequal(levels, c("CD4", "CD8")))                     "Mixed"
  else if (setequal(levels, c("All", "CD4", "CD8")))              "Mixed"
  else                                                            NA_character_
}

summarise_tissue <- function(levels) {
  if      (setequal(levels, "DRTC"))                              "PBMC"
  else if (setequal(levels, c("DRTC", "PBMC")))                   "PBMC"
  else if (setequal(levels, "Kidney"))                            "Kidney"
  else if (setequal(levels, "PBMC"))                              "PBMC"
  else                                                            "Mixed"
}

safe_ratio <- function(num, den_plus1) num / den_plus1     

# Optional GC wrapper for large objects
rm_gc <- function(...) { rm(..., envir = parent.frame()); invisible(gc()) }