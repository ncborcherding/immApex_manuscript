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
