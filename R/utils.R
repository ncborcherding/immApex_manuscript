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
    filter(sequenceStatus == "In", 
           locus == "TCRB") %>% #Filter for inframe and TCRB seq
    mutate(
      vGeneName = if_else(vGeneName == "", 
                          vGeneNameTies, vGeneName),
      dGeneName = if_else(dGeneName == "", 
                          dGeneNameTies, dGeneName),
      jGeneName = if_else(jGeneName == "", 
                          jGeneNameTies, jGeneName)
    ) %>%
    select(nucleotide, aminoAcid, vGeneName, dGeneName, jGeneName,
           copy, copyNormalized, count)
}
