#!/usr/bin/env Rscript
# =============================================================================
# 28b_network_meta_rows.R -- G1.1 helper
#
# Prints "file,n_meta,n_nodes,n_edges" for each network RDS named on the command
# line.  Exists as a separate process because G1.1 has to confirm that EVERY
# network holds exactly one source draw, and an RDS cannot be partially
# deserialised: getting nrow($metadata) means loading the whole object, edge
# list included.  17R_tp03_PBMC is 1.3 GB compressed, and doing 326 of those in
# one R session got the first verify run killed by the OS with no error message.
# One short-lived process per file hands the memory back to the OS every time.
#
# Usage: Rscript scripts/28b_network_meta_rows.R <file> [<file> ...]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
for (f in args) {
  x <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(x)) {
    cat(sprintf("%s,NA,NA,NA\n", f))
  } else {
    cat(sprintf("%s,%d,%d,%d\n", f, nrow(x$metadata),
                length(unique(c(x$edges$from, x$edges$to))), nrow(x$edges)))
  }
  rm(x); gc(verbose = FALSE)
}
