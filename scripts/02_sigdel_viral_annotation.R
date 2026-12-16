#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Family V: VDJdb viral annotation for the 189 Sigdel D0 networks.
#
# The Sigdel unified table carries the 7 viral columns as placeholders:
# EBV/CMV_viral_fraction are constant 0 across all 189 rows and the other five
# are entirely NA, because 01b_import_sigdel.R omits the viral_labels key so
# annotate_viral_nodes()/add_viral_graph_metrics() early-return.
#
# Computed directly from the stored edge list rather than by building an igraph.
# The largest D0 network is 359,606 nodes / 79.6M edges (467 MB on disk) and all
# five metrics need only set membership over the edges.
#
# Two deliberate fidelity choices so Sigdel matches what Sanders actually reports:
#   1. Viral nodes are matched on amino_acid ALONE, because that is what
#      add_viral_graph_metrics() does (annotate_viral_nodes() uses v:amino_acid,
#      an inconsistency in the original code). A v:amino_acid variant is also
#      computed and written as a sensitivity column.
#   2. The fraction denominator is the number of vertices present in the edge
#      list (igraph::vcount equivalent), not the node_meta row count. Isolated
#      clonotypes are not graph vertices.
#
# mix_viral_nonv and assortativity_viral are NOT computed. mixing_matrix_df()
# keys rows by pmin/pmax of the type labels, and "Non-Viral" < "Viral"
# alphabetically, so add_viral_graph_metrics()'s filter(from=="Viral",
# to=="Non-Viral") can never match. That column is structurally NA in all 297
# Sanders rows and is not a missing-data problem.
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(readr); library(stringr) })
source("R/core/utils.R")

cfg <- yaml::read_yaml("config/config_sigdel.yml")

net_dir <- "output/Sigdel2022/Objects/Networks"
out_fp  <- "output/Sigdel2022/Summaries/family_V_viral.csv"

vdjdb <- load_vdjdb_reference(
  vdjdb_path = cfg$viral$vdjdb_path,
  min_score  = cfg$viral$vdjdb_min_score,
  antigens   = cfg$viral$antigens,
  gene       = cfg$viral$gene
)
if (is.null(vdjdb) || nrow(vdjdb) == 0) stop("VDJdb reference failed to load")

ebv_aa  <- unique(vdjdb$cdr3_beta[vdjdb$antigen_type == "EBV"])
cmv_aa  <- unique(vdjdb$cdr3_beta[vdjdb$antigen_type == "CMV"])
ebv_key <- unique(paste(vdjdb$v_std, vdjdb$cdr3_beta, sep = ":")[vdjdb$antigen_type == "EBV"])
cmv_key <- unique(paste(vdjdb$v_std, vdjdb$cdr3_beta, sep = ":")[vdjdb$antigen_type == "CMV"])

message(sprintf("VDJdb: %d EBV / %d CMV distinct TRB CDR3", length(ebv_aa), length(cmv_aa)))

files <- list.files(net_dir, pattern = "_D0_Network\\.rds$", full.names = TRUE)
message(sprintf("Annotating %d Sigdel D0 networks", length(files)))

dens <- function(n_e, k) if (k > 1) n_e / (k * (k - 1) / 2) else 0

res <- vector("list", length(files))
t0 <- Sys.time()

for (i in seq_along(files)) {
  n  <- readRDS(files[i])
  sid <- n$metadata$sample_id[1]
  e  <- n$edges
  nm <- n$node_meta

  verts <- unique(c(e$from, e$to))
  nv    <- length(verts)
  ne    <- nrow(e)

  ebv_v <- intersect(ebv_aa, verts)
  cmv_v <- intersect(cmv_aa, verts)

  f_ebv <- e$from %in% ebv_v;  t_ebv <- e$to %in% ebv_v
  f_cmv <- e$from %in% cmv_v;  t_cmv <- e$to %in% cmv_v

  n_ee <- sum(f_ebv & t_ebv)
  n_cc <- sum(f_cmv & t_cmv)

  vir   <- union(ebv_v, cmv_v)
  f_v   <- f_ebv | f_cmv
  t_v   <- t_ebv | t_cmv
  n_vv  <- sum(f_v & t_v)

  # sensitivity: strict v:amino_acid match, mapped back to vertex names
  key_nm   <- paste(nm$v, nm$amino_acid, sep = ":")
  ebv_s    <- intersect(unique(nm$amino_acid[key_nm %in% ebv_key]), verts)
  cmv_s    <- intersect(unique(nm$amino_acid[key_nm %in% cmv_key]), verts)

  res[[i]] <- tibble(
    sample_id                 = sid,
    n_vertices                = nv,
    n_edges                   = ne,
    EBV_viral_fraction        = length(ebv_v) / nv,
    CMV_viral_fraction        = length(cmv_v) / nv,
    EBV_viral_connectivity    = dens(n_ee, length(ebv_v)),
    CMV_viral_connectivity    = dens(n_cc, length(cmv_v)),
    mix_viral_viral           = if (ne > 0) n_vv / ne else NA_real_,
    n_ebv_nodes               = length(ebv_v),
    n_cmv_nodes               = length(cmv_v),
    EBV_viral_fraction_strict = length(ebv_s) / nv,
    CMV_viral_fraction_strict = length(cmv_s) / nv
  )

  rm(n, e, nm, f_ebv, t_ebv, f_cmv, t_cmv, f_v, t_v); gc(verbose = FALSE)
  if (i %% 20 == 0 || i == length(files)) {
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    message(sprintf("  %3d/%d  %.1f min elapsed, ~%.1f min remaining",
                    i, length(files), el, el / i * (length(files) - i)))
  }
}

out <- bind_rows(res)
write_csv(out, out_fp)
message("\nwritten -> ", out_fp)

cat("\n--- Family V summary ---\n")
for (v in c("EBV_viral_fraction","CMV_viral_fraction","EBV_viral_connectivity",
            "CMV_viral_connectivity","mix_viral_viral")) {
  x <- out[[v]]
  cat(sprintf("  %-26s non-NA %3d/%3d  distinct %4d  median %.3e\n",
              v, sum(!is.na(x)), nrow(out), length(unique(x[!is.na(x)])),
              median(x, na.rm = TRUE)))
}
