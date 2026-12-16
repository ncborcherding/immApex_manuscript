# Extract per-sample joint (V gene, J gene, AA length) template counts, both platforms.
suppressPackageStartupMessages({library(data.table); library(parallel)})
SP <- Sys.getenv("SP")
first_gene <- function(x) {
  x <- trimws(x); x[x == ""] <- NA_character_
  sub("/.*$", "", x)            # primary call of a tie string
}
extract_one <- function(path, cohort, sample_id) {
  sk <- if (cohort == "Sanders") 22L else 0L
  dt <- tryCatch(fread(path, skip = sk, sep = "\t", showProgress = FALSE,
                       select = NULL, data.table = TRUE),
                 error = function(e) NULL)
  if (is.null(dt) || !nrow(dt)) return(NULL)
  cnt_col <- if ("count (templates/reads)" %in% names(dt)) "count (templates/reads)" else "count"
  aa <- dt[["aminoAcid"]]; st <- dt[["sequenceStatus"]]
  n  <- as.numeric(dt[[cnt_col]])
  vg <- first_gene(dt[["vGeneName"]]); jg <- first_gene(dt[["jGeneName"]])
  L  <- nchar(aa)
  prod <- !is.na(st) & st == "In" & !is.na(aa) & L > 0 & !grepl("[*]", aa) &
          !is.na(n) & n > 0
  tot_prod <- sum(n[prod])
  ok <- prod & !is.na(vg) & !is.na(jg)
  tie_v <- sum(n[prod & grepl("/", trimws(dt[["vGeneName"]]))], na.rm = TRUE)
  d <- data.table(v = vg[ok], j = jg[ok], len = L[ok], n = n[ok])
  agg <- d[, .(n = sum(n)), by = .(v, j, len)]
  list(sample_id = sample_id, cohort = cohort,
       templates_prod = tot_prod, templates_kept = sum(agg$n),
       frac_gene_resolved = sum(agg$n) / tot_prod,
       frac_v_tie = tie_v / tot_prod,
       agg = agg)
}
sa_files <- list.files("data/Sanders_IA_2024/tsvs", pattern = "PBMC.*(PreTx|00Pre).*TCRB\\.tsv\\.gz$",
                       full.names = TRUE)
si_files <- list.files("data/Sigdel2022/immuneAccessExport_2026-03-11",
                       pattern = "_D0_TCRB\\.tsv$", full.names = TRUE)
cat("Sanders files:", length(sa_files), " Sigdel files:", length(si_files), "\n")
jobs <- c(
  lapply(sa_files, function(f) list(f = f, co = "Sanders",
          id = sub("-PBMC.*$", "", basename(f)))),
  lapply(si_files, function(f) list(f = f, co = "Sigdel",
          id = sub("_TCRB\\.tsv$", "", basename(f))))
)
res <- mclapply(jobs, function(j) {
  r <- try(extract_one(j$f, j$co, j$id), silent = TRUE)
  if (inherits(r, "try-error")) return(NULL)
  r
}, mc.cores = 10)
bad <- vapply(res, is.null, logical(1))
cat("failed:", sum(bad), "\n")
res <- res[!bad]
meta <- rbindlist(lapply(res, function(r) data.table(sample_id = r$sample_id, cohort = r$cohort,
        templates_prod = r$templates_prod, templates_kept = r$templates_kept,
        frac_gene_resolved = r$frac_gene_resolved, frac_v_tie = r$frac_v_tie)))
agg  <- rbindlist(lapply(res, function(r) cbind(sample_id = r$sample_id, cohort = r$cohort, r$agg)))
saveRDS(list(meta = meta, agg = agg), file.path(SP, "cdr3", "vjl_counts.rds"))
cat("\n--- template depth (productive) ---\n")
print(meta[, .(n = .N, min = min(templates_prod), q25 = quantile(templates_prod,.25),
               med = median(templates_prod), q75 = quantile(templates_prod,.75),
               max = max(templates_prod)), by = cohort])
cat("\n--- gene-resolution retention & V-tie rate (template-weighted) ---\n")
print(meta[, .(resolved_med = median(frac_gene_resolved), resolved_min = min(frac_gene_resolved),
               vtie_med = median(frac_v_tie)), by = cohort])
cat("\n--- distinct V genes / J genes ---\n")
print(agg[, .(nV = uniqueN(v), nJ = uniqueN(j), cells = .N), by = cohort])
