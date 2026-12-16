#!/usr/bin/env Rscript
# =============================================================================
# 10_build_kmer_family.R
#
# CDR3 3-mer composition, conserved anchors trimmed. This is the family the
# cohort gate must PASS: it is the cheap, strictly weaker proxy for an ESM-2
# embedding, and if sequence content is clean then ESM-2 is worth running.
#
# Trimming matters: untrimmed 3-mers give cohort AUC 0.574, trimmed 0.468. The
# conserved C...F/W framework carries the artifact, not the junction.
#
# Sanders ids are resolved through integrated_metadata.csv, NEVER from the
# filename. Filenames alone conflate 01R with R01, which are different patients.
#
# Writes output/Objects/Features/kmer3_trimmed.rds
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(parallel); library(dplyr); library(readr)
})
TRIM  <- as.integer(Sys.getenv("TRIM", "3"))
NCORE <- max(1L, parallel::detectCores() - 2L)
OUTF  <- "output/Objects/Features/kmer3_trimmed.rds"
dir.create(dirname(OUTF), recursive = TRUE, showWarnings = FALSE)

fr  <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
sig <- fr$working
uni <- read_csv("output/Summaries/unified_graph_metrics.csv", show_col_types = FALSE)
san <- uni %>% filter(tissue == "PBMC", timepoint == 0)
keep <- c(san$sample_id, sig$sample_id)

# ---- Sanders: file -> sample_id through the metadata, not the filename ------
im <- fread("output/Objects/integrated_metadata.csv")
sa_meta <- im[tissue == "PBMC" & grepl("PreTx", timePoint, ignore.case = TRUE) &
              sample_id %in% san$sample_id]
sa_meta[, rds := file.path("output/Objects/Processed", sub("\\.gz$", ".rds", file_name))]
sa_meta <- sa_meta[file.exists(rds)]
sa_jobs <- lapply(seq_len(nrow(sa_meta)), function(i)
  list(f = sa_meta$rds[i], sid = sa_meta$sample_id[i], co = "Sanders"))

# ---- Sigdel: D0 files, id is the filename stem minus _D0_TCRB --------------
si_files <- list.files("output/Sigdel2022/Objects/Processed",
                       pattern = "_D0_TCRB\\.rds$", full.names = TRUE)
si_ids   <- sub("_D0_TCRB\\.rds$", "", basename(si_files))
ok       <- si_ids %in% sig$sample_id
si_jobs  <- lapply(which(ok), function(i)
  list(f = si_files[i], sid = si_ids[i], co = "Sigdel"))

jobs <- c(sa_jobs, si_jobs)
message(sprintf("k-mer build: Sanders %d, Sigdel %d, total %d (target %d)",
                length(sa_jobs), length(si_jobs), length(jobs), length(keep)))
stopifnot(length(jobs) == length(keep))
stopifnot(!anyDuplicated(vapply(jobs, `[[`, character(1), "sid")))

AA    <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
KMERS <- as.vector(outer(outer(AA, AA, paste0), AA, paste0))

one <- function(j) {
  d <- as.data.table(readRDS(j$f))
  d <- d[!is.na(count) & count > 0 & !is.na(amino_acid) & nchar(amino_acid) >= 5]
  d <- d[, .(count = sum(count)), by = amino_acid]
  s <- substr(d$amino_acid, 1L + TRIM, nchar(d$amino_acid) - TRIM)
  k <- nchar(s) >= 3
  s <- s[k]; w <- d$count[k]
  if (!length(s)) return(NULL)
  tot <- integer(length(KMERS)); names(tot) <- KMERS
  n <- nchar(s)
  for (p in seq_len(max(n) - 2L)) {
    sel <- n >= p + 2L
    if (!any(sel)) next
    tb  <- tapply(w[sel], substr(s[sel], p, p + 2L), sum)
    idx <- match(names(tb), KMERS); good <- !is.na(idx)
    tot[idx[good]] <- tot[idx[good]] + as.integer(tb[good])
  }
  list(sid = j$sid, co = j$co, v = tot / sum(tot), n_clones = nrow(d))
}

t0  <- Sys.time()
res <- mclapply(jobs, function(j) tryCatch(one(j), error = function(e) NULL),
                mc.cores = NCORE)
res <- Filter(Negate(is.null), res)
message(sprintf("  %d/%d built in %.1f min", length(res), length(jobs),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

X   <- do.call(rbind, lapply(res, `[[`, "v"))
ids <- vapply(res, `[[`, character(1), "sid")
co  <- vapply(res, `[[`, character(1), "co")
rownames(X) <- ids
drop <- which(apply(X, 2, function(z) var(z) < 1e-20))
if (length(drop)) { message(sprintf("  dropping %d constant k-mers", length(drop))); X <- X[, -drop, drop = FALSE] }

saveRDS(list(X = X, ids = ids, cohort = co, trim = TRIM,
             n_clones = vapply(res, `[[`, numeric(1), "n_clones")), OUTF)
message(sprintf("wrote %s : %d x %d", OUTF, nrow(X), ncol(X)))
