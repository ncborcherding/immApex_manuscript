# ===========================================================================
# Phase 4b -- freeze the roster BEFORE any transport feature exists.
#
# Two arms, both pre-registered in PREREG_PHASE4B.md:
#   4b-M  depth-matched, greedy 1:1 caliper 0.10 on log10(D0 nodes)   PRIMARY
#   4b-F  the full working pairs, depth forced unpenalised            SECONDARY
#
# The plan's 93 pairs are NOT available: 16 of them (9 AR + 7 STA) belong to
# the sealed 38 and reopening the seal is banned. 77 remain.
# ===========================================================================
suppressMessages({library(readr); library(dplyr)})
OUT <- "output/Summaries/Gates"
CAL <- 0.10                      # log10 units, pre-registered

fr <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")
SIG <- fr$working$sample_id
h <- read_csv("output/Sigdel2022/Summaries/holdout_manifest.csv",
              show_col_types = FALSE, comment = "#", skip = 3)
sealed <- h$sample_id[h$split == "holdout"]
stopifnot("the working set must not contain a sealed id" = !any(SIG %in% sealed))

b <- read_csv("output/Sigdel2022/Summaries/sigdel_network_build_log.csv",
              show_col_types = FALSE) %>% filter(status == "built")

mk <- function(grp, tag_fu) {
  d0 <- b %>% filter(group == grp, sample_tag == "D0", sample_id %in% SIG)
  fu <- b %>% filter(group == grp, sample_tag == tag_fu, sample_id %in% SIG)
  inner_join(d0, fu, by = "sample_id", suffix = c("_d0", "_fu")) %>%
    transmute(sample_id, group = grp,
              y = as.integer(grp == "AR"),            # L1: Non-Stable vs Stable
              file_d0 = file_path_d0, file_fu = file_path_fu,
              prep_d0, prep_fu, n_nodes_d0, n_nodes_fu,
              n_clones_d0, n_clones_fu,
              l = log10(n_nodes_d0),
              d_log_nodes = log10(n_nodes_fu) - log10(n_nodes_d0),
              d_log_edges = log10(pmax(n_edges_fu, 1)) - log10(pmax(n_edges_d0, 1)))
}
A <- mk("AR", "AR"); S <- mk("STA", "6M")
stopifnot("prep must be constant over all four cells" =
            length(unique(c(A$prep_d0, A$prep_fu, S$prep_d0, S$prep_fu))) == 1L)

full <- bind_rows(A, S) %>% mutate(arm_F = TRUE)

# greedy 1:1 nearest-neighbour caliper match on log10 D0 nodes.
# Deterministic: both sides sorted ascending, AR scanned in order, each STA
# used at most once. No randomness, so no seed is needed and none is used.
a <- A %>% arrange(l, sample_id); s <- S %>% arrange(l, sample_id)
used <- rep(FALSE, nrow(s)); ai <- integer(0); si <- integer(0)
for (i in seq_len(nrow(a))) {
  d <- abs(s$l - a$l[i]); d[used] <- Inf
  j <- which.min(d)
  if (is.finite(d[j]) && d[j] <= CAL) { used[j] <- TRUE; ai <- c(ai, i); si <- c(si, j) }
}
matched <- bind_rows(a[ai, ], s[si, ]) %>% mutate(arm_F = TRUE)
full <- full %>% mutate(arm_M = sample_id %in% matched$sample_id)

cat(sprintf("4b-F  full working pairs : %d AR + %d STA = %d\n",
            sum(full$y == 1), sum(full$y == 0), nrow(full)))
cat(sprintf("4b-M  depth-matched      : %d AR + %d STA = %d  (caliper %.2f log10)\n",
            sum(full$arm_M & full$y == 1), sum(full$arm_M & full$y == 0),
            sum(full$arm_M), CAL))
cat(sprintf("excluded as sealed       : %d AR + %d STA\n",
            length(setdiff(intersect(b$sample_id[b$sample_tag=="AR"],
                                     b$sample_id[b$sample_tag=="D0"]), SIG)),
            length(setdiff(intersect(b$sample_id[b$sample_tag=="6M"],
                                     b$sample_id[b$sample_tag=="D0"]), SIG))))
write_csv(full, file.path(OUT, "phase4b_roster.csv"))
saveRDS(list(full = full, caliper = CAL, sealed = sealed, SIG = SIG),
        "output/Objects/phase4b_roster.rds")
cat("\nwrote output/Summaries/Gates/phase4b_roster.csv\n      output/Objects/phase4b_roster.rds\n")
