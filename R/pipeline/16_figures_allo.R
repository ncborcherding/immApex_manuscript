# ---------------------------------------------------------------------------
# Figures for the construction-map paper
#
# Gate 1 failed, so the plan's Figs 3 to 5 (Aim A, Aim B, cross-organ
# synthesis) do not exist. What remains is the construction map, the allo
# negative, and the instrument check that Gate 4 turned into the paper's most
# important panel.
#
# One idea per figure, each panel saved as its own file. No patchwork, no
# cowplot.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(data.table); library(ggplot2)})

FIG_DIR <- "output/Figures"
COHORT_LAB <- c(sanders = "Kidney (Sanders)", savage = "Liver (Savage)",
                fu = "Lung (Fu)")
FIG_CONSTR <- "levenshtein|length|none"
FIG_CONSTR_LAB <- "normalised Levenshtein, no gene blocking"

theme_allo <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold", size = rel(1.0)),
          plot.subtitle = element_text(size = rel(0.78), colour = "grey25"),
          plot.title.position = "plot",
          legend.position = "bottom")
}

#' Wrap a long title so ggplot does not clip it at the device edge
wrap_txt <- function(x, width = 72) paste(strwrap(x, width = width), collapse = "\n")

save_fig <- function(p, name, w = 7.5, h = 5.2) {
  if (!is.null(p$labels$title) && is.character(p$labels$title))
    p$labels$title <- wrap_txt(p$labels$title, 68)
  if (!is.null(p$labels$subtitle) && is.character(p$labels$subtitle))
    p$labels$subtitle <- wrap_txt(p$labels$subtitle, 92)
  dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
  invisible(file.path(FIG_DIR, name))
}

#' Fig 1A: a fixed threshold lands in different regimes in different samples
#' @export
fig1a_fixed_threshold <- function(map_path = "output/Summaries/Allo/map_all.csv") {
  a <- fread(map_path)
  d <- a[arm == "fixed" & construction_id == FIG_CONSTR & theta == 0.30]
  d[, cohort_lab := COHORT_LAB[cohort]]
  p <- ggplot(d, aes(n_nodes, mean_degree, colour = cohort_lab)) +
    geom_hline(yintercept = 2, linetype = "dashed", colour = "grey40") +
    geom_point(alpha = 0.75, size = 1.9) +
    scale_x_log10() +
    labs(x = "Nodes in the rarefied library (log scale)",
         y = expression("Realised mean degree at fixed " * theta * " = 0.30"),
         colour = NULL,
         title = "A fixed similarity threshold does not give comparable graphs",
         subtitle = sprintf("%d libraries, %s. Mean degree spans %.1f to %.1f, a %.0f-fold range, CV %.3f. Dashed line is the percolation reference.",
                            nrow(d), FIG_CONSTR_LAB, min(d$mean_degree), max(d$mean_degree),
                            max(d$mean_degree) / min(d$mean_degree),
                            sd(d$mean_degree) / mean(d$mean_degree))) +
    theme_allo()
  save_fig(p, "Fig1A_fixed_threshold_regimes")
  p
}

#' Fig 1B: degree targeting equalises connectivity, and theta* is a size proxy
#' @export
fig1b_theta_star <- function(map_path = "output/Summaries/Allo/map_all.csv") {
  a <- fread(map_path)
  # The historical default, which blocks on V gene. This is the construction
  # the MAP-3 finding is about. The unblocked variant used for Aim C and Gate 4
  # gives R2 = 0.564 at the same target, lower but still mostly size.
  d <- a[arm == "theta_star" & construction_id == "levenshtein|length|v_gene" &
         k_target == 4]
  d[, cohort_lab := COHORT_LAB[cohort]]
  fit <- stats::lm(theta ~ log10(n_nodes), data = d)
  fit2 <- stats::lm(theta ~ log10(n_nodes) + factor(cohort), data = d)
  anova_p <- stats::anova(fit, fit2)$`Pr(>F)`[2]
  p <- ggplot(d, aes(n_nodes, theta, colour = cohort_lab)) +
    geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE,
                colour = "grey30", linewidth = 0.5) +
    geom_point(alpha = 0.75, size = 1.9) +
    scale_x_log10() +
    labs(x = "Nodes in the rarefied library (log scale)",
         y = expression(theta * "* at target mean degree 4"), colour = NULL,
         title = expression("Degree targeting works, but " * theta * "* is a size proxy, not biology"),
         subtitle = sprintf("Historical default, V-gene blocked. R2 = %.3f on log10(nodes). Adding cohort adds nothing (ANOVA p = %.2f) and the residual does not track clonality (rho = -0.006).",
                            summary(fit)$r.squared, anova_p)) +
    theme_allo()
  save_fig(p, "Fig1B_theta_star_is_size")
  p
}

#' Fig 1C: where each target degree sits on the percolation curve
#' @export
fig1c_percolation <- function(map_path = "output/Summaries/Allo/map_all.csv") {
  a <- fread(map_path)
  d <- a[arm == "theta_star" & construction_id == FIG_CONSTR & !is.na(k_target)]
  d[, cohort_lab := COHORT_LAB[cohort]]
  p <- ggplot(d, aes(factor(k_target), giant_frac, fill = cohort_lab)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
    geom_boxplot(outlier.size = 0.5, alpha = 0.85, linewidth = 0.3) +
    labs(x = "Target mean degree", y = "Giant component fraction", fill = NULL,
         title = "Target degree 4 sits nearest the percolation crossing",
         subtitle = "Dashed line is a giant component holding half the nodes. k = 1 is fragmented, k = 16 is saturated, and metrics are size proxies at both ends.") +
    theme_allo()
  save_fig(p, "Fig1C_percolation_position")
  p
}

#' Fig 2A: Gate 1, the allo benchmark against its matched-label null
#' @export
fig2a_gate1 <- function(sweep_path = "output/Summaries/Allo/sweep_sanders_log2bins.csv") {
  s <- fread(sweep_path)[reached == TRUE]
  p <- ggplot(s, aes(delta_auc)) +
    geom_vline(xintercept = 0, colour = "grey40", linetype = "dashed") +
    geom_histogram(bins = 60, fill = "grey35") +
    facet_wrap(~ paste("target degree", k_target)) +
    labs(x = "AUC minus its own matched-label null",
         y = "Pair x construction cells",
         title = "Alloreactive clones are not clustered beyond their matched null",
         subtitle = sprintf("Kidney, %d cells over 44 constructions and %d pairs. Largest increment %.3f. Zero cells at raw p <= 0.01 against 0.73 expected. Best BH q = 0.849.",
                            nrow(s), uniqueN(s$pair_id), max(s$delta_auc, na.rm = TRUE))) +
    theme_allo()
  save_fig(p, "Fig2A_gate1_matched_null", w = 7.5, h = 5.4)
  p
}

#' Fig 2B: Aim C, and what one random subsample draw can manufacture
#' @export
fig2b_aimc_stability <- function(path = "output/Summaries/Allo/contrast_stability.csv") {
  st <- fread(path)
  st[, primary := seed == 42L]
  p <- ggplot(st, aes(median_d_beta, p_one_sided)) +
    geom_hline(yintercept = 0.025, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = 0.20, linetype = "dashed", colour = "grey40") +
    geom_point(aes(colour = primary, size = primary), alpha = 0.85) +
    scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "firebrick"),
                        labels = c("other seeds", "seed 42 (pre-set primary)")) +
    scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 3.6), guide = "none") +
    scale_y_log10() +
    labs(x = "Median per-patient difference in beta, donor minus third-party",
         y = "One-sided exact signed-rank p (log scale)", colour = NULL,
         title = "The pre-set seed was the luckiest of twenty draws",
         subtitle = "Liver, 7 patients. Dashed lines are the two pre-registered criteria. A point must sit below and right of both to pass. None does.") +
    theme_allo()
  save_fig(p, "Fig2B_aimc_seed_stability")
  p
}

#' Fig 3A: alemtuzumab, read straight out of sequencing depth
#' @export
fig3a_induction_depth <- function(lib) {
  d <- copy(lib)[, arm := ifelse(induction == "campath",
                                 "Alemtuzumab (depleting)", "Basiliximab (non-depleting)")]
  p <- ggplot(d, aes(factor(timepoint), n_templates, fill = arm)) +
    geom_boxplot(outlier.size = 0.6, alpha = 0.85, linewidth = 0.3) +
    scale_y_log10() +
    labs(x = "Months after transplant", y = "Productive templates (log scale)",
         fill = NULL, title = "The positive control is unmistakable, and it is sequencing depth",
         subtitle = "Kidney PBMC. Day 0 is before induction and the arms do not differ (p = 0.10). At 3 months p = 2.1e-08, and within patients alemtuzumab drops 10.8-fold.") +
    theme_allo()
  save_fig(p, "Fig3A_induction_depth")
  p
}

#' Fig 3B: the instrument check. Depth sees the drug, the graph does not.
#' @export
fig3b_instrument <- function(inc_path = "output/Summaries/Allo/g4_increment.csv") {
  inc <- fread(inc_path)
  m <- melt(inc[, .(timepoint, `Raw sequencing depth` = auc_depth_abs,
                    `Clone count at matched depth` = auc_nodes_abs,
                    `Network shape at matched depth` = auc_network_abs)],
            id.vars = "timepoint", variable.name = "readout", value.name = "auc")
  m[, readout := factor(readout, levels = c("Raw sequencing depth",
      "Clone count at matched depth", "Network shape at matched depth"))]
  p <- ggplot(m, aes(factor(timepoint), auc, fill = readout)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, alpha = 0.9) +
    coord_cartesian(ylim = c(0.4, 1)) +
    labs(x = "Months after transplant",
         y = "Separation of induction arms (AUC, direction folded)", fill = NULL,
         title = "The construction cannot see a perturbation that removes most of the compartment",
         subtitle = "Once depth is rarefied away the graph is at chance. This bounds every null in the paper: the instrument is close to blind.") +
    theme_allo()
  save_fig(p, "Fig3B_instrument_check", w = 7.5, h = 5.2)
  p
}

#' Table 1: every pre-registered criterion, its number, and its verdict
#' @export
table1_ledger <- function(path = "output/Summaries/Allo/gate_ledger.csv",
                          out = "output/Summaries/Allo/TABLE1.md") {
  g <- fread(path)
  g[, short := sub(" \\(.*$", "", verdict)]
  lines <- c("# Table 1. Pre-registered criteria, numbers produced, verdicts",
    "", sprintf("%d rows. Criterion written before the number in %d of %d.",
                nrow(g), sum(g$criterion_written_before), nrow(g)), "",
    "| Phase | Gate | Criterion | Number produced | Verdict |",
    "|:--|:--|:--|:--|:--|")
  for (i in seq_len(nrow(g))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | **%s** |",
      g$phase[i], g$gate[i],
      gsub("|", "/", g$criterion[i], fixed = TRUE),
      gsub("|", "/", g$number_produced[i], fixed = TRUE),
      gsub("|", "/", g$verdict[i], fixed = TRUE)))
  }
  lines <- c(lines, "", "## Tally", "",
    sprintf("- PASS: %d", sum(grepl("^PASS", g$verdict))),
    sprintf("- FAIL: %d", sum(grepl("^FAIL", g$verdict))),
    sprintf("- NULL or NOT ESTIMABLE: %d",
            sum(grepl("^NULL|^NOT ESTIMABLE", g$verdict))),
    sprintf("- Other: %d", sum(!grepl("^PASS|^FAIL|^NULL|^NOT ESTIMABLE", g$verdict))))
  writeLines(lines, out)
  invisible(out)
}

#' Build everything
#' @export
build_allo_figures <- function() {
  fig1a_fixed_threshold(); fig1b_theta_star(); fig1c_percolation()
  fig2a_gate1(); fig2b_aimc_stability()
  fig3a_induction_depth(induction_libraries()); fig3b_instrument()
  table1_ledger()
  invisible(list.files(FIG_DIR, full.names = TRUE))
}
