#!/usr/bin/env Rscript
# ============================================================================
# 07_covariate_imbalance.R
#
# How much of the Sigdel AR-versus-STA pre-transplant repertoire contrast could
# the cohort's Table 1 covariate imbalance generate?
#
# Regenerates everything in output/Sigdel2022/Summaries/CovariateImbalance/.
# Run from the repo root:  Rscript scripts/07_covariate_imbalance.R
#
# Reporting rules fixed BEFORE the numbers existed (see COVARIATES.md):
#   R1  No share of the gap may be a headline, and no bare percentage anywhere.
#   R2  The word "bound" is banned for anything computed under an assumed slope,
#       dependence structure or age distribution. Use "requirement" or
#       "identified set".
#   R3  If a share's interval covers both 0% and 100%, no share is reported.
#   R4  No normal-theory interval on any ratio or variance. Permutation or
#       paired bootstrap only.
#   R5  Every estimate runs on the 122 working rows. The holdout is not reopened.
# ============================================================================
suppressPackageStartupMessages({
  library(data.table); library(readxl); library(parallel); library(lpSolve); library(mgcv)
})
source("R/pipeline/03b_diversity.R")

CFG <- list(
  depth          = 20000L,   # matched rarefaction depth, productive templates
  reps           = 10L,      # subsampling repeats, averaged
  seed           = 20261117L,
  sign_anchor    = "gini",   # PC1 oriented so cor(PC1, gini) > 0
  log_hill       = TRUE,     # Hill numbers enter PC1 on the log scale
  age_ref        = 18,       # reference age for the adult-age decomposition
  n_boot         = 5000L,
  n_perm         = 20000L,
  # Sigdel Table 1 marginals (Sigdel et al. Front Immunol 2022, 10.3389/fimmu.2022.1012042)
  table1 = list(
    age  = list(STA = c(mean=40.6, sd=19.7, median=43, lo=1, hi=77),
                AR  = c(mean=30.2, sd=18.4, median=28, lo=1, hi=75)),
    # binary prevalences, AR then STA
    male      = c(0.47, 0.70),
    hispanic  = c(0.46, 0.20),
    ddrt      = c(0.58, 0.47),
    cmv_naive = c(0.51, 0.26)   # from the paper text, p = 0.0005
  )
)
OUT <- "output/Sigdel2022/Summaries/CovariateImbalance"
SEALED <- "output/Sigdel2022/Sealed"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SEALED, recursive = TRUE, showWarnings = FALSE)
set.seed(CFG$seed)

FEAT <- c("hill_q0","hill_q1","hill_q2","hill_qinf","simpson_clonality",
          "shannon_clonality","gini","d50","top10_cum_freq","cdr3_len_mean","cdr3_len_sd")
HILL <- c("hill_q0","hill_q1","hill_q2","hill_qinf")

# ---------------------------------------------------------------- 1. Family D
# Analysis unit matches the network pipeline: distinct (amino_acid, V family).
family_d_matched <- function() {
  sa <- list.files("output/Objects/Processed",
                   pattern = "-PBMC-(00-?PreTx|PreTx)_TCRB\\.tsv\\.rds$", full.names = TRUE)
  si <- list.files("output/Sigdel2022/Objects/Processed",
                   pattern = "_D0_TCRB\\.rds$", full.names = TRUE)
  stopifnot(length(sa) == 54L)   # 4 files are spelled -PBMC-00-PreTx_; an earlier glob dropped them
  jobs <- c(lapply(sa, function(f) list(f=f, co="Sanders", id=sub("-PBMC.*$","",basename(f)))),
            lapply(si, function(f) list(f=f, co="Sigdel",  id=sub("_D0_TCRB\\.rds$","",basename(f)))))
  one <- function(j, seed) {
    a <- as.data.table(readRDS(j$f))[!is.na(count) & count > 0,
           .(count = sum(count), cdr3_length = cdr3_length[1]), by = .(amino_acid, v)]
    tot <- sum(a$count)
    if (tot < CFG$depth) return(list(id=j$id, co=j$co, tot=tot, rar=FALSE, f=rep(NA_real_, 11L)))
    set.seed(seed)
    idx <- rep.int(seq_len(nrow(a)), a$count)
    acc <- matrix(NA_real_, CFG$reps, 11L)
    for (k in seq_len(CFG$reps)) {
      tb <- tabulate(idx[sample.int(length(idx), CFG$depth)], nbins = nrow(a))
      ok <- tb > 0
      acc[k, ] <- diversity_features(tb[ok], a$cdr3_length[ok])
    }
    list(id=j$id, co=j$co, tot=tot, rar=TRUE, f=colMeans(acc))
  }
  res <- mclapply(seq_along(jobs), function(i) one(jobs[[i]], CFG$seed + 7919L*i),
                  mc.cores = max(1L, detectCores() - 2L))
  R <- data.table(sample_id = vapply(res, `[[`, "", "id"), cohort = vapply(res, `[[`, "", "co"),
                  total_templates = vapply(res, `[[`, 0, "tot"), rarefied = vapply(res, `[[`, TRUE, "rar"))
  R <- cbind(R, as.data.table(do.call(rbind, lapply(res, `[[`, "f"))))
  setnames(R, 5:15, FEAT)
  R[rarefied == TRUE]
}

# ------------------------------------------------------ 2. PC1 with sign anchor
make_pc1 <- function(R) {
  M <- as.matrix(R[, ..FEAT])
  if (CFG$log_hill) M[, HILL] <- log(M[, HILL])
  pc <- prcomp(M, center = TRUE, scale. = TRUE)
  R[, PC1 := pc$x[, 1]]
  if (cor(R$PC1, R[[CFG$sign_anchor]]) < 0) { R[, PC1 := -PC1]; pc$rotation[,1] <- -pc$rotation[,1] }
  stopifnot(cor(R$PC1, R[[CFG$sign_anchor]]) > 0)   # R2: assert the anchor
  attr(R, "pc") <- pc
  attr(R, "var_explained") <- (pc$sdev^2 / sum(pc$sdev^2))[1]
  R
}

# ------------------------------------------------- 3. Sanders covariate join
canon_id <- function(v) {
  v <- toupper(gsub("[[:space:]]+", "", as.character(v)))
  paste0(ifelse(grepl("EV", v), "EV", "P"),
         sprintf("%02d", as.integer(sub("^.*?([0-9]+).*$", "\\1", v))))
}
sanders_covariates <- function() {
  x <- as.data.table(read_excel("data/Sanders_IA_2024/SupplementalTable2.xlsx", sheet = 1))
  setnames(x, c("Subject ID","Age","Etiology of Renal Disease","Race","Prior Transplant",
                "Donor Type","Primary Induction","HLA Mismatch","PRA Class I","PRA Class II",
                "Pre-Tx DSA","Status (3 months)"),
              c("raw_id","age","etiology","race","prior_tx","donor_type","induction",
                "hla_mm","pra1","pra2","dsa","status3m"))
  cl <- function(v) { v <- toupper(trimws(as.character(v))); v <- trimws(sub("\\*+$", "", v))
                      v[v == "" | v == "NA"] <- NA_character_; v }
  x[, `:=`(age = as.numeric(age), race = cl(race), prior_tx = cl(prior_tx),
           donor_type = cl(donor_type), induction = cl(induction), dsa = cl(dsa),
           status3m = cl(status3m), pra1 = as.numeric(pra1), pra2 = as.numeric(pra2),
           hla_mm_num = as.numeric(sub("/6.*", "", gsub('"', '', hla_mm))),
           key = canon_id(raw_id))]
  # Decline is its own level, not a silent drop
  x[, race3 := fifelse(race == "WHITE", "White",
               fifelse(grepl("^DECLINE", race), "Decline", "NonWhite"))]
  x
}

# ------------------------------------------- 4. age reconstruction + its LP set
paediatric_identified_set <- function(m, s, md, lo, hi) {
  m <- as.numeric(m); s <- as.numeric(s); md <- as.numeric(md)
  lo <- as.numeric(lo); hi <- as.numeric(hi)
  xs <- lo:hi; n <- length(xs)
  A <- rbind(rep(1, n), xs, xs^2, as.numeric(xs <= md), as.numeric(xs >= md))
  b <- as.numeric(c(1, m, s^2 + m^2, 0.5, 0.5)); d <- c("==","==","==",">=",">=")
  obj <- as.numeric(xs < CFG$age_ref)
  c(lo = lpSolve::lp("min", obj, unname(A), d, b)$objval,
    hi = lpSolve::lp("max", obj, unname(A), d, b)$objval)
}
# Analytic mixture: paediatric U(lo, REF) with weight p, adult N(mu, sg) clamped to [REF, hi].
# Closed-form moments plus a multistart solve. A Monte Carlo objective was used first and
# converged to a false optimum for AR (fitted SD 19.6 against a target of 18.4); see the ledger.
mix_moments <- function(p, mu, sg, lo, hi, REF = CFG$age_ref) {
  a <- (REF-mu)/sg; b <- (hi-mu)/sg
  Pa <- pnorm(a); Pb <- pnorm(b); pa <- dnorm(a); pb <- dnorm(b)
  EY  <- REF*Pa + hi*(1-Pb) + mu*(Pb-Pa) + sg*(pa-pb)
  EY2 <- REF^2*Pa + hi^2*(1-Pb) + mu^2*(Pb-Pa) + 2*mu*sg*(pa-pb) +
         sg^2*((Pb-Pa) + a*pa - b*pb)
  EU <- (lo+REF)/2; EU2 <- (REF-lo)^2/12 + EU^2
  m1 <- p*EU + (1-p)*EY; m2 <- p*EU2 + (1-p)*EY2
  med <- if (p >= 0.5) lo + (REF-lo)*(0.5/p) else mu + sg*qnorm((0.5-p)/(1-p))
  c(m1, sqrt(max(0, m2 - m1^2)), med)
}
fit_age_mixture <- function(t, nstart = 250L) {
  tg <- as.numeric(t[c("mean","sd","median")])
  lo <- as.numeric(t["lo"]); hi <- as.numeric(t["hi"])
  obj <- function(par) sum((mix_moments(plogis(par[1]), par[2], exp(par[3]), lo, hi) - tg)^2)
  set.seed(CFG$seed)
  st <- cbind(qlogis(runif(nstart, .02, .60)), runif(nstart, 25, 60), log(runif(nstart, 6, 28)))
  best <- NULL
  for (i in seq_len(nstart)) {
    o <- try(optim(st[i,], obj, method="BFGS", control=list(maxit=1000, reltol=1e-14)), silent=TRUE)
    if (inherits(o,"try-error")) next
    o <- optim(o$par, obj, method="Nelder-Mead", control=list(maxit=5000, reltol=1e-16))
    if (is.null(best) || o$value < best$value) best <- o
  }
  p <- plogis(best$par[1]); mu <- best$par[2]; sg <- exp(best$par[3])
  stopifnot(best$value < 1e-6)        # must reproduce all three published moments
  list(p = p, mu = mu, sg = sg, sse = best$value,
       adult_mean = { a <- (CFG$age_ref-mu)/sg; b <- (hi-mu)/sg
         CFG$age_ref*pnorm(a) + hi*(1-pnorm(b)) + mu*(pnorm(b)-pnorm(a)) + sg*(dnorm(a)-dnorm(b)) })
}

# ------------------------------------------------ 5. required unmeasured effect
# Minimum-norm effect vector that would close the residual gap, given the Table 1
# prevalence differences d_u.  Not a bound (R2): the smallest vector, so any real
# configuration needs at least this much.
required_effect <- function(residual_gap, d_u) {
  b <- d_u * residual_gap / sum(d_u^2)
  list(norm = sqrt(sum(b^2)), components = abs(b),
       auc = pnorm(abs(b) / sqrt(2)))
}

# ================================ run ======================================
message("1/6  Family D at matched depth ...")
R  <- make_pc1(family_d_matched())
VE <- attr(R, "var_explained")
message(sprintf("     PC1 = %.1f%% of variance; cor(PC1, %s) = %+.3f",
                100*VE, CFG$sign_anchor, cor(R$PC1, R[[CFG$sign_anchor]])))

hm  <- fread("output/Sigdel2022/Summaries/holdout_manifest.csv", skip = 3)
R   <- merge(R, hm[, .(sample_id, split)], by = "sample_id", all.x = TRUE)
R[cohort == "Sanders", split := "sanders"]
mfw <- readRDS("output/Sigdel2022/Summaries/model_frame_working.rds")$working
si  <- merge(R[cohort == "Sigdel" & split == "working"],
             data.table(sample_id = mfw$sample_id, outcome = mfw$outcome), by = "sample_id")
stopifnot(!any(si$split == "holdout"))                                   # R5
message(sprintf("2/6  working contrast set: n = %d (AR %d, STA %d)", nrow(si),
                sum(si$outcome == "NonStable"), sum(si$outcome == "Stable")))

SDP <- sd(si$PC1)
G   <- (mean(si[outcome == "NonStable", PC1]) - mean(si[outcome == "Stable", PC1])) / SDP
message(sprintf("     observed gap = %+.4f SD (Wilcoxon p = %.4g)",
                G, wilcox.test(PC1 ~ outcome, data = si)$p.value))

message("3/6  Sanders covariate slopes, marginal and partial on one complete-case set ...")
J  <- merge(R[cohort == "Sanders"][, key := canon_id(sample_id)],
            sanders_covariates(), by = "key")
cc <- J[!is.na(age) & !is.na(race3)]
slope_specs <- list(marginal = PC1 ~ age,
                    plus_induction = PC1 ~ age + induction,
                    full = PC1 ~ age + induction + race3 + prior_tx + donor_type +
                                 dsa + hla_mm_num + pra1 + pra2)
slopes <- rbindlist(lapply(names(slope_specs), function(nm) {
  m <- lm(slope_specs[[nm]], data = cc); r <- summary(m)$coefficients["age", ]
  data.table(spec = nm, n = nobs(m), slope_per_yr = r[1], se = r[2], p = r[4])
}))
print(slopes)

message("4/6  age reconstruction and its identified set ...")
agerec <- rbindlist(lapply(c("AR","STA"), function(g) {
  t <- CFG$table1$age[[g]]; f <- fit_age_mixture(t)
  s <- paediatric_identified_set(t["mean"], t["sd"], t["median"], t["lo"], t["hi"])
  data.table(group = g, mixture_paed_frac = f$p, adult_mu = f$mu, adult_sd = f$sg,
             adult_mean = f$adult_mean, moment_sse = f$sse,
             lp_paed_lo = s["lo"], lp_paed_hi = s["hi"])
}))
print(agerec)
message("     the published moments do NOT pin the paediatric fraction (R2: identified set, not a bound)")

message("5/6  required unmeasured effect (age deductions = the REF sensitivity range) ...")
# single-covariate-alone requirement, for the comparison table
message(sprintf("     alone: %s",
  paste(sprintf("%s %.2f SD", c("paed","male","hisp","cmv","ddrt"),
        abs(G)/abs(c(agerec[group=="AR", mixture_paed_frac]-agerec[group=="STA", mixture_paed_frac],
                     CFG$table1$male[1]-CFG$table1$male[2],
                     CFG$table1$hispanic[1]-CFG$table1$hispanic[2],
                     CFG$table1$cmv_naive[1]-CFG$table1$cmv_naive[2],
                     CFG$table1$ddrt[1]-CFG$table1$ddrt[2]))), collapse=", ")))
d_u <- c(paediatric = agerec[group=="AR", mixture_paed_frac] - agerec[group=="STA", mixture_paed_frac],
         male = CFG$table1$male[1] - CFG$table1$male[2],
         cmv_naive = CFG$table1$cmv_naive[1] - CFG$table1$cmv_naive[2],
         hispanic = CFG$table1$hispanic[1] - CFG$table1$hispanic[2],
         ddrt = CFG$table1$ddrt[1] - CFG$table1$ddrt[2])
req <- rbindlist(lapply(c(0, 0.294, 0.336, 0.397), function(ded) {
  r <- required_effect(G * (1 - ded), d_u)
  data.table(age_deduction = ded, residual_gap_SD = G*(1-ded), required_norm_SD = r$norm,
             t(r$components), t(setNames(r$auc, paste0("auc_", names(r$auc)))))
}))
print(req)

message("6/6  rank-discordance test (null permutes the outcome, preserving feature correlation) ...")
ageslope <- sapply(FEAT, function(f) coef(lm(J[[f]] ~ J$age))[2] / sd(J[[f]]))
gapof <- function(lab) sapply(FEAT, function(f) {
  v <- si[[f]]; (mean(v[lab == "NonStable"]) - mean(v[lab == "Stable"])) / sd(v) })
rho  <- cor(ageslope, gapof(si$outcome), method = "spearman")
null <- replicate(CFG$n_perm, cor(ageslope, gapof(sample(si$outcome)), method = "spearman"))
rank_p <- (1 + sum(abs(null) >= abs(rho))) / (CFG$n_perm + 1)
message(sprintf("     rho = %+.3f, permutation p = %.4f (null SD %.3f -- the features carry ~1 axis)",
                rho, rank_p, sd(null)))

# ------------------------------------------------------------------- outputs
fwrite(R[split != "holdout"], file.path(OUT, "familyD_matched_depth_working.csv"))
fwrite(R[split == "holdout"], file.path(SEALED, "familyD_matched_depth_HOLDOUT.csv"))
fwrite(slopes, file.path(OUT, "sanders_age_slopes.csv"))
fwrite(agerec, file.path(OUT, "age_reconstruction.csv"))
fwrite(req,    file.path(OUT, "required_unmeasured_effect.csv"))
fwrite(data.table(feature = FEAT, sanders_age_slope_SD = ageslope,
                  sigdel_gap_SD = gapof(si$outcome)),
       file.path(OUT, "rank_discordance.csv"))
fwrite(data.table(quantity = c("observed_gap_SD","PC1_var_explained","rank_rho","rank_perm_p",
                               "n_working_contrast","n_sanders"),
                  value = c(G, VE, rho, rank_p, nrow(si), nrow(J))),
       file.path(OUT, "headline_quantities.csv"))
message("done -> ", OUT)
