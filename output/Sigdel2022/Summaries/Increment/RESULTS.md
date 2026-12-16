# Increment analysis: results

Run 2026-11-17 against the frozen specification in `config/config_sigdel.yml:frozen_spec`
(locked commit ae1ff25). Working set: Sigdel D0, n = 151, 73 events, no size floor.
Holdout: 38 patients (18 AR / 20 STA), opened once, after the primary was in the ledger.

## Primary estimand

Delta_T = C(depth + D + T) - C(depth + D)

| | lambda.1se (pre-specified) | lambda.min (post-hoc) |
|---|---|---|
| depth only | 0.5551 | 0.5551 |
| depth + D | 0.5709 | 0.6152 |
| depth + T | 0.5644 | 0.6004 |
| depth + D + T | 0.5731 | 0.6381 |
| **Delta_T** | **+0.0022** | **+0.0229** |
| Delta_D | +0.0158 | +0.0601 |
| Delta_V | -0.0092 | +0.0155 |
| permutation p (B = 10,000) | 0.1538 | 0.1188 |
| bootstrap 95% CI (pooled estimator) | [-0.0243, +0.0464] | [-0.0505, +0.0631] |
| DeLong p | 0.5245 | 0.7412 |

**Verdict: FAIL.** The pre-stated criterion was Delta_T >= +0.04 with one-sided
p <= 0.05 and a bootstrap lower bound above 0. Neither rule meets it. Both
bootstrap CIs exclude +0.10, so by the pre-stated reporting rule this is
"no meaningful increment", not "inconclusive at this sample size".

Topology adds nothing of consequence over sequencing depth and clonal diversity.
Reviewer comment R2-2a is answered, in the reviewer's favour.

## The pre-specified shrinkage rule is degenerate

In 9 of 15 diagnostic folds `lambda.1se` shrinks every penalised coefficient to
zero, leaving only the two unpenalised depth terms, so the "full" model is the
depth model. `lambda.min` retains 7.7 of 9 coefficients on average. The +0.0022
is therefore uninformative rather than evidence of absence; `lambda.min` is the
honest read and is logged as post-hoc. Both are reported, pass or fail.

In-fold selection is stable regardless: `d50`, `gini` and `shannon_clonality`
are chosen in 15/15 folds, `n_communities_resid` in 13/15, `n_components_resid`
and `cdr3_len_sd` in 11/15.

## Family D is the stronger signal

Univariate on the working set, holdout untouched:

| feature | AUC | rho to depth | p | BH q |
|---|---|---|---|---|
| shannon_clonality | 0.660 | -0.251 | 0.00070 | 0.0047 |
| gini | 0.656 | -0.184 | 0.00091 | 0.0047 |
| d50 | 0.652 | 0.168 | 0.0013 | 0.0047 |
| cdr3_len_sd | 0.622 | 0.019 | 0.0099 | 0.027 |
| top10_cum_freq | 0.602 | -0.510 | 0.032 | 0.069 |
| log_n_nodes (depth) | 0.527 | - | 0.563 | - |

Depth alone does not separate the groups. The top three are not depth proxies.

## Holdout, one shot, descriptive sign check only

| | AUC | 95% CI | Brier skill | cal. slope |
|---|---|---|---|---|
| lambda.1se | 0.7083 | [0.5388, 0.8779] | +0.125 | 2.91 |
| lambda.min | 0.7889 | [0.6358, 0.9420] | +0.217 | 1.54 |

Both exceed 0.5 and the 0.656 one-sided critical value. Two cautions. The
holdout point estimate exceeds the 151-patient CV estimate (0.654), which is
favourable noise at n = 38; the CV figure is the better estimate. And the
holdout tested the combined model, so it validates direction, not topology's
increment.

## Calibration

All out-of-fold, working set. Contrast with the locked published model, whose
Brier skill was **-0.043** with 4-9% sensitivity at its threshold.

| arm | AUC | intercept | slope | Brier skill |
|---|---|---|---|---|
| depth | 0.5594 | -0.029 | +0.645 | +0.0189 |
| depth + D | 0.6444 | -0.049 | +0.512 | +0.0499 |
| depth + D + T | 0.6537 | -0.010 | +0.736 | +0.0716 |
| depth + D + V | 0.6523 | -0.008 | +0.776 | +0.0533 |

(lambda.min arm shown; see `secondaries.rds` for lambda.1se.)

## The replication failure

Family D does not replicate in direction in Sanders T0 PBMC (n = 54, 21 events).

| feature | Sigdel | Sanders |
|---|---|---|
| shannon_clonality | higher in STA | higher in AR |
| gini | higher in STA | higher in AR |
| d50 | higher in AR | higher in STA |

Opposite on all three. Nothing survives BH in Sanders (min q = 0.316), which is
expected at that sample size, but the sign flip is the problem and it trips the
pre-specified sign-agreement disqualifier.

Our Sigdel direction agrees with the source publication (Sigdel Figure 2A:
"trend towards higher clonality in stable subjects"), so Sanders is the outlier.
Three confounded explanations: different endpoint (composite with 15 Borderline
vs rejection-only), different material (PBMC vs whole-blood clot, T-cell
fraction 0.42 vs 0.17-0.22), and Sigdel's CMV imbalance (51% vs 26% naive,
p = 0.0005) with Figure 2B showing the clonality difference vanishing inside
both CMV strata.

## Size floor, every rung

Working set, lambda.1se / lambda.min Delta_T:

| floor | n | AR | STA | dropped AR | dropped STA | Fisher p | Delta (1se) | Delta (min) |
|---|---|---|---|---|---|---|---|---|
| 0 | 151 | 73 | 78 | 0 | 0 | - | +0.0116 | +0.0093 |
| 1,000 | 135 | 61 | 74 | 12 | 4 | 0.0331 | +0.0142 | +0.0042 |
| 5,000 | 128 | 57 | 71 | 16 | 7 | 0.0400 | +0.0094 | +0.0032 |
| 7,660 | 127 | 56 | 71 | 17 | 7 | 0.0246 | +0.0055 | -0.0050 |

The floor is outcome-associated at every rung. Delta does not improve at any of
them, and goes negative at 7,660 under lambda.min.
