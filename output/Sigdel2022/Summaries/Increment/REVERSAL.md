# Chasing the reversal: what it actually is

Run 2026-11-17. Three adversarial critics attacked the leading explanation and an
adjudicator ruled on every objection. Several numbers below retract claims made
earlier in this project.

## Headline: there is no reversal to explain

The apparent reversal was a significant Sigdel effect set beside a Sanders
estimate that is statistically indistinguishable from zero and happens to carry
the opposite sign.

Pre-specified one-axis test at matched sequencing depth (both cohorts rarefied to
20,000 templates, PC1 of the standardised Family D features, 86.2% of variance):

| cohort | n (events) | beta | 95% CI | p |
|---|---|---|---|---|
| Sigdel working | 122 (53) | **-0.578** | [-0.990, -0.165] | 0.0061 |
| Sanders T0 PBMC | 53 (20) | +0.441 | **[-0.138, +1.021]** | 0.136 |
| heterogeneity | | | | **0.0050** |

p_het < 0.05 **and** the Sanders CI contains zero. Under the interpretation key
fixed before the test, that reads: **report non-replication, drop the reversal
framing.** TOST equivalence at a 0.3 SD margin also fails (p = 0.976), so the
cohorts cannot be called concordant either.

The strongest available statement is **non-replication with an upper bound**: the
Sanders CI excludes the Sigdel point estimate, so Sanders rules out an effect of
Sigdel's magnitude in Sigdel's direction while remaining consistent with no effect.
Sanders power to detect |beta| = 0.6 at n = 54 with 21 events is 0.50.

Rarefaction dropped 20 AR against 9 STA (Fisher p = 0.022). Every rarefied
estimate is conditional on that outcome-associated dropout and must be reported
with it.

## RETRACTED: the age-proxy transfer

An earlier analysis trained an elastic-net age model on the 54 Sanders patients,
applied it to Sigdel, obtained a predicted STA-minus-AR gap of +7.6 years against
a published +10.4, and called it independent confirmation that the diversity
signal is age. **That argument is withdrawn on four independent grounds, each
verified directly.**

1. **It does not run through clonality.** Exact decomposition of the +7.582-year
   gap as `sum_j beta_j * dZ_j`: `cdr3_len_sd` 53.1%, `gini` 32.4%, `hill_q1`
   29.7%, `simpson_clonality` **-25.3%** (wrong sign), and `shannon_clonality`
   **exactly 0.0%** (beta = 0). The strongest Sigdel discriminator, and the
   feature the age story was meant to explain, carries no weight at all.
2. **The procedure fails where truth is checkable.** Retraining the identical
   pipeline on `log10(total_templates)`, which IS measurable in Sigdel: per-sample
   r = 0.649, but the predicted group gap is -0.0057 against an actual +0.2479.
   **-2% recovery, wrong sign.** The transfer reproduces per-sample values and
   does not transport group contrasts.
3. **It is not reproducible.** Across 40 seeds the gap runs +1.21 to +7.93
   (median +4.11) with 20% of seeds giving p > 0.05. Across the lambda path it
   runs 0.00 to 8.27 to 1.05 while honest LOO r stays flat at 0.41-0.49. The best
   honest age model gives +1.05, i.e. 10% of the published gap. The reported
   configuration is a *worse* age model producing a *larger* gap.
4. **It overshoots what the hypothesis can generate.** A generative simulation
   under the pure-age hypothesis predicts a proxy gap of +3.81 [0.81, 6.74];
   P(>= 7.60) = 0.0057. A noisy proxy attenuates a contrast and cannot amplify
   one, so a 2x overshoot argues against the pure-age reading.

Also retracted: the predicted-age **adjustment** (shannon -0.625 -> -0.453 etc.).
Since `pred_age` contains zero `shannon_clonality`, that attenuation runs through
collinearity with `cdr3_len_sd` and `gini`, not through age. It is not "partly
circular", it is unrelated to the coefficient it attenuates.

My permutation null for the proxy was also not norm-matched: permuting ages
shrinks the coefficient vector (median |beta| 6.09 vs 9.94) and the gap is linear
in beta, so permuted models cannot produce a large gap at any orientation. The
honest version of that point needs no null: the Sanders age direction has cosine
0.501 with the Sigdel mean-difference vector.

## What survives on age

Direct per-feature transport of the Sanders age slope, which never used the proxy:

- unrarefied: 26% (shannon), 38% (gini), 43% (d50)
- at matched depth: 27-37%, stable across 10k, 20k and 40k templates
- independent generative simulation: 37%

Three routes agree on roughly **a quarter to a third**. This is an **estimate, not
a bound**: the Sanders slope is fitted on ages 19-74 with zero patients under 19,
while Table 1 moments imply about 19% of Sigdel is paediatric, where the
age-richness gradient is far steeper. No quantitative attribution should be
stated as settled until per-patient Sigdel ages exist.

## CORRECTED: depth, and which depth

`log_n_nodes` (richness) was the wrong proxy. The operative axis is **templates
per clonotype**, i.e. library saturation:

| feature | Spearman rho with templates/clonotype |
|---|---|
| gini | +0.9969 |
| d50 | -0.9957 |
| shannon_clonality | +0.9533 |
| hill_q0 (richness) | -0.1777 |

Templates-per-clonotype alone gives AUC 0.640 (p = 0.0029) against outcome, where
`log_n_nodes` gave 0.527 (p = 0.563). AR libraries are low-yield three times as
often (15/73 vs 5/78 below 5,000 templates, Fisher p = 0.015).

**Depth is nevertheless not the explanation.** Three independent routes agree:
rarefaction at 2,500 and 25,000 templates, rarefaction at 10k/20k/40k, and direct
adjustment for `log(total_templates)` (which moves the betas by less than 0.01).

**Family D is one number, not eleven.** At matched depth PC1 carries 86.2% of
variance, and `rho(hill_q0, gini) = -1.000`. The six "independent" heterogeneity
tests are one test reported six times. Make `gini` or `d50` the headline feature,
not `shannon_clonality`, whose between-group variance ratio of 0.42 (p < 0.001)
means its logistic beta mixes dispersion with location.

## WITHDRAWN: the CMV elimination

CMV was eliminated using VDJdb-derived `CMV_viral_fraction`. That proxy has no
demonstrated sensitivity to CMV status:

- Sigdel, against a published 25-point serostatus gap (51% vs 26% CMV-naive,
  p = 0.0005): AUC 0.572 (p = 0.125); the strict V-matched variant AUC 0.518
  (p = 0.70).
- Sanders, against age, which drives CMV seroprevalence: rho = +0.060 (p = 0.665).

A proxy blind to both a known serostatus difference and the age gradient cannot
rule CMV out. **CMV returns to the open-confounder list alongside age.**

## Explanations still standing

Not individually testable with the data we hold, listed without ranking:

- The Sigdel case-control covariate imbalance **taken as a whole**, not age alone:
  age p = 0.0002, sex p = 0.0015, CMV p = 0.0005, ethnicity p = 0.004, transplant
  type p = 0.0087, all group-level only.
- **Platform, v2 vs v4.** `cdr3_len_sd` dispersion is 1.5x wider in Sigdel v2
  (SD 0.109, range 1.353-2.398) than Sanders v4 (SD 0.072, range 1.515-1.921),
  and it is the single feature that fails in the sealed holdout. A primer
  length-bias artifact would explain both in one stroke. Untested.
- **Library-yield asymmetry**, which cannot be separated from input T-cell content
  because `fractionNucleated` is empty in every deposited v2 export.

## Eliminated, and still eliminated

- Endpoint: excluding Sanders' 15 Borderline patients leaves the betas the same sign.
- Within-Sanders age confounding: age does not differ by outcome (p = 0.68).
- Within-Sanders tissue: kidney biopsies give the same signs as PBMC.
- Sanders multi-file pooling: every Family D unit is exactly one file.
- Sigdel D0 prep: uniformly "standard" in both arms.
- Sequencing depth: survives rarefaction and direct adjustment.

## Procedural note for Methods

The sealed 38-patient holdout was opened once for the primary prediction model,
and a critic subsequently used it for a covariate diagnostic (the `pred_age` gap).
That second use must be declared explicitly or a reviewer will read it as
unsealing.
