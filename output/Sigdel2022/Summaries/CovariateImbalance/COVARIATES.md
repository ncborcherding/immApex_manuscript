# Covariate imbalance: can Sigdel's Table 1 generate the repertoire contrast?

Run 2026-11-17. Regenerated end to end by [scripts/07_covariate_imbalance.R](../../../../scripts/07_covariate_imbalance.R).
Every label-bearing estimate uses the 122 working-set patients at matched depth. The 38-patient
holdout was not reopened.

## Verdict

**No single covariate can generate the contrast. A spread configuration across all five is not
excluded, but it needs effects at 54-81% of the largest covariate effect ever measured in the
derivation cohort, all pushing the same way.** The data narrow the question and do not close it.

Report Sigdel as **partly confounded by age and unresolved on sex, ethnicity and CMV**, not as
explained away by case mix and not as independent validation.

## Reporting rules, fixed before the numbers existed

| | rule | outcome |
|---|---|---|
| R1 | No share of the gap as a headline, and no bare percentage anywhere | applied |
| R2 | "Bound" is banned for anything under an assumed slope, dependence or age distribution | applied |
| R3 | If a share's interval covers both 0% and 100%, no share is reported | **fired** (6 of 7 features) |
| R4 | No normal-theory interval on a ratio or variance. Permutation or paired bootstrap only | **fired twice** |
| R5 | The holdout is not reopened | applied, one artifact exposure disclosed |

## 1. What the imbalance actually is

The paper calls the cohorts demographically matched. Recomputing each p-value from the published
counts:

| covariate | STA | AR | published p | recomputed |
|---|---|---|---|---|
| recipient age, yr | 40.6 ± 19.7 | 30.2 ± 18.4 | 0.0002 | 0.00015 |
| male, % | 70.0 | 47.0 | 0.0015 | 0.00096 |
| CMV-naive, % (from the text) | 26 | 51 | 0.0005 | 0.00028 |
| ethnicity (Hispanic 20→46) | | | 0.004 | **9.9e-05** |
| transplant type (DDRT 47→58) | | | 0.0087 | **0.136** |
| post-transplant time, creatinine | | | | excluded: measured at the biopsy |

Transplant type does not reproduce: Pearson 0.139, Fisher 0.136, likelihood-ratio 0.137, and no
collapse of the 3×2 reaches 0.05. Ethnicity is 40-fold more extreme than published. The imbalanced
set is age, sex, ethnicity and CMV.

## 2. Only age is transportable, and its slope is marginal

| covariate | in Sanders? | support overlap | transportable? |
|---|---|---|---|
| age | yes | 19–74, **zero patients under 18** | among adults only |
| sex | **no column at all** | — | no |
| CMV serostatus | **no column**; the VDJdb proxy was withdrawn (AUC 0.572) | — | no |
| Hispanic ethnicity | Race only, **no Hispanic category** | — | no |
| transplant type | Donor Type yes/no, 3 of 53 | negligible | no, and not imbalanced |

Age on PC1, n = 53: **+0.0486 units/yr (SE 0.0236, p = 0.045)** marginally, falling to +0.0158
(p = 0.520) adjusted for induction and +0.0086 (p = 0.775) fully adjusted. VIF(age | induction) is
1.22, so that is a real partial-effect reduction rather than collinearity. Induction is assigned
**at transplant, after the baseline draw**, so conditioning on it is descendant adjustment and the
marginal slope is the defensible transport vehicle. The marginal slope reaches significance; no
adjusted version does.

## 3. The age share is label-free and must not be read as an attribution

Transported across the reconstructed adult-age difference, age corresponds to **32.5% of the
contrast, paired bootstrap interval 5% to 129%** (reference age 18; 28.5% at reference 30, 38.5% at
reference 0).

That number carries no information about the Sigdel signal. Its numerator is a constant −0.151 SD
built entirely from the Sanders slope and Table 1 marginals; the labels enter only through the
denominator. Permuting the Sigdel outcome 20,000 times gives a null share with median 30.7%
against the observed 32.5%, **P(|null| ≥ |observed|) = 0.990**, and 59% of null draws exceed 100%.
The statistic reproduces its own headline value on randomised labels. It says the imbalance is
large enough to matter in a cohort of this kind. It does not say it generated this signal.

## 4. What the unmeasured covariates would have to do

All effects below are in **Sigdel pooled PC1 SD** (3.083). Sanders values are converted by ×0.799,
since the two cohorts have different PC1 spreads.

| quantity | effect | AUC | ÷ ceiling |
|---|---|---|---|
| **observed Sigdel contrast, the thing to be explained** | 0.464 | 0.629 | 0.64 |
| required of paediatric status acting alone | 4.735 | 1.000 | **6.5×** |
| required of sex acting alone | 2.018 | 0.923 | **2.8×** |
| required of CMV-naive acting alone | 1.856 | 0.905 | **2.5×** |
| required of Hispanic ethnicity acting alone | 1.785 | 0.897 | **2.4×** |
| required, largest component of the joint configuration, no age deduction | 0.589 | 0.662 | 0.81 |
| required, largest component of the joint configuration, 33.6% age deduction | 0.391 | 0.609 | 0.54 |
| **ceiling: largest covariate effect measured in Sanders** (induction Simulect, p = 0.001) | 0.730 | 0.697 | 1.00 |
| median covariate effect measured in Sanders | 0.158 | 0.544 | 0.22 |
| age across the 10.4-year gap | 0.164 | 0.546 | 0.22 |

**No single covariate works.** Each would need 2.4 to 6.5 times the largest effect the derivation
cohort has ever measured on this axis. **A spread configuration is not excluded**: the
minimum-norm solution puts its largest component at 0.59 SD without an age deduction and 0.39 with
one, which is 54–81% of the ceiling. That is possible, and it requires all five covariates aligned.

They would be aligned. AR patients are younger, less male and more CMV-naive, and each predicts
lower clonality, the observed direction. Age and CMV are not independent axes, since both act on
naive-to-memory composition, so their alignment is expected rather than a lucky coincidence.

## 5. The second moment is the only label-bearing test, and it rules out the concentrated cases

Under the same additive model that generates the mean decomposition,
dV = Σ δ²ⱼ Δqⱼ where Δq = p_AR(1−p_AR) − p_STA(1−p_STA). So every configuration that explains the
whole contrast as a covariate location shift makes a prediction for the variance difference.
Observed **dV = −0.372 SD²** (SD_AR 0.863 against SD_STA 1.056; bootstrap 95% CI −0.893 to +0.155).

| configuration | largest δ | implied dV | bootstrap p |
|---|---|---|---|
| paediatric alone | 4.73 | +1.213 | **0.0000** |
| Hispanic alone | 1.79 | +0.282 | **0.015** |
| CMV-naive alone | 1.86 | +0.198 | **0.033** |
| sex alone | 2.02 | +0.159 | **0.047** |
| equal effects, all five | 0.95 | +0.211 | **0.029** |
| minimum-norm joint, all five | 0.59 | +0.062 | 0.105 |
| DDRT alone | 4.22 | −0.098 | 0.307 |

The rejection arm is the **less** variable one, which is the opposite of what a strong covariate
location shift produces. Every concentrated configuration is rejected. The spread minimum-norm
configuration is not (p = 0.105), and neither is DDRT, which is unconstrained because its Δq is
nearly zero and which is not significantly imbalanced anyway.

This test assumes σ²(AR) = σ²(STA) absent confounding. Allowing outcome-driven heteroscedasticity
h, the covariate-generated share consistent with dV is up to 173% of the contrast at h = 0 and 110%
at h = 0.10, and there is no budget at all at h = 0.25. So the variance route constrains the shape
of the confounding without closing the question either.

## 6. What is not identified

- **The paediatric fraction.** An LP over every distribution on the published integer support
  matching the reported mean, SD and median gives P(age < 18) ∈ **[0.000, 0.500]** for AR and
  **[0.000, 0.397]** for STA. The unimodal mixture fit (AR 27.3%, STA 17.5%) reproduces all three
  moments to machine precision but only under an assumption Table 1 does not license. It is one
  point in a 90-point set and is labelled reconstructed wherever it appears.
- **Sex, CMV serostatus, Hispanic ethnicity.** No column in the derivation cohort. Only the
  aggregate requirement can be stated.
- **The total covariate share.** Six of seven features have an interval covering both 0% and 100%
  (PC1: −63% to +129%). Rule R3 fires; no share is reported.

## 7. Corrections to earlier work in this project

- **A file-glob bug dropped four Sanders patients.** The pre-transplant PBMC pattern
  `-PBMC-(00PreTx|PreTx)_` misses 20R, 27R, 30R and 32R, which spell the timepoint `00-PreTx` with
  a hyphen. All four carry ~120,000 templates, six times the matched depth. The analysis set is
  **53 of 54**, not 49; only 26R (11,054 templates) genuinely fails the depth floor. The age slope
  moves from p = 0.062 to **p = 0.045**, so the earlier statement that the slope is not significant
  under any specification was wrong for the marginal fit. An earlier check of mine appeared to
  confirm the four were missing because it applied the same buggy pattern on both sides.
  `scripts/07_covariate_imbalance.R` now asserts `length(sa) == 54`.
- **The first age reconstruction was an optimiser failure.** A Monte Carlo objective drew fresh
  variates inside every evaluation, so Nelder-Mead optimised a noisy surface and returned AR = 41.6%
  paediatric with a fitted SD of 19.6 against a target of 18.4. The analytic solve gives 27.3% and
  hits all three moments. The paediatric imbalance falls from +0.244 to **+0.098**, which raises the
  paediatric-alone requirement from 2.0 to 4.7 SD and strengthens the conclusion.
- **PC1 is 76.6% of Family D variance, not 86.2%.** The figure on record does not reproduce under
  any construction tested (66.1% raw, 76.6% with logged Hill numbers, 91.0% on the 9 clonality
  features). ρ(hill_q0, gini) = −0.9996, not −1.000. The one-axis conclusion stands; the number does
  not.
- **"Sanders detects no covariate effect once mutually adjusted" is withdrawn.** The τ = 0.000 was a
  negative variance component (−1.18) truncated at zero, 87% of whose noise floor came from one
  near-aliased coefficient. It is an uninformative estimator at n = 53 with 10 coefficients, not an
  absent effect.
- **Effects were compared across two different rulers.** Required effects are in Sigdel PC1 SD
  (3.083) and Sanders effects in Sanders PC1 SD (2.464). Everything in section 4 is now in Sigdel
  units; the Sanders ceiling is 0.730, not 0.914.
- **The rank-discordance test was computed against the wrong null.** Permuting feature labels gave
  ρ = −0.764 at p = 0.0105. Permuting the Sigdel outcome, which preserves the correlation among 11
  features that carry roughly one axis, gives **p = 0.225** with a null SD of 0.606. The direction
  is what age predicts; the test has essentially no power. Third instance in this project of a wrong
  null producing a significant number.

## 8. Limits

- Matched depth drops 29 of the 151 working-set patients, **AR 20/73 against STA 9/78, Fisher
  p = 0.022**, while depth does not differ by arm among survivors (Wilcoxon p = 0.339). The realised
  covariate mix of the analysed 122 is unobserved and need not match Table 1's 200. Paediatric draws
  are small-volume and low-yield, which would deplete AR specifically.
- The decomposition is additive and treats the five covariates as independent contributors. Age,
  ethnicity and CMV serostatus co-travel, and CMV serostatus is partly a function of age and
  ethnicity, so the per-covariate requirements are not independent quantities. Residualising on age
  would raise the requirement.
- The age transport assumes the slope carries across tissue (PBMC to whole-blood clot), across assay
  version, and into an age range where the derivation cohort has zero observations. It is an
  extrapolated transport, not a measured one, and the word "identified" should not be read as
  conferring the credibility of a measurement.
- A sealed-holdout exposure through an artifact: the first export shipped all 155 rarefied Sigdel
  rows including 33 holdout rows with computed features. No estimate used them and the working-only
  contrast reproduces exactly. The file is split and the sealed half moved to
  `output/Sigdel2022/Sealed/`. Third exposure event; declare in Methods.

## 9. The paragraph the manuscript commits to regardless of the numbers

The Sigdel arms differ on recipient age, sex, CMV serostatus and ethnicity, all in the same
direction with respect to clonality, and per-patient values are unavailable in the deposited data.
The derivation cohort measures only age among them, has no patients under 18, and its marginal age
slope on this axis is significant at p = 0.045 but does not survive adjustment. The covariate with
the strongest measured association to this axis in the derivation cohort, induction therapy, is one
the validation cohort does not report at all. No single imbalanced covariate could generate the
observed contrast at any effect size the derivation cohort has measured, and every concentrated
covariate explanation is contradicted by the second moment, since the rejection arm is the less
variable one. A configuration spread across all five covariates is not excluded. The contrast is
therefore reported as partly confounded by age and unresolved on sex, ethnicity and CMV, and this
cohort is treated as a confounded replication rather than independent validation. The source paper
describes these cohorts as demographically matched while its own Table 1 reports p = 0.0002, 0.0015
and 0.004 on three demographic rows.
