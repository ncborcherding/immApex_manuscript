# CDR3 platform test: does the v2/v4 assay difference explain `cdr3_len_sd`?

Run 2026-11-17. Adjudicator test 4. Scope: Sanders v4 pre-transplant PBMC (n=54 files, 1 per
patient) against Sigdel v2 D0 whole-blood clot (n=189). All quantities recomputed from the raw
immunoSEQ exports, not from cached objects.

## Verdict

**The trigger condition is not met. `cdr3_len_sd` is not retired.**

The 1.5x dispersion gap that motivated this test does not survive matched depth with harmonised
gene calling, and it does not concentrate in the component that carries the outcome signal.
Two V genes do differ between the assays, but removing them changes nothing. The single holdout
failure is left unexplained, which now reads as sampling variability at n=38 rather than artifact.

## Harmonisation applied

Everything below is computed after all five of these, which the original feature had none of:

- Productive only (`sequenceStatus == "In"`, no stop codons, non-empty CDR3).
- Length as `nchar(aminoAcid)`. Both platforms report `cdr3Length` as exactly 3x the amino-acid
  length, so the convention was already shared, but computing it directly removes the question.
- Templates as `inputTemplateEstimate` (Sanders) and `estimatedNumberGenomes` (Sigdel). Verified
  identical to each file's `count` column in both exports.
- V and J at gene level, primary call of any tie string. The cached project objects collapse to
  family level (`TRBV5`), which would have hidden a gene-specific artifact entirely.
- Restricted to V-J combinations seen in at least half the samples of **both** cohorts.

Two sanity results fall out of the harmonisation itself:

| | Sanders v4 | Sigdel v2 |
|---|---|---|
| templates with both genes resolved (median) | 86.5% | 85.9% |
| V-gene tie rate, template-weighted (median) | 6.41% | 6.37% |
| shared V-J combinations | 655 of 680 | 655 of 657 |
| template coverage retained by the restriction | 99.93% | 99.94% |

The assays call genes at the same rate and use the same V-J vocabulary. The shared-V-J restriction
is effectively a no-op, so it is not doing hidden work in anything that follows.

Rarefaction depth 20,000 templates, 10 independent subsamples per patient, averaged. Retains
53/54 Sanders and 151/189 Sigdel. Repeated at 10,000 (53/54 and 161/189) with no change.

## 1. There is no mean offset

| | Sanders | Sigdel | p |
|---|---|---|---|
| `cdr3_len_sd` (aa) | 1.7550 | 1.7649 | 0.47 |
| `cdr3_len_mean` (aa) | 14.481 | 14.402 | - |
| Var(L), within-V component | 2.669 | 2.650 | 0.71 |
| Var(L), between-V component | 0.416 | 0.477 | 0.21 |

A primer-binding difference that shifted measured CDR3 length would appear here. Nothing does.

## 2. The dispersion gap does not survive a distribution-free test

| test | statistic | p |
|---|---|---|
| F-test on SD ratio | 1.44 | **0.003** |
| permutation on SD ratio, B=20,000 | 1.44 | 0.115 |
| Brown-Forsythe (median-centred Levene) | - | 0.201 |
| IQR ratio | 1.34 | - |
| 5th-95th percentile range ratio | 1.23 | - |

The F-test is the only one that fires, and it is the one that assumes normal tails. The quantiles
show why: Sanders 1.666 / 1.709 / 1.748 / 1.789 / 1.894 against Sigdel 1.618 / 1.714 / 1.769 /
1.821 / 1.899. The distributions nearly coincide and the gap is carried by a handful of low-lying
Sigdel samples.

Split by outcome, the ordering is case-mix shaped rather than platform shaped: SD of `cdr3_len_sd`
is 0.0762 in Sanders, 0.0988 in Sigdel STA (ratio 1.30, p=0.20) and 0.1178 in Sigdel AR
(ratio 1.55, p=0.24). Neither reaches significance and the two cohorts cannot be separated from
their case mix at these sample sizes.

## 3. Two V genes do differ, and they do not matter

Per-gene mean-length offset across the 55 shared V genes: median -0.115 aa, IQR [-0.169, -0.028].
Two genes sit far outside that:

| gene | usage Sanders | usage Sigdel | mean length Sa | mean length Si | within-gene Var Sa | Var Si |
|---|---|---|---|---|---|---|
| TCRBV11-02 | 0.0241 | 0.0035 | 14.63 | 16.23 | 2.83 | 4.18 |
| TCRBV23-01 | 0.0069 | 0.0023 | 15.75 | 15.21 | 1.92 | 5.47 |

A 7-fold usage drop with a +1.60 aa length shift in the same gene is a gene-calling difference
between the assay versions, not biology. The top 5 of 55 genes hold 43% of the total per-gene
dispersion contribution where uniform would be 9%, so the per-gene effect **is** concentrated,
exactly as the test anticipated.

It still changes nothing. Dropping both genes and re-rarefying:

| | with | without |
|---|---|---|
| platform SD ratio | 1.44 | 1.42 |
| Sigdel AR-vs-STA beta | +0.483 (p=0.047) | +0.470 (p=0.043) |

The concentration is real and sits in the wrong place. It lands in the within-V variance term,
and the within-V term is the one that shows **no** platform difference (F=1.37, p=0.19). The
excess between-sample spread, such as it is, sits 80% in the between-V term, which is V-gene
usage, not length measurement.

## 4. The Sigdel outcome contrast survives every adjustment

n=118 (the 151-patient working set intersected with depth >= 20,000). Logistic, per 1 SD, AR=1.

| model | beta | p |
|---|---|---|
| `cdr3_len_sd`, matched depth, shared V-J | +0.483 | 0.047 |
| stored unrarefied feature, same patients | +0.462 | 0.045 |
| suspect genes removed | +0.470 | 0.043 |
| + length-distribution moments (mean, skew, kurtosis) | +0.868 | 0.007 |
| + V-usage composition (CLR PC1-5) | +0.404 | 0.117 |
| + `log_n_nodes` | +0.409 | 0.087 |
| **within-V component alone** | +0.527 | 0.021 |
| **within-V + V-usage PC1-5** | +0.537 | 0.037 |
| between-V component alone | -0.111 | 0.571 |

Rarefied and stored versions correlate at r=0.919, so the feature is not a depth statistic in
disguise. Residualising on the cohort length-distribution moments, which is the adjustment the
test specified, **strengthens** the contrast rather than removing it.

The signal is entirely in the within-V term. V-usage composition explains only R^2=0.118 of
`cdr3_len_sd`, and adjusting the within-V contrast for it leaves the coefficient untouched
(+0.527 to +0.537). So the feature is not Sigdel's published V-gene usage finding wearing a
length label.

## 5. One result I nearly reported and then killed

An F-test said the between-V variance component is 3.89x more variable in AR than STA with
identical means, p=4e-7. That is one patient. The top AR value is 4.03 against a next value of
1.06, three samples carry 95% of the AR variance, trimming three per tail flips the ratio to 0.72
(p=0.92), and on the log scale it is 1.09 (p=0.40, Brown-Forsythe 0.46). Nothing there.

The same correction applies to section 2: the F-test and the permutation test disagree in both
places, and in both places the permutation test is right.

## Limits

- Matched depth drops 33 of the 151 working-set patients, AR 21/73 against STA 12/78, Fisher
  p=0.0515. Differential and borderline, same direction as the earlier rarefaction dropout.
- The surviving contrast is a single marginal test at n=118, p=0.047, which goes to 0.087 under
  depth adjustment. It is not strong evidence of anything on its own.
- Sanders pre-Tx is PBMC and Sigdel D0 is whole-blood clot. Matched depth does not make those the
  same input material, and no result here separates assay version from sample type.
- Holdout untouched. Every label-bearing analysis is restricted to the 151 working set.

## What this changes

- `cdr3_len_sd` stays in Family D. It was the largest single contributor (53.1%) to the retracted
  age-transfer gap, so retiring it would have retired that driver too. It does not.
- The sealed-holdout failure of this one feature has no artifact explanation. At n=38 with 18
  events, one feature failing is unremarkable.
- Report the TCRBV11-02 and TCRBV23-01 discrepancy in Methods as a cross-platform caveat. It is a
  real v2/v4 difference, it is the kind of thing a reviewer will ask about, and we can say in one
  sentence that excluding both leaves every result unchanged.
