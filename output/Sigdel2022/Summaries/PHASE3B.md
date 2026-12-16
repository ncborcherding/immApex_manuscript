# Phase 3b — the diagnostic delta arm

Run 2026-11-19. Nothing committed.

## What this arm asks, and what it does not

**Does the repertoire change at rejection** — not does baseline predict it. The AR
second draw is concurrent with the rejection episode; the STA second draw is a
scheduled 6-month visit. F16 holds: this is never merged with the prognostic D0
result and is never described as prediction.

## Structure, verified rather than assumed

| arm | n | first draw | second draw | prep |
|:--|--:|:--|:--|:--|
| AR | 44 | D0 | at-rejection | standard → standard |
| STA | 49 | D0 | scheduled 6M | standard → standard |

93 patients, prep constant within **every** patient. The arm the plan forbids,
AR D0 → scheduled 6M, is 33 patients and **33 of 33 clot**; at 6M overall, prep
predicts group with zero error on 84 samples.

## F15 could not be evaluated

The gate: if the delta separates the arms at AUC ≥ 0.70 from draw **timing**
alone, that is confounding by indication and the arm reports nothing.

**Sigdel has no draw time for the at-rejection samples.** All 50 carry
`timepoint = NA`, the filename tag is literally `AR`, and `label_source` is
"filename" for all 327 samples — there is no clinical metadata file at all.

So F15 is blocked, not passed. The nearest available evidence is Sanders, where
draw time *is* known:

| contrast | n | Family D alone | + depth change |
|:--|--:|--:|--:|
| delta(3M) vs delta(6M) | 82 | 0.4755 | 0.4995 |
| delta(3M) vs delta(12M) | 93 | 0.5951 | 0.6492 |
| delta(6M) vs delta(12M) | 81 | 0.4862 | 0.4862 |

Scheduled-draw timing does not drive the delta, all below the 0.70 bar. But that
compares **scheduled to scheduled**. The Sigdel AR draw is event-triggered, so
the timing of the draw and the biology of the rejection episode are inseparable
in these data. The proxy bounds one worry; it does not clear the gate.

## Result

Family D deltas, both draws rarefied to a common per-patient depth (median
20,000) before differencing.

```
n = 85 (36 AR, 49 STA)
AUC = 0.4850    permutation p = 0.6872    null mean 0.4863
```

**Null.** The observed value sits essentially on the null mean. The repertoire
delta does not distinguish a draw taken at rejection from a scheduled 6-month
draw. This agrees with Sanders' own delta analysis, which was already null
(+0.027 against a +0.121 null).

## One caution that did not matter here

The 1,000-template floor on the paired rarefaction drops 8 of 93 patients, and
**all 8 are AR** (44 → 36; STA stays at 49). That is the third time a depth-based
exclusion has fallen entirely on the AR arm in this cohort. It does not change a
null, but it would have mattered had the contrast been positive.

## Falsification status

| Rule | Verdict |
|:--|:--|
| F15 timing gate | **Unevaluable.** No draw time exists for the at-rejection samples |
| F16 framing | Held. Diagnostic only, never merged with the prognostic arm, never called prediction |
