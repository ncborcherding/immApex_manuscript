# Fu 2026 clinical metadata, transcribed

Source: Jiao/Fu et al., Am J Transplant 26(2026):2524-2535, Supplementary
Table S1 and the Results text. Transcribed by hand on 2026-12-15.

- `clinical.csv` — Supplementary Table S1 verbatim, 13 enrolled patients.
- `hla.csv` — serological HLA-A and HLA-B for recipient and donor, plus the
  allotype-specific antibodies used to separate donor from recipient cells.
- `events.csv` — ACR, DSA, CLAD and death with postoperative day. **Two
  sources, both kept.** The table lists one representative rejection episode
  per patient; the Results text names more, and the two disagree on Pt7
  (POD23 in the table, POD22 in the text). Every row carries its `source` so
  the disagreement stays visible instead of being silently reconciled.

## Not available

FEV1 over time appears only as a plot (Supplementary Fig S10D) and is not
tabulated anywhere in the supplement. The published BAL HvG to FEV1 result
(Spearman R-squared 0.479, p = 0.0015; 15 percent HvG cutoff giving AUC 0.83)
therefore cannot be reproduced or extended here without the underlying values.
Treat FEV1 as out of scope unless the authors supply it.

## Patients with TCR data

8 of 13: Pt1, Pt4, Pt7, Pt8, Pt9, Pt11, Pt12, Pt13. Pt2 and Pt5 were excluded
by the authors for early death and limited specimens. Of the 8, five had an
ACR episode (Pt4, Pt7, Pt8, Pt9, Pt13), three did not (Pt1, Pt11, Pt12), one
developed CLAD (Pt4) and two died (Pt4, Pt13).
