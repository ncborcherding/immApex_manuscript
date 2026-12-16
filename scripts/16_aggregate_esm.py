#!/usr/bin/env python
"""
16_aggregate_esm.py -- Phase 4 step 3

Collapse per-sequence embeddings to one vector per patient, using ONLY that
patient's own sequences. Three blocks:
  wmean_*  abundance-weighted mean   (primary)
  umean_*  unweighted mean           (secondary)
  sd_*     per-dimension SD          (secondary)

Averaged over the rarefaction repeats, so repeat-to-repeat subsampling noise is
averaged out rather than carried into the features.

Nothing here is fitted across patients. No k-means, no Leiden, no UMAP, no
pooled cluster occupancy. Any of those would reintroduce the groupWeights leak.
"""
import argparse
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("corpus_csv")
ap.add_argument("out_csv")
ap.add_argument("--cache", default="output/Objects/ESM/emb_cache.npz")
a = ap.parse_args()

z = np.load(a.cache, allow_pickle=True)
idx = {s: i for i, s in enumerate(z["seqs"])}
V = z["vecs"]
D = V.shape[1]

df = pd.read_csv(a.corpus_csv)
miss = set(df["seq"].unique()) - set(idx)
if miss:
    raise SystemExit(f"{len(miss)} sequences are not in the embedding cache")
df["row"] = df["seq"].map(idx)
print(f"{len(df):,} rows | {df.sample_id.nunique()} patients | {D} dims", flush=True)

recs = []
for (sid, co), g in df.groupby(["sample_id", "cohort"], sort=True):
    wm, um, sdv = [], [], []
    for _, gr in g.groupby("rep"):
        E = V[gr["row"].to_numpy()]
        w = gr["weight"].to_numpy().astype(np.float64)
        w = w / w.sum()
        wm.append(E.T @ w)
        um.append(E.mean(0))
        sdv.append(E.std(0))
    recs.append([sid, co] + list(np.mean(wm, 0)) + list(np.mean(um, 0)) + list(np.mean(sdv, 0)))

cols = (["sample_id", "cohort"] + [f"wmean_{i}" for i in range(D)]
        + [f"umean_{i}" for i in range(D)] + [f"sd_{i}" for i in range(D)])
out = pd.DataFrame(recs, columns=cols)
out.to_csv(a.out_csv, index=False)
print(f"wrote {a.out_csv}: {out.shape[0]} x {out.shape[1]-2}", flush=True)
