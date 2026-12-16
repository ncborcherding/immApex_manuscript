#!/usr/bin/env python
"""
15_embed_esm.py -- Phase 4 step 2

Embed CDR3 fragments with ESM-2 and cache by sequence string.

A per-sequence embedding is a PURE FUNCTION of the string. It does not depend on
which patient the sequence came from, which cohort, or which fold. So the cache
is leakage-proof and is deliberately shared across cohorts and folds; this is
stated here so it is not re-litigated later.

Mean-pools over residue positions, excluding the BOS/EOS special tokens and any
padding. Model esm2_t12_35M_UR50D (480-dim): a 10-15mer CDR3 gives a 650M model
little extra, and a gate has to run in minutes. t33_650M is the declared
sensitivity, not the primary.

Usage: python scripts/15_embed_esm.py vocab.txt [--model esm2_t12_35M_UR50D]
"""
import sys, time, argparse
from pathlib import Path
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModel

ap = argparse.ArgumentParser()
ap.add_argument("vocab")
ap.add_argument("--model", default="facebook/esm2_t12_35M_UR50D")
ap.add_argument("--cache", default="output/Objects/ESM/emb_cache.npz")
ap.add_argument("--batch", type=int, default=256)
ap.add_argument("--device", default="cpu",
                help="cpu by default ON PURPOSE. At batch 512 on MPS, 1,393 of "
                     "134,133 sequences (1.04%) came back corrupt: 931 non-finite "
                     "and 462 FINITE BUT ~1e36. The same sequences on CPU, and on "
                     "MPS in a small batch, are normal and agree to 1.9e-6. A "
                     "finiteness check would have missed the 462, so the corruption "
                     "is not reliably detectable after the fact. Correctness over "
                     "the 33s runtime.")
a = ap.parse_args()

seqs = [s.strip() for s in open(a.vocab) if s.strip()]
print(f"vocabulary: {len(seqs):,} sequences", flush=True)

cache_path = Path(a.cache)
cached = {}
if cache_path.exists():
    z = np.load(cache_path, allow_pickle=True)
    cached = {s: i for i, s in enumerate(z["seqs"])}
    vecs_old = z["vecs"]
    print(f"cache: {len(cached):,} sequences already embedded", flush=True)
else:
    vecs_old = None

todo = [s for s in seqs if s not in cached]
print(f"to embed: {len(todo):,}", flush=True)

if todo:
    dev = a.device
    tok = AutoTokenizer.from_pretrained(a.model)
    mdl = AutoModel.from_pretrained(a.model).to(dev).eval()
    dim = mdl.config.hidden_size
    print(f"model {a.model} on {dev}, hidden {dim}", flush=True)

    out = np.zeros((len(todo), dim), dtype=np.float32)
    t0 = time.time()
    # group by length so padding is minimal and pooling is exact
    order = sorted(range(len(todo)), key=lambda i: len(todo[i]))
    with torch.no_grad():
        for b0 in range(0, len(order), a.batch):
            idx = order[b0:b0 + a.batch]
            batch = [todo[i] for i in idx]
            enc = tok(batch, return_tensors="pt", padding=True).to(dev)
            h = mdl(**enc).last_hidden_state              # B x L x D
            m = enc["attention_mask"].clone()
            m[:, 0] = 0                                    # drop BOS
            lens = enc["attention_mask"].sum(1) - 1
            m[torch.arange(m.size(0), device=m.device), lens] = 0   # drop EOS
            mf = m.unsqueeze(-1).float()
            pooled = (h * mf).sum(1) / mf.sum(1).clamp(min=1)
            out[idx] = pooled.float().cpu().numpy()
            if (b0 // a.batch) % 20 == 0:
                done = b0 + len(idx)
                el = time.time() - t0
                print(f"  {done:,}/{len(todo):,}  {el:.0f}s  eta {el/max(done,1)*(len(todo)-done):.0f}s", flush=True)
    print(f"embedded {len(todo):,} in {time.time()-t0:.0f}s", flush=True)

    # Guard the class of error that produced this code path. Well-behaved ESM-2
    # mean-pooled embeddings sit within about |6.5|; 1e36 is not a tail, it is a
    # broken kernel. Both conditions are checked because the MPS failure produced
    # each independently.
    nonfinite = ~np.isfinite(out).all(1)
    huge = (np.abs(out) > 1e3).any(1)
    if nonfinite.any() or huge.any():
        raise SystemExit(f"ABORT: {nonfinite.sum()} non-finite and {huge.sum()} "
                         f"out-of-range embeddings on device '{dev}'. Not caching.")
    print(f"  sanity: all finite, max abs {np.abs(out).max():.3f}", flush=True)

    all_seqs = (list(z["seqs"]) if vecs_old is not None else []) + todo
    all_vecs = np.vstack([vecs_old, out]) if vecs_old is not None else out
else:
    all_seqs, all_vecs = list(z["seqs"]), vecs_old

cache_path.parent.mkdir(parents=True, exist_ok=True)
np.savez_compressed(cache_path, seqs=np.array(all_seqs, dtype=object), vecs=all_vecs)
print(f"cache now {len(all_seqs):,} x {all_vecs.shape[1]} -> {cache_path}", flush=True)
