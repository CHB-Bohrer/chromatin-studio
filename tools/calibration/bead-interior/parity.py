"""Parity of the batched reference with the CPU engine: the hp1_mark_density cases at hazard 1.0.

Usage: parity.py KILIC_H1.npz ENGINE_JSON OUT.json
Compares episode residence, association rate and bonds per episode (merge gap 1.0) with the
engine study run of 2026-11-22 (3 replicas x 5,000 units per case; mononucleosome x4, unmodified x2).
"""
import json, math, sys

import numpy as np

import calibrate as C
from episodes import episodes

reps, _ = C.load(sys.argv[1])
meta = json.load(open(sys.argv[1].replace(".npz", ".json")))
eng = json.load(open(sys.argv[2]))["1"]
n = meta["replicas_per_case"]
out = {}
for i, key in enumerate(meta["cases"]):
    res, arr, srch, bonds = [], 0, 0.0, 0
    per_rep = []
    for r in reps[i * n:(i + 1) * n]:
        d, na, s, nb = episodes(r["bonds"], C.GAP, r["open"], 0.0, r["t_end"])
        res += d; arr += na; srch += s; bonds += nb
        per_rep.append(np.mean(d) if d else np.nan)
    gpu = [float(np.mean(res)), arr / srch, bonds / arr]
    se = float(np.nanstd(per_rep) / math.sqrt(np.sum(np.isfinite(per_rep))))
    out[key] = {"batched_reference": gpu, "residence_se": se, "engine": eng[key],
                "ratio_reference_over_engine": [g / e for g, e in zip(gpu, eng[key])]}
    print(key, " ".join(f"{g:.4g}/{e:.4g}" for g, e in zip(gpu, eng[key])), f"(res SE {se:.3f})")
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)
