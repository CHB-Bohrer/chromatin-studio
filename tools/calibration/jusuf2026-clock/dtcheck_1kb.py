"""1 kb clock dt check: replica 0 continued from the end of production at dt 0.002 and dt 0.004
(40,000 units each, independent noise). Means over the run; SE from 8 time blocks."""
import json, math, sys
import numpy as np
res = {}
for tag in ("dt0.002", "dt0.004"):
    d = f"dtcheck-{tag}-r0"; m = json.load(open(d + "/manifest.json")); n = m["beads"]
    X = np.fromfile(d + "/coords.f32", dtype=np.float32).reshape(-1, n, 3)[1:].astype(float)
    fi = m["frame_interval_reduced"]; blocks = np.array_split(np.arange(len(X)), 8); out = {}
    for s in (1, 2, 5, 10, 20, 50, 100, 515):
        v = np.mean(np.sum((X[:, 100 + s:-100] - X[:, 100:-100 - s]) ** 2, axis=2), axis=1)
        out[f"R2_s{s}"] = [v[b].mean() for b in blocks]
    for L in (10, 50, 100, 500):
        k = int(round(L / fi))
        for nm, Y in (("bead", X[:, 900:1100]), ("pair515", X[:, 600 + 515:900 + 515] - X[:, 600:900])):
            out[f"{nm}_msd_lag{L}"] = [np.mean(np.sum((Y[b][k:] - Y[b][:-k]) ** 2, axis=2)) for b in blocks]
    res[tag] = (out, fi, m["dt"])
rows = {}
for k in res["dt0.004"][0]:
    a, b = np.array(res["dt0.004"][0][k]), np.array(res["dt0.002"][0][k])
    se = math.sqrt(a.var(ddof=1) / 8 + b.var(ddof=1) / 8); diff = b.mean() - a.mean()
    rows[k] = {"dt0.004": a.mean(), "dt0.002": b.mean(), "rel": diff / a.mean(), "z": diff / se}
    print(f"{k:20s} {a.mean():9.3f} {b.mean():9.3f} rel {diff/a.mean():+.4f} z {diff/se:+.2f}")
json.dump(rows, open("analysis-1kb/dtcheck-1kb.json", "w"), indent=1, default=float)
