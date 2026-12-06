"""dt 0.008 vs dt 0.004 for the 70k chain (same seed and initial fold, independent noise).

Compares, over the second half of each run, <R^2(s)> and single-bead / 515-pair MSD at
short lags. Errors: standard error over 34 chain segments of 2,000 beads (beads >= 1,000
from the ends), combined for the two runs. Rule (as briefed): dt 0.008 passes only if no
quantity differs by more than 2 combined SE. Relative differences are reported too.
Exit code 0 = pass, 3 = fail.
"""
import json, math, sys
import numpy as np

A, B, OUT = sys.argv[1], sys.argv[2], sys.argv[3]   # dt0.004 dir, dt0.008 dir
SEPS = [1, 2, 5, 10, 20, 50, 100, 200]
LAGS = [50, 100, 250, 500, 1000]
EDGE, SEG = 1000, 2000


def load(d):
    m = json.load(open(d + "/manifest.json")); n = m["beads"]
    X = np.memmap(d + "/coords.f32", dtype=np.float32, mode="r").reshape(-1, n, 3)
    t = np.arange(len(X)) * m["frame_interval_reduced"]
    return m, X, t


def stats(d):
    m, X, t = load(d)
    n = m["beads"]; half = t >= t[-1] / 2
    idx = np.where(half)[0]; fi = m["frame_interval_reduced"]
    segs = [(s, s + SEG) for s in range(EDGE, n - EDGE - SEG + 1, SEG)]
    out = {}
    F = np.asarray(X[idx], dtype=np.float64)                    # frames x beads x 3 (second half)
    for s in SEPS:
        D = np.sum((F[:, s:] - F[:, :-s]) ** 2, axis=2).mean(0)    # per start bead
        out[f"R2_s{s}"] = [float(D[a:b].mean()) for a, b in segs]
    for L in LAGS:
        k = int(round(L / fi))
        if k >= len(idx):
            continue
        bead = np.sum((F[k:] - F[:-k]) ** 2, axis=2).mean(0)
        out[f"bead_msd_lag{L}"] = [float(bead[a:b].mean()) for a, b in segs]
        R = F[:, 515:] - F[:, :-515]
        pair = np.sum((R[k:] - R[:-k]) ** 2, axis=2).mean(0)
        out[f"pair515_msd_lag{L}"] = [float(pair[a:b].mean()) for a, b in segs]
    return m, out


ma, sa = stats(A); mb, sb = stats(B)
rows, ok = {}, True
for k in sa:
    if k not in sb:
        continue
    x, y = np.array(sa[k]), np.array(sb[k])
    se = math.sqrt(x.var(ddof=1) / len(x) + y.var(ddof=1) / len(y))
    diff = y.mean() - x.mean()
    z = diff / se if se > 0 else float("inf")
    rows[k] = {"dt0.004": x.mean(), "dt0.008": y.mean(), "relative_difference": diff / x.mean(), "z": z}
    ok &= abs(z) <= 2
rep = {"rule": "pass if every |difference| <= 2 combined SE (SE over 34 chain segments)", "pass": bool(ok),
       "runs": {"dt0.004": A, "dt0.008": B}, "window": "second half of each run",
       "steps_per_second": {"dt0.004": ma.get("steps_per_second"), "dt0.008": mb.get("steps_per_second")},
       "quantities": rows}
json.dump(rep, open(OUT, "w"), indent=1)
for k, r in rows.items():
    print(f"{k:22s} {r['dt0.004']:10.4f} {r['dt0.008']:10.4f}  rel {r['relative_difference']:+.4f}  z {r['z']:+.2f}")
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 3)
