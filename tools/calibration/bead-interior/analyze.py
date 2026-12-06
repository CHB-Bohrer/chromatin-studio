"""Fit the four bead-interior calibrations to the reference runs; plots.py draws the graphs.

Usage: analyze.py RUN_DIR OUT_DIR [--on-rate 0.8]   (then: plots.py OUT_DIR, in a process without torch:
numpy's LAPACK and torch's OpenMP runtime collide in this Windows environment)
RUN_DIR holds run_reference.py output (patterns-*.npz, kilic-*.npz).
"""
import argparse, glob, json, math, os, sys

import pickle
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import calibrate as C  # noqa: E402
from episodes import episodes  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("runs"); ap.add_argument("out")
ap.add_argument("--on-rate", type=float, default=0.8)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
tag = f"h{a.on_rate:g}"

# Kilic et al. 2015, Nat Commun 6:7313, Table 1 (fast phase): residence (s) and k_on (1e6/M/s)
KILIC_RES = {"mn": (0.13, 0.01), "f25": (0.15, 0.02), "f50": (0.17, 0.03), "f75": (0.19, 0.01),
             "f100": (0.25, 0.03), "me0": (0.08, 0.03)}
KILIC_KON = {"f25": (1.10, 0.33), "f50": (1.73, 0.55), "f75": (1.63, 0.82), "f100": (3.64, 1.56)}
DENS = {"me0": 0, "f25": .25, "f50": .5, "f75": .75, "f100": 1.0}
METHODS = ["lookup", "meanfield", "surrogate", "lumping"]
LABEL = {"lookup": "Lookup table (count classes)", "meanfield": "Mean-field sum rule",
         "surrogate": "Regression surrogate (CV)", "lumping": "Markov lumping"}
COLOR = {"reference": "#222222", "lookup": "#4c78a8", "meanfield": "#e45756", "surrogate": "#54a24b",
         "lumping": "#b279a2", "kilic": "#f58518", "engine": "#9d755d"}

# ---------------------------------------------------------------- reference
files = sorted(glob.glob(os.path.join(a.runs, f"patterns-{tag}-*of*.npz")))
ref, events = C.pattern_reference(files)
table = C.state_table()
mf = C.meanfield_params(ref)
if len(events) > 600000:
    events = events[np.random.default_rng(5).choice(len(events), 600000, replace=False)]
w = C.fit_kernel(events, table)
gap_all = float(np.nanmean([r["gap"] for r in ref.values()]))
pred = {"lookup": C.lookup(ref), "meanfield": C.meanfield(ref, mf), "surrogate": C.surrogate(ref),
        "lumping": C.lumping(ref, w, gap_all, mf["alpha"])}

keys = [k for k in ref if ref[k]["n"] >= 20 and C.A_of(C.PATTERNS[k]) > 0]


def score(m, q):
    r = np.array([ref[k][q] for k in keys]); p = np.array([pred[m][k][q] for k in keys])
    ok = np.isfinite(r) & np.isfinite(p) & (r > 0) & (p > 0)
    if q == "qb":
        return float(np.sqrt(np.mean((p[ok] - r[ok]) ** 2)))
    return float(np.sqrt(np.mean((np.log(p[ok]) - np.log(r[ok])) ** 2)))


scores = {m: {q: score(m, q) for q in ("tau", "kon", "qb")} for m in METHODS}

# ---------------------------------------------------------------- Kilic arrays
kilic = {}
kfile = os.path.join(a.runs, f"kilic-{tag}.npz")
if os.path.exists(kfile):
    reps, _ = C.load(kfile)
    meta = json.load(open(kfile.replace(".npz", ".json")))
    n = meta["replicas_per_case"]
    for i, key in enumerate(meta["cases"]):
        res, arr, srch = [], 0, 0.0
        for r in reps[i * n:(i + 1) * n]:
            d, na, s, _ = episodes(r["bonds"], C.GAP, r["open"], 0.0, r["t_end"])
            res += d; arr += na; srch += s
        kilic[key] = dict(res=np.mean(res), res_se=np.std(res) / math.sqrt(len(res)), kon=arr / srch, n=len(res),
                          states=[r["states"] for r in reps[i * n:(i + 1) * n]])


def coarse_array(method, sites):
    beads = C.array_beads(sites)
    if method == "lumping":
        chain = beads.reshape(-1)
        per = [C.lump(chain, b, w, gap_all, mf["alpha"]) for b in range(len(beads))]
    else:
        per = [pred[method][C.PINDEX[tuple(b)]] for b in beads]
    return C.lattice_array(beads, per, gap_all)


coarse = {m: {} for m in METHODS}
if kilic:
    for m in METHODS:
        for key, k in kilic.items():
            vals = [coarse_array(m, s) for s in k["states"][:64]]
            coarse[m][key] = (np.nanmean([v[0] for v in vals]), np.nanmean([v[1] for v in vals]))

for k in kilic.values():
    k.pop("states", None)
pickle.dump(dict(ref=ref, pred=pred, keys=keys, scores=scores, kilic=kilic, coarse=coarse, w=w, mf=mf, gap_all=gap_all,
                 out=a.out, on_rate=a.on_rate, files=files), open(os.path.join(a.out, "results.pkl"), "wb"))
print(json.dumps({"scores": scores, "meanfield": mf, "kernel": w.tolist()}, indent=1, default=float))
