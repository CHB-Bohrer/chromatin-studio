"""Engine bead-rate table from the pattern reference (analyze.py's results.pkl).

The engine's own rule for a K-site bead: capture hazard proportional to the summed
site affinity A, and a bond's release at its site's rate (mean dwell = affinity-
weighted mean of 1/release). The table holds, per count class (n marked, n
unmodified-occupied), the factors that bring that rule to the reference:

  on  = [kon_ref(c) / kon_ref(full)] / [A(c) / A(full)]
  off = [dwell_engine(c) / dwell_engine(full)] / [tau_ref(c) / tau_ref(full)]

Both are 1 for the fully marked bead, so species rates keep their meaning (rates
at a fully marked bead). Valid for the reader parameters of the reference
(gpu_reference.HP1_STUDY: unmodified affinity 0.05, unmodified release x1.6).
Usage: engine_table.py RESULTS.pkl OUT.json
"""
import json, pickle, sys

import numpy as np

K = 5
AFF = np.array([0.0, 0.05, 1.0])
REL = np.array([0.0, 0.8, 0.5])
r = pickle.load(open(sys.argv[1], "rb"))
look = r["pred"]["lookup"]
import itertools
PATTERNS = np.array(list(itertools.product([0, 1, 2], repeat=K)))
by_class = {}
for key in r["keys"]:
    p = PATTERNS[key]
    c = (int((p == 2).sum()), int((p == 1).sum()))
    if c[0] + c[1] == 0:
        continue
    a = AFF[p]; rel = np.where(REL[p] > 0, REL[p], 1)
    by_class[c] = dict(tau=float(look[key]["tau"]), kon=float(look[key]["kon"]), A=float(a.sum()),
                       dwell=float((a / rel).sum() / a.sum()))
full = by_class[(K, 0)]
table = {}
for (m, u), v in sorted(by_class.items()):
    on = (v["kon"] / full["kon"]) / (v["A"] / full["A"])
    off = (v["dwell"] / full["dwell"]) / (v["tau"] / full["tau"])
    table[f"{m},{u}"] = {"on": round(on, 4), "off": round(off, 4)}
json.dump({"sites_per_bead": K, "source": "tools/calibration/bead-interior (2026-12-06), lookup method",
           "classes": table}, open(sys.argv[2], "w"), indent=1)
for k, v in table.items():
    print(k, v)
