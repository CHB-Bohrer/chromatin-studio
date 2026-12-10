"""Figure for the protein-pool factor combinations (factorial.py).

  cal-pool-factorial.png  hybrid pool / explicit diffusion for every observable of every combination
                          (species set x amount x mark layout), before and after scaling pool-pool
                          pairing by the capture factors

Usage: factorial_figure.py EXPLICIT_AND_OLD_DIR NEW_HYBRID_DIR FIG_DIR
"""
import collections
import glob
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

old_dir, new_dir, figdir = sys.argv[1:4]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})


def load(pattern):
    g = collections.defaultdict(list)
    for f in glob.glob(pattern):
        d = json.load(open(f))
        key = re.sub(r"-(explicit|hybrid)-s\d+\.json$", "", os.path.basename(f))
        h = d["series"][len(d["series"]) // 4:]
        keys = set().union(*[r.keys() for r in h]) - {"t"}
        g[key].append({k: np.mean([r.get(k, 0) for r in h]) for k in keys})
    return g


ex = load(os.path.join(old_dir, "*-explicit-*.json"))
old = load(os.path.join(old_dir, "*-hybrid-*.json"))
new = load(os.path.join(new_dir, "*.json"))
NAMES = {"bound": "bound", "marked": "on H3K9me3", "pp": "pairs", "cluster": "largest cluster"}
SP = {"hp1": "HP1", "activator": "TF", "p300": "p300"}
rows = []
for key in sorted(ex, key=lambda k: (k.split("-")[0], float(k.split("-")[1][1:]), k.split("-")[2])):
    for obs in sorted(set(ex[key][0]) & set(new[key][0])):
        e = np.array([x[obs] for x in ex[key]])
        if e.mean() < 2 or not obs.startswith(tuple(NAMES)):
            continue
        o, n = np.array([x.get(obs, 0) for x in old[key]]), np.array([x.get(obs, 0) for x in new[key]])
        kind, _, who = obs.partition("_")
        label = NAMES[kind] + (" " + "–".join(SP[s] for s in who.split("-")) if who else "")
        se = np.sqrt(e.var(ddof=1) / len(e) / e.mean() ** 2 + n.var(ddof=1) / len(n) / n.mean() ** 2)
        rows.append((key, label, o.mean() / e.mean(), n.mean() / e.mean(), se, "p300" in obs or "activator" in obs))
fig, ax = plt.subplots(figsize=(11.5, 3.8))
x = np.arange(len(rows))
ax.axhspan(0.9, 1.1, color="0.92", lw=0)
ax.axhline(1, color="0.5", lw=0.8)
ax.scatter(x, [r[2] for r in rows], s=14, facecolors="none", edgecolors="#e6550d", label="before (no pair correction)")
ax.errorbar(x, [r[3] for r in rows], yerr=[r[3] * r[4] for r in rows], fmt="o", ms=3.5, color="#31a354",
            elinewidth=0.7, label="after (pairing scaled by capture factors)")
groups = [(i, r[0]) for i, r in enumerate(rows) if i == 0 or rows[i - 1][0] != r[0]]
for i, key in groups:
    ax.axvline(i - 0.5, color="0.85", lw=0.6)
    s, amt, lay = key.split("-")
    ax.text(i - 0.3, 1.62, f"{ {'hp1': 'HP1', 'tf': 'TF,p300', 'all': 'all 3'}[s]}\n{amt}\n{lay}", fontsize=5.4, va="top")
ax.set_xticks(x, [r[1] for r in rows], rotation=90, fontsize=5.5)
ax.set_ylim(0.6, 1.65)
ax.set_ylabel("hybrid pool / explicit diffusion")
ax.legend(fontsize=7, frameon=False, loc="lower left")
ax.set_title("Protein pool across factor combinations: species set × amount (×0.5, 1, 2) × mark layout; "
             "2 seeds each; grey band ±10%", fontsize=8.5)
fig.tight_layout()
fig.savefig(os.path.join(figdir, "cal-pool-factorial.png"), dpi=170, bbox_inches="tight")
new_dev = np.array([r[3] - 1 for r in rows])
print(f"{len(rows)} observables; within 10%: {(abs(new_dev) < 0.1).sum()}; mean |dev| {100 * abs(new_dev).mean():.1f}%")
