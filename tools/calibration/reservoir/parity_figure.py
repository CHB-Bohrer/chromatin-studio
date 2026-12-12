"""One picture for every protein-pool test: hybrid pool against explicit diffusion.

  cal-pool-parity.png  left: every observable of every combination (all rounds), hybrid against
                       explicit, log-log, with SE over seeds; right: distribution of hybrid/explicit,
                       per round

Each argument is a pair EXPLICIT_GLOB=HYBRID_GLOB:LABEL; files are matched by their name with the
mode and seed removed.

Usage: parity_figure.py FIG_DIR SPEC [SPEC ...]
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

figdir, specs = sys.argv[1], sys.argv[2:]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
KIND = {"bound": ("bound to chromatin", "#3182bd"), "marked": ("bound on H3K9me3 beads", "#756bb1"),
        "pp": ("protein–protein pairs", "#e6550d"), "cluster": ("largest cluster", "#31a354"),
        "sites": ("marked sites (live marks)", "#636363")}


def load(pattern):
    g = collections.defaultdict(list)
    for f in glob.glob(pattern):
        d = json.load(open(f))
        key = re.sub(r"-(explicit|hybrid)-s\d+\.json$", "", os.path.basename(f))
        h = d["series"][len(d["series"]) // 4:]
        keys = set().union(*[r.keys() for r in h]) - {"t"}
        g[key].append({k: np.mean([r.get(k, 0) for r in h]) for k in keys})
    return g


points = []
for spec in specs:
    globs, label = spec.rsplit(":", 1)
    ex_glob, hy_glob = globs.split("=")
    ex, hy = load(ex_glob), load(hy_glob)
    for key in ex:
        if key not in hy:
            continue
        for obs in set(ex[key][0]) & set(hy[key][0]):
            kind = obs.split("_")[0]
            if kind not in KIND:
                continue
            e = np.array([x[obs] for x in ex[key]])
            h = np.array([x.get(obs, 0) for x in hy[key]])
            if e.mean() < 2:
                continue
            se = lambda v: v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0
            points.append(dict(round=label, key=key, obs=obs, kind=kind, ex=e.mean(), hy=h.mean(),
                               ex_se=se(e), hy_se=se(h)))
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.4), gridspec_kw=dict(width_ratios=[1.2, 1]))
for kind, (lab, col) in KIND.items():
    p = [x for x in points if x["kind"] == kind]
    if not p:
        continue
    ax.errorbar([x["ex"] for x in p], [x["hy"] for x in p], xerr=[x["ex_se"] for x in p],
                yerr=[x["hy_se"] for x in p], fmt="o", ms=3, color=col, elinewidth=0.4, alpha=0.8, label=lab)
lo, hi = 1.5, max(x["ex"] for x in points) * 1.5
xs = np.array([lo, hi])
ax.plot(xs, xs, color="0.4", lw=0.8)
ax.fill_between(xs, 0.9 * xs, 1.1 * xs, color="0.9", lw=0, zorder=0)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("explicit diffusion (D = 5)")
ax.set_ylabel("hybrid pool")
ax.set_title(f"{len(points)} observables from every combination; band ±10%", fontsize=8.5)
ax.legend(fontsize=7, frameon=False)
rounds = list(dict.fromkeys(x["round"] for x in points))
bins = np.linspace(0.6, 1.5, 37)
for k, r in enumerate(rounds):
    ratio = np.array([x["hy"] / x["ex"] for x in points if x["round"] == r])
    bx.hist(ratio, bins=bins, histtype="step", lw=1.4,
            label=f"{r}: {len(ratio)} obs, {100 * np.mean(abs(ratio - 1) < 0.1):.0f}% within 10%, "
                  f"median {np.median(ratio):.2f}")
bx.axvspan(0.9, 1.1, color="0.92", lw=0, zorder=0)
bx.set_xlabel("hybrid / explicit")
bx.set_ylabel("observables")
bx.legend(fontsize=6.3, frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(figdir, "cal-pool-parity.png"), dpi=170, bbox_inches="tight")
with open(os.path.join(figdir, "..", "data", "pool-parity.json"), "w") as fh:
    json.dump(points, fh)
allr = np.array([x["hy"] / x["ex"] for x in points])
print(f"{len(points)} observables; within 10%: {np.mean(abs(allr - 1) < 0.1):.2f}; within 20%: "
      f"{np.mean(abs(allr - 1) < 0.2):.2f}; median {np.median(allr):.3f}")
