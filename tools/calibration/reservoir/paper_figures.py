"""Paper figures for the protein pools (reservoir and hybrid) against explicit diffusion.

  cal-pool-compare.png     bound readers, engagement time and run time: explicit diffusion at
                           D = 0.5, 1.5, 5 versus the reservoir pool (raw and depletion-corrected)
                           and the hybrid pool; HP1-like reader and Sox2-like TF
  cal-pool-condensate.png  condensate time courses (largest protein cluster, readers in the
                           H3K9me3 block) for a chromatin-seeded condensate and for nucleation
                           in solution, explicit versus pools

Usage: paper_figures.py COMPARE_DIR CONDENSATE_DIR CONDENSATE_DIR_B FIG_DIR [HYBRID_DIR]

HYBRID_DIR (hybrid runs at the calibrated release distance 0.6) replaces the round-2 hybrid
runs (release distance 1.0) for the cases it holds.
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

compare_dir, cond_a, cond_b, figdir = sys.argv[1:5]
os.makedirs(figdir, exist_ok=True)
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
MODES = [("explicit-D0.5-dt0.004", "explicit, D 0.5", "#9ecae1"),
         ("explicit-D1.5-dt0.002", "explicit, D 1.5", "#4292c6"),
         ("explicit-D5.0-dt0.001", "explicit, D 5", "#08306b"),
         ("reservoir-D0.5-dt0.004", "pool, uncorrected", "#fdae6b"),
         ("reservoir-g0.393-D0.5-dt0.004", "pool, corrected", "#e6550d"),
         ("hybrid-g0.393-r1.0-D0.5-dt0.004", "hybrid pool", "#31a354")]


def save(fig, name):
    fig.savefig(os.path.join(figdir, name), dpi=170, bbox_inches="tight")
    plt.close(fig)


def mean_se(values):
    v = np.asarray(values, float)
    return v.mean(), (v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0)


# ---------------------------------------------------------------- comparison
runs = collections.defaultdict(list)
for f in glob.glob(os.path.join(compare_dir, "*.json")):
    key = re.sub(r"-s\d+\.json$", "", os.path.basename(f))
    d = json.load(open(f))
    s = np.array(d["series"])
    h = len(s) // 2
    runs[key].append(dict(bound=s[h:, 2].mean(), engage=np.mean(d["episodes"]) if d["episodes"] else np.nan,
                          wall=d["seconds"] / d["units"] * 100))
fig, axes = plt.subplots(2, 3, figsize=(9.6, 5.2))
for row, sp in enumerate(["hp1", "activator"]):
    for col, (field, title) in enumerate([("bound", "readers bound (steady state)"),
                                          ("engage", "engagement time (units)"),
                                          ("wall", "CPU seconds per 100 units")]):
        ax = axes[row, col]
        for x, (mode, label, colour) in enumerate(MODES):
            got = runs.get(f"{sp}-{mode}") or runs.get(f"{sp}-{mode.replace('-r1.0', '')}", [])
            vals = [r[field] for r in got]
            if not vals:
                continue
            m, se = mean_se(vals)
            ax.bar(x, m, yerr=se, color=colour, capsize=2, width=0.75)
        ref = runs.get(f"{sp}-explicit-D5.0-dt0.001")
        if ref and field != "wall":
            ax.axhline(mean_se([r[field] for r in ref])[0], color="#08306b", lw=0.8, ls="--")
        ax.set_xticks(range(len(MODES)), [m[1] for m in MODES], rotation=40, ha="right", fontsize=7)
        ax.set_title(("HP1-like reader: " if sp == "hp1" else "Sox2-like TF: ") + title, fontsize=8)
fig.suptitle("Free proteins as a well-mixed pool versus explicit diffusion (3 seeds, 300 units each; "
             "dashed: explicit D 5)", fontsize=9)
fig.tight_layout()
save(fig, "cal-pool-compare.png")

# ---------------------------------------------------------------- condensates
CMODES = [("explicit-D0.5-dt0.004", "explicit, D 0.5", "#9ecae1"),
          ("explicit-D5.0-dt0.001", "explicit, D 5", "#08306b"),
          ("reservoir-D0.5-dt0.004", "pool", "#e6550d"),
          ("hybrid-D0.5-dt0.004", "hybrid pool (release 0.6)", "#31a354")]
series = collections.defaultdict(list)
for f in glob.glob(os.path.join(cond_b, "*.json")) + [g for g in glob.glob(os.path.join(cond_a, "*.json"))
                                                        if "-hybrid-" not in g]:
    key = re.sub(r"-s\d+\.json$", "", os.path.basename(f))
    series[key].append(json.load(open(f))["series"])
if len(sys.argv) > 5:
    fresh = collections.defaultdict(list)
    for f in glob.glob(os.path.join(sys.argv[5], "*.json")):
        fresh[re.sub(r"-s\d+\.json$", "", os.path.basename(f))].append(json.load(open(f))["series"])
    series.update(fresh)
fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.4), sharex=True)
for col, case in enumerate(["seeded", "solution"]):
    for row, (field, label) in enumerate([("cluster", "largest protein cluster"), ("in_block" if case != "solution" else "pp_bonds",
                                          "readers bound in H3K9me3 block" if case != "solution" else "protein-protein bonds")]):
        ax = axes[row, col]
        for mode, name, colour in CMODES:
            S = series.get(f"{case}-{mode}")
            if not S:
                continue
            n = min(len(s) for s in S)
            t = np.array([x["t"] for x in S[0][:n]])
            y = np.array([[x[field] for x in s[:n]] for s in S], float)
            k = 10                                        # 5-unit running mean
            ys = np.array([np.convolve(r, np.ones(k) / k, mode="same") for r in y])
            ax.plot(t, ys.mean(0), color=colour, lw=1.2, label=name)
            ax.fill_between(t, ys.mean(0) - ys.std(0) / np.sqrt(len(ys)), ys.mean(0) + ys.std(0) / np.sqrt(len(ys)),
                            color=colour, alpha=0.2, lw=0)
        ax.axvline(150, color="0.5", lw=0.8, ls=":")
        ax.set_ylabel(label, fontsize=8)
        if row == 1:
            ax.set_xlabel("time (units); H3K9me3 erased at 150")
    axes[0, col].set_title({"chromatin": "40 readers, chromatin-seeded", "seeded": "80 readers, chromatin-seeded",
                            "solution": "80 readers, no chromatin binding"}[case], fontsize=8.5)
axes[0, 0].legend(fontsize=7, frameon=False)
fig.suptitle("Condensate formation and change after the anchor mark is erased (3 seeds; band: SE)", fontsize=9)
fig.tight_layout()
save(fig, "cal-pool-condensate.png")
print("wrote", figdir)
