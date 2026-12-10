"""Figure for the contact combination tests (validate_combos.py).

  cal-contacts-combos.png  left: chi2/n per mark layout for each nucleosome attraction depth and rule;
                           right: fitted 1 kb rule parameters against the nucleosome attraction

Usage: combos_figure.py COMBOS_JSON FIG_DIR
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

res = json.load(open(sys.argv[1]))
figdir = sys.argv[2]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
COL = {"engine": "#d62728", "predicted": "#9ecae1", "refit": "#08519c"}
LAB = {"engine": "engine rule (ε₁ 0.5, no repulsion)", "predicted": "predicted from the earlier fit",
       "refit": "refitted on this reference's blocks"}
LAYOUT = {"blocks": "blocks\n(fit)", "scatter": "scattered", "large": "large\ndomains", "sparse": "sparse\nmarks",
          "domains": "domains"}
levels = res["levels"]
fig = plt.figure(figsize=(11, 3.6))
gs = fig.add_gridspec(1, len(levels) + 1, width_ratios=[1.2] * len(levels) + [1])
for k, e in enumerate(levels):
    ax = fig.add_subplot(gs[0, k])
    cases = [c for c in res["cases"] if c["eps_nuc"] == e]
    kinds = [kd for kd in ["blocks", "scatter", "large", "sparse", "domains"] if kd in cases[0]["results"]]
    for m, c in enumerate(cases):
        vals = [c["results"][kd]["chi2"] / max(c["results"][kd]["n"], 1) for kd in kinds]
        ax.bar(np.arange(len(kinds)) + (m - 1) * 0.27, vals, width=0.26, color=COL[c["name"]],
               label=LAB[c["name"]] if k == 0 else None)
    ax.axhline(1, color="0.5", lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 60)
    ax.set_xticks(range(len(kinds)), [LAYOUT[kd] for kd in kinds], fontsize=7)
    drift = res["equilibration"][str(e)]["drift"]
    ax.set_title(f"nucleosome attraction {e} kT\n(halves differ {100 * drift:+.1f}%)", fontsize=8)
    if k == 0:
        ax.set_ylabel("χ²/n against the 200 bp reference")
fig.legend(loc="upper center", ncol=3, fontsize=7.5, frameon=False, bbox_to_anchor=(0.42, 1.08))
ax = fig.add_subplot(gs[0, -1])
fits = {0.4: (0.25, 0.0), 0.8: (0.49, 0.5)}            # scan 2026-12-09b
for c in res["cases"]:
    if c["name"] == "refit":
        fits[c["eps_nuc"]] = (c["eps1"], c["cross"])
xs = sorted(fits)
ax.plot(xs, [fits[x][0] for x in xs], "o-", color="#08519c", label="attraction ε₁ (kT)")
ax.plot(xs, [fits[x][1] for x in xs], "s--", color="#e6550d", label="marked–unmarked repulsion (kT)")
ax.axhline(0.5, color="#d62728", lw=0.8, ls=":", label="engine ε₁ today")
ax.set_xlabel("nucleosome attraction ε_nuc (kT)")
ax.set_title("Best 1 kb rule", fontsize=8)
ax.legend(fontsize=6.5, frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(figdir, "cal-contacts-combos.png"), dpi=170, bbox_inches="tight")
print("wrote")
