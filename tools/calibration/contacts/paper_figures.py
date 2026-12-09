"""Paper figure for the mark-dependent contact calibration.

  cal-contacts.png  top: contact free energy per H3K9me3 count pair, 1 kb model against the
                    nucleosome-resolution reference, on held-out layouts, for the engine's rule
                    and the fitted rule with a marked-unmarked repulsion; bottom: chi2/n per rule

Usage: paper_figures.py VALIDATE_JSON FIG_DIR
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

V = json.load(open(sys.argv[1]))
figdir = sys.argv[2]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
LEVELS = [0.4, 0.8, 1.2]
COL = {"engine": "#d62728", "product": "#9ecae1", "best": "#08519c"}


def case(name, e):
    for c in V:
        if c["name"] == name and (c["eps_nuc"] in (e, None)) and f"{e}-heldout" in c["results"]:
            return c


fig = plt.figure(figsize=(10, 6.2))
for k, e in enumerate(LEVELS):
    ax = fig.add_subplot(2, 3, k + 1)
    for name in ["engine", "best"]:
        c = case(name, e)
        r = c["results"][f"{e}-heldout"]
        F, R = np.array(r["dF"], float), np.array(r["dF_ref"], float)
        Fs, Rs = np.array(r["dF_se"], float), np.array(r["dF_ref_se"], float)
        iu = np.triu_indices_from(F)
        ok = np.isfinite(F[iu]) & np.isfinite(R[iu])
        lab = ("engine rule (ε₁ 0.5)" if name == "engine" else
               f"fitted: ε₁ {c['eps1']:.2f}, repulsion {c['cross']:.2f}")
        ax.errorbar(R[iu][ok], F[iu][ok], xerr=Rs[iu][ok], yerr=Fs[iu][ok], fmt="o", ms=3.5,
                    color=COL[name], elinewidth=0.6, label=lab)
    lim = [-1.6, 1.1]
    ax.plot(lim, lim, color="0.6", lw=0.8, ls="--")
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("ΔF, 200 bp reference (kT)")
    if k == 0:
        ax.set_ylabel("ΔF, 1 kb model (kT)")
    ax.set_title(f"nucleosome attraction {e} kT (held-out layouts)", fontsize=8.5)
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
ax = fig.add_subplot(2, 1, 2)
w = 0.13
labels = []
for k, e in enumerate(LEVELS):
    for j, split in enumerate(["fit", "heldout"]):
        x = k * 2 + j
        labels.append((x, f"{e} kT\n{'fit layouts' if split == 'fit' else 'held-out'}"))
        for m, name in enumerate(["engine", "product", "best"]):
            c = case(name, e)
            if c is None:
                continue
            r = c["results"][f"{e}-{split}"]
            ax.bar(x + (m - 1) * w * 1.6, r["chi2"] / r["n"], width=w * 1.5, color=COL[name],
                   label={"engine": "engine rule", "product": "attraction only, refitted",
                          "best": "attraction + marked–unmarked repulsion"}[name] if x == 0 else None)
ax.axhline(1, color="0.5", lw=0.8, ls=":")
ax.set_yscale("log")
ax.set_xticks([l[0] for l in labels], [l[1] for l in labels])
ax.set_ylabel("χ²/n against the reference")
ax.legend(fontsize=7.5, frameon=False)
fig.suptitle("Mark-dependent contact free energies: 1 kb model against the nucleosome-resolution reference", fontsize=9.5)
fig.tight_layout()
fig.savefig(os.path.join(figdir, "cal-contacts.png"), dpi=170, bbox_inches="tight")
print("wrote", figdir)
