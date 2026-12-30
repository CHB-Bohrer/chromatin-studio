"""Paper figure for the polymer comparison (polymer_match.py).

  cal-contacts-polymer.png  a: size per kb, R^2(s)/s, of the 1 kb chain, the zigzag 200 bp reference and the
                            stiff reference used before, with the value from the Fbn2 measurement;
                            b: contact probability against separation, with the Micro-C decay (shape only);
                            c: 1 kb contacts divided by the reference's: stiff reference (before), zigzag
                               reference, and zigzag reference with both chains behind the same wall;
                            d: beads within the contact distance of a bead: chain neighbours and the rest;
                            e: density of beads far along the chain against distance from a bead.

Usage: polymer_match_figure.py SUMMARY_JSON FIG_DIR [MICROC_CSV]

MICROC_CSV (optional): references/sox2/microc_ps_1kb.csv (separation_kb, balanced_frequency).
"""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

D = json.load(open(sys.argv[1]))
figdir = sys.argv[2]
microc = sys.argv[3] if len(sys.argv) > 3 else None
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
STYLE = {"coarse_walled": ("#1f77b4", "-", "1 kb chain, the reference's wall"),
         "coarse": ("#7fb3d9", ":", "1 kb chain, its own soft wall"),
         "fine": ("#ff7f0e", "-", "200 bp zigzag reference"),
         "fine_legacy": ("#17becf", "--", "200 bp stiff reference (before)")}
FBN2_NM2_PER_KB = 0.42e6 / 515          # <R^2> = 0.42 um^2 at 515 kb, RAD21-depleted mESC (Gabriele et al. 2022)
CUT = str(D["cutoffs_nm"][0])
models = {k: D["models"][k] for k in STYLE if k in D["models"]}
SHORT = {k for k, m in D["models"].items() if "short run" in str(m.get("run", ""))}      # a summary can mix run lengths
STYLE = {k: (c, ls, label + (", short run" if k in SHORT else "")) for k, (c, ls, label) in STYLE.items()}
MAIN = "coarse_walled" if "coarse_walled" in models else "coarse"        # the 1 kb chain compared in the same volume

fig, axes = plt.subplots(2, 3, figsize=(10.5, 6.4))
ax = axes[0, 0]
for name, m in models.items():
    c, ls, label = STYLE[name]
    s = np.array(m["separation_kb"])
    r2, se = np.array(m["r2_nm2"]), np.array(m["r2_nm2_se"])
    keep = s <= 30
    ax.errorbar(s[keep], r2[keep] / s[keep], se[keep] / s[keep], color=c, ls=ls, lw=1.3, label=label)
ax.axhline(FBN2_NM2_PER_KB, color="0.4", ls=":", lw=1)
ax.text(1.05, FBN2_NM2_PER_KB * 1.04, "Fbn2 pair, 515 kb", fontsize=7, color="0.3")
ax.set_xscale("log")
ax.set_xlabel("separation s (kb)")
ax.set_ylabel(r"$\langle R^2(s)\rangle / s$  (nm$^2$ per kb)")
ax.set_ylim(0, 2700)
ax.legend(fontsize=6.8, frameon=False, loc="upper left")
ax.set_title("a  size per kb", loc="left", fontsize=9)

ax = axes[0, 1]
for name, m in models.items():
    c, ls, label = STYLE[name]
    s = np.array(m["separation_kb"])
    P = np.array(m["contacts"][CUT]["P"])
    ax.loglog(s, P, color=c, ls=ls, lw=1.3)
if microc and os.path.exists(microc):
    rows = list(csv.DictReader(open(microc)))
    ms = np.array([float(r["separation_kb"]) for r in rows])
    mp = np.array([float(r["balanced_frequency"]) for r in rows])
    pick = np.isin(ms, [1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100, 150, 200, 300])
    ref10 = np.array(models["fine"]["contacts"][CUT]["P"])[9]
    ax.loglog(ms[pick], mp[pick] / mp[ms == 10][0] * ref10, "D", mfc="none", mec="0.25", ms=4,
              label="Micro-C, mESC (shape; set equal at 10 kb)")
    ax.legend(fontsize=6.5, frameon=False, loc="lower left")
ax.set_xlabel("separation s (kb)")
ax.set_ylabel(f"contact probability ({float(CUT):.0f} nm)")
ax.set_title("b  contacts against separation", loc="left", fontsize=9)

ax = axes[0, 2]
n_sep = len(models[MAIN]["contacts"][CUT]["P"])
edges = np.unique(np.round(np.logspace(0, np.log10(n_sep), 22)).astype(int))
for coarse, fine, colour, ls, label in [("coarse", "fine_legacy", STYLE["fine_legacy"][0], "--", "before: stiff reference, own wall"),
                                        ("coarse", "fine_short" if "fine_short" in D["models"] else "fine", "#f7b77a", ":",
                                         "zigzag reference, own wall"),
                                        ("coarse_walled", "fine", STYLE["fine"][0], "-", "zigzag reference, same wall")]:
    if coarse not in D["models"] or fine not in D["models"]:
        continue
    Pc = np.array(D["models"][coarse]["contacts"][CUT]["P"])          # fine_short: the short run that goes with "coarse"
    Pf = np.array(D["models"][fine]["contacts"][CUT]["P"])
    xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        xs.append(np.sqrt(lo * (hi - 1)) if hi - 1 > lo else lo)
        ys.append(Pc[lo - 1:hi - 1].mean() / Pf[lo - 1:hi - 1].mean())
    ax.loglog(xs, ys, color=colour, ls=ls, lw=1.3, marker="o", ms=2.5,
              label=label + (", short runs" if {coarse, fine} & SHORT else ""))
ax.axhline(1, color="0.5", ls="--", lw=0.8)
ax.axhspan(1 / 1.4, 1.4, color="k", alpha=0.05, lw=0)
ax.set_yticks([0.3, 0.5, 1, 2, 4], ["0.3", "0.5", "1", "2", "4"])
ax.minorticks_off()
ax.set_xlabel("separation s (kb)")
ax.set_ylabel("1 kb contacts / reference contacts")
ax.legend(fontsize=6.5, frameon=False)
ax.set_title("c  the mismatch", loc="left", fontsize=9)

ax = axes[1, 0]
names = [n for n in ("coarse", "coarse_walled", "fine", "fine_legacy") if n in models]
near = [models[n]["contacts"][CUT]["per_bead_near"] for n in names]
tot = [models[n]["contacts"][CUT]["per_bead"] for n in names]
x = np.arange(len(names))
ax.bar(x, near, color=[STYLE[n][0] for n in names], label=f"chain neighbours (up to {D['near_kb']} kb)")
ax.bar(x, np.array(tot) - np.array(near), bottom=near, color=[STYLE[n][0] for n in names], alpha=0.35,
       label="further along the chain")
for xi, (a, t) in enumerate(zip(near, tot)):
    ax.text(xi, a / 2, f"{a:.1f}", ha="center", va="center", fontsize=7.5, color="white")
    ax.text(xi, a + (t - a) / 2, f"{t - a:.1f}", ha="center", va="center", fontsize=7.5)
ticks = {"coarse": "1 kb\nown wall", "coarse_walled": "1 kb\nsame wall", "fine": "zigzag\nreference", "fine_legacy": "stiff\nreference"}
ax.set_xticks(x, [ticks[n] for n in names], fontsize=7.5)
ax.set_ylabel(f"beads within {float(CUT):.0f} nm of a bead")
ax.legend(fontsize=6.8, frameon=False, loc="upper right")
ax.set_ylim(0, max(tot) * 1.35)
ax.set_title("d  who fills the contact sphere", loc="left", fontsize=9)

ax = axes[1, 1]
for name, m in models.items():
    c, ls, label = STYLE[name]
    f = m["far"]
    r, dens = np.array(f["r_nm"]), np.array(f["density_per_nm3"])
    bulk = m["beads"] / (4 / 3 * np.pi * m["radius_nm"] ** 3)
    ax.plot(r, dens / bulk, color=c, ls=ls, lw=1.3)
ax.axvline(float(CUT), color="0.5", ls=":", lw=0.8)
ax.set_xlim(0, 100)
ax.set_xlabel("distance from a bead (nm)")
ax.set_ylabel("beads far along the chain / mean density")
ax.set_title(f"e  packing of distant beads (at least {next(iter(models.values()))['far']['min_separation_kb']} kb)",
             loc="left", fontsize=9)

ax = axes[1, 2]
for name, m in models.items():
    if "nucleosomes" not in m:
        continue
    c, ls, label = STYLE[name]
    r2 = np.array(m["nucleosomes"]["r2_nm2_by_separation"])
    n = np.arange(1, 26)
    ax.plot(n, np.sqrt(r2[1:26]), color=c, ls=ls, lw=1.3, label=label)
ax.axhline(21.3, color=STYLE["coarse_walled"][0], lw=0.8, ls=":")
ax.text(25, 21.3 * 1.03, "1 kb bond", fontsize=7, color=STYLE["coarse_walled"][0], ha="right")
ax.axvline(5, color="0.6", lw=0.8, ls=":")
ax.set_xlabel("nucleosomes apart")
ax.set_ylabel("distance between nucleosomes (nm, rms)")
ax.legend(fontsize=6.8, frameon=False, loc="upper left")
ax.set_title("f  inside the 200 bp chains", loc="left", fontsize=9)

fig.tight_layout()
out = os.path.join(figdir, "cal-contacts-polymer.png")
fig.savefig(out, dpi=170)
print("wrote", out)
