"""Paper figure for the enhancer-promoter stickiness test (hub_test.py).

  ep-hub.png  a: energy of two sticky beads against their distance: the published pair energy
                 (polychrom heteropolymer_SSW), this engine's version of it, and the capped well;
              b: largest cluster of sticky beads over time, per replica, for each arm and start;
              c: share of time a pair of sticky beads is within 1.5 and within 3 bead diameters (mean of all
                 55 pairs, mean and standard error over replicas), with each well and with none.

Usage: hub_figure.py SUMMARY_JSON FIG_DIR
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

D = json.load(open(sys.argv[1]))
figdir = sys.argv[2]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})
COLOR = {"published": "#b2182b", "capped": "#2166ac", "none": "#6b6b6b"}
NAME = {"published": "published well (4.8 kT)", "capped": "capped well (0.3 kT)", "none": "no well"}


def source_pair(r, core=3.0, sigma=1.05, depth=3.0, radius=2.0):
    """polychrom heteropolymer_SSW: smooth square well outside a bounded core."""
    emin, rmin = 46656.0 / 823543.0, np.sqrt(6.0 / 7.0)
    x = r / sigma * rmin
    y = (r - sigma - (radius - sigma) / 2) / ((radius - sigma) / 2) * rmin
    inner = x ** 12 * (x * x - 1) * core / emin + core
    outer = -(y ** 12) * (y * y - 1) * depth / emin - depth
    return np.where(r < sigma, inner, np.where(r < radius, outer, 0.0))


def engine_pair(r, strength, radius=2.0, repulsion=6.0):
    return (np.where(r < 1, repulsion / 2 * (1 - r * r) ** 2, 0.0)
            + np.where(r < radius, -strength * (1 - r * r / radius ** 2) ** 2, 0.0))


fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3), gridspec_kw={"width_ratios": [1.0, 1.25, 1.0]})

ax = axes[0]
r = np.linspace(0, 2.3, 600)
ax.axhline(0, color="0.8", lw=0.8)
ax.plot(r, source_pair(r), color="0.15", ls="--", lw=1.4, label="published model")
ax.plot(r, engine_pair(r, D["rules"]["published"][0]["strength"]), color=COLOR["published"], lw=1.6,
        label="this engine, published depth")
ax.plot(r, engine_pair(r, D["rules"]["capped"][0]["strength"]), color=COLOR["capped"], lw=1.6, ls="-.",
        label="this engine, capped")
ax.set_xlabel("distance between two sticky beads (bead diameters)")
ax.set_ylabel(r"pair energy ($k_BT$)")
ax.set_ylim(-3.6, 3.4)
ax.set_xlim(0, 4.0)
ax.set_xticks([0, 1, 2, 3, 4])
ax.legend(fontsize=7.5, loc="upper right", handlelength=2.6)
ax.set_title("a  energy of one pair", loc="left", fontsize=9)

ax = axes[1]
STYLE = {"published/hub": (COLOR["published"], "-", "published, started together"),
         "published/walk": (COLOR["published"], ":", "published, normal start"),
         "capped/hub": (COLOR["capped"], "-", "capped, started together"),
         "capped/walk": (COLOR["capped"], ":", "capped, normal start"),
         "none/walk": (COLOR["none"], ":", "no well, normal start")}
for name, (color, ls, label) in STYLE.items():
    group = D["groups"].get(name)
    if not group:
        continue
    t = np.array(group["course_time"])
    course = np.array(group["cluster_course"])
    for row in course:
        ax.plot(t, row, color=color, ls=ls, lw=0.6, alpha=0.35)
    ax.plot(t, course.mean(0), color=color, ls=ls, lw=1.8, label=f"{label} (n = {len(course)})")
ax.set_xlabel("time (reduced units)")
ax.set_ylabel("largest cluster (sticky beads of 11)")
ax.set_ylim(0, 11.8)
ax.set_yticks([1, 3, 5, 7, 9, 11])
ax.legend(fontsize=7, loc="center right", bbox_to_anchor=(1.0, 0.56))
ax.set_title("b  do the 11 beads stay together?", loc="left", fontsize=9)

ax = axes[2]
arms = [a for a in ("none", "capped", "published") if D["groups"].get(f"{a}/walk")]
radii = [str(r) for r in D["contact_radii"]]
width = 0.8 / max(1, len(arms))
MARK = {"none": "s", "capped": "D", "published": "o"}
for k, arm in enumerate(arms):
    contact = D["groups"][f"{arm}/walk"]["contact"]
    means = [contact[r]["all_pairs"]["mean"] for r in radii]
    sems = [contact[r]["all_pairs"]["sem"] for r in radii]
    x = np.arange(len(radii)) + (k - (len(arms) - 1) / 2) * width
    ax.errorbar(x, means, yerr=sems, fmt=MARK[arm], color=COLOR[arm], ms=5, capsize=3, lw=1.2,
                label=f"{NAME[arm]} (n = {contact[radii[0]]['all_pairs']['replicas']})")
ax.set_xticks(range(len(radii)))
ax.set_xticklabels([f"within {float(r):g}\nbead diameters" for r in radii])
ax.set_xlim(-0.6, len(radii) - 0.4)
ax.set_yscale("log")
ax.set_ylim(0.0002, 0.03)
ax.set_yticks([0.0003, 0.001, 0.003, 0.01])
ax.set_yticklabels(["0.03%", "0.1%", "0.3%", "1%"])
ax.minorticks_off()
ax.set_ylabel("share of time, mean of all 55 sticky pairs")
ax.legend(fontsize=7, loc="upper left")
ax.set_title("c  contact between sticky beads", loc="left", fontsize=9)

fig.tight_layout()
out = os.path.join(figdir, "ep-hub.png")
fig.savefig(out, dpi=200)
print("wrote", out)
