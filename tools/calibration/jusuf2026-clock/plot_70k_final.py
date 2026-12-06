"""Final 70k clock figure: simulated 515 kb pair MSD mapped with three clocks against the Fbn2 data.

Usage: plot_70k_final.py SRC REPORT.json FIG.png
SRC is the code snapshot holding references/hansen/curves; REPORT is analyze_70k.py's clock-70k-report.json.
"""
import json, math, os, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

src, report, out = sys.argv[1:4]
R = os.path.join(src, "references", "hansen", "curves")
rep = json.load(open(report))
comb = rep["combined"]
sim = comb["simulation_curve"]
clocks = {"fit half": (21.20, 4.01e-3, "#e45756"), "holdout half": (21.77, 1.92e-3, "#4c78a8"), "all acquisitions": (21.32, 3.40e-3, "#222")}
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(wspace=.3))
for name, file in (("fit half", "fbn2-rad21-2h-fit-corrected.json"), ("holdout half", "fbn2-rad21-2h-holdout-corrected.json"),
                   ("all acquisitions", "fbn2-rad21-2h-all-corrected.json")):
    d = json.load(open(os.path.join(R, file)))
    lag, msd = np.array(d["lag"], float), np.array(d["msd"], float)
    m = (lag >= 10) & (lag <= 400)
    length, t, col = clocks[name]
    ax[0].plot(lag[m], msd[m], "o", ms=3, color=col, label=f"Fbn2 data, {name}")
    sl, sm = np.array(sim["lag"]) * t, np.array(sim["msd"]) * (length / 1000) ** 2
    k = (sl >= 10) & (sl <= 400)
    ax[0].plot(sl[k], sm[k], "-", color=col, lw=1.2, label=f"1 kb model, {length:.1f} nm, {1e3 * t:.2f} ms/unit")
ax[0].axvspan(20, 200, color="#999", alpha=.12)
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("lag (s)"); ax[0].set_ylabel("515 kb pair MSD (µm²)")
ax[0].set_title("a  Model against the data (grey: fitted window 20–200 s)", loc="left"); ax[0].legend(fontsize=6.5)
tr = rep["trajectories"]
names = list(tr) + ["combined"]
vals = [tr[n]["time_s_per_unit"] for n in tr] + [comb["time_s_per_unit"]]
lo = [tr[n]["bootstrap_segments"]["time_s"][0] for n in tr] + [comb["bootstrap_segments"]["time_s"][0]]
hi = [tr[n]["bootstrap_segments"]["time_s"][2] for n in tr] + [comb["bootstrap_segments"]["time_s"][2]]
x = np.arange(len(names))
ax[1].errorbar(x, np.array(vals) * 1e3, yerr=[(np.array(vals) - lo) * 1e3, (np.array(hi) - vals) * 1e3], fmt="o", color="#e45756",
               capsize=3, label="fit half, per trajectory (bootstrap 95%)")
ax[1].axhline(1.92, color="#4c78a8", ls="--", label="holdout half")
ax[1].axhline(3.40, color="#222", ls="-", label="all acquisitions (adopted)")
ax[1].set_xticks(x); ax[1].set_xticklabels(["seed 1", "seed 2", "both"]); ax[1].set_ylabel("ms per reduced time unit")
ax[1].set_ylim(0, 5.2); ax[1].legend(fontsize=6.5, loc="lower right")
ax[1].set_title("b  Clock: trajectories agree; acquisitions differ 2x", loc="left")
fig.savefig(out, dpi=170, bbox_inches="tight")
