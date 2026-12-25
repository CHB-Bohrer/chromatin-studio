"""Contact maps: nucleosome-resolution reference against the calibrated 1 kb model.

  cal-contacts-maps.png  for one replica of each chosen layout: the reference contact map (upper
                         triangle) against the 1 kb model with the refitted rule (lower triangle),
                         with the H3K9me3 track; and contact probability against separation for
                         marked-marked, mixed and unmarked pairs in both models

Usage: maps_figure.py REFERENCE_DIR VALIDATE_DIR FIG_DIR EPS [LAYOUT ...]
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
import numpy as np  # noqa: E402

ref_dir, val_dir, figdir, eps = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
layouts = sys.argv[5:] or ["large", "scatter", "sparse"]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
ref = np.load(os.path.join(ref_dir, "reference.npz"))
combos = json.load(open(os.path.join(val_dir, "combos.json")))
maps = np.load(os.path.join(val_dir, "validate-maps.npz"))
halves = combos["equilibration"][str(eps)]["halves"]
Pref = ref["counts"][halves][:, 0].sum(0) / ref["samples"][halves].sum()
kinds = np.array([k.replace("-continued", "") for k in ref["kinds"]])
cases = [c.split("|") for c in maps["cases"]]
k_refit = next(k for k, c in enumerate(cases) if c[0] == "refit" and float(c[1]) == eps)
rule = cases[k_refit]
order, groups, Pcg = maps["order"], maps["groups"], maps["P"].astype(np.float32)
counts = ref["bead_counts"]
M = counts.shape[1]

fig = plt.figure(figsize=(3.3 * len(layouts) + 3.6, 3.9))
gs = fig.add_gridspec(2, len(layouts) + 1, height_ratios=[1, 0.07], hspace=0.05, wspace=0.42)
norm = LogNorm(1e-3, 1)
for col, kind in enumerate(layouts):
    r = int(np.flatnonzero((ref["eps"] == eps) & (kinds == kind))[0])
    row = int(np.flatnonzero((order == r) & (groups == k_refit))[0])
    b = 4                                                 # 4 kb bins so single-replica maps are readable
    binned = lambda P: P[:M // b * b, :M // b * b].reshape(M // b, b, M // b, b).mean((1, 3))
    A = np.triu(binned(Pref[r]), 1) + np.tril(binned(Pcg[row]), -1)
    np.fill_diagonal(A, np.nan)
    ax = fig.add_subplot(gs[0, col])
    im = ax.imshow(np.clip(A, 1e-3, 1), norm=norm, cmap="magma_r", interpolation="nearest", extent=(0, M, M, 0))
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"{kind} layout (replica {r})", fontsize=8)
    ax.text(0.98, 0.02, "1 kb model", transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="k")
    ax.text(0.02, 0.98, "200 bp reference", transform=ax.transAxes, ha="left", va="top", fontsize=7, color="k")
    tr = fig.add_subplot(gs[1, col])
    tr.imshow(counts[r][None, :], aspect="auto", cmap="Purples", vmin=0, vmax=5, interpolation="nearest")
    tr.set_xticks([0, M // 2, M - 1], ["0", f"{M // 2} kb", f"{M} kb"], fontsize=6.5)
    tr.set_yticks([0], ["H3K9me3"], fontsize=6.5)
cax = fig.add_axes([0.06, -0.02, 0.25, 0.025])
fig.colorbar(im, cax=cax, orientation="horizontal", label="contact probability (32 nm, 4 kb bins)")

ax = fig.add_subplot(gs[0, -1])
use = np.flatnonzero((ref["eps"] == eps) & (kinds != "blocks"))
rows = np.flatnonzero(np.isin(order, use) & (groups == k_refit))
s_edges = np.unique(np.round(np.logspace(np.log10(3), np.log10(200), 16)).astype(int))
for label, test, colour in [("both beads 4–5 marks", lambda a, b: (a >= 4) & (b >= 4), "#54278f"),
                            ("one 4–5, other 0–1", lambda a, b: ((a >= 4) & (b <= 1)) | ((a <= 1) & (b >= 4)), "#e6550d"),
                            ("both beads 0–1", lambda a, b: (a <= 1) & (b <= 1), "#636363")]:
    for P, idx, style in [(Pref, use, "-"), (Pcg, None, "--")]:
        ys = []
        for lo, hi in zip(s_edges[:-1], s_edges[1:]):
            num = den = 0.0
            for s in range(lo, hi):
                ii = np.arange(M - s)
                for n, rr in enumerate(use if idx is not None else rows):
                    c = counts[use[n]] if idx is None else counts[rr]
                    m = test(c[ii], c[ii + s])
                    num += P[rr][ii[m], ii[m] + s].sum()
                    den += m.sum()
            ys.append(num / den if den else np.nan)
        ax.loglog(np.sqrt(s_edges[:-1] * s_edges[1:]), ys, style, color=colour,
                  label=label if style == "-" else None, lw=1.2)
ax.plot([], [], "k-", label="200 bp reference")
ax.plot([], [], "k--", label=f"1 kb, ε₁ {float(rule[2]):.2f}, repulsion {float(rule[3]):.2f}")
ax.set_xlabel("separation (kb)")
ax.set_ylabel("contact probability")
ax.set_title(f"held-out layouts, {eps} kT", fontsize=8)
ax.legend(fontsize=6.3, frameon=False)
fig.suptitle(f"Contact maps at nucleosome attraction {eps} kT: reference (upper) and calibrated 1 kb model (lower)",
             fontsize=9, y=1.02)
fig.savefig(os.path.join(figdir, f"cal-contacts-maps-{eps}.png"), dpi=170, bbox_inches="tight")
print("wrote")
