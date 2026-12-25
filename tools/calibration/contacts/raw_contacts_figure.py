"""Raw contact probabilities with marks: zigzag 200 bp reference against the 1 kb model.

  cal-contacts-raw.png  per nucleosome attraction: contact probability against separation on the
                        held-out layouts for marked-marked, mixed and unmarked bead pairs, in the
                        reference (solid) and in the 1 kb model with the fitted rule (dashed); and
                        the ratio 1 kb / reference

Reads reference.npz (run_reference.py) and validate-P.npy, validate-order.npy and validate.json
(scan_contacts.py --phase validate). Also writes the plotted numbers to raw-contacts.json in the
scan directory. Unlike the free energies of the calibration, nothing is normalised here.

Usage: raw_contacts_figure.py REFERENCE_DIR SCAN_DIR FIG_DIR [CASE]     (CASE: best | product | engine)
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ref_dir, scan_dir, figdir = sys.argv[1:4]
case = sys.argv[4] if len(sys.argv) > 4 else "best"
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
ref = np.load(os.path.join(ref_dir, "reference.npz"))
meta = json.load(open(os.path.join(scan_dir, "validate.json")))
Pcg = np.load(os.path.join(scan_dir, "validate-P.npy"))
order = np.load(os.path.join(scan_dir, "validate-order.npy"))
counts, eps_of, kinds = ref["bead_counts"], ref["eps"], ref["kinds"]
Pref = ref["counts"].sum(0)[0] / ref["samples"].sum()          # all replicas, 32 nm
levels = sorted(set(eps_of.tolist()))
M = counts.shape[1]
baseline = json.load(open(os.path.join(ref_dir, "reference.json")))["params"].get("baseline_well", 0.0)
edges = np.unique(np.round(np.logspace(np.log10(2), np.log10(200), 15)).astype(int))
mid = np.sqrt(edges[:-1] * (edges[1:] - 1))
CLASSES = [("both beads 4–5 marks", lambda a, b: (a >= 4) & (b >= 4), "#54278f"),
           ("one 4–5, other 0–1", lambda a, b: ((a >= 4) & (b <= 1)) | ((a <= 1) & (b >= 4)), "#e6550d"),
           ("both beads 0–1", lambda a, b: (a <= 1) & (b <= 1), "#636363")]


def curve(P, rows, cnts, test):
    """Mean contact probability per separation bin, and its spread over replicas (SE)."""
    per = np.full((len(rows), len(mid)), np.nan)
    for n, (row, c) in enumerate(zip(rows, cnts)):
        for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            num = den = 0.0
            for s in range(lo, hi):
                ii = np.arange(M - s)
                m = test(c[ii], c[ii + s])
                num += P[row][ii[m], ii[m] + s].sum()
                den += m.sum()
            if den:
                per[n, k] = num / den
    ok = np.isfinite(per).sum(0)
    mean = np.nanmean(per, 0)
    se = np.nanstd(per, 0) / np.sqrt(np.maximum(ok, 1))
    return mean, se


fig, axes = plt.subplots(2, len(levels), figsize=(3.4 * len(levels), 5.6), sharex=True, squeeze=False,
                         gridspec_kw=dict(height_ratios=[1.5, 1], hspace=0.12, wspace=0.3))
start = 0
offsets = []
for c in meta:
    offsets.append(start)
    start += len(c["replicas"])
out = {}
for col, e in enumerate(levels):
    k = next(k for k, c in enumerate(meta) if c["name"] == case and (c["eps_nuc"] == e or c["eps_nuc"] is None))
    c = meta[k]
    held = np.flatnonzero((eps_of == e) & (kinds == "domains"))
    reps = np.array(c["replicas"])
    rows_cg = offsets[k] + np.flatnonzero(np.isin(reps, held))
    assert (order[rows_cg] == reps[np.isin(reps, held)]).all()
    ax, rx = axes[0, col], axes[1, col]
    out[str(e)] = dict(rule=dict(eps1=c["eps1"], gamma=c["gamma"], cross=c["cross"]), separation_kb=mid.tolist(), classes={})
    for label, test, colour in CLASSES:
        yr, sr = curve(Pref, held, counts[held], test)
        yc, sc = curve(Pcg, rows_cg, counts[order[rows_cg]], test)
        ax.loglog(mid, yr, "-", color=colour, lw=1.3, label=label)
        ax.loglog(mid, yc, "--", color=colour, lw=1.3)
        ratio = yc / yr
        rse = ratio * np.sqrt((sr / yr) ** 2 + (sc / yc) ** 2)
        rx.errorbar(mid, ratio, rse, color=colour, lw=1.1, marker="o", ms=2.5, capsize=1.5)
        out[str(e)]["classes"][label] = dict(reference=yr.tolist(), reference_se=sr.tolist(), coarse=yc.tolist(),
                                             coarse_se=sc.tolist(), ratio=ratio.tolist(), ratio_se=rse.tolist())
    ax.plot([], [], "k-", label="200 bp zigzag reference")
    ax.plot([], [], "k--", label=f"1 kb, ε₁ {c['eps1']:.2f}, repulsion {c['cross']:.2f}")
    ax.set_title(f"marks add {e:g} kT ({e + baseline:g} kT in total)", fontsize=8.5)
    ax.legend(fontsize=6.3, frameon=False)
    rx.axhline(1, color="k", lw=0.6)
    rx.axhspan(1 / 1.5, 1.5, color="k", alpha=0.06, lw=0)
    rx.set_xscale("log"); rx.set_yscale("log")
    rx.set_ylim(0.2, 5)
    rx.set_yticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    rx.set_xlabel("separation (kb)")
    if col == 0:
        ax.set_ylabel("contact probability (32 nm)")
        rx.set_ylabel("1 kb / reference")
fig.suptitle("Raw contacts on the held-out layouts: zigzag reference against the 1 kb model (same volume)", fontsize=9, y=0.94)
fig.savefig(os.path.join(figdir, "cal-contacts-raw.png"), dpi=170, bbox_inches="tight")
with open(os.path.join(scan_dir, "raw-contacts.json"), "w") as fh:
    json.dump(out, fh, indent=1)
for e, d in out.items():
    for label, v in d["classes"].items():
        print(e, label, " ".join(f"{m:.0f}:{r:.2f}" for m, r in zip(mid, v["ratio"])))
