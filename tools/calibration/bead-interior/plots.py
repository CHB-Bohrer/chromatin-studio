"""Validation graphs for the bead-interior calibration (reads analyze.py's results.pkl; no torch).

Usage: plots.py OUT_DIR  (with the environment's Library/bin on PATH so numpy's LAPACK loads)
"""
import itertools, json, math, os, pickle, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

K = 5
AFF = np.array([0.0, 0.05, 1.0])
PATTERNS = np.array(list(itertools.product([0, 1, 2], repeat=K)))
PINDEX = {tuple(p): i for i, p in enumerate(PATTERNS)}
C = type("C", (), dict(K=K, PATTERNS=PATTERNS, PINDEX=PINDEX, A_of=staticmethod(lambda p: AFF[np.asarray(p)].sum(-1))))
R = pickle.load(open(os.path.join(sys.argv[1], "results.pkl"), "rb"))
globals().update({k: R[k] for k in ("ref", "pred", "keys", "scores", "kilic", "coarse", "w", "mf", "gap_all", "files")})
a = type("A", (), dict(out=sys.argv[1], on_rate=R["on_rate"]))
KILIC_RES = {"mn": (0.13, 0.01), "f25": (0.15, 0.02), "f50": (0.17, 0.03), "f75": (0.19, 0.01),
             "f100": (0.25, 0.03), "me0": (0.08, 0.03)}
KILIC_KON = {"f25": (1.10, 0.33), "f50": (1.73, 0.55), "f75": (1.63, 0.82), "f100": (3.64, 1.56)}
DENS = {"me0": 0, "f25": .25, "f50": .5, "f75": .75, "f100": 1.0}
METHODS = ["lookup", "meanfield", "surrogate", "lumping"]
LABEL = {"lookup": "Lookup table (count classes)", "meanfield": "Mean-field sum rule",
         "surrogate": "Regression surrogate (CV)", "lumping": "Markov lumping"}
COLOR = {"reference": "#222222", "lookup": "#4c78a8", "meanfield": "#e45756", "surrogate": "#54a24b",
         "lumping": "#b279a2", "kilic": "#f58518", "engine": "#9d755d"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

# 1: per-pattern residence, predicted vs reference
fig, ax = plt.subplots(1, 4, figsize=(13, 3.4), sharex=True, sharey=True)
r = np.array([ref[k]["tau"] for k in keys])
nm = np.array([(C.PATTERNS[k] == 2).sum() for k in keys])
for i, m in enumerate(METHODS):
    p = np.array([pred[m][k]["tau"] for k in keys])
    sc = ax[i].scatter(r, p, c=nm, cmap="viridis", s=10, vmin=0, vmax=5)
    lim = [min(r.min(), np.nanmin(p)) * 0.8, max(r.max(), np.nanmax(p)) * 1.2]
    ax[i].plot(lim, lim, color="#888", lw=0.8)
    ax[i].set_xscale("log"); ax[i].set_yscale("log")
    ax[i].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[i].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[i].set_title(f"{LABEL[m]}\nlog RMSE {scores[m]['tau']:.3f}")
    ax[i].set_xlabel("reference residence")
ax[0].set_ylabel("predicted bead residence")
fig.colorbar(sc, ax=ax, label="H3K9me3 sites in the bead", shrink=0.8)
fig.savefig(os.path.join(a.out, "fig1-residence-per-pattern.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

# 2: residence, arrival and bulk exit against the number of H3K9me3 sites (other sites unmodified)
fig, ax = plt.subplots(1, 3, figsize=(12, 3.4))
full = [C.PINDEX[tuple([2] * m + [1] * (C.K - m))] for m in range(C.K + 1)]
alt = {}
for kk in ref:
    p = C.PATTERNS[kk]
    if (p > 0).all():
        alt.setdefault(int((p == 2).sum()), []).append(kk)
for j, (q, lab) in enumerate([("tau", "bead residence"), ("kon", "arrival rate from bulk"), ("qb", "P(visit ends in bulk)")]):
    xs = np.arange(C.K + 1)
    y = [np.mean([ref[k][q] for k in alt[m]]) for m in xs]
    lo = [np.min([ref[k][q] for k in alt[m]]) for m in xs]
    hi = [np.max([ref[k][q] for k in alt[m]]) for m in xs]
    ax[j].fill_between(xs, lo, hi, color="#ccc", label="reference, range over arrangements")
    ax[j].plot(xs, y, "o-", color=COLOR["reference"], label="reference, mean")
    for m in METHODS:
        ax[j].plot(xs, [np.mean([pred[m][k][q] for k in alt[x]]) for x in xs], ".--", color=COLOR[m], label=LABEL[m])
    ax[j].set_xlabel("H3K9me3 sites of 5 (rest unmodified)"); ax[j].set_title(lab)
ax[0].legend(fontsize=7)
fig.savefig(os.path.join(a.out, "fig2-count-dependence.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

# 3: arrangement: two H3K9me3 sites at distance 1..4, other sites unmodified
fig, ax = plt.subplots(figsize=(4.6, 3.4))
ds = [1, 2, 3, 4]
for src, col, lab in [("reference", COLOR["reference"], "reference")] + [(m, COLOR[m], LABEL[m]) for m in METHODS]:
    ys = []
    for d in ds:
        ks = [C.PINDEX[tuple(2 if s in (i, i + d) else 1 for s in range(C.K))] for i in range(C.K - d)]
        ys.append(np.mean([(ref if src == "reference" else pred[src])[k]["tau"] for k in ks]))
    ax.plot(ds, ys, "o-" if src == "reference" else ".--", color=col, label=lab)
ax.set_xlabel("distance between the two H3K9me3 sites (nucleosomes)"); ax.set_ylabel("bead residence")
ax.set_title("Arrangement inside the bead"); ax.legend(fontsize=7)
fig.savefig(os.path.join(a.out, "fig3-arrangement.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

# 4: residence distributions (lumping assumes an exponential bead residence)
fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
for j, pat in enumerate([(2, 2, 2, 2, 2), (2, 1, 1, 1, 2), (1, 1, 2, 1, 1)]):
    k = C.PINDEX[pat]; t = ref[k]["taus"]
    s = np.sort(t); surv = 1 - np.arange(len(s)) / len(s)
    ax[j].semilogy(s, surv, color=COLOR["reference"], label="reference")
    ax[j].semilogy(s, np.exp(-s / t.mean()), "--", color=COLOR["lumping"], label="exponential, same mean")
    ax[j].set_title("".join({0: "-", 1: "u", 2: "K"}[v] for v in pat) + f"  (CV {ref[k]['tau_cv']:.2f})")
    ax[j].set_xlabel("bead residence"); ax[j].set_ylim(1e-3, 1.1)
ax[0].set_ylabel("survival"); ax[0].legend(fontsize=7)
fig.savefig(os.path.join(a.out, "fig4-residence-distributions.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

# 5: rebinding kernel
fig, ax = plt.subplots(figsize=(4.4, 3.2))
ax.semilogy(np.arange(len(w)), w, "o-", color=COLOR["lumping"])
ax.set_xlabel("|i - j| (nucleosomes)"); ax.set_ylabel("rebinding weight w(d) (escape = 1)")
ax.set_title("Fitted site-to-site rebinding kernel")
fig.savefig(os.path.join(a.out, "fig5-kernel.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

# 6: Kilic arrays: residence ratio to mononucleosome and association ratio to 100%
if kilic:
    eng = json.load(open(os.path.join(os.path.dirname(__file__), "engine_hp1_2026-11-22.json")))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    xs = [DENS[k] for k in DENS]
    kr = [KILIC_RES[k][0] / KILIC_RES["mn"][0] for k in DENS]
    ke = [kr[i] * math.hypot(KILIC_RES[k][1] / KILIC_RES[k][0], KILIC_RES["mn"][1] / KILIC_RES["mn"][0]) for i, k in enumerate(DENS)]
    ax[0].errorbar(xs, kr, ke, fmt="s", color=COLOR["kilic"], label="Kilic et al. 2015 (measured)", capsize=3)
    ax[0].plot(xs, [kilic[k]["res"] / kilic["mn"]["res"] for k in DENS], "o-", color=COLOR["reference"], label="200 bp reference (GPU-code, CPU run)")
    if str(a.on_rate) in eng or f"{a.on_rate:g}" in eng:
        e = eng.get(f"{a.on_rate:g}")
        ax[0].plot(xs, [e[k][0] / e["mn"][0] for k in DENS], "x:", color=COLOR["engine"], label="200 bp engine (study run, 3 replicas)")
    for m in METHODS:
        ax[0].plot(xs, [coarse[m][k][0] / coarse[m]["mn"][0] for k in DENS], ".--", color=COLOR[m], label="1 kb: " + LABEL[m])
    ax[0].set_xlabel("H3K9me3 fraction of the 12-nucleosome array"); ax[0].set_ylabel("residence / mononucleosome")
    ax[0].legend(fontsize=6.5)
    fx = [DENS[k] for k in KILIC_KON]
    ax[1].errorbar(fx, [KILIC_KON[k][0] / KILIC_KON["f100"][0] for k in KILIC_KON],
                   [KILIC_KON[k][1] / KILIC_KON["f100"][0] for k in KILIC_KON], fmt="s", color=COLOR["kilic"], capsize=3)
    ax[1].plot(xs, [kilic[k]["kon"] / kilic["f100"]["kon"] for k in DENS], "o-", color=COLOR["reference"])
    for m in METHODS:
        ax[1].plot(xs, [coarse[m][k][1] / coarse[m]["f100"][1] for k in DENS], ".--", color=COLOR[m])
    ax[1].set_xlabel("H3K9me3 fraction"); ax[1].set_ylabel("association / 100% array")
    fig.savefig(os.path.join(a.out, "fig6-kilic-arrays.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

summary = {"on_rate": a.on_rate, "patterns_with_data": len(keys), "pattern_files": [os.path.basename(f) for f in files],
           "meanfield_params": mf, "kernel_w": w.tolist(), "intra_bead_gap": gap_all,
           "scores_log_rmse_tau_kon__rmse_qb": scores,
           "kilic_reference": {k: {x: v[x] for x in ("res", "res_se", "kon", "n")} for k, v in kilic.items()},
           "kilic_coarse": {m: {k: list(v) for k, v in coarse[m].items()} for m in METHODS},
           "reference_per_pattern": {"".join(map(str, C.PATTERNS[k])): {q: ref[k][q] for q in ("n", "tau", "tau_se", "tau_cv", "kon", "qb", "bonds")}
                                     for k in sorted(ref)}}
json.dump(summary, open(os.path.join(a.out, "summary.json"), "w"), indent=1, default=float)
