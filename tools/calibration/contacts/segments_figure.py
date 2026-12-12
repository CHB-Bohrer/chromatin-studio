"""Analysis and figure for the isolated-segment pairwise test (segments.py).

  cal-pairwise-segments.png
    a) dilute pair free energy dF2(a,b) of two nucleosome-resolution 1 kb segments against the 1 kb
       model's pair free energy, for every count pair, 0.4/0.8/1.2 kT (engine and calibrated rules)
    b) arrangement inside the bead: dF2 for marks clustered against spread, same counts
    c) three-body test: triplet free energy dF3(a,b,c) against the sum of its three pair free energies,
       for nucleosome-resolution segments and for 1 kb beads (pairwise by construction)
  cal-pairwise-environment.png
    contact free energy of marked-marked, marked-unmarked and unmarked pairs inside the dense 400 kb
    chain, split by the marks around the pair, reference against 1 kb model (environment.py output)

Usage: segments_figure.py PAIRWISE_DIR FIG_DIR
"""
import itertools
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

d, figdir = sys.argv[1], sys.argv[2]
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
C = 0                                               # 32 nm cutoff
EPSC = {0.4: "#9ecae1", 0.8: "#3182bd", 1.2: "#08306b"}


def load(path):
    z = np.load(path + ".npz")
    j = json.load(open(path + ".json"))
    return z, j["rows"]


def table(z, rows, field, key=lambda r: (r["eps"], tuple(r["combo"]), r["arrangement"]), blocks=8):
    """Mean and block SE of a per-replica observable, grouped by key."""
    groups = {}
    for i, r in enumerate(rows):
        groups.setdefault(key(r), []).append(i)
    out = {}
    for k, idx in groups.items():
        v = field[idx]
        parts = np.array_split(v, min(blocks, len(v)))
        out[k] = (v.mean(), np.std([p.mean() for p in parts], ddof=1) / np.sqrt(len(parts)))
    return out


def free(tab, base_of):
    res = {}
    for k, (m, s) in tab.items():
        b, bs = tab[base_of(k)]
        if m > 0 and b > 0:
            res[k] = (-np.log(m / b), np.sqrt((s / m) ** 2 + (bs / b) ** 2))
    return res


out = {}
fine2, rows2 = load(os.path.join(d, "segments-fine-S2"))
F2 = free(table(fine2, rows2, fine2["pair_contact"][:, 0, C]), lambda k: (k[0], (0, 0), k[2]))
coarse2 = {}
for rule in ("engine", "calibrated"):
    z, rr = load(os.path.join(d, rule, "segments-coarse-S2"))
    coarse2[rule] = free(table(z, rr, z["pair_contact"][:, 0, C]), lambda k: (k[0], (0, 0), k[2]))
fine3, rows3 = load(os.path.join(d, "segments-fine-S3"))
F3 = free(table(fine3, rows3, fine3["all_contact"][:, C]), lambda k: (k[0], (0, 0, 0), k[2]))
coarse3 = {}
for rule in ("engine", "calibrated"):
    z, rr = load(os.path.join(d, rule, "segments-coarse-S3"))
    coarse3[rule] = free(table(z, rr, z["all_contact"][:, C]), lambda k: (k[0], (0, 0, 0), k[2]))

fig, axes = plt.subplots(1, 4, figsize=(13, 3.5))
ax = axes[0]
for e in EPSC:
    for rule, mk in (("engine", "x"), ("calibrated", "o")):
        xs, ys, xe, ye = [], [], [], []
        for k, (v, s) in F2.items():
            if k[0] == e and k[2] == "random" and k[1] != (0, 0) and (e, k[1], "random") in coarse2[rule]:
                c, cs = coarse2[rule][(e, k[1], "random")]
                xs.append(v); xe.append(s); ys.append(c); ye.append(cs)
        ax.errorbar(xs, ys, xerr=xe, yerr=ye, fmt=mk, ms=3.5, color=EPSC[e], elinewidth=0.5,
                    mfc="none" if rule == "engine" else EPSC[e],
                    label=f"{e} kT, {'engine' if rule == 'engine' else 'calibrated'} rule")
lim = [-1.5, 0.5]
ax.plot(lim, lim, color="0.6", ls="--", lw=0.8)
ax.set_xlabel("ΔF₂, two 200 bp segments (kT)")
ax.set_ylabel("ΔF₂, two 1 kb beads (kT)")
ax.set_title("a  Isolated pairs, all 21 count pairs", fontsize=8.5, loc="left")
ax.legend(fontsize=5.8, frameon=False)

ax = axes[1]
for e in EPSC:
    n = np.arange(6)
    for arr, ls in (("clustered", "-"), ("spread", ":"), ("random", "--")):
        y = [F2.get((e, (k, k), arr), (np.nan, 0))[0] for k in n]
        ax.plot(n, y, ls, color=EPSC[e], lw=1.2, label=f"{e} kT {arr}" if e == 1.2 else None)
ax.set_xlabel("H3K9me3 nucleosomes in each bead (a = b)")
ax.set_ylabel("ΔF₂ (kT)")
ax.set_title("b  Where the marks sit inside the bead", fontsize=8.5, loc="left")
ax.legend(fontsize=6, frameon=False)

ax = axes[2]
rows_out = []
for model, F3m, F2m in (("200 bp", F3, F2), ("1 kb (calibrated)", coarse3["calibrated"], coarse2["calibrated"])):
    for k, (v, s) in F3m.items():
        e, combo, arr = k
        if combo == (0, 0, 0) or arr != "random":
            continue
        terms = [F2m.get((e, tuple(sorted(p)), "random")) for p in itertools.combinations(combo, 2)]
        if any(t is None for t in terms):
            continue
        ssum = sum(t[0] for t in terms)
        sse = np.sqrt(sum(t[1] ** 2 for t in terms))
        rows_out.append(dict(model=model, eps=e, combo=combo, dF3=v, dF3_se=s, pair_sum=ssum, pair_sum_se=sse))
        ax.errorbar(ssum, v, xerr=sse, yerr=s, fmt="o" if model == "200 bp" else "s", ms=3.5, color=EPSC[e],
                    mfc=EPSC[e] if model == "200 bp" else "none", elinewidth=0.5)
ax.plot([-4, 1], [-4, 1], color="0.6", ls="--", lw=0.8)
ax.plot([], [], "ko", ms=3.5, label="200 bp segments")
ax.plot([], [], "ks", ms=3.5, mfc="none", label="1 kb beads (pairwise by construction)")
ax.set_xlabel("sum of the three pair ΔF₂ (kT)")
ax.set_ylabel("ΔF₃, all three in contact (kT)")
ax.set_title("c  Three-body test", fontsize=8.5, loc="left")
ax.legend(fontsize=6, frameon=False)

ax = axes[3]
for model, marker in (("200 bp", "o"), ("1 kb (calibrated)", "s")):
    r = [x for x in rows_out if x["model"] == model]
    excess = [x["dF3"] - x["pair_sum"] for x in r]
    err = [np.hypot(x["dF3_se"], x["pair_sum_se"]) for x in r]
    xs = [x["pair_sum"] for x in r]
    ax.errorbar(xs, excess, yerr=err, fmt=marker, ms=3.5, color="#54278f" if model == "200 bp" else "#e6550d",
                mfc="none" if marker == "s" else None, elinewidth=0.5, label=model)
ax.axhline(0, color="0.6", lw=0.8)
ax.set_xlabel("sum of the three pair ΔF₂ (kT)")
ax.set_ylabel("ΔF₃ − Σ ΔF₂ (kT)")
ax.set_title("d  Non-additive part", fontsize=8.5, loc="left")
ax.legend(fontsize=6.5, frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(figdir, "cal-pairwise-segments.png"), dpi=170, bbox_inches="tight")
out["pairs"] = [dict(eps=k[0], combo=k[1], arrangement=k[2], dF2=v[0], se=v[1]) for k, v in F2.items()]
out["coarse_pairs"] = {rule: [dict(eps=k[0], combo=k[1], dF2=v[0], se=v[1]) for k, v in t.items()]
                       for rule, t in coarse2.items()}
out["triplets"] = rows_out

envfiles = [f for f in sorted(os.listdir(d)) if f.startswith("environment-")]
if envfiles:
    fig, axes = plt.subplots(1, len(envfiles), figsize=(4.6 * len(envfiles), 3.4), squeeze=False)
    for ax, f in zip(axes[0], envfiles):
        e = json.load(open(os.path.join(d, f)))
        labels, k = [], 0
        for c, cname in enumerate(e["classes"]):
            for i in range(3):
                for j in range(i, 3):
                    R, Rs = e["reference"]["dF"][c][i][j], e["reference"]["se"][c][i][j]
                    G, Gs = e["coarse"]["dF"][c][i][j], e["coarse"]["se"][c][i][j]
                    if R is None or G is None or not np.isfinite(R) or not np.isfinite(G):
                        continue
                    ax.errorbar(k - 0.15, R, yerr=Rs, fmt="o", color="k", ms=4)
                    ax.errorbar(k + 0.15, G, yerr=Gs, fmt="s", color="#08519c", ms=4, mfc="none")
                    labels.append(f"{cname.replace('-unmarked', '–U').replace('marked', 'M').replace('unM', 'U')}\n"
                                  f"{e['envs'][i]}/{e['envs'][j]}")
                    k += 1
        ax.axhline(0, color="0.7", lw=0.6)
        ax.set_xticks(range(len(labels)), labels, fontsize=5.8, rotation=90)
        ax.set_ylabel("contact ΔF (kT)")
        ax.set_title(f"{e['eps_nuc']} kT: reference (●) vs 1 kb, ε₁ {e['eps1']:.2f}, repulsion {e['cross']:.2f} (□)",
                     fontsize=7.5)
    fig.suptitle("Inside dense chromatin: a pair's contact free energy against the marks around it "
                 "(M = 4–5 marks, U = 0–1; surroundings = mean count within ±4 kb)", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "cal-pairwise-environment.png"), dpi=170, bbox_inches="tight")
with open(os.path.join(d, "pairwise-summary.json"), "w") as fh:
    json.dump(out, fh, default=lambda o: list(o) if isinstance(o, tuple) else float(o))
print("wrote")
