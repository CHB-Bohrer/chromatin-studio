"""Bead-rate tables for every species from run_classes.py output, with validation graphs.

Per species and association hazard h: per count class of the centre bead, reference residence
(visit incl. rebinding inside the bead, merge gap 1.0), arrival rate from bulk and P(exit to
bulk); the engine's own per-site rule for the class (capture ~ summed affinity A, mean bond
dwell = affinity-weighted 1/release); and the table factors

  on  = [kon_ref(c)/kon_ref(top)] / [A(c)/A(top)]
  off = [dwell(c)/dwell(top)] / [tau_ref(c)/tau_ref(top)]

with top = all K sites of the species' strongest kind (factors 1 there).
Usage: class_analysis.py RUNS OUT  (writes tables-h*.json, class-summary.json, fig8-*.png)
"""
import glob, itertools, json, math, os, sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from episodes import visits  # noqa: E402
from species import SPECIES  # noqa: E402

K, GAP = 5, 1.0
MIN_VISITS = int(os.environ.get("MIN_VISITS", 5))
runs, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)


def reference(files):
    acc = defaultdict(lambda: dict(tau=[], arrivals=0, search=0.0, exits=[0, 0]))
    for f in files:
        d = np.load(f)
        lens, allb, cls, t_end = d["lengths"], d["bonds"], d["classes"], float(d["t_end"])
        assert not d["overflow"].any(), f
        start = np.r_[0, np.cumsum(lens)]
        for r in range(len(lens)):
            b = allb[start[r]:start[r + 1]]
            v, search = visits(b, K, GAP, t_end)
            a = acc[tuple(int(x) for x in cls[r])]
            a["search"] += search
            for x in v:
                if x["bead"] != 1:
                    continue
                a["arrivals"] += x["origin"] == "bulk"
                a["tau"].append(x["end"] - x["start"])
                a["exits"][0 if x["exit"] == "bulk" else 1] += 1
    rows = {}
    for c, a in acc.items():
        t = np.array(a["tau"])
        rows[c] = dict(n=len(t), tau=t.mean() if len(t) else np.nan,
                       tau_se=t.std(ddof=1) / math.sqrt(len(t)) if len(t) > 1 else np.nan,
                       kon=a["arrivals"] / a["search"] if a["search"] else np.nan,
                       kon_se=math.sqrt(max(a["arrivals"], 1)) / a["search"] if a["search"] else np.nan,
                       qb=a["exits"][0] / max(1, sum(a["exits"])))
    return rows


def engine_rule(sp, c):
    aff, rel = np.array(sp["affinity"]), np.array(sp["release"])
    A = float(np.dot(c, aff))
    dwell = float(np.dot(c, aff / rel) / A) if A > 0 else np.nan
    return A, dwell


summary, tables = {}, defaultdict(dict)
for name, sp in SPECIES.items():
    top = tuple(K if i == int(np.argmax(sp["affinity"])) else 0 for i in range(len(sp["kinds"])))
    for f_h in sorted({os.path.basename(f).split("-")[1] for f in glob.glob(os.path.join(runs, f"{name}-h*-*of*.npz"))}):
        h = float(f_h[1:])
        ref = reference(sorted(glob.glob(os.path.join(runs, f"{name}-{f_h}-*of*.npz"))))
        T = ref[top]
        A_top, d_top = engine_rule(sp, top)
        rows = []
        for c, r in sorted(ref.items()):
            A, dwell = engine_rule(sp, c)
            if A <= 0 or r["n"] < MIN_VISITS:
                continue
            tau_rel, kon_rel = r["tau"] / T["tau"], r["kon"] / T["kon"]
            on = kon_rel / (A / A_top)
            off = (dwell / d_top) / tau_rel
            rows.append(dict(cls=c, n=r["n"], tau_rel=tau_rel, kon_rel=kon_rel, A_rel=A / A_top, dwell_rel=dwell / d_top,
                             on=on, off=off, qb=r["qb"],
                             tau_rel_se=tau_rel * math.hypot(r["tau_se"] / r["tau"], T["tau_se"] / T["tau"]),
                             kon_rel_se=kon_rel * math.hypot(r["kon_se"] / r["kon"], T["kon_se"] / T["kon"])))
        summary[f"{name}@{h:g}"] = dict(
            kinds=sp["kinds"], on_rate=h, classes=len(rows),
            uncorrected_log_rmse_tau=float("nan") if not rows else float(np.sqrt(np.mean([np.log(r["dwell_rel"] / r["tau_rel"]) ** 2 for r in rows]))),
            uncorrected_log_rmse_kon=float("nan") if not rows else float(np.sqrt(np.mean([np.log(r["A_rel"] / r["kon_rel"]) ** 2 for r in rows]))),
            median_rel_se_tau=float("nan") if not rows else float(np.median([r["tau_rel_se"] / r["tau_rel"] for r in rows])),
            rows=[{k: (list(v) if k == "cls" else float(v)) for k, v in r.items()} for r in rows])
        tables[h][name] = {"kinds": sp["kinds"],
                           "classes": {",".join(map(str, r["cls"])): {"on": round(r["on"], 4), "off": round(r["off"], 4)}
                                       for r in rows}}
for h, t in tables.items():
    json.dump(t, open(os.path.join(out, f"tables-h{h:g}.json"), "w"), indent=1, default=float)
json.dump(summary, open(os.path.join(out, "class-summary.json"), "w"), indent=1, default=float)

# --- figures: per species, reference vs uncorrected engine rule (h = 0.8), and factor sensitivity to h
names = list(SPECIES)
fig, ax = plt.subplots(2, len(names), figsize=(4.4 * len(names), 8.2))
for j, name in enumerate(names):
    s = summary.get(f"{name}@0.8")
    if not s or not s["rows"]:
        continue
    R = s["rows"]
    for row, (key, eng, lab) in enumerate([("tau_rel", "dwell_rel", "residence"), ("kon_rel", "A_rel", "arrival from bulk")]):
        a = ax[row, j]
        x = np.array([r[key] for r in R]); y = np.array([r[eng] for r in R]); e = np.array([r[key + "_se"] for r in R])
        a.errorbar(x, y, xerr=e, fmt="o", ms=4, color="#e45756", alpha=.8, label="engine per-site rule")
        a.plot(x, x, "o", ms=3, color="#4c78a8", label="with table (= reference by construction)")
        lo, hi = min(x.min(), y.min()) * .8, max(x.max(), y.max()) * 1.25
        a.plot([lo, hi], [lo, hi], color="#999", lw=.8)
        a.set_xscale("log"); a.set_yscale("log")
        a.set_xlabel(f"reference {lab} / top class"); a.set_ylabel(f"bead rule {lab} / top class")
        err = s["uncorrected_log_rmse_tau" if row == 0 else "uncorrected_log_rmse_kon"]
        a.set_title(f"{name}: {lab}\n{len(R)} classes, uncorrected log RMSE {err:.2f}", fontsize=9)
        if row == 0 and j == 0:
            a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig8-classes-by-species.png"), dpi=160); plt.close(fig)

fig, ax = plt.subplots(1, len(names), figsize=(4.4 * len(names), 3.8))
for j, name in enumerate(names):
    a = ax[j]
    for h, col in zip((0.2, 0.8, 3.2), ("#72b7b2", "#222", "#f58518")):
        s = summary.get(f"{name}@{h:g}")
        if not s or not s["rows"]:
            continue
        R = sorted(s["rows"], key=lambda r: r["A_rel"])
        a.plot([r["A_rel"] for r in R], [r["off"] for r in R], "o", ms=3.5, color=col, label=f"release factor, h={h:g}")
        a.plot([r["A_rel"] for r in R], [r["on"] for r in R], "^", ms=3.5, mfc="none", color=col, label=f"capture factor, h={h:g}")
    a.axhline(1, color="#999", lw=.8); a.set_xscale("log")
    a.set_xlabel("summed affinity A / top class"); a.set_ylabel("table factor"); a.set_title(name)
    if j == 0:
        a.legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig9-factor-sensitivity.png"), dpi=160); plt.close(fig)
for k, s in summary.items():
    print(k, s["classes"], "uncorrected tau", round(s["uncorrected_log_rmse_tau"], 3), "kon", round(s["uncorrected_log_rmse_kon"], 3),
          "median rel se", round(s["median_rel_se_tau"], 3))
