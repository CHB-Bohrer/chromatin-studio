"""Paper figures that show how the bead-interior calibration works and how it was tested.

  cal-bead-method.png       the experiment: reference chain, one real bond log, how a visit is scored
  cal-bead-reference.png    is the reference right: parity with the CPU engine; residence is exponential
  cal-bead-heldout.png      held-out tests: fit on half the arrangements, predict the other half (3 factors);
                            an independent second run reproduces the HP1 table
  cal-bead-arrangement.png  control: arrangement inside the bead, with standard errors
  cal-bead-sensitivity.png  control: how the factors depend on the association hazard

Usage: paper_figures.py RUN_DIR_06 ANALYSIS_06 RUN_DIR_06b FIG_DIR
"""
import glob, itertools, json, math, os, pickle, sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from episodes import visits  # noqa: E402
from species import SPECIES  # noqa: E402

K, GAP = 5, 1.0
run06, ana06, run06b, figdir = sys.argv[1:5]
os.makedirs(figdir, exist_ok=True)
PATTERNS = np.array(list(itertools.product([0, 1, 2], repeat=K)))
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
KCOL = {"vacant": "#ffffff", "unmodified": "#bdbdbd", "H3K9me3": "#8064b0", "H3K27ac": "#dfaa49"}
SCOL = {"hp1": "#8064b0", "activator": "#d6a34a", "p300": "#4c78a8"}
LABEL = {"hp1": "HP1-like reader", "activator": "Sox2-like TF", "p300": "p300"}


def save(fig, name):
    fig.savefig(os.path.join(figdir, name), dpi=170, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ class statistics with arrangement ids
def class_stats(files, split=False):
    acc = defaultdict(lambda: dict(tau=[], arrivals=0, search=0.0))
    for f in files:
        d = np.load(f)
        meta = json.load(open(f.replace(".npz", ".json")))
        per = meta["arrangements"] * meta["replicas"]
        lens, allb, cls, t_end = d["lengths"], d["bonds"], d["classes"], float(d["t_end"])
        start = np.r_[0, np.cumsum(lens)]
        for r in range(len(lens)):
            arrangement = (r % per) // meta["replicas"]
            key = (tuple(int(x) for x in cls[r]), (arrangement % 2) if split else 0)
            v, search = visits(allb[start[r]:start[r + 1]], K, GAP, t_end)
            a = acc[key]
            a["search"] += search
            for x in v:
                if x["bead"] == 1:
                    a["arrivals"] += x["origin"] == "bulk"
                    a["tau"].append(x["end"] - x["start"])
    out = {}
    for key, a in acc.items():
        t = np.array(a["tau"])
        if len(t) < 5:
            continue
        out[key] = dict(n=len(t), tau=t.mean(), tau_se=t.std(ddof=1) / math.sqrt(len(t)),
                        kon=a["arrivals"] / a["search"], kon_se=math.sqrt(max(a["arrivals"], 1)) / a["search"])
    return out


def rel(st, c, top, q):
    v, t = st[c][q] / st[top][q], st[c]
    return v, v * math.hypot(t[q + "_se"] / t[q], st[top][q + "_se"] / st[top][q])


def engine_rule(sp, c):
    aff, relf = np.array(sp["affinity"]), np.array(sp["release"])
    A = float(np.dot(c, aff))
    return A, float(np.dot(c, aff / relf) / A) if A > 0 else np.nan


# ------------------------------------------------------------------ Figure: the experiment
def fig_method():
    f = sorted(glob.glob(os.path.join(run06b, "hp1-h0.8-*of*.npz")))[0]
    d = np.load(f)
    meta = json.load(open(f.replace(".npz", ".json")))
    lens = d["lengths"]; start = np.r_[0, np.cumsum(lens)]
    target = (0, 2, 3)
    rows = [r for r in range(len(lens)) if tuple(d["classes"][r]) == target and lens[r] > 40]
    r = rows[0]
    st, b = d["states"][r], d["bonds"][start[r]:start[r + 1]]
    v, _ = visits(b, K, GAP, float(d["t_end"]))
    kinds = SPECIES["hp1"]["kinds"]
    fig = plt.figure(figsize=(10.5, 5.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.35], width_ratios=[1.25, 1, 1], hspace=.45, wspace=.35)
    # (a) chain
    ax = fig.add_subplot(gs[0, :2]); ax.set_xlim(-1, 15.5); ax.set_ylim(-1.6, 2.2); ax.axis("off")
    for i, s in enumerate(st):
        ax.add_patch(Circle((i, 0), .36, fc=KCOL[kinds[s]], ec="#333", lw=.8))
        if i < 14:
            ax.plot([i + .36, i + .64], [0, 0], color="#333", lw=1)
    for j, lab in enumerate(["flank bead (random)", "test bead: one count class", "flank bead (random)"]):
        ax.add_patch(FancyBboxPatch((5 * j - .5, -.65), 4.9, 1.3, boxstyle="round,pad=0.02,rounding_size=0.3",
                                    fc="none", ec="#e45756" if j == 1 else "#999", lw=1.4 if j == 1 else .8, ls="-" if j == 1 else "--"))
        ax.text(5 * j + 2, -1.1, lab, ha="center", va="top", fontsize=8, color="#e45756" if j == 1 else "#555")
    ax.add_patch(Circle((7.3, 1.35), .25, fc="#2ca02c", ec="#333"))
    ax.annotate("", xy=(7.0, .45), xytext=(7.25, 1.1), arrowprops=dict(arrowstyle="->", color="#2ca02c"))
    ax.text(7.7, 1.45, "one reader per replica: diffuses; binds a site\nat hazard h x affinity; releases at its rate", fontsize=7.5, va="center")
    for k_, name in enumerate(["no nucleosome", "unmodified", "H3K9me3"]):
        ax.add_patch(Circle((-.6 + 3.3 * k_, 2.0), .16, fc=KCOL[kinds[k_]], ec="#333", lw=.6))
        ax.text(-.35 + 3.3 * k_, 2.0, name, va="center", fontsize=7.5)
    ax.set_title("a  Reference: one bead per nucleosome, three 1 kb beads of K = 5 sites", loc="left", fontsize=9)
    # (b) coarse rule text
    ax = fig.add_subplot(gs[0, 2]); ax.axis("off")
    ax.set_title("b  What the 1 kb model needs", loc="left", fontsize=9)
    ax.text(0, .95, "The 1 kb model sees one bead. Per count class c\n(how many sites of each kind) it needs:\n\n"
            "  residence  tau(c)  (rebinding inside the\n                bead included)\n"
            "  arrival     kon(c) from bulk\n\n"
            "Its own per-site rule gives capture ~ sum of\naffinities A(c), residence = mean bond dwell.\n"
            "The table stores the two ratios reference /\nrule, normalised to the top class.",
            va="top", fontsize=7.6, family="monospace")
    # (c) bond log
    ax = fig.add_subplot(gs[1, :])
    t0, t1 = 0, 380
    for (site, tb, tu) in b:
        if tu < t0 or tb > t1:
            continue
        ax.plot([tb, tu], [site, site], color="#333", lw=3, solid_capstyle="butt")
    for x in v:
        if x["start"] > t1:
            break
        if x["bead"] == 1:
            ax.add_patch(Rectangle((x["start"], 4.5), x["end"] - x["start"], 5, fc="#e45756", alpha=.18, ec="none"))
    ax.axhspan(4.5, 9.5, color="#e45756", alpha=.04)
    for i, s in enumerate(st):
        ax.add_patch(Rectangle((t0 - 14, i - .4), 9, .8, fc=KCOL[kinds[s]], ec="#333", lw=.5, clip_on=False))
    ax.set_xlim(t0 - 16, t1); ax.set_ylim(-.8, 14.8)
    ax.set_yticks([2, 7, 12]); ax.set_yticklabels(["bead 0", "test bead", "bead 2"])
    ax.set_xlabel("time (reduced units)")
    ax.set_title("c  One replica's bond log (HP1-like reader, class 0 vacant / 2 unmodified / 3 H3K9me3). Black: bonds on a site. "
                 "Red: one visit to the test bead,\n    bonds joined while the reader rebinds inside the bead within the merge gap (1.0). "
                 "tau = mean visit length; kon = visits started from bulk / time searching in bulk.", loc="left", fontsize=8)
    save(fig, "cal-bead-method.png")


# ------------------------------------------------------------------ Figure: the reference is right
def fig_reference():
    par = json.load(open(os.path.join(ana06, "parity-h1.json")))
    res = pickle.load(open(os.path.join(ana06, "results.pkl"), "rb"))
    fig, ax = plt.subplots(1, 4, figsize=(11.5, 2.9), gridspec_kw=dict(width_ratios=[1.5, 1, 1, 1], wspace=.35))
    cases = ["mn", "me0", "f25", "f50", "f75", "f100"]
    names = ["mono", "0%", "25%", "50%", "75%", "100%"]
    x = np.arange(len(cases))
    for j, (q, lab, col) in enumerate([(0, "residence", "#222"), (1, "association", "#4c78a8"), (2, "bonds/episode", "#f58518")]):
        y = [par[c]["ratio_reference_over_engine"][q] for c in cases]
        e = [par[c]["residence_se"] / par[c]["batched_reference"][0] if q == 0 else 0 for c in cases]
        ax[0].errorbar(x + (j - 1) * .18, y, yerr=e, fmt="o", ms=4, color=col, label=lab, capsize=2)
    ax[0].axhspan(.95, 1.05, color="#999", alpha=.15); ax[0].axhline(1, color="#999", lw=.8)
    ax[0].set_xticks(x); ax[0].set_xticklabels(names); ax[0].set_ylim(.85, 1.15)
    ax[0].set_ylabel("batched reference / CPU engine"); ax[0].legend(fontsize=7, loc="lower left")
    ax[0].set_title("a  Same rules as the engine\n(12-nucleosome arrays, H3K9me3 density)", loc="left", fontsize=8.5)
    for k, (pat, lab) in enumerate([((2,) * 5, "all H3K9me3"), ((2, 1, 1, 1, 2), "2 H3K9me3, apart"), ((1, 1, 2, 1, 1), "1 H3K9me3")]):
        key = int(np.flatnonzero((PATTERNS == np.array(pat)).all(1))[0])
        t = np.sort(np.asarray(res["ref"][key]["taus"]))
        s = 1 - np.arange(len(t)) / len(t)
        a = ax[k + 1]
        a.semilogy(t, s, color="#222", lw=1.2, label=f"reference (n = {len(t)})")
        a.semilogy(t, np.exp(-t / t.mean()), "--", color="#b279a2", label="exponential, same mean")
        a.set_ylim(1e-3, 1.05); a.set_xlabel("bead residence")
        cv = t.std() / t.mean()
        a.set_title(f"{'bcd'[k]}  {lab}: CV {cv:.2f}", loc="left", fontsize=8.5)
        if k == 0:
            a.set_ylabel("fraction of visits longer"); a.legend(fontsize=6.5)
    save(fig, "cal-bead-reference.png")


# ------------------------------------------------------------------ Figure: held-out tests
def fig_heldout():
    fig = plt.figure(figsize=(13.5, 7.4))
    gs = fig.add_gridspec(2, 4, hspace=.62, wspace=.42)
    scores = {}
    for j, name in enumerate(SPECIES):
        sp = SPECIES[name]
        top = tuple(K if i == int(np.argmax(sp["affinity"])) else 0 for i in range(len(sp["kinds"])))
        st = class_stats(sorted(glob.glob(os.path.join(run06b, f"{name}-h0.8-*of*.npz"))), split=True)
        A_st = {c: v for (c, h), v in st.items() if h == 0}
        B_st = {c: v for (c, h), v in st.items() if h == 1}
        A_top, d_top = engine_rule(sp, top)
        for row, q in enumerate(("tau", "kon")):
            a = fig.add_subplot(gs[row, j])
            meas, pred, raw, me, pe = [], [], [], [], []
            for c in sorted(B_st):
                if c not in A_st or engine_rule(sp, c)[0] <= 0:
                    continue
                m, mse = rel(B_st, c, top, q); p, pse = rel(A_st, c, top, q)
                A, dw = engine_rule(sp, c)
                meas.append(m); pred.append(p); me.append(mse); pe.append(pse)
                raw.append(dw / d_top if q == "tau" else A / A_top)
            meas, pred, raw = map(np.array, (meas, pred, raw))
            a.errorbar(meas, raw, xerr=me, fmt="o", ms=3.5, color="#e45756", alpha=.75, label="per-site rule, no table")
            a.errorbar(meas, pred, xerr=me, yerr=pe, fmt="o", ms=3.5, color=SCOL[name], label="table fitted on the other half")
            lo = min(meas.min(), pred.min(), raw.min()) * .85; hi = max(meas.max(), raw.max()) * 1.15
            a.plot([lo, hi], [lo, hi], color="#999", lw=.8); a.set_xscale("log"); a.set_yscale("log")
            e_t = float(np.sqrt(np.mean(np.log(pred / meas) ** 2))); e_r = float(np.sqrt(np.mean(np.log(raw / meas) ** 2)))
            noise = float(np.sqrt(np.mean((np.array(me) / meas) ** 2 + (np.array(pe) / pred) ** 2)))
            scores[f"{name}:{q}"] = dict(table=e_t, rule=e_r, noise=noise, classes=len(meas))
            a.set_title(f"{LABEL[name]}: {'residence' if q == 'tau' else 'arrival'}\n"
                        f"log RMSE: table {e_t:.3f}, noise {noise:.3f}\n"
                        f"per-site rule {e_r:.2f}", loc="left", fontsize=8)
            a.set_xlabel("held-out measurement / top class"); a.set_ylabel("prediction / top class")
            if j == 0 and row == 0:
                a.legend(fontsize=6.5, loc="lower right")
    # independent run reproduces the HP1 table
    res = pickle.load(open(os.path.join(ana06, "results.pkl"), "rb"))
    cls = defaultdict(lambda: [0.0, 0.0, 0, 0.0, 0.0])          # tau*n, se^2 n^2, n, kon sum, kon se^2
    for key, r in res["ref"].items():
        p = PATTERNS[key]
        c = (int((p == 0).sum()), int((p == 1).sum()), int((p == 2).sum()))
        if r["n"]:
            a_ = cls[c]; a_[0] += r["tau"] * r["n"]; a_[1] += (r["tau_se"] * r["n"]) ** 2 if np.isfinite(r["tau_se"]) else 0; a_[2] += r["n"]
    run1 = {c: (v[0] / v[2], math.sqrt(v[1]) / v[2]) for c, v in cls.items() if v[2] >= 5}
    st2 = class_stats(sorted(glob.glob(os.path.join(run06b, "hp1-h0.8-*of*.npz"))))
    run2 = {c: (v["tau"], v["tau_se"]) for (c, _), v in st2.items()}
    top = (0, 0, 5)
    xs, ys, xe, ye = [], [], [], []
    for c in sorted(set(run1) & set(run2)):
        if c[2] + c[1] == 0:
            continue
        x, xse = run1[c][0] / run1[top][0], run1[c][0] / run1[top][0] * math.hypot(run1[c][1] / run1[c][0], run1[top][1] / run1[top][0])
        y, yse = run2[c][0] / run2[top][0], run2[c][0] / run2[top][0] * math.hypot(run2[c][1] / run2[c][0], run2[top][1] / run2[top][0])
        xs.append(x); ys.append(y); xe.append(xse); ye.append(yse)
    a = fig.add_subplot(gs[:, 3])
    a.errorbar(xs, ys, xerr=xe, yerr=ye, fmt="o", ms=4, color=SCOL["hp1"])
    lo, hi = min(xs + ys) * .9, max(xs + ys) * 1.08
    a.plot([lo, hi], [lo, hi], color="#999", lw=.8)
    e = float(np.sqrt(np.mean(np.log(np.array(ys) / np.array(xs)) ** 2)))
    scores["hp1:replication_tau"] = e
    a.set_xlabel("run 1: 243 patterns, 16 replicas\n(residence / all H3K9me3)"); a.set_ylabel("run 2: count classes, new seeds and arrangements")
    a.set_title(f"HP1-like reader: two independent runs\nlog RMSE {e:.3f} over {len(xs)} classes", loc="left", fontsize=8)
    save(fig, "cal-bead-heldout.png")
    return scores


# ------------------------------------------------------------------ Figure: arrangement control with SEs
def fig_arrangement():
    res = pickle.load(open(os.path.join(ana06, "results.pkl"), "rb"))
    fig, ax = plt.subplots(1, 2, figsize=(8.5, 3.0), gridspec_kw=dict(wspace=.35))
    for a, (n2, title) in zip(ax, [(2, "two H3K9me3 sites, three unmodified"), (3, "three H3K9me3 sites, two unmodified")]):
        groups = defaultdict(list)
        for key, r in res["ref"].items():
            p = PATTERNS[key]
            if (p == 2).sum() == n2 and (p == 1).sum() == K - n2 and r["n"] > 5:
                pos = np.flatnonzero(p == 2)
                groups[int(pos.max() - pos.min())].append((r["tau"], r["tau_se"], r["n"]))
        xs = sorted(groups)
        m = [np.average([g[0] for g in groups[x]], weights=[g[2] for g in groups[x]]) for x in xs]
        se = [math.sqrt(sum((g[1] * g[2]) ** 2 for g in groups[x])) / sum(g[2] for g in groups[x]) for x in xs]
        a.errorbar(xs, m, yerr=se, fmt="o-", color="#222", capsize=3, label="reference, mean ± SE")
        pooled = np.average(m, weights=[len(groups[x]) for x in xs])
        a.axhline(pooled, color="#4c78a8", ls="--", label="count-class table (one value)")
        a.set_xlabel("span of the marked sites (nucleosomes)"); a.set_ylabel("bead residence")
        spread = (max(m) - min(m)) / pooled
        a.set_title(f"{title}\nfull range {100 * spread:.0f}% of the class mean", loc="left", fontsize=8.5)
        a.set_xticks(xs)
        a.legend(fontsize=7)
    save(fig, "cal-bead-arrangement.png")


# ------------------------------------------------------------------ Figure: hazard sensitivity
def fig_sensitivity():
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.2), gridspec_kw=dict(wspace=.3))
    summary = json.load(open(os.path.join(os.path.dirname(run06b), "analysis-2026-12-06b", "class-summary.json")))
    for j, name in enumerate(SPECIES):
        a = ax[j]
        for h, col in zip((0.2, 0.8, 3.2), ("#72b7b2", "#222", "#f58518")):
            R = sorted(summary[f"{name}@{h:g}"]["rows"], key=lambda r: r["A_rel"])
            a.plot([r["A_rel"] for r in R], [r["off"] for r in R], "o", ms=3.5, color=col, label=f"release factor, h = {h:g}")
            a.plot([r["A_rel"] for r in R], [r["on"] for r in R], "^", ms=3.5, mfc="none", color=col, label=f"capture factor, h = {h:g}")
        a.axhline(1, color="#999", lw=.8); a.set_xscale("log")
        a.set_xlabel("summed affinity of the bead / top class"); a.set_title(LABEL[name], loc="left")
        if j == 0:
            a.set_ylabel("table factor"); a.legend(fontsize=6.5)
    save(fig, "cal-bead-sensitivity.png")


fig_method()
fig_reference()
scores = fig_heldout()
fig_arrangement()
fig_sensitivity()
json.dump(scores, open(os.path.join(os.path.dirname(run06b), "analysis-2026-12-06b", "heldout-scores.json"), "w"), indent=1)
print(json.dumps(scores, indent=1))
