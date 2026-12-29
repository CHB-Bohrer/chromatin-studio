"""Draw the paper's figures from docs/paper/data/. Only stale figures are redrawn.

    python docs/paper/figures/make_figures.py            # redraw what changed
    python docs/paper/figures/make_figures.py --force    # redraw everything
    python docs/paper/figures/make_figures.py val-wlc    # redraw named figures

Each figure is one function registered with @figure(name, inputs). A figure is
stale when its SVG is missing, or when the hash of its input files plus its own
drawing code (and the shared style) differs from the one recorded in
.figure-cache.json. Nothing here runs a simulation.

Style: three categorical hues at most (blue, orange, aqua: the set that stays
distinct under colour-vision deficiency), engine output as filled markers,
closed-form references as dashed grey lines, measurements as hollow diamonds,
accepted ranges as pale grey bands. One y-axis per panel.
"""

import hashlib
import inspect
import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
CACHE = HERE / ".figure-cache.json"

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
HUES = [BLUE, ORANGE, AQUA]
INK, MUTED, GRID, REF, BAND = "#191919", "#666666", "#e6e6e6", "#7a7a7a", "#ececec"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9.5, "axes.titleweight": "bold",
    "axes.labelsize": 9, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False, "legend.fontsize": 8,
    "lines.linewidth": 2, "lines.markersize": 5, "svg.fonttype": "path", "figure.dpi": 100,
})

REGISTRY = {}


def figure(name, inputs=()):
    def wrap(fn):
        REGISTRY[name] = (fn, list(inputs))
        return fn
    return wrap


def data(name):
    return json.loads((DATA / name).read_text())


def save(fig, name):
    fig.savefig(HERE / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def model(ax, x, y, err=None, color=BLUE, label="Engine", marker="o"):
    ax.errorbar(x, y, yerr=err, fmt=marker, color=color, ms=7.5, mew=1.2, mec="white", elinewidth=1.2,
                capsize=0, label=label, zorder=3)


def reference(ax, x, y, label="Closed form", color=REF):
    ax.plot(x, y, "--", color=color, lw=1.6, label=label, zorder=2)


def measured(ax, x, y, err=None, label="Measured"):
    ax.errorbar(x, y, yerr=err, fmt="D", mfc="white", mec=INK, color=INK, ms=6, mew=1.3, elinewidth=1.1,
                capsize=2, label=label, zorder=4)


# ---------------------------------------------------------------- generic report renderer

def draw_report_figure(ax, spec, legend=True):
    """Render one figure description written by a component study (core.figure)."""
    groups = {}
    for s in spec["series"]:
        x = [v for v in s["x"]]
        y = s["y"]
        if s["role"] == "reference":
            ax.plot(x, y, "--", color=REF, lw=1.6, label=s["label"], zorder=2)
        elif s["role"] == "experiment":
            if s["style"] in ("line", "connected"):
                ax.plot(x, y, "-", color="#b5b5b5", lw=3, alpha=0.8, label=s["label"], zorder=1)
            else:
                measured(ax, x, y, label=s["label"])
        else:
            key = s.get("group") or s["label"]
            color = groups.setdefault(key, HUES[len(groups) % 3])
            err = None
            if s.get("low") and s.get("high"):
                err = [[max(v - lo, 0) for v, lo in zip(y, s["low"])], [max(hi - v, 0) for v, hi in zip(y, s["high"])]]
            if s["style"] in ("line", "step"):
                ax.plot(x, y, "-", color=color, lw=2, label=s["label"])
            else:
                model(ax, x, y, err, color=color, label=s["label"])
                if s["style"] == "connected":
                    ax.plot(x, y, "-", color=color, lw=1.2, alpha=0.6)
    for b in spec.get("bands") or []:
        if b.get("y"):
            lo, hi = b["y"]
            ax.axhspan(lo if lo is not None else ax.get_ylim()[0], hi if hi is not None else ax.get_ylim()[1],
                       color=BAND, zorder=0, label=b["label"])
    ax.set_xscale(spec.get("x_scale") or "linear")
    ax.set_yscale(spec.get("y_scale") or "linear")
    ax.set_xlabel(spec["x_label"])
    ax.set_ylabel(spec["y_label"])
    ax.set_title(spec["title"], loc="left")
    if legend:
        ax.legend(loc="best")


def report_panels(name, study, figure_ids, size):
    d = data(f"component-{study}.json")
    specs = {f["id"]: f for f in d.get("figures") or []}
    fig, axes = plt.subplots(1, len(figure_ids), figsize=size)
    axes = [axes] if len(figure_ids) == 1 else axes
    for ax, fid in zip(axes, figure_ids):
        draw_report_figure(ax, specs[fid])
    fig.tight_layout()
    save(fig, name)


def checks_panel(name, study, title, labels, size=(6.4, 2.6)):
    """Observed / expected for each analytical check, with the accepted window."""
    d = data(f"component-{study}.json")
    checks = [c for c in d["checks"] if c.get("expected")]
    fig, ax = plt.subplots(figsize=size)
    ys = list(range(len(checks)))[::-1]
    for y, c in zip(ys, checks):
        ratio = c["observed"] / c["expected"]
        err = (c.get("sem") or 0) / abs(c["expected"])
        allowed = (c.get("allowed") or 0) / abs(c["expected"])
        ax.add_patch(plt.Rectangle((1 - allowed, y - 0.3), 2 * allowed, 0.6, color=BAND, zorder=0, lw=0))
        ax.errorbar(ratio, y, xerr=err, fmt="o", color=BLUE if c["passed"] else ORANGE, ms=6, mec="white",
                    mew=1.5, elinewidth=1.4, zorder=3)
    ax.axvline(1, ls="--", color=REF, lw=1.4)
    ax.set_yticks(ys)
    ax.set_yticklabels([labels.get(c["id"], c["label"]) for c in checks])
    ax.set_xlabel("engine / closed form   (grey: accepted window)")
    ax.set_title(title, loc="left")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, name)


# ---------------------------------------------------------------- schematics

def box(ax, x, y, w, h, text, color="#f3f6fb", edge=BLUE, size=8.5, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=color, ec=edge,
                                lw=1.3))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, color=INK, weight=weight,
            wrap=True)


def arrow(ax, a, b, color=MUTED, style="-|>", rad=0.0):
    ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle=style, color=color, lw=1.3,
                                                    connectionstyle=f"arc3,rad={rad}", shrinkA=2, shrinkB=2))


@figure("fig-feedback")
def fig_feedback():
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.1, 4.9)
    ax.axis("off")
    W, H = 1.9, 0.75
    nodes = {
        "marks": (0.2, 3.5, "Histone marks\n(§4)"), "nuc": (0.2, 2.1, "Nucleosomes &\nremodelers (§4)"),
        "tf": (2.7, 2.8, "Protein binding\n& recruitment (§3)"), "reg": (5.2, 2.8, "Promoter ON &\ninitiation (§7)"),
        "pol": (7.8, 2.8, "Polymerases\n& RNA (§7)"), "poly": (5.2, 0.5, "Chromatin folding\n& contacts (§2)"),
        "coh": (2.7, 0.5, "Cohesin loops\n(§5)"), "env": (7.8, 0.5, "Envelope, tethers,\nbodies (§6)"),
    }
    for key, (x, y, t) in nodes.items():
        box(ax, x, y, W, H, t, edge=ORANGE if key in ("marks", "nuc") else BLUE)
    c = {k: (x + W / 2, y + H / 2) for k, (x, y, _) in nodes.items()}
    e = lambda k, dx=0, dy=0: (c[k][0] + dx, c[k][1] + dy)  # noqa: E731
    arrow(ax, e("marks", W / 2), e("tf", -W / 2, 0.2))
    arrow(ax, e("nuc", W / 2), e("tf", -W / 2, -0.2))
    arrow(ax, e("tf", W / 2), e("reg", -W / 2))
    arrow(ax, e("reg", W / 2), e("pol", -W / 2))
    arrow(ax, e("tf", 0, H / 2), e("marks", W / 2, 0.2), rad=0.3)
    arrow(ax, e("pol", 0, -H / 2), e("poly", W / 2, 0.2), rad=-0.2)
    arrow(ax, e("pol", -0.3, H / 2), e("nuc", 0.3, H / 2), rad=0.35)
    arrow(ax, e("coh", W / 2), e("poly", -W / 2))
    arrow(ax, e("env", -W / 2), e("poly", W / 2, -0.15))
    arrow(ax, e("poly", 0, H / 2), e("reg", 0, -H / 2))
    arrow(ax, e("poly", -0.4, H / 2), e("tf", 0.4, -H / 2))
    ax.text(5.0, 0.05, "Orange: states on the genome    Blue: molecules, rates and 3D structure", ha="center",
            fontsize=8, color=MUTED)
    save(fig, "fig-feedback")


@figure("fig-step")
def fig_step():
    fig, ax = plt.subplots(figsize=(7.2, 1.9))
    ax.set_xlim(0, 10.6)
    ax.set_ylim(0, 2)
    ax.axis("off")
    box(ax, 0.1, 0.55, 1.6, 0.9, "Move particles\n(Brownian, §2)\n× sub-steps", color="#fff4ee", edge=ORANGE,
        size=7.6)
    steps = ["Bind &\nrelease", "Nucleosome\nturnover", "Sliding", "Marks", "Cohesin", "Tethers", "Genes\n& RNA"]
    x = 2.1
    for i, s in enumerate(steps):
        box(ax, x, 0.6, 1.0, 0.8, s, size=7.4)
        if i:
            arrow(ax, (x - 0.13, 1.0), (x, 1.0))
        x += 1.15
    arrow(ax, (1.72, 1.0), (2.1, 1.0))
    ax.annotate("", xy=(0.9, 0.5), xytext=(x - 0.6, 0.5),
                arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.2, connectionstyle="arc3,rad=0.25"))
    ax.text(5.6, 0.02, "next step: t → t + Δt", ha="center", fontsize=8, color=MUTED)
    ax.text(6.1, 1.62, "reaction families, rates frozen over Δt", ha="center", fontsize=8, color=MUTED)
    save(fig, "fig-step")


@figure("fig-potentials")
def fig_potentials():
    """Pair energies with the 1 kb model's values (Jusuf et al. 2026 forces)."""
    import numpy as np
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.2))
    r = np.linspace(0, 1.6, 200)
    eps, sigma = 6.0, 1.0
    axes[0].plot(r, np.where(r < sigma, eps / 2 * (1 - r ** 2 / sigma ** 2) ** 2, 0), color=BLUE)
    axes[0].set_title("Soft repulsion", loc="left")
    axes[0].set_xlabel("distance r / σ")
    axes[0].set_ylabel("energy (kT)")
    R, depth = 1.5, 1.0
    r2 = np.linspace(0, 2, 200)
    for f, ls, label in ((1.0, "-", "both beads fully marked"), (0.5, "--", "half of each bead marked")):
        axes[1].plot(r2, np.where(r2 < R, -depth * f * f * (1 - r2 ** 2 / R ** 2) ** 2, 0), ls, color=BLUE,
                     lw=2 if ls == "-" else 1.5, label=label)
    axes[1].set_title("Mark attraction (optional)", loc="left")
    axes[1].set_xlabel("distance r / bond length")
    axes[1].legend(loc="lower right", fontsize=6.5)
    d = np.linspace(-1, 2, 200)
    axes[2].plot(d, np.where(d > 0, 0.5 * 1.0 * d ** 2, 0), color=BLUE)
    axes[2].set_title("Confining wall (k_w = 1)", loc="left")
    axes[2].set_xlabel("distance past the wall (bond lengths)")
    fig.tight_layout()
    save(fig, "fig-potentials")


@figure("fig-bead-interior")
def fig_bead_interior():
    """Cartoon of one 1 kb bead holding five nucleosome sites (no data)."""
    from matplotlib.patches import Circle
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    ax.set_xlim(0, 10.5)
    ax.set_ylim(-0.45, 4.3)
    ax.set_aspect("equal")
    ax.axis("off")
    purple, grey = "#8064b0", "#bdbdbd"
    # Neighbouring beads and springs (3D polymer level).
    for x in (0.9, 6.1):
        ax.add_patch(Circle((x, 2.2), 0.55, fc="#f3f6fb", ec=BLUE, lw=1.3))
    ax.plot([1.45, 1.95], [2.2, 2.2], color=MUTED, lw=1.5)
    ax.plot([5.05, 5.55], [2.2, 2.2], color=MUTED, lw=1.5)
    ax.add_patch(Circle((3.5, 2.2), 1.55, fc="#f3f6fb", ec=BLUE, lw=1.6))
    ax.text(3.5, 4.05, "one 1 kb bead: a 3D particle", ha="center", fontsize=8.5, color=INK)
    # Five nucleosome sites on the bead's 1D lattice.
    states = ["marked", "marked", "vacant", "plain", "marked"]
    xs = [2.38, 2.94, 3.5, 4.06, 4.62]
    ax.plot([2.1, 4.9], [2.2, 2.2], color=INK, lw=1.0, zorder=1)
    for x, st in zip(xs, states):
        if st == "vacant":
            ax.add_patch(Circle((x, 2.2), 0.22, fc="white", ec=MUTED, lw=1.1, ls="--", zorder=2))
        else:
            ax.add_patch(Circle((x, 2.2), 0.22, fc=purple if st == "marked" else grey, ec="white", lw=1.0, zorder=2))
    # A factor bound at the vacant site, a reader on a marked site.
    ax.add_patch(Circle((3.5, 2.75), 0.17, fc=ORANGE, ec="white", zorder=3))
    ax.plot([3.5, 3.5], [2.42, 2.58], color=ORANGE, lw=1.2)
    ax.add_patch(Circle((2.38, 1.62), 0.17, fc=AQUA, ec="white", zorder=3))
    ax.plot([2.38, 2.38], [1.79, 1.98], color=AQUA, lw=1.2)
    ax.text(3.5, -0.2, "5 nucleosome sites (200 bp each)\non a 1D lattice inside the bead", ha="center",
            fontsize=8, color=MUTED)
    # Legend and rules.
    lx = 7.2
    items = [(purple, "occupied, marked (e.g. H3K9me3)"), (grey, "occupied, unmarked"), ("white", "vacant site"),
             (ORANGE, "TF bound at one site"), (AQUA, "reader bound at one site")]
    for k, (color, label) in enumerate(items):
        y = 3.75 - 0.36 * k
        ax.add_patch(Circle((lx, y), 0.12, fc=color, ec=MUTED if color == "white" else "white", lw=1.0,
                            ls="--" if color == "white" else "-"))
        ax.text(lx + 0.25, y, label, va="center", fontsize=7.6, color=INK)
    rules = ("Bead encounter hazard = sum over its sites\n"
             "Release uses the state of the bound site\n"
             "Attraction well × marked fraction of each bead\n"
             "Marks, turnover and sliding: per site")
    ax.text(lx - 0.15, 1.05, rules, va="center", fontsize=7.6, color=INK, linespacing=1.5)
    save(fig, "fig-bead-interior")


@figure("fig-protein-modes")
def fig_protein_modes():
    """Cartoons of the two protein-protein modes, with the attraction curve drawn from its formula."""
    import numpy as np
    from matplotlib.patches import Circle
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.5), gridspec_kw={"width_ratios": [1, 1.25, 1]})
    a = axes[0]
    a.set_xlim(0, 4)
    a.set_ylim(-0.7, 3)
    a.set_aspect("equal")
    a.axis("off")
    a.set_title("Bond mode", loc="left")
    pts = [(0.8, 1.5), (2.0, 2.2), (3.2, 1.5), (2.0, 0.8)]
    for (x1, y1), (x2, y2) in [(pts[0], pts[1]), (pts[1], pts[2]), (pts[1], pts[3])]:
        a.plot([x1, x2], [y1, y2], color=MUTED, lw=1.3, zorder=1)
    for x, y in pts:
        a.add_patch(Circle((x, y), 0.3, fc=BLUE, ec="white", zorder=2))
    a.text(2.0, -0.45, "springs form and break with\nhazards; valence caps bonds", ha="center", fontsize=7.2,
           color=MUTED)
    b = axes[1]
    sigma, rc, eps = 0.6, 1.0, 1.5
    r = np.linspace(0.33, 1.15, 400)
    s = np.clip((r - sigma) / (rc - sigma), 0, 1)
    well = -eps * (1 - s ** 2) ** 2
    w = sigma / 2 ** (1 / 6)
    rr = np.maximum(r, sigma / 2)
    core = np.where(r < sigma, 4 * ((w / rr) ** 12 - (w / rr) ** 6) + 1, 0.0)
    b.plot(r, well + core, color=BLUE, label="total (well + core)")
    b.plot(r, well, "--", color=REF, lw=1.4, label="well only")
    b.axvline(sigma, color=MUTED, lw=0.8, ls=":")
    b.axvline(rc, color=MUTED, lw=0.8, ls=":")
    b.text(sigma, 2.6, " σ = contact", fontsize=7, color=MUTED)
    b.text(rc, 2.6, " r_c", fontsize=7, color=MUTED)
    b.set_ylim(-2, 3)
    b.set_xlabel("centre distance r")
    b.set_ylabel("energy (kT)")
    b.set_title("Attraction mode (ε = 1.5 kT)", loc="left")
    b.legend(loc="upper right", fontsize=7, bbox_to_anchor=(1.0, 0.85))
    c = axes[2]
    c.set_xlim(0, 4)
    c.set_ylim(0, 3)
    c.set_aspect("equal")
    c.axis("off")
    c.set_title("A bonded cluster", loc="left")
    cluster = [(1.6, 1.7), (2.2, 1.9), (2.0, 1.3), (2.6, 1.4), (1.5, 1.1)]
    for k in range(len(cluster) - 1):
        (x1, y1), (x2, y2) = cluster[k], cluster[k + 1]
        c.plot([x1, x2], [y1, y2], color=MUTED, lw=1.0, zorder=1)
    for x, y in cluster:
        c.add_patch(Circle((x, y), 0.26, fc=AQUA, ec="white", zorder=2))
    c.annotate("", xy=(3.5, 1.5), xytext=(2.95, 1.5), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.0))
    c.text(2.0, 0.1, "n linked molecules: bigger, and\ncentre diffuses ≈ D/n (no hydrodynamics)",
           ha="center", fontsize=7.2, color=MUTED)
    fig.tight_layout()
    save(fig, "fig-protein-modes")


# ---------------------------------------------------------------- Section 2: polymer

@figure("val-rouse", ["benchmark-reference.json"])
def val_rouse():
    d = data("benchmark-reference.json")
    curves = {c["id"]: c for c in d["curves"]}
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    for cid, color, label in [("free", BLUE, "free particle"), ("rouse", ORANGE, "chain bead (internal)"),
                              ("rouse_com", AQUA, "chain centre of mass")]:
        pts = curves[cid]["points"]
        x = [p["lag"] for p in pts]
        model(ax, x, [p["observed"] for p in pts], [p["standard_error"] for p in pts], color=color, label=label)
        ax.plot(x, [p["discrete_exact"] for p in pts], "--", color=REF, lw=1.3)
    ax.plot([], [], "--", color=REF, label="exact (discrete time)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("lag time (reduced)")
    ax.set_ylabel("mean-square displacement")
    ax.set_title("Brownian motion of particles and a Rouse chain", loc="left")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "val-rouse")


@figure("val-ideal-chain", ["extra-checks.json"])
def val_ideal_chain():
    d = data("extra-checks.json")["ideal_chain"]
    s = d["s"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axes[0]
    model(ax, s, d["r2"], d["r2_sem"], label="Engine")
    reference(ax, s, d["r2_exact"], label="s ⟨b²⟩ (exact)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("separation along chain, s (beads)")
    ax.set_ylabel("⟨R²(s)⟩ (reduced length²)")
    ax.set_title("Distance grows linearly with s", loc="left")
    ax.legend(loc="upper left")
    ax = axes[1]
    keep = [i for i, v in enumerate(d["contact"]) if v > 0]
    model(ax, [s[i] for i in keep], [d["contact"][i] for i in keep], [d["contact_sem"][i] for i in keep],
          label="Engine")
    reference(ax, s, d["contact_gaussian"], label="Gaussian chain")
    x0 = 16
    y0 = d["contact_gaussian"][x0 - 1]
    ax.plot([4, 63], [y0 * (4 / x0) ** -1.5, y0 * (63 / x0) ** -1.5], ":", color=MUTED, lw=1.2,
            label="slope −3/2")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("separation along chain, s (beads)")
    ax.set_ylabel("contact probability (r < 1)")
    ax.set_title("Contact probability P(s)", loc="left")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "val-ideal-chain")


@figure("val-wlc", ["component-polymer_wlc.json"])
def val_wlc():
    report_panels("val-wlc", "polymer_wlc", ["tangent_decay", "internal_distance"], (7.2, 3.0))


# ---------------------------------------------------------------- Section 3: proteins

@figure("val-diffusion", ["component-protein_diffusion.json"])
def val_diffusion():
    d = data("component-protein_diffusion.json")
    ids = [f["id"] for f in d.get("figures") or []][:2]
    report_panels("val-diffusion", "protein_diffusion", ids, (3.8 * len(ids), 3.0))


def relaxation(name, block, key, title, ylabel, size=(4.4, 3.0)):
    d = data("extra-checks.json")[block]
    fig, ax = plt.subplots(figsize=size)
    reference(ax, d["grid"], d["theory"])
    sem = max(d[key + "_sem"])
    model(ax, d["times"], d[key], d[key + "_sem"],
          label=f"Engine, mean ± SEM (≤ {sem:.3f})")
    ax.set_xlabel("reduced time")
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left")
    ax.legend(loc="best")
    fig.tight_layout()
    save(fig, name)


@figure("val-binding", ["extra-checks.json"])
def val_binding():
    relaxation("val-binding", "binding", "bound", "Binding relaxes to K/(K + k_off)", "fraction of molecules bound")


# ---------------------------------------------------------------- Section 4: marks and nucleosomes

@figure("val-turnover", ["component-nucleosome_turnover.json"])
def val_turnover():
    report_panels("val-turnover", "nucleosome_turnover", ["relaxation"], (4.4, 3.0))


@figure("val-marks", ["extra-checks.json"])
def val_marks():
    relaxation("val-marks", "marks", "marked", "Mark decay follows exp(−d t)", "fraction of beads marked")


# ---------------------------------------------------------------- Section 5: cohesin

@figure("val-cohesin", ["component-cohesin_extrusion.json"])
def val_cohesin():
    checks_panel("val-cohesin", "cohesin_extrusion", "Cohesin: engine against closed form", {})


# ---------------------------------------------------------------- Section 6: tethers

@figure("val-tethers", ["extra-checks.json"])
def val_tethers():
    relaxation("val-tethers", "tethers", "attached", "Tether attachment, eligible beads",
               "fraction of eligible beads attached")


# ---------------------------------------------------------------- Section 7: transcription

@figure("val-telegraph", ["component-telegraph_transcription.json"])
def val_telegraph():
    checks_panel("val-telegraph", "telegraph_transcription", "Bursting: engine against the telegraph model",
                 {"count_on_fraction": "ON fraction (count mode)", "count_mean": "mean RNA (count mode)",
                  "count_fano": "Fano factor (count mode)", "explicit_on_fraction": "ON fraction (individual RNA)",
                  "explicit_mean": "mean RNA (individual RNA)", "explicit_fano": "Fano factor (individual RNA)"})


# ---------------------------------------------------------------- Sections 10-11: experiments, calibration

@figure("exp-donovan", ["recorded-results.json"])
def exp_donovan():
    d = data("recorded-results.json")["donovan"]["factors"]
    fig, ax = plt.subplots(figsize=(5.6, 3.1))
    for i, f in enumerate(d):
        lo, hi = f["measured"]
        ax.add_patch(plt.Rectangle((i - 0.32, lo), 0.64, (hi or 1e4) - lo, color=BAND, zorder=0, lw=0))
        ax.plot([i - 0.32, i + 0.32], [lo, lo], color="#9a9a9a", lw=1)
        if hi:
            ax.plot([i - 0.32, i + 0.32], [hi, hi], color="#9a9a9a", lw=1)
        ax.errorbar(i - 0.1, f["occlusion"][0], yerr=f["occlusion"][1], fmt="o", color=BLUE, ms=7, mec="white",
                    mew=1.5, label="Blocking only" if i == 0 else None, zorder=3)
        if f["release"]:
            ax.errorbar(i + 0.1, f["release"][0], yerr=f["release"][1], fmt="s", color=ORANGE, ms=7,
                        mec="white", mew=1.5, label="Blocking + slower release" if i == 0 else None, zorder=3)
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, color=BAND, label="Measured range"))
    ax.axhline(1, color=REF, ls="--", lw=1.2)
    ax.set_yscale("log")
    ax.set_ylim(0.1, 1000)
    ax.set_xlim(-0.6, len(d) - 0.4)
    ax.set_xticks(range(len(d)))
    ax.set_xticklabels([f["label"] for f in d])
    ax.set_ylabel("affinity ratio, nucleosome / DNA")
    ax.set_title("Nucleosome effect on affinity (Donovan et al.)", loc="left")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper left", fontsize=7.5)
    fig.tight_layout()
    save(fig, "exp-donovan")


def _ratio(a, b):
    v = a[0] / b[0]
    return v, v * math.sqrt((a[1] / a[0]) ** 2 + (b[1] / b[0]) ** 2)


@figure("exp-kilic", ["recorded-results.json"])
def exp_kilic():
    d = data("recorded-results.json")["kilic"]
    mn = d["residence_measured_s"]["mn"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    ax = axes[0]
    xs = [0, 25, 50, 75, 100]
    meas = [_ratio(d["residence_measured_s"][str(x)], mn) for x in xs]
    measured(ax, xs, [m[0] for m in meas], [m[1] for m in meas], label="Kilic et al. 2015")
    model(ax, xs, [d["residence_model_ratio"][str(x)] for x in xs], label="Model")
    ax.axhline(1, color=REF, ls="--", lw=1.2, label="single nucleosome")
    ax.set_xlabel("H3K9me3 on the array (%)")
    ax.set_ylabel("residence / mononucleosome residence")
    ax.set_title("Residence versus mark density", loc="left")
    ax.legend(loc="upper left", fontsize=7.5)
    ax = axes[1]
    concs = [50, 250, 1000]
    occ = [c / (c + d["kd_nM"]) for c in concs]
    meas = [_ratio(d["competition_measured_s"][str(c)], mn) for c in concs]
    measured(ax, occ, [m[0] for m in meas], [m[1] for m in meas], label="Kilic et al. 2015")
    model(ax, occ, [d["competition_model_ratio"][str(c)] for c in concs], label="Model")
    ax.axhline(1, color=REF, ls="--", lw=1.2, label="no-rebinding floor")
    for c, o in zip(concs, occ):
        ax.annotate(f"{c} nM", (o, 0.55), ha="center", fontsize=7, color=MUTED)
    ax.set_ylim(0.4, 2.6)
    ax.set_xlabel("competitor occupancy of sites")
    ax.set_title("Residence with competing HP1α (100% array)", loc="left")
    ax.legend(loc="upper right", fontsize=7.5)
    fig.tight_layout()
    save(fig, "exp-kilic")


@figure("cal-noise", ["recorded-results.json"])
def cal_noise():
    rows = data("recorded-results.json")["calibration_noise"]["rows"]
    s = [r["s"] for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6))
    model(axes[0], s, [r["time_s"] for r in rows], label="fitted clock")
    axes[0].plot(s, [r["time_s"] for r in rows], "-", color=BLUE, lw=1.2, alpha=0.6)
    axes[0].set_ylabel("seconds per reduced time unit")
    axes[0].set_title("Fitted clock", loc="left")
    model(axes[1], s, [r["log_rmse"] for r in rows], color=ORANGE, label="fit error")
    axes[1].plot(s, [r["log_rmse"] for r in rows], "-", color=ORANGE, lw=1.2, alpha=0.6)
    axes[1].set_ylabel("log RMSE of MSD fit")
    axes[1].set_title("Fit quality (best at s = 1)", loc="left")
    for ax in axes:
        ax.set_xlabel("noise offset scale s")
        ax.set_xticks(s)
    fig.tight_layout()
    save(fig, "cal-noise")


@figure("cal-200bp", ["clock-200bp.json"])
def cal_200bp():
    d = data("clock-200bp.json")
    lags = d["lags_s"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.4))
    ax = axes[0]
    measured(ax, lags, d["target_um2"], label="HeLa nucleosomes (Shinkai 2016)")
    model(ax, lags, d["stiff"]["model_um2"], label=f"stiff chain, {d['stiff']['time_s_per_unit'] * 1e6:.1f} µs/unit")
    model(ax, lags, d["flexible"]["model_um2"], color=ORANGE, marker="s",
          label=f"flexible chain (best fit, error {d['flexible']['log_rmse']:.2f})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("lag (s)")
    ax.set_ylabel("MSD (µm²)")
    ax.set_title("Time fit at 12.9 nm per unit", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=7)
    ax = axes[1]
    c = d["consistency"]
    model(ax, c["lags_s"], c["single_nucleosome_um2"], label="200 bp model: one nucleosome")
    model(ax, c["lags_s"], c["block_10kb_com_um2"], color=AQUA, marker="s", label="200 bp model: 10 kb block centre")
    model(ax, c["lags_s"], c["tenkb_model_bead_um2"], color=ORANGE, marker="^", label="10 kb model: one bead (Fbn2 clock)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("lag (s)")
    ax.set_ylabel("MSD (µm²)")
    ax.set_title("The two clocks disagree (~10×)", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=7)
    for ax in axes:
        ax.set_xticks([0.05, 0.1, 0.2, 0.5])
        ax.set_xticklabels(["0.05", "0.1", "0.2", "0.5"])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.tight_layout()
    save(fig, "cal-200bp")


@figure("cal-sox2", ["component-sox2_locus.json"])
def cal_sox2():
    """Sox2 locus: the study's own figure descriptions, four panels."""
    d = data("component-sox2_locus.json")
    specs = {f["id"]: f for f in d.get("figures") or []}
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 6.0))
    draw_report_figure(axes[0, 0], dict(specs["contact_decay"], title="(a) Contact decay"))
    axes[0, 0].legend(loc="upper right", fontsize=7)
    draw_report_figure(axes[0, 1], dict(specs["insulation"], title="(b) Insulation around Sox2"))
    axes[0, 1].axvspan(105, 112, color=BAND, zorder=0)
    axes[0, 1].legend(loc="lower left", fontsize=7)
    draw_report_figure(axes[1, 0], dict(specs["promoter_view"], title="(c) Contacts of the Sox2 promoter"))
    axes[1, 0].axvspan(105, 112, color=BAND, zorder=0)
    axes[1, 0].legend(loc="upper left", fontsize=7)
    ax = axes[1, 1]
    spec = specs["distances"]
    names = ["Sox2–SCR\n(Alexander)", "control pair\n(Alexander)", "SCR–control\n(Alexander)", "Sox2–SCR\n(Platania)"]
    positions = list(range(len(spec["categories"])))
    models = [s for s in spec["series"] if s["role"] == "model"]
    for index, s in enumerate(models):
        offset = (index - (len(models) - 1) / 2) * 0.22
        ax.bar([x + offset for x in positions], s["y"], width=0.2, color=HUES[index % 3], label=s["label"], zorder=2)
        if s.get("low"):
            ax.errorbar([x + offset for x in positions], s["y"],
                        yerr=[[v - lo for v, lo in zip(s["y"], s["low"])], [hi - v for v, hi in zip(s["y"], s["high"])]],
                        fmt="none", ecolor="#333333", elinewidth=0.8, capsize=2, zorder=3)
    for s in spec["series"]:
        if s["role"] == "experiment":
            err = [[(v - lo) if lo is not None else 0 for v, lo in zip(s["y"], s["low"])],
                   [(hi - v) if hi is not None else 0 for v, hi in zip(s["y"], s["high"])]]
            measured(ax, positions, s["y"], err, label=s["label"])
    ax.set_xticks(positions)
    ax.set_xticklabels(names, fontsize=7)
    ax.set_ylabel("mean square 3D distance (1,000 nm²)")
    wall = (d.get("summary") or {}).get("confinement")
    if wall:
        floor = d["summary"]["cases"][models[0]["group"]]["floor_mean_square_nm2"]
        # The most any pair can average in the model's sphere; the first three categories are above the 14 kb pair.
        limit, last = wall["sphere_mean_square_nm2"] / 1000, len(positions) - 1
        ax.plot([-0.45, last - 0.55], [limit - floor / 1000] * 2, color="#666666", lw=0.8, ls=":", zorder=1)
        ax.plot([last - 0.45, last + 0.45], [limit] * 2, color="#666666", lw=0.8, ls=":", zorder=1)
        ax.text(last + 0.45, limit, "sphere limit", fontsize=6.5, ha="right", va="bottom", color="#444444")
    ax.set_title("(d) Labelled pairs", loc="left")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    if d.get("grade") != "research_grade":
        # The report's own label (chromatin_studio.sampling): a run that is not research grade is marked on the figure.
        fig.subplots_adjust(top=0.89)
        fig.text(0.5, 0.995, "PRELIMINARY TRIAL RUN: too short and too small to count as a result", ha="center",
                 va="top", fontsize=9, color="#b00020", fontweight="bold")
    save(fig, "cal-sox2")


@figure("cal-zuin-response", ["zuin-response.json"])
def cal_zuin_response():
    d = data("zuin-response.json")
    grid = d["contact_probability_grid"]
    fits = {f["model"]: f for f in d["fits"]}
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), sharey=True)
    for ax, scale in zip(axes, ("linear", "log")):
        ax.plot(d["contact_probability"], d["mean_mrna"], "o", color="#b5b5b5", ms=3.5, mew=0, alpha=0.85,
                label=f"{len(d['mean_mrna'])} cell lines (Zuin 2022)", zorder=1)
        ax.plot(grid, fits["steps"]["curve"], "-", color=BLUE, lw=2,
                label=f"regulatory steps (n = {fits['steps']['steps']})")
        ax.plot(grid, fits["linear"]["curve"], "-", color=ORANGE, lw=2, label="engine's rule, fast contacts")
        ax.plot(grid, fits["slow_contact"]["curve"], "--", color=ORANGE, lw=1.6, label="engine's rule, slow contacts")
        ax.set_xlabel("promoter–enhancer contact probability")
        if scale == "log":
            ax.set_xscale("symlog", linthresh=0.02)
            ax.set_xlim(-0.005, 1.1)
            ax.set_xticks([0, 0.05, 0.1, 0.2, 0.5, 1])
            ax.set_xticklabels(["0", "0.05", "0.1", "0.2", "0.5", "1"])
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            ax.set_title("(b) Same, low contact stretched", loc="left")
        else:
            ax.set_title("(a) Expression against contact", loc="left")
    axes[0].set_ylabel("mean mRNA per cell")
    axes[0].legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    save(fig, "cal-zuin-response")


# ---------------------------------------------------------------- driver

# ---------------------------------------------------------------- Section 10: influence and trust tests

def _nan(values):
    return [float("nan") if v is None else v for v in values]


def _numeric(spec):
    """A report figure with missing values as NaN, so matplotlib leaves gaps."""
    out = dict(spec)
    out["series"] = []
    for s in spec["series"]:
        s = dict(s)
        for key in ("x", "y", "low", "high"):
            if s.get(key) is not None and not any(isinstance(v, str) for v in s[key]):
                s[key] = _nan(s[key])
        out["series"].append(s)
    return out


MORE_HUES = ["#8e5bd0", "#3d4b5c"]


def study_panels(name, study, figure_ids, size, titles=None, thin=None):
    """Report figures side by side, legends under each panel. ``thin`` maps a figure id to a
    stride that keeps every n-th point of its series (for dense time courses). An entry of
    ``figure_ids`` may be a tuple of ids: their series are drawn in one panel, each label once."""
    d = data(f"component-{study}.json")
    specs = {f["id"]: f for f in d.get("figures") or []}
    fig, axes = plt.subplots(1, len(figure_ids), figsize=size)
    axes = [axes] if len(figure_ids) == 1 else list(axes)
    for k, (ax, fid) in enumerate(zip(axes, figure_ids)):
        if isinstance(fid, tuple):
            spec = _numeric(specs[fid[0]])
            seen = {s.get("label") for s in spec["series"]}
            for other in fid[1:]:
                for s in _numeric(specs[other])["series"] if other in specs else []:
                    if s.get("label") not in seen:
                        seen.add(s.get("label"))
                        spec["series"].append(s)
            fid = fid[0]
        else:
            spec = _numeric(specs[fid])
        stride = (thin or {}).get(fid)
        if stride:
            for s in spec["series"]:
                for key in ("x", "y", "low", "high"):
                    if s.get(key) is not None:
                        s[key] = s[key][::stride]
        categories = spec.get("categories")
        if categories:
            # Category axis: positions with a small offset per series, so points do not hide each other.
            count = len(spec["series"])
            for k_series, s in enumerate(spec["series"]):
                offset = (k_series - (count - 1) / 2) * 0.14
                s["x"] = [categories.index(str(v)) + offset for v in s["x"]]
        # The shared routine has three hues and draws every reference as a dashed line. Model series
        # past the third group and single reference points are drawn here instead.
        groups, extra, points, kept = [], [], [], []
        for s in spec["series"]:
            if s["role"] == "reference" and s["style"] == "points":
                points.append(s)
                continue
            if s["role"] == "model":
                key = s.get("group") or s["label"]
                if key not in groups:
                    groups.append(key)
                if groups.index(key) >= len(HUES):
                    extra.append((groups.index(key) - len(HUES), s))
                    continue
            kept.append(s)
        spec["series"] = kept
        draw_report_figure(ax, spec, legend=False)
        for k_extra, s in extra:
            color = MORE_HUES[k_extra % len(MORE_HUES)]
            err = None
            if s.get("low") and s.get("high"):
                err = [[max(v - lo, 0) for v, lo in zip(s["y"], s["low"])], [max(hi - v, 0) for v, hi in zip(s["y"], s["high"])]]
            if s["style"] in ("line", "step"):
                ax.plot(s["x"], s["y"], "-", color=color, lw=2, label=s["label"])
            else:
                model(ax, s["x"], s["y"], err, color=color, label=s["label"])
                if s["style"] == "connected":
                    ax.plot(s["x"], s["y"], "-", color=color, lw=1.2, alpha=0.6)
        for s in points:
            ax.plot(s["x"], s["y"], "D", color=REF, ms=6, label=s["label"], zorder=2)
        if categories:
            ax.set_xticks(range(len(categories)), categories)
            ax.set_xlim(-0.5, len(categories) - 0.5)
            ax.axhline(0, color=GRID, lw=1, zorder=0)
        if titles:
            ax.set_title(titles[k], loc="left")
        for axis, scale in ((ax.xaxis, spec.get("x_scale")), (ax.yaxis, spec.get("y_scale"))):
            if scale == "log":
                axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=7, ncol=1)
    fig.tight_layout()
    save(fig, name)


@figure("val-relaxation", ["relaxation-1kb.json"])
def val_relaxation():
    """How slowly the bare 1 kb chain forgets a conformation: correlation of the vector between two loci."""
    d = data("relaxation-1kb.json")
    rows = d["separations"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 3.5))
    for row, color in zip([r for r in rows if r["separation_kb"] in (5, 20, 125)], HUES):
        left.plot(row["acf_lags"], row["acf"], "-", color=color, label=f"{row['separation_kb']} kb apart")
        left.plot([row["rouse"]], [np_interp(row["rouse"], row["acf_lags"], row["acf"])], "D", mfc="white", mec=color, ms=6, mew=1.3, zorder=4)
    left.plot([], [], "D", mfc="white", mec=MUTED, ms=6, mew=1.3, ls="none", label="textbook (Rouse) time")
    left.axhline(math.exp(-1), color=REF, ls="--", lw=1.3)
    left.text(2.4, math.exp(-1) + 0.02, "1/e", color=MUTED, fontsize=8)
    left.set_xscale("log")
    left.set_xlim(2, 40000)
    left.set_ylim(0, 1.02)
    left.set_xlabel("lag (time units)")
    left.set_ylabel("correlation of the separation vector")
    left.set_title("A pair of loci keeps its orientation for long", loc="left")
    left.legend(loc="lower left")
    ok = [r for r in rows if r["resolved"]]
    open_ = [r for r in rows if not r["resolved"]]
    seps = [r["separation_kb"] for r in rows]
    fit = d["fit"]
    right.axhspan(240, 7500, color=BAND, zorder=0)
    right.text(4.6, 5000, "sampled time, runs of 2026-12-25", color=MUTED, fontsize=7.5, va="center")
    right.plot(seps, [fit["A"] * s ** fit["B"] for s in seps], "-", color=BLUE, lw=1.4, zorder=2,
               label=f"fit to 5-20 kb: {fit['A']:.1f} x s^{fit['B']:.2f}")
    model(right, [r["separation_kb"] for r in ok], [r["tau"] for r in ok], label="measured (run at least 10 times longer)")
    right.plot([r["separation_kb"] for r in open_], [r["tau"] or d["tau_125_kb_burn_in_10000"] for r in open_], "o", mfc="white", mec=BLUE,
               ms=7, mew=1.4, zorder=3, label="estimate, run too short to resolve it")
    reference(right, seps, [r["rouse"] for r in rows], label="textbook (Rouse) estimate")
    right.set_xscale("log")
    right.set_yscale("log")
    right.set_xticks([5, 10, 20, 50, 125])
    right.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    right.set_xlabel("separation of the two loci (kb)")
    right.set_ylabel("relaxation time (time units)")
    right.set_title("Relaxation time against separation", loc="left")
    right.legend(loc="lower right", fontsize=7.5)
    fig.tight_layout()
    save(fig, "val-relaxation")


def np_interp(x, xs, ys):
    """Linear interpolation on a short list (keeps this file free of numpy)."""
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if x0 <= x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return ys[-1]


@figure("trust-environment", ["component-environment_size.json"])
def trust_environment():
    study_panels("trust-environment", "environment_size", [("r2_over_s", "r2_over_s_more"), "contact_probability", "onset"], (11.0, 4.4),
                 ["Distance between loci", "Contact probability", "Where the wall starts to matter"])


@figure("trust-crossing", ["component-strand_crossing.json"])
def trust_crossing():
    study_panels("trust-crossing", "strand_crossing", ["rate", "intermixing", "msd"], (11.0, 4.2),
                 ["Crossing rate against barrier", "Mixing of territories", "Bead displacement"],
                 thin={"intermixing": 4, "msd": 2})


@figure("influence-ctcf", ["component-region_influence_ctcf.json"])
def influence_ctcf():
    """Influence matrix of the CTCF scan (rows: deleted site, columns: 20 kb bins) and its distance profile.
    Drawn from the scan's research-scale run, which was run on its own."""
    from matplotlib.colors import LinearSegmentedColormap

    d = data("component-region_influence_ctcf.json")
    block = d["summary"]["ctcf_scan"]
    kb = block["bins_kb"]
    perturbations = block["perturbations"]
    specs = {f["id"]: f for f in d["figures"]}
    cmap = LinearSegmentedColormap.from_list("influence", [BLUE, "#ffffff", ORANGE])
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 4.0), gridspec_kw={"width_ratios": [1.25, 1.25, 1.0]})
    for ax, key, title in ((axes[0], "cohesin_legs", "Cohesin legs per 20 kb bin"),
                           (axes[1], "loop_coverage", "Loop coverage")):
        rows = block["matrix"][key]["rows"]
        matrix = [_nan(rows[p["id"]]["delta"]) for p in perturbations]
        limit = max(abs(v) for row in matrix for v in row if not math.isnan(v)) or 1.0
        limit = limit if key == "cohesin_legs" else 0.6 * limit
        image = ax.imshow(matrix, aspect="auto", cmap=cmap, vmin=-limit, vmax=limit, interpolation="nearest",
                          extent=[kb[0] - 10, kb[-1] + 10, len(perturbations) - 0.5, -0.5])
        for row, p in enumerate(perturbations):
            ax.plot([p["source"][0]], [row - 0.18], marker="|", color=INK, markersize=5, markeredgewidth=1.2)
            hits = rows[p["id"]]["significant"]
            ax.plot([kb[b] for b in hits], [row + 0.3] * len(hits), ".", color=INK, markersize=2.5)
        ax.set_yticks(range(len(perturbations)))
        ax.set_yticklabels([str(p["source"][0]) for p in perturbations], fontsize=7)
        ax.set_xlabel("genomic position (kb)")
        ax.set_ylabel("deleted CTCF site (kb)" if key == "cohesin_legs" else "")
        ax.set_title(title, loc="left")
        ax.grid(False)
        bar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.02)
        bar.ax.tick_params(labelsize=7)
        bar.set_label("perturbed - baseline", fontsize=7)
    draw_report_figure(axes[2], _numeric(specs["ctcf_distance"]), legend=False)
    axes[2].set_title("Change against distance", loc="left")
    axes[2].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axes[2].legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=7, ncol=1)
    fig.tight_layout()
    save(fig, "influence-ctcf")


@figure("influence-domains", ["component-region_influence.json"])
def influence_domains():
    study_panels("influence-domains", "region_influence", ["domain_profiles", "domain_pairs", "domain_time"], (11.0, 4.0),
                 ["Contacts along the chain", "Contacts between domain pairs", "Untouched pair over time"])


STYLE_SOURCE = "".join(inspect.getsource(f) for f in (draw_report_figure, report_panels, checks_panel, box, arrow,
                                                       model, reference, measured, relaxation, save))


def fingerprint(name):
    fn, inputs = REGISTRY[name]
    h = hashlib.sha256(inspect.getsource(fn).encode() + STYLE_SOURCE.encode())
    for item in inputs:
        path = DATA / item
        h.update(path.read_bytes() if path.exists() else b"missing")
    return h.hexdigest()


def main(argv):
    force = "--force" in argv
    names = [a for a in argv if not a.startswith("--")] or list(REGISTRY)
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    drawn, skipped, failed = [], [], []
    for name in names:
        _, inputs = REGISTRY[name]
        if any(not (DATA / i).exists() for i in inputs):
            failed.append(f"{name} (missing data: {', '.join(i for i in inputs if not (DATA / i).exists())})")
            continue
        fp = fingerprint(name)
        if not force and cache.get(name) == fp and (HERE / f"{name}.svg").exists():
            skipped.append(name)
            continue
        REGISTRY[name][0]()
        cache[name] = fp
        drawn.append(name)
    CACHE.write_text(json.dumps(cache, indent=1, sort_keys=True))
    print(f"drawn: {', '.join(drawn) or 'none'}")
    print(f"up to date: {len(skipped)}")
    if failed:
        print("not drawn: " + "; ".join(failed))


if __name__ == "__main__":
    main(sys.argv[1:])
