"""Do the 200 bp reference chain and the 1 kb chain describe the same polymer?

The contact calibration compares mark effects between two models, each against its
own unmarked chain. Raw contact probabilities only agree if the two unmarked
chains have the same size in nanometres. This script runs unmarked chains of each
model in the same sphere (same nucleosome concentration, so the same volume in
nm^3) and reports, for every model:

* bead-bead mean-square distance against separation, in nm^2 (a 200 bp chain is
  read at 1 kb: centres of mass of five consecutive nucleosomes);
* contact probability against separation at each cutoff;
* the contact budget: how many beads sit within the cutoff of a bead, and how
  many of them are its own neighbours along the chain (separation <= 5 kb);
* the density of beads far apart along the chain against distance (packing);
* the distribution of the bead-bead distance at each separation up to 60 kb;
* for 200 bp chains, the mean number of touching nucleosome pairs between two
  1 kb segments against separation (what a ligation experiment counts), and
  nucleosome-scale geometry: distances to the next and the second-next
  nucleosome, and the nearest-neighbour distance.

* where the chain sits relative to the nominal sphere (a soft wall lets it spill);
* contacts and distances up to 100 kb sorted by where the pair sits in the sphere, in eight
  shells of equal volume from the centre to the wall (``wall``). A chain is folded back at
  the wall, so pairs near it touch more often than pairs in the interior; the all-pairs
  curve of a small sphere therefore sits above the value far from any wall. The inner
  shells, where they agree with each other, are that value. The record only reads the
  positions at each sample, so a run with it follows the same trajectory as one without.

Models (chain_params.py): ``coarse`` (1 kb, its own soft wall), ``coarse_walled`` (1 kb
behind the reference's wall), ``fine`` (200 bp zigzag reference, FINE), ``fine_legacy``
(the stiff reference used until 2026-12-25, FINE_LEGACY).
``--fine key=value ...`` adds a variant of the 200 bp chain, e.g.
``--fine bond_length=1.0 zigzag=3``; it is named after its settings.

    python polymer_match.py --out DIR [--models coarse coarse_walled fine fine_legacy] [--replicas 8]

Each model's run saves its state every ``--checkpoint-min`` minutes and continues from it when
the same command is started again. ``--start-fraction``, ``--ddt`` / ``--coarse-dt`` and
``--beads`` give the runs for the research-grade checks (another start, half the time step,
a doubled chain); polymer_grade.py compares them and grades the result.

Runs on the CPU (chain_cpu.py, needs numba). Writes DIR/polymer-match.json; with
``--paper`` also copies it to docs/paper/data/contacts-polymer-match.json.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import COARSE, COARSE_WALLED, FINE, FINE_LEGACY, source_state  # noqa: E402
import chain_cpu  # noqa: E402

CUTOFFS_NM = (32.0, 42.6, 64.0)
NUCLEOSOME_CUTOFFS_NM = (13.0, 16.5)       # nucleosome centres this close count as touching (11 nm cores)
MODELS = {"coarse": COARSE, "coarse_walled": COARSE_WALLED, "fine": FINE, "fine_legacy": FINE_LEGACY}
NEAR = 5                                   # separations up to this many kb count as chain neighbours
BINS = [(2, 2), (3, 3), (4, 5), (6, 10), (11, 20), (21, 50), (51, 100), (101, 200), (201, 400)]   # kb, inclusive
R2_SEPARATIONS = (1, 2, 3, 5, 10, 20, 50)
WALL_SHELLS = 8                            # equal-volume shells of the sphere, centre to wall (contacts by position)
WALL_MAX_KB = 100                          # separations up to this many kb are sorted by position
SERIES_BLOCKS = 40                         # stretches of the production kept per replica and observable (split R-hat)
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))


def mean_se(per_replica):
    a = np.asarray(per_replica, dtype=float)
    return a.mean(0), a.std(0, ddof=1) / np.sqrt(len(a)) if len(a) > 1 else np.zeros(a.shape[1:])


def by_separation(matrix):
    """Mean of each diagonal of an (M, M) matrix, separations 1..M-1."""
    M = matrix.shape[0]
    return np.array([np.diagonal(matrix, s).mean() for s in range(1, M)])


def nearest_neighbours(x, nm):
    """Nearest-neighbour distance (nm) of every monomer and its separation along the chain."""
    dist, sep = [], []
    for xb in x:
        d = np.linalg.norm(xb[:, None] - xb[None], axis=2)
        np.fill_diagonal(d, np.inf)
        j = d.argmin(1)
        dist.append(d.min(1) * nm)
        sep.append(np.abs(j - np.arange(len(j))))
    return np.concatenate(dist), np.concatenate(sep)


def replica_starts(fractions, replicas):
    """One starting fraction per replica: the values given, in equal blocks (0.85 1.3 with 8 replicas: four of each)."""
    fractions = [float(f) for f in np.atleast_1d(fractions)]
    if replicas % len(fractions):
        raise ValueError(f"{replicas} replicas cannot be split evenly over {len(fractions)} kinds of start")
    return np.repeat(fractions, replicas // len(fractions))


def headline_names(M):
    """Names of the values headline() returns, the same names polymer_grade.py gives its observables."""
    bins = [b for b in BINS if b[0] < M]
    return ([f"P {lo}-{hi} kb" if hi > lo else f"P {lo} kb" for lo, hi in bins]
            + [f"R2 {s} kb" for s in R2_SEPARATIONS if s < M])


def headline(x, group, nm, cutoff_nm):
    """Per replica, from one set of positions: contact probability at the first cutoff in the separation
    bins, then <R^2(s)> in nm^2 at the listed separations. (B, K), in the order of headline_names()."""
    B = x.shape[0]
    beads = x.reshape(B, -1, group, 3).mean(2)
    M = beads.shape[1]
    r2 = [((beads[:, s:] - beads[:, :-s]) ** 2).sum(-1) for s in range(1, M)]          # r2[s - 1]: (B, M - s)
    cut2 = (cutoff_nm / nm) ** 2
    p_s = np.array([(v < cut2).mean(1) for v in r2])                                    # (M - 1, B)
    out = [p_s[lo - 1:min(hi, M - 1)].mean(0) for lo, hi in BINS if lo < M]
    out += [r2[s - 1].mean(1) * nm ** 2 for s in R2_SEPARATIONS if s < M]
    return np.array(out).T


def wall_sums(x, group, nm, cutoff_nm, radius, shells=WALL_SHELLS, max_kb=WALL_MAX_KB):
    """Contacts and distances sorted by where the pair sits in the sphere. Per replica, separation
    (1 to ``max_kb`` kb) and shell: sum of squared distances (nm^2), number of contacts within
    ``cutoff_nm`` and number of pairs, (B, max_kb, shells, 3). A pair belongs to the shell of the bead
    midway between its two beads; shells have equal volume, from the centre of the sphere (shell 0) to
    its wall, and the last one also takes beads outside the nominal radius (the wall is soft). This is
    the sorting of ``tools/calibration/jusuf2026-clock/wall_profile.py``: the inner shells, where they
    agree with each other, are the value far from any wall. ``radius`` is in the chain's units."""
    B = x.shape[0]
    beads = x.reshape(B, -1, group, 3).mean(2)
    M = beads.shape[1]
    edges = np.array([((k + 1) / shells) ** (1.0 / 3.0) for k in range(shells)])
    which = np.minimum(np.searchsorted(edges, np.linalg.norm(beads, axis=-1) / radius, side="left"), shells - 1)
    which = which + shells * np.arange(B)[:, None]                               # one set of shells per replica
    out = np.zeros((B, max_kb, shells, 3))
    cut2 = (cutoff_nm / nm) ** 2
    for s in range(1, min(max_kb, M - 1) + 1):
        sq = ((beads[:, s:] - beads[:, :-s]) ** 2).sum(-1).ravel()
        shell = which[:, s // 2:s // 2 + M - s].ravel()
        out[:, s - 1, :, 0] = np.bincount(shell, weights=sq, minlength=B * shells).reshape(B, shells) * nm ** 2
        out[:, s - 1, :, 1] = np.bincount(shell, weights=(sq < cut2).astype(float), minlength=B * shells).reshape(B, shells)
        out[:, s - 1, :, 2] = np.bincount(shell, minlength=B * shells).reshape(B, shells)
    return out


def wall_table(wall, inner_shells=1, max_kb=50):
    """From a model's ``wall`` record: per separation bin, the contact probability of all pairs, of the
    pairs in the ``inner_shells`` innermost shells and of the next shell, and all over inner, each as
    (mean, standard error over replicas). Rows: dicts with ``bin_kb``."""
    sums = np.asarray(wall["sums"], dtype=float).sum(0)                           # (B, separation, shell, 3)
    rows = []
    for lo, hi in wall["bins_kb"]:
        if hi > min(max_kb, sums.shape[1]):
            continue
        part = sums[:, lo - 1:hi].sum(1)                                          # (B, shell, 3)
        prob = lambda sl: part[:, sl, 1].sum(1) / part[:, sl, 2].sum(1)
        size = lambda sl: part[:, sl, 0].sum(1) / part[:, sl, 2].sum(1)
        everything, inner, nxt = slice(None), slice(0, inner_shells), slice(inner_shells, inner_shells + 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            row = dict(bin_kb=[lo, hi], P_all=mean_se(prob(everything)), P_inner=mean_se(prob(inner)),
                       P_next=mean_se(prob(nxt)), P_all_over_inner=mean_se(prob(everything) / prob(inner)),
                       r2_all_over_inner=mean_se(size(everything) / size(inner)))
        rows.append({k: v if k == "bin_kb" else [float(v[0]), float(v[1])] for k, v in row.items()})
    return rows


def run_model(name, p, a, log):
    n = a.beads * p["group"]
    radius = chain_cpu.confinement_radius(p, n, a.mM)
    dt = a.ddt / p["diffusion"] if p["group"] > 1 else a.coarse_dt
    steps = (a.warmup, a.production) if p["group"] > 1 else (a.coarse_warmup, a.coarse_production)
    starts = replica_starts(a.start_fraction, a.replicas)
    chain = chain_cpu.Chain(np.zeros((a.replicas, n), dtype=int), np.zeros((1, 1)), p, radius, dt=dt, seed=a.seed,
                            start_fraction=starts if len(set(starts)) > 1 else float(starts[0]))
    series_fn = lambda x: headline(x, p["group"], p["nm_per_unit"], CUTOFFS_NM[0])
    first = series_fn(chain.x)                    # the starting walks themselves: do two kinds of start begin apart?
    sums_fn = lambda x: wall_sums(x, p["group"], p["nm_per_unit"], CUTOFFS_NM[0], radius)
    res = chain_cpu.run(chain, series_fn=series_fn, sums_fn=sums_fn, warmup_steps=steps[0], production_steps=steps[1], sample_every=a.sample_every,
                        cutoffs_nm=CUTOFFS_NM, log=log, label=name, far_sep=a.far_sep,
                        monomer_cutoffs_nm=NUCLEOSOME_CUTOFFS_NM if p["group"] > 1 and not a.no_nucleosome_contacts else (),
                        checkpoint=os.path.join(a.out, f"checkpoint-{name.replace(':', '_').replace('=', '_')}.npz"),
                        checkpoint_s=60 * a.checkpoint_min)
    nm, B, M = p["nm_per_unit"], a.replicas, a.beads
    P = res["counts"].sum(0) / res["samples"].sum()                       # (cutoff, B, M, M)
    Ph = res["counts"] / res["samples"][:, None, None, None, None]       # per production half
    r2, r2_se = mean_se([by_separation(res["mean_sq_distance"][b]) * nm ** 2 for b in range(B)])
    out = dict(name=name, params=p, radius_nm=radius * nm, replicas=B, beads=M, dt=dt,
               start_fraction=float(starts[0]) if len(set(starts)) == 1 else sorted(set(starts.tolist())),
               warmup_steps=steps[0], production_steps=steps[1], sample_every=a.sample_every, seconds=res["seconds"],
               separation_kb=list(range(1, M)), r2_nm2=r2.tolist(), r2_nm2_se=r2_se.tolist(), contacts={})
    for k, cut in enumerate(CUTOFFS_NM):
        p_s, p_se = mean_se([by_separation(P[k, b]) for b in range(B)])
        halves = [float(np.mean([by_separation(Ph[h, k, b]).sum() for b in range(B)])) for h in (0, 1)]
        total, total_se = mean_se([P[k, b].sum(1).mean() - 1.0 for b in range(B)])
        near, near_se = mean_se([2 * by_separation(P[k, b])[:NEAR].sum() for b in range(B)])
        out["contacts"][str(cut)] = dict(P=p_s.tolist(), P_se=p_se.tolist(), per_bead=float(total),
                                         per_bead_se=float(total_se), per_bead_near=float(near),
                                         per_bead_near_se=float(near_se), half_sums=halves)
    # per replica, for errors over replicas and for comparing two runs (other start, half time step, doubled chain)
    bins = [b for b in BINS if b[0] < M]
    r2_rep = np.array([by_separation(res["mean_sq_distance"][b]) * nm ** 2 for b in range(B)])
    out["replica"] = dict(bins_kb=bins, r2_separations_kb=[s for s in R2_SEPARATIONS if s < M],
                          r2_nm2=r2_rep[:, [s - 1 for s in R2_SEPARATIONS if s < M]].tolist(),
                          P={str(cut): [[[float(by_separation(Ph[h, k, b])[lo - 1:min(hi, M - 1)].mean()) for lo, hi in bins]
                                         for b in range(B)] for h in (0, 1)] for k, cut in enumerate(CUTOFFS_NM)},
                          contacts_per_bead=res["contact_series"].T.round(3).tolist(),
                          start_fraction=starts.tolist(), headline=headline_names(M), first_sample=first.tolist(),
                          block_means=block_means(res["observable_series"]).tolist())
    # contacts and distances by position in the sphere: is the all-pairs curve the value far from the wall?
    out["wall"] = dict(cutoff_nm=CUTOFFS_NM[0], shells=WALL_SHELLS, max_kb=min(WALL_MAX_KB, M - 1), bins_kb=bins,
                       shell_outer_edge_over_radius=[((k + 1) / WALL_SHELLS) ** (1.0 / 3.0) for k in range(WALL_SHELLS)],
                       sums=np.round(res["observable_sums"][:, :, :min(WALL_MAX_KB, M - 1)]).tolist(),
                       sums_axes="production half, replica, separation in kb (1 first), shell (centre first), "
                                 "[sum of squared distances nm^2, contacts, pairs]")
    out["wall"]["table"] = wall_table(out["wall"])
    hist = res["far_pair_hist"].sum(0)                                    # (B, bins)
    edges = np.arange(hist.shape[1] + 1) * res["far_bin_nm"]
    shell = 4 / 3 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    n_samples = res["samples"].sum()
    # beads at least far_sep along the chain from a bead, per nm^3, against distance from it
    dens, dens_se = mean_se([2 * hist[b] / (n_samples * M * shell) for b in range(B)])
    out["far"] = dict(min_separation_kb=res["far_sep"], r_nm=(0.5 * (edges[1:] + edges[:-1])).tolist(),
                      density_per_nm3=dens.tolist(), density_se=dens_se.tolist())
    # distribution of the bead-bead distance at each separation (any cutoff can be applied afterwards)
    hs = res["separation_hist"].sum(0)[1:]                                # (separation 1.., bins)
    pairs = n_samples * B * (M - np.arange(1, hs.shape[0] + 1))
    out["distance_hist"] = dict(bin_nm=res["far_bin_nm"], separation_kb=list(range(1, hs.shape[0] + 1)),
                                fraction=(hs / pairs[:, None]).round(6).tolist())
    # where the beads sit relative to the nominal sphere, from 40 further snapshots
    radii = []
    for _ in range(40):
        chain.step(2000)
        radii.append(np.linalg.norm(chain.x.reshape(B, M, p["group"], 3).mean(2), axis=-1).ravel() / radius)
    radii = np.concatenate(radii)
    rms = float(np.sqrt((radii ** 2).mean()))
    out["radial"] = dict(rms_over_radius=rms, uniform_sphere=float(np.sqrt(0.6)), outside_fraction=float((radii > 1).mean()),
                         percentile95_over_radius=float(np.percentile(radii, 95)),
                         volume_over_nominal=float((rms / np.sqrt(0.6)) ** 3))
    if p["group"] > 1:
        out["nucleosome_contacts"] = {}
        for k, cut in enumerate(res["monomer_cutoffs_nm"].tolist()):      # none with --no-nucleosome-contacts
            c_s, c_se = mean_se([by_separation(res["monomer_contacts"][k, b]) for b in range(B)])
            out["nucleosome_contacts"][str(cut)] = dict(pairs=c_s.tolist(), pairs_se=c_se.tolist())
        mono = res["monomer_sq_distance"].mean(0) * nm ** 2
        dist, sep = nearest_neighbours(chain.x, nm)
        out["nucleosomes"] = dict(r2_nm2_by_separation=mono.tolist(),
                                  nearest_neighbour_median_nm=float(np.median(dist)),
                                  nearest_neighbour_mean_nm=float(dist.mean()),
                                  nearest_is_next=float((sep == 1).mean()),
                                  nearest_is_second_next=float((sep == 2).mean()))
    return out


def block_means(series, blocks=SERIES_BLOCKS):
    """(samples, B, K) -> (B, blocks, K): means over equal stretches of the production, for split R-hat per observable."""
    T = (series.shape[0] // blocks) * blocks
    if T == 0:
        return np.swapaxes(series, 0, 1)
    return np.swapaxes(series[:T].reshape(blocks, T // blocks, *series.shape[1:]).mean(1), 0, 1)


def paper_copy(result, path):
    """The part of the summary the paper figure draws, rounded (the distance histograms stay with the run)."""
    def trim(v):
        if isinstance(v, dict):
            return {k: trim(x) for k, x in v.items() if k not in ("distance_hist", "contacts_per_bead", "sums", "sums_axes")}
        if isinstance(v, (list, tuple)):
            return [trim(x) for x in v]
        if isinstance(v, float):
            return float(f"{v:.4g}")
        return v
    with open(path, "w") as fh:
        json.dump(trim(json.loads(json.dumps(result, default=float))), fh, separators=(",", ":"))


def summary_line(o):
    r2 = np.array(o["r2_nm2"])
    c = o["contacts"][str(CUTOFFS_NM[0])]
    P = np.array(c["P"])
    pick = [s for s in (1, 2, 3, 5, 10, 20, 50, 100, 200) if s <= len(r2)]
    line = (f"{o['name']}: R(s) nm " + " ".join(f"{np.sqrt(r2[s - 1]):.0f}" for s in pick[:6])
            + " | R2/s nm2/kb at 5, 10: " + " ".join(f"{r2[s - 1] / s:.0f}" for s in (5, 10))
            + f" | P({CUTOFFS_NM[0]:.0f} nm) " + " ".join(f"{P[s - 1]:.3g}" for s in pick)
            + f" | per bead {c['per_bead']:.2f}, near {c['per_bead_near']:.2f}")
    if "radial" in o:
        line += f" | outside the sphere {100 * o['radial']['outside_fraction']:.0f}%, volume x{o['radial']['volume_over_nominal']:.2f}"
    if "wall" in o:
        rows = {tuple(r["bin_kb"]): r for r in o["wall"]["table"]}
        line += " | all pairs over inner shell, contacts at " + ", ".join(
            f"{lo}-{hi} kb {rows[(lo, hi)]['P_all_over_inner'][0]:.2f}" for lo, hi in ((4, 5), (6, 10), (11, 20)) if (lo, hi) in rows)
    if "nucleosomes" in o:
        m = o["nucleosomes"]
        line += (" | i+1, i+2 nm " + " ".join(f"{np.sqrt(m['r2_nm2_by_separation'][k]):.1f}" for k in (1, 2))
                 + f" | nearest neighbour median {m['nearest_neighbour_median_nm']:.1f} nm")
    return line


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--models", nargs="+", default=["coarse", "coarse_walled", "fine", "fine_legacy"])
    ap.add_argument("--fine", nargs="+", action="append", default=[], metavar="key=value",
                    help="a variant of the 200 bp chain (repeatable)")
    ap.add_argument("--beads", type=int, default=400, help="chain length in kb")
    ap.add_argument("--mM", type=float, default=0.34, help="nucleosome concentration")
    ap.add_argument("--replicas", type=int, default=8)
    ap.add_argument("--ddt", type=float, default=1e-3, help="D*dt per step of the 200 bp chains")
    ap.add_argument("--warmup", type=int, default=300_000)
    ap.add_argument("--production", type=int, default=1_200_000)
    ap.add_argument("--coarse-dt", type=float, default=0.008)
    ap.add_argument("--coarse-warmup", type=int, default=100_000)
    ap.add_argument("--coarse-production", type=int, default=800_000)
    ap.add_argument("--sample-every", type=int, default=500)
    ap.add_argument("--far-sep", type=int, default=100, help="pairs at least this many kb apart count as far")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--start-fraction", type=float, nargs="+", default=[0.85],
                    help="the starting walk fills this fraction of the radius (1.3: a swollen start that the wall pushes in). "
                         "Two values split the replicas into two families of starts in one run (0.85 1.3: half of each)")
    ap.add_argument("--checkpoint-min", type=float, default=10.0, help="minutes between saved states (a rerun continues)")
    ap.add_argument("--no-nucleosome-contacts", action="store_true",
                    help="skip the nucleosome-level contact count of 200 bp chains (every pair of nucleosomes per sample)")
    ap.add_argument("--update", action="store_true", help="keep the models already in DIR/polymer-match.json")
    ap.add_argument("--paper", action="store_true", help="copy the summary into docs/paper/data")
    ap.add_argument("--paper-only", action="store_true", help="only copy an existing DIR/polymer-match.json into docs/paper/data")
    a = ap.parse_args()
    if a.paper_only:
        paper_copy(json.load(open(os.path.join(a.out, "polymer-match.json"))),
                   os.path.join(REPO, "docs", "paper", "data", "contacts-polymer-match.json"))
        return
    os.makedirs(a.out, exist_ok=True)
    models = {name: MODELS[name] for name in a.models}
    for spec in a.fine:
        models["fine:" + ",".join(spec)] = dict(FINE, **{k: float(v) for k, v in (item.split("=") for item in spec)})
    log_path = os.path.join(a.out, "run.log")

    def log(msg):
        line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
        print(line, flush=True)
        with open(log_path, "a") as fh:
            fh.write(line + "\n")

    path = os.path.join(a.out, "polymer-match.json")
    result = dict(settings={k: v for k, v in vars(a).items() if k not in ("out", "paper", "update")},
                  cutoffs_nm=CUTOFFS_NM, near_kb=NEAR, backend="chain_cpu (numba)", source=source_state(), models={})
    if a.update and os.path.exists(path):
        result["models"] = json.load(open(path))["models"]
    for name, p in models.items():
        o = run_model(name, p, a, log)
        result["models"][name] = o
        log(summary_line(o))
        with open(path, "w") as fh:
            json.dump(result, fh, default=float)
    if a.paper:
        paper_copy(result, os.path.join(REPO, "docs", "paper", "data", "contacts-polymer-match.json"))
        log("copied to docs/paper/data/contacts-polymer-match.json")


if __name__ == "__main__":
    main()
