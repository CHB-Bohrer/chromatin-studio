"""Before a companion case runs: can its comparison of two kinds of start fail?

A companion case of the research-grade standard (the run at half the time step, the doubled chain)
must show that it is equilibrated in itself, among other things by replicas from two kinds of
start that begin apart and end together (docs/RESEARCH_GRADE.md, "Companion cases"). Such a test
only counts when it could have failed: the standard error of the final difference between the two
families must be at most half of the difference they started with (criterion 7).

This script predicts that before anything is run. The starting difference comes from freshly
grown starting walks (no dynamics; ``--walks`` per family). The final standard error comes from the
scatter between the replicas of a finished main run of the same model and length:
sd x sqrt(1/n + 1/n) for n replicas per family. For a doubled chain the main run's relative scatter
is used as it is, which is a guess for that case.

    python start_power.py MAIN_DIR [--model fine] [--beads 400] [--per-start 8] [--start-fraction 0.85 1.3] [--relevant 0.05]

The test must also be able to show a difference of the size that matters: the predicted standard
error at most half of ``--relevant`` (5% of the value, polymer_grade.RELEVANT_CHANGE).

Prints, per compared observable, the starting difference, the predicted standard error, their
ratio and the replicas per family that would bring the ratio to 0.5. Observables whose two
families begin together (short separations: both walks are the same free walk there) cannot be
tested by the start comparison at any number of replicas; they are tested by the comparison of
halves and by R-hat. Needs numba (it builds the chains).
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
os.environ.setdefault("CHAIN_BACKEND", "cpu")
from chromatin_studio import sampling  # noqa: E402
import chain_cpu  # noqa: E402
import polymer_match  # noqa: E402


def start_ensemble(params, *, beads, mM, fractions, walks=64, seed=5):
    """How far apart the two kinds of start begin, from ``walks`` freshly grown starting walks per family.

    The walks come from the generator a run uses (``chain_cpu.Chain`` with the run's chain parameters,
    length, density and start fractions; no dynamics). Returns per headline observable the families'
    difference with its standard error over walks, and the settings, so that a report can record them.
    A run's own 4 + 4 starting walks are single configurations and too noisy to show this."""
    cutoff = polymer_match.CUTOFFS_NM[0]
    n = beads * params["group"]
    radius = chain_cpu.confinement_radius(params, n, mM)
    fractions = [float(f) for f in fractions]
    chain = chain_cpu.Chain(np.zeros((2 * walks, n), dtype=int), np.zeros((1, 1)), params, radius, dt=1e-3, seed=seed,
                            start_fraction=np.repeat(fractions, walks))
    first = polymer_match.headline(chain.x, params["group"], params["nm_per_unit"], cutoff)
    rows = {}
    for k, name in enumerate(polymer_match.headline_names(beads)):
        a, b = first[:walks, k], first[walks:, k]
        rows[name] = sampling.compare(a.mean(), a.std(ddof=1) / math.sqrt(walks), b.mean(), b.std(ddof=1) / math.sqrt(walks))
    return dict(observables=rows,
                settings=dict(generator="chain_cpu.Chain starting walk (no dynamics)", walks_per_start=walks, seed=seed,
                              start_fractions=fractions, beads=beads, monomers=n, mM=mM, radius=float(radius),
                              cutoff_nm=cutoff, params={k: params[k] for k in sorted(params)}))


def predict(main_model, params, *, beads, mM, per_start, fractions, walks=64, seed=5, relevant=0.05):
    """Rows per headline observable: start difference (relative), predicted s.e. (relative), ratio, replicas needed.

    The test can fail when the predicted standard error is at most half of the starting difference
    and at most half of ``relevant``, the change that matters (polymer_grade.RELEVANT_CHANGE)."""
    rep = main_model["replica"]
    cutoff = polymer_match.CUTOFFS_NM[0]
    P = np.array(rep["P"][str(cutoff)]).mean(0)                                  # (replicas, bins)
    values = {}
    for k, (lo, hi) in enumerate(rep["bins_kb"]):
        values[f"P {lo}-{hi} kb" if hi > lo else f"P {lo} kb"] = P[:, k]
    for k, s in enumerate(rep["r2_separations_kb"]):
        values[f"R2 {s} kb"] = np.array(rep["r2_nm2"])[:, k]
    ensemble = start_ensemble(params, beads=beads, mM=mM, fractions=fractions, walks=walks, seed=seed)["observables"]
    rows = {}
    for name in polymer_match.headline_names(beads):
        if name not in values:
            continue
        mean = values[name].mean()
        start = ensemble[name]["difference"] / mean
        start_se = ensemble[name]["combined_sem"] / mean
        sem = values[name].std(ddof=1) / mean * math.sqrt(2.0 / per_start)
        apart = abs(start) >= sampling.MAX_Z * start_se and abs(start) > 0
        target = sampling.MAX_PRECISION_RATIO * min(abs(start), relevant) if apart else None
        need = math.ceil(2.0 * (values[name].std(ddof=1) / mean / target) ** 2) if apart else None
        rows[name] = dict(start_relative=start, start_relative_se=start_se, begins_apart=bool(apart), predicted_relative_sem=sem,
                          ratio=(sem / abs(start)) if apart else None, replicas_per_start_needed=need,
                          can_fail=bool(apart and sem <= target))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("main")
    ap.add_argument("--model", default="fine")
    ap.add_argument("--beads", type=int, default=None, help="chain length in kb of the companion (default: the main run's)")
    ap.add_argument("--per-start", type=int, default=8)
    ap.add_argument("--relevant", type=float, default=0.05, help="the change that matters, as a share of the value")
    ap.add_argument("--start-fraction", type=float, nargs=2, default=[0.85, 1.3])
    ap.add_argument("--walks", type=int, default=64, help="starting walks grown per family for the starting difference")
    a = ap.parse_args()
    D = json.load(open(os.path.join(a.main, "polymer-match.json")))
    model = D["models"][a.model]
    rows = predict(model, model["params"], beads=a.beads or model["beads"], mM=D["settings"]["mM"], per_start=a.per_start,
                   fractions=a.start_fraction, walks=a.walks, relevant=a.relevant)
    print(f"{a.model}, {a.beads or model['beads']} kb, {a.per_start} replicas from each of the starts {a.start_fraction}; "
          f"scatter from the {model['replicas']} replicas of {a.main}")
    for name, r in rows.items():
        if r["begins_apart"]:
            verdict = "can fail" if r["can_fail"] else f"too noisy: needs {r['replicas_per_start_needed']} per start"
            print(f"   {name:13s} starts {100 * r['start_relative']:+8.2f}% apart, predicted s.e. {100 * r['predicted_relative_sem']:.2f}%, "
                  f"ratio {r['ratio']:.2f}: {verdict}")
        else:
            print(f"   {name:13s} starts {100 * r['start_relative']:+8.2f}% ± {100 * r['start_relative_se']:.2f}%: the two kinds of start "
                  "begin together; not testable by the start comparison")
    usable = [n for n, r in rows.items() if r["can_fail"]]
    print(f"{len(usable)} of {len(rows)} observables give a start test that can fail: {', '.join(usable) or 'none'}")
    return rows


if __name__ == "__main__":
    main()
