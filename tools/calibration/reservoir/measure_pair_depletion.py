"""Measure how often two free explicit molecules sit within interaction range.

Hybrid pools pair two free pool molecules with hazard
pairs x on_rate x V_interaction / V, which assumes free molecules are uniform
and independent over the confinement sphere. Explicit molecules repel each other
and chromatin at short range, so pairs within the interaction radius are rarer
than that. This script runs the explicit model (factorial.py, ``--set all``)
with all binding switched off and measures, for every species pair,

    g_pp = <pairs within the interaction radius> / (N_pairs x V_interaction / V),

the analogue of measure_depletion.py's g for protein-protein encounters.

    python measure_pair_depletion.py --seed 1 --units 200 --out <dir>
"""
import argparse
import itertools
import json
import math
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from factorial import model  # noqa: E402
from chromatin_studio.engine import Simulation  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--scale", type=float, default=2.0)
    ap.add_argument("--units", type=float, default=200)
    ap.add_argument("--burn", type=float, default=20)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    c = model("all", a.scale, "block", "explicit", a.seed)
    radii = {tuple(sorted((i["a"], i["b"]))): float(i["radius"]) for i in c["interactions"]}
    radii.setdefault(("activator", "hp1"), 1.1)          # pairs without an interaction: same radius, for comparison
    radii.setdefault(("hp1", "p300"), 1.1)
    c["interactions"] = []
    for p in c["proteins"]:
        p["on_rate"] = 0.0
    sim = Simulation(c)
    dt = c["simulation"]["dt"]
    v = 4 / 3 * math.pi * sim.radius ** 3
    idx = {}
    for p in sim.protein_particles:
        idx.setdefault(p["species"], []).append(p["index"])
    every = max(1, int(round(0.5 / dt)))
    sim.step(int(round(a.burn / dt)))
    ratios = {pair: [] for pair in radii}
    t0 = time.time()
    for _ in range(int(round(a.units / (every * dt)))):
        sim.step(every)
        trees = {s: cKDTree(sim.positions[ix]) for s, ix in idx.items()}
        for (s1, s2), r in radii.items():
            if s1 not in idx or s2 not in idx:
                continue
            n1, n2 = len(idx[s1]), len(idx[s2])
            if s1 == s2:
                found = len(trees[s1].query_pairs(r))
                pairs = n1 * (n1 - 1) / 2
            else:
                found = trees[s1].count_neighbors(trees[s2], r)
                pairs = n1 * n2
            ratios[(s1, s2)].append(found / (pairs * 4 / 3 * math.pi * r ** 3 / v))
    out = dict(vars(a), seconds=time.time() - t0, confinement_radius=sim.radius,
               g_pp={"-".join(k): float(np.mean(x)) for k, x in ratios.items() if x},
               g_pp_halves={"-".join(k): [float(np.mean(x[:len(x) // 2])), float(np.mean(x[len(x) // 2:]))]
                            for k, x in ratios.items() if x})
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"pair-depletion-s{a.seed}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out["g_pp"]), f"{out['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
