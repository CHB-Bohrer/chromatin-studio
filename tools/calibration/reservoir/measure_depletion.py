"""Measure how crowded chromatin depletes free molecules at capture range.

The reservoir pool captures with hazard  n_free x site hazard x V_capture / V,
which assumes free molecules are spread uniformly over the confinement sphere.
Explicit molecules cannot overlap chromatin beads or each other, so near a
chromatin bead (where capture happens) their density is lower than n/V. This
script runs the explicit model with binding switched off and measures

    g = <free molecules within the capture radius of a bead> / (n x V_capture / V),

averaged over beads and frames. g is the reservoir's capture correction
(``reservoir_capture_factor``): g < 1 means the well-mixed pool over-captures.

    python measure_depletion.py --species activator --seed 1 --units 200 --out <dir>
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import model  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT)
from chromatin_studio.engine import Simulation  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", default="activator")
    ap.add_argument("--D", type=float, default=0.5)
    ap.add_argument("--dt", type=float, default=0.004)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--units", type=float, default=200)
    ap.add_argument("--burn", type=float, default=20)
    ap.add_argument("--count", type=int, default=40)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    c = model(a.species, "explicit", a.D, a.seed, a.dt, a.count, on_rate=0.0)
    c["interactions"] = []                                 # no protein-protein binding either
    for p in c["proteins"]:
        p["on_rate"] = 0.0
    sim = Simulation(c)
    radius = float(c["proteins"][0]["radius"])
    capture = radius + sim.bond_length
    v_cap, v = 4 / 3 * math.pi * capture ** 3, 4 / 3 * math.pi * sim.radius ** 3
    idx = np.array([p["index"] for p in sim.protein_particles])
    every = max(1, int(round(0.5 / a.dt)))
    sim.step(int(round(a.burn / a.dt)))
    ratios, shells = [], []
    edges = np.linspace(0, 3.0, 13)
    t0 = time.time()
    for _ in range(int(round(a.units / (every * a.dt)))):
        sim.step(every)
        beads = sim.positions[:sim.n_chromatin]
        prot = sim.positions[idx]
        tree = cKDTree(prot)
        n_near = np.array([len(x) for x in tree.query_ball_point(beads, capture)])
        ratios.append(n_near.mean() / (len(idx) * v_cap / v))
        d = cKDTree(beads).query(prot)[0]                  # distance of each molecule to its nearest bead
        shells.append(np.histogram(d, edges)[0])
    g = float(np.mean(ratios))
    half = len(ratios) // 2
    out = dict(vars(a), g=g, g_halves=[float(np.mean(ratios[:half])), float(np.mean(ratios[half:]))],
               capture_radius=capture, confinement_radius=sim.radius, beads=sim.n_chromatin,
               nearest_bead_hist=np.sum(shells, axis=0).tolist(), hist_edges=edges.tolist(), seconds=time.time() - t0)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"depletion-{a.species}-s{a.seed}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"{a.species} seed {a.seed}: g = {g:.3f} (halves {out['g_halves'][0]:.3f}, {out['g_halves'][1]:.3f})", flush=True)


if __name__ == "__main__":
    main()
