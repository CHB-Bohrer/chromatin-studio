"""Condensate formation and dissolution: hybrid pool versus explicit diffusion.

Same 300 kb test piece as compare.py (H3K9me3 block at beads 100-199, HP1-like
reader with its HP1-HP1 interaction). Two phases:

1. formation (``--form`` units): from an all-free start, readers bind the block
   and bridge each other into a cluster;
2. dissolution (``--dissolve`` units): H3K9me3 is erased everywhere at once,
   so the chromatin anchor disappears and the cluster must fall apart.

Recorded every 0.5 units: largest protein cluster (molecules joined by
protein-protein bonds), protein-protein bonds, molecules bound to chromatin,
molecules bound in the block, explicit (unpooled) molecules, and the radius of
gyration of the block beads (how much the condensate compacts its chromatin).

``--case seeded`` doubles the count (80 readers), so a larger chromatin-anchored
condensate forms; ``--case solution`` also doubles it but switches chromatin
binding off, so any cluster must nucleate in solution (no chromatin seed).

    python condensate.py --mode hybrid --seed 1 --out <dir>
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import BLOCK, model  # noqa: E402
from chromatin_studio.engine import Simulation  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["explicit", "reservoir", "hybrid"], required=True)
    ap.add_argument("--case", choices=["chromatin", "seeded", "solution"], default="chromatin")
    ap.add_argument("--D", type=float, default=0.5)
    ap.add_argument("--dt", type=float, default=0.004)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--count", type=int, default=40)
    ap.add_argument("--on-rate", type=float, default=0.05)
    ap.add_argument("--capture-factor", type=float, default=0.393)
    ap.add_argument("--release", type=float, default=1.0)
    ap.add_argument("--form", type=float, default=150)
    ap.add_argument("--dissolve", type=float, default=150)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    count = a.count * (2 if a.case in ("seeded", "solution") else 1)
    c = model("hp1", a.mode, a.D, a.seed, a.dt, count, a.on_rate,
              capture_factor=a.capture_factor if a.mode != "explicit" else 1.0,
              release=a.release if a.mode == "hybrid" else None)
    if a.case == "solution":
        c["proteins"][0]["on_rate"] = 0.0
    sim = Simulation(c)
    lo, hi = BLOCK
    block = np.arange(lo, hi + 1)
    molecules = {p["index"]: p["molecule"] for p in sim.protein_particles}
    every = max(1, int(round(0.5 / a.dt)))
    series, t0 = [], time.time()

    def record(phase):
        chrom = [b for b in sim.bindings if b["kind"] == "chromatin"]
        x = sim.positions[block]
        rg = float(np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean()))
        series.append(dict(t=sim.time, phase=phase, cluster=sim._largest_cluster(),
                           pp_bonds=sum(b["kind"] == "protein" for b in sim.bindings),
                           bound=len({molecules[b["b"]] for b in chrom}),
                           in_block=len({molecules[b["b"]] for b in chrom if lo <= b["a"] <= hi}),
                           explicit=int(sum(not sim.pooled[p["index"]] for p in sim.protein_particles)),
                           rg_block=rg))

    for _ in range(int(round(a.form / (every * a.dt)))):
        sim.step(every)
        record("form")
    for key in sim.marks:                    # erase the anchor mark everywhere
        sim.marks[key][:] = False
    for _ in range(int(round(a.dissolve / (every * a.dt)))):
        sim.step(every)
        record("dissolve")
    out = dict(vars(a), seconds=time.time() - t0, series=series)
    os.makedirs(a.out, exist_ok=True)
    name = f"{a.case}-{a.mode}-D{a.D}-dt{a.dt}-s{a.seed}.json"
    with open(os.path.join(a.out, name), "w") as fh:
        json.dump(out, fh)
    print(name, f"{out['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
