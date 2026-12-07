"""Reservoir pool versus explicit diffusion, one run per call.

A 300 kb piece of the 1 kb model (coarse_1kb mechanics, 5 sites per bead, an
H3K9me3 block at beads 100-199) with one reader species. The free molecules
either diffuse explicitly with diffusion D, or sit in a well-mixed reservoir
(``pool: "reservoir"``). Recorded every 0.5 units: chromatin bonds, molecules
bound (any chromatin bond), molecules bound inside the block; and per molecule
the "engagement" episodes: from leaving the free state to returning to it (with
explicit diffusion a released molecule may rebind nearby before it escapes, so
an engagement can contain several bonds).

    python compare.py --species hp1 --mode explicit --D 0.5 --seed 1 --units 300 --out <dir>
"""
import argparse
import copy
import json
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT)
from chromatin_studio.engine import Simulation  # noqa: E402
from chromatin_studio.schema import coarse_1kb_config, validate_config  # noqa: E402

BEADS, BLOCK = 300, (100, 199)


def model(species, mode, D, seed, dt, count, on_rate, capture_factor=1.0, release=None):
    c = coarse_1kb_config()
    c["seed"] = int(seed)
    c["chromatin"]["beads"] = BEADS
    c["genes"], c["regulatory_regions"] = [], []
    c["transcription"]["enabled"] = False
    c["cohesin"].update(enabled=False, count=0)
    c["chromatin"]["barriers"] = []
    c["chromatin"]["initial_marks"] = [{"start": BLOCK[0], "end": BLOCK[1], "mark": "H3K9me3"}]
    c["chromatin"]["nucleosomes"].update(enabled=False, initial_regions=[])
    c["chromatin"]["state_interactions"] = [r for r in c["chromatin"]["state_interactions"] if r["a"] == "H3K9me3"]
    c["simulation"].update(dt=dt, confinement_radius=round((3 * BEADS / (4 * math.pi * 0.3)) ** (1 / 3), 3))
    keep = [copy.deepcopy(p) for p in c["proteins"] if p["id"] == species]
    keep[0].update(diffusion=D, writer_mark="", catalytic_rate=0.0, count=count, on_rate=on_rate)
    if mode in ("reservoir", "hybrid"):
        keep[0]["pool"] = mode
        if mode == "hybrid" and release is not None:
            keep[0]["pool_release_distance"] = release
        if capture_factor != 1.0:
            keep[0]["reservoir_capture_factor"] = capture_factor
    c["proteins"] = keep
    c["interactions"] = [i for i in c["interactions"] if i["a"] == species and i["b"] == species]
    c["marks"] = [m for m in c["marks"] if m["id"] == "H3K9me3"]
    for m in c["marks"]:
        m.update(decay_rate=0.0, spread_rate=0.0)
    report = validate_config(c)
    if not report["valid"]:
        raise SystemExit(report["errors"])
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", default="hp1")
    ap.add_argument("--mode", choices=["explicit", "reservoir", "hybrid"], required=True)
    ap.add_argument("--D", type=float, default=0.5)
    ap.add_argument("--dt", type=float, default=0.004)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--units", type=float, default=300)
    ap.add_argument("--count", type=int, default=40)
    ap.add_argument("--on-rate", type=float, default=0.05)
    ap.add_argument("--capture-factor", type=float, default=1.0, help="reservoir_capture_factor (reservoir mode)")
    ap.add_argument("--release", type=float, default=None, help="pool_release_distance (hybrid mode)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sim = Simulation(model(a.species, a.mode, a.D, a.seed, a.dt, a.count, a.on_rate, a.capture_factor, a.release))
    every = max(1, int(round(0.5 / a.dt)))
    frames = int(round(a.units / (every * a.dt)))
    lo, hi = BLOCK[0], BLOCK[1]
    molecules = {p["index"]: p["molecule"] for p in sim.protein_particles}
    engaged_since, episodes, series = {}, [], []
    t0 = time.time()
    for _ in range(frames):
        sim.step(every)
        bonded = {}
        for b in sim.bindings:
            for i in (b["a"], b["b"]):
                if i in molecules:
                    bonded.setdefault(molecules[i], []).append(b)
        chrom = [b for b in sim.bindings if b["kind"] == "chromatin"]
        on_chrom = {molecules[b["b"]] for b in chrom}
        in_block = {molecules[b["b"]] for b in chrom if lo <= b["a"] <= hi}
        series.append((sim.time, len(chrom), len(on_chrom), len(in_block)))
        for m in set(bonded) - set(engaged_since):
            engaged_since[m] = sim.time
        for m in set(engaged_since) - set(bonded):
            episodes.append(sim.time - engaged_since.pop(m))
    out = dict(vars(a), seconds=time.time() - t0, series=series, episodes=episodes,
               open_episodes=len(engaged_since), molecules=len(set(molecules.values())))
    os.makedirs(a.out, exist_ok=True)
    tag = f"-g{a.capture_factor}" if a.capture_factor != 1.0 else ""
    tag += f"-r{a.release}" if a.mode == "hybrid" and a.release is not None else ""
    name = f"{a.species}-{a.mode}{tag}-D{a.D}-dt{a.dt}-s{a.seed}.json"
    with open(os.path.join(a.out, name), "w") as fh:
        json.dump(out, fh)
    print(name, f"{out['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
