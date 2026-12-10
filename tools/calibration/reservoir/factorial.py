"""Factor combinations: hybrid pool versus explicit diffusion, one run per call.

The pool calibrations (depletion factor g = 0.393, hybrid release distance 0.6)
were measured with one reader species on one H3K9me3 block. This script
combines factors to test whether they still hold:

* species set: ``hp1`` (homotypic HP1-HP1 bridging), ``tf`` (activator plus
  p300, heterotypic recruitment), ``all`` (all three, competing for the same
  chromatin);
* amount: ``--scale`` multiplies every species' default count (hp1 40,
  activator 24, p300 8);
* mark layout: ``block`` (H3K9me3 on beads 100-199) or ``scatter`` (five
  20-bead H3K9me3 domains spread over the 300 beads);
* mode: ``explicit`` (fast explicit diffusion, D 5, dt 0.001) or ``hybrid``.

Marks are frozen (no writing, spreading or decay). Recorded every 0.5 units, per
species: molecules bound to chromatin, bound on marked beads, and protein bonds
by species pair; plus the largest protein cluster; and per molecule the
engagement episodes as in compare.py.

Further factors (round 3, 2026-12-10): ``--on-rate`` (chromatin capture hazard,
default 0.05), ``--stick`` (protein-protein bonds last ``stick`` times longer) and
``--dynamic`` (marks are live: HP1 writes H3K9me3, p300 writes H3K27ac, and the
marks spread and decay at their coarse_1kb rates; the number of marked sites is
recorded).

    python factorial.py --set all --scale 1 --layout scatter --mode hybrid --seed 1 --out <dir>
"""
import argparse
import copy
import json
import math
import os
import sys
import time
from collections import Counter

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT)
from chromatin_studio.engine import Simulation  # noqa: E402
from chromatin_studio.schema import coarse_1kb_config, validate_config  # noqa: E402

BEADS = 300
SETS = {"hp1": ["hp1"], "tf": ["activator", "p300"], "all": ["hp1", "activator", "p300"]}
LAYOUTS = {"block": [(100, 199)], "scatter": [(20, 39), (80, 99), (140, 159), (200, 219), (260, 279)]}


def model(species_set, scale, layout, mode, seed, on_rate=0.05, capture_factor=0.393, release=0.6,
          stick=1.0, dynamic=False):
    explicit = mode == "explicit"
    c = coarse_1kb_config()
    c["seed"] = int(seed)
    c["chromatin"]["beads"] = BEADS
    c["genes"], c["regulatory_regions"] = [], []
    c["transcription"]["enabled"] = False
    c["cohesin"].update(enabled=False, count=0)
    c["chromatin"]["barriers"] = []
    c["chromatin"]["initial_marks"] = [{"start": s, "end": e, "mark": "H3K9me3"} for s, e in LAYOUTS[layout]]
    c["chromatin"]["nucleosomes"].update(enabled=False, initial_regions=[])
    c["chromatin"]["state_interactions"] = [r for r in c["chromatin"]["state_interactions"] if r["a"] == "H3K9me3"
                                            and r["b"] == "H3K9me3"]
    c["simulation"].update(dt=0.001 if explicit else 0.004,
                           confinement_radius=round((3 * BEADS / (4 * math.pi * 0.3)) ** (1 / 3), 3))
    names = SETS[species_set]
    keep = []
    for p in c["proteins"]:
        if p["id"] not in names:
            continue
        p = copy.deepcopy(p)
        p.update(diffusion=5.0 if explicit else 0.5, count=max(1, int(round(p["count"] * scale))), on_rate=on_rate)
        if not dynamic:
            p.update(writer_mark="", catalytic_rate=0.0)
        if not explicit:
            p.update(pool="hybrid", pool_release_distance=release, reservoir_capture_factor=capture_factor)
        keep.append(p)
    c["proteins"] = keep
    c["interactions"] = [i for i in c["interactions"] if i["a"] in names and i["b"] in names]
    for i in c["interactions"]:
        i["off_rate"] = float(i["off_rate"]) / stick
    c["marks"] = [m for m in c["marks"] if m["id"] in ("H3K9me3", "H3K27ac")]
    if not dynamic:
        for m in c["marks"]:
            m.update(decay_rate=0.0, spread_rate=0.0)
    report = validate_config(c)
    if not report["valid"]:
        raise SystemExit(report["errors"])
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", choices=sorted(SETS), required=True)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--layout", choices=sorted(LAYOUTS), default="block")
    ap.add_argument("--mode", choices=["explicit", "hybrid"], required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--units", type=float, default=200)
    ap.add_argument("--on-rate", type=float, default=0.05)
    ap.add_argument("--stick", type=float, default=1.0)
    ap.add_argument("--dynamic", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    c = model(a.set, a.scale, a.layout, a.mode, a.seed, on_rate=a.on_rate, stick=a.stick, dynamic=a.dynamic)
    sim = Simulation(c)
    dt = c["simulation"]["dt"]
    every = max(1, int(round(0.5 / dt)))
    marked = np.zeros(BEADS, bool)
    for s, e in LAYOUTS[a.layout]:
        marked[s:e + 1] = True
    molecules = {p["index"]: p["molecule"] for p in sim.protein_particles}
    species = {p["index"]: p["species"] for p in sim.protein_particles}
    mol_species = {p["molecule"]: p["species"] for p in sim.protein_particles}
    engaged_since, episodes, series = {}, {s: [] for s in SETS[a.set]}, []
    t0 = time.time()
    for _ in range(int(round(a.units / (every * dt)))):
        sim.step(every)
        bonded = set()
        chrom = [b for b in sim.bindings if b["kind"] == "chromatin"]
        pp = [b for b in sim.bindings if b["kind"] == "protein"]
        for b in sim.bindings:
            for i in (b["a"], b["b"]):
                if i in molecules:
                    bonded.add(molecules[i])
        on_chrom = {molecules[b["b"]] for b in chrom}
        on_marked = {molecules[b["b"]] for b in chrom if marked[b["a"]]}
        row = dict(t=sim.time, cluster=sim._largest_cluster())
        if a.dynamic:
            for key, arr in sim.marks.items():
                row[f"sites_{key}"] = float(np.asarray(arr).sum())
        for s in SETS[a.set]:
            row[f"bound_{s}"] = sum(mol_species[m] == s for m in on_chrom)
            row[f"marked_{s}"] = sum(mol_species[m] == s for m in on_marked)
        for pair, n in Counter("-".join(sorted((species[b["a"]], species[b["b"]]))) for b in pp).items():
            row[f"pp_{pair}"] = n
        series.append(row)
        for m in bonded - set(engaged_since):
            engaged_since[m] = sim.time
        for m in set(engaged_since) - bonded:
            episodes[mol_species[m]].append(sim.time - engaged_since.pop(m))
    out = dict(vars(a), seconds=time.time() - t0, series=series, episodes=episodes,
               counts={p["id"]: p["count"] for p in c["proteins"]})
    os.makedirs(a.out, exist_ok=True)
    extra = (f"-on{a.on_rate}" if a.on_rate != 0.05 else "") + (f"-stick{a.stick}" if a.stick != 1.0 else "") \
        + ("-dyn" if a.dynamic else "")
    name = f"{a.set}-x{a.scale}-{a.layout}{extra}-{a.mode}-s{a.seed}.json"
    with open(os.path.join(a.out, name), "w") as fh:
        json.dump(out, fh)
    print(name, f"{out['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
