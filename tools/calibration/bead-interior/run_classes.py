"""Reference runs per count class of one species' site kinds (three beads of K = 5 sites).

The centre bead takes every count class of the species' kinds (species.py), each in several
random arrangements; flanking beads are random. One reader per replica. Output as
run_reference.py (npz with states, bonds), plus the species and its kinds.
Usage: run_classes.py --species hp1 --on-rate 0.8 --out RUNS [--chunk j/n]
"""
import argparse, itertools, json, os, sys, time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(__file__))
from gpu_reference import HP1_STUDY, Reference  # noqa: E402
from species import SPECIES  # noqa: E402

K = 5
ap = argparse.ArgumentParser()
ap.add_argument("--species", required=True); ap.add_argument("--on-rate", type=float, default=0.8)
ap.add_argument("--arrangements", type=int, default=8); ap.add_argument("--replicas", type=int, default=8)
ap.add_argument("--time", type=float, default=4000.0); ap.add_argument("--chunk", default="0/1")
ap.add_argument("--seed", type=int, default=2028); ap.add_argument("--device", default="cpu")
ap.add_argument("--threads", type=int, default=2); ap.add_argument("--out", required=True, type=Path)
a = ap.parse_args()
torch.set_num_threads(a.threads)
a.out.mkdir(parents=True, exist_ok=True)
sp = SPECIES[a.species]
nk = len(sp["kinds"])
classes = [c for c in itertools.product(range(K + 1), repeat=nk) if sum(c) == K]
j, n = map(int, a.chunk.split("/"))
rng = np.random.default_rng(a.seed + 101 * j)
rows, labels = [], []
for c in classes[j::n]:
    base = np.repeat(np.arange(nk), c)
    for _ in range(a.arrangements):
        pat = rng.permutation(base)
        for _ in range(a.replicas):
            rows.append(pat); labels.append(c)
centre = np.array(rows)
flank = rng.integers(0, nk, size=(len(centre), 2 * K))
states = np.concatenate([flank[:, :K], centre, flank[:, K:]], axis=1)
params = dict(HP1_STUDY, kind_affinity=sp["affinity"], kind_release=sp["release"])
t0 = time.time()
sim = Reference(states, a.on_rate, params=params, seed=a.seed + 7 * j, device=a.device)
sim.run(a.time)
bonds, overflow = sim.bonds()
lens = np.array([len(b) for b in bonds])
name = f"{a.species}-h{a.on_rate:g}-{j}of{n}"
np.savez_compressed(a.out / f"{name}.npz", states=states, classes=np.array(labels), lengths=lens,
                    bonds=np.concatenate(bonds) if lens.sum() else np.zeros((0, 3)), overflow=overflow, t_end=a.time)
json.dump({"species": a.species, "kinds": sp["kinds"], "params": params, "on_rate": a.on_rate, "chunk": a.chunk,
           "arrangements": a.arrangements, "replicas": a.replicas, "time": a.time, "seed": a.seed,
           "overflow": int(overflow.sum()), "bonds": int(lens.sum()), "seconds": round(time.time() - t0)},
          open(a.out / f"{name}.json", "w"), indent=1)
print(name, "done", round(time.time() - t0), "s", flush=True)
