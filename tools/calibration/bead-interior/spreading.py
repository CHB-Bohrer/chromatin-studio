"""Mark spreading inside a 1 kb bead: the engine's donor weights against nucleosome-resolution contacts.

Engine rule (``_advance_marks``, K > 1): a site's donor count from its own bead is
(marked sites in the bead - itself) / K, i.e. every other site of the bead weighs 1/K.
Reference (one bead per nucleosome): site i gains at spread_rate x sum_j c(i, j) m_j, with
c(i, j) the probability that nucleosomes i and j are within contact_radius. This script
measures c(|i-j|) on the reference chain (same mechanics as gpu_reference.HP1_STUDY) and
writes it for analyze_spreading.py. Usage: spreading.py OUT.json [--radius 1.5]
"""
import argparse, json, os, sys

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(__file__))
from gpu_reference import HP1_STUDY, Reference  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("out"); ap.add_argument("--radius", type=float, default=1.5)
ap.add_argument("--replicas", type=int, default=256); ap.add_argument("--time", type=float, default=2000)
ap.add_argument("--n", type=int, default=25); ap.add_argument("--threads", type=int, default=1)
a = ap.parse_args()
torch.set_num_threads(a.threads)
sim = Reference(np.ones((a.replicas, a.n), int), 0.0, seed=11, device="cpu")
sim.run(100)                                         # relax the grown chain
acc = torch.zeros((a.n, a.n)); samples = 0
for _ in range(int(a.time)):
    sim.run(1.0)
    d = torch.cdist(sim.x, sim.x)
    acc += (d < a.radius).float().mean(0); samples += 1
C = (acc / samples).numpy()
mid = a.n // 2
by_d = [float(np.mean([C[i, i + d] for i in range(5, a.n - 5 - d)])) for d in range(0, 11)]
json.dump({"radius": a.radius, "params": HP1_STUDY, "contact_by_distance": by_d, "matrix": C.tolist(),
           "replicas": a.replicas, "time": a.time}, open(a.out, "w"), indent=1)
print("c(d) =", np.round(by_d, 3))
