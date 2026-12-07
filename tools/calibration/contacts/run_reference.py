"""Run the nucleosome-resolution contact reference on the GPU.

Replicas for several nucleosome-level H3K9me3-H3K9me3 well depths run side by side
in one batch: each depth has its own marked class (classes never meet across
replicas, so a diagonal table is exact). Half the replicas of each depth carry
"blocks" patterns (fitting), half "domains" patterns (held out).

    python run_reference.py --out <dir> [--eps 0.4 0.8 1.2] [--per-eps 16]
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_gpu import FINE, Chain, confinement_radius, run  # noqa: E402
from patterns import bead_counts, fine_classes  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gpu_guard import GpuGuard  # noqa: E402

CUTOFFS_NM = (32.0, 42.6, 64.0)      # 1.5, 2.0 and 3.0 coarse bead units (21.3 nm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, nargs="+", default=[0.4, 0.8, 1.2])
    ap.add_argument("--per-eps", type=int, default=16)
    ap.add_argument("--beads", type=int, default=400)
    ap.add_argument("--mM", type=float, default=0.34)
    ap.add_argument("--ddt", type=float, default=1e-3, help="D*dt per step")
    ap.add_argument("--warmup", type=int, default=300_000)
    ap.add_argument("--production", type=int, default=1_200_000)
    ap.add_argument("--sample-every", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--duty", type=float, default=0.8, help="max fraction of wall time the GPU is busy")
    ap.add_argument("--max-temp", type=float, default=80.0, help="pause above this GPU temperature (C)")
    ap.add_argument("--neighbors", type=int, default=160, help="Verlet list length; the run stops if more monomers fall within the cutoff")
    ap.add_argument("--checkpoint-min", type=float, default=10.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    counts, kinds, eps_of = [], [], []
    for e in a.eps:
        half = a.per_eps // 2
        counts += [bead_counts("blocks", half, a.beads, rng), bead_counts("domains", a.per_eps - half, a.beads, rng)]
        kinds += ["blocks"] * half + ["domains"] * (a.per_eps - half)
        eps_of += [e] * a.per_eps
    counts = np.concatenate(counts)
    marked = fine_classes(counts, rng)
    level = np.array([1 + a.eps.index(e) for e in eps_of])
    classes = marked * level[:, None]                    # 0 unmarked, k = marked at depth eps[k-1]
    table = np.zeros((len(a.eps) + 1,) * 2)
    for k, e in enumerate(a.eps):
        table[k + 1, k + 1] = e
    n = a.beads * FINE["group"]
    radius = confinement_radius(FINE, n, a.mM)
    chain = Chain(classes, table, FINE, radius, dt=a.ddt / FINE["diffusion"], seed=a.seed, neighbors=a.neighbors)
    log_path = os.path.join(a.out, "run.log")

    def log(msg):
        line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
        print(line, flush=True)
        with open(log_path, "a") as fh:
            fh.write(line + "\n")

    log(f"reference: {len(counts)} replicas x {n} nucleosomes, eps {a.eps}, R {radius:.3f}, D*dt {a.ddt}")
    guard = GpuGuard.from_env(duty=a.duty, max_temp=a.max_temp, log=log)
    with guard:
        chain.guard = guard
        res = run(chain, warmup_steps=a.warmup, production_steps=a.production, sample_every=a.sample_every,
                  cutoffs_nm=CUTOFFS_NM, log=log, label="ref", checkpoint=os.path.join(a.out, "checkpoint.pt"),
                  checkpoint_s=60 * a.checkpoint_min)
    log(f"gpu guard: {guard.summary()}")
    np.savez_compressed(os.path.join(a.out, "reference.npz"), counts=res["counts"], samples=res["samples"],
                        mean_distance=res["mean_distance"], cutoffs_nm=res["cutoffs_nm"],
                        bead_counts=counts, fine_marked=marked.astype(np.int8), eps=np.array(eps_of),
                        kinds=np.array(kinds), final_x=chain.x.cpu().numpy())
    meta = dict(vars(a), radius=radius, gpu_guard=guard.summary(), params=FINE, seconds=res["seconds"], neighbor_overflow=chain.overflow,
                cutoffs_nm=CUTOFFS_NM)
    with open(os.path.join(a.out, "reference.json"), "w") as fh:
        json.dump(meta, fh, indent=1, default=float)
    log(f"done in {res['seconds'] / 3600:.2f} h")


if __name__ == "__main__":
    main()
