"""Run the nucleosome-resolution contact reference on the GPU.

Replicas for several nucleosome-level H3K9me3-H3K9me3 well depths run side by side
in one batch: each depth has its own marked class (classes never meet across
replicas, so a diagonal table is exact). Half the replicas of each depth carry
"blocks" patterns (fitting), half "domains" patterns (held out).

    python run_reference.py --out <dir> [--eps 0.2 0.4 0.8] [--per-eps 16]

On the zigzag chain a mark's depth adds to the baseline attraction between all nucleosomes
(0.4 kT), so the default depths give marked pairs 0.6, 0.8 and 1.2 kT in total. The run
refuses a total at or above chain_params.collapse_depth (1.26 kT), where the bounded soft
core no longer stops marked nucleosomes from collapsing into a point. The legacy chain has
no baseline: pass ``--eps 0.4 0.8 1.2`` with ``--chain legacy`` for the earlier depths.

``--layouts blocks:6,scatter:4,large:3,sparse:3`` sets the layout mix per depth
(default: half blocks, half domains). ``--continue-from DIR --continue-eps E``
adds the replicas of depth E from an earlier reference, with their layouts and
final coordinates, so an unequilibrated depth can run on.

``--backend cpu`` runs on CPU cores (chain_cpu.py, needs numba). It saves its state to
``checkpoint-cpu.npz`` every ``--checkpoint-min`` minutes and continues from it when started
again with the same arguments. ``--start-fraction 1.3`` starts every chain swollen, for
the check that two different starts give the same contacts.
``--chain legacy`` uses the stiff reference chain of the runs before 2026-12-25
(chain_params.FINE_LEGACY) instead of the zigzag chain. ``--mM`` defaults to
0.34; ``--mM matched`` uses the 1 kb model's own packing (0.258 mM), so both
models can be compared in the same volume.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import COARSE_MM, FINE, FINE_LEGACY, collapse_depth, confinement_radius, source_state  # noqa: E402
from patterns import bead_counts, fine_classes  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

CUTOFFS_NM = (32.0, 42.6, 64.0)      # 1.5, 2.0 and 3.0 coarse bead units (21.3 nm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, nargs="+", default=[0.2, 0.4, 0.8])
    ap.add_argument("--per-eps", type=int, default=16)
    ap.add_argument("--beads", type=int, default=400)
    ap.add_argument("--mM", default="0.34", help="nucleosome concentration, or 'matched' (the 1 kb model's packing)")
    ap.add_argument("--backend", choices=["gpu", "cpu"], default="gpu")
    ap.add_argument("--chain", choices=["zigzag", "legacy"], default="zigzag")
    ap.add_argument("--ddt", type=float, default=1e-3, help="D*dt per step")
    ap.add_argument("--warmup", type=int, default=300_000)
    ap.add_argument("--production", type=int, default=1_200_000)
    ap.add_argument("--sample-every", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--duty", type=float, default=0.8, help="max fraction of wall time the GPU is busy")
    ap.add_argument("--max-temp", type=float, default=80.0, help="pause above this GPU temperature (C)")
    ap.add_argument("--neighbors", type=int, default=160, help="Verlet list length; the run stops if more monomers fall within the cutoff")
    ap.add_argument("--checkpoint-min", type=float, default=10.0)
    ap.add_argument("--start-fraction", type=float, default=0.85,
                    help="CPU backend: the starting walk fills this fraction of the radius (1.3: a swollen start that the wall pushes in)")
    ap.add_argument("--layouts", default=None, help="kind:count,... per depth (default half blocks, half domains)")
    ap.add_argument("--continue-from", default=None, help="earlier reference directory")
    ap.add_argument("--continue-eps", type=float, nargs="*", default=[])
    a = ap.parse_args()
    a.mM = COARSE_MM if a.mM == "matched" else float(a.mM)
    params = FINE if a.chain == "zigzag" else FINE_LEGACY
    deepest = max(a.eps + list(a.continue_eps)) + params.get("baseline_well", 0.0)
    if deepest >= collapse_depth(params):
        sys.exit(f"marked nucleosomes would attract with {deepest:.2f} kT (mark depth plus baseline), at or above the "
                 f"{collapse_depth(params):.2f} kT at which this soft-core chain collapses; lower --eps")
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    counts, kinds, eps_of = [], [], []
    if a.layouts:
        mix = [(k, int(n)) for k, n in (item.split(":") for item in a.layouts.split(","))]
    else:
        mix = [("blocks", a.per_eps // 2), ("domains", a.per_eps - a.per_eps // 2)]
    for e in a.eps:
        for kind, n in mix:
            counts.append(bead_counts(kind, n, a.beads, rng))
            kinds += [kind] * n
            eps_of += [e] * n
    counts = np.concatenate(counts) if counts else np.zeros((0, a.beads), dtype=int)
    marked = fine_classes(counts, rng)
    x_prev = None
    if a.continue_from:
        old = np.load(os.path.join(a.continue_from, "reference.npz"))
        keep = np.isin(old["eps"], a.continue_eps)
        counts = np.concatenate([counts, old["bead_counts"][keep]])
        marked = np.concatenate([marked, old["fine_marked"][keep].astype(int)])
        kinds += [f"{k}-continued" for k in old["kinds"][keep]]
        eps_of += [float(e) for e in old["eps"][keep]]
        x_prev = old["final_x"][keep]
        if not all(e in a.eps for e in a.continue_eps):
            a.eps = list(a.eps) + [e for e in a.continue_eps if e not in a.eps]
    level = np.array([1 + a.eps.index(e) for e in eps_of])
    classes = marked * level[:, None]                    # 0 unmarked, k = marked at depth eps[k-1]
    table = np.zeros((len(a.eps) + 1,) * 2)
    for k, e in enumerate(a.eps):
        table[k + 1, k + 1] = e
    n = a.beads * params["group"]
    radius = confinement_radius(params, n, a.mM)
    if a.backend == "cpu":
        import chain_cpu
        chain = chain_cpu.Chain(classes, table, params, radius, dt=a.ddt / params["diffusion"], seed=a.seed,
                                start_fraction=a.start_fraction)
        if x_prev is not None:
            chain.x[len(counts) - len(x_prev):] = x_prev
    else:
        import torch
        from chain_gpu import Chain, run
        from gpu_guard import GpuGuard
        chain = Chain(classes, table, params, radius, dt=a.ddt / params["diffusion"], seed=a.seed, neighbors=a.neighbors)
        if x_prev is not None:                               # continued replicas start where they ended
            x = chain.x.cpu().numpy()
            x[len(counts) - len(x_prev):] = x_prev
            chain.x = torch.as_tensor(x, device=chain.dev, dtype=chain.x.dtype)
            if chain.K:
                chain._build_list()
    log_path = os.path.join(a.out, "run.log")

    def log(msg):
        line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
        print(line, flush=True)
        with open(log_path, "a") as fh:
            fh.write(line + "\n")

    log(f"reference ({a.chain} chain, {a.backend}): {len(counts)} replicas x {n} nucleosomes, eps {a.eps}, "
        f"{a.mM:.4f} mM, R {radius:.3f}, D*dt {a.ddt}")
    extra = {}
    if a.backend == "cpu":
        res = chain_cpu.run(chain, warmup_steps=a.warmup, production_steps=a.production, sample_every=a.sample_every,
                            cutoffs_nm=CUTOFFS_NM, log=log, label="ref",
                            checkpoint=os.path.join(a.out, "checkpoint-cpu.npz"), checkpoint_s=60 * a.checkpoint_min)
        guard_summary, overflow, final_x = "CPU backend: no GPU guard", chain.list_max, chain.x
        extra = dict(mean_sq_distance=res["mean_sq_distance"], separation_hist=res["separation_hist"].astype(np.float32),
                     hist_bin_nm=res["far_bin_nm"], contact_series=res["contact_series"].astype(np.float32))
    else:
        guard = GpuGuard.from_env(duty=a.duty, max_temp=a.max_temp, log=log)
        with guard:
            chain.guard = guard
            res = run(chain, warmup_steps=a.warmup, production_steps=a.production, sample_every=a.sample_every,
                      cutoffs_nm=CUTOFFS_NM, log=log, label="ref", checkpoint=os.path.join(a.out, "checkpoint.pt"),
                      checkpoint_s=60 * a.checkpoint_min)
        guard_summary, overflow, final_x = guard.summary(), chain.overflow, chain.x.cpu().numpy()
    log(f"gpu guard: {guard_summary}")
    np.savez_compressed(os.path.join(a.out, "reference.npz"), counts=res["counts"], samples=res["samples"],
                        mean_distance=res["mean_distance"], cutoffs_nm=res["cutoffs_nm"],
                        bead_counts=counts, fine_marked=marked.astype(np.int8), eps=np.array(eps_of),
                        kinds=np.array(kinds), final_x=final_x, **extra)
    meta = dict(vars(a), radius=radius, gpu_guard=guard_summary, params=params, seconds=res["seconds"],
                neighbor_overflow=overflow, cutoffs_nm=CUTOFFS_NM, source=source_state())
    with open(os.path.join(a.out, "reference.json"), "w") as fh:
        json.dump(meta, fh, indent=1, default=float)
    log(f"done in {res['seconds'] / 3600:.2f} h")


if __name__ == "__main__":
    main()
