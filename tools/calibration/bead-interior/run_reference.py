"""Reference runs at nucleosome resolution (one bead per nucleosome) for the bead-interior calibration.

  kilic    : 12-nucleosome arrays at 0/25/50/75/100% H3K9me3 and the mononucleosome,
             one tagged reader per replica (the hp1_mark_density design, many more replicas).
  patterns : 15-nucleosome chains = three 1 kb beads of K = 5 sites. The centre bead takes
             each of the 3^5 = 243 site patterns (0 no nucleosome, 1 unmodified, 2 H3K9me3);
             the flanking beads are drawn at random per replica. One reader per replica.

Bond logs (site, t_bind, t_unbind) and final open bonds are saved as .npz. Device: cuda or cpu.
"""
import argparse, itertools, json, os, sys, time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(__file__))
from gpu_reference import HP1_STUDY, Reference  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--job", choices=["kilic", "patterns"], required=True)
ap.add_argument("--on-rate", type=float, default=0.8)
ap.add_argument("--replicas", type=int, default=128)
ap.add_argument("--time", type=float, default=5000.0)
ap.add_argument("--chunk", default="0/1")
ap.add_argument("--seed", type=int, default=2026)
ap.add_argument("--device", default="cpu")
ap.add_argument("--threads", type=int, default=2)
ap.add_argument("--out", required=True, type=Path)
a = ap.parse_args()
torch.set_num_threads(a.threads)
a.out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(a.seed)
K = 5


def kilic_states(key, n):
    s = np.ones((n, 12), dtype=int)
    if key == "mn":
        s[:] = 0
        s[:, 6] = 2
    elif key != "me0":
        m = int(round(12 * {"f25": .25, "f50": .5, "f75": .75, "f100": 1.0}[key]))
        for r in range(n):
            s[r, rng.choice(12, m, replace=False)] = 2
    return s


def save(name, states, sim, units, meta):
    bonds, overflow = sim.bonds()
    lens = np.array([len(b) for b in bonds])
    np.savez_compressed(a.out / f"{name}.npz", states=states, lengths=lens,
                        bonds=np.concatenate(bonds) if lens.sum() else np.zeros((0, 3)),
                        open_site=np.array([o[0] if o else -1 for o in sim.open_bond()]),
                        open_bind=np.array([o[1] if o else np.nan for o in sim.open_bond()]),
                        overflow=overflow, t_end=units)
    json.dump(dict(meta, overflow=int(overflow.sum()), bonds=int(lens.sum())), open(a.out / f"{name}.json", "w"), indent=1)


t0 = time.time()
meta = {"params": HP1_STUDY, "on_rate": a.on_rate, "seed": a.seed, "device": a.device, "time": a.time,
        "torch": torch.__version__, "script": "tools/calibration/bead-interior/run_reference.py"}
if a.job == "kilic":
    # All six cases in one batch (same length), a.replicas each.
    keys = ["mn", "me0", "f25", "f50", "f75", "f100"]
    states = np.concatenate([kilic_states(key, a.replicas) for key in keys])
    sim = Reference(states, a.on_rate, seed=a.seed, device=a.device)
    sim.run(a.time)
    save(f"kilic-h{a.on_rate:g}", states, sim, a.time,
         dict(meta, cases=keys, replicas_per_case=a.replicas, units=a.time))
    print(f"kilic done {time.time() - t0:.0f}s", flush=True)
else:
    j, n = map(int, a.chunk.split("/"))
    patterns = np.array(list(itertools.product([0, 1, 2], repeat=K)))[j::n]
    centre = np.repeat(patterns, a.replicas, axis=0)
    flank = rng.choice(3, size=(len(centre), 2 * K), p=[0.2, 0.4, 0.4])
    states = np.concatenate([flank[:, :K], centre, flank[:, K:]], axis=1)
    sim = Reference(states, a.on_rate, seed=a.seed + 7 * j, device=a.device)
    sim.run(a.time)
    save(f"patterns-h{a.on_rate:g}-{j}of{n}", states, sim, a.time, dict(meta, chunk=a.chunk, replicas_per_pattern=a.replicas))
    print(f"chunk {j}/{n} done {time.time() - t0:.0f}s", flush=True)
