"""How long does a calibration chain take to forget its conformation?

Run lengths of the contact calibration should be stated in relaxation times, not in steps. This
script runs unmarked (or uniformly attracting) chains and measures, at 1 kb resolution:

* the autocorrelation of the vector between two beads s kb apart, for several s up to the whole
  chain, and from it the relaxation time tau(s): the time at which the autocorrelation falls to
  1/e, as the research-grade standard defines it (docs/RESEARCH_GRADE.md). The measurement
  itself is chromatin_studio.sampling.vector_relaxation, shared with every other study;
* for <R^2(s)>, the squared radius of gyration and the number of beads within the contact
  cutoff of a bead: mean and standard error over replicas, integrated autocorrelation time,
  second half against first half, split R-hat, and ten consecutive block averages, which show
  any drift away from the starting state.

``--start-fraction`` changes the starting state (a random walk confined to that fraction of the
radius; 0.85 is the standard, 0.5 a start at about five times the density). Two starts that give
the same block averages are the direct test that a run has equilibrated.

A relaxation time counts as measured only in a run at least ten times longer; otherwise the
script prints it as not resolved. A segment inside a longer chain loses its direction slowly
(as a power of time, not exponentially), so tau(s) is far longer than the segment's Rouse time.

    python relaxation.py --model fine --out DIR [--steps 6000000] [--replicas 8] [--start-fraction 0.85]

Models: chain_params (coarse, coarse_walled, fine, fine_legacy); ``--well E`` adds an attraction
of E kT between all monomers (on top of the model's baseline), the uniform limit of a marked chain.
Runs on the CPU (chain_cpu.py, needs numba). Writes DIR/relaxation-<model>[-tag].json.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import COARSE, COARSE_WALLED, FINE, FINE_LEGACY, collapse_depth, confinement_radius  # noqa: E402
import chain_cpu  # noqa: E402

MODELS = {"coarse": COARSE, "coarse_walled": COARSE_WALLED, "fine": FINE, "fine_legacy": FINE_LEGACY}
BLOCKS = 10
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, REPO)
from chromatin_studio import sampling  # noqa: E402  (the shared research-grade checks, docs/RESEARCH_GRADE.md)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", choices=sorted(MODELS), default="fine")
    ap.add_argument("--well", type=float, default=0.0, help="extra attraction between all monomers (kT)")
    ap.add_argument("--beads", type=int, default=400, help="chain length in kb")
    ap.add_argument("--mM", type=float, default=0.34)
    ap.add_argument("--replicas", type=int, default=8)
    ap.add_argument("--steps", type=int, default=6_000_000)
    ap.add_argument("--warmup", type=int, default=50_000, help="steps with capped forces before the record starts")
    ap.add_argument("--every", type=int, default=None, help="steps between recorded frames (default: 2,000 frames)")
    ap.add_argument("--start-fraction", type=float, default=0.85)
    ap.add_argument("--cutoff-nm", type=float, default=32.0)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--tag", default="")
    ap.add_argument("--checkpoint-min", type=float, default=10.0, help="minutes between saved states")
    ap.add_argument("--save-frames", action="store_true", help="keep the recorded bead positions (nm, float32) beside the summary")
    a = ap.parse_args()
    p = MODELS[a.model]
    if p.get("baseline_well", 0.0) + a.well >= collapse_depth(p):
        sys.exit(f"total attraction at or above the collapse depth {collapse_depth(p):.2f} kT")
    os.makedirs(a.out, exist_ok=True)
    M, B, g, nm = a.beads, a.replicas, p["group"], p["nm_per_unit"]
    radius = confinement_radius(p, M * g, a.mM)
    dt = 1e-3 / p["diffusion"] if g > 1 else 0.008
    every = a.every or max(1, a.steps // 2000)
    T = a.steps // every
    chain = chain_cpu.Chain(np.zeros((B, M * g), dtype=int), np.full((1, 1), a.well), p, radius, dt=dt, seed=a.seed,
                            start_fraction=a.start_fraction)
    t0 = time.time()
    stem = f"{a.model}" + (f"-{a.tag}" if a.tag else "")
    # The record so far and the chain's state are saved every ten minutes; a run started again with the same
    # arguments continues from there (same trajectory as an uninterrupted run).
    checkpoint = os.path.join(a.out, f"relaxation-{stem}.checkpoint.npz")
    key = json.dumps([a.model, sorted((k, v) for k, v in p.items()), a.well, M, B, a.mM, a.steps, a.warmup, every,
                      a.start_fraction, a.seed])
    X = np.empty((T, B, M, 3), dtype=np.float32)
    first, spent = 0, 0.0
    if os.path.exists(checkpoint):
        with np.load(checkpoint) as ck:
            if str(ck["key"]) != key:
                sys.exit(f"{checkpoint} belongs to a different run; delete it or use another --tag")
            first, spent = int(ck["frames"]), float(ck["seconds"])
            X[:first] = ck["X"]
            chain.x[...] = ck["x"]
            chain.rng_state[...] = ck["rng_state"]
        print(f"{a.model} continued from {checkpoint}: frame {first}/{T}", flush=True)
    else:
        chain.step(a.warmup, max_force=50.0)          # only removes the overlaps of the starting walk
    last_save = time.time()
    for t in range(first, T):
        chain.step(every)
        X[t] = chain.x.reshape(B, M, g, 3).mean(2)
        if (t + 1) % max(1, T // 10) == 0:
            print(f"{a.model} frame {t + 1}/{T} ({spent + time.time() - t0:.0f}s)", flush=True)
        if time.time() - last_save > a.checkpoint_min * 60 and t + 1 < T:
            tmp = checkpoint + ".tmp.npz"
            np.savez(tmp, key=key, frames=t + 1, seconds=spent + time.time() - t0, X=X[:t + 1], x=chain.x, rng_state=chain.rng_state)
            os.replace(tmp, checkpoint)
            last_save = time.time()
    X *= nm
    if a.save_frames:
        np.save(os.path.join(a.out, f"frames-{a.model}" + (f"-{a.tag}" if a.tag else "") + ".npy"), X)
    analyse(X, a, p, dt, every, radius * nm, spent + time.time() - t0)
    if os.path.exists(checkpoint):
        os.remove(checkpoint)


def analyse(X, a, p, dt, every, radius_nm, seconds):
    """X: bead positions in nm, (frames, replicas, beads, 3). Times are reported in steps."""
    T, B, M, _ = X.shape
    seps = [s for s in (2, 5, 10, 20, 50, 100, 200) if s < M - 1] + [M - 1]
    out = dict(model=a.model, params=p, well=a.well, beads=M, replicas=B, steps=a.steps, warmup=a.warmup, every=every, dt=dt,
               radius_nm=radius_nm, start_fraction=a.start_fraction, seed=a.seed, seconds=seconds,
               cutoff_nm=a.cutoff_nm, standard_version=sampling.STANDARD_VERSION, vector={}, scalar={})
    resolved_s, resolved_tau = [], []
    for s in seps:
        idx = np.arange(0, M - s, s)
        vec = X[:, :, idx + s] - X[:, :, idx]                       # (T, B, segments, 3)
        rel = sampling.vector_relaxation(vec.transpose(1, 0, 2, 3), sample_interval=every)
        r2 = (vec.astype(np.float64) ** 2).sum(-1).mean(-1).T       # (B, T): mean square distance per replica and frame
        diag = sampling.series_diagnostics(r2, sample_interval=every)
        blocks = r2[:, : T // BLOCKS * BLOCKS].reshape(B, BLOCKS, -1).mean(2)
        keep = max(1, len(rel["acf"]) // 100)
        out["vector"][str(s)] = dict(tau_steps=rel["tau"], resolved=rel["resolved"], run_over_tau=rel["duration_over_tau"],
                                     lower_bound_steps=rel["lower_bound"], acf=np.round(rel["acf"][::keep], 4).tolist(),
                                     acf_every=every * keep, r2_nm2=diag["mean"], r2_sem=diag["sem"], r2_tau_int_steps=diag["tau_int"],
                                     r2_drift_z=diag["drift_z"], r2_rhat=diag["rhat"], r2_blocks_nm2=blocks.mean(0).tolist())
        if rel["resolved"]:
            resolved_s.append(s)
            resolved_tau.append(rel["tau"])
    centre = X.mean(2, keepdims=True)
    rg2 = ((X - centre) ** 2).sum(-1).mean(-1).T.astype(np.float64)       # (B, T)
    stride = max(1, T // 500)
    frames = range(0, T, stride)
    contacts = np.empty((B, len(frames)))
    for k, t in enumerate(frames):
        for b in range(B):
            d2 = ((X[t, b, :, None] - X[t, b, None]) ** 2).sum(-1)
            contacts[b, k] = ((d2 < a.cutoff_nm ** 2).sum() - M) / M     # beads within the cutoff of a bead
    for name, series, step in (("rg2_nm2", rg2, every), ("contacts_per_bead", contacts, every * stride)):
        diag = sampling.series_diagnostics(series, sample_interval=step)
        n = series.shape[1] // BLOCKS * BLOCKS
        diag["blocks"] = series[:, :n].reshape(B, BLOCKS, -1).mean((0, 2)).tolist()
        out["scalar"][name] = diag
    out["law"] = sampling.equilibrated_separation(resolved_s, resolved_tau, burn_in=a.steps, production=a.steps) if resolved_s else None
    name = f"relaxation-{a.model}" + (f"-{a.tag}" if a.tag else "") + ".json"
    with open(os.path.join(a.out, name), "w") as fh:
        json.dump(out, fh, default=float)
    print(f"{a.model}: {B} replicas x {M} kb, {a.steps} steps of dt {dt:g}, start fraction {a.start_fraction}, well {a.well}")
    for s in seps:
        v = out["vector"][str(s)]
        tau = f"{v['tau_steps']:>11,.0f}" if v["tau_steps"] else f">{v['lower_bound_steps']:>10,.0f}"
        z = "n/a" if v["r2_drift_z"] is None else f"{v['r2_drift_z']:+.1f}"
        print(f"  {s:>4} kb: tau(1/e) {tau} steps{'' if v['resolved'] else ' (not resolved)'}, R {np.sqrt(v['r2_nm2']):.0f} nm, "
              f"R2/s {v['r2_nm2'] / s:.0f} +- {v['r2_sem'] / s:.0f}, halves z {z}")
    for k, v in out["scalar"].items():
        z = "n/a" if v["drift_z"] is None else f"{v['drift_z']:+.1f}"
        print(f"  {k}: {v['mean']:.4g} +- {v['sem']:.2g}, tau_int {v['tau_int']:,.0f} steps, halves z {z}, R-hat {v['rhat']:.3f}, blocks "
              + " ".join(f"{x:.4g}" for x in v["blocks"]))
    if out["law"] and out["law"]["exponent"]:
        print(f"  tau = {out['law']['prefactor']:.3g} s^{out['law']['exponent']:.2f} steps ({out['law']['note']})")


if __name__ == "__main__":
    main()
