"""1 kb Jusuf-2026 bare-polymer clock replica (adapted from run_baseline.py; pair diagnostics 742-1257).

Uses the unmodified Chromatin Studio engine (NumPy or polychrom/OpenMM) and
the protocol's seeding (model seed + replica). Instead of full JSON snapshots
(~120 KB each, over the msd tool's 256 MiB limit at 4001 frames) every
`--frame-every` steps it appends float32 chromatin coordinates to
coords.f32 (frames x beads x 3) and one diagnostics record to diag.jsonl.
Output is never overwritten. Not a restart checkpoint.
"""
import argparse, hashlib, json, math, os, platform, sys, time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--src", required=True, type=Path, help="chromatin-studio checkout")
p.add_argument("--model", required=True, type=Path)
p.add_argument("--replica", required=True, type=int)
p.add_argument("--backend", required=True, choices=["numpy", "CPU", "CUDA", "native"])
p.add_argument("--dt", type=float, help="override simulation.dt (timestep-convergence runs)")
p.add_argument("--continue-from", type=Path,
               help="previous segment directory: start from its final positions/time with fresh noise "
                    "(Markov continuation of Brownian dynamics; not an RNG-exact restart). Native only.")
p.add_argument("--change-dt", action="store_true",
               help="allow --continue-from with a different --dt (timestep checks from an equilibrated state)")
p.add_argument("--noise-tag", type=int, default=0,
               help="distinguishes noise streams of sibling continuations of the same segment")
p.add_argument("--precision", default="mixed")
p.add_argument("--steps", required=True, type=int)
p.add_argument("--frame-every", type=int, default=2000)
p.add_argument("--check-every", type=int, default=100000)
p.add_argument("--output", required=True, type=Path)
a = p.parse_args()
sys.path.insert(0, str(a.src))
import chromatin_studio
from chromatin_studio.engine import Simulation
from chromatin_studio.batch import inspect_state
from chromatin_studio.calibration import config_fingerprint
from chromatin_studio.schema import checked_config

if a.steps % a.frame_every:
    sys.exit("steps must be a multiple of frame-every")
a.output.mkdir(parents=True, exist_ok=False)
config = json.loads(a.model.read_text())
if a.dt is not None:
    config["simulation"]["dt"] = a.dt
config = checked_config(config)
seeded = dict(config, seed=int(config["seed"]) + a.replica)
if a.backend == "numpy":
    sim = Simulation(seeded)
    backend = {"platform": "numpy", "precision": "float64"}
elif a.backend == "native":
    from chromatin_studio.openmm_native import NativePolymerSimulation
    segment, start = 0, None
    if a.continue_from:
        prev = json.loads((a.continue_from / "manifest.json").read_text())
        if prev["status"] != "complete" or prev["seed"] != seeded["seed"]:
            sys.exit("continue-from must be a complete segment of the same replica seed")
        if prev["dt"] != float(config["simulation"]["dt"]) and not a.change_dt:
            sys.exit("continue-from changes dt; pass --change-dt for a timestep check")
        segment = int(prev.get("segment", 0)) + 1
        final = a.continue_from / "final_positions.npy"
        if final.exists():
            start, start_kind = np.load(final), "float64 final_positions.npy"
        else:  # older segments: last stored frame (float32 rounding, ~1e-6 length units)
            nb = prev["beads"]
            start = np.fromfile(a.continue_from / "coords.f32", dtype=np.float32).reshape(-1, nb, 3)[-1].astype(float)
            start_kind = "float32 last frame of coords.f32"
    sim = NativePolymerSimulation(seeded, platform="CUDA", precision=a.precision,
                                  noise_seed=seeded["seed"] + 1_000_003 * segment + 7919 * a.noise_tag)
    if start is not None:
        sim.set_positions(start)
        sim._sim.step_count, sim._sim.time = int(prev["completed_steps_total"] if "completed_steps_total" in prev
                                                 else prev["completed_steps"]), float(prev.get("end_time", prev["completed_steps"] * prev["dt"]))
    backend = dict(sim.backend_metadata, segment=segment, noise_tag=a.noise_tag,
                   continued_from_dt=prev["dt"] if a.continue_from else None,
                   continued_from=str(a.continue_from) if a.continue_from else None,
                   start_positions=start_kind if start is not None else "model initial conformation")
else:
    from chromatin_studio.openmm_backend import PolychromSimulation
    sim = PolychromSimulation(seeded, platform=a.backend, precision=a.precision)
    backend = sim.backend_metadata
n = sim.n_chromatin
bond_k, bond_len = float(sim.chrom["bond_k"]), float(sim.chrom["bond_length"])

def now():
    return datetime.now(timezone.utc).isoformat()

manifest = {"purpose": "1 kb jusuf2026 bare polymer clock replica (Fbn2 515 kb pair)",
            "status": "running", "started_utc": now(), "replica": a.replica, "seed": seeded["seed"],
            "model_path": str(a.model), "baseline_fingerprint": config_fingerprint(config),
            "steps": a.steps, "dt": sim.dt, "frame_every": a.frame_every,
            "frame_interval_reduced": a.frame_every * sim.dt, "beads": n,
            "coords_file": "coords.f32 (float32, C order, frames x beads x 3; frame k at time k*frame_interval)",
            "application_version": chromatin_studio.__version__, "backend": backend,
            "source_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                              for f in sorted((a.src / "chromatin_studio").glob("*.py"))},
            "python": sys.version, "platform": platform.platform(),
            "threads": {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENMM_CPU_THREADS")},
            "completed_steps": 0, "units": "reduced; uncalibrated"}

def write_manifest():
    tmp = a.output / "manifest.json.tmp"
    tmp.write_text(json.dumps(manifest, indent=2, default=str))
    os.replace(tmp, a.output / "manifest.json")

write_manifest()
coords = open(a.output / "coords.f32", "xb")
diag = open(a.output / "diag.jsonl", "x")

def record():
    x = sim.positions[:n]
    b = np.linalg.norm(np.diff(x, axis=0), axis=1)
    com = x.mean(axis=0)
    rec = {"step": sim.step_count, "time": sim.time,
           "rg": float(np.sqrt(np.mean(np.sum((x - com) ** 2, axis=1)))),
           "r2_742_1257": float(np.sum((x[742] - x[1257]) ** 2)),
           "r2_sep515_mean": float(np.mean(np.sum((x[515:] - x[:-515]) ** 2, axis=1))),
           "end_to_end": float(np.linalg.norm(x[-1] - x[0])),
           "bond_mean": float(b.mean()), "bond_max": float(b.max()), "bond_min": float(b.min()),
           "max_radius": float(np.max(np.linalg.norm(x, axis=1))),
           "bond_energy_per_bond": float(0.5 * bond_k * np.mean((b - bond_len) ** 2)),
           "substeps": int(sim.last_substeps)}
    coords.write(x.astype(np.float32).tobytes()); coords.flush()
    diag.write(json.dumps(rec) + "\n"); diag.flush()

start_step, start_time = sim.step_count, float(sim.time)
target = start_step + a.steps
manifest.update(segment=backend.get("segment", 0), start_step=start_step, start_time=start_time,
                coords_file="coords.f32 (float32, C order, frames x beads x 3; frame k at "
                            "start_time + k*frame_interval; a continuation's frame 0 repeats the "
                            "previous segment's last state)")
started = time.monotonic()
try:
    inspect_state(sim)
    record()
    while sim.step_count < target:
        sim.step(a.frame_every)
        if not np.isfinite(sim.positions).all():
            raise FloatingPointError("nonfinite coordinates")
        record()
        done = sim.step_count - start_step
        if done % a.check_every == 0 or sim.step_count == target:
            inspect_state(sim)  # invariants + model energy; never mutates state
            elapsed = time.monotonic() - started
            manifest.update(completed_steps=done, completed_steps_total=sim.step_count,
                            end_time=float(sim.time), elapsed_seconds=elapsed,
                            seconds_per_step=elapsed / done,
                            eta_hours=(target - sim.step_count) * elapsed / done / 3600,
                            potential_energy=float(sim.potential_energy()))
            write_manifest()
    np.save(a.output / "final_positions.npy", np.asarray(sim.positions, dtype=float))
    manifest.update(status="complete", finished_utc=now(), completed_steps=sim.step_count - start_step,
                    completed_steps_total=sim.step_count, end_time=float(sim.time),
                    elapsed_seconds=time.monotonic() - started)
except BaseException as exc:
    manifest.update(status="failed", finished_utc=now(), completed_steps=sim.step_count - start_step,
                    error=f"{type(exc).__name__}: {exc}")
    raise
finally:
    coords.close(); diag.close(); write_manifest()
