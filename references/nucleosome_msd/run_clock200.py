"""One replica of the 200 bp nucleosome-unit calibration chain (native GPU backend).

Writes, without overwriting:
  window.f32  float32 frames x W x 3, a contiguous interior window of beads,
              every --frame-every steps (for single-bead MSD and camera blur)
  full.f32    float32 frames x N x 3, the whole chain every --full-every steps
              (statics and stationarity)
  manifest.json  model, seeds, source hashes, timing, status

Equilibration steps are run first and not recorded except as full frames
(``phase`` is in the manifest). Not a restart checkpoint.
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]))
from chromatin_studio.components.core import bare_config, validated  # noqa: E402
from chromatin_studio.openmm_native import NativePolymerSimulation  # noqa: E402

p = argparse.ArgumentParser()
p.add_argument("--output", type=Path, required=True)
p.add_argument("--replica", type=int, required=True)
p.add_argument("--beads", type=int, default=2000)
p.add_argument("--radius", type=float, default=10.2)
p.add_argument("--persistence", type=float, default=2.0, help="reduced length units")
p.add_argument("--bond-length", type=float, default=0.85, help="rest bond length (centre spacing)")
p.add_argument("--bead-diameter", type=float, default=0.85, help="excluded-volume diameter (11 nm core)")
p.add_argument("--bond-k", type=float, default=45.0)
p.add_argument("--attraction", type=float, default=0.0)
p.add_argument("--attraction-range", type=float, default=1.5)
p.add_argument("--dt", type=float, default=0.002)
p.add_argument("--equilibrate", type=int, required=True, help="steps")
p.add_argument("--steps", type=int, required=True, help="recorded steps")
p.add_argument("--frame-every", type=int, default=500)
p.add_argument("--full-every", type=int, default=25000)
p.add_argument("--window", default="800:1200")
p.add_argument("--seed", type=int, default=20261125)
p.add_argument("--start", type=Path, help="start from these positions (.npy), e.g. a finished replica")
a = p.parse_args()

chromatin = dict(bp_per_bead=200, representation="nucleosome_unit", bond_length=a.bond_length, bond_k=a.bond_k,
                 diffusion=0.08, persistence_length=a.persistence, repulsion=8.0)
if a.bead_diameter != a.bond_length:
    chromatin["bead_diameter"] = a.bead_diameter
if a.attraction > 0:
    chromatin["self_attraction"] = {"strength": a.attraction, "range": a.attraction_range}
config = validated(bare_config(a.beads, seed=a.seed + a.replica, dt=a.dt, radius=a.radius,
                               name="200 bp clock calibration", **chromatin))
lo, hi = (int(v) for v in a.window.split(":"))
a.output.mkdir(parents=True, exist_ok=False)
sim = NativePolymerSimulation(config, platform="CUDA", precision="mixed",
                              noise_seed=a.seed + 7919 * a.replica + 13)
if a.start:
    sim.set_positions(np.load(a.start))
src = HERE.parents[2] / "chromatin_studio"
manifest = {"purpose": "200 bp nucleosome-unit clock calibration replica", "status": "running",
            "config": config, "replica": a.replica, "dt": a.dt, "equilibrate_steps": a.equilibrate,
            "steps": a.steps, "frame_every": a.frame_every, "full_every": a.full_every,
            "window": [lo, hi], "start": str(a.start) if a.start else "grown initial conformation",
            "backend": sim.backend_metadata,
            "source_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(src.glob("*.py"))},
            "runner_sha256": hashlib.sha256(HERE.read_bytes()).hexdigest()}


def write():
    (a.output / "manifest.json").write_text(json.dumps(manifest, indent=1, default=str))


write()
started = time.monotonic()
full = open(a.output / "full.f32", "xb")
try:
    for _ in range(a.equilibrate // a.full_every):
        sim.step(a.full_every)
        full.write(sim.positions.astype(np.float32).tobytes())
    manifest.update(equilibrated_seconds=time.monotonic() - started, recorded_from_full_frame=a.equilibrate // a.full_every)
    write()
    with open(a.output / "window.f32", "xb") as win:
        win.write(sim.positions[lo:hi].astype(np.float32).tobytes())
        per_full = a.full_every // a.frame_every
        for k in range(a.steps // a.frame_every):
            sim.step(a.frame_every)
            x = sim.positions
            if not np.isfinite(x).all():
                raise FloatingPointError("nonfinite coordinates")
            win.write(x[lo:hi].astype(np.float32).tobytes())
            if (k + 1) % per_full == 0:
                full.write(x.astype(np.float32).tobytes())
                manifest.update(completed_steps=(k + 1) * a.frame_every, elapsed_seconds=time.monotonic() - started)
                write()
    np.save(a.output / "final_positions.npy", np.asarray(sim.positions, dtype=float))
    manifest.update(status="complete", elapsed_seconds=time.monotonic() - started)
except BaseException as exc:
    manifest.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    raise
finally:
    full.close()
    write()
