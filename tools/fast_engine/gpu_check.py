#!/usr/bin/env python3
"""Check and time the OpenMM coupled engine on a GPU.

Three parts, all on the platform asked for (no fallback: if it cannot be
created the script fails and writes no passing result):

1. Forces: the device forces against the reference engine's own force routine
   at the same state, on every preset. Mixed precision evaluates forces in
   single precision, so agreement is expected to about 1e-5 relative.
2. Restart: a run continued from a checkpoint against the same run never
   stopped (identical on the Reference platform; on a GPU this reports whether
   it is identical and, if not, by how much).
3. Speed: milliseconds per step of the 1 kb working model at several reaction
   intervals, with the time spent on the device and in the host reaction step.

    python tools/fast_engine/gpu_check.py --platform CUDA --out <folder>/gpu_check.json

The system is small (about 2,000 particles; well under 1 GB of GPU memory).
The report is run data: write it outside the repository. It is a numerical
and timing check, not validation of the model, and the speed it reports holds
for this machine only.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from chromatin_studio import checkpoint                               # noqa: E402
from chromatin_studio.engine import Simulation                        # noqa: E402
from chromatin_studio.openmm_coupled import CoupledSimulation         # noqa: E402
from chromatin_studio.schema import PRESETS, checked_config, preset_config   # noqa: E402


def forces(platform, precision, device_index, presets):
    rows = []
    for name in presets:
        sim = Simulation(checked_config(preset_config(name)))
        sim.step(12 if len(sim.positions) > 1500 else 60)
        expected, energy = sim._mechanics()
        state = {"sim": sim, "reaction_interval": 1, "pending": 0, "interval_start": sim.time, "substeps": 1}
        engine = CoupledSimulation(sim.config, platform=platform, precision=precision, device_index=device_index,
                                   reaction_interval=1, _state=state)
        got, device_energy = engine.device_forces_and_energy()
        live = ~sim.pooled
        error = float(np.max(np.abs(got[live] - expected[live])) / max(1.0, float(np.max(np.abs(expected)))))
        rows.append({"preset": name, "particles": int(len(sim.positions)), "relative_force_error": error,
                     "energy_difference": float(abs(device_energy - energy))})
        print(f"forces  {name:26s} relative error {error:.2e}")
        del engine
    return rows


def restart(platform, precision, device_index, name="coarse_1kb", interval=4, first=202, second=198):
    config = checked_config(preset_config(name))
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "run.cschk"
        running = CoupledSimulation(config, platform=platform, precision=precision, device_index=device_index,
                                    reaction_interval=interval)
        running.step(first)
        checkpoint.save(running, path)
        running.step(second)
        restored = checkpoint.load(path, device_index=device_index) if device_index is not None else checkpoint.load(path)
        restored.step(second)
    difference = float(np.abs(running.positions - restored.positions).max())
    same_bonds = ([(b["a"], b["b"]) for b in running.bindings] == [(b["a"], b["b"]) for b in restored.bindings])
    row = {"preset": name, "reaction_interval": interval, "steps_before": first, "steps_after": second,
           "max_position_difference": difference, "identical": bool(difference == 0.0 and same_bonds),
           "same_bonds": bool(same_bonds)}
    print(f"restart {name}: identical {row['identical']} (largest position difference {difference:.2e})")
    return row


def speed(platform, precision, device_index, name, intervals, steps, link_groups):
    rows = []
    config = checked_config(preset_config(name))
    for groups in link_groups:
        for interval in intervals:
            engine = CoupledSimulation(config, platform=platform, precision=precision, device_index=device_index,
                                       reaction_interval=interval, link_groups=groups)
            engine.step(max(interval, 200 - 200 % interval))                       # warm up
            spent = {"device": 0.0, "host": 0.0}
            advance, react = engine._advance, engine.reference.advance_reactions

            def timed_advance(count, advance=advance, spent=spent):
                started = time.perf_counter()
                advance(count)
                engine.context.getState(getEnergy=False)                            # wait for the device
                spent["device"] += time.perf_counter() - started

            def timed_react(dt, react=react, spent=spent):
                started = time.perf_counter()
                react(dt)
                spent["host"] += time.perf_counter() - started

            engine._advance = timed_advance
            engine.reference.advance_reactions = timed_react
            count = steps - steps % interval
            started = time.perf_counter()
            engine.step(count)
            total = time.perf_counter() - started
            row = {"preset": name, "reaction_interval": interval, "link_interaction_group": bool(groups),
                   "steps": count, "ms_per_step": 1e3 * total / count,
                   "device_ms_per_step": 1e3 * spent["device"] / count,
                   "reaction_ms_per_reaction_step": 1e3 * spent["host"] / (count / interval),
                   "other_host_ms_per_step": 1e3 * (total - spent["device"] - spent["host"]) / count,
                   "substeps": int(engine.substeps), "bonds": len(engine.bindings)}
            rows.append(row)
            print(f"speed   {name} interval {interval:3d} link group {groups!s:5s}: {row['ms_per_step']:.3f} ms/step "
                  f"(device {row['device_ms_per_step']:.3f}, reactions {row['reaction_ms_per_reaction_step']:.2f} per call)")
            del engine
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--platform", default="CUDA")
    parser.add_argument("--precision", default="mixed")
    parser.add_argument("--device-index", type=int, default=None)
    parser.add_argument("--preset", default="coarse_1kb")
    parser.add_argument("--intervals", type=int, nargs="+", default=[1, 4, 16, 64])
    parser.add_argument("--steps", type=int, default=3200)
    parser.add_argument("--skip", nargs="*", default=[], choices=("forces", "restart", "speed"))
    parser.add_argument("--out", required=True, help="report file (outside the repository)")
    arguments = parser.parse_args(argv)
    probe = CoupledSimulation(checked_config(preset_config("extrusion")), platform=arguments.platform,
                              precision=arguments.precision, device_index=arguments.device_index)
    backend = dict(probe.backend_metadata)
    del probe
    print(f"platform {backend['platform']}, device {backend.get('device_name')}, precision {backend.get('precision')}")
    report = {"backend": backend, "source_sha256": checkpoint.source_hash(),
              "evidence_level": "numerical and timing check on this machine"}
    args = (arguments.platform, arguments.precision, arguments.device_index)
    if "forces" not in arguments.skip:
        report["forces"] = forces(*args, [entry["id"] for entry in PRESETS])
        report["largest_force_error"] = max(row["relative_force_error"] for row in report["forces"])
    if "restart" not in arguments.skip:
        report["restart"] = restart(*args)
    if "speed" not in arguments.skip:
        report["speed"] = speed(*args, arguments.preset, arguments.intervals, arguments.steps, (False, True))
    Path(arguments.out).parent.mkdir(parents=True, exist_ok=True)
    Path(arguments.out).write_text(json.dumps(report, indent=1, sort_keys=True, default=str))
    print(f"report written to {arguments.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
