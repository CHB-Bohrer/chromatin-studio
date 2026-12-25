"""Long runs with exact restart: ``python -m chromatin_studio.longrun``.

Runs one model for a requested number of steps, writing a bounded summary
line every ``--sample-every`` steps and an exact checkpoint
(chromatin_studio.checkpoint) every ``--checkpoint-minutes`` of wall time and
at the end. Started again with the same ``--out`` folder it continues from
the last checkpoint, and the continued run is the run that would have
happened without the interruption (same source, libraries and machine).

Engines: ``compiled`` (default; CPU, needs numba), ``openmm-coupled`` (GPU or
CPU, needs OpenMM) and ``numpy`` (the reference engine). The fast engines
take ``--reaction-interval``, the number of mechanics steps between reaction
steps; see docs/FAST_ENGINES.md for how to choose and check it.

The output folder is run data: keep it outside the repository (a folder under
the ``runs_dir`` or ``local_scratch`` keys of local_paths.yaml).

Durations are in steps or reduced time. ``--hours`` converts with the
provisional polymer clock of the model's resolution, which is not an accepted
calibration (docs/PROJECT_STATUS.md) and converts polymer time only.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import signal
import time
from pathlib import Path

import numpy as np

from . import checkpoint
from .schema import checked_config, preset_config

CHECKPOINT = "checkpoint.cschk"
PREVIOUS = "checkpoint.previous.cschk"
SAMPLES = "samples.jsonl"
RUN = "run.json"


def summary(simulation):
    """A small, read-only description of the present state (no random numbers drawn)."""
    sim = getattr(simulation, "reference", simulation)
    n = sim.n_chromatin
    chromatin = sim.positions[:n]
    centred = chromatin - chromatin.mean(axis=0)
    out = {"step": int(sim.step_count), "time": float(sim.time),
           "radius_of_gyration": float(math.sqrt(np.einsum("ij,ij->", centred, centred) / n)),
           "bond_length": float(np.linalg.norm(np.diff(chromatin, axis=0), axis=1).mean()) if n > 1 else 0.0}
    bound = {key: 0 for key in sim.species}
    protein_links = 0
    for bond in sim.bindings:
        if bond["kind"] == "chromatin":
            bound[sim._particle_info[bond["b"]]["species"]] += 1
        else:
            protein_links += 1
    out["chromatin_bonds"] = bound
    out["protein_links"] = protein_links
    out["largest_cluster"] = int(sim._largest_cluster()) if sim.molecules else 0
    out["pooled_particles"] = int(sim.pooled.sum())
    out["marks"] = {key: float(flags.mean()) for key, flags in sim.marks.items()}
    if sim.nucleosomes_enabled:
        out["nucleosome_occupancy"] = float(sim.nucleosome_occupied.mean())
    if sim.cohesin:
        out["cohesin"] = len(sim.cohesin)
        out["loop_size"] = float(np.mean([abs(pair[1] - pair[0]) for pair in sim.cohesin]))
    if sim.genes:
        out["genes_on"] = int(sum(bool(gene.get("on")) for gene in sim.genes))
    return out


def make_simulation(config, engine="compiled", *, reaction_interval=None, platform=None, device_index=None,
                    precision="mixed"):
    """Build a simulation on the named engine."""
    if engine == "numpy":
        from .engine import Simulation

        return Simulation(config)
    if engine == "compiled":
        from .compiled import CompiledSimulation

        return CompiledSimulation(config, reaction_interval=reaction_interval)
    if engine == "openmm-coupled":
        from .openmm_coupled import CoupledSimulation

        return CoupledSimulation(config, platform=platform or "CUDA", device_index=device_index, precision=precision,
                                 reaction_interval=reaction_interval)
    raise ValueError(f"Unknown engine {engine!r}; use compiled, openmm-coupled or numpy.")


def _trim_samples(path, step):
    """Drop summary lines written after the checkpoint being continued."""
    if not path.exists():
        return
    kept = []
    for line in path.read_text().splitlines():
        try:
            if json.loads(line)["step"] <= step:
                kept.append(line)
        except (ValueError, KeyError):
            continue
    scratch = path.with_name(path.name + ".writing")
    scratch.write_text("".join(line + "\n" for line in kept))
    os.replace(scratch, path)


def _write_json(path, data):
    scratch = path.with_name(path.name + ".writing")
    scratch.write_text(json.dumps(data, indent=1, sort_keys=True))
    os.replace(scratch, path)


def run(config, out, *, steps, engine="compiled", reaction_interval=None, sample_every=None, checkpoint_minutes=10.0,
        allow_changed=False, platform=None, device_index=None, precision="mixed", max_wall_hours=None, report=print):
    """Run (or continue) the model in ``out`` until ``steps`` model steps; returns the simulation.

    ``steps`` is the total for the run, not an increment. Stops early, with a
    checkpoint, on Ctrl-C / SIGTERM or after ``max_wall_hours``.
    """
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    target = int(steps)
    resumed = (out / CHECKPOINT).exists()
    if resumed:
        options = {"device_index": device_index} if engine == "openmm-coupled" and device_index is not None else {}
        simulation = checkpoint.load(out / CHECKPOINT, allow_changed=allow_changed, **options)
        header = checkpoint.read_header(out / CHECKPOINT)
        if header["engine"] != engine:
            raise checkpoint.CheckpointError(f"{out} holds a {header['engine']} run; it cannot continue as {engine}.")
        if header["config_sha256"] != checkpoint.config_hash(checked_config(config)):
            raise checkpoint.CheckpointError(f"{out} holds a run of a different model configuration.")
        if reaction_interval is not None and int(reaction_interval) != int(header.get("reaction_interval", 1)):
            raise checkpoint.CheckpointError(
                f"{out} holds a run with reaction interval {header.get('reaction_interval', 1)}; "
                f"it cannot continue with {reaction_interval}.")
    else:
        simulation = make_simulation(checked_config(config), engine, reaction_interval=reaction_interval,
                                     platform=platform, device_index=device_index, precision=precision)
    sim = getattr(simulation, "reference", simulation)
    interval = int(getattr(simulation, "reaction_interval", 1))
    chunk = int(sample_every) if sample_every else max(interval, int(round(1.0 / sim.dt)))
    chunk = max(interval, chunk - chunk % interval)          # whole reaction intervals, so chunks do not change the run
    _trim_samples(out / SAMPLES, sim.step_count)
    record = {"model": sim.config.get("name"), "engine": engine, "reaction_interval_steps": interval,
              "dt": float(sim.dt), "target_steps": target, "sample_every_steps": chunk,
              "backend": getattr(sim, "backend_metadata", None), "source_sha256": checkpoint.source_hash(),
              "config_sha256": checkpoint.config_hash(sim.config), "config": sim.config,
              "resumed_at_steps": [], "continued_with_changes": []}
    if resumed and (out / RUN).exists():
        try:
            earlier = json.loads((out / RUN).read_text())
            record["resumed_at_steps"] = list(earlier.get("resumed_at_steps", []))
            record["continued_with_changes"] = list(earlier.get("continued_with_changes", []))
        except ValueError:
            pass
    if resumed:
        record["resumed_at_steps"].append(int(sim.step_count))
        if getattr(sim, "checkpoint_differences", None):
            record["continued_with_changes"].append({"step": int(sim.step_count),
                                                     "differences": sim.checkpoint_differences})
    stop = {"requested": False}
    previous = {}

    def request_stop(signum, frame):
        stop["requested"] = True

    for name in ("SIGINT", "SIGTERM"):
        try:
            previous[name] = signal.signal(getattr(signal, name), request_stop)
        except (ValueError, AttributeError, OSError):       # not the main thread, or not on this system
            pass

    def save():
        if (out / CHECKPOINT).exists():
            os.replace(out / CHECKPOINT, out / PREVIOUS)
        checkpoint.save(simulation, out / CHECKPOINT)

    started = time.time()
    last_save = started
    start_step = int(sim.step_count)
    try:
        with open(out / SAMPLES, "a") as samples:
            if not resumed:
                samples.write(json.dumps(summary(simulation)) + "\n")
            while sim.step_count < target and not stop["requested"]:
                simulation.step(min(chunk, target - sim.step_count))
                line = summary(simulation)
                line["wall_seconds"] = round(time.time() - started, 3)
                samples.write(json.dumps(line) + "\n")
                samples.flush()
                now = time.time()
                if now - last_save >= 60.0 * float(checkpoint_minutes):
                    save()
                    last_save = now
                    done = sim.step_count - start_step
                    rate = (now - started) / max(done, 1)
                    report(f"step {sim.step_count} of {target}; {1e3 * rate:.3f} ms per step; "
                           f"about {(target - sim.step_count) * rate / 3600:.1f} h left")
                if max_wall_hours is not None and now - started >= 3600.0 * float(max_wall_hours):
                    stop["requested"] = True
        save()
    finally:
        for name, handler in previous.items():
            signal.signal(getattr(signal, name), handler)
    elapsed = time.time() - started
    record.update(steps_done=int(sim.step_count), time_done=float(sim.time), finished=bool(sim.step_count >= target),
                  last_session={"steps": int(sim.step_count - start_step), "wall_seconds": round(elapsed, 2),
                                "ms_per_step": round(1e3 * elapsed / max(sim.step_count - start_step, 1), 4)})
    _write_json(out / RUN, record)
    report(f"{'Finished' if record['finished'] else 'Stopped'} at step {sim.step_count} of {target} "
           f"(time {sim.time:.4g}); checkpoint in {out / CHECKPOINT}")
    return simulation


def _steps_from(arguments, config):
    dt = float(config["simulation"]["dt"])
    given = [value is not None for value in (arguments.steps, arguments.time, arguments.hours)]
    if sum(given) != 1:
        raise SystemExit("Give exactly one of --steps, --time (reduced units) or --hours.")
    if arguments.steps is not None:
        return int(arguments.steps), None
    if arguments.time is not None:
        return int(math.ceil(arguments.time / dt)), None
    from .components.core import clock_for

    clock = clock_for(int(config["chromatin"]["bp_per_bead"]))
    seconds = float(arguments.seconds_per_unit) if arguments.seconds_per_unit else float(clock["time_s_per_unit"])
    steps = int(math.ceil(arguments.hours * 3600.0 / seconds / dt))
    note = (f"{arguments.hours} h = {steps} steps at {1e3 * seconds:.3g} ms per time unit"
            + ("" if arguments.seconds_per_unit else
               f" (provisional polymer clock, status {clock.get('status', 'provisional')}; not an accepted calibration)"))
    return steps, note


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    model = parser.add_mutually_exclusive_group()
    model.add_argument("--preset", default=None, help="preset id (default coarse_1kb)")
    model.add_argument("--config", default=None, help="model configuration JSON file")
    parser.add_argument("--out", required=True, help="run folder (outside the repository); continues if it holds a checkpoint")
    parser.add_argument("--engine", default="compiled", choices=("compiled", "openmm-coupled", "numpy"))
    parser.add_argument("--steps", type=int, default=None, help="total model steps")
    parser.add_argument("--time", type=float, default=None, help="total reduced time")
    parser.add_argument("--hours", type=float, default=None, help="total time in hours by the provisional polymer clock")
    parser.add_argument("--seconds-per-unit", type=float, default=None, help="clock to use with --hours instead")
    parser.add_argument("--seed", type=int, default=None, help="replace the model seed (new runs only)")
    parser.add_argument("--reaction-interval", type=int, default=None,
                        help="mechanics steps per reaction step (fast engines; default: suggested from the rates)")
    parser.add_argument("--sample-every", type=int, default=None, help="steps between summary lines (default: one time unit)")
    parser.add_argument("--checkpoint-minutes", type=float, default=10.0)
    parser.add_argument("--max-wall-hours", type=float, default=None, help="stop with a checkpoint after this long")
    parser.add_argument("--allow-changed", action="store_true",
                        help="continue a checkpoint written by different source or libraries (not the identical run)")
    parser.add_argument("--platform", default=None, help="OpenMM platform for openmm-coupled (default CUDA)")
    parser.add_argument("--device-index", type=int, default=None)
    parser.add_argument("--precision", default="mixed")
    arguments = parser.parse_args(argv)
    if arguments.config:
        config = json.loads(Path(arguments.config).read_text())
    else:
        config = preset_config(arguments.preset or "coarse_1kb")
    if arguments.seed is not None:
        config["seed"] = int(arguments.seed)
    config = checked_config(config)
    steps, note = _steps_from(arguments, config)
    if note:
        print(note)
    run(config, arguments.out, steps=steps, engine=arguments.engine, reaction_interval=arguments.reaction_interval,
        sample_every=arguments.sample_every, checkpoint_minutes=arguments.checkpoint_minutes,
        allow_changed=arguments.allow_changed, platform=arguments.platform, device_index=arguments.device_index,
        precision=arguments.precision, max_wall_hours=arguments.max_wall_hours)


if __name__ == "__main__":
    main()
