"""One bare chain that fills the whole sphere of the Sox2 ``production`` model: the reference for its surroundings.

    python whole_sphere_chain.py --output <folder> [--seed 1] [--units 300000] [--particles N] [--shells 10]

The ``production`` scale puts a 2,500-bead chain among inert filler in a sphere of 13,000
particles. Filler is meant to stand in for more chain, so the direct test of a kind of
filler is the same sphere filled by chain alone: this driver runs the study's bare model
with the filler removed and the chain lengthened to all 13,000 beads (same mechanics,
sphere, time step, engine and reaction interval; no cohesin, no proteins), and records the
mean square distance along the chain at the study's separations. Compare with the study's
bare replicas using ``distance_table.py``.

Resumable: an exact engine checkpoint (``state.cschk``) and the series (``series.npz``) are
written every ``--save-minutes``; the same command continues, also with a larger
``--units``. Both files are written under another name and renamed, so an interrupted
write leaves the last good file; the series is written first and cut back to the
checkpoint when a run continues. A second process on the same folder is refused while the first one lives (the study's replica claim).

``--particles`` fills a sphere of another size than the scale's (the check of a larger
sphere). ``--shells N`` also records the distances by where in the sphere the pair sits
(``sox2_locus.shell_sums``: N shells of equal volume, by the pair's middle bead), in blocks
of ``--shell-block`` samples: a wall shortens the pairs next to it, and the inner shells
hold the value without one.

Each sample is one average over all pairs of the chain at that separation, so one run
holds 5.2 times the pairs of a 2,500-bead replica. The chain is not equilibrated at the
start: leave out the first part when reading (``distance_table.py --skip-units``).

Nothing here is a result of the study; it is a companion run for a check of the model's
surroundings, and carries the sampling label of whatever comparison uses it.
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from chromatin_studio import checkpoint  # noqa: E402
from chromatin_studio.compiled import CompiledSimulation  # noqa: E402
from chromatin_studio.components import runner, sox2_locus as study  # noqa: E402
from chromatin_studio.schema import checked_config  # noqa: E402
from chromatin_studio.surroundings import FILLER_ID, filler_count  # noqa: E402


def whole_sphere_config(params, seed):
    """The study's bare configuration with every particle of the sphere a bead of the one chain."""
    config = study.build_config(params, {"id": "bare", **study.CASES["bare"]}, seed)
    config["chromatin"]["beads"] = int(config["chromatin"]["beads"]) + filler_count(config)
    config["proteins"] = [p for p in config.get("proteins", []) if p.get("id") != FILLER_ID]
    return checked_config(config)


def replace(path, write):
    """Write through a scratch file next to ``path`` and rename it into place."""
    scratch = path.with_name(f"{path.stem}.writing-{os.getpid()}{path.suffix}")
    write(scratch)
    os.replace(scratch, path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--units", type=float, default=300000.0, help="run to this time (time units)")
    parser.add_argument("--save-minutes", type=float, default=20.0)
    parser.add_argument("--scale", default="production")
    parser.add_argument("--particles", type=int, default=None, help="beads in the sphere (default: the scale's surroundings)")
    parser.add_argument("--shells", type=int, default=0, help="also record distances by radial shell of the pair's middle bead")
    parser.add_argument("--shell-block", type=int, default=100, help="samples per block of the record by shell")
    args = parser.parse_args(argv)

    params = runner.parameters("sox2_locus", args.scale)
    if args.particles:
        params["surroundings_particles"] = int(args.particles)
    if not params.get("surroundings_particles"):
        raise SystemExit(f"Scale '{args.scale}' has no surroundings, so there is no sphere to fill.")
    config = whole_sphere_config(params, args.seed)
    dt = float(config["simulation"]["dt"])
    every = int(round(float(params["sample_units"]) / dt))
    steps = int(round(args.units / dt))
    args.output.mkdir(parents=True, exist_ok=True)
    state, series = args.output / "state.cschk", args.output / "series.npz"
    facts = {"model": "one bare chain filling the sphere of the sox2_locus production model", "scale": args.scale,
             "beads": int(config["chromatin"]["beads"]), "confinement_radius": float(config["simulation"]["confinement_radius"]),
             "dt": dt, "engine": "compiled", "reaction_interval": int(params["reaction_interval"]), "seed": args.seed,
             "sample_units": every * dt, "separations": list(study.R2_SEPARATIONS)}
    if args.shells:              # only then, so that a folder written before the option existed still continues
        facts.update({"shells": int(args.shells), "shell_block": int(args.shell_block), "contact_radius": float(params["cutoffs"][0])})
    claim = study.claim_replica(args.output, "state", args.save_minutes)       # never two processes on one folder
    try:
        _run(args, params, config, facts, state, series, every, steps, dt)
    finally:
        study.release_replica(claim)


def _run(args, params, config, facts, state, series, every, steps, dt):
    times, rows = [], []
    shells, size = int(args.shells), int(args.shell_block)
    blocks = np.zeros((0, len(study.R2_SEPARATIONS), max(shells, 1), 3))      # finished blocks of the record by shell
    current = np.zeros(blocks.shape[1:])
    if state.exists():
        run = checkpoint.load(state)
        recorded = json.loads((args.output / "run.json").read_text(encoding="utf-8"))
        if {k: recorded.get(k) for k in facts} != facts or ("shells" in recorded) != bool(shells):
            raise SystemExit(f"{args.output} holds a different run ({recorded}); use another folder.")
        with np.load(series) as data:
            times, rows = list(data["time"]), [list(row) for row in data["r2"]]
            if shells:
                blocks, current = data["shell_blocks"], data["shell_current"]
        # The series is written before the checkpoint, so after an interruption between the two it can be
        # ahead of the checkpoint: drop the samples the continued run will take again.
        keep = sum(1 for moment in times if moment <= run._sim.time + 0.5 * every * dt)
        if shells and keep < len(times):
            # Block k holds samples k * size to (k + 1) * size - 1. Keep the blocks that end before the cut; the
            # open block cannot be cut back, so it starts again (each block carries its own number of pairs).
            blocks, current = blocks[:keep // size], np.zeros_like(current)
        times, rows = times[:keep], rows[:keep]
        if not times or abs(times[-1] - run._sim.time) > 0.5 * every * dt:
            raise SystemExit("The series ends before the checkpoint; restore both files from one save.")
    else:
        if series.exists():
            raise SystemExit(f"{series} exists without a checkpoint; use an empty folder.")
        run = CompiledSimulation(config, reaction_interval=int(params["reaction_interval"]))
        (args.output / "run.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")
    sim = run._sim
    n = sim.n_chromatin
    print(f"whole-sphere chain: {n} beads, radius {facts['confinement_radius']}, seed {args.seed}, "
          f"at {sim.time:.0f} of {args.units:.0f} time units", flush=True)

    def save():
        extra = {"shell_blocks": blocks, "shell_current": current, "shell_block": np.int64(size),
                 "sphere_radius": np.float64(facts["confinement_radius"])} if shells else {}
        replace(series, lambda path: np.savez(path, time=np.asarray(times), r2=np.asarray(rows),
                                              separations=np.asarray(study.R2_SEPARATIONS), **extra))
        checkpoint.save(run, state)          # writes under another name and renames by itself
        os.utime(state.with_suffix(".lock"))  # renew the claim on this folder

    last = began = time.time()
    first = sim.step_count
    while sim.step_count + every <= steps:
        run.step(every)
        x = np.asarray(sim.positions)[:n]
        rows.append([float(np.mean(np.sum((x[s:] - x[:-s]) ** 2, axis=1))) for s in study.R2_SEPARATIONS])
        times.append(float(sim.time))
        if shells:
            current += study.shell_sums(x, study.R2_SEPARATIONS, facts["confinement_radius"], shells, facts["contact_radius"])
            if len(times) % size == 0:
                blocks, current = np.concatenate([blocks, current[None]]), np.zeros_like(current)
        if time.time() - last > 60.0 * args.save_minutes:
            save()
            last = time.time()
            rate = (sim.step_count - first) / (last - began)
            print(f"  saved at {sim.time:.0f} time units, {rate:.0f} steps per second", flush=True)
    save()
    print(f"done: {sim.time:.0f} time units", flush=True)


if __name__ == "__main__":
    main()
