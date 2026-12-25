"""Step-for-step comparison of the compiled engine with the NumPy engine on the same random numbers.

The compiled engine normally draws its motion noise from its own generator, so its
trajectory differs from the NumPy engine's and only statistics can be compared
(``equivalence.py``). Here it is given the model's generator instead
(``CompiledSimulation(..., reaction_interval=1, reference_stream=True)``). Both
engines then consume the same random numbers in the same order, and the complete
state can be compared after every step:

- every discrete quantity (bonds, marks, nucleosomes, cohesin, tethers, gene and
  RNA states, pools, event records, counters, the generator itself) must be equal;
- every real number (positions, times) must agree within ``--tolerance``.

Rounding differs between the two engines (about 1e-16 per operation). In a dense
droplet that difference grows exponentially with time, as it does between two
runs of any chaotic system, and the two runs then stop being comparable. The
comparison therefore ends at the first step at which a position differs by more
than the tolerance, and the report says for how many steps the two engines were
compared. ``--control`` measures the same horizon for the NumPy engine against
itself, started with every coordinate moved by one unit in the last place: if
the compiled engine stays with the reference as long as the reference stays with
itself, the divergence is a property of the model and not of the engine.

This is a test of the implementation at a reaction interval of 1. It says nothing
about a larger reaction interval, which is a numerical parameter, and nothing about
the OpenMM engine, which has its own integrator and noise.

    python tools/fast_engine/shadow.py --all --steps 2000 --out <file outside the repository>

Exit status 1 when anything differs while the positions still agree within the
tolerance. A discrete decision can in principle flip when a distance lies within
rounding of a threshold; the report gives the step and the first differing
quantity.
"""

from __future__ import annotations

import argparse
import collections
import json
import math
import multiprocessing
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from chromatin_studio.schema import PRESETS, checked_config, preset_config  # noqa: E402

# Not part of the model state: labels, the engine object and caches keyed by object identity.
TRACE = {10, 25, 50, 100, 150, 200, 300, 400, 500, 600, 700, 800, 900}
SKIP = {"rng", "engine", "run_id", "dynamics", "backend_metadata", "config", "last_substeps", "_stall_checks", "warnings"}


def state_differences(left, right, tolerance, path="state", found=None, limit=5, seen=None):
    """Paths at which two engine states differ: exact for discrete values, ``tolerance`` for real numbers."""
    found = [] if found is None else found
    seen = set() if seen is None else seen
    if len(found) >= limit:
        return found
    if isinstance(left, np.ndarray) or isinstance(right, np.ndarray):
        a, b = np.asarray(left), np.asarray(right)
        if a.shape != b.shape or a.dtype != b.dtype:
            found.append(f"{path}: shape or type {a.shape} {a.dtype} / {b.shape} {b.dtype}")
        elif a.dtype.kind == "f":
            if a.size and math.isfinite(tolerance) and not np.allclose(a, b, rtol=tolerance, atol=tolerance, equal_nan=True):
                found.append(f"{path}: real values differ by up to {float(np.nanmax(np.abs(a - b))):.3g}")
        elif not np.array_equal(a, b):
            found.append(f"{path}: {int(np.count_nonzero(a != b))} of {a.size} entries differ")
    elif isinstance(left, dict) and isinstance(right, dict):
        if set(left) != set(right):
            found.append(f"{path}: keys differ")
        else:
            for key in left:
                state_differences(left[key], right[key], tolerance, f"{path}.{key}", found, limit, seen)
    elif isinstance(left, (list, tuple, collections.deque)) and isinstance(right, (list, tuple, collections.deque)):
        if len(left) != len(right):
            found.append(f"{path}: length {len(left)} / {len(right)}")
        else:
            for index, (a, b) in enumerate(zip(left, right)):
                state_differences(a, b, tolerance, f"{path}[{index}]", found, limit, seen)
    elif isinstance(left, (set, frozenset)) and isinstance(right, (set, frozenset)):
        if left != right:
            found.append(f"{path}: sets differ")
    elif isinstance(left, bool) or isinstance(right, bool) or isinstance(left, (str, bytes, type(None))):
        if left != right or type(left) is not type(right):
            found.append(f"{path}: {left!r} / {right!r}")
    elif isinstance(left, (float, np.floating)) or isinstance(right, (float, np.floating)):
        a, b = float(left), float(right)
        if not (a == b or (math.isnan(a) and math.isnan(b)) or abs(a - b) <= tolerance * (1 + max(abs(a), abs(b)))):
            found.append(f"{path}: {a!r} / {b!r}")
    elif isinstance(left, (int, np.integer)):
        if int(left) != int(right):
            found.append(f"{path}: {left!r} / {right!r}")
    elif hasattr(left, "__dict__") and type(left) is type(right):
        if id(left) in seen:        # an object that refers back to the simulation
            return found
        seen.add(id(left))
        state_differences({k: v for k, v in vars(left).items() if k not in SKIP and not callable(v)},
                          {k: v for k, v in vars(right).items() if k not in SKIP and not callable(v)},
                          tolerance, path, found, limit, seen)
    elif left != right:
        found.append(f"{path}: {left!r} / {right!r}")
    return found


def compare(reference, shadow, tolerance):
    """Differences between a ``Simulation`` and the reference state of a compiled run."""
    found = state_differences(reference, shadow, tolerance)
    if reference.rng.bit_generator.state != shadow.rng.bit_generator.state:
        found.append("the random generators are in different states (a different number of draws)")
    if len(reference._stall_checks) != len(shadow._stall_checks):
        found.append("state._stall_checks: different numbers of barrier outcomes")
    return found


def activity(sim):
    """What happened in a run, so a reader can see which processes the comparison exercised."""
    out = {"genomic_events": int(sim.genomic_event_count), "bonds_now": len(sim.bindings),
           "protein_links_now": sum(1 for bond in sim.bindings if bond["kind"] != "chromatin"),
           "pooled_now": int(sim.pooled.sum()),
           "marked_sites_now": {key: int(flags.sum()) for key, flags in sim.marks.items()}}
    kinds = collections.Counter(event["type"] for event in sim.genomic_events)
    out["retained_event_types"] = dict(sorted(kinds.items()))
    if sim.genes:
        out["genes_on_now"] = int(sum(bool(gene.get("on")) for gene in sim.genes))
        out["transcripts_initiated"] = int(sum(int(gene.get("initiated", 0)) for gene in sim.genes))
        out["transcripts_completed"] = int(sum(int(gene.get("completed", 0)) for gene in sim.genes))
    if sim.nucleosomes_enabled:
        out["nucleosome_counters"] = {key: int(value) for key, value in sim.nucleosome_counters.items()
                                      if isinstance(value, (int, np.integer))}
    if sim.cohesin:
        out["cohesin"] = len(sim.cohesin)
    if sim.tethers:
        out["tethers_attached"] = int(sum(1 for tether in sim.tethers if tether.get("bead") is not None))
    return out


def shadow_run(task):
    """Run one model on both engines; returns a report dictionary."""
    name, config, steps, tolerance, every, control = task
    from chromatin_studio.compiled import CompiledSimulation
    from chromatin_studio.engine import Simulation

    config = checked_config(config)
    reference = Simulation(config)
    if control:
        # The reference against itself, every coordinate moved by one unit in the last place.
        run = shadow = Simulation(config)
        shadow.positions[:] = np.nextafter(shadow.positions, np.inf)
    else:
        run = CompiledSimulation(config, reaction_interval=1, reference_stream=True)
        shadow = run.reference
    started = time.time()
    within, first, found, ons, switched, drifted, previous = 0.0, None, [], None, 0, None, 0.0
    trace = []      # largest position difference at a few steps: shows how fast rounding grows
    for step in range(1, steps + 1):
        reference.step(1)
        run.step(1)
        deviation = float(np.max(np.abs(reference.positions - shadow.positions)))
        if deviation <= tolerance:
            within = max(within, deviation)
        if step in TRACE or step % 1000 == 0:
            trace.append((step, deviation))
        if reference.genes:
            now = tuple(bool(gene.get("on")) for gene in reference.genes)
            switched += 0 if ons is None else sum(a != b for a, b in zip(ons, now))
            ons = now
        if not deviation <= tolerance:
            if previous * 1000 < tolerance:
                # A jump, not the gradual growth of rounding: something differed in the last step.
                found = compare(reference, shadow, math.inf) or [f"state.positions: jumped apart by {deviation:.3g}"]
                first = step
            else:
                # Rounding has grown past the tolerance: the two runs are no longer comparable.
                drifted = step
            break
        previous = deviation
        if step % every == 0 or step == steps:
            found = compare(reference, shadow, tolerance)
            if found:
                first = step
                break
    compared = step if drifted is None else drifted - 1
    if every > 1 and drifted is not None:
        found = found or []          # states between two complete comparisons were not examined
    report = {"model": name, "control": bool(control), "steps_requested": steps, "steps_compared": compared,
              "identical": first is None, "comparable_for_all_steps": drifted is None,
              "largest_position_difference_compared": within, "first_difference_step": first, "differences": found,
              "position_difference_at_step": trace, "particles": int(len(reference.positions)), "substeps": int(reference.last_substeps),
              "activity": activity(reference), "gene_switches": int(switched),
              "seconds": round(time.time() - started, 1)}
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--preset", nargs="+", default=["coarse_1kb"])
    parser.add_argument("--all", action="store_true", help="every preset")
    parser.add_argument("--config", nargs="+", default=[], help="model configuration JSON files (in addition)")
    parser.add_argument("--steps", type=int, default=500)
    parser.add_argument("--tolerance", type=float, default=1e-9,
                        help="largest accepted difference of a real number (absolute and relative)")
    parser.add_argument("--check-every", type=int, default=1, help="compare the complete state every this many steps")
    parser.add_argument("--control", action="store_true",
                        help="compare the NumPy engine with itself after a one-unit-in-the-last-place change")
    parser.add_argument("--model", nargs="+", default=[], help="validation models from tools/fast_engine/models (in addition)")
    parser.add_argument("--only-models", action="store_true", help="skip the presets")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--out", default=None, help="write the report here (outside the repository)")
    arguments = parser.parse_args(argv)
    names = [entry["id"] for entry in PRESETS] if arguments.all else list(arguments.preset)
    if arguments.only_models:
        names = []
    tasks = [(name, preset_config(name), arguments.steps, arguments.tolerance, arguments.check_every, arguments.control)
             for name in names]
    models = Path(__file__).resolve().parent / "models"
    for path in [str(models / f"{name}.json") for name in arguments.model] + list(arguments.config):
        tasks.append((Path(path).stem, json.loads(Path(path).read_text()), arguments.steps, arguments.tolerance,
                      arguments.check_every, arguments.control))
    reports = []
    with multiprocessing.get_context("spawn").Pool(arguments.workers) as pool:
        for report in pool.imap_unordered(shadow_run, tasks):
            reports.append(report)
            act = report["activity"]
            notes = [f"{act['genomic_events']} recorded events"]
            if "transcripts_initiated" in act:
                notes.append(f"{report['gene_switches']} gene switches, {act['transcripts_initiated']} transcripts started")
            if act["pooled_now"]:
                notes.append(f"{act['pooled_now']} pooled particles")
            verdict = ("identical" if report["identical"] else
                       f"DIFFERENT at step {report['first_difference_step']}: {report['differences'][0]}")
            if report["identical"] and not report["comparable_for_all_steps"]:
                verdict = (f"identical for {report['steps_compared']} steps, then rounding grew past the tolerance "
                           f"and the comparison ended")
            print(f"{report['model']:28s} {report['steps_compared']:6d} steps  largest position difference "
                  f"{report['largest_position_difference_compared']:.1e}  {verdict}  ({'; '.join(notes)})", flush=True)
    reports.sort(key=lambda report: report["model"])
    failed = [report["model"] for report in reports if not report["identical"]]
    drift = [report["model"] for report in reports if report["identical"] and not report["comparable_for_all_steps"]]
    what = "NumPy engine against itself after a one-unit-in-the-last-place change" if arguments.control else "compiled engine against the NumPy engine"
    print(f"{what}: {len(reports) - len(failed)} of {len(reports)} models identical in every discrete quantity and within "
          f"{arguments.tolerance:g} in every real number for as long as they were compared"
          + (f"; different: {', '.join(failed)}" if failed else "")
          + (f"; comparison ended early by rounding growth in: {', '.join(drift)}" if drift else ""))
    if arguments.out:
        Path(arguments.out).parent.mkdir(parents=True, exist_ok=True)
        Path(arguments.out).write_text(json.dumps(
            {"tolerance": arguments.tolerance, "steps": arguments.steps, "check_every": arguments.check_every,
             "control": bool(arguments.control),
             "reports": reports, "identical": not failed,
             "evidence_level": "numerical check of one implementation against another, same random numbers, "
                               "reaction interval 1"}, indent=1, sort_keys=True))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
