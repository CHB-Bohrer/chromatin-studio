"""Do the engines agree on the slow observables? A long, resumable, self-grading comparison.

The quick comparisons (equivalence.py) run for tens of time units. That tests
what changes in that time: bound proteins, mobility, binding and switching
events. Loop size and chain conformation do not change in that time (an
extruder of the 1 kb model stays on the chain for 7,500 time units), so a
short run cannot tell two engines apart on them. This tool runs each engine
for many extruder lifetimes and grades the comparison against the
research-grade standard (chromatin_studio.sampling):

  * burn-in of 5 and production of 10 relaxation times per replica, where the
    relaxation time is the extruder lifetime the model fixes (1 / off_rate);
  * 8 replicas per engine, each with its own seed, alternating two kinds of
    starting conformation (the model's own start and a chain laid out in
    separate territories);
  * second half against first half, the two kinds of start against each
    other, and split R-hat, for every engine;
  * every "within 2 standard errors" uses the limit of the standard itself
    (``sampling.z_limit``): the level shared among the tested observables and,
    since the errors come from a few replicas, Student's t for the degrees of
    freedom of that comparison (standard version 1.2). The tool has no limit
    of its own;
  * chain observables at a genomic separation are graded only up to the
    separation whose measured relaxation time (1/e of the separation-vector
    autocorrelation) fits 5 times into the burn-in and 10 times into the
    production; beyond it they are printed and marked as not tested;
  * the standard error of each difference must be at most half the allowed
    deviation (default 10% of the reference mean), otherwise the comparison
    is preliminary for want of precision, whatever the difference.

Each replica writes an exact checkpoint every few minutes, so a run that is
stopped (Ctrl-C, a closed session, a GPU that reached its temperature limit)
continues when the same command is given again, and finished replicas are
kept. The output folder is run data: keep it outside the repository (a folder
under the ``runs_dir`` or ``local_scratch`` keys of local_paths.yaml).

    # 8 replicas x 15 extruder lifetimes per engine; the reference is listed first
    python tools/fast_engine/slow_observables.py --model loop_turnover \
        --engines compiled:1 compiled:4 compiled:16 --out <run folder> --workers 4

    # the report of whatever has finished so far
    python tools/fast_engine/slow_observables.py --model loop_turnover \
        --engines compiled:1 compiled:4 compiled:16 --out <run folder> --analyse-only

Engines are named as in equivalence.py: ``numpy``, ``compiled:K`` and
``openmm-coupled:K:PLATFORM``. A comparison says nothing about a model or a
process it did not run.
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import multiprocessing
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from chromatin_studio import checkpoint, sampling                    # noqa: E402
from chromatin_studio.longrun import make_simulation                 # noqa: E402
from chromatin_studio.schema import checked_config, preset_config    # noqa: E402

MODELS = Path(__file__).resolve().parent / "models"
TRACKED = (8, 16, 32, 64, 128, 256)     # genomic separations (beads) whose vectors are followed
PAIRS = 8                               # pairs per separation for the relaxation time
VECTOR_SAMPLES = 2000                   # stored vector samples per replica, at most
CONTACT = 2.0                           # two beads closer than this count as in contact
STARTS = ("walk", "territory")


# --------------------------------------------------------------------------
# One replica
# --------------------------------------------------------------------------

def _stem(engine, index):
    return f"{engine.replace(':', '_')}-r{index:02d}"


def _start_chain(config, kind, seed):
    """Chromatin positions of the second kind of start, or None for the model's own start."""
    if kind == "walk":
        return None
    from chromatin_studio.components.strand_crossing import territory_start

    beads = int(config["chromatin"]["beads"])
    radius = float(config["simulation"]["confinement_radius"])
    density = beads / (4.0 / 3.0 * math.pi * radius ** 3)
    return territory_start(beads, 3, density, seed, bond=float(config["chromatin"].get("bond_length", 1.0)))


def _measure(sim, tracked, pairs, unloads):
    """One sample of the slow observables. Reads the state only; draws no random number."""
    n = sim.n_chromatin
    x = sim.positions[:n]
    centred = x - x.mean(axis=0)
    line = {"rg2": float(np.einsum("ij,ij->", centred, centred) / n), "unloads": float(unloads)}
    loops = [abs(int(pair[1]) - int(pair[0])) for pair in sim.cohesin]
    legs = [int(bead) for pair in sim.cohesin for bead in pair]
    line["loaded"] = float(len(loops))
    line["loop_size"] = float(np.mean(loops)) if loops else 0.0
    line["loop_largest"] = float(max(loops)) if loops else 0.0
    line["legs_at_barrier"] = float(np.mean([bead in sim.barriers for bead in legs])) if legs else 0.0
    vectors = {}
    for s in tracked:
        d = x[s:] - x[:-s]
        r2 = np.einsum("ij,ij->i", d, d)
        line[f"r2.{s}"] = float(r2.mean())
        line[f"contact.{s}"] = float(np.mean(r2 < CONTACT * CONTACT))
        vectors[s] = d[pairs[s]]
    return line, vectors


def _unloads_since(sim, seen):
    """Extruder unloading events newer than ``seen`` (a time); returns (count, newest time)."""
    count, newest = 0, seen
    for event in sim.events:
        if event["type"] == "cohesin" and event["detail"] == "unloaded" and event["time"] > seen:
            count += 1
            newest = max(newest, event["time"])
    return count, newest


def _save_arrays(path, state):
    arrays = {f"s.{key}": np.asarray(values, dtype=float) for key, values in state["series"].items()}
    arrays.update({f"v.{key}": np.asarray(values, dtype=np.float32) for key, values in state["vectors"].items()})
    arrays["meta"] = np.array(json.dumps(state["meta"]))
    scratch = path.with_name(path.name + ".writing.npz")
    np.savez_compressed(scratch, **arrays)
    os.replace(scratch, path)


def _load_arrays(path):
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data["meta"]))
        series = {key[2:]: data[key].tolist() for key in data.files if key.startswith("s.")}
        vectors = {key[2:]: data[key].tolist() for key in data.files if key.startswith("v.")}
    return {"meta": meta, "series": series, "vectors": vectors}


def _replica(task, stop_at=None):
    """Run (or continue) one replica; returns (stem, what happened).

    ``stop_at`` (a step count) stops there with a checkpoint, as an interruption would.
    """
    folder, config, engine, index, plan = task
    folder = Path(folder)
    stem = _stem(engine, index)
    final = folder / f"{stem}.npz"
    if final.exists():
        return stem, "already finished"
    engine_file, part, part_next = (folder / f"{stem}{end}" for end in (".cschk", ".part.npz", ".part.next.npz"))
    name, _, rest = engine.partition(":")
    interval, _, platform = rest.partition(":")
    seed = int(plan["seed"]) + 1000 * int(plan["engine_index"][engine]) + index
    kind = STARTS[index % len(STARTS)]
    config = copy.deepcopy(config)
    config["seed"] = seed
    config = checked_config(config)
    simulation = state = None
    if engine_file.exists():
        step = int(checkpoint.read_header(engine_file)["step"])
        for path in (part_next, part):
            if path.exists():
                saved = _load_arrays(path)
                same = all(saved["meta"]["plan"].get(key) == plan[key]
                           for key in ("seed", "sample_steps", "burn_steps", "total_steps", "vector_stride"))
                if int(saved["meta"]["step"]) == step and same:
                    options = {"device_index": plan["device_index"]} if name == "openmm-coupled" and plan["device_index"] is not None else {}
                    simulation, state = checkpoint.load(engine_file, **options), saved
                    state["meta"]["resumed"] = int(state["meta"].get("resumed", 0)) + 1
                    break
    if simulation is None:
        simulation = make_simulation(config, name, reaction_interval=int(interval) if interval else None,
                                     platform=platform or "CPU", device_index=plan["device_index"],
                                     precision=plan["precision"])
        chain = _start_chain(config, kind, seed)
        if chain is not None:
            from chromatin_studio.components.run_sizing import set_chain

            set_chain(simulation, chain)
        backend = getattr(simulation, "backend_metadata", None)
        backend = {key: value for key, value in backend.items()
                   if isinstance(value, (str, int, float, bool, type(None)))} if isinstance(backend, dict) else {"engine": name}
        state = {"series": {}, "vectors": {},
                 "meta": {"engine": engine, "replica": index, "seed": seed, "start": kind, "plan": plan, "step": 0,
                          "last_event": -1.0, "wall_seconds": 0.0, "resumed": 0, "backend": backend,
                          "source_sha256": checkpoint.source_hash(), "config_sha256": checkpoint.config_hash(config)}}
    sim = getattr(simulation, "reference", simulation)
    meta = state["meta"]
    n = sim.n_chromatin
    tracked = [s for s in TRACKED if s <= n - 2]
    pairs = {s: np.unique(np.linspace(0, n - s - 1, PAIRS).astype(int)) for s in tracked}
    every, total = int(plan["sample_steps"]), int(plan["total_steps"])
    stride = int(plan["vector_stride"])
    began = last_save = time.monotonic()

    def save():
        meta["step"] = int(sim.step_count)
        meta["wall_seconds"] += time.monotonic() - save.mark
        save.mark = time.monotonic()
        _save_arrays(part_next, state)
        checkpoint.save(simulation, engine_file, note=stem)
        os.replace(part_next, part)

    save.mark = began
    while sim.step_count < total:
        simulation.step(min(every, total - int(sim.step_count)))
        unloads, meta["last_event"] = _unloads_since(sim, meta["last_event"])
        line, vectors = _measure(sim, tracked, pairs, unloads)
        line["step"] = float(sim.step_count)
        for key, value in line.items():
            state["series"].setdefault(key, []).append(value)
        if (len(state["series"]["step"]) - 1) % stride == 0:
            state["vectors"].setdefault("step", []).append(float(sim.step_count))
            for s, value in vectors.items():
                state["vectors"].setdefault(str(s), []).append(value.tolist())
        if stop_at is not None and sim.step_count >= stop_at and sim.step_count < total:
            save()
            return stem, f"stopped at step {int(sim.step_count)}"
        if time.monotonic() - last_save >= 60.0 * float(plan["checkpoint_minutes"]):
            save()
            last_save = time.monotonic()
    meta["step"] = int(sim.step_count)
    meta["wall_seconds"] += time.monotonic() - save.mark
    meta["dt"] = float(sim.dt)
    meta["finished"] = True
    _save_arrays(final, state)
    for path in (engine_file, part, part_next):
        if path.exists():
            path.unlink()
    return stem, f"finished ({meta['wall_seconds'] / 3600.0:.2f} h, {1e3 * meta['wall_seconds'] / total:.3f} ms per step)"


# --------------------------------------------------------------------------
# The plan and the report
# --------------------------------------------------------------------------

def lifetime(config):
    """Mean time an extruder stays on the chain, in reduced time: the model fixes it."""
    cohesin = config.get("cohesin") or {}
    rate = float(cohesin.get("off_rate", 0) or 0)
    if not cohesin.get("enabled") or rate <= 0:
        raise SystemExit("This comparison needs a model with extruders that unload (cohesin.off_rate > 0).")
    return 1.0 / rate


def make_plan(config, arguments):
    dt = float(config["simulation"]["dt"])
    tau = lifetime(config)
    intervals = [int(engine.split(":")[1]) for engine in arguments.engines if ":" in engine and engine.split(":")[1]]
    block = int(np.lcm.reduce(intervals)) if intervals else 1
    sample = max(block, int(round(arguments.sample_time / dt)))
    sample -= sample % block
    burn = int(math.ceil(arguments.burn_lifetimes * tau / dt / sample)) * sample
    production = int(math.ceil(arguments.lifetimes * tau / dt / sample)) * sample
    samples = (burn + production) // sample
    return {"seed": int(arguments.seed), "engine_index": {engine: i for i, engine in enumerate(arguments.engines)},
            "sample_steps": sample, "burn_steps": burn, "total_steps": burn + production,
            "vector_stride": max(1, samples // VECTOR_SAMPLES), "checkpoint_minutes": float(arguments.checkpoint_minutes),
            "device_index": arguments.device_index, "precision": arguments.precision}


def extruder_alone(config, intervals, time_units, runs, seed=1):
    """The extruder rule by itself at several reaction intervals: unloading rate and mean loop size.

    Extruders move along the chain by a rule that does not read the three-dimensional state, so
    the rule can be run alone for very many lifetimes at no cost in mechanics. This isolates the
    question "does applying the rule every K steps change the loops?" from sampling noise in the
    chain. Returns, per interval, the mean and standard error over ``runs`` independent runs.
    """
    from chromatin_studio.engine import Simulation

    out = {}
    for interval in intervals:
        rows = []
        for run in range(runs):
            model = copy.deepcopy(config)
            model["seed"] = int(seed) + 1000 * int(interval) + run
            sim = Simulation(checked_config(model))
            dt = float(sim.dt) * int(interval)
            calls = int(time_units / dt)
            stride = max(1, int(round(16 / interval)))
            unloads, total, count = 0, 0.0, 0
            for call in range(calls):
                sim.events.clear()
                sim._advance_cohesin(dt)
                unloads += sum(1 for event in sim.events if event["detail"] == "unloaded")
                if call % stride == 0:
                    total += float(np.mean([abs(pair[1] - pair[0]) for pair in sim.cohesin]))
                    count += 1
            rows.append((unloads / (calls * dt), total / count))
        rows = np.array(rows)
        sem = rows.std(axis=0, ddof=1) / math.sqrt(len(rows)) if len(rows) > 1 else np.full(2, np.nan)
        out[str(interval)] = {"unload_rate": float(rows[:, 0].mean()), "unload_rate_sem": float(sem[0]),
                              "loop_size": float(rows[:, 1].mean()), "loop_size_sem": float(sem[1]), "runs": int(len(rows))}
    cohesin = config["cohesin"]
    return {"model": config.get("name"), "time_units_per_run": float(time_units), "lifetimes_per_run": float(time_units) / lifetime(config),
            "expected_unload_rate": float(cohesin["count"]) * float(cohesin["off_rate"]), "intervals": out}


def _worse(records, tests):
    """Of several records of one observable, the one closest to (or furthest beyond) its own limit."""
    records = [record for record in records if record.get("z") is not None and math.isfinite(record["z"])]
    if not records:
        return None
    return max(records, key=lambda r: abs(r["z"]) / sampling.z_limit(tests, r.get("degrees_of_freedom")))


def analyse(folder, config, engines, plan, allowed=0.10):
    """Report of the finished replicas in ``folder``."""
    folder = Path(folder)
    dt = float(config["simulation"]["dt"])
    tau = lifetime(config)
    interval = plan["sample_steps"] * dt
    burn, production = plan["burn_steps"] * dt, (plan["total_steps"] - plan["burn_steps"]) * dt
    first = plan["burn_steps"] // plan["sample_steps"]
    runs = {}
    for engine in engines:
        found = []
        for path in sorted(folder.glob(f"{engine.replace(':', '_')}-r[0-9][0-9].npz")):
            found.append(_load_arrays(path))
        runs[engine] = found
    report = {"model": config.get("name"), "engines": list(engines), "reference": engines[0],
              "extruder_lifetime": tau, "burn_in": burn, "production": production, "sample_interval": interval,
              "allowed_relative_deviation": allowed, "standard_version": sampling.STANDARD_VERSION,
              "replicas": {engine: len(found) for engine, found in runs.items()}, "engine_reports": {}}
    series, starts = {}, {}
    for engine, found in runs.items():
        if not found:
            continue
        keys = [key for key in found[0]["series"] if key != "step"]
        series[engine] = {key: np.array([run["series"][key][first:] for run in found], dtype=float) for key in keys}
        # The unloading count per sample becomes a rate per unit time.
        series[engine]["unload_rate"] = series[engine].pop("unloads") / interval
        starts[engine] = [run["meta"]["start"] for run in found]

    # Relaxation times of the separation vectors, from the reference engine's production samples.
    reference = engines[0]
    relaxation, scope = {}, {"equilibrated_to_kb": None}
    if runs.get(reference):
        found = runs[reference]
        vector_steps = np.array(found[0]["vectors"]["step"])
        keep = vector_steps > plan["burn_steps"]
        vector_interval = plan["sample_steps"] * plan["vector_stride"] * dt
        kb = float(config["chromatin"]["bp_per_bead"]) / 1000.0
        for key in found[0]["vectors"]:
            if key == "step":
                continue
            stacked = np.array([np.asarray(run["vectors"][key], dtype=float)[keep] for run in found])
            result = sampling.vector_relaxation(stacked, vector_interval)
            relaxation[key] = {"separation_kb": int(key) * kb, "tau": result["tau"], "resolved": result["resolved"],
                               "duration_over_tau": result["duration_over_tau"]}
        resolved = [(row["separation_kb"], row["tau"]) for row in relaxation.values() if row["resolved"]]
        if resolved:
            scope = sampling.equilibrated_separation([s for s, _ in resolved], [t for _, t in resolved], burn, production)
    report["relaxation"] = relaxation
    report["chain_scope"] = scope
    reach = scope.get("equilibrated_to_kb") or 0.0
    kb = float(config["chromatin"]["bp_per_bead"]) / 1000.0

    def graded(key):
        """Loop observables are graded on the extruder lifetime; chain observables up to the equilibrated separation."""
        if key in ("loop_size", "loop_largest", "legs_at_barrier", "unload_rate"):
            return True
        if key.startswith(("r2.", "contact.")):
            return int(key.split(".")[1]) * kb <= reach
        return False                     # whole-chain size: depends on every separation

    diagnostics = {}
    for engine, table in series.items():
        diagnostics[engine] = {}
        for key, values in table.items():
            if values.shape[1] < 4 or not np.isfinite(values).all():
                continue
            row = sampling.series_diagnostics(values, interval)
            kinds = np.array(starts[engine])
            means = values.mean(axis=1)
            groups = [means[kinds == kind] for kind in STARTS]
            if all(len(group) >= 2 for group in groups):
                a, b = (sampling.replica_stats(group) for group in groups)
                start = sampling.compare(a["mean"], a["sem"], b["mean"], b["sem"], a["n"], b["n"])
                row["start_z"], row["start_degrees_of_freedom"] = start["z"], start["degrees_of_freedom"]
            else:
                row["start_z"] = row["start_degrees_of_freedom"] = None
            row["replicas"] = int(values.shape[0])
            row["graded"] = graded(key)
            diagnostics[engine][key] = row
    report["observables"] = diagnostics

    def worst(values):
        values = [abs(v) for v in values if v is not None and math.isfinite(v)]
        return max(values) if values else None

    base = diagnostics.get(reference, {})
    for engine in engines:
        rows = diagnostics.get(engine)
        if engine == reference or not rows or not base:
            continue
        compared, headline, records = {}, [], {}
        for key, row in rows.items():
            other = base.get(key)
            if other is None or row["sem"] is None or other["sem"] is None:
                continue
            result = sampling.compare(row["mean"], row["sem"], other["mean"], other["sem"],
                                      row["replicas"], other["replicas"])
            records[key] = {**result, "observable": key}
            scale = abs(other["mean"])
            ratio = result["combined_sem"] / (allowed * scale) if scale > 0 else None
            compared[key] = {"mean": row["mean"], "reference": other["mean"], "z": result["z"],
                             "degrees_of_freedom": result["degrees_of_freedom"],
                             "relative_difference": (row["mean"] - other["mean"]) / scale if scale > 0 else None,
                             "relative_standard_error": result["combined_sem"] / scale if scale > 0 else None,
                             "precision_ratio": ratio, "graded": row["graded"]}
            if row["graded"] and scale > 0:
                headline.append(key)
        tests = max(1, len(headline))
        # The limit of each comparison comes from the standard alone: the shared level among the
        # tested observables, and Student's t for the degrees of freedom of that comparison.
        for key in headline:
            compared[key]["z_limit"] = sampling.z_limit(tests, compared[key]["degrees_of_freedom"])
        limits = [compared[key]["z_limit"] for key in headline]
        z_worst = worst(compared[key]["z"] for key in headline)
        name = engine.split(":")[0]
        same_family = name == reference.split(":")[0]
        waived = {"system_size": "an engine comparison on one model; it makes no claim about another size"}
        if not same_family:
            waived["time_step"] = "both engines use the same time step; this comparison is between engines"
        git = _git_state()
        both = [rows, base]
        # Drift and starts: one record per observable, the one of the two engines that is closer
        # to its own limit, so the shared level is divided among the observables as before.
        drift_checks = [record for record in (_worse(
            [{"observable": key, "z": table[key]["drift_z"], "degrees_of_freedom": table[key]["drift_degrees_of_freedom"]}
             for table in both], tests) for key in headline) if record]
        start_checks = [record for record in (_worse(
            [{"observable": key, "z": table[key]["start_z"], "degrees_of_freedom": table[key]["start_degrees_of_freedom"]}
             for table in both], tests) for key in headline) if record]
        block = sampling.grade(
            kind="steady_state", scale="research", tau=tau, tau_source="analytical", burn_in=burn, production=production,
            replicas=min(report["replicas"][engine], report["replicas"][reference]), independent_starts=True,
            drift_checks=drift_checks, start_checks=start_checks,
            rhat=worst(table[key]["rhat"] for table in both for key in headline),
            # For a larger reaction interval of the same engine, the comparison with the
            # smaller interval is the time-discretisation check itself.
            timestep_checks=[records[key] for key in headline] if same_family else None, tests=tests,
            equilibrated_to_kb=scope.get("equilibrated_to_kb"),
            precision_ratio=worst(compared[key]["precision_ratio"] for key in headline),
            provenance_clean=git["clean"], not_applicable=waived)
        flagged = [key for key in headline
                   if compared[key]["z"] is not None and abs(compared[key]["z"]) > compared[key]["z_limit"]]
        report["engine_reports"][engine] = {
            "against": reference, "observables": compared, "headline": headline,
            "z_limit_range": [min(limits), max(limits)] if limits else None,
            "z_limit_normal": sampling.z_limit(tests),
            "largest_z": z_worst, "flagged": flagged, "consistent": not flagged, "sampling": block}
    report["provenance"] = {**_git_state(), "source_sha256": sorted({run["meta"]["source_sha256"] for found in runs.values() for run in found}),
                            "config_sha256": sorted({run["meta"]["config_sha256"] for found in runs.values() for run in found}),
                            "backends": {engine: found[0]["meta"].get("backend") for engine, found in runs.items() if found},
                            "seeds": {engine: [run["meta"]["seed"] for run in found] for engine, found in runs.items()},
                            "ms_per_step": {engine: float(np.mean([1e3 * run["meta"]["wall_seconds"] / plan["total_steps"] for run in found]))
                                            for engine, found in runs.items() if found},
                            "resumed": {engine: int(sum(run["meta"].get("resumed", 0) for run in found)) for engine, found in runs.items()}}
    return report


def _git_state():
    """Commit and whether the simulation package is unchanged from it."""
    root = Path(__file__).resolve().parents[2]
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "chromatin_studio", "tools/fast_engine"], cwd=root,
                               capture_output=True, text=True, check=True).stdout.strip()
        return {"commit": commit, "clean": not dirty}
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "clean": None}


def _limits_text(entry):
    limits = entry.get("z_limit_range")
    if not limits:
        return "no limit"
    low, high = limits
    text = f"limit {low:.2f}" if round(low, 2) == round(high, 2) else f"limits {low:.2f} to {high:.2f}"
    return text + f" from Student's t for the replicas behind each comparison; {entry['z_limit_normal']:.2f} for many replicas"


def print_report(report):
    print(f"\n{report['model']}: extruder lifetime {report['extruder_lifetime']:.0f} time units; burn-in "
          f"{report['burn_in'] / report['extruder_lifetime']:.1f} and production "
          f"{report['production'] / report['extruder_lifetime']:.1f} lifetimes per replica; "
          f"replicas {report['replicas']}")
    if report["relaxation"]:
        print("Relaxation time of the separation vector (reference engine):")
        for row in sorted(report["relaxation"].values(), key=lambda r: r["separation_kb"]):
            tau = "not reached" if row["tau"] is None else f"{row['tau']:.0f}"
            print(f"  {row['separation_kb']:6.0f} kb  tau {tau:>12}  {'measured' if row['resolved'] else 'not resolved'}")
        reach = report["chain_scope"].get("equilibrated_to_kb")
        print("  chain observables are tested up to "
              + (f"{reach:.0f} kb" if reach else "no separation (no relaxation time resolved)"))
    few = min(report["replicas"].values(), default=0)
    if few < sampling.MIN_REPLICAS:
        print(f"  Fewer than {sampling.MIN_REPLICAS} replicas: the standard errors below are themselves uncertain by about "
              f"{100 / math.sqrt(2 * max(few - 1, 1)):.0f}%, and a flag or a pass can be chance.")
    for engine, entry in report["engine_reports"].items():
        print(f"\n{engine} against {entry['against']}: {'consistent' if entry['consistent'] else 'DIFFERENT'}"
              f" (largest |z| {entry['largest_z'] if entry['largest_z'] is None else round(entry['largest_z'], 2)} of "
              f"{len(entry['headline'])} tested observables, {_limits_text(entry)}); "
              f"{entry['sampling']['summary']}")
        for criterion in entry["sampling"].get("criteria", []):
            for small in criterion.get("small_differences") or []:
                print(f"  {criterion['id']}: {small['observable']} differs clearly but by less than "
                      f"{100 * sampling.SMALL_DIFFERENCE:g}% ({100 * small['relative_difference']:+.2f}% ± "
                      f"{100 * small['relative_combined_sem']:.2f}%, z {small['z']:+.2f}); the standard accepts it, "
                      "report it with the number")
        for key, row in entry["observables"].items():
            z = "   n/a" if row["z"] is None else f"{row['z']:+6.2f}"
            relative = "" if row["relative_difference"] is None else (
                f"  {100 * row['relative_difference']:+6.2f}% ± {100 * row['relative_standard_error']:.2f}%")
            print(f"  {key:18s} {row['reference']:12.5g} -> {row['mean']:12.5g}  z {z}{relative}"
                  f"{'' if row['graded'] else '   (printed, not tested: slower than the run)'}"
                  f"{'  FLAG' if key in entry['flagged'] else ''}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    model = parser.add_mutually_exclusive_group()
    model.add_argument("--preset", default=None)
    model.add_argument("--config", default=None, help="model configuration JSON file")
    model.add_argument("--model", default=None, help=f"a model in {MODELS.name}/ (for example loop_turnover)")
    parser.add_argument("--engines", nargs="+", default=["compiled:1", "compiled:4"], help="the reference first")
    parser.add_argument("--out", required=True, help="run folder (outside the repository); continues what it holds")
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--burn-lifetimes", type=float, default=5.0)
    parser.add_argument("--lifetimes", type=float, default=10.0, help="production per replica, in extruder lifetimes")
    parser.add_argument("--sample-time", type=float, default=8.0, help="reduced time between samples")
    parser.add_argument("--allowed-deviation", type=float, default=0.10,
                        help="relative difference the comparison must be able to see (the precision criterion)")
    parser.add_argument("--seed", type=int, default=20261225)
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument("--checkpoint-minutes", type=float, default=10.0)
    parser.add_argument("--device-index", type=int, default=None)
    parser.add_argument("--precision", default="mixed")
    parser.add_argument("--analyse-only", action="store_true", help="report on the finished replicas; run nothing")
    parser.add_argument("--extruder-alone", type=float, default=None, metavar="LIFETIMES",
                        help="run only the extruder rule for this many lifetimes per run (6 runs per reaction "
                             "interval of the engines listed) and print unloading rate and loop size; no mechanics")
    arguments = parser.parse_args(argv)
    if arguments.config:
        config = json.loads(Path(arguments.config).read_text())
    elif arguments.model:
        config = json.loads((MODELS / f"{arguments.model}.json").read_text())
    else:
        config = preset_config(arguments.preset or "coarse_1kb")
    config = checked_config(config)
    folder = Path(arguments.out)
    folder.mkdir(parents=True, exist_ok=True)
    if arguments.extruder_alone:
        intervals = sorted({int(engine.split(":")[1]) if ":" in engine and engine.split(":")[1] else 1 for engine in arguments.engines})
        result = extruder_alone(config, intervals, arguments.extruder_alone * lifetime(config), 6, arguments.seed)
        (folder / "extruder_alone.json").write_text(json.dumps(result, indent=1))
        print(f"{result['model']}: the extruder rule alone, 6 runs of {result['lifetimes_per_run']:.0f} lifetimes per reaction interval; "
              f"expected unloading rate {result['expected_unload_rate']:.5g}")
        for interval, row in result["intervals"].items():
            print(f"  interval {interval:>3}: unloading rate {row['unload_rate']:.5g} ± {row['unload_rate_sem']:.2g}; "
                  f"loop size {row['loop_size']:.2f} ± {row['loop_size_sem']:.2f}")
        return 0
    plan = make_plan(config, arguments)
    plan_file = folder / "plan.json"
    if plan_file.exists():
        earlier = json.loads(plan_file.read_text())
        same = {key: earlier["plan"].get(key) for key in plan if key not in ("engine_index", "checkpoint_minutes")} == \
               {key: plan[key] for key in plan if key not in ("engine_index", "checkpoint_minutes")}
        if not same or earlier["config_sha256"] != checkpoint.config_hash(config):
            raise SystemExit(f"{folder} holds a comparison with another plan or model; use a new folder.")
        # Engines keep the seed block they were first given, also when engines are added later.
        index = dict(earlier["plan"]["engine_index"])
        for engine in arguments.engines:
            index.setdefault(engine, max(index.values(), default=-1) + 1)
        plan["engine_index"] = index
        plan["checkpoint_minutes"] = earlier["plan"]["checkpoint_minutes"]
    plan_file.write_text(json.dumps({"plan": plan, "config_sha256": checkpoint.config_hash(config), "config": config}, indent=1))
    if not arguments.analyse_only:
        steps = plan["total_steps"]
        print(f"{config.get('name')}: {steps} steps per replica ({steps * float(config['simulation']['dt']):.0f} time units, "
              f"{steps * float(config['simulation']['dt']) / lifetime(config):.1f} extruder lifetimes), "
              f"{arguments.replicas} replicas x {len(arguments.engines)} engines, {arguments.workers} at a time", flush=True)
        # Replica by replica across the engines, so that a run stopped part-way leaves a balanced set.
        tasks = [(str(folder), config, engine, index, plan) for index in range(arguments.replicas) for engine in arguments.engines]
        if arguments.workers <= 1:
            for task in tasks:
                print("  {}: {}".format(*_replica(task)), flush=True)
        else:
            with multiprocessing.get_context("spawn").Pool(arguments.workers) as pool:
                for stem, what in pool.imap_unordered(_replica, tasks):
                    print(f"  {stem}: {what}", flush=True)
    report = analyse(folder, config, arguments.engines, plan, arguments.allowed_deviation)
    (folder / "report.json").write_text(json.dumps(report, indent=1))
    print_report(report)
    return 0 if all(entry["consistent"] for entry in report["engine_reports"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
