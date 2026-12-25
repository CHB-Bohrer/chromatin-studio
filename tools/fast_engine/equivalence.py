#!/usr/bin/env python3
"""Do two engines, or two reaction intervals, give the same physics?

Runs the same model on several engines with independent replicas and compares
time-averaged observables after a burn-in: chain size, bond length, mobility
of chromatin and of proteins, bound proteins per species, protein links,
protein-protein contacts, largest cluster, pooled particles, mark fractions, nucleosome occupancy and
loop size. Each replica r uses model seed base + r on every engine, so all
engines start replica r from the same initial state; their noise differs.

The engines are statistically equivalent by construction, not trajectory-
identical, so the comparison is between replica means: for every observable
the difference to the reference engine is reported in units of its standard
error (Welch). With many observables an occasional value near 2 is expected;
the verdict flags |z| > 3.5.

Engine names: ``numpy`` (reference engine), ``compiled:K`` and
``openmm-coupled:K`` or ``openmm-coupled:K:PLATFORM`` with K mechanics steps
per reaction step. The first engine listed is the reference. To check a
reaction interval, list ``compiled:1`` first and larger values after it.

    python tools/fast_engine/equivalence.py --preset coarse_1kb --steps 4000 --burn 1000 \
        --replicas 8 --engines numpy compiled:1 compiled:4 --out <folder>/equivalence.json

This is a numerical check of one implementation against another. It says
nothing about agreement with experiments. Reports are run data: write them
outside the repository.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from chromatin_studio.longrun import make_simulation, summary        # noqa: E402
from chromatin_studio.schema import checked_config, preset_config    # noqa: E402

THRESHOLD = 3.5


def _flat(line):
    out = {}
    for key, value in line.items():
        if key in ("step", "time"):
            continue
        if isinstance(value, dict):
            for inner, number in value.items():
                out[f"{key}.{inner}"] = float(number)
        else:
            out[key] = float(value)
    return out


def _replica(task):
    config, engine, steps, burn, every, lag, device_index, precision = task
    name, _, rest = engine.partition(":")
    interval, _, platform = rest.partition(":")
    started = time.time()
    simulation = make_simulation(checked_config(config), name, reaction_interval=int(interval) if interval else None,
                                 platform=platform or "CPU", device_index=device_index, precision=precision)
    sim = getattr(simulation, "reference", simulation)
    n = sim.n_chromatin
    totals, count = {}, 0
    history = []
    msd = {"chromatin_msd": [], "protein_msd": []}
    done = 0
    while done < steps:
        simulation.step(every)
        done += every
        if done <= burn:
            continue
        line = _flat(summary(simulation))
        live = np.flatnonzero(~sim.pooled[n:]) + n
        # Protein particles of different molecules within one length unit: sees condensates held by wells.
        close = cKDTree(sim.positions[live]).query_pairs(1.0, output_type="ndarray") if live.size > 1 else np.empty((0, 2), int)
        molecule = np.array([sim._particle_info[int(i)]["molecule"] for i in live])
        line["protein_contacts"] = float(np.count_nonzero(molecule[close[:, 0]] != molecule[close[:, 1]])) if len(close) else 0.0
        for key, value in line.items():
            totals[key] = totals.get(key, 0.0) + value
        count += 1
        history.append((sim.positions.copy(), sim.pooled.copy()))
        if len(history) > lag:
            then, parked = history.pop(0)
            moved = ((sim.positions - then) ** 2).sum(axis=1)
            msd["chromatin_msd"].append(float(moved[:n].mean()))
            free = ~(parked[n:] | sim.pooled[n:])
            if free.any():
                msd["protein_msd"].append(float(moved[n:][free].mean()))
    result = {key: value / count for key, value in totals.items()}
    for key, values in msd.items():
        if values:
            result[key] = float(np.mean(values))
    result["_ms_per_step"] = 1e3 * (time.time() - started) / steps
    backend = getattr(simulation, "backend_metadata", None)
    backend = {key: value for key, value in backend.items()
               if isinstance(value, (str, int, float, bool, type(None)))} if isinstance(backend, dict) else {"engine": name}
    return engine, result, backend


def compare(results, reference):
    """Per engine and observable: mean, standard error, and z against the reference engine."""
    table = {}
    for engine, replicas in results.items():
        keys = sorted({key for replica in replicas for key in replica})
        table[engine] = {}
        for key in keys:
            values = np.array([replica[key] for replica in replicas if key in replica])
            sem = float(values.std(ddof=1) / math.sqrt(len(values))) if len(values) > 1 else float("nan")
            table[engine][key] = {"mean": float(values.mean()), "sem": sem, "n": int(len(values))}
    for engine, rows in table.items():
        for key, row in rows.items():
            base = table[reference].get(key)
            if engine == reference or base is None or key.startswith("_"):
                continue
            spread = math.hypot(row["sem"], base["sem"])
            difference = row["mean"] - base["mean"]
            row["difference"] = difference
            row["z"] = 0.0 if difference == 0 else (difference / spread if spread > 0 else float("inf"))
    return table


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    model = parser.add_mutually_exclusive_group()
    model.add_argument("--preset", default="coarse_1kb")
    model.add_argument("--config", default=None, help="model configuration JSON file")
    parser.add_argument("--engines", nargs="+", default=["numpy", "compiled:1"])
    parser.add_argument("--steps", type=int, default=4000)
    parser.add_argument("--burn", type=int, default=1000)
    parser.add_argument("--sample-every", type=int, default=100)
    parser.add_argument("--lag", type=int, default=5, help="mobility is measured over this many samples")
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--seed", type=int, default=None, help="base model seed (default: the model's)")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--device-index", type=int, default=None, help="GPU for openmm-coupled engines (default: OpenMM's choice)")
    parser.add_argument("--precision", default="mixed", choices=["single", "mixed", "double"])
    parser.add_argument("--out", default=None, help="write the report here (outside the repository)")
    arguments = parser.parse_args(argv)
    config = json.loads(Path(arguments.config).read_text()) if arguments.config else preset_config(arguments.preset)
    config = checked_config(config)
    base = int(config.get("seed", 0)) if arguments.seed is None else arguments.seed
    for engine in arguments.engines:
        interval = engine.split(":")[1] if ":" in engine else "1"
        if arguments.sample_every % int(interval or 1):
            raise SystemExit(f"--sample-every must be a multiple of the reaction interval of {engine}.")
    tasks = []
    for engine in arguments.engines:
        for replica in range(arguments.replicas):
            tasks.append(({**config, "seed": base + replica}, engine, arguments.steps, arguments.burn,
                          arguments.sample_every, arguments.lag, arguments.device_index, arguments.precision))
    results = {engine: [] for engine in arguments.engines}
    backends = {}
    with multiprocessing.get_context("spawn").Pool(arguments.workers) as pool:
        for engine, result, backend in pool.imap_unordered(_replica, tasks):
            results[engine].append(result)
            backends[engine] = backend
    reference = arguments.engines[0]
    table = compare(results, reference)
    flagged = []
    print(f"model {config.get('name')}: {arguments.replicas} replicas x {arguments.steps} steps "
          f"(first {arguments.burn} discarded); reference engine {reference}")
    keys = [key for key in table[reference] if not key.startswith("_")]
    header = f"{'observable':28s}" + "".join(f"{engine:>26s}" for engine in arguments.engines)
    print(header)
    for key in keys:
        line = f"{key:28s}"
        for engine in arguments.engines:
            row = table[engine].get(key)
            if row is None:
                line += f"{'-':>26s}"
                continue
            cell = f"{row['mean']:.4g} ± {row['sem']:.2g}"
            if "z" in row:
                cell += f" (z {row['z']:+.1f})"
                if abs(row["z"]) > THRESHOLD:
                    flagged.append((engine, key, row["z"]))
            line += f"{cell:>26s}"
        print(line)
    print(f"{'ms per step':28s}" + "".join(f"{table[engine]['_ms_per_step']['mean']:>26.3f}" for engine in arguments.engines))
    for engine in arguments.engines:
        backend = backends.get(engine, {})
        where = ", ".join(f"{key} {backend[key]}" for key in ("engine", "platform", "precision", "device_name") if backend.get(key))
        print(f"backend {engine}: {where or 'not reported'}")
    if arguments.replicas < 4:
        print("fewer than 4 replicas: the standard errors, and so the z values, are unreliable")
    verdict = "consistent" if not flagged else "DIFFERENT: " + ", ".join(f"{e} {k} z={z:+.1f}" for e, k, z in flagged)
    print(f"verdict (|z| <= {THRESHOLD} for every observable): {verdict}")
    if arguments.out:
        report = {"model": config.get("name"), "engines": arguments.engines, "reference": reference,
                  "replicas": arguments.replicas, "steps": arguments.steps, "burn": arguments.burn,
                  "sample_every": arguments.sample_every, "lag_samples": arguments.lag, "base_seed": base,
                  "threshold": THRESHOLD, "backends": backends, "table": table, "flagged": flagged, "consistent": not flagged,
                  "evidence_level": "numerical check of one implementation against another"}
        Path(arguments.out).parent.mkdir(parents=True, exist_ok=True)
        Path(arguments.out).write_text(json.dumps(report, indent=1, sort_keys=True))
    return 0 if not flagged else 1


if __name__ == "__main__":
    raise SystemExit(main())
