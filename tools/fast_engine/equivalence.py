#!/usr/bin/env python3
"""Do two engines, or two reaction intervals, give the same physics?

Runs the same model on several engines with independent replicas and compares
observables after a burn-in. Each replica r uses model seed base + r on every
engine, so all engines start replica r from the same initial state; their
noise differs.

Three kinds of observable are compared, because a time average alone can hide
a difference in how fast things happen:

- time averages: chain size, bond length, mobility of chromatin and of
  proteins, bound proteins per species, protein links, protein-protein
  contacts, largest cluster, pooled particles, mark fractions, nucleosome
  occupancy, loop size, genes on, RNA counts;
- rates, counted over the whole measured window (``rate.*``, per unit of
  simulated time): binding and unbinding events per species, nucleosome and
  tether events, protein links formed, gene switches (seen at the sampling
  interval), transcripts started and completed, and the mean residence time
  per species (bound number divided by unbinding rate);
- dynamics of quantities that fluctuate (``*.sd`` and ``*.lag1``): the size of
  the fluctuations in time and how long they persist (correlation between
  successive samples) for the largest cluster, protein contacts, pooled
  particles, protein links and genes on. A condensate that forms and dissolves
  at a different rate changes these even when its average size is the same.

``--windows N`` also compares every time average in N consecutive parts of the
measured window, which shows a difference in how a state develops (use it with
``--burn 0`` for the approach from the initial state).

The comparison is between replica means: for every observable the difference
to the reference engine is reported in units of its standard error (Welch).
With many observables an occasional value near 2 is expected; the verdict
flags |z| > 3.5 and the report says how many comparisons were made. "Consistent"
only means that no difference was found, so the report also gives, for every
observable, the smallest difference the run could have detected (half-width of
the 95% interval of the difference, relative to the reference mean) and lists
the observables it could not resolve to within ``--resolution``.

Engine names: ``numpy`` (reference engine), ``compiled:K`` and
``openmm-coupled:K`` or ``openmm-coupled:K:PLATFORM`` with K mechanics steps
per reaction step. The first engine listed is the reference. To check a
reaction interval, list ``compiled:1`` first and larger values after it.

    python tools/fast_engine/equivalence.py --preset coarse_1kb --steps 4000 --burn 1000 \
        --replicas 8 --engines numpy compiled:1 compiled:4 --out <folder>/equivalence.json

``--model NAME`` runs a validation model from ``tools/fast_engine/models/``
(``condensate_pool``: a protein that condenses through a hybrid pool, so
clusters nucleate and dissolve; ``tethered_envelope``: lamina tethers).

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

from chromatin_studio import sampling                                # noqa: E402
from chromatin_studio.longrun import make_simulation, summary        # noqa: E402
from chromatin_studio.schema import checked_config, preset_config    # noqa: E402

THRESHOLD = 3.5
MODELS = Path(__file__).resolve().parent / "models"
# Quantities whose fluctuations in time are compared as well as their means.
SERIES = ("largest_cluster", "protein_contacts", "pooled_particles", "protein_links", "genes_on")


def _dynamics(values):
    """Standard deviation in time and correlation between successive samples."""
    values = np.asarray(values, dtype=float)
    if len(values) < 4:
        return None
    centred = values - values.mean()
    variance = float(np.mean(centred ** 2))
    lag1 = float(np.mean(centred[1:] * centred[:-1]) / variance) if variance > 0 else 0.0
    return math.sqrt(variance), lag1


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


STARTS = ("walk", "territory")


def _second_start(config, seed):
    """Chromatin positions laid out in three separate territories: the second kind of start for --grade."""
    from chromatin_studio.components.strand_crossing import territory_start

    beads = int(config["chromatin"]["beads"])
    radius = float(config["simulation"]["confinement_radius"])
    density = beads / (4.0 / 3.0 * math.pi * radius ** 3)
    return territory_start(beads, 3, density, seed, bond=float(config["chromatin"].get("bond_length", 1.0)))


def _replica(task):
    config, engine, steps, burn, every, lag, device_index, precision, windows = task[:9]
    start = task[9] if len(task) > 9 else None
    thresholds = task[10] if len(task) > 10 else None     # (dissolved at or below, formed at or above)
    condensed = None
    name, _, rest = engine.partition(":")
    interval, _, platform = rest.partition(":")
    started = time.time()
    simulation = make_simulation(checked_config(config), name, reaction_interval=int(interval) if interval else None,
                                 platform=platform or "CPU", device_index=device_index, precision=precision)
    if start == "territory":
        from chromatin_studio.components.run_sizing import set_chain

        set_chain(simulation, _second_start(config, int(config.get("seed", 0))))
    sim = getattr(simulation, "reference", simulation)
    n = sim.n_chromatin
    lines = []
    history = []
    msd = {"chromatin_msd": [], "protein_msd": []}
    counts = {}                      # events in the measured window
    last_event, dropped = 0, 0
    links = genes = None
    transcripts = nucleosomes = None

    def count(key, amount=1):
        counts[key] = counts.get(key, 0) + amount

    def gene_totals():
        return (sum(int(gene.get("initiated", 0)) for gene in sim.genes),
                sum(int(gene.get("completed", 0)) for gene in sim.genes))

    done = 0
    while done < steps:
        simulation.step(every)
        done += every
        measured = done > burn
        # Event records are a bounded buffer: read the new ones at every sample.
        if sim.genomic_events:
            if sim.genomic_events[0]["id"] > last_event + 1:
                dropped += sim.genomic_events[0]["id"] - last_event - 1
            for event in sim.genomic_events:
                if event["id"] > last_event and measured:
                    count(f"rate.{event['type']}")
                    if event.get("species") is not None:
                        count(f"rate.{event['type']}.{event['species']}")
            last_event = sim.genomic_events[-1]["id"]
        now = {tuple(sorted((bond["a"], bond["b"]))) for bond in sim.bindings if bond["kind"] != "chromatin"}
        if links is not None and measured:
            count("rate.protein_link_formed", len(now - links))
        links = now
        if sim.genes:
            state = tuple(bool(gene.get("on")) for gene in sim.genes)
            if genes is not None and measured:
                count("rate.gene_switch", sum(a != b for a, b in zip(genes, state)))
            genes = state
        if thresholds is not None:
            # A large cluster "forms" when the largest cluster reaches the upper size and "dissolves"
            # when it falls to the lower one; the gap between the two keeps flicker from counting.
            size = int(sim._largest_cluster()) if sim.molecules else 0
            if condensed is None:
                condensed = size >= thresholds[1]
            elif not condensed and size >= thresholds[1]:
                condensed = True
                if measured:
                    count("rate.cluster_formed")
            elif condensed and size <= thresholds[0]:
                condensed = False
                if measured:
                    count("rate.cluster_dissolved")
        if not measured:
            if sim.genes:
                transcripts = gene_totals()
            if sim.nucleosomes_enabled:
                nucleosomes = {key: int(value) for key, value in sim.nucleosome_counters.items()
                               if isinstance(value, (int, np.integer))}
            continue
        line = _flat(summary(simulation))
        live = np.flatnonzero(~sim.pooled[n:]) + n
        # Protein particles of different molecules within one length unit: sees condensates held by wells.
        close = cKDTree(sim.positions[live]).query_pairs(1.0, output_type="ndarray") if live.size > 1 else np.empty((0, 2), int)
        molecule = np.array([sim._particle_info[int(i)]["molecule"] for i in live])
        line["protein_contacts"] = float(np.count_nonzero(molecule[close[:, 0]] != molecule[close[:, 1]])) if len(close) else 0.0
        if thresholds is not None:
            line["condensed"] = float(bool(condensed))
        if sim.genes:
            line["rna.mature"] = float(sum(int(gene.get("mature", 0)) for gene in sim.genes))
            line["rna.unprocessed"] = float(sum(int(gene.get("unprocessed", 0)) for gene in sim.genes))
            line["polymerases"] = float(sum(len(gene.get("polymerases", [])) for gene in sim.genes))
        lines.append(line)
        history.append((sim.positions.copy(), sim.pooled.copy()))
        if len(history) > lag:
            then, parked = history.pop(0)
            moved = ((sim.positions - then) ** 2).sum(axis=1)
            msd["chromatin_msd"].append(float(moved[:n].mean()))
            free = ~(parked[n:] | sim.pooled[n:])
            if free.any():
                msd["protein_msd"].append(float(moved[n:][free].mean()))
    keys = sorted({key for line in lines for key in line})
    result = {key: float(np.mean([line.get(key, 0.0) for line in lines])) for key in keys}
    for key, values in msd.items():
        if values:
            result[key] = float(np.mean(values))
    # Rates per unit of simulated time over the measured window.
    span = (steps - (burn // every) * every) * float(sim.dt)
    if sim.genes and transcripts is not None:
        started_now, completed_now = gene_totals()
        counts["rate.transcript_started"] = started_now - transcripts[0]
        counts["rate.transcript_completed"] = completed_now - transcripts[1]
        counts.setdefault("rate.gene_switch", 0)
    if sim.nucleosomes_enabled and nucleosomes is not None:
        for key, value in sim.nucleosome_counters.items():
            if key in nucleosomes:
                counts[f"rate.nucleosome.{key}"] = int(value) - nucleosomes[key]
    if sim.molecules and sim.interactions:
        counts.setdefault("rate.protein_link_formed", 0)
    if thresholds is not None:
        counts.setdefault("rate.cluster_formed", 0)
        counts.setdefault("rate.cluster_dissolved", 0)
    for key in sim.species:
        if f"chromatin_bonds.{key}" in result:
            counts.setdefault(f"rate.chromatin_bind.{key}", 0)
            counts.setdefault(f"rate.chromatin_unbind.{key}", 0)
    for key, value in counts.items():
        result[key] = value / span
    for key in sim.species:
        unbinding = result.get(f"rate.chromatin_unbind.{key}", 0.0)
        if unbinding > 0:
            result[f"residence.{key}"] = result[f"chromatin_bonds.{key}"] / unbinding
    # How much the fluctuating quantities move in time, and how long a fluctuation lasts.
    for key in SERIES:
        if key in result:
            found = _dynamics([line.get(key, 0.0) for line in lines])
            if found is not None and found[0] > 0:
                result[f"{key}.sd"], result[f"{key}.lag1"] = found
    if windows > 1 and len(lines) >= windows:
        for index, part in enumerate(np.array_split(np.arange(len(lines)), windows)):
            for key in keys:
                result[f"{key}@{index + 1}/{windows}"] = float(np.mean([lines[i].get(key, 0.0) for i in part]))
    result["_ms_per_step"] = 1e3 * (time.time() - started) / steps
    if start is not None:           # --grade: the samples themselves, for stationarity and between-replica checks
        result["_series"] = {key: [line.get(key, 0.0) for line in lines] for key in keys}
        result["_start"] = start
        result["_dt"] = float(sim.dt)
    result["_events_not_seen"] = float(dropped)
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
            if not math.isfinite(spread):       # the quantity exists in fewer than two replicas of an engine
                continue
            difference = row["mean"] - base["mean"]
            row["difference"] = difference
            row["z"] = 0.0 if difference == 0 else (difference / spread if spread > 0 else float("inf"))
            # The smallest difference this run could have detected: half-width of the 95% interval.
            row["detectable"] = 1.96 * spread
            if base["mean"] != 0:
                row["detectable_relative"] = 1.96 * spread / abs(base["mean"])
    return table


def _git_clean():
    import subprocess

    root = Path(__file__).resolve().parents[2]
    try:
        return not subprocess.run(["git", "status", "--porcelain", "--", "chromatin_studio", "tools/fast_engine"], cwd=root,
                                  capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def grade(table, series, starts, engines, *, headline, tau, tau_source, dt, steps, burn, every, allowed):
    """The research-grade block (chromatin_studio.sampling) of each engine's comparison with the reference.

    ``headline`` are the observables the comparison is about, named before the run. Time averages
    among them are tested for drift, for the two kinds of start and for agreement between replicas;
    every one of them must be resolved to half the allowed deviation. ``tau`` is the slowest
    relaxation time of the processes compared; a longer correlation time measured in the headline
    series replaces it.
    """
    reference = engines[0]
    interval = every * dt
    burn_in, production = burn * dt, (steps - (burn // every) * every) * dt
    diagnostics = {}
    for engine in engines:
        diagnostics[engine] = {}
        for key in headline:
            values = np.array([replica[key] for replica in series[engine] if key in replica], dtype=float)
            if values.ndim != 2 or values.shape[1] < 8 or not np.any(values.std(axis=1) > 0):
                continue
            row = sampling.series_diagnostics(values, interval)
            kinds, means = np.array(starts[engine]), values.mean(axis=1)
            groups = [means[kinds == kind] for kind in STARTS]
            row["start_z"] = None
            if all(len(group) >= 2 for group in groups):
                a, b = (sampling.replica_stats(group) for group in groups)
                row["start_z"] = sampling.compare(a["mean"], a["sem"], b["mean"], b["sem"])["z"]
            diagnostics[engine][key] = row

    def worst(values):
        values = [abs(value) for value in values if value is not None and math.isfinite(value)]
        return max(values) if values else None

    blocks = {}
    for engine in engines[1:]:
        rows = table[engine]
        present = [key for key in headline if key in rows and "z" in rows[key]]
        both = [diagnostics[engine], diagnostics[reference]]
        measured = worst(found[key]["tau_int"] for found in both for key in found)
        # The slowest relaxation time: the one named for the run, or a longer correlation time
        # found in the headline series themselves (measured only if those series resolve it).
        slowest, source, resolved = (None, None, None) if tau is None else (float(tau), tau_source, None)
        if measured is not None and (slowest is None or measured > slowest):
            slowest, source = measured, "measured"
            resolved = all(found[key]["tau_int_resolved"] for found in both for key in found)
        ratios = [rows[key]["detectable"] / 1.96 / (allowed * abs(table[reference][key]["mean"]))
                  for key in present if table[reference][key]["mean"] != 0]
        # A comparison with a reference that reacts more often is the reaction-interval check itself.
        # The NumPy engine reacts at every step.
        k = engine.split(":")[1] if ":" in engine else ""
        base_k = reference.split(":")[1] if ":" in reference else ""
        finer = int(k or 1) > int(base_k or 1)
        waived = {"system_size": "an engine comparison on one model; it makes no claim about another size"}
        if not finer:
            waived["time_step"] = "both engines use the same time step and reaction interval; the comparison is between engines"
        block = sampling.grade(
            kind="steady_state", scale="research", tau=slowest, tau_source=source, tau_resolved=resolved,
            burn_in=burn_in, production=production, replicas=min(len(series[engine]), len(series[reference])),
            independent_starts=True,
            drift_z=worst(found[key]["drift_z"] for found in both for key in found),
            start_z=worst(found[key]["start_z"] for found in both for key in found),
            rhat=worst(found[key]["rhat"] for found in both for key in found),
            timestep_z=worst(rows[key]["z"] for key in present) if finer else None, tests=max(1, len(present)),
            precision_ratio=max(ratios) if ratios and len(present) == len(headline) else None,
            provenance_clean=_git_clean(), not_applicable=waived)
        block["headline"] = list(headline)
        block["headline_missing"] = [key for key in headline if key not in present]
        block["largest_z"] = worst(rows[key]["z"] for key in present)
        block["tau_given"] = None if tau is None else float(tau)
        block["tau_measured_in_series"] = measured
        blocks[engine] = block
    return blocks, diagnostics


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    model = parser.add_mutually_exclusive_group()
    model.add_argument("--preset", default="coarse_1kb")
    model.add_argument("--config", default=None, help="model configuration JSON file")
    model.add_argument("--model", default=None, choices=sorted(path.stem for path in MODELS.glob("*.json")),
                       help="a validation model from tools/fast_engine/models")
    parser.add_argument("--engines", nargs="+", default=["numpy", "compiled:1"])
    parser.add_argument("--steps", type=int, default=4000)
    parser.add_argument("--burn", type=int, default=1000)
    parser.add_argument("--sample-every", type=int, default=100)
    parser.add_argument("--lag", type=int, default=5, help="mobility is measured over this many samples")
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--seed", type=int, default=None, help="base model seed (default: the model's)")
    parser.add_argument("--windows", type=int, default=1,
                        help="also compare the time averages in this many consecutive parts of the measured window")
    parser.add_argument("--resolution", type=float, default=0.10,
                        help="list observables whose detectable difference is larger than this fraction of the reference mean")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--device-index", type=int, default=None, help="GPU for openmm-coupled engines (default: OpenMM's choice)")
    parser.add_argument("--precision", default="mixed", choices=["single", "mixed", "double"])
    parser.add_argument("--out", default=None, help="write the report here (outside the repository)")
    parser.add_argument("--grade", action="store_true",
                        help="grade each comparison against the research-grade standard (chromatin_studio.sampling): "
                             "replicas then alternate two kinds of starting conformation; needs --tau and --headline")
    parser.add_argument("--tau", type=float, default=None,
                        help="with --grade: slowest relaxation time of the processes compared, in reduced time "
                             "(for example the longest configured residence, switching or RNA lifetime); without it, "
                             "or if a headline series is slower, the correlation time measured in the run is used")
    parser.add_argument("--cluster-thresholds", type=int, nargs=2, default=None, metavar=("DISSOLVED", "FORMED"),
                        help="count a large cluster as formed when the largest cluster reaches FORMED molecules and as "
                             "dissolved when it falls to DISSOLVED; adds rate.cluster_formed, rate.cluster_dissolved "
                             "and the fraction of time condensed")
    parser.add_argument("--tau-source", default="analytical", choices=["analytical", "measured", "assumed"],
                        help="where --tau comes from: a rate the model fixes, a measurement in a longer run, or an estimate")
    parser.add_argument("--headline", nargs="+", default=None,
                        help="with --grade: the observables this comparison is about, named before the run")
    parser.add_argument("--allowed-deviation", type=float, default=0.10,
                        help="with --grade: relative difference the comparison must be able to see")
    arguments = parser.parse_args(argv)
    if arguments.grade and not arguments.headline:
        raise SystemExit("--grade needs --headline (the observables the comparison is about).")
    if arguments.model:
        arguments.config = str(MODELS / f"{arguments.model}.json")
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
            task = ({**config, "seed": base + replica}, engine, arguments.steps, arguments.burn,
                    arguments.sample_every, arguments.lag, arguments.device_index, arguments.precision,
                    arguments.windows)
            if arguments.grade or arguments.cluster_thresholds:
                task += (STARTS[replica % len(STARTS)] if arguments.grade else None,
                         tuple(arguments.cluster_thresholds) if arguments.cluster_thresholds else None)
            tasks.append(task)
    results = {engine: [] for engine in arguments.engines}
    series = {engine: [] for engine in arguments.engines}
    starts = {engine: [] for engine in arguments.engines}
    step_time = None
    backends = {}
    with multiprocessing.get_context("spawn").Pool(arguments.workers) as pool:
        for engine, result, backend in pool.imap_unordered(_replica, tasks):
            if "_series" in result:
                series[engine].append(result.pop("_series"))
                starts[engine].append(result.pop("_start"))
                step_time = result.pop("_dt")
            results[engine].append(result)
            backends[engine] = backend
    reference = arguments.engines[0]
    table = compare(results, reference)
    flagged = []
    resolution = {}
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
    tests = 0
    for engine in arguments.engines[1:]:
        rows = {key: row for key, row in table[engine].items() if "z" in row}
        tests += len(rows)
        if not rows:
            continue
        worst = max(rows, key=lambda key: abs(rows[key]["z"]))
        relative = {key: row["detectable_relative"] for key, row in rows.items() if "detectable_relative" in row}
        resolved = sorted(key for key, value in relative.items() if value <= arguments.resolution)
        coarse = sorted((key for key, value in relative.items() if value > arguments.resolution),
                        key=lambda key: -relative[key])
        print(f"{engine}: largest |z| {abs(rows[worst]['z']):.1f} ({worst}); a difference of "
              f"{100 * arguments.resolution:.0f}% of the reference mean would have been detected in "
              f"{len(resolved)} of {len(relative)} observables")
        if coarse:
            print("  not resolved to that level (smallest detectable difference): "
                  + ", ".join(f"{key} {100 * relative[key]:.0f}%" for key in coarse))
        resolution[engine] = {"resolved": resolved, "not_resolved": {key: relative[key] for key in coarse}}
    unseen = max(table[engine].get("_events_not_seen", {}).get("mean", 0.0) for engine in arguments.engines)
    if unseen:
        print(f"event records overflowed between samples (up to {unseen:.0f} per replica not counted): "
              "use a smaller --sample-every for the event rates")
    chance = 1.0 - (1.0 - 2 * 0.5 * math.erfc(THRESHOLD / math.sqrt(2))) ** max(tests, 1)
    print(f"{tests} comparisons; if the engines were identical, the chance that at least one exceeds "
          f"{THRESHOLD} is about {100 * chance:.1f}% (normal approximation; more with few replicas)")
    print(f"{'ms per step':28s}" + "".join(f"{table[engine]['_ms_per_step']['mean']:>26.3f}" for engine in arguments.engines))
    for engine in arguments.engines:
        backend = backends.get(engine, {})
        where = ", ".join(f"{key} {backend[key]}" for key in ("engine", "platform", "precision", "device_name") if backend.get(key))
        print(f"backend {engine}: {where or 'not reported'}")
    if arguments.replicas < 4:
        print("fewer than 4 replicas: the standard errors, and so the z values, are unreliable")
    blocks = diagnostics = None
    if arguments.grade:
        blocks, diagnostics = grade(table, series, starts, arguments.engines, headline=arguments.headline,
                                    tau=arguments.tau, tau_source=arguments.tau_source, dt=step_time,
                                    steps=arguments.steps, burn=arguments.burn, every=arguments.sample_every,
                                    allowed=arguments.allowed_deviation)
        for engine, block in blocks.items():
            print(f"grade {engine} against {reference} on {', '.join(arguments.headline)}: {block['summary']}")
            if block["headline_missing"]:
                print(f"  not measured in this run: {', '.join(block['headline_missing'])}")
    verdict = "consistent" if not flagged else "DIFFERENT: " + ", ".join(f"{e} {k} z={z:+.1f}" for e, k, z in flagged)
    print(f"verdict (|z| <= {THRESHOLD} for every observable): {verdict}")
    if arguments.out:
        report = {"model": config.get("name"), "engines": arguments.engines, "reference": reference,
                  "replicas": arguments.replicas, "steps": arguments.steps, "burn": arguments.burn,
                  "sample_every": arguments.sample_every, "lag_samples": arguments.lag, "base_seed": base,
                  "threshold": THRESHOLD, "backends": backends, "windows": arguments.windows,
                  "resolution_level": arguments.resolution, "resolution": resolution, "comparisons": tests,
                  "table": table, "flagged": flagged, "consistent": not flagged,
                  "sampling": blocks, "headline_diagnostics": diagnostics,
                  "evidence_level": "numerical check of one implementation against another"}
        Path(arguments.out).parent.mkdir(parents=True, exist_ok=True)
        Path(arguments.out).write_text(json.dumps(report, indent=1, sort_keys=True))
    return 0 if not flagged else 1


if __name__ == "__main__":
    raise SystemExit(main())
