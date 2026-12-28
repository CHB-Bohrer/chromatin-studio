"""Do the sticky enhancer/promoter beads of the 1 kb model form one permanent hub?

The Jusuf 2026 mapping gives 11 beads of the 2 Mb unit a mutual well of 4.8 kT at radius 2 (pair
minimum -3 kT). That is 12.8 times the depth the bounded 3 kT core can balance
(``chromatin_studio/stability.py``), and all 11 beads together fit into one bead's volume at about
-150 kT. This tool measures on the engine what the static limit cannot say: whether the hub forms
in a run, and whether it comes apart again.

Arms (the model is ``jusuf2026_1kb`` as shipped, loop extrusion on; only the EP-EP well differs):

    published   4.8 kT at radius 2 (the mapping of the published 3 kT)
    capped      0.8 of the collapse depth at radius 2 (0.3 kT)
    none        no EP-EP well (the source's background run for E-P contacts)

Starts: ``walk`` is the engine's own start. ``hub`` first pulls the 11 beads together with a wide,
temporary well, then switches to the arm's well; the record starts at the switch. A hub that is
only metastable is not found from a walk in a short run, so both are needed.

    python tools/calibration/ep-stickiness/hub_test.py run --arm published --start walk --out <folder>
    python tools/calibration/ep-stickiness/hub_test.py report --out <folder> --json <summary.json>

``<folder>`` is run data and belongs outside the repository (``runs_dir`` of ``local_paths.yaml``).
Each replica writes an exact checkpoint every few minutes and continues from it when the command
is repeated. Compiled engine at a reaction interval of 1 (the reference scheme).
"""
import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from chromatin_studio import checkpoint, sampling, stability                      # noqa: E402
from chromatin_studio.schema import JUSUF2026, jusuf2026_config, jusuf2026_ep_rule      # noqa: E402

# Hub start: temporary wells of shrinking radius pull the 11 beads together. The first reaches across
# the sphere; the next one takes over once every pair is well inside it.
GATHER_STRENGTH, GATHER_RADII = 30.0, (30.0, 12.0, 6.0, 3.0)
GATHER_BLOCK, GATHER_LIMIT, GATHER_INSIDE, GATHER_DONE = 5000, 600000, 0.6, 1.5
ARMS = ("published", "capped", "none")
NEAR = ((745, 775), (775, 833), (745, 833))      # the three elements inside the CTCF loop 724-866


def arm_rules(arm):
    return [] if arm == "none" else [jusuf2026_ep_rule(arm)]


def gather_rule(radius):
    return {"a": "EP", "b": "EP", "min_separation": 3, "strength": GATHER_STRENGTH, "radius": float(radius)}


def model(arm, seed, hub):
    config = jusuf2026_config(ep_attraction=False)
    config["seed"] = int(seed)
    config["chromatin"]["state_interactions"] = [gather_rule(GATHER_RADII[0])] if hub else arm_rules(arm)
    return config


def set_rules(run, rules):
    """Replace the mark wells of a running compiled simulation (positions and extruders are kept)."""
    run.reference.chrom["state_interactions"] = [dict(rule) for rule in rules]
    run._static = run._static_arrays()
    run.resync()


def sticky_beads(run):
    return np.array(JUSUF2026["sticky_elements"], dtype=int)


def _save_series(path, positions, meta):
    scratch = path.with_name(path.name + ".writing.npz")
    np.savez_compressed(scratch, positions=np.asarray(positions, dtype=np.float32), meta=json.dumps(meta))
    scratch.replace(path)


def run_replica(job):
    import warnings

    from chromatin_studio.compiled import CompiledSimulation

    warnings.simplefilter("ignore", stability.AttractionStabilityWarning)
    out, arm, start, replica = Path(job["out"]), job["arm"], job["start"], job["replica"]
    stem = f"{arm}-{start}-r{replica:02d}"
    series, state, done = out / f"{stem}.npz", out / f"{stem}.cschk", out / f"{stem}.done"
    if done.exists():
        return stem, "already finished"
    seed = job["seed"] + 1000 * ARMS.index(arm) + 100 * (start == "hub") + replica
    every, samples = job["sample_every"], job["steps"] // job["sample_every"]
    began = time.time()
    if state.exists() and series.exists():
        run = checkpoint.load(state)
        with np.load(series) as stored:
            meta = json.loads(str(stored["meta"]))
            kept = (int(run.step_count) - meta["gather_steps"]) // every
            positions = list(stored["positions"][:kept])
    else:
        run = CompiledSimulation(model(arm, seed, start == "hub"), reaction_interval=1)
        meta = {"arm": arm, "start": start, "replica": replica, "seed": seed, "dt": float(run.dt),
                "sample_every": every, "gather_steps": 0, "gather_span": None, "rules": arm_rules(arm),
                "engine": "compiled", "reaction_interval": 1, "substeps": int(run.substeps)}
        if start == "hub":
            beads, stage = sticky_beads(run), 0
            while run.step_count < GATHER_LIMIT:
                run.step(GATHER_BLOCK)
                x = run.positions[beads]
                span = float(np.max(np.linalg.norm(x[:, None] - x[None], axis=-1)))
                if stage + 1 < len(GATHER_RADII) and span < GATHER_INSIDE * GATHER_RADII[stage + 1]:
                    stage += 1
                    set_rules(run, [gather_rule(GATHER_RADII[stage])])
                elif span < GATHER_DONE:
                    break
            meta.update(gather_steps=int(run.step_count), gather_span=span, gathered=bool(span < GATHER_DONE),
                        gather_wells={"strength": GATHER_STRENGTH, "radii": list(GATHER_RADII)})
            set_rules(run, arm_rules(arm))
            meta["substeps"] = int(run.substeps)
        positions = []
    beads = sticky_beads(run)
    last = time.time()
    while len(positions) < samples:
        run.step(every)
        positions.append(np.array(run.positions[beads], dtype=np.float32))
        if time.time() - last > job["checkpoint_s"]:
            _save_series(series, positions, meta)
            checkpoint.save(run, state)
            last = time.time()
    meta["wall_s"] = meta.get("wall_s", 0.0) + time.time() - began
    _save_series(series, positions, meta)
    done.write_text("finished\n")
    state.unlink(missing_ok=True)
    return stem, f"{samples} samples in {time.time() - began:.0f} s"


def command_run(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = [{"out": str(out), "arm": args.arm, "start": args.start, "replica": k, "seed": args.seed,
             "steps": args.steps, "sample_every": args.sample_every, "checkpoint_s": 60.0 * args.checkpoint_min}
            for k in range(args.replicas)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for stem, note in pool.map(run_replica, jobs):
            print(stem, note, flush=True)


# ---------------------------------------------------------------------------------------------- analysis
def largest_cluster(distance, link):
    """Size of the largest group of beads connected by distances below ``link`` (per sample)."""
    reach = (distance < link).astype(np.int32)
    for _ in range(4):                       # 2^4 = 16 steps cover any path among 11 beads
        reach = (reach @ reach > 0).astype(np.int32)
    return reach.sum(axis=-1).max(axis=-1)


def replica_record(path, link, radii):
    with np.load(path) as stored:
        x, meta = stored["positions"].astype(float), json.loads(str(stored["meta"]))
    beads = list(JUSUF2026["sticky_elements"])
    distance = np.linalg.norm(x[:, :, None] - x[:, None], axis=-1)
    n = distance.shape[1]
    upper = np.triu_indices(n, 1)
    pairs = distance[:, upper[0], upper[1]]
    cluster = largest_cluster(distance, link)
    centre = x.mean(axis=1, keepdims=True)
    half = len(x) // 2
    record = {
        "meta": meta, "samples": len(x), "time": len(x) * meta["sample_every"] * meta["dt"],
        "cluster": cluster, "rg": np.sqrt(((x - centre) ** 2).sum(-1).mean(-1)),
        "close": (pairs < 0.5).sum(1),          # pairs nearer than half a bead diameter
        "vectors": x[half:, upper[0], :] - x[half:, upper[1], :],
        "contact": {str(r): (pairs[half:] < r).mean(0) for r in radii},
        "contact_first": {str(r): (pairs[:half] < r).mean(0) for r in radii},
        "near": [int(np.flatnonzero((upper[0] == beads.index(a)) & (upper[1] == beads.index(b)))[0]) for a, b in NEAR],
    }
    return record


def _mean_sem(values):
    values = np.asarray(values, dtype=float)
    sem = float(values.std(ddof=1) / math.sqrt(len(values))) if len(values) > 1 else float("nan")
    return {"mean": float(values.mean()), "sem": sem, "replicas": int(len(values))}


def _ratio(a, b):
    """a / b with the standard error from both (replica means, independent arms)."""
    if not b["mean"]:
        return {"ratio": None, "sem": None}
    ratio = a["mean"] / b["mean"]
    sem = abs(ratio) * math.sqrt((a["sem"] / a["mean"]) ** 2 + (b["sem"] / b["mean"]) ** 2) if a["mean"] else float("nan")
    return {"ratio": ratio, "sem": sem}


def command_report(args):
    out = Path(args.out)
    radii = (1.5, 3.0)
    groups = {}
    for path in sorted(out.glob("*-r[0-9][0-9].npz")):
        if not path.with_suffix(".done").exists():
            continue
        arm, start, _ = path.stem.rsplit("-", 2)
        groups.setdefault((arm, start), []).append(replica_record(path, args.link, radii))
    if not groups:
        raise SystemExit(f"No finished replicas in {out}.")
    report = {"model": "jusuf2026_1kb (2,000 beads, loop extrusion on), compiled engine, reaction interval 1",
              "link": args.link, "contact_radii": list(radii), "near_pairs_kb": [b - a for a, b in NEAR],
              "collapse_depth": stability.collapse_depth(2.0 * JUSUF2026["repulsion_kT"], 1.0, JUSUF2026["attraction_radius"]),
              "rules": {arm: arm_rules(arm) for arm in ARMS}, "groups": {}}
    for (arm, start), records in sorted(groups.items()):
        meta = records[0]["meta"]
        beads = len(JUSUF2026["sticky_elements"])
        row = {"arm": arm, "start": start, "replicas": len(records), "time_per_replica": records[0]["time"],
               "steps_per_replica": records[0]["samples"] * meta["sample_every"], "dt": meta["dt"],
               "substeps": meta["substeps"],
               "largest_cluster_final": [int(np.round(np.median(r["cluster"][-20:]))) for r in records],
               "largest_cluster_max": [int(r["cluster"].max()) for r in records],
               "share_of_time_cluster_3": _mean_sem([(r["cluster"] >= 3).mean() for r in records]),
               "share_of_time_cluster_4": _mean_sem([(r["cluster"] >= 4).mean() for r in records]),
               "share_of_time_all_together": _mean_sem([(r["cluster"] >= beads).mean() for r in records]),
               "radius_of_gyration_last_tenth": _mean_sem([r["rg"][-len(r["rg"]) // 10:].mean() for r in records]),
               "pairs_within_half_diameter_last_tenth": _mean_sem([r["close"][-len(r["close"]) // 10:].mean() for r in records]),
               # largest cluster and radius of gyration of the 11 beads in 40 consecutive parts of the run, per replica
               "course_time": [float(part.mean()) for part in np.array_split(
                   (np.arange(records[0]["samples"]) + 1) * meta["sample_every"] * meta["dt"], 40)],
               "cluster_course": [[round(float(part.mean()), 2) for part in np.array_split(r["cluster"], 40)] for r in records],
               "rg_course": [[round(float(part.mean()), 3) for part in np.array_split(r["rg"], 40)] for r in records]}
        if start == "hub":
            row["gather_steps"] = [r["meta"]["gather_steps"] for r in records]
            row["gather_span"] = [round(r["meta"]["gather_span"], 3) for r in records]
            # time until the hub first holds fewer than all beads / fewer than half of them
            for name, level in (("first_loss_time", beads), ("half_gone_time", (beads + 1) // 2)):
                times = []
                for r in records:
                    below = np.flatnonzero(r["cluster"] < level)
                    times.append(None if not below.size else float((below[0] + 1) * meta["sample_every"] * meta["dt"]))
                row[name] = times
        contact = {}
        for radius in radii:
            key = str(radius)
            per = np.array([r["contact"][key] for r in records])            # replicas x pairs, second half of the run
            first = np.array([r["contact_first"][key] for r in records])
            near = records[0]["near"]
            contact[key] = {"all_pairs": _mean_sem(per.mean(1)), "near_pairs": _mean_sem(per[:, near].mean(1)),
                            "each_near_pair": [_mean_sem(per[:, k]) for k in near],
                            "all_pairs_first_half": _mean_sem(first.mean(1)),
                            "near_pairs_first_half": _mean_sem(first[:, near].mean(1))}
        row["contact"] = contact
        # How well sampled: the label of docs/RESEARCH_GRADE.md. The slowest vectors are the far pairs.
        vectors = np.array([r["vectors"] for r in records])                  # replicas x samples x pairs x 3
        interval = meta["sample_every"] * meta["dt"]
        relaxation = sampling.vector_relaxation(vectors, sample_interval=interval)
        tau, resolved = relaxation["tau"], relaxation["resolved"]
        half_time = records[0]["time"] / 2
        halves = np.array([[r["contact_first"]["3.0"].mean(), r["contact"]["3.0"].mean()] for r in records])
        drift = halves[:, 1] - halves[:, 0]
        drift_z = float(abs(drift.mean()) / (drift.std(ddof=1) / math.sqrt(len(drift)))) if len(drift) > 1 and drift.std() else None
        row["sampling"] = sampling.grade(kind="steady_state", scale="short test", tau=tau,
                                         tau_source="measured" if tau else None, tau_resolved=resolved,
                                         burn_in=half_time, production=half_time, replicas=len(records),
                                         independent_starts=1, drift_z=drift_z)
        row["relaxation_time"] = tau
        report["groups"][f"{arm}/{start}"] = row
    walk = {arm: report["groups"].get(f"{arm}/walk") for arm in ARMS}
    comparison = {}
    for radius in radii:
        key = str(radius)
        for scope in ("near_pairs", "all_pairs"):
            entry = {}
            for arm in ARMS:
                if walk[arm]:
                    entry[arm] = walk[arm]["contact"][key][scope]
            if walk["none"]:
                for arm in ("published", "capped"):
                    if walk[arm]:
                        entry[f"{arm}_over_none"] = _ratio(entry[arm], entry["none"])
            comparison[f"radius_{key}/{scope}"] = entry
    report["contact_comparison_walk_start_second_half"] = comparison
    text = json.dumps(report, indent=1, default=float)
    if args.json:
        Path(args.json).write_text(text + "\n")
    for name, row in report["groups"].items():
        print(f"{name}: {row['replicas']} replicas x {row['steps_per_replica']:,} steps ({row['time_per_replica']:.0f} time units); "
              f"largest cluster at the end {row['largest_cluster_final']}, largest seen {row['largest_cluster_max']}; "
              f"label {row['sampling']['label']}")
        if row["start"] == "hub":
            print(f"    gathered in {row['gather_steps']} steps; first loss at {row['first_loss_time']}; half gone at {row['half_gone_time']}")
    for name, entry in comparison.items():
        print(name, {k: (round(v["mean"], 4), round(v["sem"], 4)) if "mean" in v else (None if v["ratio"] is None else (round(v["ratio"], 2), round(v["sem"], 2)))
                     for k, v in entry.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run")
    run.add_argument("--arm", choices=ARMS, required=True)
    run.add_argument("--start", choices=("walk", "hub"), default="walk")
    run.add_argument("--out", required=True)
    run.add_argument("--replicas", type=int, default=8)
    run.add_argument("--steps", type=int, default=2_000_000)
    run.add_argument("--sample-every", type=int, default=500)
    run.add_argument("--seed", type=int, default=20261226)
    run.add_argument("--workers", type=int, default=4)
    run.add_argument("--checkpoint-min", type=float, default=5.0)
    run.set_defaults(action=command_run)
    report = commands.add_parser("report")
    report.add_argument("--out", required=True)
    report.add_argument("--json")
    report.add_argument("--link", type=float, default=1.5, help="beads nearer than this belong to one cluster")
    report.set_defaults(action=command_report)
    args = parser.parse_args()
    args.action(args)


if __name__ == "__main__":
    main()
