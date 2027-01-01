"""Are the time windows of one replica independent samples? Check for the CTCF scan.

    python docs/paper/analysis/window_independence.py --run <output folder of the study run>

The CTCF scan of ``region_influence`` tests every matrix entry with a t-test over the effect
windows of all replicas (``sample_unit: window``): 16 replicas of 16 windows are 256 samples.
That is right only if two windows of one replica are as unrelated as two windows of different
replicas. This script measures it from the raw results of a finished run and repeats every
count with the replica as the unit, which needs no such assumption.

Measured per observable, over all entries of the matrix and of the control arm:

* variance ratio: windows per replica x variance of the replica means, divided by the mean
  variance of the windows inside a replica. It is 1 on average for exchangeable windows and
  is the factor by which the squared standard error of the window test is too small.
* lag-1 correlation of consecutive windows inside a replica.

Both are compared with the same statistic after shuffling (all windows across replicas for the
ratio, the window order inside each replica for the correlation); entries share bins and the
baseline arm, so the shuffle moves whole windows and keeps those relations.

Reads ``plan.json`` and ``raw/*.json`` of the run; writes one small JSON file for the paper
(``docs/paper/data/influence-window-independence.json``). Runs no simulation. The shuffles use
their own random generator.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
sys.path.insert(0, str(HERE.parents[2]))

from chromatin_studio import influence, sampling  # noqa: E402
from chromatin_studio.components import region_influence  # noqa: E402

OBSERVABLES = ("cohesin_legs", "loop_coverage")
MAIN, COMPANION = "ctcf_scan", "ctcf_scan_half_interval"


def variance_ratio(values):
    """``values[replica, window, entry]``: W x variance of replica means over mean within-replica variance."""
    windows = values.shape[1]
    between = windows * values.mean(axis=1).var(axis=0, ddof=1)
    within = values.var(axis=1, ddof=1).mean(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(within > 0, between / within, np.nan)


def lag_one(values):
    """Correlation of consecutive windows inside a replica, pooled over replicas, per entry."""
    centred = values - values.mean(axis=1, keepdims=True)
    products = (centred[:, 1:] * centred[:, :-1]).sum(axis=(0, 1))
    squares = (centred ** 2).sum(axis=(0, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(squares > 0, products / squares, np.nan)


def block_mean_correlation(ratio):
    """Lag-1 correlation of means over windows of length ``ratio`` memory times, for exponential memory."""
    return (1.0 - math.exp(-ratio)) ** 2 / (2.0 * (ratio - 1.0 + math.exp(-ratio)))


def differences(group, perturbations, observable):
    """Paired differences ``[replica, window, entry]``: every perturbation row, then the control arm."""
    base = np.array([r["arms"][influence.BASELINE_ARM]["bins"][observable] for r in group], dtype=float)
    rows = [np.array([r["arms"][p["id"]]["bins"][observable] for r in group], dtype=float) - base for p in perturbations]
    null = np.array([r["arms"][influence.NULL_ARM]["bins"][observable] for r in group], dtype=float) - base
    return np.concatenate(rows + [null], axis=2)


def shuffled(values, statistic, rng, count, across):
    replicas, windows = values.shape[:2]
    out = np.empty(count)
    flat = values.reshape(replicas * windows, -1)
    for index in range(count):
        if across:
            sample = flat[rng.permutation(replicas * windows)].reshape(values.shape)
        else:
            sample = np.stack([values[r][rng.permutation(windows)] for r in range(replicas)])
        out[index] = np.nanmean(statistic(sample))
    return out


def independence(values, rng, count):
    ratio, lag = float(np.nanmean(variance_ratio(values))), float(np.nanmean(lag_one(values)))
    ratio_null = shuffled(values, variance_ratio, rng, count, across=True)
    lag_null = shuffled(values, lag_one, rng, count, across=False)
    return {
        "entries": int(np.isfinite(variance_ratio(values)).sum()),
        "variance_ratio": ratio, "variance_ratio_shuffled": float(ratio_null.mean()),
        "variance_ratio_shuffled_95": [float(v) for v in np.percentile(ratio_null, [2.5, 97.5])],
        "variance_ratio_p": float((np.sum(ratio_null >= ratio) + 1) / (count + 1)),
        "standard_error_factor": math.sqrt(ratio / float(ratio_null.mean())),
        "lag1": lag, "lag1_shuffled": float(lag_null.mean()),
        "lag1_shuffled_95": [float(v) for v in np.percentile(lag_null, [2.5, 97.5])],
        "lag1_excess": lag - float(lag_null.mean()),
        "lag1_p": float((np.sum(lag_null >= lag) + 1) / (count + 1))}


def counts(report):
    """The scan's counts from one influence report, as ``region_influence._ctcf`` forms them."""
    legs, coverage = report["observables"]["cohesin_legs"], report["observables"]["loop_coverage"]
    passed, missed = [], []
    for p in report["perturbations"]:
        row = legs["rows"][p["id"]]
        own = region_influence._own_bins(report, p)
        (passed if any(b in row["significant"] and row["delta"][b] < 0 for b in own) else missed).append(p["source"][0])
    distances = [coverage["rows"][p["id"]]["distance_kb"][b] for p in report["perturbations"]
                 for b in coverage["rows"][p["id"]]["significant"]]
    return {"samples": report["statistics"]["samples"], "direct_hits": len(passed), "sites": len(report["perturbations"]),
            "direct_missed_beads": missed,
            "legs_significant": sum(len(legs["rows"][p["id"]]["significant"]) for p in report["perturbations"]),
            "control_entries_passing": sum(int(record["null_significant"] or 0)
                                           for record in report["observables"].values() if record["kind"] == "bin"),
            "loop_coverage_significant": len(distances), "loop_coverage_within_100kb": sum(d <= 100 for d in distances),
            "loop_coverage_farthest_kb": max(distances) if distances else None}


def recurrence(scan, companion, observable, near_kb=100.0):
    """Significant entries of ``scan`` that are significant with the same sign in ``companion``, by distance."""
    out = {name: {"scan": 0, "companion": 0, "both": 0} for name in ("near", "far")}
    farthest = None
    for p in scan["perturbations"]:
        a, b = scan["observables"][observable]["rows"][p["id"]], companion["observables"][observable]["rows"][p["id"]]
        for index, distance in enumerate(a["distance_kb"]):
            name = "near" if distance <= near_kb else "far"
            in_a, in_b = index in a["significant"], index in b["significant"]
            out[name]["scan"] += in_a
            out[name]["companion"] += in_b
            if in_a and in_b and a["delta"][index] * b["delta"][index] > 0:
                out[name]["both"] += 1
                farthest = distance if farthest is None else max(farthest, distance)
    out["near_kb"] = near_kb
    out["farthest_in_both_kb"] = farthest
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", required=True, help="output folder of a region_influence run that holds the CTCF scan")
    parser.add_argument("--output", default=str(DATA / "influence-window-independence.json"))
    parser.add_argument("--shuffles", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261229)
    args = parser.parse_args()
    run = Path(args.run)
    plan = json.loads((run / "plan.json").read_text(encoding="utf-8"))
    params = plan["parameters"]
    raw = [json.loads(path.read_text(encoding="utf-8")) for path in sorted((run / "raw").glob("*.json"))]
    rng = np.random.default_rng(args.seed)
    out = {"study": plan["study"], "scale": plan["scale"], "plan_created_utc": plan["created_utc"],
           "source_sha256": plan["source_sha256"], "shuffles": args.shuffles, "shuffle_seed": args.seed, "cases": {}}
    reports, own_bins = {}, {}
    for case in plan["cases"]:
        if not case["id"].startswith("ctcf_scan"):
            continue
        results = sorted((r for r in raw if r["case"]["id"] == case["id"] and r.get("complete")), key=lambda r: r["replica"])
        group = [r["observables"]["replicate"] for r in results]
        if len(group) < 3:
            continue
        config, spec = region_influence.setup(params, case)
        by_unit = {unit: influence.analyze_replicates(config, dict(spec, sample_unit=unit), group)
                   for unit in ("window", "replicate")}
        reports[case["id"]] = by_unit
        interval = float(spec["reaction_interval"])
        residence = 1.0 / float(config["cohesin"]["off_rate"])
        window_time = spec["steps"] * interval / spec["windows"]
        perturbations = by_unit["window"]["perturbations"]
        block = {"replicas": len(group), "windows": int(spec["windows"]), "seeds": [r["seed"] for r in results],
                 "window_in_residence_times": window_time / residence,
                 "lag1_expected_exponential_memory": block_mean_correlation(window_time / residence),
                 "counts": {unit: counts(report) for unit, report in by_unit.items()}, "observables": {}}
        for observable in OBSERVABLES:
            block["observables"][observable] = independence(differences(group, perturbations, observable), rng, args.shuffles)
        # The site's own bin, chosen as the study's sampling grade chooses it.
        legs = by_unit["window"]["observables"]["cohesin_legs"]["rows"]
        own = {p["id"]: min(region_influence._own_bins(by_unit["window"], p), key=lambda b, p=p: legs[p["id"]]["delta"][b])
               for p in perturbations}
        own_bins[case["id"]] = own
        capture = {b["bead"]: b["stall_probability"] for b in config["chromatin"]["barriers"]}
        loss = [-legs[p["id"]]["delta"][own[p["id"]]] for p in perturbations]
        rho = stats.spearmanr([capture[p["source"][0]] for p in perturbations], loss)
        block["direct_loss_legs"] = {str(p["source"][0]): value for p, value in zip(perturbations, loss)}
        block["capture_probability"] = {str(p["source"][0]): capture[p["source"][0]] for p in perturbations}
        block["loss_against_capture_spearman"] = float(rho.statistic)
        # Second half against first half with the replica as the unit.
        legs_values = differences(group, perturbations, "cohesin_legs")
        bins = by_unit["window"]["bins"]["count"]
        half = spec["windows"] // 2
        drift = []
        for index, p in enumerate(perturbations):
            series = legs_values[:, :, index * bins + own[p["id"]]]
            change = series[:, half:2 * half].mean(axis=1) - series[:, :half].mean(axis=1)
            spread = change.std(ddof=1) / math.sqrt(len(change))
            drift.append(float(change.mean() / spread) if spread > 0 else None)
        block["stationarity_z_replica_unit"] = max(abs(z) for z in drift if z is not None)
        out["cases"][case["id"]] = block
    if MAIN in reports and COMPANION in reports:
        # Half the reaction interval against the scan, with standard errors over replicas.
        z = []
        for identifier, b in own_bins[MAIN].items():
            a = reports[MAIN]["replicate"]["observables"]["cohesin_legs"]["rows"][identifier]
            c = reports[COMPANION]["replicate"]["observables"]["cohesin_legs"]["rows"][identifier]
            z.append(sampling.compare(c["delta"][b], c["sem"][b], a["delta"][b], a["sem"][b])["z"])
        out["half_interval_z_replica_unit"] = max(abs(v) for v in z if v is not None)
        # The standard's limit for the worst of several comparisons, without the small-sample
        # allowance of version 1.2 (the stricter of the two limits).
        out["z_limit"] = sampling.z_limit(len(z))
        out["z_comparisons"] = len(z)
        # Which significant entries of the scan are significant again in the companion, an independent
        # run of the same model (it differs only in the reaction interval)?
        out["recurrence"] = {unit: {observable: recurrence(reports[MAIN][unit], reports[COMPANION][unit], observable)
                                    for observable in OBSERVABLES} for unit in ("window", "replicate")}
    Path(args.output).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for name, block in out["cases"].items():
        print(name, json.dumps({"counts": block["counts"],
                                "observables": {k: {m: round(v, 4) if isinstance(v, float) else v for m, v in o.items()}
                                                for k, o in block["observables"].items()},
                                "window_in_residence_times": block["window_in_residence_times"],
                                "lag1_expected": round(block["lag1_expected_exponential_memory"], 4),
                                "spearman": round(block["loss_against_capture_spearman"], 3),
                                "stationarity_z_replica_unit": round(block["stationarity_z_replica_unit"], 3)}, indent=1))
    print("half_interval_z_replica_unit", out.get("half_interval_z_replica_unit"), "limit", out.get("z_limit"))
    print("recurrence", json.dumps(out.get("recurrence")))
    print("wrote", args.output)


if __name__ == "__main__":
    main()
