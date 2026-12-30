"""Sampling grade of a ``sox2_locus`` report, by the shared research-grade standard.

The label comes from ``chromatin_studio.sampling.grade`` (docs/RESEARCH_GRADE.md), the
one implementation that every study uses. This module only gathers what that function
asks for from the Sox2 runs:

relaxation time   1/e time of the autocorrelation of the label pairs' separation vectors
                  at the largest separation compared (``sampling.vector_relaxation``).
                  Runs written before the vectors were stored give the same quantity
                  from their recorded two-point mean squared displacement.
burn-in, production, replicas, drift and split R-hat of the nine headline series.
starts            replicas from the plain start against replicas from a compressed start.
time step         the companion case at half the time step (and so half the reaction
                  interval in time) against the main case.
system size       the bare chain's <R^2> at the largest separation compared against the
                  70,000-bead chain (``references/large-chain``), whose sphere has more
                  than five times the volume of these surroundings.

Three conditions of this study are added to the standard's criteria and can only lower the
label: extrusion at its physical speed, the baseline time step, and the bare-chain <R^2>
within 10% of the large chain at every recorded separation from 5 kb to the largest one
compared (a z test passes trivially when both errors are large, and one separation is not
enough: the chain among free filler beads passed at 125 kb while 16% too large at 50 kb).
Two more apply the standard's rules for companion cases: the bare chain must itself be sampled
well enough for its <R^2> to count (``bare_companion``, which also asks that the large-chain
reference is research grade at that separation), and the half-time-step case must not be
shorter than the main case.

Read-only: nothing here touches a simulation. The file is not part of the study's recorded
source hash, so a change to the grading does not invalidate a run in progress; its own hash
is written into every grade instead.
"""

import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .. import sampling
from ..loci import REFERENCES
from .run_sizing import precision_ratio, provenance, replica_mean_sem, worst, z_between

BASELINE_DT = 0.004
SURROUNDINGS_TOLERANCE = 0.10
SURROUNDINGS_FROM_KB = 5            # the rule tests every recorded separation from here to the largest compared
# The quantities that the checks against data rest on.
HEADLINE = {"r2_125": "window-averaged distance at 125 kb", "d2_alexander_sox2_scr": "Sox2 - SCR distance (Alexander)",
            "d2_alexander_control": "control pair distance", "d2_alexander_scr_control": "SCR - control distance",
            "d2_alexander_short": "14 kb pair (the subtracted floor)",
            "d2_platania_sox2_scr": "Sox2 - SCR distance (Platania)", "contacts_short": "contact decay at 5-50 kb",
            "contacts_long": "contact decay and map beyond 50 kb", "sox2_scr_contacts": "Sox2 promoter - SCR contact"}
LONG_PAIRS = ("alexander_sox2_scr", "alexander_control", "alexander_scr_control")     # 120 to 125 kb apart
SHORT_PAIR = "alexander_short"                                                        # 14 kb apart
COMPANION_HALF_DT = "_half_dt"


def source_hash():
    return hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _series(records, name):
    """Block means of one recorded scalar as (replicas, rows) and the row interval, or (None, None)."""
    usable = [r for r in records if r.get("series") and name in r["series"]["names"]]
    if not usable:
        return None, None
    column = usable[0]["series"]["names"].index(name)
    rows = min(len(r["series"]["values"]) for r in usable)
    if rows < 4:
        return None, None
    values = np.array([np.asarray(r["series"]["values"], dtype=float)[:rows, column] for r in usable])
    return values, float(np.mean([r["series"]["block_units"] for r in usable]))


def _replica_means(records, name):
    """Mean of one recorded scalar in every replica that carries it."""
    means = []
    for record in records:
        series = record.get("series")
        if series and name in series["names"] and series["values"]:
            means.append(float(np.mean(np.asarray(series["values"], dtype=float)[:, series["names"].index(name)])))
    return means


def _pair_square(record, pair):
    """Mean square distance of one label pair in one replica: from its series, else from its distance histogram."""
    found = _replica_means([record], f"d2_{pair}")
    if found:
        return found[0]
    counts = np.asarray((record.get("hist3") or {}).get(pair, []), dtype=float)
    if not counts.sum():
        return None
    centres = (np.arange(len(counts)) + 0.5) * float(record["hist_width"])
    return float(np.sum(counts * centres ** 2) / counts.sum())


def _from_vectors(records, pairs):
    """``sampling.vector_relaxation`` of the stored separation vectors of ``pairs``; None when not stored."""
    usable = [r for r in records if r.get("vectors") and all(p in r["vectors"]["pairs"] for p in pairs)]
    if not usable or len(usable) < len(records):
        return None
    rows = min(len(r["vectors"]["pairs"][pairs[0]]) for r in usable)
    if rows < 8:
        return None
    stacked = np.array([[[r["vectors"]["pairs"][p][k] for p in pairs] for k in range(rows)] for r in usable], dtype=float)
    found = sampling.vector_relaxation(stacked, float(np.mean([r["vectors"]["interval_units"] for r in usable])))
    return {"tau": found["tau"], "resolved": found["resolved"], "duration": found["duration"],
            "lower_bound": found["lower_bound"], "source": "stored separation vectors"}


def _from_msd(records, pairs):
    """The same 1/e time from the recorded two-point mean squared displacement.

    C(lag) = 1 - MSD(lag) / (2 <v^2>) is the normalized autocorrelation of the separation
    vector with no mean removed, the quantity ``sampling.vector_relaxation`` computes; here
    it is known at the recorded lags only and interpolated in log(lag) between them. The
    1/e time is resolved, as there, only in a run at least 10 times longer.
    """
    usable = [r for r in records if r.get("msd") and r["msd"]["lag_units"] and all(p in r["msd"]["pairs"] for p in pairs)
              and all(_pair_square(r, p) is not None for p in pairs)]
    if not usable:
        return None
    lags = min((r["msd"]["lag_units"] for r in usable), key=len)
    moved = np.zeros(len(lags))
    square = 0.0
    for record in usable:
        for pair in pairs:
            entry = record["msd"]["pairs"][pair]
            moved += np.asarray(entry["sum"][:len(lags)]) / np.asarray(entry["count"][:len(lags)])
            square += _pair_square(record, pair)
    correlation = 1.0 - moved / (2.0 * square)
    duration = float(min(r["time_done"] - r.get("burn_in_units", 0.0) for r in usable))
    level = math.exp(-1.0)
    below = np.nonzero(correlation <= level)[0]
    tau = None
    if below.size and below[0] > 0:
        k = int(below[0])
        fraction = (correlation[k - 1] - level) / (correlation[k - 1] - correlation[k])
        tau = float(math.exp(math.log(lags[k - 1]) + fraction * (math.log(lags[k]) - math.log(lags[k - 1]))))
    elif below.size:
        tau = float(lags[0])                    # already below 1/e at the first recorded lag: an upper bound
    return {"tau": tau, "resolved": bool(tau is not None and duration >= sampling.RESOLVED_TAU * tau),
            "duration": duration, "lower_bound": None if tau is not None else float(lags[-1]),
            "source": "recorded two-point mean squared displacement (run written before the vectors were stored)"}


def relaxation(records, pairs):
    """Relaxation of the separation vectors of ``pairs`` over the replicas of one case, or None."""
    return _from_vectors(records, list(pairs)) or _from_msd(records, list(pairs))


def _reference_r2(separation):
    reference = json.loads((REFERENCES / "large-chain" / "chain-70k-statistics.json").read_text(encoding="utf-8"))
    beads = np.log(reference["separations_beads"])
    value = float(np.exp(np.interp(math.log(separation), beads, np.log(reference["mean_square_distance"]))))
    spread = float(np.interp(math.log(separation), beads, reference["mean_square_distance_sd_over_frames"]))
    frames = len(reference.get("per_frame") or []) or 1
    return value, spread / math.sqrt(frames)


def _bare_r2(record, separation):
    seps = np.asarray(record["r2_separations"], dtype=float)
    r2 = np.asarray(record["r2_sum"], dtype=float) / record["samples"]
    return float(np.exp(np.interp(math.log(separation), np.log(seps), np.log(r2))))


def surroundings(bare_records, separation):
    """Bare-chain <R^2> at ``separation`` (beads) against the 70,000-bead chain: ratio and z."""
    if not bare_records:
        return None
    reference, reference_sem = _reference_r2(separation)
    mean, sem = replica_mean_sem([_bare_r2(r, separation) for r in bare_records])
    z = None if sem is None else sampling.compare(mean, sem, reference, reference_sem)["z"]
    return {"separation_kb": int(separation), "model": mean, "model_sem": sem, "large_chain": reference,
            "large_chain_sem": reference_sem, "ratio": mean / reference, "z": z}


def reference_label(separation):
    """Sampling label of the large-chain reference at ``separation`` kb, as its file states it.

    The file carries ``"sampling": {"label": ..., "largest_separation_kb": ...}`` once the long runs
    behind it have been graded; without that block the reference counts as preliminary.
    """
    reference = json.loads((REFERENCES / "large-chain" / "chain-70k-statistics.json").read_text(encoding="utf-8"))
    block = reference.get("sampling") or {}
    label = block.get("label", "preliminary")
    if label == "research_grade" and float(block.get("largest_separation_kb", 0)) < float(separation):
        label = "preliminary"
    return label


def bare_companion(main_records, bare_records, separation=125):
    """Is the bare chain sampled well enough for its <R^2> to stand in the size criterion?

    The standard's rules for a companion case (docs/RESEARCH_GRADE.md, "Companion cases"): never
    shorter than the main case, 8 replicas, and the compared mean shown to be equilibrated on the
    compared observable itself: two families of starts, second half against first half, split
    R-hat, each with a standard error small enough that it could have failed. The bare chain's own
    relaxation time is reported, and burn-in 5 and production 10 of it are not required.
    """
    key = f"r2_{int(separation)}"
    window = SURROUNDINGS_TOLERANCE
    rows = []

    def row(name, met, found, required):
        rows.append({"condition": name, "met": None if met is None else bool(met), "found": found, "required": required})

    row("replicas", len(bare_records) >= sampling.MIN_REPLICAS, len(bare_records), sampling.MIN_REPLICAS)
    sampled = [r["time_done"] - r["burn_in_units"] for r in bare_records if r.get("burn_in_units") is not None]
    main = [r["time_done"] - r["burn_in_units"] for r in main_records if r.get("burn_in_units") is not None]
    row("not shorter than the main case", None if not sampled or not main else min(sampled) >= min(main) - 1e-9,
        min(sampled) if sampled else None, min(main) if main else None)
    values, interval = _series(bare_records, key)
    found = sampling.series_diagnostics(values, interval) if values is not None else {}
    drift, rhat = found.get("drift_z"), found.get("rhat")
    row("second half against first half", None if drift is None else abs(drift) <= sampling.MAX_Z,
        None if drift is None else round(float(drift), 3), f"|z| <= {sampling.MAX_Z:g}")
    row("split R-hat", None if rhat is None else rhat <= sampling.MAX_RHAT,
        None if rhat is None else round(float(rhat), 3), f"<= {sampling.MAX_RHAT:g}")
    mean, sem = replica_mean_sem(_replica_means(bare_records, key))
    relative = None if mean is None or sem is None else sem / mean
    row("standard error of the mean", None if relative is None else relative <= window / 2,
        None if relative is None else round(relative, 4), f"<= {window / 2:g} of the mean")
    kinds = sorted({r.get("start", "walk") for r in bare_records})
    families = {kind: [r for r in bare_records if r.get("start", "walk") == kind] for kind in kinds}
    start_z = combined = None
    beginning = {}
    if len(kinds) == 2:
        (mean_a, sem_a), (mean_b, sem_b) = (replica_mean_sem(_replica_means(families[k], key)) for k in kinds)
        start_z = z_between(_replica_means(families[kinds[0]], key), _replica_means(families[kinds[1]], key))
        if sem_a is not None and sem_b is not None and mean:
            combined = math.hypot(sem_a, sem_b) / mean
        for kind in kinds:
            first, _ = _series(families[kind], key)
            beginning[kind] = None if first is None else float(np.mean(first[:, 0]))
    row("two families of starts", None if start_z is None else abs(start_z) <= sampling.MAX_Z,
        None if start_z is None else round(float(start_z), 3), f"|z| <= {sampling.MAX_Z:g}")
    row("start test could have failed", None if combined is None else combined <= window / 2,
        None if combined is None else round(combined, 4), f"combined standard error <= {window / 2:g} of the mean")
    label = reference_label(separation)
    row("reference is research grade at this separation", label == "research_grade", label, "research_grade")
    slow = relaxation(bare_records, LONG_PAIRS) if bare_records else None
    tau = None if slow is None else slow["tau"] if slow["tau"] is not None else slow["lower_bound"]
    burn = replica_mean_sem([r.get("burn_in_units") for r in bare_records])[0]
    own = {"tau": tau, "tau_is_lower_bound": bool(slow is not None and slow["tau"] is None),
           "burn_in_over_tau": None if not tau or burn is None else burn / tau,
           "production_over_tau": None if not tau or not sampled else min(sampled) / tau}
    return {"observable": key, "met": all(r["met"] is True for r in rows), "conditions": rows,
            "first_block_mean_by_start": beginning, "own_relaxation": own}


def _add(grade, identifier, met, found, required, note):
    """A condition of this study on top of the standard's criteria; it can only lower the label."""
    grade["criteria"].append({"id": identifier, "status": "met" if met else "not_met", "found": found,
                              "required": required, "note": note + " (condition of the sox2_locus study)"})
    if not met:
        grade["unmet"].append(identifier)
        if grade["label"] == "research_grade":
            grade["label"] = "preliminary"


def grade_report(params, pooled, main, checks, extrusion_cases):
    """The ``summary["sampling"]`` block of a report and the per-case details behind it.

    ``pooled`` maps case id to the observables of its runs; ``main`` is the case the checks
    against data were computed from; ``extrusion_cases`` are the case ids that run extruders.
    """
    records = pooled.get(main) or []
    bare = pooled.get("bare") or []
    reach = int(params.get("long_range_kb", 500))
    details = {}
    for name in dict.fromkeys([main, "bare"]):
        group = pooled.get(name) or []
        if not group:
            continue
        entry = {"replicas": len(group), "relaxation_125kb": relaxation(group, LONG_PAIRS),
                 "relaxation_14kb": relaxation(group, (SHORT_PAIR,)), "series": {}}
        for key in HEADLINE:
            values, interval = _series(group, key)
            if values is not None:
                found = sampling.series_diagnostics(values, interval)
                entry["series"][key] = {k: found[k] for k in ("mean", "sem", "tau_int", "tau_int_resolved", "n_eff",
                                                               "rhat", "drift_z")}
        details[name] = entry

    slow = details.get(main, {}).get("relaxation_125kb")
    tau = None if slow is None else slow["tau"] if slow["tau"] is not None else slow["lower_bound"]
    burn = replica_mean_sem([r.get("burn_in_units") for r in records])[0]
    sampled = [r["time_done"] - r["burn_in_units"] for r in records if r.get("burn_in_units") is not None]
    series = details.get(main, {}).get("series", {})
    drift, tests = worst([row["drift_z"] for row in series.values()])
    rhats = [row["rhat"] for row in series.values() if row["rhat"] is not None]

    kinds = sorted({r.get("start", "walk") for r in records})
    start = []
    if len(kinds) == 2:
        for key in HEADLINE:
            start.append(z_between(_replica_means([r for r in records if r.get("start", "walk") == kinds[0]], key),
                                   _replica_means([r for r in records if r.get("start", "walk") == kinds[1]], key)))
    companion = pooled.get(main + COMPANION_HALF_DT) or []
    step = [z_between(_replica_means(companion, key), _replica_means(records, key)) for key in HEADLINE] if companion else []

    size = [surroundings(bare, s) for s in dict.fromkeys([125, reach])] if bare else []
    size_z, _ = worst([row["z"] for row in size])
    equilibrated = None
    measured = [(s, details[main][key]) for s, key in ((14, "relaxation_14kb"), (125, "relaxation_125kb"))
                if main in details and details[main][key] and details[main][key]["resolved"]]
    if measured and burn is not None and sampled:
        try:
            equilibrated = sampling.equilibrated_separation([s for s, _ in measured], [row["tau"] for _, row in measured],
                                                            burn, min(sampled))["equilibrated_to_kb"]
        except (ArithmeticError, ValueError):
            equilibrated = None            # two times that do not grow with separation define no scaling law
    groups = [group for group in (records, bare, companion) if group]
    grade = sampling.grade(
        kind="steady_state", scale=params.get("scale_name"), tau=tau, tau_source=None if tau is None else "measured",
        tau_resolved=None if slow is None else slow["resolved"], burn_in=burn, production=min(sampled) if sampled else None,
        replicas=len(records) or None, independent_starts=True if records else None,
        drift_z=drift, rhat=max(rhats, default=None), start_z=worst(start)[0], timestep_z=worst(step)[0],
        size_z=size_z, tests=max(1, tests, len(HEADLINE) if series else 1), largest_separation_kb=float(reach),
        equilibrated_to_kb=equilibrated, precision_ratio=precision_ratio(checks),
        provenance_clean=provenance(groups, 1) if groups else None)

    running = [name for name in extrusion_cases if pooled.get(name)]
    _add(grade, "extrusion_speed", not running or params["time_compression"] == 1,
         float(params["time_compression"]), "time_compression 1", "extrusion at its physical speed relative to chain motion")
    _add(grade, "baseline_time_step", params["dt"] <= BASELINE_DT + 1e-12, float(params["dt"]), f"dt <= {BASELINE_DT:g}",
         "time step no larger than the baseline's")
    if size:
        # Every recorded separation from SURROUNDINGS_FROM_KB to the largest one compared, not that one alone:
        # stage 1 of the production runs passed at 125 kb (9%) while the chain among free filler beads was
        # 16% too large at 50 kb. The standard's size test above keeps its own separations.
        recorded = sorted({int(s) for record in bare for s in record.get("r2_separations", [])
                           if SURROUNDINGS_FROM_KB <= s <= reach})
        every = size + [surroundings(bare, s) for s in recorded if s not in {row["separation_kb"] for row in size}]
        worst_ratio = max(every, key=lambda row: abs(row["ratio"] - 1.0))
        _add(grade, "surroundings", abs(worst_ratio["ratio"] - 1.0) <= SURROUNDINGS_TOLERANCE,
             round(worst_ratio["ratio"], 3), f"within {SURROUNDINGS_TOLERANCE:.0%} of the 70,000-bead chain",
             f"bare-chain <R^2> over the large-chain value at every recorded separation from {SURROUNDINGS_FROM_KB} kb; "
             f"largest deviation at {worst_ratio['separation_kb']} kb")
        size = sorted(every, key=lambda row: row["separation_kb"])
    else:
        _add(grade, "surroundings", False, None, f"within {SURROUNDINGS_TOLERANCE:.0%} of the 70,000-bead chain",
             "not tested: needs the bare case")
    companion_state = bare_companion(records, bare) if bare else None
    if companion_state is None:
        _add(grade, "bare_companion", False, None, "every condition of a companion case", "not tested: needs the bare case")
    else:
        failing = [r["condition"] for r in companion_state["conditions"] if r["met"] is not True]
        _add(grade, "bare_companion", companion_state["met"],
             "all met" if not failing else "not shown: " + ", ".join(failing), "every condition of a companion case",
             "the bare chain behind the size criterion: replicas, length, drift, R-hat, two starts, power, reference")
    if companion and records:
        shortest = min(r["time_done"] - r["burn_in_units"] for r in companion if r.get("burn_in_units") is not None)
        needed = min(sampled) if sampled else None
        _add(grade, "half_step_companion_length", needed is not None and shortest >= needed - 1e-9, shortest, needed,
             "the half-time-step case is never shorter than the main case")
    if grade["label"] != "smoke":
        reasons = "; ".join(
            f"{c['id']} {c['status'].replace('_', ' ')}" + (f" ({c['found']} found, {c['required']} required)"
                                                            if c["found"] is not None else "")
            for c in grade["criteria"] if c["id"] in grade["unmet"])
        grade["summary"] = grade["label"].replace("_", " ") + (f": {reasons}" if reasons else "")
    grade["relaxation"] = {"pairs": list(LONG_PAIRS), **(slow or {"tau": None, "resolved": False})}
    grade["surroundings"] = size
    grade["bare_companion"] = companion_state
    grade["starts"] = kinds
    grade["half_time_step_companion_replicas"] = len(companion)
    grade["grade_source_sha256"] = source_hash()
    return grade, details
