"""How much does one region change another? Paired perturbation scans.

The influence readout (``chromatin_studio.influence``) perturbs one region,
runs the perturbed model next to an untouched copy that starts from the same
state, and reports the difference at every other region with an error and a
false-discovery rate. This study exercises it on two mechanisms whose answer
is partly known in advance, so the readout itself can be judged:

* ``ctcf_scan``: the Jusuf 2026 1 kb loop-extrusion model (2 Mb, 14 CTCF
  sites) as a 1D process (frozen coordinates). Every CTCF site is deleted in
  turn. Known in advance: stalled cohesin legs must disappear at the deleted
  site; the control arm, which changes nothing, must show no effect. Not
  known in advance: how far along the chain loop coverage changes.
* ``domain_coupling``: a short 1 kb chain in 3D with three sticky domains A,
  B and C (mark-selective attraction). The mark of A, then of B, is erased
  and held. Known in advance: the erased domain loses contacts. Not known in
  advance: what happens to contacts between the two domains that were not
  touched, a third-party effect of one region on the relation of two others.

Each runner replica is one influence replicate (baseline, control arm and
every perturbation from one starting state). Evidence is numerical: the
positive and negative controls test the readout, and the influence values are
properties of the configured models in reduced units, not measurements.
"""

import hashlib
import math
from pathlib import Path

import numpy as np

from scipy import stats

from .. import influence, sampling, stability, surroundings
from ..schema import jusuf2026_config, preset_config
from .core import NUMERICAL, check, figure, matrix, series, source, validated
from .run_sizing import (RunStore, advance, backend, make_engine, precision_ratio, provenance, replica_index, replica_mean_sem,
                         set_positions, source_hash, worst, z_between)

STUDY = {
    "id": "region_influence",
    "title": "Influence between regions: paired perturbation scans",
    "components": ["influence readout", "loop extrusion", "mark-selective attraction"],
    "question": "Does the paired-run influence readout recover effects that are known in advance with a clean "
                "control, and how far do a deleted CTCF site and an erased sticky domain reach?",
    "evidence": [NUMERICAL],
    "sources": [
        source("Jusuf et al. (2026) Nat. Struct. Mol. Biol.", "https://doi.org/10.1038/s41594-026-01819-2",
               "The 2 Mb loop-extrusion model with 14 CTCF sites and the 1 kb polymer parameters.",
               used_as="source model"),
    ],
    "scales": {
        "smoke": {
            "scale_name": "smoke",
            "ctcf": {"sites": 3, "burn_in_steps": 200, "steps": 800, "sample_every": 10, "windows": 2,
                     "reaction_interval": 4.0, "bin_beads": 20},
            "domains": {"beads": 120, "domain_beads": 20, "gap_beads": 15, "strength": 0.8, "burn_in_steps": 300,
                        "steps": 300, "sample_every": 30, "windows": 2, "bin_beads": 10},
            "fdr": 0.1, "replicas": 2, "seed": 2026},
        # Sized for a few CPU cores (about three hours of core time).
        "standard": {
            "ctcf": {"sites": None, "burn_in_steps": 8000, "steps": 320000, "sample_every": 10, "windows": 16,
                     "reaction_interval": 4.0, "bin_beads": 20},
            "domains": {"beads": 240, "domain_beads": 30, "gap_beads": 20, "strength": 0.6, "burn_in_steps": 60000,
                        "steps": 60000, "sample_every": 50, "windows": 4, "bin_beads": 10},
            "fdr": 0.1, "replicas": 8, "seed": 2026},
        # For the project's research-grade standard.
        # CTCF scan (1D, frozen coordinates): burn-in of 5.3 cohesin residence times, 170 per arm,
        # 16 replicas, and a companion case at half the reaction interval.
        # Domain test (3D): a shorter chain among filler beads (surroundings sized for the A-C
        # separation), arms started from one equilibrated state with independent noise on the
        # compiled engine, run lengths in units of ``tau_estimate`` (the report grades against the
        # relaxation time it measures). Companion cases: a 10 kT core (owner's decision of
        # 2026-12-25), doubled surroundings, half the time step.
        # Attraction: the bounded soft core balances a well of radius R only up to the collapse depth
        # repulsion/2 * (diameter/R)^3 = 0.375 kT at R = 2 (``collapse_ratio``); above it a group of
        # marked beads compacts without a limiting density. The well is 0.3 kT, 0.8 of that depth,
        # with a negative second virial coefficient (-0.21 bead volumes): net attractive, bounded.
        # Design pilots on 2026-12-25 (bare chain, four seeds of 12,000 time units; not evidence):
        # 16 kb domains shrink about 10% and touch each other 3 to 4 times as often as unmarked
        # chain, contacts last 200 to 400 time units; at 0.45 kT 32 kb domains fuse into one
        # permanent cluster. The 10 kT companion uses 0.49 kT, the depth with the same second virial
        # coefficient under that core (0.39 of its collapse depth); at 0.3 kT it would be net repulsive.
        # ``tau_estimate``: the vector between the centres of A and C lost its correlation in about
        # 4,100 time units on a bare 96-bead chain, and filler beads halve bead mobility.
        # The ``smoke`` and ``standard`` scales above keep their earlier wells (0.8 and 0.6 kT at
        # R = 2, above the collapse depth) for replay; their domain contacts show the soft core.
        "research": {
            "scale_name": "research",
            "ctcf": {"sites": None, "burn_in_steps": 10000, "steps": 320000, "sample_every": 10, "windows": 16,
                     "reaction_interval": 4.0, "bin_beads": 20},
            "ctcf_half_interval": True,
            "domains": {"design": "arms", "beads": 96, "domain_beads": 16, "gap_beads": 8, "strength": 0.3,
                        "radius": 2.0, "separation_beads": 48, "density": 0.3, "tau_estimate": 9000.0, "burn_in_tau": 5.0,
                        "production_tau": 10.0, "samples": 1000, "contact_radius": 1.5, "engine": "compiled",
                        "starts": ["walk", "compact"],
                        "companions": [
                            {"id": "domain_coupling_10kT", "core_kT": 10.0, "strength": 0.49, "replicas": 8},
                            {"id": "domain_coupling_double", "particles_factor": 2, "replicas": 8, "run_fraction": 0.5},
                            {"id": "domain_coupling_half_dt", "dt_factor": 0.5, "replicas": 8, "run_fraction": 0.5}]},
            "checkpoint_dir": None, "checkpoint_minutes": 20.0, "fdr": 0.1, "replicas": 16, "seed": 2026},
    },
}

ARMS = {"baseline": (), "null": (), "erase_A": ("A",), "erase_B": ("B",)}
PAIRS = ("A-B", "B-C", "A-C")
UNTOUCHED = {"erase_A": "B-C", "erase_B": "A-C"}
DIRECT = {"erase_A": "A-B", "erase_B": "A-B"}


def cases(params):
    listed = [{"id": "ctcf_scan"}]
    if params.get("ctcf_half_interval"):
        listed.append({"id": "ctcf_scan_half_interval", "interval_factor": 0.5})
    listed.append({"id": "domain_coupling"})
    return listed + [dict(case) for case in params["domains"].get("companions", [])]


def arms_design(params):
    return params["domains"].get("design") == "arms"


def domain_layout(settings):
    """Bead ranges [start, end] of the three domains, centered on the chain."""
    beads, size, gap = int(settings["beads"]), int(settings["domain_beads"]), int(settings["gap_beads"])
    first = (beads - 3 * size - 2 * gap) // 2
    if first < 1:
        raise ValueError("The three domains and their gaps do not fit on the chain.")
    return {name: [first + k * (size + gap), first + k * (size + gap) + size - 1] for k, name in enumerate("ABC")}


def setup(params, case, seed=None):
    """(model, normalized influence specification) of one case."""
    seed = int(params["seed"] if seed is None else seed)
    if case["id"].startswith("ctcf_scan"):
        settings = dict(params["ctcf"])
        if case.get("interval_factor"):
            # The same physical times at a shorter reaction interval.
            factor = float(case["interval_factor"])
            settings["reaction_interval"] = settings["reaction_interval"] * factor
            for key in ("burn_in_steps", "steps", "sample_every"):
                settings[key] = int(round(settings[key] / factor))
        config = preset_config("jusuf2026_1kb")
        perturbations = influence.scan_perturbations(config, "ctcf")
        if settings.get("sites"):
            perturbations = perturbations[:int(settings["sites"])]
        # A 1D process: one long window is many cohesin lifetimes, so windows are the samples.
        spec = {"mechanics": False, "reaction_interval": settings["reaction_interval"], "null": "independent",
                "sample_unit": "window"}
    else:
        settings = params["domains"]
        beads = int(settings["beads"])
        layout = domain_layout(settings)
        config = jusuf2026_config(cohesin=False, ep_attraction=False)
        config["name"] = "three sticky domains on a 1 kb chain"
        config["marks"] = [{"id": "M", "name": "Sticky mark", "color": "#8064b0", "decay_rate": 0.0,
                            "spread_rate": 0.0, "contact_radius": 1.25}]
        config["chromatin"].update(
            beads=beads, barriers=[],
            initial_marks=[{"start": start, "end": end, "mark": "M"} for start, end in layout.values()],
            state_interactions=[{"a": "M", "b": "M", "strength": float(settings["strength"]), "radius": 2.0,
                                 "min_separation": 3}])
        config["simulation"]["confinement_radius"] = round((3.0 * beads / (4.0 * math.pi * 0.3)) ** (1.0 / 3.0), 3)
        config = validated(config)
        perturbations = [{"id": f"erase_{name}", "label": f"erase the mark of domain {name}", "kind": "set_mark",
                          "start": layout[name][0], "end": layout[name][1], "mark": "M", "value": False, "hold": True}
                         for name in "AB"]
        spec = {"mechanics": True, "null": "twin",
                "watch_pairs": [{"id": f"{a}-{b}", "a": layout[a], "b": layout[b]} for a, b in ("AB", "BC", "AC")]}
    spec.update({key: settings[key] for key in ("burn_in_steps", "steps", "sample_every", "windows", "bin_beads")})
    spec.update(seed=seed, replicates=1, fdr=float(params["fdr"]), perturbations=perturbations)
    config["seed"] = seed
    return config, influence.normalize_spec(config, spec)


def _module_hash():
    return hashlib.sha256(Path(influence.__file__).read_bytes()).hexdigest()


def domain_model(params, case, seed, erased=()):
    """The three-domain chain of the ``arms`` design, among filler beads; ``erased`` domains carry no mark."""
    settings = params["domains"]
    layout = domain_layout(settings)
    config = jusuf2026_config(cohesin=False, ep_attraction=False)
    config["name"] = "three sticky domains on a 1 kb chain among filler beads"
    config["seed"] = int(seed)
    config["marks"] = [{"id": "M", "name": "Sticky mark", "color": "#8064b0", "decay_rate": 0.0,
                        "spread_rate": 0.0, "contact_radius": 1.25}]
    config["chromatin"].update(
        beads=int(settings["beads"]), barriers=[],
        initial_marks=[{"start": start, "end": end, "mark": "M"} for name, (start, end) in layout.items() if name not in erased],
        state_interactions=[{"a": "M", "b": "M", "strength": float(case.get("strength", settings["strength"])),
                             "radius": float(settings.get("radius", 2.0)), "min_separation": 3}])
    if case.get("core_kT"):
        config["chromatin"]["repulsion"] = 2.0 * float(case["core_kT"])      # U = repulsion / 2 at full overlap
    if collapse_ratio(config) >= 1.0:
        raise ValueError(f"{case['id']}: the domain attraction is {collapse_ratio(config):.2f} times the depth the soft core can "
                         "balance; the domains would compact without a limiting density. Lower domains.strength or domains.radius.")
    if case.get("dt_factor"):
        config["simulation"]["dt"] = float(config["simulation"]["dt"]) * float(case["dt_factor"])
    particles = surroundings.particles_for_separation(settings["separation_beads"], settings["density"])
    config = surroundings.with_surroundings(config, particles * int(case.get("particles_factor", 1)),
                                            density=settings["density"])
    return validated(config)


def collapse_ratio(config):
    """Depth of the model's deepest state-selective well over its collapse depth
    (``chromatin_studio.stability``). At 1 or above a large group of beads that carry the state
    compacts without a limiting density."""
    chromatin = config["chromatin"]
    diameter = float(chromatin.get("bead_diameter") or chromatin.get("bond_length", 1.0))
    return max((float(rule["strength"]) / stability.collapse_depth(chromatin["repulsion"], diameter, rule["radius"])
                for rule in chromatin.get("state_interactions", [])), default=0.0)


def arms_plan(params, case, dt):
    settings = params["domains"]
    tau = float(settings["tau_estimate"])
    burn = int(math.ceil(float(settings["burn_in_tau"]) * tau / dt))
    steps = int(math.ceil(float(settings["production_tau"]) * tau * float(case.get("run_fraction", 1.0)) / dt))
    return {"burn_in_steps": burn, "steps": steps, "sample_every": max(1, steps // int(settings["samples"]))}


def _simulate_arms(params, case, seed, save_partial):
    """One replica of the ``arms`` design: equilibrate the intact model, then run every arm from
    that state with its own noise. Shared noise is not used: arms of a 3D model separate within
    about 100 time units, far less than these runs."""
    settings = params["domains"]
    if replica_index(params, seed) >= int(case.get("replicas", params["replicas"])):
        return {"skipped": True}
    layout = domain_layout(settings)
    kinds = settings.get("starts") or ["walk"]
    start = kinds[replica_index(params, seed) % len(kinds)]
    store = RunStore(params, "region_influence", case, seed)
    saved = store.load()
    if saved is None:
        sim, state = make_engine(domain_model(params, case, seed), settings), {"phase": "burn_in", "done": 0}
        if start == "compact":
            set_positions(sim, 0.6 * np.asarray(sim.positions, dtype=float))
    else:
        sim, state = saved
    plan = arms_plan(params, case, float(sim.dt))
    if state["phase"] == "burn_in":
        advance(sim, plan["burn_in_steps"], store, plan["sample_every"], state["done"], {"phase": "burn_in"})
        state = {"phase": "arms", "arm": 0, "index": 0, "record": {}, "burn_in_time": float(sim.time),
                 "origin": np.array(sim.positions, dtype=float).tolist(), "base": backend(sim),
                 "surroundings": surroundings.describe(sim.config), "substeps": int(sim.last_substeps)}
        sim = None
    origin = np.array(state["origin"], dtype=float)
    n = int(settings["beads"])
    samples = plan["steps"] // plan["sample_every"]
    cutoff2 = float(settings["contact_radius"]) ** 2
    members = {name: np.arange(first, last + 1) for name, (first, last) in layout.items()}
    record = state["record"]
    for number, (arm, erased) in enumerate(ARMS.items()):
        if number < state["arm"]:
            continue
        resumed_here = number == state["arm"] and state["index"] > 0
        if resumed_here:
            contacts, vectors, first_index = state["contacts"], state["vectors"], state["index"]
        else:
            sim = make_engine(domain_model(params, case, int(seed) + 1000003 * (number + 1), erased), settings)
            set_positions(sim, origin)
            contacts, vectors, first_index = {pair: [] for pair in PAIRS}, [], 0
        for index in range(first_index, samples):
            sim.step(plan["sample_every"])
            x = sim.positions[:n]
            centers = {name: x[beads].mean(axis=0) for name, beads in members.items()}
            for pair in PAIRS:
                a, b = pair.split("-")
                delta = x[members[a]][:, None, :] - x[members[b]][None, :, :]
                contacts[pair].append(int(np.count_nonzero(np.einsum("ijk,ijk->ij", delta, delta) < cutoff2)))
            vectors.append([np.round(centers[b] - centers[a], 3).tolist() for a, b in (p.split("-") for p in PAIRS)])
            if store.due():
                store.save(sim, dict(state, arm=number, index=index + 1, record=record, contacts=contacts, vectors=vectors))
        record[arm] = {"contacts": contacts, "vectors": vectors, "final_time": float(sim.time)}
        dt = float(sim.dt)
        save_partial({"arms_done": number + 1, "arms": len(ARMS)})
    store.finish()
    return {"arms": record, "start": start, **state["base"], "dt": dt, "burn_in_time": state["burn_in_time"],
            "production_time": samples * plan["sample_every"] * dt,
            "collapse_ratio": round(collapse_ratio(domain_model(params, case, seed)), 4),
            "sample_interval": plan["sample_every"] * dt, "surroundings": state["surroundings"],
            "substeps": state["substeps"], "run_sizing_sha256": source_hash(), "resumed_from_checkpoint": store.resumed}


def simulate(params, case, seed, save_partial):
    if case["id"].startswith("domain_coupling") and arms_design(params):
        return _simulate_arms(params, case, seed, save_partial)
    config, spec = setup(params, case, seed)
    result = influence.run_replicate(config, spec, 0, progress=save_partial)
    return {"replicate": result, "influence_sha256": _module_hash()}


def _bars(row):
    """Error-bar ends (delta -/+ SEM) of one row; None where either is missing (one sample has no SEM)."""
    low, high = [], []
    for delta, sem in zip(row["delta"], row["sem"]):
        missing = delta is None or sem is None
        low.append(None if missing else delta - sem)
        high.append(None if missing else delta + sem)
    return {"low": low, "high": high}


def _number(value, spec=".2f"):
    return "not available" if value is None else format(value, spec)


def _matrix(report, observable, identifier, title, value_label, row_label, rows, note):
    """The influence matrix of one per-bin observable as a heat-map figure."""
    record = report["observables"][observable]
    perturbations = report["perturbations"]
    bp = report["model"]["bp_per_bead"]
    return matrix(
        identifier, title, x_label="genomic position (kb)", y_label=row_label, value_label=value_label,
        x=report["bins"]["centers_kb"], rows=rows,
        values=[record["rows"][p["id"]]["delta"] for p in perturbations],
        marked=[[k, b] for k, p in enumerate(perturbations) for b in record["rows"][p["id"]]["significant"]],
        row_marks=[0.5 * (p["source"][0] + p["source"][1]) * bp / 1000.0 for p in perturbations], note=note)


def _own_bins(report, perturbation):
    width = report["bins"]["beads"]
    start, end = perturbation["source"]
    return list(range(start // width, min(report["bins"]["count"] - 1, end // width) + 1))


def _distance_profile(report, observable, edges, value="delta"):
    """Mean |value| of one observable in distance classes from the perturbed site, over all perturbations."""
    totals, counts = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for row in report["observables"][observable]["rows"].values():
        distance = np.array(row["distance_kb"], dtype=float)
        values = np.abs(np.array([np.nan if v is None else v for v in row[value]], dtype=float))
        index = np.digitize(distance, edges) - 1
        for k in range(len(edges) - 1):
            chosen = values[(index == k) & np.isfinite(values)]
            totals[k] += chosen.sum()
            counts[k] += chosen.size
    return [float(t / c) if c else None for t, c in zip(totals, counts)]


def _ctcf(params, report, out):
    checks, findings, figures, summary = out
    legs, coverage = report["observables"]["cohesin_legs"], report["observables"]["loop_coverage"]
    perturbations = report["perturbations"]
    direct, direct_values = 0, []
    for p in perturbations:
        row = legs["rows"][p["id"]]
        own = _own_bins(report, p)
        hit = [b for b in own if b in row["significant"] and row["delta"][b] < 0]
        direct += bool(hit)
        direct_values.append(min(row["delta"][b] for b in own))
    null_hits = sum(int(record["null_significant"] or 0) for record in report["observables"].values()
                    if record["kind"] == "bin")
    tested = sum(report["bins"]["count"] for record in report["observables"].values() if record["kind"] == "bin")
    samples = report["statistics"]["samples"]
    checks.append(check("ctcf_direct_effect", "Deleted CTCF sites whose own bin loses stalled cohesin legs (FDR 0.1)",
                        direct / len(perturbations), 1.0, evidence=NUMERICAL, low=0.8, high=1.0, unit="fraction of sites",
                        note=f"Positive control: {direct} of {len(perturbations)} deletions; {samples} samples per entry."))
    checks.append(check("ctcf_control_clean", "Entries of the unperturbed control arm that pass the same test",
                        float(null_hits), 0.0, evidence=NUMERICAL, low=0.0, high=2.0, unit="entries",
                        note=f"Negative control over {tested} entries; the control arm differs from the baseline only "
                             "in its random streams. Up to 2 allowed (the test is run at FDR 0.1 per observable)."))
    significant = [(p, b) for p in perturbations for b in coverage["rows"][p["id"]]["significant"]]
    distances = [coverage["rows"][p["id"]]["distance_kb"][b] for p, b in significant]
    near = sum(d <= 100 for d in distances)
    reach = [coverage["rows"][p["id"]]["reach_kb"] for p in perturbations]
    summary["ctcf_scan"] = {
        "sites": len(perturbations), "direct_hits": direct, "control_entries_passing": null_hits,
        "loop_coverage_significant": len(significant), "loop_coverage_within_100kb": near,
        "loop_coverage_reach_kb": reach, "direct_delta_legs": direct_values, "samples": samples,
        "replicates": report["replicates"]}
    findings.append(
        f"CTCF scan: deleting a site removes {-np.mean(direct_values):.2f} cohesin legs from its {report['bins']['beads']} kb "
        f"bin on average (range {-max(direct_values):.2f} to {-min(direct_values):.2f}); {direct} of {len(perturbations)} "
        f"deletions pass FDR 0.1 there, and {null_hits} of {tested} control entries pass.")
    if significant:
        findings.append(
            f"Loop coverage (fraction of beads inside a cohesin loop) changed significantly in {len(significant)} "
            f"bin entries; {near} of them lie within 100 kb of the deleted site and the farthest at "
            f"{max(distances):.0f} kb. At FDR 0.1 about one in ten of these is expected to be false, so single distant "
            "entries are not evidence of long reach.")
    else:
        findings.append("No loop-coverage entry passed FDR 0.1: this run does not resolve changes of loop coverage.")
    site_names = [f"{p['source'][0]} kb" for p in perturbations]
    matrix_note = ("Rows: the deleted CTCF site. Columns: 20 kb bins. Color: perturbed - baseline. Dots: entries that "
                   "pass FDR 0.1. Ticks: the deleted site.")
    figures.append(_matrix(report, "cohesin_legs", "ctcf_matrix_legs", "Influence matrix: cohesin legs per bin",
                           "change of cohesin legs per bin", "deleted CTCF site", site_names, matrix_note))
    figures.append(_matrix(report, "loop_coverage", "ctcf_matrix_coverage", "Influence matrix: loop coverage",
                           "change of loop coverage", "deleted CTCF site", site_names, matrix_note))
    edges = [0, 20, 40, 60, 100, 150, 200, 300, 500, 800, 2000]
    centers = [0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])]
    figures.append(figure(
        "ctcf_distance", "Deleting a CTCF site: change of loop coverage against distance",
        x_label="distance from the deleted site (kb)", y_label="mean |change of loop coverage|", x_scale="log",
        y_scale="log",
        series=[series("Perturbed arm, mean over the deleted sites", centers, _distance_profile(report, "loop_coverage", edges),
                       style="connected", group="perturbed"),
                series("Control arm (nothing changed, independent random streams)", centers,
                       _distance_profile(report, "loop_coverage", edges, "null_delta"), role="reference", style="line")],
        note="Absolute difference from the baseline arm per 20 kb bin. The perturbed curve averages all deletions; the "
             "control is one arm, so it is noisier and shows the size of differences that arise with no perturbation. "
             "Significance is judged per entry, not from this plot."))
    strongest = sorted(perturbations, key=lambda p: min(legs["rows"][p["id"]]["delta"]))[:3]
    kb = report["bins"]["centers_kb"]
    figures.append(figure(
        "ctcf_profiles", "Three deletions: change of loop coverage along the chain",
        x_label="genomic position (kb)", y_label="change of loop coverage (perturbed - baseline)",
        series=[series(f"Engine: delete the site at {p['source'][0]} kb", kb, coverage["rows"][p["id"]]["delta"],
                       **_bars(coverage["rows"][p["id"]]),
                       style="connected", group=p["id"]) for p in strongest],
        note="The three sites with the largest loss of stalled legs. Error bars ±1 SEM over the samples."))


def _domains(params, report, out):
    checks, findings, figures, summary = out
    degree = report["observables"]["contact_degree"]
    pairs = report["observables"]["pair_contacts"]
    labels = [pair["id"] for pair in report["watch_pairs"]]
    perturbations = report["perturbations"]
    layout = domain_layout(params["domains"])
    direct = 0
    for p in perturbations:
        row = degree["rows"][p["id"]]
        direct += any(b in row["significant"] and row["delta"][b] < 0 for b in _own_bins(report, p))
    bin_records = [record for record in report["observables"].values() if record["kind"] in ("bin", "pair")]
    null_hits = sum(int(record["null_significant"] or 0) for record in bin_records)
    checks.append(check("domain_direct_effect", "Erased domains that lose contacts in their own bins (FDR 0.1)",
                        direct / len(perturbations), 1.0, evidence=NUMERICAL, low=1.0, high=1.0, unit="fraction of domains",
                        note=f"Positive control over {report['replicates']} replicates."))
    checks.append(check("domain_control_clean", "Entries of the twin control arm that pass the same test",
                        float(null_hits), 0.0, evidence=NUMERICAL, low=0.0, high=2.0, unit="entries",
                        note="Negative control: the twin shares the thermal noise and differs by a 1e-9 displacement and "
                             "its reaction stream. Up to 2 allowed (FDR 0.1 per observable)."))
    record = {"replicates": report["replicates"], "pairs": {}, "direct_hits": direct, "control_entries_passing": null_hits}
    untouched = {"erase_A": "B-C", "erase_B": "A-C"}
    for p in perturbations:
        row = pairs["rows"][p["id"]]
        record["pairs"][p["id"]] = {label: {"delta": row["delta"][k], "sem": row["sem"][k], "p": row["p"][k],
                                            "q": row["q"][k], "baseline": row["baseline"][k]}
                                    for k, label in enumerate(labels)}
        k = labels.index(untouched[p["id"]])
        base, delta, sem = row["baseline"][k], row["delta"][k], row["sem"][k]
        verdict = "passes" if k in row["significant"] else "does not pass"
        findings.append(
            f"Third-party effect, {p['label']}: contacts between the two untouched domains ({untouched[p['id']]}) "
            f"change by {_number(delta, '+.2f')} ± {_number(sem)} bead pairs from a baseline of {_number(base)} "
            f"(p = {_number(row['p'][k], '.2g')}; "
            f"{verdict} FDR 0.1 over the pair entries).")
    summary["domain_coupling"] = record
    steps = params["domains"]["steps"]
    size = int(params["domains"]["domain_beads"])
    rouse = size ** 2 / (3.0 * math.pi ** 2 * 0.08)
    findings.append(
        f"The measurement lasts {steps * 0.004:,.0f} time units after the fork; the Rouse relaxation time of one "
        f"{size}-bead stretch is about {rouse:,.0f}. Rearrangements that need much longer, such as two separate "
        "clusters finding each other, are not sampled; a null result here is not evidence of no coupling.")
    figures.append(figure(
        "domain_pairs", "Erasing one sticky domain: contacts between domain pairs",
        x_label="domain pair", y_label="change of contacts between the two domains (bead pairs)", categories=labels,
        series=[series(f"Engine: {p['label']}", labels, pairs["rows"][p["id"]]["delta"],
                       **_bars(pairs["rows"][p["id"]]),
                       group=p["id"]) for p in perturbations]
        + [series("Twin control arm", labels, pairs["rows"][perturbations[0]["id"]]["null_delta"], role="reference")],
        note="Domains A, B, C at beads " + ", ".join(f"{name} {a}-{b}" for name, (a, b) in layout.items())
             + ". Error bars ±1 SEM over replicates."))
    figures.append(_matrix(report, "contact_degree", "domain_matrix", "Influence matrix: contacts per bead",
                           "change of contacts per bead", "erased domain",
                           [f"domain {p['id'][-1]}" for p in perturbations],
                           "Rows: the erased domain. Columns: 10 kb bins. Color: perturbed - baseline. Dots: entries "
                           "that pass FDR 0.1. Ticks: the erased domain."))
    kb = report["bins"]["centers_kb"]
    figures.append(figure(
        "domain_profiles", "Erasing one sticky domain: contacts per bead along the chain",
        x_label="genomic position (kb)", y_label="change of contacts per bead (perturbed - baseline)",
        series=[series(f"Engine: {p['label']}", kb, degree["rows"][p["id"]]["delta"],
                       **_bars(degree["rows"][p["id"]]),
                       style="connected", group=p["id"]) for p in perturbations],
        note="Contacts counted within 1.5 bond lengths, at least 2 beads apart along the chain."))
    window_time = steps * 0.004 / params["domains"]["windows"]
    times = [(k + 0.5) * window_time for k in range(params["domains"]["windows"])]
    figures.append(figure(
        "domain_time", "Response over time of the untouched domain pair",
        x_label="reduced time after the perturbation", y_label="change of contacts between the two domains (bead pairs)",
        series=[series(f"Engine: {p['label']}, pair {untouched[p['id']]}", times,
                       [w[labels.index(untouched[p["id"]])] for w in pairs["rows"][p["id"]]["by_window"]],
                       style="connected", group=p["id"]) for p in perturbations],
        note="Mean over replicates in consecutive time windows."))


# --------------------------------------------------------------------------
# Research scale: grading the CTCF scan, and the independent-arms domain test
# --------------------------------------------------------------------------
def _ctcf_sampling(params, case, report, group, companion_report, checks):
    """Grade of the CTCF scan: a paired design on a 1D lattice whose only memory is the cohesin
    residence time, which the model fixes exactly."""
    config, spec = setup(params, case)
    interval = float(spec["reaction_interval"])
    residence = 1.0 / float(config["cohesin"]["off_rate"])
    legs = report["observables"]["cohesin_legs"]["rows"]
    own = {p["id"]: min(_own_bins(report, p), key=lambda b, p=p: legs[p["id"]]["delta"][b]) for p in report["perturbations"]}
    drift = []
    for p in report["perturbations"]:
        windows = legs[p["id"]].get("by_window")
        if windows and len(windows) >= 4:
            values = np.array([w[own[p["id"]]] for w in windows], dtype=float)
            half = len(values) // 2
            spread = math.sqrt(values[:half].var(ddof=1) / half + values[half:2 * half].var(ddof=1) / half)
            drift.append((values[half:2 * half].mean() - values[:half].mean()) / spread if spread > 0 else None)
    step = []
    if companion_report is not None:
        other = companion_report["observables"]["cohesin_legs"]["rows"]
        for identifier, b in own.items():
            a, c = legs[identifier], other.get(identifier)
            if c and a["sem"][b] is not None and c["sem"][b] is not None:
                step.append(sampling.compare(c["delta"][b], c["sem"][b], a["delta"][b], a["sem"][b])["z"])
    worst_drift, tests = worst(drift)
    worst_step, _ = worst(step)
    control = next((c for c in checks if c["id"] == "ctcf_control_clean"), None)
    return sampling.grade(
        kind="paired", scale=params.get("scale_name"), tau=residence, tau_source="analytical",
        burn_in=spec["burn_in_steps"] * interval, production=spec["steps"] * interval,
        replicas=len(group), independent_starts=True, drift_z=worst_drift, timestep_z=worst_step, tests=max(1, tests),
        control_clean=None if control is None else bool(control["passed"]),
        provenance_clean=bool(group) and all(o.get("influence_sha256") for o in group)
        and len(group) >= int(params["replicas"]),
        not_applicable={
            "starts": "frozen coordinates: the only state is the cohesin lattice, which starts empty and is "
                      "renewed within one residence time",
            "system_size": "a 1D process on the lattice with frozen coordinates; no confining wall acts on it",
            "precision": "the checks are counts of detected sites, without an allowed deviation of a mean"})


def _arm_table(group):
    """Paired differences from the baseline arm, per arm and domain pair, over replicas."""
    table = {}
    for arm in ARMS:
        if arm == "baseline":
            continue
        table[arm] = {}
        for pair in PAIRS:
            base = [float(np.mean(o["arms"]["baseline"]["contacts"][pair])) for o in group]
            differences = [float(np.mean(o["arms"][arm]["contacts"][pair])) - b for o, b in zip(group, base)]
            mean, sem = replica_mean_sem(differences)
            t = mean / sem if sem else None
            table[arm][pair] = {"delta": mean, "sem": sem, "baseline": float(np.mean(base)),
                                "p": None if t is None else float(2.0 * stats.t.sf(abs(t), len(differences) - 1)),
                                "differences": differences}
    return table


def _headline(table):
    """The two third-party entries and the direct effect, as lists of per-replica differences."""
    return {f"{UNTOUCHED[arm]} | {arm}": table[arm][UNTOUCHED[arm]]["differences"] for arm in UNTOUCHED} | \
           {"A-B | erase_A": table["erase_A"]["A-B"]["differences"]}


def _arms_sampling(params, group, table, companions, checks):
    settings = params["domains"]
    interval = group[0]["sample_interval"]
    samples = min(len(o["arms"]["baseline"]["vectors"]) for o in group)
    vectors = np.array([o["arms"]["baseline"]["vectors"][:samples] for o in group], dtype=float)
    relaxation = sampling.vector_relaxation(vectors[:, :, 2:3, :], interval)       # the A-C vector, the farthest pair
    drift, rhats, contact_times = [], [], {}
    for pair in PAIRS:
        values = np.array([o["arms"]["baseline"]["contacts"][pair][:samples] for o in group], dtype=float)
        found = sampling.series_diagnostics(values, interval)
        drift.append(found["drift_z"])
        rhats.append(found["rhat"])
        contact_times[pair] = {"tau_int": found["tau_int"], "resolved": found["tau_int_resolved"], "n_eff": found["n_eff"]}
    headline = _headline(table)
    kinds = [o.get("start", "walk") for o in group]
    start = [z_between([d for d, k in zip(values, kinds) if k == kinds[0]], [d for d, k in zip(values, kinds) if k != kinds[0]])
             for values in headline.values()] if len(set(kinds)) == 2 else []

    def against(key):
        runs = companions.get(key)
        if not runs:
            return None
        other = _headline(_arm_table(runs))
        return worst([z_between(other[name], headline[name]) for name in headline])[0]

    control = next((c for c in checks if c["id"] == "domain_control_clean"), None)
    tau = relaxation["tau"] if relaxation["tau"] is not None else relaxation["lower_bound"]
    grade = sampling.grade(
        kind="paired", scale=params.get("scale_name"), tau=tau, tau_source="measured", tau_resolved=relaxation["resolved"],
        burn_in=float(np.mean([o["burn_in_time"] for o in group])),
        production=float(np.mean([o["production_time"] for o in group])),
        replicas=len(group), independent_starts=True, drift_z=worst(drift)[0],
        rhat=max((r for r in rhats if r is not None), default=None), start_z=worst(start)[0],
        timestep_z=against("domain_coupling_half_dt"), size_z=against("domain_coupling_double"), tests=len(headline),
        largest_separation_kb=float(settings["separation_beads"]),
        control_clean=None if control is None else bool(control["passed"]),
        precision_ratio=precision_ratio(checks),
        provenance_clean=provenance([group] + list(companions.values()), 1) and len(group) >= int(params["replicas"]))
    grade["relaxation"] = {"pair": "A-C", "tau": relaxation["tau"], "resolved": relaxation["resolved"],
                           "duration_over_tau": relaxation["duration_over_tau"], "contact_series": contact_times}
    return grade


def _domain_arms(params, groups, out):
    """Analysis of the independent-arms domain test and its companion cases."""
    checks, findings, figures, summary = out
    group = groups.get("domain_coupling")
    if not group:
        findings.append("domain_coupling: no finished replicate.")
        return None
    table = _arm_table(group)
    direct = sum(table[arm][DIRECT[arm]]["p"] is not None and table[arm][DIRECT[arm]]["p"] < 0.05
                 and table[arm][DIRECT[arm]]["delta"] < 0 for arm in DIRECT)
    checks.append(check("domain_direct_effect", "Erased domains that lose contacts with their neighbour (p < 0.05)",
                        direct / len(DIRECT), 1.0, evidence=NUMERICAL, low=1.0, high=1.0, unit="fraction of domains",
                        note=f"Positive control over {len(group)} replicas: A-B contacts after erasing A, and after erasing B."))
    entry = table["erase_A"]["A-B"]
    if entry["baseline"]:
        checks.append(check("domain_direct_effect_size", "Relative change of A-B contacts when the mark of A is erased",
                            entry["delta"] / entry["baseline"], None, evidence=NUMERICAL, low=-1.0, high=-0.2,
                            sem=None if entry["sem"] is None else entry["sem"] / entry["baseline"], unit="relative change",
                            note="Positive control with a size: the attraction between A and B is removed, so at least a "
                                 "fifth of their contacts must go. Interval stated before the research-scale run."))
    false = sum(e["p"] is not None and e["p"] < 0.05 / len(PAIRS) for e in table["null"].values())
    checks.append(check("domain_control_clean", "Control-arm entries that differ from the baseline (p < 0.05 / 3)",
                        float(false), 0.0, evidence=NUMERICAL, low=0.0, high=0.0, unit="entries",
                        note="Negative control: the control arm starts from the same state as the baseline and differs "
                             "only in its noise."))
    companions = {key: runs for key, runs in groups.items() if key != "domain_coupling"}
    record = {"design": "arms", "replicates": len(group), "surroundings": group[0].get("surroundings"),
              "engine": group[0].get("engine"),
              "pairs": {arm: {pair: {k: v for k, v in e.items() if k != "differences"} for pair, e in rows.items()}
                        for arm, rows in table.items()},
              "companions": {}}
    world = group[0].get("surroundings") or {}
    findings.append(
        f"Domain test (research design): three {params['domains']['domain_beads']} kb domains on a "
        f"{params['domains']['beads']} kb chain among {world.get('filler_beads', 0):,} filler beads (sphere radius "
        f"{world.get('radius', float('nan')):.1f}); every arm runs {group[0]['production_time']:,.0f} time units from one "
        f"equilibrated state, {len(group)} replicas, engine {group[0].get('engine')}.")
    for arm, pair in UNTOUCHED.items():
        e = table[arm][pair]
        findings.append(
            f"Third-party effect, erase the mark of domain {arm[-1]}: contacts between the two untouched domains ({pair}) "
            f"change by {_number(e['delta'], '+.2f')} ± {_number(e['sem'])} bead pairs from a baseline of "
            f"{_number(e['baseline'])} (p = {_number(e['p'], '.2g')}, paired over replicas).")
    main = _headline(table)
    for key, runs in companions.items():
        other_table = _arm_table(runs)
        other = _headline(other_table)
        record["companions"][key] = {
            "replicates": len(runs),
            "pairs": {arm: {pair: {k: v for k, v in e.items() if k != "differences"} for pair, e in rows.items()}
                      for arm, rows in other_table.items()},
            "z_against_main": {name: z_between(other[name], main[name]) for name in main}}
        if key == "domain_coupling_10kT":
            for arm, pair in UNTOUCHED.items():
                e, m = other_table[arm][pair], table[arm][pair]
                findings.append(
                    f"Same test with a 10 kT core (strands cannot cross), erase {arm[-1]}: {pair} contacts change by "
                    f"{_number(e['delta'], '+.2f')} ± {_number(e['sem'])} from {_number(e['baseline'])} "
                    f"(3 kT core: {_number(m['delta'], '+.2f')} ± {_number(m['sem'])} from {_number(m['baseline'])}). "
                    "The cores differ in chain swelling as well, so compare the relative changes.")
    grade = _arms_sampling(params, group, table, companions, checks)
    record["sampling"] = grade
    summary["domain_coupling"] = record
    labels = [f"{pair} | {arm.replace('_', ' ')}" for arm in ("erase_A", "erase_B", "null") for pair in PAIRS]
    entries = [table[arm][pair] for arm in ("erase_A", "erase_B", "null") for pair in PAIRS]
    if all(e["sem"] is not None for e in entries):
        figures.append(figure(
            "pair_contacts", "Contacts between domains: change from the baseline arm", x_label="domain pair | arm",
            y_label="change in contacting bead pairs",
            series=[series("Engine: paired difference over replicas", list(range(len(entries))),
                           [e["delta"] for e in entries], low=[e["delta"] - e["sem"] for e in entries],
                           high=[e["delta"] + e["sem"] for e in entries], style="points")],
            note="Entries, left to right: " + "; ".join(labels) + ". Error bars ±1 SEM over replicas. The null arm "
                 "differs from the baseline only in its noise."))
    return grade


def analyze(params, results):
    out = ([], [], [], {})
    checks, findings, figures, summary = out
    grades, arm_groups, reports = {}, {}, {}
    for case in cases(params):
        finished = [r["observables"] for r in results if r["case"]["id"] == case["id"] and r.get("complete")
                    and not r["observables"].get("skipped")]
        if case["id"].startswith("domain_coupling") and arms_design(params):
            if finished:
                arm_groups[case["id"]] = finished
            continue
        group = [o["replicate"] for o in finished]
        if not group:
            findings.append(f"{case['id']}: no finished replicate.")
            continue
        config, spec = setup(params, case)
        reports[case["id"]] = (case, influence.analyze_replicates(config, spec, group), finished)
    for name, (case, report, finished) in reports.items():
        if name == "ctcf_scan_half_interval":
            continue                    # a companion: compared inside the grade of the scan
        if name == "ctcf_scan":
            _ctcf(params, report, out)
            companion = reports.get("ctcf_scan_half_interval")
            grades["ctcf_scan"] = _ctcf_sampling(params, case, report, finished, None if companion is None else companion[1],
                                                 checks)
        else:
            _domains(params, report, out)
            # The earlier design recorded no time series: nothing but the replica count can be assessed.
            grades["domain_coupling"] = sampling.grade(kind="paired", scale=params.get("scale_name"),
                                                       replicas=len(finished), independent_starts=True)
        summary.setdefault(case["id"], {})["matrix"] = {
            key: {"kind": record["kind"],
                  "rows": {identifier: {name: row[name] for name in ("delta", "sem", "q", "significant")}
                           for identifier, row in record["rows"].items()}}
            for key, record in report["observables"].items()}
        summary[case["id"]]["bins_kb"] = report["bins"]["centers_kb"]
        summary[case["id"]]["perturbations"] = report["perturbations"]
        summary[case["id"]]["statistics"] = report["statistics"]
    if arms_design(params):
        grade = _domain_arms(params, arm_groups, out)
        if grade is not None:
            grades["domain_coupling"] = grade
    if grades:
        order = {"smoke": 0, "preliminary": 1, "research_grade": 2}
        summary["sampling_results"] = grades
        summary["sampling"] = min(grades.values(), key=lambda g: order[g["label"]])
        for name, grade in reversed(list(grades.items())):
            sentence = f"Sampling quality, {name.replace('_', ' ')}: {grade['label'].replace('_', ' ')}"
            if grade["unmet"]:
                sentence += " (not met or not assessed: " + ", ".join(grade["unmet"]).replace("_", " ") + ")"
            findings.insert(0, sentence + ".")
    hashes = {r["observables"].get("influence_sha256") for r in results if r.get("complete")}
    summary["influence_sha256"] = sorted(h for h in hashes if h)
    if any(not r.get("complete") for r in results):
        findings.append("Some replicates are partial; unfinished replicates are not used.")
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary}
