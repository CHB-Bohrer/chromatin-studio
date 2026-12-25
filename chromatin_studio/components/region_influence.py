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

from .. import influence
from ..schema import jusuf2026_config, preset_config
from .core import NUMERICAL, check, figure, matrix, series, source, validated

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
    },
}


def cases(params):
    return [{"id": "ctcf_scan"}, {"id": "domain_coupling"}]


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
    if case["id"] == "ctcf_scan":
        settings = params["ctcf"]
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


def simulate(params, case, seed, save_partial):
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


def analyze(params, results):
    out = ([], [], [], {})
    checks, findings, figures, summary = out
    for case in cases(params):
        group = [r["observables"]["replicate"] for r in results if r["case"]["id"] == case["id"] and r.get("complete")]
        if not group:
            findings.append(f"{case['id']}: no finished replicate.")
            continue
        config, spec = setup(params, case)
        report = influence.analyze_replicates(config, spec, group)
        if case["id"] == "ctcf_scan":
            _ctcf(params, report, out)
        else:
            _domains(params, report, out)
        summary.setdefault(case["id"], {})["matrix"] = {
            key: {"kind": record["kind"],
                  "rows": {identifier: {name: row[name] for name in ("delta", "sem", "q", "significant")}
                           for identifier, row in record["rows"].items()}}
            for key, record in report["observables"].items()}
        summary[case["id"]]["bins_kb"] = report["bins"]["centers_kb"]
        summary[case["id"]]["perturbations"] = report["perturbations"]
        summary[case["id"]]["statistics"] = report["statistics"]
    hashes = {r["observables"].get("influence_sha256") for r in results if r.get("complete")}
    summary["influence_sha256"] = sorted(h for h in hashes if h)
    if any(not r.get("complete") for r in results):
        findings.append("Some replicates are partial; unfinished replicates are not used.")
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary}
