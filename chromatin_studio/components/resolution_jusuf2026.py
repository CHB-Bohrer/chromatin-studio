"""Jusuf 2026 loop-extrusion model at 1 kb versus the same locus at 200 bp.

Source model: Jusuf et al. (2026), polychrom simulations at 1 kb per monomer
of one 2 Mb unit (14 CTCF sites with capture probabilities, 11 sticky
enhancer/promoter elements at 3 kT, two-sided extruders with 300 kb
processivity and 240 kb separation). Their parameters are transcribed in
schema.JUSUF2026 from the authors' code; docs/JUSUF2026.md lists the mapping.

Two questions, kept apart:

1. Lattice (1D only, no mechanics). Does this engine's translation of the
   extrusion rules reproduce the source model's own ground-truth CTCF looping
   probabilities (their polysim_calibration_curve.csv), at 1 kb and when the
   same layout is placed on 200 bp beads? Loops are scored with the source
   rule: both anchors held by extruder legs that are connected through legs
   within one kb of each other.
2. Polymer (3D) on a window of the unit, at 1 kb with the source forces and at
   200 bp with this repository's nucleosome-unit mechanics, each with and
   without the E-P attraction. Compared: contact probability P(s) shape,
   E-P contact gain, and compute cost. Lengths are matched between the two
   models at one genomic separation (mean-square distance at 10 kb), because
   neither model has a fitted length or time scale. Extrusion runs at one leg
   step per bead diffusion time b^2/D in each model (quasi-static locally);
   this is a reduced-unit choice, not a measured speed.

Cross-resolution checks measure consistency between the two models, not
agreement with experiment. The window truncates extruder traffic at its ends
in both models alike.
"""

import csv
import math
import time
from pathlib import Path

import numpy as np

from ..engine import Simulation
from ..schema import JUSUF2026, jusuf2026_config
from .core import NUMERICAL, chemistry_only_step, check, figure, mean_sem, series, source, validated

REPO = Path(__file__).resolve().parents[2]
SOURCE_TABLE = REPO / "references" / "hansen" / "source-tables" / "polysim_calibration_curve.csv"
UNIT_START_BP = 34_000_000          # the source table's coordinate of monomer 0
CUTOFFS = [round(1.0 + 0.25 * k, 2) for k in range(21)]   # contact radii in model units, 1.0 to 6.0

STUDY = {
    "id": "resolution_jusuf2026",
    "title": "Jusuf 2026 model at 1 kb versus 200 bp beads",
    "components": ["chromatin mechanics", "cohesin extrusion", "probabilistic CTCF capture", "E-P attraction"],
    "question": "Does the engine reproduce the Jusuf 2026 extrusion model at 1 kb, and does the same locus at 200 bp "
                "give a consistent contact map at what cost?",
    "evidence": [NUMERICAL],
    "sources": [
        source("Jusuf et al. (2026) Nat. Struct. Mol. Biol.", "https://doi.org/10.1038/s41594-026-01819-2",
               "Polymer and extrusion parameters (authors' code, github.com/ahansenlab/AbsQuant_analysis_code, "
               "scripts/polysim, MIT) and simulated ground-truth CTCF and E-P looping probabilities "
               "(Zenodo 14600051, CC-BY-4.0). These are model outputs, not measurements.", used_as="source model"),
    ],
    "scales": {
        "smoke": {"window": [700, 900], "lattice_units": 1, "lattice_lifetimes": 20, "lattice_interval": 0.5,
                  "lattice_sample_every": 10, "lifetimes": 0.02, "burn_in_fraction": 0.5, "sample_every": 50,
                  "partial_every": 20, "dt_1kb": 0.005, "dt_200bp": 0.01, "separations_kb": [2, 5, 10, 20, 50, 100],
                  "replicas": 1, "seed": 2026},
        "standard": {"window": [700, 900], "lattice_units": 3, "lattice_lifetimes": 600, "lattice_interval": 0.5,
                     "lattice_sample_every": 10, "lifetimes": 4.0, "burn_in_fraction": 0.25, "sample_every": 2000,
                     "partial_every": 50, "dt_1kb": 0.005, "dt_200bp": 0.01,
                     "separations_kb": [2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 140],
                     "replicas": 3, "seed": 2026},
        # Rerun of "standard" with equal physical confinement volume. In
        # "standard" each model's sphere held the window at density 0.3 in its
        # own bond units; after matching lengths the 200 bp sphere had about
        # 2.5 times less volume and its chain filled it by ~15-20 kb, which
        # flattened P(s). Here the 200 bp radius is the 1 kb radius divided by
        # length_ratio_200bp (one 200 bp bond length in 1 kb bond lengths,
        # from <R^2(2 kb)> of the standard run: sqrt(2.4 / 23.0) = 0.32),
        # lengths are matched at 2 kb where neither chain feels the wall, the
        # slope is fitted over 5-30 kb, and runs are 4 times longer.
        "matched_volume": {"window": [700, 900], "lattice_units": 3, "lattice_lifetimes": 600, "lattice_interval": 0.5,
                           "lattice_sample_every": 10, "lifetimes": 16.0, "burn_in_fraction": 0.1,
                           "sample_every": 2000, "partial_every": 50, "dt_1kb": 0.005, "dt_200bp": 0.01,
                           "separations_kb": [1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 140],
                           "length_ratio_200bp": 0.32, "match_kb": 2, "slope_kb": [5, 30],
                           "replicas": 3, "seed": 2026},
    },
}


def cases(params):
    out = [{"id": "lattice_1kb", "kind": "lattice", "bp": 1000},
           {"id": "lattice_200bp", "kind": "lattice", "bp": 200}]
    for bp in (1000, 200):
        for ep in (True, False):
            label = "1kb" if bp == 1000 else "200bp"
            out.append({"id": f"polymer_{label}" + ("" if ep else "_noEP"), "kind": "polymer", "bp": bp, "ep": ep})
    return out


def _source_pairs(kind):
    rows = []
    with SOURCE_TABLE.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["type"] == kind:
                rows.append(((int(row["left"]) - UNIT_START_BP) // 1000, (int(row["right"]) - UNIT_START_BP) // 1000,
                             float(row["abs_loop_prob"])))
    return rows


def _bridged(legs, a, b, reach):
    """Source rule: a and b are both extruder legs, joined through legs within `reach`."""
    positions = sorted({p for pair in legs for p in pair})
    if a not in positions or b not in positions:
        return False
    parent = {p: p for p in positions}

    def root(p):
        while parent[p] != p:
            parent[p] = parent[parent[p]]
            p = parent[p]
        return p
    for left, right in legs:                       # the two legs of one extruder
        parent[root(left)] = root(right)
    for p, q in zip(positions, positions[1:]):     # neighbouring legs within reach
        if q - p <= reach:
            parent[root(p)] = root(q)
    return root(a) == root(b)


def _speed(config):
    """One leg step per bead diffusion time b^2/D (reduced units)."""
    chrom = config["chromatin"]
    return float(chrom["diffusion"]) / float(chrom["bond_length"]) ** 2


def build_config(params, case, seed):
    scale = 1000 // case["bp"]
    mechanics = "jusuf2026" if case["bp"] == 1000 else "nucleosome_unit"
    if case["kind"] == "lattice":
        start, end = 0, JUSUF2026["unit_monomers"] * params["lattice_units"]
        # Tile units so the lattice matches the source's tandem copies.
        config = jusuf2026_config(0, JUSUF2026["unit_monomers"], case["bp"], mechanics, step_rate=1.0 * scale,
                                  ep_attraction=False)
        if params["lattice_units"] > 1:
            unit = config["chromatin"]["beads"]
            config["chromatin"]["beads"] = unit * params["lattice_units"]
            config["chromatin"]["barriers"] = [dict(b, bead=b["bead"] + k * unit) for k in range(params["lattice_units"])
                                               for b in config["chromatin"]["barriers"]]
            config["chromatin"]["initial_marks"] = []
            config["cohesin"]["count"] *= params["lattice_units"]
        config["simulation"]["confinement_radius"] = max(config["simulation"]["confinement_radius"],
                                                         2.0 * (config["chromatin"]["beads"]) ** (1 / 3))
    else:
        start, end = params["window"]
        config = jusuf2026_config(start, end, case["bp"], mechanics, ep_attraction=case["ep"])
        config["simulation"]["dt"] = params["dt_1kb"] if case["bp"] == 1000 else params["dt_200bp"]
        ratio = params.get("length_ratio_200bp")
        if ratio and case["bp"] != 1000:
            # Same physical volume as the 1 kb window's density-0.3 sphere.
            reference = jusuf2026_config(start, end, 1000, "jusuf2026", ep_attraction=False)
            config["simulation"]["confinement_radius"] = round(
                reference["simulation"]["confinement_radius"] / float(ratio), 3)
        speed = _speed(config)
        legs = config["cohesin"]["step_rate"] / config["cohesin"]["off_rate"]
        config["cohesin"].update(step_rate=speed, off_rate=speed / legs)
    config["seed"] = int(seed)
    return validated(config)


def _simulate_lattice(params, case, seed, save_partial):
    sim = Simulation(build_config(params, case, seed))
    scale = 1000 // case["bp"]
    unit = JUSUF2026["unit_monomers"] * scale
    pairs = _source_pairs("CTCF")
    rate, off = sim.cohesin_config["step_rate"], sim.cohesin_config["off_rate"]
    interval = params["lattice_interval"]
    lifetime_intervals = int(round(1.0 / off / interval))
    chemistry_only_step(sim, 3 * lifetime_intervals, interval)            # reach the 1D steady state
    total = int(params["lattice_lifetimes"] * lifetime_intervals)
    counts = [0] * len(pairs)
    samples = 0
    for index in range(total // params["lattice_sample_every"]):
        chemistry_only_step(sim, params["lattice_sample_every"], interval)
        for copy_index in range(params["lattice_units"]):
            offset = copy_index * unit
            for k, (a, b, _) in enumerate(pairs):
                counts[k] += _bridged(sim.cohesin, offset + a * scale + scale // 2, offset + b * scale + scale // 2,
                                      reach=scale)
        samples += params["lattice_units"]
        if (index + 1) % 500 == 0:
            save_partial({"pairs": [[a, b] for a, b, _ in pairs], "counts": counts, "samples": samples})
    return {"pairs": [[a, b] for a, b, _ in pairs], "counts": counts, "samples": samples,
            "step_rate": rate, "off_rate": off}


def _simulate_polymer(params, case, seed, save_partial):
    config = build_config(params, case, seed)
    sim = Simulation(config)
    scale = 1000 // case["bp"]
    start, end = params["window"]
    n = sim.n_chromatin
    # 1D lattice to steady state before mechanics (positions do not enter).
    for _ in range(int(3.0 / sim.cohesin_config["off_rate"] / 2.0)):
        sim._advance_cohesin(2.0)
    lifetime = 1.0 / sim.cohesin_config["off_rate"]
    steps = int(params["lifetimes"] * lifetime / sim.dt)
    burn = int(steps * params["burn_in_fraction"])
    seps = [s for s in params["separations_kb"] if s * scale < n]
    named = [("EP", a, b) for a, b, _ in _source_pairs("EP") if start <= a < end and start <= b < end]
    named += [("CTCF", a, b) for a, b, _ in _source_pairs("CTCF") if start <= a < end and start <= b < end]
    idx = [((a - start) * scale + scale // 2, (b - start) * scale + scale // 2) for _, a, b in named]
    cut2 = np.asarray(CUTOFFS) ** 2
    obs = {"beads": n, "bp": case["bp"], "separations_kb": seps, "cutoffs": CUTOFFS,
           "pairs": [[k, a, b] for k, a, b in named], "samples": 0,
           "r2_sum": [0.0] * len(seps), "contact_counts": [[0] * len(CUTOFFS) for _ in seps],
           "pair_counts": [[0] * len(CUTOFFS) for _ in named], "dt": sim.dt, "steps_done": 0,
           "seconds_per_step": None, "step_rate": sim.cohesin_config["step_rate"],
           "off_rate": sim.cohesin_config["off_rate"]}
    clock = time.perf_counter()
    sim.step(burn)
    for index in range((steps - burn) // params["sample_every"]):
        sim.step(params["sample_every"])
        x = sim.positions[:n]
        for k, s in enumerate(seps):
            d2 = np.sum((x[s * scale:] - x[:-s * scale]) ** 2, axis=1)
            obs["r2_sum"][k] += float(d2.mean())
            obs["contact_counts"][k] = [c + float(np.mean(d2 < c2)) for c, c2 in zip(obs["contact_counts"][k], cut2)]
        for k, (a, b) in enumerate(idx):
            d2 = float(np.sum((x[a] - x[b]) ** 2))
            obs["pair_counts"][k] = [c + int(d2 < c2) for c, c2 in zip(obs["pair_counts"][k], cut2)]
        obs["samples"] += 1
        obs["steps_done"] = sim.step_count
        obs["seconds_per_step"] = (time.perf_counter() - clock) / max(1, sim.step_count)
        if (index + 1) % params["partial_every"] == 0:
            save_partial(obs)
    obs["steps_done"] = sim.step_count
    obs["seconds_per_step"] = (time.perf_counter() - clock) / max(1, sim.step_count)
    return obs


def simulate(params, case, seed, save_partial):
    if case["kind"] == "lattice":
        return _simulate_lattice(params, case, seed, save_partial)
    return _simulate_polymer(params, case, seed, save_partial)


def _pool(results, case_id):
    return [r["observables"] for r in results if r["case"]["id"] == case_id and r["observables"].get("samples")]


def _lattice_probabilities(records):
    if not records:
        return None
    per = np.array([np.asarray(o["counts"], dtype=float) / o["samples"] for o in records])
    return per.mean(axis=0), (per.std(axis=0, ddof=1) / math.sqrt(len(per)) if len(per) > 1 else None)


def _polymer_curves(records):
    """Replica means of R^2(s), contact(s, cutoff) and pair contact(cutoff)."""
    r2 = np.mean([np.asarray(o["r2_sum"]) / o["samples"] for o in records], axis=0)
    contact = np.mean([np.asarray(o["contact_counts"]) / o["samples"] for o in records], axis=0)
    pairs = np.mean([np.asarray(o["pair_counts"], dtype=float) / o["samples"] for o in records], axis=0)
    return r2, contact, pairs


def _at_cutoff(values, cutoff):
    """Interpolate along the cutoff axis (last axis)."""
    values = np.asarray(values, dtype=float)
    return np.apply_along_axis(lambda row: np.interp(cutoff, CUTOFFS, row), -1, values)


def _slope(seps, prob, low=10, high=100):
    s = np.asarray(seps, dtype=float)
    p = np.asarray(prob, dtype=float)
    keep = (s >= low) & (s <= high) & (p > 0)
    if keep.sum() < 2:
        return None
    return float(np.polyfit(np.log(s[keep]), np.log(p[keep]), 1)[0])


def analyze(params, results):
    checks, findings, figures, summary = [], [], [], {}
    source_ctcf = _source_pairs("CTCF")
    lattice = {bp: _lattice_probabilities(_pool(results, f"lattice_{label}"))
               for bp, label in ((1000, "1kb"), (200, "200bp"))}
    labels = [f"{a}-{b} kb" for a, b, _ in source_ctcf]
    if lattice[1000] is not None:
        model, sem = lattice[1000]
        reference = np.array([p for _, _, p in source_ctcf])
        error = float(np.mean(np.abs(model - reference)))
        checks.append(check("lattice_vs_source", "CTCF looping probability, 1 kb lattice vs source model",
                            error, 0.0, evidence=NUMERICAL, low=0.0, high=0.02, unit="mean absolute difference",
                            note="Source-model reproduction: the source values are simulated ground truth from "
                                 "Jusuf 2026 (35 tandem units); here one unit with free ends. Not experimental."))
        summary["lattice_1kb"] = dict(zip(labels, model.round(4).tolist()))
        summary["source_ctcf"] = dict(zip(labels, reference.tolist()))
        plotted = [series("Source model (Jusuf 2026)", labels, reference.tolist(), role="reference", style="points"),
                   series("This engine, 1 kb", labels, model.tolist(), role="model", style="points", group="1kb",
                          low=None if sem is None else (model - sem).tolist(),
                          high=None if sem is None else (model + sem).tolist())]
        if lattice[200] is not None:
            plotted.append(series("This engine, 200 bp", labels, lattice[200][0].tolist(), role="model",
                                  style="points", group="200bp"))
        figures.append(figure("ctcf_loops", "CTCF looping probability (extruder-bridged anchors)",
                              x_label="CTCF pair (positions in the 2 Mb unit)", y_label="looping probability",
                              series=plotted, categories=labels,
                              note="1D extrusion rules only; the bridging rule follows the source analysis code."))
    if lattice[1000] is not None and lattice[200] is not None:
        diff = float(np.mean(np.abs(lattice[200][0] - lattice[1000][0])))
        checks.append(check("lattice_resolution", "CTCF looping probability, 200 bp vs 1 kb lattice", diff, 0.0,
                            evidence=NUMERICAL, low=0.0, high=0.02, unit="mean absolute difference",
                            note="Same rules and genomic layout at two bead sizes; extrusion is 1D, so a difference "
                                 "indicates a layout or rate transfer error."))
        summary["lattice_200bp"] = dict(zip(labels, lattice[200][0].round(4).tolist()))

    curves = {}
    for case_id in ("polymer_1kb", "polymer_1kb_noEP", "polymer_200bp", "polymer_200bp_noEP"):
        records = _pool(results, case_id)
        if records:
            curves[case_id] = (records, _polymer_curves(records))
    if "polymer_1kb" in curves and "polymer_200bp" in curves:
        rec1, (r2_1, c_1, p_1) = curves["polymer_1kb"]
        rec2, (r2_2, c_2, p_2) = curves["polymer_200bp"]
        seps = rec1[0]["separations_kb"]
        common = [s for s in seps if s in rec2[0]["separations_kb"]]
        i1 = [seps.index(s) for s in common]
        i2 = [rec2[0]["separations_kb"].index(s) for s in common]
        wanted = params.get("match_kb", 10)
        ref = wanted if wanted in common else common[len(common) // 2]
        low, high = params.get("slope_kb", [10, 100])
        # Length unit of the 200 bp model in 1 kb-model units, matched at R^2(ref).
        lam = math.sqrt(r2_1[seps.index(ref)] / r2_2[rec2[0]["separations_kb"].index(ref)])
        cut1, cut2 = 3.0, 3.0 / lam                  # source contact radius: 3 monomer diameters
        prob1 = _at_cutoff(c_1, cut1)[i1]
        prob2 = _at_cutoff(c_2, cut2)[i2]
        slope1, slope2 = _slope(common, prob1, low, high), _slope(common, prob2, low, high)
        summary.update(length_match={"reference_kb": ref, "lambda": lam, "cutoff_1kb": cut1, "cutoff_200bp": cut2,
                                     "length_ratio_200bp_input": params.get("length_ratio_200bp")},
                       r2_kb={"separations_kb": common, "1kb": r2_1[i1].tolist(),
                              "200bp_matched": (np.asarray(r2_2)[i2] * lam ** 2).tolist()})
        summary[f"ps_slope_{low}_{high}kb"] = {"1kb": slope1, "200bp": slope2}
        if slope1 is not None and slope2 is not None:
            checks.append(check("ps_slope", f"P(s) slope {low}-{high} kb, 200 bp minus 1 kb", slope2 - slope1, 0.0,
                                evidence=NUMERICAL, low=-0.15, high=0.15, unit="log-log slope difference",
                                note="Consistency between resolutions after matching lengths at one separation. "
                                     "Neither model is fitted to Micro-C here."))
        figures.append(figure("contact_ps", "Contact probability versus genomic separation",
                              x_label="separation (kb)", y_label="contact probability", x_scale="log", y_scale="log",
                              series=[series("1 kb, Jusuf mechanics", common, prob1.tolist(), group="1kb",
                                             style="connected"),
                                      series("200 bp, nucleosome-unit mechanics", common, prob2.tolist(),
                                             group="200bp", style="connected")],
                              note=f"Contact radius 3 monomers at 1 kb; {cut2:.2f} units at 200 bp (lengths matched "
                                   f"at {ref} kb)."))
        cost = {}
        for case_id, (records, _) in curves.items():
            o = records[0]
            per_lifetime = o["seconds_per_step"] / o["off_rate"] / o["dt"] if o["seconds_per_step"] else None
            cost[case_id] = {"beads": o["beads"], "seconds_per_step": o["seconds_per_step"], "dt": o["dt"],
                             "wall_hours_per_extruder_lifetime": None if per_lifetime is None else per_lifetime / 3600}
        summary["cost"] = cost
        if "polymer_1kb_noEP" in curves and "polymer_200bp_noEP" in curves:
            gains = {}
            for label, case_id, cutoff in (("1kb", "polymer_1kb", cut1), ("200bp", "polymer_200bp", cut2)):
                with_ep = _at_cutoff(curves[case_id][1][2], cutoff)
                without = _at_cutoff(curves[case_id + "_noEP"][1][2], cutoff)
                names = curves[case_id][0][0]["pairs"]
                gains[label] = {f"{k} {a}-{b}": {"with": float(w), "without": float(wo), "difference": float(w - wo)}
                                for (k, a, b), w, wo in zip(names, with_ep, without)}
            summary["pair_contacts"] = gains
            ep = [key for key in gains["1kb"] if key.startswith("EP")]
            if ep:
                d1 = [gains["1kb"][k]["difference"] for k in ep]
                d2 = [gains["200bp"][k]["difference"] for k in ep]
                source_ep = {f"EP {a}-{b}": p for a, b, p in _source_pairs("EP")}
                figures.append(figure("ep_gain", "E-P contact gain from the 3 kT attraction",
                                      x_label="E-P pair", y_label="contact(+EP) - contact(-EP)", categories=ep,
                                      series=[series("Source model (Jusuf 2026)", ep, [source_ep.get(k) for k in ep],
                                                     role="reference"),
                                              series("1 kb", ep, d1, group="1kb"),
                                              series("200 bp", ep, d2, group="200bp")],
                                      note="Source values are their abs_loop_prob for E-P pairs (radius 3 monomers)."))
                findings.append("Mean E-P contact gain: 1 kb {:.3f}, 200 bp {:.3f}; source model {:.3f}.".format(
                    float(np.mean(d1)), float(np.mean(d2)),
                    float(np.mean([source_ep[k] for k in ep if k in source_ep])) if ep else float("nan")))
        c1 = cost.get("polymer_1kb", {}).get("wall_hours_per_extruder_lifetime")
        c2 = cost.get("polymer_200bp", {}).get("wall_hours_per_extruder_lifetime")
        if c1 and c2:
            findings.append(f"CPU cost per extruder lifetime on this window: 1 kb {c1:.3g} h, 200 bp {c2:.3g} h "
                            f"({c2 / c1:.1f} times). Reduced-time clocks are not fitted, so this compares equal "
                            "numbers of extruder lifetimes, not equal seconds.")
    summary["notes"] = ["Extrusion speed: one leg step per b^2/D in each model (reduced-unit choice).",
                        "Lengths matched at one separation; no fitted nm or s mapping in either model."]
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary}
