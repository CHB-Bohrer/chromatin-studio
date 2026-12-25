"""Does the size of the simulated environment change the structure of a region?

The 1 kb presets hold one chain in a sphere at volume density 0.3, with no
periodic images (the project does not use a periodic box, because images
would let distant regions interact artificially). A chain in a sphere feels
the wall: two loci far apart along the chain cannot be further apart in space
than the sphere allows, so their distance stops growing with genomic
separation and their contact probability stops falling.

This study runs the same bare 1 kb chain (Jusuf 2026 mechanics) at several
total lengths, each in its own density-0.3 sphere, and compares the internal
statistics with the project's largest run, one 70,000-bead chain
(``references/large-chain/chain-70k-statistics.json``):

* mean-square distance R^2(s) and contact probability P(s) against genomic
  separation s, averaged over every start bead away from the chain ends;
* the separation at which R^2(s) falls 10% below the unconfined chain, for
  each sphere radius R, and whether that separation scales as R^2;
* the long-range floor of P(s) against the value for two independent points in
  the sphere (analytical);
* one "crowder" case: a short chain among free beads at the same density, the
  cheapest imaginable environment, to see whether it stands in for a flanking
  chain.

Evidence is numerical and analytical (the engine against itself and against
geometry). Nothing here is compared with a measurement. Runs start from the
engine's grown random walk, which is close to the equilibrium of a chain in a
melt; separations well above the run's relaxation length mostly keep that
initial statistics (see the finding on run length).
"""

import json
import math
from pathlib import Path

import numpy as np

from ..engine import Simulation
from ..schema import jusuf2026_config
from .core import ANALYTICAL, NUMERICAL, check, error_bar, figure, mean_sem, protein, series, source, validated

REPO = Path(__file__).resolve().parents[2]
REFERENCE = REPO / "references" / "large-chain" / "chain-70k-statistics.json"
SEPARATIONS = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64, 80, 100, 128, 160, 200, 256, 320, 400,
               500, 640, 800, 1000, 1500, 2000, 3000]

STUDY = {
    "id": "environment_size",
    "title": "Environment size: how much chain a region needs around it",
    "components": ["chromatin mechanics", "confinement"],
    "question": "At which genomic separation does the confining sphere change distances and contacts inside a 1 kb "
                "chain, and how does that separation grow with the amount of chain simulated?",
    "evidence": [NUMERICAL, ANALYTICAL],
    "sources": [
        source("This project: 70,000-bead bare 1 kb chain (two trajectories of 351,000 reduced time units, 2026-12-06)",
               "references/large-chain/chain-70k-statistics.json",
               "R^2(s) and P(s) of the largest environment run so far; engine output, used as the reference.",
               used_as="reference model"),
        source("Jusuf et al. (2026) Nat. Struct. Mol. Biol.", "https://doi.org/10.1038/s41594-026-01819-2",
               "Polymer parameters of the 1 kb chain (bond, bending, 3 kT soft core, volume density 0.3).",
               used_as="source model"),
    ],
    "scales": {
        "smoke": {"sizes": [120, 240], "crowder_case": [60, 240], "density": 0.3, "steps": 1200, "burn_in_steps": 400,
                  "sample_every": 100, "blocks": 2, "edge": 10, "contact_radius": 1.5, "wall_shell": 1.5,
                  "drop": 0.1, "replicas": 1, "seed": 2026},
        # Sized for a few CPU cores (about an hour and a half of core time).
        "standard": {"sizes": [250, 500, 1000, 2000], "crowder_case": [250, 2000], "density": 0.3,
                     "steps": 200000, "burn_in_steps": 100000, "sample_every": 1000, "blocks": 4, "edge": 25,
                     "contact_radius": 1.5, "wall_shell": 1.5, "drop": 0.1, "replicas": 2, "seed": 2026},
        "long": {"sizes": [250, 500, 1000, 2000, 4000], "crowder_case": [250, 2000], "density": 0.3,
                 "steps": 2000000, "burn_in_steps": 1000000, "sample_every": 5000, "blocks": 4, "edge": 25,
                 "contact_radius": 1.5, "wall_shell": 1.5, "drop": 0.1, "replicas": 3, "seed": 2026},
    },
}


def cases(params):
    listed = [{"id": f"chain_{beads}", "beads": int(beads), "crowders": 0} for beads in params["sizes"]]
    if params.get("crowder_case"):
        beads, total = (int(v) for v in params["crowder_case"])
        listed.append({"id": f"crowders_{beads}_in_{total}", "beads": beads, "crowders": total - beads})
    return listed


def sphere_radius(particles, density):
    """Radius of the sphere that holds ``particles`` unit-diameter beads at a volume density."""
    return (3.0 * particles / (4.0 * math.pi * density)) ** (1.0 / 3.0)


def model(case, params, seed):
    """Bare 1 kb chain with the preset's mechanics; optional free beads of the same size."""
    config = jusuf2026_config(cohesin=False, ep_attraction=False)
    config["name"] = f"environment size: {case['id']}"
    config["seed"] = int(seed)
    config["marks"] = []
    config["chromatin"].update(beads=int(case["beads"]), initial_marks=[], barriers=[])
    radius = sphere_radius(case["beads"] + case["crowders"], params["density"])
    config["simulation"]["confinement_radius"] = round(radius, 3)
    if case["crowders"]:
        config["proteins"] = [protein("crowder", case["crowders"], name="Free bead (crowder)", radius=0.5,
                                      diffusion=config["chromatin"]["diffusion"])]
    return validated(config)


def _usable(params, beads):
    return [s for s in SEPARATIONS if s <= beads - 2 * params["edge"] - 1]


def simulate(params, case, seed, save_partial):
    sim = Simulation(model(case, params, seed))
    n, edge = sim.n_chromatin, int(params["edge"])
    separations = _usable(params, n)
    sim.step(int(params["burn_in_steps"]))
    samples = int(params["steps"]) // int(params["sample_every"])
    blocks = max(1, int(params["blocks"]))
    per_block = max(1, samples // blocks)
    r2 = np.zeros((blocks, len(separations)))
    contact = np.zeros((blocks, len(separations)))
    counts = np.zeros(blocks)
    wall, radial, rg = [], [], []
    cutoff2 = float(params["contact_radius"]) ** 2
    for index in range(per_block * blocks):
        sim.step(int(params["sample_every"]))
        x = sim.positions[:n]
        block = index // per_block
        for k, s in enumerate(separations):
            delta = x[edge + s:n - edge] - x[edge:n - edge - s]
            d2 = np.einsum("ij,ij->i", delta, delta)
            r2[block, k] += float(d2.mean())
            contact[block, k] += float(np.mean(d2 < cutoff2))
        counts[block] += 1
        distance = np.linalg.norm(x, axis=1)
        wall.append(float(np.mean(distance > sim.radius - params["wall_shell"])))
        radial.append(float(distance.mean()))
        rg.append(float(np.sqrt(np.mean(np.sum((x - x.mean(axis=0)) ** 2, axis=1)))))
        if (index + 1) % per_block == 0:
            save_partial({"blocks_done": block + 1, "blocks": blocks})
    return {"separations": separations, "r2_blocks": (r2 / counts[:, None]).tolist(),
            "contact_blocks": (contact / counts[:, None]).tolist(), "radius": float(sim.radius),
            "beads": n, "crowders": int(case["crowders"]), "near_wall_fraction": float(np.mean(wall)),
            "mean_radial_position": float(np.mean(radial)), "radius_of_gyration": float(np.mean(rg)),
            "substeps": int(sim.last_substeps), "final_time": float(sim.time)}


def load_reference():
    data = json.loads(REFERENCE.read_text(encoding="utf-8"))
    return {"s": np.array(data["separations_beads"], dtype=float),
            "r2": np.array(data["mean_square_distance"], dtype=float),
            "contact": np.array(data["contact_probability"], dtype=float),
            "radius": float(data["model"]["confinement_radius"])}


def free_chain(reference):
    """R^2(s) of the unconfined chain: the 70k curve where its own wall does not matter
    (s <= 128), continued with the plateau slope R^2/s it reaches there."""
    s, r2 = reference["s"], reference["r2"]
    plateau = float(np.mean((r2 / s)[(s >= 64) & (s <= 128)]))

    def value(separation):
        separation = np.asarray(separation, dtype=float)
        inside = np.interp(separation, s[s <= 128], r2[s <= 128])
        return np.where(separation <= 128, inside, plateau * separation)

    return value, plateau


def two_point_contact(radius, cutoff):
    """Probability that two independent uniform points in a sphere are closer than ``cutoff``."""
    x = cutoff / radius
    return x ** 3 - 9.0 / 16.0 * x ** 4 + x ** 6 / 32.0


def _crossing(x, y, level):
    """First x at which y falls below level (log-linear interpolation); None if it never does."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    below = np.flatnonzero(y < level)
    if not below.size:
        return None
    k = int(below[0])
    if k == 0:
        return float(x[0])
    fraction = (y[k - 1] - level) / (y[k - 1] - y[k])
    return float(math.exp(math.log(x[k - 1]) + fraction * (math.log(x[k]) - math.log(x[k - 1]))))


def analyze(params, results):
    reference = load_reference()
    free, plateau = free_chain(reference)
    checks, findings, figures, summary = [], [], [], {"cases": {}}
    drop = float(params["drop"])
    collapse, onsets = [], []
    r2_series, p_series, ratio_series = [], [], []
    for case in cases(params):
        done = [r["observables"] for r in results if r["case"]["id"] == case["id"] and r.get("complete")]
        if not done:
            continue
        separations = np.array(done[0]["separations"], dtype=float)
        r2_samples = np.concatenate([np.array(o["r2_blocks"]) for o in done])
        p_samples = np.concatenate([np.array(o["contact_blocks"]) for o in done])
        r2 = r2_samples.mean(axis=0)
        r2_sem = r2_samples.std(axis=0, ddof=1) / math.sqrt(len(r2_samples)) if len(r2_samples) > 1 else np.zeros_like(r2)
        contact = p_samples.mean(axis=0)
        contact_sem = (p_samples.std(axis=0, ddof=1) / math.sqrt(len(p_samples)) if len(p_samples) > 1
                       else np.zeros_like(contact))
        radius = float(done[0]["radius"])
        ratio = r2 / free(separations)
        onset = _crossing(separations, ratio, 1.0 - drop)
        floor = two_point_contact(radius, float(params["contact_radius"]))
        record = {"beads": case["beads"], "crowders": case["crowders"], "radius": radius,
                  "near_wall_fraction": mean_sem([o["near_wall_fraction"] for o in done])[0],
                  "onset_separation": onset, "onset_over_radius_squared": None if onset is None else float(free(onset)) / radius ** 2,
                  "two_point_contact_floor": floor, "separations": separations.tolist(),
                  "r2": r2.tolist(), "contact": contact.tolist(), "ratio_to_free_chain": ratio.tolist()}
        summary["cases"][case["id"]] = record
        label = (f"{case['beads']:,} beads" if not case["crowders"]
                 else f"{case['beads']:,} beads among {case['crowders']:,} free beads")
        bars = [error_bar(v / s, e / s) for v, e, s in zip(r2, r2_sem, separations)]
        r2_series.append((case, series(f"Engine, {label}", separations, r2 / separations, style="connected",
                                       low=[b[0] for b in bars], high=[b[1] for b in bars], group=case["id"])))
        positive = contact > 0
        bars = [error_bar(v, e) for v, e in zip(contact[positive], contact_sem[positive])]
        p_series.append((case, series(f"Engine, {label}", separations[positive], contact[positive], style="connected",
                                      low=[max(b[0], 1e-9) for b in bars], high=[b[1] for b in bars], group=case["id"]),
                         series(f"Two independent points in the sphere, {label}", [separations[0], separations[-1]],
                                [floor, floor], role="reference", style="line", group=case["id"])))
        if case["crowders"]:
            continue
        # Local structure must not depend on the environment.
        local = separations <= 4
        local_reference = np.interp(separations[local], reference["s"], reference["r2"])
        worst = float(np.max(np.abs(r2[local] / local_reference - 1.0)))
        checks.append(check(f"{case['id']}_local", f"{label}: R^2(s) at s <= 4 kb against the 70,000-bead chain (largest deviation)",
                            worst, 0.0, evidence=NUMERICAL, low=0.0, high=0.05, unit="relative deviation",
                            note="Short separations do not feel the wall; a deviation here would mean the chains differ "
                                 "in something other than their environment."))
        # Far apart along the chain, two loci are two independent points in the sphere.
        far = separations >= max(8 * (onset or separations[-1]), 0.5 * case["beads"])
        if np.any(far):
            saturation = float(np.mean(r2[far])) / (1.2 * radius ** 2)
            checks.append(check(f"{case['id']}_saturation", f"{label}: long-range R^2 over (6/5) R_sphere^2",
                                saturation, 1.0, evidence=ANALYTICAL, tolerance=0.15, unit="ratio",
                                note="Two independent uniform points in a sphere of radius R are (6/5) R^2 apart in the "
                                     "mean square. The soft wall and the bead size shift the effective radius by a few "
                                     "percent. Separations this long keep much of the initial random walk within the run."))
        if onset is not None:
            onsets.append((radius, onset, float(free(onset)), case["beads"]))
        u = free(separations) / radius ** 2
        collapse.append((label, u, ratio))
        ratio_series.append(series(f"Engine, {label}", u, ratio, style="connected", group="chains"))
    # The onset law: R^2_free(s*) = c R^2.
    law = None
    if onsets:
        constants = [value / radius ** 2 for radius, _, value, _ in onsets]
        law = float(np.median(constants))
        spread = (max(constants) - min(constants)) / law if len(constants) > 1 else None
        summary["onset_law"] = {"constant": law, "per_size": constants, "drop": drop, "free_chain_slope": plateau}
        if spread is not None:
            checks.append(check("onset_scaling", f"Spread of R^2_free(s*) / R_sphere^2 over chain lengths (s*: {drop:.0%} drop)",
                                spread, 0.0, evidence=NUMERICAL, low=0.0, high=0.5, unit="relative spread",
                                note="If the wall acts through R^2 alone, the separation at which distances fall short "
                                     "scales as the sphere radius squared and this ratio is one constant."))
        reference_ratio = reference["r2"] / free(reference["s"])
        reference_onset = _crossing(reference["s"], reference_ratio, 1.0 - drop)
        if reference_onset is not None:
            predicted = law * reference["radius"] ** 2 / plateau
            summary["onset_law"]["reference_onset"] = reference_onset
            summary["onset_law"]["reference_predicted"] = predicted
            checks.append(check("onset_predicts_70k", "Onset separation of the 70,000-bead chain predicted from the small chains",
                                predicted, reference_onset, evidence=NUMERICAL, tolerance=0.35, unit="beads (kb)",
                                note="A prediction: the constant is fitted on chains of at most a few thousand beads and "
                                     "applied to the 70,000-bead sphere. The reference has three frames, so its own onset "
                                     "is known to about 20%."))

        def onset_for(beads):
            radius = sphere_radius(beads, params["density"])
            return law * radius ** 2 / plateau, radius

        table = {str(beads): onset_for(beads) for beads in (2000, 20000, 70000, 200000)}
        summary["onset_law"]["predicted_onset_kb"] = {key: value[0] for key, value in table.items()}
        need = {target: 4.0 * math.pi * params["density"] / 3.0 * (target * plateau / law) ** 1.5
                for target in (100, 300, 1000)}
        summary["onset_law"]["beads_needed_for_onset_kb"] = need
        findings.append(
            f"Distances inside the chain fall {drop:.0%} short of the unconfined chain once the unconfined mean-square "
            f"distance reaches {law:.2f} of the sphere radius squared. With R^2 = {plateau:.2f} s for this chain, a model "
            f"of 2,000 beads (2 Mb, radius {table['2000'][1]:.1f}) is undistorted only up to about {table['2000'][0]:.0f} kb, "
            f"20,000 beads (20 Mb) up to about {table['20000'][0]:.0f} kb, and 70,000 beads up to about {table['70000'][0]:.0f} kb.")
        findings.append(
            "To keep separations up to 100 kb, 300 kb and 1 Mb undistorted, one chain in its own density-0.3 sphere needs "
            + ", ".join(f"{need[t]:,.0f}" for t in (100, 300, 1000)) + " beads respectively. The cost grows as the "
            "separation to the power 3/2, because the sphere radius grows only as the cube root of the bead count.")
    for case_id, record in summary["cases"].items():
        if record["crowders"] or record["onset_separation"] is None:
            continue
        far_floor = record["two_point_contact_floor"]
        findings.append(
            f"{record['beads']:,} beads (sphere radius {record['radius']:.1f}, {record['near_wall_fraction']:.0%} of beads "
            f"within {params['wall_shell']} of the wall): distances fall {drop:.0%} short beyond {record['onset_separation']:.0f} kb; "
            f"beyond a few times that, any two loci touch with probability about {far_floor:.1e}, whatever their separation.")
    crowded = [record for record in summary["cases"].values() if record["crowders"]]
    for record in crowded:
        same = summary["cases"].get(f"chain_{record['beads'] + record['crowders']}")
        alone = summary["cases"].get(f"chain_{record['beads']}")
        separations = np.array(record["separations"])
        pick = int(np.argmin(np.abs(separations - 32)))
        text = (f"A {record['beads']:,}-bead chain among {record['crowders']:,} free beads has R^2({separations[pick]:.0f} kb) = "
                f"{record['r2'][pick]:.1f}, against {float(free(separations[pick])):.1f} for the unconfined chain in a melt")
        if alone is not None:
            other = np.array(alone["separations"])
            text += f" and {alone['r2'][int(np.argmin(np.abs(other - separations[pick])))]:.1f} for the same chain alone in its sphere"
        swelling = float(record["r2"][pick] / float(free(separations[pick])))
        if swelling > 1.1:
            text += (". Free beads remove the wall but are not a melt: the chain swells, because unconnected beads do not "
                     "screen its self-avoidance the way a long flanking chain does. Use a flanking chain, not free beads, "
                     "as the environment.")
        elif swelling < 0.9:
            text += (". The chain among free beads is more compact than the unconfined chain at this separation; free "
                     "beads did not reproduce the melt environment in this run.")
        else:
            text += ". At this separation the chain among free beads matches the unconfined chain within 10%."
        findings.append(text)
        summary["crowder_swelling"] = float(record["r2"][pick] / float(free(separations[pick])))
    if any(not r.get("complete") for r in results):
        findings.append("Some runs are partial; unfinished runs are not used.")
    time_run = (int(params["steps"]) + int(params["burn_in_steps"])) * 0.004
    relaxed = math.sqrt(time_run * 3 * math.pi ** 2 * 0.08)
    findings.append(
        f"Run length: {time_run:,.0f} reduced time units relax segments up to roughly {relaxed:.0f} beads (Rouse estimate, "
        "one relaxation time). Statistics at longer separations still carry the initial grown walk, which is itself "
        "close to a confined ideal chain.")
    # Figures (at most three hues each).
    reference_line = series("70,000-bead chain (reference run)", reference["s"], reference["r2"] / reference["s"],
                            role="reference", style="line")
    plain = [item for item in r2_series if not item[0]["crowders"]]
    chosen = plain[::max(1, (len(plain) - 1) // 2)][:3] if len(plain) > 3 else plain
    if chosen:
        figures.append(figure(
            "r2_over_s", "Distance between loci against their genomic separation", x_label="genomic separation s (kb)",
            y_label="mean-square distance / s (bond lengths² per kb)", x_scale="log",
            series=[reference_line] + [item[1] for item in chosen],
            note="A flat curve is an unconfined ideal chain; the fall at long separation is the wall. Error bars are "
                 "±1 SEM over time blocks and replicas (blocks of one run are correlated at long separation)."))
    rest = [item for item in r2_series if item not in chosen]
    if rest:
        figures.append(figure(
            "r2_over_s_more", "Distance against separation: remaining cases", x_label="genomic separation s (kb)",
            y_label="mean-square distance / s (bond lengths² per kb)", x_scale="log",
            series=[reference_line] + [item[1] for item in rest[:3]],
            note="Same axes as the previous figure. The chain among free beads swells above the reference."))
    if ratio_series:
        figures.append(figure(
            "collapse", "The wall acts through the sphere radius squared", x_label="unconfined mean-square distance / R_sphere²",
            y_label="mean-square distance / unconfined value", x_scale="log",
            series=[series("70,000-bead chain (reference run)", free(reference["s"]) / reference["radius"] ** 2,
                           reference["r2"] / free(reference["s"]), role="reference", style="line")] + ratio_series,
            note="All chain lengths in one hue: the point is that they fall on one curve. The reference run is the gray line."))
    picked = [item for item in p_series if not item[0]["crowders"]]
    picked = picked[::max(1, (len(picked) - 1) // 2)][:3] if len(picked) > 3 else picked
    if picked:
        positive = reference["contact"] > 0
        figures.append(figure(
            "contact_probability", "Contact probability against genomic separation", x_label="genomic separation s (kb)",
            y_label=f"contact probability (closer than {params['contact_radius']} bond lengths)", x_scale="log", y_scale="log",
            series=[series("70,000-bead chain (reference run)", reference["s"][positive], reference["contact"][positive],
                           role="reference", style="line")]
            + [part for item in picked for part in item[1:]],
            note="Horizontal lines: two independent points in each sphere. A small sphere holds distant loci in contact "
                 "far more often than a large one."))
    if onsets and law is not None:
        radii = np.array([item[0] for item in onsets])
        grid = np.geomspace(radii.min() * 0.8, reference["radius"] * 1.3, 30)
        extra = []
        if summary["onset_law"].get("reference_onset"):
            extra.append(series("70,000-bead chain (reference run)", [reference["radius"]],
                                [summary["onset_law"]["reference_onset"]], role="reference", style="points"))
        figures.append(figure(
            "onset", f"Separation at which distances fall {drop:.0%} short", x_label="sphere radius (bond lengths)",
            y_label="onset separation s* (kb)", x_scale="log", y_scale="log",
            series=[series(f"Law: R²_free(s*) = {law:.2f} R²", grid, law * grid ** 2 / plateau, role="reference", style="line"),
                    series("Engine, chains of this study", radii, [item[1] for item in onsets], style="points")] + extra,
            note="The line is fitted to the study's chains only; the reference point is a prediction test."))
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary}
