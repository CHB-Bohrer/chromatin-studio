"""Do strands cross each other, and does it change how regions share space?

The 1 kb chain uses the bounded soft core of Jusuf et al. (2026), 3 kT at
full overlap, so two stretches of the chain can pass through each other. In a
cell that takes topoisomerase II. Whether crossing is a detail or a decisive
assumption depends on the question: equilibrium statistics of a linear chain
do not depend on it, but how fast regions that start apart come to share
space does (territories in uncrossable chains persist because the chain must
reptate; Rosa & Everaers 2008).

This study runs the same bare 1 kb chain with several soft-core heights and
measures, with the read-only counter in ``chromatin_studio.topology``:

* how often two non-adjacent bonds pass through each other, per bond and per
  unit time, in total and for bonds at least ten beads apart along the chain;
* how the rate falls with the estimated crossing barrier (Arrhenius);
* what crossing does to mixing: the chain starts as consecutive genomic blocks
  in separate compact territories, and the intermixing index (0 = separate,
  1 = mixed) and the bead mean-square displacement are followed over time;
* what the core height does to structure: R^2(s) and contact probability.

Raising the core also makes beads effectively larger, so structure can change
for that reason alone; the crossing count is the direct evidence. All cases
of one replica start from the same territory conformation. Evidence is
numerical; the conversion to crossings per second uses the provisional 1 kb
clock (needs_review).
"""

import hashlib
import math
from pathlib import Path

import numpy as np

from ..engine import Simulation
from ..schema import jusuf2026_config
from ..topology import CrossingCounter, crossing_barrier_estimate, intermixing_index
from .core import KB1_CLOCK, NUMERICAL, check, error_bar, figure, mean_sem, series, source, validated

SEPARATIONS = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256]

STUDY = {
    "id": "strand_crossing",
    "title": "Strand crossing at several soft-core heights",
    "components": ["chromatin mechanics", "excluded volume"],
    "question": "How often do strands of the 1 kb chain pass through each other at the default 3 kT core, and how do "
                "mixing of territories, bead motion and structure change when crossing is suppressed?",
    "evidence": [NUMERICAL],
    "sources": [
        source("Jusuf et al. (2026) Nat. Struct. Mol. Biol.", "https://doi.org/10.1038/s41594-026-01819-2",
               "Polymer parameters of the 1 kb chain, including the 3 kT soft core that permits strand passage.",
               used_as="source model"),
        source("Rosa & Everaers (2008) PLoS Comput. Biol. 4:e1000153", "https://doi.org/10.1371/journal.pcbi.1000153",
               "Chromosome territories as a consequence of slow, topologically constrained relaxation of long chains.",
               used_as="context"),
    ],
    "scales": {
        "smoke": {"heights_kT": [3.0, 30.0], "beads": 160, "blocks": 4, "density": 0.3, "relax_steps": 100,
                  "steps": 1200, "sample_every": 200, "crossing_windows": 2, "crossing_steps": 150, "distal": 10,
                  "contact_radius": 1.5, "replicas": 1, "seed": 2026},
        # Sized for a few CPU cores (about an hour of core time).
        "standard": {"heights_kT": [3.0, 6.0, 10.0, 30.0], "beads": 600, "blocks": 4, "density": 0.3,
                     "relax_steps": 2000, "steps": 300000, "sample_every": 5000, "crossing_windows": 5,
                     "crossing_steps": 4000, "distal": 10, "contact_radius": 1.5, "replicas": 2, "seed": 2026},
        # Territory mixing needs the relaxation time of a block (about 10^4 time units for 150 beads).
        "long": {"heights_kT": [3.0, 6.0, 10.0, 30.0], "beads": 600, "blocks": 4, "density": 0.3,
                 "relax_steps": 2000, "steps": 6000000, "sample_every": 50000, "crossing_windows": 10,
                 "crossing_steps": 4000, "distal": 10, "contact_radius": 1.5, "replicas": 4, "seed": 2026},
    },
}


def cases(params):
    return [{"id": f"core_{height:g}kT", "height_kT": float(height)} for height in params["heights_kT"]]


def territory_start(beads, blocks, density, seed, bond=1.0):
    """A chain whose consecutive genomic blocks fill separate compact spheres.

    Each block is a random walk confined to its own sphere at the given volume
    density; block spheres sit side by side on a ring inside the model sphere.
    The walk is phantom (the engine's soft core resolves overlaps during the
    relaxation); what matters is that blocks start in separate territories.
    The generator is seeded on its own and does not use a model random stream.
    """
    rng = np.random.default_rng([int(seed), 0x7E77])
    size = int(math.ceil(beads / blocks))
    block_radius = (3.0 * size / (4.0 * math.pi * density)) ** (1.0 / 3.0)
    total_radius = (3.0 * beads / (4.0 * math.pi * density)) ** (1.0 / 3.0)
    ring = max(0.0, min(total_radius - block_radius, block_radius / math.sin(math.pi / blocks) if blocks > 1 else 0.0))
    centers = [np.array([ring * math.cos(2 * math.pi * k / blocks), ring * math.sin(2 * math.pi * k / blocks), 0.0])
               for k in range(blocks)]
    points = [centers[0] + rng.normal(scale=0.2 * block_radius, size=3)]
    for index in range(1, beads):
        center = centers[min(blocks - 1, index // size)]
        for _ in range(200):
            direction = rng.normal(size=3)
            candidate = points[-1] + bond * direction / np.linalg.norm(direction)
            if np.linalg.norm(candidate - center) <= 0.85 * block_radius:
                break
        else:
            inward = center - points[-1]
            candidate = points[-1] + bond * inward / np.linalg.norm(inward)
        if np.linalg.norm(points[-1] - center) > 0.85 * block_radius:
            # Still outside this block's sphere (just after a block boundary): walk straight in.
            inward = center - points[-1] + 0.3 * rng.normal(size=3)
            candidate = points[-1] + bond * inward / np.linalg.norm(inward)
        points.append(candidate)
    return np.array(points)


def model(params, case, seed):
    config = jusuf2026_config(cohesin=False, ep_attraction=False)
    config["name"] = f"strand crossing: core {case['height_kT']:g} kT"
    config["seed"] = int(seed)
    config["marks"] = []
    beads = int(params["beads"])
    # The engine's soft core is U = repulsion/2 at full overlap.
    config["chromatin"].update(beads=beads, initial_marks=[], barriers=[], repulsion=2.0 * float(case["height_kT"]))
    config["simulation"]["confinement_radius"] = round((3.0 * beads / (4.0 * math.pi * params["density"])) ** (1.0 / 3.0), 3)
    return validated(config)


def _module_hash():
    return hashlib.sha256((Path(__file__).resolve().parents[1] / "topology.py").read_bytes()).hexdigest()


def simulate(params, case, seed, save_partial):
    # Every core height of one replica starts from the same territory conformation.
    # The runner numbers seeds as base + 1000 x case + replica.
    start_seed = int(params["seed"]) + (int(seed) - int(params["seed"])) % 1000
    config = model(params, case, seed)
    sim = Simulation(config)
    n = sim.n_chromatin
    block = int(math.ceil(n / int(params["blocks"])))
    sim.positions[:n] = territory_start(n, int(params["blocks"]), float(params["density"]), start_seed)
    sim.step(int(params["relax_steps"]))
    origin = sim.positions[:n].copy()
    samples = int(params["steps"]) // int(params["sample_every"])
    windows = int(params["crossing_windows"])
    window_at = {int(round((k + 0.5) * samples / windows)) for k in range(windows)}
    times, mixing, msd, crossing = [], [], [], []
    r2 = np.zeros(len(SEPARATIONS))
    contact = np.zeros(len(SEPARATIONS))
    structure_samples = 0
    start_time = sim.time
    first = intermixing_index(sim.positions[:n], block, radius=params["contact_radius"])
    for index in range(samples):
        if index in window_at:
            counter = CrossingCounter(n, distal=int(params["distal"]))
            counter.update(sim.positions)
            for _ in range(int(params["crossing_steps"])):
                sim.step(1)
                counter.update(sim.positions)
            record = counter.summary(sim.dt)
            record["time"] = float(sim.time - start_time)
            crossing.append(record)
        sim.step(int(params["sample_every"]))
        x = sim.positions[:n]
        times.append(float(sim.time - start_time))
        mixing.append(intermixing_index(x, block, radius=params["contact_radius"])["index"])
        msd.append(float(np.mean(np.sum((x - origin) ** 2, axis=1))))
        if index >= samples // 2:
            for k, s in enumerate(SEPARATIONS):
                if s >= n:
                    continue
                delta = x[s:] - x[:-s]
                d2 = np.einsum("ij,ij->i", delta, delta)
                r2[k] += float(d2.mean())
                contact[k] += float(np.mean(d2 < params["contact_radius"] ** 2))
            structure_samples += 1
        if (index + 1) % max(1, samples // 8) == 0:
            save_partial({"samples_done": index + 1, "samples": samples})
    usable = [s for s in SEPARATIONS if s < n]
    bonds = n - 1
    elapsed = sum(record["elapsed_time"] for record in crossing)
    return {"height_kT": float(case["height_kT"]), "repulsion": float(config["chromatin"]["repulsion"]),
            "barrier_estimate_kT": crossing_barrier_estimate(config["chromatin"]["repulsion"],
                                                             config["chromatin"]["bond_k"],
                                                             config["chromatin"]["bond_length"]),
            "beads": n, "block_beads": block, "start_seed": start_seed, "initial_intermixing": first["index"],
            "times": times, "intermixing": mixing, "msd": msd,
            "separations": usable, "r2": (r2[:len(usable)] / max(1, structure_samples)).tolist(),
            "contact": (contact[:len(usable)] / max(1, structure_samples)).tolist(),
            "crossing_windows": crossing,
            "crossings": int(sum(record["events"] for record in crossing)),
            "distal_crossings": int(sum(record["distal_events"] for record in crossing)),
            "pairs_crossed": int(sum(record["pairs_crossed"] for record in crossing)),
            "pairs_left_crossed": int(sum(record["pairs_left_crossed"] for record in crossing)),
            "distal_pairs_left_crossed": int(sum(record["distal_pairs_left_crossed"] for record in crossing)),
            "counted_time": float(elapsed), "bonds": bonds,
            "rate": sum(record["events"] for record in crossing) / (bonds * elapsed) if elapsed else None,
            "distal_rate": sum(record["distal_events"] for record in crossing) / (bonds * elapsed) if elapsed else None,
            "substeps": int(sim.last_substeps), "topology_sha256": _module_hash()}


def analyze(params, results):
    checks, findings, figures, summary = [], [], [], {"cases": {}}
    done = {case["id"]: [r["observables"] for r in results if r["case"]["id"] == case["id"] and r.get("complete")]
            for case in cases(params)}
    done = {key: value for key, value in done.items() if value}
    if not done:
        return {"checks": [], "findings": ["No finished runs."], "figures": [], "summary": summary}
    heights = sorted({o["height_kT"] for group in done.values() for o in group})
    baseline_height = min(heights)
    rows = []
    for key, group in done.items():
        height = group[0]["height_kT"]
        rate, rate_sem = mean_sem([o["rate"] for o in group])
        distal, distal_sem = mean_sem([o["distal_rate"] for o in group])
        events = sum(o["crossings"] for o in group)
        distal_events = sum(o["distal_crossings"] for o in group)
        counted = sum(o["counted_time"] * o["bonds"] for o in group)
        final_mix, final_mix_sem = mean_sem([o["intermixing"][-1] for o in group])
        final_msd, final_msd_sem = mean_sem([o["msd"][-1] for o in group])
        record = {"height_kT": height, "barrier_estimate_kT": group[0]["barrier_estimate_kT"], "events": events,
                  "distal_events": distal_events, "bond_time": counted, "rate": rate, "rate_sem": rate_sem,
                  "distal_rate": distal, "distal_rate_sem": distal_sem,
                  "left_crossed_fraction": (sum(o["pairs_left_crossed"] for o in group)
                                            / max(1, sum(o["pairs_crossed"] for o in group))) if events else None,
                  "final_intermixing": final_mix, "final_intermixing_sem": final_mix_sem,
                  "initial_intermixing": mean_sem([o["initial_intermixing"] for o in group])[0],
                  "final_msd": final_msd, "final_msd_sem": final_msd_sem,
                  "upper_bound_rate": 3.0 / counted if not events and counted else None,
                  "separations": group[0]["separations"],
                  "r2": np.mean([o["r2"] for o in group], axis=0).tolist(),
                  "contact": np.mean([o["contact"] for o in group], axis=0).tolist(),
                  "times": group[0]["times"],
                  "intermixing_mean": np.mean([o["intermixing"] for o in group], axis=0).tolist(),
                  "intermixing_sem": (np.std([o["intermixing"] for o in group], axis=0, ddof=1) / math.sqrt(len(group))).tolist()
                  if len(group) > 1 else None,
                  "msd_mean": np.mean([o["msd"] for o in group], axis=0).tolist(), "replicas": len(group)}
        summary["cases"][key] = record
        rows.append(record)
    rows.sort(key=lambda r: r["height_kT"])
    base = rows[0]
    top = rows[-1]
    clock = KB1_CLOCK
    per_second = (base["rate"] / clock["time_s_per_unit"]) if base["rate"] else None
    summary["baseline_height_kT"] = baseline_height
    summary["baseline_crossings_per_kb_per_second"] = per_second
    summary["clock"] = clock
    checks.append(check("baseline_crosses", f"Crossings per bond per unit time at the {base['height_kT']:g} kT core",
                        base["rate"], None, evidence=NUMERICAL, low=1e-3, high=None, sem=base["rate_sem"],
                        unit="per bond per reduced time",
                        note="A rate above the lower limit means strands pass through each other routinely at the default core. "
                             "Counted every integration step with straight-line motion between steps."))
    if top is not base:
        checks.append(check("high_core_does_not_cross", f"Crossings counted at the {top['height_kT']:g} kT core",
                            float(top["events"]), 0.0, evidence=NUMERICAL, low=0.0, high=0.0, unit="events",
                            note=f"Counted over {top['bond_time']:,.0f} bond x time units. The estimated barrier is "
                                 f"{top['barrier_estimate_kT']:.1f} kT, so no event is expected; this case is the "
                                 "uncrossable reference of the study."))
    usable = [r for r in rows if r["events"] >= 5]
    if len(usable) >= 2:
        slope = float(np.polyfit([r["barrier_estimate_kT"] for r in usable], [math.log(r["rate"]) for r in usable], 1)[0])
        summary["arrhenius_slope_per_kT"] = slope
        checks.append(check("arrhenius", "Slope of ln(crossing rate) against the estimated barrier", slope, -1.0,
                            evidence=NUMERICAL, low=-1.6, high=-0.5, unit="per kT",
                            note="A thermally activated passage gives -1 per kT of barrier. The barrier is a geometric "
                                 "estimate (two perpendicular bonds crossing at their midpoints), so only rough agreement "
                                 "is expected."))
    text = (f"At the default {base['height_kT']:g} kT core, two non-adjacent bonds pass through each other "
            f"{base['rate']:.3g} times per bond per reduced time unit ({base['events']:,} events counted)")
    if base["distal_rate"] is not None:
        text += (f"; {base['distal_rate']:.3g} of that is between bonds at least {params['distal']} kb apart along the chain "
                 f"({base['distal_events']:,} events)")
    if base["left_crossed_fraction"] is not None:
        text += (f". Of the bond pairs that crossed within a counting window, {base['left_crossed_fraction']:.0%} "
                 "ended the window on the other side (the rest crossed back)")
    findings.append(text + ".")
    if per_second:
        low, high = (base["rate"] / t for t in clock["time_s_per_unit_range"][::-1])
        findings.append(
            f"With the provisional 1 kb clock ({clock['time_s_per_unit'] * 1000:.2f} ms per unit, needs_review) that is about "
            f"{per_second:.0f} strand passages per kb per second ({low:.0f}-{high:.0f} over the clock's range). The model has "
            "no topoisomerase: this is thermal passage through a 3 kT core, a property of the chosen potential.")
    for record in rows[1:]:
        if record["events"]:
            findings.append(f"{record['height_kT']:g} kT core (barrier about {record['barrier_estimate_kT']:.1f} kT): "
                            f"{record['rate']:.3g} crossings per bond per unit time, {record['rate'] / base['rate']:.2g} of the default.")
        else:
            findings.append(f"{record['height_kT']:g} kT core (barrier about {record['barrier_estimate_kT']:.1f} kT): no crossing in "
                            f"{record['bond_time']:,.0f} bond x time units (rate below about {record['upper_bound_rate']:.1e}, 95%).")
    if top is not base and base["final_intermixing"] is not None and top["final_intermixing"] is not None:
        elapsed = base["times"][-1]
        findings.append(
            f"Territories: starting from separate blocks of {next(iter(done.values()))[0]['block_beads']} kb "
            f"(index {base['initial_intermixing']:.2f}), the intermixing index after {elapsed:,.0f} time units is "
            f"{base['final_intermixing']:.2f} at {base['height_kT']:g} kT and {top['final_intermixing']:.2f} at "
            f"{top['height_kT']:g} kT (1 = fully mixed). Bead mean-square displacement over the same time: "
            f"{base['final_msd']:.1f} against {top['final_msd']:.1f} bond lengths².")
        k = int(np.argmin(np.abs(np.array(base["separations"]) - 32)))
        findings.append(
            f"Structure: R^2({base['separations'][k]} kb) is {base['r2'][k]:.1f} at {base['height_kT']:g} kT and "
            f"{top['r2'][k]:.1f} at {top['height_kT']:g} kT; contact probability at that separation {base['contact'][k]:.2e} "
            f"against {top['contact'][k]:.2e}. A higher core also makes beads effectively larger, so these differences are "
            "not due to crossing alone.")
    if any(not r.get("complete") for r in results):
        findings.append("Some runs are partial; unfinished runs are not used.")
    # Figures.
    with_events = [r for r in rows if r["events"]]
    if with_events:
        bars = [error_bar(r["rate"], r["rate_sem"]) for r in with_events]
        extra = [series("No crossing seen: 95% upper bound", [r["barrier_estimate_kT"] for r in rows if not r["events"]],
                        [r["upper_bound_rate"] for r in rows if not r["events"]], role="reference", style="points")] \
            if any(not r["events"] for r in rows) else []
        grid = np.linspace(min(r["barrier_estimate_kT"] for r in rows), max(r["barrier_estimate_kT"] for r in rows), 20)
        figures.append(figure(
            "rate", "Crossing rate against the estimated barrier", x_label="estimated crossing barrier (kT)",
            y_label="crossings per bond per reduced time", y_scale="log",
            series=[series("Thermal activation, exp(-barrier), through the default core", grid,
                           with_events[0]["rate"] * np.exp(-(grid - with_events[0]["barrier_estimate_kT"])),
                           role="reference", style="line"),
                    series("Engine: all non-adjacent bond pairs", [r["barrier_estimate_kT"] for r in with_events],
                           [r["rate"] for r in with_events], low=[max(b[0], 1e-12) for b in bars], high=[b[1] for b in bars],
                           group="all"),
                    series(f"Engine: bonds at least {params['distal']} kb apart",
                           [r["barrier_estimate_kT"] for r in with_events if r["distal_rate"]],
                           [r["distal_rate"] for r in with_events if r["distal_rate"]], group="distal")] + extra,
            note="Soft-core heights " + ", ".join(f"{r['height_kT']:g}" for r in rows) + " kT. Error bars ±1 SEM over replicas."))
    chosen = rows if len(rows) <= 3 else [rows[0], rows[len(rows) // 2], rows[-1]]
    figures.append(figure(
        "intermixing", "Mixing of genomic blocks that start in separate territories", x_label="reduced time",
        y_label="intermixing index (0 separate, 1 mixed)",
        series=[series(f"Engine, {r['height_kT']:g} kT core", r["times"], r["intermixing_mean"], style="connected",
                       low=None if r["intermixing_sem"] is None else (np.array(r["intermixing_mean"]) - np.array(r["intermixing_sem"])).tolist(),
                       high=None if r["intermixing_sem"] is None else (np.array(r["intermixing_mean"]) + np.array(r["intermixing_sem"])).tolist(),
                       group=str(r["height_kT"])) for r in chosen],
        note="Fraction of contacts between different blocks over the fraction expected for random mixing. "
             "All cores start from the same conformations."))
    figures.append(figure(
        "msd", "Bead mean-square displacement", x_label="reduced time", y_label="mean-square displacement (bond lengths²)",
        x_scale="log", y_scale="log",
        series=[series(f"Engine, {r['height_kT']:g} kT core", r["times"], r["msd_mean"], style="connected",
                       group=str(r["height_kT"])) for r in chosen],
        note="Displacement since the end of the short relaxation, averaged over beads and replicas."))
    figures.append(figure(
        "r2_over_s", "Distance between loci at each core height", x_label="genomic separation s (kb)",
        y_label="mean-square distance / s (bond lengths² per kb)", x_scale="log",
        series=[series(f"Engine, {r['height_kT']:g} kT core", r["separations"],
                       (np.array(r["r2"]) / np.array(r["separations"])).tolist(), style="connected",
                       group=str(r["height_kT"])) for r in chosen],
        note="Second half of each run. Long separations still carry the territory start."))
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary}
