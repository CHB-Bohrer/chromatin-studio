"""What the sphere does to distances and to contacts in a finished ``environment_size`` run.

    python docs/paper/analysis/environment_wall.py --run <output folder of the study run>

Two questions the study's own report leaves open, answered from its raw results alone:

1. Why is the long-range mean-square distance above (6/5) R^2? The study's reference treats two
   distant loci as two independent uniform points in the sphere. Two numbers separate what the
   reference leaves out:

   * the chain's own radius of gyration against that of a uniform sphere of the nominal radius
     (3/5 R^2): the soft wall and the bead size;
   * the sum rule. For any set of N points the mean of |r_i - r_j|^2 over all distinct pairs is
     exactly 2 Rg^2 N / (N - 1). Loci that are close along the chain are closer than that, so loci that are far
     apart along the chain must be farther apart than two independent points. The script checks
     the sum rule on the recorded separations and states the long-range value it requires.

2. Where do contacts start to differ from the large reference chain? The study's onset is the
   separation at which the mean-square distance is 10% short. The script gives the separation at
   which the contact probability is 10% above the reference, and the contact excess at the
   distance onset.

Reads ``plan.json``, ``report.json`` and ``raw/*.json`` of the run and the large-chain reference
of the study; writes one small JSON file for the paper
(``docs/paper/data/environment-size-wall.json``). Runs no simulation and draws no random number.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
sys.path.insert(0, str(HERE.parents[2]))

from chromatin_studio.components import environment_size  # noqa: E402

CONTACT_EXCESS = 0.10         # contacts this far above the reference mark the contact onset
QUOTED_SEPARATIONS = (2, 3, 5, 10, 20)


def mean_sem(values):
    values = np.asarray(values, dtype=float)
    if values.size < 2:
        return float(values.mean()), None
    return float(values.mean()), float(values.std(ddof=1) / math.sqrt(values.size))


def pair_weights(beads):
    """Number of pairs of a chain of ``beads`` loci at each separation 1 .. beads - 1."""
    separations = np.arange(1, int(beads))
    return separations, (int(beads) - separations).astype(float)


def on_every_separation(recorded, curve, separations):
    """A curve recorded at some separations, on every separation (log-log interpolation; constant
    beyond the last recorded one)."""
    recorded, curve = np.asarray(recorded, dtype=float), np.asarray(curve, dtype=float)
    use = (recorded > 0) & (curve > 0)
    values = np.exp(np.interp(np.log(separations), np.log(recorded[use]), np.log(curve[use])))
    values[separations > recorded[use][-1]] = curve[use][-1]
    return values


def sum_rule(recorded, r2, rg2, beads, far_from):
    """The sum rule on a recorded curve R^2(s). For N points the sum of |r_i - r_j|^2 over the
    N (N - 1) / 2 distinct pairs is exactly N^2 Rg^2, so their mean is 2 Rg^2 N / (N - 1).
    Returns the pair-weighted mean of the curve over that value (1 if the rule holds), the
    pair-weighted long-range value (separations >= ``far_from``) the rule requires given the
    shorter separations, and the share of pairs below ``far_from``."""
    separations, weights = pair_weights(beads)
    curve = on_every_separation(recorded, r2, separations)
    total = float(beads) ** 2 * rg2
    near = separations < far_from
    required = (total - float(np.sum((weights * curve)[near]))) / float(weights[~near].sum())
    return float(np.sum(weights * curve)) / total, required, float(weights[near].sum() / weights.sum())


def first_above(x, y, level):
    """First x at which y rises above level (log-linear interpolation); None if it never does."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    above = np.flatnonzero(y > level)
    if not above.size:
        return None
    k = int(above[0])
    if k == 0:
        return float(x[0])
    fraction = (level - y[k - 1]) / (y[k] - y[k - 1])
    return float(math.exp(math.log(x[k - 1]) + fraction * (math.log(x[k]) - math.log(x[k - 1]))))


def analyse_case(case, observables, onset, reference, largest=None):
    beads, radius = int(observables[0]["beads"]), float(observables[0]["radius"])
    recorded = np.array(observables[0]["separations"], dtype=float)
    r2 = np.array([np.mean(o["r2_blocks"], axis=0) for o in observables])
    contact = np.array([np.mean(o["contact_blocks"], axis=0) for o in observables])
    rg2 = np.array([np.mean(np.square(o["rg_series"])) for o in observables])
    uniform = 0.6 * radius ** 2
    out = {"beads": beads, "crowders": int(observables[0].get("crowders", 0)), "radius": radius,
           "replicas": len(observables), "distance_onset_kb": onset}
    out["rg2_over_uniform_sphere"], out["rg2_over_uniform_sphere_sem"] = mean_sem(rg2 / uniform)
    out["effective_radius_minus_nominal"] = float(radius * (math.sqrt(out["rg2_over_uniform_sphere"]) - 1.0))
    # The study's own choice of "far": at least 8 onsets and half the chain.
    far = recorded >= max(8 * (onset or recorded[-1]), 0.5 * beads)
    # As in the study: a run sized for a segment is not equilibrated as a whole chain (runs that
    # recorded no sizing are kept).
    whole_chain = observables[0].get("sized_for_beads") in (None, beads) and not out["crowders"]
    if far.any() and not out["crowders"]:
        far_from = float(recorded[far].min())
        rule = [sum_rule(recorded, curve, value, beads, far_from) for curve, value in zip(r2, rg2)]
        block = {"far_separations_kb": recorded[far].tolist(), "share_of_pairs_below": rule[0][2],
                 "sized_for_whole_chain": bool(whole_chain)}
        block["far_r2_over_six_fifths_r2"], block["far_r2_over_six_fifths_r2_sem"] = mean_sem(
            r2[:, far].mean(axis=1) / (2.0 * uniform))
        block["far_r2_over_two_rg2"], block["far_r2_over_two_rg2_sem"] = mean_sem(r2[:, far].mean(axis=1) / (2.0 * rg2))
        block["pair_mean_over_two_rg2"], block["pair_mean_over_two_rg2_sem"] = mean_sem([entry[0] for entry in rule])
        block["required_far_over_six_fifths_r2"], block["required_far_over_six_fifths_r2_sem"] = mean_sem(
            np.array([entry[1] for entry in rule]) / (2.0 * uniform))
        out["long_range"] = block
    # Contacts and distances against the large reference chain, where the reference is recorded.
    known = reference["contact"] > 0
    ref_s, ref_contact = reference["s"][known], reference["contact"][known]
    inside = (recorded >= 2) & (recorded <= ref_s.max())
    s = recorded[inside]
    ref_p = np.exp(np.interp(np.log(s), np.log(ref_s), np.log(ref_contact)))
    ref_r2 = np.interp(s, reference["s"], reference["r2"])
    ref_p_rel = np.interp(s, ref_s, reference["contact_sem"][known] / ref_contact)
    p_ratio = contact[:, inside] / ref_p
    r_ratio = r2[:, inside] / ref_r2
    mean_p = p_ratio.mean(axis=0)
    sem_p = np.hypot(p_ratio.std(axis=0, ddof=1) / math.sqrt(len(p_ratio)), mean_p * ref_p_rel)
    # Which way contacts leave the reference first: above it (a chain alone in its sphere) or
    # below it (a chain swollen by free beads).
    above, below = first_above(s, mean_p, 1.0 + CONTACT_EXCESS), first_above(s, -mean_p, -(1.0 - CONTACT_EXCESS))
    if above is not None and (below is None or above < below):
        out["contact_onset_kb"] = above
        onsets = [first_above(s, row, 1.0 + CONTACT_EXCESS) for row in p_ratio]
        if all(value is not None for value in onsets):
            out["contact_onset_sem"] = mean_sem(onsets)[1]
    elif below is not None:
        out["contact_deficit_onset_kb"] = below
    if onset is not None and s[0] <= onset <= s[-1]:
        out["contact_ratio_at_distance_onset"] = float(np.exp(np.interp(math.log(onset), np.log(s), np.log(mean_p))))
    quoted = {}
    for target in QUOTED_SEPARATIONS:
        k = int(np.argmin(np.abs(s - target)))
        if s[k] != target:
            continue
        quoted[str(target)] = {"contact_over_reference": float(mean_p[k]), "contact_over_reference_sem": float(sem_p[k]),
                               "distance_over_reference": float(r_ratio[:, k].mean()),
                               "distance_over_reference_sem": float(r_ratio[:, k].std(ddof=1) / math.sqrt(len(r_ratio)))}
    out["at_separation_kb"] = quoted
    if largest is not None and largest is not observables:
        # The same comparison inside this run, which needs no outside reference: against the
        # largest bare chain, itself not free of the wall, so these ratios are lower bounds.
        big_r2 = np.array([np.mean(o["r2_blocks"], axis=0) for o in largest])
        big_p = np.array([np.mean(o["contact_blocks"], axis=0) for o in largest])
        big_s = np.array(largest[0]["separations"], dtype=float)
        inner = {}
        for target in QUOTED_SEPARATIONS:
            a, b = np.flatnonzero(recorded == target), np.flatnonzero(big_s == target)
            if not a.size or not b.size:
                continue
            entry = {}
            for name, mine, theirs in (("contact", contact[:, a[0]], big_p[:, b[0]]), ("distance", r2[:, a[0]], big_r2[:, b[0]])):
                (m, ms), (t, ts) = mean_sem(mine), mean_sem(theirs)
                entry[f"{name}_over_largest"] = m / t
                entry[f"{name}_over_largest_sem"] = float(m / t * math.hypot(ms / m, ts / t))
            inner[str(target)] = entry
        out["against_largest_chain"] = {"beads": int(largest[0]["beads"]), "at_separation_kb": inner}
    return out


def load_reference():
    data = json.loads(environment_size.REFERENCE.read_text(encoding="utf-8"))
    frames = len(data["per_frame"])
    return {"s": np.array(data["separations_beads"], dtype=float),
            "r2": np.array(data["mean_square_distance"], dtype=float),
            "contact": np.array(data["contact_probability"], dtype=float),
            "contact_sem": np.array(data["contact_probability_sd_over_frames"], dtype=float) / math.sqrt(frames),
            "frames": frames}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", required=True, help="output folder of an environment_size run")
    parser.add_argument("--output", default=str(DATA / "environment-size-wall.json"))
    args = parser.parse_args()
    run = Path(args.run)
    plan = json.loads((run / "plan.json").read_text(encoding="utf-8"))
    report = json.loads((run / "report.json").read_text(encoding="utf-8"))
    raw = [json.loads(path.read_text(encoding="utf-8")) for path in sorted((run / "raw").glob("*.json"))]
    reference = load_reference()
    out = {"study": plan["study"], "scale": plan["scale"], "plan_created_utc": plan["created_utc"],
           "source_sha256": plan["source_sha256"], "contact_excess": CONTACT_EXCESS,
           "reference_frames": reference["frames"], "cases": {}}
    groups = {}
    for case in plan["cases"]:
        results = sorted((r for r in raw if r["case"]["id"] == case["id"] and r.get("complete")), key=lambda r: r["replica"])
        if len(results) >= 2 and case["id"] in report["summary"]["cases"]:
            groups[case["id"]] = (case, [r["observables"] for r in results])
    bare = [observables for case, observables in groups.values() if not case.get("crowders")]
    largest = max(bare, key=lambda observables: observables[0]["beads"]) if bare else None
    for name, (case, observables) in groups.items():
        onset = report["summary"]["cases"][name].get("onset_separation")
        out["cases"][name] = analyse_case(case, observables, onset, reference, largest)
    Path(args.output).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for name, block in out["cases"].items():
        far = block.get("long_range", {})
        print(f"{name}: Rg^2 over uniform sphere {block['rg2_over_uniform_sphere']:.4f}; "
              f"far R^2 over (6/5)R^2 {far.get('far_r2_over_six_fifths_r2')}, required by the sum rule "
              f"{far.get('required_far_over_six_fifths_r2')}; distance onset {block['distance_onset_kb']}, "
              f"contact onset {block.get('contact_onset_kb')}, contact deficit onset {block.get('contact_deficit_onset_kb')}")


if __name__ == "__main__":
    main()
