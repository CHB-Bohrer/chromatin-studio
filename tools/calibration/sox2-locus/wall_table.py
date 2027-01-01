"""Distances by position in the sphere: is the inner part of a model's sphere a chain without a wall?

    python wall_table.py [--study <output folder of a sox2_locus run>] [--whole-sphere <folder> ...]
                         [--reference-profile <JSON of wall_profile.py>] [--skip-units U]

A wall folds a chain back, so pairs next to it are closer than in a large volume, and the
average over a whole sphere is short of a chain without a wall in every sphere in reach
(docs/SOX2_LOCUS.md, "The wall of every sphere"). The inner part of a sphere is not. This
reads the record by position that the study (``r2_shells``) and the whole-sphere chain
(``--shells``) write, and the wall profile of the large reference chain
(``tools/calibration/jusuf2026-clock/wall_profile.py``), and prints, per separation:

* all pairs over inner pairs for each system (how much its own wall takes off);
* the inner value of the whole-sphere chain over the inner value of the reference chain
  (is the inner part of this sphere as free as the inner part of the large one?);
* the chain among filler over the whole-sphere chain (does the filler stand in for
  chain?) and its two kinds of start against each other, both on the inner pairs, that is
  position for position: the average over all pairs also depends on where in the sphere a
  chain happens to sit, which takes far longer to settle than the distances themselves;
* the labelled pairs of the study by position (reported only).

"Inner" is the shells whose outer radius is within ``--inner`` of the sphere radius (default
0.6: the first two of ten shells of equal volume, a fifth of the volume). The pair's middle
bead decides its shell. Errors come from four time blocks per run; the limit for the worst
of several separations is the project standard's (``chromatin_studio.sampling.z_limit``,
with the comparison's degrees of freedom), and a comparison against a stated size counts
only if its standard error is at most half that size.

The verdict follows the rule written down before the larger-sphere check was run
(docs/SOX2_LOCUS.md, "Rule for a check by position"). Read-only, writes nothing, opens
files of running jobs with full sharing. Everything printed about unfinished or short runs
is PRELIMINARY: a reading for deciding whether to go on, not a result.
"""

import argparse
import io
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from relaxation_peek import load, read_shared  # noqa: E402

RULE_SEPARATIONS = (5, 10, 20, 50)    # beads: the separations the verdict rests on
RULE_REFERENCE = 0.03                 # allowed distance of an inner value from the reference's inner value (fraction)
RULE_CONTACTS = 0.10        # smallest change of a contact frequency that matters here (the wall's own is 13% at 50 beads)
BLOCKS = 4                            # time blocks per run that the errors come from


def limit(tests, freedom):
    """The standard's limit for the worst of ``tests`` comparisons (version 1.2: Student's t with the degrees of freedom)."""
    from chromatin_studio import sampling
    return float(sampling.z_limit(int(tests), float(freedom)))


def inner_count(edges, inner):
    return max(1, int(np.sum(np.asarray(edges, dtype=float) <= inner + 1e-12)))


def regroup(blocks, count=BLOCKS):
    """Blocks of sums (blocks x separations x shells x 3) in ``count`` consecutive groups; empty blocks dropped."""
    blocks = np.asarray(blocks, dtype=float)
    blocks = blocks[blocks[..., 2].sum(axis=(1, 2)) > 0]
    if len(blocks) < count:
        return None
    return np.stack([part.sum(axis=0) for part in np.array_split(blocks, count)])


def values(groups, inside):
    """Per group and separation: mean square distance of the inner pairs and of all pairs, and the same for contacts."""
    with np.errstate(invalid="ignore", divide="ignore"):
        inner, whole = groups[:, :, :inside].sum(axis=2), groups.sum(axis=2)
        return {"inner": inner[..., 0] / inner[..., 2], "all": whole[..., 0] / whole[..., 2],
                "contact_inner": inner[..., 1] / inner[..., 2], "contact_all": whole[..., 1] / whole[..., 2],
                "inner_share": inner[..., 2] / whole[..., 2]}


def mean_sem(rows):
    rows = np.asarray(rows, dtype=float)
    return rows.mean(axis=0), rows.std(axis=0, ddof=1) / np.sqrt(len(rows))


def welch(first, second):
    """(first - second) / error and the degrees of freedom, from two sets of block values."""
    first, second = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    a, b = first.var(axis=0, ddof=1) / len(first), second.var(axis=0, ddof=1) / len(second)
    total = a + b
    with np.errstate(invalid="ignore", divide="ignore"):
        freedom = total ** 2 / (a ** 2 / (len(first) - 1) + b ** 2 / (len(second) - 1))
        return (first.mean(axis=0) - second.mean(axis=0)) / np.sqrt(total), freedom


def study_runs(output, case, inner):
    """Per replica of a study folder that recorded by position: block values, start kind, label pairs."""
    cases, skipped = load(output)
    runs = []
    for record in cases.get(case, []):
        shells = record.get("r2_shells")
        if not shells:
            continue
        groups = regroup(shells["blocks"])
        if groups is None:
            print(f"  {record['_file']}: fewer than {BLOCKS} blocks recorded yet")
            continue
        inside = inner_count(shells["outer_radius_over_sphere_radius"], inner)
        labels = {}
        for name, rows in (shells.get("label_blocks") or {}).items():
            rows = np.asarray(rows, dtype=float).sum(axis=0)                 # shells x (sum, samples)
            labels[name] = (rows[:inside].sum(axis=0), rows.sum(axis=0))
        runs.append({"name": record["_file"], "start": record.get("start", "walk"), "complete": record["_complete"],
                     "separations": [int(s) for s in record["r2_separations"]], "inside": inside,
                     "values": values(groups, inside), "labels": labels, "sphere": shells["sphere_radius"]})
        if shells.get("held_blocks"):
            # The held region's own pairs, and every other pair of the chain (all pairs minus the region's).
            kept = np.asarray(shells["blocks"], dtype=float)[..., 2].sum(axis=(1, 2)) > 0
            region = regroup(np.asarray(shells["held_blocks"], dtype=float)[kept])
            runs[-1].update(held=values(region, inside), rest=values(groups - region, inside), hold=shells["held_region"])
    return runs, skipped


def sphere_runs(folders, skip, inner):
    """Per whole-sphere run that recorded by position: block values after ``skip`` time units."""
    runs = []
    for folder in folders:
        with np.load(io.BytesIO(read_shared(Path(folder) / "series.npz")), allow_pickle=False) as data:
            if "shell_blocks" not in data:
                print(f"  {folder}: no record by position (run it with --shells)")
                continue
            moments, size = np.asarray(data["time"]), int(data["shell_block"])
            blocks, separations = np.asarray(data["shell_blocks"]), [int(s) for s in data["separations"]]
        begins = moments[0::size][:len(blocks)]                               # time of the first sample of each block
        blocks = blocks[:len(begins)][begins > skip]
        groups = regroup(blocks)
        if groups is None:
            print(f"  {folder}: fewer than {BLOCKS} blocks beyond the first {skip:.0f} time units yet")
            continue
        shells = groups.shape[2]
        edges = [((k + 1) / shells) ** (1.0 / 3.0) for k in range(shells)]
        inside = inner_count(edges, inner)
        runs.append({"name": str(folder), "separations": separations, "inside": inside, "values": values(groups, inside),
                     "to": float(moments[-1])})
    return runs


def pooled(runs, key, columns):
    """Block values of several runs as one set (runs x blocks rows), at the chosen separation columns."""
    return np.concatenate([np.asarray(run["values"][key])[:, columns] for run in runs])


def held_rules(held, rest, reference, separations, rule, starts, compared, outcome, open_points):
    """The rule for a held locus: the held region's inner pairs against the reference, against the rest of the same
    chain (block for block), and between the two kinds of start. Contacts are tested against the rest as well."""
    columns = list(range(len(separations)))
    hold = held[0]["hold"]
    print(f"held region: {hold['half_width']} beads to each side of bead {hold['bead']}, hold {hold['hold']}; "
          f"{float(np.mean(pooled(held, 'inner_share', columns))):.0%} of its pairs are inner")
    inner, inner_sem = mean_sem(pooled(held, "inner", columns))
    if reference:
        ratio = np.array([inner[k] / reference[s]["r2_inner"] if s in reference else np.nan for k, s in enumerate(separations)])
        error = np.array([ratio[k] * np.hypot(inner_sem[k] / inner[k], (reference[s].get("r2_inner_se") or 0.0) / reference[s]["r2_inner"])
                          if s in reference else np.nan for k, s in enumerate(separations)])
        print(row("held region, inner / reference inner", ratio))
        print(row("   its standard error", error, "{:8.4f}"))
        tested = [k for k in rule if np.isfinite(ratio[k])]
        if not tested:
            open_points.append("the reference profile has none of the rule's separations")
        elif np.any(error[tested] > 0.5 * RULE_REFERENCE):
            open_points.append(f"held region against the reference: standard error above {0.5 * RULE_REFERENCE:.1%} at "
                               + ", ".join(str(separations[k]) for k in tested if error[k] > 0.5 * RULE_REFERENCE) + " beads (cannot count yet)")
        else:
            worst = max(tested, key=lambda k: abs(ratio[k] - 1.0))
            outcome.append(abs(ratio[worst] - 1.0) <= RULE_REFERENCE)
            print(f"  rule H1, held region within {RULE_REFERENCE:.0%} of the reference's inner pairs: "
                  f"{'met' if outcome[-1] else 'NOT MET'} (worst {ratio[worst] - 1.0:+.1%} at {separations[worst]} beads)")
    else:
        open_points.append("no reference profile given")
    # Block for block within each run: the region and the rest of the chain share the run, so their difference is
    # taken per block and tested against zero (a paired comparison; an unpaired one would hide a real difference).
    for key, label, precision, number, what in (
            ("inner", "distances", 0.5 * RULE_REFERENCE, "H2", "the hold leaves distances in the region unchanged"),
            ("contact_inner", "contacts", 0.5 * RULE_CONTACTS, "H3", "the hold leaves contacts in the region unchanged")):
        a, b = pooled(held, key, columns), pooled(rest, key, columns)
        with np.errstate(invalid="ignore", divide="ignore"):
            difference = a - b
            error = difference.std(axis=0, ddof=1) / np.sqrt(len(difference))
            z, relative = difference.mean(axis=0) / error, error / b.mean(axis=0)
        z = np.where(difference.mean(axis=0) == 0.0, 0.0, z)
        allowed = limit(len(rule), len(difference) - 1)
        print(row(f"held region over rest of chain, inner {label}", a.mean(axis=0) / b.mean(axis=0)))
        print(row("   difference / error (block for block)", z, "{:8.2f}"))
        print(row("   standard error of the ratio", relative, "{:8.4f}"))
        coarse = [separations[k] for k in rule if not relative[k] <= precision]
        if coarse:
            open_points.append(f"{what}: standard error above {precision:.1%} at " + ", ".join(str(s) for s in coarse)
                               + " beads (cannot count yet)")
            continue
        outcome.append(bool(np.all(np.abs(z[rule]) <= allowed)))
        worst = max(rule, key=lambda k: abs(z[k]))
        print(f"  rule {number}, {what}: {'met' if outcome[-1] else 'NOT MET'} "
              f"(worst {z[worst]:+.2f} against {allowed:.2f} at {separations[worst]} beads)")
    if len(starts) == 2 and all(sum(r["start"] == s for r in held) >= 2 for s in starts):
        compared([r for r in held if r["start"] == starts[0]], [r for r in held if r["start"] == starts[1]],
                 f"held region, {starts[0]} over {starts[1]} starts", "H4", "the two kinds of start agree in the held region")
    else:
        open_points.append("needs two replicas of each kind of start")


def row(label, numbers, form="{:8.3f}"):
    return f"  {label:<44s}" + " ".join(form.format(v) if np.isfinite(v) else "       -" for v in numbers)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--study", type=Path, default=None, help="output folder of a sox2_locus run made with r2_shells")
    parser.add_argument("--case", default="bare")
    parser.add_argument("--whole-sphere", nargs="*", type=Path, default=[], help="folders of whole_sphere_chain.py runs made with --shells")
    parser.add_argument("--reference-profile", type=Path, default=None, help="JSON written by wall_profile.py for the large reference chain")
    parser.add_argument("--skip-units", type=float, default=125000.0, help="time left out at the start of each whole-sphere run")
    parser.add_argument("--inner", type=float, default=0.6, help="shells within this fraction of the sphere radius count as inner")
    args = parser.parse_args(argv)

    chain, skipped = study_runs(args.study, args.case, args.inner) if args.study else ([], [])
    spheres = sphere_runs(args.whole_sphere, args.skip_units, args.inner)
    reference = None
    if args.reference_profile:
        profile = json.loads(read_shared(args.reference_profile).decode("utf-8"))
        reference = {int(r["separation_beads"]): r for r in profile["rows"]}
        if abs(profile["inner_radius_over_sphere_radius"] - args.inner) > 0.1:
            print(f"  note: the reference profile's inner part ends at {profile['inner_radius_over_sphere_radius']:.2f} of its radius")
    if not chain and not spheres:
        raise SystemExit("Nothing with a record by position was found.")
    separations = (chain or spheres)[0]["separations"]
    columns = list(range(len(separations)))
    print("PRELIMINARY unless every run has ended and the study report says otherwise." if not all(r.get("complete", True) for r in chain)
          else "All study replicas given have ended.")
    for note in skipped:
        print(f"  skipped {note}")
    print(row("separation (beads)", separations, "{:8d}"))
    outcome, open_points = [], []
    rule = [k for k, s in enumerate(separations) if s in RULE_SEPARATIONS]

    if reference:
        print(row("reference chain: all / inner", [reference[s]["all_over_inner"] if s in reference else np.nan for s in separations]))
    if spheres:
        inner, inner_sem = mean_sem(pooled(spheres, "inner", columns))
        whole, _ = mean_sem(pooled(spheres, "all", columns))
        print(f"whole-sphere chain ({len(spheres)} runs, {BLOCKS} blocks each; inner part holds "
              f"{float(np.mean(pooled(spheres, 'inner_share', columns))):.0%} of the pairs)")
        print(row("all / inner", whole / inner))
        print(row("contacts: all / inner", mean_sem(pooled(spheres, "contact_all", columns))[0] / mean_sem(pooled(spheres, "contact_inner", columns))[0]))
        if reference:
            ratio = np.array([inner[k] / reference[s]["r2_inner"] if s in reference else np.nan for k, s in enumerate(separations)])
            error = np.array([ratio[k] * np.hypot(inner_sem[k] / inner[k], (reference[s].get("r2_inner_se") or 0.0) / reference[s]["r2_inner"])
                              if s in reference else np.nan for k, s in enumerate(separations)])
            print(row("inner / reference inner", ratio))
            print(row("   its standard error", error, "{:8.4f}"))
            tested = [k for k in rule if np.isfinite(ratio[k])]
            if not tested:
                open_points.append("the reference profile has none of the rule's separations")
            elif np.any(error[tested] > 0.5 * RULE_REFERENCE):
                open_points.append(f"inner part against the reference: standard error above {0.5 * RULE_REFERENCE:.1%} at "
                                   + ", ".join(str(separations[k]) for k in tested if error[k] > 0.5 * RULE_REFERENCE) + " beads (cannot count yet)")
            else:
                worst = max(tested, key=lambda k: abs(ratio[k] - 1.0))
                met = abs(ratio[worst] - 1.0) <= RULE_REFERENCE
                outcome.append(met)
                print(f"  rule 1, inner part of the sphere within {RULE_REFERENCE:.0%} of the reference's inner part: "
                      f"{'met' if met else 'NOT MET'} (worst {ratio[worst] - 1.0:+.1%} at {separations[worst]} beads)")
        else:
            open_points.append("no reference profile given")
    if chain:
        starts = sorted({r["start"] for r in chain})
        inner, inner_sem = mean_sem(pooled(chain, "inner", columns))
        whole, whole_sem = mean_sem(pooled(chain, "all", columns))
        print(f"chain among filler ({len(chain)} replicas: " + ", ".join(f"{sum(r['start'] == s for r in chain)} {s}" for s in starts)
              + f"; inner part holds {float(np.mean(pooled(chain, 'inner_share', columns))):.0%} of the pairs)")
        print(row("all / inner", whole / inner))
        if reference:
            ratio = np.array([inner[k] / reference[s]["r2_inner"] if s in reference else np.nan for k, s in enumerate(separations)])
            print(row("inner / reference inner (reported)", ratio))
            print(row("   standard error of the inner value", inner_sem / inner, "{:8.4f}"))
        def compared(first, second, title, number, what):
            """One rule: inner pairs of two sets of runs, position for position. All pairs are printed beside it."""
            for key, label in (("inner", "inner pairs"), ("all", "all pairs (reported)")):
                a, a_sem = mean_sem(pooled(first, key, columns))
                b, b_sem = mean_sem(pooled(second, key, columns))
                z, freedom = welch(pooled(first, key, columns), pooled(second, key, columns))
                print(row(f"{title}, {label}", a / b))
                print(row("   difference / error", z, "{:8.2f}"))
                if key != "inner":
                    continue
                error = (a / b) * np.hypot(a_sem / a, b_sem / b)
                allowed = np.array([limit(len(rule), f) if np.isfinite(f) and f >= 1 else np.nan for f in freedom])
                print(row("   allowed (standard, worst of the rule's)", allowed, "{:8.2f}"))
                print(row("   standard error of the ratio", error, "{:8.4f}"))
                coarse = [separations[k] for k in rule if not error[k] <= 0.5 * RULE_REFERENCE]
                if coarse:
                    open_points.append(f"{what}: standard error above {0.5 * RULE_REFERENCE:.1%} at "
                                       + ", ".join(str(s) for s in coarse) + " beads (cannot count yet)")
                    continue
                met = bool(np.all(np.abs(z[rule]) <= allowed[rule]))
                outcome.append(met)
                worst = max(rule, key=lambda k: abs(z[k]) / allowed[k])
                print(f"  rule {number}, {what} (inner pairs): {'met' if met else 'NOT MET'} "
                      f"(worst {z[worst]:+.2f} against {allowed[worst]:.2f} at {separations[worst]} beads)")

        held = [dict(r, values=r["held"]) for r in chain if "held" in r]
        if held:
            held_rules(held, [dict(r, values=r["rest"]) for r in chain if "held" in r], reference, separations, rule,
                       starts, compared, outcome, open_points)
        elif spheres:
            compared(chain, spheres, "over whole-sphere chain", 2, "filler stands in for chain")
        else:
            open_points.append("no whole-sphere run with a record by position")
        if held:
            pass
        elif len(starts) == 2 and all(sum(r["start"] == s for r in chain) >= 2 for s in starts):
            compared([r for r in chain if r["start"] == starts[0]], [r for r in chain if r["start"] == starts[1]],
                     f"{starts[0]} over {starts[1]} starts", 3, "the two kinds of start agree")
        else:
            open_points.append("needs two replicas of each kind of start")
        names = sorted(chain[0]["labels"])
        if names:
            print("labelled pairs, mean square distance (bead lengths squared), inner samples and all samples:")
            for name in names:
                inside = np.sum([r["labels"][name][0] for r in chain], axis=0)
                every = np.sum([r["labels"][name][1] for r in chain], axis=0)
                if inside[1] > 0:
                    print(f"  {name:<22s} inner {inside[0] / inside[1]:9.2f} ({inside[1] / every[1]:.0%} of the samples)   all {every[0] / every[1]:9.2f}")
    still_running = [r["name"] for r in chain if not r["complete"]]
    if still_running:
        open_points.append(f"{len(still_running)} replicas still running")
    if open_points or not outcome:
        verdict = "INCOMPLETE" + (" (so far: " + ("no rule failed" if all(outcome) else "a rule is NOT MET") + ")" if outcome else "")
    else:
        verdict = "PASSES" if all(outcome) else "FAILS"
    kind = "a held locus" if any("held" in r for r in chain) else "a check by position"
    print(f"Rule for {kind} ({', '.join(str(s) for s in RULE_SEPARATIONS)} beads): {verdict}")
    for point in open_points:
        print(f"  open: {point}")
    return {"verdict": verdict, "outcome": outcome, "open": open_points}


if __name__ == "__main__":
    main()
