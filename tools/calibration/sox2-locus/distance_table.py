"""Mean square distance along the bare chain at every recorded separation, against its references.

    python distance_table.py <output folder of a sox2_locus run> [--whole-sphere <folder> ...]

The check that stage 1 of the production runs lacked. Its size rule compared the bare chain
with the large reference chain at 125 kb only; the chain among free filler beads passed
there (9%) while it was 16% too large at 50 kb. This prints the comparison at **every**
separation the study records, for runs that are finished or still going:

* each bare replica's mean square distance over the 70,000-bead reference chain
  (``references/large-chain/chain-70k-statistics.json``; its error is the spread of its
  frames), the mean over replicas with its standard error, and the two kinds of start
  apart;
* the first and the second half of the sampled time (from the recorded block series), so
  that a chain that is still drifting shows;
* with ``--whole-sphere``, the same against one chain filling the same sphere
  (``whole_sphere_chain.py``): the like-for-like reference, same engine and same wall;
* the exponent of the mean square distance and the contact-decay slopes at 5 to 20 and
  5 to 50 kb, per window with the error over replicas, beside the reference chain's
  exponent and the Micro-C slopes (not part of the verdict);
* a verdict by the rule written down before the check was run (``docs/SOX2_LOCUS.md``):
  from 2 to 50 beads the mean is within 3% of the large chain and, if whole-sphere runs
  are given, within two standard errors of them, and the two kinds of start agree within
  two standard errors. How "two standard errors" is applied was fixed on 2026-12-30,
  before any run of the check: the five separations are tested together, so the worst
  one may use the level of two standard errors shared among them (the project standard's
  rule for several observables), and the errors come from four time blocks per run with
  Student's t for their small number. Taken separation by separation with errors over two
  replicas per start, a chain that matches perfectly would have failed in about three
  cases out of four (simulated with independent separations).
  Both limits are printed: Student's t, which the verdict uses and which the standard
  itself uses since version 1.2 (owner's choice of 2027-01-01; the limit comes from
  ``sampling.z_limit``), and the normal limit it had before (2.61 for five separations),
  with a line that says whether the outcome depends on the choice.

Read-only, one process, writes nothing. Files of a running job are opened with full
sharing (``relaxation_peek.read_shared``), so reading here cannot make the job's next save
fail on Windows. It needs numpy, scipy, this folder's ``relaxation_peek.py`` and the standard's limit
(``chromatin_studio.sampling.z_limit``, taken from the checkout this file lies in); nothing of the
study or the engine is imported, so it can be run next to jobs started from another checkout.

Everything printed about unfinished or short runs is PRELIMINARY: a reading for deciding
whether to go on, not a result. The sampling label of a result is the study report's.
"""

import argparse
import io
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from relaxation_peek import load, read_shared  # noqa: E402
from chromatin_studio import sampling  # noqa: E402  (the standard's limit; from this checkout, not the run's)

REFERENCE = Path(__file__).resolve().parents[3] / "references" / "large-chain" / "chain-70k-statistics.json"
RULE_FROM, RULE_TO = 2, 50            # beads: the separations the verdict rests on
RULE_REFERENCE = 0.03                 # allowed distance from the large chain (fraction)
RULE_Z = 2.0                          # allowed distance from the whole-sphere chain and between starts (standard errors)
BLOCKS = 4                            # time blocks per run that the two comparisons take their errors from


def reference_values(path, separations):
    """Large-chain mean square distance and its standard error at ``separations`` (log-log interpolation)."""
    reference = json.loads(Path(path).read_text(encoding="utf-8"))
    beads = np.log(reference["separations_beads"])
    value = np.exp(np.interp(np.log(separations), beads, np.log(reference["mean_square_distance"])))
    frames = len(reference.get("per_frame") or []) or 1
    spread = np.interp(np.log(separations), beads, reference["mean_square_distance_sd_over_frames"])
    return value, spread / math.sqrt(frames), frames


def mean_sem(rows):
    rows = np.asarray(rows, dtype=float)
    if len(rows) < 2:
        return rows.mean(axis=0), np.full(rows.shape[1], np.nan)
    return rows.mean(axis=0), rows.std(axis=0, ddof=1) / math.sqrt(len(rows))


def halves(record, separations):
    """Mean square distance in the first and second half of a replica's recorded blocks, or None."""
    series = record.get("series")
    if not series or len(series.get("values") or []) < 4:
        return None
    names = series["names"]
    if any(f"r2_{s}" not in names for s in separations):
        return None
    values = np.asarray(series["values"], dtype=float)[:, [names.index(f"r2_{s}") for s in separations]]
    middle = len(values) // 2
    return values[:middle].mean(axis=0), values[middle:].mean(axis=0)


def blocks(record, separations):
    """Mean square distance in ``BLOCKS`` consecutive parts of a replica's sampled time, or None (too few rows)."""
    series = record.get("series")
    names = (series or {}).get("names") or []
    if not series or len(series.get("values") or []) < 2 * BLOCKS or any(f"r2_{s}" not in names for s in separations):
        return None
    values = np.asarray(series["values"], dtype=float)[:, [names.index(f"r2_{s}") for s in separations]]
    return [part.mean(axis=0) for part in np.array_split(values, BLOCKS)]


def limits(tests, freedom):
    """Largest |difference / error| allowed at one of ``tests`` separations tested together, per separation.

    The project standard's own limit (``chromatin_studio.sampling.z_limit``, version 1.2): the worst of
    several observables may use the two-sided level of two standard errors shared among them, and with
    errors from a handful of blocks the limit is Student's t quantile at the comparison's degrees of
    freedom (Welch). This file keeps no copy of the rule.
    """
    return np.array([sampling.z_limit(tests, max(1.0, float(f))) for f in np.atleast_1d(np.asarray(freedom, dtype=float))])


def difference(first, second):
    """Welch comparison of two sets of block means: (first - second) / error, and its degrees of freedom."""
    first, second = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    spread_a, spread_b = first.var(axis=0, ddof=1) / len(first), second.var(axis=0, ddof=1) / len(second)
    total = spread_a + spread_b
    freedom = total ** 2 / (spread_a ** 2 / (len(first) - 1) + spread_b ** 2 / (len(second) - 1))
    return (first.mean(axis=0) - second.mean(axis=0)) / np.sqrt(total), freedom


WINDOWS = ((5, 20), (5, 50))          # beads (kb): the windows the exponents are fitted in
MICROC = Path(__file__).resolve().parents[3] / "references" / "sox2" / "microc_ps_1kb.csv"


def slope(separation, value, low, high):
    """Unweighted log-log slope of ``value`` against ``separation`` within [low, high]; nan with under 3 points."""
    separation, value = np.asarray(separation, dtype=float), np.asarray(value, dtype=float)
    keep = (separation >= low) & (separation <= high) & np.isfinite(value) & (value > 0)
    if keep.sum() < 3:
        return float("nan")
    return float(np.polyfit(np.log(separation[keep]), np.log(value[keep]), 1)[0])


def contact_curve(record, k):
    """Contact probability against separation in beads for the record's k-th cutoff (the study's ``_model_ps``)."""
    n = record["beads"]
    counts = np.asarray(record["ps"][k], dtype=float)
    return counts / np.maximum(1, n - np.arange(n)) / record["samples"]


def exponents(records, separations, reference):
    """Printed lines: distance exponent and contact-decay slopes per window, mean and s.e. over replicas."""
    lines = []
    head = "".join(f"{f'{low}-{high} kb':>18s}" for low, high in WINDOWS)
    lines.append(f"  {'':<44s}{head}")

    def line(label, per_replica):
        cells = ""
        for column in np.asarray(per_replica, dtype=float).T:
            column = column[np.isfinite(column)]
            if not len(column):
                cells += f"{'-':>18s}"
            elif len(column) == 1:
                cells += f"{column[0]:>18.3f}"
            else:
                cells += f"{column.mean():>9.3f} +- {column.std(ddof=1) / math.sqrt(len(column)):.3f}"
        lines.append(f"  {label:<44s}{cells}")

    points = [s for s in separations if WINDOWS[-1][0] <= s <= WINDOWS[-1][1]]
    lines.append(f"  distance: <R^2> ~ s^exponent, fitted at the recorded separations {points} within each window")
    line("  large chain (reference)", [[slope(separations, reference, *window) for window in WINDOWS]])
    line(f"  bare chain here ({len(records)} replicas)",
         [[slope(separations, np.asarray(r["r2_sum"], dtype=float) / r["samples"], *window) for window in WINDOWS]
          for r in records])
    if all(r.get("ps") and r.get("cutoffs") for r in records):
        lines.append("  contacts: P(s) ~ s^slope, every separation in the window, unweighted (as the study's report)")
        if MICROC.exists():
            import csv
            with MICROC.open(newline="") as handle:
                data = [float(row["balanced_frequency"]) if row["balanced_frequency"] else float("nan")
                        for row in csv.DictReader(handle)]
            line("  Micro-C (Hsieh 2020, references/sox2)", [[slope(np.arange(len(data)), data, *window) for window in WINDOWS]])
        for k, cutoff in enumerate(records[0]["cutoffs"]):
            curves = [contact_curve(r, k) for r in records]
            line(f"  bare chain here, contact radius {cutoff:g}",
                 [[slope(np.arange(len(c)), c, *window) for window in WINDOWS] for c in curves])
    return lines


def whole_sphere(folders, skip):
    """Per run: mean after ``skip`` time units; block means for the error; sampled time."""
    runs = []
    for folder in folders:
        with np.load(io.BytesIO(read_shared(Path(folder) / "series.npz")), allow_pickle=False) as data:
            moments, r2, separations = np.asarray(data["time"]), np.asarray(data["r2"]), [int(s) for s in data["separations"]]
        keep = moments > skip
        if keep.sum() < 8:
            print(f"  {folder}: at {moments[-1] if len(moments) else 0:.0f} time units, nothing beyond the first {skip:.0f} yet")
            continue
        used = r2[keep]
        runs.append({"folder": str(folder), "separations": separations, "mean": used.mean(axis=0),
                     "blocks": [block.mean(axis=0) for block in np.array_split(used, BLOCKS)],
                     "from": float(moments[keep][0]), "to": float(moments[-1])})
    return runs


def row(label, values, form="{:8.3f}"):
    return f"  {label:<34s}" + "".join(form.format(v) if np.isfinite(v) else "       -" for v in values)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("output", type=Path, help="output folder of a sox2_locus run (holds raw/)")
    parser.add_argument("--case", default="bare")
    parser.add_argument("--whole-sphere", nargs="*", default=[], type=Path, help="folders of whole_sphere_chain.py runs")
    parser.add_argument("--skip-units", type=float, default=None,
                        help="time left out at the start of the whole-sphere runs (default: the replicas' burn-in)")
    parser.add_argument("--reference", type=Path, default=REFERENCE)
    args = parser.parse_args(argv)

    cases, skipped = load(args.output)
    records = [r for r in cases.get(args.case, []) if r.get("samples") and r.get("r2_sum")]
    for note in skipped:
        print(f"skipped {note}")
    if not records:
        raise SystemExit(f"No samples of case '{args.case}' in {args.output} yet (partial files appear after the burn-in).")
    records.sort(key=lambda r: (r.get("_replica") is None, r.get("_replica")))
    separations = [int(s) for s in records[0]["r2_separations"]]
    reference, reference_sem, frames = reference_values(args.reference, separations)
    first = records[0]
    filler = first.get("particles", 0) - first.get("chain_beads", first.get("beads", 0))
    size = int(first.get("filler_chain_beads", 1) or 1)
    print(f"{args.output}: case {args.case}, {len(records)} replicas with samples; chain of {first.get('chain_beads')} beads among "
          f"{filler} filler beads ({'chains of ' + str(size) if size > 1 else 'free beads'}), sphere radius "
          f"{first.get('confinement_radius')}.")
    print("PRELIMINARY reading (see the note at the end).\n")
    print(row("separation (beads)", separations, "{:8.0f}"))
    print(row(f"large chain <R^2> ({frames} frames)", reference, "{:8.2f}"))
    print(row("  its standard error (%)", 100 * reference_sem / reference, "{:8.2f}"))
    print("\nmean square distance / large chain, per replica (sampled time after the burn-in, time units):")
    ratios, kinds = [], []
    for record in records:
        ratio = np.asarray(record["r2_sum"], dtype=float) / record["samples"] / reference
        ratios.append(ratio)
        kinds.append(record.get("start", "walk"))
        sampled = record["time_done"] - (record.get("burn_in_units") or 0.0)
        state = "finished" if record["_complete"] else "running"
        print(row(f"r{record['_replica']} {kinds[-1]:<7s} {sampled:9.0f} {state}", ratio))
    mean, sem = mean_sem(ratios)
    print(row("mean over replicas", mean))
    print(row("  standard error", sem, "{:8.4f}"))
    by_kind = {kind: mean_sem([r for r, k in zip(ratios, kinds) if k == kind]) for kind in sorted(set(kinds))}
    start_z = start_freedom = None
    if len(by_kind) == 2:
        (a, (mean_a, sem_a)), (b, (mean_b, sem_b)) = by_kind.items()
        for kind, (kind_mean, _) in by_kind.items():
            print(row(f"mean, start '{kind}' ({kinds.count(kind)})", kind_mean))
        parts = {kind: [record_blocks for record, k in zip(records, kinds) if k == kind
                        for record_blocks in [blocks(record, separations)]] for kind in (a, b)}
        if all(parts[kind] and all(parts[kind]) and len(parts[kind]) * BLOCKS >= 2 * BLOCKS for kind in (a, b)):
            start_z, start_freedom = difference(*(np.asarray([block for run in parts[kind] for block in run]) / reference
                                                 for kind in (a, b)))
            print(row(f"  ({a} - {b}) / error from time blocks", start_z, "{:8.2f}"))
        else:
            print("  the two kinds of start cannot be compared yet (two replicas of each with a recorded series are needed)")
    else:
        print("  only one kind of start has samples: the comparison between starts is not possible yet")
    split = [halves(record, separations) for record in records]
    if all(split):
        early, late = (np.mean([part[k] for part in split], axis=0) / reference for k in (0, 1))
        print(row("first half of the sampled time", early))
        print(row("second half", late))
        print(row("  second / first", late / early))

    spheres = []
    if args.whole_sphere:
        skip = args.skip_units if args.skip_units is not None else max(r.get("burn_in_units") or 0.0 for r in records)
        print(f"\none chain filling the same sphere (first {skip:.0f} time units left out), mean square distance / large chain:")
        spheres = [run for run in whole_sphere(args.whole_sphere, skip) if run["separations"] == separations]
        for run in spheres:
            print(row(f"{Path(run['folder']).name} {run['from']:.0f}-{run['to']:.0f}", run["mean"] / reference))
    sphere_z = sphere_freedom = None
    if spheres:
        blocks_ws = np.asarray([block for run in spheres for block in run["blocks"]]) / reference
        sphere_mean, sphere_sem = mean_sem(blocks_ws)
        print(row("mean", sphere_mean))
        print(row(f"  standard error ({len(blocks_ws)} blocks)", sphere_sem, "{:8.4f}"))
        print(row("chain among filler / whole sphere", mean / sphere_mean))
        own = [blocks(record, separations) for record in records]
        if all(own):
            sphere_z, sphere_freedom = difference(np.asarray([block for run in own for block in run]) / reference, blocks_ws)
            print(row("  difference / error from time blocks", sphere_z, "{:8.2f}"))

    print("\nexponents (PRELIMINARY like everything here; the contact radius is in bead diameters, 1.5 = 32 nm at 21.3 nm per bead):")
    for text in exponents(records, separations, reference):
        print(text)
    for run in spheres:
        values = [slope(separations, run["mean"], *window) for window in WINDOWS]
        print(f"  {'  whole-sphere chain ' + Path(run['folder']).name + ', distance':<44s}" + "".join(f"{v:>18.3f}" for v in values))

    tested = [k for k, s in enumerate(separations) if RULE_FROM <= s <= RULE_TO]
    print(f"\nrule (written before the check): from {RULE_FROM} to {RULE_TO} beads, within {RULE_REFERENCE:.0%} of the large chain; "
          f"within {RULE_Z:g} standard errors of the whole-sphere chain; the two starts within {RULE_Z:g} standard errors.\n"
          f"  The {len(tested)} separations are tested together: as in the project standard the worst one may use the level of "
          f"{RULE_Z:g} standard errors shared among them, with errors from {BLOCKS} time blocks per run (Student's t).")
    outcomes = []
    worst = max(tested, key=lambda k: abs(mean[k] - 1.0))
    outcomes.append(("large chain", bool(abs(mean[worst] - 1.0) <= RULE_REFERENCE),
                     f"largest deviation {100 * (mean[worst] - 1.0):+.1f}% at {separations[worst]} beads"))
    normal = float(sampling.z_limit(len(tested)))  # the same shared level with the normal distribution (the limit before version 1.2)
    normal_met = []
    for name, statistic, freedom, missing in (
            ("whole-sphere chain", sphere_z, sphere_freedom, f"no whole-sphere runs with samples, or a replica with fewer than {2 * BLOCKS} recorded blocks"),
            ("two starts", start_z, start_freedom, f"needs two replicas of each kind of start, each with {2 * BLOCKS} recorded blocks or more")):
        if statistic is None or not np.all(np.isfinite(statistic[tested])):
            outcomes.append((name, None, missing))
            continue
        limit = limits(len(tested), freedom)
        worst = max(tested, key=lambda k: abs(statistic[k]) / limit[k])
        largest = max(tested, key=lambda k: abs(statistic[k]))
        normal_met.append(bool(abs(statistic[largest]) <= normal))
        outcomes.append((name, bool(abs(statistic[worst]) <= limit[worst]),
                         f"worst {statistic[worst]:+.2f} at {separations[worst]} beads (allowed {limit[worst]:.2f}); "
                         f"by the normal limit {normal:.2f}: largest {statistic[largest]:+.2f} at {separations[largest]} beads, "
                         f"{'met' if normal_met[-1] else 'NOT MET'}"))
    for name, met, detail in outcomes:
        print(f"  {name:<20s} {'not tested' if met is None else 'met' if met else 'NOT MET':<10s} {detail}")
    verdict = ("FAILS" if any(met is False for _, met, _ in outcomes)
               else "INCOMPLETE" if any(met is None for _, met, _ in outcomes) else "PASSES")
    other = ("FAILS" if any(met is False for _, met, _ in outcomes[:1]) or not all(normal_met)
             else "INCOMPLETE" if any(met is None for _, met, _ in outcomes) else "PASSES")
    running = sum(1 for record in records if not record["_complete"])
    print(f"  check: {verdict}" + (f" so far ({running} of {len(records)} replicas still running: not the deciding reading)"
                                   if running else ""))
    print(f"  with the normal limit in place of Student's t (the standard's limit as it stands; fewer blocks make it too tight): "
          f"{other}" + ("" if other == verdict else "   <-- THE OUTCOME DEPENDS ON THE LIMIT"))
    print("\nNote: a reading of runs that are short or still going. The first-half/second-half line shows whether the chain "
          "still drifts; separations whose pairs relax slower than the sampled time are not equilibrated, whatever the "
          "table says. Not a result.")
    return verdict


if __name__ == "__main__":
    main()
