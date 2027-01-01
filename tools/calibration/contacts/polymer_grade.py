"""Grade a polymer comparison (polymer_match.py) against the research-grade standard.

The standard is docs/RESEARCH_GRADE.md; the checks themselves are chromatin_studio/sampling.py,
shared with every study. For each model of MAIN_DIR/polymer-match.json this script collects

* the relaxation time at the largest separation claimed, measured by relaxation.py
  (``--relaxation DIR`` with relaxation-<model>.json), and from it burn-in and production in
  relaxation times;
* the number of replicas (each has its own seed and its own starting walk);
* second half against first half, and the split R-hat of the contacts per bead;
* if given, the same model from a different starting state (``--other-start DIR``), at half the
  time step (``--half-dt DIR``) and as a doubled chain (``--double DIR``): the difference of every
  headline observable in combined standard errors. For the half step and the doubled chain the
  standard (version 1.1) also accepts a difference that is clear but small, its size plus two
  standard errors at most 1% of the value; such a difference is printed and belongs next to the
  number wherever it is reported. The comparison of starting states has no such route.

Every comparison (second half against first half, two kinds of start, half step, doubled chain,
and the two kinds of start inside a companion case) is passed to ``sampling.grade`` as one record
per observable with its degrees of freedom, and is held to the standard's limit for that number of
replicas (Student's t, version 1.2: ``sampling.z_limit``). No limit is computed here.

The half-step and the doubled case are companion cases (docs/RESEARCH_GRADE.md, "Companion cases").
Each must show that it is equilibrated in itself: replicas from two kinds of start
(``polymer_match.py --start-fraction 0.85 1.3``) that begin apart and end together, second half
against first half, and the split R-hat of every compared observable. ``companion_checks`` computes
and prints these; a companion that does not pass them does not count, and its criterion is then
not assessed. Whether the two kinds of start begin apart is judged from 64 freshly grown walks per
kind, from the generator and settings of the run (``start_power.start_ensemble``; the settings are
recorded and the run's own first sample is printed beside it). ``start_power.py`` says beforehand
whether the comparison of the two kinds of start could fail with the planned number of replicas.

Each chain's own contact curve depends on the size of the system (a 400 kb chain in its sphere),
so it is an intermediate quantity. The calibration's result is the contact ratio of the two chains,
and its size criterion is graded on the ratio in the doubled system against the ratio in the main
system (``ratio_records``, ``grade_ratio``; written as ``ratio_sampling``). It is assessed only
when both chains have a doubled run that is shown to be equilibrated.

Headline observables: the contact probability at the first cutoff in the separation bins up to
``--max-kb``, and <R^2(s)> at the separations up to it. Errors are over replicas. Without
``--max-kb`` the largest separation is the one the run is equilibrated to (5 relaxation times of
burn-in, 10 of production). The grade is written into MAIN_DIR/polymer-match.json as
models[name]["sampling"] and printed.

    python polymer_grade.py MAIN_DIR --relaxation DIR [--other-start DIR] [--half-dt DIR] [--double DIR] [--max-kb 20]
"""
import argparse
import json
import math
import os
import sys

import numpy as np
from scipy import optimize, stats

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, REPO)
from chromatin_studio import sampling  # noqa: E402

REFERENCES = ("fine", "fine_legacy")          # models that something else is fitted to: 16 replicas
COMPANIONS = ("time_step", "system_size")
# The smallest change of the contact ratio that matters where the calibration uses it, written down on
# 2026-12-30 before the 200 bp doubled run: the ratio is read at the level of its departures from one
# (15% to 33%) and the first-pass mark scores at 30% to 40%; 5% is a third of the smallest. It decides
# only whether a comparison could have failed (its standard error at most half of this), never whether
# it passed. Do not change it after a run.
RELEVANT_CHANGE = 0.05     # checks that must be equilibrated in themselves (the standard, "Companion cases")


def load(folder):
    return json.load(open(os.path.join(folder, "polymer-match.json")))


def relaxation_times(folder, name):
    """Measured tau(s) in steps: separations, times, resolved flags (relaxation.py)."""
    if not folder:
        return None
    path = os.path.join(folder, f"relaxation-{name}.json")
    if not os.path.exists(path):
        return None
    rel = json.load(open(path))
    rows = [(int(s), v["tau_steps"], bool(v["resolved"])) for s, v in rel["vector"].items() if v["tau_steps"]]
    rows.sort()
    return dict(separations=[r[0] for r in rows], tau=[r[1] for r in rows], resolved=[r[2] for r in rows],
                beads=rel["beads"], steps=rel["steps"], replicas=rel["replicas"])


def tau_at(rel, s):
    """Relaxation time at separation s: the largest measured value up to s (interpolated in between).

    In a sphere tau stops growing once the pair fills it, so the running maximum is used."""
    seps, tau = np.array(rel["separations"], dtype=float), np.maximum.accumulate(np.array(rel["tau"], dtype=float))
    value = float(np.exp(np.interp(np.log(s), np.log(seps), np.log(tau))))
    inside = s <= seps.max()
    k = int(np.searchsorted(seps, s))
    resolved = bool(inside and all(rel["resolved"][: min(k + 1, len(seps))]))
    return value, resolved


def observables(model, max_kb, cutoff):
    """Headline observables per replica: {name: (replicas,) array}, and the same per production half."""
    rep = model["replica"]
    P = np.array(rep["P"][cutoff])                                  # (half, replicas, bins)
    out, halves = {}, {}
    for k, (lo, hi) in enumerate(rep["bins_kb"]):
        if hi <= max_kb:
            name = f"P {lo}-{hi} kb" if hi > lo else f"P {lo} kb"
            out[name] = P[:, :, k].mean(0)
            halves[name] = P[:, :, k]
    r2 = np.array(rep["r2_nm2"])
    for k, s in enumerate(rep["r2_separations_kb"]):
        if s <= max_kb:
            out[f"R2 {s} kb"] = r2[:, k]
    return out, halves


def detectable(limit, degrees_of_freedom=None, power=0.8):
    """The true difference, in standard errors, that a comparison with this limit finds with probability ``power``.

    With few replicas the statistic follows a noncentral t: 6 standard errors for 4 against 4
    replicas (6 degrees of freedom) and 15 observables, 3.8 for many replicas."""
    if degrees_of_freedom is None:
        return float(limit + stats.norm.isf(1 - power))
    def miss(delta):                                                            # the far tail is negligible and can come back as nan
        return float(stats.nct.sf(limit, degrees_of_freedom, delta)
                     + np.nan_to_num(stats.nct.cdf(-limit, degrees_of_freedom, delta))) - power
    low, high, step = 0.0, float(limit), 0.25 * float(limit) + 0.25
    while miss(high) < 0:                                                       # walk up: far out the noncentral t is not finite
        low, high = high, high + step
    return float(optimize.brentq(miss, low, high))


def drift_records(halves):
    """Second half against first half per observable: z over replicas and its degrees of freedom (replicas - 1)."""
    records = []
    for name, h in halves.items():
        diff = np.asarray(h[1]) - np.asarray(h[0])
        se = diff.std(ddof=1) / np.sqrt(len(diff)) if len(diff) > 2 else 0.0
        records.append({"observable": name, "z": float(diff.mean() / se) if se > 0 else None,
                        "degrees_of_freedom": len(diff) - 1 if se > 0 else None})
    return records


def worst_against_limit(records, tests):
    """The record with the largest |z| / own limit (standard 1.2: each record is held to its own limit)."""
    best = None
    for r in records:
        if r.get("z") is None:
            continue
        limit = sampling.z_limit(tests, r.get("degrees_of_freedom"))
        if best is None or abs(r["z"]) / limit > best[2]:
            best = (abs(float(r["z"])), limit, abs(r["z"]) / limit)
    return best


def start_ensemble_for(model, mM, walks=64):
    """The 64-walk starting difference of a companion run, from the generator and settings it used (start_power)."""
    import start_power                                                          # needs numba: it grows the walks
    fractions = sorted(set(float(f) for f in model["replica"]["start_fraction"]))
    return start_power.start_ensemble(model["params"], beads=model["beads"], mM=mM, fractions=fractions, walks=walks)


def companion_checks(model, max_kb, cutoff, ensemble=None, relevant=RELEVANT_CHANGE):
    """Is a companion case (half step, doubled chain) equilibrated in itself?

    Returns None when the run holds no two kinds of start. Otherwise, per compared observable:
    the difference between the two families at the start and in the production means (``end``, with
    the standard error over replicas); ``power`` = standard error of the final difference /
    difference at the start (criterion 7: at most 0.5 for the test to count; an observable whose
    families begin together cannot be tested this way and is listed as such); second half against
    first half; split R-hat over the stretches of the production.

    Whether the families begin apart is a property of the two kinds of start, and the run's own
    4 + 4 starting walks are single configurations, too noisy to show it. With ``ensemble``
    (``start_ensemble_for``: 64 walks per family from the generator and settings of the run) the
    starting difference is taken from there (``start_*``) and the run's own first sample is reported
    beside it (``first_*``). Without it the first sample is used. Where the families do not begin
    apart, the start test adds nothing and equilibration rests on the halves, the split R-hat and
    the measured relaxation time.

    The start test of an observable counts only if it could have failed: the standard error of the
    final difference at most half of ``relevant`` (and at most half of the starting difference).
    An observable that begins apart but is less precise is ``imprecise``: it is preliminary on the
    start criterion, is printed with the difference the test could detect, and the companion does
    not count at a ``max_kb`` that includes it (ruling of 2026-12-30)."""
    rep = model["replica"]
    fractions = np.array(rep.get("start_fraction", []), dtype=float)
    if len(set(fractions.tolist())) != 2 or "first_sample" not in rep:
        return None
    fam = fractions == fractions.min()
    obs, halves = observables(model, max_kb, cutoff)
    names = list(rep["headline"])
    first = np.array(rep["first_sample"])                                       # (B, K)
    blocks = np.array(rep["block_means"])                                       # (B, blocks, K)
    rows = {}
    for name, values in obs.items():
        k = names.index(name)
        stat = lambda v: (sampling.replica_stats(v[fam]), sampling.replica_stats(v[~fam]))
        (fa, fb), (ea, eb) = stat(first[:, k]), stat(values)
        begin = sampling.compare(fa["mean"], fa["sem"], fb["mean"], fb["sem"], fa["n"], fb["n"])
        end = sampling.compare(ea["mean"], ea["sem"], eb["mean"], eb["sem"], ea["n"], eb["n"])
        start = dict(ensemble["observables"][name]) if ensemble else begin
        scale = 0.5 * (abs(ea["mean"]) + abs(eb["mean"]))                       # relative to the equilibrium value
        apart = abs(start["difference"]) > 0 and start["z"] is not None and abs(start["z"]) >= sampling.MAX_Z
        row = dict(first_difference=begin["difference"], first_z=begin["z"], first_relative=begin["relative_difference"],
                   start_difference=start["difference"], start_z=start["z"], start_sem=start["combined_sem"],
                   start_over_value=start["difference"] / scale if scale > 0 else None,
                   start_sem_over_value=start["combined_sem"] / scale if scale > 0 else None,
                   end_difference=end["difference"], end_z=end["z"], end_relative_sem=end["relative_combined_sem"],
                   end_degrees_of_freedom=end["degrees_of_freedom"],
                   begins_apart=bool(apart), power=(end["combined_sem"] / abs(start["difference"])) if apart else None,
                   rhat=sampling.split_rhat(blocks[:, :, k]))
        if name in halves:
            diff = halves[name][1] - halves[name][0]
            se = diff.std(ddof=1) / np.sqrt(len(diff))
            row["drift_z"] = float(diff.mean() / se) if se > 0 else None
            row["drift_degrees_of_freedom"] = len(diff) - 1
        rows[name] = row
    worst = lambda key: max((abs(r[key]) for r in rows.values() if r.get(key) is not None), default=None)
    tests = len(rows)
    for r in rows.values():                                                     # standard 1.2: each comparison has its own limit
        r["end_limit"] = sampling.z_limit(tests, r["end_degrees_of_freedom"])
        if r.get("drift_z") is not None:
            r["drift_limit"] = sampling.z_limit(tests, r["drift_degrees_of_freedom"])
        r["detectable_relative"] = detectable(r["end_limit"], r["end_degrees_of_freedom"]) * r["end_relative_sem"]
        r["precise"] = bool(r["end_relative_sem"] <= sampling.MAX_PRECISION_RATIO * relevant)
    ends_apart = [n for n, r in rows.items() if r["end_z"] is None or abs(r["end_z"]) > r["end_limit"]]
    drifting = [n for n, r in rows.items() if r.get("drift_z") is not None and abs(r["drift_z"]) > r["drift_limit"]]
    limits = lambda key: [r[key] for r in rows.values() if r.get(key) is not None]
    tested = [n for n, r in rows.items() if r["begins_apart"] and r["power"] <= sampling.MAX_PRECISION_RATIO and r["precise"]]
    imprecise = [n for n, r in rows.items() if r["begins_apart"] and n not in tested]
    out = dict(start_fractions=sorted(set(fractions.tolist())), replicas_per_start=[int(fam.sum()), int((~fam).sum())],
               observables=rows, start_z=worst("end_z"), drift_z=worst("drift_z"), rhat=worst("rhat"),
               start_limit=[min(limits("end_limit")), max(limits("end_limit"))],
               drift_limit=[min(limits("drift_limit")), max(limits("drift_limit"))] if limits("drift_limit") else None,
               ends_apart=ends_apart, drifting=drifting,
               begin_apart=[n for n, r in rows.items() if r["begins_apart"]], tested=tested,
               begin_together=[n for n, r in rows.items() if not r["begins_apart"]],
               imprecise=imprecise, relevant_change=relevant,
               start_source="64-walk ensemble" if ensemble else "the run's own first sample",
               start_ensemble=ensemble["settings"] if ensemble else None)
    out["failed"] = [text for text, bad in (
        ("the two kinds of start end apart in " + ", ".join(
            f"{n} ({rows[n]['end_z']:+.2f}, allowed {rows[n]['end_limit']:.2f})" for n in ends_apart), bool(ends_apart)),
        ("second half against first half differs in " + ", ".join(
            f"{n} ({rows[n]['drift_z']:+.2f}, allowed {rows[n]['drift_limit']:.2f})" for n in drifting), bool(drifting)),
        (f"split R-hat {out['rhat']:.3f} above {sampling.MAX_RHAT:g}", out["rhat"] is not None and out["rhat"] > sampling.MAX_RHAT),
        ("no compared observable begins apart with enough precision for the start test to count", not tested),
        (f"the start test could not have failed (standard error of the families' difference above "
         f"{100 * sampling.MAX_PRECISION_RATIO * relevant:g}% of the value, half of the change that matters) for "
         f"{', '.join(imprecise)}: preliminary on the start criterion there", bool(imprecise))) if bad]
    out["equilibrated"] = not out["failed"]
    return out


def worst_z(main, other):
    """Other run minus main run, per observable both have; and the largest |difference| / combined standard error."""
    rows = {}
    for name in main:
        if name in other:
            sm, so = sampling.replica_stats(main[name]), sampling.replica_stats(other[name])
            rows[name] = sampling.compare(so["mean"], so["sem"], sm["mean"], sm["sem"], so["n"], sm["n"])
    zs = [abs(r["z"]) for r in rows.values() if r["z"] is not None]
    return (max(zs) if zs else None), rows


def difference_records(rows):
    """One record per observable for ``sampling.grade(timestep_checks=..., size_checks=...)`` (standard 1.1)."""
    return [{"observable": name, **row} for name, row in rows.items()]


def ratio_records(main, double, max_kb, cutoff, numerator="coarse_walled", denominator="fine"):
    """Size check of the calibration's result, the contact ratio of the two chains (ruling of 2026-12-30).

    One ``sampling.compare`` record per separation bin up to ``max_kb``: the ratio in the doubled
    system against the ratio in the main system, both chains in the same sphere each time, with the
    replica errors of all four runs carried through (relative errors added in quadrature). Returns
    None unless both chains have per-replica values in both runs."""
    for D in (main, double):
        for name in (numerator, denominator):
            if name not in D["models"] or "replica" not in D["models"][name]:
                return None
    def ratio(D):
        out = {}
        num, den = (observables(D["models"][name], max_kb, cutoff)[0] for name in (numerator, denominator))
        for name in num:
            if name.startswith("P ") and name in den:
                a, b = sampling.replica_stats(num[name]), sampling.replica_stats(den[name])
                value = a["mean"] / b["mean"]
                parts = [((a["sem"] / a["mean"]) ** 2, a["n"]), ((b["sem"] / b["mean"]) ** 2, b["n"])]   # relative variances
                out[name] = (value, value * float(np.sqrt(sum(v for v, n in parts))), parts)
        return out
    small, large = ratio(main), ratio(double)
    records = []
    for name in small:
        if name in large:
            record = {"observable": f"ratio {name[2:]}", "ratio_main": small[name][0], "ratio_double": large[name][0],
                      **sampling.compare(large[name][0], large[name][1], small[name][0], small[name][1])}
            parts = small[name][2] + large[name][2]                            # four runs: Welch-Satterthwaite over all of them
            spread = sum(v * v / (n - 1) for v, n in parts if n > 1)
            record["degrees_of_freedom"] = float(sum(v for v, n in parts) ** 2 / spread) if spread > 0 else None
            records.append(record)
    return records


def small_difference_text(entry):
    what = {"time_step": "at half the time step", "system_size": "in the doubled chain"}.get(entry.get("criterion"), "")
    return (f"{entry['observable']} changes by {100 * entry['relative_difference']:+.2g}% "
            f"+/- {100 * entry['relative_combined_sem']:.1g}% {what}").rstrip()


def grade_ratio(D, double, graded, cutoff, numerator="coarse_walled", denominator="fine"):
    """The label of the contact ratio, the calibration's result: both chains' criteria, and system size on the ratio.

    Each chain's own curve is an intermediate quantity that depends on the size of the system; the
    size criterion of the result is graded on the ratio in the doubled system against the ratio in
    the main system (``ratio_records``). It is assessed only when both chains have a doubled run
    that is shown to be equilibrated in itself. Every other criterion is unmet for the ratio if it
    is unmet for either chain."""
    if numerator not in graded or denominator not in graded:
        return None
    blocks = {name: graded[name]["block"] for name in (numerator, denominator)}
    max_kb = min(graded[name]["max_kb"] for name in (numerator, denominator))
    unmet = sorted({c for b in blocks.values() for c in b["unmet"] if c != "system_size"})
    lines, records = [], None
    ready = double is not None and all((graded[name]["companions"].get("system_size") or {}).get("equilibrated")
                                       for name in (numerator, denominator))
    if double is None:
        lines.append("system size: no doubled run, so the ratio's size check is not assessed")
    else:
        records = ratio_records(D, double, max_kb, cutoff, numerator, denominator)
        if records is None:
            lines.append("system size: the doubled run does not hold both chains, so the ratio's size check is not assessed")
        elif not ready:
            lines.append("system size: a doubled run is not shown to be equilibrated in itself, so the ratio's size check is "
                         "reported and not assessed")
    met = False
    if records:
        criterion = next(c for c in sampling.grade(size_checks=records, tests=len(records))["criteria"] if c["id"] == "system_size")
        accepted = {e["observable"] for e in criterion.get("small_differences", ())}
        passing, met = True, criterion["status"] == "met"
        for r in records:
            limit = sampling.z_limit(len(records), r.get("degrees_of_freedom"))
            ok = (r["z"] is not None and abs(r["z"]) <= limit) or r["observable"] in accepted
            r["limit"] = limit
            passing = passing and ok
            r["met"], r["met_up_to_here"] = bool(ok), bool(passing)
            lines.append(f"{r['observable']:16s} {r['ratio_main']:.3f} -> {r['ratio_double']:.3f} in the doubled system "
                         f"({100 * r['relative_difference']:+.2f}% +/- {100 * r['relative_combined_sem']:.2f}%, z {r['z']:+.2f}, "
                         f"allowed {limit:.2f})"
                         f"{'' if ok else '   differs'}")
    if not (ready and records and met):
        unmet.append("system_size")
    unmet = sorted(set(unmet))
    label = "research_grade" if not unmet else "preliminary"
    if any(b["label"] == "pipeline_test" for b in blocks.values()):
        label = "pipeline_test"
    return dict(numerator=numerator, denominator=denominator, label=label, unmet=unmet, largest_separation_kb=max_kb,
                summary=label.replace("_", " ") + (": " + ", ".join(u.replace("_", " ") for u in unmet) + " not met or not assessed" if unmet else ""),
                size_checks=records, lines=lines, standard_version=sampling.STANDARD_VERSION,
                note="each chain's own curve is specific to this system size; the ratio is the graded result")


def wall_comparison(models, max_kb=50, numerator="coarse_walled", denominator="fine"):
    """Is the all-pairs curve the value far from the wall? Not a criterion of the standard and not graded:
    a table for the reader, carrying the label of the run it comes from. Per model with a ``wall`` record
    (polymer_match.wall_sums, wall_table): contacts of all pairs, of the innermost shell and of the next shell per
    separation bin. Where both chains have one, also the ratio of the two chains among all pairs and in the
    innermost shell, with errors over replicas. An inner value is a wall-free one only at separations where
    the innermost shell and the next one agree."""
    out = {name: [r for r in m["wall"]["table"] if r["bin_kb"][1] <= max_kb] for name, m in models.items() if "wall" in m}
    inner_shells = 1                                                       # the table polymer_match.py wrote with the run
    lines = []
    for name, rows in out.items():
        lines.append(f"{name}: contacts by position in the sphere (innermost shell: inside "
                     f"{models[name]['wall']['shell_outer_edge_over_radius'][inner_shells - 1]:.2f} of the radius of "
                     f"{models[name]['radius_nm']:.0f} nm)")
        for r in rows:
            lo, hi = r["bin_kb"]
            lines.append(f"   {f'{lo} kb' if lo == hi else f'{lo}-{hi} kb':9s} all pairs {r['P_all'][0]:.4g}, innermost shell "
                         f"{r['P_inner'][0]:.4g} ± {r['P_inner'][1]:.2g}, next shell {r['P_next'][0]:.4g} ± {r['P_next'][1]:.2g}, "
                         f"all over inner {r['P_all_over_inner'][0]:.3f} ± {r['P_all_over_inner'][1]:.3f}")
    both = None
    if numerator in out and denominator in out:
        both = []
        lines.append(f"{numerator} / {denominator}, contacts: all pairs against the innermost shell")
        below = {tuple(r["bin_kb"]): r for r in out[denominator]}
        for r in out[numerator]:
            d = below.get(tuple(r["bin_kb"]))
            if d is None:
                continue
            ratio = lambda key: (r[key][0] / d[key][0], abs(r[key][0] / d[key][0]) * math.hypot(r[key][1] / r[key][0], d[key][1] / d[key][0]))
            row = dict(bin_kb=r["bin_kb"], all=ratio("P_all"), inner=ratio("P_inner"))
            both.append(row)
            lo, hi = r["bin_kb"]
            lines.append(f"   {f'{lo} kb' if lo == hi else f'{lo}-{hi} kb':9s} all pairs {row['all'][0]:.3f} ± {row['all'][1]:.3f}, "
                         f"innermost shell {row['inner'][0]:.3f} ± {row['inner'][1]:.3f}")
    return dict(models=out, ratio=both, lines=lines, inner_shells=inner_shells,
                note="not graded; inner values are wall-free only where the innermost and the next shell agree")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("main")
    ap.add_argument("--relaxation", default=None)
    ap.add_argument("--other-start", default=None)
    ap.add_argument("--half-dt", default=None)
    ap.add_argument("--double", default=None)
    ap.add_argument("--max-kb", type=float, default=None)
    ap.add_argument("--models", nargs="+", default=None)
    ap.add_argument("--scale", default=None, help="'smoke' marks a pipeline test")
    ap.add_argument("--no-ensemble", action="store_true",
                    help="judge 'begins apart' from each companion run's own first sample instead of 64 freshly grown walks")
    a = ap.parse_args()
    D = load(a.main)
    cutoff = str(D["cutoffs_nm"][0])
    others = {key: load(folder) for key, folder in (("starts", a.other_start), ("time_step", a.half_dt), ("system_size", a.double)) if folder}
    graded = {}
    for name in a.models or list(D["models"]):
        model = D["models"][name]
        if "replica" not in model:
            print(f"{name}: no per-replica values (run polymer_match.py again); not graded")
            continue
        rel = relaxation_times(a.relaxation, name)
        burn, prod = model["warmup_steps"], model["production_steps"]
        max_kb, tau, resolved, eq_to = a.max_kb, None, None, None
        if rel:
            ok = [s for s in sorted({hi for lo, hi in model["replica"]["bins_kb"]} | set(model["replica"]["r2_separations_kb"]))
                  if burn >= sampling.BURN_IN_TAU * tau_at(rel, s)[0] and prod >= sampling.PRODUCTION_TAU * tau_at(rel, s)[0]
                  and tau_at(rel, s)[1]]
            eq_to = float(max(ok)) if ok else 0.0
            if max_kb is None:
                max_kb = eq_to or float(min(hi for lo, hi in model["replica"]["bins_kb"]))
            tau, resolved = tau_at(rel, max_kb)
        elif max_kb is None:
            max_kb = float(model["replica"]["bins_kb"][-1][1])
        obs, halves = observables(model, max_kb, cutoff)
        drifts = drift_records(halves)
        drift = {r["observable"]: r["z"] for r in drifts}
        series = np.array(model["replica"]["contacts_per_bead"])
        diag = sampling.series_diagnostics(series, sample_interval=model.get("sample_every", 1))
        checks, detail, companions, notes, records = {}, {}, {}, [], {}
        for key, other in others.items():
            if name in other["models"] and "replica" in other["models"][name]:
                z, rows = worst_z(obs, observables(other["models"][name], max_kb, cutoff)[0])
                checks[key], detail[key] = z, rows
                records[key] = difference_records(rows)
                if key in COMPANIONS:
                    companion = other["models"][name]
                    ensemble = None
                    if len(set(companion["replica"].get("start_fraction", []))) == 2 and not a.no_ensemble:
                        try:
                            ensemble = start_ensemble_for(companion, other["settings"]["mM"])
                        except ImportError as error:                            # no numba here: say so, use the first sample
                            notes.append(f"{key}: the 64-walk starting ensemble could not be grown ({error}); "
                                         "the run's own first sample is used for the starting difference")
                    companions[key] = companion_checks(companion, max_kb, cutoff, ensemble)
                    if companions[key] is None:
                        notes.append(f"{key}: the companion run has one kind of start, so it does not show that it is "
                                     f"equilibrated in itself; its difference ({z:.2f}) is reported and the criterion is not assessed")
                        records[key] = None
                    elif not companions[key]["equilibrated"]:
                        notes.append(f"{key}: the companion run is not shown to be equilibrated ({'; '.join(companions[key]['failed'])}); "
                                     f"its difference ({z:.2f}) is reported and the criterion is not assessed")
                        records[key] = None
        src = D.get("source") or {}
        block = sampling.grade(kind="steady_state", scale=a.scale, tau=tau, tau_source="measured" if rel else None,
                               tau_resolved=resolved, burn_in=burn, production=prod, replicas=model["replicas"],
                               independent_starts=True, reference=name in REFERENCES,
                               drift_checks=drifts if any(r["z"] is not None for r in drifts) else None, rhat=diag["rhat"],
                               start_checks=records.get("starts"),
                               timestep_checks=records.get("time_step"), size_checks=records.get("system_size"),
                               tests=max(1, len(obs)),
                               largest_separation_kb=max_kb, equilibrated_to_kb=eq_to,
                               provenance_clean=None if src.get("dirty") is None else not src["dirty"],
                               not_applicable={"precision": "a measured curve with its standard error, not a pass or fail check"})
        block["observables"] = {k: sampling.replica_stats(v) for k, v in obs.items()}
        block["drift_z"] = drift
        block["contacts_per_bead"] = diag
        block["comparisons"] = detail
        block["companions"] = companions
        block["companion_notes"] = notes
        block["tau_unit"] = "steps"
        model["sampling"] = block
        graded[name] = dict(block=block, companions=companions, records=records, max_kb=max_kb)
        print(f"{name}: {block['summary']}")
        tau_text = "not measured" if tau is None else f"{tau:,.0f} steps{'' if resolved else ' (not resolved)'}"
        print(f"   largest separation {max_kb:g} kb, tau {tau_text}, "
              f"burn-in {burn:,} and production {prod:,} steps, {model['replicas']} replicas, equilibrated to {eq_to} kb")
        for key in detail:
            top = worst_against_limit(detail[key].values(), max(1, len(obs)))
            print(f"   {key}: worst |z| against its own limit {top[0]:.2f} (allowed {top[1]:.2f}) over {len(detail[key])} observables"
                  if top else f"   {key}: no error estimate")
            c = companions.get(key)
            if c:
                print(f"      its own two kinds of start ({c['replicas_per_start'][0]} + {c['replicas_per_start'][1]} replicas): end "
                      f"{c['start_z']:.2f} apart (allowed {c['start_limit'][0]:.2f} to {c['start_limit'][1]:.2f}), halves {c['drift_z']:.2f} "
                      f"(allowed {(c['drift_limit'] or [0, float('nan')])[1]:.2f}), split R-hat {c['rhat']:.3f}; "
                      f"{len(c['begin_apart'])} of {len(c['observables'])} observables begin apart, {len(c['tested'])} with enough precision")
                e = c.get("start_ensemble")
                print("      starting difference from " + (f"{e['walks_per_start']} walks per family ({e['generator']}, seed {e['seed']}, start fractions "
                      f"{e['start_fractions']}, {e['beads']} kb, {e['mM']} mM); the run's own first sample beside it" if e else c["start_source"]))
                for obs_name, r in c["observables"].items():
                    power = "-" if r["power"] is None else f"{r['power']:.2f}"
                    first_z = "   n/a" if r["first_z"] is None else f"{r['first_z']:+6.1f}"
                    begin = "" if not e else (f"start {100 * (r['start_over_value'] or 0.0):+8.2f}% +/- {100 * (r['start_sem_over_value'] or 0.0):.2f}% "
                                              f"{'apart   ' if r['begins_apart'] else 'together'}   ")
                    print(f"         {obs_name:13s} {begin}first sample {100 * (r['first_relative'] or 0.0):+8.2f}% (z {first_z})   "
                          f"end z {r['end_z']:+5.2f} of {r['end_limit']:.2f} (s.e. {100 * r['end_relative_sem']:.2f}%, detectable {100 * r['detectable_relative']:.1f}%"
                          f"{'' if r['precise'] else ', too imprecise'})   power {power}   R-hat {r['rhat']:.3f}")
                if c["begin_together"]:
                    print(f"      begin together, so the start test adds nothing there (halves, split R-hat and the measured relaxation "
                          f"time carry it): {', '.join(c['begin_together'])}")
        for note in notes:
            print("   " + note)
        for entry in block.get("small_differences", ()):
            print("   clear but under 1%, accepted and reported with the number: " + small_difference_text(entry))
    ratio = grade_ratio(D, others.get("system_size"), graded, cutoff)
    if ratio:
        D["ratio_sampling"] = ratio
        print(f"contact ratio {ratio['numerator']} / {ratio['denominator']}: {ratio['summary']}")
        for line in ratio["lines"]:
            print("   " + line)
    for label, run in [("main", D)] + [(key, other) for key, other in others.items() if other]:
        walls = wall_comparison(run["models"], max_kb=a.max_kb or 50)
        if walls["models"]:
            D.setdefault("wall_comparison", {})[label] = walls
            print(f"contacts by position in the sphere, {label} run (not graded; an inner value is wall-free only where the "
                  "innermost and the next shell agree)")
            for line in walls["lines"]:
                print("   " + line)
    with open(os.path.join(a.main, "polymer-match.json"), "w") as fh:
        json.dump(D, fh, default=float)


if __name__ == "__main__":
    main()
