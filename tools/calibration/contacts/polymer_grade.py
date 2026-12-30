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

The half-step and the doubled case are companion cases (docs/RESEARCH_GRADE.md, "Companion cases").
Each must show that it is equilibrated in itself: replicas from two kinds of start
(``polymer_match.py --start-fraction 0.85 1.3``) that begin apart and end together, second half
against first half, and the split R-hat of every compared observable. ``companion_checks`` computes
and prints these; a companion that does not pass them does not count, and its criterion is then
not assessed. ``start_power.py`` says beforehand whether the comparison of the two kinds of start
could fail with the planned number of replicas.

Headline observables: the contact probability at the first cutoff in the separation bins up to
``--max-kb``, and <R^2(s)> at the separations up to it. Errors are over replicas. Without
``--max-kb`` the largest separation is the one the run is equilibrated to (5 relaxation times of
burn-in, 10 of production). The grade is written into MAIN_DIR/polymer-match.json as
models[name]["sampling"] and printed.

    python polymer_grade.py MAIN_DIR --relaxation DIR [--other-start DIR] [--half-dt DIR] [--double DIR] [--max-kb 20]
"""
import argparse
import json
import os
import sys

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, REPO)
from chromatin_studio import sampling  # noqa: E402

REFERENCES = ("fine", "fine_legacy")          # models that something else is fitted to: 16 replicas
COMPANIONS = ("time_step", "system_size")     # checks that must be equilibrated in themselves (the standard, "Companion cases")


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


def z_limit(tests):
    """The standard's limit for the worst of ``tests`` observables (sampling._z_criterion)."""
    block = sampling.grade(drift_z=0.0, tests=tests)
    return float(next(c for c in block["criteria"] if c["id"] == "stationarity")["required"].split("<=")[1])


def companion_checks(model, max_kb, cutoff):
    """Is a companion case (half step, doubled chain) equilibrated in itself?

    Returns None when the run holds no two kinds of start. Otherwise, per compared observable:
    the difference between the two families in the starting walks (``first``) and in the production
    means (``end``), both with the standard error over replicas; ``power`` = standard error of the
    final difference / difference at the start (criterion 7: at most 0.5 for the test to count; an
    observable whose families begin together cannot be tested this way and is listed as such);
    second half against first half; split R-hat over the stretches of the production."""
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
        begin = sampling.compare(fa["mean"], fa["sem"], fb["mean"], fb["sem"])
        end = sampling.compare(ea["mean"], ea["sem"], eb["mean"], eb["sem"])
        apart = abs(begin["difference"]) > 0 and begin["z"] is not None and abs(begin["z"]) >= sampling.MAX_Z
        row = dict(first_difference=begin["difference"], first_z=begin["z"], first_relative=begin["relative_difference"],
                   end_difference=end["difference"], end_z=end["z"], end_relative_sem=end["relative_combined_sem"],
                   begins_apart=bool(apart), power=(end["combined_sem"] / abs(begin["difference"])) if apart else None,
                   rhat=sampling.split_rhat(blocks[:, :, k]))
        if name in halves:
            diff = halves[name][1] - halves[name][0]
            se = diff.std(ddof=1) / np.sqrt(len(diff))
            row["drift_z"] = float(diff.mean() / se) if se > 0 else None
        rows[name] = row
    worst = lambda key: max((abs(r[key]) for r in rows.values() if r.get(key) is not None), default=None)
    limit = z_limit(len(rows))
    tested = [n for n, r in rows.items() if r["begins_apart"] and r["power"] <= sampling.MAX_PRECISION_RATIO]
    out = dict(start_fractions=sorted(set(fractions.tolist())), replicas_per_start=[int(fam.sum()), int((~fam).sum())],
               observables=rows, start_z=worst("end_z"), drift_z=worst("drift_z"), rhat=worst("rhat"), z_limit=limit,
               begin_apart=[n for n, r in rows.items() if r["begins_apart"]], tested=tested)
    out["failed"] = [text for text, bad in (
        (f"the two kinds of start end {out['start_z']:.2f} standard errors apart (limit {limit:.2f})", out["start_z"] is None or out["start_z"] > limit),
        (f"second half against first half {out['drift_z']:.2f} (limit {limit:.2f})", out["drift_z"] is not None and out["drift_z"] > limit),
        (f"split R-hat {out['rhat']:.3f} above {sampling.MAX_RHAT:g}", out["rhat"] is not None and out["rhat"] > sampling.MAX_RHAT),
        ("no compared observable begins apart with enough precision for the start test to count", not tested)) if bad]
    out["equilibrated"] = not out["failed"]
    return out


def worst_z(main, other):
    """Other run minus main run, per observable both have; and the largest |difference| / combined standard error."""
    rows = {}
    for name in main:
        if name in other:
            sm, so = sampling.replica_stats(main[name]), sampling.replica_stats(other[name])
            rows[name] = sampling.compare(so["mean"], so["sem"], sm["mean"], sm["sem"])
    zs = [abs(r["z"]) for r in rows.values() if r["z"] is not None]
    return (max(zs) if zs else None), rows


def difference_records(rows):
    """One record per observable for ``sampling.grade(timestep_checks=..., size_checks=...)`` (standard 1.1)."""
    return [{"observable": name, **row} for name, row in rows.items()]


def small_difference_text(entry):
    what = {"time_step": "at half the time step", "system_size": "in the doubled chain"}.get(entry.get("criterion"), "")
    return (f"{entry['observable']} changes by {100 * entry['relative_difference']:+.2g}% "
            f"+/- {100 * entry['relative_combined_sem']:.1g}% {what}").rstrip()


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
    a = ap.parse_args()
    D = load(a.main)
    cutoff = str(D["cutoffs_nm"][0])
    others = {key: load(folder) for key, folder in (("starts", a.other_start), ("time_step", a.half_dt), ("system_size", a.double)) if folder}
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
        drift = {}
        for key, h in halves.items():
            diff = h[1] - h[0]
            se = diff.std(ddof=1) / np.sqrt(len(diff)) if len(diff) > 2 else 0.0
            drift[key] = float(diff.mean() / se) if se > 0 else None
        zs = [abs(z) for z in drift.values() if z is not None]
        series = np.array(model["replica"]["contacts_per_bead"])
        diag = sampling.series_diagnostics(series, sample_interval=model.get("sample_every", 1))
        checks, detail, companions, notes, records = {}, {}, {}, [], {}
        for key, other in others.items():
            if name in other["models"] and "replica" in other["models"][name]:
                z, rows = worst_z(obs, observables(other["models"][name], max_kb, cutoff)[0])
                checks[key], detail[key] = z, rows
                if key in COMPANIONS:
                    records[key] = difference_records(rows)
                    companions[key] = companion_checks(other["models"][name], max_kb, cutoff)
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
                               drift_z=max(zs) if zs else None, rhat=diag["rhat"], start_z=checks.get("starts"),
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
        print(f"{name}: {block['summary']}")
        tau_text = "not measured" if tau is None else f"{tau:,.0f} steps{'' if resolved else ' (not resolved)'}"
        print(f"   largest separation {max_kb:g} kb, tau {tau_text}, "
              f"burn-in {burn:,} and production {prod:,} steps, {model['replicas']} replicas, equilibrated to {eq_to} kb")
        for key in detail:
            zs_key = [abs(r["z"]) for r in detail[key].values() if r["z"] is not None]
            print(f"   {key}: worst |z| {max(zs_key):.2f} over {len(detail[key])} observables" if zs_key else f"   {key}: no error estimate")
            c = companions.get(key)
            if c:
                print(f"      its own two kinds of start ({c['replicas_per_start'][0]} + {c['replicas_per_start'][1]} replicas): end "
                      f"{c['start_z']:.2f} apart (limit {c['z_limit']:.2f}), halves {c['drift_z']:.2f}, split R-hat {c['rhat']:.3f}; "
                      f"{len(c['begin_apart'])} of {len(c['observables'])} observables begin apart, {len(c['tested'])} with enough precision")
                for obs_name, r in c["observables"].items():
                    power = "-" if r["power"] is None else f"{r['power']:.2f}"
                    first_z = "   n/a" if r["first_z"] is None else f"{r['first_z']:+6.1f}"
                    print(f"         {obs_name:13s} start {100 * (r['first_relative'] or 0.0):+8.2f}% (z {first_z})   "
                          f"end z {r['end_z']:+5.2f} (s.e. {100 * r['end_relative_sem']:.2f}%)   power {power}   R-hat {r['rhat']:.3f}")
        for note in notes:
            print("   " + note)
        for entry in block.get("small_differences", ()):
            print("   clear but under 1%, accepted and reported with the number: " + small_difference_text(entry))
    with open(os.path.join(a.main, "polymer-match.json"), "w") as fh:
        json.dump(D, fh, default=float)


if __name__ == "__main__":
    main()
