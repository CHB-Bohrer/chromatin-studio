"""Grade a polymer comparison (polymer_match.py) against the research-grade standard.

The standard is docs/RESEARCH_GRADE.md; the checks themselves are chromatin_studio/sampling.py,
shared with every study. For each model of MAIN_DIR/polymer-match.json this script collects

* the relaxation time at the largest separation claimed, measured by relaxation.py
  (``--relaxation DIR`` with relaxation-<model>.json), and from it burn-in and production in
  relaxation times;
* the number of replicas (each has its own seed and its own starting walk);
* second half against first half, and the split R-hat of the contacts per bead;
* if given, the same model from a different starting state (``--other-start DIR``), at half the
  time step (``--half-dt DIR``) and as a doubled chain (``--double DIR``): the worst difference
  over the headline observables in combined standard errors.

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


def load(folder):
    return json.load(open(os.path.join(folder, "polymer-match.json")))


def relaxation_times(folder, name):
    """Measured tau(s) in steps: separations, times, resolved flags (relaxation.py)."""
    path = os.path.join(folder, f"relaxation-{name}.json")
    if not folder or not os.path.exists(path):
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


def worst_z(a, b):
    """Largest |difference| / combined standard error over the observables both runs have."""
    rows = {}
    for name in a:
        if name in b:
            sa, sb = sampling.replica_stats(a[name]), sampling.replica_stats(b[name])
            rows[name] = sampling.compare(sa["mean"], sa["sem"], sb["mean"], sb["sem"])
    zs = [abs(r["z"]) for r in rows.values() if r["z"] is not None]
    return (max(zs) if zs else None), rows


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
        checks, detail = {}, {}
        for key, other in others.items():
            if name in other["models"] and "replica" in other["models"][name]:
                z, rows = worst_z(obs, observables(other["models"][name], max_kb, cutoff)[0])
                checks[key], detail[key] = z, rows
        src = D.get("source") or {}
        block = sampling.grade(kind="steady_state", scale=a.scale, tau=tau, tau_source="measured" if rel else None,
                               tau_resolved=resolved, burn_in=burn, production=prod, replicas=model["replicas"],
                               independent_starts=True, reference=name in REFERENCES,
                               drift_z=max(zs) if zs else None, rhat=diag["rhat"], start_z=checks.get("starts"),
                               timestep_z=checks.get("time_step"), size_z=checks.get("system_size"), tests=max(1, len(obs)),
                               largest_separation_kb=max_kb, equilibrated_to_kb=eq_to,
                               provenance_clean=None if src.get("dirty") is None else not src["dirty"],
                               not_applicable={"precision": "a measured curve with its standard error, not a pass or fail check"})
        block["observables"] = {k: sampling.replica_stats(v) for k, v in obs.items()}
        block["drift_z"] = drift
        block["contacts_per_bead"] = diag
        block["comparisons"] = detail
        block["tau_unit"] = "steps"
        model["sampling"] = block
        print(f"{name}: {block['summary']}")
        tau_text = "not measured" if tau is None else f"{tau:,.0f} steps{'' if resolved else ' (not resolved)'}"
        print(f"   largest separation {max_kb:g} kb, tau {tau_text}, "
              f"burn-in {burn:,} and production {prod:,} steps, {model['replicas']} replicas, equilibrated to {eq_to} kb")
        for key, z in checks.items():
            print(f"   {key}: worst |z| {z:.2f} over {len(detail[key])} observables" if z is not None else f"   {key}: no error estimate")
    with open(os.path.join(a.main, "polymer-match.json"), "w") as fh:
        json.dump(D, fh, default=float)


if __name__ == "__main__":
    main()
