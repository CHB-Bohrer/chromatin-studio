"""Is a marked reference equilibrated? Halves of one run, and two runs from different starts.

For every mark depth of a reference (run_reference.py) this prints, and writes to
REF_A/reference-grade.json:

* the contact free energies dF(a, b) of the first and of the second half of the production,
  and their largest difference in combined standard errors (drift);
* with a second reference REF_B (the same command with another ``--start-fraction``), the
  largest difference between the two starts;
* for the number of contacts per bead: standard error over replicas, integrated
  autocorrelation time, split R-hat (chromatin_studio.sampling.series_diagnostics);
* the grade of docs/RESEARCH_GRADE.md, given the reference chain's relaxation time
  (``--relaxation DIR`` with relaxation-fine.json from relaxation.py).

Free energies and their jackknife errors over replicas are those of the calibration itself
(fit_contacts.free_energies), so the test is on the numbers the 1 kb rule is fitted to.

    python reference_compare.py REF_A [REF_B] [--relaxation DIR] [--half-dt REF_C]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
os.environ.setdefault("CHAIN_BACKEND", "cpu")                  # only the analysis helpers are used
from chromatin_studio import sampling  # noqa: E402
from fit_contacts import free_energies, pair_index  # noqa: E402


def load(folder):
    ref = np.load(os.path.join(folder, "reference.npz"))
    meta = json.load(open(os.path.join(folder, "reference.json")))
    counts, samples = ref["counts"], ref["samples"]
    halves = [counts[h][0] / max(1, samples[h]) for h in (0, 1)]          # (B, M, M) per half, first cutoff
    return dict(ref=ref, meta=meta, halves=halves, P=counts.sum(0)[0] / samples.sum(),
                kinds=np.array([k.replace("-continued", "") for k in ref["kinds"]]))


def worst(da, sa, db, sb):
    z = (da - db) / np.sqrt(sa ** 2 + sb ** 2)
    z = z[np.triu_indices_from(z)]
    z = z[np.isfinite(z)]
    return (float(np.abs(z).max()), int(len(z))) if len(z) else (None, 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b", nargs="?")
    ap.add_argument("--relaxation", default=None)
    ap.add_argument("--half-dt", default=None)
    a = ap.parse_args()
    A = load(a.a)
    others = {k: load(f) for k, f in (("starts", a.b), ("time_step", a.half_dt)) if f}
    ref = A["ref"]
    counts, eps_of = ref["bead_counts"], ref["eps"]
    i, j = pair_index(counts.shape[1])
    tau = resolved = None
    src = A["meta"].get("source") or {}
    path = os.path.join(a.relaxation or "", "relaxation-fine.json")
    if a.relaxation and os.path.exists(path):
        rel = json.load(open(path))["vector"]
        rows = [(v["tau_steps"], v["resolved"]) for v in rel.values() if v["tau_steps"]]
        tau, resolved = max(r[0] for r in rows), all(r[1] for r in rows)
    out = {}
    for e in sorted(set(eps_of.tolist())):
        sel = np.flatnonzero(eps_of == e)
        d0, s0, _ = free_energies(A["halves"][0], counts, i, j, sel)
        d1, s1, _ = free_energies(A["halves"][1], counts, i, j, sel)
        drift, n = worst(d1, s1, d0, s0)
        dA, sA, _ = free_energies(A["P"], counts, i, j, sel)
        checks = {}
        for key, B in others.items():
            selB = np.flatnonzero(B["ref"]["eps"] == e)
            if len(selB):
                bi, bj = pair_index(B["ref"]["bead_counts"].shape[1])
                dB, sB, _ = free_energies(B["P"], B["ref"]["bead_counts"], bi, bj, selB)
                checks[key] = worst(dA, sA, dB, sB)[0]
        diag = None
        if "contact_series" in ref.files:
            diag = sampling.series_diagnostics(ref["contact_series"][:, sel].T, sample_interval=A["meta"]["sample_every"])
        block = sampling.grade(kind="steady_state", tau=tau, tau_source="measured" if tau else None, tau_resolved=resolved,
                               burn_in=A["meta"]["warmup"], production=A["meta"]["production"], replicas=len(sel),
                               independent_starts=True, reference=True, drift_z=drift, rhat=diag and diag["rhat"],
                               start_z=checks.get("starts"), timestep_z=checks.get("time_step"), tests=max(1, n),
                               provenance_clean=None if src.get("dirty") is None else not src["dirty"],
                               not_applicable={"precision": "free energies with their standard errors, not a pass or fail check"})
        block.update(drift_z=drift, pairs=n, comparisons=checks, contacts_per_bead=diag, tau_unit="steps",
                     largest_error_kT=float(np.nanmax(sA)))
        out[str(e)] = block
        text = ", ".join(f"{k} |z| {v:.2f}" for k, v in checks.items() if v is not None)
        print(f"mark depth {e:g} kT, {len(sel)} replicas: {block['summary']}")
        print(f"   halves: worst |z| {drift if drift is None else round(drift, 2)} over {n} count pairs; largest error {block['largest_error_kT']:.3f} kT"
              + (f"; {text}" if text else ""))
        if diag:
            print(f"   contacts per bead {diag['mean']:.3f} +- {diag['sem']:.3f}, tau_int {diag['tau_int']:,.0f} steps, R-hat {diag['rhat']:.3f}")
    with open(os.path.join(a.a, "reference-grade.json"), "w") as fh:
        json.dump(out, fh, default=float)


if __name__ == "__main__":
    main()
