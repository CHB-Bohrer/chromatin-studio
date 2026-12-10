"""Do the contact calibrations hold for other combinations of factors?

Scores 1 kb contact rules against the combination reference (run_reference.py
with ``--layouts`` and ``--continue-from``; run 2026-12-09v): nucleosome
attraction depths not used in the fit (0.6 and 1.0 kT), the 1.2 kT replicas run
on to equilibrium, and new mark layouts (scatter, large domains, sparse marks).

Rules compared at every depth:

* ``engine``: the engine's current rule (eps1 0.5, no repulsion);
* ``predicted``: eps1 and the marked-unmarked repulsion interpolated linearly in
  the depth from the fits at 0.4, 0.8 and 1.2 kT (scan 2026-12-09b), i.e. a
  prediction made before this reference existed;
* ``refit``: the best grid rule fitted to this reference's "blocks" layouts.

Equilibration: for each depth the mean contact count of the two production
halves is compared; if they differ by more than ``--equil-tol`` only the second
half is used, and this is reported.

Every score is also computed at the two wider contact cutoffs (42.6 and 64 nm)
as a check that the rule does not depend on how a contact is defined; the
refit uses the first (32 nm). For a reference at another nucleosome
concentration the 1 kb confinement is scaled by the same factor
(``reference mM / 0.34``).

    python validate_combos.py --ref <reference dir> --out <dir>
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_contacts import COARSE_DENSITY, coarse_run, free_energies, pair_index  # noqa: E402
from scan_contacts import chi2, table  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gpu_guard import GpuGuard  # noqa: E402
from chain_gpu import Chain  # noqa: E402

CALIBRATED = {0.4: (0.25, 0.0), 0.8: (0.49, 0.5), 1.2: (1.06, 0.5)}   # eps_nuc: (eps1, cross), scan 2026-12-09b
ENGINE = (0.5, 0.0)


def predicted(e):
    xs = sorted(CALIBRATED)
    return tuple(float(np.interp(e, xs, [CALIBRATED[x][k] for x in xs])) for k in range(2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--steps", type=int, default=200_000)
    ap.add_argument("--warmup", type=int, default=100_000)
    ap.add_argument("--sample-every", type=int, default=500)
    ap.add_argument("--eps1", type=float, nargs="+", default=[0.25, 0.4, 0.55, 0.75, 1.0, 1.3])
    ap.add_argument("--cross", type=float, nargs="+", default=[0.0, 0.25, 0.5, 0.75, 1.0])
    ap.add_argument("--fit-layouts", type=int, default=16)
    ap.add_argument("--equil-tol", type=float, default=0.03)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ref = np.load(os.path.join(a.ref, "reference.npz"))
    counts, eps_of = ref["bead_counts"], ref["eps"]
    kinds = np.array([k.replace("-continued", "") for k in ref["kinds"]])
    meta = json.load(open(os.path.join(a.ref, "reference.json")))
    density = COARSE_DENSITY * float(meta.get("mM", 0.34)) / 0.34
    n_cut = ref["counts"].shape[1]
    C, S = ref["counts"][:, 0], ref["samples"]
    i, j = pair_index(counts.shape[1])
    levels = sorted(set(eps_of.tolist()))
    layouts = sorted(set(kinds.tolist()))
    equil, targets = {}, {}
    for e in levels:
        r = np.flatnonzero(eps_of == e)
        h = [C[k][r][:, i, j].sum() / S[k] for k in (0, 1)]
        drift = h[1] / h[0] - 1
        use_halves = [1] if abs(drift) > a.equil_tol else [0, 1]
        P = C[use_halves].sum(0) / S[use_halves].sum()
        equil[str(e)] = dict(drift=float(drift), halves=use_halves)
        print(f"eps_nuc {e}: contacts change {100 * drift:+.1f}% between halves; using halves {use_halves}", flush=True)
        for kind in layouts:
            idx = np.flatnonzero((eps_of == e) & (kinds == kind))
            if len(idx):
                targets[(e, kind)] = free_energies(P, counts, i, j, idx)[:2]
                for c in range(1, n_cut):
                    Pc = ref["counts"][use_halves][:, c].sum(0) / S[use_halves].sum()
                    targets[(e, kind, c)] = free_energies(Pc, counts, i, j, idx)[:2]
    blocks = np.flatnonzero(kinds == "blocks")[:a.fit_layouts]
    grid = [(e1, 1.0, x) for x in a.cross for e1 in a.eps1]
    result = dict(mM=float(meta.get("mM", 0.34)), coarse_density=density, equilibration=equil, levels=levels, layouts=layouts, grid=[], cases=[])
    with GpuGuard.from_env(lock=os.environ.get("CHAIN_DEVICE", "cuda") != "cpu") as guard:
        Chain.guard = guard
        # ---- refit on the blocks layouts (one batch; the 1 kb chain does not depend on eps_nuc)
        order = np.tile(blocks, len(grid))
        groups = np.repeat(np.arange(len(grid)), len(blocks))
        P, _, _ = coarse_run(counts[order], [table(*g) for g in grid], groups, seed=21, steps=a.steps,
                             warmup=a.warmup, sample_every=a.sample_every, label="refit", density=density)
        best = {}
        for k, g in enumerate(grid):
            cg, cg_se, _ = free_energies(P[0], counts[order], i, j, np.flatnonzero(groups == k))
            row = dict(eps1=g[0], cross=g[2], score={})
            for e in levels:
                if (e, "blocks") in targets:
                    c2, n, rms = chi2(cg, cg_se, *targets[(e, "blocks")])
                    row["score"][str(e)] = c2 / max(n, 1)
                    if str(e) not in best or row["score"][str(e)] < best[str(e)][2]:
                        best[str(e)] = (g[0], g[2], row["score"][str(e)])
            result["grid"].append(row)
        for e in levels:
            print(f"refit eps_nuc {e}: eps1 {best[str(e)][0]}, repulsion {best[str(e)][1]} (chi2/n {best[str(e)][2]:.2f})",
                  flush=True)
        # ---- every rule on every layout of every depth, fresh seeds
        cases = []
        for e in levels:
            cases += [("engine", e, ENGINE), ("predicted", e, predicted(e)), ("refit", e, best[str(e)][:2])]
        parts, groups = [], []
        for k, (name, e, _) in enumerate(cases):
            idx = np.flatnonzero(eps_of == e)
            parts.append(idx)
            groups += [k] * len(idx)
        order, groups = np.concatenate(parts), np.array(groups)
        Pall, _, _ = coarse_run(counts[order], [table(p[0], 1.0, p[1]) for _, _, p in cases], groups, seed=31,
                             steps=a.steps, warmup=a.warmup, sample_every=a.sample_every, label="validate", density=density)
        np.savez_compressed(os.path.join(a.out, "validate-maps.npz"), P=Pall[0].astype(np.float16), order=order,
                            groups=groups, cases=np.array([f"{n}|{e}|{p[0]}|{p[1]}" for n, e, p in cases]))
        for k, (name, e, p) in enumerate(cases):
            entry = dict(name=name, eps_nuc=e, eps1=p[0], cross=p[1], results={})
            for kind in layouts:
                if (e, kind) not in targets:
                    continue
                sel = np.flatnonzero((groups == k) & (kinds[order] == kind))
                cg, cg_se, _ = free_energies(Pall[0], counts[order], i, j, sel)
                c2, n, rms = chi2(cg, cg_se, *targets[(e, kind)])
                entry["results"][kind] = dict(chi2=c2, n=n, rms=rms, dF=cg.tolist(), dF_se=cg_se.tolist(),
                                              dF_ref=targets[(e, kind)][0].tolist(),
                                              dF_ref_se=targets[(e, kind)][1].tolist())
                for c in range(1, n_cut):
                    cgc, cgc_se, _ = free_energies(Pall[c], counts[order], i, j, sel)
                    c2c, nc, rmsc = chi2(cgc, cgc_se, *targets[(e, kind, c)])
                    entry["results"][kind][f"cutoff{c}"] = dict(chi2=c2c, n=nc, rms=rmsc)
                print(f"{name} (eps1 {p[0]:.2f}, repulsion {p[1]:.2f}) eps_nuc {e} {kind}: rms {rms:.3f}, "
                      f"chi2/n {c2 / max(n, 1):.2f}", flush=True)
            result["cases"].append(entry)
        result["gpu_guard"] = guard.summary()
    with open(os.path.join(a.out, "combos.json"), "w") as fh:
        json.dump(result, fh)
    print("done", flush=True)


if __name__ == "__main__":
    main()
