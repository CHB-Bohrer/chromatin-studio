"""Two-parameter contact-well fit by a batched scan (replaces the 15-entry iteration).

Iterating all 15 well depths (fit_contacts.py, run 2026-12-08) did not converge:
the free energies of single count pairs carry replica noise of 0.1-0.3 kT in
both models, comparable to the signal, so the updates chased noise (rms error
0.2-0.7 kT, no trend over six iterations). Here the 1 kb well for counts (a, b)
has two parameters,

    E[a, b] = eps1 * (a b / 25) ** gamma,

(gamma = 1 is the engine's current fraction x fraction rule), and every
(eps1, gamma) on a grid runs in ONE batched GPU job. The 1 kb model does not
depend on the nucleosome-level depth, so the same scan is scored against all
three references: chi^2 = sum over count pairs of (dF_1kb - dF_ref)^2 /
(SE_1kb^2 + SE_ref^2), all 21 pairs including unmarked ones. The best grid point
per reference is refined by a quadratic in (log eps1) and then validated
(``--phase validate``) on the fitting layouts and the held-out "domains"
layouts, next to the engine's current rule (eps1 0.5, gamma 1).

    python scan_contacts.py --ref <reference dir> --out <dir> --phase scan
    python scan_contacts.py --ref <reference dir> --out <dir> --phase validate

The 1 kb chain runs in the same volume (in nm^3) as the reference, read from the
reference's nucleosome concentration, behind the reference's wall (the 1 kb model's own
wall is soft and lets the chain fill about 1.2 times the nominal volume).
``--density 0.3 --wall native`` reproduces the runs before 2026-12-25, which used the
1 kb model's own packing and wall whatever the reference's.
With CHAIN_BACKEND=cpu the chains run on CPU cores (chain_cpu.py).
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import COARSE, COARSE_WALLED, matched_coarse_density  # noqa: E402
from fit_contacts import BACKEND, CUTOFFS_NM, K, Chain, GpuGuard, coarse_run, free_energies, pair_index  # noqa: E402

EPS1 = (0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0)
GAMMA = (0.5, 1.0, 2.0)
ENGINE_RULE = (0.5, 1.0)          # coarse_1kb H3K9me3 rule today


def table(eps1, gamma, cross=0.0):
    """Well depth per count pair; ``cross`` > 0 adds a marked-unmarked repulsion.

    The cross term is the engine's H3K9me3-unmodified rule with negative strength:
    weight p + q - p q with p = f_H(i) f_U(j), q = f_U(i) f_H(j), f_H = n/5, f_U = 1 - n/5.
    """
    n = np.arange(K + 1)
    f = n / K
    p = np.outer(f, 1 - f)
    w = p + p.T - p * p.T
    return eps1 * (np.outer(n, n) / K ** 2) ** gamma - cross * w


def chi2(cg, cg_se, ref, ref_se):
    d = cg - ref
    var = cg_se ** 2 + ref_se ** 2
    iu = np.triu_indices(K + 1)
    m = np.isfinite(d[iu]) & (var[iu] > 0)
    m[0] = False                                       # (0, 0) is 0 by definition
    return float(np.sum(d[iu][m] ** 2 / var[iu][m])), int(m.sum()), float(np.sqrt(np.mean(d[iu][m] ** 2)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--phase", choices=["scan", "validate"], required=True)
    ap.add_argument("--replicas", type=int, default=12, help="fitting layouts per grid point (scan)")
    ap.add_argument("--steps", type=int, default=200_000)
    ap.add_argument("--warmup", type=int, default=100_000)
    ap.add_argument("--sample-every", type=int, default=500)
    ap.add_argument("--cross", type=float, nargs="+", default=[0.0], help="marked-unmarked repulsion grid")
    ap.add_argument("--eps1", type=float, nargs="+", default=list(EPS1))
    ap.add_argument("--gamma", type=float, nargs="+", default=list(GAMMA))
    ap.add_argument("--density", type=float, default=None,
                    help="1 kb beads per unit^3 (default: the reference's concentration, same volume)")
    ap.add_argument("--wall", choices=["matched", "native"], default="matched",
                    help="confinement wall of the 1 kb chain: the reference's (default) or the 1 kb model's own soft one")
    a = ap.parse_args()
    coarse = COARSE_WALLED if a.wall == "matched" else COARSE
    os.makedirs(a.out, exist_ok=True)
    ref = np.load(os.path.join(a.ref, "reference.npz"))
    ref_mM = float(json.load(open(os.path.join(a.ref, "reference.json"))).get("mM", 0.34))
    density = a.density or matched_coarse_density(ref_mM)
    print(f"1 kb chain at {density:.3f} beads per unit^3 (reference {ref_mM:.3f} mM), wall {coarse['confinement_k']:.1f} kT per unit^2", flush=True)
    counts, eps_of, kinds = ref["bead_counts"], ref["eps"], ref["kinds"]
    Pref = ref["counts"].sum(0)[0] / ref["samples"].sum()
    levels = sorted(set(eps_of.tolist()))
    i, j = pair_index(counts.shape[1])
    train = {e: np.flatnonzero((eps_of == e) & (kinds == "blocks")) for e in levels}
    held = {e: np.flatnonzero((eps_of == e) & (kinds == "domains")) for e in levels}
    targets = {e: {"fit": free_energies(Pref, counts, i, j, train[e]),
                   "heldout": free_energies(Pref, counts, i, j, held[e])} for e in levels}
    with (GpuGuard() if BACKEND == "cpu" else GpuGuard.from_env()) as guard:
        if Chain is not None:
            Chain.guard = guard
        if a.phase == "scan":
            pool = np.concatenate([train[e] for e in levels])[:a.replicas]
            grid = [(e1, g, x) for x in a.cross for g in a.gamma for e1 in a.eps1]
            order = np.tile(pool, len(grid))
            groups = np.repeat(np.arange(len(grid)), len(pool))
            P, _, _ = coarse_run(counts[order], [table(*p) for p in grid], groups, seed=7, steps=a.steps,
                                 warmup=a.warmup, sample_every=a.sample_every, label="scan", density=density, params=coarse)
            np.save(os.path.join(a.out, "scan-P.npy"), P[0].astype(np.float32))
            rows = []
            for k, (e1, g, x) in enumerate(grid):
                sel = np.flatnonzero(groups == k)
                cg, cg_se, _ = free_energies(P[0], counts[order], i, j, sel)
                row = dict(eps1=e1, gamma=g, cross=x, dF=cg.tolist(), dF_se=cg_se.tolist(), score={})
                for e in levels:
                    c2, n, rms = chi2(cg, cg_se, *targets[e]["fit"][:2])
                    row["score"][str(e)] = dict(chi2=c2, n=n, rms=rms)
                rows.append(row)
                print(f"eps1 {e1} gamma {g} cross {x}: " + ", ".join(f"{e}: rms {row['score'][str(e)]['rms']:.3f}" for e in levels), flush=True)
            def refine(e, g, x=0.0):
                """Best eps1 along one gamma: grid minimum, refined by a quadratic in log eps1."""
                line = sorted((r["eps1"], r["score"][str(e)]["chi2"]) for r in rows if r["gamma"] == g and r["cross"] == x)
                xs, ys = np.log([p[0] for p in line]), np.array([p[1] for p in line])
                k = int(np.argmin(ys))
                e1 = float(np.exp(xs[k]))
                if 0 < k < len(xs) - 1:
                    x0, x1, x2 = xs[k - 1:k + 2]
                    y0, y1, y2 = ys[k - 1:k + 2]
                    den = (x0 - x1) * (x0 - x2) * (x1 - x2)
                    A = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
                    B = (x2 ** 2 * (y0 - y1) + x1 ** 2 * (y2 - y0) + x0 ** 2 * (y1 - y2)) / den
                    if A > 0:
                        e1 = float(np.exp(-B / (2 * A)))
                return e1, float(ys[k])

            best = {}
            for e in levels:
                g, x = min(((gg, xx) for gg in a.gamma for xx in a.cross), key=lambda q: refine(e, *q)[1])
                e1, c2 = refine(e, g, x)
                best[str(e)] = dict(eps1=e1, gamma=float(g), cross=float(x), grid_chi2=c2,
                                    eps1_product=refine(e, 1.0)[0] if 1.0 in a.gamma and 0.0 in a.cross else None)
                print(f"best for eps_nuc {e}: eps1 {e1:.3f}, gamma {g}, cross {x}", flush=True)
            with open(os.path.join(a.out, "scan.json"), "w") as fh:
                json.dump(dict(grid=rows, best=best, levels=levels, replicas=pool.tolist(), steps=a.steps,
                               cutoff_nm=CUTOFFS_NM[0], coarse_density=density, reference_mM=ref_mM,
                               coarse_wall=coarse["confinement_k"]), fh)
        else:
            best = json.load(open(os.path.join(a.out, "scan.json")))["best"]
            cases = [("best", e, (best[str(e)]["eps1"], best[str(e)]["gamma"], best[str(e)].get("cross", 0.0))) for e in levels]
            cases += [("product", e, (best[str(e)]["eps1_product"], 1.0, 0.0)) for e in levels if best[str(e)].get("eps1_product")]
            cases += [("engine", None, ENGINE_RULE + (0.0,))]
            parts, groups, meta = [], [], []
            for k, (name, e, p) in enumerate(cases):
                use = np.concatenate([train[e], held[e]]) if e is not None else np.concatenate([train[levels[1]], held[levels[1]]])
                parts.append(use)
                groups += [k] * len(use)
                meta.append(dict(name=name, eps_nuc=e, eps1=p[0], gamma=p[1], cross=p[2], replicas=use.tolist()))
            order, groups = np.concatenate(parts), np.array(groups)
            P, _, _ = coarse_run(counts[order], [table(c["eps1"], c["gamma"], c["cross"]) for c in meta], groups,
                                 seed=11, steps=a.steps, warmup=a.warmup, sample_every=a.sample_every, label="validate",
                                 density=density, params=coarse)
            np.save(os.path.join(a.out, "validate-P.npy"), P[0].astype(np.float32))
            np.save(os.path.join(a.out, "validate-order.npy"), order)
            for k, c in enumerate(meta):
                c["results"] = {}
                for e in levels if c["eps_nuc"] is None else [c["eps_nuc"]]:
                    for split, idx in (("fit", train[e]), ("heldout", held[e])):
                        pats = train if split == "fit" else held
                        sel = np.flatnonzero((groups == k) & np.isin(order, pats[c["eps_nuc"] if c["eps_nuc"] is not None else levels[1]]))
                        cg, cg_se, _ = free_energies(P[0], counts[order], i, j, sel)
                        c2, n, rms = chi2(cg, cg_se, *targets[e][split][:2])
                        c["results"][f"{e}-{split}"] = dict(dF=cg.tolist(), dF_se=cg_se.tolist(), chi2=c2, n=n, rms=rms,
                                                            dF_ref=targets[e][split][0].tolist(),
                                                            dF_ref_se=targets[e][split][1].tolist())
                        print(f"{c['name']} ({c['eps1']:.2f}, {c['gamma']}) vs eps_nuc {e} {split}: rms {rms:.3f}, chi2/n {c2 / max(n, 1):.2f}", flush=True)
            with open(os.path.join(a.out, "validate.json"), "w") as fh:
                json.dump(meta, fh)
        print("gpu guard:", guard.summary(), flush=True)


if __name__ == "__main__":
    main()
