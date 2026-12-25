"""Fit the 1 kb mark-contact wells to the nucleosome-resolution reference.

Thermodynamic target: the free energy of contact between two 1 kb beads,

    dF(a, b) = -ln( sum_pairs P_contact / sum_pairs P_00(s) )

over all bead pairs whose H3K9me3 counts are (a, b), at genomic separations
3 <= s <= S_MAX beads, where P_00(s) is the contact probability of unmarked
pairs at the same separation in the same model. Measuring each model against
its own unmarked baseline removes the backbone (the two models were calibrated
separately and pack chromatin differently) and leaves the mark-driven part.

The 1 kb model's well depth for each count pair, E[a, b] (a, b = 1..5), is
updated by iterative free-energy matching (the contact analogue of iterative
Boltzmann inversion):  E <- E + eta (dF_1kb - dF_ref).  At convergence the 1 kb
model reproduces the reference's contact free energies for every count pair,
which is the relative-entropy optimum for a potential built from contact terms.
The fit uses only the "blocks" replicas; "domains" replicas are held out.

    python fit_contacts.py --ref <reference dir> --out <dir>
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import COARSE, COARSE_DENSITY  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
BACKEND = os.environ.get("CHAIN_BACKEND", "gpu")          # "cpu": chain_cpu.py (numba), no torch needed
if BACKEND == "cpu":
    from chain_cpu import NoGuard as GpuGuard  # noqa: E402
    Chain = None
else:
    from chain_gpu import Chain, run  # noqa: E402
    from gpu_guard import GpuGuard  # noqa: E402

K = 5
S_MIN, S_MAX = 3, 60
CUTOFFS_NM = (32.0, 42.6, 64.0)


def pair_index(M):
    i, j = np.triu_indices(M, S_MIN)
    keep = (j - i) <= S_MAX
    return i[keep], j[keep]


def free_energies(P, counts, i, j, replicas):
    """dF table (6x6), its replica-jackknife SE, and pair numbers, for a set of replicas.

    P: (B, M, M) contact probabilities; counts: (B, M) H3K9me3 counts.
    """
    s = j - i
    a = np.minimum(counts[:, i], counts[:, j])
    b = np.maximum(counts[:, i], counts[:, j])
    p = P[:, i, j]

    def table(sel):
        base = np.zeros(S_MAX + 1)
        for sep in range(S_MIN, S_MAX + 1):
            m = (a[sel] == 0) & (b[sel] == 0) & (s == sep)[None]
            base[sep] = p[sel][m].mean() if m.any() else np.nan
        # Separations with no unmarked pair in these replicas (two count-0 blocks
        # rarely sit within S_MAX): fill from a power-law fit P_00 ~ s^-alpha.
        seps = np.arange(S_MAX + 1)
        ok = (seps >= S_MIN) & np.isfinite(base) & (base > 0)
        if (~ok[S_MIN:]).any() and ok.sum() >= 3:
            lx, ly = np.log(seps[ok]), np.log(base[ok])      # closed-form least squares (no LAPACK:
            slope = ((lx - lx.mean()) * (ly - ly.mean())).sum() / ((lx - lx.mean()) ** 2).sum()  # MKL's OpenMP
            icept = ly.mean() - slope * lx.mean()            # clashes with torch's libomp)
            fill = (seps >= S_MIN) & ~ok
            base[fill] = np.exp(icept + slope * np.log(seps[fill]))
        expect = base[s][None].repeat(len(sel), 0)
        out = np.full((K + 1, K + 1), np.nan)
        n = np.zeros((K + 1, K + 1))
        for x in range(K + 1):
            for y in range(x, K + 1):
                m = (a[sel] == x) & (b[sel] == y)
                if m.sum() >= 30:
                    out[x, y] = out[y, x] = -math.log(max(p[sel][m].sum(), 1e-12) / expect[m].sum())
                n[x, y] = n[y, x] = m.sum()
        return out, n

    replicas = np.asarray(replicas)
    full, n = table(replicas)
    jack = np.array([table(np.delete(replicas, k))[0] for k in range(len(replicas))])
    r = len(replicas)
    se = np.sqrt((r - 1) / r * np.nansum((jack - np.nanmean(jack, 0)) ** 2, 0))
    return full, se, n


def coarse_run(bead_counts, tables, groups, seed, steps, warmup, sample_every, x0=None, label="cg", density=None,
               params=COARSE):
    """Run the 1 kb chain; replica r uses tables[groups[r]]. Returns contact probabilities.

    ``params``: COARSE (the 1 kb model's own soft wall) or chain_params.COARSE_WALLED (the reference's wall)."""
    G = len(tables)
    big = np.zeros((G * (K + 1), G * (K + 1)))
    for g, t in enumerate(tables):
        big[g * (K + 1):(g + 1) * (K + 1), g * (K + 1):(g + 1) * (K + 1)] = t
    classes = bead_counts + (K + 1) * np.asarray(groups)[:, None]
    M = bead_counts.shape[1]
    radius = (3 * M / (4 * math.pi * (density or COARSE_DENSITY))) ** (1 / 3)
    if BACKEND == "cpu":
        import chain_cpu
        chain = chain_cpu.Chain(classes, big, params, radius, dt=0.008, seed=seed)
        if x0 is not None:
            chain.x = np.array(x0, dtype=float)
        res = chain_cpu.run(chain, warmup_steps=warmup, production_steps=steps, sample_every=sample_every,
                            cutoffs_nm=CUTOFFS_NM, log=print, label=label)
        final_x = chain.x
    else:
        chain = Chain(classes, big, params, radius, dt=0.008, seed=seed, device=os.environ.get("CHAIN_DEVICE", "cuda"))
        if x0 is not None:
            import torch
            chain.x = torch.as_tensor(x0, device=chain.dev)
        res = run(chain, warmup_steps=warmup, production_steps=steps, sample_every=sample_every,
                  cutoffs_nm=CUTOFFS_NM, log=print, label=label)
        final_x = chain.x.cpu().numpy()
    P = res["counts"].sum(0) / res["samples"].sum()
    Ph = res["counts"] / res["samples"][:, None, None, None, None]
    return P, Ph, final_x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--iterations", type=int, default=7)
    ap.add_argument("--eta", type=float, default=0.8)
    ap.add_argument("--steps", type=int, default=200_000)
    ap.add_argument("--warmup", type=int, default=100_000)
    ap.add_argument("--sample-every", type=int, default=500)
    ap.add_argument("--cutoff", type=int, default=0, help="index into CUTOFFS_NM used for fitting")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ref = np.load(os.path.join(a.ref, "reference.npz"))
    counts, eps_of, kinds = ref["bead_counts"], ref["eps"], ref["kinds"]
    Pref = ref["counts"].sum(0)[a.cutoff] / ref["samples"].sum()
    Pref_all = ref["counts"].sum(0) / ref["samples"].sum()
    Pref_half = ref["counts"][:, a.cutoff] / ref["samples"][:, None, None, None]
    levels = sorted(set(eps_of.tolist()))
    M = counts.shape[1]
    i, j = pair_index(M)
    train = {e: np.flatnonzero((eps_of == e) & (kinds == "blocks")) for e in levels}
    held = {e: np.flatnonzero((eps_of == e) & (kinds == "domains")) for e in levels}
    target = {e: free_energies(Pref, counts, i, j, train[e]) for e in levels}
    half_gap = {e: np.nanmax(np.abs(free_energies(Pref_half[0], counts, i, j, train[e])[0]
                                    - free_energies(Pref_half[1], counts, i, j, train[e])[0])) for e in levels}
    print("reference halves differ by at most", {e: round(float(v), 3) for e, v in half_gap.items()})
    order = np.concatenate([train[e] for e in levels])
    groups = np.concatenate([[g] * len(train[e]) for g, e in enumerate(levels)])
    tables = [np.zeros((K + 1, K + 1)) for _ in levels]
    history, x0 = [], None
    for it in range(a.iterations + 1):
        t0 = time.time()
        P, _, x0 = coarse_run(counts[order], tables, groups, seed=100 + it, steps=a.steps,
                              warmup=a.warmup if it == 0 else a.warmup // 4, sample_every=a.sample_every,
                              x0=x0, label=f"iter {it}")
        rec = dict(iteration=it, seconds=time.time() - t0, levels={})
        for g, e in enumerate(levels):
            sel = np.flatnonzero(groups == g)
            cg, cg_se, _ = free_energies(P[a.cutoff], counts[order], i, j, sel)
            tg, tg_se, n = target[e]
            diff = cg - tg
            mask = np.zeros_like(diff, bool)
            mask[1:, 1:] = np.isfinite(diff[1:, 1:])
            rms = float(np.sqrt(np.mean(diff[mask] ** 2)))
            rec["levels"][str(e)] = dict(table=tables[g].tolist(), dF_cg=cg.tolist(), dF_cg_se=cg_se.tolist(),
                                         dF_ref=tg.tolist(), dF_ref_se=tg_se.tolist(), pairs=n.tolist(), rms=rms)
            print(f"iter {it} eps_nuc {e}: rms dF error {rms:.3f}", flush=True)
            if it < a.iterations:
                step = np.where(mask, a.eta * diff, 0.0)
                tables[g] = np.clip(tables[g] + step, 0.0, 20.0)
        history.append(rec)
        with open(os.path.join(a.out, "fit-history.json"), "w") as fh:
            json.dump(history, fh)
    # Validation: fitted tables and the best one-parameter product rule, on fit and held-out replicas.
    final = [np.asarray(history[-1]["levels"][str(e)]["table"]) for e in levels]
    w = np.outer(np.arange(K + 1), np.arange(K + 1)) / K ** 2
    product = []
    for t in final:
        m = w[1:, 1:].ravel()
        product.append(float(np.dot(m, t[1:, 1:].ravel()) / np.dot(m, m)) * w)
    valid = {}
    every = np.concatenate([np.concatenate([train[e], held[e]]) for e in levels])
    vgroups = np.concatenate([[g] * (len(train[e]) + len(held[e])) for g, e in enumerate(levels)])
    for name, tabs in (("table", final), ("product", product)):
        P, Ph, _ = coarse_run(counts[every], tabs, vgroups, seed=999, steps=a.steps, warmup=a.warmup,
                              sample_every=a.sample_every, label=f"validate {name}")
        np.save(os.path.join(a.out, f"validate-{name}-P.npy"), P.astype(np.float32))
        for g, e in enumerate(levels):
            for split, idx in (("fit", train[e]), ("heldout", held[e])):
                sel = np.flatnonzero((vgroups == g) & np.isin(every, idx))
                cg = free_energies(P[a.cutoff], counts[every], i, j, sel)
                rf = free_energies(Pref, counts, i, j, idx)
                d = cg[0] - rf[0]
                mask = np.isfinite(d)
                valid.setdefault(name, {}).setdefault(str(e), {})[split] = dict(
                    dF_cg=cg[0].tolist(), dF_cg_se=cg[1].tolist(), dF_ref=rf[0].tolist(), dF_ref_se=rf[1].tolist(),
                    rms=float(np.sqrt(np.mean(d[mask] ** 2))), pairs=rf[2].tolist())
                print(f"validate {name} eps {e} {split}: rms {valid[name][str(e)][split]['rms']:.3f}", flush=True)
    np.save(os.path.join(a.out, "validate-order.npy"), every)
    with open(os.path.join(a.out, "fit-result.json"), "w") as fh:
        json.dump(dict(levels=levels, tables=[t.tolist() for t in final], product_scale=[float(p[K, K]) for p in product],
                       validation=valid, reference_half_gap={str(k): float(v) for k, v in half_gap.items()},
                       cutoff_nm=CUTOFFS_NM[a.cutoff], s_range=[S_MIN, S_MAX], eta=a.eta,
                       coarse_density=COARSE_DENSITY), fh, indent=1)


if __name__ == "__main__":
    if BACKEND != "cpu" and os.environ.get("CHAIN_DEVICE", "cuda") == "cuda":
        with GpuGuard.from_env() as _guard:      # one GPU job at a time, thermal pause, duty cycle
            Chain.guard = _guard
            main()
            print("gpu guard:", _guard.summary(), flush=True)
    else:
        main()
