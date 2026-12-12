"""Pairwise test inside dense chromatin: does a pair's contact free energy depend on its surroundings?

With a pair potential that depends only on the two beads' counts, any
dependence of a pair's contact free energy on the marks *around* the two beads
comes from the polymer and from other beads, and the 1 kb model reproduces it
only if those many-body effects survive coarse-graining. This script takes
the dense 400 kb reference and the 1 kb model run on the same layouts
(scan_contacts.py validate output) and computes, for pair classes

    marked-marked (both beads 4-5 marks), marked-unmarked (4-5 with 0-1), unmarked (0-1 with 0-1)

the contact free energy conditioned on the neighbourhood: the mean count of the
beads within +-W of each bead (excluding the pair itself), split into
low (< 1.5), middle and high (> 3.5) for each bead of the pair. All free energies
are relative to unmarked pairs in low surroundings at the same separations
(3-60 beads); errors by jackknife over replicas.

    python environment.py --ref <reference dir> --scan <scan dir> --case best --eps 0.8 --out <file.json>
"""
import argparse
import json
import os

import numpy as np

ENV_EDGES = (1.5, 3.5)
CLASSES = {"marked-marked": lambda a, b: (a >= 4) & (b >= 4),
           "marked-unmarked": lambda a, b: ((a >= 4) & (b <= 1)) | ((a <= 1) & (b >= 4)),
           "unmarked-unmarked": lambda a, b: (a <= 1) & (b <= 1)}
ENVS = ["low", "mid", "high"]


def neighbourhood(counts, w):
    M = counts.shape[1]
    out = np.zeros(counts.shape, float)
    for i in range(M):
        idx = [j for j in range(max(0, i - w), min(M, i + w + 1)) if j != i]
        out[:, i] = counts[:, idx].mean(1)
    return np.digitize(out, ENV_EDGES)                        # 0 low, 1 mid, 2 high


def sums(P, counts, env, smin=3, smax=60):
    """Per replica: summed contact probability and pair count, per (class, env_i, env_j), per separation."""
    R, M = counts.shape
    S = np.arange(smin, smax + 1)
    num = np.zeros((R, len(CLASSES), 3, 3, len(S)))
    den = np.zeros_like(num)
    for r in range(R):
        for k, s in enumerate(S):
            i = np.arange(M - s)
            j = i + s
            a, b = counts[r, i], counts[r, j]
            ei, ej = np.minimum(env[r, i], env[r, j]), np.maximum(env[r, i], env[r, j])
            p = P[r, i, j]
            for c, test in enumerate(CLASSES.values()):
                m = test(a, b)
                np.add.at(num[r, c, :, :, k], (ei[m], ej[m]), p[m])
                np.add.at(den[r, c, :, :, k], (ei[m], ej[m]), 1)
    return num, den


def free_energy(num, den):
    """dF per (class, env_i, env_j) relative to unmarked pairs in low/low surroundings, matched separations."""
    n, d = num.sum(0), den.sum(0)
    base = n[2, 0, 0] / np.where(d[2, 0, 0] > 0, d[2, 0, 0], np.nan)          # P_base(s)
    with np.errstate(divide="ignore", invalid="ignore"):
        expected = (d * base).sum(-1)
        F = -np.log(n.sum(-1) / expected)
    F[d.sum(-1) < 20] = np.nan
    return F


def jackknife(num, den):
    R = num.shape[0]
    full = free_energy(num, den)
    jack = np.array([free_energy(np.delete(num, r, 0), np.delete(den, r, 0)) for r in range(R)])
    se = np.sqrt((R - 1) / R * np.nansum((jack - np.nanmean(jack, 0)) ** 2, 0))
    return full, se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--scan", required=True)
    ap.add_argument("--case", default="best")
    ap.add_argument("--eps", type=float, default=0.8)
    ap.add_argument("--window", type=int, default=4)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ref = np.load(os.path.join(a.ref, "reference.npz"))
    counts_all = ref["bead_counts"]
    Pref = ref["counts"][:, 0].sum(0) / ref["samples"].sum()
    meta = json.load(open(os.path.join(a.scan, "validate.json")))
    order = np.load(os.path.join(a.scan, "validate-order.npy"))
    Pcg = np.load(os.path.join(a.scan, "validate-P.npy"), mmap_mode="r")
    start = 0
    for c in meta:
        n = len(c["replicas"])
        if c["name"] == a.case and c["eps_nuc"] == a.eps:
            rows = np.arange(start, start + n)
            rule = c
        start += n
    reps = order[rows]
    counts = counts_all[reps]
    env = neighbourhood(counts, a.window)
    out = dict(eps_nuc=a.eps, case=a.case, eps1=rule["eps1"], cross=rule.get("cross", 0.0), window=a.window,
               classes=list(CLASSES), envs=ENVS)
    for name, P in (("reference", Pref[reps]), ("coarse", np.asarray(Pcg[rows], float))):
        num, den = sums(P, counts, env)
        F, se = jackknife(num, den)
        out[name] = dict(dF=F.tolist(), se=se.tolist(), pairs=den.sum((0, -1)).tolist())
        print(name)
        for c, cname in enumerate(CLASSES):
            print("  ", cname, " ".join(f"{ENVS[i]}/{ENVS[j]} {F[c, i, j]:+.2f}±{se[c, i, j]:.2f}"
                                        for i in range(3) for j in range(i, 3) if np.isfinite(F[c, i, j])))
    with open(a.out, "w") as fh:
        json.dump(out, fh)


if __name__ == "__main__":
    main()
