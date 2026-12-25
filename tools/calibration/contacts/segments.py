"""Bottom-up test of the pairwise assumption: free energies of 2 and 3 isolated 1 kb segments.

The 1 kb model represents chromatin-chromatin attraction by a pair potential
between beads that depends only on the two beads' H3K9me3 counts. That is only
right if (i) the effective interaction of two 1 kb pieces of nucleosome-resolution
chromatin depends only on their counts (not on where the marks sit inside them),
and (ii) it is pairwise additive: three pieces together feel the sum of their
three pair interactions, with no three-body term.

This script tests both directly. Each replica is a small sphere holding S
separate segments of 5 nucleosomes each (one 1 kb bead each), simulated with the
nucleosome-resolution forces of the stiff contact reference (chain_params.FINE_LEGACY: bonds and
bending inside a segment, soft core, H3K9me3-H3K9me3 wells of depth eps_nuc
between nucleosomes of different segments, harmonic wall). Thousands of replicas
run side by side on the GPU. Recorded per replica: the histogram of every
segment-pair centre-of-mass distance, and how often each pair and all three are
in contact (32, 42.6, 64 nm).

Free energies are differences to the unmarked system with the same geometry,
so the sphere and the segments' own size cancel:

    dF2(a,b)   = -ln P_ab(contact) / P_00(contact)
    dF3(a,b,c) = -ln P_abc(all three in contact) / P_000(all three in contact)
    three-body = dF3(a,b,c) - [pair terms of the same triangle]

The last line uses the measured pair free energies *inside* the triplet runs
(contact of one pair given the third is in contact with both), so it is exact,
not a Kirkwood estimate. The same experiment is run with the 1 kb model (one
bead per segment, its pair well) for comparison.

    python segments.py --out <dir> --segments 2 --eps 0.4 0.8 1.2 --replicas 64
    python segments.py --out <dir> --segments 3 --eps 0.8 1.2 --replicas 64
"""
import argparse
import itertools
import json
import math
import os
import sys
import time

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import FINE_LEGACY as FINE  # noqa: E402  (the 2026-12-12 runs; the zigzag term is not implemented here)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gpu_guard import GpuGuard  # noqa: E402

K = 5
CUTOFFS_NM = (32.0, 42.6, 64.0)


class Segments:
    """S segments of L monomers per replica, B replicas, dense forces."""

    def __init__(self, marked, eps, params, radius, dt, seed, device, L):
        p = dict(params)
        self.p, self.dev, self.dt, self.radius, self.L = p, device, float(dt), float(radius), L
        self.g = torch.Generator(device=device).manual_seed(int(seed))
        m = torch.as_tensor(np.asarray(marked), dtype=torch.float32, device=device)        # (B, N) 1 = marked
        self.B, self.N = m.shape
        self.S = self.N // L
        seg = torch.arange(self.N, device=device) // L
        same = seg[:, None] == seg[None, :]
        idx = torch.arange(self.N, device=device)
        sep = (idx[:, None] - idx[None, :]).abs()
        self.rep_mask = (~(same & (sep <= 1))).float() * (sep > 0).float()                 # bonded pairs excluded
        well_mask = (~same).float()                                                         # wells only between segments
        e = torch.as_tensor(np.asarray(eps, dtype=np.float32), device=device)[:, None, None]
        self.eps = e * m[:, :, None] * m[:, None, :] * well_mask
        bond = (sep == 1) & same
        self.bond_i = torch.nonzero(torch.triu(bond.int(), 1))[:, 0]
        self.kappa = p["persistence"] / p["bond_length"]
        self.x = self._place()
        self.seg = seg

    def _place(self):
        B, S, L = self.B, self.S, self.L
        x = torch.zeros((B, self.N, 3), device=self.dev)
        lim = 0.6 * self.radius
        for s in range(S):
            c = (torch.rand((B, 3), generator=self.g, device=self.dev) * 2 - 1) * lim
            for k in range(L):
                step = torch.randn((B, 3), generator=self.g, device=self.dev)
                x[:, s * L + k] = c if k == 0 else x[:, s * L + k - 1] + step / step.norm(dim=1, keepdim=True) * self.p["bond_length"]
        return x

    def forces(self, x):
        p, L = self.p, self.L
        f = torch.zeros_like(x)
        xs = x.view(self.B, self.S, L, 3)
        fs = f.view(self.B, self.S, L, 3)
        d = xs[:, :, 1:] - xs[:, :, :-1]
        ln = d.norm(dim=3, keepdim=True).clamp(min=1e-6)
        fb = p["bond_k"] * (ln - p["bond_length"]) / ln * d
        fs[:, :, :-1] += fb
        fs[:, :, 1:] -= fb
        if self.kappa and L > 2:
            a, b = d[:, :, :-1], d[:, :, 1:]
            la, lb = ln[:, :, :-1], ln[:, :, 1:]
            u, v = a / la, b / lb
            c = (u * v).sum(dim=3, keepdim=True)
            ga = -self.kappa / la * (v - c * u)
            gb = -self.kappa / lb * (u - c * v)
            fs[:, :, :-2] += ga
            fs[:, :, 1:-1] += -ga + gb
            fs[:, :, 2:] -= gb
        sq = (x * x).sum(dim=2)
        r2 = (sq[:, :, None] + sq[:, None, :] - 2 * torch.bmm(x, x.transpose(1, 2))).clamp(min=0)
        s2 = p["sigma"] ** 2
        C = (2 * p["repulsion"] / s2) * (1 - r2 / s2).clamp(min=0) * self.rep_mask
        R2 = p["well_radius"] ** 2
        C = C - (4 / R2) * self.eps * (1 - r2 / R2).clamp(min=0)
        f += x * C.sum(dim=2, keepdim=True) - torch.bmm(C, x)
        rad = x.norm(dim=2, keepdim=True).clamp(min=1e-9)
        f -= p["confinement_k"] * (rad - self.radius).clamp(min=0) / rad * x
        return f

    def step(self, n, guard=None):
        D, dt = self.p["diffusion"], self.dt
        amp = math.sqrt(2 * D * dt)
        for k in range(n):
            if guard is not None and k % 500 == 0:
                guard.tick()
            self.x = self.x + D * dt * self.forces(self.x) + amp * torch.randn(self.x.shape, generator=self.g, device=self.dev)

    def com(self):
        return self.x.view(self.B, self.S, self.L, 3).mean(dim=2)


def arrangements(n, rng, mode):
    """Positions of n marks among K nucleosomes: random, clustered (adjacent) or spread."""
    if n == 0:
        return np.zeros(K, int)
    v = np.zeros(K, int)
    if mode == "clustered":
        start = rng.integers(0, K - n + 1)
        v[start:start + n] = 1
    elif mode == "spread":
        v[np.round(np.linspace(0, K - 1, n)).astype(int)] = 1
    else:
        v[rng.choice(K, n, replace=False)] = 1
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--segments", type=int, choices=[2, 3], default=2)
    ap.add_argument("--model", choices=["fine", "coarse"], default="fine")
    ap.add_argument("--eps", type=float, nargs="+", default=[0.4, 0.8, 1.2], help="nucleosome well depths (fine)")
    ap.add_argument("--rule", type=float, nargs=2, action="append", default=None,
                    help="coarse rule eps1 cross (one per --eps entry)")
    ap.add_argument("--replicas", type=int, default=64, help="replicas per count combination and arrangement")
    ap.add_argument("--arrangements", nargs="+", default=["random"])
    ap.add_argument("--radius-nm", type=float, default=80.0)
    ap.add_argument("--warmup", type=int, default=20_000)
    ap.add_argument("--steps", type=int, default=400_000)
    ap.add_argument("--sample-every", type=int, default=100)
    ap.add_argument("--seed", type=int, default=12)
    ap.add_argument("--device", default=os.environ.get("CHAIN_DEVICE", "cuda"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    S = a.segments
    combos = list(itertools.combinations_with_replacement(range(K + 1), S))
    if S == 3:                                  # a representative set of triangles
        combos = [c for c in combos if c in {(0, 0, 0), (0, 0, 5), (0, 5, 5), (5, 5, 5), (3, 3, 3), (4, 4, 4),
                                             (0, 3, 5), (1, 3, 5), (2, 4, 5), (1, 1, 1), (3, 5, 5), (0, 0, 3), (4, 5, 5)}]
    fine = a.model == "fine"
    p = dict(FINE)
    nm = p["nm_per_unit"] if fine else 21.3
    rows, marked, eps_of = [], [], []
    for e_i, e in enumerate(a.eps):
        for combo in combos:
            for arr in a.arrangements:
                for r in range(a.replicas):
                    rows.append(dict(eps=e, combo=combo, arrangement=arr))
                    if fine:
                        marked.append(np.concatenate([arrangements(n, rng, arr) for n in combo]))
                    else:
                        marked.append(np.array(combo))
                    eps_of.append(e_i)
    B = len(rows)
    if fine:
        eps = np.array([a.eps[i] for i in eps_of])
        sim = Segments(np.array(marked), eps, p, a.radius_nm / nm, dt=1e-3 / p["diffusion"], seed=a.seed,
                       device=a.device, L=K)
    else:
        from chain_params import COARSE
        from scan_contacts import table
        pc = dict(COARSE)
        rules = a.rule or [(0.5, 0.0)] * len(a.eps)
        tabs = [table(e1, 1.0, x) for e1, x in rules]
        counts = np.array(marked)                                    # (B, S) bead counts
        sim = Segments(np.ones_like(counts), np.ones(B), pc, a.radius_nm / nm, dt=0.008, seed=a.seed, device=a.device, L=1)
        w = np.zeros((B, S, S), np.float32)
        for b in range(B):
            for i in range(S):
                for j in range(S):
                    if i != j:
                        w[b, i, j] = tabs[eps_of[b]][counts[b, i], counts[b, j]]
        sim.eps = torch.as_tensor(w, device=a.device)                # wells may be negative (repulsion)
        p = pc
    cut = torch.as_tensor(np.array(CUTOFFS_NM) / nm, device=a.device)
    pairs = list(itertools.combinations(range(S), 2))
    edges = torch.linspace(0, 2 * a.radius_nm / nm, 81, device=a.device)
    hist = torch.zeros((B, len(pairs), 80), device=a.device)
    pair_contact = torch.zeros((B, len(pairs), len(cut)), device=a.device)
    all_contact = torch.zeros((B, len(cut)), device=a.device)
    # contact of each pair given the other two pairs are in contact (triplets: exact pair terms in context)
    cond_num = torch.zeros((B, len(pairs), len(cut)), device=a.device)
    cond_den = torch.zeros((B, len(pairs), len(cut)), device=a.device)
    n_samples = 0
    log = lambda m: print(time.strftime("%H:%M:%S ") + m, flush=True)
    log(f"{a.model}: {B} replicas, {S} segments, radius {a.radius_nm} nm, {len(combos)} count combinations")
    t0 = time.time()
    with GpuGuard.from_env(lock=a.device != "cpu") as guard:
        sim.step(a.warmup, guard)
        for s in range(a.steps // a.sample_every):
            sim.step(a.sample_every, guard)
            c = sim.com()
            d = torch.stack([(c[:, i] - c[:, j]).norm(dim=1) for i, j in pairs], dim=1)   # (B, P)
            idx = torch.bucketize(d, edges).clamp(1, 80) - 1
            hist.scatter_add_(2, idx[..., None], torch.ones_like(d)[..., None])
            inside = (d[..., None] < cut).float()                                           # (B, P, C)
            pair_contact += inside
            all_contact += inside.prod(dim=1)
            if S == 3:
                for k in range(len(pairs)):
                    others = inside[:, [q for q in range(len(pairs)) if q != k]].prod(dim=1)
                    cond_den[:, k] += others
                    cond_num[:, k] += others * inside[:, k]
            n_samples += 1
            if s % max(1, (a.steps // a.sample_every) // 10) == 0:
                log(f"sample {s}/{a.steps // a.sample_every} ({time.time() - t0:.0f}s)")
        summary = guard.summary()
    out = dict(vars(a), rows=rows, n_samples=n_samples, cutoffs_nm=CUTOFFS_NM, gpu_guard=summary,
               seconds=time.time() - t0, pairs=pairs)
    np.savez_compressed(os.path.join(a.out, f"segments-{a.model}-S{S}.npz"),
                        hist=hist.cpu().numpy(), edges_nm=(edges * nm).cpu().numpy(),
                        pair_contact=pair_contact.cpu().numpy() / n_samples,
                        all_contact=all_contact.cpu().numpy() / n_samples,
                        cond_num=cond_num.cpu().numpy(), cond_den=cond_den.cpu().numpy())
    with open(os.path.join(a.out, f"segments-{a.model}-S{S}.json"), "w") as fh:
        json.dump(out, fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    log(f"done in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
