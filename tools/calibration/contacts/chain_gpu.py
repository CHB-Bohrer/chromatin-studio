"""Batched GPU chain for calibrating mark-dependent chromatin contacts.

One code path runs both models with the engine's functional forms
(chromatin_studio.engine.Simulation._mechanics and chromatin_contacts):

* harmonic bonds  U = k/2 (r - b)^2;
* bending         U = kappa (1 - cos theta), kappa = persistence / bond_length;
* soft core       U = eps/2 (1 - r^2/sigma^2)^2 for r < sigma, bonded pairs excluded;
* mark wells      U = -E[c_i, c_j] (1 - r^2/R^2)^2 for r < R and |i - j| >= min_sep,
  where c is a per-monomer class and E a class-by-class depth table ("sum" rule);
* harmonic wall   U = k_w/2 (|x| - R_conf)^2 outside the confinement sphere;
* overdamped Euler-Maruyama, x += D F dt + sqrt(2 D dt) xi.

The fine reference uses one monomer per nucleosome (class 1 = H3K9me3, 0 = not),
the coarse model one monomer per 1 kb bead (class = number of H3K9me3 sites, 0..5).
Every ``sample_every`` steps the chain is mapped to coarse beads (centre of mass of
``group`` consecutive monomers) and bead-bead contacts within each cutoff are
accumulated, separately for the two halves of production (a convergence check).
Pair interactions are dense (B x N x N); fine for N <= ~2500 on a 24 GB card.
"""
import math
import os
import time

import numpy as np
import torch

# 200 bp reference (repository nucleosome_unit defaults; 12.94 nm per unit, NUCLEOSOME_CLOCK).
FINE = dict(bond_length=0.85, bond_k=45.0, persistence=2.0, repulsion=8.0, sigma=0.85,
            confinement_k=30.0, diffusion=0.08, well_radius=1.25, min_sep=3, group=5,
            nm_per_unit=12.94, nucleosomes_per_monomer=1)
# 1 kb model (coarse_1kb / Jusuf 2026 mechanics; 21.3 nm per unit, KB1_CLOCK).
COARSE = dict(bond_length=1.0, bond_k=200.0, persistence=0.05, repulsion=6.0, sigma=1.0,
              confinement_k=1.0, diffusion=0.08, well_radius=1.5, min_sep=3, group=1,
              nm_per_unit=21.3, nucleosomes_per_monomer=5)
MM_TO_PER_NM3 = 6.02214076e23 * 1e-3 / 1e24      # mM -> molecules per nm^3


def confinement_radius(p, n_monomers, nucleosome_mM):
    """Sphere radius (model units) holding the chain at the given nucleosome concentration."""
    nucleosomes = n_monomers * p["nucleosomes_per_monomer"]
    volume_nm3 = nucleosomes / (nucleosome_mM * MM_TO_PER_NM3)
    return (3 * volume_nm3 / (4 * math.pi)) ** (1 / 3) / p["nm_per_unit"]


class Chain:
    def __init__(self, classes, table, params, radius, dt, seed=0, device="cuda",
                 neighbors=None, skin=0.6, rebuild_every=10):
        p = dict(params)
        self.p, self.dev, self.dt, self.radius = p, device, float(dt), float(radius)
        self.g = torch.Generator(device=device).manual_seed(int(seed))
        cls = torch.as_tensor(np.asarray(classes), dtype=torch.long, device=device)
        self.B, self.N = cls.shape
        table = torch.as_tensor(np.asarray(table, dtype=np.float32), device=device)
        self.eps = table[cls[:, :, None], cls[:, None, :]]           # (B, N, N) well depths
        idx = torch.arange(self.N, device=device)
        sep = (idx[:, None] - idx[None, :]).abs()
        self.eps = self.eps * (sep >= p["min_sep"])
        self.rep_mask = (sep > 1).float()                            # bonded neighbours excluded
        self.has_wells = bool((self.eps > 0).any())
        self.kappa = p["persistence"] / p["bond_length"]
        self.cls, self.table = cls, table
        self.x = self._grow()
        self.steps = 0
        # Verlet list: ``neighbors`` nearest monomers within cutoff + skin, rebuilt every
        # ``rebuild_every`` steps (None = dense N x N interactions).
        self.K, self.skin, self.rebuild_every = neighbors, skin, rebuild_every
        self.overflow = 0
        if self.K:
            self.list_cut = max(p["sigma"], p["well_radius"] if self.has_wells else 0) + skin
            self._build_list()

    # ---------------------------------------------------------------- initial state
    def _grow(self):
        """Confined random walk (overlaps allowed; the bounded soft core removes them)."""
        p, B, N = self.p, self.B, self.N
        x = torch.zeros((B, N, 3), device=self.dev)
        lim = 0.85 * self.radius
        for i in range(1, N):
            step = torch.randn((B, 3), generator=self.g, device=self.dev)
            step = step / step.norm(dim=1, keepdim=True) * p["bond_length"]
            cand = x[:, i - 1] + step
            out = cand.norm(dim=1, keepdim=True) > lim
            cand = torch.where(out, x[:, i - 1] - step, cand)        # step back inward
            x[:, i] = cand
        return x

    # ---------------------------------------------------------------- neighbour list
    def _build_list(self):
        p, x = self.p, self.x
        d = torch.cdist(x, x)
        idx = torch.arange(self.N, device=self.dev)
        sep = (idx[:, None] - idx[None, :]).abs()
        d = d.masked_fill(sep <= 1, float("inf"))                    # self and bonded neighbours
        within = (d < self.list_cut).sum(dim=2)
        self.overflow = max(self.overflow, int(within.max()))        # host sync once per rebuild
        val, nb = torch.topk(d, self.K, dim=2, largest=False)
        self.nb, self.nb_ok = nb, (val < self.list_cut).float()
        bidx = torch.arange(self.B, device=self.dev)[:, None, None]
        e = self.table[self.cls[:, :, None], self.cls[bidx, nb]]
        sepk = (idx[None, :, None] - nb).abs()
        self.nb_eps = e * (sepk >= p["min_sep"]) * self.nb_ok
        self.has_wells_list = bool((self.nb_eps > 0).any())

    def _forces_list(self, x):
        p = self.p
        bidx = torch.arange(self.B, device=self.dev)[:, None, None]
        xn = x[bidx, self.nb]                                        # (B, N, K, 3)
        dx = x[:, :, None, :] - xn
        r2 = (dx * dx).sum(dim=3)
        s2 = p["sigma"] ** 2
        C = (2 * p["repulsion"] / s2) * (1 - r2 / s2).clamp(min=0) * self.nb_ok
        if self.has_wells_list:
            R2 = p["well_radius"] ** 2
            C = C - (4 / R2) * self.nb_eps * (1 - r2 / R2).clamp(min=0)
        return (C[..., None] * dx).sum(dim=2)

    # ---------------------------------------------------------------- forces
    def forces(self, x):
        p = self.p
        f = torch.zeros_like(x)
        d = x[:, 1:] - x[:, :-1]
        L = d.norm(dim=2, keepdim=True).clamp(min=1e-6)
        fb = p["bond_k"] * (L - p["bond_length"]) / L * d
        f[:, :-1] += fb
        f[:, 1:] -= fb
        if self.kappa:
            a, b = d[:, :-1], d[:, 1:]
            la, lb = L[:, :-1], L[:, 1:]
            u, v = a / la, b / lb
            c = (u * v).sum(dim=2, keepdim=True)
            ga = -self.kappa / la * (v - c * u)
            gb = -self.kappa / lb * (u - c * v)
            f[:, :-2] += ga
            f[:, 1:-1] += -ga + gb
            f[:, 2:] -= gb
        if self.K:
            f += self._forces_list(x)
        else:
            f += self._forces_dense(x)
        rad = x.norm(dim=2, keepdim=True).clamp(min=1e-9)
        f -= p["confinement_k"] * (rad - self.radius).clamp(min=0) / rad * x
        return f

    def _forces_dense(self, x):
        # nonbonded: coefficient matrix C with F_i = sum_j C_ij (x_i - x_j)
        p = self.p
        sq = (x * x).sum(dim=2)
        r2 = (sq[:, :, None] + sq[:, None, :] - 2 * torch.bmm(x, x.transpose(1, 2))).clamp(min=0)
        s2 = p["sigma"] ** 2
        q = (1 - r2 / s2).clamp(min=0) * self.rep_mask
        C = (2 * p["repulsion"] / s2) * q
        if self.has_wells:
            R2 = p["well_radius"] ** 2
            s = (1 - r2 / R2).clamp(min=0)
            C = C - (4 / R2) * self.eps * s
        return x * C.sum(dim=2, keepdim=True) - torch.bmm(C, x)

    guard = None            # gpu_guard.GpuGuard, ticked every ``tick_every`` steps
    tick_every = 500

    def step(self, n=1, max_force=None):
        D, dt = self.p["diffusion"], self.dt
        amp = math.sqrt(2 * D * dt)
        for _ in range(n):
            if self.guard is not None and self.steps % self.tick_every == 0:
                self.guard.tick()
            f = self.forces(self.x)
            if max_force is not None:
                fn = f.norm(dim=2, keepdim=True)
                f = f * (max_force / fn.clamp(min=max_force))
            self.x = self.x + D * dt * f + amp * torch.randn(self.x.shape, generator=self.g, device=self.dev)
            self.steps += 1
            if self.K and self.steps % self.rebuild_every == 0:
                self._build_list()

    # ---------------------------------------------------------------- observables
    def beads(self):
        gsize = self.p["group"]
        if gsize == 1:
            return self.x
        return self.x.view(self.B, self.N // gsize, gsize, 3).mean(dim=2)

    def bead_distances(self):
        return torch.cdist(self.beads(), self.beads())

    def bond_stats(self):
        L = (self.x[:, 1:] - self.x[:, :-1]).norm(dim=2)
        return float(L.mean()), float(L.max())


def save_state(chain, path, extra):
    """Checkpoint the chain (positions, step count, noise stream) plus run accumulators."""
    tmp = path + ".tmp"
    torch.save(dict(x=chain.x, steps=chain.steps, rng=chain.g.get_state(), overflow=chain.overflow, **extra), tmp)
    os.replace(tmp, path)


def load_state(chain, path):
    st = torch.load(path, map_location=chain.dev, weights_only=False)
    chain.x, chain.steps, chain.overflow = st.pop("x"), st.pop("steps"), st.pop("overflow")
    chain.g.set_state(st.pop("rng").cpu())
    if chain.K:
        chain._build_list()
    return st


def run(chain, *, warmup_steps, production_steps, sample_every, cutoffs_nm, log=print, label="",
        checkpoint=None, checkpoint_s=600.0):
    """Warm up, then sample bead contacts at each cutoff (in nm). Returns numpy arrays.

    With ``checkpoint`` (a file path) the state is saved every ``checkpoint_s`` seconds
    and an existing checkpoint is resumed, so a crash costs at most that much work.
    """
    p = chain.p
    cut = torch.tensor([c / p["nm_per_unit"] for c in cutoffs_nm], device=chain.dev)
    M = chain.N // p["group"]
    counts = torch.zeros((2, len(cutoffs_nm), chain.B, M, M), device=chain.dev)
    dist_sum = torch.zeros((chain.B, M, M), device=chain.dev)
    samples, done, s0, prior_s = [0, 0], 0, 0, 0.0
    if checkpoint and os.path.exists(checkpoint):
        st = load_state(chain, checkpoint)
        counts, dist_sum, samples = st["counts"].to(chain.dev), st["dist_sum"].to(chain.dev), list(st["samples"])
        done, s0, prior_s = st["warmup_done"], st["sample_index"], st["seconds"]
        log(f"{label} resumed from {checkpoint}: warmup {done}/{warmup_steps}, sample {s0}")
    t0 = time.time() - prior_s
    last_ck = time.time()

    def maybe_checkpoint(force=False):
        nonlocal last_ck
        if checkpoint and (force or time.time() - last_ck >= checkpoint_s):
            save_state(chain, checkpoint, dict(counts=counts, dist_sum=dist_sum, samples=samples,
                                               warmup_done=done, sample_index=s, seconds=time.time() - t0))
            last_ck = time.time()

    s = s0
    # stage 1: capped forces until overlaps from the random walk are gone
    if done == 0:
        chain.step(min(2000, warmup_steps), max_force=50.0)
        done = min(2000, warmup_steps)
        chain.overflow = 0          # the overlapping random walk overfills the list; count from here on
    while done < warmup_steps:
        k = min(20000, warmup_steps - done)
        chain.step(k)
        done += k
        lm, lx = chain.bond_stats()
        if not math.isfinite(lm):
            raise FloatingPointError("chain blew up")
        log(f"{label} warmup {done}/{warmup_steps} bond mean {lm:.3f} max {lx:.3f} "
            f"list max {chain.overflow}/{chain.K} ({time.time() - t0:.0f}s)")
        if chain.K and chain.overflow > chain.K:
            raise RuntimeError(f"neighbour list overflow: {chain.overflow} monomers within cutoff, K = {chain.K}")
        maybe_checkpoint()
    n_samples = production_steps // sample_every
    while s < n_samples:
        chain.step(sample_every)
        d = chain.bead_distances()
        half = 0 if s < n_samples // 2 else 1
        counts[half] += (d[None] < cut[:, None, None, None]).float()
        dist_sum += d
        samples[half] += 1
        s += 1
        if s % max(1, n_samples // 20) == 0:
            lm, lx = chain.bond_stats()
            if not math.isfinite(lm):
                raise FloatingPointError("chain blew up")
            log(f"{label} sample {s}/{n_samples} bond mean {lm:.3f} max {lx:.3f} "
                f"list max {chain.overflow}/{chain.K} ({time.time() - t0:.0f}s)")
            if chain.K and chain.overflow > chain.K:
                raise RuntimeError(f"neighbour list overflow: {chain.overflow} monomers within cutoff, K = {chain.K}")
        maybe_checkpoint()
    maybe_checkpoint(force=True)
    return dict(counts=counts.cpu().numpy().astype(np.float32), samples=np.array(samples),
                mean_distance=(dist_sum / max(1, sum(samples))).cpu().numpy().astype(np.float32),
                cutoffs_nm=np.array(cutoffs_nm), seconds=time.time() - t0)
