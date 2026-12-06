"""Batched GPU re-implementation of the 200 bp reference for reader binding.

Many independent replicas of the engine's nucleosome-resolution setup (one bead
per nucleosome) run side by side on the GPU with PyTorch. It mirrors the rules
of ``chromatin_studio.engine.Simulation`` for this case, so that bead-interior
coarse-graining can be measured with far more statistics than the CPU engine
gives:

* chain: harmonic bonds (bond_k, rest bond_length), bending energy
  kappa*(1 - cos) with kappa = persistence_length / bond_length, no soft
  repulsion (repulsion 0, as in the hp1_mark_density study), soft harmonic
  confinement sphere; overdamped Euler-Maruyama, x += D F dt + sqrt(2 D dt) xi.
* reader: one monovalent bead per replica, its own diffusion; while bound, a
  spring of stiffness 12 and rest (bead radius + reader radius) to its bead.
* release first, then capture, each step (as the engine): release hazard
  off_rate x mark multiplier; capture hazard on_rate x affinity for every
  bead within reader radius + bond length; competing exponentials, so
  P(capture in dt) = 1 - exp(-sum h dt) and the bead is drawn in proportion
  to its hazard (the engine's earliest-clock rule, same law).

Site states: 0 = no nucleosome (inert: affinity 0), 1 = unmodified,
2 = H3K9me3 by default; with ``kind_affinity``/``kind_release`` in the params,
state j is any site kind with that affinity and release factor (species.py). Every bond is logged on the device as (site, t_bind, t_unbind).
Parity with the engine is checked in ``parity.py`` against the
hp1_mark_density study (same parameters, engine run 2026-11-22).
"""
import math

import numpy as np
import torch

HP1_STUDY = dict(bond_length=1.0, bond_k=30.0, persistence=0.5, chrom_diffusion=0.02, radius=5.0,
                 confinement_k=10.0, reader_diffusion=1.0, reader_radius=0.28, off_rate=0.5,
                 unmodified_release=1.6, unmodified_affinity=0.05, tether_k=12.0, dt=0.01)


class Reference:
    def __init__(self, states, on_rate, params=HP1_STUDY, seed=0, device="cuda", capacity=8192):
        p = dict(params)
        self.p, self.dev = p, device
        self.g = torch.Generator(device=device).manual_seed(int(seed))
        states = torch.as_tensor(np.asarray(states), dtype=torch.long, device=device)
        self.B, self.N = states.shape
        self.states = states
        if "kind_affinity" in p:      # general species: one affinity and release factor per site kind
            aff = torch.tensor([float(v) for v in p["kind_affinity"]], device=device)
            rel = torch.tensor([p["off_rate"] * float(v) for v in p["kind_release"]], device=device)
        else:                         # HP1 study: 0 no nucleosome, 1 unmodified, 2 H3K9me3
            aff = torch.tensor([0.0, p["unmodified_affinity"], 1.0], device=device)
            rel = torch.tensor([0.0, p["off_rate"] * p["unmodified_release"], p["off_rate"]], device=device)
        self.hazard = on_rate * aff[states]                       # capture hazard per bead (B, N)
        self.release = rel[states]                                # release hazard per bead
        self.capture2 = (p["reader_radius"] + p["bond_length"]) ** 2
        self.rest = p["bond_length"] / 2 + p["reader_radius"]
        self.kappa = p["persistence"] / p["bond_length"]
        self.t = 0.0
        self.x = self._grow_chain()
        self.r = self._random_in_sphere(self.B, 0.8 * p["radius"])
        self.site = torch.full((self.B,), -1, dtype=torch.long, device=device)
        self.t_bind = torch.zeros(self.B, device=device)
        self.cap = capacity
        self.log = torch.zeros((self.B, capacity, 3), device=device)
        self.count = torch.zeros(self.B, dtype=torch.long, device=device)
        self.arange = torch.arange(self.B, device=device)

    # --- initial state -------------------------------------------------------------
    def _random_in_sphere(self, n, radius):
        v = torch.randn((n, 3), generator=self.g, device=self.dev)
        v = v / v.norm(dim=1, keepdim=True)
        return v * radius * torch.rand((n, 1), generator=self.g, device=self.dev) ** (1 / 3)

    def _grow_chain(self):
        p = self.p
        x = torch.zeros((self.B, self.N, 3), device=self.dev)
        x[:, 0] = self._random_in_sphere(self.B, 0.3 * p["radius"])
        for i in range(1, self.N):
            for _ in range(50):              # self-avoid loosely and stay inside 0.78 R (engine-like)
                step = torch.randn((self.B, 3), generator=self.g, device=self.dev)
                step = step / step.norm(dim=1, keepdim=True) * p["bond_length"]
                cand = x[:, i - 1] + step
                ok = cand.norm(dim=1) < 0.78 * p["radius"]
                if i > 1:
                    ok &= (cand[:, None] - x[:, :i - 1]).norm(dim=2).min(dim=1).values > 0.8 * p["bond_length"]
                if i == 1 or _ == 0:
                    x[:, i] = cand
                else:
                    x[:, i] = torch.where(ok[:, None], cand, x[:, i])
                if ok.all():
                    break
        return x

    # --- forces --------------------------------------------------------------------
    def _chain_forces(self, x):
        p = self.p
        f = torch.zeros_like(x)
        d = x[:, 1:] - x[:, :-1]
        L = d.norm(dim=2, keepdim=True)
        fb = p["bond_k"] * (L - p["bond_length"]) / L * d          # pulls i towards i+1 when stretched
        f[:, :-1] += fb
        f[:, 1:] -= fb
        if self.N >= 3 and self.kappa:
            a, b = d[:, :-1], d[:, 1:]
            la, lb = L[:, :-1], L[:, 1:]
            u, v = a / la, b / lb
            c = (u * v).sum(dim=2, keepdim=True)
            ga = -self.kappa / la * (v - c * u)
            gb = -self.kappa / lb * (u - c * v)
            f[:, :-2] += ga
            f[:, 1:-1] += -ga + gb
            f[:, 2:] -= gb
        f += self._wall(x)
        return f

    def _wall(self, x):
        p = self.p
        rad = x.norm(dim=-1, keepdim=True)
        pen = torch.clamp(rad - p["radius"], min=0.0)
        return -p["confinement_k"] * pen / rad.clamp(min=1e-9) * x

    # --- one step ------------------------------------------------------------------
    def step(self):
        p, dt = self.p, self.p["dt"]
        x, r = self.x, self.r
        bound = self.site >= 0
        fx = self._chain_forces(x)
        fr = self._wall(r)
        anchor = x[self.arange, self.site.clamp(min=0)]
        delta = anchor - r
        dist = delta.norm(dim=1, keepdim=True).clamp(min=1e-9)
        ft = (p["tether_k"] * (dist - self.rest) / dist * delta) * bound[:, None]
        fr = fr + ft
        fx[self.arange, self.site.clamp(min=0)] -= ft
        nx = torch.randn(x.shape, generator=self.g, device=self.dev)
        nr = torch.randn(r.shape, generator=self.g, device=self.dev)
        self.x = x + p["chrom_diffusion"] * fx * dt + math.sqrt(2 * p["chrom_diffusion"] * dt) * nx
        self.r = r + p["reader_diffusion"] * fr * dt + math.sqrt(2 * p["reader_diffusion"] * dt) * nr
        self.t += dt
        # release first
        u = torch.rand(self.B, generator=self.g, device=self.dev)
        k = self.release[self.arange, self.site.clamp(min=0)]
        go = bound & (u < 1 - torch.exp(-k * dt))
        if True:     # log released bonds without a host sync (masked write)
            slot = self.count.clamp(max=self.cap - 1)
            rec = torch.stack([self.site.float(), self.t_bind, torch.full_like(self.t_bind, self.t)], dim=1)
            cur = self.log[self.arange, slot]
            self.log[self.arange, slot] = torch.where(go[:, None], rec, cur)
            self.count += go.long()
        self.site = torch.where(go, torch.full_like(self.site, -1), self.site)
        # then capture
        free = self.site < 0
        d2 = ((self.x - self.r[:, None]) ** 2).sum(dim=2)
        h = self.hazard * (d2 < self.capture2)
        H = h.sum(dim=1)
        u = torch.rand(self.B, generator=self.g, device=self.dev)
        hit = free & (H > 0) & (u < 1 - torch.exp(-H * dt))
        cum = torch.cumsum(h, dim=1)
        pick = torch.rand(self.B, generator=self.g, device=self.dev) * H
        chosen = torch.searchsorted(cum, pick[:, None]).squeeze(1).clamp(max=self.N - 1)
        self.site = torch.where(hit, chosen, self.site)
        self.t_bind = torch.where(hit, torch.full_like(self.t_bind, self.t), self.t_bind)

    def run(self, units):
        for _ in range(int(round(units / self.p["dt"]))):
            self.step()

    def bonds(self):
        """Complete bonds per replica: list of (site, t_bind, t_unbind) arrays, plus overflow flags."""
        log, count = self.log.cpu().numpy(), self.count.cpu().numpy()
        return [log[b, :min(count[b], self.cap)] for b in range(self.B)], count > self.cap

    def open_bond(self):
        site, tb = self.site.cpu().numpy(), self.t_bind.cpu().numpy()
        return [(int(s), float(t)) if s >= 0 else None for s, t in zip(site, tb)]
