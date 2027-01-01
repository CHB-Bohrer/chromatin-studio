"""CPU chain for the contact calibration: the forces of chain_gpu.py with a cell-list neighbour search.

chain_gpu.py evaluates dense (or top-K) pair interactions on a GPU. Here each
replica keeps a Verlet list built from a cell grid, so the cost per step is
proportional to the number of monomers, and replicas run in parallel on CPU
cores (numba). A 2,000-nucleosome reference replica takes a few minutes on one
core, so the references can run without a GPU.

Same model as chain_gpu.py (see its docstring for the functional forms): harmonic
bonds, bending kappa (1 - cos theta), bounded soft core, class-by-class mark
wells (negative depths are repulsive), harmonic confinement wall, overdamped
Euler-Maruyama. ``tests/test_contact_chain_cpu.py`` checks the forces against
chain_gpu.Chain.forces.

Beyond chain_gpu.run, the sampler also accumulates squared bead distances
(``mean_sq_distance``), squared monomer distances by separation
(``monomer_sq_distance``), a histogram of bead-bead distances for pairs far
apart along the chain (``far_pair_hist``) and one per separation up to 60 beads
(``separation_hist``), which the polymer comparison needs.

Requires numba (not a dependency of the application; ``pip install numba``).
"""
import json
import math
import os
import sys
import time

import numpy as np
from numba import njit, prange

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain_params import confinement_radius  # noqa: E402,F401


class NoGuard:
    """Stands in for gpu_guard.GpuGuard when a script runs on the CPU."""

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def summary(self):
        return "CPU backend: no GPU guard"


@njit(cache=True)
def _build_pairs(x, cut, pairs):
    """Verlet list: all i < j with j - i > 1 and |x_i - x_j| < cut, from a cell grid. Returns the count.

    Monomers are sorted by cell and each pair of neighbouring cells is visited once.
    """
    n = x.shape[0]
    lo = np.empty(3)
    nc = np.empty(3, dtype=np.int64)
    for d in range(3):
        lo[d] = x[:, d].min()
        nc[d] = max(1, int((x[:, d].max() - lo[d]) / cut) + 1)
    ncell = nc[0] * nc[1] * nc[2]
    cid = np.empty(n, dtype=np.int64)
    start = np.zeros(ncell + 1, dtype=np.int64)
    for i in range(n):
        a = min(int((x[i, 0] - lo[0]) / cut), nc[0] - 1)
        b = min(int((x[i, 1] - lo[1]) / cut), nc[1] - 1)
        c = min(int((x[i, 2] - lo[2]) / cut), nc[2] - 1)
        cid[i] = (a * nc[1] + b) * nc[2] + c
        start[cid[i] + 1] += 1
    for k in range(ncell):
        start[k + 1] += start[k]
    fill = start[:-1].copy()
    order = np.empty(n, dtype=np.int64)
    xs = np.empty((n, 3))
    for i in range(n):
        q = fill[cid[i]]
        fill[cid[i]] += 1
        order[q] = i
        xs[q, 0] = x[i, 0]
        xs[q, 1] = x[i, 1]
        xs[q, 2] = x[i, 2]
    cut2 = cut * cut
    cap = pairs.shape[0]
    m = 0
    for a in range(nc[0]):
        for b in range(nc[1]):
            for c in range(nc[2]):
                k = (a * nc[1] + b) * nc[2] + c
                if start[k] == start[k + 1]:
                    continue
                for da in range(0, 2):
                    for db in range(-1, 2):
                        for dc in range(-1, 2):
                            if da == 0 and (db < 0 or (db == 0 and dc < 0)):
                                continue          # half shell: every pair of cells once
                            a2, b2, c2 = a + da, b + db, c + dc
                            if a2 >= nc[0] or b2 < 0 or b2 >= nc[1] or c2 < 0 or c2 >= nc[2]:
                                continue
                            k2 = (a2 * nc[1] + b2) * nc[2] + c2
                            same = k2 == k
                            for p in range(start[k], start[k + 1]):
                                q0 = p + 1 if same else start[k2]
                                for q in range(q0, start[k2 + 1]):
                                    dx = xs[p, 0] - xs[q, 0]
                                    dy = xs[p, 1] - xs[q, 1]
                                    dz = xs[p, 2] - xs[q, 2]
                                    if dx * dx + dy * dy + dz * dz < cut2:
                                        i, j = order[p], order[q]
                                        if i > j:
                                            i, j = j, i
                                        if j > i + 1:
                                            if m < cap:
                                                pairs[m, 0] = i
                                                pairs[m, 1] = j
                                            m += 1
    return m


@njit(cache=True)
def _rng_seed(seed, state):
    """Fill a xoshiro256++ state from an integer seed (splitmix64)."""
    z = np.uint64(seed)
    for k in range(4):
        z = z + np.uint64(0x9E3779B97F4A7C15)
        v = z
        v = (v ^ (v >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        v = (v ^ (v >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        state[k] = v ^ (v >> np.uint64(31))


@njit(cache=True)
def _rng_uniform(s):
    """xoshiro256++ step; uniform double in [0, 1)."""
    r = s[0] + s[3]
    r = ((r << np.uint64(23)) | (r >> np.uint64(41))) + s[0]
    t = s[1] << np.uint64(17)
    s[2] ^= s[0]
    s[3] ^= s[1]
    s[1] ^= s[2]
    s[0] ^= s[3]
    s[2] ^= t
    s[3] = (s[3] << np.uint64(45)) | (s[3] >> np.uint64(19))
    return np.float64(r >> np.uint64(11)) * (1.0 / 9007199254740992.0)


@njit(cache=True)
def _rng_normals(s, out):
    """Fill ``out`` (even length) with standard normals (Marsaglia polar method)."""
    k = 0
    n = out.shape[0]
    while k < n:
        u = 2.0 * _rng_uniform(s) - 1.0
        v = 2.0 * _rng_uniform(s) - 1.0
        w = u * u + v * v
        if w >= 1.0 or w == 0.0:
            continue
        g = math.sqrt(-2.0 * math.log(w) / w)
        out[k] = u * g
        out[k + 1] = v * g
        k += 2


@njit(cache=True)
def _forces(x, f, cls, table, pairs, npairs, bond_length, bond_k, kappa, repulsion, sigma,
            well_radius, min_sep, has_wells, confinement_k, radius):
    n = x.shape[0]
    f[:, :] = 0.0
    # bonds and bending
    for i in range(n - 1):
        dx = x[i + 1, 0] - x[i, 0]
        dy = x[i + 1, 1] - x[i, 1]
        dz = x[i + 1, 2] - x[i, 2]
        L = max(math.sqrt(dx * dx + dy * dy + dz * dz), 1e-6)
        g = bond_k * (L - bond_length) / L
        f[i, 0] += g * dx
        f[i, 1] += g * dy
        f[i, 2] += g * dz
        f[i + 1, 0] -= g * dx
        f[i + 1, 1] -= g * dy
        f[i + 1, 2] -= g * dz
    if kappa != 0.0:
        for i in range(n - 2):
            ax = x[i + 1, 0] - x[i, 0]
            ay = x[i + 1, 1] - x[i, 1]
            az = x[i + 1, 2] - x[i, 2]
            bx = x[i + 2, 0] - x[i + 1, 0]
            by = x[i + 2, 1] - x[i + 1, 1]
            bz = x[i + 2, 2] - x[i + 1, 2]
            la = max(math.sqrt(ax * ax + ay * ay + az * az), 1e-6)
            lb = max(math.sqrt(bx * bx + by * by + bz * bz), 1e-6)
            ux, uy, uz = ax / la, ay / la, az / la
            vx, vy, vz = bx / lb, by / lb, bz / lb
            c = ux * vx + uy * vy + uz * vz
            gax = -kappa / la * (vx - c * ux)
            gay = -kappa / la * (vy - c * uy)
            gaz = -kappa / la * (vz - c * uz)
            gbx = -kappa / lb * (ux - c * vx)
            gby = -kappa / lb * (uy - c * vy)
            gbz = -kappa / lb * (uz - c * vz)
            f[i, 0] += gax
            f[i, 1] += gay
            f[i, 2] += gaz
            f[i + 1, 0] += gbx - gax
            f[i + 1, 1] += gby - gay
            f[i + 1, 2] += gbz - gaz
            f[i + 2, 0] -= gbx
            f[i + 2, 1] -= gby
            f[i + 2, 2] -= gbz
    # soft core and mark wells
    s2 = sigma * sigma
    R2 = well_radius * well_radius
    for k in range(npairs):
        i = pairs[k, 0]
        j = pairs[k, 1]
        dx = x[i, 0] - x[j, 0]
        dy = x[i, 1] - x[j, 1]
        dz = x[i, 2] - x[j, 2]
        r2 = dx * dx + dy * dy + dz * dz
        C = 0.0
        if r2 < s2:
            C += (2 * repulsion / s2) * (1 - r2 / s2)
        if has_wells and r2 < R2 and j - i >= min_sep:
            e = table[cls[i], cls[j]]
            if e != 0.0:
                C -= (4 / R2) * e * (1 - r2 / R2)
        if C != 0.0:
            f[i, 0] += C * dx
            f[i, 1] += C * dy
            f[i, 2] += C * dz
            f[j, 0] -= C * dx
            f[j, 1] -= C * dy
            f[j, 2] -= C * dz
    # confinement wall
    if confinement_k != 0.0:
        for i in range(n):
            rad = math.sqrt(x[i, 0] ** 2 + x[i, 1] ** 2 + x[i, 2] ** 2)
            if rad > radius:
                g = confinement_k * (rad - radius) / rad
                f[i, 0] -= g * x[i, 0]
                f[i, 1] -= g * x[i, 1]
                f[i, 2] -= g * x[i, 2]


@njit(cache=True)
def _advance_one(x, cls, table, nsteps, rng, max_force, dt, diffusion, skin, bond_length, bond_k, kappa,
                 repulsion, sigma, well_radius, min_sep, has_wells, confinement_k, radius, list_capacity):
    """Advance one replica ``nsteps`` steps in place. Returns the largest list length used (-1 on overflow)."""
    n = x.shape[0]
    noise = np.empty(3 * n + (3 * n) % 2)
    cut = max(sigma, well_radius if has_wells else 0.0) + skin
    pairs = np.empty((n * list_capacity, 2), dtype=np.int64)
    f = np.empty((n, 3))
    xref = x.copy()
    npairs = _build_pairs(x, cut, pairs)
    worst = npairs
    if npairs > pairs.shape[0]:
        return -1
    amp = math.sqrt(2 * diffusion * dt)
    limit2 = (0.5 * skin) ** 2
    for _ in range(nsteps):
        _forces(x, f, cls, table, pairs, npairs, bond_length, bond_k, kappa, repulsion, sigma,
                well_radius, min_sep, has_wells, confinement_k, radius)
        _rng_normals(rng, noise)
        moved = 0.0
        for i in range(n):
            fx, fy, fz = f[i, 0], f[i, 1], f[i, 2]
            if max_force > 0.0:
                fn = math.sqrt(fx * fx + fy * fy + fz * fz)
                if fn > max_force:
                    s = max_force / fn
                    fx, fy, fz = fx * s, fy * s, fz * s
            x[i, 0] += diffusion * dt * fx + amp * noise[3 * i]
            x[i, 1] += diffusion * dt * fy + amp * noise[3 * i + 1]
            x[i, 2] += diffusion * dt * fz + amp * noise[3 * i + 2]
            d2 = (x[i, 0] - xref[i, 0]) ** 2 + (x[i, 1] - xref[i, 1]) ** 2 + (x[i, 2] - xref[i, 2]) ** 2
            if d2 > moved:
                moved = d2
        if moved > limit2:
            npairs = _build_pairs(x, cut, pairs)
            if npairs > pairs.shape[0]:
                return -1
            worst = max(worst, npairs)
            xref[:, :] = x
    return worst


@njit(parallel=True, cache=True)
def _advance_all(X, cls, tables, table_of, nsteps, rng, max_force, dt, diffusion, skin, bond_length, bond_k,
                 kappa, repulsion, sigma, well_radius, min_sep, has_wells, confinement_k, radius, list_capacity):
    B = X.shape[0]
    worst = np.zeros(B, dtype=np.int64)
    for b in prange(B):
        worst[b] = _advance_one(X[b], cls[b], tables[table_of[b]], nsteps, rng[b], max_force, dt, diffusion,
                                skin, bond_length, bond_k, kappa, repulsion, sigma, well_radius, min_sep,
                                has_wells, confinement_k, radius, list_capacity)
    return worst


@njit(parallel=True, cache=True)
def _sample(X, group, cut2, counts, dist_sum, dist2_sum, mono2, far_hist, far_sep, far_bin, sep_hist):
    """Accumulate bead contacts, bead distances, monomer distances by separation and the far-pair histogram."""
    B, N = X.shape[0], X.shape[1]
    M = N // group
    nmono = mono2.shape[1]
    nbins = far_hist.shape[1]
    nsep, sbins = sep_hist.shape[1], sep_hist.shape[2]
    for b in prange(B):
        beads = np.zeros((M, 3))
        for m in range(M):
            for g in range(group):
                for d in range(3):
                    beads[m, d] += X[b, m * group + g, d]
            for d in range(3):
                beads[m, d] /= group
        for i in range(M):
            for j in range(i, M):
                r2 = ((beads[i, 0] - beads[j, 0]) ** 2 + (beads[i, 1] - beads[j, 1]) ** 2
                      + (beads[i, 2] - beads[j, 2]) ** 2)
                r = math.sqrt(r2)
                dist_sum[b, i, j] += r
                dist2_sum[b, i, j] += r2
                for c in range(cut2.shape[0]):
                    if r2 < cut2[c]:
                        counts[c, b, i, j] += 1.0
                k = int(r / far_bin)
                if j - i >= far_sep and k < nbins:
                    far_hist[b, k] += 1.0
                if j - i < nsep and k < sbins:
                    sep_hist[b, j - i, k] += 1.0
        for s in range(1, nmono):
            acc = 0.0
            for i in range(N - s):
                acc += ((X[b, i, 0] - X[b, i + s, 0]) ** 2 + (X[b, i, 1] - X[b, i + s, 1]) ** 2
                        + (X[b, i, 2] - X[b, i + s, 2]) ** 2)
            mono2[b, s] += acc / (N - s)


@njit(parallel=True, cache=True)
def _sample_monomer_contacts(X, group, cut2, out):
    """Add, for every pair of beads, the number of monomer pairs within each cutoff (i <= j filled)."""
    B, N = X.shape[0], X.shape[1]
    ncut = cut2.shape[0]
    cmax = cut2.max()
    for b in prange(B):
        for m in range(N):
            i = m // group
            for n in range(m + 1, N):
                r2 = (X[b, m, 0] - X[b, n, 0]) ** 2 + (X[b, m, 1] - X[b, n, 1]) ** 2 + (X[b, m, 2] - X[b, n, 2]) ** 2
                if r2 < cmax:
                    j = n // group
                    for c in range(ncut):
                        if r2 < cut2[c]:
                            out[c, b, i, j] += 1.0


class Chain:
    """B replicas of an N-monomer chain. ``classes``: (B, N) ints; ``table``: one class-by-class depth
    table, or a list of tables with ``table_of`` giving each replica's table. ``start_fraction``: one
    value, or one per replica (two families of starting states in one run)."""

    def __init__(self, classes, table, params, radius, dt, seed=0, table_of=None, skin=1.2, start_fraction=0.85,
                 list_capacity=256):
        self.p = dict(params)
        self.dt, self.radius, self.seed, self.skin = float(dt), float(radius), int(seed), float(skin)
        self.cls = np.ascontiguousarray(classes, dtype=np.int64)
        self.B, self.N = self.cls.shape
        tables = np.asarray(table, dtype=np.float64) + self.p.get("baseline_well", 0.0)
        self.tables = np.ascontiguousarray(tables[None] if tables.ndim == 2 else tables)
        self.table_of = np.zeros(self.B, dtype=np.int64) if table_of is None else np.asarray(table_of, dtype=np.int64)
        self.has_wells = bool(np.any(self.tables != 0))
        self.kappa = self.p["persistence"] / self.p["bond_length"] - self.p.get("zigzag", 0.0)
        self.rng = np.random.default_rng(self.seed)
        # Neighbour pairs kept per monomer. 256 is about 20 times the mean density of the calibration chains inside the
        # list radius: a dense marked domain fits, a chain collapsing into a point (chain_params.collapse_depth) does not.
        self.list_capacity = int(list_capacity)
        fraction = np.atleast_1d(np.asarray(start_fraction, dtype=np.float64))
        if fraction.size not in (1, self.B):
            raise ValueError(f"start_fraction needs one value or one per replica ({self.B}), got {fraction.size}")
        self.start_fraction = np.broadcast_to(fraction, (self.B,)).copy()
        self.x = self._grow(self.start_fraction)
        self.rng_state = np.zeros((self.B, 4), dtype=np.uint64)      # one xoshiro256++ stream per replica
        for b, sd in enumerate(self.rng.integers(1, 2 ** 62, self.B)):
            _rng_seed(int(sd), self.rng_state[b])
        self.steps = 0
        self.list_max = 0

    def _grow(self, fraction=0.85):
        """Confined random walk (overlaps allowed; the bounded soft core removes them).

        The walk stays within ``fraction`` of the radius: 0.85 is the standard start, which is more
        compact than the relaxed chain; 1.3 is a swollen one that the wall pushes in, for checking
        that results do not depend on the start."""
        b = self.p["bond_length"]
        lim = (np.atleast_1d(np.asarray(fraction, dtype=np.float64)) * self.radius).reshape(-1, 1)      # per replica
        x = np.zeros((self.B, self.N, 3))
        for i in range(1, self.N):
            step = self.rng.standard_normal((self.B, 3))
            step *= b / np.linalg.norm(step, axis=1, keepdims=True)
            cand = x[:, i - 1] + step
            out = np.linalg.norm(cand, axis=1, keepdims=True) > lim
            x[:, i] = np.where(out, x[:, i - 1] - step, cand)
        return x

    def step(self, n=1, max_force=None):
        p = self.p
        worst = _advance_all(self.x, self.cls, self.tables, self.table_of, int(n), self.rng_state,
                             float(max_force or 0.0), self.dt, float(p["diffusion"]), self.skin,
                             float(p["bond_length"]), float(p["bond_k"]), float(self.kappa), float(p["repulsion"]),
                             float(p["sigma"]), float(p["well_radius"]), int(p["min_sep"]), self.has_wells,
                             float(p["confinement_k"]), self.radius, self.list_capacity)
        if (worst < 0).any():
            raise RuntimeError(f"neighbour list overflow (more than {self.list_capacity} pairs per monomer): the chain collapsed")
        self.list_max = max(self.list_max, int(worst.max()))
        self.steps += int(n)

    def forces(self):
        """Forces of the current state, (B, N, 3); for tests."""
        p = self.p
        out = np.zeros_like(self.x)
        cut = max(p["sigma"], p["well_radius"] if self.has_wells else 0.0) + self.skin
        for b in range(self.B):
            pairs = np.empty((self.N * self.list_capacity, 2), dtype=np.int64)
            npairs = _build_pairs(self.x[b], cut, pairs)
            _forces(self.x[b], out[b], self.cls[b], self.tables[self.table_of[b]], pairs, npairs,
                    float(p["bond_length"]), float(p["bond_k"]), float(self.kappa), float(p["repulsion"]),
                    float(p["sigma"]), float(p["well_radius"]), int(p["min_sep"]), self.has_wells,
                    float(p["confinement_k"]), self.radius)
        return out

    def bond_stats(self):
        L = np.linalg.norm(self.x[:, 1:] - self.x[:, :-1], axis=2)
        return float(L.mean()), float(L.max())


def run(chain, *, warmup_steps, production_steps, sample_every, cutoffs_nm, log=print, label="",
        monomer_separations=101, far_sep=None, far_bin_nm=2.0, far_max_nm=120.0, chunk=20000,
        monomer_cutoffs_nm=(), checkpoint=None, checkpoint_s=600.0, series_fn=None, sums_fn=None):
    """Warm up, then sample. Returns the arrays of chain_gpu.run plus the extra accumulators.

    ``checkpoint``: a file path. The run saves its whole state there every ``checkpoint_s`` seconds
    (positions, each replica's random-number state, all accumulators) and, when the file exists
    and belongs to the same run, continues from it. A continued run is statistically the same
    run, not bit for bit: the neighbour list is rebuilt at the restart, which changes the order
    of additions. ``contact_series`` in the result is the number of beads within the first
    cutoff of a bead, per sample and replica, for drift and autocorrelation checks.

    counts are filled for i <= j only and symmetrised on return. ``monomer_cutoffs_nm`` adds
    ``monomer_contacts``: for each cutoff and bead pair, the mean number of monomer pairs (one
    monomer in each bead) closer than the cutoff, the nucleosome-level contact count a
    ligation experiment sums over a bin pair (within-bead pairs on the diagonal).

    ``series_fn``: a function of the positions (B, N, 3) that returns (B, K) values. It is called at
    every sample and the values come back as ``observable_series`` (samples, B, K), for checks that
    need a time series of an observable per replica (split R-hat).

    ``sums_fn``: a function of the positions that returns an array. It is called at every sample and
    its values are added up per half of the production; they come back as ``observable_sums``
    (2, ...) and are part of the saved state. For records too large to keep per sample (contacts
    sorted by position in the sphere). Like ``series_fn`` it only reads the positions.
    """
    p = chain.p
    nm = p["nm_per_unit"]
    cut2 = np.array([(c / nm) ** 2 for c in cutoffs_nm])
    M = chain.N // p["group"]
    far_sep = int(far_sep if far_sep is not None else max(50, M // 4))
    counts = np.zeros((2, len(cutoffs_nm), chain.B, M, M))
    dist_sum = np.zeros((chain.B, M, M))
    dist2_sum = np.zeros((chain.B, M, M))
    mono2 = np.zeros((chain.B, min(monomer_separations, chain.N)))
    far_hist = np.zeros((2, chain.B, int(far_max_nm / far_bin_nm)))
    sep_hist = np.zeros((chain.B, min(61, M), int(200.0 / far_bin_nm)))
    mcut2 = np.array([(c / nm) ** 2 for c in monomer_cutoffs_nm])
    mono_contacts = np.zeros((len(monomer_cutoffs_nm), chain.B, M, M))
    samples = [0, 0]
    n_samples = production_steps // sample_every
    series = np.zeros((n_samples, chain.B))
    t0 = time.time()
    state = dict(counts=counts, dist_sum=dist_sum, dist2_sum=dist2_sum, mono2=mono2, far_hist=far_hist,
                 sep_hist=sep_hist, mono_contacts=mono_contacts, series=series)
    obs_series = None
    if series_fn is not None:
        obs_series = np.zeros((n_samples,) + np.shape(series_fn(chain.x)))
        state["obs_series"] = obs_series
    obs_sums = None
    if sums_fn is not None:
        obs_sums = np.zeros((2,) + np.shape(sums_fn(chain.x)))
        state["obs_sums"] = obs_sums
    # A run with one kind of start keeps the key it had before starts could differ, so its saved states stay valid.
    mixed = [] if np.all(chain.start_fraction == chain.start_fraction[0]) else [chain.start_fraction.tolist()]
    key = np.array(json.dumps([chain.B, chain.N, warmup_steps, production_steps, sample_every, list(cutoffs_nm), chain.seed,
                               chain.dt, chain.radius, sorted(chain.p.items()), chain.cls.tolist() if chain.cls.any() else 0,
                               chain.tables.tolist()] + mixed, default=float))
    done, first = 0, 0

    def save(done, s_next):
        tmp = checkpoint + ".tmp.npz"
        np.savez(tmp, key=key, done=done, s_next=s_next, samples=np.array(samples), x=chain.x, rng_state=chain.rng_state,
                 chain_steps=chain.steps, elapsed=time.time() - t0, **state)
        os.replace(tmp, checkpoint)

    if checkpoint and os.path.exists(checkpoint):
        with np.load(checkpoint) as ck:
            if str(ck["key"]) != str(key):
                raise ValueError(f"{checkpoint} belongs to a different run (chain, lengths, time step or seed differ); "
                                 "delete it or use another output folder")
            for name, arr in state.items():
                if name not in ck:
                    raise ValueError(f"{checkpoint} was saved without '{name}' (an older version of this script); "
                                     "delete it or use another output folder")
                arr[...] = ck[name]
            chain.x[...] = ck["x"]
            chain.rng_state[...] = ck["rng_state"]
            chain.steps = int(ck["chain_steps"])
            samples = [int(v) for v in ck["samples"]]
            done, first = int(ck["done"]), int(ck["s_next"])
            t0 -= float(ck["elapsed"])
        log(f"{label} continued from {checkpoint}: warm-up step {done}, sample {first}/{n_samples}")
    last_save = time.time()
    if done == 0:
        done = min(2000, warmup_steps)
        chain.step(done, max_force=50.0)             # capped forces until random-walk overlaps are gone
    warm = done < warmup_steps
    while done < warmup_steps:
        k = min(chunk, warmup_steps - done)
        chain.step(k)
        done += k
        lm, lx = chain.bond_stats()
        if not math.isfinite(lm):
            raise FloatingPointError("chain blew up")
        if checkpoint and time.time() - last_save > checkpoint_s:
            save(done, 0)
            last_save = time.time()
    lm, lx = chain.bond_stats()
    if warm or first == 0:
        log(f"{label} warmup {done} steps, bond mean {lm:.3f} max {lx:.3f} ({time.time() - t0:.0f}s)")
    for s in range(first, n_samples):
        chain.step(sample_every)
        half = 0 if s < n_samples // 2 else 1
        before = counts[half][0].sum(axis=(1, 2))
        _sample(chain.x, p["group"], cut2, counts[half], dist_sum, dist2_sum, mono2, far_hist[half],
                far_sep, far_bin_nm / nm, sep_hist)
        series[s] = (2 * (counts[half][0].sum(axis=(1, 2)) - before) - 2 * M) / M     # i <= j filled, diagonal always in contact
        if len(mcut2):
            _sample_monomer_contacts(chain.x, p["group"], mcut2, mono_contacts)
        if obs_series is not None:
            obs_series[s] = series_fn(chain.x)
        if obs_sums is not None:
            obs_sums[half] += sums_fn(chain.x)
        samples[half] += 1
        if (s + 1) % max(1, n_samples // 5) == 0:
            lm, lx = chain.bond_stats()
            if not math.isfinite(lm):
                raise FloatingPointError("chain blew up")
            log(f"{label} sample {s + 1}/{n_samples} bond mean {lm:.3f} max {lx:.3f} ({time.time() - t0:.0f}s)")
        if checkpoint and time.time() - last_save > checkpoint_s:
            save(done, s + 1)
            last_save = time.time()
    if checkpoint:
        save(done, n_samples)
    total = max(1, sum(samples))
    sym = lambda a: a + np.swapaxes(a, -1, -2) - np.einsum("...ii->...i", a)[..., None] * np.eye(M)
    return dict(counts=sym(counts).astype(np.float32), samples=np.array(samples), contact_series=series,
                mean_distance=(sym(dist_sum) / total).astype(np.float32),
                mean_sq_distance=(sym(dist2_sum) / total).astype(np.float32),
                monomer_sq_distance=mono2 / total, far_pair_hist=far_hist, far_sep=far_sep,
                far_bin_nm=far_bin_nm, cutoffs_nm=np.array(cutoffs_nm), seconds=time.time() - t0,
                separation_hist=sep_hist,
                monomer_contacts=(sym(mono_contacts) / total).astype(np.float32),
                monomer_cutoffs_nm=np.array(monomer_cutoffs_nm),
                observable_series=obs_series, observable_sums=obs_sums, list_max=chain.list_max)
