"""Compiled CPU mechanics for the full model (needs numba).

``CompiledSimulation`` advances the same model as the NumPy engine. The
reaction rules are the reference engine's own (``advance_reactions``); only the
mechanics is replaced, by one compiled loop that evaluates every force of
``Simulation._mechanics`` and applies the same Euler-Maruyama update for a
block of steps without returning to Python. See ``coupled.py`` for the block
scheme and what ``reaction_interval`` means.

Forces are the reference engine's, term by term (tests compare them to
rounding on every preset). Pair terms use pair lists that are rebuilt
whenever any particle has moved farther than its own margin, so no interacting
pair is ever missing and no cutoff exists beyond each force's own range;
reversible links (protein-chromatin and protein-protein bonds, cohesin) are an
explicit list. The kernel is single-threaded and deterministic: the same state
and noise stream give the same trajectory, which is what makes a saved run
restartable exactly. Run several replicas in parallel processes to use more
cores.

Not the same trajectory as the NumPy engine for a given seed: the Gaussian
noise comes from a separate generator and forces are summed in a different
order. Statistically equivalent at ``reaction_interval`` 1. Reduced units.
"""

from __future__ import annotations

import math

import numpy as np

from .coupled import BlockSimulation, fast_substeps, link_pairs, state_fractions
from .coupled import _well_curvature as _numpy_well_curvature
from .openmm_backend import BackendUnavailableError

try:  # numba is optional; without it this engine cannot start
    from numba import njit
    NUMBA_ERROR = None
except Exception as exc:  # pragma: no cover - depends on environment
    NUMBA_ERROR = exc

    def njit(*args, **kwargs):
        def wrap(function):
            return function
        return wrap(args[0]) if args and callable(args[0]) else wrap


MAX_CELLS = 8_000_000
OK, UNSTABLE, BOND_COLLAPSED, SEGMENT_COLLAPSED = 0, 1, 2, 3
MESSAGES = {
    UNSTABLE: "Integration became unstable; coordinates were not clipped. Reduce dt, stiffness, or diffusion.",
    BOND_COLLAPSED: "A bonded pair coincided. Reduce dt or relax the initial density.",
    SEGMENT_COLLAPSED: "A backbone segment collapsed. Reduce dt.",
}


@njit(cache=True)
def _cell_list(x, members, cell):
    """Sort ``members`` (particle indices) into cubic cells of edge ``cell``.

    Returns (order, start, dims, lo): ``order[start[c]:start[c+1]]`` are the
    particles of cell c = (ix*dims[1] + iy)*dims[2] + iz, and ``lo`` is the
    corner of cell (0, 0, 0). ``dims[0]`` is 0 when the particles span an
    impossible volume (a diverging run).
    """
    m = len(members)
    dims = np.zeros(3, dtype=np.int64)
    lo = np.empty(3)
    hi = np.empty(3)
    for d in range(3):
        lo[d] = np.inf
        hi[d] = -np.inf
    for a in range(m):
        i = members[a]
        for d in range(3):
            value = x[i, d]
            if value < lo[d]:
                lo[d] = value
            if value > hi[d]:
                hi[d] = value
    total = 1
    for d in range(3):
        span = hi[d] - lo[d]
        if not (span >= 0.0) or span / cell > 1.0e6:
            return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.zeros(3, dtype=np.int64), lo
        dims[d] = int(span / cell) + 1
        total *= dims[d]
        if total > MAX_CELLS:
            return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.zeros(3, dtype=np.int64), lo
    which = np.empty(m, dtype=np.int64)
    start = np.zeros(total + 1, dtype=np.int64)
    for a in range(m):
        i = members[a]
        ix = min(int((x[i, 0] - lo[0]) / cell), dims[0] - 1)
        iy = min(int((x[i, 1] - lo[1]) / cell), dims[1] - 1)
        iz = min(int((x[i, 2] - lo[2]) / cell), dims[2] - 1)
        c = (ix * dims[1] + iy) * dims[2] + iz
        which[a] = c
        start[c + 1] += 1
    for c in range(total):
        start[c + 1] += start[c]
    fill = start[:total].copy()
    order = np.empty(m, dtype=np.int64)
    for a in range(m):
        c = which[a]
        order[fill[c]] = members[a]
        fill[c] += 1
    return order, start, dims, lo


@njit(cache=True)
def _candidates(members, reach, margin, x):
    """Pairs of ``members`` closer than ``reach`` plus both particles' margins.

    ``margin[i]`` is how far particle i may move before the lists are rebuilt.
    Returns (first, second, count); count is -1 for a diverged run. Entries
    past ``count`` are scratch space.
    """
    first = np.empty(1024, dtype=np.int64)
    second = np.empty(1024, dtype=np.int64)
    count = 0
    if len(members) < 2 or reach <= 0.0:
        return first, second, count
    widest = 0.0
    for a in range(len(members)):
        if margin[members[a]] > widest:
            widest = margin[members[a]]
    order, start, dims, _ = _cell_list(x, members, reach + 2.0 * widest)
    if dims[0] == 0:
        return first, second, -1
    nx, ny, nz = dims[0], dims[1], dims[2]
    # Coordinates in cell order, so that the inner loop reads contiguous memory.
    total = len(order)
    sx = np.empty((total, 3))
    half = np.empty(total)
    for a in range(total):
        i = order[a]
        sx[a, 0] = x[i, 0]
        sx[a, 1] = x[i, 1]
        sx[a, 2] = x[i, 2]
        half[a] = 0.5 * reach + margin[i]
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                c = (ix * ny + iy) * nz + iz
                lo, hi = start[c], start[c + 1]
                if lo == hi:
                    continue
                # Own cell and the 13 forward neighbours, one run of z cells at a time.
                for ox in range(0, 2):
                    jx = ix + ox
                    if jx >= nx:
                        continue
                    for oy in range(-1, 2):
                        if ox == 0 and oy < 0:
                            continue
                        jy = iy + oy
                        if jy < 0 or jy >= ny:
                            continue
                        same = ox == 0 and oy == 0
                        z0 = iz if same else max(iz - 1, 0)
                        z1 = min(iz + 1, nz - 1)
                        base = (jx * ny + jy) * nz
                        run_lo, run_hi = start[base + z0], start[base + z1 + 1]
                        for a in range(lo, hi):
                            b0 = max(run_lo, a + 1) if same else run_lo
                            if b0 >= run_hi:
                                continue
                            if count + (run_hi - b0) > len(first):
                                size = 2 * len(first) + (run_hi - b0)
                                grown = np.empty(size, dtype=np.int64)
                                grown[:count] = first[:count]
                                first = grown
                                grown = np.empty(size, dtype=np.int64)
                                grown[:count] = second[:count]
                                second = grown
                            ax, ay, az, am = sx[a, 0], sx[a, 1], sx[a, 2], half[a]
                            i = order[a]
                            for b in range(b0, run_hi):
                                d0 = ax - sx[b, 0]
                                d1 = ay - sx[b, 1]
                                d2 = az - sx[b, 2]
                                limit = am + half[b]
                                first[count] = i
                                second[count] = order[b]
                                if d0 * d0 + d1 * d1 + d2 * d2 < limit * limit:
                                    count += 1
    return first, second, count


@njit(cache=True)
def _contact_list(members, reach, margin, x, radii, ekey, nc, rep_eps, sa_eps, sa_cut):
    """Pairs for the soft repulsion and the uniform chromatin well (bonded neighbours left out)."""
    first, second, count = _candidates(members, reach, margin, x)
    kept = 0
    for m in range(count):
        i, j = first[m], second[m]
        gap = ekey[i] - ekey[j]
        if gap == 1 or gap == -1:
            continue
        own = radii[i] + radii[j] if rep_eps != 0.0 else 0.0
        if sa_eps != 0.0 and i < nc and j < nc and sa_cut > own:
            own = sa_cut
        limit = own + margin[i] + margin[j]
        d0 = x[i, 0] - x[j, 0]
        d1 = x[i, 1] - x[j, 1]
        d2 = x[i, 2] - x[j, 2]
        if own > 0.0 and d0 * d0 + d1 * d1 + d2 * d2 < limit * limit:
            first[kept] = i
            second[kept] = j
            kept += 1
    return first, second, (kept if count >= 0 else -1)


@njit(cache=True)
def _fast_contacts(first, second, count, fast_members, fast, members, reach, margin, x,
                   radii, ekey, nc, rep_eps, sa_eps, sa_cut):
    """Append the contact pairs that involve a fast particle to a list of ``count`` pairs.

    Same pairs as _contact_list would keep, restricted to those with at least
    one particle of ``fast_members`` (``fast[i]`` != 0). Returns the arrays and
    the new count (-1 for a diverged run).
    """
    if len(fast_members) == 0 or len(members) < 2 or reach <= 0.0:
        return first, second, count
    widest = 0.0
    for a in range(len(members)):
        if margin[members[a]] > widest:
            widest = margin[members[a]]
    cell = reach + 2.0 * widest
    order, start, dims, lo = _cell_list(x, members, cell)
    if dims[0] == 0:
        return first, second, -1
    nx, ny, nz = dims[0], dims[1], dims[2]
    for a in range(len(fast_members)):
        i = fast_members[a]
        ix = min(int((x[i, 0] - lo[0]) / cell), nx - 1)
        iy = min(int((x[i, 1] - lo[1]) / cell), ny - 1)
        iz = min(int((x[i, 2] - lo[2]) / cell), nz - 1)
        for jx in range(max(ix - 1, 0), min(ix + 2, nx)):
            for jy in range(max(iy - 1, 0), min(iy + 2, ny)):
                base = (jx * ny + jy) * nz
                run_lo, run_hi = start[base + max(iz - 1, 0)], start[base + min(iz + 1, nz - 1) + 1]
                if count + (run_hi - run_lo) > len(first):
                    size = 2 * len(first) + (run_hi - run_lo)
                    grown = np.empty(size, dtype=np.int64)
                    grown[:count] = first[:count]
                    first = grown
                    grown = np.empty(size, dtype=np.int64)
                    grown[:count] = second[:count]
                    second = grown
                for b in range(run_lo, run_hi):
                    j = order[b]
                    if j == i or (fast[j] != 0 and j < i):
                        continue
                    gap = ekey[i] - ekey[j]
                    if gap == 1 or gap == -1:
                        continue
                    own = radii[i] + radii[j] if rep_eps != 0.0 else 0.0
                    if sa_eps != 0.0 and i < nc and j < nc and sa_cut > own:
                        own = sa_cut
                    limit = own + margin[i] + margin[j]
                    d0 = x[i, 0] - x[j, 0]
                    d1 = x[i, 1] - x[j, 1]
                    d2 = x[i, 2] - x[j, 2]
                    if own > 0.0 and d0 * d0 + d1 * d1 + d2 * d2 < limit * limit:
                        first[count] = i
                        second[count] = j
                        count += 1
    return first, second, count


@njit(cache=True)
def _well_list(members, reach, margin, x, slot, fractions, rule_a, rule_b, rule_radius, rule_gap):
    """Pairs of marked beads that some mark well can act on."""
    first, second, count = _candidates(members, reach, margin, x)
    kept = 0
    for m in range(count):
        i, j = first[m], second[m]
        a, b = slot[i], slot[j]
        separation = abs(i - j)
        own = 0.0
        for k in range(len(rule_radius)):
            if separation < rule_gap[k] or rule_radius[k] <= own:
                continue
            if rule_a[k] == rule_b[k]:
                weight = fractions[a, rule_a[k]] * fractions[b, rule_a[k]]
            else:
                weight = (fractions[a, rule_a[k]] * fractions[b, rule_b[k]]
                          + fractions[a, rule_b[k]] * fractions[b, rule_a[k]])
            if weight > 0.0:
                own = rule_radius[k]
        limit = own + margin[i] + margin[j]
        d0 = x[i, 0] - x[j, 0]
        d1 = x[i, 1] - x[j, 1]
        d2 = x[i, 2] - x[j, 2]
        if own > 0.0 and d0 * d0 + d1 * d1 + d2 * d2 < limit * limit:
            first[kept] = i
            second[kept] = j
            kept += 1
    return first, second, (kept if count >= 0 else -1)


@njit(cache=True)
def _rule_curvature(x, members, a, b, same, epsilon, radius, gap, out):
    """Add one mark-well rule's curvature bound per bead to ``out`` (coupled._well_curvature, one rule)."""
    order, start, dims, lo = _cell_list(x, members, radius)
    if dims[0] == 0:
        return False
    limit = radius * radius
    for p in range(len(order)):
        i = order[p]
        ix = min(int((x[i, 0] - lo[0]) / radius), dims[0] - 1)
        iy = min(int((x[i, 1] - lo[1]) / radius), dims[1] - 1)
        iz = min(int((x[i, 2] - lo[2]) / radius), dims[2] - 1)
        for cx in range(max(ix - 1, 0), min(ix + 2, dims[0])):
            for cy in range(max(iy - 1, 0), min(iy + 2, dims[1])):
                for cz in range(max(iz - 1, 0), min(iz + 2, dims[2])):
                    c = (cx * dims[1] + cy) * dims[2] + cz
                    for q in range(start[c], start[c + 1]):
                        j = order[q]
                        if j - i < gap:
                            continue
                        dx = x[i, 0] - x[j, 0]
                        dy = x[i, 1] - x[j, 1]
                        dz = x[i, 2] - x[j, 2]
                        if dx * dx + dy * dy + dz * dz >= limit:
                            continue
                        if same:
                            weight = a[i] * a[j]
                        else:
                            first = a[i] * b[j]
                            second = b[i] * a[j]
                            weight = first + second - first * second
                        if weight > 0.0:
                            curvature = 16 * epsilon * weight / limit
                            out[i] += curvature
                            out[j] += curvature
    return True


def _well_curvature(sim, rules):
    """coupled._well_curvature in compiled code: the same pairs and terms, summed in another order."""
    nc = sim.n_chromatin
    states = state_fractions(sim)
    out = np.zeros(nc)
    for rule in rules:
        a, b = states[rule["a"]], states[rule["b"]]
        beads = np.flatnonzero((a > 0) | (b > 0))
        if beads.size < 2:
            continue
        gap = max(1, int(rule.get("min_separation", 3)))
        if not _rule_curvature(sim.positions, beads, a, b, rule["a"] == rule["b"], float(rule["strength"]),
                               float(rule["radius"]), gap, out):
            return _numpy_well_curvature(sim, rules)
    return out


@njit(cache=True)
def _attraction_list(members, reach, margin, x, att_species, att_molecule, att_eps, att_rc2):
    """Pairs of sticker beads of different molecules with an attraction rule."""
    first, second, count = _candidates(members, reach, margin, x)
    kept = 0
    for m in range(count):
        i, j = first[m], second[m]
        si, sj = att_species[i], att_species[j]
        if att_eps[si, sj] <= 0.0 or att_molecule[i] == att_molecule[j]:
            continue
        limit = math.sqrt(att_rc2[si, sj]) + margin[i] + margin[j]
        d0 = x[i, 0] - x[j, 0]
        d1 = x[i, 1] - x[j, 1]
        d2 = x[i, 2] - x[j, 2]
        if d0 * d0 + d1 * d1 + d2 * d2 < limit * limit:
            first[kept] = i
            second[kept] = j
            kept += 1
    return first, second, (kept if count >= 0 else -1)


@njit(cache=True)
def _forces(x, f, nc, bond_k, bond_length, chain_a, chain_b, chain_k, chain_length, kappa,
            link_a, link_b, link_k, link_rest,
            radii, ekey, rep_eps, sa_eps, sa_sigma, sa_cut,
            slot, fractions, rule_a, rule_b, rule_eps, rule_radius, rule_gap, deepest,
            att_species, att_molecule, att_eps, att_rc2,
            wall_radius, wall_k, nucleus_k, nucleus_center, nucleus_radii,
            body_center, body_scale2, body_affinity,
            tether_bead, tether_k, tether_rest, tether_anchor,
            hold_bead, hold_k, hold_radius, hold_center,
            p0a, p0b, n0, p1a, p1b, n1, p2a, p2b, n2):
    """Every mechanical force of the reference engine, pair terms from the given pair lists.

    Returns a status code.
    """
    n = x.shape[0]
    for i in range(n):
        f[i, 0] = 0.0
        f[i, 1] = 0.0
        f[i, 2] = 0.0
    # Backbone springs U = k/2 (r - L)^2.
    for i in range(nc - 1):
        dx = x[i + 1, 0] - x[i, 0]
        dy = x[i + 1, 1] - x[i, 1]
        dz = x[i + 1, 2] - x[i, 2]
        distance = math.sqrt(dx * dx + dy * dy + dz * dz)
        if distance < 1e-10:
            return BOND_COLLAPSED
        c = bond_k * (distance - bond_length) / distance
        f[i, 0] += c * dx
        f[i, 1] += c * dy
        f[i, 2] += c * dz
        f[i + 1, 0] -= c * dx
        f[i + 1, 1] -= c * dy
        f[i + 1, 2] -= c * dz
    # IDR chain bonds, then reversible links (same law).
    for group in range(2):
        if group == 0:
            pa, pb, pk, pl = chain_a, chain_b, chain_k, chain_length
        else:
            pa, pb, pk, pl = link_a, link_b, link_k, link_rest
        for m in range(len(pa)):
            a, b = pa[m], pb[m]
            dx = x[b, 0] - x[a, 0]
            dy = x[b, 1] - x[a, 1]
            dz = x[b, 2] - x[a, 2]
            distance = math.sqrt(dx * dx + dy * dy + dz * dz)
            if distance < 1e-10:
                return BOND_COLLAPSED
            c = pk[m] * (distance - pl[m]) / distance
            f[a, 0] += c * dx
            f[a, 1] += c * dy
            f[a, 2] += c * dz
            f[b, 0] -= c * dx
            f[b, 1] -= c * dy
            f[b, 2] -= c * dz
    # Bending U = kappa_i (1 - cos theta).
    for i in range(nc - 2):
        stiffness = kappa[i]
        ax = x[i + 1, 0] - x[i, 0]
        ay = x[i + 1, 1] - x[i, 1]
        az = x[i + 1, 2] - x[i, 2]
        bx = x[i + 2, 0] - x[i + 1, 0]
        by = x[i + 2, 1] - x[i + 1, 1]
        bz = x[i + 2, 2] - x[i + 1, 2]
        la = math.sqrt(ax * ax + ay * ay + az * az)
        lb = math.sqrt(bx * bx + by * by + bz * bz)
        if la < 1e-10 or lb < 1e-10:
            return SEGMENT_COLLAPSED
        if stiffness == 0.0:
            continue
        ux, uy, uz = ax / la, ay / la, az / la
        vx, vy, vz = bx / lb, by / lb, bz / lb
        cosine = ux * vx + uy * vy + uz * vz
        gax = -stiffness / la * (vx - cosine * ux)
        gay = -stiffness / la * (vy - cosine * uy)
        gaz = -stiffness / la * (vz - cosine * uz)
        gbx = -stiffness / lb * (ux - cosine * vx)
        gby = -stiffness / lb * (uy - cosine * vy)
        gbz = -stiffness / lb * (uz - cosine * vz)
        f[i, 0] += gax
        f[i, 1] += gay
        f[i, 2] += gaz
        f[i + 1, 0] += gbx - gax
        f[i + 1, 1] += gby - gay
        f[i + 1, 2] += gbz - gaz
        f[i + 2, 0] -= gbx
        f[i + 2, 1] -= gby
        f[i + 2, 2] -= gbz
    # Soft repulsion U = eps/2 (1 - r^2/sigma^2)^2 and the uniform chromatin well
    # U = -eps (1 - u^2)^2, u = clip((r - sigma)/(rc - sigma), 0, 1). Bonded neighbours are not listed.
    sa_cut2 = sa_cut * sa_cut
    sa_width = sa_cut - sa_sigma
    for m in range(n0):
        i = p0a[m]
        j = p0b[m]
        dx = x[i, 0] - x[j, 0]
        dy = x[i, 1] - x[j, 1]
        dz = x[i, 2] - x[j, 2]
        r2 = dx * dx + dy * dy + dz * dz
        sigma = radii[i] + radii[j]
        sigma2 = sigma * sigma
        c = 0.0
        if r2 < sigma2:
            c = 2.0 * rep_eps * (1.0 - r2 / sigma2) / sigma2
        if sa_eps != 0.0 and i < nc and j < nc and r2 < sa_cut2:
            r = math.sqrt(r2)
            u = (r - sa_sigma) / sa_width
            if 0.0 < u < 1.0:
                c -= 4.0 * sa_eps * u * (1.0 - u * u) / sa_width / max(r, 1e-12)
        if c != 0.0:
            f[i, 0] += c * dx
            f[i, 1] += c * dy
            f[i, 2] += c * dz
            f[j, 0] -= c * dx
            f[j, 1] -= c * dy
            f[j, 2] -= c * dz
    # Mark wells U = -eps w (1 - r^2/R^2)^2 between chromatin beads; rules add, or the deepest counts.
    for m in range(n1):
        i = p1a[m]
        j = p1b[m]
        dx = x[i, 0] - x[j, 0]
        dy = x[i, 1] - x[j, 1]
        dz = x[i, 2] - x[j, 2]
        r2 = dx * dx + dy * dy + dz * dz
        a = slot[i]
        b = slot[j]
        separation = abs(i - j)
        c = 0.0
        best = 0.0
        for k in range(len(rule_eps)):
            radius2 = rule_radius[k] * rule_radius[k]
            if r2 >= radius2 or separation < rule_gap[k]:
                continue
            if rule_a[k] == rule_b[k]:
                weight = fractions[a, rule_a[k]] * fractions[b, rule_a[k]]
            else:
                p = fractions[a, rule_a[k]] * fractions[b, rule_b[k]]
                q = fractions[a, rule_b[k]] * fractions[b, rule_a[k]]
                weight = p + q - p * q
            if weight <= 0.0:
                continue
            shape = 1.0 - r2 / radius2
            pair = -4.0 * rule_eps[k] * weight / radius2 * shape
            if deepest:
                well = -rule_eps[k] * weight * shape * shape
                if well < best:
                    best = well
                    c = pair
            else:
                c += pair
        if c != 0.0:
            f[i, 0] += c * dx
            f[i, 1] += c * dy
            f[i, 2] += c * dz
            f[j, 0] -= c * dx
            f[j, 1] -= c * dy
            f[j, 2] -= c * dz
    # Attraction-mode wells with a steep core, between sticker beads of different molecules.
    for m in range(n2):
        i = p2a[m]
        j = p2b[m]
        dx = x[i, 0] - x[j, 0]
        dy = x[i, 1] - x[j, 1]
        dz = x[i, 2] - x[j, 2]
        r2 = dx * dx + dy * dy + dz * dz
        eps = att_eps[att_species[i], att_species[j]]
        rc2 = att_rc2[att_species[i], att_species[j]]
        if r2 >= rc2:
            continue
        sigma = radii[i] + radii[j]
        width = math.sqrt(rc2) - sigma
        r = math.sqrt(r2)
        s = min(max((r - sigma) / width, 0.0), 1.0)
        dudr = 4.0 * eps * (1.0 - s * s) * s / width
        safe = r if r > 0.0 else 1e-12
        if r < sigma and safe > 0.5 * sigma:
            x6 = (sigma / safe) ** 6 / 2.0
            dudr += -24.0 * (2.0 * x6 * x6 - x6) / safe
        c = -dudr / safe
        f[i, 0] += c * dx
        f[i, 1] += c * dy
        f[i, 2] += c * dz
        f[j, 0] -= c * dx
        f[j, 1] -= c * dy
        f[j, 2] -= c * dz
    # One-body terms: soft confinement sphere, ellipsoidal envelope, Gaussian body fields.
    for i in range(n):
        if wall_k > 0.0:
            radial = math.sqrt(x[i, 0] * x[i, 0] + x[i, 1] * x[i, 1] + x[i, 2] * x[i, 2])
            if radial > wall_radius:
                c = wall_k * (radial - wall_radius) / radial
                f[i, 0] -= c * x[i, 0]
                f[i, 1] -= c * x[i, 1]
                f[i, 2] -= c * x[i, 2]
        if nucleus_k > 0.0:
            ux = x[i, 0] - nucleus_center[0]
            uy = x[i, 1] - nucleus_center[1]
            uz = x[i, 2] - nucleus_center[2]
            rho = math.sqrt((ux / nucleus_radii[0]) ** 2 + (uy / nucleus_radii[1]) ** 2 + (uz / nucleus_radii[2]) ** 2)
            if rho > 1.0:
                u2 = ux * ux + uy * uy + uz * uz
                g = 1.0 - 1.0 / rho
                radial_part = nucleus_k * u2 * g / (rho * rho) / rho
                direct = nucleus_k * g * g
                f[i, 0] -= radial_part * ux / (nucleus_radii[0] * nucleus_radii[0]) + direct * ux
                f[i, 1] -= radial_part * uy / (nucleus_radii[1] * nucleus_radii[1]) + direct * uy
                f[i, 2] -= radial_part * uz / (nucleus_radii[2] * nucleus_radii[2]) + direct * uz
        for b in range(len(body_scale2)):
            amplitude = body_affinity[b, i]
            if amplitude == 0.0:
                continue
            dx = x[i, 0] - body_center[b, 0]
            dy = x[i, 1] - body_center[b, 1]
            dz = x[i, 2] - body_center[b, 2]
            potential = -amplitude * math.exp(-0.5 * (dx * dx + dy * dy + dz * dz) / body_scale2[b])
            f[i, 0] += potential * dx / body_scale2[b]
            f[i, 1] += potential * dy / body_scale2[b]
            f[i, 2] += potential * dz / body_scale2[b]
    # Tether springs to fixed anchor points.
    for m in range(len(tether_bead)):
        i = tether_bead[m]
        dx = x[i, 0] - tether_anchor[m, 0]
        dy = x[i, 1] - tether_anchor[m, 1]
        dz = x[i, 2] - tether_anchor[m, 2]
        distance = math.sqrt(dx * dx + dy * dy + dz * dz)
        if distance < 1e-12:
            continue
        c = -tether_k[m] * (distance - tether_rest[m]) / distance
        f[i, 0] += c * dx
        f[i, 1] += c * dy
        f[i, 2] += c * dz
    # Holds: no force within the radius, a spring back towards that sphere beyond it.
    for m in range(len(hold_bead)):
        i = hold_bead[m]
        dx = x[i, 0] - hold_center[m, 0]
        dy = x[i, 1] - hold_center[m, 1]
        dz = x[i, 2] - hold_center[m, 2]
        distance = math.sqrt(dx * dx + dy * dy + dz * dz)
        if distance <= hold_radius[m]:
            continue
        c = -hold_k[m] * (distance - hold_radius[m]) / distance
        f[i, 0] += c * dx
        f[i, 1] += c * dy
        f[i, 2] += c * dz
    return OK


@njit(cache=True)
def _run(substeps, h, rng, x, f, diffusion, margin, counters, origin, recent, stale,
         p0a, p0b, p1a, p1b, p2a, p2b,
         live_members, slow_members, fast_members, fast,
         pair_reach, sticky, rule_reach, att_members, att_reach,
         nc, bond_k, bond_length, chain_a, chain_b, chain_k, chain_length, kappa,
         link_a, link_b, link_k, link_rest,
         radii, ekey, rep_eps, sa_eps, sa_sigma, sa_cut,
         slot, fractions, rule_a, rule_b, rule_eps, rule_radius, rule_gap, deepest,
         att_species, att_molecule, att_eps, att_rc2,
         wall_radius, wall_k, nucleus_k, nucleus_center, nucleus_radii,
         body_center, body_scale2, body_affinity,
         tether_bead, tether_k, tether_rest, tether_anchor,
            hold_bead, hold_k, hold_radius, hold_center):
    """``substeps`` Euler-Maruyama updates x += D F h + sqrt(2 D h) N(0, 1), in place.

    Pair lists hold every pair within its interaction range plus both
    particles' margins, so no interacting pair is ever missing while every
    particle stays within its margin of the positions the list was built at.
    There are two such sets of positions. ``origin`` serves the pairs of slow
    particles (contact pairs among ``slow_members``, and the mark wells);
    ``recent`` serves the pairs that involve a fast particle (the other
    contact pairs, stored after the slow ones, and the attraction wells).
    A slow particle leaving its margin of ``origin`` rebuilds everything; any
    particle leaving its margin of ``recent`` rebuilds only the second group,
    which is cheap. With no fast particles the two coincide.

    The lists survive between calls. ``stale[0..2]`` ask for the contact, well
    and attraction lists to be rebuilt at the same positions (a reaction step
    changed their members), ``stale[3]`` for a full rebuild at the current
    positions and ``stale[4]`` for a rebuild of the fast group. ``counters``:
    [0] full rebuilds, [1] slow contact pairs, [2] contact pairs, [3] well
    pairs, [4] attraction pairs, [5] rebuilds of the fast group.

    Returns (status, p0a, p0b, p1a, p1b, p2a, p2b).
    """
    n = x.shape[0]
    amplitude = np.sqrt(2.0 * diffusion * h)
    n0s, n0, n1, n2 = counters[1], counters[2], counters[3], counters[4]
    rebuild = stale[3] != 0
    refresh = stale[4] != 0
    # A reaction step can place a particle elsewhere (leaving or entering a pool).
    for i in range(n):
        m0 = x[i, 0] - recent[i, 0]
        m1 = x[i, 1] - recent[i, 1]
        m2 = x[i, 2] - recent[i, 2]
        if not (m0 * m0 + m1 * m1 + m2 * m2 <= margin[i] * margin[i]):
            refresh = True
        if fast[i] == 0:
            m0 = x[i, 0] - origin[i, 0]
            m1 = x[i, 1] - origin[i, 1]
            m2 = x[i, 2] - origin[i, 2]
            if not (m0 * m0 + m1 * m1 + m2 * m2 <= margin[i] * margin[i]):
                rebuild = True
    status = OK
    for _ in range(substeps):
        if rebuild:
            origin[:, :] = x
            stale[0] = stale[1] = 1
            stale[3] = 0
            counters[0] += 1
            rebuild = False
            refresh = True
        if refresh:
            recent[:, :] = x
            if stale[0] == 0:
                stale[0] = 2                      # only the fast part of the contact list
            stale[2] = 1
            stale[4] = 0
            counters[5] += 1
            refresh = False
        if stale[0] != 0:
            if stale[0] == 1:
                p0a, p0b, n0s = _contact_list(slow_members, pair_reach, margin, origin, radii, ekey, nc, rep_eps,
                                              sa_eps, sa_cut)
            n0 = n0s
            if n0 >= 0:
                p0a, p0b, n0 = _fast_contacts(p0a, p0b, n0, fast_members, fast, live_members, pair_reach, margin,
                                              recent, radii, ekey, nc, rep_eps, sa_eps, sa_cut)
            stale[0] = 0
        if stale[1] != 0:
            p1a, p1b, n1 = _well_list(sticky, rule_reach, margin, origin, slot, fractions, rule_a, rule_b,
                                      rule_radius, rule_gap)
            stale[1] = 0
        if stale[2] != 0:
            p2a, p2b, n2 = _attraction_list(att_members, att_reach, margin, recent, att_species, att_molecule,
                                            att_eps, att_rc2)
            stale[2] = 0
        if n0 < 0 or n1 < 0 or n2 < 0:
            status = UNSTABLE
            break
        status = _forces(x, f, nc, bond_k, bond_length, chain_a, chain_b, chain_k, chain_length, kappa,
                         link_a, link_b, link_k, link_rest,
                         radii, ekey, rep_eps, sa_eps, sa_sigma, sa_cut,
                         slot, fractions, rule_a, rule_b, rule_eps, rule_radius, rule_gap, deepest,
                         att_species, att_molecule, att_eps, att_rc2,
                         wall_radius, wall_k, nucleus_k, nucleus_center, nucleus_radii,
                         body_center, body_scale2, body_affinity,
                         tether_bead, tether_k, tether_rest, tether_anchor,
            hold_bead, hold_k, hold_radius, hold_center,
                         p0a, p0b, n0, p1a, p1b, n1, p2a, p2b, n2)
        if status != OK:
            break
        noise = rng.standard_normal(3 * n)
        total = 0.0
        for i in range(n):
            d = diffusion[i] * h
            x[i, 0] += d * f[i, 0] + amplitude[i] * noise[3 * i]
            x[i, 1] += d * f[i, 1] + amplitude[i] * noise[3 * i + 1]
            x[i, 2] += d * f[i, 2] + amplitude[i] * noise[3 * i + 2]
            total += x[i, 0] + x[i, 1] + x[i, 2]
            m0 = x[i, 0] - recent[i, 0]
            m1 = x[i, 1] - recent[i, 1]
            m2 = x[i, 2] - recent[i, 2]
            if m0 * m0 + m1 * m1 + m2 * m2 > margin[i] * margin[i]:
                refresh = True
            if fast[i] == 0:
                m0 = x[i, 0] - origin[i, 0]
                m1 = x[i, 1] - origin[i, 1]
                m2 = x[i, 2] - origin[i, 2]
                if m0 * m0 + m1 * m1 + m2 * m2 > margin[i] * margin[i]:
                    rebuild = True
        if not math.isfinite(total):
            status = UNSTABLE
            break
    if rebuild:
        stale[3] = 1
    if refresh:
        stale[4] = 1
    counters[1], counters[2], counters[3], counters[4] = max(n0s, 0), max(n0, 0), max(n1, 0), max(n2, 0)
    return status, p0a, p0b, p1a, p1b, p2a, p2b


@njit(cache=True)
def _forces_now(x, f, margin, live_members, pair_reach, sticky, rule_reach, att_members, att_reach,
                nc, bond_k, bond_length, chain_a, chain_b, chain_k, chain_length, kappa,
                link_a, link_b, link_k, link_rest,
                radii, ekey, rep_eps, sa_eps, sa_sigma, sa_cut,
                slot, fractions, rule_a, rule_b, rule_eps, rule_radius, rule_gap, deepest,
                att_species, att_molecule, att_eps, att_rc2,
                wall_radius, wall_k, nucleus_k, nucleus_center, nucleus_radii,
                body_center, body_scale2, body_affinity,
                tether_bead, tether_k, tether_rest, tether_anchor,
            hold_bead, hold_k, hold_radius, hold_center):
    """Forces at the present positions with freshly built pair lists (for checks)."""
    p0a, p0b, n0 = _contact_list(live_members, pair_reach, margin, x, radii, ekey, nc, rep_eps, sa_eps, sa_cut)
    p1a, p1b, n1 = _well_list(sticky, rule_reach, margin, x, slot, fractions, rule_a, rule_b, rule_radius, rule_gap)
    p2a, p2b, n2 = _attraction_list(att_members, att_reach, margin, x, att_species, att_molecule, att_eps, att_rc2)
    if n0 < 0 or n1 < 0 or n2 < 0:
        return UNSTABLE
    return _forces(x, f, nc, bond_k, bond_length, chain_a, chain_b, chain_k, chain_length, kappa,
                   link_a, link_b, link_k, link_rest,
                   radii, ekey, rep_eps, sa_eps, sa_sigma, sa_cut,
                   slot, fractions, rule_a, rule_b, rule_eps, rule_radius, rule_gap, deepest,
                   att_species, att_molecule, att_eps, att_rc2,
                   wall_radius, wall_k, nucleus_k, nucleus_center, nucleus_radii,
                   body_center, body_scale2, body_affinity,
                   tether_bead, tether_k, tether_rest, tether_anchor,
            hold_bead, hold_k, hold_radius, hold_center,
                   p0a, p0b, n0, p1a, p1b, n1, p2a, p2b, n2)


def _integers(values):
    return np.ascontiguousarray(values, dtype=np.int64)


def _floats(values):
    return np.ascontiguousarray(values, dtype=np.float64)


class CompiledSimulation(BlockSimulation):
    """Reference chemistry in Python, all mechanics in one compiled CPU loop.

    ``reaction_interval`` is the number of mechanics steps between reaction
    steps (default: ``coupled.suggest_reaction_interval``). ``noise_seed``
    seeds the Gaussian noise only (default: the model seed); the initial state
    and the reaction stream follow the model seed.

    ``reference_stream=True`` is for verification: the motion noise is drawn from
    the model's own generator in the reference engine's order. With
    ``reaction_interval=1`` the run then follows ``Simulation`` with the same seed
    step for step, to rounding, until rounding first changes a discrete decision
    (``tools/fast_engine/shadow.py``).
    """

    engine_name = "compiled"
    margin_scale = 12.0     # pair-list margin in units of a particle's one-substep thermal displacement
    margin_cap = 0.5        # and its upper limit, in length units
    fast_ratio = 1.5        # a protein particle is "fast" when its margin exceeds this multiple of the smallest
    fast_share = 0.3        # no separate fast class when it would hold more than this share of the particles

    def __init__(self, config, *, reaction_interval=None, noise_seed=None, reference_stream=False, _state=None):
        from .engine import Simulation

        if NUMBA_ERROR is not None:
            raise BackendUnavailableError(
                "The compiled engine requires numba (pip install -r requirements-fast.txt). "
                f"Import failed: {NUMBA_ERROR}")
        sim = Simulation(config) if _state is None else _state["sim"]
        self._init_block(sim, reaction_interval, _state)
        if _state is None:
            seed = int(sim.config.get("seed", 0)) if noise_seed is None else int(noise_seed)
            self._noise = sim.rng if reference_stream else np.random.default_rng([abs(seed), 0x6E6F697365])
            self.substeps = fast_substeps(sim, _well_curvature)
        else:
            self._noise = _state["noise"]
            self.substeps = int(_state["substeps"])
        sim.last_substeps = self.substeps
        self._static = self._static_arrays()
        self._dynamic = self._dynamic_arrays()
        self._force = np.zeros_like(sim.positions)
        self._counters = np.zeros(6, dtype=np.int64)        # see _run
        # Pair lists persist between calls. They are a function of the positions at the last
        # builds (``_origin``, ``_recent``) and of the current list members, so a restart that
        # keeps those two arrays rebuilds exactly the same lists.
        self._lists = tuple(np.empty(0, dtype=np.int64) for _ in range(6))
        self._stale = np.ones(5, dtype=np.int64)
        self._origin = np.array(sim.positions, dtype=float)
        self._recent = np.array(sim.positions, dtype=float)
        if _state is not None and _state.get("origin") is not None:
            self._origin = np.array(_state["origin"], dtype=float)
            self._recent = np.array(_state["recent"], dtype=float)
            self._stale[3:5] = _state["rebuild"]
        self._list_key = self._list_members()
        sim.engine = self.engine_name
        import numba
        sim.backend_metadata = {
            "requested_platform": "compiled", "platform": "compiled (numba, one CPU thread)",
            "precision": "float64", "numba": numba.__version__,
            "integration_substeps": self.substeps, "reaction_interval_steps": self.reaction_interval,
            "capabilities": {"integration": "compiled CPU loop", "mechanical_forces": "compiled CPU loop",
                             "reactions": f"Python, every {self.reaction_interval} steps",
                             "rna_diffusion": "Python, in the reaction step",
                             "native_gpu_forces": False, "physical_time_calibrated": False}}
        note = (f"Compiled engine: all forces and integration in one compiled CPU loop; reactions every "
                f"{self.reaction_interval} step(s) with hazards frozen over that interval. "
                "Statistically equivalent to the NumPy engine, not trajectory-identical. Reduced units.")
        if note not in sim.warnings:
            sim.warnings.append(note)

    # ------------------------------------------------------------------ arrays for the kernel
    def _static_arrays(self):
        """Arrays that no reaction changes."""
        sim = self._sim
        n, nc = len(sim.positions), sim.n_chromatin
        from .coupled import exclusion_keys
        chain = sim.idr_bonds
        rules = [r for r in sim.chrom.get("state_interactions", []) if float(r["strength"]) > 0]
        names = sorted({r["a"] for r in rules} | {r["b"] for r in rules})
        attraction = sim._attraction
        well = sim.self_attraction
        eps = float(sim.chrom.get("repulsion", 0))
        pair_cell = 0.0
        if eps:
            pair_cell = 2 * float(np.max(sim.radii))
        if well is not None:
            pair_cell = max(pair_cell, float(well["cutoff"]))
        species = np.zeros(n, dtype=np.int64)
        molecule = np.full(n, -1, dtype=np.int64)
        if attraction is not None:
            species[:] = np.maximum(attraction["species"], 0)
            molecule[:] = attraction["molecule"]
        bodies = sim.bodies
        return {
            "nc": nc, "bond_k": float(sim.chrom["bond_k"]), "bond_length": float(sim.bond_length),
            "chain_a": _integers([b[0] for b in chain]), "chain_b": _integers([b[1] for b in chain]),
            "chain_k": _floats([b[2] for b in chain]), "chain_length": _floats([b[3] for b in chain]),
            "radii": _floats(sim.radii), "ekey": _integers(np.rint(exclusion_keys(sim))),
            "pair_cell": float(pair_cell), "rep_eps": eps,
            "sa_eps": float(well["eps"]) if well is not None else 0.0,
            "sa_sigma": float(well["sigma"]) if well is not None else 1.0,
            "sa_cut": float(well["cutoff"]) if well is not None else 1.0,
            "state_names": names,
            "rule_a": _integers([names.index(r["a"]) for r in rules]),
            "rule_b": _integers([names.index(r["b"]) for r in rules]),
            "rule_eps": _floats([r["strength"] for r in rules]),
            "rule_radius": _floats([r["radius"] for r in rules]),
            "rule_gap": _integers([r.get("min_separation", 3) for r in rules]),
            "deepest": bool(rules) and sim.chrom.get("state_interaction_combination", "deepest") != "sum",
            "rule_cell": float(max(r["radius"] for r in rules)) if rules else 0.0,
            "att_particles": (_integers(attraction["particles"]) if attraction is not None
                              else np.empty(0, dtype=np.int64)),
            "att_species": species, "att_molecule": molecule,
            "att_eps": _floats(attraction["eps"]) if attraction is not None else np.zeros((1, 1)),
            "att_rc2": _floats(attraction["rc2"]) if attraction is not None else np.ones((1, 1)),
            "att_cell": float(attraction["cutoff"]) if attraction is not None else 0.0,
            "wall_radius": float(sim.radius), "wall_k": float(sim.confinement_stiffness),
            "hold_bead": _integers([h["bead"] for h in sim.holds]),
            "hold_k": _floats([h["stiffness"] for h in sim.holds]),
            "hold_radius": _floats([h["radius"] for h in sim.holds]),
            "hold_center": _floats([h["center"] for h in sim.holds]).reshape(len(sim.holds), 3),
            "nucleus_k": float(sim.nucleus.stiffness) if sim.nucleus is not None else 0.0,
            "nucleus_center": _floats(sim.nucleus.center if sim.nucleus is not None else np.zeros(3)),
            "nucleus_radii": _floats(sim.nucleus.radii if sim.nucleus is not None else np.ones(3)),
            "body_center": _floats([b["center"] for b in bodies]).reshape(len(bodies), 3),
            "body_scale2": _floats([float(b["radius"]) ** 2 for b in bodies]),
            "body_affinity": _floats(sim._body_affinities).reshape(len(bodies), n),
        }

    def _dynamic_arrays(self):
        """Arrays a reaction step can change: links, mark weights, parked particles, stiffness, tethers."""
        sim, static = self._sim, self._static
        n, nc = len(sim.positions), sim.n_chromatin
        pairs, stiffness, rest = link_pairs(sim)
        live = ~sim.pooled
        slot = np.zeros(n, dtype=np.int64)
        sticky = np.empty(0, dtype=np.int64)
        fractions = np.zeros((1, 1))
        names = static["state_names"]
        if names:
            weights = state_fractions(sim)
            table = np.column_stack([weights[name] for name in names])
            sticky = np.flatnonzero(np.any(table > 0, axis=1)).astype(np.int64)
            fractions = np.ascontiguousarray(table[sticky]) if sticky.size else np.zeros((1, len(names)))
            slot[sticky] = np.arange(sticky.size)
        attraction = static["att_particles"]
        tethers = sim.tethers if sim.nucleus is not None else []
        specs = sim.tether_specs
        return {
            "diffusion": _floats(sim.diffusion),
            "kappa": _floats(sim.local_persistence()[1:-1] / sim.bond_length) if nc >= 3 else np.empty(0),
            "link_a": _integers(pairs[:, 0]), "link_b": _integers(pairs[:, 1]),
            "link_k": _floats(stiffness), "link_rest": _floats(rest),
            "live_members": np.flatnonzero(live).astype(np.int64),
            "sticky": sticky, "slot": slot, "fractions": fractions,
            "att_members": _integers(attraction[live[attraction]]) if attraction.size else attraction,
            "tether_bead": _integers([t["bead"] for t in tethers]),
            "tether_k": _floats([float(specs[t["tether"]].get("spring_k", 2.0)) for t in tethers]),
            "tether_rest": _floats([float(specs[t["tether"]].get("rest_length", 0.5)) for t in tethers]),
            "tether_anchor": _floats([t["anchor"] for t in tethers]).reshape(len(tethers), 3),
        }

    def _list_arguments(self):
        s, d = self._static, self._dynamic
        return (d["live_members"], *self._classes, s["pair_cell"], d["sticky"], s["rule_cell"], d["att_members"],
                s["att_cell"])

    def _force_arguments(self):
        s, d = self._static, self._dynamic
        return (s["nc"], s["bond_k"], s["bond_length"], s["chain_a"], s["chain_b"], s["chain_k"], s["chain_length"],
                d["kappa"], d["link_a"], d["link_b"], d["link_k"], d["link_rest"],
                s["radii"], s["ekey"], s["rep_eps"], s["sa_eps"], s["sa_sigma"], s["sa_cut"],
                d["slot"], d["fractions"], s["rule_a"], s["rule_b"], s["rule_eps"],
                s["rule_radius"], s["rule_gap"], s["deepest"],
                s["att_species"], s["att_molecule"], s["att_eps"], s["att_rc2"],
                s["wall_radius"], s["wall_k"], s["nucleus_k"], s["nucleus_center"], s["nucleus_radii"],
                s["body_center"], s["body_scale2"], s["body_affinity"],
                d["tether_bead"], d["tether_k"], d["tether_rest"], d["tether_anchor"],
                s["hold_bead"], s["hold_k"], s["hold_radius"], s["hold_center"])

    def _margins(self):
        """How far each particle may move before the pair lists are rebuilt.

        Proportional to the particle's thermal step, so slow and fast particles
        ask for a rebuild about equally often; capped so that the search cells
        stay small. The choice affects speed only: a rebuild is forced whenever
        any particle exceeds its margin.
        """
        h = self._sim.dt / self.substeps
        return np.minimum(self.margin_cap, self.margin_scale * np.sqrt(2.0 * self._dynamic["diffusion"] * h))

    # ------------------------------------------------------------------ block interface
    def _list_members(self):
        """What each pair list was built for; a list is rebuilt when its entry changes."""
        d = self._dynamic
        margin = self._margins()
        live = d["live_members"]
        # Fast class: live protein particles whose margin is well above the slowest particle's.
        # It only decides which pairs are rebuilt together, never which pairs interact.
        fast = np.zeros(len(margin), dtype=np.int64)
        if live.size:
            fast[live] = (margin[live] > self.fast_ratio * margin[live].min()) & (live >= self._static["nc"])
            if fast.sum() > self.fast_share * live.size:
                fast[:] = 0
        self._classes = (live[fast[live] == 0], live[fast[live] != 0], fast)
        return ((live, fast, margin), (d["sticky"], d["fractions"] > 0, margin), (d["att_members"], margin))

    def _advance(self, steps):
        sim = self._sim
        result = _run(int(steps) * self.substeps, sim.dt / self.substeps, self._noise, sim.positions, self._force,
                      self._dynamic["diffusion"], self._list_key[0][-1], self._counters, self._origin,
                      self._recent, self._stale, *self._lists, *self._list_arguments(), *self._force_arguments())
        self._lists = result[1:]
        if result[0] != OK:
            raise FloatingPointError(MESSAGES[result[0]])

    def _pull(self):
        self._sim.validate_positions()

    def _push(self):
        self._dynamic = self._dynamic_arrays()
        self.substeps = fast_substeps(self._sim, _well_curvature)
        self._sim.last_substeps = self.substeps
        key = self._list_members()
        for index, (old, new) in enumerate(zip(self._list_key, key)):
            if len(old) != len(new) or not all(np.array_equal(a, b) for a, b in zip(old, new)):
                self._stale[index] = 1
        self._list_key = key

    def resync(self):
        """Take over the reference state again after it was edited directly."""
        self._push()
        self._stale[:] = 1

    def kernel_forces(self):
        """Forces evaluated by the compiled kernel at the current positions (for checks)."""
        force = np.zeros_like(self._sim.positions)
        s, d = self._static, self._dynamic
        status = _forces_now(self._sim.positions, force, self._margins(), d["live_members"], s["pair_cell"],
                             d["sticky"], s["rule_cell"], d["att_members"], s["att_cell"], *self._force_arguments())
        if status != OK:
            raise FloatingPointError(MESSAGES[status])
        return force

    # ------------------------------------------------------------------ restart
    def checkpoint_state(self):
        """Everything needed to continue this run exactly."""
        return {**self._block_state(), "sim": self._sim, "noise": self._noise,
                "origin": self._origin, "recent": self._recent, "rebuild": self._stale[3:5].copy()}

    @classmethod
    def from_checkpoint_state(cls, state):
        return cls(state["sim"].config, _state=state)
