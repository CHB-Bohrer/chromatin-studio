"""Read-only topology diagnostics: strand crossings and territory intermixing.

The chromatin chain is a string of beads joined by bonds. With a bounded
soft-core repulsion two bonds can pass through each other, which a real fibre
can only do with the help of topoisomerase II. Nothing in the engine forbids
or counts such events, so this module counts them from coordinates:

``crossing_events(before, after)`` compares two consecutive configurations of
the same chain and returns every pair of non-adjacent bonds that passed
through each other in between. Each bond pair is followed along the straight
line between its two configurations; the bonds cross when their four end
points become coplanar *and*, at that instant, the two bonds intersect inside
their own lengths. The test is exact for straight-line motion and is meant
for configurations one (or a few) integration steps apart, where a bead moves
by a few percent of its diameter.

``CrossingCounter`` accumulates events over a run, by genomic separation.

``intermixing_index`` measures how much consecutive genomic blocks share
space: the fraction of spatial contacts that join beads of different blocks,
divided by the same fraction for a random assignment of beads to blocks.
0 means fully separate territories; 1 means fully mixed.

Everything here reads coordinates only. Nothing mutates a simulation or draws
from its random stream.
"""

import math

import numpy as np
from scipy.spatial import cKDTree

__all__ = ["crossing_events", "CrossingCounter", "intermixing_index", "crossing_barrier_estimate"]


def _triple(p0, p1, q0, q1):
    """Signed volume of the tetrahedron (p0, p1, q0, q1), row-wise."""
    return np.einsum("ij,ij->i", p1 - p0, np.cross(q0 - p0, q1 - p0))


def _coplanar_time(a, b, steps=40):
    """Root in [0, 1] of the triple product along straight-line motion.

    ``a`` and ``b`` hold (p0, p1, q0, q1) before and after. The triple product
    is a cubic in the interpolation time; rows are assumed to change sign once
    (the caller selects them), so bisection converges on that root.
    """
    low = np.zeros(len(a[0]))
    high = np.ones(len(a[0]))
    f_low = _triple(*a)
    for _ in range(steps):
        mid = 0.5 * (low + high)
        points = [x + mid[:, None] * (y - x) for x, y in zip(a, b)]
        f_mid = _triple(*points)
        same = np.sign(f_mid) == np.sign(f_low)
        low = np.where(same, mid, low)
        f_low = np.where(same, f_mid, f_low)
        high = np.where(same, high, mid)
    return 0.5 * (low + high)


def crossing_events(before, after, *, min_separation=2, search_radius=None):
    """Bond pairs of one chain that passed through each other between two configurations.

    ``before`` and ``after`` are (N, 3) coordinates of the same chain; bond
    ``k`` joins beads ``k`` and ``k + 1``. Bonds closer than ``min_separation``
    along the chain are skipped (2 = bonds that do not share a bead).
    ``search_radius`` limits the candidate pairs by bond-midpoint distance in
    the ``before`` configuration; by default it is the longest bond plus four
    times the largest bead displacement, which cannot miss a crossing under
    straight-line motion.

    Returns ``{"pairs": (M, 2) bond indices, "sign": (M,) +1/-1, "time": (M,)
    fraction of the interval, "candidates": number of pairs examined}``. The
    sign is the handedness change of the bond pair, so a strand that passes
    through and comes back contributes +1 and -1.
    """
    before = np.asarray(before, dtype=float)
    after = np.asarray(after, dtype=float)
    if before.shape != after.shape or before.ndim != 2 or before.shape[1] != 3:
        raise ValueError("before and after must both be (N, 3) coordinate arrays of the same chain.")
    empty = {"pairs": np.empty((0, 2), dtype=int), "sign": np.empty(0, dtype=int),
             "time": np.empty(0), "candidates": 0}
    if len(before) < 4:
        return empty
    start0, end0 = before[:-1], before[1:]
    start1, end1 = after[:-1], after[1:]
    if search_radius is None:
        longest = float(np.max(np.linalg.norm(end0 - start0, axis=1)))
        longest = max(longest, float(np.max(np.linalg.norm(end1 - start1, axis=1))))
        moved = float(np.max(np.linalg.norm(after - before, axis=1)))
        search_radius = longest + 4.0 * moved
    midpoints = 0.5 * (start0 + end0)
    pairs = cKDTree(midpoints).query_pairs(float(search_radius), output_type="ndarray")
    if not pairs.size:
        return empty
    pairs = pairs[np.abs(pairs[:, 1] - pairs[:, 0]) >= int(min_separation)]
    if not pairs.size:
        return empty
    i, j = pairs[:, 0], pairs[:, 1]
    a = (start0[i], end0[i], start0[j], end0[j])
    b = (start1[i], end1[i], start1[j], end1[j])
    f0, f1 = _triple(*a), _triple(*b)
    flipped = (f0 * f1) < 0
    result = dict(empty, candidates=int(len(pairs)))
    if not np.any(flipped):
        return result
    pairs, f0 = pairs[flipped], f0[flipped]
    a = tuple(x[flipped] for x in a)
    b = tuple(x[flipped] for x in b)
    tau = _coplanar_time(a, b)
    p0, p1, q0, q1 = (x + tau[:, None] * (y - x) for x, y in zip(a, b))
    # At the coplanar instant the two lines meet (unless parallel). Solve
    # p0 + s (p1 - p0) = q0 + t (q1 - q0) in the least-squares sense and keep
    # the events where the meeting point lies inside both bonds.
    u, v, w = p1 - p0, q1 - q0, q0 - p0
    uu = np.einsum("ij,ij->i", u, u)
    vv = np.einsum("ij,ij->i", v, v)
    uv = np.einsum("ij,ij->i", u, v)
    uw = np.einsum("ij,ij->i", u, w)
    vw = np.einsum("ij,ij->i", v, w)
    determinant = uu * vv - uv * uv
    safe = np.where(determinant > 1e-14, determinant, 1.0)
    s = (uw * vv - vw * uv) / safe
    t = (uw * uv - vw * uu) / safe
    gap = np.linalg.norm(w - s[:, None] * u + t[:, None] * v, axis=1)
    scale = np.sqrt(np.maximum(uu, vv))
    crossed = (determinant > 1e-14) & (s > 0) & (s < 1) & (t > 0) & (t < 1) & (gap < 1e-6 * scale + 1e-9)
    result.update(pairs=pairs[crossed].astype(int), sign=np.where(f0[crossed] < 0, 1, -1).astype(int),
                  time=tau[crossed])
    return result


class CrossingCounter:
    """Accumulate strand crossings of one chain over a run.

    Call ``update(positions)`` after every integration step (or every few
    steps; state ``steps_between`` so the rate stays interpretable). Counts
    are kept by genomic separation of the two bonds in logarithmic classes.
    """

    def __init__(self, n_beads, *, min_separation=2, edges=None, distal=10):
        self.n_beads = int(n_beads)
        self.min_separation = int(min_separation)
        self.distal = int(distal)
        self.distal_events = 0
        if edges is None:
            top = max(4, self.n_beads)
            edges = sorted({int(round(v)) for v in np.geomspace(self.min_separation, top, 13)})
        self.edges = np.asarray(edges, dtype=float)
        self.by_separation = np.zeros(len(self.edges) - 1, dtype=np.int64)
        self.events = 0
        self.net = 0
        self.intervals = 0
        self.candidates = 0
        self._previous = None
        self._net = {}

    def update(self, positions):
        current = np.array(positions[:self.n_beads], dtype=float)
        if self._previous is not None:
            found = crossing_events(self._previous, current, min_separation=self.min_separation)
            count = len(found["pairs"])
            self.events += count
            self.net += int(found["sign"].sum())
            self.candidates += found["candidates"]
            if count:
                separation = np.abs(found["pairs"][:, 1] - found["pairs"][:, 0])
                self.by_separation += np.histogram(separation, bins=self.edges)[0]
                self.distal_events += int(np.count_nonzero(separation >= self.distal))
                for (first, second), sign in zip(found["pairs"].tolist(), found["sign"].tolist()):
                    key = first * self.n_beads + second
                    self._net[key] = self._net.get(key, 0) + sign
            self.intervals += 1
        self._previous = current

    def reset_reference(self):
        """Forget the stored configuration (after a jump that is not dynamics)."""
        self._previous = None

    def summary(self, interval_time):
        """Counts and rates; ``interval_time`` is the model time between updates.

        ``pairs_left_crossed`` counts bond pairs whose crossings did not cancel
        within the counted interval (a strand that went through and stayed
        through); ``distal_*`` restrict to bonds at least ``distal`` beads
        apart along the chain, leaving out the chain folding through itself
        locally.
        """
        elapsed = self.intervals * float(interval_time)
        bonds = max(1, self.n_beads - 1)
        left = [key for key, net in self._net.items() if net != 0]
        far = lambda key: abs(key % self.n_beads - key // self.n_beads) >= self.distal
        return {"events": int(self.events), "net_signed": int(self.net), "intervals": int(self.intervals),
                "pairs_crossed": len(self._net), "pairs_left_crossed": len(left),
                "distal_separation": self.distal, "distal_events": int(self.distal_events),
                "distal_rate_per_bond_per_time": self.distal_events / (bonds * elapsed) if elapsed > 0 else None,
                "distal_pairs_left_crossed": int(sum(1 for key in left if far(key))),
                "elapsed_time": elapsed, "bonds": bonds,
                "rate_per_bond_per_time": self.events / (bonds * elapsed) if elapsed > 0 else None,
                "candidate_pairs_per_interval": self.candidates / self.intervals if self.intervals else None,
                "separation_edges": self.edges.tolist(), "events_by_separation": self.by_separation.tolist()}


def intermixing_index(positions, block_size, *, radius=1.5, min_separation=3):
    """How much consecutive genomic blocks of ``block_size`` beads share space.

    Contacts are bead pairs closer than ``radius`` and at least
    ``min_separation`` apart along the chain. The index is the fraction of
    contacts joining different blocks divided by the fraction expected if the
    same contacts joined beads at random, (1 - 1/blocks) for equal blocks.
    Returns ``{"index", "inter_fraction", "contacts", "blocks"}``; the index is
    None when there are no contacts or fewer than two blocks.
    """
    positions = np.asarray(positions, dtype=float)
    n = len(positions)
    blocks = int(math.ceil(n / int(block_size)))
    result = {"index": None, "inter_fraction": None, "contacts": 0, "blocks": blocks}
    if blocks < 2 or n < 2:
        return result
    pairs = cKDTree(positions).query_pairs(float(radius), output_type="ndarray")
    if pairs.size:
        pairs = pairs[np.abs(pairs[:, 1] - pairs[:, 0]) >= int(min_separation)]
    if not pairs.size:
        return result
    label = np.arange(n) // int(block_size)
    inter = float(np.mean(label[pairs[:, 0]] != label[pairs[:, 1]]))
    sizes = np.bincount(label, minlength=blocks).astype(float)
    expected = 1.0 - float(np.sum(sizes * (sizes - 1))) / (n * (n - 1.0))
    result.update(index=inter / expected if expected > 0 else None, inter_fraction=inter, contacts=int(len(pairs)))
    return result


def crossing_barrier_estimate(repulsion, bond_k, bond_length=1.0, bead_diameter=None):
    """Lowest energy (kT) of two perpendicular bonds passing through each other at their midpoints.

    The engine's soft core is U = repulsion/2 (1 - r^2/sigma^2)^2 for r < sigma.
    When two bonds of length L cross at their midpoints at right angles, the
    four bead pairs sit at distance L/sqrt(2); stretching both bonds by x
    lowers the overlap at the cost of 2 x (bond_k/2) x^2. The estimate
    minimizes the sum over x. It is a geometric estimate of the barrier for
    the easiest symmetric path, not a rate theory.
    """
    sigma = float(bond_length if bead_diameter is None else bead_diameter)
    best = math.inf
    for k in range(0, 2001):
        stretch = 0.001 * k * bond_length
        length = bond_length + stretch
        r = length / math.sqrt(2.0)
        overlap = 0.5 * repulsion * (1 - (r / sigma) ** 2) ** 2 if r < sigma else 0.0
        energy = 4 * overlap + 2 * 0.5 * bond_k * stretch ** 2
        best = min(best, energy)
    return best
