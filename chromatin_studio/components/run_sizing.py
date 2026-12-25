"""Shared pieces for studies whose runs are sized from relaxation times.

Used by the ``research`` scales of the bare-chain studies: an estimate of the
relaxation time to size a run before it exists, a choice of engine, a second kind
of starting conformation, and a recorder for the end-to-end vectors from which
the relaxation time is then measured (``chromatin_studio.sampling``). Nothing
here draws from a model random stream; the recorder only reads positions.
"""

import hashlib
import math
from pathlib import Path

import numpy as np

from .. import sampling
from ..engine import Simulation

# Separations (beads) whose end-to-end vectors are stored per sample.
TRACKED = [8, 16, 32, 64, 128, 256, 512, 1024]
TRACKED_PAIRS = 8
VECTOR_SAMPLES = 1000
ENGINES = ("numpy", "compiled", "native")


def rouse_time(separation, slope=2.0, diffusion=0.08):
    """Rouse estimate of the relaxation time of a segment of ``separation`` beads, in reduced time:
    <R^2> s / (3 pi^2 D) with <R^2> = slope x s (slope 2.0 is the 1 kb chain's measured plateau).
    It sizes a run in advance; a report states the relaxation time measured from the run itself."""
    return float(slope) * float(separation) ** 2 / (3.0 * math.pi ** 2 * float(diffusion))


def tau_steps(multiple, beads, dt):
    """Steps that cover ``multiple`` estimated relaxation times of a ``beads``-long segment."""
    return int(math.ceil(float(multiple) * rouse_time(beads) / float(dt)))


def replica_index(params, seed):
    """Replica number of a run. The runner numbers seeds as base + 1000 x case + replica."""
    return (int(seed) - int(params["seed"])) % 1000


def start_kind(params, seed):
    """Kind of starting conformation of a replica: the kinds in ``params['starts']`` in turn."""
    kinds = params.get("starts") or ["walk"]
    return kinds[replica_index(params, seed) % len(kinds)]


def make_engine(config, params):
    """The engine a scale asks for with ``engine``: ``numpy`` (reference, default), ``compiled``
    (the same forces in one compiled CPU loop; needs numba) or ``native`` (OpenMM, all on one
    device chosen with ``platform`` and ``device_index``). The fast engines are statistically
    equivalent to the reference, not trajectory-identical (docs/FAST_ENGINES.md)."""
    engine = params.get("engine", "numpy")
    if engine == "native":
        from ..openmm_native import NativePolymerSimulation
        return NativePolymerSimulation(config, platform=params.get("platform", "CUDA"),
                                       device_index=params.get("device_index"))
    if engine == "compiled":
        from ..compiled import CompiledSimulation
        # No reaction in these models needs a short interval; it only bounds one compiled call.
        return CompiledSimulation(config, reaction_interval=int(params.get("block_steps", 1000)))
    if engine != "numpy":
        raise ValueError(f"Unknown engine '{engine}'. Use one of {', '.join(ENGINES)}.")
    return Simulation(config)


def set_positions(sim, positions):
    """Replace all positions on any of the engines."""
    positions = np.asarray(positions, dtype=float)
    if hasattr(sim, "set_positions"):
        sim.set_positions(positions)
        return
    sim.positions[:] = positions
    if hasattr(sim, "resync"):
        sim.resync()


def set_chain(sim, chain):
    """Replace the chromatin positions, keeping every other particle where it is."""
    positions = np.array(sim.positions, dtype=float)
    positions[:len(chain)] = chain
    set_positions(sim, positions)


def backend(sim):
    """Engine and device a run actually used, for its record."""
    metadata = getattr(sim, "backend_metadata", None) or {}
    name = getattr(sim, "engine_name", None) or getattr(sim, "engine", "numpy")
    return {"engine": name, "platform": metadata.get("platform"),
            "device": metadata.get("device_name"), "device_index": metadata.get("device_index"),
            "precision": metadata.get("precision")}


class VectorTracker:
    """Stores end-to-end vectors of a few pairs at each tracked separation, at most
    ``VECTOR_SAMPLES`` times over ``total`` samples (shape samples x pairs x 3 per separation)."""

    def __init__(self, beads, edge, total, interval):
        self.separations = [t for t in TRACKED if t <= beads - 2 * edge - 1]
        self.first = {t: np.unique(np.linspace(edge, beads - edge - t - 1, TRACKED_PAIRS).astype(int)) for t in self.separations}
        self.stride = max(1, int(total) // VECTOR_SAMPLES)
        self.interval = float(interval) * self.stride
        self.vectors = {t: [] for t in self.separations}

    def record(self, index, x):
        if index % self.stride:
            return
        for t in self.separations:
            self.vectors[t].append(np.round(x[self.first[t] + t] - x[self.first[t]], 3).tolist())

    def result(self):
        return {"tracked_separations": self.separations, "vector_interval": self.interval,
                "vectors": {str(t): self.vectors[t] for t in self.separations}}


# --------------------------------------------------------------------------
# Reading the recorded series back for chromatin_studio.sampling
# --------------------------------------------------------------------------
def stacked_vectors(group, separation):
    """Vectors of one tracked separation as (replicas, samples, pairs, 3), or None."""
    arrays = [np.asarray(o["vectors"][str(separation)], dtype=float) for o in group
              if str(separation) in (o.get("vectors") or {})]
    if not arrays:
        return None
    samples = min(len(a) for a in arrays)
    return np.stack([a[:samples] for a in arrays]) if samples >= 4 else None


def relaxation_table(group):
    """Measured relaxation time of the separation vector at every tracked separation of a case."""
    rows = []
    if not group or not group[0].get("vectors"):
        return rows
    for separation in group[0]["tracked_separations"]:
        vectors = stacked_vectors(group, separation)
        if vectors is None:
            continue
        found = sampling.vector_relaxation(vectors, group[0]["vector_interval"])
        rows.append({"separation": int(separation), "tau": found["tau"], "resolved": found["resolved"],
                     "duration_over_tau": found["duration_over_tau"], "lower_bound": found["lower_bound"]})
    return rows


def tau_at(table, separation):
    """Relaxation time to hold a claim at ``separation`` to: that of the smallest tracked
    separation at or above it (the largest tracked one when none is). Returns
    ``(tau, resolved, tracked separation)``; a correlation that never fell to 1/e gives its
    lower bound, unresolved."""
    if not table:
        return None, False, None
    above = [row for row in table if row["separation"] >= separation]
    row = above[0] if above else table[-1]
    if row["tau"] is None:
        return row["lower_bound"], False, row["separation"]
    return row["tau"], bool(row["resolved"]), row["separation"]


def replica_mean_sem(values):
    """Mean and standard error over replicas (None for fewer than two)."""
    values = np.asarray([v for v in values if v is not None and np.isfinite(v)], dtype=float)
    if values.size == 0:
        return None, None
    if values.size < 2:
        return float(values.mean()), None
    return float(values.mean()), float(values.std(ddof=1) / math.sqrt(values.size))


def z_between(a, b):
    """z of two groups of per-replica values (None when either has fewer than two)."""
    mean_a, sem_a = replica_mean_sem(a)
    mean_b, sem_b = replica_mean_sem(b)
    if sem_a is None or sem_b is None:
        return None
    return sampling.compare(mean_a, sem_a, mean_b, sem_b)["z"]


def worst(z_values):
    """Largest |z| and the number of comparisons it was picked from."""
    usable = [abs(float(z)) for z in z_values if z is not None]
    return (max(usable), len(usable)) if usable else (None, 0)


def precision_ratio(checks):
    """Worst standard error over allowed deviation among checks that carry a standard error."""
    ratios = [sampling.check_power(record)["precision_ratio"] for record in checks]
    ratios = [r for r in ratios if r is not None]
    return max(ratios) if ratios else None


def provenance(groups, replicas):
    """What a study can verify of its own runs: every case has its replicas, each run recorded
    its engine, and all runs used one engine and one version of these helpers. The report's
    ``source_matches_current`` covers the study and engine source."""
    runs = [o for group in groups for o in group]
    if not runs or any(not o.get("engine") for o in runs):
        return None
    complete = all(len(group) >= int(replicas) for group in groups)
    one_engine = len({(o.get("engine"), o.get("platform")) for o in runs}) == 1
    one_source = len({o.get("run_sizing_sha256") for o in runs}) == 1
    return bool(complete and one_engine and one_source)


def source_hash():
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
