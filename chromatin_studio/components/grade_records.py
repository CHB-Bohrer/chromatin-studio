"""Comparison records for the research-grade standard, shared by the cross-region studies.

Since version 1.1 the standard judges time step and system size from one record per
observable (so a clear but small difference can be accepted), and since version 1.2 the
limit of a comparison between few replicas is Student's t at the comparison's own degrees
of freedom (``chromatin_studio.sampling.z_limit``). A grader therefore hands the standard
records, not a single worst |z|.

These helpers live outside ``run_sizing.py`` on purpose: that file's hash is stored in
every run and checkpoint, and this one is analysis only.
"""

import math

import numpy as np

from .. import sampling


def _values(values):
    return np.asarray([v for v in values if v is not None and np.isfinite(v)], dtype=float)


def record_between(a, b, observable):
    """``sampling.compare`` record of two groups of per-replica values (``a`` against ``b``),
    with its name and degrees of freedom. None when either group has fewer than two values."""
    a, b = _values(a), _values(b)
    if a.size < 2 or b.size < 2:
        return None
    record = sampling.compare(float(a.mean()), float(a.std(ddof=1) / math.sqrt(a.size)),
                              float(b.mean()), float(b.std(ddof=1) / math.sqrt(b.size)), a.size, b.size)
    record["observable"] = str(observable)
    return record


def drift_record(found, observable):
    """Record of one ``sampling.series_diagnostics`` result: second half against first half over replicas."""
    if found.get("drift_z") is None:
        return None
    return {"observable": str(observable), "z": float(found["drift_z"]),
            "degrees_of_freedom": found.get("drift_degrees_of_freedom")}


def paired_drift_record(differences, observable):
    """Second half against first half of a paired difference, with the replica as the unit.

    ``differences`` is shaped ``(replicas, windows)``. One value per replica (mean of the later
    windows minus mean of the earlier ones) is tested against zero; needs at least 3 replicas
    and 2 windows."""
    d = np.asarray(differences, dtype=float)
    if d.ndim != 2 or d.shape[0] < 3 or d.shape[1] < 2:
        return None
    half = d.shape[1] // 2
    change = d[:, half:2 * half].mean(axis=1) - d[:, :half].mean(axis=1)
    spread = float(change.std(ddof=1) / math.sqrt(change.size))
    if not spread > 0:
        return None
    return {"observable": str(observable), "z": float(change.mean() / spread), "degrees_of_freedom": int(change.size - 1)}


def records(items):
    """The usable records of a list, or None when there is none (the criterion is then not assessed)."""
    kept = [item for item in items if item is not None]
    return kept or None


def z_of(record):
    return None if record is None else record.get("z")
