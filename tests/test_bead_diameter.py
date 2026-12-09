import math
import unittest

import numpy as np

from chromatin_studio.components.core import bare_config, validated
from chromatin_studio.engine import Simulation


def _sim(**chrom):
    return Simulation(validated(bare_config(60, seed=3, radius=6.0, **chrom)))


def test_default_bead_diameter_equals_bond_length():
    sim = _sim(bond_length=0.85)
    assert np.allclose(sim.radii[:sim.n_chromatin], 0.425)


def test_bead_diameter_decouples_size_from_spacing():
    sim = _sim(bond_length=1.2, bead_diameter=0.85)
    assert np.allclose(sim.radii[:sim.n_chromatin], 0.425)
    x = sim.positions[:sim.n_chromatin]
    gaps = np.linalg.norm(np.diff(x, axis=0), axis=1)
    assert gaps.mean() > 1.0          # chain grown at the bond spacing, not the bead size


def test_attraction_contact_uses_bead_diameter():
    sim = _sim(bond_length=1.2, bead_diameter=0.85, self_attraction={"strength": 1.0, "range": 1.5})
    assert math.isclose(sim.self_attraction["sigma"], 0.85)
    assert math.isclose(sim.self_attraction["cutoff"], 1.275)


def test_schema_rejects_out_of_range_bead_diameter():
    with unittest.TestCase().assertRaises(Exception):
        validated(bare_config(10, bead_diameter=5.0))
