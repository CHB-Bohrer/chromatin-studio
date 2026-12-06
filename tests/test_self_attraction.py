"""Optional uniform nucleosome-nucleosome attraction (chromatin.self_attraction)."""
import numpy as np
import pytest

from chromatin_studio.components.core import bare_config, validated
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import validate_config


def _config(**well):
    return bare_config(120, seed=3, dt=0.001, radius=4.5, bp_per_bead=200, bond_length=0.85, bond_k=45.0,
                       diffusion=0.08, persistence_length=2.0, repulsion=8.0,
                       self_attraction=dict({"strength": 1.5, "range": 1.6}, **well))


def test_force_is_minus_energy_gradient():
    sim = Simulation(validated(_config()))
    x = sim.positions.copy()
    forces, energy = sim._self_attraction_force(x)
    assert energy < 0
    h = 1e-6
    for i in (2, 40, 101):
        for d in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, d] += h
            xm[i, d] -= h
            numeric = -(sim._self_attraction_force(xp)[1] - sim._self_attraction_force(xm)[1]) / (2 * h)
            assert numeric == pytest.approx(forces[i, d], abs=1e-5)


def test_bonded_neighbours_excluded_and_cutoff_respected():
    sim = Simulation(validated(_config()))
    x = np.zeros((sim.n_chromatin, 3))
    x[:, 0] = np.arange(sim.n_chromatin) * 0.85          # straight chain: only i, i+1 lie inside sigma
    _, energy = sim._self_attraction_force(x)
    # i, i+2 sit at 1.7 > rc = 1.36, so nothing attracts
    assert energy == 0.0


def test_absent_or_zero_strength_is_inert():
    base = bare_config(60, seed=1, bp_per_bead=200)
    a = Simulation(validated(base))
    zero = dict(base)
    zero["chromatin"] = dict(base["chromatin"], self_attraction={"strength": 0, "range": 1.5})
    b = Simulation(validated(zero))
    a.step(50)
    b.step(50)
    assert np.array_equal(a.positions, b.positions)


def test_schema_bounds():
    config = _config(strength=11)
    assert any("self_attraction.strength" in e for e in validate_config(config)["errors"])
    config = _config(range=1.0)
    assert any("self_attraction.range" in e for e in validate_config(config)["errors"])
