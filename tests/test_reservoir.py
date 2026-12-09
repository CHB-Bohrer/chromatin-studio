"""Well-mixed reservoir pools (protein ``pool: "reservoir"``)."""
import math

import numpy as np

from chromatin_studio.components.core import bare_config, chemistry_only_step, protein
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import validate_config


def _model(pool, count=30, on=0.5, off=0.2, beads=60, radius=6.0, **extra):
    c = bare_config(beads, radius=radius, seed=7)
    c["proteins"] = [protein("tf", count, pool=pool, on_rate=on, off_rate=off,
                             chromatin_affinity={"unmodified": 1.0}, **extra)]
    return c


def test_schema_accepts_pool_and_rejects_bad_values():
    assert validate_config(_model("reservoir"))["valid"]
    bad = _model("bulk")
    assert not validate_config(bad)["valid"]
    idr = _model("reservoir", representation="idr")
    assert not validate_config(idr)["valid"]


def test_pooled_molecules_are_parked_and_hidden():
    sim = Simulation(_model("reservoir", on=0.0))
    idx = [p["index"] for p in sim.protein_particles]
    assert sim.pooled[idx].all() and np.all(sim.diffusion[idx] == 0)
    before = sim.positions[:sim.n_chromatin].copy()
    sim.step(20)
    assert np.all(sim.positions[idx] == 0)              # parked molecules never move
    assert not np.allclose(before, sim.positions[:sim.n_chromatin])
    snap = sim.snapshot()
    assert all(p["pooled"] for p in snap["proteins"])
    assert snap["reservoirs"]["tf"]["free"] == 30


def test_bound_fraction_matches_well_mixed_law():
    """Frozen chromatin: each molecule binds at k = sum_sites h V_cap / V and leaves at off."""
    on, off, count = 0.05, 0.2, 40
    sim = Simulation(_model("reservoir", count=count, on=on, off=off))
    k = sim.n_sites * on * 4 / 3 * math.pi * (0.28 + sim.bond_length) ** 3 / (4 / 3 * math.pi * sim.radius ** 3)
    expected = count * k / (k + off)
    bound = []
    for _ in range(400):
        chemistry_only_step(sim, 10, 0.01)
        bound.append(sum(1 for b in sim.bindings if b["kind"] == "chromatin"))
        assert len(sim.reservoir_free("tf")) + bound[-1] == count      # molecules are conserved
    mean = float(np.mean(bound[100:]))
    assert abs(mean - expected) < 0.12 * expected, (mean, expected)


def test_capture_factor_scales_the_capture_hazard():
    off, count, g = 0.2, 40, 0.4
    on = 0.05 / g                      # same effective rate as the unscaled test above
    sim = Simulation(_model("reservoir", count=count, on=on, off=off, reservoir_capture_factor=g))
    assert validate_config(sim.config)["valid"]
    k = g * sim.n_sites * on * 4 / 3 * math.pi * (0.28 + sim.bond_length) ** 3 / (4 / 3 * math.pi * sim.radius ** 3)
    expected = count * k / (k + off)
    bound = []
    for _ in range(400):
        chemistry_only_step(sim, 10, 0.01)
        bound.append(sum(1 for b in sim.bindings if b["kind"] == "chromatin"))
    mean = float(np.mean(bound[100:]))
    assert abs(mean - expected) < 0.15 * expected, (mean, expected)
    bad = _model("reservoir", reservoir_capture_factor=-1)
    assert not validate_config(bad)["valid"]


def test_released_molecules_return_to_pool_and_recruit_partners():
    c = _model("reservoir", count=20, on=0.5, off=0.0, valence=2)
    c["proteins"].append(protein("co", 20, pool="reservoir"))
    c["interactions"] = [{"a": "tf", "b": "co", "strength": 2.0, "on_rate": 5.0, "off_rate": 0.0, "radius": 1.0}]
    sim = Simulation(c)
    chemistry_only_step(sim, 200, 0.01)
    kinds = [b["kind"] for b in sim.bindings]
    assert "chromatin" in kinds and "protein" in kinds
    for bond in sim.bindings:                            # every bonded particle is explicit
        assert not sim.pooled[bond["b"]]
    sim.species["tf"]["off_rate"] = 1e6                  # release every chromatin bond
    for bond in sim.bindings:
        if bond["kind"] == "chromatin":
            bond["off_rate"] = 1e6
    sim.species["tf"]["on_rate"] = 0.0
    chemistry_only_step(sim, 1, 0.01)
    # co molecules stay explicit while tethered to a tf; a tf with no bond is pooled
    bonded = {i for b in sim.bindings for i in (b["a"], b["b"])}
    for p in sim.protein_particles:
        assert sim.pooled[p["index"]] == (p["index"] not in bonded)


def test_explicit_default_unchanged():
    a, b = Simulation(_model("explicit")), Simulation(_model("explicit"))
    del b.config["proteins"][0]["pool"]
    a.step(30)
    c = _model("explicit")
    del c["proteins"][0]["pool"]
    b = Simulation(c)
    b.step(30)
    assert np.allclose(a.positions, b.positions)
    assert not a.pooled.any()


def test_hybrid_keeps_released_molecules_explicit_near_bound_protein():
    c = _model("hybrid", count=20, on=2.0, off=0.0, valence=2, pool_release_distance=3.0)
    assert validate_config(c)["valid"]
    sim = Simulation(c)
    chemistry_only_step(sim, 1000, 0.01)
    particles = sorted({b["b"] for b in sim.bindings if b["kind"] == "chromatin"})
    assert len(particles) >= 3
    anchor, released = particles[0], particles[1:3]
    sim.bindings = [b for b in sim.bindings if b["a"] not in released and b["b"] not in released]
    assert any(anchor in (b["a"], b["b"]) for b in sim.bindings)
    sim.positions[released[0]] = sim.positions[anchor] + np.array([1.0, 0, 0])
    sim.positions[released[1]] = sim.positions[anchor] + np.array([50.0, 0, 0])
    sim._pool_unbonded()
    assert not sim.pooled[released[0]]                   # within reach of a bonded protein: explicit
    assert sim.pooled[released[1]]                       # out of reach: back in the pool
    sim.bindings = []
    sim._pool_unbonded()
    assert all(sim.pooled[p["index"]] for p in sim.protein_particles)


def test_hybrid_pool_nucleates_in_solution():
    """Free hybrid molecules pair up at the well-mixed rate; reservoir molecules never do."""
    def run(pool):
        c = _model(pool, count=40, on=0.0, valence=3)
        c["proteins"][0]["pool"] = pool
        c["interactions"] = [{"a": "tf", "b": "tf", "strength": 4.0, "on_rate": 5.0, "off_rate": 0.01, "radius": 1.1}]
        sim = Simulation(c)
        chemistry_only_step(sim, 200, 0.01)
        return sim
    hybrid, reservoir = run("hybrid"), run("reservoir")
    assert sum(b["kind"] == "protein" for b in hybrid.bindings) > 0
    assert not any(b["kind"] == "protein" for b in reservoir.bindings)
    for bond in hybrid.bindings:
        assert not hybrid.pooled[bond["a"]] and not hybrid.pooled[bond["b"]]
