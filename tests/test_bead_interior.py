"""Bead interior: several nucleosome sites inside each chromatin bead.

`chromatin.nucleosomes_per_bead` = K puts K sites on a fine 1D lattice under
each bead. Marks, occupancy and factor binding are per site; forces stay on
beads. K = 1 must reproduce the original model exactly.
"""
import copy
import math
import unittest

import numpy as np

from chromatin_studio.chromatin_contacts import compute_chromatin_contacts
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import ConfigError, checked_config, default_config, preset_config


def binder_model(k=5, capacity=None, count=30, affinity=None):
    config = default_config()
    config.update(marks=[{"id": "M", "name": "M", "color": "#8064b0", "decay_rate": 0.0,
                          "spread_rate": 0.0, "contact_radius": 1.25}],
                  interactions=[], bodies=[], genes=[])
    config["cohesin"] = {"enabled": False, "count": 0, "step_rate": 0, "off_rate": 0, "spring_k": 0}
    config["simulation"].update(confinement_radius=3.0, dt=0.005)
    config["chromatin"].update(beads=8, barriers=[], initial_marks=[], nucleosomes_per_bead=k)
    if capacity is not None:
        config["chromatin"]["binding_capacity"] = capacity
    config["proteins"] = [{"id": "binder", "name": "Binder", "color": "#d6a34a", "count": count, "diffusion": 0.5,
                           "radius": 0.28, "valence": 1, "representation": "bead", "idr_beads": 4,
                           "sticker_fraction": 1.0, "chromatin_affinity": affinity or {"unmodified": 1.0},
                           "on_rate": 20.0, "off_rate": 0.01, "writer_mark": None, "eraser_mark": None,
                           "catalytic_rate": 0.0}]
    return checked_config(config)


class BeadInteriorTests(unittest.TestCase):
    def test_one_site_per_bead_replays_the_original_model(self):
        for preset in ("nuclear", "nucleosome_access", "nucleosome_transcription"):
            plain = preset_config(preset)
            explicit = copy.deepcopy(plain)
            explicit["chromatin"]["nucleosomes_per_bead"] = 1
            a, b = Simulation(checked_config(plain)), Simulation(checked_config(explicit))
            a.step(30)
            b.step(30)
            np.testing.assert_array_equal(a.positions, b.positions)
            self.assertEqual(a.snapshot()["marks"], b.snapshot()["marks"])

    def test_sites_are_sized_and_initialized_per_bead(self):
        config = preset_config("coarse_1kb")
        sim = Simulation(checked_config(config))
        k = config["chromatin"]["nucleosomes_per_bead"]
        self.assertEqual(sim.n_sites, sim.n_chromatin * k)
        self.assertEqual(len(sim.marks["H3K9me3"]), sim.n_sites)
        # Initial marks fill every site of the listed beads.
        self.assertTrue(np.all(sim.bead_mark_fraction("H3K9me3")[1250:1400] == 1.0))
        self.assertEqual(sim.bead_mark_fraction("H3K9me3")[1000], 0.0)
        # Open regions are vacant at every site of those beads.
        self.assertTrue(np.all(sim.bead_occupied_fraction()[744:747] == 0.0))
        snap = sim.snapshot()
        self.assertEqual(snap["nucleosomes_per_bead"], k)
        self.assertEqual(len(snap["marks"]["H3K9me3"]), sim.n_chromatin)
        self.assertEqual(len(snap["nucleosomes"]["site_occupied"]), sim.n_sites)

    def test_a_factor_binds_the_site_it_prefers(self):
        sim = Simulation(binder_model(k=5, affinity={"unmodified": 0.0, "M": 1.0}))
        sim.marks["M"][:] = False
        marked_sites = np.arange(2, sim.n_sites, 5)      # the third site of every bead
        sim.marks["M"][marked_sites] = True
        sim.step(100)
        sites = [b["site"] for b in sim.bindings if b["kind"] == "chromatin"]
        self.assertGreater(len(sites), 0)
        self.assertTrue(all(site % 5 == 2 for site in sites))
        self.assertTrue(all(b["site"] // 5 == b["a"] for b in sim.bindings if b["kind"] == "chromatin"))

    def test_capacity_applies_to_each_site(self):
        sim = Simulation(binder_model(k=3, capacity=1, count=60))
        for _ in range(10):
            sim.step(10)
            counts = np.bincount([b["site"] for b in sim.bindings if b["kind"] == "chromatin"],
                                 minlength=sim.n_sites)
            self.assertLessEqual(counts.max(), 1)
        per_bead = np.bincount([b["a"] for b in sim.bindings if b["kind"] == "chromatin"], minlength=sim.n_chromatin)
        self.assertGreater(per_bead.max(), 1)      # several sites of one bead can be held at once

    def test_site_turnover_follows_the_two_state_solution(self):
        config = preset_config("coarse_1kb")
        config["proteins"], config["interactions"], config["genes"], config["regulatory_regions"] = [], [], [], []
        config["transcription"] = {"enabled": False}
        config["cohesin"] = {"enabled": False, "count": 0, "step_rate": 0, "off_rate": 0, "spring_k": 0}
        nuc = config["chromatin"]["nucleosomes"]
        nuc.update(initial_regions=[], eviction_rate=0.5, reassembly_rate=0.0)
        sim = Simulation(checked_config(config))
        for _ in range(25):
            sim._advance_nucleosomes(0.04)
        expected = math.exp(-0.5 * 1.0)
        observed = float(np.mean(sim.nucleosome_occupied))
        standard_error = math.sqrt(expected * (1 - expected) / sim.n_sites)
        self.assertLess(abs(observed - expected), 4 * standard_error)
        # Bead fractions take intermediate values, not only 0 or 1.
        self.assertTrue(np.any((sim.bead_occupied_fraction() > 0) & (sim.bead_occupied_fraction() < 1)))

    def test_attraction_weights_and_combination(self):
        positions = np.array([[0.0, 0, 0], [5.0, 0, 0], [10.0, 0, 0], [0.5, 0, 0]])
        rules = [{"a": "A", "b": "A", "strength": 1.0, "radius": 1.5, "min_separation": 3},
                 {"a": "B", "b": "B", "strength": 2.0, "radius": 1.5, "min_separation": 3}]
        both = {"A": np.array([1, 0, 0, 1], bool), "B": np.array([1, 0, 0, 1], bool)}
        shape = (1 - 0.25 / 2.25) ** 2
        deepest = compute_chromatin_contacts(positions, both, rules, "deepest")
        summed = compute_chromatin_contacts(positions, both, rules, "sum")
        self.assertAlmostEqual(deepest["energy"], -2.0 * shape)
        self.assertAlmostEqual(summed["energy"], -3.0 * shape)
        half = {"A": np.array([0.5, 0, 0, 0.4]), "B": np.zeros(4)}
        weighted = compute_chromatin_contacts(positions, half, rules[:1], "sum", unmodified=np.ones(4))
        self.assertAlmostEqual(weighted["energy"], -1.0 * 0.5 * 0.4 * shape)

    def test_facilitated_dissociation_adds_rate_per_free_competitor(self):
        config = binder_model(k=1, count=3)
        config["proteins"][0]["facilitated_dissociation"] = {"rate": 0.7, "radius": 1.0, "competitors": ["binder"]}
        sim = Simulation(checked_config(config))
        particle = sim.protein_particles[0]
        others = [p["index"] for p in sim.protein_particles[1:]]
        sim.positions[others[0]] = sim.positions[0] + [0.3, 0, 0]   # within the radius
        sim.positions[others[1]] = sim.positions[0] + [0.0, 0.5, 0]
        bond = {"a": 0, "b": particle["index"], "kind": "chromatin", "off_rate": 0.01, "k": 12.0, "rest": 0.5}
        sim.bindings = [bond]
        # Two other binder molecules are free and within the radius; moving one away removes its share.
        self.assertAlmostEqual(sim._bond_off_rate(bond), 0.01 + 2 * 0.7)
        sim.positions[others[1]] = sim.positions[0] + [0.0, 2.0, 0]
        self.assertAlmostEqual(sim._bond_off_rate(bond), 0.01 + 0.7)

    def test_schema_ranges(self):
        for bad in (0, 17, 2.5):
            config = copy.deepcopy(binder_model(k=1))
            config["chromatin"]["nucleosomes_per_bead"] = bad
            with self.assertRaises(ConfigError):
                checked_config(config)
        config = copy.deepcopy(binder_model(k=1))
        config["chromatin"]["state_interaction_combination"] = "max"
        with self.assertRaises(ConfigError):
            checked_config(config)


if __name__ == "__main__":
    unittest.main()
