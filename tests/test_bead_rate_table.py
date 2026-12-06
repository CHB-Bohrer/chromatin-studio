"""Calibrated bead-interior corrections: count-class capture/release factors and the spreading factor."""
import copy
import unittest

import numpy as np

from chromatin_studio.engine import Simulation
from chromatin_studio.schema import (HP1_BEAD_RATES_K5, INTERIOR_SPREAD_FACTOR_K5, ConfigError, checked_config,
                                     preset_config)
from tests.test_bead_interior import binder_model

TABLE = {"kinds": ["unmodified", "M"], "classes": {"0,5": {"on": 1.0, "off": 1.0}, "4,1": {"on": 2.0, "off": 3.0},
                                                   "5,0": {"on": 0.5, "off": 4.0}}}


def with_table(table=TABLE, k=5):
    config = binder_model(k=k, affinity={"unmodified": 0.5, "M": 1.0})
    config["proteins"][0]["bead_rate_table"] = copy.deepcopy(table)
    return checked_config(config)


class BeadRateTableTests(unittest.TestCase):
    def test_factors_follow_the_count_class(self):
        sim = Simulation(with_table())
        sim.marks["M"][:] = False
        sim.marks["M"][0:5] = True          # bead 0: class 5,0
        sim.marks["M"][5] = True            # bead 1: class 1,4
        on, off = sim._bead_rate_factors("binder", "on"), sim._bead_rate_factors("binder", "off")
        np.testing.assert_allclose(on[:3], [1.0, 2.0, 0.5])
        np.testing.assert_allclose(off[:3], [1.0, 3.0, 4.0])
        rates = sim._chromatin_off_rates("binder")
        np.testing.assert_allclose(rates[5:10], 0.01 * 3.0)
        bond = {"a": 1, "b": sim.protein_particles[0]["index"], "kind": "chromatin", "site": 6, "off_rate": 0.01}
        self.assertAlmostEqual(sim._bond_off_rate(bond), 0.01 * 3.0)

    def test_unlisted_classes_and_vacant_sites(self):
        sim = Simulation(with_table())
        sim.marks["M"][:] = False
        sim.marks["M"][0:3] = True          # class 3,2: not listed
        self.assertEqual(sim._bead_rate_factors("binder", "on")[0], 1.0)

    def test_vacant_kind_and_strongest_mark(self):
        config = binder_model(k=5, affinity={"unmodified": 0.5, "M": 1.0})
        config["chromatin"]["nucleosomes"] = {"enabled": True, "initial_occupancy": 1.0, "initial_regions": [],
                                              "eviction_rate": 0, "reassembly_rate": 0,
                                              "occupied_persistence_multiplier": 1, "vacant_persistence_multiplier": 1}
        config["proteins"][0]["bead_rate_table"] = {"kinds": ["vacant", "unmodified", "M"],
                                                    "classes": {"2,2,1": {"on": 7.0, "off": 9.0}}}
        sim = Simulation(checked_config(config))
        sim.marks["M"][:] = False
        sim.nucleosome_occupied[0:2] = False
        sim.marks["M"][4] = True
        self.assertEqual(sim._bead_rate_factors("binder", "on")[0], 7.0)
        self.assertEqual(float(sim._bead_rate_factors("binder", "off", np.int64(0))), 9.0)

    def test_without_table_the_run_is_unchanged(self):
        plain = binder_model(k=5)
        unit = copy.deepcopy(plain)
        unit["proteins"][0]["bead_rate_table"] = {"kinds": ["unmodified", "M"], "classes": {}}
        unit["marks"][0]["interior_spread_factor"] = 1.0
        a, b = Simulation(checked_config(plain)), Simulation(checked_config(unit))
        a.step(40)
        b.step(40)
        np.testing.assert_array_equal(a.positions, b.positions)
        self.assertEqual(len(a.bindings), len(b.bindings))

    def test_spread_factor_scales_donors(self):
        rates = []
        for factor in (1.0, 2.0):
            config = binder_model(k=5, count=1)
            config["marks"][0].update(spread_rate=1.0, interior_spread_factor=factor)
            sim = Simulation(checked_config(config))
            sim.marks["M"][:] = False
            sim.marks["M"][0:4] = True
            # one site per bead flips with probability set by its donors: compare expected gain on site 4
            gains = []
            for seed in range(400):
                s = copy.deepcopy(sim)
                s.rng = np.random.default_rng(seed)
                s._advance_marks(0.01)
                gains.append(bool(s.marks["M"][4]))
            rates.append(np.mean(gains))
        self.assertGreater(rates[1], 1.5 * rates[0])

    def test_schema_checks_the_table(self):
        config = binder_model(k=5)
        config["proteins"][0]["bead_rate_table"] = {"kinds": ["nope"], "classes": {"a": {"on": -1}}}
        with self.assertRaises(ConfigError):
            checked_config(config)
        config = binder_model(k=5)
        config["marks"][0]["interior_spread_factor"] = -1
        with self.assertRaises(ConfigError):
            checked_config(config)

    def test_region_release_multiplier_slows_release_at_specific_sites(self):
        config = preset_config("coarse_1kb")
        for region in config["regulatory_regions"]:
            region["tf_release_multiplier"] = 0.1
        sim = Simulation(checked_config(config))
        start = config["regulatory_regions"][0]["start"]
        rates = sim._per_bead(sim._chromatin_off_rates("activator"))
        self.assertAlmostEqual(rates[start, 0] / rates[100, 0], 0.1 * sim._bead_rate_factors("activator", "off")[start]
                               / sim._bead_rate_factors("activator", "off")[100], places=6)

    def test_default_model_uses_the_calibration(self):
        config = checked_config(preset_config("coarse_1kb"))
        hp1 = next(p for p in config["proteins"] if p["id"] == "hp1")
        self.assertEqual(hp1["bead_rate_table"], HP1_BEAD_RATES_K5)
        self.assertEqual(HP1_BEAD_RATES_K5["classes"]["0,0,5"], {"on": 1.0, "off": 1.0})
        mark = next(m for m in config["marks"] if m["id"] == "H3K9me3")
        self.assertEqual(mark["interior_spread_factor"], INTERIOR_SPREAD_FACTOR_K5)


if __name__ == "__main__":
    unittest.main()
