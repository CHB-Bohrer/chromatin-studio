import math
import unittest

import numpy as np

from chromatin_studio import surroundings
from chromatin_studio.components import environment_size
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import checked_config, jusuf2026_config, validate_config


def bare(beads=120):
    config = jusuf2026_config(cohesin=False, ep_attraction=False)
    config["marks"] = []
    config["chromatin"].update(beads=beads, initial_marks=[], barriers=[])
    return config


class SurroundingsTest(unittest.TestCase):
    def test_radius_follows_the_preset_density(self):
        # The 1 kb preset: 2,000 beads in a sphere of radius 11.675.
        self.assertAlmostEqual(surroundings.sphere_radius(2000), 11.675, places=3)
        self.assertEqual(surroundings.particles_for_radius(surroundings.sphere_radius(5000)), 5000)

    def test_sizing_rule_for_a_separation(self):
        radius = surroundings.radius_for_separation(125)
        self.assertAlmostEqual(surroundings.ONSET_CONSTANT * radius ** 2, surroundings.PLATEAU_SLOPE * 125)
        self.assertEqual(surroundings.particles_for_separation(125), surroundings.particles_for_radius(radius))

    def test_filler_fills_the_larger_sphere_and_leaves_the_input_alone(self):
        config = bare()
        before = repr(config)
        result = surroundings.with_surroundings(config, 600)
        self.assertEqual(repr(config), before)
        self.assertEqual(surroundings.filler_count(result), 480)
        self.assertAlmostEqual(result["simulation"]["confinement_radius"], surroundings.sphere_radius(600), places=3)
        report = validate_config(result)
        self.assertTrue(report["valid"], report["errors"])
        self.assertEqual(report["particle_count"], 600)
        described = surroundings.describe(result)
        self.assertEqual((described["chain_beads"], described["filler_beads"]), (120, 480))
        self.assertAlmostEqual(described["density"], 0.3, places=3)

    def test_filler_is_inert_and_matches_the_chromatin_bead(self):
        result = surroundings.with_surroundings(bare(), 300)
        species = result["proteins"][-1]
        self.assertEqual((species["on_rate"], species["catalytic_rate"], species["writer_mark"]), (0.0, 0.0, None))
        self.assertEqual(species["diffusion"], result["chromatin"]["diffusion"])
        sim = Simulation(checked_config(result))
        self.assertTrue(np.allclose(sim.radii[sim.n_chromatin:], sim.bead_radius))
        sim.step(200)
        self.assertEqual(len(sim.bindings), 0)

    def test_same_filler_as_the_measured_crowder_case(self):
        # The evidence for the filler is the environment-size crowder case; keep the two identical.
        params = {"density": 0.3}
        measured = environment_size.model({"id": "c", "beads": 120, "crowders": 480}, params, 1)
        built = checked_config(surroundings.with_surroundings(bare(), 600))
        a, b = measured["proteins"][0], built["proteins"][0]
        for key in ("count", "radius", "diffusion", "representation", "on_rate", "off_rate", "valence"):
            self.assertEqual(a[key], b[key], key)
        self.assertEqual(measured["simulation"]["confinement_radius"], built["simulation"]["confinement_radius"])

    def test_repeat_replaces_and_other_species_are_kept(self):
        config = bare()
        config["proteins"] = [dict(surroundings.filler_species(5, config, "other"), radius=0.28)]
        twice = surroundings.with_surroundings(surroundings.with_surroundings(config, 400), 500)
        self.assertEqual([p["id"] for p in twice["proteins"]], ["other", "filler"])
        self.assertEqual(surroundings.filler_count(twice), 380)
        self.assertEqual(surroundings.filler_count(surroundings.with_surroundings(twice, 120)), 0)

    def test_arguments(self):
        with self.assertRaises(ValueError):
            surroundings.with_surroundings(bare())
        with self.assertRaises(ValueError):
            surroundings.with_surroundings(bare(), 500, separation_beads=50)
        with self.assertRaises(ValueError):
            surroundings.with_surroundings(bare(), 100)
        sized = surroundings.with_surroundings(bare(), separation_beads=40)
        self.assertGreaterEqual(sized["simulation"]["confinement_radius"], surroundings.radius_for_separation(40) - 1e-2)


if __name__ == "__main__":
    unittest.main()
