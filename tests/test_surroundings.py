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

    def test_free_beads_are_unchanged_by_the_chain_option(self):
        # Runs made before filler chains existed must keep their configuration exactly.
        species = surroundings.filler_species(480, bare())
        self.assertEqual(species, {"id": "filler", "name": "Filler bead (surroundings)", "color": "#9aa4b1", "count": 480,
                                   "diffusion": bare()["chromatin"]["diffusion"], "radius": 0.5, "valence": 1,
                                   "representation": "bead", "idr_beads": 4, "sticker_fraction": 1.0,
                                   "chromatin_affinity": {"unmodified": 0.0}, "on_rate": 0.0, "off_rate": 0.0,
                                   "writer_mark": None, "eraser_mark": None, "catalytic_rate": 0.0})
        self.assertEqual(surroundings.with_surroundings(bare(), 600, chain_beads=1), surroundings.with_surroundings(bare(), 600))
        self.assertEqual(surroundings.describe(surroundings.with_surroundings(bare(), 600))["filler_form"], "free beads")

    def test_filler_chains_are_inert_bonded_and_move_like_chromatin_beads(self):
        result = surroundings.with_surroundings(bare(), 600, chain_beads=50)
        # 480 filler beads asked for: nine whole chains of 50, and the sphere holds what was placed.
        self.assertEqual(surroundings.filler_chains(result), (9, 50))
        self.assertEqual(surroundings.filler_count(result), 450)
        self.assertAlmostEqual(result["simulation"]["confinement_radius"], surroundings.sphere_radius(570), places=3)
        described = surroundings.describe(result)
        self.assertEqual((described["filler_beads"], described["filler_chain_beads"], described["filler_form"]),
                         (450, 50, "chains"))
        self.assertAlmostEqual(described["density"], 0.3, places=3)
        report = validate_config(result)
        self.assertTrue(report["valid"], report["errors"])
        self.assertEqual(report["particle_count"], 570)
        sim = Simulation(checked_config(result))
        n = sim.n_chromatin
        self.assertEqual(len(sim.positions), 570)
        self.assertEqual(len(sim.idr_bonds), 9 * 49)
        self.assertTrue(all(length == 1.0 for _, _, _, length in sim.idr_bonds))
        self.assertTrue(np.allclose(sim.radii[n:], sim.bead_radius))
        self.assertTrue(np.allclose(sim.diffusion[n:], sim.diffusion[0]))       # per bead, as a chromatin bead
        self.assertFalse(any(p["sticker"] for p in sim.protein_particles))
        sim.step(200)
        self.assertEqual(len(sim.bindings), 0)
        bonds = np.array([np.linalg.norm(sim.positions[a] - sim.positions[b]) for a, b, _, _ in sim.idr_bonds])
        self.assertLess(bonds.max(), 2.5)        # the chains hold together

    def test_a_filler_chain_trapped_during_placement_is_grown_again(self):
        # Found by rehearsing the Sox2 production model with filler chains of 100: one seed in five walked a
        # chain into a pocket and the model did not initialize. The chain is now taken back and grown again.
        from unittest import mock

        from chromatin_studio import engine
        from chromatin_studio.components import runner, sox2_locus

        params = dict(runner.parameters("sox2_locus", "production"), surroundings_chain_beads=100)
        case = {"id": "bare", **sox2_locus.CASES["bare"]}
        trapped, free = sox2_locus.build_config(params, case, 4410), sox2_locus.build_config(params, case, 4405)
        with mock.patch.object(engine, "CHAIN_REGROWTHS", 0):
            with self.assertRaises(ValueError):
                Simulation(trapped)
            before = Simulation(free).positions.copy()
        sim = Simulation(trapped)
        n = sim.n_chromatin
        self.assertEqual((len(sim.positions), len(sim.molecules), len(sim.protein_chains), len(sim.idr_bonds)),
                         (13000, 105, 105, 105 * 99))
        self.assertEqual([p["index"] for p in sim.protein_particles], list(range(n, 13000)))
        self.assertTrue(all(b == a + 1 for a, b, _, _ in sim.idr_bonds))
        bonds = np.linalg.norm(sim.positions[[b for _, b, _, _ in sim.idr_bonds]]
                               - sim.positions[[a for a, _, _, _ in sim.idr_bonds]], axis=1)
        self.assertTrue(np.allclose(bonds, 1.0))
        # A model that initialized before is not touched: no random number is drawn unless a chain is trapped.
        np.testing.assert_array_equal(Simulation(free).positions, before)

    def test_arguments(self):
        with self.assertRaises(ValueError):
            surroundings.with_surroundings(bare(), 600, chain_beads=0)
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
