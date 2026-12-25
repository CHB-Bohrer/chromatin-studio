"""Helpers of the three trust studies: environment size, strand crossing, region influence."""
import math
import unittest

import numpy as np

from chromatin_studio import influence
from chromatin_studio.components import core, environment_size, region_influence, runner, strand_crossing
from chromatin_studio.topology import intermixing_index


class EnvironmentSizeTests(unittest.TestCase):
    def test_two_point_contact_matches_sampled_points_in_a_sphere(self):
        rng = np.random.default_rng(3)
        radius, cutoff = 4.0, 1.5
        points = rng.uniform(-radius, radius, size=(400000, 3))
        points = points[np.linalg.norm(points, axis=1) <= radius]
        half = len(points) // 2
        distance = np.linalg.norm(points[:half] - points[half:2 * half], axis=1)
        sampled = float(np.mean(distance < cutoff))
        expected = environment_size.two_point_contact(radius, cutoff)
        self.assertLess(abs(sampled - expected), 4 * math.sqrt(expected / half))

    def test_reference_summary_is_the_70k_chain_and_saturates_at_the_sphere(self):
        reference = environment_size.load_reference()
        self.assertEqual(len(reference["s"]), len(reference["r2"]))
        self.assertAlmostEqual(reference["radius"], environment_size.sphere_radius(70000, 0.3), delta=0.05)
        # Two independent points in a sphere are (6/5) R^2 apart in mean square.
        self.assertLess(abs(reference["r2"][-1] / (1.2 * reference["radius"] ** 2) - 1.0), 0.15)
        value, plateau = environment_size.free_chain(reference)
        self.assertAlmostEqual(float(value(1000.0)), plateau * 1000.0)

    def test_each_size_sits_in_its_own_sphere_at_the_stated_density(self):
        params = runner.parameters("environment_size", "smoke")
        for case in environment_size.cases(params):
            config = environment_size.model(case, params, 1)
            particles = case["beads"] + case["crowders"]
            volume = 4.0 / 3.0 * math.pi * config["simulation"]["confinement_radius"] ** 3
            self.assertAlmostEqual(particles / volume, params["density"], delta=0.002)
            self.assertFalse(config["cohesin"]["enabled"])


class StrandCrossingTests(unittest.TestCase):
    def test_territory_start_is_a_connected_chain_of_separate_blocks(self):
        start = strand_crossing.territory_start(400, 4, 0.3, seed=5)
        bonds = np.linalg.norm(np.diff(start, axis=0), axis=1)
        self.assertTrue(np.allclose(bonds, 1.0, atol=1e-9))
        # Four block spheres do not fit apart inside the model sphere, so they overlap at the
        # center: the start is partly separated (a fully mixed chain has index 1).
        self.assertLess(intermixing_index(start, 100)["index"], 0.6)
        self.assertTrue(np.array_equal(start, strand_crossing.territory_start(400, 4, 0.3, seed=5)))

    def test_cases_set_the_core_height_and_nothing_else(self):
        params = runner.parameters("strand_crossing", "smoke")
        configs = [strand_crossing.model(params, case, 1) for case in strand_crossing.cases(params)]
        self.assertEqual([c["chromatin"]["repulsion"] for c in configs], [6.0, 60.0])
        first, last = (dict(c["chromatin"], repulsion=None) for c in (configs[0], configs[-1]))
        self.assertEqual(first, last)
        self.assertEqual(configs[0]["simulation"]["confinement_radius"], configs[-1]["simulation"]["confinement_radius"])


class RegionInfluenceTests(unittest.TestCase):
    def test_ctcf_case_deletes_every_site_of_the_1kb_extrusion_model(self):
        params = runner.parameters("region_influence", "standard")
        config, spec = region_influence.setup(params, {"id": "ctcf_scan"}, seed=11)
        self.assertEqual(len(spec["perturbations"]), 14)
        self.assertFalse(spec["mechanics"])
        self.assertEqual((spec["seed"], config["seed"], spec["sample_unit"]), (11, 11, "window"))

    def test_domain_case_erases_one_domain_and_watches_every_pair(self):
        params = runner.parameters("region_influence", "standard")
        layout = region_influence.domain_layout(params["domains"])
        config, spec = region_influence.setup(params, {"id": "domain_coupling"})
        marked = [(r["start"], r["end"]) for r in config["chromatin"]["initial_marks"]]
        self.assertEqual(marked, [tuple(v) for v in layout.values()])
        self.assertEqual([p["source"] for p in spec["perturbations"]], [layout["A"], layout["B"]])
        self.assertTrue(all(p["hold"] for p in spec["perturbations"]))
        self.assertEqual([pair["id"] for pair in spec["watch_pairs"]], ["A-B", "B-C", "A-C"])
        with self.assertRaises(ValueError):
            region_influence.domain_layout({"beads": 60, "domain_beads": 30, "gap_beads": 10})

    def test_window_samples_multiply_the_sample_count(self):
        params = runner.parameters("region_influence", "smoke")
        config, spec = region_influence.setup(params, {"id": "ctcf_scan"})
        replicates = [influence.run_replicate(config, dict(spec, seed=spec["seed"] + k), 0) for k in range(2)]
        by_window = influence.analyze_replicates(config, spec, replicates)
        by_replicate = influence.analyze_replicates(config, dict(spec, sample_unit="replicate"), replicates)
        self.assertEqual(by_window["statistics"]["samples"], 2 * spec["windows"])
        self.assertEqual(by_replicate["statistics"]["samples"], 2)
        a = by_window["observables"]["cohesin_legs"]["rows"]["ctcf_200"]["delta"]
        b = by_replicate["observables"]["cohesin_legs"]["rows"]["ctcf_200"]["delta"]
        self.assertTrue(np.allclose(np.array(a, dtype=float), np.array(b, dtype=float), equal_nan=True))
        with self.assertRaises(ValueError):
            influence.normalize_spec(config, {"sample_unit": "sample", "perturbations": [{"kind": "remove_barrier", "bead": 200}]})


class MatrixFigureTests(unittest.TestCase):
    def test_matrix_figure_keeps_shape_flags_and_missing_values(self):
        record = core.matrix("m", "Influence", x_label="kb", y_label="site", value_label="change", x=[10, 30, 50],
                             rows=["a", "b"], values=[[0.1, float("nan"), -0.2], [0.0, 0.3, None]], marked=[(0, 2)],
                             row_marks=[10, None])
        self.assertEqual(record["kind"], "matrix")
        self.assertEqual(record["values"], [[0.1, None, -0.2], [0.0, 0.3, None]])
        self.assertEqual(record["marked"], [[0, 2]])
        self.assertEqual(core.colored_groups(record), set())
        with self.assertRaises(ValueError):
            core.matrix("m", "t", x_label="x", y_label="y", value_label="v", x=[1, 2], rows=["a"], values=[[1.0]])
        with self.assertRaises(ValueError):
            core.matrix("m", "t", x_label="x", y_label="y", value_label="v", x=[1], rows=["a"], values=[[1.0]],
                        row_marks=[1, 2])


if __name__ == "__main__":
    unittest.main()
