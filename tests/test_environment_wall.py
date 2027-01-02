"""The read-only analysis of a finished ``environment_size`` run
(docs/paper/analysis/environment_wall.py): the sum rule on points with a known answer, the onset
finder, and the stored result against the paper's collected report of the same run."""

import importlib.util
import json
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "paper" / "data"
SCRIPT = ROOT / "docs" / "paper" / "analysis" / "environment_wall.py"


def load_script():
    spec = importlib.util.spec_from_file_location("environment_wall", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def curve_of(points):
    """Mean-square distance at every separation along the chain, and the squared radius of gyration."""
    n = len(points)
    r2 = np.array([np.mean(np.sum((points[s:] - points[:-s]) ** 2, axis=1)) for s in range(1, n)])
    return np.arange(1, n, dtype=float), r2, float(np.mean(np.sum((points - points.mean(axis=0)) ** 2, axis=1)))


class EnvironmentWallTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tool = load_script()

    def test_pair_sum_is_fixed_by_the_radius_of_gyration(self):
        # Sum over distinct pairs = N^2 Rg^2, exact for any set of points, a walk or unrelated points.
        rng = np.random.default_rng(1)
        for points in (np.cumsum(rng.normal(size=(120, 3)), axis=0), rng.uniform(-3, 3, size=(120, 3))):
            separations, r2, rg2 = curve_of(points)
            ratio, required, share = self.tool.sum_rule(separations, r2, rg2, len(points), 60)
            self.assertAlmostEqual(ratio, 1.0, places=10)
            weights = len(points) - separations
            far = separations >= 60
            self.assertAlmostEqual(required, float(np.sum(weights[far] * r2[far]) / weights[far].sum()), places=8)
            self.assertAlmostEqual(share, float(weights[~far].sum() / weights.sum()), places=12)

    def test_near_pairs_of_a_chain_push_far_pairs_above_the_average(self):
        # A compact chain: close along the chain means close in space, so the far pairs lie above 2 Rg^2.
        rng = np.random.default_rng(2)
        values = []
        for _ in range(200):
            points = np.cumsum(rng.normal(size=(200, 3)), axis=0)
            separations, r2, rg2 = curve_of(points)
            values.append(self.tool.sum_rule(separations, r2, rg2, 200, 100)[1] / (2.0 * rg2))
        self.assertGreater(float(np.mean(values)), 1.5)

    def test_a_curve_recorded_at_some_separations_is_interpolated(self):
        separations = np.arange(1, 200)
        recorded = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0])
        values = self.tool.on_every_separation(recorded, 3.0 * recorded ** 1.1, separations)
        inside = separations <= 64
        np.testing.assert_allclose(values[inside], 3.0 * separations[inside] ** 1.1, rtol=1e-12)
        np.testing.assert_allclose(values[~inside], values[inside][-1], rtol=1e-12)

    def test_first_above(self):
        x = np.array([1.0, 2.0, 4.0, 8.0])
        self.assertIsNone(self.tool.first_above(x, [1.0, 1.0, 1.0, 1.0], 1.1))
        self.assertEqual(self.tool.first_above(x, [1.2, 1.0, 1.0, 1.0], 1.1), 1.0)
        self.assertAlmostEqual(self.tool.first_above(x, [1.0, 1.0, 1.2, 1.3], 1.1), 2.0 * 2.0 ** 0.5, places=12)

    def test_stored_result_agrees_with_the_collected_report(self):
        stored = json.loads((DATA / "environment-size-wall.json").read_text(encoding="utf-8"))
        report = json.loads((DATA / "component-environment_size.json").read_text(encoding="utf-8"))
        self.assertEqual(stored["scale"], report["scale"])
        checks = {entry["id"]: entry for entry in report["checks"]}
        for name, block in stored["cases"].items():
            self.assertAlmostEqual(block["distance_onset_kb"], report["summary"]["cases"][name]["onset_separation"], places=9)
            far = block.get("long_range")
            if far and far["sized_for_whole_chain"]:
                # The study's own saturation check is this number.
                self.assertAlmostEqual(far["far_r2_over_six_fifths_r2"], checks[f"{name}_saturation"]["observed"], places=9)
            if far:
                # The sum rule holds in the run, and the chain is larger than a uniform sphere of the nominal radius.
                self.assertLess(abs(far["pair_mean_over_two_rg2"] - 1.0), 4.0 * far["pair_mean_over_two_rg2_sem"])
                self.assertGreater(block["rg2_over_uniform_sphere"], 1.0)
        # The study tests saturation exactly where this analysis marks a whole-chain run.
        whole = {name for name, block in stored["cases"].items() if (block.get("long_range") or {}).get("sized_for_whole_chain")}
        self.assertEqual({f"{name}_saturation" for name in whole}, {key for key in checks if key.endswith("_saturation")})

    def test_stored_result_holds_no_machine_path(self):
        for name in ("environment-size-wall.json", "component-environment_size.json"):
            text = (DATA / name).read_text(encoding="utf-8")
            self.assertNotIn(":/Users", text)
            self.assertNotIn(":\\\\Users", text)


if __name__ == "__main__":
    unittest.main()
