"""The check of whether time windows of one replica are independent samples
(docs/paper/analysis/window_independence.py), on synthetic series with a known answer,
and the stored result of the research-scale CTCF scan against the paper's collected report."""

import importlib.util
import json
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "paper" / "data"
SCRIPT = ROOT / "docs" / "paper" / "analysis" / "window_independence.py"


def load_script():
    spec = importlib.util.spec_from_file_location("window_independence", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class WindowIndependenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tool = load_script()

    def test_independent_windows_give_a_ratio_of_one(self):
        rng = np.random.default_rng(1)
        values = rng.normal(size=(16, 16, 400))
        self.assertAlmostEqual(float(np.mean(self.tool.variance_ratio(values))), 1.0, delta=0.05)
        # The pooled lag-1 estimate of 16 centred windows is biased to -1/16; the shuffle reference carries it.
        self.assertAlmostEqual(float(np.mean(self.tool.lag_one(values))), -1.0 / 16.0, delta=0.01)
        result = self.tool.independence(values, np.random.default_rng(2), 200)
        self.assertGreater(result["variance_ratio_p"], 0.01)
        self.assertAlmostEqual(result["standard_error_factor"], 1.0, delta=0.05)
        self.assertEqual(result["entries"], 400)

    def test_a_replica_offset_and_serial_correlation_are_found(self):
        rng = np.random.default_rng(3)
        offset = rng.normal(size=(16, 1, 400)) * 0.5            # every window of a replica shares it
        values = rng.normal(size=(16, 16, 400)) + offset
        result = self.tool.independence(values, np.random.default_rng(4), 200)
        self.assertAlmostEqual(result["variance_ratio"], 1.0 + 16 * 0.25, delta=0.6)
        self.assertLess(result["variance_ratio_p"], 0.01)
        noise = rng.normal(size=(16, 17, 400))
        serial = noise[:, 1:] + 0.5 * noise[:, :-1]             # lag-1 correlation 0.4
        found = self.tool.independence(serial, np.random.default_rng(5), 200)
        self.assertGreater(found["lag1_excess"], 0.25)
        self.assertLess(found["lag1_p"], 0.01)
        self.assertGreater(found["standard_error_factor"], 1.2)

    def test_expected_correlation_of_long_windows(self):
        # Windows much longer than the memory: tau / (2 T) to leading order.
        self.assertAlmostEqual(self.tool.block_mean_correlation(100.0), 1.0 / 198.0, places=6)
        self.assertGreater(self.tool.block_mean_correlation(1.0), self.tool.block_mean_correlation(10.0))

    def test_recurrence_counts_only_entries_with_the_same_sign(self):
        def report(significant, delta):
            return {"perturbations": [{"id": "p"}],
                    "observables": {"x": {"rows": {"p": {"significant": significant, "delta": delta,
                                                         "distance_kb": [10.0, 50.0, 150.0, 400.0]}}}}}
        scan = report([0, 1, 2], [-1.0, -1.0, 1.0, 0.0])
        companion = report([0, 1, 2, 3], [-1.0, 1.0, 1.0, 1.0])
        found = self.tool.recurrence(scan, companion, "x")
        self.assertEqual(found["near"], {"scan": 2, "companion": 2, "both": 1})
        self.assertEqual(found["far"], {"scan": 1, "companion": 2, "both": 1})
        self.assertEqual(found["farthest_in_both_kb"], 150.0)

    def test_stored_result_matches_the_collected_report(self):
        stored = json.loads((DATA / "influence-window-independence.json").read_text(encoding="utf-8"))
        report = json.loads((DATA / "component-region_influence_ctcf.json").read_text(encoding="utf-8"))
        scan = report["summary"]["ctcf_scan"]
        window = stored["cases"]["ctcf_scan"]["counts"]["window"]
        # With windows as the unit the script must return the study's own counts.
        self.assertEqual(window["direct_hits"], scan["direct_hits"])
        self.assertEqual(window["control_entries_passing"], scan["control_entries_passing"])
        self.assertEqual(window["loop_coverage_significant"], scan["loop_coverage_significant"])
        self.assertEqual(window["loop_coverage_within_100kb"], scan["loop_coverage_within_100kb"])
        self.assertEqual(window["samples"], scan["samples"])
        self.assertEqual(stored["cases"]["ctcf_scan"]["counts"]["replicate"]["samples"], scan["replicates"])
        self.assertEqual(report["summary"]["sampling_results"]["ctcf_scan"]["label"], "research_grade")
        # The comparisons behind the label stay within the standard's limit with the replicate as the unit.
        self.assertLess(stored["half_interval_z_replica_unit"], stored["z_limit"])
        self.assertLess(stored["cases"]["ctcf_scan"]["stationarity_z_replica_unit"], stored["z_limit"])


if __name__ == "__main__":
    unittest.main()
