"""Comparison records the cross-region studies hand to the research-grade standard
(chromatin_studio/components/grade_records.py), and the graders that use them."""

import unittest

import numpy as np

from chromatin_studio import sampling
from chromatin_studio.components import grade_records, region_influence, runner


def quiet(*_args, **_kwargs):
    return None


class RecordTests(unittest.TestCase):
    def test_record_between_carries_name_sign_and_welch_freedom(self):
        rng = np.random.default_rng(5)
        a, b = rng.normal(1.0, 0.1, 8), rng.normal(0.0, 0.1, 8)
        record = grade_records.record_between(a, b, "rate")
        self.assertEqual(record["observable"], "rate")
        self.assertGreater(record["z"], 5.0)                      # a against b: positive when a is larger
        self.assertTrue(7.0 <= record["degrees_of_freedom"] <= 14.0)
        self.assertIsNotNone(record["relative_difference"])
        # Unequal groups: the freedom follows the noisier, smaller group.
        wide = grade_records.record_between(rng.normal(0, 1.0, 3), rng.normal(0, 0.01, 40), "x")
        self.assertLess(wide["degrees_of_freedom"], 2.5)
        self.assertIsNone(grade_records.record_between([1.0], [1.0, 2.0], "x"))
        self.assertIsNone(grade_records.record_between([1.0, None, float("nan")], [1.0, 2.0], "x"))

    def test_paired_drift_uses_one_value_per_replica(self):
        rng = np.random.default_rng(6)
        steady = rng.normal(0.0, 1.0, (8, 16))
        record = grade_records.paired_drift_record(steady, "legs")
        self.assertEqual(record["degrees_of_freedom"], 7)
        self.assertLess(abs(record["z"]), sampling.z_limit(1, 7))
        rising = steady + np.where(np.arange(16) >= 8, 3.0, 0.0)[None, :]
        self.assertGreater(grade_records.paired_drift_record(rising, "legs")["z"], sampling.z_limit(1, 7))
        self.assertIsNone(grade_records.paired_drift_record(steady[:2], "legs"))      # two replicas: no error of the error
        self.assertIsNone(grade_records.paired_drift_record(steady[:, :1], "legs"))

    def test_drift_record_and_empty_lists(self):
        values = np.random.default_rng(7).normal(size=(6, 40))
        found = sampling.series_diagnostics(values, 1.0)
        record = grade_records.drift_record(found, "contacts")
        self.assertEqual(record["degrees_of_freedom"], 5)
        self.assertEqual(record["z"], found["drift_z"])
        self.assertIsNone(grade_records.drift_record({"drift_z": None}, "contacts"))
        self.assertIsNone(grade_records.records([None, None]))
        self.assertEqual(grade_records.records([None, record]), [record])

    def test_few_replicas_get_the_wider_limit_and_many_the_normal_one(self):
        # A comparison of 8 against 8 replicas at |z| 2.1: within Student's t, outside the normal limit.
        record = {"observable": "x", "z": 2.1, "degrees_of_freedom": 14.0, "relative_difference": 0.2,
                  "relative_combined_sem": 0.1}
        facts = dict(kind="steady_state", tau=1.0, tau_source="analytical", burn_in=10.0, production=100.0, replicas=8,
                     independent_starts=True)
        by_t = sampling.grade(**facts, start_checks=[record])
        by_normal = sampling.grade(**facts, start_checks=[dict(record, degrees_of_freedom=None)])
        status = lambda block: next(c["status"] for c in block["criteria"] if c["id"] == "starts")  # noqa: E731
        self.assertEqual(status(by_t), "met")
        self.assertEqual(status(by_normal), "not_met")


class CtcfGraderTests(unittest.TestCase):
    def test_scan_is_graded_with_the_replicate_as_the_unit(self):
        params = dict(runner.parameters("region_influence", "smoke"), replicas=3, ctcf_half_interval=True,
                      scale_name="research")
        params["ctcf"] = dict(params["ctcf"], windows=4, reaction_interval=params["ctcf"].get("reaction_interval", 4.0))
        scan = [case for case in region_influence.cases(params) if case["id"].startswith("ctcf_scan")]
        self.assertEqual([case["id"] for case in scan], ["ctcf_scan", "ctcf_scan_half_interval"])
        results = [{"case": case, "replica": replica, "complete": True,
                    "observables": region_influence.simulate(params, case, params["seed"] + 1000 * index + replica, quiet)}
                   for index, case in enumerate(scan) for replica in range(3)]
        analysis = region_influence.analyze(params, results)
        grade = analysis["summary"]["sampling_results"]["ctcf_scan"]
        self.assertEqual(grade["error_unit"], "replicate")
        criteria = {c["id"]: c for c in grade["criteria"]}
        # Three replicates: the drift has 2 degrees of freedom, the comparison between the two runs its own.
        self.assertIn(criteria["stationarity"]["status"], ("met", "not_met"))
        self.assertIn("Student's t, 2 degrees of freedom", criteria["stationarity"]["required"])
        self.assertIn(criteria["time_step"]["status"], ("met", "not_met"))
        self.assertIn("Student's t", criteria["time_step"]["required"])
        self.assertEqual(grade["standard_version"], sampling.STANDARD_VERSION)


if __name__ == "__main__":
    unittest.main()
