"""Contact-to-activity response functions and the Zuin 2022 reference files."""

import csv
import json
import math
import unittest

import numpy as np

from chromatin_studio.contact_response import fit, mean_expression, step_factor
from chromatin_studio.loci import REFERENCES

ZUIN = REFERENCES / "zuin2022"


class ContactResponseTests(unittest.TestCase):
    def test_step_factor_limits(self):
        # One step is a simple occupancy; many steps make a threshold near a = 1.
        self.assertAlmostEqual(step_factor(0.25, 2.0, 1), 0.5 / 1.5)
        self.assertAlmostEqual(step_factor(0.5, 2.0, 4), 1 / 5)                 # a = 1
        self.assertEqual(step_factor(0.0, 9.0, 5), 0.0)
        self.assertTrue(step_factor(0.05, 9.0, 5) < 0.05 < 0.5 < step_factor(1.0, 9.0, 5))

    def test_models_agree_at_the_ends_and_differ_between(self):
        parameters = [60.0, 0.02, 4.0]
        for model, extra, steps in (("linear", [], None), ("slow_contact", [], None), ("hill", [0.003, 3.0], None)):
            with self.subTest(model=model):
                low, high = mean_expression(model, parameters + extra, [0.0, 1.0], steps)
                self.assertTrue(math.isclose(low, 60 * 0.02 / 1.02, rel_tol=1e-6))
                self.assertTrue(math.isclose(high, 60 * 4 / 5, rel_tol=0.01))
        middle = {m: float(mean_expression(m, parameters + e, [0.05])[0])
                  for m, e in (("linear", []), ("slow_contact", []), ("hill", [0.003, 3.0]))}
        self.assertTrue(middle["slow_contact"] < middle["hill"] < middle["linear"])

    def test_fit_recovers_a_hill_response(self):
        rng = np.random.default_rng(4)
        p = np.concatenate([[0.0] * 3, rng.uniform(0.03, 1.0, 80)])
        truth = [70.0, 0.03, 3.0, 0.004, 3.0]
        y = mean_expression("hill", truth, p) + rng.normal(0, 0.5, p.size)
        hill = fit("hill", p, y, starts=12, seed=1)
        linear = fit("linear", p, y, starts=6, seed=1)
        self.assertLess(hill["rms_residual"], 0.7)
        self.assertTrue(math.isclose(hill["parameters"]["h"], 3.0, rel_tol=0.25))
        self.assertGreater(linear["aic"] - hill["aic"], 50)

    def test_zuin_reference_matches_its_published_fit(self):
        reference = json.loads((ZUIN / "reference.json").read_text())
        with (ZUIN / "cell_lines.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 216)
        self.assertEqual(reference["cell_lines"], 216)
        self.assertEqual(sum(r["enhancer"] == "full_scr" for r in rows), 139)
        with (ZUIN / "binned.csv").open(newline="") as handle:
            binned = [r for r in csv.DictReader(handle) if r["enhancer"] == "full_scr"]
        p = np.array([float(r["contact_probability"]) for r in binned])
        y = np.array([float(r["mean_mrna"]) for r in binned])
        fitted = reference["published_fit"]["parameters"]["full_scr"]
        curve = mean_expression("steps", [fitted["initiation_rate"], fitted["k_on_basal"] / fitted["k_off"],
                                          fitted["k_on_enhanced"] / fitted["k_off"], fitted["beta"]], p,
                                int(fitted["regulatory_steps"]))
        # The authors' parameters reproduce the binned means they were fitted to.
        self.assertLess(float(np.sqrt(np.mean((curve - y) ** 2))), 5.5)
        stored = json.loads((ZUIN / "response_fit.json").read_text())
        by_model = {f["model"]: f for f in stored["fits"]["cell_lines"]}
        self.assertGreater(by_model["linear"]["aic_minus_best"], 10)
        self.assertGreater(by_model["slow_contact"]["aic_minus_best"], 10)


if __name__ == "__main__":
    unittest.main()
