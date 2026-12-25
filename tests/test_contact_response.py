"""Contact-to-activity response functions and the Zuin 2022 reference files."""

import copy
import csv
import json
import math
import pickle
import unittest

import numpy as np

from chromatin_studio.contact_response import fit, mean_expression, step_factor
from chromatin_studio.engine import Simulation
from chromatin_studio.loci import REFERENCES
from chromatin_studio.schema import ConfigError, checked_config, preset_config
from chromatin_studio.transcription import sample_regulatory_steps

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


def _stepped_model(**overrides):
    """The default 1 kb model with its enhancer next to the promoter and the steps response."""
    config = preset_config("coarse_1kb")
    for region in config["regulatory_regions"]:
        if region["kind"] == "enhancer":
            region.update(start=770, end=772, contact_radius=5.0, contact_response="steps", regulatory_steps=3,
                          step_forward_rate=20.0, step_backward_rate=0.5)
            region.update(overrides)
    return config


class RegulatoryStepsTests(unittest.TestCase):
    def test_sampler_matches_the_stationary_formula(self):
        # Constant contact: the chain is full a^n (1 - a) / (1 - a^(n + 1)) of the time, a = forward / backward.
        rng = np.random.default_rng(11)
        for steps, forward, backward in ((1, 1.0, 2.0), (4, 3.0, 2.0), (5, 1.0, 1.0)):
            with self.subTest(steps=steps, forward=forward):
                state, full, intervals = 0, 0, 40000
                for _ in range(intervals):
                    state = sample_regulatory_steps(rng, state, steps, forward, backward, 0.5)
                    full += state == steps
                expected = step_factor(1.0, forward / backward, steps)
                self.assertLess(abs(full / intervals - expected), 0.02)

    def test_fast_contacts_act_through_their_probability(self):
        # Contact switching much faster than the steps: only p x forward matters.
        rng = np.random.default_rng(12)
        steps, forward, backward, p, state, full, intervals = 3, 20.0, 5.0, 0.4, 0, 0, 400000
        for _ in range(intervals):
            state = sample_regulatory_steps(rng, state, steps, forward if rng.random() < p else 0.0, backward, 0.0025)
            full += state == steps
        self.assertLess(abs(full / intervals - step_factor(p, forward / backward, steps)), 0.03)

    def test_sampler_limits_and_errors(self):
        rng = np.random.default_rng(1)
        self.assertEqual(sample_regulatory_steps(rng, 2, 4, 0.0, 0.0, 10.0), 2)
        self.assertEqual(sample_regulatory_steps(rng, 0, 4, 1000.0, 0.0, 10.0), 4)
        self.assertEqual(sample_regulatory_steps(rng, 4, 4, 0.0, 1000.0, 10.0), 0)
        for arguments in ((5, 4, 1.0, 1.0, 1.0), (0, 4, -1.0, 1.0, 1.0), (0, 4, 1.0, float("nan"), 1.0)):
            with self.assertRaises(ValueError):
                sample_regulatory_steps(rng, *arguments)

    def test_default_models_keep_the_linear_rule_and_their_random_stream(self):
        plain = preset_config("coarse_1kb")
        named = copy.deepcopy(plain)
        for region in named["regulatory_regions"]:
            region["contact_response"] = "linear"
        a, b = Simulation(checked_config(plain)), Simulation(checked_config(named))
        self.assertEqual(a._regulatory_steps, {})
        a.step(20)
        b.step(20)
        self.assertTrue(np.array_equal(a.positions, b.positions))
        self.assertEqual(a.rng.bit_generator.state, b.rng.bit_generator.state)
        self.assertTrue(all(r["contact_response"] == "linear" and r["steps_completed"] is None
                            for r in a.regulation_state()["regions"]))

    def test_steps_gate_the_enhancer_instead_of_contact(self):
        simulation = Simulation(checked_config(_stepped_model()))
        # Stand-in for one bound factor at the enhancer, so the test does not wait for a binding event.
        simulation._region_recruitment = lambda region, context: ({0: {771}}, {})
        record = next(r for r in simulation.regulation_state()["regions"] if r["kind"] == "enhancer")
        self.assertTrue(record["contact"] and record["signal"] > 0)
        state = simulation.rng.bit_generator.state
        for completed, active in ((0, False), (2, False), (3, True)):
            simulation._regulatory_steps[record["id"]] = completed
            now = next(r for r in simulation.regulation_state()["regions"] if r["kind"] == "enhancer")
            self.assertEqual(now["steps_completed"], completed)
            self.assertEqual(now["active"], active)
            self.assertEqual(now["activation_contribution"] > 0, active)
        self.assertEqual(simulation.rng.bit_generator.state, state)          # reading the state draws nothing

    def test_steps_fill_under_contact_and_survive_a_saved_copy(self):
        simulation = Simulation(checked_config(_stepped_model(step_forward_rate=1000.0, step_backward_rate=0.0)))
        simulation.step(30)                       # contact is near certain at this radius; no backward steps
        self.assertEqual(simulation._regulatory_steps, {"gene_a_enhancer": 3})
        restored = pickle.loads(pickle.dumps(simulation))
        self.assertEqual(restored._regulatory_steps, simulation._regulatory_steps)
        simulation.step(5)
        restored.step(5)
        self.assertTrue(np.array_equal(simulation.positions, restored.positions))

    def test_validation_of_the_steps_options(self):
        checked_config(_stepped_model())
        for overrides in ({"contact_response": "sigmoid"}, {"regulatory_steps": 0}, {"regulatory_steps": 2.5},
                          {"step_forward_rate": -1.0}, {"step_backward_rate": None}):
            with self.subTest(overrides=overrides), self.assertRaises(ConfigError):
                checked_config(_stepped_model(**overrides))
        on_promoter = preset_config("coarse_1kb")
        for region in on_promoter["regulatory_regions"]:
            if region["kind"] == "promoter":
                region.update(contact_response="steps", regulatory_steps=3, step_forward_rate=1.0, step_backward_rate=1.0)
        with self.assertRaises(ConfigError):
            checked_config(on_promoter)


if __name__ == "__main__":
    unittest.main()
