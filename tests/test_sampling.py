"""The shared sampling-quality functions (chromatin_studio/sampling.py).

Synthetic series with a known correlation time stand in for simulation
output, so every estimator is compared with a closed-form answer.
"""

import json
import math
import unittest

import numpy as np

from chromatin_studio import sampling


def ou_series(rng, replicas, samples, tau, start=0.0, mean=0.0):
    """Ornstein-Uhlenbeck (AR(1)) series with unit variance and correlation time tau samples."""
    a = math.exp(-1.0 / tau)
    noise = rng.standard_normal((replicas, samples)) * math.sqrt(1.0 - a * a)
    out = np.empty((replicas, samples))
    value = np.full(replicas, float(start)) if start is not None else rng.standard_normal(replicas)
    for i in range(samples):
        value = a * value + noise[:, i]
        out[:, i] = value
    return out + mean


class CorrelationTimes(unittest.TestCase):
    def test_integrated_time_matches_the_closed_form(self):
        rng = np.random.default_rng(1)
        tau = 20.0
        values = ou_series(rng, 16, 20000, tau, start=None)
        expected = 0.5 + 1.0 / (math.exp(1.0 / tau) - 1.0)     # exact for exp(-k / tau)
        result = sampling.integrated_time(values, sample_interval=0.5)
        self.assertTrue(result["resolved"])
        self.assertAlmostEqual(result["tau_int"] / 0.5, expected, delta=0.1 * expected)

    def test_short_series_is_not_resolved(self):
        rng = np.random.default_rng(2)
        values = ou_series(rng, 2, 60, 400.0, start=None)
        self.assertFalse(sampling.integrated_time(values)["resolved"])

    def test_vector_relaxation_finds_the_one_over_e_time(self):
        rng = np.random.default_rng(3)
        tau = 25.0
        flat = ou_series(rng, 4 * 6 * 3, 8000, tau, start=None)
        vectors = flat.reshape(4, 6, 3, 8000).transpose(0, 3, 1, 2)   # (replicas, samples, pairs, 3)
        result = sampling.vector_relaxation(vectors, sample_interval=2.0)
        self.assertTrue(result["resolved"])
        self.assertAlmostEqual(result["tau"], 2.0 * tau, delta=0.1 * 2.0 * tau)
        self.assertGreater(result["duration_over_tau"], sampling.RESOLVED_TAU)

    def test_vector_that_never_turns_over_is_not_resolved(self):
        rng = np.random.default_rng(4)
        frozen = rng.standard_normal((2, 1, 5, 3)) + 0.05 * rng.standard_normal((2, 200, 5, 3))
        result = sampling.vector_relaxation(frozen)
        self.assertIsNone(result["tau"])
        self.assertFalse(result["resolved"])
        self.assertIsNotNone(result["lower_bound"])

    def test_blocked_error_matches_the_replica_error(self):
        rng = np.random.default_rng(5)
        tau = 10.0
        samples = 1 << 15
        true_sem = math.sqrt((1.0 + math.exp(-1.0 / tau)) / (1.0 - math.exp(-1.0 / tau)) / samples)
        estimates = [sampling.block_sem(ou_series(rng, 1, samples, tau, start=None)[0]) for _ in range(8)]
        self.assertTrue(all(e["converged"] for e in estimates))
        self.assertAlmostEqual(np.mean([e["sem"] for e in estimates]), true_sem, delta=0.2 * true_sem)
        naive = estimates[0]["levels"][0]["sem"]
        self.assertGreater(estimates[0]["sem"], 3.0 * naive)       # frames are not independent samples


class Replicas(unittest.TestCase):
    def test_replica_statistics(self):
        result = sampling.replica_stats([1.0, 2.0, 3.0, 4.0])
        self.assertAlmostEqual(result["mean"], 2.5)
        self.assertAlmostEqual(result["sem"], math.sqrt(5.0 / 3.0) / 2.0)
        self.assertAlmostEqual(result["ci_high"] - result["mean"], 3.182446 * result["sem"], places=4)
        self.assertAlmostEqual(result["sem_relative_uncertainty"], 1.0 / math.sqrt(6.0))
        self.assertIsNone(sampling.replica_stats([1.0])["sem"])

    def test_rhat_separates_converged_from_unconverged(self):
        rng = np.random.default_rng(6)
        converged = ou_series(rng, 8, 4000, 5.0, start=None)
        self.assertLess(sampling.split_rhat(converged), 1.02)
        offset = converged + np.arange(8)[:, None] * 0.5           # replicas stuck at different means
        self.assertGreater(sampling.split_rhat(offset), sampling.MAX_RHAT)

    def test_drift_is_found_in_a_run_that_starts_far_away(self):
        rng = np.random.default_rng(7)
        relaxing = ou_series(rng, 8, 400, 150.0, start=6.0)        # production shorter than 3 tau
        stationary = ou_series(rng, 8, 4000, 5.0, start=None)
        self.assertGreater(abs(sampling.series_diagnostics(relaxing)["drift_z"]), 3.0)
        result = sampling.series_diagnostics(stationary, sample_interval=0.1)
        self.assertLess(abs(result["drift_z"]), 3.5)
        self.assertEqual(result["n"], 8)
        self.assertAlmostEqual(result["n_eff"], 8 * 4000 / (2 * 5.5), delta=0.25 * 8 * 4000 / 11)
        self.assertIsNone(sampling.series_diagnostics(stationary[:2])["drift_z"])

    def test_compare(self):
        result = sampling.compare(10.0, 0.3, 9.0, 0.4)
        self.assertAlmostEqual(result["z"], 2.0)
        self.assertAlmostEqual(result["relative_difference"], 1.0 / 9.5)

    def test_equilibrated_separation(self):
        separations = np.array([10.0, 20.0, 40.0])
        taus = 0.5 * separations ** 2                               # Rouse-like
        result = sampling.equilibrated_separation(separations, taus, burn_in=5 * 800.0, production=10 * 200.0)
        self.assertAlmostEqual(result["equilibrated_to_kb"], 20.0, places=6)   # production is the limit
        self.assertAlmostEqual(result["exponent"], 2.0, places=6)
        self.assertFalse(result["extrapolated"])
        single = sampling.equilibrated_separation([10.0], [50.0], burn_in=1e9, production=10 * 5000.0)
        self.assertAlmostEqual(single["equilibrated_to_kb"], 100.0, places=6)
        self.assertTrue(single["extrapolated"])
        self.assertIn("assumed", single["note"])


class CheckPower(unittest.TestCase):
    def test_a_pass_through_the_noise_allowance_is_inconclusive(self):
        noisy = {"observed": 1.3, "expected": 1.0, "sem": 0.15, "tolerance": 0.05, "deviation": 0.3,
                 "passed": True, "rule": "|observed - expected| <= max(tolerance x |expected|, 3 x sem)"}
        result = sampling.check_power(noisy)
        self.assertEqual(result["verdict"], "inconclusive")
        self.assertTrue(result["passed_by_noise_allowance"])
        sharp = dict(noisy, observed=1.01, sem=0.01, deviation=0.01)
        self.assertEqual(sampling.check_power(sharp)["verdict"], "tested")

    def test_interval_checks(self):
        wide = {"observed": 0.5, "sem": 0.2, "low": 0.3, "high": 0.7, "passed": True, "rule": "inside stated interval"}
        self.assertEqual(sampling.check_power(wide)["verdict"], "inconclusive")
        self.assertEqual(sampling.check_power(dict(wide, sem=0.05))["verdict"], "tested")
        one_sided = {"observed": 0.04, "sem": 0.005, "low": 0.001, "high": None, "passed": True,
                     "rule": "inside stated interval"}
        self.assertEqual(sampling.check_power(one_sided)["verdict"], "tested")
        self.assertEqual(sampling.check_power({"observed": 1.0, "sem": None})["verdict"], "unknown")


class Grade(unittest.TestCase):
    full = dict(kind="steady_state", scale="research", tau=100.0, tau_source="measured", tau_resolved=True,
                burn_in=500.0, production=1000.0, replicas=8, independent_starts=True, drift_z=0.4,
                start_z=-1.1, rhat=1.03, timestep_z=0.9, size_z=1.5, precision_ratio=0.3, provenance_clean=True)

    def status(self, block, identifier):
        return next(c["status"] for c in block["criteria"] if c["id"] == identifier)

    def test_everything_met_is_research_grade(self):
        block = sampling.grade(**self.full)
        self.assertEqual(block["label"], "research_grade")
        self.assertEqual(block["unmet"], [])
        self.assertEqual(block["standard_version"], sampling.STANDARD_VERSION)
        self.assertEqual(self.status(block, "control"), "not_applicable")
        json.dumps(block, allow_nan=False)

    def test_each_shortfall_makes_it_preliminary(self):
        cases = {"relaxation_time": dict(tau_source="assumed"), "burn_in": dict(burn_in=499.0),
                 "production": dict(production=900.0), "replicas": dict(replicas=7),
                 "stationarity": dict(drift_z=2.5), "starts": dict(start_z=-2.1), "time_step": dict(timestep_z=3.0),
                 "system_size": dict(size_z=2.2), "precision": dict(precision_ratio=0.6),
                 "provenance": dict(provenance_clean=False)}
        for identifier, change in cases.items():
            block = sampling.grade(**{**self.full, **change})
            self.assertEqual(block["label"], "preliminary", identifier)
            self.assertEqual(block["unmet"], [identifier])
            self.assertIn(identifier, block["summary"])

    def test_missing_facts_are_not_assessed(self):
        block = sampling.grade(replicas=2, production=10.0)
        self.assertEqual(block["label"], "preliminary")
        self.assertEqual(self.status(block, "relaxation_time"), "not_assessed")
        self.assertEqual(self.status(block, "replicas"), "not_met")
        self.assertEqual(self.status(block, "time_step"), "not_assessed")

    def test_unresolved_measurement_and_shared_starts(self):
        block = sampling.grade(**{**self.full, "tau_resolved": False})
        self.assertEqual(self.status(block, "relaxation_time"), "not_met")
        block = sampling.grade(**{**self.full, "independent_starts": False})
        self.assertEqual(self.status(block, "replicas"), "not_met")
        block = sampling.grade(**{**self.full, "rhat": 1.3})
        self.assertEqual(self.status(block, "stationarity"), "not_met")

    def test_reference_numbers_need_sixteen_replicas(self):
        self.assertEqual(sampling.grade(**{**self.full, "reference": True})["label"], "preliminary")
        self.assertEqual(sampling.grade(**{**self.full, "reference": True, "replicas": 16})["label"], "research_grade")

    def test_smoke_is_never_evidence(self):
        self.assertEqual(sampling.grade(**{**self.full, "scale": "smoke"})["label"], "smoke")

    def test_size_by_wall_onset(self):
        facts = {k: v for k, v in self.full.items() if k != "size_z"}
        inside = sampling.grade(**facts, largest_separation_kb=30.0, wall_onset_kb=34.0)
        self.assertEqual(inside["label"], "research_grade")
        self.assertEqual(inside["equilibrated_to_kb"], 30.0)
        outside = sampling.grade(**facts, largest_separation_kb=125.0, wall_onset_kb=34.0)
        self.assertEqual(outside["unmet"], ["system_size"])

    def test_relaxation_kind(self):
        block = sampling.grade(kind="relaxation", tau=1000.0, tau_source="measured", tau_resolved=True,
                               production=1200.0, replicas=8, independent_starts=True, timestep_z=0.2, size_z=0.1,
                               precision_ratio=0.2, provenance_clean=True)
        self.assertEqual(block["label"], "research_grade")
        for identifier in ("burn_in", "stationarity", "starts"):
            self.assertEqual(self.status(block, identifier), "not_applicable")
        short = sampling.grade(kind="relaxation", tau=10000.0, tau_source="analytical", production=1280.0,
                               replicas=2, independent_starts=True)
        self.assertIn("production", short["unmet"])

    def test_paired_kind_needs_a_clean_control(self):
        self.assertEqual(sampling.grade(**{**self.full, "kind": "paired"})["unmet"], ["control"])
        self.assertEqual(sampling.grade(**{**self.full, "kind": "paired", "control_clean": True})["label"],
                         "research_grade")
        self.assertEqual(sampling.grade(**{**self.full, "kind": "paired", "control_clean": False})["label"],
                         "preliminary")

    def test_several_observables_share_the_error_rate(self):
        self.assertEqual(sampling.grade(**{**self.full, "drift_z": 2.5})["label"], "preliminary")
        self.assertEqual(sampling.grade(**{**self.full, "drift_z": 2.5, "tests": 10})["label"], "research_grade")

    def test_a_documented_check_of_an_old_run_counts_and_stays_visible(self):
        facts = {k: v for k, v in self.full.items() if k != "timestep_z"}
        self.assertEqual(sampling.grade(**facts)["unmet"], ["time_step"])
        block = sampling.grade(**facts, recorded={"time_step": "MSD within 0.5% at dt/2 and dt/4"})
        self.assertEqual(block["label"], "research_grade")
        record = next(c for c in block["criteria"] if c["id"] == "time_step")
        self.assertEqual(record["found"], "recorded")
        with self.assertRaises(ValueError):
            sampling.grade(**self.full, recorded={"replicas": "plenty"})
        with self.assertRaises(ValueError):
            sampling.grade(**self.full, recorded={"time_step": ""})

    def test_not_applicable_needs_a_reason_and_cannot_waive_the_core(self):
        facts = {k: v for k, v in self.full.items() if k != "size_z"}
        block = sampling.grade(**facts, not_applicable={"system_size": "1D lattice, no confinement"})
        self.assertEqual(block["label"], "research_grade")
        with self.assertRaises(ValueError):
            sampling.grade(**self.full, not_applicable={"replicas": "one is enough"})
        with self.assertRaises(ValueError):
            sampling.grade(**self.full, not_applicable={"system_size": " "})
        with self.assertRaises(ValueError):
            sampling.grade(kind="other")


if __name__ == "__main__":
    unittest.main()
