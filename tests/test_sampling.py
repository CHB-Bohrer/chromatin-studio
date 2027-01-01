"""The shared sampling-quality functions (chromatin_studio/sampling.py).

Synthetic series with a known correlation time stand in for simulation
output, so every estimator is compared with a closed-form answer.
"""

import json
import math
import unittest

import numpy as np
from scipy import stats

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


class SmallDifference(unittest.TestCase):
    """Version 1.1 (owner's choice of 2026-12-30): a time-step or size difference that is clear
    but whose bound stays under 1% of the value counts as met and is reported with the number."""
    base = {k: v for k, v in Grade.full.items() if k not in ("timestep_z", "size_z")}

    def record(self, name, value, relative_difference, relative_sem):
        """A ``compare`` record of a case that differs from ``value`` by the given relative amounts."""
        other = value * (1.0 + relative_difference)
        sem = value * relative_sem / math.sqrt(2.0)
        return {"observable": name, **sampling.compare(other, sem, value, sem)}

    def criterion(self, block, identifier):
        return next(c for c in block["criteria"] if c["id"] == identifier)

    def contact_case(self, bond=(0.00052, 0.00006)):
        rng = np.random.default_rng(3)
        checks = [self.record(f"R2 at {s} kb", 10.0 * s, 0.004 * z, 0.004) for s, z in zip(range(2, 16), rng.uniform(-1.8, 1.8, 14))]
        return [self.record("R2 at 1 kb", 1.027, *bond)] + checks

    def test_a_clear_difference_of_a_twentieth_of_a_percent_is_met_and_reported(self):
        checks = self.contact_case()
        self.assertGreater(checks[0]["z"], 8.0)                                  # far outside any z limit
        block = sampling.grade(**self.base, timestep_checks=checks, size_z=0.3)
        found = self.criterion(block, "time_step")
        self.assertEqual(found["status"], "met")
        self.assertEqual([e["observable"] for e in found["small_differences"]], ["R2 at 1 kb"])
        self.assertEqual(block["label"], "research_grade")
        self.assertEqual(block["small_differences"][0]["criterion"], "time_step")
        self.assertAlmostEqual(block["small_differences"][0]["relative_difference"], 0.00052, places=5)
        self.assertIn("accepted as below 1%", block["summary"])
        self.assertIn("R2 at 1 kb", block["summary"])
        self.assertAlmostEqual(found["found"], checks[0]["z"], places=2)          # the worst z stays visible

    def test_the_bound_counts_not_the_difference(self):
        """0.9% +/- 0.1% could be 1.1%: not met. 0.7% +/- 0.1% is at most 0.9%: met."""
        for relative, status in ((0.009, "not_met"), (0.007, "met"), (-0.007, "met"), (0.02, "not_met")):
            block = sampling.grade(**self.base, timestep_checks=[self.record("slope", -1.2, relative, 0.001)], size_z=0.3)
            self.assertEqual(self.criterion(block, "time_step")["status"], status, relative)
        self.assertEqual(block["label"], "preliminary")
        self.assertIn("time_step", block["unmet"])
        self.assertEqual(block["small_differences"], [])

    def test_a_noisy_agreement_is_met_as_before_and_reports_nothing(self):
        block = sampling.grade(**self.base, timestep_checks=[self.record("contacts", 0.1, 0.05, 0.04)], size_z=0.3)
        found = self.criterion(block, "time_step")
        self.assertEqual((found["status"], found["small_differences"]), ("met", []))
        self.assertNotIn("accepted", block["summary"])

    def test_the_worst_of_several_shares_the_five_percent_level(self):
        checks = self.contact_case() + [self.record("contacts at 50 kb", 0.01, 2.5 * 0.05, 0.05)]     # z 2.5 of 16
        self.assertEqual(self.criterion(sampling.grade(**self.base, timestep_checks=checks, size_z=0.3), "time_step")["status"], "met")
        alone = sampling.grade(**self.base, timestep_checks=checks[-1:], size_z=0.3)
        self.assertEqual(self.criterion(alone, "time_step")["status"], "not_met")

    def test_size_has_the_same_route_and_the_other_checks_do_not(self):
        block = sampling.grade(**self.base, timestep_z=0.5, size_checks=self.contact_case())
        self.assertEqual(self.criterion(block, "system_size")["status"], "met")
        self.assertEqual(block["small_differences"][0]["criterion"], "system_size")
        for name, identifier in (("start_checks", "starts"), ("drift_checks", "stationarity")):
            block = sampling.grade(**self.base, timestep_z=0.5, size_z=0.3, **{name: self.contact_case()})
            found = self.criterion(block, identifier)                 # 0.052% at 8 standard errors: no route by size
            self.assertEqual((found["status"], block["small_differences"]), ("not_met", []))
            self.assertNotIn("small_differences", found)

    def test_a_bare_z_value_has_no_such_route(self):
        block = sampling.grade(**self.base, timestep_z=8.0, size_z=0.3)
        self.assertEqual(self.criterion(block, "time_step")["status"], "not_met")
        self.assertNotIn("small_differences", self.criterion(block, "time_step"))
        self.assertEqual(block["small_differences"], [])

    def test_nothing_run_and_no_scale(self):
        block = sampling.grade(**self.base, timestep_checks=[], size_z=0.3)
        self.assertEqual(self.criterion(block, "time_step")["status"], "not_assessed")
        zero = {"observable": "net flux", **sampling.compare(0.004, 0.0005, -0.004, 0.0005)}          # mean of |values| is tiny
        self.assertEqual(self.criterion(sampling.grade(**self.base, timestep_checks=[zero], size_z=0.3), "time_step")["status"], "not_met")
        exact = {"observable": "count", **sampling.compare(3.0, 0.0, 3.0, 0.0)}
        self.assertEqual(self.criterion(sampling.grade(**self.base, timestep_checks=[exact], size_z=0.3), "time_step")["status"], "met")


class FewReplicas(unittest.TestCase):
    """Version 1.2: with few replicas the standard error is itself uncertain, the statistic follows
    Student's t, and the limit of a comparison is the t quantile at the level of 2 standard errors."""
    base = {k: v for k, v in Grade.full.items() if k not in ("start_z", "drift_z")}

    def criterion(self, block, identifier):
        return next(c for c in block["criteria"] if c["id"] == identifier)

    def test_limits(self):
        self.assertEqual(sampling.z_limit(), 2.0)
        self.assertAlmostEqual(sampling.z_limit(15), 2.96, places=2)                    # unchanged without the degrees of freedom
        for tests, freedom, expected in ((1, 6, 2.52), (1, 14, 2.20), (15, 6, 4.79), (15, 14, 3.58), (9, 7, 4.02)):
            self.assertAlmostEqual(sampling.z_limit(tests, freedom), expected, places=2)
        self.assertAlmostEqual(sampling.z_limit(15, 1e7), sampling.z_limit(15), places=4)   # many replicas: the normal limit
        self.assertGreater(sampling.z_limit(1, 3), sampling.z_limit(1, 30))
        with self.assertRaises(ValueError):
            sampling.z_limit(1, 0.5)

    def test_the_limit_holds_the_error_rate_that_the_normal_limit_misses(self):
        """Two families of 4 sound replicas, 15 independent observables: how often the worst one is outside."""
        rng = np.random.default_rng(11)
        trials, tests, n = 20000, 15, 4
        a, b = rng.normal(size=(2, trials, tests, n))
        sem_a, sem_b = a.std(axis=2, ddof=1) / math.sqrt(n), b.std(axis=2, ddof=1) / math.sqrt(n)
        z = np.abs(a.mean(axis=2) - b.mean(axis=2)) / np.hypot(sem_a, sem_b)
        freedom = (sem_a ** 2 + sem_b ** 2) ** 2 / (sem_a ** 4 / (n - 1) + sem_b ** 4 / (n - 1))
        normal = np.mean((z > sampling.z_limit(tests)).any(axis=1))
        limit = stats.t.isf(stats.norm.sf(sampling.MAX_Z) / tests, freedom)
        self.assertAlmostEqual(sampling.z_limit(tests, freedom[0, 0]), limit[0, 0], places=10)
        student = np.mean((z > limit).any(axis=1))
        self.assertGreater(normal, 0.25)                    # about 1 sound run in 3 fails
        self.assertLess(student, 0.0455)                    # at most the level of 2 standard errors
        self.assertGreater(student, 0.015)                  # and not a test that cannot fail

    def test_compare_carries_the_degrees_of_freedom(self):
        self.assertIsNone(sampling.compare(1.0, 0.1, 1.1, 0.1)["degrees_of_freedom"])
        self.assertAlmostEqual(sampling.compare(1.0, 0.1, 1.1, 0.1, 4, 4)["degrees_of_freedom"], 6.0)
        self.assertAlmostEqual(sampling.compare(1.0, 0.1, 1.1, 0.0, 4, 16)["degrees_of_freedom"], 3.0)
        self.assertAlmostEqual(sampling.welch_freedom(0.1, 16, 0.1, 8), 0.0004 / (0.0001 / 15 + 0.0001 / 7))
        self.assertIsNone(sampling.welch_freedom(0.1, 1, 0.1, 8))
        self.assertIsNone(sampling.welch_freedom(0.0, 4, 0.0, 4))

    def test_drift_over_replicas_reports_its_degrees_of_freedom(self):
        found = sampling.series_diagnostics(ou_series(np.random.default_rng(5), 8, 400, 5.0))
        self.assertEqual(found["drift_degrees_of_freedom"], 7)

    def test_a_scalar_z_uses_the_wider_limit_only_when_told_the_degrees_of_freedom(self):
        as_before = sampling.grade(**self.base, start_z=3.57, drift_z=0.4, tests=15)
        self.assertEqual(self.criterion(as_before, "starts")["status"], "not_met")
        self.assertEqual(self.criterion(as_before, "starts")["required"], "|z| <= 2.96")
        told = sampling.grade(**self.base, start_z=3.57, start_freedom=6, drift_z=0.4, drift_freedom=7, tests=15)
        self.assertEqual(self.criterion(told, "starts")["status"], "met")
        self.assertIn("Student's t, 6 degrees of freedom", self.criterion(told, "starts")["required"])
        self.assertEqual(told["label"], "research_grade")
        many = sampling.grade(**self.base, start_z=3.57, start_freedom=14, drift_z=0.4, tests=15)     # 8 against 8: limit 3.58
        self.assertEqual(self.criterion(many, "starts")["status"], "met")
        clear = sampling.grade(**self.base, start_z=5.0, start_freedom=6, drift_z=0.4, tests=15)
        self.assertEqual((self.criterion(clear, "starts")["status"], clear["label"]), ("not_met", "preliminary"))
        one = sampling.grade(**self.base, start_z=0.4, drift_z=2.4, drift_freedom=7, tests=1)         # 8 replicas: limit 2.43
        self.assertEqual(self.criterion(one, "stationarity")["status"], "met")
        self.assertEqual(self.criterion(sampling.grade(**self.base, start_z=0.4, drift_z=2.4, tests=1), "stationarity")["status"], "not_met")

    def test_each_observable_is_judged_against_its_own_limit(self):
        def record(name, z, freedom):
            return {"observable": name, "z": z, "degrees_of_freedom": freedom}
        checks = [record(f"contacts at {s} kb", 0.5, 6.0) for s in range(2, 15)]
        loose, tight = record("R2 at 20 kb", 4.5, 3.2), record("R2 at 50 kb", 4.5, 6.0)      # limits 8.4 and 4.79 of 15
        block = sampling.grade(**self.base, drift_z=0.4, start_checks=checks + [loose, tight])
        found = self.criterion(block, "starts")
        self.assertEqual((found["status"], found["found"]), ("met", 4.5))
        self.assertIn("own limit", found["required"])
        block = sampling.grade(**self.base, drift_z=0.4, start_checks=checks + [loose, record("R2 at 50 kb", 4.5, 14.0)])
        found = self.criterion(block, "starts")
        self.assertEqual(found["status"], "not_met")
        self.assertIn("R2 at 50 kb", found["note"])
        self.assertNotIn("R2 at 20 kb", found["note"].split("not met:")[1])
        plain = sampling.grade(**self.base, drift_z=0.4, start_checks=[{"observable": "a", "z": 2.5}, {"observable": "b", "z": 0.1}],
                               start_freedom=6)
        self.assertEqual(self.criterion(plain, "starts")["status"], "met")                    # 2 tests at 6: limit 3.0
        self.assertEqual(self.criterion(sampling.grade(**self.base, drift_z=0.4, start_checks=[]), "starts")["status"], "not_assessed")

    def test_split_rhat_still_applies_to_drift_records(self):
        block = sampling.grade(**{**self.base, "rhat": 1.3}, start_z=0.4, drift_checks=[{"observable": "a", "z": 0.2, "degrees_of_freedom": 7}])
        self.assertEqual(self.criterion(block, "stationarity")["status"], "not_met")

    def test_time_step_records_use_their_degrees_of_freedom_and_keep_the_small_route(self):
        base = {k: v for k, v in Grade.full.items() if k not in ("timestep_z", "size_z")}
        wide = {"observable": "contacts", **sampling.compare(1.05, 0.01, 1.0, 0.01, 4, 4)}       # z 3.54, 6 degrees of freedom
        self.assertEqual(self.criterion(sampling.grade(**base, size_z=0.3, timestep_checks=[wide]), "time_step")["status"], "not_met")
        self.assertEqual(self.criterion(sampling.grade(**base, size_z=0.3, timestep_checks=[wide], tests=15), "time_step")["status"], "met")
        small = {"observable": "bond", **sampling.compare(1.0005, 0.00004, 1.0, 0.00004, 4, 4)}
        block = sampling.grade(**base, size_z=0.3, timestep_checks=[small])
        self.assertEqual(block["small_differences"][0]["observable"], "bond")
        self.assertNotIn("limit", block["small_differences"][0])


if __name__ == "__main__":
    unittest.main()
