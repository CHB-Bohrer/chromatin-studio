"""The Sox2 study's run machinery: engines, exact continuation and the preliminary/converged grade."""

import copy
import importlib.util
import json
import tempfile
import unittest

import numpy as np

from chromatin_studio.components import runner
from chromatin_studio.components import sox2_locus as study
from chromatin_studio.loci import REFERENCES

HAS_NUMBA = importlib.util.find_spec("numba") is not None
CASE = {"id": "extrusion", **study.CASES["extrusion"]}


def tiny(**overrides):
    values = {"run_units": 8.0, "sample_units": 1.0, "burn_in_units": 2.0}
    values.update(overrides)
    return runner.parameters("sox2_locus", "smoke", values)


def without_timing(observables):
    result = copy.deepcopy(observables)
    for key in ("seconds_per_step", "resumed_from_checkpoint"):
        result.pop(key)
    return json.dumps(result, sort_keys=True)


def correlated(rng, rows, memory):
    """A stationary series with autocorrelation memory**lag (integrated time (1 + m) / (2 (1 - m)) rows)."""
    noise = rng.normal(size=rows) * np.sqrt(1.0 - memory * memory)
    values = np.empty(rows)
    values[0] = rng.normal()
    for k in range(1, rows):
        values[k] = memory * values[k - 1] + noise[k]
    return values


class ContinuationTests(unittest.TestCase):
    def continued_equals_uninterrupted(self, **engine):
        whole = study.simulate(tiny(**engine), CASE, 21, lambda observables: None)
        with tempfile.TemporaryDirectory() as folder:
            settings = dict(engine, checkpoint_dir=folder, checkpoint_minutes=1e-9)
            first = study.simulate(tiny(run_units=4.0, **settings), CASE, 21, lambda observables: None)
            second = study.simulate(tiny(**settings), CASE, 21, lambda observables: None)
            self.assertEqual((first["samples"], second["samples"]), (2, 6))
            self.assertEqual(second["resumed_from_checkpoint"], 1)
            self.assertEqual(without_timing(second), without_timing(whole))
            # A finished replica read again adds nothing, and other settings are refused.
            again = study.simulate(tiny(**settings), CASE, 21, lambda observables: None)
            self.assertEqual(without_timing(again), without_timing(whole))
            with self.assertRaises(ValueError):
                study.simulate(tiny(time_compression=200.0, **settings), CASE, 21, lambda observables: None)
            with self.assertRaises(ValueError):
                study.simulate(tiny(run_units=4.0, **settings), CASE, 21, lambda observables: None)

    def test_reference_engine_continues_exactly(self):
        self.continued_equals_uninterrupted()

    @unittest.skipUnless(HAS_NUMBA, "numba is not installed (requirements-fast.txt)")
    def test_compiled_engine_continues_exactly(self):
        self.continued_equals_uninterrupted(engine="compiled", reaction_interval=10)

    @unittest.skipUnless(HAS_NUMBA, "numba is not installed (requirements-fast.txt)")
    def test_compiled_engine_starts_from_the_prepared_extruders(self):
        from chromatin_studio.compiled import CompiledSimulation

        params = tiny(engine="compiled", reaction_interval=10)
        run = study._engine(params, study.build_config(params, CASE, 21), True)
        self.assertIsInstance(run, CompiledSimulation)
        inner = run._sim
        self.assertGreater(max(right - left for left, right in inner.cohesin), 5)   # loops grew before mechanics
        expected, _ = inner._mechanics()
        scale = np.max(np.abs(expected))
        self.assertLess(np.max(np.abs(run.kernel_forces() - expected)) / scale, 1e-11)
        with self.assertRaises(ValueError):
            study.simulate(tiny(engine="compiled", reaction_interval=7), CASE, 21, lambda observables: None)
        with self.assertRaises(ValueError):
            study._engine(tiny(engine="no such engine"), study.build_config(params, CASE, 21), False)


class ProductionScaleTests(unittest.TestCase):
    def test_production_settings_are_the_physical_ones(self):
        params = runner.parameters("sox2_locus", "production")
        self.assertEqual((params["time_compression"], params["dt"], params["engine"]), (1.0, 0.004, "compiled"))
        self.assertLessEqual(params["dt"], study.CONVERGENCE["baseline_dt"])
        self.assertGreaterEqual(params["replicas"], study.CONVERGENCE["replicas"])
        self.assertEqual(round(params["sample_units"] / params["dt"]) % params["reaction_interval"], 0)
        config = study.build_config(params, CASE, 3)
        from chromatin_studio.surroundings import describe, particles_for_separation

        surroundings = describe(config)
        self.assertEqual(surroundings["chain_beads"], 2000 + 2 * params["flank_kb"])
        self.assertEqual(surroundings["particles"], params["surroundings_particles"])
        # Sized by the shared rule for the largest separation that is compared with data.
        self.assertGreaterEqual(surroundings["particles"], particles_for_separation(params["long_range_kb"]))
        # The trial scales keep the chain alone in its sphere, as their earlier reports had it.
        for scale in ("smoke", "pilot", "standard", "dynamics"):
            self.assertIsNone(runner.parameters("sox2_locus", scale)["surroundings_particles"])
            self.assertEqual(runner.parameters("sox2_locus", scale)["engine"], "numpy")

    def test_the_openmm_engine_refuses_pre_grown_loops(self):
        params = tiny(engine="openmm", platform="Reference", reaction_interval=10)
        with self.assertRaises(ValueError):
            study._engine(params, study.build_config(params, CASE, 21), True)


class ConvergenceTests(unittest.TestCase):
    def test_autocorrelation_time_of_a_known_process(self):
        rng = np.random.default_rng(5)
        rows, closed = study._autocorrelation_time([correlated(rng, 6000, 0.9) for _ in range(6)])
        self.assertTrue(closed)
        self.assertAlmostEqual(rows, 9.5, delta=2.0)
        rows, closed = study._autocorrelation_time([rng.normal(size=500) for _ in range(6)])
        self.assertTrue(closed)
        self.assertAlmostEqual(rows, 0.5, delta=0.3)
        # A run much shorter than its memory cannot give the time, and says so.
        _, closed = study._autocorrelation_time([correlated(rng, 40, 0.995) for _ in range(3)])
        self.assertFalse(closed)
        # Replicas that sit at different levels count as unrelaxed, not as independent samples.
        rows, closed = study._autocorrelation_time([rng.normal(size=400) + offset for offset in (-3.0, 0.0, 3.0)])
        self.assertFalse(closed)
        self.assertGreater(rows, 20)

    def records(self, rng, replicas=6, rows=3000, memory=0.5, burn=2000.0, offset=0.0):
        reference = json.loads((REFERENCES / "large-chain" / "chain-70k-statistics.json").read_text(encoding="utf-8"))
        free = np.exp(np.interp(np.log(study.R2_SEPARATIONS), np.log(reference["separations_beads"]),
                                np.log(reference["mean_square_distance"])))
        made = []
        for _ in range(replicas):
            values = np.column_stack([10.0 + offset + correlated(rng, rows, memory) for _ in study.SERIES_NAMES])
            made.append({"series": {"names": study.SERIES_NAMES, "block_units": 10.0, "values": values.tolist()},
                         "burn_in_units": burn, "samples": 100, "r2_separations": study.R2_SEPARATIONS,
                         "r2_sum": (100 * free).tolist()})
        return made

    def test_the_grade_needs_every_criterion(self):
        rng = np.random.default_rng(8)
        params = runner.parameters("sox2_locus", "production")
        good = {"extrusion": self.records(rng), "bare": self.records(rng), "extrusion_ep": []}
        grade, criteria, tables = study._convergence(params, good, "extrusion")
        self.assertEqual(grade, "converged", [c for c in criteria if not c["passed"]])
        self.assertEqual(set(tables), {"extrusion", "bare"})
        self.assertAlmostEqual(tables["bare"]["r2_125"]["tau_units"], 15.0, delta=5.0)

        def failed(changed_params=None, **changed):
            pooled = dict(good, **changed)
            grade, criteria, _ = study._convergence(dict(params, **(changed_params or {})), pooled, "extrusion")
            self.assertEqual(grade, "preliminary")
            return {c["id"] for c in criteria if not c["passed"]}

        self.assertEqual(failed({"time_compression": 4.0}), {"extrusion_speed"})
        self.assertEqual(failed({"dt": 0.01}), {"time_step"})
        self.assertEqual(failed(extrusion=self.records(rng, replicas=3, rows=6000)), {"replicas_extrusion"})
        self.assertEqual(failed(extrusion=self.records(rng, burn=20.0)), {"sampling_extrusion"})        # burn-in too short
        self.assertEqual(failed(extrusion=self.records(rng, rows=40)), {"sampling_extrusion"})          # too few samples
        self.assertEqual(failed(bare=self.records(rng, memory=0.999)), {"sampling_bare"})               # never relaxes
        self.assertEqual(failed(bare=[]), {"surroundings"})                                             # not tested
        squeezed = self.records(rng)
        for record in squeezed:
            record["r2_sum"] = (0.7 * np.asarray(record["r2_sum"])).tolist()
        self.assertEqual(failed(bare=squeezed), {"surroundings"})
        drifting = self.records(rng)
        for record in drifting:
            values = np.asarray(record["series"]["values"])
            values[: len(values) // 2] += 0.5
            record["series"]["values"] = values.tolist()
        self.assertEqual(failed(extrusion=drifting), {"sampling_extrusion"})
        old = [{key: value for key, value in record.items() if key != "series"} for record in good["extrusion"]]
        self.assertEqual(failed(extrusion=old), {"sampling_extrusion"})                                 # runs without series

    def test_a_short_run_reports_itself_as_preliminary(self):
        with tempfile.TemporaryDirectory() as folder:
            report = runner.run("sox2_locus", folder, scale="smoke", replicas=1,
                                overrides={"run_units": 8.0, "sample_units": 1.0})
        self.assertEqual(report["failed_jobs"], [], report.get("job_outcomes"))
        self.assertEqual(report["grade"], "preliminary")
        self.assertTrue(report["findings"][0].startswith("PRELIMINARY."))
        self.assertEqual(report["summary"]["convergence"]["grade"], "preliminary")
        self.assertFalse(all(c["passed"] for c in report["summary"]["convergence"]["criteria"]))


if __name__ == "__main__":
    unittest.main()
