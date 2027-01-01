"""The Sox2 study's run machinery: engines, exact continuation, start kinds and the research-grade label."""

import copy
import importlib.util
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest import mock

import numpy as np

from chromatin_studio import sampling
from chromatin_studio.components import core, runner, sox2_grade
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

    def longer_burn_in_keeps_the_trajectory(self, **engine):
        """A replica continued with a longer burn-in equals one that had it from the start; its samples are kept aside."""
        whole = study.simulate(tiny(run_units=10.0, burn_in_units=5.0, **engine), CASE, 21, lambda observables: None)
        with tempfile.TemporaryDirectory() as folder:
            settings = dict(engine, checkpoint_dir=folder, checkpoint_minutes=1e-9)
            first = study.simulate(tiny(run_units=5.0, burn_in_units=2.0, **settings), CASE, 21, lambda observables: None)
            self.assertEqual(first["samples"], 3)
            longer = study.simulate(tiny(run_units=10.0, burn_in_units=5.0, **settings), CASE, 21, lambda observables: None)
            self.assertEqual(longer["samples"], 5)
            self.assertEqual(longer["burn_in_extended_from_units"], [2.0])
            self.assertEqual(whole["burn_in_extended_from_units"], [])
            expected = dict(whole, burn_in_extended_from_units=[2.0])
            self.assertEqual(without_timing(longer), without_timing(expected))
            kept = sorted(path.name for path in Path(folder).glob("*.sums.burn*.npz"))
            self.assertEqual(len(kept), 1)
            with np.load(Path(folder) / kept[0], allow_pickle=False) as data:
                self.assertEqual(int(data["samples"]), 3)
            # Read again: nothing changes. A burn-in the replica has already passed, or a shorter one, is refused.
            again = study.simulate(tiny(run_units=10.0, burn_in_units=5.0, **settings), CASE, 21, lambda observables: None)
            self.assertEqual(without_timing(again), without_timing(expected))
            for burn in (7.0, 2.0):
                with self.assertRaises(ValueError):
                    study.simulate(tiny(run_units=12.0, burn_in_units=burn, **settings), CASE, 21, lambda observables: None)

    def test_reference_engine_continues_with_a_longer_burn_in(self):
        self.longer_burn_in_keeps_the_trajectory()

    @unittest.skipUnless(HAS_NUMBA, "numba is not installed (requirements-fast.txt)")
    def test_compiled_engine_continues_with_a_longer_burn_in(self):
        self.longer_burn_in_keeps_the_trajectory(engine="compiled", reaction_interval=10)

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
        self.assertLessEqual(params["dt"], sox2_grade.BASELINE_DT)
        self.assertGreaterEqual(params["replicas"], sampling.MIN_REPLICAS)
        self.assertEqual(params["compact_from_replica"], params["replicas"] // 2)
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

    def test_filler_chains_are_an_option_that_leaves_free_bead_runs_alone(self):
        params = runner.parameters("sox2_locus", "production")
        self.assertIsNone(params["surroundings_chain_beads"])
        free = study.build_config(params, CASE, 3)
        self.assertEqual([(p["representation"], p["count"]) for p in free["proteins"]], [("bead", 10500)])
        signature = study._signature(params, CASE, 3, 3200, 1000)
        self.assertNotIn("surroundings_chain_beads", signature)        # checkpoints of free-bead runs keep theirs
        chained = dict(params, surroundings_chain_beads=500)
        config = study.build_config(chained, CASE, 3)
        self.assertEqual([(p["representation"], p["idr_beads"], p["count"]) for p in config["proteins"]], [("idr", 500, 21)])
        self.assertEqual(config["simulation"]["confinement_radius"], free["simulation"]["confinement_radius"])
        self.assertIn('"surroundings_chain_beads": 500', study._signature(chained, CASE, 3, 3200, 1000))
        self.assertEqual(study._filler_form({"filler_chain_beads": 500}), " joined into chains of 500")
        self.assertIn("free beads", study._filler_form({}))

    def test_distances_by_position_in_the_sphere_add_up_to_the_plain_average(self):
        rng = np.random.default_rng(5)
        x = np.cumsum(rng.normal(size=(400, 3)), axis=0) * 0.2
        sums = study.shell_sums(x, [1, 7, 50, 500], 6.0, 5, 1.5)
        self.assertEqual(sums.shape, (4, 5, 3))
        np.testing.assert_allclose(np.diff(np.concatenate([[0.0], study.shell_edges(5) ** 3])), 0.2)
        for k, s in enumerate([1, 7, 50]):
            plain = np.sum((x[s:] - x[:-s]) ** 2, axis=1)
            self.assertEqual(sums[k, :, 2].sum(), 400 - s)                       # every pair lands in one shell
            self.assertAlmostEqual(sums[k, :, 0].sum() / sums[k, :, 2].sum(), plain.mean())
            self.assertEqual(sums[k, :, 1].sum(), np.count_nonzero(plain < 2.25))
        self.assertEqual(sums[3].sum(), 0.0)                                     # a separation longer than the chain
        # The middle bead decides: a pair whose middle sits at the centre is in the first shell, wherever its ends are.
        line = np.array([[-5.9, 0, 0], [0.1, 0, 0], [5.9, 0, 0], [6.5, 0, 0]])
        placed = study.shell_sums(line, [2], 6.0, 5, 1.5)[0, :, 2]
        self.assertEqual(placed.tolist(), [1.0, 0.0, 0.0, 0.0, 1.0])            # bead 1 near the centre, bead 2 at the wall

    def test_the_record_by_position_is_an_option_that_changes_nothing_else(self):
        plain = study.simulate(tiny(partial_every=2), CASE, 21, lambda observables: None)
        self.assertNotIn("r2_shells", plain)
        self.assertNotIn("r2_shells", study._signature(tiny(), CASE, 21, 100, 200))   # earlier checkpoints keep theirs
        self.assertIn('"r2_shells": 4', study._signature(tiny(r2_shells=4), CASE, 21, 100, 200))
        with tempfile.TemporaryDirectory() as folder:
            settings = {"r2_shells": 4, "partial_every": 2, "checkpoint_dir": folder, "checkpoint_minutes": 1e-9}
            whole = study.simulate(tiny(r2_shells=4, partial_every=2), CASE, 21, lambda observables: None)
            study.simulate(tiny(run_units=5.0, **settings), CASE, 21, lambda observables: None)
            second = study.simulate(tiny(**settings), CASE, 21, lambda observables: None)
        record = whole.pop("r2_shells")
        self.assertEqual(without_timing(whole), without_timing(plain))          # the model and every other number: unchanged
        self.assertEqual(without_timing(second), without_timing(dict(whole, r2_shells=record)))   # and it continues exactly
        blocks = np.asarray(record["blocks"])                                   # blocks x separations x shells x 3
        self.assertEqual(blocks.shape, (4, len(study.R2_SEPARATIONS), 4, 3))    # 6 samples in blocks of 2, and the open block
        self.assertEqual(blocks[3].sum(), 0.0)
        total = blocks.sum(axis=(0, 2))
        np.testing.assert_allclose(total[:, 0] / total[:, 2], np.asarray(plain["r2_sum"]) / plain["samples"], rtol=1e-9)
        for name, rows in record["label_blocks"].items():
            rows = np.asarray(rows)
            self.assertEqual(rows[..., 1].sum(), plain["samples"])              # each labelled pair once per sample
            self.assertGreater(rows[..., 0].sum(), 0.0)

    def test_holding_the_locus_is_an_option_that_acts_on_one_bead(self):
        self.assertNotIn("holds", study.build_config(tiny(), CASE, 21)["simulation"])
        self.assertNotIn("hold_locus", study._signature(tiny(), CASE, 21, 100, 200))   # earlier checkpoints keep theirs
        held = tiny(hold_locus={"radius": 1.5, "stiffness": 2.0}, r2_shells=5, partial_every=2)
        self.assertIn('"hold_locus"', study._signature(held, CASE, 21, 100, 200))
        a, b = study._label_beads(study.sox2_annotation())[study.HELD_PAIR]
        self.assertEqual(study.build_config(held, CASE, 21)["simulation"]["holds"],
                         [{"bead": (a + b) // 2, "center": [0.0, 0.0, 0.0], "radius": 1.5, "stiffness": 2.0}])
        self.assertEqual(study.held_bead(dict(held, flank_kb=250)), 250 + (a + b) // 2)
        plain = study.simulate(tiny(r2_shells=5, partial_every=2), CASE, 21, lambda observables: None)
        record = study.simulate(held, CASE, 21, lambda observables: None)
        self.assertNotEqual(record["r2_sum"], plain["r2_sum"])                 # the hold is felt
        # The labelled pair's position is that of the held bead: it is recorded, so a run shows where the hold kept it.
        self.assertEqual(np.asarray(record["r2_shells"]["label_blocks"][study.HELD_PAIR])[..., 1].sum(), record["samples"])
        # The held region's own pairs are recorded beside all pairs, and a hold of stiffness 0 records the same
        # region of a chain that is not held: the run itself is then the plain one.
        region = np.asarray(record["r2_shells"]["held_blocks"]).sum(axis=(0, 2))
        whole = np.asarray(record["r2_shells"]["blocks"]).sum(axis=(0, 2))
        k = study.R2_SEPARATIONS.index(20)
        self.assertEqual(region[k, 2], record["samples"] * (2 * study.HELD_HALF_WIDTH + 1 - 20))
        self.assertLess(region[k, 2], whole[k, 2])
        self.assertEqual(record["r2_shells"]["held_region"]["bead"], (a + b) // 2)
        self.assertNotIn("held_blocks", plain["r2_shells"])
        free = study.simulate(tiny(hold_locus={"radius": 1.5, "stiffness": 0.0}, r2_shells=5, partial_every=2), CASE, 21,
                              lambda observables: None)
        self.assertEqual(free["r2_sum"], plain["r2_sum"])
        self.assertEqual(free["r2_shells"]["blocks"], plain["r2_shells"]["blocks"])
        self.assertGreater(np.asarray(free["r2_shells"]["held_blocks"]).sum(), 0.0)

    def test_the_openmm_engine_refuses_pre_grown_loops(self):
        params = tiny(engine="openmm", platform="Reference", reaction_interval=10)
        with self.assertRaises(ValueError):
            study._engine(params, study.build_config(params, CASE, 21), True)


def vectors_with_memory(rng, rows, memory, pairs=1, scale=8.0):
    """Stationary 3D vectors whose autocorrelation is memory**lag."""
    return scale * np.stack([np.stack([correlated(rng, rows, memory) for _ in range(3)], axis=1) for _ in range(pairs)], axis=1)


class GradeTests(unittest.TestCase):
    """The label is the shared standard's (chromatin_studio.sampling); these test what this study feeds it."""

    interval = 100.0          # time units between stored vectors and between series rows

    def record(self, rng, rows=1500, memory=0.5, burn=2000.0, start="walk", squeeze=1.0, with_vectors=True,
               series_memory=0.3, shift=0.0):
        reference = json.loads((REFERENCES / "large-chain" / "chain-70k-statistics.json").read_text(encoding="utf-8"))
        free = np.exp(np.interp(np.log(study.R2_SEPARATIONS), np.log(reference["separations_beads"]),
                                np.log(reference["mean_square_distance"])))
        names = list(study.PAIRS)
        vectors = {name: vectors_with_memory(rng, rows, memory)[:, 0] for name in names}
        values = np.column_stack([10.0 + shift + correlated(rng, rows, series_memory) for _ in study.SERIES_NAMES])
        for name in names:
            values[:, study.SERIES_INDEX[f"d2_{name}"]] = np.sum(vectors[name] ** 2, axis=1)
        lags = [1, 2, 3, 5, 8, 12, 20, 30, 50]
        made = {"series": {"names": study.SERIES_NAMES, "block_units": self.interval, "values": values.tolist()},
                "burn_in_units": burn, "time_done": burn + rows * self.interval, "samples": 100, "engine": "compiled",
                "start": start, "r2_separations": study.R2_SEPARATIONS, "r2_sum": (100 * squeeze * free).tolist(),
                "msd": {"lag_units": [lag * self.interval for lag in lags],
                        "pairs": {name: {"sum": [float(np.sum((v[lag:] - v[:-lag]) ** 2)) for lag in lags],
                                         "count": [rows - lag for lag in lags]} for name, v in vectors.items()}}}
        if with_vectors:
            made["vectors"] = {"interval_units": self.interval, "pairs": {name: v.tolist() for name, v in vectors.items()}}
        return made

    def group(self, rng, replicas=8, **settings):
        return [self.record(rng, start="walk" if k < (replicas + 1) // 2 else "compact", **settings) for k in range(replicas)]

    def checks(self, sem=0.01):
        return [core.check("example", "A check precise enough to fail", 1.0, 1.0, evidence=core.EXPERIMENTAL, sem=sem,
                           low=0.8, high=1.2)]

    def grade(self, pooled, params=None, checks=None):
        params = dict(runner.parameters("sox2_locus", "production"), **(params or {}))
        return sox2_grade.grade_report(params, pooled, "extrusion", self.checks() if checks is None else checks,
                                       ["extrusion", "extrusion_ep", "extrusion_half_dt"])

    def test_relaxation_time_is_the_same_from_vectors_and_from_the_recorded_msd(self):
        rng = np.random.default_rng(3)
        memory = 0.9                                     # 1/e after 1 / -ln(0.9) = 9.49 rows
        records = [self.record(rng, rows=4000, memory=memory) for _ in range(4)]
        from_vectors = sox2_grade.relaxation(records, sox2_grade.LONG_PAIRS)
        self.assertEqual(from_vectors["source"], "stored separation vectors")
        self.assertTrue(from_vectors["resolved"])
        self.assertAlmostEqual(from_vectors["tau"], 949.0, delta=120.0)
        for record in records:
            del record["vectors"]
        from_msd = sox2_grade.relaxation(records, sox2_grade.LONG_PAIRS)
        self.assertIn("two-point", from_msd["source"])
        self.assertTrue(from_msd["resolved"])
        self.assertAlmostEqual(from_msd["tau"], from_vectors["tau"], delta=60.0)
        # A run shorter than ten relaxation times does not resolve it, and one that never decays reports a bound.
        short = [self.record(rng, rows=60, memory=memory) for _ in range(4)]
        self.assertFalse(sox2_grade.relaxation(short, sox2_grade.LONG_PAIRS)["resolved"])
        frozen = [self.record(rng, rows=60, memory=0.9999, with_vectors=False) for _ in range(4)]
        found = sox2_grade.relaxation(frozen, sox2_grade.LONG_PAIRS)
        self.assertIsNone(found["tau"])
        self.assertFalse(found["resolved"])
        self.assertGreater(found["lower_bound"], 0)

    def test_the_label_is_the_shared_standards_and_needs_every_criterion(self):
        rng = np.random.default_rng(12)
        bare = self.group(rng)
        while not all(row["met"] for row in sox2_grade.bare_companion(bare, bare)["conditions"][:-1]):
            bare = self.group(rng)        # the single-quantity tests at |z| <= 2 trip by chance about once in ten
        good = {"extrusion": self.group(rng), "bare": bare, "extrusion_half_dt": self.group(rng, replicas=4)}
        # The large-chain reference in the repository is itself preliminary at 125 kb, so today no run can
        # be research grade; the remaining tests grade against a reference that is.
        grade, _ = self.grade(good)
        self.assertEqual((grade["label"], grade["unmet"]), ("preliminary", ["bare_companion"]), grade["summary"])
        self.assertEqual(sox2_grade.reference_label(125), "preliminary")
        patcher = mock.patch.object(sox2_grade, "reference_label", return_value="research_grade")
        patcher.start()
        self.addCleanup(patcher.stop)
        grade, details = self.grade(good)
        self.assertEqual(grade["label"], "research_grade", grade["summary"])
        self.assertTrue(grade["bare_companion"]["met"])
        self.assertEqual(set(grade["bare_companion"]["first_block_mean_by_start"]), {"compact", "walk"})
        self.assertIsNotNone(grade["bare_companion"]["own_relaxation"]["production_over_tau"])
        self.assertEqual(grade["standard_version"], sampling.STANDARD_VERSION)
        self.assertEqual(grade["starts"], ["compact", "walk"])
        self.assertEqual(set(details), {"extrusion", "bare"})
        identifiers = {c["id"] for c in grade["criteria"]}
        self.assertTrue({"relaxation_time", "burn_in", "production", "replicas", "stationarity", "starts", "time_step",
                         "system_size", "precision", "provenance", "extrusion_speed", "baseline_time_step",
                         "surroundings"} <= identifiers)

        # Comparisons between small groups of replicas are noisy, so a freshly drawn group can trip one more
        # criterion by chance; where data are redrawn the test asks only that the intended one is among them.
        def unmet(params=None, checks=None, **changed):
            grade, _ = self.grade(dict(good, **changed), params, checks)
            self.assertEqual(grade["label"], "preliminary", grade["summary"])
            return set(grade["unmet"])

        self.assertEqual(unmet({"time_compression": 4.0}), {"extrusion_speed"})
        self.assertEqual(unmet({"dt": 0.01}), {"baseline_time_step"})
        self.assertIn("replicas", unmet(extrusion=self.group(rng, replicas=6)))
        self.assertIn("burn_in", unmet(extrusion=self.group(rng, burn=200.0)))
        self.assertIn("production", unmet(extrusion=self.group(rng, rows=60, memory=0.9)))
        self.assertIn("relaxation_time", unmet(extrusion=self.group(rng, rows=60, memory=0.97)))
        one_start = [dict(record, start="walk") for record in good["extrusion"]]
        self.assertEqual(unmet(extrusion=one_start), {"starts"})
        self.assertEqual(unmet(extrusion_half_dt=[]), {"time_step"})
        self.assertIn("time_step", unmet(extrusion_half_dt=self.group(rng, replicas=4, shift=3.0)))
        self.assertEqual(unmet(bare=[]), {"system_size", "surroundings", "bare_companion"})
        self.assertEqual(unmet(bare=[dict(r, r2_sum=(0.7 * np.asarray(r["r2_sum"])).tolist()) for r in good["bare"]]), {"system_size", "surroundings"})
        # Stage 1 of the production runs: right at 125 kb, 16% too large at 50 kb. The rule tests every separation.
        swollen = np.where(np.asarray(study.R2_SEPARATIONS) == 50, 1.16, 1.0)
        self.assertEqual(unmet(bare=[dict(r, r2_sum=(swollen * np.asarray(r["r2_sum"])).tolist()) for r in good["bare"]]),
                         {"surroundings"})
        below = np.where(np.asarray(study.R2_SEPARATIONS) < sox2_grade.SURROUNDINGS_FROM_KB, 1.3, 1.0)
        short, _ = self.grade(dict(good, bare=[dict(r, r2_sum=(below * np.asarray(r["r2_sum"])).tolist()) for r in good["bare"]]))
        self.assertEqual(short["label"], "research_grade", short["summary"])       # separations below 5 kb are not tested
        self.assertEqual([row["separation_kb"] for row in short["surroundings"]], [5, 10, 20, 50, 100, 125])

        # The bare chain is a companion case: it has to be sampled well enough for its <R^2> to count.
        def failing(**changed):
            grade, _ = self.grade(dict(good, **changed))
            self.assertIn("bare_companion", grade["unmet"], grade["summary"])
            return {row["condition"] for row in grade["bare_companion"]["conditions"] if row["met"] is not True}

        column = study.SERIES_INDEX["r2_125"]

        def altered(change):
            records = copy.deepcopy(good["bare"])
            for k, record in enumerate(records):
                values = np.asarray(record["series"]["values"])
                values[:, column] = change(k, record, values[:, column])
                record["series"]["values"] = values.tolist()
            return records

        self.assertEqual(failing(bare=good["bare"][:6]), {"replicas"})
        self.assertIn("not shorter than the main case", failing(bare=self.group(rng, rows=700)))
        apart = altered(lambda k, record, series: series + (1.0 if record["start"] == "compact" else 0.0))
        self.assertIn("two families of starts", failing(bare=apart))
        noisy = altered(lambda k, record, series: series + (-1.0) ** k * 2.0)
        self.assertTrue({"standard error of the mean", "start test could have failed"} <= failing(bare=noisy))
        rising = altered(lambda k, record, series: series + np.linspace(0.0, 1.0, len(series)))
        self.assertIn("second half against first half", failing(bare=rising))
        short_companion = self.group(rng, replicas=4, rows=700)
        self.assertIn("half_step_companion_length", unmet(extrusion_half_dt=short_companion))
        self.assertEqual(unmet(checks=self.checks(sem=0.5)), {"precision"})
        drifting = self.group(rng)
        for record in drifting:
            values = np.asarray(record["series"]["values"])
            values[: len(values) // 2] += 1.0
            record["series"]["values"] = values.tolist()
        self.assertIn("stationarity", unmet(extrusion=drifting))
        # Runs made before engines and series were recorded cannot be graded above preliminary.
        old = [{key: value for key, value in record.items() if key not in ("series", "vectors", "engine")}
               for record in good["extrusion"]]
        self.assertTrue({"relaxation_time", "stationarity", "provenance"} <= unmet(extrusion=old))

    def test_reports_carry_the_label(self):
        with tempfile.TemporaryDirectory() as folder:
            report = runner.run("sox2_locus", folder, scale="smoke", replicas=1,
                                overrides={"run_units": 8.0, "sample_units": 1.0})
        self.assertEqual(report["failed_jobs"], [], report.get("job_outcomes"))
        self.assertEqual(report["grade"], "smoke")
        self.assertTrue(report["findings"][0].startswith("SMOKE TEST."))
        self.assertEqual(report["summary"]["sampling"]["label"], "smoke")
        with tempfile.TemporaryDirectory() as folder:
            report = runner.run("sox2_locus", folder, scale="pilot", replicas=1, only_cases=["bare"],
                                overrides={"run_units": 8.0, "sample_units": 1.0})
        self.assertEqual(report["grade"], "preliminary")
        self.assertTrue(report["findings"][0].startswith("PRELIMINARY (research-grade standard"))
        self.assertIn("replicas", report["summary"]["sampling"]["unmet"])


def load_peek():
    path = Path(__file__).resolve().parent.parent / "tools" / "calibration" / "sox2-locus" / "relaxation_peek.py"
    spec = importlib.util.spec_from_file_location("relaxation_peek", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class RelaxationPeekTests(unittest.TestCase):
    """The standalone reader for runs in progress gives the grade's relaxation time and writes nothing."""

    def test_same_time_as_the_grade_from_finished_and_partial_files(self):
        peek = load_peek()
        self.assertEqual(peek.RESOLVED_TAU, sampling.RESOLVED_TAU)
        self.assertEqual(peek.LONG_PAIRS, sox2_grade.LONG_PAIRS)
        rng = np.random.default_rng(5)
        maker = GradeTests()
        records = [maker.record(rng, rows=4000, memory=0.9, with_vectors=False) for _ in range(3)]
        with tempfile.TemporaryDirectory() as folder:
            raw = Path(folder) / "raw"
            raw.mkdir()
            for k, record in enumerate(records):
                name = f"extrusion-r{k}.json" if k else f"extrusion-r{k}.partial.json"
                (raw / name).write_text(json.dumps({"case": {"id": "extrusion"}, "replica": k, "complete": bool(k),
                                                    "observables": record}), encoding="utf-8")
            (raw / "extrusion-r2.partial.json").write_text("{}", encoding="utf-8")      # superseded by the finished file
            before = sorted(p.name for p in raw.iterdir())
            cases, skipped = peek.load(folder)
            self.assertEqual(sorted(p.name for p in raw.iterdir()), before)
        self.assertEqual(skipped, [])
        self.assertEqual(len(cases["extrusion"]), 3)
        found = peek.correlation(cases["extrusion"], peek.LONG_PAIRS)
        expected = sox2_grade.relaxation(records, sox2_grade.LONG_PAIRS)
        self.assertAlmostEqual(found["tau"], expected["tau"], places=6)
        self.assertEqual(found["resolved"], expected["resolved"])
        self.assertIn("1/e time", "\n".join(peek.describe(found)))
        self.assertIsNone(peek.correlation([{"samples": 0}], peek.LONG_PAIRS))
        self.assertEqual(peek.describe(None), ["    no samples yet"])

    def test_tracks_in_the_checkpoint_folder_give_the_standards_time(self):
        peek = load_peek()
        self.assertEqual(list(peek.PAIR_ORDER), list(study.PAIRS))
        with tempfile.TemporaryDirectory() as folder:
            settings = {"checkpoint_dir": folder, "checkpoint_minutes": 1e-9, "sample_units": 0.5}
            for seed in (21, 22):
                study.simulate(tiny(run_units=30.0, burn_in_units=2.0, **settings), CASE, seed, lambda observables: None)
            before = sorted(path.name for path in Path(folder).iterdir())
            found, skipped = peek.load_tracks(folder)
            self.assertEqual(sorted(path.name for path in Path(folder).iterdir()), before)
        self.assertEqual(skipped, [])
        replicas = found[("extrusion", "current samples")]
        self.assertEqual([len(r["vectors"]) for r in replicas], [56, 56])
        self.assertAlmostEqual(replicas[0]["interval"], 0.5)
        columns = [peek.PAIR_ORDER.index(pair) for pair in peek.SHORT_PAIR]
        expected = sampling.vector_relaxation(np.stack([r["vectors"][:, columns] for r in replicas]), 0.5)
        got = peek.track_relaxation(replicas, peek.SHORT_PAIR)
        self.assertEqual(got["resolved"], expected["resolved"])
        self.assertAlmostEqual(got["duration"], expected["duration"])
        if expected["tau"] is None:
            self.assertIsNone(got["tau"])
        else:
            self.assertAlmostEqual(got["tau"], expected["tau"], places=9)
        for lag, value in zip(got["lags"], got["correlation"]):
            self.assertAlmostEqual(value, expected["acf"][int(round(lag / 0.5))], places=9)
        # A process with known memory: 1/e after 1 / -ln(0.9) = 9.49 samples.
        rng = np.random.default_rng(8)
        synthetic = [{"file": "x", "interval": 2.0,
                      "vectors": vectors_with_memory(rng, 6000, 0.9, pairs=len(peek.PAIR_ORDER))} for _ in range(3)]
        found = peek.track_relaxation(synthetic, peek.LONG_PAIRS)
        self.assertAlmostEqual(found["tau"], 2.0 * 9.49, delta=1.5)
        self.assertTrue(found["resolved"])


class JobOrderTests(unittest.TestCase):
    def test_longest_jobs_start_first_and_seeds_do_not_move(self):
        with tempfile.TemporaryDirectory() as folder:
            checkpoints = Path(folder) / "checkpoints"
            checkpoints.mkdir()
            params = tiny(cases=["extrusion", "bare", "extrusion_half_dt"], replicas=3, companion_replicas=2,
                          checkpoint_dir=str(checkpoints))
            # Replica 0 of the main case and of the bare chain have a run behind them.
            for name in ("sox2_locus-extrusion-seed3405.cschk", "sox2_locus-bare-seed4405.cschk"):
                (checkpoints / name).write_bytes(b"")
            begun = study.job_order(params, {"id": "extrusion", **study.CASES["extrusion"]}, 0, 3405)
            fresh = study.job_order(params, {"id": "extrusion", **study.CASES["extrusion"]}, 1, 3406)
            half = study.job_order(params, {"id": "extrusion_half_dt", **study.CASES["extrusion_half_dt"]}, 0, 5405)
            self.assertLess(half, fresh)
            self.assertLess(fresh, begun)
            self.assertEqual(len(list(checkpoints.iterdir())), 2)   # nothing created, nothing removed

            calls = []

            def job(arguments):
                calls.append((arguments[2]["id"], arguments[3], arguments[4]))
                return {"job": f"{arguments[2]['id']}-r{arguments[3]}"}

            overrides = {key: params[key] for key in ("cases", "replicas", "companion_replicas", "checkpoint_dir",
                                                      "run_units", "sample_units", "burn_in_units")}
            with mock.patch.object(runner, "_job", job), mock.patch.object(runner, "analyze", lambda output: {}):
                report = runner.run("sox2_locus", Path(folder) / "out", scale="smoke", overrides=overrides)
            started = [(case, replica) for case, replica, _ in calls]
            self.assertEqual(started[:3], [("extrusion_half_dt", 0), ("extrusion_half_dt", 1), ("extrusion_half_dt", 2)])
            self.assertEqual(started[3:7], [("extrusion", 1), ("extrusion", 2), ("bare", 1), ("bare", 2)])
            self.assertEqual(started[7:], [("extrusion", 0), ("bare", 0)])
            # Seeds follow the case and the replica, whatever the order.
            self.assertEqual({(case, replica): seed for case, replica, seed in calls},
                             {(case, replica): 3405 + 1000 * index + replica
                              for index, case in enumerate(["extrusion", "bare", "extrusion_half_dt"])
                              for replica in range(3)})
            # The outcomes come back in the plan's order.
            self.assertEqual([outcome["job"] for outcome in report["job_outcomes"]],
                             [f"{case}-r{replica}" for case in ("extrusion", "bare", "extrusion_half_dt")
                              for replica in range(3)])

    def test_start_order_groups_jobs_and_leaves_checkpoints_valid(self):
        production = runner.parameters("sox2_locus", "production")
        self.assertEqual(production["start_order"][0], "bare:begun")
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "sox2_locus-bare-seed4405.cschk").write_bytes(b"")
            (Path(folder) / "sox2_locus-extrusion-seed3405.cschk").write_bytes(b"")
            params = dict(production, checkpoint_dir=folder)
            cases = {name: {"id": name, **study.CASES[name]} for name in ("extrusion", "bare", "extrusion_half_dt")}
            jobs = [(name, replica, 3405 + 1000 * index + replica)
                    for index, name in enumerate(cases) for replica in range(2)]
            started = sorted(jobs, key=lambda job: study.job_order(params, cases[job[0]], job[1], job[2]))
            self.assertEqual([(name, replica) for name, replica, _ in started],
                             [("bare", 0), ("bare", 1), ("extrusion_half_dt", 0), ("extrusion_half_dt", 1),
                              ("extrusion", 1), ("extrusion", 0)])
            # A case named without a state takes every replica of it; unlisted cases start last.
            params["start_order"] = ["extrusion"]
            started = sorted(jobs, key=lambda job: study.job_order(params, cases[job[0]], job[1], job[2]))
            self.assertEqual([name for name, _, _ in started][:2], ["extrusion", "extrusion"])
            params["start_order"] = ["bare:later"]
            with self.assertRaises(ValueError):
                study.job_order(params, cases["bare"], 0, 4405)
        # The order is not part of what a checkpoint must match.
        plain = dict(production, start_order=None)
        self.assertEqual(study._signature(production, {"id": "bare", **study.CASES["bare"]}, 4405, 3200, 9600),
                         study._signature(plain, {"id": "bare", **study.CASES["bare"]}, 4405, 3200, 9600))

    def test_the_two_kinds_of_start_alternate_within_a_case(self):
        params = dict(runner.parameters("sox2_locus", "production"), checkpoint_dir=None)
        bare = {"id": "bare", **study.CASES["bare"]}
        order = sorted(range(8), key=lambda r: study.job_order(params, bare, r, 4405 + r))
        self.assertEqual(order, [0, 4, 1, 5, 2, 6, 3, 7])          # four workers on eight replicas: 0, 1 plain, 4, 5 compact
        plain = dict(params, compact_from_replica=None)
        self.assertEqual(sorted(range(8), key=lambda r: study.job_order(plain, bare, r, 4405 + r)), list(range(8)))

    def test_a_study_without_the_hook_keeps_the_plan_order(self):
        calls = []
        with tempfile.TemporaryDirectory() as folder:
            with mock.patch.object(runner, "_job", lambda a: calls.append((a[2]["id"], a[3])) or {}), \
                    mock.patch.object(runner, "analyze", lambda output: {}), \
                    mock.patch.object(study, "job_order", None):
                runner.run("sox2_locus", Path(folder) / "out", scale="smoke", replicas=2)
        self.assertEqual(calls, [("extrusion", 0), ("extrusion", 1), ("bare", 0), ("bare", 1)])


def load_tool(name):
    folder = Path(__file__).resolve().parent.parent / "tools" / "calibration" / "sox2-locus"
    import sys
    sys.path.insert(0, str(folder))          # the table imports the reader that lies beside it
    try:
        spec = importlib.util.spec_from_file_location(name, folder / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(folder))
    return module


class DistanceTableTests(unittest.TestCase):
    """The table that decides whether a new set starts: its verdict follows the rule written beforehand."""

    SEPARATIONS = [1, 2, 5, 10, 20, 50, 100, 125]

    def verdict(self, factor, kinds=("walk", "compact", "walk", "compact"), complete=True, spheres=2, at=None,
                with_series=True, seed=1):
        import contextlib
        import io

        table = load_tool("distance_table")
        reference, _, _ = table.reference_values(table.REFERENCE, self.SEPARATIONS)
        rng = np.random.default_rng(seed)
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            (folder / "run" / "raw").mkdir(parents=True)
            for replica, kind in enumerate(kinds):
                scale = np.full(len(self.SEPARATIONS), 1.0)
                if at is None:
                    scale *= factor
                else:
                    scale[self.SEPARATIONS.index(at)] *= factor
                rows = reference * scale * (1.0 + 0.004 * rng.standard_normal((40, len(self.SEPARATIONS))))
                series = {"names": [f"r2_{s}" for s in self.SEPARATIONS], "values": rows.tolist()}
                if not with_series:
                    series = None
                observables = {"samples": 100, "r2_sum": list(100 * rows.mean(axis=0)), "r2_separations": self.SEPARATIONS,
                               "series": series, "beads": 2500, "cutoffs": [1.5],
                               "ps": [(100 * 1000.0 * np.arange(1, 2501) ** -1.5).tolist()],
                               "start": kind, "time_done": 300.0, "burn_in_units": 100.0, "particles": 13000,
                               "chain_beads": 2500, "filler_chain_beads": 100, "confinement_radius": 21.789}
                name = f"bare-r{replica}.json" if complete else f"bare-r{replica}.partial.json"
                (folder / "run" / "raw" / name).write_text(json.dumps(
                    {"case": {"id": "bare"}, "replica": replica, "complete": complete, "observables": observables}))
            runs = []
            for run in range(spheres):
                (folder / f"ws{run}").mkdir()
                moments = np.arange(1, 41) * 10.0
                values = reference * (1.0 + 0.002 * rng.standard_normal((40, len(self.SEPARATIONS))))
                np.savez(folder / f"ws{run}" / "series.npz", time=moments, r2=values, separations=self.SEPARATIONS)
                runs.append(str(folder / f"ws{run}"))
            printed = io.StringIO()
            with contextlib.redirect_stdout(printed):
                verdict = table.main([str(folder / "run")] + (["--whole-sphere"] + runs if runs else []))
        return verdict, printed.getvalue()

    def test_the_rule_is_the_one_written_before_the_check(self):
        table = load_tool("distance_table")
        self.assertEqual((table.RULE_FROM, table.RULE_TO, table.RULE_REFERENCE, table.RULE_Z), (2, 50, 0.03, 2.0))

    def test_a_chain_that_matches_passes_and_a_swollen_one_fails(self):
        verdict, printed = self.verdict(1.0)
        self.assertEqual(verdict, "PASSES")
        self.assertIn("PRELIMINARY", printed)
        self.assertNotIn("so far", printed)
        table = load_tool("distance_table")
        self.assertAlmostEqual(table.slope([5, 10, 20, 50], [5 ** 1.1, 10 ** 1.1, 20 ** 1.1, 50 ** 1.1], 5, 50), 1.1)
        self.assertTrue(np.isnan(table.slope([5, 10, 20, 50], [1, 2, 3, 4], 30, 50)))
        self.assertIn("exponents (PRELIMINARY", printed)
        self.assertIn("with the normal limit in place of Student's t", printed)
        self.assertNotIn("DEPENDS ON THE LIMIT", printed)
        between = [self.verdict(1.0, seed=seed)[1] for seed in range(60)]
        self.assertTrue(any("DEPENDS ON THE LIMIT" in text for text in between))      # the two limits can disagree
        for text in between:
            if "DEPENDS ON THE LIMIT" in text:                                         # and only one way: normal is tighter
                self.assertIn("check: PASSES", text)
                self.assertIn("Student's t (the standard's limit as it stands; fewer blocks make it too tight): FAILS", text)
        self.assertIn("contact radius 1.5", printed)
        self.assertEqual(self.verdict(1.16, at=50)[0], "FAILS")            # stage 1's excess at 50 beads
        self.assertEqual(self.verdict(1.16, at=125)[0], "PASSES")          # beyond 50 beads the rule does not decide
        self.assertEqual(self.verdict(1.05)[0], "FAILS")

    def test_what_cannot_be_tested_leaves_the_check_incomplete(self):
        self.assertEqual(self.verdict(1.0, kinds=("walk", "walk", "walk"))[0], "INCOMPLETE")
        self.assertEqual(self.verdict(1.0, spheres=0)[0], "INCOMPLETE")
        self.assertEqual(self.verdict(1.0, with_series=False)[0], "INCOMPLETE")

    def test_a_matching_chain_rarely_fails_and_the_limit_is_the_standards(self):
        table = load_tool("distance_table")
        self.assertAlmostEqual(float(table.limits(5, 1e9)[0]), 2.608, places=2)        # the standard's limit for five
        self.assertAlmostEqual(float(table.limits(1, 1e9)[0]), 2.0, places=3)
        self.assertGreater(float(table.limits(5, 6)[0]), 3.5)
        self.assertEqual(float(table.limits(5, 6)[0]), sampling.z_limit(5, 6))               # the standard's own, no copy                          # few blocks: Student's t
        verdicts = [self.verdict(1.0, seed=seed)[0] for seed in range(40)]
        self.assertLessEqual(verdicts.count("FAILS"), 8)                              # about 9% expected; 75% before
        self.assertEqual(self.verdict(1.02, kinds=("walk", "walk", "compact", "compact"), seed=5)[0], "FAILS")
        verdict, printed = self.verdict(1.0, complete=False)
        self.assertEqual(verdict, "PASSES")
        self.assertIn("so far (4 of 4 replicas still running: not the deciding reading)", printed)


class WallTableTests(unittest.TestCase):
    """The table of distances by position in the sphere, and its rule."""

    SEPARATIONS = [1, 2, 5, 10, 20, 50, 100, 125]
    FREE = np.array([1.03, 2.4, 7.6, 17.4, 38.7, 103.0, 231.0, 302.0])      # a chain without a wall (made up)

    def blocks(self, rng, inner=1.0, count=8, pairs=1000.0, noise=0.004):
        """Sums per block: the two inner shells of ten hold the free value (times ``inner``), the outer ones less."""
        wall = np.concatenate([np.ones(2), np.linspace(0.98, 0.7, 8)])
        out = np.zeros((count + 1, len(self.SEPARATIONS), 10, 3))              # the last block is still open: empty
        for b in range(count):
            value = self.FREE[:, None] * wall[None, :] * (1.0 + noise * rng.standard_normal((len(self.SEPARATIONS), 10)))
            value[:, :2] *= inner
            out[b, :, :, 0], out[b, :, :, 1], out[b, :, :, 2] = value * pairs, 0.01 * pairs, pairs
        return out

    def verdict(self, sphere_inner=1.0, chain_inner=1.0, profile=True, complete=True, kinds=("walk", "compact", "walk", "compact"),
                held=None, seed=11):
        import contextlib
        import io

        table = load_tool("wall_table")
        rng = np.random.default_rng(seed)
        edges = [((k + 1) / 10) ** (1 / 3) for k in range(10)]
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            (folder / "run" / "raw").mkdir(parents=True)
            for replica, kind in enumerate(kinds):
                record = {"shells": 10, "sphere_radius": 28.794, "contact_radius": 1.5, "outer_radius_over_sphere_radius": edges,
                          "blocks": self.blocks(rng, chain_inner).tolist(),
                          "label_blocks": {"alexander_sox2_scr": [[[200.0, 1.0]] * 10] * 8}}
                if held is not None:                                            # an eighth of the pairs lie in the held region
                    region = self.blocks(rng, chain_inner * held, pairs=125.0)
                    region[:-1, :, :, 1] *= 1.0 + 0.02 * rng.standard_normal(region[:-1, :, :, 1].shape)
                    record.update(held_blocks=region.tolist(),
                                  held_region={"bead": 1040, "half_width": 125, "hold": {"radius": 5.0, "stiffness": 1.0}})
                observables = {"samples": 800, "r2_separations": self.SEPARATIONS, "start": kind, "r2_shells": record}
                name = f"bare-r{replica}.json" if complete else f"bare-r{replica}.partial.json"
                (folder / "run" / "raw" / name).write_text(json.dumps(
                    {"case": {"id": "bare"}, "replica": replica, "complete": complete, "observables": observables}))
            runs = []
            for run in range(2):
                (folder / f"ws{run}").mkdir()
                stored = self.blocks(rng, sphere_inner, count=12, pairs=12000.0, noise=0.002)
                np.savez(folder / f"ws{run}" / "series.npz", time=np.arange(1, 1201) * 10.0, r2=np.zeros((1200, 8)),
                         separations=self.SEPARATIONS, shell_blocks=stored[:-1], shell_current=stored[-1], shell_block=np.int64(100))
                runs.append(str(folder / f"ws{run}"))
            arguments = ["--study", str(folder / "run"), "--whole-sphere", *runs, "--skip-units", "4000"]
            if profile:
                rows = [{"separation_beads": s, "r2_inner": float(v), "r2_inner_se": 0.002 * float(v), "r2_all": 0.93 * float(v),
                         "all_over_inner": 0.93} for s, v in zip(self.SEPARATIONS, self.FREE) if s >= 5]
                (folder / "profile.json").write_text(json.dumps({"inner_radius_over_sphere_radius": edges[1], "rows": rows}))
                arguments += ["--reference-profile", str(folder / "profile.json")]
            printed = io.StringIO()
            with contextlib.redirect_stdout(printed):
                result = table.main(arguments)
        return result, printed.getvalue()

    def test_the_rule_is_the_one_written_before_the_check(self):
        table = load_tool("wall_table")
        self.assertEqual((table.RULE_SEPARATIONS, table.RULE_REFERENCE, table.BLOCKS), ((5, 10, 20, 50), 0.03, 4))
        self.assertEqual(table.limit(4, 6), sampling.z_limit(4, 6))              # the standard's limit, no copy

    def test_an_inner_part_like_the_references_passes(self):
        result, printed = self.verdict()
        self.assertEqual(result["verdict"], "PASSES", printed)
        self.assertEqual(result["outcome"], [True, True, True])
        self.assertIn("inner part holds 20% of the pairs", printed)
        self.assertIn("alexander_sox2_scr", printed)

    def test_an_inner_part_off_the_reference_or_a_filler_that_differs_fails(self):
        result, printed = self.verdict(sphere_inner=0.95)
        self.assertEqual(result["verdict"], "FAILS", printed)
        self.assertIn("rule 1, inner part of the sphere within 3% of the reference's inner part: NOT MET", printed)
        result, printed = self.verdict(chain_inner=1.02)                         # 2% off the whole-sphere chain, place for place
        self.assertEqual(result["verdict"], "FAILS", printed)
        self.assertIn("rule 2, filler stands in for chain (inner pairs): NOT MET", printed)

    def test_a_held_locus_is_judged_on_its_own_region(self):
        result, printed = self.verdict(held=1.0, seed=3)
        self.assertEqual(result["verdict"], "PASSES", printed)
        self.assertEqual(result["outcome"], [True, True, True, True, True])      # the sphere, then H1 to H4
        self.assertIn("Rule for a held locus", printed)
        self.assertIn("held region: 125 beads to each side of bead 1040", printed)
        result, printed = self.verdict(held=0.98, seed=3)                                # the region 2% shorter than the rest of the chain
        self.assertEqual(result["verdict"], "FAILS", printed)
        self.assertIn("rule H1, held region within 3% of the reference's inner pairs: met", printed)
        self.assertIn("rule H2, the hold leaves distances in the region unchanged: NOT MET", printed)
        self.assertIn("rule H3, the hold leaves contacts in the region unchanged: met", printed)

    def test_what_is_missing_leaves_it_incomplete(self):
        self.assertTrue(self.verdict(profile=False)[0]["verdict"].startswith("INCOMPLETE"))
        result, printed = self.verdict(complete=False)
        self.assertTrue(result["verdict"].startswith("INCOMPLETE"))
        self.assertIn("4 replicas still running", printed)
        self.assertIn("PRELIMINARY", printed)
        self.assertTrue(self.verdict(kinds=("walk", "walk"))[0]["verdict"].startswith("INCOMPLETE"))

    def test_a_comparison_too_coarse_to_have_failed_does_not_count(self):
        table = load_tool("wall_table")
        noisy = self.blocks
        try:
            self.blocks = lambda rng, inner=1.0, count=8, pairs=1000.0, noise=0.004: noisy(rng, inner, count, pairs, 0.2)
            result, printed = self.verdict()
        finally:
            del self.blocks
        self.assertTrue(result["verdict"].startswith("INCOMPLETE"), printed)
        self.assertIn("cannot count yet", printed)
        self.assertEqual(table.RULE_REFERENCE, 0.03)


class ReplicaClaimTests(unittest.TestCase):
    """One replica, one process: a second process on the same checkpoint would destroy it."""

    def test_a_replica_held_by_a_live_process_is_refused_and_an_abandoned_claim_is_replaced(self):
        import os
        import subprocess
        import sys
        import tempfile

        with tempfile.TemporaryDirectory() as folder:
            claim = study.claim_replica(folder, "sox2_locus-bare-seed1")
            self.assertEqual(json.loads(claim.read_text())["pid"], os.getpid())
            self.assertEqual(study.claim_replica(folder, "sox2_locus-bare-seed1"), claim)        # our own: taken again
            study.release_replica(claim)
            self.assertFalse(claim.exists())

            def write(pid, age=0.0, **more):
                claim.write_text(json.dumps({"pid": pid, "host": study.socket.gethostname(), "claimed_utc": "then", **more}))
                os.utime(claim, (time.time() - age, time.time() - age))

            write(os.getppid())                                  # another process that is alive
            with self.assertRaises(RuntimeError) as refused:
                study.claim_replica(folder, "sox2_locus-bare-seed1")
            self.assertIn("worker processes", str(refused.exception))
            study.release_replica(claim)                         # not ours: left alone
            self.assertTrue(claim.exists())
            listed = load_tool("who_runs").claims(folder)
            self.assertEqual([(row["stem"], row["pid"], row["alive"]) for row in listed],
                             [("sox2_locus-bare-seed1", os.getppid(), True)])
            write(os.getppid(), age=study.LOCK_GRACE * 20 * 60 + 300)      # alive, but not renewed for three intervals
            self.assertEqual(json.loads(study.claim_replica(folder, "sox2_locus-bare-seed1").read_text())["pid"], os.getpid())
            # the same id after a restart of the machine: another process, started at another time
            started = study._process_started(os.getppid())
            if sys.platform in ("win32", "linux"):
                self.assertIsNotNone(started)
            started = started or 0
            write(os.getppid(), started=started or None)
            with self.assertRaises(RuntimeError):
                study.claim_replica(folder, "sox2_locus-bare-seed1")
            if started:
                self.assertEqual(started, study._process_started(os.getppid()))
                write(os.getppid(), started=started + 1)
                taken = json.loads(study.claim_replica(folder, "sox2_locus-bare-seed1").read_text())
                self.assertEqual((taken["pid"], taken["started"]), (os.getpid(), study._process_started(os.getpid())))
            gone = subprocess.Popen([sys.executable, "-c", "pass"])
            gone.wait()
            write(gone.pid)                                      # a process that no longer exists
            self.assertEqual(json.loads(study.claim_replica(folder, "sox2_locus-bare-seed1").read_text())["pid"], os.getpid())

    def test_a_run_claims_its_replica_renews_the_claim_and_gives_it_back(self):
        import tempfile

        with tempfile.TemporaryDirectory() as folder:
            params = tiny(checkpoint_dir=folder, checkpoint_minutes=0.0)
            seen = []
            original = study._Store.save

            def save(store, engine, arrays):
                original(store, engine, arrays)
                seen.append(store.engine.with_suffix(".lock").exists())

            with mock.patch.object(study._Store, "save", save):
                study.simulate(params, CASE, 21, lambda observables: None)
            self.assertTrue(seen and all(seen))
            self.assertEqual(list(Path(folder).glob("*.lock")), [])
            held = study.claim_replica(folder, study._stem(CASE, 21))
            held.write_text(json.dumps({"pid": __import__("os").getppid(), "host": study.socket.gethostname()}))
            with self.assertRaises(RuntimeError):
                study.simulate(params, CASE, 21, lambda observables: None)


class StartAndCompanionTests(unittest.TestCase):
    def test_second_start_kind_and_half_time_step_companion(self):
        base = tiny(compact_from_replica=1, companion_replicas=1)
        seed = base["seed"]
        plain = study.simulate(base, CASE, seed, lambda observables: None)
        compact = study.simulate(base, CASE, seed + 1, lambda observables: None)
        self.assertEqual((plain["start"], compact["start"]), ("walk", "compact"))
        self.assertEqual(len(plain["study_versions"]), 1)
        self.assertEqual(len(plain["vectors"]["pairs"]["alexander_sox2_scr"]), plain["samples"])
        # The compressed start begins smaller and is being pushed back out.
        self.assertLess(compact["series"]["values"][0][study.SERIES_INDEX["rg2"]],
                        plain["series"]["values"][0][study.SERIES_INDEX["rg2"]])
        half = {"id": "extrusion_half_dt", **study.CASES["extrusion_half_dt"]}
        companion = study.simulate(base, half, seed + 2000, lambda observables: None)
        self.assertAlmostEqual(companion["dt"], 0.5 * plain["dt"])
        self.assertEqual(companion["samples"], plain["samples"])
        self.assertEqual(companion["steps_done"], 2 * plain["steps_done"])
        skipped = study.simulate(base, half, seed + 2001, lambda observables: None)
        self.assertEqual(skipped["samples"], 0)
        # A compressed start has its own checkpoint signature; a plain one keeps the earlier form.
        self.assertNotIn("start", json.loads(study._signature(base, CASE, seed, 100, 200)))
        self.assertEqual(json.loads(study._signature(base, CASE, seed, 100, 200, "compact"))["start"], "compact")
        self.assertNotIn("scale_name", json.loads(study._signature(base, CASE, seed, 100, 200))["params"])


if __name__ == "__main__":
    unittest.main()
