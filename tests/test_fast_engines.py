"""Block-stepping engines (compiled CPU kernel, OpenMM coupled) and exact restart checkpoints.

Force checks compare each kernel with the reference engine's own force routine
at the same state. They are numerical checks of one implementation against
another, not validation against experiments. Engine tests skip when numba or
OpenMM is not installed; that is a skip, not a pass.
"""
import contextlib
import importlib.util
import io
import json
import os
import pickle
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chromatin_studio import checkpoint, coupled, longrun
from chromatin_studio.components.core import bare_config, protein
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import PRESETS, checked_config, preset_config

HAS_NUMBA = importlib.util.find_spec("numba") is not None
HAS_OPENMM = importlib.util.find_spec("openmm") is not None
SMALL = ("nuclear", "epigenetic", "extrusion", "nucleosome_access", "manuscript_locus", "phase_separation")


def load_tool(name):
    """Import tools/fast_engine/<name>.py (a script, not a package)."""
    path = Path(__file__).resolve().parents[1] / "tools" / "fast_engine" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"fast_engine_{name}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def preset(name, **changes):
    config = preset_config(name)
    config.update(changes)
    return checked_config(config)


def pooled_model(pool="hybrid"):
    config = bare_config(120, radius=7.0, seed=11)
    config["proteins"] = [protein("tf", 40, pool=pool, on_rate=0.8, off_rate=0.3, chromatin_affinity={"unmodified": 1.0})]
    if pool == "hybrid":
        config["interactions"] = [{"a": "tf", "b": "tf", "on_rate": 2.0, "off_rate": 0.5, "radius": 1.0,
                                   "strength": 3.0}]
    return checked_config(config)


def tethered_model():
    """An ellipsoidal envelope with lamina tethers, on a model that also has proteins, marks and bodies."""
    config = preset_config("nuclear")
    config["nucleus"] = {"enabled": True, "center": [0.0, 0.0, 0.0], "radii": [9.0, 8.0, 7.0],
                         "envelope_stiffness": 30.0,
                         "tethers": [{"id": "lad", "name": "LAD", "color": "#7a8fa6", "start": 0, "end": 40,
                                      "enabled": True, "anchor": "envelope", "attach_rate": 5.0, "detach_rate": 0.1,
                                      "capture_distance": 10.0, "spring_k": 2.0, "rest_length": 0.5}]}
    return checked_config(config)


def fingerprint(simulation):
    sim = getattr(simulation, "reference", simulation)
    return (sim.positions.tobytes(), [(b["a"], b["b"], b["kind"]) for b in sim.bindings],
            [list(pair) for pair in sim.cohesin], {key: flags.tobytes() for key, flags in sim.marks.items()},
            sim.step_count, sim.time, sim.pooled.tobytes(), json.dumps(sim.rng.bit_generator.state, default=str))


def relative_error(got, expected):
    return float(np.max(np.abs(got - expected)) / max(1.0, float(np.max(np.abs(expected)))))


def wrap_state(sim, noise_seed=1):
    return {"sim": sim, "reaction_interval": 1, "pending": 0, "interval_start": sim.time, "substeps": 1,
            "noise": np.random.default_rng(noise_seed)}


class SharedRules(unittest.TestCase):
    def test_substep_rule_equals_the_reference_rule_on_every_preset(self):
        for entry in PRESETS:
            sim = Simulation(preset(entry["id"]))
            sim.step(3)
            self.assertEqual(coupled.fast_substeps(sim), sim.integration_substeps(), entry["id"])

    def test_single_bead_release_factor_equals_the_table(self):
        sim = Simulation(preset("coarse_1kb"))
        sim.step(20)
        checked = 0
        for species, spec in sim.species.items():
            if not spec.get("bead_rate_table"):
                continue
            for which in ("on", "off"):
                table = sim._bead_rate_factors(species, which)
                for bead in range(0, sim.n_chromatin, 7):
                    self.assertEqual(float(sim._bead_rate_factors(species, which, np.int64(bead))), table[bead])
                    checked += 1
        self.assertGreater(checked, 0)

    def test_suggested_interval_respects_the_fastest_rate(self):
        config = preset("coarse_1kb")
        small = coupled.suggest_reaction_interval(config, max_probability=0.02)
        large = coupled.suggest_reaction_interval(config, max_probability=0.2)
        self.assertGreaterEqual(small, 1)
        self.assertGreater(large, small)
        self.assertEqual(coupled.suggest_reaction_interval(bare_config(30)), 250)

    def test_block_loop_bookkeeping(self):
        class Still(coupled.BlockSimulation):
            def __init__(self, config, interval):
                self._init_block(Simulation(config), interval)
                self.substeps = 1
                self.moves = []

            def _advance(self, steps):
                self.moves.append(steps)

            def _pull(self):
                pass

            def _push(self):
                pass

        run = Still(preset("extrusion"), 4)
        run.step(10)
        self.assertEqual(run.moves, [4, 4, 2])
        self.assertEqual((run.step_count, run.reaction_steps), (10, 2))
        self.assertAlmostEqual(run.time, 10 * run.dt)
        run.step(2)
        self.assertEqual((run.step_count, run.reaction_steps, run.moves[-1]), (12, 3, 2))
        with self.assertRaises(ValueError):
            Still(preset("extrusion"), 0)


@unittest.skipUnless(HAS_NUMBA, "numba is not installed (requirements-fast.txt)")
class CompiledEngine(unittest.TestCase):
    def kernel_error(self, sim):
        from chromatin_studio.compiled import CompiledSimulation

        expected, _ = sim._mechanics()
        engine = CompiledSimulation(sim.config, _state=wrap_state(sim))
        return relative_error(engine.kernel_forces(), expected)

    def test_forces_equal_the_reference_forces_on_every_preset(self):
        for entry in PRESETS:
            sim = Simulation(preset(entry["id"]))
            sim.step(12 if len(sim.positions) > 1500 else 60)
            self.assertLess(self.kernel_error(sim), 1e-11, entry["id"])

    def test_forces_with_pools_and_tethers(self):
        for label, config in (("reservoir", pooled_model("reservoir")), ("hybrid", pooled_model("hybrid")),
                              ("tethers", tethered_model())):
            sim = Simulation(config)
            sim.step(80)
            self.assertTrue(sim.tethers if label == "tethers" else sim.pooled.any(), label)
            self.assertLess(self.kernel_error(sim), 1e-11, label)

    def test_a_hold_acts_only_beyond_its_radius_and_equally_in_both_engines(self):
        from chromatin_studio.schema import validate_config

        config = preset("coarse_1kb")
        plain = Simulation(config)
        plain.step(20)
        bead = 40
        inside = np.linalg.norm(plain.positions[bead]) + 1.0
        held = dict(config, simulation=dict(config["simulation"], holds=[
            {"bead": bead, "center": [0.0, 0.0, 0.0], "radius": round(float(inside), 3), "stiffness": 2.0}]))
        self.assertTrue(validate_config(held)["valid"])
        sim = Simulation(held)
        sim.step(20)
        np.testing.assert_array_equal(sim.positions, plain.positions)       # within the radius: no force, same run
        self.assertLess(self.kernel_error(sim), 1e-11)
        outside = np.linalg.norm(plain.positions[bead]) - 0.8
        held["simulation"]["holds"][0].update(radius=round(float(outside), 3), center=[0.1, 0.0, 0.0])
        sim = Simulation(held)
        expected, _ = sim._mechanics()
        free, _ = Simulation(config)._mechanics()
        pull = expected[bead] - free[bead]
        delta = sim.positions[bead] - np.array([0.1, 0.0, 0.0])
        distance = np.linalg.norm(delta)
        np.testing.assert_allclose(pull, -2.0 * (distance - held["simulation"]["holds"][0]["radius"]) * delta / distance,
                                   atol=1e-9)
        self.assertEqual(np.count_nonzero(np.abs(expected - free).sum(axis=1) > 1e-12), 1)   # one bead feels it
        self.assertLess(self.kernel_error(sim), 1e-11)
        self.assertFalse(validate_config(dict(config, simulation=dict(config["simulation"], holds=[
            {"bead": 10 ** 6, "radius": 1.0, "stiffness": 1.0}])))["valid"])

    def test_pair_lists_never_miss_a_pair(self):
        """Same noise with margins and with a rebuild every substep: the same trajectory to rounding."""
        from chromatin_studio.compiled import CompiledSimulation

        for name in ("nuclear", "phase_separation", "manuscript_locus"):
            runs = []
            for scale in (CompiledSimulation.margin_scale, 0.0):
                engine = CompiledSimulation(preset(name), reaction_interval=5)
                engine.margin_scale = scale
                engine.resync()
                engine.step(60)
                runs.append(engine)
            self.assertLess(float(np.abs(runs[0].positions - runs[1].positions).max()), 1e-9, name)
            self.assertEqual(len(runs[0].bindings), len(runs[1].bindings))
            self.assertLess(runs[0]._counters[0], runs[1]._counters[0])

    def test_interval_one_follows_the_reference_order_and_conserves_molecules(self):
        from chromatin_studio.compiled import CompiledSimulation

        engine = CompiledSimulation(pooled_model("hybrid"), reaction_interval=1)
        molecules = len(engine.molecules)
        for _ in range(30):
            engine.step(10)
            sim = engine.reference
            parked = sim.pooled[[p["index"] for p in sim.protein_particles]]
            self.assertTrue(np.all(sim.positions[sim.n_chromatin:][parked] == 0))
            self.assertEqual(len(sim.molecules), molecules)
            self.assertTrue(np.isfinite(sim.positions).all())
        self.assertEqual(engine.step_count, 300)
        self.assertEqual(engine.reaction_steps, 300)
        self.assertEqual(engine.snapshot()["engine"], "compiled")

    def test_same_random_numbers_reproduce_the_reference_engine_step_for_step(self):
        # The strongest equivalence test: given the model's own generator, the compiled engine at a
        # reaction interval of 1 must follow the NumPy engine in every discrete quantity, and in
        # every real number to rounding.
        shadow = load_tool("shadow")
        models = [(name, preset_config(name)) for name in ("nuclear", "nucleosome_transcription", "coarse_1kb")]
        models += [("pool", pooled_model("hybrid")), ("reservoir", pooled_model("reservoir")), ("tethers", tethered_model())]
        for name, config in models:
            report = shadow.shadow_run((name, config, 12 if name == "coarse_1kb" else 60, 1e-9, 1, False))
            self.assertTrue(report["identical"], (name, report["differences"]))
            self.assertTrue(report["comparable_for_all_steps"], name)
            self.assertLess(report["largest_position_difference_compared"], 1e-11, name)

    def test_state_comparison_sees_a_single_changed_value(self):
        from chromatin_studio.compiled import CompiledSimulation

        shadow = load_tool("shadow")
        config = preset("nucleosome_transcription")
        reference = Simulation(config)
        other = CompiledSimulation(config, reaction_interval=1, reference_stream=True).reference
        self.assertEqual(shadow.compare(reference, other, 1e-9), [])
        key = next(iter(other.marks))
        other.marks[key][3] = ~other.marks[key][3]
        self.assertTrue(any(f"marks.{key}" in item for item in shadow.compare(reference, other, 1e-9)))
        other.marks[key][3] = ~other.marks[key][3]
        other.genes[0]["mature"] = int(other.genes[0].get("mature", 0)) + 1
        self.assertTrue(any("genes[0].mature" in item for item in shadow.compare(reference, other, 1e-9)))
        other.genes[0]["mature"] -= 1
        other.positions[5, 1] += 1e-6
        self.assertTrue(any("positions" in item for item in shadow.compare(reference, other, 1e-9)))
        other.positions[5, 1] -= 1e-6
        other.rng.random()
        self.assertTrue(any("generators" in item for item in shadow.compare(reference, other, 1e-9)))

    def test_slow_observable_comparison_continues_exactly_and_grades_itself(self):
        import argparse

        tool = load_tool("slow_observables")
        config = checked_config(json.loads((Path(tool.MODELS) / "loop_turnover_fast.json").read_text()))
        arguments = argparse.Namespace(engines=["compiled:2", "compiled:4"], burn_lifetimes=0.5, lifetimes=1.0,
                                       sample_time=0.4, seed=5, checkpoint_minutes=60.0, device_index=None,
                                       precision="mixed")
        plan = tool.make_plan(config, arguments)
        self.assertEqual(plan["total_steps"] % plan["sample_steps"], 0)
        self.assertEqual(plan["sample_steps"] % 4, 0)
        with tempfile.TemporaryDirectory() as whole, tempfile.TemporaryDirectory() as halves:
            # Replica 1 starts from the second kind of conformation.
            self.assertIn("finished", tool._replica((whole, config, "compiled:4", 1, plan))[1])
            task = (halves, config, "compiled:4", 1, plan)
            self.assertIn("stopped", tool._replica(task, stop_at=plan["total_steps"] // 2)[1])
            self.assertTrue((Path(halves) / "compiled_4-r01.cschk").exists())
            self.assertIn("finished", tool._replica(task)[1])
            self.assertFalse((Path(halves) / "compiled_4-r01.cschk").exists())
            one, two = (tool._load_arrays(Path(folder) / "compiled_4-r01.npz") for folder in (whole, halves))
            self.assertEqual(one["meta"]["start"], "territory")
            self.assertEqual(two["meta"]["resumed"], 1)
            self.assertEqual(one["series"], two["series"])          # the interrupted run is the uninterrupted one
            self.assertEqual(one["vectors"], two["vectors"])
            self.assertGreater(sum(one["series"]["unloads"]), 0)
        with tempfile.TemporaryDirectory() as folder:
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                tool.main(["--model", "loop_turnover_fast", "--engines", "compiled:2", "compiled:4", "--replicas", "2",
                           "--burn-lifetimes", "0.5", "--lifetimes", "1", "--sample-time", "0.4", "--workers", "1",
                           "--out", folder])
            report = json.loads((Path(folder) / "report.json").read_text())
            entry = report["engine_reports"]["compiled:4"]
            self.assertEqual(entry["against"], "compiled:2")
            # Two short replicas are a trial: the report must say so itself.
            self.assertEqual(entry["sampling"]["label"], "preliminary")
            self.assertTrue({"burn_in", "production", "replicas"} <= set(entry["sampling"]["unmet"]))
            self.assertIn("loop_size", entry["observables"])
            self.assertIn("Fewer than 8 replicas", out.getvalue())
            # The limit of every tested observable is the standard's own, for that comparison's
            # degrees of freedom (two replicas per engine: between 1 and 2); the tool has none.
            from chromatin_studio import sampling
            self.assertFalse(hasattr(tool, "_z_limit"))
            self.assertTrue(entry["headline"])
            for key in entry["headline"]:
                row = entry["observables"][key]
                self.assertTrue(1.0 <= row["degrees_of_freedom"] <= 2.0)
                self.assertAlmostEqual(row["z_limit"], sampling.z_limit(len(entry["headline"]), row["degrees_of_freedom"]))
                self.assertGreater(row["z_limit"], entry["z_limit_normal"])
            self.assertEqual(entry["z_limit_normal"], sampling.z_limit(len(entry["headline"])))
            self.assertIn("Student's t", out.getvalue())
            # The same command again runs nothing and reports the same numbers.
            with contextlib.redirect_stdout(io.StringIO()) as again:
                tool.main(["--model", "loop_turnover_fast", "--engines", "compiled:2", "compiled:4", "--replicas", "2",
                           "--burn-lifetimes", "0.5", "--lifetimes", "1", "--sample-time", "0.4", "--workers", "1",
                           "--out", folder])
            self.assertEqual(again.getvalue().count("already finished"), 4)
            self.assertEqual(json.loads((Path(folder) / "report.json").read_text())["engine_reports"]["compiled:4"]["observables"],
                             entry["observables"])

    def test_extruder_rule_alone_does_not_depend_on_the_reaction_interval(self):
        tool = load_tool("slow_observables")
        config = checked_config(json.loads((Path(tool.MODELS) / "loop_turnover_fast.json").read_text()))
        result = tool.extruder_alone(config, [1, 16], 400.0, 4, seed=3)
        self.assertAlmostEqual(result["expected_unload_rate"], 0.1)
        for row in result["intervals"].values():
            # 400 time units x 4 runs: about 160 unloading events, so 8% statistical error.
            self.assertLess(abs(row["unload_rate"] - 0.1), 4 * max(row["unload_rate_sem"], 0.008))
        a, b = result["intervals"]["1"], result["intervals"]["16"]
        self.assertLess(abs(a["loop_size"] - b["loop_size"]), 4 * float(np.hypot(a["loop_size_sem"], b["loop_size_sem"])))

    def test_comparison_tool_grades_itself_against_the_sampling_standard(self):
        equivalence = load_tool("equivalence")
        config = pooled_model("hybrid")
        engines = ["compiled:1", "compiled:2"]
        results, series, starts = ({engine: [] for engine in engines} for _ in range(3))
        for engine in engines:
            for replica in range(4):
                kind = equivalence.STARTS[replica % 2]
                _, result, _ = equivalence._replica(({**config, "seed": 5 + replica}, engine, 400, 80, 20, 2,
                                                     None, "mixed", 1, kind))
                series[engine].append(result.pop("_series"))
                starts[engine].append(result.pop("_start"))
                dt = result.pop("_dt")
                results[engine].append(result)
        self.assertEqual(starts["compiled:1"], ["walk", "territory", "walk", "territory"])
        table = equivalence.compare(results, "compiled:1")
        blocks, diagnostics = equivalence.grade(table, series, starts, engines, headline=["pooled_particles"],
                                                tau=2.0, tau_source="analytical", dt=dt, steps=400, burn=80,
                                                every=20, allowed=0.10)
        block = blocks["compiled:2"]
        # 400 steps and 4 replicas are a trial; the block must say what is missing.
        self.assertEqual(block["label"], "preliminary")
        self.assertTrue({"burn_in", "production", "replicas"} <= set(block["unmet"]))
        self.assertIn("drift_z", diagnostics["compiled:2"]["pooled_particles"])
        self.assertEqual(block["headline"], ["pooled_particles"])
        # Formation and dissolution of a large cluster are counted with two thresholds.
        cluster = checked_config(json.loads((Path(equivalence.MODELS) / "sticker_cluster.json").read_text()))
        # No burn-in: the run starts mixed, so the first formation falls inside the counted window.
        _, counted, _ = equivalence._replica((cluster, "compiled:2", 2000, 0, 40, 2, None, "mixed", 1, None, (2, 8)))
        for key in ("rate.cluster_formed", "rate.cluster_dissolved", "condensed"):
            self.assertIn(key, counted)
        self.assertGreater(counted["largest_cluster"], 4.0)        # three bonds per molecule: more than pairs
        self.assertGreater(counted["rate.cluster_formed"], 0.0)
        self.assertGreater(counted["condensed"], 0.0)
        # A quantity present in a single replica gets no z value instead of an infinite one.
        lonely = {"a": [{"x": 1.0, "y": 2.0}, {"x": 2.0}], "b": [{"x": 1.5, "y": 3.0}, {"x": 2.5, "y": 4.0}]}
        compared = equivalence.compare(lonely, "a")["b"]
        self.assertIn("z", compared["x"])
        self.assertNotIn("z", compared["y"])

    def test_comparison_tool_reports_rates_dynamics_and_resolution(self):
        equivalence = load_tool("equivalence")
        config = pooled_model("hybrid")
        results = {}
        for engine in ("numpy", "compiled:2"):
            results[engine] = []
            for replica in range(3):
                _, result, backend = equivalence._replica(({**config, "seed": 5 + replica}, engine, 400, 80, 20, 2,
                                                           None, "mixed", 2))
                results[engine].append(result)
        row = results["compiled:2"][0]
        for key in ("rate.chromatin_bind.tf", "rate.chromatin_unbind.tf", "rate.protein_link_formed",
                    "pooled_particles.sd", "pooled_particles.lag1", "pooled_particles@1/2", "pooled_particles@2/2"):
            self.assertIn(key, row)
        self.assertEqual(row["_events_not_seen"], 0.0)
        table = equivalence.compare(results, "numpy")
        self.assertIn("detectable_relative", table["compiled:2"]["pooled_particles"])
        sd, lag1 = equivalence._dynamics([0.0, 1.0, 0.0, 1.0, 0.0, 1.0])
        self.assertAlmostEqual(sd, 0.5)
        self.assertLess(lag1, -0.8)

    def test_diverging_model_is_reported(self):
        from chromatin_studio.compiled import CompiledSimulation

        engine = CompiledSimulation(preset("extrusion"), reaction_interval=4)
        engine.reference.positions[5] = engine.reference.positions[6]
        with self.assertRaises(FloatingPointError):
            engine.step(4)

    def test_checkpoint_continues_identically(self):
        from chromatin_studio.compiled import CompiledSimulation

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.cschk"
            for name, interval, first, second in (("nuclear", 4, 102, 99), ("extrusion", 1, 40, 40),
                                                  ("phase_separation", 3, 31, 30)):
                running = CompiledSimulation(preset(name), reaction_interval=interval)
                running.step(first)                      # stops inside a reaction interval when first % interval != 0
                header = checkpoint.save(running, path)
                running.step(second)
                restored = checkpoint.load(path)
                restored.step(second)
                self.assertEqual(fingerprint(running), fingerprint(restored), name)
                self.assertEqual((header["engine"], header["step"]), ("compiled", first))
            hybrid = CompiledSimulation(pooled_model("hybrid"), reaction_interval=2)
            hybrid.step(100)
            checkpoint.save(hybrid, path)
            hybrid.step(100)
            restored = checkpoint.load(path)
            restored.step(100)
            self.assertEqual(fingerprint(hybrid), fingerprint(restored))

    def test_long_run_driver_resumes_identically(self):
        config = preset("nuclear")
        with tempfile.TemporaryDirectory() as folder:
            quiet = lambda message: None
            longrun.run(config, Path(folder) / "whole", steps=400, reaction_interval=4, sample_every=100, report=quiet)
            longrun.run(config, Path(folder) / "parts", steps=200, reaction_interval=4, sample_every=100, report=quiet)
            longrun.run(config, Path(folder) / "parts", steps=400, reaction_interval=4, sample_every=100, report=quiet)
            lines = {}
            for name in ("whole", "parts"):
                rows = [json.loads(line) for line in (Path(folder) / name / longrun.SAMPLES).read_text().splitlines()]
                for row in rows:
                    row.pop("wall_seconds", None)
                lines[name] = rows
            self.assertEqual(lines["whole"], lines["parts"])
            self.assertEqual(len(lines["whole"]), 5)
            record = json.loads((Path(folder) / "parts" / longrun.RUN).read_text())
            self.assertEqual((record["resumed_at_steps"], record["finished"]), ([200], True))
            with self.assertRaises(checkpoint.CheckpointError):
                longrun.run(config, Path(folder) / "parts", steps=500, engine="numpy", report=quiet)
            with self.assertRaises(checkpoint.CheckpointError):
                longrun.run(config, Path(folder) / "parts", steps=500, reaction_interval=8, report=quiet)
            with self.assertRaises(checkpoint.CheckpointError):
                longrun.run(preset("extrusion"), Path(folder) / "parts", steps=500, report=quiet)


class ReferenceCheckpoint(unittest.TestCase):
    def test_reference_engine_continues_identically(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.cschk"
            for name in SMALL:
                running = Simulation(preset(name))
                running.step(25)
                checkpoint.save(running, path)
                running.step(25)
                restored = checkpoint.load(path)
                restored.step(25)
                self.assertEqual(fingerprint(running), fingerprint(restored), name)

    def test_barrier_outcomes_survive_a_restart(self):
        config = preset_config("extrusion")
        config["chromatin"]["barriers"] = [{"bead": 40, "direction": "left", "stall_probability": 0.5},
                                           {"bead": 90, "direction": "right", "stall_probability": 0.5}]
        config["cohesin"]["step_rate"] = 20.0
        running = Simulation(checked_config(config))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.cschk"
            for _ in range(60):
                running.step(10)
                if running._stall_checks:
                    break
            checkpoint.save(running, path)
            restored = checkpoint.load(path)
            self.assertEqual(len(restored._stall_checks), len(running._stall_checks))
            for (identity, _), entry in restored._stall_checks.items():
                self.assertEqual(identity, id(entry[0]))
                self.assertTrue(any(entry[0] is pair for pair in restored.cohesin))
            running.step(200)
            restored.step(200)
            self.assertEqual(fingerprint(running), fingerprint(restored))

    def test_saving_does_not_change_the_run(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Simulation(preset("epigenetic")), Simulation(preset("epigenetic"))
            a.step(15)
            b.step(15)
            checkpoint.save(a, Path(folder) / "run.cschk")
            a.step(15)
            b.step(15)
            self.assertEqual(fingerprint(a), fingerprint(b))

    def test_damaged_changed_and_foreign_files_are_refused(self):
        sim = Simulation(preset("extrusion"))
        sim.step(5)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.cschk"
            header = checkpoint.save(sim, path)
            self.assertEqual(checkpoint.read_header(path)["state_sha256"], header["state_sha256"])
            self.assertEqual(checkpoint.differences(header), [])
            self.assertEqual(os.listdir(folder), ["run.cschk"])           # no temporary file left behind
            data = path.read_bytes()
            damaged = Path(folder) / "damaged.cschk"
            damaged.write_bytes(data[:-40] + bytes(40))
            with self.assertRaises(checkpoint.CheckpointError):
                checkpoint.load(damaged)
            damaged.write_bytes(b"not a checkpoint")
            with self.assertRaises(checkpoint.CheckpointError):
                checkpoint.load(damaged)
            original = checkpoint.source_hash
            checkpoint.source_hash = lambda: "0" * 64
            try:
                with self.assertRaises(checkpoint.CheckpointMismatch):
                    checkpoint.load(path)
                restored = checkpoint.load(path, allow_changed=True)
                self.assertEqual(restored.checkpoint_differences, ["the simulation source code changed"])
            finally:
                checkpoint.source_hash = original

    def test_unpickler_only_builds_simulation_state(self):
        for payload in (pickle.dumps(os.system), pickle.dumps(checkpoint.save), pickle.dumps(io.BytesIO)):
            with self.assertRaises(checkpoint.CheckpointError):
                checkpoint._Unpickler(io.BytesIO(payload)).load()
        self.assertEqual(checkpoint._Unpickler(io.BytesIO(pickle.dumps({"a": np.arange(3)}))).load()["a"].tolist(),
                         [0, 1, 2])

    def test_summary_is_read_only(self):
        sim = Simulation(preset("nuclear"))
        sim.step(10)
        before = fingerprint(sim)
        line = longrun.summary(sim)
        self.assertEqual(before, fingerprint(sim))
        self.assertEqual(line["step"], 10)
        json.dumps(line)


@unittest.skipUnless(HAS_OPENMM, "OpenMM is not installed")
class OpenMMCoupledEngine(unittest.TestCase):
    """Reference platform only: these check the force expressions and bookkeeping, not GPU speed or GPU results."""

    def device_error(self, sim):
        from chromatin_studio.openmm_coupled import CoupledSimulation

        expected, energy = sim._mechanics()
        state = {key: value for key, value in wrap_state(sim).items() if key != "noise"}
        engine = CoupledSimulation(sim.config, platform="Reference", reaction_interval=1, _state=state)
        forces, device_energy = engine.device_forces_and_energy()
        live = ~sim.pooled
        self.assertLess(abs(device_energy - energy), 1e-7 * max(1.0, abs(energy)))
        return relative_error(forces[live], expected[live])

    def test_forces_equal_the_reference_forces(self):
        for name in SMALL:
            sim = Simulation(preset(name))
            sim.step(60)
            self.assertLess(self.device_error(sim), 1e-9, name)
        for label, config in (("hybrid", pooled_model("hybrid")), ("tethers", tethered_model())):
            sim = Simulation(config)
            sim.step(80)
            self.assertLess(self.device_error(sim), 1e-9, label)
        config = preset(SMALL[0])                                           # a held bead, beyond its radius and within it
        for radius in (0.2, 50.0):
            held = dict(config, simulation=dict(config["simulation"], holds=[
                {"bead": 5, "center": [0.3, 0.0, 0.0], "radius": radius, "stiffness": 2.0}]))
            sim = Simulation(held)
            sim.step(60)
            self.assertLess(self.device_error(sim), 1e-9, f"hold {radius}")

    def test_runs_and_checkpoint_continues_identically_on_the_reference_platform(self):
        from chromatin_studio.openmm_coupled import CoupledSimulation

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.cschk"
            running = CoupledSimulation(preset("nuclear"), platform="Reference", reaction_interval=4)
            running.step(42)
            self.assertEqual(running.snapshot()["engine"], "openmm-coupled")
            checkpoint.save(running, path)
            running.step(38)
            restored = checkpoint.load(path)
            restored.step(38)
            self.assertEqual(fingerprint(running)[:6], fingerprint(restored)[:6])
            self.assertEqual(running.step_count, 80)

    def test_link_cutoff_grows_before_a_link_can_leave_it(self):
        from chromatin_studio.openmm_coupled import CoupledSimulation

        running = CoupledSimulation(preset("extrusion"), platform="Reference", reaction_interval=2)
        first = running.backend_metadata["cohesin_link_cutoff"]
        running.link_headroom = 0.01                       # every link counts as stretched
        running.step(4)
        self.assertGreaterEqual(running.cutoff_growths, 1)
        self.assertGreater(running.backend_metadata["cohesin_link_cutoff"], first)
        running.link_headroom = 0.8
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.cschk"
            checkpoint.save(running, path)
            running.step(20)
            restored = checkpoint.load(path)
            self.assertEqual(restored.cutoff_growths, running.cutoff_growths)
            restored.step(20)
            self.assertEqual(fingerprint(running)[:6], fingerprint(restored)[:6])
        expected, _ = running.reference._mechanics()
        forces, _ = running.device_forces_and_energy()
        self.assertLess(relative_error(forces, expected), 1e-9)
        running.reference.positions[running.reference.cohesin[0][0]] += 1000.0      # far beyond any cutoff
        with self.assertRaises(FloatingPointError):
            running._check_links()

    def test_missing_platform_is_an_error_not_a_fallback(self):
        import openmm as mm

        from chromatin_studio.openmm_backend import BackendUnavailableError
        from chromatin_studio.openmm_coupled import CoupledSimulation

        names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
        if "CUDA" in names:
            self.skipTest("CUDA is available here; the missing-platform path cannot be exercised")
        with self.assertRaises(BackendUnavailableError):
            CoupledSimulation(preset("extrusion"), platform="CUDA")


if __name__ == "__main__":
    unittest.main()
