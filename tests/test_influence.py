"""Influence readout: paired forks, perturbations and the statistics of their differences."""
import copy
import json
import math
import tempfile
import unittest

import numpy as np

from chromatin_studio import influence
from chromatin_studio.components.core import bare_config, validated
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import checked_config, preset_config


def extrusion_model(beads=120, count=4, barrier=60):
    """A 1D loop-extrusion model: one impermeable two-sided barrier, no other chemistry."""
    config = bare_config(beads, seed=5, dt=0.01, radius=8.0)
    config["chromatin"]["barriers"] = [{"bead": barrier, "direction": "both"}]
    config["cohesin"] = {"enabled": True, "count": count, "step_rate": 1.0, "off_rate": 0.05, "spring_k": 5.0}
    return validated(config)


def sticky_model(beads=160):
    """A bare chain with two sticky domains (mark M attracts itself)."""
    radius = (3 * beads / (4 * math.pi * 0.3)) ** (1 / 3)
    config = bare_config(beads, seed=7, dt=0.004, radius=round(radius, 3), bond_length=1.0, bond_k=200.0,
                         persistence_length=0.05, repulsion=6.0, diffusion=0.08)
    config["marks"] = [{"id": "M", "name": "M", "color": "#8064b0", "decay_rate": 0.0, "spread_rate": 0.0,
                        "contact_radius": 1.25}]
    config["chromatin"]["initial_marks"] = [{"start": 20, "end": 39, "mark": "M"}, {"start": 100, "end": 119, "mark": "M"}]
    config["chromatin"]["state_interactions"] = [{"a": "M", "b": "M", "strength": 0.8, "radius": 2.0, "min_separation": 3}]
    return validated(config)


class PairedEngineTests(unittest.TestCase):
    def test_paired_engine_with_one_stream_is_the_plain_engine(self):
        # Guards the overridden Brownian move against drifting from the engine's.
        for preset in ("coarse_1kb", "phase_separation"):
            config = preset_config(preset)
            plain = Simulation(copy.deepcopy(config))
            paired = influence.PairedSimulation(copy.deepcopy(config))
            paired.noise_rng = paired.rng
            plain.step(6)
            paired.step(6)
            self.assertTrue(np.array_equal(plain.positions, paired.positions), preset)
            self.assertEqual(plain.rng.random(), paired.rng.random(), preset)

    def test_fork_replays_the_parent_and_leaves_it_untouched(self):
        parent = influence.PairedSimulation(preset_config("coarse_1kb"))
        parent.step(8)
        before = parent.positions.copy()
        clone = influence.fork(parent)
        influence.apply_perturbation(clone, {"kind": "remove_barrier", "bead": 724})
        self.assertTrue(np.array_equal(parent.positions, before))
        self.assertIn(724, parent.barriers)
        twin = influence.fork(parent)
        parent.step(10)
        twin.step(10)
        self.assertTrue(np.array_equal(parent.positions, twin.positions))
        self.assertEqual(parent.cohesin, twin.cohesin)
        self.assertEqual(len(parent.bindings), len(twin.bindings))
        self.assertEqual(parent.rng.random(), twin.rng.random())

    def test_fork_keeps_captured_cohesin_legs_captured(self):
        # Leaky barriers store one capture draw per arriving leg, keyed by object identity.
        config = extrusion_model(count=6)
        config["chromatin"]["barriers"] = [{"bead": 60, "direction": "both", "stall_probability": 0.5}]
        parent = influence.PairedSimulation(checked_config(config))
        for _ in range(400):
            parent.advance_reactions(0.05)
            parent.advance_bookkeeping(0.05)
        self.assertTrue(parent._stall_checks)
        clone = influence.fork(parent)
        live = {id(pair) for pair in clone.cohesin}
        self.assertTrue(all(key[0] in live for key in clone._stall_checks))
        for _ in range(200):
            for sim in (parent, clone):
                sim.advance_reactions(0.05)
                sim.advance_bookkeeping(0.05)
        self.assertEqual(parent.cohesin, clone.cohesin)

    def test_arms_share_thermal_noise_until_the_perturbation_arrives(self):
        base = influence.PairedSimulation(sticky_model())
        base.step(20)
        plain, changed = influence.fork(base), influence.fork(base)
        influence.apply_perturbation(changed, {"kind": "set_mark", "start": 20, "end": 39, "mark": "M", "value": False})
        plain.step(2)
        changed.step(2)
        moved = np.linalg.norm(plain.positions - changed.positions, axis=1)
        self.assertGreater(moved[20:40].max(), 0.0)
        # Forces travel one bond or one contact per step: distant beads are still bit-identical.
        untouched = moved == 0.0
        self.assertGreater(untouched.sum(), 20)
        independent = influence.fork(base, noise_seed=99)
        independent.step(2)
        self.assertTrue(np.all(np.linalg.norm(plain.positions - independent.positions, axis=1) > 0))


class PerturbationTests(unittest.TestCase):
    def test_live_tables_match_a_model_built_from_the_perturbed_configuration(self):
        config = preset_config("coarse_1kb")
        cases = [{"kind": "remove_barrier", "bead": 724},
                 {"kind": "add_barrier", "bead": 900, "direction": "left", "stall_probability": 0.4},
                 {"kind": "region", "region": "gene_a_enhancer", "enabled": False},
                 {"kind": "region", "region": "gene_a_enhancer", "set": {"tf_affinity_multiplier": 1.0}},
                 {"kind": "gene", "gene": "gene_a", "set": {"on_rate": 0.0, "initiation_rate": 0.0}},
                 {"kind": "protein", "species": "hp1", "set": {"on_rate": 0.0}},
                 {"kind": "cohesin", "set": {"off_rate": 0.01}}]
        spec = influence.normalize_spec(config, {"perturbations": cases})
        for perturbation in spec["perturbations"]:
            live = influence.PairedSimulation(copy.deepcopy(config))
            influence.apply_perturbation(live, perturbation)
            rebuilt = Simulation(checked_config(copy.deepcopy(live.config)))
            label = perturbation["label"]
            self.assertEqual(live.barriers, rebuilt.barriers, label)
            self.assertEqual(live.barrier_stall, rebuilt.barrier_stall, label)
            self.assertEqual([r["id"] for r in live._enabled_regions], [r["id"] for r in rebuilt._enabled_regions], label)
            self.assertEqual(set(live._region_affinity_multipliers), set(rebuilt._region_affinity_multipliers), label)
            for species, values in live._region_affinity_multipliers.items():
                self.assertTrue(np.array_equal(values, rebuilt._region_affinity_multipliers[species]), label)
            self.assertEqual([g["config"] for g in live.genes], [g["config"] for g in rebuilt.genes], label)
            self.assertEqual(live.species, rebuilt.species, label)
            self.assertEqual(live.cohesin_config, rebuilt.cohesin_config, label)

    def test_held_mark_stays_and_released_mark_decays(self):
        config = sticky_model()
        config["marks"][0]["decay_rate"] = 5.0
        config = checked_config(config)
        for hold, expected in ((True, 1.0), (False, 0.0)):
            sim = influence.PairedSimulation(copy.deepcopy(config))
            perturbation = {"kind": "set_mark", "start": 60, "end": 69, "mark": "M", "value": True, "hold": hold}
            influence.apply_perturbation(sim, perturbation)
            influence._advance(sim, 400, influence.normalize_spec(config, {"perturbations": [perturbation]}),
                               [perturbation] if hold else [])
            self.assertEqual(float(sim.bead_mark_fraction("M")[60:70].mean()), expected)

    def test_specifications_are_validated(self):
        config = preset_config("coarse_1kb")
        good = {"kind": "remove_barrier", "bead": 724}
        for bad in ({"perturbations": []},
                    {"perturbations": [{"kind": "teleport"}]},
                    {"perturbations": [{"kind": "remove_barrier"}]},
                    {"perturbations": [{"kind": "remove_barrier", "bead": 99999}]},
                    {"perturbations": [{"kind": "set_mark", "start": 0, "end": 5, "mark": "nope", "value": True}]},
                    {"perturbations": [{"kind": "gene", "gene": "gene_a", "set": {"start": 3}}]},
                    {"perturbations": [{"kind": "gene", "gene": "missing", "set": {"on_rate": 0}}]},
                    {"perturbations": [good, dict(good, id="p0")]},
                    {"perturbations": [dict(good, id="baseline")]},
                    {"perturbations": [good], "steps": 10, "sample_every": 20},
                    {"perturbations": [good], "null": "maybe"},
                    {"perturbations": [good], "no_such_option": 1}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                influence.normalize_spec(config, bad)
        spec = influence.normalize_spec(config, {"perturbations": [good]})
        self.assertEqual(spec["perturbations"][0]["source"], [724, 724])

    def test_scans_cover_the_model(self):
        config = preset_config("coarse_1kb")
        self.assertEqual(len(influence.scan_perturbations(config, "ctcf")), 14)
        self.assertEqual([p["region"] for p in influence.scan_perturbations(config, "regions")],
                         ["gene_a_enhancer", "gene_a_promoter"])
        self.assertEqual(len(influence.scan_perturbations(config, "genes")), 1)
        self.assertEqual(len(influence.scan_perturbations(config, "mark_domains", mark="H3K9me3")), 1)
        tiles = influence.scan_perturbations(config, "tile", mark="H3K9me3", width=500)
        self.assertEqual([(p["start"], p["end"]) for p in tiles], [(0, 499), (500, 999), (1000, 1499), (1500, 1999)])
        influence.normalize_spec(config, {"perturbations": influence.scan_perturbations(config, "ctcf") + tiles})


class StatisticsTests(unittest.TestCase):
    def test_false_discovery_rate_is_monotonic_and_bounded(self):
        p = np.array([0.001, 0.2, 0.03, np.nan, 0.9])
        q = influence._bh(p)
        self.assertTrue(np.isnan(q[3]))
        finite = ~np.isnan(q)
        self.assertTrue(np.all(q[finite] >= p[finite]))
        self.assertTrue(np.all(q[finite] <= 1))
        order = np.argsort(p[finite])
        self.assertTrue(np.all(np.diff(q[finite][order]) >= 0))

    def test_paired_statistics(self):
        differences = np.array([[1.0, 0.0, 2.0], [1.2, 0.0, -2.0], [0.8, 0.0, 2.0], [1.0, 0.0, -2.0]])
        mean, sem, t, p = influence._paired(differences)
        self.assertAlmostEqual(mean[0], 1.0)
        self.assertLess(p[0], 0.01)       # consistent shift
        self.assertEqual(p[1], 1.0)       # nothing changed at all
        self.assertGreater(p[2], 0.5)     # large but inconsistent


class EndToEndTests(unittest.TestCase):
    def test_removing_a_barrier_is_detected_where_it_was_and_the_null_is_clean(self):
        config = extrusion_model()
        spec = {"mechanics": False, "reaction_interval": 0.05, "burn_in_steps": 400, "steps": 6000, "sample_every": 5,
                "windows": 2, "replicates": 6, "null": "independent", "bin_beads": 10,
                "perturbations": [{"id": "no_barrier", "kind": "remove_barrier", "bead": 60}]}
        with tempfile.TemporaryDirectory() as folder:
            report = influence.run(config, spec, output=folder)
            json.dumps(report, allow_nan=False)
            row = report["observables"]["cohesin_legs"]["rows"]["no_barrier"]
            # Legs pile up at an impermeable barrier; removing it lowers the count in its bin (bin 6).
            self.assertLess(row["delta"][6], 0)
            self.assertIn(6, row["significant"])
            self.assertEqual(report["observables"]["cohesin_legs"]["null_significant"], 0)
            self.assertEqual(row["distance_kb"][6], abs(64.5 - 60) * config["chromatin"]["bp_per_bead"] / 1000)
            # Running again keeps the finished replicates; a changed plan is refused.
            again = influence.run(config, spec, output=folder)
            self.assertEqual(again["observables"]["cohesin_legs"]["rows"]["no_barrier"]["delta"], row["delta"])
            with self.assertRaises(ValueError):
                influence.run(config, dict(spec, steps=7000), output=folder)
            rebuilt = influence.analyze(folder)
            self.assertEqual(rebuilt["changed_since_run"], [])
            self.assertEqual(rebuilt["missing_replicates"], 0)

    def test_three_dimensional_run_reports_contacts_with_the_source(self):
        config = sticky_model()
        spec = {"burn_in_steps": 60, "steps": 240, "sample_every": 20, "windows": 2, "replicates": 2, "bin_beads": 20,
                "perturbations": [{"id": "erase", "kind": "set_mark", "start": 20, "end": 39, "mark": "M", "value": False,
                                   "hold": True}]}
        report = influence.run(config, spec)
        json.dumps(report, allow_nan=False)
        for name in ("contact_with_source", "distance_to_source", "contact_degree", "bin_radius", "mark:M"):
            self.assertIn(name, report["observables"])
        row = report["observables"]["mark:M"]["rows"]["erase"]
        self.assertEqual(row["delta"][1], -1.0)                  # the erased domain
        self.assertEqual(row["delta"][5], 0.0)                   # the other domain keeps its mark
        self.assertEqual(report["bins"]["count"], 8)
        self.assertEqual(len(report["observables"]["contact_with_source"]["rows"]["erase"]["by_window"]), 2)

    def test_reading_observables_does_not_change_the_run(self):
        config = preset_config("coarse_1kb")
        spec = influence.normalize_spec(config, {"perturbations": [{"kind": "remove_barrier", "bead": 724}]})
        watched = influence.PairedSimulation(copy.deepcopy(config))
        plain = influence.PairedSimulation(copy.deepcopy(config))
        bins = influence._Bins(watched.n_chromatin, spec["bin_beads"])
        for _ in range(4):
            watched.step(2)
            plain.step(2)
            influence._sample(watched, bins, spec)
        self.assertTrue(np.array_equal(watched.positions, plain.positions))
        self.assertEqual(watched.rng.random(), plain.rng.random())
        self.assertEqual(watched.noise_rng.random(), plain.noise_rng.random())


class CommandLineTests(unittest.TestCase):
    def test_run_show_and_analyze_from_the_command_line(self):
        import contextlib
        import io
        from pathlib import Path

        with tempfile.TemporaryDirectory() as folder:
            model = Path(folder) / "model.json"
            model.write_text(json.dumps(extrusion_model()), encoding="utf-8")
            output = str(Path(folder) / "scan")
            options = ["mechanics=false", "reaction_interval=0.5", "burn_in_steps=100", "steps=400", "sample_every=10",
                       "windows=2", "replicates=2", "bin_beads=20", 'null="independent"', 'sample_unit="window"']
            arguments = ["run", "--config", str(model), "--scan", "ctcf", "--output", output]
            for option in options:
                arguments += ["--set", option]
            printed = io.StringIO()
            with contextlib.redirect_stdout(printed):
                self.assertEqual(influence.main(arguments), 0)
                self.assertEqual(influence.main(["show", output]), 0)
                self.assertEqual(influence.main(["analyze", output]), 0)
            self.assertIn("1 perturbations, 2 replicates, 6 bins", printed.getvalue())
            report = json.loads((Path(output) / "report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["statistics"]["samples"], 4)
            self.assertEqual(report["perturbations"][0]["id"], "ctcf_60")
            self.assertEqual(report["changed_since_run"], [])


if __name__ == "__main__":
    unittest.main()
