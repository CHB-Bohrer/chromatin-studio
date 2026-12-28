"""Research scales of the three trust studies: sizing, engines, recorded series and grading."""
import json
import math
import tempfile
import types
import unittest
from pathlib import Path

import numpy as np

from chromatin_studio.components import environment_size, region_influence, run_sizing, runner, strand_crossing

try:
    import numba  # noqa: F401
    HAVE_NUMBA = True
except Exception:  # pragma: no cover
    HAVE_NUMBA = False
try:
    import openmm  # noqa: F401
    HAVE_OPENMM = True
except Exception:  # pragma: no cover
    HAVE_OPENMM = False


def quiet(*_):
    return None


class RunSizingTests(unittest.TestCase):
    def test_rouse_estimate_and_steps(self):
        # <R^2> s / (3 pi^2 D) with <R^2> = 2 s and D = 0.08.
        self.assertAlmostEqual(run_sizing.rouse_time(100), 2.0 * 100 ** 2 / (3 * math.pi ** 2 * 0.08))
        self.assertEqual(run_sizing.tau_steps(2.0, 100, 0.004), math.ceil(2.0 * run_sizing.rouse_time(100) / 0.004))

    def test_replicas_take_the_start_kinds_in_turn(self):
        params = {"seed": 2026, "starts": ["walk", "compact"]}
        kinds = [run_sizing.start_kind(params, 2026 + 3000 + replica) for replica in range(4)]
        self.assertEqual(kinds, ["walk", "compact", "walk", "compact"])
        self.assertEqual(run_sizing.start_kind({"seed": 1}, 5), "walk")

    def test_unknown_engine_is_refused(self):
        params = runner.parameters("environment_size", "smoke")
        config = environment_size.model(environment_size.cases(params)[0], params, 1)
        with self.assertRaises(ValueError):
            run_sizing.make_engine(config, {"engine": "fastest"})

    def test_tracker_keeps_a_bounded_number_of_vector_samples(self):
        tracker = run_sizing.VectorTracker(300, 10, 5000, 0.5)
        self.assertEqual(tracker.separations, [8, 16, 32, 64, 128, 256])
        x = np.cumsum(np.random.default_rng(1).normal(size=(300, 3)), axis=0)
        for index in range(5000):
            tracker.record(index, x)
        result = tracker.result()
        self.assertEqual(np.array(result["vectors"]["64"]).shape, (1000, 8, 3))
        self.assertAlmostEqual(result["vector_interval"], 2.5)
        first = tracker.first[64][0]
        self.assertTrue(np.allclose(result["vectors"]["64"][0][0], x[first + 64] - x[first], atol=1e-3))

    def test_relaxation_time_is_taken_at_or_above_the_claim(self):
        table = [{"separation": 8, "tau": 10.0, "resolved": True, "lower_bound": None},
                 {"separation": 32, "tau": None, "resolved": False, "lower_bound": 400.0}]
        self.assertEqual(run_sizing.tau_at(table, 6), (10.0, True, 8))
        self.assertEqual(run_sizing.tau_at(table, 20), (400.0, False, 32))     # never decayed: a lower bound
        self.assertEqual(run_sizing.tau_at(table, 90), (400.0, False, 32))
        self.assertEqual(run_sizing.tau_at([], 5), (None, False, None))

    def test_provenance_needs_every_replica_one_engine_and_a_recorded_backend(self):
        run = {"engine": "compiled", "platform": "cpu", "run_sizing_sha256": "a"}
        self.assertTrue(run_sizing.provenance([[run, run]], 2))
        self.assertFalse(run_sizing.provenance([[run]], 2))
        self.assertFalse(run_sizing.provenance([[run, dict(run, engine="numpy")]], 2))
        self.assertIsNone(run_sizing.provenance([[{"rate": 1.0}]], 1))         # an older run: not assessable


class EnvironmentResearchTests(unittest.TestCase):
    def test_research_scale_adds_a_half_time_step_case_and_sizes_runs_from_relaxation_times(self):
        params = runner.parameters("environment_size", "research")
        cases = {case["id"]: case for case in environment_size.cases(params)}
        self.assertIn("chain_250_half_dt", cases)
        self.assertGreaterEqual(params["replicas"], 8)
        margin, (a, b), (c, d) = params["tau_margin"], params["tau_law"], params["cap_law"]
        self.assertGreaterEqual(margin, 1.0)
        # A whole chain: its free Rouse time or the sphere's cap, whichever is shorter.
        whole = environment_size.run_plan(params, cases["chain_250"], 0.004)
        tau = margin * min(run_sizing.rouse_time(250), c * 250 ** d)
        self.assertEqual((whole["sized_for_beads"], whole["sized_from"]), (250, "sphere_cap"))
        self.assertEqual(whole["burn_in_steps"], math.ceil(5.0 * tau / 0.004))
        self.assertEqual(whole["steps"], math.ceil(10.0 * tau / 0.004))
        # A separation inside a longer chain: the measured law, far above its own Rouse time.
        inner = environment_size.run_plan(params, cases["chain_2000"], 0.004)
        self.assertEqual(inner["sized_from"], "law")
        self.assertAlmostEqual(inner["rouse_estimate"], margin * a * params["equilibrate_beads"] ** b)
        self.assertGreater(inner["rouse_estimate"], 10 * run_sizing.rouse_time(params["equilibrate_beads"]))
        self.assertEqual(environment_size.run_plan(params, cases["chain_1000"], 0.004)["sized_from"], "sphere_cap")
        # Without the cap and the margin the plan is the earlier one.
        plain = dict(params, cap_law=None, tau_margin=1.0)
        self.assertEqual(environment_size.run_plan(plain, cases["chain_250"], 0.004)["steps"],
                         math.ceil(10.0 * run_sizing.rouse_time(250) / 0.004))
        self.assertAlmostEqual(environment_size.run_plan(plain, cases["chain_2000"], 0.004)["rouse_estimate"],
                               a * params["equilibrate_beads"] ** b)
        # The half-step case covers the same time in twice the steps.
        half = environment_size.run_plan(params, cases["chain_250_half_dt"], 0.002)
        self.assertEqual(half["steps"], math.ceil(10.0 * tau / 0.002))
        self.assertEqual(environment_size.model(cases["chain_250_half_dt"], params, 1)["simulation"]["dt"], 0.002)

    def test_existing_scales_keep_their_run_lengths(self):
        params = runner.parameters("environment_size", "standard")
        plan = environment_size.run_plan(params, environment_size.cases(params)[0], 0.004)
        self.assertEqual((plan["burn_in_steps"], plan["steps"], plan["sample_every"]), (100000, 200000, 1000))
        self.assertEqual(len(environment_size.cases(params)), 5)

    def run_case(self, **extra):
        params = dict(runner.parameters("environment_size", "smoke"), steps=400, burn_in_steps=100, **extra)
        case = environment_size.cases(params)[0]
        return [environment_size.simulate(params, case, params["seed"] + replica, quiet) for replica in range(2)]

    def check_record(self, runs, engine):
        for run, start in zip(runs, ("walk", "compact")):
            self.assertEqual((run["engine"], run["start"]), (engine, start))
            self.assertAlmostEqual(run["burn_in_time"], 0.4, places=6)
            self.assertAlmostEqual(run["production_time"], 1.6, places=6)
            self.assertEqual(np.array(run["vectors"]["64"]).shape, (4, 8, 3))
            self.assertEqual(len(run["r2_series"]["8"]), 4)
            self.assertEqual(len(run["rg_series"]), 4)
            self.assertTrue(np.all(np.isfinite(run["r2_blocks"])))

    def test_reference_engine_records_the_series_and_the_start(self):
        self.check_record(self.run_case(starts=["walk", "compact"]), "numpy")

    @unittest.skipUnless(HAVE_NUMBA, "numba is not installed")
    def test_compiled_engine_runs_the_same_study(self):
        runs = self.run_case(starts=["walk", "compact"], engine="compiled")
        self.check_record(runs, "compiled")

    @unittest.skipUnless(HAVE_OPENMM, "OpenMM is not installed")
    def test_native_engine_runs_the_same_study_on_the_openmm_cpu_platform(self):
        # The CPU platform of OpenMM; this says nothing about a GPU.
        runs = self.run_case(starts=["walk", "compact"], engine="native", platform="CPU")
        self.check_record(runs, "openmm-native")
        self.assertEqual(runs[0]["platform"], "CPU")

    def test_report_is_graded_and_a_short_run_is_not_research_grade(self):
        with tempfile.TemporaryDirectory() as folder:
            report = runner.run("environment_size", folder, scale="smoke", replicas=4,
                                overrides={"steps": 800, "burn_in_steps": 200, "sample_every": 50})
            self.assertEqual(report["summary"]["sampling"]["label"], "smoke")
            self.assertTrue(report["findings"][0].startswith("Sampling quality (smoke"))
            # The same runs judged as if they were a real scale: too short, and the report says why.
            params = dict(runner.parameters("environment_size", "smoke"), steps=800, burn_in_steps=200,
                          sample_every=50, replicas=4, scale_name="standard")
            results = [{"case": case, "replica": replica, "complete": True,
                        "observables": environment_size.simulate(params, case, params["seed"] + 1000 * index + replica, quiet)}
                       for index, case in enumerate(environment_size.cases(params)) for replica in range(4)]
            analysis = environment_size.analyze(params, results)
            grade = analysis["summary"]["sampling"]
            self.assertEqual(grade["label"], "preliminary")
            self.assertIn("production", grade["unmet"])
            self.assertIn("replicas", grade["unmet"])
            self.assertTrue(any(check["sem"] is not None for check in analysis["checks"]))
            # Runs made before the series were recorded still analyze, and cannot be called equilibrated.
            old = [dict(r, observables={k: v for k, v in r["observables"].items()
                                        if k in ("separations", "r2_blocks", "contact_blocks", "radius", "beads", "crowders",
                                                 "near_wall_fraction", "mean_radial_position", "radius_of_gyration",
                                                 "substeps", "final_time")}) for r in results]
            earlier = environment_size.analyze(params, old)
            self.assertEqual(earlier["summary"]["sampling"]["label"], "preliminary")
            self.assertIn("relaxation_time", earlier["summary"]["sampling"]["unmet"])
            self.assertIn("recorded no time series", earlier["findings"][0])
            self.assertEqual([c["observed"] for c in earlier["checks"]], [c["observed"] for c in analysis["checks"]])

    def test_half_time_step_case_is_compared_and_kept_out_of_the_sizes(self):
        params = dict(runner.parameters("environment_size", "smoke"), steps=400, burn_in_steps=100, sample_every=50,
                      half_dt_case=120, replicas=3, scale_name="research")
        results = [{"case": case, "replica": replica, "complete": True,
                    "observables": environment_size.simulate(params, case, params["seed"] + 1000 * index + replica, quiet)}
                   for index, case in enumerate(environment_size.cases(params)) for replica in range(3)]
        analysis = environment_size.analyze(params, results)
        self.assertNotIn("chain_120_half_dt", analysis["summary"]["cases"])
        self.assertEqual(analysis["summary"]["companions"]["chain_120_half_dt"]["partner"], "chain_120")
        step = next(c for c in analysis["summary"]["sampling"]["criteria"] if c["id"] == "time_step")
        self.assertIn(step["status"], ("met", "not_met"))
        self.assertEqual(len([c for c in analysis["checks"] if c["id"].endswith("_local")]), 2)


class StrandCrossingResearchTests(unittest.TestCase):
    def test_research_scale_has_three_companion_cases_at_the_default_core(self):
        params = runner.parameters("strand_crossing", "research")
        cases = strand_crossing.cases(params)
        companions = [case for case in cases if strand_crossing.is_check_case(case)]
        self.assertEqual([case["id"] for case in companions], ["core_3kT_half_dt", "core_3kT_double", "core_3kT_walk_start"])
        self.assertTrue(all(case["height_kT"] == 3.0 for case in companions))
        main = strand_crossing.run_plan(params, cases[0], 0.004)
        self.assertEqual(main["steps"], run_sizing.tau_steps(params["run_tau"], params["beads"], 0.004))
        half = strand_crossing.run_plan(params, companions[0], 0.002)
        # Half the time step: the same time in the crossing window, a tenth of the run.
        self.assertEqual(half["crossing_steps"], 2 * main["crossing_steps"])
        self.assertAlmostEqual(half["steps"] * 0.002, 0.1 * main["steps"] * 0.004, delta=1.0)
        self.assertEqual(strand_crossing.model(params, companions[1], 1)["chromatin"]["beads"], 2 * params["beads"])
        self.assertEqual(strand_crossing.model(params, companions[0], 1)["simulation"]["dt"], 0.002)

    def test_mixing_time_is_the_decay_of_the_unmixed_part(self):
        times = [1.0, 2.0, 3.0, 4.0]
        self.assertEqual(strand_crossing.mixing_time(times, [0.2, 0.5, 0.8, 0.9], 0.0), 3.0)
        self.assertIsNone(strand_crossing.mixing_time(times, [0.1, 0.2, 0.3, 0.4], 0.0))

    def test_companions_are_graded_against_the_main_case_and_kept_out_of_the_table(self):
        params = dict(runner.parameters("strand_crossing", "smoke"), beads=80, steps=400, sample_every=50,
                      crossing_windows=4, crossing_steps=40, replicas=3, scale_name="research",
                      check_cases=[{"id": "core_3kT_half_dt", "height_kT": 3.0, "dt_factor": 0.5},
                                   {"id": "core_3kT_double", "height_kT": 3.0, "beads_factor": 2},
                                   {"id": "core_3kT_walk_start", "height_kT": 3.0, "start": "walk"}])
        results = [{"case": case, "replica": replica, "complete": True,
                    "observables": strand_crossing.simulate(params, case, params["seed"] + 1000 * index + replica, quiet)}
                   for index, case in enumerate(strand_crossing.cases(params)) for replica in range(3)]
        by_case = {r["case"]["id"]: r["observables"] for r in results}
        self.assertEqual(by_case["core_3kT_double"]["beads"], 160)
        self.assertEqual(by_case["core_3kT_walk_start"]["start"], "walk")
        self.assertEqual(by_case["core_3kT"]["start"], "territory")
        self.assertAlmostEqual(by_case["core_3kT_half_dt"]["dt"], 0.002)
        self.assertAlmostEqual(by_case["core_3kT_half_dt"]["run_time"], by_case["core_3kT"]["run_time"], places=6)
        analysis = strand_crossing.analyze(params, results)
        self.assertEqual(sorted(analysis["summary"]["cases"]), ["core_30kT", "core_3kT"])
        graded = analysis["summary"]["sampling_results"]
        self.assertEqual(sorted(graded), ["crossing_rate", "mixing"])
        self.assertEqual(graded["mixing"]["kind"], "relaxation")
        status = {c["id"]: c["status"] for c in graded["crossing_rate"]["criteria"]}
        for criterion in ("time_step", "system_size", "starts"):
            self.assertIn(status[criterion], ("met", "not_met"), criterion)
        self.assertEqual(graded["crossing_rate"]["label"], "preliminary")       # far too short, and it says so
        self.assertIs(analysis["summary"]["sampling"], graded["crossing_rate"])


class RegionInfluenceResearchTests(unittest.TestCase):
    def test_research_cases(self):
        params = runner.parameters("region_influence", "research")
        identifiers = [case["id"] for case in region_influence.cases(params)]
        self.assertEqual(identifiers, ["ctcf_scan", "ctcf_scan_half_interval", "domain_coupling", "domain_coupling_10kT",
                                       "domain_coupling_double", "domain_coupling_half_dt", "domain_coupling_half_interval"])
        # Direct attraction stays available, with the cases it had.
        attraction = dict(params, domain_mechanism="attraction")
        self.assertEqual([case["id"] for case in region_influence.cases(attraction)], identifiers[:-1])
        self.assertEqual([c["id"] for c in region_influence.cases(runner.parameters("region_influence", "standard"))],
                         ["ctcf_scan", "domain_coupling"])

    def test_half_interval_case_covers_the_same_time(self):
        params = runner.parameters("region_influence", "research")
        cases = {case["id"]: case for case in region_influence.cases(params)}
        _, full = region_influence.setup(params, cases["ctcf_scan"])
        _, half = region_influence.setup(params, cases["ctcf_scan_half_interval"])
        self.assertEqual(half["reaction_interval"], full["reaction_interval"] / 2)
        for key in ("burn_in_steps", "steps", "sample_every"):
            self.assertEqual(half[key], 2 * full[key])
        config, _ = region_influence.setup(params, cases["ctcf_scan"])
        residence = 1.0 / config["cohesin"]["off_rate"]
        self.assertGreaterEqual(full["burn_in_steps"] * full["reaction_interval"], 5 * residence)
        self.assertGreaterEqual(full["steps"] * full["reaction_interval"], 10 * residence)

    def test_domain_model_has_surroundings_and_the_companions_change_one_thing(self):
        params = dict(runner.parameters("region_influence", "research"), domain_mechanism="attraction")
        cases = {case["id"]: case for case in region_influence.cases(params)}
        main = region_influence.domain_model(params, cases["domain_coupling"], 1)
        filler = sum(p["count"] for p in main["proteins"] if p["id"] == "filler")
        self.assertGreater(filler, 10 * main["chromatin"]["beads"])
        self.assertEqual(len(main["chromatin"]["initial_marks"]), 3)
        erased = region_influence.domain_model(params, cases["domain_coupling"], 1, erased=("A",))
        self.assertEqual(len(erased["chromatin"]["initial_marks"]), 2)
        hard = region_influence.domain_model(params, cases["domain_coupling_10kT"], 1)
        self.assertEqual(hard["chromatin"]["repulsion"], 20.0)
        # The 10 kT companion has a deeper well with the same net attraction, see the scale's comment.
        self.assertGreater(hard["chromatin"]["state_interactions"][0]["strength"],
                           main["chromatin"]["state_interactions"][0]["strength"])
        double = region_influence.domain_model(params, cases["domain_coupling_double"], 1)
        self.assertGreater(double["simulation"]["confinement_radius"], main["simulation"]["confinement_radius"])
        half = region_influence.domain_model(params, cases["domain_coupling_half_dt"], 1)
        self.assertEqual(half["simulation"]["dt"], main["simulation"]["dt"] / 2)

    def test_domain_attraction_stays_below_the_collapse_depth_of_the_soft_core(self):
        params = dict(runner.parameters("region_influence", "research"), domain_mechanism="attraction")
        well = params["domains"]
        # repulsion 6 = 3 kT core: the depth a well of radius 2 can have is 3 / 2^3 = 0.375 kT.
        for case in region_influence.cases(params)[2:]:
            ratio = region_influence.collapse_ratio(region_influence.domain_model(params, case, 1))
            self.assertLess(ratio, 0.9, case["id"])
        main = region_influence.domain_model(params, {"id": "domain_coupling"}, 1)
        self.assertAlmostEqual(region_influence.collapse_ratio(main), well["strength"] * well["radius"] ** 3 / 3.0)
        # Net attractive all the same: the second virial coefficient of core plus well is negative.
        r = np.linspace(1e-6, well["radius"], 20001)
        u = np.where(r < 1, 3.0 * (1 - r * r) ** 2, 0.0) - well["strength"] * (1 - (r / well["radius"]) ** 2) ** 2
        self.assertLess(2 * np.pi * np.sum((1 - np.exp(-u)) * r * r) * (r[1] - r[0]), 0.0)
        # A well above the depth is refused, whichever way it is reached.
        for change in ({"strength": 0.45}, {"radius": 2.5}):
            unstable = dict(params, domains=dict(well, **change))
            with self.assertRaisesRegex(ValueError, "soft core"):
                region_influence.domain_model(unstable, {"id": "domain_coupling"}, 1)
        # The same well under a 10 kT core is far below that core's depth.
        self.assertLess(region_influence.collapse_ratio(
            region_influence.domain_model(dict(params, domains=dict(well, strength=0.45)), {"id": "x", "core_kT": 10.0}, 1)), 0.5)

    @unittest.skipUnless(HAVE_NUMBA, "numba is not installed")
    def test_arms_design_runs_and_is_graded(self):
        params = runner.parameters("region_influence", "research")
        params.update(replicas=3, ctcf_half_interval=False, domain_mechanism="attraction")
        params["ctcf"].update(sites=2, burn_in_steps=100, steps=400, windows=4)
        params["domains"].update(beads=64, domain_beads=8, gap_beads=4, separation_beads=8, tau_estimate=1.0, samples=20,
                                 companions=[{"id": "domain_coupling_double", "particles_factor": 2, "replicas": 2,
                                              "run_fraction": 0.5}])
        cases = region_influence.cases(params)
        results = []
        for index, case in enumerate(cases):
            for replica in range(3):
                seed = params["seed"] + 1000 * index + replica
                results.append({"case": case, "replica": replica, "complete": True,
                                "observables": region_influence.simulate(params, case, seed, quiet)})
        runs = {(r["case"]["id"], r["replica"]): r["observables"] for r in results}
        self.assertTrue(runs[("domain_coupling_double", 2)].get("skipped"))      # the companion asked for two replicas
        run = runs[("domain_coupling", 1)]
        self.assertEqual(sorted(run["arms"]), ["baseline", "erase_A", "erase_B", "null"])
        self.assertEqual((run["engine"], run["start"]), ("compiled", "compact"))
        self.assertEqual(np.array(run["arms"]["baseline"]["vectors"]).shape, (20, 3, 3))
        self.assertEqual(len(run["arms"]["erase_A"]["contacts"]["B-C"]), 20)
        self.assertGreater(run["surroundings"]["filler_beads"], 0)
        analysis = region_influence.analyze(params, results)
        graded = analysis["summary"]["sampling_results"]
        self.assertEqual(sorted(graded), ["ctcf_scan", "domain_coupling"])
        self.assertEqual(graded["domain_coupling"]["kind"], "paired")
        self.assertEqual(graded["ctcf_scan"]["tau_source"], "analytical")
        self.assertEqual(analysis["summary"]["sampling"]["label"], "preliminary")
        self.assertEqual(analysis["summary"]["domain_coupling"]["companions"]["domain_coupling_double"]["replicates"], 2)
        self.assertIn("domain_control_clean", [c["id"] for c in analysis["checks"]])
        self.assertEqual(analysis["summary"]["domain_coupling"]["mechanism"], "attraction")
        self.assertEqual(run["settle_samples"], 0)
        self.assertNotIn("readers", run["arms"]["baseline"])
        self.assertNotIn("domain_forms", [c["id"] for c in analysis["checks"]])

    def test_bridging_reader_replaces_the_well_and_the_companions_change_one_thing(self):
        params = runner.parameters("region_influence", "research")
        self.assertEqual(region_influence.domain_mechanism(params), "bridging")
        cases = {case["id"]: case for case in region_influence.cases(params)}
        main = region_influence.domain_model(params, cases["domain_coupling"], 1)
        species = {p["id"]: p for p in main["proteins"]}
        reader = params["domains"]["bridging"]["reader"]
        self.assertEqual(main["chromatin"]["state_interactions"], [])
        self.assertEqual(region_influence.collapse_ratio(main), 0.0)
        self.assertEqual((species["reader"]["count"], species["reader"]["valence"]), (reader["count"], reader["valence"]))
        self.assertGreaterEqual(species["reader"]["valence"], 2)                  # one site cannot link two beads
        self.assertEqual(species["reader"]["chromatin_affinity"], {"unmodified": reader["unmodified_affinity"], "M": 1.0})
        self.assertEqual(species["filler"]["valence"], 0)
        self.assertGreater(species["filler"]["count"], 10 * main["chromatin"]["beads"])
        erased = region_influence.domain_model(params, cases["domain_coupling"], 1, erased=("A",))
        self.assertEqual(len(erased["chromatin"]["initial_marks"]), 2)
        self.assertEqual(erased["proteins"], main["proteins"])
        hard = region_influence.domain_model(params, cases["domain_coupling_10kT"], 1)
        self.assertEqual((hard["chromatin"]["repulsion"], hard["proteins"]), (20.0, main["proteins"]))
        double = {p["id"]: p for p in region_influence.domain_model(params, cases["domain_coupling_double"], 1)["proteins"]}
        self.assertEqual(double["reader"]["count"], 2 * reader["count"])          # the same concentration of readers
        self.assertGreater(double["filler"]["count"], 2 * species["filler"]["count"])
        settings = region_influence.domain_settings(params)
        steps = {name: region_influence.reaction_steps(settings, case) for name, case in cases.items() if "domain" in name}
        self.assertEqual(steps, {"domain_coupling": 8, "domain_coupling_10kT": 8, "domain_coupling_double": 8,
                                 "domain_coupling_half_dt": 16, "domain_coupling_half_interval": 4})
        self.assertEqual(region_influence.engine_settings(params, cases["domain_coupling_half_interval"])["block_steps"], 4)
        # The interval stays inside what the engine's own rule allows for these rates.
        from chromatin_studio import coupled
        self.assertLessEqual(steps["domain_coupling"], coupled.suggest_reaction_interval(main))
        self.assertNotIn("block_steps", region_influence.engine_settings(dict(params, domain_mechanism="attraction"),
                                                                         cases["domain_coupling"]))
        plan = region_influence.arms_plan(params, cases["domain_coupling"], 0.004)
        self.assertEqual(plan["settle_samples"] * plan["sample_every"] * 0.004, settings["settle_tau"] * settings["tau_estimate"])
        with self.assertRaisesRegex(ValueError, "Unknown domain_mechanism"):
            region_influence.cases(dict(params, domain_mechanism="glue"))
        with self.assertRaisesRegex(ValueError, "no bridging reader"):
            region_influence.cases(dict(runner.parameters("region_influence", "standard"), domain_mechanism="bridging"))

    def test_reader_state_counts_bonds_and_links_without_touching_the_engine(self):
        domain_of = np.array([-1, 0, 0, 1, 1, 2, -1])
        bonds = [{"kind": "chromatin", "a": 1, "b": 10}, {"kind": "chromatin", "a": 2, "b": 10},      # two beads of A
                 {"kind": "chromatin", "a": 2, "b": 11}, {"kind": "chromatin", "a": 3, "b": 11},      # A and B
                 {"kind": "chromatin", "a": 4, "b": 12}, {"kind": "chromatin", "a": 5, "b": 12},      # B and C
                 {"kind": "chromatin", "a": 0, "b": 12},                                              # and an unmarked bead
                 {"kind": "chromatin", "a": 6, "b": 13},                                              # unmarked only
                 {"kind": "protein", "a": 10, "b": 11}]
        sim = types.SimpleNamespace(bindings=bonds)
        self.assertEqual(region_influence.reader_state(sim, domain_of), [4, 3, 2, 1, 1, 1, 0])
        self.assertEqual(len(sim.bindings), 9)

    @unittest.skipUnless(HAVE_NUMBA, "numba is not installed")
    def test_bridging_design_runs_and_is_graded(self):
        params = runner.parameters("region_influence", "research")
        params.update(replicas=3, ctcf_half_interval=False)
        params["ctcf"].update(sites=2, burn_in_steps=100, steps=400, windows=4)
        params["domains"].update(beads=64, domain_beads=8, gap_beads=4, separation_beads=8, samples=20)
        params["domains"]["bridging"].update(
            tau_estimate=4.0, settle_tau=0.5,
            reader=dict(params["domains"]["bridging"]["reader"], count=60, on_rate=20.0, off_rate=0.5),
            companions=[{"id": "domain_coupling_half_interval", "interval_factor": 0.5, "replicas": 2, "run_fraction": 0.5}])
        cases = region_influence.cases(params)
        self.assertEqual([c["id"] for c in cases], ["ctcf_scan", "domain_coupling", "domain_coupling_half_interval"])
        results = []
        for index, case in enumerate(cases):
            for replica in range(3):
                seed = params["seed"] + 1000 * index + replica
                results.append({"case": case, "replica": replica, "complete": True,
                                "observables": region_influence.simulate(params, case, seed, quiet)})
        runs = {(r["case"]["id"], r["replica"]): r["observables"] for r in results}
        run = runs[("domain_coupling", 0)]
        self.assertEqual((run["mechanism"], run["engine"], run["reaction_steps"]), ("bridging", "compiled", 8))
        self.assertEqual(runs[("domain_coupling_half_interval", 0)]["reaction_steps"], 4)
        settle = run["settle_samples"]
        self.assertGreater(settle, 0)
        held = np.array(run["arms"]["baseline"]["readers"])
        self.assertEqual(held.shape, (20 + settle, 7))
        self.assertEqual(np.array(run["arms"]["baseline"]["sizes"]).shape, (20 + settle, 2, 3))
        self.assertEqual(np.array(run["arms"]["baseline"]["vectors"]).shape, (20 + settle, 3, 3))
        self.assertGreater(held[:, 1:4].sum(), 0)                                  # readers did bind marked beads
        self.assertLessEqual(held[:, 0].max(), 60)
        # A domain without its mark keeps fewer bonds than with it.
        erased = np.array(run["arms"]["erase_A"]["readers"])
        self.assertLess(erased[:, 1].mean(), held[:, 1].mean())
        self.assertAlmostEqual(run["production_time"], 20 * run["sample_interval"])
        analysis = region_influence.analyze(params, results)
        record = analysis["summary"]["domain_coupling"]
        self.assertEqual(record["mechanism"], "bridging")
        self.assertEqual(sorted(record["bridges"]), ["erase_A", "erase_B", "null"])
        self.assertIn("domain_coupling_half_interval", record["companions"])
        identifiers = [c["id"] for c in analysis["checks"]]
        for name in ("domain_forms", "domain_stays_loose", "domain_dissolves", "bridges_come_and_go", "domain_control_clean"):
            self.assertIn(name, identifiers)
        graded = analysis["summary"]["sampling_results"]["domain_coupling"]
        self.assertEqual(graded["label"], "preliminary")
        # Without the half-time-step companion the numerical comparison is not assessed.
        self.assertIn("time_step", graded["unmet"])

    def test_earlier_design_still_runs_and_is_labelled(self):
        with tempfile.TemporaryDirectory() as folder:
            report = runner.run("region_influence", folder, scale="smoke")
        self.assertEqual(report["summary"]["sampling"]["label"], "smoke")
        self.assertEqual(sorted(report["summary"]["sampling_results"]), ["ctcf_scan", "domain_coupling"])


if __name__ == "__main__":
    unittest.main()


class _Interrupted(Exception):
    pass


def _interrupt_after(saves):
    """Patch for ``RunStore.save``: complete the given number of saves, then stop the run."""
    original, count = run_sizing.RunStore.save, {"n": 0}

    def save(self, engine, state):
        original(self, engine, state)
        count["n"] += 1
        if count["n"] == saves:
            raise _Interrupted()
    return original, save


class CheckpointTests(unittest.TestCase):
    """An interrupted run that is started again must return what the uninterrupted run returns."""

    def resumed(self, simulate, params, case, seed, saves):
        plain = simulate(dict(params, checkpoint_dir=None), case, seed, quiet)
        with tempfile.TemporaryDirectory() as folder:
            stored = dict(params, checkpoint_dir=folder, checkpoint_minutes=0.0)
            for stop_after in saves:
                original, patched = _interrupt_after(stop_after)
                run_sizing.RunStore.save = patched
                try:
                    with self.assertRaises(_Interrupted):
                        simulate(stored, case, seed, quiet)
                finally:
                    run_sizing.RunStore.save = original
                self.assertTrue(list(Path(folder).glob("*.cschk")))
            again = simulate(stored, case, seed, quiet)
            self.assertEqual(list(Path(folder).iterdir()), [], "a finished run removes its checkpoint")
        self.assertEqual(again.pop("resumed_from_checkpoint"), len(saves))
        self.assertEqual(plain.pop("resumed_from_checkpoint"), 0)
        self.assertEqual(json.dumps(plain, sort_keys=True), json.dumps(again, sort_keys=True))

    def environment(self, engine):
        params = dict(runner.parameters("environment_size", "research"), sizes=[60], crowder_case=[], half_dt_case=None,
                      full_sizes=[60], burn_in_tau=0.02, production_tau=0.05, samples=12, edge=5, engine=engine,
                      block_steps=7)
        case = environment_size.cases(params)[0]
        # Stops: once inside the burn-in, once inside the sampling.
        self.resumed(environment_size.simulate, params, case, 11, saves=[2, 5])

    def test_environment_size_reference_engine(self):
        self.environment("numpy")

    @unittest.skipUnless(HAVE_NUMBA, "numba is not installed")
    def test_environment_size_compiled_engine(self):
        self.environment("compiled")

    @unittest.skipUnless(HAVE_NUMBA, "numba is not installed")
    def test_strand_crossing_compiled_engine(self):
        params = dict(runner.parameters("strand_crossing", "research"), beads=60, run_tau=0.002, samples=10,
                      crossing_windows=3, crossing_steps=20, relax_steps=50, check_cases=[])
        case = strand_crossing.cases(params)[0]
        self.resumed(strand_crossing.simulate, params, case, 5, saves=[3, 4])

    @unittest.skipUnless(HAVE_NUMBA, "numba is not installed")
    def test_region_influence_domain_test_compiled_engine(self):
        params = runner.parameters("region_influence", "research")
        params["domains"].update(beads=48, domain_beads=6, gap_beads=4, separation_beads=6, tau_estimate=0.4, samples=6,
                                 companions=[])
        # Readers that bind and let go within the run, so the restored state includes bonds.
        params["domains"]["bridging"].update(
            tau_estimate=0.4, settle_tau=0.0, companions=[],
            reader=dict(params["domains"]["bridging"]["reader"], count=40, on_rate=20.0, off_rate=2.0))
        index, case = next((i, c) for i, c in enumerate(region_influence.cases(params)) if c["id"] == "domain_coupling")
        # 4 saves in the burn-in, then 6 in each of 4 arms. Stops: inside the burn-in, inside the first arm,
        # at the end of the first arm and inside a later arm.
        self.resumed(region_influence.simulate, params, case, params["seed"] + 1000 * index, saves=[2, 5, 3, 9])
        attraction = dict(params, domain_mechanism="attraction")
        self.resumed(region_influence.simulate, attraction, case, params["seed"] + 1000 * index, saves=[2, 5, 3, 9])

    def test_changed_settings_and_the_native_engine_are_refused(self):
        params = dict(runner.parameters("environment_size", "research"), sizes=[60], crowder_case=[], half_dt_case=None,
                      full_sizes=[60], burn_in_tau=0.02, production_tau=0.05, samples=12, edge=5, engine="numpy")
        case = environment_size.cases(params)[0]
        with tempfile.TemporaryDirectory() as folder:
            stored = dict(params, checkpoint_dir=folder, checkpoint_minutes=0.0)
            original, patched = _interrupt_after(1)
            run_sizing.RunStore.save = patched
            try:
                with self.assertRaises(_Interrupted):
                    environment_size.simulate(stored, case, 11, quiet)
            finally:
                run_sizing.RunStore.save = original
            with self.assertRaisesRegex(ValueError, "other settings"):
                environment_size.simulate(dict(stored, production_tau=0.06), case, 11, quiet)
            # A run of another seed has its own files and starts afresh.
            environment_size.simulate(stored, case, 12, quiet)
            with self.assertRaisesRegex(ValueError, "native"):
                environment_size.simulate(dict(stored, engine="native"), case, 13, quiet)

    def test_no_checkpoint_folder_means_no_files_and_the_earlier_code_path(self):
        store = run_sizing.RunStore({"engine": "numpy"}, "environment_size", {"id": "x"}, 1)
        self.assertFalse(store.active)
        self.assertFalse(store.due())
        self.assertIsNone(store.load())
        for scale in ("research",):
            for study in ("environment_size", "strand_crossing", "region_influence"):
                self.assertIsNone(runner.parameters(study, scale)["checkpoint_dir"])
