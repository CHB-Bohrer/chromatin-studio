"""The static check of chromatin attraction against the soft core's collapse limit (stability.py)."""
import copy
import math
import unittest
import warnings

import numpy as np

from chromatin_studio import stability
from chromatin_studio.engine import Simulation
from chromatin_studio.schema import PRESETS, preset_config, validate_config


def small_model(strength, radius=1.5, repulsion=6.0, beads=40, combination=None, extra=()):
    config = preset_config("jusuf2026_1kb")
    chrom = config["chromatin"]
    chrom.update(beads=beads, repulsion=repulsion, barriers=[])
    config["cohesin"].update(enabled=False, count=0)
    config["genes"], config["regulatory_regions"], config["proteins"], config["interactions"] = [], [], [], []
    config["marks"] = [{"id": m, "name": m, "color": "#888888", "decay_rate": 0.0, "spread_rate": 0.0, "contact_radius": 1.5}
                       for m in ("M", "N")]
    chrom["initial_marks"] = [{"start": 5, "end": 14, "mark": "M"}, {"start": 20, "end": 24, "mark": "N"}]
    chrom["state_interactions"] = [{"a": "M", "b": "M", "strength": strength, "radius": radius, "min_separation": 3}, *extra]
    if combination:
        chrom["state_interaction_combination"] = combination
    return config


class CollapseLimit(unittest.TestCase):
    def test_depth_of_the_calibration_chains(self):
        self.assertAlmostEqual(stability.collapse_depth(6.0, 1.0, 1.5), 8 / 9, places=12)       # 1 kb chain: 0.89 kT
        self.assertAlmostEqual(stability.collapse_depth(8.0, 0.85, 1.25), 1.2577, places=3)     # 200 bp chains: 1.26 kT
        self.assertAlmostEqual(stability.collapse_depth(6.0, 1.0, 2.0), 0.375, places=12)

    def test_integrals_match_direct_quadrature(self):
        r = np.linspace(0, 2.0, 200001)
        core = np.where(r < 1, 0.5 * 6.0 * (1 - r ** 2) ** 2, 0.0)
        well = 0.7 * (1 - r ** 2 / 4) ** 2
        trapezoid = lambda y: float(np.sum((y[1:] + y[:-1]) * np.diff(r)) / 2)
        self.assertAlmostEqual(stability.core_integral(6.0, 1.0), trapezoid(core * 4 * math.pi * r ** 2), places=6)
        self.assertAlmostEqual(stability.well_integral(0.7, 2.0), trapezoid(well * 4 * math.pi * r ** 2), places=6)
        s = np.clip((r - 1.0) / 0.5, 0, 1)
        uniform = 0.3 * (1 - s ** 2) ** 2
        self.assertAlmostEqual(stability.self_attraction_integral(0.3, 1.0, 1.5), trapezoid(uniform * 4 * math.pi * r ** 2), places=5)

    def test_ratio_crosses_one_at_the_depth(self):
        limit = stability.collapse_depth(6.0, 1.0, 1.5)
        below = stability.attraction_stability(small_model(limit - 0.01))
        above = stability.attraction_stability(small_model(limit + 0.01))
        self.assertFalse(below["unstable"])
        self.assertEqual([row["states"] for row in above["unstable"]], [["M"]])
        self.assertEqual(above["unstable"][0]["beads_at_start"], 10)
        self.assertAlmostEqual(above["rows"][0]["ratio"], (limit + 0.01) / limit, places=9)

    def test_sum_adds_wells_and_deepest_does_not(self):
        twin = {"a": "M", "b": "M", "strength": 0.5, "radius": 1.5, "min_separation": 3}
        summed = stability.attraction_stability(small_model(0.5, combination="sum", extra=[twin]))
        deepest = stability.attraction_stability(small_model(0.5, combination="deepest", extra=[twin]))
        self.assertAlmostEqual(summed["rows"][0]["ratio"], 2 * deepest["rows"][0]["ratio"], places=12)
        self.assertTrue(summed["unstable"])
        self.assertFalse(deepest["unstable"])

    def test_cross_rule_makes_a_mixture_unstable(self):
        cross = {"a": "M", "b": "N", "strength": 2.0, "radius": 1.5, "min_separation": 3}
        report = stability.attraction_stability(small_model(0.2, extra=[cross]))
        mixed = [row for row in report["unstable"] if row["states"] == ["M", "N"]]
        self.assertEqual(len(mixed), 1)
        self.assertAlmostEqual(sum(mixed[0]["fractions"]), 1.0)
        self.assertEqual(mixed[0]["beads_at_start"], 15)

    def test_uniform_self_attraction_counts(self):
        config = small_model(0.0)
        config["chromatin"]["state_interactions"] = []
        config["chromatin"]["self_attraction"] = {"strength": 1.0, "range": 1.5}
        report = stability.attraction_stability(config)
        self.assertEqual([row["states"] for row in report["unstable"]], [["unmodified"]])
        config["chromatin"]["self_attraction"]["strength"] = 0.05
        self.assertFalse(stability.attraction_stability(config)["unstable"])


class Reporting(unittest.TestCase):
    def test_presets(self):
        """Only the published enhancer-promoter stickiness of the Jusuf 2026 model is above the limit,
        and since 2026-12-26 only the preset that is named after it carries that well."""
        flagged = {}
        for preset in PRESETS:
            report = stability.attraction_stability(preset_config(preset["id"]))
            if report["unstable"]:
                flagged[preset["id"]] = [row["states"] for row in report["unstable"]]
        self.assertEqual(flagged, {"jusuf2026_1kb_published": [["EP"]]})

    def test_validation_and_engine_warn_without_changing_anything(self):
        config = small_model(1.5)
        before = copy.deepcopy(config)
        result = validate_config(config)
        self.assertTrue(result["valid"], result["errors"])
        self.assertEqual(sum("collapse limit" in w for w in result["warnings"]), 1)
        self.assertEqual(config, before)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            sim = Simulation(copy.deepcopy(config))
        self.assertEqual(sum(issubclass(w.category, stability.AttractionStabilityWarning) for w in caught), 1)
        self.assertEqual(sum("collapse limit" in w for w in sim.warnings), 1)
        # The check is static: the same seed gives the same start with and without an unstable well.
        quiet = copy.deepcopy(config)
        quiet["chromatin"]["state_interactions"][0]["strength"] = 0.1
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            calm = Simulation(quiet)
        self.assertFalse(caught)
        self.assertFalse(any("collapse limit" in w for w in calm.warnings))
        self.assertTrue(np.array_equal(sim.positions, calm.positions))

    def test_command_line_reports_and_signals(self):
        self.assertEqual(stability.main(["--preset", "nuclear"]), 0)
        self.assertEqual(stability.main(["--preset", "jusuf2026_1kb"]), 0)
        self.assertEqual(stability.main(["--preset", "jusuf2026_1kb_published"]), 1)


if __name__ == "__main__":
    unittest.main()
