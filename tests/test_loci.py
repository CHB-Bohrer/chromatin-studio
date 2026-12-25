"""The Sox2 locus model and its reference files (no simulation beyond a few steps)."""

import csv
import math
import unittest

import numpy as np

from chromatin_studio.engine import Simulation
from chromatin_studio.loci import (REFERENCES, bead_of, ctcf_barriers, sox2_annotation, sox2_locus_config)
from chromatin_studio.schema import JUSUF2026, checked_config


class Sox2LocusTests(unittest.TestCase):
    def test_annotation_places_sox2_and_its_enhancer(self):
        annotation = sox2_annotation()
        elements = {e["id"]: e for e in annotation["elements"]}
        self.assertTrue(annotation["assembly"].startswith("mm10"))
        self.assertEqual(annotation["bp_per_bead"], 1000)
        self.assertEqual(bead_of(annotation, elements["Sox2"]["start"]), 1000)
        # The Sox2 control region lies 105-112 kb downstream of the gene start (beads 1105-1112).
        self.assertEqual(bead_of(annotation, elements["SCR"]["start"]), 1105)
        self.assertEqual(bead_of(annotation, elements["SCR"]["end"] - 1), 1112)
        with self.assertRaises(ValueError):
            bead_of(annotation, annotation["window"][1])

    def test_ctcf_barriers_follow_motif_strand_and_signal(self):
        annotation = sox2_annotation()
        barriers = ctcf_barriers(annotation)
        oriented = [s for s in annotation["ctcf"]["sites"] if s["motif_strand"] is not None]
        self.assertTrue(20 <= len(barriers) <= len(oriented))
        self.assertTrue(all(0 < b["stall_probability"] <= 0.95 for b in barriers))
        by_key = {(b["bead"], b["direction"]) for b in barriers}
        # The promoter-proximal site and the SCR site form a convergent pair around the domain.
        self.assertIn((997, "left"), by_key)
        self.assertIn((1110, "right"), by_key)
        weaker = ctcf_barriers(annotation, max_capture=0.5)
        self.assertTrue(all(w["stall_probability"] < b["stall_probability"] for w, b in zip(weaker, barriers)))
        site = max(oriented, key=lambda s: s["signal_over_median"])
        key = (bead_of(annotation, site["motif_start"]), "left" if site["motif_strand"] == "+" else "right")
        strongest = max(barriers, key=lambda b: b["stall_probability"])
        self.assertTrue((strongest["bead"], strongest["direction"]) == key or strongest["stall_probability"] >= 0.8)

    def test_locus_configurations_are_valid_and_step(self):
        for options in ({"extrusion": False}, {"extrusion": True}, {"extrusion": True, "ep_attraction": True},
                        {"extrusion": True, "regulation": True},
                        {"extrusion": True, "ep_attraction": True, "regulation": True}):
            with self.subTest(options=options):
                config = checked_config(sox2_locus_config(**options))
                self.assertEqual(config["chromatin"]["beads"], 2000)
                simulation = Simulation(config)
                simulation.step(2)
                self.assertTrue(np.all(np.isfinite(simulation.positions)))
                self.assertEqual(bool(simulation.barriers), options["extrusion"])

    def test_flanks_shift_the_locus_and_enlarge_the_sphere(self):
        plain = sox2_locus_config(regulation=True)
        config = checked_config(sox2_locus_config(regulation=True, flank_kb=1000))
        self.assertEqual(config["chromatin"]["beads"], 4000)
        shifted = [(b["bead"] - 1000, b["direction"], b["stall_probability"]) for b in config["chromatin"]["barriers"]]
        self.assertEqual(shifted, [(b["bead"], b["direction"], b["stall_probability"])
                                   for b in plain["chromatin"]["barriers"]])
        self.assertEqual(config["genes"][0]["start"], plain["genes"][0]["start"] + 1000)
        self.assertEqual([r["start"] - 1000 for r in config["regulatory_regions"]],
                         [r["start"] for r in plain["regulatory_regions"]])
        # Same volume density: the radius grows with the cube root of the chain length.
        ratio = config["simulation"]["confinement_radius"] / plain["simulation"]["confinement_radius"]
        self.assertTrue(math.isclose(ratio, 2 ** (1 / 3), rel_tol=1e-3))
        self.assertLessEqual(abs(config["cohesin"]["count"] - 2 * plain["cohesin"]["count"]), 1)   # one per 240 kb
        simulation = Simulation(config)
        simulation.step(2)
        self.assertTrue(np.all(np.isfinite(simulation.positions)))
        with self.assertRaises(ValueError):
            sox2_locus_config(flank_kb=-1)

    def test_time_compression_keeps_processivity(self):
        physical = sox2_locus_config(seconds_per_unit=0.0034)["cohesin"]
        fast = sox2_locus_config(seconds_per_unit=0.0034, time_compression=16)["cohesin"]
        self.assertAlmostEqual(physical["step_rate"], 0.55 * 0.0034)
        self.assertAlmostEqual(fast["step_rate"], 16 * physical["step_rate"])
        for cohesin in (physical, fast):
            self.assertAlmostEqual(cohesin["step_rate"] / cohesin["off_rate"], JUSUF2026["processivity_kb"] / 2)

    def test_microc_reference_is_consistent(self):
        annotation = sox2_annotation()
        data = np.load(REFERENCES / "sox2" / "microc_window_1kb.npz")
        i, j = data["i"].astype(int), data["j"].astype(int)
        self.assertEqual(data["weight"].size, 2000)
        self.assertTrue(np.all(i <= j) and j.max() < 2000)
        self.assertEqual(np.unique(i * 2000 + j).size, i.size)                       # no duplicate pixels
        self.assertEqual(int(data["count"].sum()), annotation["microc"]["window_contacts"])
        with (REFERENCES / "sox2" / "microc_ps_1kb.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual([int(r["separation_kb"]) for r in rows], list(range(len(rows))))
        self.assertEqual(len(rows), 2001)
        frequency = np.array([float(r["balanced_frequency"]) for r in rows[1:501]])
        self.assertTrue(np.all(np.isfinite(frequency)))
        self.assertTrue(frequency[0] > frequency[9] > frequency[99] > frequency[499])


if __name__ == "__main__":
    unittest.main()
