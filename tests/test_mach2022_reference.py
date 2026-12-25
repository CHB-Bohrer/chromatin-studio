"""The Mach et al. 2022 reference summary loads and reproduces the documented first look."""
import json
import math
import os
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(*parts):
    with open(os.path.join(ROOT, "references", *parts), encoding="utf-8") as handle:
        return json.load(handle)


class Mach2022Reference(unittest.TestCase):
    def setUp(self):
        self.summary = load("mach2022", "mach2022-150kb-summary.json")

    def test_conditions_and_units(self):
        rows = self.summary["distance_by_condition"]
        self.assertEqual(set(rows), {"+CTCF+RAD21", "+CTCF-RAD21", "-CTCF+RAD21", "-CTCF-RAD21"})
        for row in rows.values():
            self.assertGreater(row["n_frames"], 20000)
            self.assertTrue(0.1 < row["mean_um"] < 0.5)
            self.assertGreater(row["mean_square_um2"], row["mean_um"] ** 2)
        # removing cohesin or the CTCF sites lengthens the distance, as the paper reports
        self.assertLess(rows["+CTCF+RAD21"]["mean_um"], rows["-CTCF+RAD21"]["mean_um"])
        self.assertLess(rows["-CTCF+RAD21"]["mean_um"], rows["-CTCF-RAD21"]["mean_um"])

    def test_control_matches_the_stated_uncertainty(self):
        control = self.summary["control_same_locus"]
        self.assertAlmostEqual(control["mean_um"], 0.130, delta=0.005)   # the paper states 130 +/- 70 nm
        self.assertAlmostEqual(control["sd_um"], 0.070, delta=0.005)

    def test_curves_are_complete(self):
        for curve in self.summary["radial_msd_ensemble_targeted_pair"].values():
            self.assertEqual(curve["lag_s"][0], 30.0)
            self.assertEqual(len(curve["lag_s"]), len(curve["radial_msd_um2"]))
        self.assertIn("-CTCF-RAD21", self.summary["radial_msd_per_track_mean_by_condition"])

    def test_first_look_length(self):
        """The arithmetic quoted in references/mach2022/README.md and paper Section 11 (preliminary)."""
        chain = load("large-chain", "chain-70k-statistics.json")
        r2 = float(np.exp(np.interp(math.log(150), np.log(chain["separations_beads"]), np.log(chain["mean_square_distance"]))))
        self.assertAlmostEqual(r2, 298.1, delta=0.5)
        error = self.summary["control_same_locus"]["mean_square_um2"]
        expected = {"-CTCF-RAD21": 23.9, "+CTCF-RAD21": 22.7}
        for name, length in expected.items():
            corrected = self.summary["distance_by_condition"][name]["mean_square_um2"] - error
            self.assertAlmostEqual(1000 * math.sqrt(corrected / r2), length, delta=0.05)


if __name__ == "__main__":
    unittest.main()
