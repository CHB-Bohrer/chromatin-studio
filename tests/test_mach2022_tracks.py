"""The track analysis reproduces known statistics of synthetic two-colour tracks read from a zip."""
import importlib.util
import json
import math
import os
import tempfile
import unittest
import zipfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "tools", "calibration", "mach2022", "analyze_tracks.py")


def load_script():
    spec = importlib.util.spec_from_file_location("analyze_tracks", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TrackAnalysis(unittest.TestCase):
    SIGMA2, ERROR2, RHO = 0.05, 0.004, 0.9        # per-axis variance of the vector, of the error; correlation after one frame

    def setUp(self):
        self.module = load_script()
        self.folder = tempfile.TemporaryDirectory()
        rng = np.random.default_rng(8)
        self.zip = os.path.join(self.folder.name, "deposit.zip")
        distances = {"1B1_120min": [], "1A2_0min": []}
        with zipfile.ZipFile(self.zip, "w") as archive:
            for clone, minutes, scale in (("1B1", 120, 1.0), ("1A2", 0, 0.5)):
                for number in range(1, 5):
                    lines = ["x,y,z,frame,cell,track,uniqueid,distance,sigma_x,sigma_y,sigma_z,sigma_d,chromatic_correction,filename"]
                    for track in range(12):
                        vector = rng.normal(0, math.sqrt(self.SIGMA2 * scale), 3)
                        for frame in range(300):
                            vector = self.RHO * vector + math.sqrt(1 - self.RHO ** 2) * rng.normal(0, math.sqrt(self.SIGMA2 * scale), 3)
                            if rng.random() < 0.1:                       # a frame without a detection
                                continue
                            seen = vector + rng.normal(0, math.sqrt(self.ERROR2), 3)
                            distances[f"{clone}_{minutes}min"].append(float(np.linalg.norm(seen)))
                            lines.append(f"{seen[0]},{seen[1]},{seen[2]},{frame + 1}.0,{track},w1.{track}_w2.{track},id{number}x{track},"
                                         f"{np.linalg.norm(seen)},0.01,0.03,0.03,0.02,True,name")
                    archive.writestr(f"Mach_et_al_NG_2022/two_colors/202111{number:02d}_two_colour_{clone}_{minutes}min_{number}_w1.w2_s1_t1.csv",
                                     "\n".join(lines) + "\n")
            archive.writestr("Mach_et_al_NG_2022/two_colors/notes.csv", "a,b\n1,2\n")
        self.distances = {key: np.array(values) for key, values in distances.items()}
        row = lambda d: {"n_frames": int(d.size), "mean_um": float(d.mean()), "mean_square_um2": float(np.mean(d ** 2))}      # noqa: E731
        self.reference = os.path.join(self.folder.name, "reference.json")
        with open(self.reference, "w", encoding="utf-8") as handle:
            json.dump({"control_same_locus": {"n": 100, "mean_um": 0.1, "mean_square_um2": 0.012},
                       "distance_by_condition": {"-CTCF-RAD21": row(self.distances["1B1_120min"]),
                                                 "+CTCF+RAD21": dict(row(self.distances["1A2_0min"]), n_frames=10)}}, handle)

    def tearDown(self):
        self.folder.cleanup()

    def test_statistics(self):
        report = self.module.main(["--zip", self.zip, "--out", self.folder.name, "--reference", self.reference, "--lags", "40"])
        self.assertEqual(report["files_read"], 8)
        self.assertEqual(len(report["files_with_other_names"]), 1)
        self.assertEqual(report["conditions"], {"-CTCF-RAD21": "1B1_120min"})      # the other group has the wrong frame count
        group = report["groups"]["1B1_120min"]
        d = self.distances["1B1_120min"]
        self.assertEqual((group["files"], group["tracks"], group["frames"]), (4, 48, d.size))
        self.assertAlmostEqual(group["mean_um"], d.mean(), places=9)
        self.assertAlmostEqual(group["mean_square_um2"], np.mean(d ** 2), places=9)
        # the split of the variance is exact
        self.assertAlmostEqual(group["twice_variance_within_tracks_um2"] + group["twice_variance_between_tracks_um2"], 2 * d.var(), places=9)
        self.assertGreater(group["twice_variance_within_tracks_um2"], 5 * group["twice_variance_between_tracks_um2"])
        # vector MSD = 2 <R^2> (1 - rho^k) + 2 <e^2>, counted only between measured frames
        for k in (1, 5, 20):
            expected = 6 * self.SIGMA2 * (1 - self.RHO ** k) + 6 * self.ERROR2
            self.assertAlmostEqual(group["vector_msd_um2"][k - 1], expected, delta=0.06 * expected)
            self.assertAlmostEqual(sum(axis[k - 1] for axis in group["vector_msd_by_axis_um2"]), group["vector_msd_um2"][k - 1], places=9)
        self.assertAlmostEqual(group["pairs"][0], 0.81 * 48 * 299, delta=0.03 * 48 * 299)      # both frames measured: 0.9 squared
        self.assertAlmostEqual(group["mean_squared_over_mean_square"], 8 / (3 * math.pi), delta=0.02)     # a Gaussian vector
        self.assertAlmostEqual(group["kurtosis_of_components_within_tracks"], 3.0, delta=0.25)
        self.assertAlmostEqual(group["radial_msd_mean_over_tracks_um2"][4], group["radial_msd_um2"][4], delta=0.1 * group["radial_msd_um2"][4])
        self.assertEqual(len(group["mean_square_by_time_bin_um2"]), 5)                       # 300 frames in bins of 60
        self.assertTrue(np.allclose(group["mean_sigma_x_y_z_d_um"], [0.01, 0.03, 0.03, 0.02]))
        with open(os.path.join(self.folder.name, "tracks-150kb-report.json"), encoding="utf-8") as handle:
            self.assertEqual(json.load(handle)["groups"]["1A2_0min"]["tracks"], 48)


if __name__ == "__main__":
    unittest.main()
