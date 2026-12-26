"""The 150 kb clock fit recovers a known length and time from synthetic frames."""
import importlib.util
import json
import math
import os
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "tools", "calibration", "mach2022", "analyze_150k.py")


def load_script():
    spec = importlib.util.spec_from_file_location("analyze_150k", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def synthetic_chain(rng, frames, beads, interval, relaxation):
    """A chain whose bond vectors each relax exponentially in time; mean-square bond length 1."""
    rho = math.exp(-interval / relaxation)
    bonds = np.empty((frames, beads, 3))
    bonds[0] = rng.normal(0, math.sqrt(1 / 3), (beads, 3))
    for f in range(1, frames):
        bonds[f] = rho * bonds[f - 1] + math.sqrt(1 - rho ** 2) * rng.normal(0, math.sqrt(1 / 3), (beads, 3))
    return np.cumsum(bonds, axis=1).astype(np.float32)


class Clock150kb(unittest.TestCase):
    LENGTH_UM, TIME_S, SEP, INTERVAL = 0.020, 0.050, 30, 10.0

    def setUp(self):
        self.module = load_script()
        self.folder = tempfile.TemporaryDirectory()
        rng = np.random.default_rng(5)
        self.trajectories = []
        vectors = []
        for seed in (1, 2):
            positions = synthetic_chain(rng, 1500, 260, self.INTERVAL, 300.0)
            path = os.path.join(self.folder.name, f"traj-seed{seed}")
            os.makedirs(path)
            positions.tofile(os.path.join(path, "coords.f32"))
            with open(os.path.join(path, "manifest.json"), "w", encoding="utf-8") as handle:
                json.dump({"status": "complete", "beads": 260, "frame_interval_reduced": self.INTERVAL, "seed": seed, "dt": 0.004}, handle)
            self.trajectories.append(path)
            starts = np.arange(20, 260 - 20 - self.SEP, 2)
            vectors.append(positions[:, starts + self.SEP] - positions[:, starts])
        vectors = np.concatenate(vectors, axis=1).astype(float)
        # the "measurement": the same chain seen at a known length and time, with a localization error
        self.error_ms = 0.2 * self.SEP * self.LENGTH_UM ** 2
        noisy = self.LENGTH_UM * vectors + rng.normal(0, math.sqrt(self.error_ms / 3), vectors.shape)
        distance = np.sqrt(np.sum(noisy ** 2, axis=2))
        steps = np.arange(5, 205, 5)                                   # frames between two measured time points
        lag_s = (steps * self.INTERVAL * self.TIME_S).tolist()
        curve = [float(np.mean((distance[o:] - distance[:-o]) ** 2)) for o in steps]
        row = {"n_frames": int(distance.size), "mean_um": float(distance.mean()), "median_um": float(np.median(distance)),
               "mean_square_um2": float(np.mean(distance ** 2))}
        per_track = {"lag_s": lag_s, "mean_um2": curve}
        # the same "measurement" as analyze_tracks.py would report it: the vector MSD, pooled
        self.tracks = os.path.join(self.folder.name, "tracks-150kb-report.json")
        with open(self.tracks, "w", encoding="utf-8") as handle:
            json.dump({"conditions": {"-CTCF-RAD21": "clone_120min"},
                       "groups": {"clone_120min": {"lag_s": lag_s, "mean_square_um2": row["mean_square_um2"],
                                                   "mean_square_by_axis_um2": np.mean(noisy ** 2, axis=(0, 1)).tolist(),
                                                   "mean_sigma_x_y_z_d_um": [math.sqrt(self.error_ms / 3)] * 4,
                                                   "vector_msd_by_axis_um2": [[float(np.mean((noisy[o:, :, a] - noisy[:-o, :, a]) ** 2)) for o in steps]
                                                                              for a in range(3)],
                                                   "vector_msd_um2": [float(np.mean(np.sum((noisy[o:] - noisy[:-o]) ** 2, axis=2))) for o in steps]}}}, handle)
        self.reference = os.path.join(self.folder.name, "reference.json")
        with open(self.reference, "w", encoding="utf-8") as handle:
            json.dump({"control_same_locus": {"mean_square_um2": self.error_ms},
                       "distance_by_condition": {"-CTCF-RAD21": row, "+CTCF-RAD21": row},
                       "radial_msd_per_track_mean_by_condition": {"-CTCF-RAD21": per_track, "+CTCF-RAD21": per_track},
                       "radial_msd_ensemble_targeted_pair": {"RAD21_depleted": {"lag_s": lag_s, "radial_msd_um2": curve}}}, handle)

    def tearDown(self):
        self.folder.cleanup()

    def run_fit(self, *extra):
        out = os.path.join(self.folder.name, "out")
        argv = ["--out", out, "--reference", self.reference, "--sep", str(self.SEP), "--edge", "20", "--seg", "50",
                "--pair-stride", "2", "--window", "2.5,60", "--bootstrap", "20", "--lags", "40"]
        for path in self.trajectories:
            argv += ["--traj", path]
        report = self.module.main(argv + list(extra))
        with open(os.path.join(out, "clock-150k-report.json"), encoding="utf-8") as handle:
            self.assertEqual(json.load(handle)["separation_beads"], self.SEP)
        return report

    def test_recovers_length_and_time(self):
        report = self.run_fit()
        self.assertAlmostEqual(report["R2_all"], self.SEP, delta=0.05 * self.SEP)
        first = report["fits"][0]
        self.assertEqual((first["condition"], first["curve"], first["error_scale"]), ("-CTCF-RAD21", "per_track", 1.0))
        fit = first["all"]
        self.assertAlmostEqual(fit["length_nm"], 1000 * self.LENGTH_UM, delta=0.3)          # within 1.5%
        self.assertAlmostEqual(fit["time_s"], self.TIME_S, delta=0.1 * self.TIME_S)
        self.assertFalse(fit["boundary_optimum"])
        self.assertLess(fit["log_rmse"], 0.03)
        low, _, high = fit["bootstrap_segments"]["length_nm"]
        self.assertLess(low, high)
        self.assertIn("traj-seed1", first)                                                 # each trajectory is also fitted alone
        self.assertEqual(len(report["fits"]), 9)                                           # 3 analyses x 3 error scales
        # the model's distance spreads as widely as the "measured" one here, so the amplitude fit has a meaning
        plateau = first["plateau"]
        self.assertAlmostEqual(plateau["measured_over_simulated"], 1.0, delta=0.1)
        self.assertIsNone(plateau["measured_curve_10pct_above_simulated_plateau_from_s"])
        self.assertAlmostEqual(plateau["simulated_um2"], 2 * (1 - 8 / (3 * math.pi)) * first["measured_mean_square_um2"],
                               delta=0.1 * plateau["simulated_um2"])                       # a Gaussian chain with Gaussian error

    def test_reports_a_measurement_that_spreads_more_than_the_model(self):
        with open(self.reference, encoding="utf-8") as handle:
            reference = json.load(handle)
        row = dict(reference["distance_by_condition"]["-CTCF-RAD21"])
        row["mean_um"] *= 0.95                                    # same mean square, lower mean: a wider distribution
        reference["distance_by_condition"]["-CTCF-RAD21"] = row
        curve = reference["radial_msd_per_track_mean_by_condition"]["-CTCF-RAD21"]
        reference["radial_msd_per_track_mean_by_condition"]["-CTCF-RAD21"] = {"lag_s": curve["lag_s"], "mean_um2": [1.5 * v for v in curve["mean_um2"]]}
        with open(self.reference, "w", encoding="utf-8") as handle:
            json.dump(reference, handle)
        plateau = self.run_fit()["fits"][0]["plateau"]
        self.assertGreater(plateau["measured_over_simulated"], 1.3)
        self.assertIsNotNone(plateau["measured_curve_10pct_above_simulated_plateau_from_s"])

    def test_shape_fit_recovers_the_time_without_a_length(self):
        report = self.run_fit("--tracks-report", self.tracks, "--shape-window", "2.5,60")
        self.assertAlmostEqual(report["vector_autocorrelation"]["acf"][0], math.exp(-self.INTERVAL / 300.0), delta=0.01)
        fits = {(entry["condition"], entry.get("axes"), entry.get("error_assumed")): entry for entry in report["shape_fits"]}
        fit = fits[("-CTCF-RAD21", "xyz", "control x1")]
        self.assertAlmostEqual(fit["time_s"], self.TIME_S, delta=0.1 * self.TIME_S)
        self.assertFalse(fit["boundary_optimum"])
        self.assertLess(fit["log_rmse"], 0.05)
        self.assertNotIn("length_nm", fit)
        self.assertIn("skipped", fits[("+CTCF-RAD21", None, None)])               # no group for it in the tracks report
        # less error assumed: more of the measured change is read as motion, so the clock comes out faster
        self.assertLess(fits[("-CTCF-RAD21", "xyz", "control x0.75")]["time_s"], fit["time_s"])
        # the two axes of the image plane alone give the same time, and a length under the assumption of an isotropic pair
        plane = fits[("-CTCF-RAD21", "xy", "(sigma_x^2 + sigma_y^2) x1")]
        self.assertAlmostEqual(plane["time_s"], self.TIME_S, delta=0.1 * self.TIME_S)
        self.assertAlmostEqual(plane["length_nm"], 1000 * self.LENGTH_UM, delta=0.6)          # within 3%
        self.assertGreater(fits[("-CTCF-RAD21", "xy", "(sigma_x^2 + sigma_y^2) x0")]["length_nm"], plane["length_nm"])
        self.assertAlmostEqual(plane["z_over_mean_xy"], 1.0, delta=0.1)
        # with the in-plane error left free, the shape of the curve finds the error that was added, and with it the time and length
        free = fits[("-CTCF-RAD21", "xy", "free")]
        true_error = 2 * self.error_ms / 3
        self.assertFalse(free["error_at_edge_of_scan"])
        self.assertAlmostEqual(free["error_mean_square_um2"], true_error, delta=0.25 * true_error)
        self.assertAlmostEqual(free["time_s"], self.TIME_S, delta=0.15 * self.TIME_S)
        self.assertAlmostEqual(free["length_nm"], 1000 * self.LENGTH_UM, delta=0.6)
        low, high = free["almost_as_good"]["error_mean_square_um2"]
        self.assertTrue(low <= free["error_mean_square_um2"] <= high)
        two = self.run_fit("--tracks-report", self.tracks, "--shape-window", "2.5,60;2.5,30", "--shape-groups", "clone_120min,absent")
        self.assertEqual(sorted({tuple(e["window_s"]) for e in two["shape_fits"] if "window_s" in e}), [(2.5, 30.0), (2.5, 60.0)])
        self.assertEqual([e["condition"] for e in two["shape_fits"] if "skipped" in e], ["absent"])
        self.assertEqual(self.run_fit()["shape_fits"], [])                         # without the tracks report nothing is fitted by shape

    def test_error_scale_moves_the_length_the_expected_way(self):
        report = self.run_fit()
        by_scale = {entry["error_scale"]: entry["all"]["length_nm"] for entry in report["fits"] if entry["label"].startswith("no CTCF sites, mean")}
        self.assertGreater(by_scale[0.75], by_scale[1.0])        # less error subtracted: longer
        self.assertGreater(by_scale[1.0], by_scale[1.25])

    def test_frame_window(self):
        report = self.run_fit("--frames", "0:750")
        self.assertEqual(report["trajectories"][0]["frames"], 750)
        self.assertEqual(report["trajectories"][0]["first_frame"], 0)
        # the length is the one this part of the frames implies (half a run is noisier than the whole)
        first = report["fits"][0]
        implied = 1000 * math.sqrt(first["corrected_mean_square_um2"] / report["R2_all"])
        self.assertAlmostEqual(first["all"]["length_nm"], implied, places=9)
        whole = self.run_fit()
        self.assertNotEqual(whole["R2_all"], report["R2_all"])


if __name__ == "__main__":
    unittest.main()
