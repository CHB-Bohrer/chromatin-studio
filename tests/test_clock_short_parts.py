"""A trajectory written in parts, some only a frame or three long, reads the same as one written in a single part.

The long run for the 150 kb clock is cut into new parts whenever the card is paused or the PC restarts, so parts of a
few frames occur. Both readers of its frames must give the result of the unbroken trajectory.
"""
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_spec = importlib.util.spec_from_file_location("clock_150k_checks", os.path.join(ROOT, "tests", "test_clock_150k.py"))
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)
SAMPLING = os.path.join(ROOT, "tools", "calibration", "jusuf2026-clock", "sampling_70k.py")
CUTS = (700, 703, 704, 1100)          # parts of 700, 3, 1, 396 and 400 frames


def write_parts(folder, name, positions, interval, seed, status_of_short="running"):
    """The same frames as segment folders, with the manifest entries run_70k.py writes. Returns the folders in order."""
    bounds = [0, *CUTS, len(positions)]
    folders = []
    for k, (lo, hi) in enumerate(zip(bounds[:-1], bounds[1:])):
        path = os.path.join(folder, name if k == 0 else f"{name}-cont{k}")
        os.makedirs(path)
        positions[lo:hi].tofile(os.path.join(path, "coords.f32"))
        last = k == len(bounds) - 2
        manifest = {"status": "complete" if last or hi - lo > 10 else status_of_short, "beads": int(positions.shape[1]),
                    "frame_interval_reduced": interval, "seed": seed, "dt": 0.004, "burn_in": {"end_time": 1000.0},
                    "production_start_time": 1000.0}
        if k:
            manifest.update(segment=k, segment_start_time=1000.0 + (lo - 1) * interval, continued_from=folders[-1],
                            previous_segments=list(folders))
        with open(os.path.join(path, "manifest.json"), "w", encoding="utf-8") as handle:
            json.dump(manifest, handle)
        folders.append(path)
    return folders


class ShortParts150kb(unittest.TestCase):
    """The 150 kb fit is identical when the frames come in parts. Uses the synthetic case of test_clock_150k.py."""
    LENGTH_UM, TIME_S, SEP, INTERVAL = (getattr(base.Clock150kb, name) for name in ("LENGTH_UM", "TIME_S", "SEP", "INTERVAL"))
    run_fit, tearDown = base.Clock150kb.run_fit, base.Clock150kb.tearDown

    def setUp(self):
        base.Clock150kb.setUp(self)
        self.whole = self.run_fit()
        self.single = list(self.trajectories)
        self.split = []
        for seed, path in zip((1, 2), self.single):
            positions = np.fromfile(os.path.join(path, "coords.f32"), dtype=np.float32).reshape(1500, 260, 3)
            self.split.append(write_parts(self.folder.name, f"parts-seed{seed}", positions, self.INTERVAL, seed))

    def same(self, report):
        self.assertEqual(report["R2_all"], self.whole["R2_all"])
        self.assertEqual([t["frames"] for t in report["trajectories"]], [1500, 1500])
        self.assertEqual([t["parts"] for t in report["trajectories"]], [5, 5])
        for mine, reference in zip(report["fits"], self.whole["fits"]):
            self.assertEqual(mine["all"]["length_nm"], reference["all"]["length_nm"])
            self.assertEqual(mine["all"]["time_s"], reference["all"]["time_s"])

    def test_parts_named_in_order(self):
        self.trajectories = [",".join(parts) for parts in self.split]
        self.same(self.run_fit())

    def test_parts_found_from_the_last_manifest(self):
        self.trajectories = [parts[-1] for parts in self.split]
        self.same(self.run_fit())

    def test_interrupted_last_part_needs_the_option(self):
        self.trajectories = [",".join(parts[:3]) for parts in self.split]      # ends in the 1-frame part, status running
        with self.assertRaises(SystemExit):
            self.run_fit()
        report = self.run_fit("--allow-partial")
        self.assertEqual([t["frames"] for t in report["trajectories"]], [704, 704])


class ShortPartsSampling(unittest.TestCase):
    def test_sampling_report_is_the_same_in_parts(self):
        rng = np.random.default_rng(11)
        with tempfile.TemporaryDirectory() as folder:
            arguments, reports = {"whole": [], "parts": []}, {}
            for seed in (1, 2):
                positions = base.synthetic_chain(rng, 1500, 260, 10.0, 300.0)
                path = os.path.join(folder, f"whole-seed{seed}")
                os.makedirs(path)
                positions.tofile(os.path.join(path, "coords.f32"))
                with open(os.path.join(path, "manifest.json"), "w", encoding="utf-8") as handle:
                    json.dump({"status": "complete", "beads": 260, "frame_interval_reduced": 10.0, "seed": seed, "dt": 0.004,
                               "burn_in": {"end_time": 1000.0}, "production_start_time": 1000.0}, handle)
                arguments["whole"].append(path)
                arguments["parts"].append(",".join(write_parts(folder, f"parts-seed{seed}", positions, 10.0, seed)))
            for name, trajectories in arguments.items():
                out = os.path.join(folder, f"{name}.json")
                command = [sys.executable, SAMPLING, "--out", out, "--src", ROOT, "--sep", "30", "--edge", "20", "--seg", "50",
                           "--pair-stride", "2", "--separations", "1,5,30"]
                for trajectory in trajectories:
                    command += ["--traj", trajectory]
                done = subprocess.run(command, capture_output=True, text=True)
                self.assertEqual(done.returncode, 0, done.stderr)
                with open(out, encoding="utf-8") as handle:
                    reports[name] = json.load(handle)
        whole, parts = reports["whole"], reports["parts"]
        self.assertEqual(parts["frames_used"], 1500)
        self.assertEqual(parts["repeated_frames_dropped"], 0)
        self.assertEqual([len(t["joins"]) for t in parts["trajectories"]], [4, 4])
        for key in ("relaxation", "drift_probe", "all_scales_first_tenth_against_last_tenth", "sampling"):
            self.assertEqual(parts[key], whole[key], key)

    def run_sampling(self, folder, name, trajectories, *extra):
        out = os.path.join(folder, f"{name}.json")
        command = [sys.executable, SAMPLING, "--out", out, "--src", ROOT, "--sep", "30", "--edge", "20", "--seg", "50",
                   "--pair-stride", "2", "--separations", "1,5,30", *extra]
        for trajectory in trajectories:
            command += ["--traj", trajectory]
        done = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        with open(out, encoding="utf-8") as handle:
            return json.load(handle), done.stdout

    def test_discarded_start_and_the_two_families_of_starts(self):
        """Burn-in left out per trajectory by time since the start of the run; a walk and a compact run compared."""
        rng = np.random.default_rng(12)
        with tempfile.TemporaryDirectory() as folder:
            positions = {kind: base.synthetic_chain(rng, 1500, 260, 10.0, 300.0) for kind in ("walk", "compact")}
            runs = {"walk": {"burn_in": {"end_time": 1000.0}, "production_start_time": 1000.0},          # 1,000 units ran unsaved
                    "compact": {"burn_in": {"end_time": 0.0}, "production_start_time": 0.0, "start": {"kind": "compact", "scale": 0.6}}}
            paths, cut = {}, {}
            for kind, extra in runs.items():
                for name, frames in ((kind, positions[kind]), (f"{kind}-cut", positions[kind][200 if kind == "walk" else 300:][:1001])):
                    path = os.path.join(folder, name)
                    os.makedirs(path)
                    frames.tofile(os.path.join(path, "coords.f32"))
                    with open(os.path.join(path, "manifest.json"), "w", encoding="utf-8") as handle:
                        json.dump({"status": "complete", "beads": 260, "frame_interval_reduced": 10.0, "seed": 1, "dt": 0.004, **extra}, handle)
                    (cut if name.endswith("-cut") else paths)[kind] = path
            report, text = self.run_sampling(folder, "discard", [paths["walk"], paths["compact"]], "--discard-units", "3000", "--use-units", "10000")
            by_hand, _ = self.run_sampling(folder, "by-hand", [cut["walk"], cut["compact"]])
        self.assertEqual([t["frames_dropped_as_burn_in"] for t in report["trajectories"]], [200, 300])   # 3,000 units since each start
        self.assertEqual([t["frames"] for t in report["trajectories"]], [1001, 1001])
        self.assertEqual(report["burn_in_time_units"], 3000.0)
        self.assertEqual(report["production_time_units"], 10000.0)
        for key in ("relaxation", "drift_probe", "all_scales_first_tenth_against_last_tenth"):
            self.assertEqual(report[key], by_hand[key], key)                                             # the same frames, cut by hand
        self.assertEqual(sorted(report["starts"]["families"]), ["compact", "walk"])
        self.assertIsNotNone(report["starts"]["z"])
        self.assertLess(abs(report["starts"]["z"]), 4)                                                    # two samples of one ensemble
        found = {c["id"]: c["status"] for c in report["sampling"]["criteria"]}
        self.assertNotEqual(found["starts"], "not_assessed")
        self.assertTrue(3.0 <= report["starts"]["degrees_of_freedom"] <= 6.0)                             # 4 chain segments per family
        required = {c["id"]: c["required"] for c in report["sampling"]["criteria"]}
        self.assertIn("Student's t", required["starts"])
        self.assertIn("Student's t, 7 degrees of freedom", required["stationarity"])                      # 8 chain segments
        self.assertIn("starting states, <R^2(30)> walk against compact", text)
        self.assertIsNone(report["windows"])

    def test_windows_of_time_since_each_start_and_whole_run_means(self):
        """The window table puts a run with an unsaved burn-in and a run saved from its start on one time axis."""
        rng = np.random.default_rng(13)
        with tempfile.TemporaryDirectory() as folder:
            runs = {"walk": {"burn_in": {"end_time": 1000.0}, "production_start_time": 1000.0},
                    "compact": {"burn_in": {"end_time": 0.0}, "production_start_time": 0.0, "start": {"kind": "compact", "scale": 0.6}}}
            paths, positions = [], {}
            for kind, extra in runs.items():
                positions[kind] = base.synthetic_chain(rng, 601, 260, 10.0, 300.0)
                path = os.path.join(folder, kind)
                os.makedirs(path)
                positions[kind].tofile(os.path.join(path, "coords.f32"))
                with open(os.path.join(path, "manifest.json"), "w", encoding="utf-8") as handle:
                    json.dump({"status": "complete", "beads": 260, "frame_interval_reduced": 10.0, "seed": 1, "dt": 0.004, **extra}, handle)
                paths.append(path)
            report, text = self.run_sampling(folder, "windows", paths, "--windows", "2000", "--window-separations", "5")
            plain, _ = self.run_sampling(folder, "plain", paths)
        for key in ("relaxation", "drift_probe", "starts", "sampling", "all_scales_mean"):
            self.assertEqual(report[key], plain[key], key)                       # the table changes nothing else
        table = report["windows"]
        self.assertEqual((table["window_units"], table["separations_beads"]), (2000.0, [5, 30]))
        walk, compact = table["trajectories"]
        self.assertEqual([(r["from"], r["to"], r["frames"], r["complete"]) for r in walk["rows"]],
                         [(0.0, 2000.0, 100, False), (2000.0, 4000.0, 200, True), (4000.0, 6000.0, 200, True), (6000.0, 8000.0, 101, False)])
        self.assertEqual([(r["from"], r["frames"], r["complete"]) for r in compact["rows"]],
                         [(0.0, 200, True), (2000.0, 200, True), (4000.0, 200, True), (6000.0, 1, False)])

        def by_hand(frames, separation):
            starts = np.arange(20, 260 - 20 - 30)                               # --edge 20, largest separation 30
            d = frames[:, starts + separation].astype(np.float64) - frames[:, starts]
            sq = np.sum(d * d, axis=2)
            per_segment = np.array([sq[:, lo:lo + 50].mean() for lo in range(0, len(starts), 50) if len(starts) - lo >= 25])
            return per_segment.mean(), per_segment.std(ddof=1) / np.sqrt(len(per_segment)), len(per_segment)

        mean, sem, segments = by_hand(positions["walk"][100:300], 5)            # walk run, time 2,000 to 4,000 = frames 100 to 299
        found = walk["rows"][1]["mean_square_distance"]["5"]
        self.assertAlmostEqual(found["mean"], mean, places=6)
        self.assertAlmostEqual(found["sem"], sem, places=6)
        self.assertEqual(found["segments"], segments)
        mean, sem, _ = by_hand(positions["compact"][:200], 30)
        found = compact["rows"][0]["mean_square_distance"]["30"]
        self.assertAlmostEqual(found["mean"], mean, places=6)
        self.assertAlmostEqual(found["sem"], sem, places=6)
        whole = {entry["separation_beads"]: entry for entry in report["all_scales_mean"]}
        self.assertEqual(sorted(whole), [1, 5, 30])
        mean, _, segments = by_hand(positions["compact"], 5)
        self.assertAlmostEqual(whole[5]["by_start"]["compact"]["mean"], mean, places=6)
        self.assertEqual(whole[5]["segments"], 2 * segments)
        self.assertAlmostEqual(whole[30]["mean"], 0.5 * (by_hand(positions["walk"], 30)[0] + by_hand(positions["compact"], 30)[0]), places=6)
        self.assertIn("per window of 2,000 time units", text)
        self.assertIn("(compact start)", text)

    def test_a_window_separation_must_be_among_the_separations(self):
        with tempfile.TemporaryDirectory() as folder:
            done = subprocess.run([sys.executable, SAMPLING, "--out", os.path.join(folder, "r.json"), "--src", ROOT, "--traj", folder,
                                   "--separations", "1,5,30", "--sep", "30", "--windows", "2000"], capture_output=True, text=True)
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("50 is not in --separations", done.stderr)


if __name__ == "__main__":
    unittest.main()
