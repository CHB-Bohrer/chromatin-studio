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
        self.assertIn("starting states, <R^2(30)> walk against compact", text)


if __name__ == "__main__":
    unittest.main()
