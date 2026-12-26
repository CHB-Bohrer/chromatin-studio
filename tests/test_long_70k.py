"""The driver that continues the saved 70,000-bead trajectories in chunks (no GPU: a stand-in runner writes the frames)."""
import importlib.util
import io
import json
import os
import sys
import tempfile
import textwrap
import unittest
from contextlib import redirect_stdout
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("long_70k", REPO / "tools" / "calibration" / "jusuf2026-clock" / "long_70k.py")
long_70k = importlib.util.module_from_spec(spec)
spec.loader.exec_module(long_70k)

BEADS, FRAME, DT = 4, 100.0, 0.004
# Stand-in for run_70k.py --mode prodcont: same arguments, same manifest keys, same frame rule; fails on request.
RUNNER = textwrap.dedent('''
    import argparse, json, os, sys
    from pathlib import Path
    p = argparse.ArgumentParser()
    for name in ("src", "model", "seed", "dt", "mode", "frame-units", "prod-units", "continue-from", "output"):
        p.add_argument("--" + name)
    a = p.parse_args()
    prev_dir, out = Path(a.continue_from), Path(a.output)
    prev = json.loads((prev_dir / "manifest.json").read_text())
    out.mkdir(parents=True, exist_ok=False)
    marker = out.parent / "FAIL-NEXT"
    if marker.exists():
        marker.unlink(); sys.exit(7)
    slow = out.parent / "SLOW-NEXT"
    if slow.exists():
        import time
        (out / "manifest.json").write_text(json.dumps(dict(prev, status="running", segment=int(prev.get("segment", 0)) + 1)))
        slow.unlink(); time.sleep(60)
    beads, fi = prev["beads"], prev["frame_interval_reduced"]
    frames_prev = (prev_dir / "coords.f32").stat().st_size // (beads * 12)
    t_last = prev.get("segment_start_time", prev["production_start_time"]) + (frames_prev - 1 + (1 if prev.get("segment") else 0)) * fi
    target = prev["production_start_time"] + float(a.prod_units)
    k = int(round((target - t_last) / fi))
    (out / "coords.f32").write_bytes(b"\\0" * (k * beads * 12))
    (out / "manifest.json").write_text(json.dumps({"status": "complete", "seed": int(a.seed), "dt": float(a.dt), "beads": beads,
        "segment": int(prev.get("segment", 0)) + 1, "burn_in": prev["burn_in"], "production_start_time": prev["production_start_time"],
        "frame_interval_reduced": fi, "segment_start_time": t_last, "continued_from": str(prev_dir), "production_frames": k,
        "steps_per_second": 2000.0, "cuda": os.environ.get("CUDA_VISIBLE_DEVICES")}))
''')


class LongRunDriver(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name) / "70k"
        self.root.mkdir()
        self.runner = Path(self.tmp.name) / "fake_runner.py"
        self.runner.write_text(RUNNER, encoding="utf-8")
        self.real_sleep, self.real_query = long_70k.time.sleep, long_70k.query_gpu
        long_70k.time.sleep = lambda seconds: None                    # the pause after a failed chunk
        long_70k.query_gpu = lambda gpu: None                         # no card here
        for seed, frames in ((1, 11), (2, 11)):                       # base segments: 11 frames = 1,000 production units
            self.segment(f"traj-dt0.004-seed{seed}", seed, frames, {})

    def tearDown(self):
        long_70k.time.sleep, long_70k.query_gpu = self.real_sleep, self.real_query
        self.tmp.cleanup()

    def segment(self, name, seed, frames, extra):
        folder = self.root / name
        folder.mkdir()
        (folder / "coords.f32").write_bytes(b"\0" * (frames * BEADS * 12))
        manifest = {"status": "complete", "seed": seed, "dt": DT, "beads": BEADS, "burn_in": {"end_step": 25_000_000},
                    "production_start_time": 100_000.0, "frame_interval_reduced": FRAME}
        manifest.update(extra)
        (folder / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        return folder

    def drive(self, *extra):
        out = io.StringIO()
        with redirect_stdout(out):
            code = long_70k.main(["--root", str(self.root), "--src", "SRC", "--model", "MODEL", "--runner", str(self.runner),
                                  "--min-free-gb", "0", "--lock-file", str(Path(self.tmp.name) / "gpu.lock"), *extra])
        return code, out.getvalue()

    def test_time_of_the_last_frame_follows_the_runner(self):
        base = long_70k.trajectory(self.root, 1, DT)
        self.assertEqual(base["done_units"], 1000.0)
        self.assertEqual(base["next_index"], 1)
        self.segment("traj-dt0.004-seed1-cont1", 1, 5, {"segment": 1, "segment_start_time": 101_000.0,
                                                          "continued_from": str(self.root / "traj-dt0.004-seed1")})
        cont = long_70k.trajectory(self.root, 1, DT)
        self.assertEqual(cont["done_units"], 1500.0)                    # a continuation does not repeat its start frame
        self.assertEqual([p.name for p in cont["parts"]], ["traj-dt0.004-seed1", "traj-dt0.004-seed1-cont1"])

    def test_dry_run_starts_nothing(self):
        code, text = self.drive("--target-units", "3000", "--chunk-units", "1000", "--dry-run")
        self.assertEqual(code, 0)
        self.assertIn("1,000 of 3,000 production units done", text)
        self.assertIn("dry run: nothing started", text)
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), ["traj-dt0.004-seed1", "traj-dt0.004-seed2"])

    def test_chunks_alternate_until_the_target(self):
        code, _ = self.drive("--target-units", "3000", "--chunk-units", "1000", "--gpu", "0")
        self.assertEqual(code, 0)
        for seed in (1, 2):
            t = long_70k.trajectory(self.root, seed, DT)
            self.assertEqual(t["done_units"], 3000.0)
            self.assertEqual([p.name for p in t["parts"]], [f"traj-dt0.004-seed{seed}", f"traj-dt0.004-seed{seed}-cont1", f"traj-dt0.004-seed{seed}-cont2"])
            self.assertEqual(t["notes"], [])
        lines = [l for l in (self.root / "long-run.log").read_text(encoding="utf-8").splitlines() if " -> " in l]
        self.assertEqual([l.split("seed ")[1][0] for l in lines], ["1", "2", "1", "2"])       # the one furthest behind goes next
        self.assertEqual(json.loads((self.root / "traj-dt0.004-seed1-cont1" / "manifest.json").read_text())["cuda"], "0")
        code, text = self.drive("--target-units", "3000", "--chunk-units", "1000")           # running it again does nothing
        self.assertEqual(code, 0)
        self.assertEqual(len([p for p in self.root.glob("traj-*-cont*") if p.is_dir()]), 4)

    def test_failed_chunk_is_skipped_and_the_run_goes_on(self):
        (self.root / "FAIL-NEXT").write_text("x")
        code, _ = self.drive("--target-units", "2000", "--chunk-units", "1000", "--seeds", "1")
        self.assertEqual(code, 0)
        t = long_70k.trajectory(self.root, 1, DT)
        self.assertEqual(t["done_units"], 2000.0)
        self.assertEqual([p.name for p in t["parts"]], ["traj-dt0.004-seed1", "traj-dt0.004-seed1-cont2"])   # cont1 is the empty, failed one
        self.assertTrue(any("skipped" in note and "cont1" in note for note in t["notes"]))

    def test_interrupted_segment_is_continued_from_its_last_whole_frame(self):
        folder = self.segment("traj-dt0.004-seed1-cont1", 1, 3, {"status": "failed", "segment": 1, "segment_start_time": 101_000.0,
                                                                   "continued_from": str(self.root / "traj-dt0.004-seed1")})
        with open(folder / "coords.f32", "ab") as handle:
            handle.write(b"\0" * 7)                                     # a frame cut short by the interruption
        code, _ = self.drive("--target-units", "2000", "--chunk-units", "1000", "--seeds", "1")
        self.assertEqual(code, 0)
        t = long_70k.trajectory(self.root, 1, DT)
        self.assertEqual(t["done_units"], 2000.0)
        self.assertEqual(len(t["parts"]), 3)
        frames = sum(long_70k.whole_frames(p, BEADS) for p in t["parts"])
        self.assertEqual(frames, 21)                                    # 11 + 3 + 7: one frame per 100 units, none repeated

    def test_stop_file_and_too_many_failures(self):
        (self.root / long_70k.STOP_FILE).write_text("")
        code, text = self.drive("--target-units", "2000", "--chunk-units", "1000")
        self.assertEqual(code, 0)
        self.assertIn("stopped", text)
        self.assertEqual(len(list(self.root.glob("traj-*-cont*"))), 0)
        (self.root / long_70k.STOP_FILE).unlink()
        bad = Path(self.tmp.name) / "bad_runner.py"
        bad.write_text("import sys; sys.exit(3)", encoding="utf-8")
        out = io.StringIO()
        with redirect_stdout(out):
            code = long_70k.main(["--root", str(self.root), "--src", "S", "--model", "M", "--runner", str(bad), "--min-free-gb", "0",
                                  "--lock-file", str(Path(self.tmp.name) / "gpu.lock"),
                                  "--target-units", "2000", "--chunk-units", "1000", "--max-restarts", "1"])
        self.assertEqual(code, 1)
        self.assertIn("giving up", out.getvalue())

    def test_hot_card_ends_the_chunk_and_the_run_goes_on_when_it_has_cooled(self):
        readings = iter([(60.0, 250.0, 9501.0), (85.0, 270.0, 9501.0), (75.0, 20.0, 9501.0), (69.0, 20.0, 9501.0)])
        long_70k.query_gpu = lambda gpu: next(readings, (60.0, 250.0, 9501.0))
        (self.root / "SLOW-NEXT").write_text("x")                     # the first chunk would take a minute
        code, text = self.drive("--target-units", "2000", "--chunk-units", "1000", "--seeds", "1", "--poll-s", "0.3")
        self.assertEqual(code, 0)
        self.assertIn("(hot)", text)
        self.assertIn("card back at 69 C", text)
        t = long_70k.trajectory(self.root, 1, DT)
        self.assertEqual(t["done_units"], 2000.0)
        self.assertEqual([p.name for p in t["parts"]], ["traj-dt0.004-seed1", "traj-dt0.004-seed1-cont2"])
        self.assertFalse((Path(self.tmp.name) / "gpu.lock").exists())    # the lock is given back

    def test_memory_clock_above_the_cap_stops_the_run(self):
        long_70k.query_gpu = lambda gpu: (60.0, 250.0, 9751.0)
        code, text = self.drive("--target-units", "2000", "--chunk-units", "1000", "--seeds", "1")
        self.assertEqual(code, 4)
        self.assertIn("nvidia-smi -lmc 405,9501", text)
        self.assertEqual(len([p for p in self.root.glob("traj-*-cont*") if p.is_dir()]), 0)

    def test_second_job_is_refused_while_the_lock_is_held(self):
        (Path(self.tmp.name) / "gpu.lock").write_text(str(os.getppid()))     # a live process that is not this one
        code, text = self.drive("--target-units", "2000")
        self.assertEqual(code, 5)
        self.assertIn("one GPU job at a time", text)

    def test_refuses_without_disk_space_or_segments(self):
        code, text = self.drive("--target-units", "2000", "--min-free-gb", "1e9")
        self.assertEqual(code, 3)
        self.assertIn("Not started", text)
        code, text = self.drive("--seeds", "5")
        self.assertEqual(code, 2)


if __name__ == "__main__":
    unittest.main()
