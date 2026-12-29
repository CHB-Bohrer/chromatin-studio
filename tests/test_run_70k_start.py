"""The large-chain runner's second kind of start, on a small chain and OpenMM's CPU platform (no GPU here).

Checks the script itself: a compact start is the walk scaled toward the centre, frames are saved from the first state,
the chain moves back out, and the continuation and the long-run driver accept the run. It says nothing about the
70,000-bead chain or a GPU.
"""
import importlib.util
import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
RUNNER = REPO / "tools" / "calibration" / "jusuf2026-clock" / "run_70k.py"
try:
    import openmm  # noqa: F401
    HAS_OPENMM = True
except Exception:
    HAS_OPENMM = False
BEADS, DT = 2600, 0.004


def driver():
    spec = importlib.util.spec_from_file_location("long_70k", RUNNER.with_name("long_70k.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@unittest.skipUnless(HAS_OPENMM, "OpenMM unavailable")
class SecondKindOfStart(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(REPO))
        from chromatin_studio.schema import checked_config, jusuf2026_config
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        config = jusuf2026_config(0, BEADS, cohesin=False, ep_attraction=False)      # as make_model_70k.py, shorter
        config["marks"], config["chromatin"]["initial_marks"], config["chromatin"]["barriers"] = [], [], []
        cls.model = cls.root / "model.json"
        cls.model.write_text(json.dumps(checked_config(config)), encoding="utf-8")
        cls.walk = cls.run_mode("fromstart", "seed3-walk", "--prod-units", "2")
        cls.compact = cls.run_mode("fromstart", "traj-dt0.004-seed3", "--prod-units", "2", "--start", "compact")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    @classmethod
    def run_mode(cls, mode, name, *extra, expect=0):
        output = cls.root / name
        done = subprocess.run([sys.executable, str(RUNNER), "--src", str(REPO), "--model", str(cls.model), "--seed", "3", "--dt", repr(DT),
                               "--mode", mode, "--frame-units", "1", "--platform", "CPU", "--output", str(output), *extra],
                              capture_output=True, text=True)
        if expect == 0 and done.returncode != 0:
            raise AssertionError(done.stderr[-2000:])
        return output if expect == 0 else done

    @staticmethod
    def read(folder):
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        frames = np.fromfile(folder / "coords.f32", dtype=np.float32).reshape(-1, manifest["beads"], 3)
        records = [json.loads(line) for line in (folder / "diag.jsonl").read_text(encoding="utf-8").splitlines()]
        return manifest, frames, records

    def test_compact_start_is_the_walk_scaled_and_frames_begin_at_the_start(self):
        walk_manifest, walk, _ = self.read(self.walk)
        manifest, compact, records = self.read(self.compact)
        self.assertEqual(walk_manifest["start"], {"kind": "walk"})
        self.assertEqual((manifest["start"]["kind"], manifest["start"]["scale"]), ("compact", 0.6))
        self.assertEqual((manifest["status"], manifest["production_start_time"], manifest["burn_in"]["end_step"]), ("complete", 0.0, 0))
        self.assertEqual(len(compact), 3)                                  # the start and two frames, one per time unit
        np.testing.assert_allclose(compact[0], 0.6 * walk[0], rtol=1e-5, atol=1e-5)
        self.assertEqual([r["time"] for r in records], [0.0, 1.0, 2.0])
        self.assertAlmostEqual(records[0]["bond_mean"], 0.6 * json.loads((self.walk / "diag.jsonl").read_text().splitlines()[0])["bond_mean"], places=6)

    def test_chain_moves_back_out_and_stays_finite(self):
        _, compact, records = self.read(self.compact)
        self.assertTrue(np.isfinite(compact).all())
        self.assertGreater(records[-1]["rg"], records[0]["rg"])
        self.assertGreater(records[-1]["bond_mean"], records[0]["bond_mean"] * 1.2)   # bonds recover first

    def test_continuation_keeps_the_start_and_the_driver_reads_the_run(self):
        cont = self.run_mode("prodcont", "traj-dt0.004-seed3-cont1", "--prod-units", "4", "--continue-from", str(self.compact))
        manifest, frames, _ = self.read(cont)
        self.assertEqual(manifest["start"]["kind"], "compact")
        self.assertEqual((len(frames), manifest["segment_start_time"]), (2, 2.0))    # frames at times 3 and 4, the start frame not repeated
        long_70k = driver()
        trajectory = long_70k.trajectory(self.root, 3, DT)
        self.assertEqual(trajectory["done_units"], 4.0)
        self.assertEqual([p.name for p in trajectory["parts"]], ["traj-dt0.004-seed3", "traj-dt0.004-seed3-cont1"])
        out = io.StringIO()
        with redirect_stdout(out):
            code = long_70k.main(["--root", str(self.root), "--src", str(REPO), "--model", str(self.model), "--runner", str(RUNNER),
                                  "--seeds", "3", "--target-units", "10", "--chunk-units", "5", "--min-free-gb", "0", "--dry-run"])
        self.assertEqual(code, 0)
        self.assertIn("4 of 10 production units done", out.getvalue())

    def test_a_continuation_cannot_change_the_start(self):
        done = self.run_mode("prodcont", "refused", "--prod-units", "4", "--continue-from", str(self.compact), "--start", "compact", expect=1)
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("keeps the start", done.stderr)


if __name__ == "__main__":
    unittest.main()
