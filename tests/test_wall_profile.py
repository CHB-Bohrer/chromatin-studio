"""The read-only wall profile of saved chain configurations (tools/calibration/jusuf2026-clock/wall_profile.py)."""

import contextlib
import importlib.util
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

TOOL = Path(__file__).resolve().parents[1] / "tools" / "calibration" / "jusuf2026-clock" / "wall_profile.py"


def load_tool():
    spec = importlib.util.spec_from_file_location("wall_profile", TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def walk(rng, beads, radius=None):
    """An ideal chain with unit mean-square bonds; folded back at a sphere of ``radius`` when one is given."""
    if radius is None:
        return np.cumsum(rng.standard_normal((beads, 3)) / np.sqrt(3.0), axis=0)
    direction = rng.standard_normal(3)
    point = direction / np.linalg.norm(direction) * radius * rng.random() ** (1.0 / 3.0)
    out = np.empty((beads, 3))
    steps = rng.standard_normal((beads, 3)) / np.sqrt(3.0)
    for k in range(beads):
        point = point + steps[k]
        r = np.linalg.norm(point)
        if r > radius:
            point = point * (2.0 * radius - r) / r
        out[k] = point
    return out


def run(tool, arguments):
    with contextlib.redirect_stdout(io.StringIO()) as printed:
        report = tool.main(arguments)
    return report, printed.getvalue()


class WallProfileTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tool = load_tool()

    def test_shells_have_equal_volume_and_the_last_takes_beads_outside(self):
        tool = self.tool
        edges = tool.shell_edges(10)
        self.assertAlmostEqual(edges[-1], 1.0)
        np.testing.assert_allclose(np.diff(np.concatenate([[0.0], edges ** 3])), 0.1)
        positions = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.1], [0.0, 0.0, 2.0], [0.0, 0.0, 2.1]])
        sums = tool.frame_sums(positions, [1], 1.0, 10, 1.5)
        # The bead s // 2 after the first decides the shell: for neighbours that is the first bead of the pair.
        self.assertEqual(sums[0, :, 2].tolist(), [2.0] + [0.0] * 8 + [1.0])
        self.assertAlmostEqual(sums[0, 0, 0], 0.01 + 1.9 ** 2)
        self.assertEqual(sums[0, :, 1].sum(), 2.0)                                # pairs 0-1 and 2-3 touch, 1-2 does not

    def test_a_chain_folded_at_the_wall_is_shorter_than_its_inner_part_and_a_free_chain_is_not(self):
        rng = np.random.default_rng(7)
        with tempfile.TemporaryDirectory() as scratch:
            scratch = Path(scratch)
            folded, free = [], []
            for k in range(12):
                path = scratch / f"folded{k}.npy"
                np.save(path, walk(rng, 12000, radius=20.0))
                folded += ["--npy", str(path)]
                path = scratch / f"free{k}.npy"
                np.save(path, walk(rng, 12000) * 0.05)                            # far inside the sphere: no wall in reach
                free += ["--npy", str(path)]
            common = ["--separations", "50", "--radius", "20", "--edge", "0", "--cutoff", "1.5"]
            report, text = run(self.tool, folded + common + ["--out", str(scratch / "folded.json")])
            row = report["rows"][0]
            self.assertEqual(report["groups"], 12)
            self.assertEqual(report["inner_shells"], 2)                               # r/R <= 0.585: a fifth of the volume
            self.assertTrue(0.93 < row["r2_inner"] / 50.0 < 1.07, row["r2_inner"])    # the inner shells hold the free value
            self.assertTrue(0.82 < row["all_over_inner"] < 0.94, row["all_over_inner"])
            self.assertLess(row["r2_by_shell"][-1], 0.85 * row["r2_inner"])           # shortest next to the wall
            self.assertGreater(row["contact_all_over_inner"], 1.0)                    # and more contacts there
            self.assertIn("all pairs / inner", text)
            self.assertEqual(json.loads((scratch / "folded.json").read_text())["rows"][0]["separation_beads"], 50)
            report, _ = run(self.tool, free + ["--separations", "50", "--radius", "2000", "--edge", "0", "--shells", "1",
                                               "--inner", "1", "--out", str(scratch / "free.json")])
            self.assertAlmostEqual(report["rows"][0]["all_over_inner"], 1.0)
            self.assertTrue(0.95 < report["rows"][0]["r2_all"] / (50.0 * 0.05 ** 2) < 1.05)

    def test_trajectory_folders_are_read_in_blocks_and_a_repeated_frame_is_dropped(self):
        rng = np.random.default_rng(3)
        with tempfile.TemporaryDirectory() as scratch:
            scratch = Path(scratch)
            frames = np.stack([walk(rng, 3000, radius=12.0) for _ in range(9)]).astype(np.float32)
            for name, part in (("a", frames[:5]), ("a-cont1", frames[4:])):          # the continuation repeats frame 4
                folder = scratch / name
                folder.mkdir()
                part.tofile(folder / "coords.f32")
                (folder / "manifest.json").write_text(json.dumps({"beads": 3000}))
            parts = self.tool.load_trajectory([str(scratch / "a"), str(scratch / "a-cont1")])
            self.assertEqual(sum(len(p) for p in parts), 9)
            report, _ = run(self.tool, ["--traj", f"{scratch / 'a'},{scratch / 'a-cont1'}", "--frames", "8", "--blocks", "4",
                                        "--separations", "10,20", "--radius", "12", "--edge", "100", "--out", str(scratch / "r.json")])
            self.assertEqual(report["groups"], 4)
            self.assertEqual([row["separation_beads"] for row in report["rows"]], [10, 20])
            self.assertIsNotNone(report["rows"][0]["all_over_inner_se"])
            self.assertEqual(report["rows"][0]["pairs"], 8 * (3000 - 10 - 200))


if __name__ == "__main__":
    unittest.main()
