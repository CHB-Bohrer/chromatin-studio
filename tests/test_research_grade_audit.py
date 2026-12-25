"""The research-grade audit of the paper's results (docs/paper/data/research-grade-audit.json).

The labels in the paper are computed from the recorded facts of each run, never typed. These
tests keep the generated tables in step with the facts and the facts in step with the standard.
"""

import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chromatin_studio import sampling

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "paper" / "data"
SCRIPT = ROOT / "docs" / "paper" / "analysis" / "research_grade.py"


def load_generator():
    spec = importlib.util.spec_from_file_location("research_grade", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit = json.loads((DATA / "research-grade-audit.json").read_text(encoding="utf-8"))
        cls.generator = load_generator()

    def test_written_for_the_current_standard(self):
        self.assertEqual(self.audit["standard_version"], sampling.STANDARD_VERSION)

    def test_every_result_grades_to_a_known_label(self):
        identifiers = [entry["id"] for entry in self.audit["results"]]
        self.assertEqual(len(identifiers), len(set(identifiers)))
        for entry in self.audit["results"]:
            block = sampling.grade(**entry["facts"])
            self.assertIn(block["label"], sampling.LABELS, entry["id"])
            for key in ("result", "section", "run", "basis"):
                self.assertTrue(entry.get(key), f"{entry['id']} lacks {key}")

    def test_no_label_is_typed_by_hand(self):
        for entry in self.audit["results"]:
            self.assertNotIn("label", entry, entry["id"])
            self.assertNotIn("label", entry["facts"], entry["id"])

    def test_every_preliminary_result_names_an_existing_rerun_or_none(self):
        reruns = {item["id"] for item in self.audit["reruns"]}
        for entry in self.audit["results"]:
            if "rerun" in entry:
                self.assertIn(entry["rerun"], reruns, entry["id"])

    def test_research_grade_results_need_no_rerun(self):
        for entry in self.audit["results"]:
            if sampling.grade(**entry["facts"])["label"] == "research_grade":
                self.assertNotIn("rerun", entry, entry["id"])

    def test_labels_agree_with_the_grades_stored_in_study_reports(self):
        """A study that grades itself stores the block in its report. When a rerun changes that
        label, the recorded facts here must be updated, so the two never drift apart."""
        for entry in self.audit["results"]:
            source = entry.get("report")
            if not source:
                continue
            report = json.loads((DATA / source["file"]).read_text(encoding="utf-8"))
            summary = report.get("summary", report)
            block = summary["sampling_results"][source["result"]] if source.get("result") else summary["sampling"]
            self.assertEqual(block["label"], sampling.grade(**entry["facts"])["label"], entry["id"])

    def test_generated_tables_match_the_facts(self):
        _, table, reruns = self.generator.build()
        self.assertEqual((DATA / "research-grade-table.md").read_text(encoding="utf-8"), table,
                         "run python docs/paper/analysis/research_grade.py")
        self.assertEqual((DATA / "research-grade-reruns.md").read_text(encoding="utf-8"), reruns,
                         "run python docs/paper/analysis/research_grade.py")


class ClockSampling(unittest.TestCase):
    """tools/calibration/jusuf2026-clock/sampling_70k.py on a small synthetic trajectory in the runs' format."""

    def test_repeated_join_frame_is_dropped_and_a_slow_chain_is_preliminary(self):
        rng = np.random.default_rng(3)
        beads, frames, memory = 700, 60, float(np.exp(-1.0 / 400.0))
        with tempfile.TemporaryDirectory() as folder:
            trajectories = []
            for seed in (1, 2):
                bonds = rng.standard_normal((beads, 3))
                coords = np.empty((frames, beads, 3), dtype=np.float32)
                for frame in range(frames):
                    bonds = memory * bonds + (1.0 - memory * memory) ** 0.5 * rng.standard_normal((beads, 3))
                    coords[frame] = np.cumsum(bonds, axis=0)
                parts = []
                for index, (lo, hi) in enumerate(((0, 30), (30, frames))):
                    part = Path(folder) / f"seed{seed}-part{index}"
                    part.mkdir()
                    block = coords[lo:hi]
                    if index == 1 and seed == 1:
                        block = np.concatenate([coords[lo - 1:lo], block])       # a repeat where the parts join
                    block.tofile(part / "coords.f32")
                    (part / "manifest.json").write_text(json.dumps(
                        {"beads": beads, "frame_interval_reduced": 100.0, "seed": seed, "dt": 0.004,
                         "burn_in": {"end_time": 1000.0}}))
                    parts.append(str(part))
                trajectories += ["--traj", ",".join(parts)]
            out = Path(folder) / "report.json"
            script = ROOT / "tools" / "calibration" / "jusuf2026-clock" / "sampling_70k.py"
            done = subprocess.run([sys.executable, str(script), *trajectories, "--out", str(out), "--sep", "40", "--edge", "50",
                                   "--seg", "100", "--separations", "1,10,40", "--pair-stride", "5", "--wall-onset-kb", "1000"],
                                  capture_output=True, text=True)
            self.assertEqual(done.returncode, 0, done.stderr)
            report = json.loads(out.read_text())
        self.assertEqual(report["repeated_frames_dropped"], 1)
        self.assertEqual(report["frames_used"], frames)
        self.assertFalse(report["relaxation"]["resolved"])
        self.assertEqual(report["sampling"]["label"], "preliminary")
        self.assertIn("relaxation_time", report["sampling"]["unmet"])


if __name__ == "__main__":
    unittest.main()
