"""The research-grade audit of the paper's results (docs/paper/data/research-grade-audit.json).

The labels in the paper are computed from the recorded facts of each run, never typed. These
tests keep the generated tables in step with the facts and the facts in step with the standard.
"""

import importlib.util
import json
import unittest
from pathlib import Path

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

    def test_generated_tables_match_the_facts(self):
        _, table, reruns = self.generator.build()
        self.assertEqual((DATA / "research-grade-table.md").read_text(encoding="utf-8"), table,
                         "run python docs/paper/analysis/research_grade.py")
        self.assertEqual((DATA / "research-grade-reruns.md").read_text(encoding="utf-8"), reruns,
                         "run python docs/paper/analysis/research_grade.py")


if __name__ == "__main__":
    unittest.main()
