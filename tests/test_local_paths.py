"""local_paths.yaml loading, the tools/paths.py --check command, and the no-hard-coded-paths rule."""
import io
import os
import re
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

from chromatin_studio import local_paths  # noqa: E402
import paths as paths_cli  # noqa: E402


class LocalPathsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.settings = self.base / "local_paths.yaml"
        self.env = mock.patch.dict(os.environ, {local_paths.ENV_VAR: str(self.settings)})
        self.env.start()

    def tearDown(self):
        self.env.stop()
        self.tmp.cleanup()

    def write(self, text):
        self.settings.write_text(text, encoding="utf-8")

    def test_project_folders_follow_project_dropbox(self):
        self.write(f"dropbox_root: {self.base}\nproject_dropbox: ${{dropbox_root}}/Projects/x  # comment\n"
                   "lab_notebook_dir: '${dropbox_root}/1 OSU Lab/nb'\n")
        p = local_paths.load()
        project = self.base / "Projects" / "x"
        self.assertEqual(p["project_dropbox"], project)
        self.assertEqual(p["data_dir"], project / "data")
        self.assertEqual(p["results_dir"], project / "results_raw")
        self.assertEqual(p["documents_dir"], project / "documents")
        self.assertEqual(p["runs_dir"], project / "results_raw" / "chromatin-runs")
        self.assertEqual(p["clock_data"], project / "results_raw" / "chromatin-runs" / "1kb-clock")
        self.assertEqual(p["lab_notebook_dir"], self.base / "1 OSU Lab" / "nb")

    def test_explicit_value_overrides_default(self):
        self.write(f"dropbox_root: {self.base}\nproject_dropbox: ${{dropbox_root}}/P\nresults_dir: ${{dropbox_root}}/old\n")
        p = local_paths.load()
        self.assertEqual(p["results_dir"], self.base / "old")
        self.assertEqual(p["runs_dir"], self.base / "old" / "chromatin-runs")

    def test_windows_paths_and_errors(self):
        self.assertEqual(local_paths.parse(r"a: C:\Users\x\1 OSU Lab   # note")["a"], r"C:\Users\x\1 OSU Lab")
        for bad in ("a: ${b}\n", "a: ${a}\n", "not a mapping\n", "a: 1\na: 2\n"):
            self.write(bad)
            with self.assertRaises(local_paths.PathsError):
                local_paths.load()
        self.settings.unlink()
        with self.assertRaises(local_paths.PathsError):
            local_paths.load()
        self.assertIsNone(local_paths.get("results_dir"))

    def check(self):
        out = io.StringIO()
        with redirect_stdout(out):
            code = paths_cli.main(["--check"])
        return code, out.getvalue()

    def test_check_exit_codes(self):
        for name in ("results", "nb", "results/chromatin-runs"):
            (self.base / name).mkdir(exist_ok=True)
        self.write(f"dropbox_root: {self.base}\nproject_dropbox: ${{dropbox_root}}/not-yet\n"
                   "results_dir: ${dropbox_root}/results\nlab_notebook_dir: ${dropbox_root}/nb\n")
        code, text = self.check()
        self.assertEqual(code, 0, text)
        self.assertIn("documents_dir", text)          # optional and missing: reported, not fatal
        self.write(f"dropbox_root: {self.base}\nproject_dropbox: ${{dropbox_root}}/not-yet\n"
                   "lab_notebook_dir: ${dropbox_root}/nb\n")
        code, text = self.check()
        self.assertEqual(code, 1)
        self.assertIn("MISSING (required)", text)
        self.write(f"dropbox_root: {self.base}\nproject_dropbox: {self.base}\nresults_dir: {self.base}/results\n")
        code, text = self.check()
        self.assertEqual(code, 1)
        self.assertIn("lab_notebook_dir", text)

    def test_shell_exports(self):
        self.write(f"dropbox_root: {self.base}\nproject_dropbox: ${{dropbox_root}}/P\nlocal_scratch: {self.base}/scratch\n")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(paths_cli.main(["--sh"]), 0)
        self.assertIn("export CLOCK_DATA=", out.getvalue())
        self.assertIn("export CLOCK_LOCAL=", out.getvalue())

    def test_example_file_parses(self):
        p = local_paths.load(local_paths.EXAMPLE)
        for key in ("dropbox_root", "project_dropbox", "data_dir", "results_dir", "documents_dir", "lab_notebook_dir"):
            self.assertIn(key, p)
        self.assertTrue(str(p["results_dir"]).startswith(str(p["project_dropbox"])))  # one line moves the project


class NoHardCodedPathsTest(unittest.TestCase):
    """Machine paths belong in local_paths.yaml, not in tracked code or scripts."""
    PATTERN = re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+\w|/c/Users/|/home/\w+/|~/|\.\./\.\./work/")
    SUFFIXES = {".py", ".sh", ".command", ".js", ".cjs", ".yml", ".ps1", ".bat", ".toml"}

    def test_tracked_code_has_no_machine_paths(self):
        try:
            files = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split("\n")
        except (OSError, subprocess.CalledProcessError):
            self.skipTest("not a git checkout")
        hits = []
        for name in files:
            path = ROOT / name
            if not name or path.suffix not in self.SUFFIXES or name.startswith("tests/"):
                continue
            for number, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
                if self.PATTERN.search(line):
                    hits.append(f"{name}:{number}: {line.strip()[:120]}")
        self.assertEqual(hits, [], "move these into local_paths.yaml:\n" + "\n".join(hits))


if __name__ == "__main__":
    unittest.main()
