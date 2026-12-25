"""The listing of the trajectory deposit groups files by kind and shows their first lines."""
import importlib.util
import io
import os
import tempfile
import unittest
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "tools", "calibration", "mach2022", "inspect_tracks.py")


def load_script():
    spec = importlib.util.spec_from_file_location("inspect_tracks", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class InspectTracks(unittest.TestCase):
    def setUp(self):
        self.module = load_script()
        self.folder = tempfile.TemporaryDirectory()
        self.zip = os.path.join(self.folder.name, "deposit.zip")
        inner = io.BytesIO()
        with zipfile.ZipFile(inner, "w") as archive:
            archive.writestr("code/analysis.py", "print('x')\n")
        with zipfile.ZipFile(self.zip, "w") as archive:
            for cell in range(1, 6):
                rows = "".join(f"{frame},{cell},0.1,0.2,0.3\n" for frame in range(40))
                archive.writestr(f"tracks/2021{cell:02d}/cell_{cell}.csv", "frame,track,x,y,z\n" + rows)
            archive.writestr("README.txt", "Trajectories, micrometres.\nSecond line.\n")
            archive.writestr("images/stack_1.tif", b"\x00" * 64)
            archive.writestr("code.zip", inner.getvalue())

    def tearDown(self):
        self.folder.cleanup()

    def test_groups_and_first_lines(self):
        report = self.module.main(["--zip", self.zip, "--lines", "2"])
        self.assertEqual(report["files"], 8)
        groups = {(g["folder"], g["extension"]): g for g in report["groups"]}
        tracks = groups[("tracks/#", ".csv")]                      # five dated folders are one kind
        self.assertEqual(tracks["files"], 5)
        self.assertEqual(tracks["name_patterns"], ["cell_#"])
        self.assertEqual(len(tracks["examples"]), 2)
        self.assertEqual(tracks["examples"][0]["first_lines"][0], "frame,track,x,y,z")
        self.assertEqual(tracks["examples"][0]["lines"], 41)
        self.assertNotIn("first_lines", groups[("images", ".tif")]["examples"][0])          # binary files are only named
        inside = groups[("", ".zip")]["examples"][0]["inside"]                              # one level into a nested zip
        self.assertEqual((inside[0]["folder"], inside[0]["extension"]), ("code", ".py"))
        self.assertTrue(os.path.exists(os.path.join(self.folder.name, "tracks-listing.json")))

    def test_missing_file_is_not_fetched_unasked(self):
        with self.assertRaises(SystemExit):
            self.module.main(["--zip", os.path.join(self.folder.name, "absent.zip")])


if __name__ == "__main__":
    unittest.main()
