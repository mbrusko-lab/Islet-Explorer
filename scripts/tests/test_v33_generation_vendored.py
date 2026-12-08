"""The vendored v33 generation code matches its as-run record and names no machine-specific location."""
import hashlib
import json
import re
import unittest
from pathlib import Path

GENERATION = Path(__file__).resolve().parents[1] / "uniform/v33/generation"
OWN_FILES = {"README.md", "AS_RUN.json", "roots.py", "run_generation.sh", "compare_generations.py", "object_calls.py",
             "image_edges.py",
             "prepare_geometry_preview.sh", "review_object_neighbors.py", "preview_core_geometry.py",
             "qupath/qupath_step.py", "qupath/apply.groovy", "qupath/verify_annotations.groovy",
             "qupath/cell_outlines.py", "qupath/compare_saved_hierarchy.groovy", "qupath/export_cell_outlines.groovy",
             "pseudotime/predecessor.py", "pseudotime/run_pseudotime.sh", "pseudotime/compare_replay.py"}
# An absolute path under a mount or home root, a home lookup, a conda install or an IPv4 address.
MACHINE_SPECIFIC = re.compile(r"(?<![\w.])/(?:home|Users|data|mnt|media|srv|scratch|blue|orange)/|Path\.home\(\)"
                              r"|expanduser|miniconda|\b\d{1,3}(?:\.\d{1,3}){3}\b")


def files():
    return [p for p in GENERATION.rglob("*") if p.is_file() and "__pycache__" not in p.parts]


class VendoredGenerationTest(unittest.TestCase):
    def setUp(self):
        self.records = json.loads((GENERATION / "AS_RUN.json").read_text())["files"]

    def test_every_vendored_file_matches_its_record(self):
        # A file edited after vendoring must say why in its record.
        for record in self.records:
            data = (GENERATION / record["vendored"]).read_bytes()
            if hashlib.sha256(data).hexdigest() != record["vendored_sha256"]:
                self.assertTrue(record.get("changed"), record["vendored"])

    def test_every_file_is_recorded_once(self):
        vendored = [r["vendored"] for r in self.records]
        self.assertEqual(len(vendored), len(set(vendored)))
        present = {str(p.relative_to(GENERATION)) for p in files()}
        self.assertEqual(present - OWN_FILES, set(vendored))

    def test_files_without_root_rewrites_are_byte_identical(self):
        for record in self.records:
            if record["root_rewrites"] == 0:
                self.assertEqual(record["vendored_sha256"], record["as_run_sha256"], record["vendored"])

    def test_as_run_locations_are_checkout_relative(self):
        for record in self.records:
            self.assertIn(record["as_run_checkout"], {"data_checkout", "work_checkout"})
            self.assertFalse(Path(record["as_run_path"]).is_absolute(), record["vendored"])

    def test_no_machine_specific_locations(self):
        for path in files():
            match = MACHINE_SPECIFIC.search(path.read_text(errors="replace"))
            self.assertIsNone(match, f"{path.relative_to(GENERATION)}: {match and match.group(0)}")


if __name__ == "__main__":
    unittest.main()
