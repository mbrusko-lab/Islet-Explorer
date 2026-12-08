"""The run's image edge: the 2026-12-02 audit's field, cut on an image whose channels do not hold valid data up to it
to where they do (owner, 2026-12-08: the edge rule refers to the edge of the image).

correct_image_edge.py writes the run's image-edge folder, image_edge.py holds the cell rule and the field geometry,
generation/image_edges.py is how the generation steps read the folder, and build_halo_science.new_bands rebuilds the
peri bands the corrected analysis Tissue no longer holds whole.
"""
import gzip
import hashlib
import importlib
import json
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path

import pandas as pd
import shapely
from shapely.geometry import mapping, shape

ROOT = Path(__file__).resolve().parents[2]
V33 = ROOT / "scripts" / "uniform" / "v33"
GENERATION = V33 / "generation"
sys.path.insert(0, str(V33))
import correct_image_edge  # noqa: E402
import image_edge  # noqa: E402

# A toy 1000 px square image at 0.5 µm per pixel: the 5 µm inset lies 10 px inside the visible field. The corrected
# donor's channels hold valid data only above y = 900 px, so its inset ends at y = 890 px.
PITCH = 0.5
FIELD = shapely.box(0, 0, 1000, 1000)
INSET = shapely.box(10, 10, 990, 990)
REVIEWED = shapely.box(5, 5, 995, 995)
BOX = [0, 0, 1000, 900]
CUT, CUT_INSET = shapely.box(0, 0, 1000, 900), shapely.box(10, 10, 990, 890)
# Cell and nucleus outlines (None: no nucleus) of the cells within 256 px of a side; c1 and c6 lie deeper.
OUTLINES = {"c2": ((300, 885, 310, 895), (303, 887, 307, 891)),   # inside the audit's inset, crosses the new one
            "c3": ((600, 985, 610, 995), (603, 987, 607, 991)),   # outside both insets, and the new field
            "c4": ((400, 870, 410, 889), (402, 886, 406, 891)),   # its nucleus crosses the new inset
            "c5": ((700, 880, 710, 888), None)}                   # inside both, no nucleus
CELLS = ["c1", "c2", "c3", "c4", "c5", "c6"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit_cells():
    """The audit's cell table: its flags are the cell rule's against the audit's field (c3 alone is outside)."""
    outside = pd.Series([c == "c3" for c in CELLS], index=CELLS)
    frame = pd.DataFrame({"qc_analysis_eligible": True, "qc_nucleus_eligible": [c != "c5" for c in CELLS],
                          "outside_rectangle_inset": outside, "at_visible_edge": False,
                          "outside_visible_inset": outside, "note": [f"kept {c}" for c in CELLS]},
                         index=pd.Index(CELLS, name="object_id"))
    frame["edge_adjusted_physical_eligible"] = frame.qc_analysis_eligible & ~outside
    frame["edge_adjusted_nucleus_eligible"] = frame.qc_nucleus_eligible & ~outside
    return frame


def write_donor(audit, tag, cells=None):
    for folder in ["fields", "cells", "cell-outlines", "qupath-layers"]:
        (audit / folder).mkdir(parents=True, exist_ok=True)
    (audit / "fields" / f"{tag}.json").write_text(json.dumps(
        {"donor": tag, "width": 1000, "height": 1000, "x_um_per_pixel": PITCH, "y_um_per_pixel": PITCH,
         "visible_field_inset_um": 5.0}))
    (audit / "fields" / f"{tag}.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "Visible image field"}, "geometry": mapping(FIELD)},
        {"type": "Feature", "properties": {"name": "5 µm inset"}, "geometry": mapping(INSET)}]}))
    (audit_cells() if cells is None else cells).to_parquet(audit / "cells" / f"{tag}.parquet")
    rows = [{"object_id": c, "cell_wkb": shapely.box(*cell).wkb_hex,
             "nucleus_wkb": shapely.box(*nucleus).wkb_hex if nucleus else None} for c, (cell, nucleus) in OUTLINES.items()]
    with gzip.open(audit / "cell-outlines" / f"{tag}.tsv.gz", "wt") as stream:
        pd.DataFrame(rows).to_csv(stream, sep="\t", index=False)
    layers = [("Visible image field", FIELD), ("5 µm inset", INSET), ("Reviewed Tissue", REVIEWED),
              ("Tissue", REVIEWED.intersection(INSET))]
    (audit / "qupath-layers" / f"{tag}.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": name}, "geometry": mapping(g)} for name, g in layers]}))


def write_audit(folder, cells=None):
    """A toy audit of two donors, ND_1 and T1D_2, and a correction of T1D_2's field."""
    audit = folder / "audit"
    write_donor(audit, "ND_1")
    write_donor(audit, "T1D_2", cells)
    corrections = folder / "corrections.json"
    corrections.write_text(json.dumps({"donors": {"T1D_2": {"valid_data_box_px": BOX}}}))
    return audit, corrections


def correct(folder, corrections=True, cells=None):
    audit, record = write_audit(folder, cells)
    out = folder / "run" / "image_edge"
    correct_image_edge.main(["--audit", str(audit), "--out", str(out)] + (["--corrections", str(record)] if corrections else []))
    return audit, out


class CorrectImageEdgeTest(unittest.TestCase):
    def test_without_corrections_every_file_is_the_audits(self):
        with tempfile.TemporaryDirectory() as tmp:
            audit, out = correct(Path(tmp), corrections=False)
            record = json.loads((out / "verification.json").read_text())
            self.assertEqual(record["corrected"], {})
            self.assertEqual(len(record["files"]), 8)
            for name, files in record["files"].items():
                self.assertEqual((out / name).read_bytes(), (audit / name).read_bytes(), name)
                self.assertEqual(files["sha256"], files["audit_sha256"])

    def test_a_donor_without_a_correction_keeps_the_audits_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            audit, out = correct(Path(tmp))
            for name in ["fields/ND_1.geojson", "fields/ND_1.json", "cells/ND_1.parquet", "qupath-layers/ND_1.geojson"]:
                self.assertEqual((out / name).read_bytes(), (audit / name).read_bytes(), name)
            self.assertEqual(sorted(json.loads((out / "verification.json").read_text())["corrected"]), ["T1D_2"])

    def test_a_corrected_field_ends_where_the_image_holds_valid_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            audit, out = correct(Path(tmp))
            visible, inset, dx, dy = image_edge.fields(out, "T1D_2")
            self.assertTrue(visible.equals(CUT) and inset.equals(CUT_INSET) and (dx, dy) == (PITCH, PITCH))
            meta = json.loads((out / "fields/T1D_2.json").read_text())
            self.assertEqual(meta["valid_data_correction"]["valid_data_box_px"], BOX)
            self.assertEqual(meta["valid_data_correction"]["audit_field_sha256"], sha(audit / "fields/T1D_2.geojson"))
            self.assertEqual(image_edge.correction(out, "T1D_2")["valid_data_box_px"], BOX)
            self.assertIsNone(image_edge.correction(out, "ND_1"))
            layers = json.loads((out / "qupath-layers/T1D_2.geojson").read_text())["features"]
            self.assertEqual([f["properties"]["name"] for f in layers],
                             ["Visible image field", "5 µm inset", "Reviewed Tissue", "Tissue"])
            self.assertTrue(shape(layers[2]["geometry"]).equals(REVIEWED))
            self.assertTrue(image_edge.tissue(out, "T1D_2").equals(shapely.box(10, 10, 990, 890)))

    def test_the_cell_rule_applies_to_the_corrected_field(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, out = correct(Path(tmp))
            cells = pd.read_parquet(out / "cells/T1D_2.parquet")
            before = audit_cells()
            self.assertEqual(cells.outside_visible_inset[cells.outside_visible_inset].index.tolist(), ["c2", "c3", "c4"])
            self.assertEqual(cells.at_visible_edge[cells.at_visible_edge].index.tolist(), ["c3"])
            self.assertEqual(cells.edge_adjusted_physical_eligible.to_dict(),
                             {"c1": True, "c2": False, "c3": False, "c4": False, "c5": True, "c6": True})
            self.assertEqual(cells.edge_adjusted_nucleus_eligible.to_dict(),
                             {"c1": True, "c2": False, "c3": False, "c4": False, "c5": False, "c6": True})
            pd.testing.assert_frame_equal(cells[["qc_analysis_eligible", "qc_nucleus_eligible", "note"]],
                                          before[["qc_analysis_eligible", "qc_nucleus_eligible", "note"]])
            changed = json.loads((out / "verification.json").read_text())["corrected"]["T1D_2"]
            self.assertEqual(changed["cells_newly_outside_inset"], 2)
            self.assertEqual((changed["physical_eligible"], changed["nuclear_eligible"]), ([5, 3], [4, 2]))
            self.assertAlmostEqual(changed["analysis_tissue_mm2"][1], 980 * 880 * PITCH ** 2 / 1e6)

    def test_the_cell_rule_must_reproduce_the_audits_flags(self):
        cells = audit_cells()
        cells.loc["c2", "outside_visible_inset"] = True
        with tempfile.TemporaryDirectory() as tmp, self.assertRaisesRegex(ValueError, "does not reproduce"):
            correct(Path(tmp), cells=cells)

    def test_a_box_must_leave_a_field_that_holds_the_outline_window(self):
        for box, message in [([2000, 2000, 3000, 3000], "no single visible field"), ([0, 0, 1000, 300], "within 256 px")]:
            with self.subTest(box=box), tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp)
                audit, corrections = write_audit(folder)
                corrections.write_text(json.dumps({"donors": {"T1D_2": {"valid_data_box_px": box}}}))
                with self.assertRaisesRegex(ValueError, message):
                    correct_image_edge.main(["--audit", str(audit), "--out", str(folder / "out"),
                                             "--corrections", str(corrections)])

    def test_corrections_must_name_a_donor_of_the_audit_and_the_output_must_be_new(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            audit, corrections = write_audit(folder)
            corrections.write_text(json.dumps({"donors": {"T1D_9": {"valid_data_box_px": BOX}}}))
            with self.assertRaisesRegex(ValueError, "unknown donor"):
                correct_image_edge.main(["--audit", str(audit), "--out", str(folder / "out"), "--corrections", str(corrections)])
            _, out = correct(folder / "again")
            with self.assertRaises(SystemExit):
                correct_image_edge.main(["--audit", str(audit), "--out", str(out)])


class ImageEdgeRuleTest(unittest.TestCase):
    def test_refresh_clears_the_eligibilities_of_cells_outside_the_inset(self):
        frame = pd.DataFrame({"edge_adjusted_physical_eligible": [True, True, False],
                              "edge_adjusted_nucleus_eligible": [True, False, False], "other": [1, 2, 3]},
                             index=["a", "b", "c"])
        outside = pd.Series([False, True, True], index=["a", "b", "c"])
        out = image_edge.refresh(frame, outside)
        self.assertEqual(out.edge_adjusted_physical_eligible.tolist(), [True, False, False])
        self.assertEqual(out.edge_adjusted_nucleus_eligible.tolist(), [True, False, False])
        self.assertEqual((out.other.tolist(), out.edge_adjusted_physical_eligible.dtype), ([1, 2, 3], frame.edge_adjusted_physical_eligible.dtype))
        members = frame.reset_index().rename(columns={"index": "cell_uuid"})
        keyed = image_edge.refresh(members, outside, "cell_uuid")
        self.assertEqual(keyed.edge_adjusted_physical_eligible.tolist(), [True, False, False])
        with self.assertRaisesRegex(ValueError, "lacks its image-edge test"):
            image_edge.refresh(frame, outside.drop(index="c"))
        missing = frame.astype({"edge_adjusted_physical_eligible": "boolean"})
        missing.loc["a", "edge_adjusted_physical_eligible"] = pd.NA
        with self.assertRaisesRegex(ValueError, "missing value"):
            image_edge.refresh(missing, outside)

    def test_neighbourhoods_are_measured_in_calibrated_um_against_the_field(self):
        outlines = [shapely.box(500, 500, 510, 510), shapely.box(500, 15, 510, 25)]
        hoods = image_edge.neighbourhoods(outlines, FIELD, PITCH, PITCH, radii=(20,))
        wanted, seen, complete = hoods[20]
        self.assertEqual(complete.tolist(), [True, False])
        self.assertAlmostEqual(seen[0], wanted[0])
        self.assertLess(seen[1], wanted[1])
        cut = image_edge.neighbourhoods(outlines, shapely.box(0, 0, 1000, 520), PITCH, PITCH, radii=(20,))[20]
        self.assertEqual(cut[2].tolist(), [False, False])

    def test_the_committed_correction_names_t1d_6563(self):
        donors = image_edge.load_corrections()
        self.assertEqual(sorted(donors), ["T1D_6563"])
        self.assertEqual(donors["T1D_6563"]["valid_data_box_px"], [0, 0, 12647, 9432])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.json"
            path.write_text(json.dumps({"donors": {"X_1": {"valid_data_box_px": [5, 0, 1, 10]}}}))
            with self.assertRaisesRegex(ValueError, "invalid valid-data box"):
                image_edge.load_corrections(path)


class GenerationImageEdgeTest(unittest.TestCase):
    """generation/image_edges.py and build_halo_science.new_bands, as the generation steps use them."""

    MODULES = ("roots", "image_edges", "build_halo_science", "build_scientific_tables", "anatomy_memberships")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        folder = Path(cls.tmp.name)
        cls.audit, cls.out = correct(folder)
        cls.saved_env = {k: os.environ.get(k) for k in ("V33_RUN", "V33_DATA_CHECKOUT", "V33_WORK_CHECKOUT")}
        os.environ.update(V33_RUN=str(folder / "run"), V33_DATA_CHECKOUT=cls.tmp.name, V33_WORK_CHECKOUT=cls.tmp.name)
        cls.saved_path = list(sys.path)
        sys.path[:0] = [str(GENERATION), str(GENERATION / "halo_review")]
        for name in cls.MODULES:
            sys.modules.pop(name, None)
        cls.edges = importlib.import_module("image_edges")
        cls.halo = importlib.import_module("build_halo_science")

    @classmethod
    def tearDownClass(cls):
        for name in cls.MODULES:
            sys.modules.pop(name, None)
        sys.path[:] = cls.saved_path
        for key, value in cls.saved_env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        cls.tmp.cleanup()

    def setUp(self):
        self.edges.record.cache_clear()
        self.edges.outside.cache_clear()

    def test_the_run_names_its_corrected_images_and_checks_each_file(self):
        self.assertEqual(self.edges.corrected(), ["T1D_2"])
        self.assertEqual(self.edges.record_sha256(), sha(self.out / "verification.json"))
        self.assertEqual(self.edges.path("ND_1", "fields", ".json"), self.out / "fields/ND_1.json")
        self.assertTrue(self.edges.tissue("T1D_2").equals(shapely.box(10, 10, 990, 890)))
        self.assertTrue(self.edges.fields("T1D_2")[0].equals(CUT))
        layers = self.out / "qupath-layers/ND_1.geojson"
        original = layers.read_bytes()
        try:
            layers.write_bytes(original + b" ")
            with self.assertRaisesRegex(ValueError, "differs from the run's image-edge record"):
                self.edges.tissue("ND_1")
        finally:
            layers.write_bytes(original)

    def test_refresh_changes_only_a_corrected_images_cells(self):
        cells = audit_cells()
        out = self.edges.refresh(cells, "T1D_2")
        self.assertEqual(sorted(self.edges.newly_ineligible(cells, out)), ["c2", "c4"])
        same = self.edges.refresh(cells, "ND_1")
        pd.testing.assert_frame_equal(same, cells)
        stale = cells.copy()
        stale.loc["c3", "edge_adjusted_physical_eligible"] = True  # c3 lies outside the audit's inset
        with self.assertRaisesRegex(ValueError, "does not correct"):
            self.edges.refresh(stale, "ND_1")

    def test_the_label_census_is_this_checkouts(self):
        # The sealed app-src folder some steps put first on sys.path holds an older verified_label_counts.py, which
        # does not apply the run's image edge; every step must import this checkout's.
        roots = importlib.import_module("roots")
        saved = {name: sys.modules.pop(name, None) for name in ("verified_label_counts", "public_cell_labels")}
        try:
            roots.checkout_module("public_cell_labels")
            counts = roots.checkout_module("verified_label_counts")
            self.assertEqual(Path(counts.__file__).resolve(), ROOT / "scripts/uniform/verified_label_counts.py")
            self.assertTrue(callable(counts.registered_image_edge))
            self.assertIs(roots.checkout_module("verified_label_counts"), counts)
            stale = types.ModuleType("verified_label_counts")
            stale.__file__ = str(Path(self.tmp.name) / "app-src" / "verified_label_counts.py")
            sys.modules["verified_label_counts"] = stale
            with self.assertRaisesRegex(ImportError, "not from"):
                roots.checkout_module("verified_label_counts")
        finally:
            for name, module in saved.items():
                sys.modules.pop(name, None)
                if module is not None:
                    sys.modules[name] = module

    def test_a_band_the_corrected_tissue_no_longer_holds_whole_is_rebuilt_within_it(self):
        # Islet A's 20 µm (40 px) band reached y = 840 px; the corrected analysis Tissue ends at y = 800 px.
        a, b = "a", "b"
        cores = pd.Series({a: shapely.box(700, 700, 800, 800), b: shapely.box(100, 100, 200, 200)})
        objects = pd.DataFrame({"new_class": ["Islet", "EndocrineCluster"], "new_name": ["Islet_1", "Cluster_1"]},
                               index=[a, b])
        old = shapely.box(0, 0, 1000, 1000)
        geom = pd.DataFrame({"core_plus_peri_wkb": [cores[u].union(cores[u].buffer(40).intersection(old)).wkb
                                                    for u in [a, b]]}, index=[a, b])
        before = geom.copy()
        tissue = shapely.box(0, 0, 1000, 800)
        bands, native = self.halo.new_bands(objects, cores, {}, {}, set(), geom, PITCH, tissue, {a, b}, extra=[a])
        self.assertEqual(sorted(bands), [a])
        self.assertLessEqual(bands[a].bounds[3], 800)
        self.assertTrue(shapely.from_wkb(geom.at[a, "core_plus_peri_wkb"]).equals(cores[a].union(bands[a])))
        self.assertEqual(geom.at[b, "core_plus_peri_wkb"], before.at[b, "core_plus_peri_wkb"])
        self.assertEqual(native.action.tolist(), ["replace"])
        unchanged, _ = self.halo.new_bands(objects, cores, {}, {}, set(), before.copy(), PITCH, tissue, {a, b})
        self.assertEqual(unchanged, {})


if __name__ == "__main__":
    unittest.main()
