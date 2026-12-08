"""The endocrine object call: the class rule, the call step, and how the generation reads the call.

Owner rules, 2026-12-07: an object's class counts only its intra whole cells that pass cell QC and are
Beta, Alpha, Delta or CHGA+ hormone-negative, before the edge inset; the Singles rule applies to
Clusters and Islets. An object cut by the acquisition edge is excluded from all counts and keeps its served
class. A Single holds one cell: a counted Single whose outline holds other cells takes its cell's outline.
"""
import importlib
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from uuid import UUID

import pandas as pd
import shapely

ROOT = Path(__file__).resolve().parents[2]
V33 = ROOT / "scripts" / "uniform" / "v33"
GENERATION = V33 / "generation"
sys.path.insert(0, str(V33))
from core_crosswalk import ACQUISITION_EDGE_CUT, NO_QC_ENDOCRINE_CELL, classify_object, rename_changed  # noqa: E402
from endocrine_object_call import call_donor, endocrine_labels, main  # noqa: E402

VOCABULARY = ROOT / "app/shiny_app/config/v33_cell_labels.json"
LABELS = endocrine_labels(json.loads(VOCABULARY.read_text()))


def uid(number):
    return str(UUID(int=number))


def toy_donor():
    """uid(5) is retired; uid(6) is cut by the acquisition edge; uid(7) is a Single with one detection."""
    objects = pd.DataFrame({
        "new_class": ["EndocrineCluster", "Islet", "EndocrineSingle", "EndocrineSingle", "EndocrineCluster",
                      "EndocrineCluster", "EndocrineSingle"],
        "new_name": ["Cluster_3", "Islet_2", "Single_9", "Single_4", "Cluster_7", "Cluster_5", "Single_6"],
        "core_area_um2": [5000.0, 1500.0, 50.0, 300.0, 700.0, 400.0, 40.0],
        "corrected_core_complete": [True, True, True, True, True, False, True],
    }, index=pd.Index([uid(i) for i in range(1, 8)], name="object_id"))
    cells = [  # object, QC pass, phenotype
        (1, True, "Beta cell"), (1, True, "Unresolved identity"), (1, True, "Endocrine"),
        (1, True, "Acinar cell"), (1, False, None), (1, False, None),
        (2, True, "Alpha cell"), (2, True, "Alpha cell"),
        (3, True, "Macrophage_LGALS3+"),
        (4, True, "Beta cell"), (4, True, "Delta cell"),
        (5, True, "Beta cell"), (5, True, "Beta cell"),
        (None, True, "Beta cell"),
        (6, True, "Beta cell"), (6, True, "Acinar cell"),
        (7, True, "Delta cell"),
    ]
    frame = pd.DataFrame([{"assigned_core_uuid": uid(o) if o else None, "qc_typing_eligible": q, "phenotype": p}
                          for o, q, p in cells], index=[f"c{i}" for i in range(len(cells))])
    return frame, objects


def call_args(folder, out):
    return ["--inventory", str(folder / "inventory"), "--objects", str(folder / "objects"),
            "--roster", str(folder / "roster.csv"), "--rule", "qc-endocrine", "--out", str(out),
            "--vocabulary", str(VOCABULARY), "--cell-outlines", str(folder / "cell_outlines")]


def write_outlines(folder, cells, shape=None):
    """Whole-cell outlines of the qualifying cells, as qupath/cell_outlines.py writes them (level-0 pixels)."""
    (folder / "cell_outlines").mkdir(parents=True, exist_ok=True)
    qualifying = cells.loc[cells.qc_typing_eligible & cells.phenotype.isin(LABELS)].index
    shapes = [shape or shapely.box(10 * i, 0, 10 * i + 8, 8) for i in range(len(qualifying))]
    pd.DataFrame({"cell_uuid": qualifying, "cell_wkb": shapely.to_wkb(shapes),
                  "area_px": shapely.area(shapes)}).to_parquet(folder / "cell_outlines/ND_1.parquet")
    (folder / "cell_outlines/cell_outlines.json").write_text("{}\n")


def write_call(folder):
    """Run the call step under the owner's rule on the toy donor, uid(5) retired, into folder/object_call."""
    cells, objects = toy_donor()
    for name in ["inventory", "objects"]:
        (folder / name).mkdir(parents=True)
    cells.to_parquet(folder / "inventory/ND_1.parquet")
    objects.to_parquet(folder / "objects/ND_1.parquet")
    pd.DataFrame({"donor": ["ND_1"], "object_uuid": [uid(5)]}).to_csv(folder / "roster.csv", index=False)
    write_outlines(folder, cells)
    main(call_args(folder, folder / "object_call"))
    return folder / "object_call"


class ClassRuleTest(unittest.TestCase):
    def test_vocabulary_names_the_four_endocrine_identities(self):
        self.assertEqual(sorted(LABELS), ["Alpha cell", "Beta cell", "CHGA+ hormone-negative", "Delta cell"])

    def test_class_follows_the_qualifying_count_and_core_area(self):
        for count, area, expected in [(0, 5000, None), (1, 5000, "EndocrineSingle"), (1, 10, "EndocrineSingle"),
                                      (2, 961.99, "EndocrineCluster"), (2, 962, "Islet"),
                                      (40, 961.9999999, "EndocrineCluster")]:
            with self.subTest(count=count, area=area):
                self.assertEqual(classify_object(area, count), expected)

    def test_invalid_counts_and_areas_are_errors(self):
        for count, area in [(-1, 100), (1.5, 100), (2, 0), (2, float("nan"))]:
            with self.subTest(count=count, area=area), self.assertRaises(ValueError):
                classify_object(area, count)

    def test_renaming_is_ordered_by_uuid_and_rejects_unknown_names(self):
        names = [("A", "Cluster_2"), ("A", "Single_5"), ("B", "Single_1")]
        result = rename_changed(names, [("A", uid(9), "EndocrineSingle"), ("A", uid(3), "EndocrineSingle"),
                                        ("B", uid(1), "EndocrineCluster")])
        self.assertEqual(result, {("A", uid(3)): "Single_6", ("A", uid(9)): "Single_7", ("B", uid(1)): "Cluster_1"})
        with self.assertRaises(ValueError):
            rename_changed([("A", "Blob_1")], [])


class CallDonorTest(unittest.TestCase):
    def test_only_qc_passing_endocrine_identities_count(self):
        cells, objects = toy_donor()
        calls = call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine").set_index("object_id")
        self.assertNotIn(uid(5), calls.index)
        self.assertEqual(calls.qc_endocrine_core_cells.to_dict(), {uid(1): 1, uid(2): 2, uid(3): 0, uid(4): 2,
                                                                   uid(6): 1, uid(7): 1})
        self.assertEqual(calls.core_cells_all.to_dict(), {uid(1): 6, uid(2): 2, uid(3): 1, uid(4): 2, uid(6): 2, uid(7): 1})
        self.assertEqual(calls.core_cells_qc[uid(1)], 4)
        # A large former Cluster with one qualifying cell is a Single; immune, Unresolved,
        # generic Endocrine and QC-failed cells stay intra cells but do not count.
        self.assertEqual(calls.final_class.to_dict(), {uid(1): "EndocrineSingle", uid(2): "Islet", uid(3): None,
                                                       uid(4): "EndocrineCluster", uid(6): "EndocrineCluster",
                                                       uid(7): "EndocrineSingle"})
        self.assertEqual(calls.at[uid(3), "disposition"], NO_QC_ENDOCRINE_CELL)
        self.assertTrue(pd.isna(calls.at[uid(3), "final_name"]))
        self.assertEqual(calls.at[uid(2), "final_name"], "Islet_2")
        self.assertFalse(calls.at[uid(2), "renamed"])
        # New names continue after the highest number in the donor, retired objects included.
        self.assertEqual(calls.at[uid(1), "final_name"], "Single_10")
        self.assertEqual(calls.at[uid(4), "final_name"], "Cluster_8")
        self.assertEqual(calls.class_changed.to_dict(), {uid(1): True, uid(2): False, uid(3): False, uid(4): True,
                                                         uid(6): False, uid(7): False})

    def test_an_object_cut_by_the_acquisition_edge_keeps_its_served_class_uncounted(self):
        cells, objects = toy_donor()
        calls = call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine").set_index("object_id")
        edge = calls.loc[uid(6)]
        self.assertEqual(edge.disposition, ACQUISITION_EDGE_CUT)
        self.assertEqual((edge.final_class, edge.final_name), ("EndocrineCluster", "Cluster_5"))
        self.assertEqual(edge.rule_class, "EndocrineSingle")
        self.assertTrue(pd.isna(edge.counted_class))
        self.assertEqual(edge.outline, "object")
        # It is not a Single, so it names no single cell, although its cells would give one.
        self.assertTrue(pd.isna(edge.single_cell_uuid))
        self.assertEqual(sorted(calls.single_cell_uuid.dropna().index), sorted([uid(1), uid(7)]))
        self.assertEqual(calls.counted_class.dropna().to_dict(), {uid(1): "EndocrineSingle", uid(2): "Islet",
                                                                  uid(4): "EndocrineCluster", uid(7): "EndocrineSingle"})

    def test_a_counted_single_with_other_cells_takes_its_cells_outline(self):
        cells, objects = toy_donor()
        calls = call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine").set_index("object_id")
        self.assertEqual(calls.outline[calls.outline.eq("single_cell")].index.tolist(), [uid(1)])
        self.assertEqual(calls.at[uid(1), "single_cell_uuid"], "c0")
        # A Single with one detection keeps its outline.
        self.assertEqual((calls.at[uid(7), "outline"], calls.at[uid(7), "single_cell_uuid"]), ("object", "c16"))

    def test_served_rule_keeps_every_class(self):
        cells, objects = toy_donor()
        calls = call_donor("ND_1", cells, objects, [uid(5)], LABELS, "served")
        self.assertEqual(calls.final_class.tolist(), calls.served_class.tolist())
        self.assertFalse(calls.class_changed.any() or calls.renamed.any())

    def test_qc_failed_endocrine_identity_is_an_error(self):
        cells, objects = toy_donor()
        cells.loc["c4", "phenotype"] = "Beta cell"
        with self.assertRaisesRegex(ValueError, "QC-failed"):
            call_donor("ND_1", cells, objects, [], LABELS, "qc-endocrine")

    def test_unknown_parent_or_retirement_is_an_error(self):
        cells, objects = toy_donor()
        with self.assertRaisesRegex(ValueError, "retired"):
            call_donor("ND_1", cells, objects, [uid(99)], LABELS, "qc-endocrine")
        cells.loc["c13", "assigned_core_uuid"] = uid(98)
        with self.assertRaisesRegex(ValueError, "unknown objects"):
            call_donor("ND_1", cells, objects, [], LABELS, "qc-endocrine")

    def test_command_writes_calls_changes_and_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = write_call(Path(tmp))
            receipt = json.loads((out / "object_calls.json").read_text())
            totals = receipt["totals"]
            self.assertEqual(totals["final_classes"], {"Islet": 1, "EndocrineCluster": 2, "EndocrineSingle": 2, "none": 1})
            self.assertEqual(totals["counted_classes"],
                             {"Islet": 1, "EndocrineCluster": 1, "EndocrineSingle": 2, "not_counted": 2})
            self.assertEqual(totals["rule_classes"], {"Islet": 1, "EndocrineCluster": 1, "EndocrineSingle": 3, "none": 1})
            self.assertEqual((totals["acquisition_edge_cut"], totals["singles_given_their_cell_outline"]), (1, 1))
            self.assertEqual(totals["acquisition_edge_cut_by_rule_class"], {"EndocrineSingle": 1})
            self.assertEqual((totals["singles_by_type"]["Beta cell"], totals["singles_by_type"]["Delta cell"]), (1, 1))
            changes = pd.read_csv(out / "object_call_changes.csv")
            self.assertEqual(sorted(changes.object_id), sorted([uid(1), uid(3), uid(4), uid(6)]))
            cores = pd.read_parquet(out / "single_cell_cores.parquet")
            self.assertEqual((cores.object_id.tolist(), cores.cell_uuid.tolist()), ([uid(1)], ["c0"]))
            with self.assertRaises(SystemExit):  # the step refuses to write over an earlier call
                main(call_args(Path(tmp), out))

    def test_a_single_needs_its_cells_outline_as_one_polygon(self):
        cells, objects = toy_donor()
        for shape, message in [(None, "no exported outline"), (shapely.MultiPolygon([shapely.box(0, 0, 1, 1), shapely.box(3, 3, 4, 4)]), "one valid polygon")]:
            with self.subTest(message=message), tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp)
                for name in ["inventory", "objects"]:
                    (folder / name).mkdir(parents=True)
                cells.to_parquet(folder / "inventory/ND_1.parquet")
                objects.to_parquet(folder / "objects/ND_1.parquet")
                pd.DataFrame({"donor": ["ND_1"], "object_uuid": [uid(5)]}).to_csv(folder / "roster.csv", index=False)
                write_outlines(folder, cells.drop(index="c0") if shape is None else cells, shape)
                with self.assertRaisesRegex(ValueError, message):
                    main(call_args(folder, folder / "object_call"))


class GenerationReaderTest(unittest.TestCase):
    """object_calls.py and the census of schema 2, as the generation steps use them under the owner's rule."""

    MODULES = ("roots", "object_calls", "single_object_census")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        run = Path(cls.tmp.name) / "run"
        write_call(run)
        cls.saved_env = {k: os.environ.get(k) for k in ("V33_RUN", "V33_DATA_CHECKOUT", "V33_WORK_CHECKOUT")}
        os.environ.update(V33_RUN=str(run), V33_DATA_CHECKOUT=cls.tmp.name, V33_WORK_CHECKOUT=cls.tmp.name)
        cls.saved_path = list(sys.path)
        sys.path[:0] = [str(GENERATION), str(GENERATION / "ki67_deployment")]
        for name in cls.MODULES:
            sys.modules.pop(name, None)
        cls.calls = importlib.import_module("object_calls")
        cls.census = importlib.import_module("single_object_census")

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

    def served_table(self):
        _, objects = toy_donor()
        return objects.drop(index=uid(5))[["new_class", "new_name"]].astype("string")

    def test_apply_drops_objects_without_a_qc_endocrine_cell_and_writes_final_classes(self):
        self.assertFalse(self.calls.served())
        self.assertEqual(self.calls.no_qc_endocrine_cell("ND_1"), [uid(3)])
        self.assertEqual(self.calls.changed("ND_1"), sorted([uid(1), uid(4)]))
        self.assertEqual(self.calls.edge_cut("ND_1"), [uid(6)])
        self.assertEqual(self.calls.reshaped("ND_1"), [uid(1)])
        self.assertEqual(self.calls.counted("ND_1"), sorted([uid(1), uid(2), uid(4), uid(7)]))
        # The scientific tables hold the edge-cut object with its served class; the app serves the counted ones.
        self.assertEqual(self.calls.totals(), {"all_objects": 5, "islets": 1, "clusters": 2, "singles": 2})
        self.assertEqual(self.calls.owners(), 3)
        self.assertEqual(self.calls.counted_totals(), {"all_objects": 4, "islets": 1, "clusters": 1, "singles": 2})
        self.assertEqual(self.calls.counted_owners(), 2)
        out = self.calls.apply("ND_1", self.served_table())
        self.assertEqual(sorted(out.index), sorted([uid(1), uid(2), uid(4), uid(6), uid(7)]))
        self.assertEqual(out.new_class.to_dict(),
                         {uid(1): "EndocrineSingle", uid(2): "Islet", uid(4): "EndocrineCluster",
                          uid(6): "EndocrineCluster", uid(7): "EndocrineSingle"})
        self.assertEqual(out.new_name.to_dict(), {uid(1): "Single_10", uid(2): "Islet_2", uid(4): "Cluster_8",
                                                  uid(6): "Cluster_5", uid(7): "Single_6"})
        self.assertTrue((out.dtypes == "string").all())

    def test_a_reshaped_single_keeps_its_cell_and_releases_the_others(self):
        cores = self.calls.single_cell_cores("ND_1")
        self.assertEqual((cores.index.tolist(), cores.cell_uuid.tolist()), ([uid(1)], ["c0"]))
        cells, _ = toy_donor()
        assigned = cells.assigned_core_uuid
        self.assertEqual(sorted(self.calls.released_cells("ND_1", assigned)), ["c1", "c2", "c3", "c4", "c5"])
        with self.assertRaisesRegex(ValueError, "qualifying cell"):
            self.calls.released_cells("ND_1", assigned.drop(index="c0"))

    def test_apply_refuses_a_table_that_is_not_the_served_one(self):
        table = self.served_table()
        table.loc[uid(2), "new_name"] = "Islet_3"
        with self.assertRaisesRegex(ValueError, "served classes"):
            self.calls.apply("ND_1", table)
        with self.assertRaisesRegex(ValueError, "different objects"):
            self.calls.apply("ND_1", self.served_table().drop(index=uid(2)))

    def single_tables(self, single=uid(1), rows=None):
        """The counted Singles uid(1) (after its outline change) and uid(7), as the census receives them."""
        a, b, islet = single, uid(7), uid(2)
        rows = rows or [  # cell, object, phenotype, broad class, QC pass, inside the edge inset
            ("x1", a, "Beta cell", "Endocrine", True, True), ("y1", b, "Delta cell", "Endocrine", True, False)]
        held = pd.Series([r[1] for r in rows]).value_counts()
        objects = pd.DataFrame({"new_class": ["EndocrineSingle", "EndocrineSingle", "Islet"],
                                "new_name": ["Single_10", "Single_6", "Islet_2"],
                                "physical_core": [sum(r[5] for r in rows if r[1] == a), 0, 2],
                                "reviewed_core_cells_all": [int(held.get(a, 0)), int(held.get(b, 0)), 2]},
                               index=pd.Index([a, b, islet], name="object_id"))
        inventory = pd.DataFrame([{"cell_uuid": c, "assigned_core_uuid": o, "phenotype": p, "public_broad_class": g,
                                   "subtype_status": "assigned" if g == "Endocrine" else pd.NA,
                                   "qc_typing_eligible": q, "edge_adjusted_physical_eligible": e,
                                   "edge_adjusted_nucleus_eligible": e}
                                  for c, o, p, g, q, e in rows]).set_index("cell_uuid")
        membership = pd.DataFrame({
            "region": "core", "cell_uuid": inventory.index, "endocrine_object_uuid": inventory.assigned_core_uuid,
            "edge_adjusted_physical_eligible": inventory.edge_adjusted_physical_eligible,
            "edge_adjusted_nucleus_eligible": inventory.edge_adjusted_nucleus_eligible}).reset_index(drop=True)
        return objects, membership, inventory

    def test_census_types_each_single_by_its_endocrine_cell(self):
        rows = self.census.classify(*self.single_tables())
        self.assertEqual(rows.category.to_dict(), {uid(1): "singles_Beta_cell", uid(7): "singles_Delta_cell"})
        summary = self.census.summarize(rows)
        self.assertEqual(summary["single_census_schema"], "pancfloyd.single_object_membership/2")
        self.assertEqual((summary["singles_Beta_cell"], summary["singles_Delta_cell"]), (1, 1))
        self.assertEqual(summary["singles_Alpha_cell"] + summary["singles_CHGAplus_hormone-negative"], 0)
        # A Single whose endocrine cell lies in the edge inset stays a Single, in the excluded column.
        self.assertEqual((summary["singles_endocrine_cell_edge_eligible"],
                          summary["singles_endocrine_cell_edge_excluded"]), (1, 1))

    def test_census_refuses_a_single_with_more_than_one_cell(self):
        rows = [("x1", uid(1), "Beta cell", "Endocrine", True, True), ("x2", uid(1), "Alpha cell", "Endocrine", True, True),
                ("y1", uid(7), "Delta cell", "Endocrine", True, False)]
        with self.assertRaisesRegex(ValueError, "more than one cell"):
            self.census.classify(*self.single_tables(rows=rows))

    def test_census_refuses_a_single_without_its_endocrine_cell(self):
        rows = [("x1", uid(1), "Acinar cell", "Exocrine", True, True), ("y1", uid(7), "Delta cell", "Endocrine", True, False)]
        with self.assertRaisesRegex(ValueError, "exactly one"):
            self.census.classify(*self.single_tables(rows=rows))

    def test_census_refuses_a_single_that_is_not_counted(self):
        rows = [("x1", uid(6), "Beta cell", "Endocrine", True, True), ("y1", uid(7), "Delta cell", "Endocrine", True, False)]
        with self.assertRaisesRegex(ValueError, "not counted"):
            self.census.classify(*self.single_tables(single=uid(6), rows=rows))


if __name__ == "__main__":
    unittest.main()
