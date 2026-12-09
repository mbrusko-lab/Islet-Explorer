"""The endocrine object call: the class rule, the call step, and how the generation reads the call.

Owner rules, 2026-12-07: an object's class counts only its intra whole cells that pass cell QC and are
Beta, Alpha, Delta or CHGA+ hormone-negative, before the edge inset; the Singles rule applies to
Clusters and Islets. An object cut by the acquisition edge is excluded from all counts and keeps its served
class. A Single holds one cell: a counted Single whose outline holds other cells takes its cell's outline.
Owner, 2026-12-08: the edge rule refers to the edge of the image. An object is cut by it when its own outline
comes within one native pixel of the 5 µm inset of the visible field, or one of its cells crosses the inset; the
classifier component it came from does not matter. The field is the run's image edge: the 2026-12-02 audit's, cut on
an image whose channels do not hold valid data up to it to where they do (correct_image_edge.py). An object the owner
identifies as a staining artifact has no class, whatever its cells give (owner, 2026-12-08).
"""
import importlib
import hashlib
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from uuid import UUID

import pandas as pd
import shapely
from shapely.geometry import mapping

ROOT = Path(__file__).resolve().parents[2]
V33 = ROOT / "scripts" / "uniform" / "v33"
GENERATION = V33 / "generation"
sys.path.insert(0, str(V33))
import image_edge  # noqa: E402
from core_crosswalk import (ACQUISITION_EDGE_CUT, NO_QC_ENDOCRINE_CELL, STAINING_ARTIFACT, classify_object,  # noqa: E402
                            rename_changed)
from endocrine_object_call import call_donor, endocrine_labels, main  # noqa: E402
from object_geometry import (DISPLAY_GRID_PX, close_core, fill_interior_rings, interior_rings, limit_invaginations, merged_core_groups,  # noqa: E402
                             reassociate_added_area, ring_additions_by_object, screen_neighbors,
                             validate_physical_bands)
from reviewed_geometry import reconcile_membership  # noqa: E402

VOCABULARY = ROOT / "app/shiny_app/config/v33_cell_labels.json"
LABELS = endocrine_labels(json.loads(VOCABULARY.read_text()))


class ReviewedMembership(unittest.TestCase):
    def test_merge_transfers_members_but_does_not_restore_released_single_cells(self):
        parents = pd.Series(["survivor", "absorbed", None, None, "outside"],
                            index=["one", "two", "release", "gain", "outside"])
        final = parents.replace({"absorbed": "survivor"})
        final.at["gain"] = "survivor"
        native = parents.copy()
        native.at["release"] = "absorbed"
        cells = pd.DataFrame({
            "assigned_core_uuid": native,
            "qc_typing_eligible": [True, True, False, True, True],
            "phenotype": ["Beta cell", "Alpha cell", "Unknown", "Acinar", "Beta cell"],
        })
        calls = pd.DataFrame({"member_count": [3], "qc_endocrine_count": [2],
                              "proposed_area_um2": [100], "rule_class": ["EndocrineCluster"]},
                             index=["survivor"])
        assigned, edits = reconcile_membership(
            "ND_1", cells, calls, {"absorbed": "survivor"}, parents, final, LABELS)
        pd.testing.assert_series_equal(assigned, final, check_names=False)
        self.assertEqual(set(edits.cell_uuid), {"two", "release", "gain"})
        cells.at["gain", "assigned_core_uuid"] = "outside"
        with self.assertRaisesRegex(ValueError, "unrelated core"):
            reconcile_membership("ND_1", cells, calls, {"absorbed": "survivor"}, parents, final, LABELS)


class GeometryRules(unittest.TestCase):
    def test_merge_boundary_and_transitive_links_in_physical_units(self):
        cores = {
            "a": shapely.box(0, 0, 4, 4),
            "b": shapely.box(14, 0, 18, 4),
            "c": shapely.box(27.98, 0, 33, 4),
            "d": shapely.box(43.02, 0, 47, 4),
        }
        tissue = shapely.box(-100, -100, 100, 100)
        pairs = screen_neighbors(cores, {"c"}, tissue, 0.5, 1)
        distances = {(p.first, p.second): p.distance_um for p in pairs}
        self.assertEqual(distances["a", "b"], 5)
        self.assertAlmostEqual(distances["b", "c"], 4.99)
        self.assertAlmostEqual(distances["c", "d"], 5.01)
        groups = merged_core_groups(cores, pairs)
        self.assertEqual(list(groups), ["c"])
        self.assertEqual(groups["c"][0], ("a", "b", "c"))
        self.assertEqual(len(shapely.get_parts(groups["c"][1])), 3)

    def test_expansion_detects_a_core_before_peri_subtraction(self):
        owner = shapely.box(0, 0, 10, 10)
        cores = {"a": owner, "b": shapely.box(25, 2, 27, 4), "c": shapely.box(10, 4, 12, 6)}
        tissue = shapely.box(-100, -100, 100, 100)
        pairs = {(p.first, p.second): p for p in screen_neighbors(cores, {"a"}, tissue, 1, 1)}
        self.assertEqual(pairs["a", "b"].first_expansion, "within")
        self.assertEqual(pairs["a", "c"].core_contact, "touching")
        self.assertEqual(merged_core_groups(cores, pairs.values())["a"][0], ("a", "c"))
        clipped = screen_neighbors(cores, {"a"}, shapely.box(-100, -100, 20, 100), 1, 1)
        self.assertNotIn(("a", "b"), {(p.first, p.second) for p in clipped})

    def test_ring_fill_leaves_gaps_between_parts(self):
        first = shapely.box(0, 0, 8, 8).difference(shapely.box(2, 2, 3, 3))
        second = shapely.box(10, 0, 11, 1)
        outline = first.union(second)
        filled = fill_interior_rings(outline)
        self.assertEqual(filled.difference(outline).area, 1)
        self.assertFalse(filled.intersects(shapely.Point(9, 0.5)))

    def test_close_core_removes_zero_area_rings(self):
        # A ring with no area is not a hole (owner, 2026-12-09): it is removed and the area does not change.
        sliver = [(2, 2), (6, 2), (6, 2 + 1e-12), (2, 2 + 1e-12), (2, 2)]
        outline = shapely.Polygon([(0, 0), (10, 0), (10, 10), (0, 10)], [sliver])
        self.assertEqual(interior_rings(outline), 1)
        closed, rings, bays = close_core(outline)
        self.assertEqual((interior_rings(closed), rings), (0, 1))
        self.assertAlmostEqual(closed.area, 100)
        self.assertEqual(bays, 0)

    def test_close_core_fills_a_bay_the_display_grid_closes(self):
        # A bay whose mouth is narrower than QuPath's 0.01-pixel grid becomes a hole there, so it is filled.
        mouth = DISPLAY_GRID_PX * 0.4
        bay = shapely.box(4, 4, 6, 6).union(shapely.box(5 - mouth / 2, 6, 5 + mouth / 2, 10))
        outline = shapely.box(0, 0, 10, 10).difference(bay)
        self.assertEqual(interior_rings(outline), 0)
        self.assertGreater(interior_rings(shapely.set_precision(outline, DISPLAY_GRID_PX, mode="valid_output")), 0)
        closed, rings, bays = close_core(outline)
        self.assertEqual(rings, 0)
        self.assertEqual(interior_rings(shapely.set_precision(closed, DISPLAY_GRID_PX, mode="valid_output")), 0)
        self.assertAlmostEqual(bays, 4, places=1)
        self.assertLess(outline.difference(closed).area, 1e-12)

    def test_close_core_keeps_parts_apart_and_open_bays_open(self):
        first = shapely.box(0, 0, 8, 8).difference(shapely.box(2, 2, 3, 3))
        second = shapely.box(10, 0, 12, 2).difference(shapely.box(10.5, 0.5, 11, 1))
        closed, rings, _ = close_core(first.union(second))
        self.assertEqual((len(shapely.get_parts(closed)), rings, interior_rings(closed)), (2, 2, 0))
        self.assertFalse(closed.intersects(shapely.Point(9, 0.5)))
        notch = shapely.box(0, 0, 10, 10).difference(shapely.box(4, 4, 6, 10))  # a wide bay stays a bay
        same, rings, bays = close_core(notch)
        self.assertIs(same, notch)
        self.assertEqual((rings, bays), (0, 0))

    def test_ring_fills_respect_tissue_and_other_core_exclusions(self):
        host = shapely.box(0, 0, 10, 10).difference(shapely.box(2, 2, 8, 8))
        neighbor = shapely.box(4, 4, 6, 6)
        additions, protected = ring_additions_by_object(
            {"host": host, "neighbor": neighbor}, shapely.box(0, 0, 10, 7))
        self.assertAlmostEqual(additions["host"].area, 26)
        self.assertAlmostEqual(protected["host"].area, 10)
        self.assertEqual(additions["host"].intersection(neighbor).area, 0)

    def test_ring_fill_does_not_change_image_edge_reach(self):
        limit = shapely.box(0, 0, 10, 10)
        shapes = [shapely.box(1, 1, 9, 9).difference(shapely.box(3, 3, 7, 7)),
                  shapely.box(-1, 1, 9, 9).difference(shapely.box(3, 3, 7, 7))]
        for outline in shapes:
            filled = fill_interior_rings(outline)
            self.assertEqual(image_edge.reaches_image_edge([outline], limit).tolist(),
                             image_edge.reaches_image_edge([filled], limit).tolist())

    def test_notch_fills_only_beyond_two_pre_qc_outlines(self):
        tissue = shapely.box(-10, -10, 20, 20)
        shape = shapely.box(0, 0, 10, 10).difference(shapely.box(4, 3, 6, 11))
        detections = shapely.STRtree([shapely.box(4.5, 8, 5.5, 9.5), shapely.box(4.5, 5, 5.5, 7)])
        filled, review = limit_invaginations(shape, detections, ["pass", "fails_qc"], tissue)
        self.assertTrue(filled.difference(shape).equals(shapely.box(4, 3, 6, 5)))
        self.assertEqual([uid for _, _, uid in review[0]["cells"]], ["pass", "fails_qc"])
        protected = tissue.difference(shapely.box(4, 3, 6, 5))
        clipped, review = limit_invaginations(shape, detections, ["pass", "fails_qc"], protected)
        self.assertTrue(clipped.equals(shape))
        self.assertEqual(review[0]["reason"], "protected_tail")
        nearly_tangent = protected.union(shapely.box(4, 5 - 1e-10, 6, 5))
        clipped, review = limit_invaginations(shape, detections, ["pass", "fails_qc"], nearly_tangent)
        self.assertTrue(clipped.equals(shape))
        self.assertEqual(review[0]["reason"], "protected_tail")

    def test_notch_without_two_depth_crossings_is_not_filled(self):
        shape = shapely.box(0, 0, 10, 10).difference(shapely.box(4, 8, 6, 11))
        detections = shapely.STRtree([shapely.box(4.5, 8, 5.5, 9.5)])
        filled, review = limit_invaginations(shape, detections, ["one"], shape.convex_hull)
        self.assertTrue(filled.equals(shape))
        self.assertFalse(review)

    def test_notch_can_split_only_after_the_measured_cut(self):
        outside = shapely.box(0, 0, 10, 12)
        pocket = shapely.union_all([shapely.box(4, 5, 6, 12), shapely.box(3, 3, 7, 6)]).difference(
            shapely.box(4.7, 2, 5.3, 4))
        shape = outside.difference(pocket)
        first = shapely.box(4.5, 9, 5.5, 10)
        second = shapely.box(4.5, 7, 5.5, 8)
        cells = shapely.STRtree([first, second])
        filled, review = limit_invaginations(shape, cells, ["first", "second"], outside)
        self.assertTrue(filled.difference(shape).equals(pocket.intersection(shapely.box(0, 0, 10, 7))))
        self.assertEqual(review[0]["reason"], "filled")
        self.assertTrue(review[0]["depth_cut"].equals(shapely.LineString([(4, 7), (6, 7)])))
        self.assertTrue(review[0]["measured_axis"].boundary.intersects(second.boundary))

        cells = shapely.STRtree([first, shapely.box(4.4, 4.3, 5.6, 8)])
        unchanged, review = limit_invaginations(shape, cells, ["first", "straddles_trace_end"], outside)
        self.assertTrue(unchanged.equals(shape))
        self.assertEqual(review[0]["reason"], "ambiguous_notch")

    def test_ring_fill_reassociates_a_whole_cell_at_exactly_half(self):
        core = shapely.box(0, 0, 10, 10)
        addition = shapely.box(8, 3, 10, 7)
        cells = shapely.STRtree([shapely.box(9, 3, 11, 4), shapely.box(9.01, 5, 11, 6)])
        moves, conflicts = reassociate_added_area({"core": core}, {"core": addition}, cells, ["half", "less"], {})
        self.assertEqual(moves, {"half": "core"})
        self.assertFalse(conflicts)

    def test_cell_reassociation_does_not_override_an_existing_owner_or_break_ties(self):
        a = shapely.box(0, 0, 10, 10)
        b = shapely.box(10, 0, 20, 10)
        cells = shapely.STRtree([shapely.box(9, 1, 11, 2), shapely.box(9, 3, 10.1, 4)])
        moves, conflicts = reassociate_added_area({"a": a, "b": b}, {"a": a}, cells, ["tie", "has_owner"],
                                                   {"has_owner": "b"})
        self.assertFalse(moves)
        self.assertEqual(set(conflicts), {"tie", "has_owner"})
        self.assertEqual(conflicts["has_owner"]["previous"], "b")

    def test_merge_reevaluates_whole_cell_overlap_even_without_adding_area(self):
        a = shapely.box(0, 0, 6, 8)
        b = shapely.box(8, 0, 14, 8)
        bridging = shapely.box(4, 1, 10, 4)
        previously_covered = shapely.box(1, 1, 4, 4)
        cells = shapely.STRtree([bridging, previously_covered])
        moves, conflicts = reassociate_added_area({"survivor": a.union(b)}, {}, cells,
                                                 ["bridge", "untouched"], {},
                                                 merged_sources={"survivor": [a, b]})
        self.assertEqual(moves, {"bridge": "survivor"})
        self.assertFalse(conflicts)

    def test_cell_reassociation_rejects_real_outside_additions_but_not_roundoff(self):
        outline = shapely.box(0, 0, 10, 10)
        sliver = shapely.box(8, 3, 10 + 1e-12, 7)
        cells = shapely.STRtree([shapely.box(9, 3, 11, 4)])
        moves, _ = reassociate_added_area({"core": outline}, {"core": sliver}, cells, ["cell"], {})
        self.assertEqual(moves, {"cell": "core"})
        with self.assertRaisesRegex(ValueError, "lies outside"):
            reassociate_added_area({"core": outline}, {"core": shapely.box(8, 3, 10.1, 7)}, cells, ["cell"], {})

    def test_equal_band_count_cannot_hide_a_band_on_the_wrong_class(self):
        area = shapely.box(0, 0, 2, 2).wkb
        rows = pd.DataFrame({"new_class": ["Islet", "EndocrineSingle"],
                             "core_wkb": [area, area],
                             "core_plus_peri_wkb": [None, shapely.box(-1, -1, 3, 3).wkb]},
                            index=["islet", "single"])
        with self.assertRaisesRegex(ValueError, "band roster"):
            validate_physical_bands(rows)

    def test_band_needs_positive_area_and_its_own_core(self):
        area = shapely.box(0, 0, 2, 2).wkb
        rows = pd.DataFrame({"new_class": ["EndocrineCluster"], "core_wkb": [area],
                             "core_plus_peri_wkb": [area]}, index=["owner"])
        with self.assertRaisesRegex(ValueError, "no positive peri area"):
            validate_physical_bands(rows)
        rows.loc["owner", "core_plus_peri_wkb"] = shapely.box(1, 0, 3, 2).wkb
        with self.assertRaisesRegex(ValueError, "does not cover its core"):
            validate_physical_bands(rows)
        rows.loc["owner", "core_plus_peri_wkb"] = shapely.box(0, 0, 3, 2).wkb
        validate_physical_bands(rows)


def uid(number):
    return str(UUID(int=number))


# The toy image: a 1000 px square field at 0.5 µm per pixel, so the 5 µm inset lies 10 px inside its edge and the
# one-native-pixel reach limit 11 px inside.
PITCH = 0.5
FIELD = shapely.box(0, 0, 1000, 1000)
INSET = shapely.box(10, 10, 990, 990)
OUTLINES = {1: (300, 300, 400, 400), 2: (500, 500, 600, 600), 3: (700, 700, 720, 720),
            4: (11.2, 400, 40, 430),  # 1.2 px inside the inset: beyond the one-pixel tolerance
            5: (800, 100, 850, 150),
            6: (10.6, 600, 40, 630),  # 0.6 px inside the inset: within one native pixel of it
            7: (100, 100, 110, 110)}


def toy_donor():
    """uid(5) is retired; uid(6)'s outline comes within one pixel of the inset; uid(7) is a Single with one
    detection; the served tables left uid(2) incomplete for its classifier component only."""
    objects = pd.DataFrame({
        "new_class": ["EndocrineCluster", "Islet", "EndocrineSingle", "EndocrineSingle", "EndocrineCluster",
                      "EndocrineCluster", "EndocrineSingle"],
        "new_name": ["Cluster_3", "Islet_2", "Single_9", "Single_4", "Cluster_7", "Cluster_5", "Single_6"],
        "core_area_um2": [2500.0, 2500.0, 100.0, 216.0, 625.0, 220.5, 25.0],
        "corrected_core_complete": [True, False, True, True, True, False, True],
        "corrected_edge_member_cell": [False] * 7,
        "corrected_outline_crosses_inset": [False] * 7,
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


def toy_geometry():
    """The toy objects' served core outlines in level-0 pixels."""
    return pd.DataFrame({"core_wkb": [shapely.box(*OUTLINES[i]).wkb for i in range(1, 8)]},
                        index=pd.Index([uid(i) for i in range(1, 8)], name="object_id"))


def toy_reaches(objects):
    """Whether each toy object's own outline reaches the toy image's edge."""
    outlines = shapely.from_wkb(toy_geometry().loc[objects.index, "core_wkb"].to_numpy())
    return pd.Series(image_edge.reaches_image_edge(outlines, image_edge.reach_limit(FIELD, PITCH, PITCH)), index=objects.index)


def call_args(folder, out):
    return ["--inventory", str(folder / "inventory"), "--objects", str(folder / "objects"),
            "--roster", str(folder / "roster.csv"), "--rule", "qc-endocrine", "--out", str(out),
            "--vocabulary", str(VOCABULARY), "--cell-outlines", str(folder / "cell_outlines"),
            "--geometry", str(folder / "geometry"), "--image-edge", str(folder / "image-edge")]


def write_outlines(folder, cells, shape=None, outline_shapes=None):
    """Whole-cell outlines of every detection in the scoped ROI export (level-0 pixels)."""
    (folder / "cell_outlines").mkdir(parents=True, exist_ok=True)
    cell_ids = cells.index
    outline_shapes = {} if outline_shapes is None else outline_shapes
    shapes = [outline_shapes.get(cell, shape or shapely.box(200 + 10 * i, 200, 208 + 10 * i, 208))
              for i, cell in enumerate(cell_ids)]
    outline_path = folder / "cell_outlines/ND_1.parquet"
    pd.DataFrame({"cell_uuid": cell_ids, "cell_wkb": shapely.to_wkb(shapes),
                  "area_px": shapely.area(shapes)}).to_parquet(outline_path)
    geometry_sha = hashlib.sha256((folder / "geometry/ND_1.parquet").read_bytes()).hexdigest()
    outline_sha = hashlib.sha256(outline_path.read_bytes()).hexdigest()
    (folder / "cell_outlines/cell_outlines.json").write_text(json.dumps({
        "donors": {"ND_1": {"outlines_sha256": outline_sha,
                            "selection": {"geometry_sha256": geometry_sha}}}}) + "\n")


def write_field(folder, inset=INSET, field=FIELD, correction=None):
    """The toy image's visible field and 5 µm inset, as the 2026-12-02 edge audit stores them; with a correction, as
    correct_image_edge.py writes a field cut to where the image holds valid data."""
    (folder / "fields").mkdir(parents=True, exist_ok=True)
    meta = {"donor": "ND_1", "width": 1000, "height": 1000, "x_um_per_pixel": PITCH, "y_um_per_pixel": PITCH,
            "visible_field_inset_um": 5.0}
    if correction:
        meta["valid_data_correction"] = correction
    (folder / "fields/ND_1.json").write_text(json.dumps(meta))
    (folder / "fields/ND_1.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "Visible image field"}, "geometry": mapping(field)},
        {"type": "Feature", "properties": {"name": "5 µm inset"}, "geometry": mapping(inset)}]}))
    (folder / "qupath-layers").mkdir(parents=True, exist_ok=True)
    (folder / "qupath-layers/ND_1.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "Tissue"}, "geometry": mapping(inset)}]}))


# A corrected toy field: the image holds valid data only above y = 595 px, so the 5 µm inset ends 10 px lower.
CUT_FIELD = shapely.box(0, 0, 1000, 595)
CUT_INSET = shapely.box(10, 10, 990, 585)
CORRECTION = {"valid_data_box_px": [0.0, 0.0, 1000.0, 595.0], "audit_field_sha256": "0" * 64, "rule": "test"}


def write_inputs(folder, cells=None, objects=None, outline_cells=None, shape=None, crossing=(), corrected=False,
                 geometry=None, outline_shapes=None):
    """The call step's inputs for the toy donor, uid(5) retired: cells in crossing cross the 5 µm inset; with
    corrected, the field is CUT_FIELD."""
    toy_cells, toy_objects = toy_donor()
    cells = toy_cells if cells is None else cells
    objects = toy_objects if objects is None else objects
    for name in ["inventory", "objects", "geometry", "image-edge/cells"]:
        (folder / name).mkdir(parents=True)
    cells.to_parquet(folder / "inventory/ND_1.parquet")
    objects.to_parquet(folder / "objects/ND_1.parquet")
    (toy_geometry() if geometry is None else geometry).to_parquet(folder / "geometry/ND_1.parquet")
    if corrected:
        write_field(folder / "image-edge", CUT_INSET, CUT_FIELD, CORRECTION)
    else:
        write_field(folder / "image-edge")
    pd.DataFrame({"outside_visible_inset": cells.index.isin(list(crossing))},
                 index=cells.index).to_parquet(folder / "image-edge/cells/ND_1.parquet")
    pd.DataFrame({"donor": ["ND_1"], "object_uuid": [uid(5)]}).to_csv(folder / "roster.csv", index=False)
    write_outlines(folder, cells if outline_cells is None else outline_cells, shape, outline_shapes)


def write_call(folder):
    """Run the call step under the owner's rule on the toy donor, uid(5) retired, into folder/object_call."""
    write_inputs(folder)
    main(call_args(folder, folder / "object_call"))
    return folder / "object_call"


def call(cells=None, objects=None, rule="qc-endocrine"):
    """call_donor on the toy donor, uid(5) retired, indexed by object UUID."""
    toy_cells, toy_objects = toy_donor()
    cells = toy_cells if cells is None else cells
    objects = toy_objects if objects is None else objects
    reaches = toy_reaches(objects) if rule == "qc-endocrine" else None
    return call_donor("ND_1", cells, objects, [uid(5)], LABELS, rule, reaches).set_index("object_id")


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
        calls = call()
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
        calls = call()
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
        calls = call()
        self.assertEqual(calls.outline[calls.outline.eq("single_cell")].index.tolist(), [uid(1)])
        self.assertEqual(calls.at[uid(1), "single_cell_uuid"], "c0")
        # A Single with one detection keeps its outline.
        self.assertEqual((calls.at[uid(7), "outline"], calls.at[uid(7), "single_cell_uuid"]), ("object", "c16"))

    def test_served_rule_keeps_every_class_and_completeness(self):
        calls = call(rule="served")
        self.assertEqual(calls.final_class.tolist(), calls.served_class.tolist())
        self.assertFalse(calls.class_changed.any() or calls.renamed.any())
        self.assertEqual(calls.core_complete.tolist(), calls.served_core_complete.tolist())
        self.assertTrue(calls.outline_reaches_image_edge.isna().all())
        self.assertFalse(calls.disposition.eq(ACQUISITION_EDGE_CUT).any())

    def test_a_staining_artifact_has_no_class_whatever_its_cells_give(self):
        cells, objects = toy_donor()
        calls = call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine", toy_reaches(objects),
                           artifacts=[uid(2), uid(6)]).set_index("object_id")
        for artifact in [uid(2), uid(6)]:
            row = calls.loc[artifact]
            self.assertEqual(row.disposition, STAINING_ARTIFACT)
            self.assertTrue(pd.isna(row.final_class) and pd.isna(row.counted_class) and pd.isna(row.final_name))
            self.assertTrue(pd.isna(row.single_cell_uuid) and row.outline == "object")
        # What its cells alone give stays on record; one that reaches the image edge is still an artifact.
        self.assertEqual((calls.at[uid(2), "rule_class"], calls.at[uid(6), "rule_class"]), ("Islet", "EndocrineSingle"))
        self.assertTrue(calls.at[uid(6), "edge_cut"])
        self.assertEqual(calls.counted_class.dropna().to_dict(), {uid(1): "EndocrineSingle", uid(4): "EndocrineCluster",
                                                                  uid(7): "EndocrineSingle"})
        self.assertEqual(calls.at[uid(3), "disposition"], NO_QC_ENDOCRINE_CELL)
        with self.assertRaisesRegex(ValueError, "only the qc-endocrine rule"):
            call_donor("ND_1", cells, objects, [uid(5)], LABELS, "served", artifacts=[uid(2)])
        with self.assertRaisesRegex(ValueError, "not kept objects"):
            call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine", toy_reaches(objects), artifacts=[uid(5)])

    def test_the_call_step_reads_the_owners_staining_artifact_list(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder)
            listed = folder / "artifacts.csv"

            def listing(uuid, name):
                pd.DataFrame({"donor": ["ND_1"], "object_uuid": [uuid], "served_name": [name],
                              "basis": ["test"]}).to_csv(listed, index=False)
            listing(uid(2), "Islet_2")
            main(call_args(folder, folder / "call") + ["--staining-artifacts", str(listed)])
            calls = pd.read_parquet(folder / "call/object_calls.parquet").set_index("object_id")
            self.assertEqual(calls.at[uid(2), "disposition"], STAINING_ARTIFACT)
            receipt = json.loads((folder / "call/object_calls.json").read_text())
            self.assertEqual((receipt["totals"]["staining_artifact"], receipt["totals"]["no_qc_endocrine_cell"]), (1, 1))
            self.assertEqual(receipt["staining_artifacts"], [{"donor": "ND_1", "object_uuid": uid(2), "served_name": "Islet_2"}])
            for uuid, name, error in [(uid(2), "Islet_3", "not the served object"), (uid(5), "Cluster_7", "retired object")]:
                listing(uuid, name)
                with self.assertRaisesRegex(ValueError, error):
                    main(call_args(folder, folder / ("call-" + name)) + ["--staining-artifacts", str(listed)])

    def test_qc_failed_endocrine_identity_is_an_error(self):
        cells, objects = toy_donor()
        cells.loc["c4", "phenotype"] = "Beta cell"
        with self.assertRaisesRegex(ValueError, "QC-failed"):
            call_donor("ND_1", cells, objects, [], LABELS, "qc-endocrine", toy_reaches(objects))

    def test_unknown_parent_or_retirement_is_an_error(self):
        cells, objects = toy_donor()
        with self.assertRaisesRegex(ValueError, "retired"):
            call_donor("ND_1", cells, objects, [uid(99)], LABELS, "qc-endocrine", toy_reaches(objects))
        cells.loc["c13", "assigned_core_uuid"] = uid(98)
        with self.assertRaisesRegex(ValueError, "unknown objects"):
            call_donor("ND_1", cells, objects, [], LABELS, "qc-endocrine", toy_reaches(objects))

    def test_the_owners_rule_needs_each_objects_image_edge_test(self):
        cells, objects = toy_donor()
        with self.assertRaisesRegex(ValueError, "image-edge test"):
            call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine")
        with self.assertRaisesRegex(ValueError, "image-edge test"):
            call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine", toy_reaches(objects).drop(index=uid(2)))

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
            self.assertEqual(totals["core_complete_changes"], {"served_incomplete_now_complete": 1,
                                                               "served_complete_now_incomplete": 0,
                                                               "now_complete_by_rule_class": {"Islet": 1}})
            self.assertIn("edge of the image", receipt["edge_rule_text"])
            self.assertEqual(set(receipt["inputs"]["ND_1"]), {"inventory_sha256", "objects_sha256", "geometry_sha256",
                                                             "cell_outlines_sha256", "cell_outline_selection",
                                                             "tissue_sha256", "image_field_sha256",
                                                             "image_field_calibration_sha256", "image_edge_cells_sha256",
                                                             "image_field_corrected", "edge_member_cell_added",
                                                             "outline_crosses_inset_added"})
            self.assertEqual([receipt["inputs"]["ND_1"][k] for k in ["image_field_corrected", "edge_member_cell_added",
                                                                     "outline_crosses_inset_added"]], [False, 0, 0])
            self.assertEqual(totals["edge_flags_added"], {"edge_member_cell": 0, "outline_crosses_inset": 0})
            # uid(2) changes completeness only.
            changes = pd.read_csv(out / "object_call_changes.csv")
            self.assertEqual(sorted(changes.object_id), sorted([uid(1), uid(2), uid(3), uid(4), uid(6)]))
            cores = pd.read_parquet(out / "single_cell_cores.parquet")
            self.assertEqual((cores.object_id.tolist(), cores.cell_uuid.tolist()), ([uid(1)], ["c0"]))
            with self.assertRaises(SystemExit):  # the step refuses to write over an earlier call
                main(call_args(Path(tmp), out))

    def test_ring_fill_precedes_area_classification_and_reassociates_unassigned_cells(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            cells, objects = toy_donor()
            geometry = toy_geometry()
            near_cutoff = shapely.box(500, 500, 562, 562.08).difference(shapely.box(510, 510, 512, 511))
            edge_cut = shapely.box(10.6, 600, 40, 630).difference(shapely.box(20, 610, 22, 612))
            geometry.loc[uid(2), "core_wkb"] = near_cutoff.wkb
            geometry.loc[uid(6), "core_wkb"] = edge_cut.wkb
            objects.loc[uid(2), "core_area_um2"] = near_cutoff.area * PITCH**2
            objects.loc[uid(6), "core_area_um2"] = edge_cut.area * PITCH**2
            outline_shapes = {"c13": shapely.box(510, 510, 512, 511)}
            write_inputs(folder, cells=cells, objects=objects, geometry=geometry, outline_shapes=outline_shapes)
            out = folder / "object_call"
            main(call_args(folder, out))

            calls = pd.read_parquet(out / "object_calls.parquet").set_index("object_id")
            self.assertEqual(calls.at[uid(2), "rule_class"], "Islet")
            self.assertAlmostEqual(calls.at[uid(2), "core_area_um2"], 962.24)
            self.assertEqual(calls.at[uid(6), "disposition"], ACQUISITION_EDGE_CUT)
            edits = pd.read_parquet(out / "core_geometry_edits.parquet").set_index("object_id")
            self.assertEqual(list(edits.index), [uid(2)])
            self.assertAlmostEqual(edits.at[uid(2), "added_area_um2"], 0.5)
            audit = pd.read_parquet(out / "core_ring_audit.parquet").set_index("object_id")
            self.assertEqual(audit.at[uid(2), "disposition"], "filled")
            self.assertEqual(audit.at[uid(6), "disposition"], "acquisition_edge_preserved")
            assignments = pd.read_parquet(out / "cell_assignment_changes.parquet")
            self.assertEqual(assignments[["cell_uuid", "final_core_uuid"]].values.tolist(), [["c13", uid(2)]])

    def test_every_object_hole_is_filled_even_where_tissue_has_a_hole(self):
        # Owner, 2026-12-08/09: objects have no holes. A hole the Tissue outline also has is filled too.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            geometry = toy_geometry()
            hole = shapely.box(540, 540, 560, 560)
            geometry.loc[uid(2), "core_wkb"] = shapely.box(500, 500, 600, 600).difference(hole).wkb
            cells, objects = toy_donor()
            objects.loc[uid(2), "core_area_um2"] = (10000 - 400) * PITCH**2
            write_inputs(folder, geometry=geometry, objects=objects)
            (folder / "image-edge/qupath-layers/ND_1.geojson").write_text(json.dumps({
                "type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"name": "Tissue"},
                                                           "geometry": mapping(INSET.difference(hole))}]}))
            out = folder / "object_call"
            main(call_args(folder, out))
            audit = pd.read_parquet(out / "core_ring_audit.parquet").set_index("object_id")
            self.assertEqual(audit.at[uid(2), "disposition"], "filled")
            self.assertEqual(audit.at[uid(2), "protected_area_um2"], 0)
            edits = pd.read_parquet(out / "core_geometry_edits.parquet").set_index("object_id")
            self.assertEqual(interior_rings(shapely.from_wkb(edits.at[uid(2), "candidate_core_wkb"])), 0)
            self.assertAlmostEqual(edits.at[uid(2), "added_area_um2"], 100)
            closures = json.loads((out / "object_calls.json").read_text())["core_closures"]
            self.assertEqual((closures["objects"], closures["rings_removed"]), (1, 1))
            self.assertAlmostEqual(closures["added_area_um2"], 100)

    def test_a_hole_holding_another_objects_core_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            geometry = toy_geometry()
            geometry.loc[uid(2), "core_wkb"] = shapely.box(500, 500, 600, 600).difference(
                shapely.box(530, 530, 570, 570)).wkb
            geometry.loc[uid(3), "core_wkb"] = shapely.box(540, 540, 560, 560).wkb
            cells, objects = toy_donor()
            objects.loc[uid(2), "core_area_um2"] = (10000 - 1600) * PITCH**2
            objects.loc[uid(3), "core_area_um2"] = 400 * PITCH**2
            write_inputs(folder, geometry=geometry, objects=objects)
            with self.assertRaisesRegex(ValueError, "closed hole reaches the core"):
                main(call_args(folder, folder / "object_call"))

    def test_a_single_given_its_cells_outline_keeps_its_own_outline_unclosed(self):
        # uid(1) holds one qualifying cell and other detections, so it takes that cell's outline: its own outline,
        # holed here, is not kept and is not closed.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            geometry = toy_geometry()
            geometry.loc[uid(1), "core_wkb"] = shapely.box(300, 300, 400, 400).difference(
                shapely.box(340, 340, 350, 350)).wkb
            cells, objects = toy_donor()
            objects.loc[uid(1), "core_area_um2"] = (10000 - 100) * PITCH**2
            write_inputs(folder, geometry=geometry, objects=objects)
            out = folder / "object_call"
            main(call_args(folder, out))
            calls = pd.read_parquet(out / "object_calls.parquet").set_index("object_id")
            self.assertEqual(calls.at[uid(1), "outline"], "single_cell")
            edits = pd.read_parquet(out / "core_geometry_edits.parquet")
            self.assertNotIn(uid(1), set(edits.object_id))
            audit = pd.read_parquet(out / "core_ring_audit.parquet").set_index("object_id")
            self.assertEqual(audit.at[uid(1), "disposition"], "single_cell_outline")
            self.assertEqual(json.loads((out / "object_calls.json").read_text())["core_closures"]["objects"], 0)

    def test_a_singles_cell_outline_with_a_hole_is_refused(self):
        # A Single's outline is its cell's segmentation, which the object call does not change.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            cells, _ = toy_donor()
            holed = shapely.box(320, 320, 330, 330).difference(shapely.box(324, 324, 326, 326))
            write_inputs(folder, outline_shapes={"c0": holed})
            with self.assertRaisesRegex(ValueError, "cell outline (contains an interior ring|has a hole)"):
                main(call_args(folder, folder / "object_call"))

    def test_a_single_needs_its_cells_outline_as_one_polygon(self):
        cells, _ = toy_donor()
        for shape, message in [(None, "no exported outline"), (shapely.MultiPolygon([shapely.box(0, 0, 1, 1), shapely.box(3, 3, 4, 4)]), "one valid polygon")]:
            with self.subTest(message=message), tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp)
                write_inputs(folder, outline_cells=cells.drop(index="c0") if shape is None else cells, shape=shape)
                with self.assertRaisesRegex(ValueError, message):
                    main(call_args(folder, folder / "object_call"))

    def test_the_owners_rule_needs_the_geometry_and_the_image_field(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder)
            args = call_args(folder, folder / "object_call")
            for flag in ["--geometry", "--image-edge"]:
                with self.subTest(flag=flag), self.assertRaises(SystemExit):
                    i = args.index(flag)
                    main(args[:i] + args[i + 2:])


class ImageEdgeTest(unittest.TestCase):
    """Owner, 2026-12-08: the edge rule refers to the edge of the image."""

    def test_an_outline_within_one_native_pixel_of_the_inset_reaches_the_edge(self):
        limit = image_edge.reach_limit(FIELD, PITCH, PITCH)
        boxes = [shapely.box(9.5, 400, 40, 430),   # crosses the inset
                 shapely.box(10.6, 400, 40, 430),  # inside the inset, within one pixel of it
                 shapely.box(11.2, 400, 40, 430),  # beyond one pixel
                 shapely.box(400, 988.6, 430, 989.6)]  # within one pixel of the inset at the far side
        self.assertEqual(image_edge.reaches_image_edge(boxes, limit).tolist(), [True, True, False, True])

    def test_the_tolerance_is_one_native_pixel_of_the_finer_axis(self):
        # At 0.5 by 0.25 µm per pixel the inset lies 10 px in x and 20 px in y inside the field, and the tolerance is
        # 0.25 µm: one pixel in y, half a pixel in x.
        limit = image_edge.reach_limit(FIELD, 0.5, 0.25)
        boxes = [shapely.box(10.4, 400, 40, 430), shapely.box(10.6, 400, 40, 430),
                 shapely.box(400, 20.9, 430, 40), shapely.box(400, 21.1, 430, 40)]
        self.assertEqual(image_edge.reaches_image_edge(boxes, limit).tolist(), [True, False, True, False])

    def test_the_stored_field_is_checked(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_field(folder)
            visible, dx, dy = image_edge.field(folder, "ND_1")
            self.assertTrue(visible.equals(FIELD) and (dx, dy) == (PITCH, PITCH))
            write_field(folder, inset=shapely.box(12, 12, 988, 988))
            with self.assertRaisesRegex(ValueError, "stored inset"):
                image_edge.field(folder, "ND_1")

    def test_an_object_within_one_pixel_of_the_inset_is_cut_though_inside_it(self):
        calls = call()
        self.assertTrue(INSET.covers(shapely.box(*OUTLINES[6])))
        self.assertTrue(calls.at[uid(6), "outline_reaches_image_edge"])
        self.assertEqual(calls.at[uid(6), "disposition"], ACQUISITION_EDGE_CUT)
        self.assertFalse(calls.at[uid(6), "core_complete"])

    def test_an_object_just_beyond_one_pixel_is_counted(self):
        calls = call()
        self.assertFalse(calls.at[uid(4), "outline_reaches_image_edge"])
        self.assertTrue(calls.at[uid(4), "core_complete"])
        self.assertEqual(calls.at[uid(4), "counted_class"], "EndocrineCluster")

    def test_the_classifier_component_does_not_decide(self):
        calls = call()
        self.assertFalse(calls.at[uid(2), "served_core_complete"])
        self.assertTrue(calls.at[uid(2), "core_complete"])
        self.assertEqual((calls.at[uid(2), "counted_class"], calls.at[uid(2), "final_name"]), ("Islet", "Islet_2"))

    def test_a_cell_crossing_the_inset_cuts_its_object(self):
        _, objects = toy_donor()
        objects.loc[uid(4), "corrected_edge_member_cell"] = True
        calls = call(objects=objects)
        self.assertFalse(calls.at[uid(4), "outline_reaches_image_edge"])
        self.assertEqual(calls.at[uid(4), "disposition"], ACQUISITION_EDGE_CUT)
        self.assertEqual((calls.at[uid(4), "final_class"], calls.at[uid(4), "final_name"]), ("EndocrineSingle", "Single_4"))
        self.assertTrue(pd.isna(calls.at[uid(4), "counted_class"]))

    def test_an_object_reaching_the_edge_is_cut_though_served_complete(self):
        calls = call()
        self.assertTrue(calls.at[uid(1), "served_core_complete"])
        geometry = toy_geometry()
        geometry.loc[uid(1), "core_wkb"] = shapely.box(300, 10.5, 400, 100).wkb
        _, objects = toy_donor()
        reaches = pd.Series(image_edge.reaches_image_edge(shapely.from_wkb(geometry.loc[objects.index, "core_wkb"].to_numpy()),
                                                          image_edge.reach_limit(FIELD, PITCH, PITCH)), index=objects.index)
        cells, _ = toy_donor()
        moved = call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine", reaches).set_index("object_id")
        self.assertEqual(moved.at[uid(1), "disposition"], ACQUISITION_EDGE_CUT)
        self.assertEqual(moved.at[uid(1), "outline"], "object")

    def test_the_audits_member_flag_must_match_the_cells_crossing_the_inset(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder, crossing=["c6"])  # an Alpha cell of uid(2), whose flag is not set
            with self.assertRaisesRegex(ValueError, "member-cell flag"):
                main(call_args(folder, folder / "object_call"))

    def test_a_singles_cell_outline_must_lie_inside_the_stored_inset(self):
        # The cell rule tests a cell's own outline against the stored inset, without the outline tolerance: a counted
        # Single's cell outline inside the inset, however close, is accepted; one crossing it is an error.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder, shape=shapely.box(300, 10.5, 308, 18))
            main(call_args(folder, folder / "object_call"))
            cores = pd.read_parquet(folder / "object_call/single_cell_cores.parquet")
            self.assertEqual(cores.object_id.tolist(), [uid(1)])
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder, shape=shapely.box(300, 9.5, 308, 18))
            with self.assertRaisesRegex(ValueError, "cell outline crosses the 5 µm inset"):
                main(call_args(folder, folder / "object_call"))

    def test_a_corrected_field_adds_the_edge_flags_it_implies(self):
        # Cut at y = 595 px, the field no longer holds uid(2) whole: its outline and its Alpha cell c6 cross the new
        # inset, so the Islet is cut by the image edge. uid(3) (no qualifying cell) and uid(6) also cross it.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder, crossing=["c6"], corrected=True)
            main(call_args(folder, folder / "object_call"))
            calls = pd.read_parquet(folder / "object_call/object_calls.parquet").set_index("object_id")
            receipt = json.loads((folder / "object_call/object_calls.json").read_text())
        self.assertEqual(calls.at[uid(2), "disposition"], ACQUISITION_EDGE_CUT)
        self.assertEqual((calls.at[uid(2), "final_class"], calls.at[uid(2), "final_name"]), ("Islet", "Islet_2"))
        self.assertTrue(calls.at[uid(2), "edge_member_cell"] and calls.at[uid(2), "outline_crosses_inset"])
        self.assertFalse(calls.at[uid(2), "served_edge_member_cell"] or calls.at[uid(2), "served_outline_crosses_inset"])
        self.assertEqual(sorted(calls.index[calls.outline_crosses_inset]), sorted([uid(2), uid(3), uid(6)]))
        inputs = receipt["inputs"]["ND_1"]
        self.assertEqual([inputs[k] for k in ["image_field_corrected", "edge_member_cell_added", "outline_crosses_inset_added"]],
                         [True, 1, 3])
        self.assertEqual(receipt["totals"]["edge_flags_added"], {"edge_member_cell": 1, "outline_crosses_inset": 3})

    def test_the_audits_crossing_flag_must_match_the_outlines_on_its_own_field(self):
        _, objects = toy_donor()
        objects.loc[uid(4), "corrected_outline_crosses_inset"] = True  # uid(4) lies inside the inset
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write_inputs(folder, objects=objects)
            with self.assertRaisesRegex(ValueError, "inset-crossing flag"):
                main(call_args(folder, folder / "object_call"))
        with tempfile.TemporaryDirectory() as tmp:  # a corrected field may add a flag but never clear one
            folder = Path(tmp)
            write_inputs(folder, objects=objects, corrected=True)
            with self.assertRaisesRegex(ValueError, "inset-crossing flag"):
                main(call_args(folder, folder / "object_call"))

    def test_an_outline_crossing_the_inset_must_reach_the_edge(self):
        cells, objects = toy_donor()
        crosses = pd.Series(False, index=objects.index)
        crosses[uid(4)] = True  # uid(4) stays 1.2 px inside the inset: a crossing outline that does not reach the edge
        with self.assertRaisesRegex(ValueError, "does not reach the image edge"):
            call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine", toy_reaches(objects), crosses=crosses)

    def test_the_image_edge_cannot_clear_an_audit_flag(self):
        cells, objects = toy_donor()
        objects.loc[uid(4), "corrected_edge_member_cell"] = True
        members = pd.Series(False, index=objects.index)
        with self.assertRaisesRegex(ValueError, "cleared an edge flag"):
            call_donor("ND_1", cells, objects, [uid(5)], LABELS, "qc-endocrine", toy_reaches(objects), members=members)


class GenerationReaderTest(unittest.TestCase):
    """object_calls.py and the census of schema 2, as the generation steps use them under the owner's rule."""

    MODULES = ("roots", "object_calls", "single_object_census", "cell_outlines", "qupath_step",
               "preview_core_geometry", "image_edges")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        run = Path(cls.tmp.name) / "run"
        write_call(run)
        cls.saved_env = {k: os.environ.get(k) for k in ("V33_RUN", "V33_DATA_CHECKOUT", "V33_WORK_CHECKOUT")}
        os.environ.update(V33_RUN=str(run), V33_DATA_CHECKOUT=cls.tmp.name, V33_WORK_CHECKOUT=cls.tmp.name)
        cls.saved_path = list(sys.path)
        sys.path[:0] = [str(GENERATION), str(GENERATION / "ki67_deployment"), str(GENERATION / "qupath")]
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

    def test_preview_recounts_reassociated_cells_before_edge_filtering(self):
        preview = importlib.import_module("preview_core_geometry")
        cells = pd.DataFrame({"qc_typing_eligible": [True, True, False, True],
                              "phenotype": ["Beta cell", "Alpha cell", None, "Macrophage_LGALS3+"]},
                             index=["beta", "alpha", "fails_qc", "macrophage"])
        assigned = {"beta": "core", "fails_qc": "core"}
        moves = {"alpha": "core", "macrophage": "core"}
        outside = pd.Series([False, True, False, False], index=cells.index)
        limit = shapely.box(-10, -10, 100, 100)
        for width, ruled in [(24, "EndocrineCluster"), (25, "Islet")]:
            with self.subTest(width=width):
                shapes = {"core": shapely.box(0, 0, width, 40)}
                row, = preview.preview_calls(shapes, {"core"}, assigned, moves, cells, LABELS, outside, limit, 1, 1)
                self.assertEqual((row["rule_class"], row["qc_endocrine_count"], row["member_count"]), (ruled, 2, 4))
                self.assertTrue(row["member_crosses_inset"])
                self.assertFalse(row["outline_reaches_edge"])

    def test_scoped_cell_export_includes_space_between_screened_merge_sources(self):
        exporter = importlib.import_module("cell_outlines")
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            for name in ("scientific/geometry", "scientific/anatomy_receipts", "lists"):
                (run / name).mkdir(parents=True)
            shapes = [shapely.box(0, 0, 2, 2), shapely.box(3, 0, 5, 2), shapely.box(12, 0, 14, 2)]
            geometry = run / "scientific/geometry/ND_1.parquet"
            pd.DataFrame({"core_wkb": shapely.to_wkb(shapes)}, index=["a", "b", "unmerged"]).to_parquet(geometry)
            sha = exporter.digest(geometry)
            (run / "scientific/anatomy_receipts/ND_1.json").write_text(json.dumps({"geometry_sha256": sha}))
            bounds, _ = exporter.scope("ND_1", run, [["a", "b"]], sha, run)
            boxes = shapely.box(*pd.read_csv(bounds, sep="\t").to_numpy().T)
            self.assertTrue(shapely.union_all(boxes).covers(shapely.box(2.2, 0.5, 2.8, 1.5)))
            self.assertFalse(shapely.union_all(boxes).intersects(shapely.Point(8, 1)))
            (run / "scientific/anatomy_receipts/ND_1.json").unlink()
            source_receipts = run / "scientific/receipts"
            source_receipts.mkdir()
            (source_receipts / "ND_1.json").write_text(json.dumps({
                "donor": "ND_1", "source_geometry_sha256": sha,
            }))
            source_output = run / "source-export"
            (source_output / "lists").mkdir(parents=True)
            exporter.scope("ND_1", run, [], None, source_output)
            with self.assertRaisesRegex(ValueError, "lacks certified geometry"):
                exporter.scope("ND_1", run, [["a", "missing"]], sha, run)

    def test_apply_drops_objects_without_a_qc_endocrine_cell_and_writes_final_classes(self):
        self.assertFalse(self.calls.served())
        self.assertEqual(self.calls.unclassed("ND_1"), [uid(3)])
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

    def test_geometry_and_assignment_deltas_are_bound_to_their_sources(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            cells, objects = toy_donor()
            geometry = toy_geometry()
            core = shapely.box(500, 500, 562, 562.08).difference(shapely.box(510, 510, 512, 511))
            geometry.loc[uid(2), "core_wkb"] = core.wkb
            objects.loc[uid(2), "core_area_um2"] = core.area * PITCH**2
            write_inputs(root, cells=cells, objects=objects, geometry=geometry,
                         outline_shapes={"c13": shapely.box(510, 510, 512, 511)})
            output = root / "object_call"
            main(call_args(root, output))
            source = geometry.copy()
            inventory = pd.read_parquet(root / "inventory/ND_1.parquet")
            cached = [self.calls.receipt, self.calls.calls, self.calls.core_geometry_edits,
                      self.calls.cell_assignment_edits, self.calls._cores]
            with patch.object(self.calls, "CALL", output):
                for function in cached:
                    function.cache_clear()
                try:
                    filled = self.calls.apply_core_geometry("ND_1", source)
                    self.assertAlmostEqual(shapely.from_wkb(filled.at[uid(2), "core_wkb"]).area * PITCH**2,
                                           962.24)
                    assigned = self.calls.apply_cell_assignment_edits("ND_1", inventory)
                    self.assertEqual(assigned.at["c13", "assigned_core_uuid"], uid(2))
                    altered = source.copy()
                    altered.at[uid(2), "core_wkb"] = shapely.box(1, 1, 2, 2).wkb
                    with self.assertRaisesRegex(ValueError, "source core differs"):
                        self.calls.apply_core_geometry("ND_1", altered)
                finally:
                    for function in cached:
                        function.cache_clear()

    def test_completeness_follows_the_image_edge(self):
        self.assertEqual(self.calls.completeness("ND_1").to_dict(),
                         {uid(1): True, uid(2): True, uid(4): True, uid(6): False, uid(7): True})
        self.assertEqual(self.calls.edge_changed("ND_1"), [uid(2)])
        self.assertEqual(self.calls.edge_flags_changed("ND_1"), [])
        self.assertEqual(self.calls.affected_donors(), ["ND_1"])

    def test_apply_writes_the_final_completeness_unless_asked_to_keep_the_served_one(self):
        _, objects = toy_donor()
        table = objects.drop(index=uid(5))[["new_class", "new_name", "corrected_core_complete"]]
        out = self.calls.apply("ND_1", table)
        self.assertEqual(out.corrected_core_complete.to_dict(),
                         {uid(1): True, uid(2): True, uid(4): True, uid(6): False, uid(7): True})
        self.assertEqual(out.corrected_core_complete.dtype, table.corrected_core_complete.dtype)
        kept = self.calls.apply("ND_1", table, completeness=False)
        self.assertFalse(kept.at[uid(2), "corrected_core_complete"])
        table.loc[uid(7), "corrected_core_complete"] = False
        with self.assertRaisesRegex(ValueError, "served corrected_core_complete"):
            self.calls.apply("ND_1", table)

    def test_apply_writes_the_edge_flags_of_the_run(self):
        _, objects = toy_donor()
        columns = ["new_class", "new_name", "corrected_edge_member_cell", "corrected_outline_crosses_inset"]
        table = objects.drop(index=uid(5))[columns]
        out = self.calls.apply("ND_1", table)
        self.assertFalse(out.corrected_edge_member_cell.any() or out.corrected_outline_crosses_inset.any())
        table.loc[uid(2), "corrected_outline_crosses_inset"] = True
        with self.assertRaisesRegex(ValueError, "served corrected_outline_crosses_inset"):
            self.calls.apply("ND_1", table)

    def test_a_cell_inside_an_edge_cut_islet_or_cluster_has_no_served_depth(self):
        # uid(6), a Cluster, is cut by the image edge: its cells have no distance to the Islets and Clusters.
        parents = pd.Series([uid(6), uid(2), None, uid(7)], index=["a", "b", "c", "d"])
        large, islet = self.calls.unmeasured_depths("ND_1", parents)
        self.assertEqual((large.tolist(), islet.tolist()), ([True, False, False, False], [False] * 4))
        ledger = self.calls.donor("ND_1").copy()
        ledger.loc[uid(6), "final_class"] = "Islet"
        with patch.object(self.calls, "donor", return_value=ledger):
            large, islet = self.calls.unmeasured_depths("ND_1", parents)
        self.assertEqual((large.tolist(), islet.tolist()), ([True, False, False, False], [True, False, False, False]))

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
            ("x1", a, "Beta cell", "Endocrine", True, True), ("y1", b, "Delta cell", "Endocrine", True, True)]
        held = pd.Series([r[1] for r in rows]).value_counts()
        objects = pd.DataFrame({"new_class": ["EndocrineSingle", "EndocrineSingle", "Islet"],
                                "new_name": ["Single_10", "Single_6", "Islet_2"],
                                "physical_core": [sum(r[5] for r in rows if r[1] == a), sum(r[5] for r in rows if r[1] == b), 2],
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
        # An object reaching the image edge is not counted: every counted Single's cell passes the edge inset.
        self.assertEqual((summary["singles_endocrine_cell_edge_eligible"],
                          summary["singles_endocrine_cell_edge_excluded"]), (2, 0))

    def test_census_refuses_a_counted_single_whose_cell_lies_within_the_edge_inset(self):
        rows = [("x1", uid(1), "Beta cell", "Endocrine", True, True), ("y1", uid(7), "Delta cell", "Endocrine", True, False)]
        with self.assertRaisesRegex(ValueError, "within the 5 µm edge inset"):
            self.census.summarize(self.census.classify(*self.single_tables(rows=rows)))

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
