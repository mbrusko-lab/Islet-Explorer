"""Tests for generation-scoped geometry screening and QuPath ROI output paths."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import shapely

ROOT = Path(__file__).resolve().parents[2]
GENERATION = ROOT / "scripts" / "uniform" / "v33" / "generation"
QU_PATH = GENERATION / "qupath"
sys.path[:0] = [str(QU_PATH), str(GENERATION), str(GENERATION.parent)]

_environment = tempfile.TemporaryDirectory(prefix="v33-interface-run-")
os.environ.setdefault("V33_RUN", _environment.name)
os.environ.setdefault("V33_DATA_CHECKOUT", str(ROOT))
os.environ.setdefault("V33_WORK_CHECKOUT", str(ROOT))

import cell_outlines  # noqa: E402
import preview_core_geometry  # noqa: E402
import review_object_neighbors  # noqa: E402
import qupath_step  # noqa: E402


class SourceGeometryBinding(unittest.TestCase):
    def test_source_geometry_accepts_per_object_served_or_candidate_classes(self):
        donor = pd.DataFrame({
            "served_class": ["EndocrineCluster", "EndocrineSingle"],
            "final_class": ["EndocrineSingle", "EndocrineCluster"],
        }, index=["changed-by-fill", "changed-by-call"])
        geometry = pd.DataFrame({
            "new_class": ["EndocrineCluster", "EndocrineCluster"],
        }, index=donor.index)

        self.assertTrue(cell_outlines.object_calls.source_geometry_matches_call(geometry, donor))

        geometry.loc["changed-by-fill", "new_class"] = "Islet"
        self.assertFalse(cell_outlines.object_calls.source_geometry_matches_call(geometry, donor))
        self.assertFalse(cell_outlines.object_calls.source_geometry_matches_call(geometry.iloc[:1], donor))


class CellOutlineOutput(unittest.TestCase):
    def test_export_writes_all_roi_artifacts_to_requested_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            inventory = root / "inventory"
            inventory.mkdir()
            cells = pd.DataFrame({
                "assigned_core_uuid": ["object-a", "object-a"],
                "qc_typing_eligible": [True, True],
                "phenotype": ["Beta cell", "Acinar cell"],
            }, index=["cell-a", "cell-b"])
            cells.to_parquet(inventory / "ND_1.parquet")
            project = root / "project"
            hierarchy = project / "data" / "7" / "data.qpdata"
            hierarchy.parent.mkdir(parents=True)
            hierarchy.write_bytes(b"certified hierarchy")
            output = root / "custom-export"
            (output / "lists").mkdir(parents=True)
            (output / "raw").mkdir()

            def export_rois(_script, _tag, arguments, _result):
                _, _, _, raw, _, _ = arguments
                shape = shapely.box(1, 2, 5, 6)
                pd.DataFrame({
                    "cell_uuid": ["cell-a"],
                    "cell_wkb_hex": [shape.wkb_hex],
                    "area_px": [shape.area],
                }).to_csv(raw, sep="\t", index=False)

            task = ("ND_1", inventory, ["Beta cell", "Alpha cell", "Delta cell",
                                        "CHGA+ hormone-negative"], 7,
                    cell_outlines.digest(hierarchy), None, [], None, output)
            with patch.object(cell_outlines, "PROJECT", project), \
                    patch.object(cell_outlines, "qupath", side_effect=export_rois):
                tag, receipt = cell_outlines.export(task)

            self.assertEqual(tag, "ND_1")
            self.assertEqual(receipt["cells"], 1)
            self.assertTrue((output / "lists" / "ND_1.tsv.gz").is_file())
            self.assertTrue((output / "raw" / "ND_1.tsv.gz").is_file())
            self.assertTrue((output / "ND_1.parquet").is_file())
            self.assertFalse((cell_outlines.OUT / "ND_1.parquet").exists())


class GeometryPreviewOutput(unittest.TestCase):
    def test_preview_ring_census_keeps_geometry_and_disposition(self):
        uid = "edge-object"
        geometry = shapely.box(0, 0, 10, 10).difference(shapely.box(2, 2, 4, 4))
        frame = pd.DataFrame({"new_class": ["Islet"]}, index=[uid])
        calls = pd.DataFrame({
            "final_class": ["Islet"],
            "counted_class": [None],
            "disposition": ["acquisition_edge_cut"],
        }, index=[uid])
        rows = preview_core_geometry.ring_census({uid: geometry}, frame, calls, 2, 3)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["area_um2"], 24)
        self.assertEqual(rows[0]["disposition"], "acquisition_edge_cut")
        self.assertTrue(shapely.from_wkb(rows[0]["ring_wkb"]).equals(shapely.box(2, 2, 4, 4)))

    def test_merge_rechecks_all_active_cores_after_protection_changes(self):
        cores = {
            "object-a": shapely.box(0, 0, 10, 10),
            "object-b": shapely.box(20, 0, 30, 10),
            "object-c": shapely.box(50, 0, 60, 10),
        }
        cells = pd.DataFrame({
            "cell_uuid": ["distant-cell"],
            "cell_wkb": [shapely.box(80, 80, 81, 81).wkb],
        })
        calls = []
        added = False

        def count_geometry_pass(outline, *_args):
            calls.append(outline)
            return outline, []

        def add_link_on_first_pass(outline, _allowed):
            nonlocal added
            if not added and outline.equals(cores["object-a"]):
                added = True
                return shapely.box(8, 3, 15, 7), shapely.GeometryCollection()
            return shapely.GeometryCollection(), shapely.GeometryCollection()

        with patch.object(preview_core_geometry, "ring_additions", side_effect=add_link_on_first_pass), \
                patch.object(preview_core_geometry, "limit_invaginations", side_effect=count_geometry_pass):
            result = preview_core_geometry.propose(
                cores, set(cores), set(), shapely.box(-100, -100, 100, 100),
                1, 1, cells, shapely.box(-100, -100, 100, 100),
            )
        self.assertEqual(len(calls), 5)
        self.assertEqual(result[1]["object-a"], ("object-a", "object-b"))

    def test_in_run_preview_requires_exact_proposal_directory_and_binds_source_run(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "generation8"
            run.mkdir()
            outlines = root / "cell-outlines"
            outlines.mkdir()
            (outlines / "cell_outlines.json").write_text(json.dumps({"donors": {"ND_1": {}}}))
            source_run = root / "generation7"
            with patch.object(preview_core_geometry.roots, "RUN", run), \
                    patch.object(preview_core_geometry.object_calls, "calls",
                                  return_value=pd.DataFrame({"donor": ["ND_1"]})), \
                    patch.object(preview_core_geometry, "donor_preview",
                                 return_value={"output_sha256": {}}), \
                    patch.object(preview_core_geometry.object_calls, "receipt_sha256", return_value="calls"), \
                    patch.object(preview_core_geometry.image_edges, "record_sha256", return_value="edges"):
                with self.assertRaises(SystemExit):
                    preview_core_geometry.main([
                        "--cell-outlines", str(outlines), "--out", str(run / "other"), "--donor", "ND_1",
                    ])
                preview_core_geometry.main([
                    "--cell-outlines", str(outlines), "--out", str(run / "geometry-proposal"),
                    "--source-run", str(source_run), "--in-run", "--donor", "ND_1",
                ])
            receipt = json.loads((run / "geometry-proposal" / "receipt.json").read_text())
            self.assertEqual(receipt["source_run"], str(source_run.resolve()))
            self.assertEqual(receipt["scope"], "geometry_preview_only")


class NeighborScreenOutput(unittest.TestCase):
    def test_in_run_screen_reads_the_explicit_geometry_run(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "generation8"
            source_run = root / "generation7"
            geometry_dir = source_run / "scientific" / "geometry"
            receipt_dir = source_run / "scientific" / "anatomy_receipts"
            geometry_dir.mkdir(parents=True)
            receipt_dir.mkdir(parents=True)
            shapes = [shapely.box(10, 10, 20, 20), shapely.box(24, 10, 34, 20),
                      shapely.box(20, 10, 22, 20)]
            geometry = pd.DataFrame({
                "core_wkb": shapely.to_wkb(shapes),
                "new_class": ["Islet", "EndocrineSingle", "EndocrineCluster"],
            }, index=["object-a", "object-b", "unclassed"])
            geometry_path = geometry_dir / "ND_1.parquet"
            geometry.to_parquet(geometry_path)
            checksum = review_object_neighbors.object_calls.sha(geometry_path)
            receipt_dir = source_run / "scientific" / "receipts"
            receipt_dir.mkdir()
            (receipt_dir / "ND_1.json").write_text(json.dumps({
                "donor": "ND_1", "source_geometry_sha256": checksum,
            }))
            calls = pd.DataFrame({
                "donor": ["ND_1"] * 3,
                "final_class": ["Islet", "EndocrineSingle", None],
                "served_class": ["Islet", "EndocrineSingle", "EndocrineCluster"],
                "counted_class": ["Islet", "EndocrineSingle", None],
                "disposition": ["classified", "classified", "no_qc_endocrine_cell"],
                "final_name": ["Islet_1", "Single_1", "Cluster_2"],
            }, index=["object-a", "object-b", "unclassed"])
            run.mkdir()
            with patch.object(review_object_neighbors.roots, "RUN", run), \
                    patch.object(review_object_neighbors.object_calls, "calls", return_value=calls), \
                    patch.object(review_object_neighbors.object_calls, "receipt_sha256", return_value="calls"), \
                    patch.object(review_object_neighbors.image_edges, "record_sha256", return_value="edges"), \
                    patch.object(review_object_neighbors.image_edges, "fields", return_value=(None, None, 1, 1)), \
                    patch.object(review_object_neighbors.image_edges, "tissue",
                                 return_value=shapely.box(0, 0, 100, 100)):
                review_object_neighbors.main([
                    "--out", str(run / "geometry-screen"), "--geometry-run", str(source_run),
                ])
            receipt = json.loads((run / "geometry-screen" / "receipt.json").read_text())
            self.assertEqual(receipt["geometry_run"], str(source_run.resolve()))
            self.assertEqual(receipt["donors"]["ND_1"]["merge_links"], 1)
            crosswalk = pd.read_csv(run / "geometry-screen" / "merge_crosswalk_preview.csv")
            self.assertEqual(set(crosswalk.source_uuid), {"object-a", "object-b"})
            excluded = pd.read_csv(run / "geometry-screen" / "excluded_neighbors.csv")
            self.assertIn("unclassed", set(excluded["first"]) | set(excluded["second"]))

            post_call_source = root / "generation7-post-call"
            (post_call_source / "scientific" / "geometry").mkdir(parents=True)
            (post_call_source / "scientific" / "anatomy_receipts").mkdir(parents=True)
            post_geometry = geometry.iloc[:2]
            post_path = post_call_source / "scientific" / "geometry" / "ND_1.parquet"
            post_geometry.to_parquet(post_path)
            post_sha = review_object_neighbors.object_calls.sha(post_path)
            (post_call_source / "scientific" / "anatomy_receipts" / "ND_1.json").write_text(
                json.dumps({"geometry_sha256": post_sha}))
            post_run = root / "generation8-post-call"
            post_run.mkdir()
            with patch.object(review_object_neighbors.roots, "RUN", post_run), \
                    patch.object(review_object_neighbors.object_calls, "calls", return_value=calls), \
                    patch.object(review_object_neighbors.object_calls, "receipt_sha256", return_value="calls"), \
                    patch.object(review_object_neighbors.image_edges, "record_sha256", return_value="edges"), \
                    patch.object(review_object_neighbors.image_edges, "fields", return_value=(None, None, 1, 1)), \
                    patch.object(review_object_neighbors.image_edges, "tissue",
                                 return_value=shapely.box(0, 0, 100, 100)):
                review_object_neighbors.main([
                    "--out", str(post_run / "geometry-screen"), "--geometry-run", str(post_call_source),
                ])
            post_receipt = json.loads((post_run / "geometry-screen" / "receipt.json").read_text())
            self.assertEqual(post_receipt["donors"]["ND_1"]["merge_links"], 1)


class QuPathStageComparison(unittest.TestCase):
    def projects(self, root):
        reference = root / "staged-project"
        owner = root / "owner-project"
        for project, payload in ((reference, b"certified serialization"), (owner, b"owner serialization")):
            hierarchy = project / "data" / "7" / "data.qpdata"
            hierarchy.parent.mkdir(parents=True)
            hierarchy.write_bytes(payload)
            descriptor = {
                "images": [{
                    "imageName": "ND_1",
                    "randomizedName": project.name,
                    "serverBuilder": {"metadata": {"channels": [{"color": "different display color"}]}},
                }],
            }
            (project / "project.qpproj").write_text(json.dumps(descriptor))
        certificate = root / "verified.json"
        reference_hierarchy = reference / "data" / "7" / "data.qpdata"
        certificate.write_text(json.dumps({
            "project_descriptor_sha256": qupath_step.digest(reference / "project.qpproj"),
            "donors": [{
                "donor": "ND_1",
                "entry_id": "7",
                "hierarchy_sha256": qupath_step.digest(reference_hierarchy),
            }],
        }))
        return reference, owner, certificate

    def test_reserialization_is_accepted_only_after_equal_content_proof(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference, owner, certificate = self.projects(root)
            receipts = root / "receipts"
            receipts.mkdir()

            def compare(_script, tag, args, receipt):
                receipt.write_text(json.dumps({
                    "schema": "v33.qupath-hierarchy-content/1",
                    "donor": tag,
                    "equal": True,
                    "certified": {"sha256": "content", "objects": 1},
                    "saved": {"sha256": "content", "objects": 1},
                }))

            with patch.object(qupath_step, "RECEIPTS", receipts), \
                    patch.object(qupath_step, "acquisitions", return_value={"ND_1": {"entry_id": "7"}}), \
                    patch.object(qupath_step, "qupath", side_effect=compare):
                result = qupath_step.compare_owner_project(owner, certificate)
            self.assertEqual(result["donors"]["ND_1"]["method"], "hierarchy_content")
            self.assertEqual((reference / "data/7/data.qpdata").read_bytes(), b"certified serialization")
            self.assertEqual((owner / "data/7/data.qpdata").read_bytes(), b"owner serialization")

    def test_content_difference_and_concurrent_write_are_rejected(self):
        for concurrent in (False, True):
            with self.subTest(concurrent=concurrent), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                _, owner, certificate = self.projects(root)
                receipts = root / "receipts"
                receipts.mkdir()

                def compare(_script, tag, args, receipt):
                    if concurrent:
                        (owner / "data/7/data.qpdata").write_bytes(b"concurrent owner write")
                    digest = "same" if concurrent else "different"
                    receipt.write_text(json.dumps({
                        "schema": "v33.qupath-hierarchy-content/1",
                        "donor": tag,
                        "equal": concurrent,
                        "certified": {"sha256": "same", "objects": 1},
                        "saved": {"sha256": digest, "objects": 1},
                    }))

                with patch.object(qupath_step, "RECEIPTS", receipts), \
                        patch.object(qupath_step, "acquisitions", return_value={"ND_1": {"entry_id": "7"}}), \
                        patch.object(qupath_step, "qupath", side_effect=compare):
                    with self.assertRaisesRegex(ValueError, "content changes|changed while it was read"):
                        qupath_step.compare_owner_project(owner, certificate)


if __name__ == "__main__":
    unittest.main()
