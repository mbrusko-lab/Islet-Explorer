"""Materialize only the geometry, membership and parent deltas for the twelve UUID retirements and the object call.

The object call (object_calls.py) adds three kinds of change. An object without a qualifying cell leaves the tables
like a retired cluster. A kept object whose class changes is renamed, and gains or loses its peri band when it
becomes or stops being an Islet or Cluster; the bands of the Islets and Clusters near it are rebuilt. A Single whose
outline held other cells takes the whole-cell outline of its one qualifying cell: the other cells leave its core and
are released into the bands they lie in, like the cells of a removed Islet or Cluster. Under the served rule the call
changes nothing, and the tables and receipt are those of December 4.

The run's image edge (image_edges.py) adds a fourth. On an image whose field it corrects, the cells outside the
corrected 5 µm inset lose their edge-adjusted eligibilities in every membership (refresh), and every band that reached
past the corrected analysis Tissue is rebuilt within it, with its memberships.
"""
import hashlib
import json
import multiprocessing
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True

import pandas as pd
import pyarrow
import shapely
from shapely.geometry import shape

import roots
HERE = roots.RUN / "spatial_delta"
RUN = HERE.parent
REPO = roots.DATA_CHECKOUT
HELPERS = roots.CODE / "halo_review/build_halo_science.py"
sys.path.insert(0, str(HELPERS.parent))
from build_halo_science import current_members, new_bands
sys.path.insert(0, str(roots.CODE / "recompute/preflight"))
from benchmark_geometry import SCIENCE, canonical_digest, digest_file, paths
import image_edges
import object_calls

PARENT = ["assigned_core_uuid", "native_parent_kind", "display_parent", "display_name", "display_region"]
ID = ["donor", "endocrine_object_uuid", "cell_uuid", "region"]
MEMBER_STATE = ["core_complete", "edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]
SINGLE = "EndocrineSingle"


def read(path, cols=None):
    return pd.read_parquet(path, columns=cols, use_threads=False)


def sha_bytes(blob):
    return hashlib.sha256(blob).hexdigest()


def make_donor(task):
    tag, retired, benchmark = task
    start = time.monotonic()
    pyarrow.set_cpu_count(1)
    pyarrow.set_io_thread_count(1)
    src = paths(tag)
    old = read(src["geometry"])
    # The cells' edge-adjusted eligibilities under the run's image edge, in the cell table and every membership.
    spatial = image_edges.refresh(read(src["cells"], PARENT + ["x_um", "y_um", *MEMBER_STATE[1:]]), tag)
    original_parents = spatial[PARENT].copy()
    spatial = object_calls.apply_cell_assignment_edits(tag, spatial)
    members = image_edges.refresh(read(src["members"]), tag, "cell_uuid")
    objects_path = SCIENCE / "objects" / f"{tag}.parquet"
    # The delta keeps the baseline completeness: a membership that stays keeps its state here, and the anatomy step
    # gives every membership its object's final completeness (the image-edge rule, object_calls.completeness).
    objects = object_calls.apply(tag, read(objects_path, ["new_name", "new_class", "core_area_um2",
                                                          "corrected_core_complete"]).drop(index=retired),
                                 completeness=False)
    no_endocrine, reclassed = object_calls.unclassed(tag), object_calls.changed(tag)
    dead = [*retired, *no_endocrine]
    cal = json.loads(image_edges.path(tag, "fields", ".json").read_text())
    tissue = image_edges.tissue(tag)
    loaded = time.monotonic()
    assert old.index.is_unique and spatial.index.is_unique
    assert old.loc[retired].new_class.eq("EndocrineCluster").all()
    geo = object_calls.apply_core_geometry(tag, old.drop(index=dead).copy())
    geo["new_class"] = objects.new_class.reindex(geo.index)
    geo["new_name"] = objects.new_name.reindex(geo.index)
    objects["core_area_um2"] = geo.core_area_um2.reindex(objects.index)
    ring_changed = set(object_calls.geometry_changed(tag))
    all_intra = pd.Series(shapely.from_wkb(old.core_wkb.to_numpy()), index=old.index)
    # A reshaped Single's core is its one cell's whole-cell outline. The outline lies inside the former core up to
    # the native coordinate grid, except where the cell rings another detection that was the former core; there it
    # surrounds it. Either way it meets the former core.
    cores = object_calls.single_cell_cores(tag)
    if len(cores):
        assert objects.loc[cores.index, "new_class"].eq(SINGLE).all()
        geo.loc[cores.index, "core_wkb"] = cores.core_wkb
        new_cores = pd.Series(shapely.from_wkb(cores.core_wkb.to_numpy()), index=cores.index)
        assert all(all_intra[uid].distance(new_cores[uid]) <= 0.05 for uid in cores.index), tag
    intra = pd.Series(shapely.from_wkb(geo.core_wkb.to_numpy()), index=geo.index)
    before_owners = set(old.index[old.new_class.ne(SINGLE)])
    owners = set(objects.index[objects.new_class.ne(SINGLE)])
    # On an image whose field the run corrects, the analysis Tissue ends at the corrected inset: every band of a kept
    # Islet or Cluster that reached past it is rebuilt within it.
    clipped = set()
    if tag in image_edges.corrected():
        audit = json.loads(src["coverage"].read_text())["features"]
        removed = next(shape(x["geometry"]) for x in audit if x["properties"]["name"] == "Tissue").difference(tissue)
        for uid in sorted(before_owners & owners):
            band = shapely.from_wkb(old.at[uid, "core_plus_peri_wkb"]).difference(all_intra[uid])
            if band.intersection(removed).area > 1e-6:
                clipped.add(uid)
    # updated holds the current core of each reclassed object: its former core, or a reshaped Single's cell outline.
    updated = (set(reclassed) | ring_changed | set(cores.index)) & set(intra.index)
    peri, _ = new_bands(objects, intra, all_intra, {uid: intra[uid] for uid in updated}, set(dead) & before_owners,
                        geo, cal["x_um_per_pixel"], tissue, before_owners, clipped)
    assert clipped <= set(peri)
    assert geo.core_plus_peri_wkb.notna().eq(geo.index.isin(owners)).all()
    built = time.monotonic()

    # Cells of a removed Islet or Cluster are released into the bands around it. Cells of a removed Single may
    # already be peri cells of a band, which current_members keeps, so they are reviewed but not released.
    edits = object_calls.assignment_changes(tag)
    review_releases = set(edits.loc[edits.final_core_uuid.isna(), "cell_uuid"])
    detached = set(spatial.index[spatial.assigned_core_uuid.isin(set(dead) & before_owners)])
    detached |= {cell for cell in review_releases if original_parents.at[cell, "assigned_core_uuid"] in before_owners}
    spatial.loc[spatial.assigned_core_uuid.isin(dead), "assigned_core_uuid"] = None
    # The cells a reshaped Single no longer holds leave its core and are released into the bands they lie in.
    # A cell of a former Islet or Cluster lay in no band and is released; a cell of a former Single may already be a
    # peri cell of a band, which current_members keeps.
    released = object_calls.released_cells(tag, spatial.assigned_core_uuid)
    from_owner = original_parents.loc[released, "assigned_core_uuid"].isin(before_owners).to_numpy()
    spatial.loc[released, "assigned_core_uuid"] = None
    detached |= set(released[from_owner])
    prior = members.loc[~(members.region.eq("core") & members.cell_uuid.isin(set(released) | review_releases))]
    assignment_targets = set(edits.final_core_uuid.dropna().astype(str))
    reviewed = set(reclassed) | (set(dead) - before_owners) | set(cores.index) | ring_changed | assignment_targets
    revised, _ = current_members(tag, prior, spatial, objects, intra, geo, peri, spatial[["x_um", "y_um"]],
                                 set(dead), set(), detached, reviewed)
    assert not spatial.assigned_core_uuid.isin(dead).any() and not spatial.display_parent.isin(dead).any()
    changed = original_parents.fillna("").ne(spatial[PARENT].fillna("")).any(axis=1)
    parents = pd.concat([original_parents.loc[changed].add_prefix("previous_"),
                         spatial.loc[changed, PARENT].add_prefix("final_")], axis=1)
    parents.index.name = "cell_uuid"
    parents = parents.reset_index().assign(donor=tag)
    assert detached <= set(parents.cell_uuid)
    rebuilt = time.monotonic()

    before_index = members.set_index(ID).sort_index()
    after_index = revised.set_index(ID).sort_index()
    assert before_index.index.is_unique and after_index.index.is_unique
    common = before_index.index.intersection(after_index.index)
    pd.testing.assert_frame_equal(before_index.loc[common, MEMBER_STATE], after_index.loc[common, MEMBER_STATE])
    drop = before_index.loc[before_index.index.difference(after_index.index)].reset_index().assign(action="remove")
    add = after_index.loc[after_index.index.difference(before_index.index)].reset_index().assign(action="add")
    # A membership is removed only with its object, with a rebuilt or removed band, or when its cell's core became
    # an Islet or Cluster (a cell in such a core is no other object's peri cell).
    promoted = set(spatial.index[spatial.assigned_core_uuid.isin((set(reclassed) | assignment_targets) & owners)])
    removable = drop.endocrine_object_uuid.isin(dead) | drop.region.eq("peri") & (
        drop.endocrine_object_uuid.isin(set(peri)) | ~drop.endocrine_object_uuid.isin(owners) | drop.cell_uuid.isin(promoted))
    removable |= drop.region.eq("core") & drop.cell_uuid.isin(released) & drop.endocrine_object_uuid.isin(cores.index)
    removable |= drop.region.eq("core") & drop.cell_uuid.isin(edits.cell_uuid)
    assert removable.all(), drop.loc[~removable].head()
    if object_calls.served():
        assert drop.endocrine_object_uuid.isin(retired).all()
    difference = pd.concat([drop, add], ignore_index=True).rename(columns={"region": "source_region_key"})
    difference["region"] = difference.source_region_key.map({"core": "intra", "peri": "peri"})
    assert difference.region.notna().all()

    # The preflight benchmark covers the twelve retirements only.
    checked = {obj["uuid"]: obj for obj in benchmark["donor_results_by_tag"][tag]["retained_neighbors"]} if object_calls.served() else {}
    if object_calls.served():
        assert set(peri) == set(checked)
    boundaries = []
    for uid, band in sorted(peri.items()):
        full = geo.at[uid, "core_plus_peri_wkb"]
        intra_wkb = geo.at[uid, "core_wkb"]
        old_full = old.at[uid, "core_plus_peri_wkb"]
        gained = uid not in before_owners
        assert gained == pd.isna(old_full)
        old_peri = None if gained else shapely.from_wkb(old_full).difference(intra[uid])
        if uid in checked:
            row = checked[uid]
            assert sha_bytes(shapely.normalize(band).wkb) == row["new_peri_shape_sha256"]
            exact = revised.loc[revised.region.eq("peri") & revised.endocrine_object_uuid.eq(uid)]
            assert canonical_digest(sorted(exact.cell_uuid)) == row["member_sha256"]
            assert canonical_digest(sorted(exact.loc[exact.edge_adjusted_physical_eligible, "cell_uuid"])) == row["eligible_member_sha256"]
        assert shapely.from_wkb(full).equals(intra[uid].union(band))
        square = cal["x_um_per_pixel"] * cal["y_um_per_pixel"]
        boundaries.append(dict(donor=tag, object_uuid=uid, object_name=geo.at[uid, "new_name"],
                               object_class=geo.at[uid, "new_class"], coordinate_unit="level-0 image pixels",
                               pixel_width_um=cal["x_um_per_pixel"], pixel_height_um=cal["y_um_per_pixel"],
                               previous_intra_plus_peri_sha256=None if gained else sha_bytes(old_full), intra_sha256=sha_bytes(intra_wkb),
                               peri_wkb=band.wkb, peri_sha256=sha_bytes(band.wkb), intra_plus_peri_wkb=full,
                               intra_plus_peri_sha256=sha_bytes(full), previous_peri_um2=float("nan") if gained else old_peri.area * square,
                               final_peri_um2=band.area * square))
    timing = {"input_seconds": loaded-start, "geometry_seconds": built-loaded, "membership_parent_seconds": rebuilt-built,
              "delta_validation_seconds": time.monotonic()-rebuilt}
    return boundaries, difference, parents, timing, digest_file(objects_path), sorted(clipped)


def replay(files, retired, changes):
    totals = {"all_objects": 0, "islets": 0, "clusters": 0, "singles": 0, "cell_outlines": 0,
              "islets_and_clusters": 0, "eligible_intra_memberships_islets_clusters": 0,
              "eligible_peri_memberships_islets_clusters": 0, "all_memberships_including_singles": 0}
    by_donor = {}
    for file in files:
        tag = file.stem
        dead = [*retired.loc[retired.donor.eq(tag), "object_uuid"], *object_calls.unclassed(tag)]
        old = image_edges.refresh(read(file), tag, "cell_uuid").set_index(ID).sort_index()
        objects = read(SCIENCE / "geometry" / file.name, ["new_class"]).drop(index=dead)
        objects["new_class"] = object_calls.donor(tag).final_class.reindex(objects.index).astype(object)
        assert objects.new_class.notna().all()
        local = changes.loc[changes.donor.eq(tag)].drop(columns="region").rename(columns={"source_region_key": "region"}).set_index(ID)
        minus = local.loc[local.action.eq("remove"), MEMBER_STATE].sort_index()
        plus = local.loc[local.action.eq("add"), MEMBER_STATE].sort_index()
        assert minus.index.isin(old.index).all() and not plus.index.isin(old.index).any()
        pd.testing.assert_frame_equal(old.loc[minus.index, MEMBER_STATE], minus, check_index_type=False)
        active = pd.concat([old.drop(index=minus.index), plus])
        uids = active.index.get_level_values("endocrine_object_uuid")
        regions = active.index.get_level_values("region")
        assert active.index.is_unique and uids.isin(objects.index).all()
        assert not uids.isin(dead).any()
        large = uids.isin(objects.index[objects.new_class.ne("EndocrineSingle")]) & active.edge_adjusted_physical_eligible
        counts = objects.new_class.value_counts()
        current = dict(all_objects=len(objects), islets=int(counts.get("Islet", 0)), clusters=int(counts.get("EndocrineCluster", 0)),
                       singles=int(counts.get("EndocrineSingle", 0)), cell_outlines=pyarrow.parquet.ParquetFile(SCIENCE / "spatial_cells" / file.name).metadata.num_rows,
                       islets_and_clusters=int(objects.new_class.ne("EndocrineSingle").sum()),
                       eligible_intra_memberships_islets_clusters=int((large & (regions=="core")).sum()),
                       eligible_peri_memberships_islets_clusters=int((large & (regions=="peri")).sum()),
                       all_memberships_including_singles=len(active))
        by_donor[tag] = current
        for key in totals:
            totals[key] += current[key]
    return totals, by_donor


def main():
    start = time.monotonic()
    gate_path = RUN / "recompute_input.json"
    roster_path = RUN / "retired_clusters.csv"
    benchmark_path = RUN / "preflight/geometry-benchmark.json"
    gate = json.loads(gate_path.read_text())
    benchmark = json.loads(benchmark_path.read_text())
    assert digest_file(roster_path) == gate["retired_clusters_csv_sha256"]
    assert digest_file(SCIENCE / "READY.json") == gate["baseline_sha256"]["science"]
    retired = pd.read_csv(roster_path)
    assert len(retired) == 12 and retired.object_uuid.is_unique and retired.donor.nunique() == 8
    source_hashes = benchmark["source_manifest"]
    for tag, sources in source_hashes.items():
        for role, path in paths(tag).items():
            assert digest_file(path) == sources[role]["sha256"], f"Source file changed: {path}"
    # The run's image edge is the audit's field, which the benchmark measured, except on the images it corrects.
    for tag in source_hashes:
        for role, (folder, suffix) in {"coverage": ("qupath-layers", ".geojson"), "calibration": ("fields", ".json")}.items():
            image_edges.path(tag, folder, suffix)
            assert image_edges.record()["files"][f"{folder}/{tag}{suffix}"]["audit_sha256"] == source_hashes[tag][role]["sha256"]
    expected = {"donor_results_by_tag": {r["donor"]: r for r in benchmark["donor_results"]}}
    donors = sorted(set(retired.donor) | set(object_calls.affected_donors()) | set(image_edges.corrected()))
    tasks = [(tag, retired.loc[retired.donor.eq(tag), "object_uuid"].tolist(), expected) for tag in donors]
    workers = benchmark["fastest_tested_workers"]
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
        results = list(pool.map(make_donor, tasks))
    boundaries = pd.DataFrame([r for geom, *_ in results for r in geom]).sort_values(["donor", "object_uuid"])
    delta_key = ["donor", "endocrine_object_uuid", "cell_uuid", "source_region_key"]
    differences = pd.concat([r[1] for r in results]).sort_values(delta_key)
    parents = pd.concat([r[2] for r in results]).sort_values(["donor","cell_uuid"])
    assert (len(boundaries)==7 or not object_calls.served()) and boundaries.object_uuid.is_unique
    assert not parents.duplicated(["donor","cell_uuid"]).any()
    duplicate = differences.duplicated(delta_key, keep=False)
    assert not duplicate.any(), differences.loc[duplicate, [*delta_key, "action"]].head()
    written = time.monotonic()
    with tempfile.TemporaryDirectory(dir=HERE, prefix=".build-") as stage:
        temp = Path(stage)
        tables = {"surviving_peri_contours.parquet": boundaries, "membership_delta.parquet": differences,
                  "cell_parent_delta.parquet": parents}
        for name, frame in tables.items():
            frame.to_parquet(temp/name, index=False, compression="zstd")
            pd.testing.assert_frame_equal(frame.reset_index(drop=True), read(temp/name))
        inputs = sorted((SCIENCE/"memberships").glob("*.parquet"))
        assert len(inputs) == 20
        replay_begin = time.monotonic()
        totals, donor_totals = replay(inputs, retired, read(temp/"membership_delta.parquet"))
        if object_calls.served():
            assert totals == gate["cohort_expected"], (totals, gate["cohort_expected"])
            scope = "Geometry, analytical memberships and parent deltas for the 12 authorized cluster retirements. The donor tables apply to the signed baseline only."
            apply = "Drop the 12 roster UUIDs and their peri layers; replace both saved geometries for each listed surviving object. Apply membership changes keyed by donor, object UUID, cell UUID and source_region_key. For each listed cell compare previous_* then assign final_* in the existing parent fields. A null original or final native parent is valid."
        else:
            assert {key: totals[key] for key in object_calls.totals()} == object_calls.totals(), (totals, object_calls.totals())
            assert totals["cell_outlines"] == gate["cohort_expected"]["cell_outlines"]
            scope = "Geometry, analytical memberships and parent deltas for the 12 authorized cluster retirements and the object call. The donor tables apply to the signed baseline only."
            apply = "Drop the 12 roster UUIDs, the objects the object call leaves without a class, and their peri layers. Give every other object its final class and name from the object call; an object that is no longer an Islet or Cluster loses its peri layer. A Single listed in the object call's single_cell_cores.parquet takes that intra outline (its one qualifying cell's whole-cell outline), and its other cells leave its intra layer. Replace both saved geometries for each listed object; a null previous footprint marks a gained peri layer. Apply membership changes keyed by donor, object UUID, cell UUID and source_region_key. For each listed cell compare previous_* then assign final_* in the existing parent fields. A null original or final native parent is valid."
        report = {"scope": scope,
                  "coordinate_system": "QuPath level-0 registered image pixels in WKB; areas are calibrated µm². intra_plus_peri_wkb is the complete outer footprint.",
                  "apply": apply,
                  "receipt_kind": "per-donor delta verified by full-cohort in-memory replay",
                  "retired_roster_path": str(roster_path), "retired_roster_sha256": digest_file(roster_path),
                  "baseline_sha256": gate["baseline_sha256"], "input_gate_sha256": digest_file(gate_path),
                  "preflight_sha256": digest_file(benchmark_path), "donor_source_manifest_sha256": benchmark["source_manifest_sha256"],
                  "objects_input_sha256": {t[0]: r[4] for t,r in zip(tasks,results)},
                  "helper_path": str(HELPERS), "helper_sha256": digest_file(HELPERS), "builder_sha256": digest_file(Path(__file__)),
                  "workers": workers, "threads_per_worker": 1, "stage_seconds_by_donor": {t[0]: r[3] for t,r in zip(tasks,results)},
                  "build_seconds_before_output": written-start, "cohort_replay_seconds": time.monotonic()-replay_begin,
                  "outputs": {name: {"sha256": digest_file(temp/name), "rows": len(df)} for name,df in tables.items()},
                  "membership_changes": differences.groupby(["action","region"]).size().rename("count").reset_index().to_dict("records"),
                  "signed_cohort_after_in_memory_replay": totals, "replayed_donors": donor_totals}
        if not object_calls.served():
            report["object_call"] = {"rule": object_calls.rule(), "receipt_sha256": object_calls.receipt_sha256(),
                                     "unclassed_objects": sum(len(object_calls.unclassed(t)) for t in donors),
                                     "class_changes": sum(len(object_calls.changed(t)) for t in donors),
                                     "singles_given_their_cell_outline": sum(len(object_calls.reshaped(t)) for t in donors),
                                     "acquisition_edge_cut_objects_kept_uncounted": sum(len(object_calls.edge_cut(t)) for t in donors)}
        if image_edges.corrected():
            report["image_edge"] = {"record_sha256": image_edges.record_sha256(), "corrected": image_edges.corrected(),
                                    "bands_rebuilt_within_the_corrected_tissue": {t[0]: r[5] for t, r in zip(tasks, results) if r[5]}}
        for name in tables:
            dest = HERE/name
            if dest.exists():
                assert digest_file(dest)==report["outputs"][name]["sha256"], f"Conflicting output already present: {dest}"
            else:
                os.link(temp/name, dest)
        # A receipt appears only after every table has been reopened and replayed.
        outfile = HERE / "verification.json"
        if outfile.exists():
            old = json.loads(outfile.read_text())
            for field in ("outputs", "baseline_sha256", "input_gate_sha256", "preflight_sha256", "helper_sha256", "builder_sha256"):
                assert old[field] == report[field], f"Existing receipt differs for {field}"
        else:
            (temp/"verification.json").write_text(json.dumps(report, indent=2) + "\n")
            os.link(temp/"verification.json", outfile)
        print(json.dumps({"cohort":totals,"tables":report["outputs"],"membership_changes":report["membership_changes"]}))


if __name__ == "__main__":
    main()
