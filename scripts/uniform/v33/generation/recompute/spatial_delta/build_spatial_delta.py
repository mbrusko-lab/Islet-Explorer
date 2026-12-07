"""Materialize only the geometry, membership and parent deltas for the twelve UUID retirements."""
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

PARENT = ["assigned_core_uuid", "native_parent_kind", "display_parent", "display_name", "display_region"]
ID = ["donor", "endocrine_object_uuid", "cell_uuid", "region"]
MEMBER_STATE = ["core_complete", "edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]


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
    spatial = read(src["cells"], PARENT + ["x_um", "y_um", *MEMBER_STATE[1:]])
    members = read(src["members"])
    objects_path = SCIENCE / "objects" / f"{tag}.parquet"
    objects = read(objects_path, ["new_name", "new_class", "corrected_core_complete"]).drop(index=retired)
    cal = json.loads(src["calibration"].read_text())
    tissues = json.loads(src["coverage"].read_text())["features"]
    tissue, = (shape(x["geometry"]) for x in tissues if x["properties"]["name"] == "Tissue")
    loaded = time.monotonic()
    assert old.index.is_unique and spatial.index.is_unique
    assert old.loc[retired].new_class.eq("EndocrineCluster").all()
    geo = old.drop(index=retired).copy()
    all_intra = pd.Series(shapely.from_wkb(old.core_wkb.to_numpy()), index=old.index)
    intra = all_intra.loc[geo.index]
    before_owners = set(old.index[old.new_class.ne("EndocrineSingle")])
    peri, _ = new_bands(objects, intra, all_intra, {}, set(retired), geo, cal["x_um_per_pixel"], tissue, before_owners)
    built = time.monotonic()

    original_parents = spatial[PARENT].copy()
    detached = set(spatial.index[spatial.assigned_core_uuid.isin(retired)])
    spatial.loc[spatial.index.isin(detached), "assigned_core_uuid"] = None
    revised, _ = current_members(tag, members, spatial, objects, intra, geo, peri, spatial[["x_um", "y_um"]],
                                 set(retired), set(), detached, set())
    assert not spatial.assigned_core_uuid.isin(retired).any() and not spatial.display_parent.isin(retired).any()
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
    assert drop.endocrine_object_uuid.isin(retired).all()
    difference = pd.concat([drop, add], ignore_index=True).rename(columns={"region": "source_region_key"})
    difference["region"] = difference.source_region_key.map({"core": "intra", "peri": "peri"})
    assert difference.region.notna().all()

    checked = {obj["uuid"]: obj for obj in benchmark["donor_results_by_tag"][tag]["retained_neighbors"]}
    assert set(peri) == set(checked)
    boundaries = []
    for uid, band in sorted(peri.items()):
        full = geo.at[uid, "core_plus_peri_wkb"]
        intra_wkb = geo.at[uid, "core_wkb"]
        old_full = old.at[uid, "core_plus_peri_wkb"]
        old_peri = shapely.from_wkb(old_full).difference(intra[uid])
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
                               previous_intra_plus_peri_sha256=sha_bytes(old_full), intra_sha256=sha_bytes(intra_wkb),
                               peri_wkb=band.wkb, peri_sha256=sha_bytes(band.wkb), intra_plus_peri_wkb=full,
                               intra_plus_peri_sha256=sha_bytes(full), previous_peri_um2=old_peri.area * square,
                               final_peri_um2=band.area * square))
    timing = {"input_seconds": loaded-start, "geometry_seconds": built-loaded, "membership_parent_seconds": rebuilt-built,
              "delta_validation_seconds": time.monotonic()-rebuilt}
    return boundaries, difference, parents, timing, digest_file(objects_path)


def replay(files, retired, changes):
    totals = {"all_objects": 0, "islets": 0, "clusters": 0, "singles": 0, "cell_outlines": 0,
              "islets_and_clusters": 0, "eligible_intra_memberships_islets_clusters": 0,
              "eligible_peri_memberships_islets_clusters": 0, "all_memberships_including_singles": 0}
    by_donor = {}
    for file in files:
        tag = file.stem
        dead = retired.loc[retired.donor.eq(tag), "object_uuid"]
        old = read(file).set_index(ID).sort_index()
        objects = read(SCIENCE / "geometry" / file.name, ["new_class"]).drop(index=dead)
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
    expected = {"donor_results_by_tag": {r["donor"]: r for r in benchmark["donor_results"]}}
    tasks = [(tag, rows.object_uuid.tolist(), expected) for tag, rows in retired.groupby("donor")]
    workers = benchmark["fastest_tested_workers"]
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
        results = list(pool.map(make_donor, tasks))
    boundaries = pd.DataFrame([r for geom, *_ in results for r in geom]).sort_values(["donor", "object_uuid"])
    differences = pd.concat([r[1] for r in results]).sort_values(["donor","endocrine_object_uuid","action","cell_uuid"])
    parents = pd.concat([r[2] for r in results]).sort_values(["donor","cell_uuid"])
    assert len(boundaries)==7 and boundaries.object_uuid.is_unique
    assert not parents.duplicated(["donor","cell_uuid"]).any()
    assert not differences.duplicated(["donor","endocrine_object_uuid","cell_uuid"]).any()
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
        assert totals == gate["cohort_expected"], (totals, gate["cohort_expected"])
        report = {"scope": "Geometry, analytical memberships and parent deltas for the 12 authorized cluster retirements. The donor tables apply to the signed baseline only.",
                  "coordinate_system": "QuPath level-0 registered image pixels in WKB; areas are calibrated µm². intra_plus_peri_wkb is the complete outer footprint.",
                  "apply": "Drop the 12 roster UUIDs and their peri layers; replace both saved geometries for each listed surviving object. Apply membership changes keyed by donor, object UUID, cell UUID and source_region_key. For each listed cell compare previous_* then assign final_* in the existing parent fields. A null original or final native parent is valid.",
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
