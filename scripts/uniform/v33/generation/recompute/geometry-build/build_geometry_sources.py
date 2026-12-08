"""Rebuild the app contour source and structural component counts from the registered object retirements and the object call.

The object call removes objects without a qualifying cell like retired clusters, renames and reclassifies the objects
whose class changed, and gives or takes their peri layers (object_calls.py). A reshaped Single's intra feature takes its
one cell's outline. The app's contour source and component counts hold the served (counted) objects only: an object cut
by the acquisition edge stays in the scientific geometry but leaves them. A served object that the image edge, not the
classifier component, now leaves complete gets core_complete true (owner, 2026-12-08). Under the served rule nothing
changes.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess

for name in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "GDAL_NUM_THREADS"]:
    os.environ[name] = "1"

import numpy as np
import pandas as pd
import pyarrow
import shapely

import roots
import object_calls
HERE = roots.RUN / "geometry-build"
RUN = HERE.parent
BASE = roots.KI67 / "deployment"
OLD = BASE / "data-v33-ki67-384d2c5553bc"
NATIVE = BASE / "endocrine-retirements/final-rims/scientific/native_masks"
FIELDS = roots.IMAGE_EDGE / "fields"  # calibration only; the run's image edge keeps the audit's pixel pitch
SCI = RUN / "scientific"
GSON = RUN / "analysis-source/gson"
COUNTS = RUN / "component_counts"
CACHE = RUN / "geometry-cache"
LAYERS = {"Lymphatic":"pdpn", "Capillary":"cd31", "CD34 sensitive":"cd34", "Nerve":"nerve", "Collagen IV":"collagen"}
PREFIX = b'{"type":"FeatureCollection","features":['
FEATURE = b'{"type":"Feature","id":'
SEPARATOR = b',' + FEATURE
KEY = ["object_id", "region", "structure_mask"]
SINGLE = "EndocrineSingle"
read = lambda path: json.loads(path.read_text())


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    stage = path.with_suffix(".writing")
    stage.write_text(json.dumps(data, indent=2) + "\n")
    stage.replace(path)


def share(path, dest):
    roots.stage_immutable_file(path, dest)


def plan(tag):
    previous = pd.read_parquet(BASE/"scientific/geometry"/(tag+".parquet"), use_threads=False)
    deaths = pd.read_csv(RUN/"retired_clusters.csv").query("donor == @tag").set_index("object_uuid")
    changes = pd.read_parquet(RUN/"spatial_delta/surviving_peri_contours.parquet").query("donor == @tag").set_index("object_uuid")
    assert previous.index.is_unique and previous.loc[deaths.index].new_class.eq("EndocrineCluster").all()
    assert previous.loc[deaths.index].new_name.tolist() == deaths.object_name.tolist()
    expected = object_calls.apply(tag, previous.drop(index=deaths.index))
    expected = object_calls.apply_core_geometry(tag, expected)
    # A reshaped Single's intra outline is its one qualifying cell's whole-cell outline.
    cores = object_calls.single_cell_cores(tag)
    if len(cores):
        cal = read(FIELDS/(tag+".json"))
        expected.loc[cores.index, "core_wkb"] = cores.core_wkb.to_numpy()
        expected.loc[cores.index, "core_area_um2"] = (cores.area_px*cal["x_um_per_pixel"]*cal["y_um_per_pixel"]).to_numpy()
    for uid, row in changes.iterrows():
        if pd.isna(row.previous_intra_plus_peri_sha256):
            assert pd.isna(previous.at[uid,"core_plus_peri_wkb"])
        else:
            assert hashlib.sha256(previous.at[uid,"core_plus_peri_wkb"]).hexdigest() == row.previous_intra_plus_peri_sha256
        assert hashlib.sha256(previous.at[uid,"core_wkb"]).hexdigest() == row.intra_sha256
        assert hashlib.sha256(row.intra_plus_peri_wkb).hexdigest() == row.intra_plus_peri_sha256
        expected.at[uid,"core_plus_peri_wkb"] = row.intra_plus_peri_wkb
    # An object that is no longer an Islet or Cluster loses its peri layer.
    expected.loc[expected.new_class.eq(SINGLE), "core_plus_peri_wkb"] = None
    if not object_calls.served():
        object_calls.validate_physical_bands(expected)
    dead = pd.Index([*deaths.index, *object_calls.unclassed(tag)], name="object_uuid")
    return previous, expected, dead, changes


def properties_bytes(head):
    """Split a feature head (id and properties, without the geometry) at its properties."""
    uid, sep, props = head.partition(b',"properties":')
    assert sep
    return uid, props


def compact(value):
    return json.dumps(value, separators=(",", ":")).encode()


def classification(cls, peri):
    return "IsletExpanded" if peri else (SINGLE if cls == SINGLE else "Islet")


def check_gson(path, geom, copy_to=None, deaths=(), changes=None, final=None, cells=None, complete=None,
               core_geometry_changed=()):
    """The registered producer wrote all endocrine features first, followed by all original structure features.

    With copy_to, write the features of final in its order: its cores, then the peri layers of its Islets and
    Clusters. A renamed or reclassified object gets its final name, class and classification, and a gained peri
    layer gets a feature in the producer's form. A reshaped Single (in cells, mapped to its assigned cell count) gets
    its final intra outline and count. An object whose core completeness changed (in complete, mapped to its final
    value) gets it on its intra feature."""
    cells = cells or {}
    complete = complete or {}
    core_geometry_changed = set(core_geometry_changed)
    with gzip.open(path, "rb") as source:
        data = source.read()
    assert data.startswith(PREFIX + FEATURE) and data.endswith(b"]}")
    owners = geom[geom.new_class.ne("EndocrineSingle")]
    keys = list(geom.index) + [uid+"_exp20um" for uid in owners.index]
    pieces = data[len(PREFIX + FEATURE):].split(SEPARATOR, len(keys))
    assert len(pieces) == len(keys)+1
    tail = pieces.pop()
    stream = None
    if copy_to is not None:
        raw = copy_to.open("wb")
        stream = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=1)
        stream.write(PREFIX)
    kept = 0
    props = {}
    source = {}
    for key, contents in zip(keys, pieces):
        feature = json.loads(FEATURE + contents)
        assert feature["id"] == key
        peri = key.endswith("_exp20um")
        uid = key.removesuffix("_exp20um")
        properties = feature["properties"]
        assert properties["name"] == geom.at[uid, "new_name"]+("_exp20um" if peri else "")
        assert properties["object_class"] == geom.at[uid, "new_class"]
        assert properties["parent_core_uuid" if peri else "qupath_object_id"] == uid
        if not peri:
            props[uid] = properties
        expected = shapely.from_wkb(geom.at[uid, "core_wkb"])
        assert properties["classification"] == {"name": classification(geom.at[uid, "new_class"], peri)}, (path.name, key)
        if peri:
            expected = expected.union(shapely.from_wkb(geom.at[uid, "core_plus_peri_wkb"]))
        actual = shapely.geometry.shape(feature["geometry"])
        assert actual.equals(expected), (path.name, key)
        source[key] = contents
    if stream is not None:
        owners_final = final.index[final.new_class.ne(SINGLE)]
        for key in list(final.index) + [uid+"_exp20um" for uid in owners_final]:
            peri = key.endswith("_exp20um")
            uid = key.removesuffix("_exp20um")
            assert uid not in deaths
            name = final.at[uid, "new_name"]+("_exp20um" if peri else "")
            cls = final.at[uid, "new_class"]
            if key in source:
                contents = source[key]
                if peri and uid in changes.index:
                    new = shapely.from_wkb(changes.at[uid, "intra_plus_peri_wkb"]).union(shapely.from_wkb(geom.at[uid, "core_wkb"]))
                    parts = contents.split(b',"geometry":', 1)
                    assert len(parts) == 2
                    contents = parts[0] + b',"geometry":' + shapely.to_geojson(new).encode() + b'}'
                updates = {}
                if not peri and uid in cells:
                    parts = contents.split(b',"geometry":', 1)
                    assert len(parts) == 2
                    contents = parts[0] + b',"geometry":' + shapely.to_geojson(shapely.from_wkb(final.at[uid, "core_wkb"])).encode() + b'}'
                    updates["assigned_instanseg_cells"] = int(cells[uid])
                elif not peri and uid in core_geometry_changed:
                    parts = contents.split(b',"geometry":', 1)
                    assert len(parts) == 2
                    contents = parts[0] + b',"geometry":' + shapely.to_geojson(
                        shapely.from_wkb(final.at[uid, "core_wkb"])).encode() + b'}'
                if not peri and uid in complete:
                    updates["core_complete"] = bool(complete[uid])
                if (name, cls) != (geom.at[uid, "new_name"]+("_exp20um" if peri else ""), geom.at[uid, "new_class"]):
                    updates.update(name=name, object_class=cls, classification={"name": classification(cls, peri)})
                if updates:
                    head, sep, tail_geometry = contents.partition(b',"geometry":')
                    ident, old_props = properties_bytes(head)
                    values = json.loads(old_props)
                    assert compact(values) == old_props, (path.name, key)
                    if "core_complete" in updates:
                        assert values["core_complete"] is (not updates["core_complete"]), (path.name, key)
                    values.update(updates)
                    contents = ident + b',"properties":' + compact(values) + sep + tail_geometry
            else:
                # A gained peri layer: the producer's peri feature for this object.
                assert peri and uid in changes.index and pd.isna(geom.at[uid, "core_plus_peri_wkb"]), (path.name, key)
                new = shapely.from_wkb(changes.at[uid, "intra_plus_peri_wkb"]).union(shapely.from_wkb(geom.at[uid, "core_wkb"]))
                values = {"name": name, "object_class": cls, "classification": {"name": "IsletExpanded"}, "parent_core_uuid": uid}
                contents = compact(key) + b',"properties":' + compact(values) + b',"geometry":' + shapely.to_geojson(new).encode() + b'}'
            stream.write((b',' if kept else b'') + FEATURE + contents)
            kept += 1
    if stream is not None:
        stream.write(SEPARATOR)
        stream.write(tail)
        stream.close()
        raw.close()
    return hashlib.sha256(tail).hexdigest(), props


def component_counts(tag, previous, expected, dead, changes, src, dest, reshaped=(), core_geometry_changed=()):
    # Peri layers lost by objects that are no longer Islets or Clusters, and gained by objects that became one.
    lost = [uid for uid in expected.index if expected.at[uid,"new_class"] == SINGLE and previous.at[uid,"new_class"] != SINGLE]
    gained = [uid for uid in changes.index if pd.isna(previous.at[uid,"core_plus_peri_wkb"])]
    core_geometry_changed = set(core_geometry_changed) - set(changes.index) - set(reshaped)
    if not len(dead) and not len(changes) and not lost and not len(reshaped) and not core_geometry_changed:
        share(src,dest)
        return []
    native = pd.read_csv(BASE/"native-structures"/(tag+".tsv.gz"), sep="\t") if len(changes) or len(reshaped) or core_geometry_changed else None
    old = pd.read_parquet(src).set_index(KEY, verify_integrity=True)
    updated = old.drop(index=dead, level="object_id").copy()
    if lost:
        updated = updated.drop(index=[(uid, region, code) for uid in lost for region in ["peri", "core_plus_peri"] for code in LAYERS.values()])
    if gained:
        extra = pd.MultiIndex.from_tuples([(uid, region, code) for uid in gained for region in ["peri", "core_plus_peri"] for code in LAYERS.values()], names=KEY)
        updated = pd.concat([updated, pd.DataFrame({"component_count": -1}, index=extra).astype(updated.dtypes.to_dict())])
    patches = []
    if len(changes) or len(reshaped) or core_geometry_changed:
        for label, code in LAYERS.items():
            shapes = shapely.make_valid(shapely.from_wkb(native.loc[native.structure.eq(label),"wkb"].to_numpy()))
            idx = shapely.STRtree(shapes)
            def recount(poly):
                hits = idx.query(poly,predicate="intersects")
                return int(np.count_nonzero(shapely.area(shapely.intersection(shapes[hits],poly)) > 0))
            for uid in changes.index:
                intra = shapely.from_wkb(expected.at[uid,"core_wkb"])
                before = None if uid in gained else shapely.from_wkb(previous.at[uid,"core_plus_peri_wkb"]).union(intra)
                after = shapely.from_wkb(expected.at[uid,"core_plus_peri_wkb"]).union(intra)
                for region, p, q in [("core",intra,intra), ("peri",None if before is None else before.difference(intra),after.difference(intra)), ("core_plus_peri",before,after)]:
                    k=(uid,region,code)
                    old_count = None if p is None else recount(p)
                    assert p is None or old_count == old.at[k,"component_count"], (tag,k,old_count,old.at[k,"component_count"])
                    new_count = recount(q)
                    updated.at[k,"component_count"] = new_count
                    patches.append(dict(object_id=uid, region=region, structure_mask=code, previous=old_count, final=new_count))
            for uid in reshaped:
                # A reshaped Single's intra count is recounted on its cell outline; the former count is checked first.
                k=(uid,"core",code)
                old_count = recount(shapely.from_wkb(previous.at[uid,"core_wkb"]))
                assert old_count == old.at[k,"component_count"], (tag,k,old_count,old.at[k,"component_count"])
                new_count = recount(shapely.from_wkb(expected.at[uid,"core_wkb"]))
                updated.at[k,"component_count"] = new_count
                patches.append(dict(object_id=uid, region="core", structure_mask=code, previous=old_count, final=new_count))
            for uid in sorted(core_geometry_changed):
                k=(uid,"core",code)
                old_count = recount(shapely.from_wkb(previous.at[uid,"core_wkb"]))
                assert old_count == old.at[k,"component_count"], (tag,k,old_count,old.at[k,"component_count"])
                new_count = recount(shapely.from_wkb(expected.at[uid,"core_wkb"]))
                updated.at[k,"component_count"] = new_count
                patches.append(dict(object_id=uid, region="core", structure_mask=code, previous=old_count, final=new_count))
    if gained:
        # The source lists blocks of (region, mask), each in geometry order; keep that order.
        assert not updated.component_count.eq(-1).any()
        blocks = {b: i for i, b in enumerate(dict.fromkeys(zip(old.index.get_level_values("region"), old.index.get_level_values("structure_mask"))))}
        position = {uid: i for i, uid in enumerate(expected.index)}
        rows = updated.reset_index()
        rows["_order"] = [(blocks[(r, m)], position[o]) for o, r, m in zip(rows.object_id, rows.region, rows.structure_mask)]
        before = rows.loc[~rows.object_id.isin(gained), KEY].to_numpy().tolist()
        rows = rows.sort_values("_order", kind="stable").drop(columns="_order")
        # The rows already present keep their order.
        assert rows.loc[~rows.object_id.isin(gained), KEY].to_numpy().tolist() == before
        updated = rows.set_index(KEY)
    stage = dest.with_suffix(".writing.parquet")
    updated.reset_index().to_parquet(stage,index=False,compression="zstd")
    stage.replace(dest)
    return patches


def check_masks(tag):
    latest = BASE/"structural-correction/receipts"/(tag+".json")
    older = roots.OUTPUT/"v33_halo_review_20261203/scientific/structure_effects"/(tag+".json")
    if latest.exists():
        reference = {e["layer"]: e["corrected_sha256"] for e in read(latest)["masks"]}
    else:
        reference = {e["layer"]:e["candidate_file_sha256"] for e in read(older)["layers"]}
    import tifffile
    recorded = {}
    for layer in LAYERS.values():
        source = NATIVE/tag/(layer+".tif")
        value = sha(source)
        assert value == reference[layer], (tag,layer)
        with tifffile.TiffFile(source) as tif:
            page = tif.pages[0]
            assert page.ndim == 2
            recorded[layer] = dict(file_sha256=value, image_shape=list(page.shape))
    return recorded


def build(tag):
    pyarrow.set_cpu_count(1)
    pyarrow.set_io_thread_count(1)
    case = tag.split("_")[-1]
    previous, expected, dead, changes = plan(tag)
    record = read(BASE/"component_counts"/(tag+".json"))
    src_gson = BASE/"analysis-source/gson"/(case+".geojson.gz")
    src_parquet = BASE/"component_counts"/(tag+".parquet")
    gson = GSON/src_gson.name
    counts = COUNTS/src_parquet.name
    assert record["gson_sha256"] == sha(src_gson) and record["components_sha256"] == sha(src_parquet)
    assert record["source_geometry_sha256"] == sha(BASE/"scientific/geometry"/(tag+".parquet"))
    assert record["native_structures_sha256"] == sha(BASE/"native-structures"/(tag+".tsv.gz"))
    # The app serves counted objects only: an edge-cut object and its peri layer leave the contour source and counts.
    edge = pd.Index(object_calls.edge_cut(tag), name="object_uuid")
    served = expected.drop(index=edge)
    served_dead = dead.append(edge)
    served_changes = changes.drop(index=changes.index.intersection(edge))
    reshaped = object_calls.reshaped(tag)
    ring_changed = sorted(set(object_calls.geometry_changed(tag)).intersection(served.index))
    assert not set(reshaped) & set(edge)
    objects = pd.read_parquet(SCI/"objects"/(tag+".parquet"), columns=["reviewed_core_cells_all"]) if reshaped else None
    cells = {uid: int(objects.at[uid, "reviewed_core_cells_all"]) for uid in reshaped}
    assert all(n == 1 for n in cells.values()), tag
    # A served object whose completeness changed was left incomplete by its classifier component only: it is complete.
    flipped = [uid for uid in object_calls.edge_changed(tag) if uid in served.index]
    complete = object_calls.completeness(tag).loc[flipped].to_dict()
    assert all(complete.values()), tag
    rewritten = bool(len(dead)) or bool(object_calls.changed(tag)) or bool(reshaped) or bool(ring_changed) \
        or bool(len(edge)) or bool(flipped)
    if not rewritten:
        assert changes.empty
        share(src_gson, gson)
        native_tail, properties = check_gson(gson,expected)
    else:
        temp = gson.with_suffix(".writing.gz")
        native_tail, _ = check_gson(src_gson, previous, temp, served_dead, served_changes, served, cells, complete,
                                    ring_changed)
        assert temp.exists()
        check_tail, properties = check_gson(temp, served)
        assert native_tail == check_tail
        temp.replace(gson)
    patches = component_counts(tag, previous, served, served_dead, served_changes, src_parquet, counts, reshaped,
                               ring_changed)
    count_frame = pd.read_parquet(counts)
    assert set(count_frame.object_id)==set(served.index)
    masks = check_masks(tag)
    decision = dict(donor=tag,case_id=case,objects=len(served),bands=int(served.new_class.ne("EndocrineSingle").sum()),
         retained_single=int(served.new_class.eq("EndocrineSingle").sum()),retained_islet=int(served.new_class.eq("Islet").sum()),
         retired=[uid for uid in dead if uid not in object_calls.unclassed(tag)], updated_peri=served_changes.index.tolist(), source_mode="rebuild with verified structural bytes" if rewritten else "immutable verified source",
         components_sha256=sha(counts),gson_sha256=sha(gson),native_structures_sha256=record["native_structures_sha256"],
         native_structure_feature_suffix_sha256=native_tail,native_masks=masks,structural_count_replays=patches,
         baseline_gson_sha256=record["gson_sha256"],baseline_components_sha256=record["components_sha256"],
         tissue_area_mm2=record["tissue_area_mm2"],shapes=record["shapes"],
         spatial_delta_sha256=sha(RUN/"spatial_delta/verification.json"),
         retired_clusters_sha256=sha(RUN/"retired_clusters.csv"))
    if not object_calls.served():
        decision.update(unclassed=object_calls.unclassed(tag), class_changes=object_calls.changed(tag),
                        acquisition_edge_cut=edge.tolist(), singles_given_their_cell_outline=reshaped,
                        core_completeness_changes=flipped,
                        lost_peri=[uid for uid in served.index if served.at[uid,"new_class"] == SINGLE and previous.at[uid,"new_class"] != SINGLE],
                        gained_peri=[uid for uid in served_changes.index if pd.isna(previous.at[uid,"core_plus_peri_wkb"])])
    write_json(HERE/"receipts"/(tag+".json"),decision)
    strong = ["assigned_instanseg_cells","core_complete","endocrine_evidence_review_flag","endocrine_evidence_review_reason"]
    props = pd.DataFrame.from_dict(properties,orient="index")[strong]
    props.to_parquet(HERE/"receipts"/(tag+".properties.parquet"),compression="zstd")
    print("source",tag,len(expected),len(changes),flush=True)


def official(tag):
    previous, expected, dead, changes = plan(tag)
    r = read(HERE/"receipts"/(tag+".json"))
    path = SCI/"geometry"/(tag+".parquet")
    actual = pd.read_parquet(path).loc[expected.index]
    assert len(pd.read_parquet(path,columns=["new_class"]))==len(expected)
    pd.testing.assert_frame_equal(actual[expected.columns],expected)
    r["source_geometry_sha256"]=sha(path)
    for k in ["components_sha256", "gson_sha256"]:
        path = COUNTS/(tag+".parquet") if k=="components_sha256" else GSON/(r["case_id"]+".geojson.gz")
        assert sha(path)==r[k]
    write_json(COUNTS/(tag+".json"),r)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["build","official"])
    parser.add_argument("tags",nargs="*")
    parser.add_argument("--workers",type=int,default=8)
    opt=parser.parse_args()
    for directory in [COUNTS,GSON,CACHE,HERE/"receipts"]: directory.mkdir(parents=True,exist_ok=True)
    tags=opt.tags or sorted(read(RUN/"recompute_input.json")["donor_census_expected"])
    gate=read(RUN/"recompute_input.json")
    delta=read(RUN/"spatial_delta/verification.json")
    assert gate["retired_clusters_csv_sha256"]==sha(RUN/"retired_clusters.csv")==delta["retired_roster_sha256"]
    assert gate["baseline_sha256"]["science"]==sha(BASE/"scientific/READY.json")
    assert gate["baseline_sha256"]["data"]==sha(OLD/"manifest.json")
    for name, binding in delta["outputs"].items():
        assert sha(RUN/"spatial_delta"/name) == binding["sha256"]
    with ProcessPoolExecutor(opt.workers) as pool:
        list(pool.map(build if opt.stage=="build" else official,tags))
