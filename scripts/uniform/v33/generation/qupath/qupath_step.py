"""Write this generation's endocrine object call into the owner's QuPath review project and check it.

The served generation's QuPath step (output/v33_recompute_20261204/qupath) gave the owner the project in its
owner-working-project. This step copies that project, applies the object call to each donor's hierarchy in
QuPath, checks the result against this generation's scientific tables and gives the owner the checked copy.

  stage      copy the served step's certified project after checking it is unchanged, add the exclusion classes to
             its class list, and record the owner's open project after matching its hierarchy content to its certificate
  inputs     per donor: the call for every object, the cell parent changes, the cells whose edge-adjusted
             eligibilities this generation's image edge changed, the cells of the bands that are not shown (below),
             display geometry and measurements
  apply      edit each hierarchy, reopen it to check the call, shapes, measurements and distances, reopen it
             again to list its cells and objects and sample the image, and compare every annotation with the copy
  certify    check the reopened hierarchies against the scientific tables, the object call and the images
  working    copy the certified project for the owner; the certified copy stays as it is
  promote    check | exchange | rollback: point the owner's project path at that copy, or back; the project the
             owner had open must be unchanged since it was recorded
  readback   reopen the project through the owner's path and compare it with the certified copy

An object that is not counted shows a class that says why, and its metadata records object_disposition and its
served class and name:
- 'Excluded - no QC-passing endocrine cell' (no_qc_endocrine_cell) and 'Excluded - staining artifact'
  (staining_artifact: an object the owner identifies as a halo staining artifact, staining_artifact_objects.csv): the
  object keeps its name, outline and UUID, has no band, holds no cells and is not in the scientific tables; the cells'
  distances leave it out.
- 'Excluded - acquisition edge' (acquisition_edge_cut): the object keeps its served class, name, scientific outline,
  cells and measurements, but is not counted. QuPath fills the core's rings for display only and omits its band,
  as the app does: a cell displayed in the band takes the display the app gives it (edge_band_view), the nearest counted band it
  belongs to, else the tissue. The scientific tables keep the band, so the tissue around the object keeps its geometry.
A counted Single holds one cell: one whose outline held other cells takes its cell's whole-cell outline
(outline_cell_uuid) and the other cells move to the parents the scientific tables give them. Every object records
qc_endocrine_core_cells. When an owner hierarchy's byte hash differs from its certificate, stage accepts it only
after a read-only comparison of object identity, hierarchy, metadata, normalized ROIs and measurements; display-only
settings from that open project are not copied into the new stage.

Environment: the generation's variables (roots.py), V33_QUPATH (the QuPath launcher) and V33_OWNER_PROJECT (the
path the owner opens, a symbolic link to the project in use). Run with the typing Python (V33_TYPING_PYTHON).
"""
import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import subprocess
import sys
import time
import uuid
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "ki67_deployment")]
import roots  # noqa: E402
import object_calls  # noqa: E402

RUN = roots.RUN
STEP = RUN / "qupath"
RECEIPTS = STEP / "receipts"
SERVED = roots.OUTPUT / "v33_recompute_20261204/qupath"
SERVED_TYPING = SERVED.parent / "typing"
SOURCE = SERVED / "owner-working-project"
STAGE = STEP / "staged-project"
WORK = STEP / "owner-working-project"
IMAGES = roots.KI67 / "deployment/data-v33-ki67-384d2c5553bc/images"
NEW = RUN / "scientific"
TYPING = RUN / "typing"
NONE = "no_qc_endocrine_cell"
ARTIFACT = "staining_artifact"
MERGED = "merged_into_core"
EDGE = "acquisition_edge_cut"
# The dispositions of objects without a class: they hold no cells and leave the scientific tables.
GONE = (NONE, ARTIFACT, MERGED)
# The classes that objects which are not counted show, and their colours (grey, olive and lavender), as the scripts set
# them.
EXCLUDED = {NONE: ("Excluded - no QC-passing endocrine cell", -8355712), ARTIFACT: ("Excluded - staining artifact", -8355840),
            MERGED: ("Excluded - merged into another core", -10066330),
            EDGE: ("Excluded - acquisition edge", -4161281)}
BANDED = ("Islet", "EndocrineCluster")
# Micrometres per level-0 pixel, as the app's cell coordinates use it (assemble_pubapp_sources.reparent_edge_zone).
PIXEL_UM = 0.3774
# What a cell's place in the project shows: its parent, and the object and region it is displayed with.
PARENT_FIELDS = ["native_parent_kind", "display_parent", "display_name", "display_region"]
# Bands added for objects that become Islets or Clusters take a UUID derived from their object's UUID.
BAND_NAMESPACE = uuid.UUID("5d0f3c1e-8a3b-4d61-9a43-2f6b7e1c0d20")


def owner_path():
    value = os.environ.get("V33_OWNER_PROJECT")
    if not value:
        raise RuntimeError("V33_OWNER_PROJECT is not set")
    return Path(value)


def load(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + ".partial")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    tmp.replace(path)


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stat(path):
    s = Path(path).stat()
    return [s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns]


def code_revision():
    """The commit this step runs from; like the generation, it runs from committed code only."""
    git = ["git", "--no-optional-locks", "-C", str(HERE)]
    dirty = subprocess.run(git + ["status", "--porcelain", "--", str(HERE.parent)], check=True, capture_output=True, text=True).stdout
    if dirty:
        raise RuntimeError("Uncommitted generation code:\n" + dirty)
    return subprocess.run(git + ["rev-parse", "HEAD"], check=True, capture_output=True, text=True).stdout.strip()


def acquisitions():
    return load(STEP / "inputs/native-acquisitions.json")


def project_files(root):
    return sorted(str(p.relative_to(root)) for p in Path(root).rglob("*") if p.is_file())


def hierarchy(root, tag):
    return Path(root) / "data" / str(acquisitions()[tag]["entry_id"]) / "data.qpdata"


def in_use():
    """The project the owner's path names now, and the certificate of the step that gave it to the owner."""
    owner = owner_path()
    assert owner.is_symlink(), owner
    target = owner.resolve()
    return owner, target, target.parent / "verified.json"


def project_bindings(project):
    """Compare image entries without QuPath's randomized names or saved channel display colors."""
    entries = load(project / "project.qpproj")["images"]
    bindings = {}
    for entry in entries:
        key = entry["imageName"]
        if key in bindings:
            raise ValueError(f"{project}: repeated acquisition {key}")
        entry.pop("randomizedName", None)
        for channel in entry["serverBuilder"]["metadata"]["channels"]:
            channel.pop("color", None)
        bindings[key] = entry
    return bindings


def compare_owner_project(open_project, certificate):
    """Verify owner saves without editing either project; timestamps alone cannot identify scientific edits."""
    snapshot = {rel: stat(open_project / rel) for rel in project_files(open_project)}
    before = digest(certificate)
    binding = load(certificate)
    certified = {row["donor"]: row for row in binding["donors"]}
    expected = acquisitions()
    if (len(certified) != len(binding["donors"]) or set(certified) != set(expected)
            or any(row["entry_id"] != expected[tag]["entry_id"] for tag, row in certified.items())):
        raise ValueError(f"{certificate}: owner certificate does not cover the expected acquisitions")
    reference = certificate.parent / "staged-project"
    descriptor = reference / "project.qpproj"
    if (digest(descriptor) != binding["project_descriptor_sha256"]
            or project_bindings(open_project) != project_bindings(reference)):
        raise ValueError(f"{open_project}: image entries differ from the certified project")
    comparisons = {}
    for tag, row in sorted(certified.items()):
        wanted = row["hierarchy_sha256"]
        saved = digest(hierarchy(open_project, tag))
        proof = dict(certified_file_sha256=wanted, owner_file_sha256=saved, method="sha256")
        if saved != wanted:
            baseline = hierarchy(reference, tag)
            if digest(baseline) != wanted:
                raise ValueError(f"{tag}: certified comparison hierarchy differs from its certificate")
            receipt = RECEIPTS / f"{tag}.owner-content-{uuid.uuid4().hex}.json"
            qupath("compare_saved_hierarchy.groovy", tag, [reference, open_project, tag,
                                                          expected[tag]["entry_id"], receipt], receipt)
            comparison = load(receipt)
            if (comparison.get("schema") != "v33.qupath-hierarchy-content/1" or comparison.get("donor") != tag
                    or comparison.get("equal") is not True or comparison["saved"] != comparison["certified"]):
                raise ValueError(f"{tag}: the owner's saved hierarchy has content changes; both copies were preserved")
            if digest(baseline) != wanted or digest(hierarchy(open_project, tag)) != saved:
                raise ValueError(f"{tag}: a comparison hierarchy changed while it was read")
            proof.update(method="hierarchy_content", comparison=comparison, comparison_sha256=digest(receipt))
        comparisons[tag] = proof
    if (snapshot != {rel: stat(open_project / rel) for rel in project_files(open_project)}
            or digest(certificate) != before or digest(descriptor) != binding["project_descriptor_sha256"]):
        raise ValueError("The owner's project or its certificate changed while being checked")
    return dict(files=snapshot, certificate_sha256=before, donors=comparisons)


def stage():
    """Copy the served step's certified project after checking it is unchanged, and record the owner's open project."""
    owner, open_project, certificate = in_use()
    assert not STAGE.exists(), STAGE
    proof = load(SERVED / "verified.json")
    (STEP / "inputs").mkdir(parents=True, exist_ok=True)
    RECEIPTS.mkdir(exist_ok=True)
    (STEP / "logs").mkdir(exist_ok=True)
    write(STEP / "inputs/native-acquisitions.json", load(SERVED / "inputs/native-acquisitions.json"))
    owner_check = compare_owner_project(open_project, certificate)
    files = project_files(SOURCE)
    before = {rel: stat(SOURCE / rel) for rel in files}
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        sums = dict(zip(files, pool.map(lambda rel: digest(SOURCE / rel), files)))
    for row in proof["donors"]:
        rel = str(hierarchy(SOURCE, row["donor"]).relative_to(SOURCE))
        assert sums[rel] == row["hierarchy_sha256"], "The owner's hierarchy differs from the certified one: " + row["donor"]
    assert before == {rel: stat(SOURCE / rel) for rel in files} and files == project_files(SOURCE), "Project changed while read"
    subprocess.run(["cp", "-a", "--no-preserve=links", str(SOURCE), str(STAGE)], check=True)
    descriptor = load(STAGE / "project.qpproj")
    descriptor["uri"] = (STAGE / "project.qpproj").as_uri()
    write(STAGE / "project.qpproj", descriptor)
    assert project_files(STAGE) == files

    def same(rel):
        if rel == "project.qpproj":
            return True
        copy = STAGE / rel
        return copy.stat().st_nlink == 1 and not os.path.samefile(copy, SOURCE / rel) and digest(copy) == sums[rel]
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        assert all(pool.map(same, files))
    # The exclusion classes join the project's class list, so the owner can show or hide them.
    class_list = STAGE / "classifiers/classes.json"
    classes = load(class_list)
    assert not {name for name, _ in EXCLUDED.values()} & {c["name"] for c in classes["pathClasses"]}
    classes["pathClasses"] += [dict(name=name, color=color) for name, color in EXCLUDED.values()]
    write(class_list, classes)
    if (owner.resolve() != open_project or owner_check["certificate_sha256"] != digest(certificate)
            or owner_check["files"] != {rel: stat(open_project / rel) for rel in project_files(open_project)}):
        raise ValueError("The owner's project changed during staging")
    write(STEP / "stage.json", dict(
        code_revision=code_revision(), generation_code_revision=(RUN / "logs/code-revision.txt").read_text(), source=str(SOURCE), owner=str(owner), owner_target=os.readlink(owner), served_certificate_sha256=digest(SERVED / "verified.json"),
        staged=str(STAGE), files={rel: dict(sha256=sums[rel], stat=before[rel]) for rel in files},
        class_list_sha256=digest(class_list), added_classes=[name for name, _ in EXCLUDED.values()],
        open_project=str(open_project), open_project_certificate=str(certificate),
        open_project_certificate_sha256=owner_check["certificate_sha256"],
        open_project_files=owner_check["files"], open_project_hierarchy_comparison=owner_check["donors"]))
    print("Staged", len(files), "files from", SOURCE, "; the owner has", open_project, "open", flush=True)


def _setup():
    import prepare_native_precision as precision
    import prepare_object_measurements as features
    precision.SCI = NEW
    precision.RETIREMENTS = RUN
    precision.OUT = STEP / "inputs/precision"
    features.DEST = STEP / "inputs/features"
    features.anatomy_path = lambda tag, kind: NEW / kind / (tag + ".parquet")
    return precision, features


def edge_band_view(tag, shown):
    """The cells displayed in the band of an object cut by the acquisition edge, with the display the app gives them.

    The rule is the app's (assemble_pubapp_sources.reparent_edge_zone, owner 2026-12-07): the nearest counted Islet or
    Cluster band the cell belongs to (scientific memberships), by the distance of its centroid to that object's core,
    else the tissue. A cell held by a core keeps it, and only its displayed object and region change: QuPath keeps the
    core of an edge-cut object with its cells, so that it shows what is excluded, and only the band goes. shown: the
    inventory's assigned_core_uuid and PARENT_FIELDS as strings ('' for none), indexed by cell UUID. Returns the
    PARENT_FIELDS those cells take, indexed by cell UUID in order."""
    import numpy as np
    import pandas as pd
    import shapely
    rows = object_calls.donor(tag)
    edge = rows.index[rows.disposition.eq(EDGE)]
    cut = rows.index[rows.disposition.eq(EDGE) & rows.final_class.isin(BANDED)]
    names = set(rows.loc[cut, "final_name"])
    zone = shown.index[(shown.native_parent_kind.eq("peri") & shown.display_parent.isin(cut))
                       | (shown.display_region.eq("peri") & shown.display_name.isin(names))].sort_values()
    objects = pd.read_parquet(NEW / "objects" / (tag + ".parquet"), columns=["new_class", "new_name"])
    assert set(objects.index) == set(rows.index[rows.final_class.notna()]), tag
    owners = objects.index[objects.new_class.isin(BANDED) & ~objects.index.isin(edge)]
    members = pd.read_parquet(NEW / "memberships" / (tag + ".parquet"), columns=["cell_uuid", "endocrine_object_uuid", "region"])
    found = members.loc[members.region.eq("peri") & members.cell_uuid.isin(zone) & members.endocrine_object_uuid.isin(owners),
                        ["cell_uuid", "endocrine_object_uuid"]].copy()
    centroids = pd.read_parquet(NEW / "spatial_cells" / (tag + ".parquet"), columns=["x_um", "y_um"])
    cores = pd.read_parquet(NEW / "geometry" / (tag + ".parquet"), columns=["core_wkb"])
    assert zone.isin(centroids.index).all(), tag
    points = shapely.points(centroids.loc[found.cell_uuid, ["x_um", "y_um"]].to_numpy() / PIXEL_UM)
    found["distance"] = shapely.distance(points, shapely.from_wkb(cores.loc[found.endocrine_object_uuid, "core_wkb"].to_numpy()))
    nearest = (found.sort_values(["distance", "endocrine_object_uuid"]).drop_duplicates("cell_uuid")
               .set_index("cell_uuid").endocrine_object_uuid.reindex(zone))
    view = shown.loc[zone, PARENT_FIELDS].copy()
    held = view.native_parent_kind.eq("core")
    peri = nearest.notna()
    view["native_parent_kind"] = view.native_parent_kind.where(held, pd.Series(np.where(peri, "peri", "tissue"), index=zone))
    view["display_parent"] = view.display_parent.where(held, nearest.fillna(""))
    view["display_region"] = np.where(peri, "peri", "tissue")
    view["display_name"] = nearest.map(objects.new_name).fillna("").astype(str)
    assert not view.display_parent[~held].isin(cut).any() and not view.display_name.isin(names).any(), tag
    return view.rename_axis("cell_uuid")


def _inputs(tag):
    import pandas as pd
    precision, features = _setup()
    receipt_path = NEW / "receipts" / (tag + ".json")
    receipt = load(receipt_path)
    for kind in ["geometry", "objects", "memberships", "spatial_cells"]:
        assert digest(NEW / kind / (tag + ".parquet")) == receipt["files_sha256"][kind], (tag, kind)
    proof = precision.build(tag)
    assert not any(region["final_membership_differences"] for region in proof["regions"]), tag
    summary = features.build(tag)
    calls = object_calls.calls()
    calls = calls.loc[calls.donor.eq(tag)].sort_index()
    geometry_changed = set(object_calls.geometry_changed(tag))
    objects = []
    for uid, r in calls.iterrows():
        gone, edge = r.disposition in GONE, r.disposition == EDGE
        assert gone == pd.isna(r.final_class) and (gone or edge) == pd.isna(r.counted_class), uid
        assert not edge or (r.final_class == r.served_class and r.final_name == r.served_name and r.outline == "object"), uid
        # Counted Islets and Clusters have a band; an object cut by the acquisition edge shows none.
        banded = not gone and not edge and r.final_class in BANDED
        reshaped = r.outline == "single_cell"
        single = not pd.isna(r.counted_class) and r.counted_class == "EndocrineSingle"
        assert reshaped == (single and not pd.isna(r.single_cell_uuid) and r.core_cells_all > 1), uid
        objects.append(dict(
            object_uuid=uid, served_class=r.served_class, served_name=r.served_name,
            final_class=None if gone else r.final_class, final_name=None if gone else r.final_name,
            disposition=r.disposition, qc_endocrine_core_cells=int(r.qc_endocrine_core_cells),
            core_geometry_edited=uid in geometry_changed,
            merged_into_uuid=str(r.merged_into_uuid) if r.disposition == MERGED else None,
            outline_cell_uuid=str(r.single_cell_uuid) if reshaped else None,
            band_uuid=str(uuid.uuid5(BAND_NAMESPACE, uid)) if banded and r.served_class not in BANDED else None))
    # Cells move from where the served cell table, which the owner's project was certified with, puts them to where
    # this generation's puts them. (The spatial delta also lists the moves of the 12 retirements, which the project
    # already has.)
    certified = {row["donor"]: row for row in load(SERVED / "verified.json")["donors"]}[tag]
    before_file, after_file = SERVED_TYPING / "inventory" / (tag + ".parquet"), TYPING / "inventory" / (tag + ".parquet")
    assert digest(before_file) == certified["typing_sha256"], tag
    assert digest(after_file) == load(TYPING / "READY.json")["donors"][tag]["inventory_sha256"], tag
    columns = ["assigned_core_uuid", *PARENT_FIELDS]
    before = pd.read_parquet(before_file, columns=columns).fillna("").astype(str)
    after = pd.read_parquet(after_file, columns=columns).fillna("").astype(str)
    assert before.index.is_unique and before.index.equals(after.index), tag
    # The cells displayed in the band of an edge-cut object take the display the app gives them.
    edge_band = edge_band_view(tag, after)
    after.loc[edge_band.index, PARENT_FIELDS] = edge_band[PARENT_FIELDS]
    moved = before.index[(before[PARENT_FIELDS] != after[PARENT_FIELDS]).any(axis=1)]
    parents = pd.concat([before.loc[moved].add_prefix("previous_"), after.loc[moved].add_prefix("final_")], axis=1)
    parents = parents.rename_axis("cell_uuid").reset_index()
    # The project holds the served cells' edge-adjusted eligibilities as cell metadata ('True' or 'False'). Where this
    # generation's image edge changed them (generation/image_edges.py: T1D_6563, whose channels hold valid data only
    # inside the audit's field), the apply step writes this generation's.
    flags = ["edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]
    was, now = pd.read_parquet(before_file, columns=flags), pd.read_parquet(after_file, columns=flags)
    assert was.index.equals(before.index) and now.index.equals(after.index), tag
    assert all(str(t) == "bool" for t in [*was.dtypes, *now.dtypes]), tag
    flipped = was.index[(was != now).any(axis=1)]
    edge_flags = pd.concat([was.loc[flipped].astype(str).set_axis(["previous_physical", "previous_nucleus"], axis=1),
                            now.loc[flipped].astype(str).set_axis(["final_physical", "final_nucleus"], axis=1)], axis=1)
    edge_flags = edge_flags.rename_axis("cell_uuid").reset_index()
    stage_record = load(STEP / "stage.json")
    rel = str(hierarchy(SOURCE, tag).relative_to(SOURCE))
    feature_file, precision_file = features.DEST / (tag + ".tsv.gz"), precision.OUT / (tag + ".tsv.gz")
    write(STEP / "inputs" / (tag + ".json"), dict(
        donor=tag, rule=object_calls.rule(), objects=objects, parents=parents.to_dict("records"),
        edge_flags=edge_flags.to_dict("records"), edge_band_cells=edge_band.reset_index().to_dict("records"),
        features=str(feature_file), precision=str(precision_file),
        feature_script=str(HERE / "check_native_object_features.groovy"), display_script=str(HERE / "native_display_precision.groovy"),
        source_hierarchy_sha256=stage_record["files"][rel]["sha256"], scientific_geometry_sha256=digest(NEW / "geometry" / (tag + ".parquet")),
        scientific_receipt_sha256=digest(receipt_path), feature_sha256=digest(feature_file), precision_sha256=digest(precision_file),
        object_call_sha256=object_calls.receipt_sha256(), features_summary=summary,
        precision_summary=dict(regions=proof["regions"], differences=proof["differences"])))
    print("INPUT", tag, len(objects), "objects", len(parents), "cell parents", len(edge_flags), "cell edge flags",
          len(edge_band), "cells of edge-cut bands", flush=True)
    return tag


def inputs(tags):
    for folder in ("inputs/precision", "inputs/features"):
        (STEP / folder).mkdir(parents=True, exist_ok=True)
    tags = tags or sorted(acquisitions())
    with concurrent.futures.ProcessPoolExecutor(4) as pool:
        list(pool.map(_inputs, tags))


def qupath(script, tag, args, receipt):
    """Run one QuPath script for one donor; stop it on an error line, and only the child process."""
    log = STEP / "logs" / (receipt.name + ".log")
    cmd = [os.environ["V33_QUPATH"], "script"]
    for a in args:
        cmd += ["-a", str(a)]
    options = ("-Xmx16g -XX:ActiveProcessorCount=3 -Djava.util.concurrent.ForkJoinPool.common.parallelism=2 "
               "-Djava.awt.headless=true -Djava.util.prefs.userRoot=" + str(STEP / "java-prefs" / tag))
    with log.open("w") as out:
        p = subprocess.Popen(cmd + [str(HERE / script)], env={**os.environ, "JAVA_TOOL_OPTIONS": options},
                             stdout=out, stderr=subprocess.STDOUT)
        try:
            until = time.monotonic() + 3600
            while p.poll() is None and not receipt.exists():
                time.sleep(1.5)
                if "[ERROR]" in log.read_text(errors="replace") or time.monotonic() > until:
                    raise RuntimeError(log.read_text(errors="replace")[-3000:])
            if not receipt.is_file():
                raise RuntimeError(log.read_text(errors="replace")[-3000:])
        finally:
            if p.poll() is None:
                try:
                    p.wait(5)
                except subprocess.TimeoutExpired:
                    p.terminate()
                    p.wait(15)
    print(tag, receipt.name, flush=True)


def _apply(tag):
    config = load(STEP / "inputs" / (tag + ".json"))
    qp = hierarchy(STAGE, tag)
    applied = RECEIPTS / (tag + ".apply.json")
    if not applied.exists():
        assert qp.stat().st_nlink == 1 and digest(qp) == config["source_hierarchy_sha256"], tag
        qupath("apply.groovy", tag, [STAGE, tag, STEP, "apply"], applied)
    for phase, script, args in [("native-measures", "apply.groovy", [STAGE, tag, STEP, "native-measures"]),
                                ("final", "reopen.groovy", [STAGE, tag, STEP, "final"]),
                                ("annotations", "verify_annotations.groovy", [SOURCE, STAGE, tag, STEP])]:
        receipt = RECEIPTS / (tag + "." + phase + ".json")
        if not receipt.exists():
            qupath(script, tag, args, receipt)
    return tag


def apply(tags, workers):
    tags = tags or sorted(acquisitions())
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(_apply, tags))


def tile_digest(tag):
    """Decode the registered image's physical tiles for a 32 x 32 field at its centre, in acquisition order."""
    import numpy as np
    import tifffile
    with tifffile.TiffFile(IMAGES / (tag + ".ome.tiff")) as tif:
        series = tif.series[0]
        assert series.axes == "CYX"
        nc, height, width = series.shape
        field = np.empty((nc, 32, 32), dtype=">u2")
        x0, y0 = width // 2, height // 2
        for ch, page in enumerate(series.pages):
            tw, th = page.keyframe.tilewidth, page.keyframe.tilelength
            tiles = math.ceil(width / tw)
            for y in range(y0 // th, (y0 + 31) // th + 1):
                for x in range(x0 // tw, (x0 + 31) // tw + 1):
                    idx = y * tiles + x
                    tif.filehandle.seek(page.dataoffsets[idx])
                    raw = tif.filehandle.read(page.databytecounts[idx])
                    val = page.decode(raw, idx)[0][0, :, :, 0]
                    x1, x2 = max(x0, x * tw), min(x0 + 32, (x + 1) * tw)
                    y1, y2 = max(y0, y * th), min(y0 + 32, (y + 1) * th)
                    field[ch, y1 - y0:y2 - y0, x1 - x0:x2 - x0] = val[y1 - y * th:y2 - y * th, x1 - x * tw:x2 - x * tw]
        return hashlib.sha256(field.tobytes()).hexdigest()


def _certify(tag):
    import pandas as pd
    config = load(STEP / "inputs" / (tag + ".json"))
    applied, measures = load(RECEIPTS / (tag + ".apply.json")), load(RECEIPTS / (tag + ".native-measures.json"))
    sample, parity = load(RECEIPTS / (tag + ".final.json")), load(RECEIPTS / (tag + ".annotations.json"))
    acq = acquisitions()[tag]
    assert tile_digest(tag) == sample["registered_sample_sha256"] and sample["channels"] == acq["channels"], tag
    proof = load(NEW / "receipts" / (tag + ".json"))
    assert digest(NEW / "receipts" / (tag + ".json")) == config["scientific_receipt_sha256"], tag
    assert sample["cells"] == proof["cells"] == measures["cells"] == applied["cells"] == parity["cells"], tag
    assert applied["edge_display_fills"] == measures["edge_display_fills"] == parity["edge_display_fills"], tag
    assert applied["excluded_display_fills"] == parity["excluded_display_fills"], tag
    assert applied["object_rings"] == measures["object_rings"] == parity["object_rings"] == 0, tag
    # Every cell's class, parent, displayed object and region, and edge flags, against the typing inventory.
    cells = pd.read_csv(RECEIPTS / (tag + ".final.cells.tsv.gz"), sep="\t", keep_default_na=False, dtype="str").set_index("cell_uuid")
    fields = ["native_class", "native_parent_kind", "display_parent", "display_name", "display_region",
              "edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]
    inventory_file = TYPING / "inventory" / (tag + ".parquet")
    assert digest(inventory_file) == load(TYPING / "READY.json")["donors"][tag]["inventory_sha256"], tag
    expected = pd.read_parquet(inventory_file, columns=fields + ["assigned_core_uuid"])
    assert expected.index.is_unique and cells.index.is_unique and len(expected) == len(cells) == proof["cells"], tag
    # The cells displayed in the band of an edge-cut object show the display the app gives them: the one the inputs
    # recorded, derived again here from the scientific tables. Its new peri parents are counted bands the cell belongs
    # to, and a cell it shows in the tissue belongs to none; no cell is left in a band that is not shown.
    band = edge_band_view(tag, expected[["assigned_core_uuid", *PARENT_FIELDS]].fillna("").astype(str))
    recorded = pd.DataFrame(config["edge_band_cells"], columns=["cell_uuid", *PARENT_FIELDS]).set_index("cell_uuid").sort_index()
    assert recorded.index.equals(band.index) and recorded.astype(str).equals(band.astype(str)), tag
    members = pd.read_parquet(NEW / "memberships" / (tag + ".parquet"), columns=["cell_uuid", "endocrine_object_uuid", "region"])
    members = members.loc[members.region.eq("peri") & members.cell_uuid.isin(band.index)]
    owner_bands = set(object_calls.donor(tag).loc[lambda f: f.counted_class.isin(BANDED)].index)
    pairs = set(zip(members.cell_uuid, members.endocrine_object_uuid))
    in_band = band.loc[band.native_parent_kind.eq("peri")]
    assert in_band.display_parent.isin(owner_bands).all() and all(pair in pairs for pair in zip(in_band.index, in_band.display_parent)), tag
    alone = band.index[band.display_region.eq("tissue")]
    assert not members.loc[members.cell_uuid.isin(alone), "endocrine_object_uuid"].isin(owner_bands).any(), tag
    expected[PARENT_FIELDS] = expected[PARENT_FIELDS].astype(object)
    expected.loc[band.index, PARENT_FIELDS] = band[PARENT_FIELDS]
    cut = object_calls.donor(tag).loc[lambda f: f.disposition.eq(EDGE) & f.final_class.isin(BANDED)]
    shown = expected[PARENT_FIELDS].fillna("").astype(str)
    assert not (shown.native_parent_kind.eq("peri") & shown.display_parent.isin(cut.index)).any(), tag
    assert not (shown.display_region.eq("peri") & shown.display_name.isin(set(cut.final_name))).any(), tag
    expected = expected.loc[cells.index]
    for name, column in zip(cells.columns, fields):
        want = expected[column].fillna("").astype(str)
        if name in ("physical", "nuclear"):
            want, cells[name] = want.str.lower(), cells[name].str.lower()
        mismatch = cells[name] != want
        assert not mismatch.any(), (tag, name, int(mismatch.sum()), cells[name][mismatch].head(5).to_dict(), want[mismatch].head(5).to_dict())
    # The objects of the scientific tables, by their names and classes there. Counted objects show their class; an
    # object cut by the acquisition edge shows its exclusion class and keeps its served class and name; an object
    # without a qualifying cell shows the other exclusion class, holds nothing and is not in the scientific tables.
    geometry = pd.read_parquet(NEW / "geometry" / (tag + ".parquet"), columns=["new_name", "new_class"])
    current = pd.DataFrame(sample["cores"]).set_index("uuid").sort_index()
    assert current.index.is_unique and geometry.index.is_unique and current.index.equals(geometry.sort_index().index), tag
    assert (current.name == geometry.loc[current.index, "new_name"]).all() and (current.type == geometry.loc[current.index, "new_class"]).all(), tag
    calls = object_calls.calls()
    calls = calls.loc[calls.donor.eq(tag)]
    counted = calls.loc[calls.counted_class.notna()]
    edge = calls.loc[calls.disposition.eq(EDGE)]
    assert set(counted.index) | set(edge.index) == set(current.index), tag
    assert (current.shown.loc[counted.index] == counted.counted_class).all() and current.disposition.loc[counted.index].eq("").all(), tag
    assert current.shown.loc[edge.index].eq(EXCLUDED[EDGE][0]).all() and current.disposition.loc[edge.index].eq(EDGE).all(), tag
    assert (current.type.loc[edge.index] == edge.served_class).all() and (current.name.loc[edge.index] == edge.served_name).all(), tag
    # A counted Single holds one cell, and one that took its cell's outline holds that cell.
    singles = counted.index[counted.counted_class.eq("EndocrineSingle")]
    assert current.cells.loc[singles].eq(1).all(), (tag, int(current.cells.loc[singles].ne(1).sum()))
    reshaped = calls.loc[calls.outline.eq("single_cell")]
    took = current.loc[current.outline_cell_uuid.ne("")]
    assert set(took.index) == set(reshaped.index) and (took.outline_cell_uuid == reshaped.single_cell_uuid.loc[took.index]).all(), tag
    assert parity["outlines_from_cells"] == len(reshaped), tag
    kept = calls.loc[calls.disposition.isin(GONE)]
    listed = pd.DataFrame(sample["unclassed"], columns=["uuid", "name", "type", "served_class", "disposition", "cells",
                                                        "qc_endocrine_core_cells"]).set_index("uuid")
    assert set(listed.index) == set(kept.index), tag
    if len(kept):
        listed = listed.loc[kept.index]
        assert (listed.name == kept.served_name).all() and (listed.type == kept.disposition.map(lambda d: EXCLUDED[d][0])).all(), tag
        assert (listed.served_class == kept.served_class).all() and (listed.disposition == kept.disposition).all(), tag
        assert listed.cells.eq(0).all(), tag
        assert (listed.qc_endocrine_core_cells == kept.qc_endocrine_core_cells.astype(int).astype(str)).all(), tag
    assert applied["excluded_classes"] == {k: v[0] for k, v in EXCLUDED.items()}, tag
    assert applied["acquisition_edge_cut"] == len(edge) and applied["single_cell_outlines"] == len(reshaped), tag
    assert applied["edge_flags"] == measures["edge_flags"] == len(config["edge_flags"]), tag
    roster = pd.read_csv(RUN / "retired_clusters.csv")
    unserved = set(roster.loc[roster.donor.eq(tag), "object_uuid"]) | set(kept.index)
    assert unserved.isdisjoint(current.index) and unserved.isdisjoint(expected.assigned_core_uuid.dropna()), tag
    # The edited hierarchy is a separate file, changed from its source, and the annotation comparison agrees.
    staged, source = hierarchy(STAGE, tag), hierarchy(SOURCE, tag)
    assert staged.stat().st_nlink == 1 and not os.path.samefile(staged, source), tag
    checksum = digest(staged)
    assert checksum != config["source_hierarchy_sha256"], tag    # every object now records its count of cells
    assert parity["annotations"] == sample["annotations"] == measures["annotations"], tag
    assert len(parity["removed"]) == applied["bands_removed"] and len(parity["added"]) == applied["bands_added"], tag
    assert all(row["changed"] == 0 for row in measures["distances"].values()), tag
    # Bands: the counted Islets and Clusters; those of edge-cut objects are not shown.
    owners = sorted(counted.index[counted.counted_class.isin(BANDED)].astype(str))
    assert sample["band_owners"] == owners, tag
    islets_clusters = len(owners)
    assert applied["edge_bands_removed"] == int(edge.final_class.isin(BANDED).sum()), tag
    assert sample["peri"] == measures["features"]["bands"] == measures["bands"] == islets_clusters, tag
    assert len(current) == measures["features"]["cores"] == proof["objects"], tag
    classes = dict(Counter(current.type))
    assert {k: v for k, v in measures["classes"].items() if k not in GONE} == classes, tag
    counted_classes = dict(Counter(counted.counted_class))
    assert measures["counted_classes"] == counted_classes, tag
    return dict(donor=tag, entry_id=acq["entry_id"], cells=len(cells), objects=len(current), classes=classes,
                counted_classes=counted_classes, acquisition_edge_cut=len(edge), single_cell_outlines=len(reshaped),
                edge_display_fills=applied["edge_display_fills"], excluded_display_fills=applied["excluded_display_fills"],
                no_qc_endocrine_cell=int(kept.disposition.eq(NONE).sum()), staining_artifact=int(kept.disposition.eq(ARTIFACT).sum()),
                merged_into_core=int(kept.disposition.eq(MERGED).sum()),
                peri=sample["peri"], annotations=sample["annotations"], edge_bands_removed=applied["edge_bands_removed"],
                edge_band_cells=len(band),
                bands_added=applied["bands_added"], bands_removed=applied["bands_removed"], bands_reshaped=parity["bands_reshaped"],
                class_changes=applied["class_changes"], updated_cell_parents=len(config["parents"]),
                updated_cell_edge_flags=len(config["edge_flags"]),
                source_sha256=config["source_hierarchy_sha256"], hierarchy_sha256=checksum,
                geometry_sha256=config["scientific_geometry_sha256"], typing_sha256=digest(inventory_file), source_ome_sha256=acq["sha256"],
                native_pixel_sample_sha256=sample["registered_sample_sha256"])


def certify():
    science = load(NEW / "READY.json")
    tags = sorted(acquisitions())
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(_certify, tags))
    keys = ["cells", "objects", "no_qc_endocrine_cell", "staining_artifact", "merged_into_core", "acquisition_edge_cut", "single_cell_outlines",
            "peri", "annotations", "bands_added", "bands_removed", "edge_bands_removed", "edge_band_cells", "edge_display_fills", "excluded_display_fills", "class_changes",
            "updated_cell_parents", "updated_cell_edge_flags"]
    totals = {k: sum(r[k] for r in rows) for k in keys}
    final, shown = object_calls.totals(), object_calls.counted_totals()
    calls = object_calls.calls()
    assert len(rows) == 20 and totals["cells"] == science["cells"] and totals["objects"] == science["objects"]
    assert totals["objects"] == final["islets"] + final["clusters"] + final["singles"] and totals["peri"] == object_calls.counted_owners()
    assert totals["no_qc_endocrine_cell"] == int(calls.disposition.eq(NONE).sum())
    assert totals["staining_artifact"] == int(calls.disposition.eq(ARTIFACT).sum())
    assert totals["merged_into_core"] == int(calls.disposition.eq(MERGED).sum())
    assert totals["edge_bands_removed"] == int((calls.disposition.eq(EDGE) & calls.final_class.isin(BANDED)).sum())
    assert totals["acquisition_edge_cut"] == int(calls.disposition.eq(EDGE).sum())
    assert totals["single_cell_outlines"] == int(calls.outline.eq("single_cell").sum())
    counted_classes = dict(sum((Counter(r["counted_classes"]) for r in rows), Counter()))
    assert counted_classes == {"Islet": shown["islets"], "EndocrineCluster": shown["clusters"], "EndocrineSingle": shown["singles"]}
    result = dict(scope="QuPath review project with this generation's object call, before it is given to the owner",
                  rule=object_calls.rule(), code_revision=code_revision(), donors=rows, totals=totals,
                  classes=dict(sum((Counter(r["classes"]) for r in rows), Counter())), counted_classes=counted_classes,
                  excluded_classes={k: v[0] for k, v in EXCLUDED.items()},
                  object_call_sha256=object_calls.receipt_sha256(), scientific_ready_sha256=digest(NEW / "READY.json"),
                  typing_ready_sha256=digest(TYPING / "READY.json"), stage_sha256=digest(STEP / "stage.json"),
                  served_certificate_sha256=digest(SERVED / "verified.json"), project_descriptor_sha256=digest(STAGE / "project.qpproj"))
    write(STEP / "verified.json", result)
    write(STAGE / "review/current-release.json", {k: v for k, v in result.items() if k != "scope"})
    print("VERIFIED", totals, flush=True)


def check_fields(base):
    import csv
    acq = acquisitions()
    with (base / "review/fields.tsv").open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    found = set()
    for r in rows:
        tag = r["donor"]
        w, h, x, y = int(r["width"]), int(r["height"]), int(r["x"]), int(r["y"])
        assert w > 0 and h > 0 and 0 <= x < acq[tag]["width"] and 0 <= y < acq[tag]["height"], r
        assert (tag, r["view"], r["field"]) not in found
        found.add((tag, r["view"], r["field"]))
    assert {r["donor"] for r in rows} == set(acq)
    return len(rows)


def working():
    """Copy the certified project for the owner, keeping the certified copy as it is."""
    verified = STEP / "verified.json"
    assert verified.is_file() and not WORK.exists()
    subprocess.run(["cp", "-a", "--no-preserve=links", str(STAGE), str(WORK)], check=True)
    descriptor = load(STAGE / "project.qpproj")
    descriptor["uri"] = (owner_path() / "project.qpproj").as_uri()
    write(WORK / "project.qpproj", descriptor)
    files = project_files(STAGE)
    assert files == project_files(WORK)
    sums = {row["donor"]: row["hierarchy_sha256"] for row in load(verified)["donors"]}

    def same(rel):
        a, b = STAGE / rel, WORK / rel
        assert not os.path.samefile(a, b) and b.stat().st_nlink == 1, rel
        if rel == "project.qpproj":
            return load(b) == descriptor
        return digest(a) == digest(b)
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        assert all(pool.map(same, files))
    assert all(digest(hierarchy(WORK, tag)) == sums[tag] for tag in sums)
    bookmarks = check_fields(WORK)
    assert bookmarks == check_fields(SOURCE)
    write(STEP / "working-copy.json", dict(working_directory=str(WORK), owner=str(owner_path()), verified_sha256=digest(verified),
                                           project_descriptor_sha256=digest(WORK / "project.qpproj"), checked_files=len(files),
                                           bookmarks=bookmarks, bookmarks_sha256=digest(WORK / "review/fields.tsv")))
    print("Working copy", WORK, len(files), "files", bookmarks, "bookmarks", flush=True)


def repoint(link, target):
    """Replace a symbolic link in one rename, so the path always names one complete project."""
    tmp = link.with_name(link.name + ".next")
    assert not os.path.lexists(tmp), tmp
    os.symlink(target, tmp, target_is_directory=True)
    os.replace(tmp, link)


def require_qupath_closed():
    processes = subprocess.run(["ps", "-u", str(os.getuid()), "-o", "pid=,comm=,args="],
                               check=True, capture_output=True, text=True)
    active = []
    for row in processes.stdout.splitlines():
        pid, command, *args = row.split(maxsplit=2)
        if (command.casefold().startswith("qupath")
                or (command in {"java", "javaw"} and args and "qupath.QuPath" in args[0].split())):
            active.append(pid)
    if active:
        raise RuntimeError(f"Close QuPath before changing the owner project path (processes: {', '.join(active)})")


def promote(mode):
    owner = owner_path()
    record = STEP / "owner-exchange.json"
    certificate_path = STEP / "verified.json"
    staged = load(STEP / "stage.json")
    if mode == "rollback":
        exchange = load(record)
        assert exchange["verified_sha256"] == digest(certificate_path), "Candidate certificate changed after exchange"
        require_qupath_closed()
        assert owner.is_symlink() and owner.resolve() == WORK.resolve()
        previous = (owner.parent / exchange["previous_target"]).resolve()
        assert previous == Path(staged["open_project"]) and previous.is_dir(), previous
        current = compare_owner_project(WORK, certificate_path)
        prior = compare_owner_project(previous, Path(staged["open_project_certificate"]))
        assert prior["certificate_sha256"] == staged["open_project_certificate_sha256"]
        require_qupath_closed()
        assert owner.is_symlink() and owner.resolve() == WORK.resolve()
        for path, state in [(WORK, current), (previous, prior)]:
            assert state["files"] == {rel: stat(path / rel) for rel in project_files(path)}, path
        repoint(owner, exchange["previous_target"])
        assert owner.resolve() == previous
        print("The owner's project path names", exchange["previous_target"], "again; the new copy is kept.", flush=True)
        return
    note = load(STEP / "working-copy.json")
    assert note["verified_sha256"] == digest(certificate_path) and note["project_descriptor_sha256"] == digest(WORK / "project.qpproj")
    open_project = Path(staged["open_project"])
    certificate = Path(staged["open_project_certificate"])
    assert owner.is_symlink() and owner.resolve() == open_project and os.readlink(owner) == staged["owner_target"]
    assert digest(certificate) == staged["open_project_certificate_sha256"], "The owner certificate changed after staging"
    if mode == "exchange":
        require_qupath_closed()
    files = {rel: stat(open_project / rel) for rel in project_files(open_project)}
    if files != staged["open_project_files"]:
        # QuPath can save on close. Recheck the new state against the same certificate rather than dropping the guard.
        check = compare_owner_project(open_project, certificate)
        assert check["certificate_sha256"] == staged["open_project_certificate_sha256"]
        write(STEP / "owner-final-check.json", dict(stage_sha256=digest(STEP / "stage.json"), **check))
        files = check["files"]
    assert files == {rel: stat(open_project / rel) for rel in project_files(open_project)}, "The owner's project changed while checked"
    if mode == "check":
        print("The certified copy is ready; the current owner hierarchy matches its certificate.", flush=True)
        return
    candidate = compare_owner_project(WORK, certificate_path)
    assert candidate["certificate_sha256"] == note["verified_sha256"]
    assert all(proof["method"] == "sha256" for proof in candidate["donors"].values()), "Working copy was saved before exchange"
    require_qupath_closed()
    assert owner.is_symlink() and owner.resolve() == open_project and os.readlink(owner) == staged["owner_target"]
    assert files == {rel: stat(open_project / rel) for rel in project_files(open_project)}
    assert candidate["files"] == {rel: stat(WORK / rel) for rel in project_files(WORK)}
    previous = os.readlink(owner)
    repoint(owner, WORK)
    assert owner.resolve() == WORK.resolve() and digest(owner / "project.qpproj") == note["project_descriptor_sha256"]
    write(record, dict(owner=str(owner), previous_target=previous, working_project=str(WORK),
                       verified_sha256=note["verified_sha256"], project_descriptor_sha256=note["project_descriptor_sha256"]))
    print("The owner's project path now names", WORK, "; the previous project is kept at", previous, flush=True)


def _readback(tag):
    owner = owner_path()
    out = RECEIPTS / (tag + ".owner.json")
    if not out.exists():
        qupath("reopen.groovy", tag, [owner, tag, STEP, "owner"], out)
    observed, reference = load(out), load(RECEIPTS / (tag + ".final.json"))
    bookmarks = observed.pop("review_bookmarks")
    for record in (observed, reference):
        record["cores"] = sorted(record["cores"], key=lambda row: row["uuid"])
        record["unclassed"] = sorted(record["unclassed"], key=lambda row: row["uuid"])
    assert observed == reference, (tag, [k for k in reference if observed.get(k) != reference[k]])
    pair = [RECEIPTS / (tag + "." + phase + ".cells.tsv.gz") for phase in ("owner", "final")]
    if digest(pair[0]) != digest(pair[1]):
        import pandas as pd
        new, old = [pd.read_csv(f, sep="\t", keep_default_na=False).set_index("cell_uuid").sort_index() for f in pair]
        pd.testing.assert_frame_equal(new, old)
    return dict(donor=tag, bookmarks=bookmarks, cells=observed["cells"], annotations=observed["annotations"],
                objects=len(observed["cores"]), unclassed=len(observed["unclassed"]),
                hierarchy_sha256=digest(hierarchy(owner, tag)), registered_sample_sha256=observed["registered_sample_sha256"])


def readback(workers):
    owner = owner_path()
    note, exchange = load(STEP / "working-copy.json"), load(STEP / "owner-exchange.json")
    assert owner.is_symlink() and owner.resolve() == WORK.resolve()
    assert note["project_descriptor_sha256"] == exchange["project_descriptor_sha256"] == digest(owner / "project.qpproj")
    tags = sorted(acquisitions())
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(_readback, tags))
    verified = {row["donor"]: row["hierarchy_sha256"] for row in load(STEP / "verified.json")["donors"]}
    assert all(row["hierarchy_sha256"] == verified[row["donor"]] for row in rows)
    assert len(rows) == 20 and sum(row["bookmarks"] for row in rows) == note["bookmarks"]
    write(STEP / "owner-readback.json", dict(project=str(owner / "project.qpproj"), project_sha256=digest(owner / "project.qpproj"),
                                            previous_project=exchange["previous_target"], verified_sha256=digest(STEP / "verified.json"),
                                            owner_exchange_sha256=digest(STEP / "owner-exchange.json"), donors=rows))
    print("Reopened", len(rows), "hierarchies through", owner, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("command", choices=["stage", "inputs", "apply", "certify", "working", "promote", "readback"])
    parser.add_argument("mode", nargs="?", choices=["check", "exchange", "rollback"])
    parser.add_argument("--donors", nargs="*", default=[])
    parser.add_argument("--workers", type=int, default=4)
    a = parser.parse_args()
    assert (a.command == "promote") == (a.mode is not None), "promote takes check, exchange or rollback"
    if a.command == "stage":
        stage()
    elif a.command == "inputs":
        inputs(a.donors)
    elif a.command == "apply":
        apply(a.donors, a.workers)
    elif a.command == "certify":
        certify()
    elif a.command == "working":
        working()
    elif a.command == "promote":
        promote(a.mode)
    else:
        readback(a.workers)


if __name__ == "__main__":
    main()
