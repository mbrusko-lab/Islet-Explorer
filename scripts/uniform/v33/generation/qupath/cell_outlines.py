"""Export certified whole-cell outlines in native coordinates, without saving a QuPath hierarchy.

A Single holds exactly one cell, and an object that the object call makes a Single takes the outline of its one
QC-passing endocrine intra cell (owner, 2026-12-07; endocrine_object_call.py). Cell outlines exist only in the QuPath
project. This step reads the served generation's certified project (output/v33_recompute_20261204/qupath/
owner-working-project) without saving it: each donor's hierarchy must match its certificate before and after the
read. For every donor it writes the level-0 pixel outline of each intra cell (assigned to an endocrine object) that
passes cell QC and carries one of the four endocrine identities. With --geometry-run, also export all
segmentations whose envelopes touch a geometry part's bounding box, regardless of type, assignment or QC.
With --merge-screen, include each screened group's bounding box so space between merged parts is covered.

  OUT/<donor>.parquet   cell_uuid, cell_wkb, area_px
  OUT/cell_outlines.json  inputs, counts and output hashes

Usage: cell_outlines.py --inventory DIR --vocabulary FILE [--geometry-run DIR [--merge-screen DIR]]
                        [--out NEW_DIR] [--workers N].
Environment: the generation's variables (roots.py) and V33_QUPATH. Run with the typing Python.
"""
import argparse
import concurrent.futures
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import shapely

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import roots  # noqa: E402
from qupath_step import qupath  # noqa: E402

SERVED = roots.OUTPUT / "v33_recompute_20261204/qupath"
PROJECT = SERVED / "owner-working-project"
OUT = roots.RUN / "cell_outlines"
CELL_COLUMNS = ["assigned_core_uuid", "qc_typing_eligible", "phenotype"]


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def endocrine_labels(vocabulary):
    labels = [label for label, broad in vocabulary["terminal_to_broad"].items() if broad == "Endocrine"]
    if len(set(labels)) != 4:
        raise ValueError(f"Expected the four endocrine identities, found {labels}")
    return labels


def qualifying(cells, labels):
    """Intra cells that pass cell QC and carry an endocrine identity: the cells that set an object's class."""
    passed = cells.qc_typing_eligible.astype("boolean").fillna(False).astype(bool)
    return cells.index[cells.assigned_core_uuid.notna() & passed & cells.phenotype.isin(labels)]


def scope(tag, run, groups, screened_geometry_sha, output_dir):
    """Hash-bind the complete geometry used to select pre-QC detections by their ROI envelopes."""
    file = run / "scientific/geometry" / f"{tag}.parquet"
    receipt = run / "scientific/anatomy_receipts" / f"{tag}.json"
    checksum = digest(file)
    if checksum != json.loads(receipt.read_text())["geometry_sha256"]:
        raise ValueError(f"{tag}: outline selection geometry differs from its anatomy receipt")
    if screened_geometry_sha is not None and checksum != screened_geometry_sha:
        raise ValueError(f"{tag}: outline selection geometry differs from its merge screen")
    frame = pd.read_parquet(file, columns=["core_wkb"])
    if not frame.index.is_unique:
        raise ValueError(f"{tag}: repeated core UUID in outline selection geometry")
    shapes = shapely.from_wkb(frame.core_wkb.to_numpy())
    if not (shapely.is_valid(shapes).all() and (shapely.area(shapes) > 0).all()):
        raise ValueError(f"{tag}: invalid or empty core in outline selection geometry")
    parts = shapely.bounds(shapely.get_parts(shapes))
    envelopes = []
    for members in groups:
        selected = frame.index.get_indexer(members)
        if (selected < 0).any():
            raise ValueError(f"{tag}: a screened merge source lacks certified geometry")
        envelopes.append(shapely.total_bounds(shapes[selected]))
    bounds = np.vstack([parts, envelopes]) if envelopes else parts
    path = output_dir / "lists" / f"{tag}.bounds.tsv"
    pd.DataFrame(bounds, columns=["xmin", "ymin", "xmax", "ymax"]).to_csv(path, sep="\t", index=False)
    return path, dict(geometry_sha256=checksum, bounds_sha256=digest(path), parts=len(parts),
                      merge_envelopes=len(envelopes))


def merge_screen(folder, geometry_run, run, tags):
    """Read witnessed merge groups from the same sealed geometry, class call and image edge."""
    manifest = folder / "receipt.json"
    checksum = digest(manifest)
    proof = json.loads(manifest.read_text())
    crosswalk = folder / "merge_crosswalk_preview.csv"
    if (proof["scope"] != "review_only" or set(proof["donors"]) != set(tags)
            or proof["object_call_sha256"] != digest(run / "object_call/object_calls.json")
            or proof["image_edge_sha256"] != digest(run / "image_edge/verification.json")
            or proof["outputs"][crosswalk.name] != digest(crosswalk)):
        raise ValueError("Merge screen does not match the sealed outline selection run")
    rows = pd.read_csv(crosswalk, dtype={"donor": str, "survivor_uuid": str, "source_uuid": str})
    keys = ["donor", "survivor_uuid", "source_uuid"]
    if rows[keys].isna().any().any() or rows.duplicated(["donor", "source_uuid"]).any() or not set(rows.donor) <= set(tags):
        raise ValueError("Invalid merge screen source UUIDs")
    donors = {}
    for tag in tags:
        report = proof["donors"][tag]
        geometry = geometry_run / "scientific/geometry" / f"{tag}.parquet"
        anatomy = geometry_run / "scientific/anatomy_receipts" / f"{tag}.json"
        geometry_sha = digest(geometry)
        if (geometry_sha != json.loads(anatomy.read_text())["geometry_sha256"]
                or report["geometry_sha256"] != geometry_sha):
            raise ValueError(f"{tag}: merge screen differs from the certified geometry")
        groups = []
        for owner, members in rows.loc[rows.donor.eq(tag)].groupby("survivor_uuid"):
            ids = members.source_uuid.tolist()
            if owner not in ids or len(ids) < 2 or not members["size"].eq(len(ids)).all():
                raise ValueError(f"{tag}: invalid screened merge group {owner}")
            groups.append(ids)
        if len(groups) != report["groups"] or sum(len(ids) - 1 for ids in groups) != report["absorbed"]:
            raise ValueError(f"{tag}: merge groups differ from the screen receipt")
        donors[tag] = (groups, report["geometry_sha256"])
    return donors, checksum


def export(task):
    tag, inventory, labels, entry, certified, geometry_run, groups, screened_geometry_sha, output_dir = task
    hierarchy = PROJECT / "data" / str(entry) / "data.qpdata"
    if digest(hierarchy) != certified:
        raise RuntimeError(f"{tag}: the served project's hierarchy differs from its certificate")
    cells = pd.read_parquet(inventory / f"{tag}.parquet", columns=CELL_COLUMNS)
    wanted = sorted(qualifying(cells, labels))
    listed = output_dir / "lists" / f"{tag}.tsv.gz"
    pd.DataFrame({"cell_uuid": wanted}).to_csv(listed, index=False, sep="\t")
    raw = output_dir / "raw" / f"{tag}.tsv.gz"
    bounds, selection = (scope(tag, geometry_run, groups, screened_geometry_sha, output_dir)
                         if geometry_run else (None, None))
    # Do not reuse a raw export that was written with a different spatial scope.
    raw.unlink(missing_ok=True)
    qupath("export_cell_outlines.groovy", tag, [PROJECT, tag, listed, raw, entry, bounds or "-"], raw)
    if digest(hierarchy) != certified:
        raise RuntimeError(f"{tag}: the served project's hierarchy changed while it was read")
    table = pd.read_csv(raw, sep="\t", dtype={"cell_uuid": str, "cell_wkb_hex": str})
    if (not table.cell_uuid.is_unique or set(wanted) - set(table.cell_uuid) or
            not table.cell_uuid.isin(cells.index).all() or (selection is None and len(table) != len(wanted))):
        raise RuntimeError(f"{tag}: the exported cells differ from the listed cells")
    shapes = shapely.from_wkb(table.cell_wkb_hex.map(bytes.fromhex).to_numpy())
    if not (shapely.is_valid(shapes).all() and (shapely.area(shapes) > 0).all()):
        raise RuntimeError(f"{tag}: an exported outline is invalid or empty")
    if not (abs(shapely.area(shapes) - table.area_px.to_numpy()) <= 1e-6 * table.area_px.to_numpy()).all():
        raise RuntimeError(f"{tag}: an exported area differs from its outline")
    out = pd.DataFrame({"cell_uuid": table.cell_uuid, "cell_wkb": shapely.to_wkb(shapes),
                        "area_px": table.area_px.astype(float)}).sort_values("cell_uuid", ignore_index=True)
    out.to_parquet(output_dir / f"{tag}.parquet", index=False, compression="zstd")
    return tag, dict(cells=len(out), inventory_sha256=digest(inventory / f"{tag}.parquet"), hierarchy_sha256=certified,
                     list_sha256=digest(listed), raw_sha256=digest(raw),
                     outlines_sha256=digest(output_dir / f"{tag}.parquet"),
                     **({} if selection is None else dict(
                         selection=selection, qualifying_intra=len(wanted),
                         not_qc_eligible=int((~cells.qc_typing_eligible.reindex(table.cell_uuid)
                                              .astype("boolean").fillna(False)).sum()))))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inventory", type=Path, required=True, help="typing inventory directory, one parquet per donor")
    parser.add_argument("--vocabulary", type=Path, required=True, help="app/shiny_app/config/v33_cell_labels.json")
    parser.add_argument("--geometry-run", type=Path, help="completed generation defining the pre-QC outline scope")
    parser.add_argument("--merge-screen", type=Path, help="certified neighbor screen of the geometry run")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--out", type=Path, default=OUT, help="new directory for the certified ROI export")
    args = parser.parse_args(argv)
    out = args.out.resolve()
    if out.exists() and any(out.iterdir()):
        parser.error(f"{out} already contains an outline export")
    if args.geometry_run and args.geometry_run.resolve() == roots.RUN:
        parser.error("--geometry-run must be a separate, completed generation")
    if args.merge_screen and not args.geometry_run:
        parser.error("--merge-screen requires --geometry-run")
    labels = endocrine_labels(json.loads(args.vocabulary.read_text()))
    acquisitions = json.loads((SERVED / "inputs/native-acquisitions.json").read_text())
    certificate = {row["donor"]: row["hierarchy_sha256"] for row in json.loads((SERVED / "verified.json").read_text())["donors"]}
    tags = sorted(p.stem for p in args.inventory.glob("*.parquet"))
    if not tags or set(tags) != set(acquisitions) or set(tags) != set(certificate):
        raise ValueError("The inventory, the project and its certificate hold different donors")
    groups, merge_screen_sha = merge_screen(args.merge_screen, args.geometry_run, roots.RUN, tags) if args.merge_screen else ({}, None)
    for folder in ("lists", "raw"):
        (out / folder).mkdir(parents=True, exist_ok=True)
    (roots.RUN / "qupath/logs").mkdir(parents=True, exist_ok=True)
    tasks = [(tag, args.inventory, labels, acquisitions[tag]["entry_id"], certificate[tag], args.geometry_run,
              *groups.get(tag, ([], None)), out) for tag in tags]
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        donors = dict(pool.map(export, tasks))
    receipt = dict(source_project=str(PROJECT), certificate_sha256=digest(SERVED / "verified.json"),
                   vocabulary_sha256=digest(args.vocabulary), endocrine_labels=labels,
                   cells=sum(row["cells"] for row in donors.values()), donors=donors,
                   code_sha256={name: digest(HERE / name) for name in ("cell_outlines.py", "export_cell_outlines.groovy")})
    if merge_screen_sha is not None:
        receipt["merge_screen_sha256"] = merge_screen_sha
    (out / "cell_outlines.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("Exported", receipt["cells"], "cell outlines from", len(donors), "donors", flush=True)


if __name__ == "__main__":
    main()
