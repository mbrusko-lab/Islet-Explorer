"""Write a generation's image-edge folder: the 2026-12-02 edge audit, with the edge of each corrected image where its
data is valid (image_edge.py, image_edge_corrections.json).

Usage: correct_image_edge.py --audit AUDIT_DIR --out OUT_DIR [--corrections JSON]

For every donor the folder holds, in the audit's layout, fields/<donor>.geojson and .json (the visible field and its
5 µm inset), cells/<donor>.parquet (each cell's flags against them) and qupath-layers/<donor>.geojson (the field,
the inset, the reviewed Tissue and the analysis Tissue, the reviewed Tissue within the inset).

- A donor without a correction gets the audit's files, byte for byte.
- A corrected donor gets the audit's field cut to its valid-data box and the 5 µm inset of the cut field. Its cells
  are tested against them by the audit's cell rule, on the audit's cell and nucleus outlines (cell-outlines/, every
  cell within 256 px of a side of the image): at_visible_edge, outside_visible_inset and the two edge-adjusted
  eligibilities; every other column is the audit's. Its analysis Tissue is the reviewed Tissue within the new inset.

Before writing, the cell rule is replayed on every donor against the audit's own field and inset: it must give the
audit's flags exactly. Without --corrections (the served rule) every file is the audit's. verification.json records
each file's hash, the audit file it replaces and, per corrected donor, the cells and areas that change.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd
import shapely
from shapely.geometry import mapping, shape

import image_edge

FOLDERS = {"fields": [".geojson", ".json"], "cells": [".parquet"], "qupath-layers": [".geojson"]}
CELL_FLAGS = ["at_visible_edge", "outside_visible_inset", "edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]


def sha256(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def outlines(audit, tag):
    """The audit's cell and nucleus outlines of every cell within 256 px of a side of the image."""
    window = pd.read_csv(audit / "cell-outlines" / f"{tag}.tsv.gz", sep="\t")
    if not window.object_id.is_unique:
        raise ValueError(f"{tag}: repeated cell outline")
    cells = shapely.from_wkb(window.cell_wkb.to_numpy())
    nuclei = shapely.from_wkb(window.nucleus_wkb.to_numpy(dtype=object, na_value=None))
    return pd.Index(window.object_id), cells, nuclei


def flags(state, ids, cells, nuclei, visible, inset):
    """The audit's cell flags of `state` (indexed by cell UUID) against a visible field and its inset."""
    if not ids.isin(state.index).all():
        raise ValueError("A cell outline names an unknown cell")
    result = state.copy()
    for column, bound in [("at_visible_edge", visible), ("outside_visible_inset", inset)]:
        result[column] = False
        result.loc[ids, column] = image_edge.cell_outside(bound, cells, nuclei)
    result["edge_adjusted_physical_eligible"] = result.qc_analysis_eligible & ~result.outside_visible_inset
    result["edge_adjusted_nucleus_eligible"] = result.qc_nucleus_eligible & ~result.outside_visible_inset
    if (result.outside_rectangle_inset & ~result.outside_visible_inset).any():
        raise ValueError("A cell outside the image rectangle's inset lies inside the visible field's inset")
    return result


def replay(audit, tag, window):
    """The audit's cells table, after checking that the cell rule gives its flags against its own field and inset."""
    state = pd.read_parquet(audit / "cells" / f"{tag}.parquet")
    visible, inset, _, _ = image_edge.fields(audit, tag)
    width, height = (json.loads((audit / "fields" / f"{tag}.json").read_text())[k] for k in ("width", "height"))
    if not inset.covers(shapely.box(0, 0, width, height).buffer(-256)):
        raise ValueError(f"{tag}: the inset comes within 256 px of the image's side, beyond the outline export")
    again = flags(state, *window, visible, inset)
    for column in CELL_FLAGS:
        if not again[column].equals(state[column]):
            raise ValueError(f"{tag}: the cell rule does not reproduce the audit's {column}")
    return state


def corrected(audit, out, tag, spec, window, state):
    """Write a corrected donor's field, cells and layers; return what changed."""
    visible, inset, dx, dy = image_edge.fields(audit, tag)
    meta = json.loads((audit / "fields" / f"{tag}.json").read_text())
    box = [float(v) for v in spec["valid_data_box_px"]]
    cut, cut_inset = image_edge.corrected_field(visible, box, dx, dy)
    if not (visible.covers(cut) and inset.covers(cut_inset)):
        raise ValueError(f"{tag}: the corrected field must lie inside the audit's")
    if not cut_inset.covers(shapely.box(0, 0, meta["width"], meta["height"]).buffer(-256)):
        raise ValueError(f"{tag}: the corrected inset comes within 256 px of the image's side, beyond the outline export")
    cells = flags(state, *window, cut, cut_inset)
    if (state.outside_visible_inset & ~cells.outside_visible_inset).any():
        raise ValueError(f"{tag}: a cell outside the audit's inset lies inside the corrected inset")
    features = json.loads((audit / "fields" / f"{tag}.geojson").read_text())
    for feature, geometry in zip(features["features"], [cut, cut_inset]):
        feature["geometry"] = mapping(geometry)
    (out / "fields" / f"{tag}.geojson").write_text(json.dumps(features, separators=(",", ":")))
    meta["valid_data_correction"] = dict(valid_data_box_px=box, audit_field_sha256=sha256(audit / "fields" / f"{tag}.geojson"),
                                         rule="image_edge.py; image_edge_corrections.json")
    (out / "fields" / f"{tag}.json").write_text(json.dumps(meta, indent=1) + "\n")
    cells.to_parquet(out / "cells" / f"{tag}.parquet", compression="zstd")
    layers = json.loads((audit / "qupath-layers" / f"{tag}.geojson").read_text())
    names = [f["properties"]["name"] for f in layers["features"]]
    if names != ["Visible image field", "5 µm inset", "Reviewed Tissue", "Tissue"]:
        raise ValueError(f"{tag}: unexpected QuPath layers {names}")
    reviewed = shapely.make_valid(shape(layers["features"][2]["geometry"]))
    analysis = shapely.intersection(reviewed, cut_inset)
    old_analysis = image_edge.tissue(audit, tag)
    if not (analysis.is_valid and 0 < analysis.area <= old_analysis.area + 1e-7):
        raise ValueError(f"{tag}: invalid corrected analysis Tissue")
    for feature, geometry in zip(layers["features"], [cut, cut_inset, None, analysis]):
        if geometry is not None:
            feature["geometry"] = mapping(geometry)
    (out / "qupath-layers" / f"{tag}.geojson").write_text(json.dumps(layers, separators=(",", ":")))
    square = dx * dy
    changed = cells.index[cells.outside_visible_inset & ~state.outside_visible_inset]
    return dict(valid_data_box_px=box, cells_newly_outside_inset=len(changed),
                physical_eligible=[int(state.edge_adjusted_physical_eligible.sum()), int(cells.edge_adjusted_physical_eligible.sum())],
                nuclear_eligible=[int(state.edge_adjusted_nucleus_eligible.sum()), int(cells.edge_adjusted_nucleus_eligible.sum())],
                visible_field_um2=[visible.area * square, cut.area * square], inset_um2=[inset.area * square, cut_inset.area * square],
                analysis_tissue_mm2=[old_analysis.area * square / 1e6, analysis.area * square / 1e6])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--audit", type=Path, required=True, help="the 2026-12-02 image-edge audit folder")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--corrections", type=Path, help="image_edge_corrections.json; without it every file is the audit's")
    args = parser.parse_args(argv)
    if args.out.exists() and any(args.out.iterdir()):
        parser.error(f"{args.out} is not empty")
    tags = sorted(p.stem for p in (args.audit / "fields").glob("*.json"))
    spec = image_edge.load_corrections(args.corrections) if args.corrections else {}
    if not tags or not set(spec) <= set(tags):
        raise ValueError(f"Corrections name an unknown donor: {sorted(set(spec) - set(tags))}")
    for folder in FOLDERS:
        (args.out / folder).mkdir(parents=True, exist_ok=True)
    record = dict(audit=str(args.audit), corrections_sha256=sha256(args.corrections) if args.corrections else None,
                  rule=image_edge.__doc__.strip(), files={}, corrected={})
    for tag in tags:
        window = outlines(args.audit, tag)
        state = replay(args.audit, tag, window)
        if tag in spec:
            record["corrected"][tag] = corrected(args.audit, args.out, tag, spec[tag], window, state)
        for folder, suffixes in FOLDERS.items():
            for suffix in suffixes:
                name = f"{folder}/{tag}{suffix}"
                source, dest = args.audit / name, args.out / name
                if tag not in spec:
                    shutil.copyfile(source, dest)
                    if sha256(dest) != sha256(source):
                        raise ValueError(f"{name}: copy differs from the audit")
                record["files"][name] = dict(sha256=sha256(dest), audit_sha256=sha256(source))
        print(tag, "corrected" if tag in spec else "audit", flush=True)
    (args.out / "verification.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(record["corrected"], indent=1))


if __name__ == "__main__":
    main()
