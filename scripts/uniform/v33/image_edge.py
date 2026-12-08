"""Whether an endocrine object or a cell is at the edge of the image (owner rules, 2026-12-08).

Owner, 2026-12-08: the edge rule refers to the edge of the image. An object is cut by the acquisition edge when the
object itself reaches the edge of the visible image field:

- its own outline comes within one native pixel of the 5 µm inset of the visible field, or crosses it; an outline
  that ends there was clipped at the inset; or
- one of its cells crosses the inset: the cell's outline, or its nucleus outline where it has one, is not covered by
  the inset (cell_outside(); the 2026-12-02 edge audit's cell rule, outside_visible_inset). Such a cell is itself at
  the edge of the image and is not an analysis cell (refresh()).

The classifier component the object was split from does not matter: an object well inside the image is complete even
when another part of its component reached the edge. The 2026-12-02 audit also flagged those objects
(corrected_preclip_edge_component); that flag is kept as a record and no longer decides anything.

The visible field, the 5 µm inset and the one-native-pixel tolerance are the audit's
(output/full_dataset_v33_consolidation_20261202/image-edge: fields/<donor>.geojson and .json, apply_edges.py), which
applied them to the classifier component instead of the object.

The edge of the image is where the image holds valid data. The audit took the visible field to be the pixels that are
not border-connected zero padding in DAPI, NaKATPase and panCK. On T1D_6563 the imaging cycles were registered with
offsets: along the bottom and right edges of its field the other channels hold no data for up to 17 µm and then, to
22.6 µm, data that was not background-subtracted, while DAPI is valid throughout. The edge of that image is where
every channel holds valid, background-subtracted data: its visible field is the audit's cut to the box of
image_edge_corrections.json (measure_valid_data.py measures it), and the 5 µm inset, the reach limit and the cell
rule apply to that field as on every image. On the other 19 images every channel's data begins within 1.5 µm of the
audit's field edge, inside the inset, and their fields are the audit's.

correct_image_edge.py writes a generation's image-edge folder in the audit's layout: the audit's files for every
donor, and for a corrected donor its corrected field and inset, its cells' flags by the cell rule against the
corrected inset, and its analysis Tissue (the reviewed Tissue within the corrected inset).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from shapely.affinity import scale
from shapely.geometry import shape

INSET_UM = 5.0
RADII = (20, 100, 250)
CORRECTIONS = Path(__file__).resolve().with_name("image_edge_corrections.json")
FLAGS = ("edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible")


def fields(edge_dir, tag):
    """The visible image field of a donor and its stored 5 µm inset (polygons in level-0 pixels), and its x and y
    pixel pitch in µm. The inset must lie between the field and the reach limit."""
    edge_dir = Path(edge_dir)
    meta = json.loads((edge_dir / "fields" / f"{tag}.json").read_text())
    if meta.get("visible_field_inset_um") != INSET_UM:
        raise ValueError(f"{tag}: the edge audit's inset is {meta.get('visible_field_inset_um')} µm, not {INSET_UM}")
    features = json.loads((edge_dir / "fields" / f"{tag}.geojson").read_text())["features"]
    if len(features) != 2:
        raise ValueError(f"{tag}: expected the visible field and its inset")
    visible, inset = (shape(f["geometry"]) for f in features)
    dx, dy = float(meta["x_um_per_pixel"]), float(meta["y_um_per_pixel"])
    if not inset.covers(reach_limit(visible, dx, dy)) or not visible.covers(inset):
        raise ValueError(f"{tag}: the stored inset does not lie between the visible field and the reach limit")
    return visible, inset, dx, dy


def field(edge_dir, tag):
    """The visible image field of a donor (a polygon in level-0 pixels) and its x and y pixel pitch in µm."""
    visible, _, dx, dy = fields(edge_dir, tag)
    return visible, dx, dy


def correction(edge_dir, tag):
    """The valid-data correction of a donor's field (correct_image_edge.py), or None when the field is the audit's."""
    return json.loads((Path(edge_dir) / "fields" / f"{tag}.json").read_text()).get("valid_data_correction")


def inset_of(visible, dx, dy):
    """The 5 µm inset of a visible field, measured in calibrated µm (measure_field.py's inset)."""
    physical = scale(visible, xfact=dx, yfact=dy, origin=(0, 0))
    return scale(physical.buffer(-INSET_UM, quad_segs=12), xfact=1 / dx, yfact=1 / dy, origin=(0, 0))


def reach_limit(visible, dx, dy):
    """The region an outline must stay inside to be clear of the image edge, in level-0 pixels: the visible field
    shrunk by the 5 µm inset and one native pixel, measured in calibrated µm (apply_edges.py's 'inner')."""
    physical = scale(visible, xfact=dx, yfact=dy, origin=(0, 0))
    return scale(physical.buffer(-INSET_UM - min(dx, dy), quad_segs=12), xfact=1 / dx, yfact=1 / dy, origin=(0, 0))


def reaches_image_edge(outlines, limit):
    """For each outline (shapely geometries in level-0 pixels), whether it reaches within one native pixel of the
    inset: True when the reach limit does not cover it."""
    shapely.prepare(limit)
    return ~shapely.covers(limit, outlines)


def load_corrections(path=CORRECTIONS):
    """Donor -> its correction: valid_data_box_px, the box (x0, y0, x1, y1 in level-0 pixels) inside which every
    channel of the image holds valid, background-subtracted data."""
    donors = json.loads(Path(path).read_text())["donors"]
    for tag, row in donors.items():
        box = row["valid_data_box_px"]
        if len(box) != 4 or not (box[0] < box[2] and box[1] < box[3]):
            raise ValueError(f"{tag}: invalid valid-data box {box}")
    return donors


def corrected_field(visible, box, dx, dy):
    """The visible field cut to the box where the image holds valid data, and the 5 µm inset of the cut field."""
    cut = shapely.intersection(visible, shapely.box(*box))
    if cut.is_empty or not cut.is_valid or cut.geom_type != "Polygon":
        raise ValueError("The valid-data box leaves no single visible field")
    inset = inset_of(cut, dx, dy)
    if inset.is_empty or not cut.covers(inset) or not inset.covers(reach_limit(cut, dx, dy)):
        raise ValueError("The corrected inset does not lie between the corrected field and its reach limit")
    return cut, inset


def cell_outside(bound, cells, nuclei):
    """For each cell, whether it is not inside `bound`: its outline, or its nucleus outline where it has one, is not
    covered (apply_edges.py cell_flags). cells and nuclei are aligned shapely arrays; a missing nucleus is None."""
    shapely.prepare(bound)
    return ~shapely.covers(bound, cells) | (~shapely.is_missing(nuclei) & ~shapely.covers(bound, nuclei))


def refresh(frame, outside, cell_column=None):
    """The table with its cells' edge-adjusted eligibility under a field whose cell flags are `outside` (cell UUID ->
    outside the inset): a cell outside the inset is not an analysis cell. A corrected field lies inside the audit's,
    so a flag can only fall; a flag already false stays false."""
    keys = frame.index if cell_column is None else frame[cell_column]
    out = outside.reindex(keys)
    if out.isna().any():
        raise ValueError("A cell lacks its image-edge test")
    out = out.to_numpy(dtype=bool)
    frame = frame.copy()
    for column in FLAGS:
        if column in frame.columns:
            if frame[column].isna().any():
                raise ValueError(f"{column} has a missing value")
            kept = frame[column].to_numpy(dtype=bool) & ~out
            frame[column] = pd.Series(kept, index=frame.index).astype(frame[column].dtype)
    return frame


def neighbourhoods(outlines, visible, dx, dy, radii=RADII):
    """apply_edges.py's neighbourhood completeness of each outline (level-0 pixels): the requested area of its
    `radius` µm buffer, the area of that buffer inside the visible field (both in µm²), and whether it is complete.
    Returns {radius: (requested, observed, complete)}."""
    physical = scale(visible, xfact=dx, yfact=dy, origin=(0, 0))
    shapely.prepare(physical)
    scaled = shapely.transform(np.asarray(outlines, dtype=object), lambda xy: xy * np.array([dx, dy]))
    result = {}
    for radius in radii:
        hoods = shapely.buffer(scaled, radius, quad_segs=16)
        wanted = shapely.area(hoods)
        seen = wanted.copy()
        partial = ~shapely.covers(physical, hoods)
        seen[partial] = shapely.area(shapely.intersection(hoods[partial], physical))
        result[radius] = (wanted, seen, (wanted - seen) <= np.maximum(1e-7, wanted * 1e-12))
    return result


def corrected_donors(edge_dir):
    """The donors whose field a generation's image-edge folder corrects (correct_image_edge.py), with their records."""
    return json.loads((Path(edge_dir) / "verification.json").read_text())["corrected"]


def outside(edge_dir, tag):
    """Cell UUID -> whether the cell is outside the donor's 5 µm inset, from an image-edge folder."""
    frame = pd.read_parquet(Path(edge_dir) / "cells" / f"{tag}.parquet", columns=["outside_visible_inset"])
    return frame.outside_visible_inset.astype(bool)


def tissue(edge_dir, tag):
    """The analysis Tissue of a donor (reviewed Tissue within the 5 µm inset), from an image-edge folder."""
    features = json.loads((Path(edge_dir) / "qupath-layers" / f"{tag}.geojson").read_text())["features"]
    found = [shape(f["geometry"]) for f in features if f["properties"]["name"] == "Tissue"]
    if len(found) != 1:
        raise ValueError(f"{tag}: expected one analysis Tissue")
    return found[0]
