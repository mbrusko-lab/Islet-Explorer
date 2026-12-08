"""Whether an endocrine object is cut by the edge of the image (owner rule, 2026-12-08).

Owner, 2026-12-08: the edge rule refers to the edge of the image. An object is cut by the acquisition edge when the
object itself reaches the edge of the visible image field:

- its own outline comes within one native pixel of the 5 µm inset of the visible field, or crosses it; an outline
  that ends there was clipped at the inset; or
- one of its cells' outlines crosses the inset (the cell rule of the 2026-12-02 edge audit, which the object tables
  carry as corrected_edge_member_cell).

The classifier component the object was split from does not matter: an object well inside the image is complete even
when another part of its component reached the edge. The 2026-12-02 audit also flagged those objects
(corrected_preclip_edge_component); that flag is kept as a record and no longer decides anything.

The visible field, the 5 µm inset and the one-native-pixel tolerance are the audit's
(output/full_dataset_v33_consolidation_20261202/image-edge: fields/<donor>.geojson and .json, apply_edges.py), which
applied them to the classifier component instead of the object.
"""
import json
from pathlib import Path

import shapely
from shapely.affinity import scale
from shapely.geometry import shape

INSET_UM = 5.0


def field(edge_dir, tag):
    """The visible image field of a donor (a polygon in level-0 pixels) and its x and y pixel pitch in µm."""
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
    return visible, dx, dy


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
