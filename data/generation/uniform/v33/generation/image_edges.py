"""This run's image edge, as the steps read it (data/generation/uniform/v33/image_edge.py and correct_image_edge.py).

RUN/image_edge holds the 2026-12-02 edge audit's fields, cell flags and QuPath layers of every donor. On an image whose
channels do not hold valid data up to the audit's field edge (image_edge_corrections.json: T1D_6563) the field ends
where they do. There, a cell outside the 5 µm inset of the field is not an analysis cell, an object whose outline or
cells reach the edge is cut by it, and the analysis Tissue that clips the peri bands ends at the inset.

The sealed generation the steps start from (output/v33_registered_ki67_20261203) used the audit's field. refresh()
gives a table read from it the edge-adjusted eligibilities of the run's image edge: a cell outside the inset loses
both. On an image the run does not correct, the sealed flags already exclude every cell outside the inset, and
refresh() must change nothing. path() checks each file against the run's record before it is read.
"""
import hashlib
import json
import sys
from functools import lru_cache

import roots

sys.path.insert(0, str(roots.CODE.parent))
import image_edge  # noqa: E402

FOLDER = roots.IMAGE_EDGE
FLAGS = image_edge.FLAGS


def _sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@lru_cache(None)
def record():
    """The run's image-edge record (RUN/image_edge/verification.json)."""
    return json.loads((FOLDER / "verification.json").read_text())


def record_sha256():
    return _sha(FOLDER / "verification.json")


def corrected():
    """The donors whose field the run corrects, in order."""
    return sorted(record()["corrected"])


def path(tag, folder, suffix):
    """A file of the run's image edge (fields .json or .geojson, cells .parquet, qupath-layers .geojson), checked
    against the record: it is the audit's file unless the run corrects the donor's field."""
    name = f"{folder}/{tag}{suffix}"
    files = record()["files"][name]
    if _sha(FOLDER / name) != files["sha256"]:
        raise ValueError(f"{name} differs from the run's image-edge record")
    if tag not in record()["corrected"] and files["sha256"] != files["audit_sha256"]:
        raise ValueError(f"{name}: the run changed the audit's file of an image it does not correct")
    return FOLDER / name


@lru_cache(None)
def outside(tag):
    """Cell UUID -> whether the cell is outside the 5 µm inset of the run's field."""
    path(tag, "cells", ".parquet")
    return image_edge.outside(FOLDER, tag)


def fields(tag):
    """The run's visible field, its 5 µm inset and the pixel pitch of a donor."""
    path(tag, "fields", ".json")
    path(tag, "fields", ".geojson")
    return image_edge.fields(FOLDER, tag)


def tissue(tag):
    """The run's analysis Tissue of a donor: the reviewed Tissue within the 5 µm inset."""
    path(tag, "qupath-layers", ".geojson")
    return image_edge.tissue(FOLDER, tag)


def refresh(frame, tag, cell_column=None):
    """The table with the edge-adjusted eligibilities of the run's image edge (cells keyed by the index, or by
    cell_column). On an image the run does not correct it must change nothing."""
    result = image_edge.refresh(frame, outside(tag), cell_column)
    if tag not in record()["corrected"]:
        for column in FLAGS:
            if column in frame.columns and not result[column].equals(frame[column]):
                raise ValueError(f"{tag}: {column} changes on an image the run does not correct")
    return result


def newly_ineligible(before, after):
    """Cells (index) whose edge-adjusted eligibilities differ between two cell tables with the same index."""
    if not before.index.equals(after.index):
        raise ValueError("The cell tables hold different cells")
    columns = [c for c in FLAGS if c in before.columns]
    return before.index[(before[columns].to_numpy(dtype=bool) != after[columns].to_numpy(dtype=bool)).any(axis=1)]
