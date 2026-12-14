"""Measure where an image's channels hold valid, background-subtracted data along each side of its visible field.

Usage: measure_valid_data.py ACQUISITIONS_JSON EDGE_AUDIT_DIR TAG [TAG ...]

ACQUISITIONS_JSON maps each donor to its native OME-TIFF (uri) and channel names (the generation's
qupath/inputs/native-acquisitions.json); EDGE_AUDIT_DIR is the 2026-12-02 edge audit (fields/<donor>.geojson).

For each side of the audit's visible field the script reads the outer 300 lines of the native level, in 256-pixel
blocks along the side. In each block and line it takes every non-DAPI channel's share of exactly-zero pixels: a
channel without data there is all zero, and a channel that was not background-subtracted has almost no zeros. A line
is abnormal when at least half of the channels are without data (zero share >= 0.995) or without background zeros
(zero share below a third of the channel's share in the block's inner 150 lines, for channels whose inner share is at
least 0.1). The valid data of a block begins after its last abnormal line among the outer 110. The deepest block of
a side gives that side's edge of the image (image_edge_corrections.json). Prints one JSON record per donor.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
import zarr
from shapely.geometry import shape

DEPTH, SEARCH, BLOCK = 300, 110, 256


def blocks(strip):
    """strip: (channels, lines from the field edge inward, positions along the side). The first valid line per block."""
    result = []
    for start in range(0, strip.shape[2] - BLOCK // 2, BLOCK):
        zeros = (strip[:, :, start:start + BLOCK] == 0).mean(axis=2)
        reference = np.median(zeros[:, 150:], axis=1)
        usable = reference >= 0.1
        hot = (zeros[usable, :SEARCH] < reference[usable, None] / 3).mean(axis=0)
        empty = (zeros[:, :SEARCH] >= 0.995).mean(axis=0)
        abnormal = (hot >= 0.5) | (empty >= 0.5)
        result.append(int(np.flatnonzero(abnormal).max()) + 1 if abnormal.any() else 0)
    return result


def measure(info, visible):
    x0, y0, x1, y1 = (int(round(v)) for v in visible.bounds)
    keep = [i for i, name in enumerate(info["channels"]) if name != "DAPI"]
    with tifffile.imread(info["uri"].removeprefix("file://"), series=0, level=0, aszarr=True) as store:
        image = zarr.open(store, mode="r")
        image = image[list(image.keys())[0]] if hasattr(image, "keys") else image
        sides = {"bottom": np.asarray(image[:, y1 - DEPTH:y1, x0:x1])[keep, ::-1, :],
                 "top": np.asarray(image[:, y0:y0 + DEPTH, x0:x1])[keep],
                 "right": np.transpose(np.asarray(image[:, y0:y1, x1 - DEPTH:x1]), (0, 2, 1))[keep, ::-1, :],
                 "left": np.transpose(np.asarray(image[:, y0:y1, x0:x0 + DEPTH]), (0, 2, 1))[keep]}
    edges = {"left": x0, "top": y0, "right": x1, "bottom": y1}
    out = {}
    for side, strip in sides.items():
        found = blocks(strip)
        out[side] = dict(field_edge_px=edges[side], valid_from_px=found, deepest_px=max(found))
    return out


def main(argv):
    acquisitions, audit, tags = json.loads(Path(argv[0]).read_text()), Path(argv[1]), argv[2:]
    for tag in tags:
        visible = shape(json.loads((audit / "fields" / f"{tag}.geojson").read_text())["features"][0]["geometry"])
        print(json.dumps({"donor": tag, "sides": measure(acquisitions[tag], visible)}), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
