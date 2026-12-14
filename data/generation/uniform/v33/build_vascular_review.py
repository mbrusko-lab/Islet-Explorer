"""Rebuild the four reopened v33 layers against the checksum-pinned release masks."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import cv2 as cv
import numpy as np
import tifffile
from vascular_review import REVIEWED, review_vascular


def digest(mask):
    return hashlib.sha256(np.ascontiguousarray(mask, dtype="uint8") * 255).hexdigest()


def build(bundle, output, donor):
    key = REVIEWED[donor]
    review = bundle / "qupath-snapshot/review"
    source = json.loads((review / f"{donor}.json").read_text())
    slide = json.loads((bundle / "registered_images.json").read_text())[donor]["path"]
    masks = {}
    for name, record in source["layers"].items():
        masks[name] = (
            tifffile.imread(bundle / "native_masks" / donor / f"{name}.tif") > 0
        )
        if digest(masks[name]) != record["sha256"]:
            raise ValueError(f"{donor} {name} upstream mask differs from its receipt")
    tissue = (
        cv.imread(str(review / "inputs" / donor / "tissue.png"), cv.IMREAD_GRAYSCALE)
        > 0
    )
    before = masks[key]
    review_vascular(donor, slide, masks, tissue, source["native_pitch_um"][0])
    after = masks[key]
    if np.any(after & ~tissue) or np.any(
        masks["pdpn"] & (masks["cd31"] | masks["cd34"] | masks["nerve"])
    ):
        raise ValueError(
            f"{donor} mask violates the reviewed boundary or class priority"
        )
    dest = output / donor
    dest.mkdir(parents=True, exist_ok=True)
    tif = dest / f"{key}.tif"
    tifffile.imwrite(
        tif, after.astype("uint8") * 255, metadata=None, compression="zlib"
    )
    wkb = dest / f"{key}.wkb"
    subprocess.run([review / "method/polygonize", tif, wkb], check=True)
    with wkb.open("rb") as f:
        objects = int.from_bytes(f.read(4), "big")
    report = {
        "donor": donor,
        "layer": key,
        "prior_sha256": digest(before),
        "sha256": digest(after),
        "prior_objects": source["layers"][key]["objects"],
        "objects": objects,
        "prior_pixels": int(before.sum()),
        "pixels": int(after.sum()),
        "added": int((after & ~before).sum()),
        "removed": int((before & ~after).sum()),
    }
    (dest / "marker.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("donor", choices=REVIEWED)
    args = parser.parse_args()
    cv.setNumThreads(3)
    build(args.bundle, args.output, args.donor)
