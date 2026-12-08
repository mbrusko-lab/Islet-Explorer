"""Render registered native stain with previous and corrected outlines at the same scale."""

import argparse
import json
from pathlib import Path
from xml.etree import ElementTree

import cv2
import numpy as np
import pandas as pd
import shapely
import tifffile
from PIL import Image, ImageDraw, ImageFont
from vascular_review import REVIEWED

FONT = "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf"


def gray(raw, p):
    lo, hi = np.percentile(raw, p)
    return (
        255 * np.clip((raw.astype(float) - lo) / max(1, hi - lo), 0, 1) ** 0.75
    ).astype("uint8")


def sheet(rows, title, filename):
    side = rows[0][1][0].width
    out = Image.new("RGB", (3 * side + 24, 65 + (side + 26) * len(rows)), "white")
    draw = ImageDraw.Draw(out)
    draw.text((8, 4), title, font=ImageFont.truetype(FONT, 19), fill="black")
    for i, name in enumerate(
        ["Registered stain", "Previous outline", "Revised v33 outline"]
    ):
        draw.text(
            (8 + i * side, 34), name, font=ImageFont.truetype(FONT, 15), fill="black"
        )
    for i, (label, images) in enumerate(rows):
        y = 61 + i * (side + 26)
        draw.text((8, y), label, font=ImageFont.truetype(FONT, 15), fill="black")
        for j, img in enumerate(images):
            out.paste(img, (8 + j * side, y + 22))
    out.save(filename)


def marker_fields(bundle, work, donor, source, pitch):
    key = REVIEWED[donor]
    tag = key.upper()
    with tifffile.TiffFile(source) as f:
        names = [
            c.get("Name")
            for c in ElementTree.fromstring(f.ome_metadata).findall(
                ".//{*}Pixels/{*}Channel"
            )
        ]
        raw = f.series[0].pages[names.index(tag)].asarray(maxworkers=2)
    prior = tifffile.imread(bundle / "native_masks" / donor / (key + ".tif")) > 0
    updated = tifffile.imread(work / "native_masks" / donor / (key + ".tif")) > 0
    tissue = (
        cv2.imread(
            str(bundle / "qupath-snapshot/review/inputs" / donor / "tissue.png"), 0
        )
        > 0
    )
    side = 240
    candidates = []
    for y in range(0, raw.shape[0] - side, side):
        for x in range(0, raw.shape[1] - side, side):
            region = np.s_[y : y + side : 4, x : x + side : 4]
            if tissue[region].mean() < 0.8:
                continue
            old = prior[region]
            new = updated[region]
            sig = raw[region]
            candidates.append(
                (
                    y,
                    x,
                    np.mean(old != new),
                    np.mean(old & new),
                    np.percentile(sig, 98) / (1 + np.median(sig)),
                )
            )
    matrix = np.array(candidates)
    picks = []
    for column, quantile in [(2, 0.98), (2, 0.8), (3, 0.90), (4, 0.92)]:
        order = np.argsort(matrix[:, column])
        pos = round(quantile * (len(order) - 1))
        idx = next(int(i) for i in np.roll(order, -pos) if int(i) not in picks)
        picks.append(idx)
    # Two locations are drawn independently of both old and revised mask values.
    rng = np.random.default_rng(int(donor.split("_")[-1]))
    picks.extend(
        int(i)
        for i in rng.choice(
            np.setdiff1d(np.arange(len(matrix)), picks), 2, replace=False
        )
    )
    rows = []
    for n, i in enumerate(picks):
        y, x = matrix[i, :2].astype(int)
        region = np.s_[y : y + side, x : x + side]
        bg = Image.fromarray(gray(raw[region], (15, 99.5))).convert("RGB")
        images = [bg]
        for mask in [prior, updated]:
            crop = mask[region]
            edge = crop & ~cv2.erode(
                crop.astype("uint8"), np.ones((3, 3), "uint8")
            ).astype(bool)
            im = np.array(bg)
            im[edge] = (0, 255, 40)
            images.append(Image.fromarray(im))
        label = f"Center ({(x + side / 2) * pitch[0]:.0f}, {(y + side / 2) * pitch[1]:.0f}) µm"
        if n >= 4:
            label += "   spatial sample"
        rows.append((label, images))
    sheet(rows, donor + "   " + tag, work / "fields" / (donor + "_" + tag + ".png"))


def endocrine_fields(release, work, bundle, donor, centers, source, pitch):
    sub = work / "endocrine" / donor
    cross = pd.read_parquet(sub / "object_review.parquet")
    former = (
        pd.read_csv(release / "reviewed-cores/outlines" / (donor + ".tsv.gz"), sep="\t")
        .set_index("object_id")
        .loc[cross.index]
    )
    before = pd.Series(shapely.from_wkb(former.wkb.to_numpy()), index=former.index)
    updated = pd.read_csv(sub / "corrected_cores.tsv.gz", sep="\t").set_index(
        "object_id"
    )
    after = before.loc[cross.current_uuid.eq(cross.index)].copy()
    after.loc[updated.index] = shapely.from_wkb(updated.wkb.to_numpy())
    if centers is None:
        merged = cross.loc[
            cross.anatomy_action.eq("merge_hormone_supported_fragments"), "current_uuid"
        ].unique()
        centers = [
            (after[uid].centroid.x * pitch[0], after[uid].centroid.y * pitch[1])
            for uid in merged
        ]
    with tifffile.TiffFile(source) as f:
        names = [
            c.get("Name")
            for c in ElementTree.fromstring(f.ome_metadata).findall(
                ".//{*}Pixels/{*}Channel"
            )
        ]
        level = f.series[0].levels[1]
        scale_x = f.series[0].shape[-1] / level.shape[-1]
        scale_y = f.series[0].shape[-2] / level.shape[-2]
        planes = [
            level.pages[names.index(ch)].asarray(maxworkers=2)
            for ch in ["INS", "GCG", "SST", "CHGA"]
        ]
    rows = []
    side = round(300 / (pitch[0] * scale_x))
    for cx, cy in centers:
        x = round(cx / pitch[0] / scale_x) - side // 2
        y = round(cy / pitch[1] / scale_y) - side // 2
        channels = [
            gray(plane[y : y + side, x : x + side], (15, 99.4)) for plane in planes
        ]
        bg = Image.fromarray(
            np.stack(
                [np.maximum(channels[1], channels[2]), channels[0], channels[3]],
                axis=-1,
            )
        )
        images = [bg]
        field = shapely.box(
            x * scale_x, y * scale_y, (x + side) * scale_x, (y + side) * scale_y
        )
        for outlines in [before, after]:
            display = bg.copy()
            pen = ImageDraw.Draw(display)
            for g in outlines.loc[shapely.intersects(outlines.to_numpy(), field)]:
                for part in shapely.get_parts(g):
                    for ring in [part.exterior, *part.interiors]:
                        pen.line(
                            [
                                (a / scale_x - x, b / scale_y - y)
                                for a, b in ring.coords
                            ],
                            fill=(255, 210, 20),
                            width=2,
                        )
            images.append(display)
        rows.append((f"Center ({cx:.0f}, {cy:.0f}) µm", images))
    sheet(
        rows,
        donor + "   INS (green), GCG/SST (red), CHGA (blue)",
        work / "fields" / (donor + "_endocrine.png"),
    )


def render(release, work):
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    sources = json.loads((bundle / "registered_images.json").read_text())
    info = json.loads((bundle / "donor_inputs.json").read_text())
    (work / "fields").mkdir(exist_ok=True)
    for donor in REVIEWED:
        marker_fields(
            bundle,
            work,
            donor,
            sources[donor]["path"],
            info[donor]["native_pitch_um_xy"],
        )
    for donor, centers in [
        ("Aab_6558", [(3200, 1500), (2600, 1700), (1200, 800)]),
        ("T1D_6563", None),
    ]:
        endocrine_fields(
            release,
            work,
            bundle,
            donor,
            centers,
            sources[donor]["path"],
            info[donor]["native_pitch_um_xy"],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(args.release.resolve(), args.output.resolve())
