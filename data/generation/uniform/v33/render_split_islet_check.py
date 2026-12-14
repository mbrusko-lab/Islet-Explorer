"""Render each flagged location with the same hormone channels and field coordinates."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from xml.etree import ElementTree

import cv2
import numpy as np
import pandas as pd
import shapely
import tifffile
from PIL import Image, ImageDraw, ImageFont
from screen_split_islets import outlines

FONT = "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf"


def render_donor(args):
    release, review, dest, donor, rows, detailed = args
    _, geoms, _ = outlines(release, review, donor)
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    pitch = json.loads((bundle / "donor_inputs.json").read_text())[donor][
        "native_pitch_um_xy"
    ]
    image = json.loads((bundle / "registered_images.json").read_text())[donor]["path"]
    with tifffile.TiffFile(image) as t:
        names = [
            c.get("Name")
            for c in ElementTree.fromstring(t.ome_metadata).findall(
                ".//{*}Pixels/{*}Channel"
            )
        ]
        series = t.series[0]
        lv = series.levels[1]
        dx = series.shape[-1] / lv.shape[-1]
        dy = series.shape[-2] / lv.shape[-2]
        channels = [
            lv.pages[names.index(marker)].asarray(maxworkers=2)
            for marker in ["INS", "GCG", "SST", "CHGA"]
        ]
    geometries = geoms.to_numpy()
    tree = shapely.STRtree(geometries)
    font = ImageFont.truetype(FONT, 14)
    n = 200 if detailed else 166
    w = n * 2 + 10
    h = n + 27
    folder = (dest / "focus" if detailed else dest) / "visual/fields" / donor
    folder.mkdir(parents=True, exist_ok=True)
    for i, row in enumerate(rows):
        if i % 12 == 0:
            sheet = Image.new("RGB", (3 * w, 4 * h), "white")
            pen = ImageDraw.Draw(sheet)
        ids = set(row.members.split(";"))
        palette = [
            (255, 211, 35),
            (255, 96, 233),
            (220, 244, 255),
            (120, 255, 112),
            (255, 145, 74),
        ]
        color = {
            k: palette[j % len(palette)]
            for j, k in enumerate(sorted(ids, key=lambda k: (-geoms[k].area, k)))
        }
        bounds = shapely.total_bounds(geoms.loc[sorted(ids)].to_numpy())
        center = (bounds[:2] + bounds[2:]) / 2
        radius = (
            max(55 / min(pitch), max(bounds[2:] - bounds[:2]) + 25 / min(pitch)) / 2
        )
        x0, y0 = np.floor((center - radius) / [dx, dy]).astype(int)
        x1, y1 = np.ceil((center + radius) / [dx, dy]).astype(int)
        # Pad outside the acquired field and keep X and Y at the same scale.
        colors = []
        for plane in channels:
            py0, px0 = max(0, y0), max(0, x0)
            py1, px1 = min(plane.shape[0], y1), min(plane.shape[1], x1)
            crop = plane[py0:py1, px0:px1]
            lo, hi = np.percentile(crop, [15, 99.4])
            canvas = np.zeros((y1 - y0, x1 - x0), "uint8")
            canvas[py0 - y0 : py1 - y0, px0 - x0 : px1 - x0] = (
                255 * np.clip((crop.astype(float) - lo) / max(1, hi - lo), 0, 1) ** 0.75
            ).astype("uint8")
            colors.append(
                cv2.resize(
                    canvas,
                    (n, n),
                    interpolation=cv2.INTER_AREA
                    if len(canvas) > n
                    else cv2.INTER_LINEAR,
                )
            )
        raw = Image.fromarray(
            np.stack([np.maximum(colors[1], colors[2]), colors[0], colors[3]], axis=-1)
        )
        overlay = raw.copy()
        draw = ImageDraw.Draw(overlay)
        window = shapely.box(x0 * dx, y0 * dy, x1 * dx, y1 * dy)
        neighbors = tree.query(window, predicate="intersects")
        for j in sorted(neighbors, key=lambda j: geoms.index[j] in ids):
            for poly in shapely.get_parts(geometries[j]):
                if poly.geom_type != "Polygon":
                    continue
                for ring in [poly.exterior, *poly.interiors]:
                    xy = [
                        ((u / dx - x0) * n / (x1 - x0), (v / dy - y0) * n / (y1 - y0))
                        for u, v in ring.coords
                    ]
                    draw.line(
                        xy,
                        fill=color[geoms.index[j]]
                        if detailed and geoms.index[j] in ids
                        else (255, 213, 0)
                        if geoms.index[j] in ids
                        else (0, 210, 234),
                        width=1,
                    )
        if detailed:
            for uid in ids:
                if (
                    len(ids) > 4
                    and geoms[uid].area
                    < geoms.loc[list(ids)].map(lambda g: g.area).max() * 0.06
                ):
                    a, b = geoms[uid].representative_point().coords[0]
                    px = (a / dx - x0) * n / (x1 - x0)
                    py = (b / dy - y0) * n / (y1 - y0)
                    draw.ellipse(
                        (px - 2, py - 2, px + 2, py + 2), outline=color[uid], width=1
                    )
        left = (i % 3) * w
        top = (i % 12 // 3) * h
        pen.text(
            (left + 2, top + 2),
            f"{i + 1}  {row.field_id}  ×{len(ids)}  ({row.x_um:.0f}, {row.y_um:.0f})",
            font=font,
            fill="black",
        )
        sheet.paste(raw, (left, top + 23))
        sheet.paste(overlay, (left + n, top + 23))
        if i % 12 == 11 or i == len(rows) - 1:
            sheet.crop((0, 0, sheet.width, top + h)).save(
                folder / f"{i // 12 + 1:02d}.jpg", quality=96
            )
    return donor


def render(release, review, dest, workers=3, distinguish_members=False):
    frame = pd.read_csv(dest / "review_fields.csv")
    # Plain dictionaries are picklable across spawn and fork.
    tasks = [
        (
            release,
            review,
            dest,
            donor,
            [SimpleNamespace(**v) for v in rows.to_dict("records")],
            distinguish_members,
        )
        for donor, rows in frame.groupby("donor")
    ]
    with ProcessPoolExecutor(workers) as pool:
        for tag in pool.map(render_donor, tasks):
            print(tag, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release", type=Path)
    p.add_argument("review", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--distinguish-members", action="store_true")
    a = p.parse_args()
    render(
        a.release.resolve(),
        a.review.resolve(),
        a.output.resolve(),
        a.workers,
        a.distinguish_members,
    )
