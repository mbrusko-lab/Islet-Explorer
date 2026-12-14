"""Donor-specific native marker corrections from the v33 anatomical review."""

import cv2 as cv
import numpy as np
import tifffile
from approved_pdpn import plane
from local_pdpn import elongated, normalize_and_measure
from structure_edges import connected_to, disk

REVIEWED = {
    "T1D_6551": "pdpn",
    "T1D_6563": "pdpn",
    "ND_6539": "cd34",
    "T1D_6534": "cd34",
}


def lymphatic_components(mask, z, short, long, pitch):
    # Trace locally contrasted ridges beyond the boundary of the inherited
    # object. This preserves short fragments sitting on a continuous vessel.
    line = elongated((z >= 1.3) & (short >= 1.1) & (long >= 0.75), 10 / pitch, 2.0)
    near = cv.dilate(line.astype("uint8"), disk(max(1, round(1.1 / pitch)))) > 0
    n, labels, stats, _ = cv.connectedComponentsWithStats(
        mask.astype("uint8"), connectivity=4
    )
    supported = np.bincount(labels[mask & near], minlength=n)
    area = stats[:, cv.CC_STAT_AREA]
    keep = supported >= np.maximum(5, np.minimum(0.18 * area, 2.5 / pitch**2))
    # A curved, branching vessel can be poorly described by a single axis.
    # An extended native object still needs local marker support along its course.
    extended = stats[:, 2:4].max(axis=1) * pitch >= 14
    sustained = np.bincount(labels[mask & (z >= 1.1) & (short >= 0.9)], minlength=n)
    keep |= extended & (sustained >= 0.22 * area)
    # A closed, positively stained wall in cross section can be compact.
    contours, hierarchy = cv.findContours(
        mask.astype("uint8"), cv.RETR_CCOMP, cv.CHAIN_APPROX_SIMPLE
    )
    if hierarchy is not None:
        for i, contour in enumerate(contours):
            parent = hierarchy[0, i, 3]
            if parent >= 0 and cv.contourArea(contour) * pitch**2 >= 4:
                x, y = contours[parent][0, 0]
                keep[labels[y, x]] = True
    keep[0] = False
    return keep[labels]


def review_vascular(donor, slide, masks, tissue, pitch):
    key = REVIEWED.get(donor)
    if key is None:
        return
    before = masks[key]
    with tifffile.TiffFile(slide) as tif:
        filtered = cv.medianBlur(plane(tif, "PDPN" if key == "pdpn" else "CD34"), 3)
    z, short, long = normalize_and_measure(filtered, tissue)
    if key == "pdpn":
        masks[key] = lymphatic_components(before, z, short, long, pitch)
        return
    allowed = tissue & ~masks["nerve"] & ~masks["pdpn"]
    if donor == "T1D_6534":
        support = before & allowed & (z >= 0.85)
        seeds = support & (z >= 2.1) & (short >= 1.05)
        masks[key] = connected_to(seeds, support)
    else:
        # New thin or faint segments need sustained contrast along an axis.
        # Fit their outside edge to the native signal, including isolated tracks.
        axis = elongated(
            (z >= 1.05) & (short >= 0.95) & (long >= 0.50) & allowed, 5.5 / pitch, 1.6
        )
        near = cv.dilate(axis.astype("uint8"), disk(max(1, round(1.5 / pitch)))) > 0
        peak = cv.dilate(filtered, disk(max(1, round(2.0 / pitch))))
        growth = (
            near & allowed & (z >= 0.95) & (short >= 0.6) & (filtered >= 0.25 * peak)
        )
        proposed = connected_to(axis & growth, growth)
        reached = connected_to(before, proposed)
        independent = elongated(proposed & ~reached, 5.5 / pitch, 1.6, connectivity=4)
        masks[key] = before | reached | independent
