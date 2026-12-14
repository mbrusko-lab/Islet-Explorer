"""Screen all endocrine outlines for fragmentation within registered hormone-positive islands."""

import argparse
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree

import cv2 as cv
import numpy as np
import pandas as pd
import shapely
import tifffile
from scipy import ndimage


# Fixed UUIDs from review of the original 6558 bookmarks and the separate 6563 control.
# The discovery code never receives these labels.
def control_groups():
    controls = json.loads(
        Path(__file__).with_name("split_islet_controls.json").read_text()
    )
    return {
        (donor, f["object_name"]): f["members"]
        for donor, groups in controls["confirmed_islands"].items()
        for f in groups
    }


def outlines(release, review, donor):
    folder = review / "endocrine" / donor
    cross = pd.read_parquet(folder / "object_review.parquet")
    original = (
        pd.read_csv(
            release / "reviewed-cores/outlines" / f"{donor}.tsv.gz",
            sep="\t",
            dtype={"wkb": str},
        )
        .set_index("object_id")
        .loc[cross.index]
    )
    before = pd.Series(shapely.from_wkb(original.wkb.to_numpy()), index=cross.index)
    surviving = cross.index == cross.current_uuid
    current = before.loc[surviving].copy()
    modified = pd.read_csv(
        folder / "corrected_cores.tsv.gz", sep="\t", dtype={"wkb": str}
    ).set_index("object_id")
    current.loc[modified.index] = shapely.from_wkb(modified.wkb.to_numpy())
    return before, current, cross


def density(values, sigma):
    return cv.GaussianBlur(values.astype("float32"), (0, 0), sigma)


def make_maps(bundle, donor):
    metadata = json.loads((bundle / "donor_inputs.json").read_text())[donor]
    pitch = float(metadata["native_pitch_um_xy"][0])
    path = json.loads((bundle / "registered_images.json").read_text())[donor]["path"]
    classifier = (
        bundle / f"qupath-snapshot/classifiers/pixel_classifiers/Islets_{donor}.json"
    )
    config = json.loads(classifier.read_text())["op"]
    factors = dict(
        zip(
            [c["channelName"] for c in config["colorTransforms"]],
            config["op"]["ops"][0]["values"],
        )
    )
    with tifffile.TiffFile(path) as tif:
        channels = [
            c.get("Name")
            for c in ElementTree.fromstring(tif.ome_metadata).findall(
                ".//{*}Pixels/{*}Channel"
            )
        ]
        level = tif.series[0].levels[2]
        ds = tif.series[0].shape[-1] / level.shape[-1]
        assert np.isclose(ds, tif.series[0].shape[-2] / level.shape[-2])
        step = ds * pitch
        hormone = np.zeros(level.shape[-2:], np.float32)
        for name in ("INS", "GCG", "SST"):
            if name in factors:
                raw = level.pages[channels.index(name)].asarray(maxworkers=2)
                np.maximum(hormone, cv.medianBlur(raw, 3) * factors[name], out=hormone)
        chga = (
            cv.medianBlur(level.pages[channels.index("CHGA")].asarray(maxworkers=2), 3)
            * factors["CHGA"]
        )
    tissue = cv.imread(
        str(bundle / "qupath-snapshot/review/inputs" / donor / "tissue.png"), 0
    )
    if tissue is None:
        raise ValueError(f"Missing Tissue for {donor}")
    tissue = (
        cv.resize(
            tissue, (hormone.shape[1], hormone.shape[0]), interpolation=cv.INTER_AREA
        )
        > 127
    )
    dense = density((hormone >= 1.15) & tissue, 6 / step)
    hormone_near = density((hormone >= 0.85) & tissue, 6 / step)
    chromogranin = density((chga >= 1.0) & tissue, 6 / step)
    # Both maps require independent hormone signal. CHGA can support a faint
    # intercellular gap but cannot by itself seed an endocrine island.
    broad = tissue & (
        (dense >= 0.10) | ((hormone_near >= 0.07) & (chromogranin >= 0.14))
    )
    strict = tissue & (
        (dense >= 0.23) | ((hormone_near >= 0.17) & (chromogranin >= 0.27))
    )
    maps = [ndimage.label(m, np.ones((3, 3), bool))[0] for m in (broad, strict)]
    return maps, hormone, dense, ds, pitch


def sample(g, ds, shape):
    a, b, c, d = g.bounds
    x0, y0 = max(0, int(a // ds)), max(0, int(b // ds))
    x1, y1 = min(shape[1], int(c // ds) + 1), min(shape[0], int(d // ds) + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    select = shapely.contains_xy(g, (xx + 0.5) * ds, (yy + 0.5) * ds)
    return yy[select], xx[select]


def overlap(labels, y, x):
    values = labels[y, x]
    ids, counts = np.unique(values[values > 0], return_counts=True)
    if len(ids):
        best = np.argmax(counts)
        return int(ids[best]), counts[best] / max(len(values), 1)
    return 0, 0.0


def discover(images, hormone, dense, ds, pitch, geoms):
    records = []
    for uid, g in geoms.items():
        y, x = sample(g, ds, dense.shape)
        broad, f = overlap(images[0], y, x)
        strict, s = overlap(images[1], y, x)
        records.append(
            {
                "object_id": uid,
                "broad": broad,
                "broad_fraction": f,
                "strict": strict,
                "strict_fraction": s,
                "hormone_fraction": float(np.mean(hormone[y, x] >= 1.15))
                if len(x)
                else 0.0,
                "area_um2": g.area * pitch**2,
            }
        )
    rows = pd.DataFrame(records).set_index("object_id", drop=False)
    broad_areas = np.bincount(images[0].ravel()) * (ds * pitch) ** 2
    tree = shapely.STRtree(geoms.to_numpy())
    ii, jj = tree.query(geoms.to_numpy(), predicate="dwithin", distance=50 / pitch)
    pairs = []
    for i, j in zip(ii, jj):
        if i >= j:
            continue
        u, v = geoms.index[i], geoms.index[j]
        first, second = rows.iloc[i], rows.iloc[j]
        if (
            not first.broad
            or first.broad != second.broad
            or min(first.broad_fraction, second.broad_fraction) < 0.20
        ):
            continue
        a, b = geoms.iloc[i], geoms.iloc[j]
        line = shapely.shortest_line(a, b)
        xy = np.asarray(line.coords)
        xx, yy = np.clip(
            np.floor(np.linspace(xy[0], xy[-1], 21) / ds).astype(int),
            [0, 0],
            [dense.shape[1] - 1, dense.shape[0] - 1],
        ).T
        gap = line.length * pitch
        small = min(a.area, b.area) * pitch**2
        close = min(a.length, b.length)
        # Length of the smaller outline running next to the other one, rather
        # than distance at one incidental touching point.
        lesser, larger = (a, b) if a.length <= b.length else (b, a)
        contact = lesser.boundary.intersection(larger.buffer(5 / pitch)).length / close
        shared_strict = (
            first.strict
            and first.strict == second.strict
            and min(first.strict_fraction, second.strict_fraction) >= 0.25
        )
        cx, cy = line.centroid.coords[0]
        pairs.append(
            {
                "first": u,
                "second": v,
                "broad": int(first.broad),
                "image_area_um2": broad_areas[int(first.broad)],
                "shared_strict": bool(shared_strict),
                "min_broad_fraction": min(first.broad_fraction, second.broad_fraction),
                "min_strict_fraction": min(
                    first.strict_fraction, second.strict_fraction
                ),
                "gap_um": gap,
                "contact_fraction": contact,
                "min_area_um2": small,
                "max_area_um2": max(a.area, b.area) * pitch**2,
                "bridge_density": float(dense[yy, xx].min()),
                "x_um": cx * pitch,
                "y_um": cy * pitch,
            }
        )
    fields = [
        "first",
        "second",
        "broad",
        "image_area_um2",
        "shared_strict",
        "min_broad_fraction",
        "min_strict_fraction",
        "gap_um",
        "contact_fraction",
        "min_area_um2",
        "max_area_um2",
        "bridge_density",
        "x_um",
        "y_um",
    ]
    return rows, pd.DataFrame(pairs, columns=fields)


def groups_for_review(pairs):
    # Consecutive outlines within a dense island may nearly touch or be
    # separated by a hormone-positive cell-wide interval. Keep both patterns.
    a = pairs
    seam = (
        (a.gap_um <= 6)
        & (a.contact_fraction >= 0.12)
        & (a.min_broad_fraction >= 0.50)
        & (a.bridge_density >= 0.10)
    )
    bridge = (
        (a.gap_um <= 18)
        & a.shared_strict
        & (a.min_strict_fraction >= 0.55)
        & (a.min_broad_fraction >= 0.70)
        & (a.min_area_um2 >= 55)
        & (a.bridge_density >= 0.22)
    )
    selected = a.loc[(a.image_area_um2 >= 750) & (seam | bridge)].copy()
    selected["short_seam"] = seam.loc[selected.index]
    selected["cell_width_bridge"] = bridge.loc[selected.index]
    selected["high_support"] = (
        selected.short_seam
        & selected.shared_strict
        & (selected.min_area_um2 >= 35)
        & (selected.bridge_density >= 0.18)
    )
    selected["candidate_id"] = pd.Series(index=selected.index, dtype="str")
    groups = []
    for island, sub in selected.groupby("broad"):
        adjacent = {}
        for row in sub.itertuples():
            adjacent.setdefault(row.first, set()).add(row.second)
            adjacent.setdefault(row.second, set()).add(row.first)
        unseen = set(adjacent)
        while unseen:
            queue = [min(unseen)]
            member = set()
            while queue:
                u = queue.pop()
                if u in member:
                    continue
                member.add(u)
                queue.extend(adjacent[u] - member)
            unseen -= member
            subset = sub[sub["first"].isin(member)]
            ids = sorted(member)
            uid = hashlib.sha256("|".join(ids).encode()).hexdigest()[:14]
            selected.loc[subset.index, "candidate_id"] = uid
            groups.append((uid, int(island), ids, subset))
    return selected, groups


def native_footprint(labelmap, region_id, member_geoms, ds, pitch, tree, geoms, ids):
    # An image region can contain two distinct neighboring islets. Confine
    # the evidence polygon to the local high-hormone corridor between the
    # actual flagged objects. Preserve all other saved cores for adjudication.
    union = shapely.union_all(member_geoms)
    local = union.buffer(9 / pitch).intersection(union.convex_hull.buffer(1.5 / pitch))
    minx, miny, maxx, maxy = local.bounds
    x0, y0 = max(0, int(minx // ds)), max(0, int(miny // ds))
    x1, y1 = (
        min(labelmap.shape[1], int(maxx // ds) + 1),
        min(labelmap.shape[0], int(maxy // ds) + 1),
    )
    yy, xx = np.nonzero(
        np.diff(
            np.pad(
                (labelmap[y0:y1, x0:x1] == region_id).astype(np.int8), ((0, 0), (1, 1))
            ),
            axis=1,
        )
    )
    boxes = shapely.box(
        (xx[::2] + x0) * ds,
        (yy[::2] + y0) * ds,
        (xx[1::2] + x0) * ds,
        (yy[::2] + y0 + 1) * ds,
    )
    foot = shapely.union_all(boxes).intersection(local)
    neighbors = [
        geoms.iloc[i]
        for i in tree.query(foot, predicate="intersects")
        if geoms.index[i] not in ids
    ]
    if neighbors:
        foot = foot.difference(shapely.union_all(neighbors))
    return foot


def export_candidates(pairs, geoms, maps, ds, pitch, dest, donor):
    selected, groups = groups_for_review(pairs)
    selected.to_parquet(dest / "review_pairs.parquet", index=False)
    fields = [
        "donor",
        "candidate_id",
        "image_region",
        "members",
        "objects",
        "pairs",
        "high_support_pairs",
        "short_seams",
        "cell_width_bridges",
        "area_um2",
        "x_um",
        "y_um",
        "max_contact_fraction",
        "max_bridge_density",
        "min_gap_um",
        "footprint_wkb",
    ]
    records = []
    tree = shapely.STRtree(geoms.to_numpy())
    for uid, island, ids, sub in groups:
        # Use the most informative seam for centering the comparison field.
        best = sub.sort_values(
            ["high_support", "contact_fraction", "bridge_density"], ascending=False
        ).iloc[0]
        foot = native_footprint(
            maps[0], island, geoms.loc[ids].to_numpy(), ds, pitch, tree, geoms, set(ids)
        )
        records.append(
            {
                "donor": donor,
                "candidate_id": uid,
                "image_region": island,
                "members": ";".join(ids),
                "objects": len(ids),
                "pairs": len(sub),
                "high_support_pairs": int(sub.high_support.sum()),
                "short_seams": int(sub.short_seam.sum()),
                "cell_width_bridges": int(sub.cell_width_bridge.sum()),
                "area_um2": foot.area * pitch * pitch,
                "x_um": best.x_um,
                "y_um": best.y_um,
                "max_contact_fraction": sub.contact_fraction.max(),
                "max_bridge_density": sub.bridge_density.max(),
                "min_gap_um": sub.gap_um.min(),
                "footprint_wkb": foot.wkb,
            }
        )
    table = pd.DataFrame(records, columns=fields)
    table.to_parquet(dest / "islands.parquet", index=False)
    table.drop(columns="footprint_wkb").to_csv(dest / "islands.csv", index=False)
    return table


def geometry_digest(geoms):
    checksum = hashlib.sha256()
    for uid, geom in geoms.sort_index().items():
        checksum.update(uid.encode("ascii"))
        checksum.update(geom.wkb)
    return checksum.hexdigest()


def image_inputs(bundle, donor):
    registered = json.loads((bundle / "registered_images.json").read_text())[donor]
    metadata = json.loads((bundle / "donor_inputs.json").read_text())[donor]
    x_pitch, y_pitch = metadata["native_pitch_um_xy"]
    if x_pitch != y_pitch or not np.isfinite(x_pitch) or x_pitch <= 0:
        raise ValueError(
            f"{donor}: unsupported native pixel calibration {x_pitch}, {y_pitch}"
        )
    classifier = (
        bundle / f"qupath-snapshot/classifiers/pixel_classifiers/Islets_{donor}.json"
    )
    return {
        "native_pitch_um": x_pitch,
        "registered_image_manifest_sha256": registered["sha256"],
        "calibration_sha256": hashlib.sha256(classifier.read_bytes()).hexdigest(),
    }


def screen(release, review, dest, donor):
    cv.setNumThreads(2)
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    inputs = image_inputs(bundle, donor)
    before, current, _ = outlines(release, review, donor)
    maps, hormone, dense, ds, pitch = make_maps(bundle, donor)
    snapshots = [("current", current)]
    if any(tag == donor for tag, name in control_groups()):
        snapshots.append(("before", before))
    for label, geoms in snapshots:
        sub = dest / donor if label == "current" else dest / donor / "before"
        sub.mkdir(exist_ok=True, parents=True)
        rows, pairs = discover(maps, hormone, dense, ds, pitch, geoms)
        rows.to_parquet(sub / "objects.parquet")
        pairs.to_parquet(sub / "pairs.parquet", index=False)
        groups = export_candidates(pairs, geoms, maps, ds, pitch, sub, donor)
        receipt = {
            "donor": donor,
            "snapshot": label,
            "object_count": len(geoms),
            "nearby_pairs_in_shared_region": len(pairs),
            "review_groups": len(groups),
            "outlines_sha256": geometry_digest(geoms),
            **inputs,
            "downsample": ds,
        }
        (sub / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        print(donor, label, len(rows), len(pairs), len(groups), flush=True)


def aggregate(release, review, dest):
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    plan = json.loads((bundle / "donor_inputs.json").read_text())
    results = []
    for donor in sorted(plan):
        sub = dest / donor
        checked = pd.read_parquet(sub / "objects.parquet")
        current = pd.read_parquet(review / "objects" / f"{donor}.parquet")
        before_geoms, current_geoms, _ = outlines(release, review, donor)
        snapshots = [(sub, current_geoms)]
        if (sub / "before").is_dir():
            snapshots.append((sub / "before", before_geoms))
        inputs = image_inputs(bundle, donor)
        for folder, geoms in snapshots:
            receipt = json.loads((folder / "receipt.json").read_text())
            expected = {**inputs, "outlines_sha256": geometry_digest(geoms)}
            for field, value in expected.items():
                if receipt.get(field) != value:
                    raise ValueError(f"{folder}: {field} changed after screening")
        if set(checked.index) != set(current.index):
            raise ValueError(f"{donor} checked UUIDs differ from the current inventory")
        pairs = pd.read_parquet(sub / "pairs.parquet")
        selected = pd.read_parquet(sub / "review_pairs.parquet")
        groups = pd.read_parquet(sub / "islands.parquet")
        if len(groups):
            assert groups.candidate_id.is_unique
            assert set(selected.candidate_id) == set(groups.candidate_id)
            for row in groups.itertuples():
                assert len(set(row.members.split(";"))) == row.objects
                assert set(row.members.split(";")) <= set(current.index)
                assert row.area_um2 > 0 and shapely.from_wkb(row.footprint_wkb).is_valid
        results.append(
            {
                "donor": donor,
                "current_objects": len(current),
                "same_image_region_pairs": len(pairs),
                "review_pairs": len(selected),
                "candidate_groups": len(groups),
                "image_regions": int(groups.image_region.nunique()),
                "strong_groups": int((groups.high_support_pairs > 0).sum()),
            }
        )
    pd.DataFrame(results).to_csv(dest / "donor_counts.csv", index=False)
    controls = []
    raw_regions = {}
    review_sets = {}
    for (donor, name), members in control_groups().items():
        folder = dest / donor / "before"
        objects = pd.read_parquet(folder / "objects.parquet").loc[members]
        linked = pd.read_parquet(folder / "review_pairs.parquet")
        within = linked[linked["first"].isin(members) & linked["second"].isin(members)]
        ids = set(within["first"]) | set(within["second"])
        regions = set(objects.broad)
        if len(regions) != 1 or 0 in regions or len(within) == 0:
            raise ValueError(f"Missed prior split in {donor} {name}")
        raw_regions[(donor, name)] = regions.pop()
        review_sets[(donor, name)] = set(within.candidate_id)
        controls.append(
            {
                "donor": donor,
                "control": name,
                "type": "historical_split",
                "old_outlines": len(members),
                "same_image_region": len(objects),
                "local_pair_endpoints": len(ids),
                "local_groups": within.candidate_id.nunique(),
                "passed": True,
            }
        )
    donor = "Aab_6558"
    left = (donor, "Islet_44")
    right = (donor, "Islet_46")
    if (
        raw_regions[left] == raw_regions[right]
        or review_sets[left] & review_sets[right]
    ):
        raise ValueError("Disconnected islands at (3200,1500) µm were joined")
    controls.append(
        {
            "donor": donor,
            "control": "Islet_44 and Islet_46",
            "type": "separate_neighboring_islets",
            "passed": True,
        }
    )
    outside = "498a008e-81aa-4667-9bb2-70effa2603f2"
    before = pd.read_parquet(dest / donor / "before/objects.parquet")
    assert before.at[outside, "broad"] == raw_regions[left]
    allgroups = pd.read_parquet(dest / donor / "before/islands.parquet").set_index(
        "candidate_id"
    )
    if any(outside in allgroups.at[i, "members"].split(";") for i in review_sets[left]):
        raise ValueError(
            "Separate single inside the same image region was joined to Islet_44"
        )
    controls.append(
        {
            "donor": donor,
            "control": "Single_137 outside Islet_44",
            "type": "separate_single_in_same_region",
            "passed": True,
        }
    )
    pd.DataFrame(controls).to_csv(dest / "positive_controls.csv", index=False)
    return pd.DataFrame(results).sum(numeric_only=True).to_dict()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release", type=Path)
    p.add_argument("review", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "donor",
        nargs="?",
        help="Omit to aggregate and verify all completed donor checks",
    )
    a = p.parse_args()
    if a.donor:
        screen(a.release.resolve(), a.review.resolve(), a.output.resolve(), a.donor)
    else:
        print(aggregate(a.release.resolve(), a.review.resolve(), a.output.resolve()))
