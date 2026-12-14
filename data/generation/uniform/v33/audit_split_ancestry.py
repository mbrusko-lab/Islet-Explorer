"""Check shared endocrine classifier islands for split saved outlines in every donor.

Intersect each original or current core directly with the authenticated classifier
raster. Measure whether two or more cores overlap the same interior of that island
as its narrow connections are progressively eroded. Record the weak groups too.
"""

import argparse
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import shapely
from recheck_endocrine import read_components
from scipy import ndimage
from scipy.sparse.csgraph import minimum_spanning_tree
from screen_split_islets import geometry_digest


def sample(geom, ds, dims):
    x0, y0, x1, y1 = geom.bounds
    x0, y0 = max(0, int(x0 // ds)), max(0, int(y0 // ds))
    x1, y1 = min(dims[1], int(x1 // ds) + 1), min(dims[0], int(y1 // ds) + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    hit = shapely.intersects_xy(geom, (xx + 0.5) * ds, (yy + 0.5) * ds)
    if not hit.any() and xx.size:
        # Very thin edge objects can cross pixel squares without containing
        # any classifier pixel center. In that case test exact square overlap.
        squares = shapely.box(xx * ds, yy * ds, (xx + 1) * ds, (yy + 1) * ds)
        hit = shapely.area(shapely.intersection(squares, geom)) > 0
    return yy[hit], xx[hit]


def cores(release, review, d):
    folder = review / "endocrine" / d
    cross = pd.read_parquet(folder / "object_review.parquet")

    def load_outlines(path):
        table = pd.read_csv(path, sep="\t", dtype={"wkb": str}).set_index("object_id")
        if not table.index.is_unique:
            raise ValueError(f"{d}: duplicate native UUIDs in {path.name}")
        return table

    pre = load_outlines(release / "reviewed-cores/outlines" / f"{d}.tsv.gz")
    pre = pre.loc[
        pre.object_class.isin(["Islet", "EndocrineCluster", "EndocrineSingle"])
    ]
    if not cross.index.is_unique or set(cross.index) != set(pre.index):
        raise ValueError(f"{d}: historical endocrine UUIDs differ from the crosswalk")
    pre = pre.loc[cross.index]
    if pre.wkb.isna().any():
        raise ValueError(f"{d}: missing historical endocrine WKB")
    before = pd.Series(shapely.from_wkb(pre.wkb.to_numpy()), index=pre.index)
    post = load_outlines(folder / "native_cores.tsv.gz")
    corrections = load_outlines(folder / "corrected_cores.tsv.gz")
    if (
        set(post.index) != set(cross.current_uuid)
        or not (cross.current_uuid.loc[post.index] == post.index).all()
    ):
        raise ValueError(f"{d}: native survivors differ from the UUID crosswalk")
    actual = post.wkb.dropna()
    if corrections.wkb.isna().any() or actual.to_dict() != corrections.wkb.to_dict():
        raise ValueError(f"{d}: corrected endocrine WKB differs from native overrides")
    after = before.loc[post.index].copy()
    after.loc[actual.index] = shapely.from_wkb(actual.to_numpy())
    for state, geometries in [("previous", before), ("current", after)]:
        if not (
            shapely.is_valid(geometries.to_numpy())
            & (shapely.area(geometries.to_numpy()) > 0)
        ).all():
            raise ValueError(f"{d}: invalid or empty {state} endocrine outline")
    return before, after


def direct_members(labels, ds, geoms):
    members = defaultdict(dict)
    samples = {}
    for uid, g in geoms.items():
        y, x = sample(g, ds, labels.shape)
        if not len(x):
            continue
        samples[uid] = (y, x)
        comps, counts = np.unique(labels[y, x], return_counts=True)
        for comp, n in zip(comps, counts):
            if comp == 0 or n < 3 or n < 0.20 * len(y):
                continue
            members[int(comp)][uid] = n / len(y)
    return members, samples


def metrics(
    d, state, k, ids, component, window, samples, ds, pitch, geoms, observations
):
    pix = ds * pitch
    y, x = window
    cc = component
    # Perimeter distance of the original closed component, with explicit zero
    # padding for an island touching its bounding rectangle or image edge.
    depth = ndimage.distance_transform_edt(np.pad(cc, 1))[1:-1, 1:-1] * pix
    expanded = {}
    for radius in (2.0, 4.0, 6.0, 8.0):
        interior, n = ndimage.label(depth >= radius, np.ones((3, 3), bool))
        if n == 0:
            continue
        # Geodesic dilation would allow thin isthmuses to relabel an entire lobe.
        # Assign only within one cell radius of a persistent interior.
        dist, idx = ndimage.distance_transform_edt(interior == 0, return_indices=True)
        restored = interior[tuple(idx)]
        restored[(~cc) | (dist * pix > radius + 1.5)] = 0
        groups = defaultdict(list)
        for uid in ids:
            yf, xf = samples[uid]
            take = (yf >= y.start) & (yf < y.stop) & (xf >= x.start) & (xf < x.stop)
            votes = np.bincount(
                restored[yf[take] - y.start, xf[take] - x.start], minlength=n + 1
            )
            votes[0] = 0
            g = int(votes.argmax())
            fraction = votes[g] / len(yf)
            if g and fraction >= 0.40:
                groups[g].append((uid, fraction))
        for part in groups.values():
            if len(part) > 1:
                part = sorted(part)
                expanded[tuple(uid for uid, _ in part)] = (
                    radius,
                    min(f for _, f in part),
                )
    expanded.setdefault(tuple(sorted(ids)), (0.0, min(observations.values())))
    results = []
    area_um2 = float(cc.sum() * pix**2)
    for subset, (radius, fraction) in expanded.items():
        subset_geometry = geoms.loc[list(subset)].to_numpy()
        dist = (
            shapely.distance(subset_geometry[:, None], subset_geometry[None, :]) * pitch
        )
        # A zero gap is a valid edge between separate saved IDs.
        mst = minimum_spanning_tree(np.maximum(dist, 1e-5))
        max_gap = float(np.max(mst.data))
        union = shapely.union_all(subset_geometry)
        mid = union.centroid
        areas = shapely.area(subset_geometry) * pitch**2
        yy, xx = np.nonzero(cc)
        hull = cv2.convexHull(np.column_stack((xx, yy)).astype("int32"))
        solidity = min(1.0, cc.sum() / max(1, cv2.contourArea(hull)))
        results.append(
            {
                "donor": d,
                "state": state,
                "component": k,
                "current_uuids": ";".join(subset),
                "center_x_um": mid.x * pitch,
                "center_y_um": mid.y * pitch,
                "objects": len(subset),
                "neck_um": radius,
                "min_supported_fraction": fraction,
                "min_overlap_fraction": min(observations[u] for u in subset),
                "max_join_gap_um": max_gap,
                "mask_area_um2": area_um2,
                "mask_solidity": solidity,
                "summed_object_area_um2": areas.sum(),
                "largest_object_area_um2": areas.max(),
                "is_entire_intersection": len(subset) == len(ids),
            }
        )
    return results


def envelope_for(cc, pix):
    # Close gaps narrower than a cell radius inside each original island,
    # preserving the independent component identity on either side of a gap.
    radius = max(1, round(5 / pix))
    pad = radius + 1
    closed = cv2.morphologyEx(
        np.pad(cc.astype("uint8"), pad),
        cv2.MORPH_CLOSE,
        cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * radius + 1,) * 2),
    )
    return ndimage.binary_fill_holes(closed)[pad:-pad, pad:-pad]


def footprint_for(subset, near, samples, envelope, window, ds, pitch, geoms):
    # Retain classifier-envelope pixels within 15 µm of the selected objects.
    # A nearby excluded core always keeps its own territory. This matters for
    # giant classifier components containing both a real islet and a neighbor.
    sy, sx = window
    owned = np.zeros(envelope.shape, bool)
    protected = np.zeros(envelope.shape, bool)
    for uid in near:
        if uid not in samples:
            continue
        yy, xx = samples[uid]
        ok = (yy >= sy.start) & (yy < sy.stop) & (xx >= sx.start) & (xx < sx.stop)
        raster = owned if uid in subset else protected
        raster[yy[ok] - sy.start, xx[ok] - sx.start] = True
    if not owned.any():
        raise ValueError("No member in the classifier envelope")
    dist = ndimage.distance_transform_edt(~owned)
    selected = envelope & (dist * ds * pitch <= 15)
    if protected.any():
        selected &= dist < ndimage.distance_transform_edt(~protected)
    connected, _ = ndimage.label(selected, np.ones((3, 3), bool))
    selected &= np.isin(connected, np.unique(connected[owned & selected]))
    yy, xx = np.nonzero(
        np.diff(np.pad(selected, ((0, 0), (1, 1))).astype("int8"), axis=1)
    )
    rects = shapely.box(
        (xx[::2] + sx.start) * ds,
        (yy[::2] + sy.start) * ds,
        (xx[1::2] + sx.start) * ds,
        (yy[::2] + sy.start + 1) * ds,
    )
    region = shapely.union_all(rects)
    others = near - subset
    if others:
        region = region.difference(
            shapely.union_all(geoms.loc[sorted(others)].to_numpy())
        )
    if region.is_empty or not region.is_valid:
        raise ValueError("Invalid local classifier footprint")
    return region.wkb


def donor(args):
    release, review, archive, tag = args
    info = json.loads(
        (
            release.parents[1] / "data/development/v33-pubapp-handoff/donor_inputs.json"
        ).read_text()
    )[tag]
    pitch = info["native_pitch_um_xy"][0]
    labels, slices, ds = read_components(
        archive / "tmp/hypotheses_20261104_edge_inputs",
        archive / "output/app_hypotheses_20261104/shared/edge",
        tag,
    )
    rows = []
    census = []
    for state, geoms in zip(["previous", "current"], cores(release, review, tag)):
        members, samples = direct_members(labels, ds, geoms)
        n_shared = 0
        tree = shapely.STRtree(geoms.to_numpy())
        for k, window in enumerate(slices, 1):
            sy, sx = window
            near = set(
                geoms.index[
                    tree.query(
                        shapely.box(
                            sx.start * ds, sy.start * ds, sx.stop * ds, sy.stop * ds
                        )
                    )
                ]
            )
            if len(near) < 2:
                continue
            cc = labels[window] == k
            original = members.get(k, {})
            part = original.copy()
            envelope = envelope_for(cc, ds * pitch)
            for uid in near.difference(original):
                if uid not in samples:
                    continue
                yy, xx = samples[uid]
                ok = (
                    (yy >= sy.start)
                    & (yy < sy.stop)
                    & (xx >= sx.start)
                    & (xx < sx.stop)
                )
                cover = envelope[yy[ok] - sy.start, xx[ok] - sx.start].sum() / len(yy)
                if cover >= 0.70:
                    part[uid] = cover
            if len(part) < 2:
                continue
            n_shared += 1
            found = metrics(
                tag, state, k, list(part), cc, window, samples, ds, pitch, geoms, part
            )
            for row in found:
                subset = set(row["current_uuids"].split(";"))
                row["enclosed_additions"] = len(subset.difference(original))
                row["footprint_wkb"] = None
                if state == "current":
                    row["footprint_wkb"] = footprint_for(
                        subset, near, samples, envelope, window, ds, pitch, geoms
                    )
            rows.extend(found)
        census.append(
            {
                "donor": tag,
                "state": state,
                "objects": len(geoms),
                "outlines_sha256": geometry_digest(geoms),
                "intersected_components": len(members),
                "shared_components": n_shared,
                "objects_sampled": len(samples),
            }
        )
    return rows, census


def assess(table):
    table = table.copy()
    # One intact island can have a scalloped perimeter. A broad shared interior
    # and a short physical gap are independent of the number of fragments.
    table["decision"] = np.select(
        [
            (table.neck_um >= 4)
            & (table.max_join_gap_um <= 8)
            & (table.mask_solidity >= 0.5),
            (table.neck_um >= 2) & (table.max_join_gap_um <= 15),
            (table.objects >= 3)
            & (table.max_join_gap_um <= 15)
            & (table.mask_solidity >= 0.5),
        ],
        ["broad_shared_interior", "shared_interior", "fragmented_classifier_island"],
        default="weak_shared_component",
    )
    table["rank"] = np.select(
        [
            table.decision.eq("broad_shared_interior"),
            table.decision.eq("shared_interior"),
            table.decision.eq("fragmented_classifier_island"),
        ],
        [1, 2, 3],
        default=4,
    )
    return table.sort_values(
        ["rank", "objects", "neck_um", "max_join_gap_um", "donor", "component"],
        ascending=[True, False, False, True, True, True],
    )


def controls(release, review, groups, donors):
    """Score fixed visual controls only after discovery on both snapshots is complete."""
    truth = json.loads(
        Path(__file__).with_name("split_islet_controls.json").read_text()
    )
    calibration = json.loads(
        (
            release.parents[1] / "data/development/v33-pubapp-handoff/donor_inputs.json"
        ).read_text()
    )
    positive = []
    neighbor = []
    for donor in donors:
        confirmed = truth["confirmed_islands"].get(donor, [])
        distinct = truth["distinct_islands"].get(donor, [])
        if not (confirmed or distinct):
            continue
        _before, after = cores(release, review, donor)
        cross = pd.read_parquet(review / "endocrine" / donor / "object_review.parquet")
        fixed = {item["survivor"]: set(item["members"]) for item in confirmed}
        candidates = groups.loc[
            (groups.donor == donor) & (groups.state == "previous")
        ].copy()
        candidates["members"] = candidates.current_uuids.map(
            lambda x: set(x.split(";"))
        )
        current = groups.loc[(groups.donor == donor) & (groups.state == "current")]
        pitch = calibration[donor]["native_pitch_um_xy"][0]
        for uid, expected in fixed.items():
            score = [
                len(expected & members) / len(expected | members)
                for members in candidates.members
            ]
            matched = bool(score) and max(score) > 0
            best = candidates.iloc[np.argmax(score)] if matched else None
            members = best.members if matched else set()
            exact = members == expected
            rank = int(best["rank"]) if matched else None
            component = int(best.component) if matched else None
            successors = set(cross.current_uuid.reindex(sorted(expected)).tolist())
            resolved = successors == {uid}
            residual = int(current.component.eq(component).sum()) if matched else None
            positive.append(
                {
                    "donor": donor,
                    "known_survivor": uid,
                    "previous_members": len(expected),
                    "detected_members": len(expected & members),
                    "extra_members": len(members - expected),
                    "exact": exact,
                    "detected_rank": rank,
                    "component": component,
                    "residual_shared_groups": residual,
                    "resolved_to_expected_survivor": resolved,
                    "pass_check": bool(
                        exact and rank < 4 and resolved and residual == 0
                    ),
                }
            )
        distinct_pairs = {
            tuple(sorted(pair)) for pair in [*distinct, *combinations(fixed, 2)]
        }
        for a, b in sorted(distinct_pairs):
            set_a = fixed.get(a, {a})
            set_b = fixed.get(b, {b})
            joined = candidates.loc[
                [bool(ids & set_a) and bool(ids & set_b) for ids in candidates.members]
            ]
            promoted = int(joined["rank"].lt(4).sum())
            survivor_a, survivor_b = cross.current_uuid.loc[[a, b]]
            group_ids = {survivor_a, survivor_b}
            promoted_now = sum(
                group_ids <= set(row.current_uuids.split(";"))
                for row in current.loc[current["rank"] < 4].itertuples()
            )
            neighbor.append(
                {
                    "donor": donor,
                    "survivor_a": survivor_a,
                    "survivor_b": survivor_b,
                    "native_outline_gap_um": after[survivor_a].distance(
                        after[survivor_b]
                    )
                    * pitch,
                    "candidate_groups_joining_both": promoted,
                    "weak_groups_joining_both": int(joined["rank"].eq(4).sum()),
                    "current_candidates_joining_both": promoted_now,
                    "pass_check": survivor_a != survivor_b
                    and promoted == 0
                    and promoted_now == 0,
                }
            )
    return pd.DataFrame(positive), pd.DataFrame(neighbor)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("release", "review", "archive", "output"):
        p.add_argument(key, type=Path)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--donor", action="append")
    opts = p.parse_args()
    release, review, archive = map(
        Path.resolve, [opts.release, opts.review, opts.archive]
    )
    opts.output.mkdir(parents=True, exist_ok=True)
    registered = json.loads(
        (
            release.parents[1] / "data/development/v33-pubapp-handoff/donor_inputs.json"
        ).read_text()
    )
    donors = opts.donor or sorted(registered)
    rows = []
    census = []
    with ProcessPoolExecutor(opts.workers) as ex:
        for result, counts in ex.map(
            donor, [(release, review, archive, d) for d in donors]
        ):
            rows.extend(result)
            census.extend(counts)
    groups = assess(pd.DataFrame(rows))
    actual = groups.loc[
        groups.state.eq("current"),
        ["donor", "component", "current_uuids", "footprint_wkb"],
    ]
    actual.to_parquet(opts.output / "current-footprints.parquet", index=False)
    for state, tab in groups.drop(columns="footprint_wkb").groupby("state"):
        tab.to_csv(opts.output / (state + ".csv"), index=False)
    tallies = pd.DataFrame(census)
    assert tallies.objects.eq(tallies.objects_sampled).all(), (
        "Unsampled endocrine geometry"
    )
    tallies.to_csv(opts.output / "census.csv", index=False)
    positive, nearby = controls(release, review, groups, donors)
    positive.to_csv(opts.output / "positive-controls.csv", index=False)
    nearby.to_csv(opts.output / "distinct-merged-islands.csv", index=False)
    for table in [positive, nearby]:
        if not table.empty and not table.pass_check.all():
            raise ValueError(
                f"Split-islet ancestry control failed: {table.loc[~table.pass_check].to_dict('records')}"
            )


if __name__ == "__main__":
    main()
