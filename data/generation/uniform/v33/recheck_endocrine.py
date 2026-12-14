"""Reconcile restored cells and v33 endocrine footprints in native pixel coordinates."""

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

import cv2
import numpy as np
import pandas as pd
import shapely
import tifffile
from scipy import ndimage
from shapely.geometry import shape

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "research"))
from h1_edge_eligibility_20261024 import restrict_to_tissue

ENDO = {"Alpha cell", "Beta cell", "Delta cell", "CHGA+ hormone-negative"}
# Verified on registered INS, GCG, SST and CHGA at the three owner bookmarks (µm).
# Two anatomically separate islands are visible in the first field.
BOOKMARK_COMPONENTS = {234, 591, 639, 761}


def footprint(labels, slices, component, ds, pitch, close_um=0):
    """Convert the original classifier pixel squares to a continuous native ROI."""
    yy, xx = slices[component - 1]
    sub = labels[yy, xx] == component
    if close_um:
        radius = max(1, round(close_um / (ds * pitch)))
        pad = radius + 1
        sub = cv2.morphologyEx(
            np.pad(sub.astype("uint8"), pad),
            cv2.MORPH_CLOSE,
            cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * radius + 1,) * 2),
        )
        sub = ndimage.binary_fill_holes(sub)[pad:-pad, pad:-pad]
    y, x = np.nonzero(np.diff(np.pad(sub, ((0, 0), (1, 1))).astype("int8"), axis=1))
    rectangles = shapely.box(
        (xx.start + x[::2]) * ds,
        (yy.start + y[::2]) * ds,
        (xx.start + x[1::2]) * ds,
        (yy.start + y[::2] + 1) * ds,
    )
    return shapely.union_all(rectangles)


def read_components(source, history, donor):
    case = int(donor.split("_")[1])
    checks = json.loads((history / "audits" / f"{case}.json").read_text())

    def verified(relative):
        file = (source / relative).resolve()
        with file.open("rb") as stream:
            if (
                hashlib.file_digest(stream, "sha256").hexdigest()
                != checks["source_sha256"][str(file)]
            ):
                raise ValueError(f"Changed endocrine classifier input: {file}")
        return file

    mask = np.load(verified(f"fit/{donor}.mask.npy"))
    ds = json.loads(verified(f"planes/{donor}.planes.json").read_text())["downsample"]
    features = json.loads(verified(f"inputs/tissue/{donor}.geojson").read_text())[
        "features"
    ]
    tissue = shapely.union_all(
        [
            shapely.make_valid(shape(f["geometry"]))
            for f in features
            if f["properties"].get("classification", {}).get("name") == "Tissue"
        ]
    )
    mask = restrict_to_tissue(mask, tissue, ds)
    if mask.sum() != checks["tissue_selected_foreground_pixels"]:
        raise ValueError("Selected tissue differs from the acquisition audit")
    labels, _ = ndimage.label(mask, np.ones((3, 3), bool))
    return labels, ndimage.find_objects(labels), ds


def shared_components(
    bundle,
    donor,
    ancestors,
    labels,
    slices,
    ds,
    pitch,
    outlines,
    cells,
    component_at_center,
):
    """Test for a hormone-positive bridge through a wide part of the original field."""
    groups = defaultdict(list)
    for uid, ids in ancestors.items():
        for k in ids:
            groups[k].append(uid)
    groups = {k: ids for k, ids in groups.items() if len(ids) > 1}
    classifier = (
        bundle
        / "qupath-snapshot/classifiers/pixel_classifiers"
        / f"Islets_{donor}.json"
    )
    ops = json.loads(classifier.read_text())["op"]
    factors = dict(
        zip(
            [c["channelName"] for c in ops["colorTransforms"]],
            ops["op"]["ops"][0]["values"],
        )
    )
    path = json.loads((bundle / "registered_images.json").read_text())[donor]["path"]
    hot = np.zeros(labels.shape, bool)
    with tifffile.TiffFile(path) as tif:
        names = [
            c.get("Name")
            for c in ElementTree.fromstring(tif.ome_metadata).findall(
                ".//{*}Pixels/{*}Channel"
            )
        ]
        level = next(l for l in tif.series[0].levels if l.shape[-2:] == labels.shape)
        active = [m for m in ("INS", "GCG", "SST") if m in factors]
        if not active:
            raise ValueError(f"{donor}: classifier has no active hormone channels")
        for marker in active:
            plane = level.pages[names.index(marker)].asarray(maxworkers=2)
            hot |= cv2.medianBlur(plane, 3) * factors[marker] >= 1.25
    density = cv2.GaussianBlur(hot.astype("float32"), (0, 0), 3.5 / (ds * pitch))
    restored_counts = component_at_center[cells.restored].value_counts()
    accepted, records = set(), []
    for k, ids in sorted(groups.items()):
        ys, xs = slices[k - 1]
        sub = labels[ys, xs] == k
        radius = max(1, round(3.5 / (ds * pitch)))
        eroded = cv2.erode(
            sub.astype("uint8"),
            cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * radius + 1,) * 2),
            borderType=cv2.BORDER_CONSTANT,
            borderValue=0,
        )
        core, n = ndimage.label(
            (eroded > 0) & (density[ys, xs] >= 0.22), np.ones((3, 3), bool)
        )
        best, fractions = [], []
        for uid in ids:
            geom = outlines[uid]
            x0, y0, x1, y1 = geom.bounds
            xmin, xmax = max(xs.start, int(x0 / ds)), min(xs.stop, int(x1 / ds) + 1)
            ymin, ymax = max(ys.start, int(y0 / ds)), min(ys.stop, int(y1 / ds) + 1)
            yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
            inside = shapely.contains_xy(geom, (xx + 0.5) * ds, (yy + 0.5) * ds)
            votes = np.bincount(
                core[yy[inside] - ys.start, xx[inside] - xs.start], minlength=n + 1
            )
            votes[0] = 0
            component = int(votes.argmax())
            best.append(component)
            fractions.append(float(votes[component] * ds * ds / geom.area))
        qualified = (
            len(set(best)) == 1
            and best[0] > 0
            and min(fractions) >= 0.40
            and all(ancestors[i] == {k} for i in ids)
            and restored_counts.get(k, 0) > 0
        )
        if qualified:
            accepted.add(k)
        records.append(
            {
                "component": k,
                "objects": len(ids),
                "restored_at_center": int(restored_counts.get(k, 0)),
                "min_hormone_bridge_fraction": min(fractions),
                "common_bridge": len(set(best)) == 1 and best[0] > 0,
                "decision": "merge_hormone_supported"
                if qualified
                else "retain_separate",
                "source_uuids": ";".join(sorted(ids)),
            }
        )
    return accepted, pd.DataFrame(records)


def confirmed_split_groups(records, donor, outlines):
    """Resolve reviewed native polygons and distinct surviving UUIDs for this donor."""
    groups = []
    used = set()
    for row in records:
        ids = row["member_uuids"]
        if not isinstance(ids, list) or len(ids) < 2 or len(ids) != len(set(ids)):
            raise ValueError(
                f"{donor}: each confirmed split needs distinct member UUIDs"
            )
        if not set(ids) <= set(outlines.index) or used.intersection(ids):
            raise ValueError(
                f"{donor}: missing, retired or repeated member UUID in {ids}"
            )
        roi = shapely.from_wkb(row["footprint_wkb"])
        if not roi.is_valid or roi.geom_type != "Polygon" or roi.is_empty:
            raise ValueError(
                f"{donor}: review footprint must be one valid native polygon"
            )
        if not shapely.intersects(outlines.loc[ids].to_numpy(), roi).all():
            raise ValueError(
                f"{donor}: review footprint misses a listed member of {ids}"
            )
        groups.append((tuple(sorted(ids)), roi))
        used.update(ids)
    return sorted(groups, key=lambda item: item[0])


def fit_confirmed_group(roi, members, protected, tissue, shapes, parents):
    """Fit the reviewed bridge to whole cells while protecting other annotated islands."""
    old = shapely.union_all(members)
    # Clip the new footprint to the reviewed Tissue before fitting whole cells.
    # Any already accepted contour or membership is preserved, including edge cells.
    roi = roi.intersection(tissue).union(old)
    occupied = shapely.union_all(protected)
    if any(
        roi.covers(g.representative_point())
        and not old.covers(g.representative_point())
        for g in protected
    ):
        raise ValueError(
            "Confirmed footprint encloses a separate, unlisted endocrine core"
        )
    roi = roi.difference(occupied).union(old)
    if not len(shapes):
        raise ValueError("No native cells intersect the confirmed footprint")
    fraction = shapely.area(shapely.intersection(shapes, roi)) / shapely.area(shapes)
    picked = parents.isna().to_numpy() & (fraction >= 0.5)
    for i in np.flatnonzero(picked):
        cell = shapes[i]
        if not tissue.covers(cell) or cell.intersection(occupied).area > 0.01:
            picked[i] = False
    if old.geom_type == "Polygon" and roi.equals(old) and all(
        old.covers(cell) for cell in shapes[picked]
    ):
        # Touching reviewed cores already form a single native polygon.
        # Preserve every saved vertex when no outside whole cell needs fitting.
        return old, parents.index[picked]
    # Inside and boundary cells already assigned to a member are represented by
    # its current contour. Other parents retain their entire native segmentation.
    cut = (fraction > 0) & ~picked & ~parents.isin(members.index).to_numpy()
    region = shapely.union_all(
        [roi.difference(shapely.union_all(shapes[cut])), old, *shapes[picked]]
    )
    region = shapely.set_precision(region, 0.01)
    if region.geom_type == "MultiPolygon":
        # Subtracting cells at a curved outside edge can leave detached islands
        # of unassigned background. Only the polygon containing all actual
        # members and new whole cells contributes to the reviewed footprint.
        centers = [g.representative_point() for g in [*members, *shapes[picked]]]
        parts = [p for p in region.geoms if all(p.covers(q) for q in centers)]
        if len(parts) == 1:
            region = parts[0]
    if not region.is_valid or region.geom_type != "Polygon" or region.is_empty:
        raise ValueError(
            "Reviewed members have no continuous whole-cell footprint inside Tissue"
        )
    for g in [*members, *shapes[picked]]:
        if g.difference(region).area > 0.008 * g.length + 0.01:
            raise ValueError(
                "A reviewed contour or accepted whole cell was cut during fitting"
            )
    return region, parents.index[picked]


def apply_confirmed_groups(release, donor, dest, manifest):
    """Apply independently reviewed UUID groups after the existing v33 reconciliation.

    dest contains the baseline outputs for this donor in a staging directory.
    Original IDs and the pre-existing memberships, names and updates of other
    objects survive this pass. Reconcile the resulting tables before QuPath save.
    """
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    donor_inputs = json.loads((bundle / "donor_inputs.json").read_text())
    manifest_rows = json.loads(manifest.read_text())
    if unknown := set(manifest_rows) - set(donor_inputs):
        raise ValueError(
            f"Unknown donor in reviewed split group manifest: {sorted(unknown)}"
        )
    records = manifest_rows.get(donor, [])
    if not records:
        return
    cross = pd.read_parquet(dest / "object_review.parquet")
    if cross.anatomy_action.eq("merge_confirmed_fragments").any():
        raise ValueError(
            "Apply the full manifest to the pre-audit stage for this donor"
        )
    native = pd.read_csv(
        release / "reviewed-cores/outlines" / (donor + ".tsv.gz"), sep="\t"
    ).set_index("object_id")
    current = cross.index[cross.current_uuid.eq(cross.index)]
    outlines = pd.Series(
        shapely.from_wkb(native.loc[current, "wkb"].to_numpy()), index=current
    )
    updates = pd.read_csv(dest / "corrected_cores.tsv.gz", sep="\t").set_index(
        "object_id"
    )
    outlines.loc[updates.index] = shapely.from_wkb(updates.wkb.to_numpy())
    groups = confirmed_split_groups(records, donor, outlines)
    tissue = shapely.from_wkb(
        native.loc[native.object_class.eq("Tissue"), "wkb"].item()
    )
    pixel_area = np.prod(donor_inputs[donor]["native_pitch_um_xy"])
    prior = pd.read_parquet(
        release / "restored-typing/review/inventory" / (donor + ".parquet"),
        columns=["assigned_core_uuid"],
    ).assigned_core_uuid
    parent = prior.copy()
    old_moves = pd.read_parquet(dest / "cell_transfers.parquet")
    parent.loc[old_moves.index] = old_moves.current_core
    candidates = pd.read_parquet(dest / "outside_signal.parquet")
    names = cross.loc[current, "new_name"].copy()
    classes = cross.loc[current, "new_class"].copy()
    names.update(updates.name)
    classes.update(updates.object_class)
    used_names = set(cross.new_name) | set(names)
    roi_tree = shapely.STRtree(
        [roi.union(shapely.union_all(outlines.loc[list(ids)])) for ids, roi in groups]
    )
    by_group = [{} for _ in groups]
    source = release / "restored-typing/contours" / (donor + ".tsv.gz")
    for frame in pd.read_csv(
        source, sep="\t", usecols=["object_id", "cell_wkb"], chunksize=12000
    ):
        shapes = shapely.from_wkb(frame.cell_wkb.to_numpy())
        obj_ids = frame.object_id.to_numpy()
        rows, hit_groups = roi_tree.query(shapes, predicate="intersects")
        for i, j in zip(rows, hit_groups):
            by_group[j][obj_ids[i]] = shapes[i]
    for (ids, roi), hits in zip(groups, by_group):
        members = outlines.loc[list(ids)]
        winner = max(ids, key=lambda uid: (outlines[uid].area, uid))
        other = outlines.drop(list(ids))
        cell_shapes = np.array(list(hits.values()), dtype=object)
        # Include protected cores touched by any potentially gained whole cell.
        extent = shapely.box(*shapely.total_bounds([roi, *members, *cell_shapes]))
        others = other.loc[shapely.intersects(other.to_numpy(), extent)]
        selected = parent.loc[list(hits)]
        try:
            geom, gained = fit_confirmed_group(
                roi, members, others, tissue, cell_shapes, selected
            )
        except ValueError as exc:
            raise ValueError(f"{donor}: confirmed members {ids}: {exc}") from exc
        outlines = outlines.drop([uid for uid in ids if uid != winner])
        outlines.at[winner] = geom
        parent.loc[parent.isin(ids)] = winner
        parent.loc[gained] = winner
        source_rows = cross.current_uuid.isin(ids)
        cross.loc[source_rows, "current_uuid"] = winner
        cross.loc[source_rows, "anatomy_action"] = "merge_confirmed_fragments"
        candidates.loc[candidates.new_core.isin(ids), "new_core"] = winner
        new_positives = candidates.index.intersection(gained)
        candidates.loc[new_positives, "new_core"] = winner
        candidates.loc[new_positives, "geometry_decision"] = "include_whole_cell"
        count = int(parent.eq(winner).sum())
        area = geom.area * pixel_area
        cls = (
            "EndocrineSingle"
            if count == 1
            else ("Islet" if area >= 962 else "EndocrineCluster")
        )
        name = names[winner]
        if classes[winner] != cls:
            prefix = {
                "EndocrineSingle": "Single",
                "EndocrineCluster": "Cluster",
                "Islet": "Islet",
            }[cls] + "_"
            name = prefix + str(
                max(
                    [int(n[len(prefix) :]) for n in used_names if n.startswith(prefix)],
                    default=0,
                )
                + 1
            )
            used_names.add(name)
        updates = updates.drop([uid for uid in ids if uid != winner], errors="ignore")
        updates.loc[
            winner, ["name", "object_class", "area_um2", "whole_cells", "wkb"]
        ] = [name, cls, area, count, geom.wkb_hex]
    moved = parent.notna() & parent.ne(prior.fillna(""))
    transfers = pd.DataFrame(
        {"prior_core": prior[moved], "current_core": parent[moved]}
    )
    stats = json.loads((dest / "summary.json").read_text())
    stats.update(
        merged_fragments=int(cross.current_uuid.ne(cross.index).sum()),
        updated_outlines=len(updates),
        transferred_cells=len(transfers),
        new_members=int(transfers.prior_core.isna().sum()),
        included_exterior_signals=int(candidates.new_core.notna().sum()),
    )
    with TemporaryDirectory(dir=dest) as tmp:
        stage = Path(tmp)
        cross.to_parquet(stage / "object_review.parquet")
        transfers.to_parquet(stage / "cell_transfers.parquet")
        candidates.to_parquet(stage / "outside_signal.parquet")
        updates.sort_index().to_csv(
            stage / "corrected_cores.tsv.gz", sep="\t", index_label="object_id"
        )
        (stage / "summary.json").write_text(json.dumps(stats, indent=2) + "\n")
        for path in stage.iterdir():
            path.replace(dest / path.name)


def analyze(release, archive, donor, dest, confirmed_groups=None):
    dest.mkdir(parents=True, exist_ok=True)
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    meta = json.loads((bundle / "donor_inputs.json").read_text())[donor]
    pitch, pitch_y = meta["native_pitch_um_xy"]
    if not np.isclose(pitch, pitch_y):
        raise ValueError("Expected isotropic endocrine classifier input")
    restored = release / "restored-typing"
    hist = archive / "output/app_hypotheses_20261104/shared/edge"
    native = pd.read_csv(
        release / "reviewed-cores/outlines" / f"{donor}.tsv.gz", sep="\t"
    ).set_index("object_id")
    objects = pd.read_parquet(
        release / "image-edge/objects" / f"{donor}.parquet"
    ).sort_index()
    outlines = pd.Series(
        shapely.from_wkb(native.loc[objects.index, "wkb"].to_numpy()),
        index=objects.index,
    )
    refs = pd.read_parquet(
        hist / "objects" / f"{int(donor.split('_')[1])}.parquet"
    ).set_index("object_id")
    ancestry = (
        refs.loc[objects.prior_object_id, "preclip_components"].fillna("").astype(str)
    )
    ancestors = {
        uid: {int(v) for v in val.split(";") if v}
        for uid, val in zip(objects.index, ancestry)
    }
    labels, slices, ds = read_components(
        archive / "tmp/hypotheses_20261104_edge_inputs", hist, donor
    )
    state = pd.read_parquet(
        release / "eligibility-and-margins/approved-input-join" / f"{donor}.parquet",
        columns=["x_um", "y_um", "typing_route", "assigned_core_uuid"],
    )
    inv = pd.read_parquet(
        restored / "review/inventory" / f"{donor}.parquet",
        columns=["phenotype", "qc_typing_eligible", "edge_adjusted_physical_eligible"],
    )
    cells = state.join(inv, validate="one_to_one")
    new = pd.read_parquet(
        restored / "reopened_cell_decisions.parquet",
        filters=[("donor", "==", donor)],
        columns=["object_id", "label", "localized_bits", "disposition"],
    ).set_index("object_id")
    if not (
        new.index.is_unique
        and new.index.isin(cells.index).all()
        and objects.index.is_unique
    ):
        raise ValueError(f"{donor}: UUID mismatch")
    cells["restored"] = cells.index.isin(new.index)
    cells["localized_endocrine"] = (
        new.localized_bits.reindex(cells.index, fill_value=0)
        .astype(int)
        .map(lambda x: bool(x & 15))
    )
    # The archived table used a rounded pixel pitch when exporting centroids.
    # These centers only screen candidates. Exact native cell polygons decide membership.
    points = shapely.points(cells[["x_um", "y_um"]].to_numpy() / 0.3774)
    tree = shapely.STRtree(points)
    x = np.floor(shapely.get_x(points) / ds).astype(int).clip(0, labels.shape[1] - 1)
    y = np.floor(shapely.get_y(points) / ds).astype(int).clip(0, labels.shape[0] - 1)
    component_at_center = pd.Series(labels[y, x], index=cells.index)
    tree_old = shapely.STRtree(outlines.to_numpy())
    tracked = (
        cells.restored & cells.assigned_core_uuid.isna() & cells.localized_endocrine
    )
    candidates = cells.loc[tracked].copy()
    candidates["component"] = component_at_center.loc[tracked]
    candidates["nearest_object"] = outlines.index.to_numpy()[
        tree_old.nearest(points[tracked])
    ]
    candidates["distance_um"] = (
        shapely.distance(
            points[tracked], outlines.loc[candidates.nearest_object].to_numpy()
        )
        * pitch
    )
    candidates["geometry_decision"] = "no_matching_classifier_support"
    candidates["new_core"] = pd.Series(None, index=candidates.index, dtype=object)
    objects["restored_core_cells"] = (
        cells.loc[cells.restored, "assigned_core_uuid"]
        .value_counts()
        .reindex(objects.index, fill_value=0)
    )
    objects["restored_named_endocrine"] = (
        cells.loc[cells.restored & cells.phenotype.isin(ENDO), "assigned_core_uuid"]
        .value_counts()
        .reindex(objects.index, fill_value=0)
    )
    objects["nearby_unassigned_endocrine_signal"] = (
        candidates.loc[candidates.distance_um <= 20, "nearest_object"]
        .value_counts()
        .reindex(objects.index, fill_value=0)
    )
    objects["preclip_components"] = ancestry.to_numpy()
    objects["anatomy_action"] = "retain"
    objects["current_uuid"] = objects.index
    donor_bookmarks = BOOKMARK_COMPONENTS if donor == "Aab_6558" else set()
    supported, siblings = shared_components(
        bundle,
        donor,
        ancestors,
        labels,
        slices,
        ds,
        pitch,
        outlines,
        cells,
        component_at_center,
    )
    if len(siblings):
        siblings.loc[siblings.component.isin(donor_bookmarks), "decision"] = (
            "merge_bookmarked_field"
        )
    siblings.to_csv(dest / "shared_components.csv", index=False)
    regions = {
        k: footprint(
            labels, slices, k, ds, pitch, close_um=7 if k in donor_bookmarks else 3.5
        )
        for k in donor_bookmarks | supported
    }
    # Fetch the native cell shapes for the reopened positives and for every cell
    # around a confirmed split. A non-endocrine cell can belong to an islet core.
    needed = set(candidates.index)
    for region in regions.values():
        needed.update(cells.index[tree.query(region.buffer(35 / pitch))])
    cell_shapes = {}
    for part in pd.read_csv(
        restored / "contours" / f"{donor}.tsv.gz",
        sep="\t",
        usecols=["object_id", "cell_wkb"],
        chunksize=12000,
    ):
        part = part.loc[part.object_id.isin(needed)]
        cell_shapes.update(
            zip(part.object_id, shapely.from_wkb(part.cell_wkb.to_numpy()))
        )
    if set(cell_shapes) != needed:
        raise ValueError(f"{donor}: native cell shapes missing")
    geoms, assignments, removed = {}, {}, set()
    for k, region in sorted(regions.items()):
        indices = tree_old.query(region, predicate="intersects")
        members = []
        for i in indices:
            uid, geom = outlines.index[i], outlines.iloc[i]
            if ancestors[uid] == {k} or (
                k in donor_bookmarks
                and region.intersection(geom).area > 0.65 * geom.area
            ):
                members.append(uid)
        if len(members) < 2 or removed.intersection(members):
            raise ValueError(f"{donor}: incomplete or overlapping bookmarked group {k}")
        winner = max(members, key=lambda uid: (outlines[uid].area, uid))
        region = shapely.union_all([region, *outlines.loc[members]])
        # Neighboring islands can have overlapping buffered classifier proposals.
        # The owner-reviewed contours and their cells take precedence.
        protected = [
            outlines.iloc[i]
            for i in tree_old.query(region, predicate="intersects")
            if outlines.index[i] not in members
        ]
        if protected:
            region = region.difference(shapely.union_all(protected))
        near = cells.index[tree.query(region.buffer(25 / pitch))]
        ids = [uid for uid in near if uid in cell_shapes]
        shapes = np.asarray([cell_shapes[i] for i in ids])
        share = shapely.area(shapely.intersection(shapes, region)) / shapely.area(
            shapes
        )
        prior = cells.loc[ids, "assigned_core_uuid"]
        picked = ((share >= 0.5) & prior.isna().to_numpy()) | prior.isin(
            members
        ).to_numpy()
        cut = (share > 0) & ~picked
        # Snap the outside to whole native segmentations. Remove only boundary cuts;
        # observed interior gaps belong to the anatomical footprint.
        region = region.difference(shapely.union_all(shapes[cut]))
        region = shapely.union_all([region, *shapes[picked], *outlines.loc[members]])
        geoms[winner] = region
        removed.update(set(members) - {winner})
        objects.loc[members, "current_uuid"] = winner
        objects.loc[members, "anatomy_action"] = (
            "merge_bookmarked_fragments"
            if k in donor_bookmarks
            else "merge_hormone_supported_fragments"
        )
        for uid in np.asarray(ids)[picked]:
            if pd.isna(cells.at[uid, "assigned_core_uuid"]):
                assignments[uid] = winner
    # Evaluate unassigned, localized endocrine signal on every donor. A new
    # membership needs the original classifier and at least half the cell area.
    for k, subset in candidates.loc[candidates.component > 0].groupby("component"):
        field = regions.get(k)
        if field is None:
            field = footprint(labels, slices, k, ds, pitch)
        for row in subset.itertuples():
            uid = row.Index
            geom = cell_shapes[uid]
            share = geom.intersection(field).area / geom.area
            candidates.at[uid, "classifier_cell_fraction"] = share
            if uid in assignments:
                continue
            target = row.nearest_object
            current = objects.at[target, "current_uuid"]
            if share < 0.5 or k not in ancestors[target]:
                candidates.at[uid, "geometry_decision"] = (
                    "insufficient_support_for_existing_core"
                )
                continue
            boundary = geoms.get(current, outlines.loc[current])
            # A localized cell must touch its object at segmentation precision.
            # Separated positives remain individually available for visual typing.
            if geom.distance(boundary) * pitch > 0.65:
                candidates.at[uid, "geometry_decision"] = "separate_from_existing_core"
                continue
            others = tree_old.query(geom, predicate="intersects")
            if any(
                objects.current_uuid.iloc[i] != current
                and outlines.iloc[i].intersection(geom).area > 0.01
                for i in others
            ):
                candidates.at[uid, "geometry_decision"] = "competing_core"
                continue
            expanded = shapely.union_all([boundary, geom])
            if expanded.geom_type != "Polygon":
                bridge = shapely.shortest_line(boundary, geom).buffer(0.32 / pitch)
                if bridge.is_empty:
                    bridge = shapely.intersection(
                        boundary.boundary, geom.boundary
                    ).buffer(0.32 / pitch)
                bridge = bridge.intersection(field)
                expanded = shapely.union_all([expanded, bridge])
                if expanded.geom_type != "Polygon" or any(
                    objects.current_uuid.iloc[i] != current
                    and outlines.iloc[i].intersection(bridge).area > 0.01
                    for i in tree_old.query(bridge, predicate="intersects")
                ):
                    candidates.at[uid, "geometry_decision"] = (
                        "separate_from_existing_core"
                    )
                    continue
            geoms[current] = expanded
            assignments[uid] = current
            if objects.at[current, "anatomy_action"] == "retain":
                objects.at[current, "anatomy_action"] = "include_restored_cell"
    for uid, target in assignments.items():
        if uid in candidates.index:
            candidates.at[uid, "geometry_decision"] = "include_whole_cell"
            candidates.at[uid, "new_core"] = target
    # Transferring an old parent transfers every existing member, including cells
    # outside QC. Each historical key and its successor remain available for joins.
    parent = cells.assigned_core_uuid.map(objects.current_uuid)
    parent.update(pd.Series(assignments, dtype=object))
    moved = parent.notna() & parent.ne(cells.assigned_core_uuid.fillna(""))
    transfers = pd.DataFrame(
        {"prior_core": cells.assigned_core_uuid[moved], "current_core": parent[moved]}
    )
    transfers.to_parquet(dest / "cell_transfers.parquet")
    reserve = {
        cls: max(
            [
                int(v.split("_")[-1])
                for v in objects.loc[objects.new_class == cls, "new_name"]
            ]
            + [0]
        )
        for cls in ["Islet", "EndocrineCluster", "EndocrineSingle"]
    }
    updates = []
    for uid, geom in sorted(geoms.items()):
        if geom.geom_type == "MultiPolygon":
            parts = sorted(geom.geoms, key=lambda part: part.area, reverse=True)
            if sum(p.area for p in parts[1:]) * pitch * pitch_y < 0.02:
                geom = parts[0]
        geom = shapely.set_precision(geom, 0.01)
        if not geom.is_valid or geom.is_empty:
            raise ValueError(f"{donor}: invalid corrected core {uid}")
        count = int(parent.eq(uid).sum())
        area = geom.area * pitch * pitch_y
        cls = (
            "EndocrineSingle"
            if count == 1
            else ("Islet" if area >= 962 else "EndocrineCluster")
        )
        name = objects.at[uid, "new_name"]
        if cls != objects.at[uid, "new_class"]:
            reserve[cls] += 1
            name = {
                "EndocrineCluster": "Cluster",
                "Islet": "Islet",
                "EndocrineSingle": "Single",
            }[cls] + f"_{reserve[cls]}"
        updates.append(
            {
                "object_id": uid,
                "name": name,
                "object_class": cls,
                "area_um2": area,
                "whole_cells": count,
                "wkb": geom.wkb_hex,
            }
        )
    pd.DataFrame(
        updates,
        columns=["object_id", "name", "object_class", "area_um2", "whole_cells", "wkb"],
    ).to_csv(dest / "corrected_cores.tsv.gz", sep="\t", index=False)
    objects[
        [
            "new_name",
            "new_class",
            "restored_core_cells",
            "restored_named_endocrine",
            "nearby_unassigned_endocrine_signal",
            "preclip_components",
            "anatomy_action",
            "current_uuid",
        ]
    ].to_parquet(dest / "object_review.parquet")
    candidates.to_parquet(dest / "outside_signal.parquet")
    summary = {
        "donor": donor,
        "original_objects": len(objects),
        "restored_cells": len(new),
        "merged_fragments": len(removed),
        "updated_outlines": len(updates),
        "new_members": len(assignments),
        "transferred_cells": len(transfers),
        "exterior_signals": len(candidates),
        "included_exterior_signals": int(candidates.new_core.notna().sum()),
    }
    (dest / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if confirmed_groups is not None:
        apply_confirmed_groups(release, donor, dest, confirmed_groups)
        summary = json.loads((dest / "summary.json").read_text())
    print(summary, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("donor")
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--confirmed-groups",
        type=Path,
        help="Reviewed v33 split groups and native-pixel polygon footprints, keyed by donor",
    )
    args = parser.parse_args()
    analyze(
        args.release.resolve(),
        args.archive,
        args.donor,
        args.output / args.donor,
        args.confirmed_groups,
    )
