"""Prepare geometry-only proposals against a sealed generation for image QA.

V33_RUN identifies the sealed reference, not the output. The receipt is preview-only: it does not
authorize new cell assignments, object classes, distance tables or building a release.
"""
import argparse
import json
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import shapely

import image_edges
import object_calls
import roots
from object_geometry import (MERGE_UM, limit_invaginations, merged_core_groups, reassociate_added_area,
                             ring_additions, screen_neighbors)


def propose(physical, eligible, banded, tissue, dx, dy, cells, scope):
    """Apply the merge and fill rules provisionally, stopping short of changing scientific membership."""
    cell_tree = shapely.STRtree(shapely.from_wkb(cells.cell_wkb.to_numpy()))
    cell_ids = cells.cell_uuid.to_numpy()
    current = {uid: physical[uid] for uid in sorted(eligible)}
    original_areas = {uid: g.area for uid, g in current.items()}
    lineage = {uid: (uid,) for uid in current}
    fixed = {uid: g for uid, g in physical.items() if uid not in current}
    changes, reviews, links = [], [], []
    pending = set(current)
    step = 0
    while True:
        pairs = screen_neighbors(current, set(current) & banded, tissue, dx, dy)
        components = merged_core_groups(current, pairs, original_areas)
        group_of = {uid: survivor for survivor, (members, _) in components.items() for uid in members}
        for pair in pairs:
            if pair.distance_um <= MERGE_UM:
                links.append(dict(pass_number=step, survivor_uuid=group_of[pair.first], **asdict(pair)))
        for survivor, (members, outline) in components.items():
            lineage[survivor] = tuple(sorted(source for uid in members for source in lineage[uid]))
            for uid in members:
                if uid != survivor:
                    del lineage[uid], current[uid]
                    pending.discard(uid)
            current[survivor] = outline
            pending.add(survivor)
        if not pending:
            break
        neighbors = {**fixed, **current}
        ids = list(neighbors)
        core_tree = shapely.STRtree(list(neighbors.values()))
        for uid in sorted(pending):
            outline = current[uid]
            hulls = [p.convex_hull for p in shapely.get_parts(outline)]
            touching = {int(i) for hull in hulls for i in core_tree.query(hull, predicate="intersects")}
            protected = shapely.union_all([core_tree.geometries[i] for i in sorted(touching) if ids[i] != uid])
            allowed = tissue.difference(protected) if not protected.is_empty else tissue
            ring, excluded = ring_additions(outline, allowed)
            if excluded.area > 1e-8:
                reviews.append(dict(object_uuid=uid, pass_number=step, reason="protected_ring",
                                    area_um2=excluded.area*dx*dy, pocket=excluded.wkb))
            if ring.area > 0:
                changes.append(dict(object_uuid=uid, pass_number=step, reason="ring", added_wkb=ring.wkb,
                                    added_area_um2=ring.area*dx*dy))
                outline = outline.union(ring)
            uncovered = sum(h.difference(scope).area for h in hulls) * dx * dy
            if uncovered > 1e-8:
                reviews.append(dict(object_uuid=uid, pass_number=step, reason="notch_outside_roi_scope",
                                    area_um2=uncovered))
            else:
                outline, details = limit_invaginations(outline, cell_tree, cell_ids, allowed)
                for detail in details:
                    cut = detail.pop("addition", None)
                    row = dict(object_uuid=uid, pass_number=step, reason=detail["reason"],
                               area_um2=detail["pocket"].area*dx*dy, pocket=detail["pocket"].wkb,
                               mouth=detail["mouth"].wkb, cells=json.dumps(detail.get("cells", [])))
                    reviews.append(row)
                    if cut is not None:
                        changes.append(dict(object_uuid=uid, pass_number=step, reason="notch",
                                            added_wkb=cut.wkb, added_area_um2=cut.area*dx*dy))
            current[uid] = outline
        pending.clear()
        step += 1
    return current, lineage, changes, reviews, links, cell_tree


def donor_preview(tag, outline_dir, receipt, out):
    file = roots.RUN / "scientific/geometry" / f"{tag}.parquet"
    anatomy = json.loads((roots.RUN / "scientific/anatomy_receipts" / f"{tag}.json").read_text())
    certified = receipt["donors"][tag]
    selection = certified["selection"]
    actual = object_calls.sha(file)
    if actual != anatomy["geometry_sha256"] or actual != selection["geometry_sha256"]:
        raise ValueError(f"{tag}: geometry differs from its anatomy or cell-export receipt")
    frame = pd.read_parquet(file, columns=["core_wkb", "new_name", "new_class"])
    calls = object_calls.donor(tag)
    if (not frame.index.is_unique or set(frame.index) != set(calls.index[calls.final_class.notna()])
            or not frame.new_class.eq(calls.final_class.reindex(frame.index)).all()):
        raise ValueError(f"{tag}: the class ledger and geometry UUIDs disagree")

    def checked(path, expected):
        if object_calls.sha(path) != expected:
            raise ValueError(f"{tag}: {path.name} differs from its cell-export receipt")
        return path

    bounds = pd.read_csv(checked(outline_dir / "lists" / f"{tag}.bounds.tsv", selection["bounds_sha256"]), sep="\t")
    scope = shapely.union_all(shapely.box(*bounds[["xmin", "ymin", "xmax", "ymax"]].to_numpy().T))
    cell_outlines = pd.read_parquet(checked(outline_dir / f"{tag}.parquet", certified["outlines_sha256"]))
    physical = dict(zip(frame.index, shapely.from_wkb(frame.core_wkb.to_numpy())))
    tissue = image_edges.tissue(tag)
    _, _, dx, dy = image_edges.fields(tag)
    eligible = set(calls.index[calls.counted_class.notna()])
    banded = set(frame.index[frame.new_class.ne(object_calls.SINGLE)])
    current, lineage, changes, reviews, links, cell_tree = propose(
        physical, eligible, banded, tissue, dx, dy, cell_outlines, scope)
    mapped = {uid: owner for owner, members in lineage.items() for uid in members if uid != owner}
    added = {}
    for uid, outline in current.items():
        sources = shapely.union_all([physical[u] for u in lineage[uid]])
        gain = outline.difference(sources)
        if gain.area > 0:
            added[uid] = gain
    obj = roots.RUN / "typing/inventory" / f"{tag}.parquet"
    if object_calls.sha(obj) != anatomy["inventory_sha256"]:
        raise ValueError(f"{tag}: the preview inventory differs from the sealed anatomy receipt")
    inventory = pd.read_parquet(obj, columns=["assigned_core_uuid", "qc_typing_eligible"])
    if not inventory.index.is_unique or not cell_outlines.cell_uuid.is_unique or not cell_outlines.cell_uuid.isin(inventory.index).all():
        raise ValueError(f"{tag}: pre-QC cell UUIDs differ from the inventory")
    assigned = {cell: mapped.get(uid, uid) for cell, uid in inventory.assigned_core_uuid.dropna().items()}
    fixed = {uid: g for uid, g in physical.items() if uid not in eligible}
    proposals, conflicts = reassociate_added_area({**fixed, **current}, added, cell_tree,
                                                 cell_outlines.cell_uuid.to_numpy(), assigned)
    for uid, data in conflicts.items():
        reviews.append(dict(reason="cell_owner_conflict", cell_uuid=uid, detail=json.dumps(data)))
    outlines = [dict(object_uuid=uid, name=frame.at[uid, "new_name"], area_um2=g.area*dx*dy,
                     core_wkb=g.wkb, source_uuids=list(lineage.get(uid, (uid,))))
                for uid, g in sorted({**fixed, **current}.items())]
    path = out / tag
    path.mkdir()
    tables = {"geometry": pd.DataFrame(outlines), "edits": pd.DataFrame(changes), "reviews": pd.DataFrame(reviews),
              "merge_links": pd.DataFrame(links), "reassociation_proposals": pd.DataFrame(
                  [(cell, uid, bool(inventory.at[cell, "qc_typing_eligible"])) for cell, uid in sorted(proposals.items())],
                  columns=["cell_uuid", "object_uuid", "qc_typing_eligible"])}
    for name, table in tables.items():
        table.to_parquet(path / f"{name}.parquet", index=False)
    return dict(geometry_sha256=actual, cell_outlines_sha256=certified["outlines_sha256"],
                merge_groups=sum(len(ids) > 1 for ids in lineage.values()), absorbed=len(mapped), links=len(links),
                final_active=len(current), edited=len(changes), reassociation_proposals=len(proposals),
                review_counts=tables["reviews"].reason.value_counts().to_dict() if reviews else {},
                output_sha256={f.name: object_calls.sha(f) for f in sorted(path.glob("*.parquet"))})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell-outlines", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--donor", action="append", help="limit a diagnostic run to these donor tags")
    args = parser.parse_args(argv)
    out = args.out.resolve()
    if out.exists() or out.is_relative_to(roots.RUN):
        parser.error("--out must be a new directory outside the sealed generation")
    manifest = args.cell_outlines / "cell_outlines.json"
    proof = json.loads(manifest.read_text())
    tags = sorted(set(args.donor or object_calls.calls().donor.unique()))
    if not set(tags) <= set(proof["donors"]):
        parser.error("one or more requested donors lack a pre-QC outline export")
    out.mkdir(parents=True)
    donors = {}
    for tag in tags:
        donors[tag] = donor_preview(tag, args.cell_outlines, proof, out)
        print(tag, {key: value for key, value in donors[tag].items() if not key.endswith("sha256")}, flush=True)
    (out / "receipt.json").write_text(json.dumps(dict(
        scope="geometry_preview_only", donors=donors, object_call_sha256=object_calls.receipt_sha256(),
        image_edge_sha256=image_edges.record_sha256(), pre_qc_outlines_sha256=object_calls.sha(manifest)), indent=2) + "\n")


if __name__ == "__main__":
    main()
