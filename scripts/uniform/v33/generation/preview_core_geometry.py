"""Prepare geometry-only proposals against a sealed generation for image QA.

The source run is read-only. Output is a new directory outside the active run unless explicitly written to its
geometry-proposal directory. The receipt is preview-only: it does not authorize science or a release.
"""
import argparse
import json
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import shapely
from shapely.geometry import Polygon

import image_edges
import object_calls
import roots
import image_edge
from core_crosswalk import classify_object
from object_geometry import (MERGE_UM, limit_invaginations, merged_core_groups, reassociate_added_area,
                             ring_additions, screen_neighbors)


def propose(physical, eligible, banded, tissue, dx, dy, cells, scope, hold_notches=False):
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
        if components:
            pending = set(current)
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
                notched, details = limit_invaginations(outline, cell_tree, cell_ids, allowed)
                if not hold_notches:
                    outline = notched
                for detail in details:
                    cut = detail.pop("addition", None)
                    row = dict(object_uuid=uid, pass_number=step, reason=detail["reason"],
                               area_um2=detail["pocket"].area*dx*dy, pocket=detail["pocket"].wkb,
                               mouth=detail["mouth"].wkb, cells=json.dumps(detail.get("cells", [])))
                    reviews.append(row)
                    if cut is not None:
                        row.update(depth_cut=detail["depth_cut"].wkb, measured_axis=detail["measured_axis"].wkb)
                        if hold_notches:
                            row["reason"] = "notch_fill_withheld"
                        else:
                            changes.append(dict(object_uuid=uid, pass_number=step, reason="notch",
                                                added_wkb=cut.wkb, added_area_um2=cut.area*dx*dy))
            current[uid] = outline
        pending.clear()
        step += 1
    return current, lineage, changes, reviews, links, cell_tree


def preview_calls(current, touched, assigned, moves, inventory, labels, outside, limit, dx, dy):
    """Recount candidate owners without modifying their objects or the source inventory."""
    if not touched:
        return
    if set(assigned) & set(moves):
        raise ValueError("Geometry proposals replace established cell ownership")
    parents = pd.Series({**assigned, **moves}, dtype="string")
    parents = parents.loc[parents.isin(touched)]
    if not parents.index.isin(inventory.index).all() or not parents.index.isin(outside.index).all():
        raise ValueError("A preview member lacks a source cell record or edge test")
    members = inventory.loc[parents.index]
    passed = members.qc_typing_eligible.astype("boolean").fillna(False)
    qualifying = parents.loc[passed & members.phenotype.isin(labels)]
    count = qualifying.value_counts()
    all_cells = parents.value_counts()
    crossing = outside.loc[parents.index]
    if crossing.isna().any():
        raise ValueError("A preview member has an unknown edge result")
    edge_cells = set(parents.loc[crossing.astype(bool)])
    ids = sorted(touched)
    reaches = image_edge.reaches_image_edge([current[uid] for uid in ids], limit)
    for uid, edge in zip(ids, reaches):
        area = current[uid].area * dx * dy
        n = int(count.get(uid, 0))
        ruled = classify_object(area, n)
        edge_member = uid in edge_cells
        single = ruled == object_calls.SINGLE and not (edge or edge_member)
        cell = qualifying.index[qualifying.eq(uid)].item() if single else None
        yield dict(object_uuid=uid, proposed_area_um2=area, member_count=int(all_cells.get(uid, 0)),
                   qc_endocrine_count=n, rule_class=ruled, outline_reaches_edge=bool(edge),
                   member_crosses_inset=edge_member, single_cell_uuid=cell)


def ring_census(geometries, frame, calls, dx, dy):
    rows = []
    for uid, shape in geometries.items():
        for part_number, part in enumerate(shapely.get_parts(shape)):
            for ring_number, ring in enumerate(part.interiors):
                hole = Polygon(ring)
                rows.append(dict(
                    object_uuid=uid, source_class=frame.at[uid, "new_class"],
                    final_class=calls.at[uid, "final_class"], counted_class=calls.at[uid, "counted_class"],
                    disposition=calls.at[uid, "disposition"], part_number=part_number,
                    ring_number=ring_number, area_um2=hole.area*dx*dy, ring_wkb=hole.wkb))
    return rows


def donor_preview(tag, outline_dir, receipt, out, source_run, hold_notches=False):
    file = source_run / "scientific/geometry" / f"{tag}.parquet"
    source_anatomy = json.loads((source_run / "scientific/anatomy_receipts" / f"{tag}.json").read_text())
    certified = receipt["donors"][tag]
    selection = certified["selection"]
    actual = object_calls.sha(file)
    if actual != source_anatomy["geometry_sha256"] or actual != selection["geometry_sha256"]:
        raise ValueError(f"{tag}: geometry differs from its anatomy or cell-export receipt")
    frame = pd.read_parquet(file, columns=["core_wkb", "new_name", "new_class"])
    calls = object_calls.donor(tag)
    source_bindings = (
        (set(calls.index), calls.served_class),
        (set(calls.index[calls.final_class.notna()]), calls.final_class),
    )
    if not frame.index.is_unique or not any(
        set(frame.index) == ids and frame.new_class.eq(classes.reindex(frame.index)).all()
        for ids, classes in source_bindings
    ):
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
    visible, _, dx, dy = image_edges.fields(tag)
    eligible = set(calls.index[calls.counted_class.notna()])
    banded = set(calls.index[calls.counted_class.isin(["Islet", "EndocrineCluster"])])
    current, lineage, changes, reviews, links, cell_tree = propose(
        physical, eligible, banded, tissue, dx, dy, cell_outlines, scope, hold_notches=hold_notches)
    mapped = {uid: owner for owner, members in lineage.items() for uid in members if uid != owner}
    added = {}
    for uid, outline in current.items():
        sources = shapely.union_all([physical[u] for u in lineage[uid]])
        gain = outline.difference(sources)
        if gain.area > 0:
            added[uid] = gain
    obj = source_run / "typing/inventory" / f"{tag}.parquet"
    anatomy = source_anatomy
    if object_calls.sha(obj) != anatomy["inventory_sha256"]:
        raise ValueError(f"{tag}: the preview inventory differs from the sealed anatomy receipt")
    inventory = pd.read_parquet(obj, columns=["assigned_core_uuid", "qc_typing_eligible", "phenotype"])
    if not inventory.index.is_unique or not cell_outlines.cell_uuid.is_unique or not cell_outlines.cell_uuid.isin(inventory.index).all():
        raise ValueError(f"{tag}: pre-QC cell UUIDs differ from the inventory")
    assigned = {cell: mapped.get(uid, uid) for cell, uid in inventory.assigned_core_uuid.dropna().items()}
    fixed = {uid: g for uid, g in physical.items() if uid not in eligible}
    sources = {uid: [physical[u] for u in group] for uid, group in lineage.items() if len(group) > 1}
    proposals, conflicts = reassociate_added_area({**fixed, **current}, added, cell_tree,
                                                 cell_outlines.cell_uuid.to_numpy(), assigned, merged_sources=sources)
    for uid, data in conflicts.items():
        reviews.append(dict(reason="cell_owner_conflict", cell_uuid=uid, detail=json.dumps(data)))
    changed = {uid for uid, sources in lineage.items() if len(sources) > 1} | set(added)
    projected = list(preview_calls(current, changed, assigned, proposals, inventory,
                                  object_calls.receipt()["endocrine_labels"], image_edges.outside(tag),
                                  image_edge.reach_limit(visible, dx, dy), dx, dy))
    for row in projected:
        uid = row["object_uuid"]
        row["reference_class"] = frame.at[uid, "new_class"]
        if row["outline_reaches_edge"] or row["member_crosses_inset"]:
            reviews.append(dict(reason="candidate_reaches_edge", object_uuid=uid))
    candidate_classes = calls.counted_class.to_dict()
    for row in projected:
        edge_cut = row["outline_reaches_edge"] or row["member_crosses_inset"]
        candidate_classes[row["object_uuid"]] = None if edge_cut else row["rule_class"]
    candidate_banded = {
        uid for uid, cls in candidate_classes.items()
        if uid in current and pd.notna(cls) and cls in ("Islet", "EndocrineCluster")
    }
    candidate_eligible = {uid for uid, cls in candidate_classes.items() if pd.notna(cls)}
    final_pairs = screen_neighbors({**fixed, **current}, candidate_banded, tissue, dx, dy)
    for pair in final_pairs:
        eligible_pair = pair.first in current and pair.second in current and pair.first in candidate_eligible \
            and pair.second in candidate_eligible
        if pair.distance_um <= MERGE_UM and eligible_pair:
            raise ValueError(f"{tag}: a qualifying core link remains after geometry reconciliation")
        reviews.append(dict(reason="excluded_merge_conflict" if pair.distance_um <= MERGE_UM
                            else "review_only_neighbor", phase="final_candidate", **asdict(pair)))
    outlines = [dict(object_uuid=uid, name=frame.at[uid, "new_name"], area_um2=g.area*dx*dy,
                     core_wkb=g.wkb, source_uuids=list(lineage.get(uid, (uid,))))
                for uid, g in sorted({**fixed, **current}.items())]
    candidate_shapes = {**fixed, **current}
    residual_rings = ring_census(candidate_shapes, frame, calls, dx, dy)
    ring_count = lambda outlines: sum(len(part.interiors) for shape in outlines for part in shapely.get_parts(shape))
    path = out / tag
    path.mkdir()
    tables = {"geometry": pd.DataFrame(outlines), "edits": pd.DataFrame(changes), "reviews": pd.DataFrame(reviews),
              "residual_rings": pd.DataFrame(residual_rings),
              "candidate_calls": pd.DataFrame(projected),
              "merge_links": pd.DataFrame(links), "reassociation_proposals": pd.DataFrame(
                  [(cell, uid, bool(inventory.at[cell, "qc_typing_eligible"])) for cell, uid in sorted(proposals.items())],
                  columns=["cell_uuid", "object_uuid", "qc_typing_eligible"])}
    for name, table in tables.items():
        table.to_parquet(path / f"{name}.parquet", index=False)
    return dict(geometry_sha256=actual, cell_outlines_sha256=certified["outlines_sha256"],
                merge_groups=sum(len(ids) > 1 for ids in lineage.values()), absorbed=len(mapped), links=len(links),
                final_active=len(current), edited=len(changes), reassociation_proposals=len(proposals),
                source_core_rings=ring_count(physical.values()),
                candidate_active_rings=ring_count(current.values()),
                candidate_fixed_rings=ring_count(fixed.values()), residual_core_rings=len(residual_rings),
                ring_fill_edits=sum(row["reason"] == "ring" for row in changes),
                ring_fill_area_um2=sum(row["added_area_um2"] for row in changes if row["reason"] == "ring"),
                review_counts=tables["reviews"].reason.value_counts().to_dict() if reviews else {},
                output_sha256={f.name: object_calls.sha(f) for f in sorted(path.glob("*.parquet"))})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell-outlines", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source-run", type=Path, default=roots.RUN,
                        help="sealed generation containing the screened geometry")
    parser.add_argument("--in-run", action="store_true",
                        help="write only to this generation's new geometry-proposal folder")
    parser.add_argument("--donor", action="append", help="limit a diagnostic run to these donor tags")
    parser.add_argument("--hold-notch-fills", action="store_true", help="record cuts without adding notch area")
    args = parser.parse_args(argv)
    out = args.out.resolve()
    proposal_dir = (roots.RUN / "geometry-proposal").resolve()
    if out.exists() or (out.is_relative_to(roots.RUN) and not (args.in_run and out == proposal_dir)):
        parser.error("--out must be new; inside the generation only at geometry-proposal with --in-run")
    manifest = args.cell_outlines / "cell_outlines.json"
    proof = json.loads(manifest.read_text())
    tags = sorted(set(args.donor or object_calls.calls().donor.unique()))
    if not set(tags) <= set(proof["donors"]):
        parser.error("one or more requested donors lack a pre-QC outline export")
    out.mkdir(parents=True)
    donors = {}
    for tag in tags:
        donors[tag] = donor_preview(tag, args.cell_outlines, proof, out, args.source_run,
                                    hold_notches=args.hold_notch_fills)
        print(tag, {key: value for key, value in donors[tag].items() if not key.endswith("sha256")}, flush=True)
    (out / "receipt.json").write_text(json.dumps(dict(
        scope="geometry_preview_only", hold_notch_fills=args.hold_notch_fills, donors=donors,
        source_run=str(args.source_run.resolve()),
        code_sha256={f.name: object_calls.sha(f) for f in [Path(__file__), roots.CODE.parent / "object_geometry.py"]},
        object_call_sha256=object_calls.receipt_sha256(),
        image_edge_sha256=image_edges.record_sha256(), pre_qc_outlines_sha256=object_calls.sha(manifest)), indent=2) + "\n")


if __name__ == "__main__":
    main()
