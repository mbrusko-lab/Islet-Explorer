"""Propagate revised v33 anatomy through core, peri, edge and cell-count tables."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape


def load_bands(path):
    with gzip.open(path) as f:
        features = json.load(f)["features"]
    return {
        f["properties"]["name"].removesuffix("_exp20um"): shape(f["geometry"])
        for f in features
        if f.get("properties", {}).get("classification", {}).get("name")
        == "IsletExpanded"
    }


def reconcile(release, output, donor):
    folder = output / "endocrine" / donor
    root = release.parents[1]
    prefix = f"{donor}.parquet"
    old = pd.read_parquet(release / "image-edge/objects" / prefix)
    cross = pd.read_parquet(folder / "object_review.parquet").reindex(old.index)
    updates = pd.read_csv(folder / "corrected_cores.tsv.gz", sep="\t").set_index(
        "object_id"
    )
    changes = pd.read_parquet(folder / "cell_transfers.parquet")
    prior = pd.read_csv(
        release / "reviewed-cores/outlines" / f"{donor}.tsv.gz", sep="\t"
    ).set_index("object_id")
    geometries = pd.Series(
        shapely.from_wkb(prior.loc[old.index, "wkb"].to_numpy()), index=old.index
    )
    rows = old.loc[cross.current_uuid.eq(cross.index)].copy()
    geoms = geometries.loc[rows.index].copy()
    geoms.loc[updates.index] = shapely.from_wkb(updates.wkb.to_numpy())
    rows.loc[updates.index, "new_class"] = updates.object_class
    rows.loc[updates.index, "new_name"] = updates.name
    rows.loc[updates.index, "core_area_um2"] = updates.area_um2
    if rows.new_name.duplicated().any():
        raise ValueError(f"{donor}: duplicate object names")
    cell = pd.read_parquet(release / "restored-typing/review/inventory" / prefix)
    base = pd.read_parquet(
        release / "eligibility-and-margins/approved-input-join" / prefix,
        columns=["x_um", "y_um"],
    )
    base = base.loc[cell.index]
    edge = pd.read_parquet(release / "image-edge/cells" / prefix).loc[cell.index]
    if (
        not cell.loc[changes.index, "assigned_core_uuid"]
        .fillna("")
        .equals(changes.prior_core.fillna(""))
    ):
        raise ValueError(f"{donor}: transferred keys differ from source")
    cell.loc[changes.index, "assigned_core_uuid"] = changes.current_core
    parent = cell.assigned_core_uuid
    if not parent.dropna().isin(rows.index).all():
        raise ValueError(f"{donor}: stale core UUID")
    cal = json.loads((release / "image-edge/fields" / f"{donor}.json").read_text())
    pitch = cal["x_um_per_pixel"]
    field, inset = [
        shape(f["geometry"])
        for f in json.loads(
            (release / "image-edge/fields" / f"{donor}.geojson").read_text()
        )["features"]
    ]
    tissue = shape(
        next(
            f["geometry"]
            for f in json.loads(
                (release / "image-edge/qupath-layers" / f"{donor}.geojson").read_text()
            )["features"]
            if f["properties"]["name"] == "Tissue"
        )
    )
    for name in ["corrected_preclip_edge_component", "preclip_ancestry_unresolved"]:
        rows[name] = old[name].groupby(cross.current_uuid).any().loc[rows.index]
    rows["corrected_outline_crosses_inset"] = ~shapely.covers(inset, geoms.to_numpy())
    rows["corrected_edge_member_cell"] = rows.index.isin(
        parent[edge.outside_visible_inset].dropna()
    )
    rows["corrected_core_complete"] = ~rows[
        [
            "corrected_preclip_edge_component",
            "preclip_ancestry_unresolved",
            "corrected_outline_crosses_inset",
            "corrected_edge_member_cell",
        ]
    ].any(axis=1)
    for radius in (20, 100, 250):
        neighborhoods = shapely.buffer(
            geoms.loc[updates.index].to_numpy(), radius / pitch, quad_segs=16
        )
        wanted = shapely.area(neighborhoods) * pitch**2
        observed = shapely.area(shapely.intersection(neighborhoods, field)) * pitch**2
        rows.loc[updates.index, f"neighborhood_requested_area_{radius}_um2"] = wanted
        rows.loc[updates.index, f"neighborhood_observed_area_{radius}_um2"] = observed
        rows.loc[updates.index, f"neighborhood_complete_{radius}"] = (
            wanted - observed
        ) <= np.maximum(1e-7, wanted * 1e-12)
    bands = load_bands(
        root
        / "data/development/uniform-20donor-v29-frozen/gson"
        / (donor.split("_")[1] + ".geojson.gz")
    )
    owners = rows.loc[rows.new_class.ne("EndocrineSingle")]
    band_geoms = geoms.loc[owners.index].to_numpy()
    bt = shapely.STRtree(band_geoms)
    changed_old = geometries.loc[cross.index[cross.current_uuid.ne(cross.index)]]
    impacts = set(updates.index)
    for geom in [*geoms.loc[updates.index], *changed_old]:
        impacts.update(
            owners.index[bt.query(geom, predicate="dwithin", distance=20 / pitch)]
        )
    actual_bands = []
    band_updates = []
    for i, obj in enumerate(owners.itertuples()):
        uid = obj.Index
        if uid in impacts:
            outer = band_geoms[i].buffer(20 / pitch)
            near = bt.query(outer, predicate="intersects")
            band = outer.difference(shapely.union_all(band_geoms[near])).intersection(
                tissue
            )
            # Native viewer annotations include the core with its peri region.
            band_updates.append(
                (
                    uid,
                    obj.old_name,
                    obj.new_name,
                    shapely.union_all([band_geoms[i], band]).wkb_hex,
                )
            )
        else:
            band = bands[obj.old_name]
        actual_bands.append(band)
    points = shapely.points(base[["x_um", "y_um"]].to_numpy() / 0.3774)
    o, c = shapely.STRtree(points).query(actual_bands, predicate="covers")
    take = ~parent.isin(owners.index).to_numpy()[c]
    o, c = o[take], c[take]
    peri = pd.DataFrame(
        {
            "cell_uuid": cell.index.to_numpy()[c],
            "endocrine_object_uuid": owners.index.to_numpy()[o],
            "region": "peri",
        }
    )
    core = (
        parent.dropna()
        .rename("endocrine_object_uuid")
        .rename_axis("cell_uuid")
        .reset_index()
    )
    core["region"] = "core"
    member = pd.concat([core, peri], ignore_index=True)
    if member.duplicated(["cell_uuid", "endocrine_object_uuid"]).any():
        raise ValueError(f"{donor}: duplicate cell within one object")
    member.insert(0, "donor", donor)
    member["core_complete"] = member.endocrine_object_uuid.map(
        rows.corrected_core_complete
    )
    for column in ["edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]:
        member[column] = member.cell_uuid.map(cell[column])
    rows["reviewed_core_cells_all"] = parent.value_counts().reindex(
        rows.index, fill_value=0
    )
    changed_counts = rows.loc[updates.index, "reviewed_core_cells_all"]
    if not np.array_equal(changed_counts, updates.whole_cells):
        raise ValueError(f"{donor}: whole-cell assignments differ")
    endo = ["Alpha cell", "Beta cell", "Delta cell", "CHGA+ hormone-negative"]
    immune = [
        "B cell",
        "Macrophage_LGALS3+",
        "Macrophage_LGALS3-",
        "CD4 Tcell",
        "CD8a Tcell",
    ]
    active = member[member.edge_adjusted_physical_eligible].join(
        cell[["phenotype", "Ki67_pos"]], on="cell_uuid", validate="many_to_one"
    )
    for region in ["core", "peri"]:
        g = active.loc[active.region.eq(region)]
        ct = pd.crosstab(g.endocrine_object_uuid, g.phenotype).reindex(
            rows.index, fill_value=0
        )
        den = ct.sum(axis=1)
        rows["physical_" + region] = den
        rows["pre_edge_physical_" + region] = (
            member.loc[
                member.region.eq(region)
                & member.cell_uuid.map(cell.qc_typing_eligible),
                "endocrine_object_uuid",
            ]
            .value_counts()
            .reindex(rows.index, fill_value=0)
        )
        for col in ct:
            rows[region + "_count__" + col] = ct[col]
        for label, types in [("known_endocrine", endo), ("known_immune", immune)]:
            rows[region + "_" + label] = ct.reindex(columns=types, fill_value=0).sum(
                axis=1
            )
        rows[region + "_immune_prevalence"] = rows[region + "_known_immune"].div(
            den.replace(0, np.nan)
        )
        nuc = (
            g[g.edge_adjusted_nucleus_eligible]
            .groupby("endocrine_object_uuid")
            .Ki67_pos
        )
        rows[region + "_callable_ki67"] = nuc.count().reindex(rows.index, fill_value=0)
        rows[region + "_positive_ki67"] = nuc.sum().reindex(rows.index, fill_value=0)
        rows[region + "_fraction_ki67"] = rows[region + "_positive_ki67"].div(
            rows[region + "_callable_ki67"].replace(0, np.nan)
        )
    peri_cols = [
        c
        for c in rows
        if c.startswith("peri_") or c in ["physical_peri", "pre_edge_physical_peri"]
    ]
    rows.loc[rows.new_class.eq("EndocrineSingle"), peri_cols] = np.nan
    rows["currently_named_endocrine_core"] = rows.core_known_endocrine
    rows["unresolved_core_cells"] = rows.get("core_count__Unresolved identity", 0)
    pair_base = (
        rows.new_class.ne("EndocrineSingle")
        & rows.corrected_core_complete
        & rows.physical_peri.gt(0)
    )
    rows["eligible_pair_current"] = pair_base & rows.core_known_endocrine.gt(0)
    rows["eligible_pair_possible_after_review"] = pair_base & (
        rows.core_known_endocrine + rows.unresolved_core_cells
    ).gt(0)
    rows["eligible_pair_complete_peri20"] = (
        rows.eligible_pair_current & rows.neighborhood_complete_20
    )
    rows["donor"] = donor
    # Historical counts belong to the previous outline. Keep them in the UUID
    # crosswalk and use only the current geometry for scientific outputs.
    rows = rows.drop(
        columns=[
            "pretyping_named_endocrine_core",
            "eligible_pair_pretyping",
            "frozen_peri",
        ]
    )
    nearest = pd.Series(index=cell.index, dtype="object")
    if len(peri):
        peri["distance"] = shapely.distance(points[c], band_geoms[o])
        first = peri.sort_values(["distance", "endocrine_object_uuid"]).drop_duplicates(
            "cell_uuid"
        )
        nearest.loc[first.cell_uuid] = first.endocrine_object_uuid.to_numpy()
    display = parent.fillna(nearest)
    cell["display_parent"] = display
    cell["display_region"] = np.select(
        [parent.notna(), nearest.notna()], ["core", "peri"], default="tissue"
    )
    cell["display_name"] = display.map(rows.new_name)
    # A Single remains a spatial tissue cell while its native parent is the Single.
    singles = parent.isin(rows.index[rows.new_class.eq("EndocrineSingle")])
    cell.loc[singles, "display_region"] = np.where(
        nearest[singles].notna(), "peri", "tissue"
    )
    cell.loc[singles, "display_name"] = nearest[singles].map(rows.new_name)
    cell["native_parent_kind"] = np.select(
        [parent.notna(), nearest.notna()], ["core", "peri"], default="tissue"
    )
    cell[
        ["display_parent", "native_parent_kind", "display_region", "display_name"]
    ].to_csv(
        folder / "native_cells.tsv.gz", sep="\t", index_label="object_id", na_rep=""
    )
    # Native code uses the previous native name to locate an existing peri object.
    pd.DataFrame(band_updates, columns=["object_id", "old_name", "name", "wkb"]).to_csv(
        folder / "updated_bands.tsv.gz", sep="\t", index=False
    )
    native = rows[
        ["old_name", "new_name", "new_class", "corrected_core_complete"]
    ].copy()
    native["wkb"] = updates.wkb.reindex(native.index).fillna("")
    native.to_csv(folder / "native_cores.tsv.gz", sep="\t", index_label="object_id")
    gone = cross[cross.current_uuid.ne(cross.index)]
    gone[["new_name", "current_uuid"]].join(old.old_name).to_csv(
        folder / "retired.tsv", sep="\t", index_label="object_id"
    )
    for name, frame in [
        ("inventory", cell),
        ("memberships", member),
        ("objects", rows),
    ]:
        dest = output / name
        dest.mkdir(exist_ok=True)
        frame.to_parquet(dest / prefix, compression="zstd")
    return len(rows), int(rows.eligible_pair_current.sum()), len(cell)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("donor")
    args = parser.parse_args()
    print(
        args.donor,
        reconcile(args.release.resolve(), args.output.resolve(), args.donor),
        flush=True,
    )
