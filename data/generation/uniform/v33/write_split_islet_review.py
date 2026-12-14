"""Bind visual split-islet decisions and exact confirmed subgroups to the audited outlines."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import pandas as pd


def verify_sources(audit):
    root = audit / "discovery"
    saved = json.loads((audit / "visual/source_geometry.json").read_text())
    current = {}
    for path in sorted(root.glob("*/receipt.json")):
        data = json.loads(path.read_text())
        current[data["donor"]] = {
            key: data[key]
            for key in (
                "outlines_sha256",
                "registered_image_manifest_sha256",
                "calibration_sha256",
            )
        }
    if not saved or current != saved:
        raise ValueError(
            "Visual decisions belong to different source images, outlines or calibration"
        )


def summarize(audit, decisions, subsets):
    verify_sources(audit)
    fields = pd.read_csv(audit / "review_fields.csv").sort_values(
        ["donor", "x_um", "y_um"]
    )
    reviews = pd.concat([pd.read_csv(path) for path in decisions], ignore_index=True)
    if set(fields.field_id) != set(reviews.field_id):
        raise ValueError("The field list and the reviewed field IDs must agree exactly")
    result = fields.merge(
        reviews[["field_id", "disposition", "observation"]],
        on="field_id",
        validate="one_to_one",
    )
    categories = ["clear_split", "mixed", "uncertain", "distinct"]
    if (
        not result.disposition.isin(categories).all()
        or result.observation.fillna("").str.strip().eq("").any()
    ):
        raise ValueError("Each field must have a valid disposition and an observation")
    pos = result.groupby("donor").cumcount()
    result["panel"] = [
        f"focus/visual/fields/{d}/{n // 12 + 1:02}.jpg"
        for d, n in zip(result.donor, pos, strict=True)
    ]
    result["panel_position"] = pos % 12 + 1
    indexed = result.set_index("field_id")
    full = result.loc[
        result.disposition.eq("clear_split"),
        ["donor", "field_id", "members", "observation"],
    ].copy()
    full["scope"] = "entire field"
    partial = (
        pd.concat([pd.read_csv(path) for path in subsets], ignore_index=True)
        if subsets
        else full.iloc[:0].copy()
    )
    partial["scope"] = "subset of mixed field"
    groups = []
    used = set()
    for group in pd.concat([full, partial], ignore_index=True).itertuples():
        field = indexed.loc[group.field_id]
        members = group.members.split(";")
        core_names = dict(
            zip(field.members.split(";"), field.object_names.split(";"), strict=True)
        )
        keys = sorted(members)
        if (
            group.donor != field.donor
            or len(keys) < 2
            or len(keys) != len(set(keys))
            or not set(keys) <= core_names.keys()
        ):
            raise ValueError(f"Invalid split group in {group.field_id}")
        if group.scope != "entire field" and (
            field.disposition != "mixed" or len(keys) == len(core_names)
        ):
            raise ValueError(f"Expected a subset of a mixed field in {group.field_id}")
        unique = {(group.donor, key) for key in keys}
        if used & unique:
            raise ValueError(
                f"An object was assigned to more than one split group in {group.field_id}"
            )
        used.update(unique)
        digest = sha256((group.donor + " " + " ".join(keys)).encode()).hexdigest()[:12]
        groups.append(
            {
                "donor": group.donor,
                "split_group": digest,
                "field_id": group.field_id,
                "field_x_um": field.x_um,
                "field_y_um": field.y_um,
                "objects": len(keys),
                "object_names": ";".join(core_names[key] for key in keys),
                "members": ";".join(keys),
                "scope": group.scope,
                "observation": group.observation,
                "panel": field.panel,
                "panel_position": field.panel_position,
            }
        )
    confirmed = pd.DataFrame(
        groups,
        columns=[
            "donor",
            "split_group",
            "field_id",
            "field_x_um",
            "field_y_um",
            "objects",
            "object_names",
            "members",
            "scope",
            "observation",
            "panel",
            "panel_position",
        ],
    ).sort_values(["donor", "field_x_um", "field_y_um", "split_group"])
    counts = pd.crosstab(result.donor, result.disposition).reindex(
        columns=categories, fill_value=0
    )
    counts["confirmed_groups"] = confirmed.groupby("donor").size()
    donor = pd.read_csv(audit / "donor_counts.csv").set_index("donor")
    counts = donor.join(counts).fillna(0).astype(int)
    counts.to_csv(audit / "review_summary.csv")
    result.to_csv(audit / "field_dispositions.csv", index=False)
    confirmed.to_csv(audit / "confirmed_splits.csv", index=False)
    return result, confirmed, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("--decisions", type=Path, nargs="+", required=True)
    parser.add_argument("--subsets", type=Path, nargs="*", default=[])
    args = parser.parse_args()
    summarize(args.audit, args.decisions, args.subsets)
