"""Screen a sealed v33 generation for touching and nearby endocrine objects.

Writes a review-only report outside V33_RUN; does not change object calls or geometry.
Use the generation environment in roots.py and pass --out a new local review directory.
"""

import argparse
import csv
import sys
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import shapely

import image_edges
import object_calls
import roots

sys.path.insert(0, str(roots.CODE.parent))
from object_geometry import MERGE_UM, Neighbor, merged_core_groups, screen_neighbors  # noqa: E402


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    out = args.out.resolve()
    if out.is_relative_to(roots.RUN) or out.exists():
        parser.error("--out must be a new directory outside the sealed generation")

    calls = object_calls.calls()
    near, excluded, lineage, report = [], [], [], {}
    for tag in sorted(calls.donor.unique()):
        file = roots.RUN / "scientific/geometry" / f"{tag}.parquet"
        support = roots.RUN / "scientific/anatomy_receipts" / f"{tag}.json"
        signed = pd.read_json(support, typ="series")
        observed_sha = object_calls.sha(file)
        if signed["geometry_sha256"] != observed_sha:
            raise ValueError(f"{tag}: scientific geometry differs from its anatomy receipt")
        rows = pd.read_parquet(file, columns=["core_wkb", "new_class"])
        donor = calls.loc[calls.donor.eq(tag)]
        if not rows.index.is_unique or set(rows.index) != set(donor.index[donor.final_class.notna()]):
            raise ValueError(f"{tag}: the geometry and call have different physical object UUIDs")
        if not rows.new_class.eq(donor.final_class.reindex(rows.index)).all():
            raise ValueError(f"{tag}: the geometry and call have different object classes")
        actual = dict(zip(rows.index, shapely.from_wkb(rows.core_wkb.to_numpy())))
        kept = list(donor.index[donor.counted_class.notna()])
        _, _, dx, dy = image_edges.fields(tag)
        tissue = image_edges.tissue(tag)
        banded = rows.index[rows.new_class.ne(object_calls.SINGLE)]
        physical_pairs = screen_neighbors(actual, banded, tissue, dx, dy)
        active = {uid: actual[uid] for uid in kept}
        pairs = [p for p in physical_pairs if p.first in active and p.second in active]
        groups = merged_core_groups(active, pairs)
        near.extend(dict(donor=tag, **asdict(p), merge_link=p.distance_um <= MERGE_UM) for p in pairs)
        excluded.extend(dict(donor=tag, **asdict(p), first_disposition=donor.at[p.first, "disposition"],
                             second_disposition=donor.at[p.second, "disposition"])
                        for p in physical_pairs if p.first not in active or p.second not in active)
        for survivor, (members, shape) in groups.items():
            for uid in members:
                lineage.append(dict(donor=tag, survivor_uuid=survivor, source_uuid=uid, source_name=donor.at[uid, "final_name"],
                                    size=len(members), dissolved_area_um2=shape.area * dx * dy))
        report[tag] = dict(geometry_sha256=observed_sha, eligible_cores=len(kept),
                           merge_links=sum(p.distance_um <= MERGE_UM for p in pairs),
                           expansion_review_only=sum(p.distance_um > MERGE_UM for p in pairs),
                           groups=len(groups), absorbed=sum(len(m) - 1 for m, _ in groups.values()),
                           largest_group=max((len(m) for m, _ in groups.values()), default=0))

    out.mkdir(parents=True)
    pair_fields = ["donor", *Neighbor.__dataclass_fields__]
    outputs = {}
    for name, fields, contents in [
        ("neighbors.csv", [*pair_fields, "merge_link"], near),
        ("excluded_neighbors.csv", [*pair_fields, "first_disposition", "second_disposition"], excluded),
        ("merge_crosswalk_preview.csv", ["donor", "survivor_uuid", "source_uuid", "source_name", "size",
                                          "dissolved_area_um2"], lineage),
    ]:
        path = out / name
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(contents)
        outputs[name] = object_calls.sha(path)
    receipt = dict(scope="review_only", object_call_sha256=object_calls.receipt_sha256(),
                   image_edge_sha256=image_edges.record_sha256(), outputs=outputs, donors=report)
    pd.Series(receipt).to_json(out / "receipt.json", indent=2)


if __name__ == "__main__":
    main()
