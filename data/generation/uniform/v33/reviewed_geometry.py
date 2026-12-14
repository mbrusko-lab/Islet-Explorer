"""Verify and read the exact geometry and membership decisions reviewed for a candidate."""
import hashlib
import json
from pathlib import Path

import pandas as pd
import shapely

from core_crosswalk import classify_object


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked(path, expected):
    if digest(path) != expected:
        raise ValueError(f"{path}: hash differs from the geometry review binding")
    return path


class ReviewedGeometry:
    def __init__(self, path, checksum, tags, edge_receipt):
        self.path = Path(path)
        self.sha256 = checksum
        self.receipt = json.loads(checked(self.path / "receipt.json", checksum).read_text())
        proof = self.receipt
        if (proof["scope"] != "geometry_preview_only" or proof["hold_notch_fills"]
                or set(proof["donors"]) != set(tags) or proof["image_edge_sha256"] != digest(edge_receipt)):
            raise ValueError("The reviewed geometry does not describe this cohort and image edge")
        self.source = Path(proof["source_run"])

    def donor(self, tag):
        record = self.receipt["donors"][tag]

        def table(name):
            file = name + ".parquet"
            return pd.read_parquet(checked(self.path / tag / file, record["output_sha256"][file]))

        old_file = self.source / "scientific/geometry" / f"{tag}.parquet"
        anatomy = json.loads((self.source / "scientific/anatomy_receipts" / f"{tag}.json").read_text())
        if anatomy["donor"] != tag or anatomy["geometry_sha256"] != record["geometry_sha256"]:
            raise ValueError(f"{tag}: geometry review and sealed anatomy disagree")
        old = pd.read_parquet(checked(old_file, record["geometry_sha256"]), columns=["core_wkb"])
        if not old.index.is_unique:
            raise ValueError(f"{tag}: repeated source object UUID")
        inventory_file = self.source / "typing/inventory" / f"{tag}.parquet"
        inventory = pd.read_parquet(checked(inventory_file, anatomy["inventory_sha256"]),
                                    columns=["assigned_core_uuid"])
        if not inventory.index.is_unique:
            raise ValueError(f"{tag}: repeated source cell UUID")
        geometry = table("geometry").set_index("object_uuid", verify_integrity=True)
        claims = {}
        absorbed = {}
        for owner, members in geometry.source_uuids.items():
            if owner not in members:
                raise ValueError(f"{tag}/{owner}: the survivor is not in its source lineage")
            for uid in members:
                if uid in claims:
                    raise ValueError(f"{tag}/{uid}: repeated source lineage")
                claims[uid] = owner
                if uid != owner:
                    absorbed[uid] = owner
        if set(claims) != set(old.index) or len(absorbed) != record["absorbed"]:
            raise ValueError(f"{tag}: candidate lineage does not partition the source geometry")

        proposed = table("candidate_calls")
        if len(proposed):
            proposed = proposed.set_index("object_uuid", verify_integrity=True)
        else:
            proposed.index.name = "object_uuid"
        if not proposed.index.isin(geometry.index).all() or not set(absorbed.values()) <= set(proposed.index):
            raise ValueError(f"{tag}: merge survivors lack candidate calls")
        if len(proposed) and (proposed.outline_reaches_edge.any() or proposed.member_crosses_inset.any()):
            raise ValueError(f"{tag}: a reviewed geometry edit reaches the image edge")
        unchanged = geometry.index.difference(proposed.index)
        old_shapes = shapely.from_wkb(old.core_wkb.reindex(unchanged).to_numpy())
        new_shapes = shapely.from_wkb(geometry.loc[unchanged, "core_wkb"].to_numpy())
        if not shapely.equals(old_shapes, new_shapes).all():
            raise ValueError(f"{tag}: an uncalled core changed geometry")

        proposals = table("reassociation_proposals").set_index("cell_uuid", verify_integrity=True)
        parents = inventory.assigned_core_uuid
        if (not proposals.index.isin(parents.index).all() or parents.reindex(proposals.index).notna().any()
                or not proposals.object_uuid.isin(proposed.index).all()
                or len(proposals) != record["reassociation_proposals"]):
            raise ValueError(f"{tag}: reviewed reassociation overwrites ownership or has an invalid target")
        destinations = parents.replace(absorbed)
        destinations.loc[proposals.index] = proposals.object_uuid.to_numpy()
        return geometry, proposed, absorbed, parents, destinations


def reconcile_membership(tag, cells, proposed, absorbed, parents, destinations, labels):
    """Translate reviewed final memberships back to changes against the native source inventory."""
    native = cells.assigned_core_uuid
    if not native.index.is_unique or set(native.index) != set(parents.index):
        raise ValueError(f"{tag}: native and reviewed inventory UUIDs differ")
    parents = parents.reindex(native.index)
    destinations = destinations.reindex(native.index)
    touched = set(proposed.index) | set(absorbed)
    affected = native.isin(touched) | parents.isin(touched) | destinations.isin(touched)
    before = native.loc[affected]
    after = destinations.loc[affected]
    if ((before.notna() & ~before.isin(touched)).any()
            or (after.notna() & ~after.isin(proposed.index)).any()):
        raise ValueError(f"{tag}: a reviewed edit crosses into an unrelated core's ownership")
    final = native.copy()
    final.loc[affected] = after.astype(native.dtype)
    qualifying = cells.qc_typing_eligible.astype("boolean").fillna(False) & cells.phenotype.isin(labels)
    all_counts = final.value_counts().reindex(proposed.index, fill_value=0)
    endocrine_counts = final.loc[qualifying].value_counts().reindex(proposed.index, fill_value=0)
    if len(proposed) and (not all_counts.eq(proposed.member_count).all()
                          or not endocrine_counts.eq(proposed.qc_endocrine_count).all()):
        raise ValueError(f"{tag}: native labels do not reproduce the reviewed candidate counts")
    for uid, row in proposed.iterrows():
        expected = classify_object(row.proposed_area_um2, endocrine_counts.at[uid])
        if expected != row.rule_class:
            raise ValueError(f"{tag}/{uid}: reviewed candidate class differs from the native recount")
        if expected == "EndocrineSingle":
            only = final.index[qualifying & final.eq(uid).fillna(False)]
            if only.item() != row.single_cell_uuid:
                raise ValueError(f"{tag}/{uid}: the reviewed Single names a different cell")
    changed = native.fillna("").ne(final.fillna(""))
    edits = pd.DataFrame({
        "donor": tag,
        "cell_uuid": native.index[changed],
        "previous_core_uuid": native.loc[changed].to_numpy(),
        "final_core_uuid": final.loc[changed].to_numpy(),
    })
    return final, edits
