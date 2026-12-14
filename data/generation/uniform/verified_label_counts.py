"""Reopen public identity fields for counts reported in project updates, exports and legends."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from public_cell_labels import POLICY_PATH, check_epithelial_adjudication, check_inventory, vocabulary


def bound_table(manifest, key, columns=None):
    path = Path(manifest[key + "_path"])
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != manifest[key + "_sha256"]:
            raise ValueError(f"The {key} table differs from its recorded checksum")
    table = pd.read_parquet(path, columns=columns)
    index_keys = [name for name in table.index.names if name in ("donor", "object_id") and name not in table.columns]
    if index_keys:
        table = table.reset_index(level=index_keys)
    return table


def epithelial_decisions(ready):
    source_key = "epithelial_source_ledger" if "epithelial_source_ledger_path" in ready else "broad_adjudication"
    if source_key + "_path" not in ready:
        if ready.get("generic_epithelial_evidence_cells", 0) or "epithelial_adjudication_path" in ready:
            raise ValueError("A source roster is required for the epithelial review")
        return None
    roster = bound_table(ready, source_key, ["donor", "object_id", "generic_epithelial_evidence"])
    expected = roster.loc[roster.generic_epithelial_evidence.eq(True), ["donor", "object_id"]]
    if expected.empty and "epithelial_adjudication_path" not in ready:
        return None
    if "epithelial_adjudication_path" not in ready:
        raise ValueError("Reviewed epithelial evidence requires completion of the registered CK19 split")
    final = bound_table(ready, "epithelial_adjudication")
    check_epithelial_adjudication(final)
    keys = ["donor", "object_id"]
    if not expected.set_index(keys).sort_index().index.equals(final.set_index(keys).sort_index().index):
        raise ValueError("The CK19 review does not cover the exact epithelial evidence roster")
    return final.set_index(keys).sort_index()


def reconciliation(ready):
    """Verify all corrected source rosters and their final public decisions."""
    keys = ["donor", "object_id"]
    signature = ["inherited_exocrine_adjudication", "inherited_exocrine_source_ledger",
                 "absence_adjudication", "absence_replay", "recovered_evidence_references"]
    if not any(key + "_path" in ready for key in signature):
        return None, None
    if any(key + "_path" not in ready or key + "_sha256" not in ready for key in signature):
        raise ValueError("The correction manifest has an incomplete set of source rosters")
    inherited = bound_table(ready, signature[0])
    check_epithelial_adjudication(inherited)
    inherited = inherited.set_index(keys, verify_integrity=True).sort_index()
    raw = bound_table(ready, signature[1], keys + ["Cell__CK19", "threshold_raw"])
    raw = raw.set_index(keys, verify_integrity=True).sort_index()
    if not inherited.index.equals(raw.index):
        raise ValueError("Inherited epithelial decisions must cover exactly the audited source cells")
    for left, right in [("raw_compensated_CK19", "Cell__CK19"), ("slide_CK19_level_raw", "threshold_raw")]:
        np.testing.assert_array_equal(inherited[left].to_numpy(), raw[right].to_numpy())
    absence = bound_table(ready, "absence_adjudication").set_index(keys, verify_integrity=True).sort_index()
    flags = ["any_whole_positive", "any_interior_above_half", "all_cell_and_membrane_measured", "interior_callable"]
    replay = bound_table(ready, "absence_replay", keys + ["phenotype", "exact_absence_rule"] + flags)
    replay = replay.set_index(keys, verify_integrity=True).sort_index()
    silent = ~replay.any_whole_positive & ~replay.any_interior_above_half & replay.all_cell_and_membrane_measured & replay.interior_callable
    if replay[flags].isna().any().any() or not silent.eq(replay.exact_absence_rule).all():
        raise ValueError("Panel-absence replay disagrees with the whole-cell and eroded-interior rule")
    changes = replay.loc[silent.ne(replay.phenotype.eq("Panel undetected"))]
    if not changes.index.equals(absence.index) or not changes.phenotype.eq(absence.prior_phenotype).all():
        raise ValueError("Panel-absence adjudications and original evidence roster disagree")
    if not absence.phenotype.eq("Panel undetected").eq(changes.exact_absence_rule).all():
        raise ValueError("Panel-absence adjudications conflict with measured evidence")
    refs = bound_table(ready, "recovered_evidence_references").set_index(keys, verify_integrity=True).sort_index()
    if refs.resolved_source_uri.fillna("").str.strip().eq("").any():
        raise ValueError("A recovered source reference is empty")
    reviews = pd.concat([inherited, absence], verify_integrity=True)
    case_keys = ["core_adjudication", "supplemental_core_cell_adjudication"]
    if any(key + "_path" in ready for key in case_keys):
        for key, total, objects in zip(case_keys, [150, 98], [69, 97]):
            cases = bound_table(ready, key)
            if (len(cases) != total or cases[["donor", "object_uuid"]].drop_duplicates().shape[0] != objects
                    or not cases.object_id.eq(cases.cell_uuid).all()):
                raise ValueError(f"Incorrect frozen roster for {key}")
            for column in ["decision_reason", "evidence_ref"]:
                if cases[column].astype("string").fillna("").str.strip().eq("").any():
                    raise ValueError(f"{key} lacks {column}")
            cases = cases.set_index(keys, verify_integrity=True)
            reviews = pd.concat([reviews, cases], verify_integrity=True)
    return reviews.sort_index(), refs


def registered_halo_review(ready):
    """Load a superseding registered optical-artifact decision without changing an older release."""
    if "registered_halo_exclusions_path" not in ready:
        return None
    def read_signed_json(key):
        path = Path(ready[key + "_path"])
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != ready[key + "_sha256"]:
            raise ValueError(f"{key} differs from its recorded checksum")
        return json.loads(raw)
    exclusion = read_signed_json("registered_halo_exclusions")
    replay = read_signed_json("registered_halo_replay")
    membership = read_signed_json("registered_halo_membership")
    previous = read_signed_json("registered_halo_previous_typing")
    if (replay["files"]["added_exclusions.json"] != ready["registered_halo_exclusions_sha256"] or
            membership["added_exclusions_sha256"] != ready["registered_halo_exclusions_sha256"] or
            membership["input_final_science_verification_sha256"] != replay["original_science_verification_sha256"]):
        raise ValueError("Registered halo corrections do not share a single native source")
    removed = pd.DataFrame(exclusion["cells"]).rename(columns={"cell_uuid":"object_id"}).set_index(["donor","object_id"],verify_integrity=True)
    updated = bound_table(ready,"registered_halo_cell_decisions").set_index(["donor","object_id"],verify_integrity=True)
    if len(removed) != replay["added_excluded_cells"] or not removed.index.intersection(updated.index).empty:
        raise ValueError("Registered halo cell rosters overlap or are incomplete")
    return removed, updated, previous


EDGE_FIELDS = ["edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]


def registered_image_edge(ready):
    """Donor -> whether each cell lies outside the corrected 5 µm inset, for the images whose visible field a registered
    image-edge correction cuts to where the image holds valid data (data/generation/uniform/v33/correct_image_edge.py). Such a
    cell loses both edge-adjusted eligibilities; nothing else changes."""
    record = ready.get("image_edge")
    if not record:
        return {}
    path = Path(record["verification_path"])
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != record["verification_sha256"]:
        raise ValueError("The image-edge record differs from its recorded checksum")
    value = json.loads(raw)
    if sorted(value["corrected"]) != sorted(record["corrected"]):
        raise ValueError("The typing manifest and the image-edge record name different corrected images")
    outside = {}
    for donor in record["corrected"]:
        name = f"cells/{donor}.parquet"
        with (path.parent / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != value["files"][name]["sha256"]:
                raise ValueError(f"{name} differs from the image-edge record")
        outside[donor] = pd.read_parquet(path.parent / name, columns=["outside_visible_inset"]).outside_visible_inset.astype(bool)
    return outside


def apply_image_edge(frame, outside):
    """The cell-indexed frame with both edge-adjusted eligibilities cleared for the cells outside the corrected inset."""
    if outside is None:
        return frame
    out = outside.reindex(frame.index)
    if out.isna().any():
        raise ValueError("A cell lacks its image-edge test")
    frame = frame.copy()
    for field in EDGE_FIELDS:
        if field in frame.columns:
            frame[field] = frame[field] & ~out.to_numpy(dtype=bool)
    return frame


def check_registered_halo_donor(ready, review, donor, frame, outside=None):
    removed, updated, previous = review
    old = Path(ready["registered_halo_previous_typing_path"]).parent / "inventory" / (donor + ".parquet")
    with old.open("rb") as stream:
        if hashlib.file_digest(stream,"sha256").hexdigest() != previous["inventory_sha256"][donor]:
            raise ValueError(f"{donor} previous inventory checksum differs")
    fields = ["phenotype","public_broad_class","subtype_status","native_class","v33_class","qc_typing_eligible",
              "qc_nucleus_eligible","edge_adjusted_physical_eligible","edge_adjusted_nucleus_eligible"]
    prior = pd.read_parquet(old,columns=fields)
    deleted = removed.loc[donor].index if donor in removed.index.get_level_values(0) else pd.Index([])
    if not deleted.isin(prior.index).all() or not prior.index[~prior.index.isin(deleted)].equals(frame.index):
        raise ValueError(f"{donor} inventory does not match the exact registered cell removals")
    chosen = updated.loc[donor] if donor in updated.index.get_level_values(0) else updated.droplevel(0).iloc[:0]
    if not chosen.index.isin(frame.index).all():
        raise ValueError(f"{donor} lacks registered surviving cells")
    for col in fields:
        if not prior.loc[chosen.index,col].astype("string").equals(chosen["previous_" + col].astype("string")):
            raise ValueError(f"{donor} incorrect previous {col} in registered review")
        current = apply_image_edge(chosen[[col]], outside)[col] if col in EDGE_FIELDS else chosen[col]
        if not frame.loc[chosen.index,col].astype("string").equals(current.astype("string")):
            raise ValueError(f"{donor} incorrect current {col} in registered review")
    unchanged = frame.index[~frame.index.isin(chosen.index)]
    if not frame.loc[unchanged,fields].equals(apply_image_edge(prior.loc[unchanged,fields], outside)):
        raise ValueError(f"{donor} contains an unregistered identity or eligibility change")
    # Historical memberships are rechecked against the full current, independently signed anatomy.
    anatomy = Path(ready["anatomy_manifest_path"])
    with anatomy.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != ready["anatomy_manifest_sha256"]:
            raise ValueError("Current registered halo anatomy does not match the typing manifest")
    registered_context = pd.read_parquet(anatomy.parent/"scientific"/"inventory"/(donor+".parquet"),columns=["assigned_core_uuid"])
    if not frame.assigned_core_uuid.equals(registered_context.assigned_core_uuid):
        raise ValueError(f"{donor} has inconsistent current intra membership")
    return deleted.union(chosen.index)


def census(inventory, manifest):
    policy = json.loads(POLICY_PATH.read_text())
    allowed = vocabulary()
    ready = json.loads(manifest.read_text())
    policy_hash = hashlib.sha256(POLICY_PATH.read_bytes()).hexdigest()
    if ready.get("public_label_vocabulary_sha256") != policy_hash:
        raise ValueError("The typing manifest must identify the current public cell vocabulary")
    reviewed_epi = epithelial_decisions(ready)
    amendments, references = reconciliation(ready)
    decision_sets = [d for d in [reviewed_epi, amendments] if d is not None]
    combined = pd.concat(decision_sets, verify_integrity=True).sort_index() if decision_sets else None
    halo = registered_halo_review(ready)
    image_edge = registered_image_edge(ready)
    reports = []
    for donor, expected in sorted(ready["inventory_sha256"].items()):
        path = inventory / (donor + ".parquet")
        with path.open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != expected:
                raise ValueError(f"{donor} inventory differs from its published checksum")
        fields = ["phenotype", "native_class", "v33_class", "qc_typing_eligible",
                  "edge_adjusted_physical_eligible", "public_broad_class", "subtype_status",
                  "subtype", "disposition"]
        if references is not None:
            fields.extend(["evidence_ref", "qc_nucleus_eligible", "edge_adjusted_nucleus_eligible", "assigned_core_uuid"])
        frame = pd.read_parquet(path, columns=fields)
        check_inventory(frame, donor, allowed)
        outside = image_edge.get(donor)
        superseding = check_registered_halo_donor(ready, halo, donor, frame, outside) if halo else pd.Index([])
        if combined is not None and donor in combined.index.get_level_values("donor"):
            reviewed = combined.loc[donor].drop(index=superseding, errors="ignore")
            for field in ["phenotype", "public_broad_class", "subtype_status"]:
                observed = frame.loc[reviewed.index, field].astype("string")
                if not observed.equals(reviewed[field].astype("string")):
                    raise ValueError(f"{donor}.{field} no longer matches the CK19 review by cell identifier")
            if "current_scientific_core_uuid" in reviewed:
                cases = reviewed.loc[reviewed["cell_uuid"].notna()]
                if not cases.empty:
                    for field in ["qc_typing_eligible", "qc_nucleus_eligible", "edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible"]:
                        expected = apply_image_edge(cases[[field]], outside)[field] if field in EDGE_FIELDS else cases[field]
                        if not frame.loc[cases.index,field].eq(expected).all():
                            raise ValueError(f"{donor}.{field} differs from the signed case review")
                    if not halo and not frame.loc[cases.index,"assigned_core_uuid"].astype("string").equals(cases.current_scientific_core_uuid.astype("string")):
                        raise ValueError(f"{donor} has a stale current parent in the case review")
        if references is not None and donor in references.index.get_level_values("donor"):
            restored = references.loc[donor]
            superseded = amendments.loc[donor].index if donor in amendments.index.get_level_values("donor") else []
            unchanged = restored.index.difference(superseded).difference(superseding)
            if not frame.loc[unchanged, "evidence_ref"].astype("string").equals(restored.loc[unchanged, "resolved_source_uri"].astype("string")):
                raise ValueError(f"{donor} lost a restored cell-specific evidence reference")
        eligible = frame.loc[frame.qc_typing_eligible].copy()
        assigned = eligible.subtype_status.eq("assigned")
        broad = eligible.public_broad_class
        verified_broad_only = eligible.disposition.eq("broad_lineage_only")
        reports.append({
            "donor": donor, "detections": len(frame), "typing_eligible": len(eligible),
            "edge_adjusted_physical": int(frame.edge_adjusted_physical_eligible.sum()),
            "broad_calls_by_class": broad.dropna().value_counts().to_dict(),
            "broad_only_by_class": broad[verified_broad_only].value_counts().to_dict(),
            "terminal_calls": eligible.phenotype[assigned & eligible.phenotype.isin(policy["terminal_to_native"])].value_counts().to_dict(),
            "dispositions_without_broad_class": eligible.phenotype[broad.isna()].value_counts().to_dict()})
    return {"policy_sha256": policy_hash,
            "manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest(), "donors": reports,
            "cohort": {field: dict(sum((Counter(record[field]) for record in reports), Counter())) for field in
                       ["broad_calls_by_class", "broad_only_by_class", "terminal_calls", "dispositions_without_broad_class"]}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = census(args.manifest.parent / "inventory", args.manifest)
    temp = args.output.with_suffix(".partial.json")
    temp.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    temp.replace(args.output)
