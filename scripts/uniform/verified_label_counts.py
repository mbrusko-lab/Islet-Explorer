"""Reopen public identity fields for counts reported in project updates, exports and legends."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import pandas as pd

from public_cell_labels import POLICY_PATH, check_epithelial_adjudication, check_inventory, vocabulary


def bound_table(manifest, key, columns=None):
    path = Path(manifest[key + "_path"])
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != manifest[key + "_sha256"]:
            raise ValueError(f"The {key} table differs from its recorded checksum")
    return pd.read_parquet(path, columns=columns)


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


def census(inventory, manifest):
    policy = json.loads(POLICY_PATH.read_text())
    allowed = vocabulary()
    ready = json.loads(manifest.read_text())
    policy_hash = hashlib.sha256(POLICY_PATH.read_bytes()).hexdigest()
    if ready.get("public_label_vocabulary_sha256") != policy_hash:
        raise ValueError("The typing manifest must identify the current public cell vocabulary")
    reviewed_epi = epithelial_decisions(ready)
    reports = []
    for donor, expected in sorted(ready["inventory_sha256"].items()):
        path = inventory / (donor + ".parquet")
        with path.open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != expected:
                raise ValueError(f"{donor} inventory differs from its published checksum")
        fields = ["phenotype", "native_class", "v33_class", "qc_typing_eligible",
                  "edge_adjusted_physical_eligible", "public_broad_class", "subtype_status",
                  "subtype", "disposition"]
        frame = pd.read_parquet(path, columns=fields)
        check_inventory(frame, donor, allowed)
        if reviewed_epi is not None and donor in reviewed_epi.index.get_level_values("donor"):
            reviewed = reviewed_epi.loc[donor]
            for field in ["phenotype", "public_broad_class", "subtype_status"]:
                observed = frame.loc[reviewed.index, field].astype("string")
                if not observed.equals(reviewed[field].astype("string")):
                    raise ValueError(f"{donor}.{field} no longer matches the CK19 review by cell identifier")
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
