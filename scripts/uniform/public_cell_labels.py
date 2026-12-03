"""Validate fields exposed to readers against the reviewed v33 vocabulary."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

POLICY_PATH = Path(__file__).resolve().parents[2] / "app/shiny_app/config/v33_cell_labels.json"


def vocabulary(path=POLICY_PATH):
    policy = json.loads(path.read_text())
    terminal = policy["terminal_to_native"]
    broad_only = policy.get("broad_only_to_native", {})
    dispositions = set(policy["dispositions"])
    return {
        "phenotype": set(terminal) | set(broad_only) | dispositions,
        "native_class": set(terminal.values()) | set(broad_only.values()) | dispositions | set(policy["native_qc"]),
        "broad_class": set(policy["figure_classes"]),
        "terminal_to_broad": policy["terminal_to_broad"],
        "terminal_to_native": terminal,
        "broad_only_to_native": broad_only,
    }


def check_labels(values, domain, source, allowed=None):
    """Accept exact authorized spellings in a public field. Raw evidence has no mapping here."""
    permitted = (allowed if allowed is not None else vocabulary())[domain]
    # Callers supply non-null unique strings. Only the explicitly nullable QC fields may drop NA.
    unexpected = set(values) - permitted
    if unexpected:
        raise ValueError(f"{source} has unapproved {domain} values: {sorted(map(str, unexpected))}")


def check_inventory(frame, source, allowed=None):
    approved = vocabulary() if allowed is None else allowed
    for column, domain in (("phenotype", "phenotype"), ("native_class", "native_class"),
                           ("v33_class", "native_class"), ("public_broad_class", "broad_class")):
        if column == "public_broad_class" and column not in frame:
            continue
        check_labels(frame[column].dropna().unique(), domain, f"{source}.{column}", approved)
    if frame.loc[frame.qc_typing_eligible, "phenotype"].isna().any():
        raise ValueError(f"{source} has typing-eligible cells without a recorded decision")

    resolution_fields = {"subtype_status", "subtype", "disposition", "public_broad_class"}
    if "subtype_status" in frame or "subtype" in frame:
        missing = resolution_fields - set(frame)
        if missing:
            raise ValueError(f"{source} lacks public identity fields: {sorted(missing)}")
        if not frame.subtype_status.isin({"assigned", "undetermined", "not_applicable"}).all():
            raise ValueError(f"{source} has an unrecognized or missing subtype status")
        broad_only = frame.disposition.eq("broad_lineage_only")
        rows = frame.loc[broad_only]
        if (not rows.public_broad_class.isin(approved["broad_only_to_native"]).all() or rows.subtype.notna().any() or
            not rows.subtype_status.eq("undetermined").all() or
            not rows.phenotype.eq(rows.public_broad_class).all() or
            not rows.native_class.eq(rows.public_broad_class).fillna(False).all()):
            raise ValueError(f"{source} conflates a broad cell identity and its undetermined subtype")
        assigned = frame.subtype_status.eq("assigned")
        specific = frame.loc[assigned]
        if (specific.subtype.isna().any() or not specific.subtype.eq(specific.phenotype).fillna(False).all()
                or not specific.phenotype.isin(approved["terminal_to_broad"]).all()
                or not specific.public_broad_class.eq(specific.phenotype.map(approved["terminal_to_broad"])).fillna(False).all()
                or not specific.native_class.eq(specific.phenotype.map(approved["terminal_to_native"])).fillna(False).all()):
            raise ValueError(f"{source} has an inconsistent assigned phenotype, native label or broad class")
        classified = assigned | broad_only
        if (not frame.public_broad_class.notna().eq(classified).all()
                or not frame.subtype.notna().eq(assigned).all()
                or not frame.loc[classified, "qc_typing_eligible"].all()):
            raise ValueError(f"{source} exposes an unsupported identity or subtype")


def check_epithelial_adjudication(decisions):
    """Reopen the CK19 calculation after exocrine identity has been established."""
    if decisions.duplicated(["donor", "object_id"]).any() or decisions[["donor", "object_id"]].isna().any().any():
        raise ValueError("Epithelial adjudication requires unique donor and cell identifiers")
    if not decisions.exocrine_residual_confirmed.isin([False, True]).all():
        raise ValueError("Each reviewed epithelial cell must have an explicit residual exocrine decision")
    for field in ("evidence_ref", "decision_reason"):
        if decisions[field].astype("string").fillna("").str.strip().eq("").any():
            raise ValueError(f"Epithelial adjudication lacks {field}")
    signal = pd.to_numeric(decisions.raw_compensated_CK19, errors="raise")
    threshold = pd.to_numeric(decisions.slide_CK19_level_raw, errors="raise")
    measured = np.isfinite(signal) & np.isfinite(threshold)
    above = signal.gt(threshold)
    if (not decisions.loc[measured, "CK19_positive"].eq(above[measured]).fillna(False).all()
            or decisions.loc[~measured, "CK19_positive"].notna().any()):
        raise ValueError("Recorded CK19 positivity differs from the measured whole-cell signal and section threshold")
    residual = decisions.exocrine_residual_confirmed
    with_gate = residual & measured
    assignments = pd.Series(np.where(above, "Ductal cell", "Acinar cell"), index=decisions.index)
    if (not decisions.loc[with_gate, "phenotype"].eq(assignments[with_gate]).fillna(False).all()
            or not decisions.loc[with_gate, "subtype_status"].eq("assigned").fillna(False).all()):
        raise ValueError("Confirmed exocrine epithelium with measured CK19 must complete the registered acinar/ductal split")
    if decisions.loc[residual & ~measured, "phenotype"].isin(["Acinar cell", "Ductal cell"]).any():
        raise ValueError("Missing CK19 cannot support a CK19-based exocrine assignment")
