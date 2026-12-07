"""The object call of this run (scripts/uniform/v33/endocrine_object_call.py), as the later steps read it.

The call writes RUN/object_call/. Under --rule served every final class is the served class, and the run must
reproduce the served generation. Under --rule qc-endocrine some objects change class or name, and objects without a
qualifying cell have no class: like the retired clusters, they leave every served table.
"""
import hashlib
import json
from functools import lru_cache

import pandas as pd

import roots

CALL = roots.RUN / "object_call"
SINGLE = "EndocrineSingle"
CLASSES = ("Islet", "EndocrineCluster", SINGLE)
RULES = ("served", "qc-endocrine")


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@lru_cache(None)
def receipt():
    value = json.loads((CALL / "object_calls.json").read_text())
    if value["rule"] not in RULES:
        raise ValueError(f"Unknown object rule {value['rule']}")
    return value


def rule():
    return receipt()["rule"]


def served():
    """True when the run keeps the served classes, and must reproduce the served generation."""
    return rule() == "served"


def receipt_sha256():
    return sha(CALL / "object_calls.json")


@lru_cache(None)
def calls():
    """One row per object kept after the retirements, indexed by object UUID."""
    path = CALL / "object_calls.parquet"
    if sha(path) != receipt()["outputs"]["object_calls.parquet"]:
        raise ValueError("object_calls.parquet differs from its receipt")
    frame = pd.read_parquet(path).set_index("object_id")
    if not frame.index.is_unique:
        raise ValueError("Repeated object UUID in the object call")
    if served() and (frame.final_class.isna().any() or frame.class_changed.any() or frame.renamed.any()):
        raise ValueError("The served rule changed a class or a name")
    return frame


def donor(tag):
    return calls().loc[lambda frame: frame.donor.eq(tag)]


def no_qc_endocrine_cell(tag):
    """Objects of a donor without a QC-passing endocrine intra cell (disposition no_qc_endocrine_cell), in UUID order."""
    rows = donor(tag)
    return sorted(rows.index[rows.final_class.isna()])


def changed(tag):
    """Classified objects of a donor whose class changed, in UUID order."""
    rows = donor(tag)
    return sorted(rows.index[rows.class_changed])


def affected_donors():
    """Donors with an object that has no QC-passing endocrine intra cell or whose class changed."""
    rows = calls()
    return sorted(set(rows.donor[rows.final_class.isna() | rows.class_changed]))


def apply(tag, objects, columns=("new_class", "new_name")):
    """Drop the donor's objects without a QC-passing endocrine intra cell from an object-indexed table and write the final class and name.

    The table must hold exactly the donor's objects kept after the retirements.
    """
    rows = donor(tag)
    if set(objects.index) != set(rows.index):
        raise ValueError(f"{tag}: object table and object call hold different objects")
    served_class, served_name = columns
    if not (objects[served_class].astype(object).eq(rows.served_class.reindex(objects.index).astype(object)).all()
            and objects[served_name].astype(object).eq(rows.served_name.reindex(objects.index).astype(object)).all()):
        raise ValueError(f"{tag}: object table does not hold the served classes and names")
    kept = objects.drop(index=no_qc_endocrine_cell(tag)).copy()
    # Keep each column's dtype, so that a table rewritten under the served rule keeps its bytes.
    for column, final in [(served_class, "final_class"), (served_name, "final_name")]:
        kept[column] = rows[final].reindex(kept.index).astype(objects[column].dtype)
    return kept


def owners():
    """Islets and Clusters after the call."""
    final = totals()
    return final["islets"] + final["clusters"]


def totals():
    """Final class counts of the call: all classified objects and each class."""
    rows = calls()
    counts = rows.final_class.value_counts()
    return dict(all_objects=int(rows.final_class.notna().sum()), islets=int(counts.get("Islet", 0)),
                clusters=int(counts.get("EndocrineCluster", 0)), singles=int(counts.get(SINGLE, 0)))
