"""The object call of this run (scripts/uniform/v33/endocrine_object_call.py), as the later steps read it.

The call writes RUN/object_call/. Under --rule served every final class is the served class, and the run must
reproduce the served generation. Under --rule qc-endocrine some objects change class or name, and objects without a
qualifying cell have no class: like the retired clusters, they leave every served table.

Two further owner rules of 2026-12-07 separate the physical tables from the counted ones:
- An object cut by the acquisition edge (disposition acquisition_edge_cut) is excluded from all counts and not
  reclassified: it keeps its served class, name, outline, cells and band in the scientific tables (final_class), so
  the tissue around it keeps its geometry, but has no counted class and is not served. totals() and owners()
  count the physical objects; counted_totals() and counted_owners() count what is served.
- A counted Single holds one cell. A Single whose outline held other cells takes the whole-cell outline of its one
  qualifying cell (single_cell_cores()); the other cells leave it (released_cells()).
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
EDGE_CUT = "acquisition_edge_cut"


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
    if served() and (frame.final_class.isna().any() or frame.class_changed.any() or frame.renamed.any()
                     or frame.counted_class.ne(frame.final_class).any() or frame.outline.ne("object").any()):
        raise ValueError("The served rule changed a class, a name or an outline")
    edge = frame.disposition.eq(EDGE_CUT)
    if frame.counted_class.notna().ne(frame.final_class.notna() & ~edge).any():
        raise ValueError("The counted classes disagree with the dispositions")
    if (frame.final_class[edge].ne(frame.served_class[edge]).any() or frame.final_name[edge].ne(frame.served_name[edge]).any()
            or frame.outline[edge].ne("object").any()):
        raise ValueError("An object cut by the acquisition edge was reclassified, renamed or reshaped")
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


def edge_cut(tag):
    """Objects of a donor cut by the acquisition edge: in the scientific tables, but neither counted nor served."""
    rows = donor(tag)
    return sorted(rows.index[rows.disposition.eq(EDGE_CUT)])


def counted(tag):
    """Objects of a donor with a counted class, in UUID order: the objects the app serves."""
    rows = donor(tag)
    return sorted(rows.index[rows.counted_class.notna()])


def reshaped(tag):
    """Singles of a donor that take the whole-cell outline of their one qualifying cell, in UUID order."""
    rows = donor(tag)
    return sorted(rows.index[rows.outline.eq("single_cell")])


@lru_cache(None)
def _cores():
    path = CALL / "single_cell_cores.parquet"
    if sha(path) != receipt()["outputs"]["single_cell_cores.parquet"]:
        raise ValueError("single_cell_cores.parquet differs from its receipt")
    frame = pd.read_parquet(path).set_index("object_id", verify_integrity=True)
    rows = calls()
    expected = rows.loc[rows.outline.eq("single_cell"), "single_cell_uuid"].astype(str)
    if set(frame.index) != set(expected.index) or not frame.cell_uuid.eq(expected.reindex(frame.index)).all():
        raise ValueError("The Single cell outlines do not match the object call")
    return frame


def single_cell_cores(tag):
    """Object UUID -> (cell_uuid, core_wkb in level-0 pixels, area_px) for the donor's reshaped Singles."""
    return _cores().loc[lambda frame: frame.donor.eq(tag), ["cell_uuid", "core_wkb", "area_px"]]


def released_cells(tag, assigned):
    """Cells (index of the assigned_core_uuid series) that leave a reshaped Single: every cell assigned to it but its one cell."""
    cores = single_cell_cores(tag)
    inside = assigned[assigned.isin(cores.index)]
    keep = cores.cell_uuid.reindex(inside.to_numpy()).to_numpy()
    released = inside.index[inside.index.to_numpy() != keep]
    if len(inside) - len(released) != len(cores):
        raise ValueError(f"{tag}: a reshaped Single does not hold its qualifying cell")
    return released


def affected_donors():
    """Donors with an object that has no QC-passing endocrine intra cell, whose class changed or whose outline changed."""
    rows = calls()
    return sorted(set(rows.donor[rows.final_class.isna() | rows.class_changed | rows.outline.eq("single_cell")]))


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
    """Islets and Clusters of the scientific tables after the call, edge-cut objects included."""
    final = totals()
    return final["islets"] + final["clusters"]


def totals():
    """Physical class counts of the call: every object with a class, edge-cut objects included, and each class."""
    return _count(calls().final_class)


def counted_owners():
    """Islets and Clusters the app serves: counted objects only."""
    final = counted_totals()
    return final["islets"] + final["clusters"]


def counted_totals():
    """Counted class counts: the objects the app serves."""
    return _count(calls().counted_class)


def _count(classes):
    counts = classes.value_counts()
    return dict(all_objects=int(classes.notna().sum()), islets=int(counts.get("Islet", 0)),
                clusters=int(counts.get("EndocrineCluster", 0)), singles=int(counts.get(SINGLE, 0)))
