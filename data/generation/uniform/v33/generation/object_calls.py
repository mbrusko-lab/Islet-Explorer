"""The object call of this run (data/generation/uniform/v33/endocrine_object_call.py), as the later steps read it.

The call writes RUN/object_call/. Under --rule served every final class is the served class, and the run must
reproduce the served generation. Under --rule qc-endocrine some objects change class or name, and two kinds of object
have no class (unclassed()): those without a qualifying cell (disposition no_qc_endocrine_cell) and those the owner
identifies as staining artifacts (disposition staining_artifact, owner 2026-12-08). Like the retired clusters, they
leave every served table and their cells are released.

Two further owner rules of 2026-12-07 separate the physical tables from the counted ones:
- An object cut by the acquisition edge (disposition acquisition_edge_cut) is excluded from all counts and not
  reclassified: it keeps its served class, name, outline, cells and band in the scientific tables (final_class), so
  the tissue around it keeps its geometry, but has no counted class and is not served. The app and the QuPath review
  project show it without its band (owner, 2026-12-08). totals() and owners()
  count the physical objects; counted_totals() and counted_owners() count what is served. Owner, 2026-12-08: the
  edge rule refers to the edge of the image. An object is cut by it when its own outline or one of its cells reaches
  the image edge (image_edge.py); the classifier component it came from does not matter. The field is the run's
  image edge (image_edges.py). apply() writes the call's core_complete, edge_member_cell and outline_crosses_inset
  into a table's corrected_core_complete, corrected_edge_member_cell and corrected_outline_crosses_inset, when the
  table has them and completeness is asked for (the spatial delta keeps the served values). edge_changed() lists the
  objects whose completeness changes, edge_flags_changed() those whose edge flags change.
- A counted Single holds one cell. A Single whose outline held other cells takes the whole-cell outline of its one
  qualifying cell (single_cell_cores()); the other cells leave it (released_cells()).
- The qc-endocrine call also binds per-object, exclusion-aware ring fills and whole-cell assignment changes.
  apply_core_geometry() and apply_cell_assignment_edits() verify those deltas against their source WKB and inventory
  before the spatial and geometry producers apply them.
"""
import hashlib
import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import pandas as pd
import shapely

import roots

sys.path.insert(0, str(roots.CODE.parent))
from object_geometry import DISPLAY_GRID_PX, interior_rings, validate_physical_bands  # noqa: E402
from core_crosswalk import MERGED  # noqa: E402

CALL = roots.RUN / "object_call"
SINGLE = "EndocrineSingle"
CLASSES = ("Islet", "EndocrineCluster", SINGLE)
RULES = ("served", "qc-endocrine")
EDGE_CUT = "acquisition_edge_cut"
NO_QC_ENDOCRINE_CELL = "no_qc_endocrine_cell"
STAINING_ARTIFACT = "staining_artifact"
# The dispositions of the objects without a class (unclassed()).
UNCLASSED = (NO_QC_ENDOCRINE_CELL, STAINING_ARTIFACT, MERGED)


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def certified_geometry_sha256(run, tag):
    """Verify geometry against either the source deployment or a recomputed anatomy receipt."""
    geometry = Path(run) / "scientific/geometry" / f"{tag}.parquet"
    receipts = [
        (Path(run) / "scientific/anatomy_receipts" / f"{tag}.json", "geometry_sha256"),
        (Path(run) / "scientific/receipts" / f"{tag}.json", "source_geometry_sha256"),
    ]
    signed = []
    for path, key in receipts:
        if path.is_file():
            record = json.loads(path.read_text())
            if record.get("donor", tag) != tag or not record.get(key):
                raise ValueError(f"{tag}: invalid geometry receipt {path}")
            signed.append((path, record[key]))
    if not signed:
        raise FileNotFoundError(f"{tag}: no certified source geometry receipt under {run}")
    observed = sha(geometry)
    if any(expected != observed for _, expected in signed):
        raise ValueError(f"{tag}: scientific geometry differs from its source receipt")
    return observed


def source_geometry_matches_call(geometry, donor):
    """Bind geometry to either the full call or its final-class objects."""
    expected_ids = {frozenset(donor.index), frozenset(donor.index[donor.final_class.notna()])}
    if not geometry.index.is_unique or frozenset(geometry.index) not in expected_ids:
        return False
    expected = donor.reindex(geometry.index)
    classes = geometry.new_class.reindex(expected.index)
    matches = classes.eq(expected.served_class) | classes.eq(expected.final_class)
    return bool(matches.fillna(False).all())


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
    if frame.final_class.isna().ne(frame.disposition.isin(UNCLASSED)).any():
        raise ValueError("An object without a class lacks its disposition, or one with a class has it")
    merged = frame.disposition.eq(MERGED)
    if merged.any():
        target = frame.loc[merged, "merged_into_uuid"]
        if (not receipt().get("reviewed_geometry_sha256") or not target.isin(frame.index).all()
                or frame.counted_class.reindex(target).isna().any()
                or not frame.donor.reindex(target).reset_index(drop=True).eq(
                    frame.loc[merged, "donor"].reset_index(drop=True)).all()):
            raise ValueError("An absorbed object does not name a reviewed, counted survivor in its donor")
    if served() and frame.disposition.eq(STAINING_ARTIFACT).any():
        raise ValueError("The served rule marked a staining artifact")
    complete = frame.core_complete.astype(bool)
    if served() and (complete.ne(frame.served_core_complete.astype(bool)).any() or edge_flags(frame).any()):
        raise ValueError("The served rule changed a core completeness or an edge flag")
    if not served() and (complete[edge].any() or not complete[frame.counted_class.notna()].all()):
        raise ValueError("An edge-cut object is complete or a counted object is not")
    if (frame.final_class[edge].ne(frame.served_class[edge]).any() or frame.final_name[edge].ne(frame.served_name[edge]).any()
            or frame.outline[edge].ne("object").any()):
        raise ValueError("An object cut by the acquisition edge was reclassified, renamed or reshaped")
    return frame


def edge_flags(frame):
    """Whether each object's edge flags under the run's image edge differ from the served (audit) ones."""
    return (frame.edge_member_cell.astype(bool).ne(frame.served_edge_member_cell.astype(bool))
            | frame.outline_crosses_inset.astype(bool).ne(frame.served_outline_crosses_inset.astype(bool)))


def donor(tag):
    return calls().loc[lambda frame: frame.donor.eq(tag)]


def unclassed(tag):
    """Objects of a donor without a class, in UUID order: those without a QC-passing endocrine intra cell (disposition
    no_qc_endocrine_cell) and the staining artifacts (disposition staining_artifact). They leave the scientific tables."""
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


def unmeasured_depths(tag, intra_parent):
    """Which cells' signed distances the app does not serve: a cell inside an Islet or Cluster cut by the image edge
    has no distance to the boundary of the Islets and Clusters, and one inside a cut Islet none to the Islets. Its
    depth in an object the image does not hold whole is not measured. intra_parent: each cell's intra object UUID (or
    missing). Returns two boolean arrays, for signed_dist and signed_dist_islet."""
    rows = donor(tag)
    cut = rows.loc[edge_cut(tag), "final_class"]
    return (intra_parent.isin(cut.index[cut.ne(SINGLE)]).to_numpy(dtype=bool),
            intra_parent.isin(cut.index[cut.eq("Islet")]).to_numpy(dtype=bool))


def completeness(tag):
    """Final core completeness of the donor's objects with a class, by UUID: False for an object cut by the image edge."""
    rows = donor(tag)
    return rows.core_complete.loc[rows.final_class.notna()].astype(bool)


def edge_changed(tag):
    """Objects of a donor with a class whose core completeness differs from the served one, in UUID order: the image
    edge decides it now, not the classifier component the object came from."""
    rows = donor(tag)
    return sorted(rows.index[rows.final_class.notna() & rows.core_complete.astype(bool).ne(rows.served_core_complete.astype(bool))])


def edge_flags_changed(tag):
    """Objects of a donor with a class whose edge flags (a cell crossing the inset, the outline crossing it) differ from
    the served ones, in UUID order: the run's image edge lies inside the audit's on an image it corrects."""
    rows = donor(tag)
    return sorted(rows.index[rows.final_class.notna() & edge_flags(rows)])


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


@lru_cache(None)
def core_geometry_edits():
    """Hash-checked interior-ring fills keyed by donor and object UUID."""
    path = CALL / "core_geometry_edits.parquet"
    if sha(path) != receipt()["outputs"]["core_geometry_edits.parquet"]:
        raise ValueError("core_geometry_edits.parquet differs from its receipt")
    frame = pd.read_parquet(path)
    if frame.duplicated(["donor", "object_id"]).any():
        raise ValueError("Repeated object UUID in the core geometry edits")
    return frame


@lru_cache(None)
def cell_assignment_edits():
    """Hash-checked assignments of previously unassigned cells into newly filled core rings."""
    path = CALL / "cell_assignment_changes.parquet"
    if sha(path) != receipt()["outputs"]["cell_assignment_changes.parquet"]:
        raise ValueError("cell_assignment_changes.parquet differs from its receipt")
    frame = pd.read_parquet(path)
    if frame.duplicated(["donor", "cell_uuid"]).any():
        raise ValueError("Repeated cell assignment edit")
    if not receipt().get("reviewed_geometry_sha256") and (
            frame.previous_core_uuid.notna().any() or frame.final_core_uuid.isna().any()):
        raise ValueError("Ring-only cell assignments cannot replace or clear an existing owner")
    return frame


def geometry_changed(tag):
    """Object UUIDs whose scientific core gained allowed interior-ring area."""
    return sorted(core_geometry_edits().loc[lambda frame: frame.donor.eq(tag), "object_id"].astype(str))


def assignment_changes(tag):
    """Receipt-bound cell assignments created by interior-ring filling."""
    return cell_assignment_edits().loc[lambda frame: frame.donor.eq(tag)].copy()


def apply_core_geometry(tag, objects):
    """Apply receipt-bound core edits only to their exact native source geometries."""
    edits = core_geometry_edits().loc[lambda frame: frame.donor.eq(tag)].set_index("object_id")
    if not edits.index.isin(objects.index).all():
        raise ValueError(f"{tag}: a filled core is absent from the source geometry")
    result = objects.copy()
    for uid, edit in edits.iterrows():
        original = result.at[uid, "core_wkb"]
        if hashlib.sha256(original).hexdigest() != edit.source_core_sha256:
            raise ValueError(f"{tag}/{uid}: source core differs from the ring-fill receipt")
        if ("core_area_um2" in result
                and not math.isclose(float(result.at[uid, "core_area_um2"]), float(edit.source_area_um2),
                                     rel_tol=1e-10, abs_tol=1e-8)):
            raise ValueError(f"{tag}/{uid}: source core area differs from the ring-fill receipt")
        candidate = edit.candidate_core_wkb
        if hashlib.sha256(candidate).hexdigest() != edit.candidate_core_sha256:
            raise ValueError(f"{tag}/{uid}: candidate core differs from the ring-fill receipt")
        source_shape, candidate_shape = shapely.from_wkb(original), shapely.from_wkb(candidate)
        addition = shapely.from_wkb(edit.added_wkb)
        if (not candidate_shape.is_valid or candidate_shape.is_empty or candidate_shape.area <= 0
                or candidate_shape.difference(source_shape).symmetric_difference(addition).area > 1e-8):
            raise ValueError(f"{tag}/{uid}: invalid edited core geometry")
        if not receipt().get("reviewed_geometry_sha256") and (
                source_shape.difference(candidate_shape).area > 1e-8 or not math.isclose(
                    float(edit.candidate_area_um2) - float(edit.source_area_um2),
                    float(edit.added_area_um2), rel_tol=1e-10, abs_tol=1e-8)):
            raise ValueError(f"{tag}/{uid}: a ring-only core edit removed native geometry")
        result.at[uid, "core_wkb"] = candidate
        if "core_area_um2" in result:
            result.at[uid, "core_area_um2"] = float(edit.candidate_area_um2)
    if rule() == "qc-endocrine":
        # Objects have no holes (owner, 2026-12-08/09): no counted core keeps an interior ring, here or on QuPath's
        # 0.01-pixel display grid. A reshaped Single takes its cell's outline later, which the object call checked.
        check = sorted((set(counted(tag)) - set(reshaped(tag))) & set(result.index))
        holed = [uid for uid, shape in zip(check, shapely.from_wkb(result.loc[check, "core_wkb"].to_numpy()))
                 if interior_rings(shape) or interior_rings(shapely.set_precision(shape, DISPLAY_GRID_PX, mode="valid_output"))]
        if holed:
            raise ValueError(f"{tag}: counted cores with interior rings: {holed[:5]}")
    return result


def apply_cell_assignment_edits(tag, cells):
    """Apply receipt-bound assignments only against their recorded native owner."""
    edits = cell_assignment_edits().loc[lambda frame: frame.donor.eq(tag)]
    if not edits.cell_uuid.isin(cells.index).all():
        raise ValueError(f"{tag}: a ring-fill cell is absent from the inventory")
    observed = cells.loc[edits.cell_uuid, "assigned_core_uuid"].astype("string").fillna("")
    expected = edits.previous_core_uuid.astype("string").fillna("")
    if not observed.reset_index(drop=True).eq(expected.reset_index(drop=True)).all():
        raise ValueError(f"{tag}: an assignment edit does not match the recorded native owner")
    donor_rows = donor(tag)
    if not edits.final_core_uuid.dropna().isin(donor_rows.index[donor_rows.final_class.notna()]).all():
        raise ValueError(f"{tag}: an assignment edit names an unknown or removed object")
    result = cells.copy()
    assignments = edits.set_index("cell_uuid").final_core_uuid.reindex(edits.cell_uuid)
    result.loc[edits.cell_uuid, "assigned_core_uuid"] = assignments.astype(
        result.assigned_core_uuid.dtype).to_numpy()
    return result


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
    """Donors with an object that has no class, or whose class, outline, core completeness or edge flags changed."""
    rows = calls()
    flipped = rows.final_class.notna() & (rows.core_complete.astype(bool).ne(rows.served_core_complete.astype(bool))
                                          | edge_flags(rows))
    changed = set(core_geometry_edits().donor) | set(cell_assignment_edits().donor)
    return sorted(set(rows.donor[rows.final_class.isna() | rows.class_changed | rows.outline.eq("single_cell") | flipped])
                  | changed)


def apply(tag, objects, columns=("new_class", "new_name"), completeness=True):
    """Drop the donor's objects without a class (unclassed) from an object-indexed table and write the final class and name.

    The table must hold exactly the donor's objects kept after the retirements. With completeness, a table that has
    corrected_core_complete, corrected_edge_member_cell or corrected_outline_crosses_inset takes the call's
    core_complete, edge_member_cell or outline_crosses_inset, after the table's values are checked to be the served
    ones. The spatial delta passes completeness=False: it keys its membership changes to the baseline, whose
    completeness it keeps; the anatomy step gives every membership its object's final completeness.
    """
    rows = donor(tag)
    if set(objects.index) != set(rows.index):
        raise ValueError(f"{tag}: object table and object call hold different objects")
    served_class, served_name = columns
    if not (objects[served_class].astype(object).eq(rows.served_class.reindex(objects.index).astype(object)).all()
            and objects[served_name].astype(object).eq(rows.served_name.reindex(objects.index).astype(object)).all()):
        raise ValueError(f"{tag}: object table does not hold the served classes and names")
    kept = objects.drop(index=unclassed(tag)).copy()
    # Keep each column's dtype, so that a table rewritten under the served rule keeps its bytes.
    finals = [(served_class, "final_class"), (served_name, "final_name")]
    for column, served_column, final in [("corrected_core_complete", "served_core_complete", "core_complete"),
                                         ("corrected_edge_member_cell", "served_edge_member_cell", "edge_member_cell"),
                                         ("corrected_outline_crosses_inset", "served_outline_crosses_inset",
                                          "outline_crosses_inset")]:
        if completeness and column in objects.columns:
            if not objects[column].astype(bool).eq(rows[served_column].reindex(objects.index).astype(bool)).all():
                raise ValueError(f"{tag}: object table does not hold the served {column}")
            finals.append((column, final))
    for column, final in finals:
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
