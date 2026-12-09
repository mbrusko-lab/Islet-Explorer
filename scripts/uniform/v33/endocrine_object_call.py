"""Assign every v33 endocrine object its class from its QC-passing endocrine intra cells.

Owner rules, 2026-12-07 (see core_crosswalk.classify_object):

- Class. Count the object's intra whole cells that pass cell QC and carry one of the four endocrine identities of the
  public label vocabulary (Beta, Alpha, Delta, CHGA+ hormone-negative), before the edge inset. No such cell: no
  class, disposition no_qc_endocrine_cell; the object leaves the scientific tables and is kept as a record. One
  cell: Single. Two or more: Islet at a core area of at least 962 µm², otherwise Cluster. No cell is retyped. A
  changed class gets a new name by the crosswalk rule; UUIDs never change.
- Acquisition edge (owner, 2026-12-08: the edge rule refers to the edge of the image). An object is cut by the
  acquisition edge when it reaches the edge of the image itself: its own outline comes within one native pixel of
  the 5 µm inset of the visible field, or one of its cells crosses the inset (image_edge.py). The classifier
  component it was split from does not matter. The field is the run's image edge (correct_image_edge.py): the
  2026-12-02 audit's, cut on an image whose channels do not hold valid data up to it to where they do. Such an object is excluded from all counts: disposition
  acquisition_edge_cut and no counted class. Its visible cells cannot give its class, so it is not reclassified: it
  keeps its served class, name, outline, cells and band in the scientific tables, and the tissue around it keeps its
  geometry (the bands of the objects near it, the cells' distances to islets). It is left out of every count, object
  list and analysis. rule_class records what its count alone gives. core_complete is the object's final core
  completeness (not cut by the edge); served_core_complete is the served value, which the component also decided.
- One cell per Single. A Single holds exactly one cell. A counted Single whose object outline holds more than one
  cell takes the whole-cell outline of its one qualifying cell (outline = single_cell); the other cells leave it.
- Staining artifacts (owner, 2026-12-08). An object listed in --staining-artifacts (staining_artifact_objects.csv:
  halo artifacts at confirmed bright foci) has no class whatever its cells give: disposition staining_artifact. Like
  an object without a qualifying cell it leaves the scientific tables, its cells are released, and it is kept as a
  record. rule_class still records what its count alone gives.

--rule served keeps every served class, outline and core completeness. The generation run with it must reproduce
the served data exactly, which shows that the generalised steps change nothing else.

Under qc-endocrine, per-object interior rings are filled only within analysis Tissue and outside every other core
before area classification; edge-cut scientific cores are unchanged. Whole-cell overlap reassociation follows
PICK_SHARE and never replaces an established owner silently.

Writes object_calls.parquet, single_cell_cores.parquet, core_geometry_edits.parquet, core_ring_audit.parquet,
cell_assignment_changes.parquet, object_call_changes.csv and object_calls.json to --out.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
import shapely

import image_edge
from core_crosswalk import (ACQUISITION_EDGE_CUT, MERGED, NO_QC_ENDOCRINE_CELL, PREFIX, STAINING_ARTIFACT, classify_object,
                            rename_changed)
from object_geometry import (DISPLAY_GRID_PX, close_core, interior_rings, reassociate_added_area,
                             ring_additions_by_object)
from reviewed_geometry import ReviewedGeometry, reconcile_membership

SINGLE = "EndocrineSingle"
CLASSIFIED = "classified"
CELL_COLUMNS = ["assigned_core_uuid", "qc_typing_eligible", "phenotype"]
OBJECT_COLUMNS = ["new_class", "new_name", "core_area_um2", "corrected_core_complete", "corrected_edge_member_cell",
                  "corrected_outline_crosses_inset"]
CORE_COLUMNS = ["object_id", "donor", "cell_uuid", "core_wkb", "area_px"]
GEOMETRY_EDIT_COLUMNS = ["object_id", "donor", "source_core_sha256", "candidate_core_sha256", "source_core_wkb",
                         "candidate_core_wkb", "added_wkb", "source_area_um2", "candidate_area_um2", "added_area_um2"]
RING_AUDIT_COLUMNS = ["object_id", "donor", "part_number", "ring_number", "disposition", "hole_wkb",
                     "filled_wkb", "protected_wkb", "hole_area_um2", "filled_area_um2", "protected_area_um2"]
ASSIGNMENT_COLUMNS = ["donor", "cell_uuid", "previous_core_uuid", "final_core_uuid"]


def sha256(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def endocrine_labels(vocabulary):
    """The terminal labels the vocabulary files under the Endocrine broad class."""
    labels = [label for label, broad in vocabulary["terminal_to_broad"].items() if broad == "Endocrine"]
    if len(labels) != 4 or len(set(labels)) != 4:
        raise ValueError(f"Expected the four endocrine identities, found {labels}")
    return labels


def cell_outline_singles(cells, labels):
    """Objects holding exactly one QC-passing endocrine cell and other detections besides: the Singles that take their
    one qualifying cell's whole-cell outline (call_donor's reshape), under the current assignment."""
    core = cells.loc[cells.assigned_core_uuid.notna()]
    passed = core.qc_typing_eligible.astype("boolean").fillna(False).astype(bool)
    qualifying = core.loc[passed & core.phenotype.isin(labels)].assigned_core_uuid.value_counts()
    held = core.assigned_core_uuid.value_counts()
    ones = qualifying.index[qualifying.eq(1)]
    return set(ones[held.reindex(ones).gt(1).to_numpy()].astype(str))


def call_donor(tag, cells, objects, retired, labels, rule, reaches=None, members=None, crosses=None, artifacts=(),
               absorbed=None):
    """Return one row per retained object of a donor with its counts, class, disposition, outline and core completeness.

    reaches: for the qc-endocrine rule, whether each object's own outline reaches the image edge
    (image_edge.reaches_image_edge), indexed by object UUID. members and crosses: whether a cell of each object
    crosses the 5 µm inset of the field, and whether its outline does; by default the served (audit) flags.
    artifacts: UUIDs of the donor's objects that the owner identifies as staining artifacts (qc-endocrine rule)."""
    if not cells.index.is_unique or not objects.index.is_unique:
        raise ValueError(f"{tag}: duplicate cell or object key")
    if not set(OBJECT_COLUMNS) <= set(objects.columns) or not set(CELL_COLUMNS) <= set(cells.columns):
        raise ValueError(f"{tag}: missing object or cell columns")
    retired = set(retired)
    unknown = retired - set(objects.index)
    if unknown:
        raise ValueError(f"{tag}: retired objects missing from the baseline: {sorted(unknown)}")
    kept = objects.loc[~objects.index.isin(retired)]
    artifacts = set(artifacts)
    absorbed = absorbed or {}
    if absorbed and (rule != "qc-endocrine" or set(absorbed) & set(absorbed.values())
                     or set([*absorbed, *absorbed.values()]) - set(kept.index)
                     or set([*absorbed, *absorbed.values()]) & artifacts):
        raise ValueError(f"{tag}: invalid absorbed object lineage")
    if artifacts and rule != "qc-endocrine":
        raise ValueError(f"{tag}: only the qc-endocrine rule takes staining artifacts")
    if artifacts - set(kept.index):
        raise ValueError(f"{tag}: staining artifacts that are not kept objects: {sorted(artifacts - set(kept.index))}")
    core = cells.loc[cells.assigned_core_uuid.notna()]
    stray = set(core.assigned_core_uuid) - set(objects.index)
    if stray:
        raise ValueError(f"{tag}: cells assigned to unknown objects: {sorted(stray)[:3]}")
    core = core.loc[~core.assigned_core_uuid.isin(retired)]
    passed = core.qc_typing_eligible.astype("boolean").fillna(False).astype(bool)
    if core.loc[~passed, "phenotype"].isin(labels).any():
        raise ValueError(f"{tag}: a QC-failed cell carries an endocrine identity")
    qualifying = core.loc[passed & core.phenotype.isin(labels)]

    def per_object(frame):
        return frame.assigned_core_uuid.value_counts().reindex(kept.index, fill_value=0).astype("int64")

    rows = pd.DataFrame(index=kept.index)
    rows.index.name = "object_id"
    rows["donor"] = tag
    for column in ["old_class", "old_name"]:
        if column in kept:
            rows["native_" + column.split("_", 1)[1]] = kept[column].astype("string")
    rows["served_class"] = kept.new_class.astype("string")
    rows["served_name"] = kept.new_name.astype("string")
    rows["core_area_um2"] = kept.core_area_um2.astype(float)
    rows["core_cells_all"] = per_object(core)
    rows["core_cells_qc"] = per_object(core.loc[passed])
    rows["qc_endocrine_core_cells"] = per_object(qualifying)
    for label in labels:
        rows["qc_endocrine__" + label] = per_object(qualifying.loc[qualifying.phenotype.eq(label)])
    served = kept[["corrected_core_complete", "corrected_edge_member_cell", "corrected_outline_crosses_inset"]]
    if served.isna().any().any():
        raise ValueError(f"{tag}: an object lacks its edge audit")
    rows["served_core_complete"] = served.corrected_core_complete.astype(bool)
    rows["served_edge_member_cell"] = served.corrected_edge_member_cell.astype(bool)
    rows["served_outline_crosses_inset"] = served.corrected_outline_crosses_inset.astype(bool)
    if rule == "served":
        rows["outline_reaches_image_edge"] = pd.array([pd.NA] * len(rows), dtype="boolean")
        rows["edge_member_cell"] = rows.served_edge_member_cell
        rows["outline_crosses_inset"] = rows.served_outline_crosses_inset
        rows["core_complete"] = rows.served_core_complete
    else:
        members = rows.served_edge_member_cell if members is None else members
        crosses = rows.served_outline_crosses_inset if crosses is None else crosses
        for test in [reaches, members, crosses]:
            if test is None or not set(rows.index) <= set(test.index) or test.reindex(rows.index).isna().any():
                raise ValueError(f"{tag}: an object lacks its image-edge test")
        rows["outline_reaches_image_edge"] = pd.array(reaches.reindex(rows.index).astype(bool), dtype="boolean")
        rows["edge_member_cell"] = members.reindex(rows.index).astype(bool)
        rows["outline_crosses_inset"] = crosses.reindex(rows.index).astype(bool)
        rows["core_complete"] = ~(rows.outline_reaches_image_edge.astype(bool) | rows.edge_member_cell)
    rows["edge_cut"] = ~rows.core_complete
    if rule == "served":
        ruled = rows.served_class.astype(object)
    elif rule == "qc-endocrine":
        ruled = pd.Series([classify_object(a, n) for a, n in zip(rows.core_area_um2, rows.qc_endocrine_core_cells)],
                          index=rows.index, dtype=object)
    else:
        raise ValueError(f"Unknown rule {rule}")
    rows["rule_class"] = pd.array(ruled.where(ruled.notna(), None), dtype="string")
    disposition = pd.Series(CLASSIFIED, index=rows.index, dtype=object)
    if rule == "qc-endocrine":
        disposition[rows.rule_class.notna() & rows.edge_cut] = ACQUISITION_EDGE_CUT
    disposition[rows.rule_class.isna()] = NO_QC_ENDOCRINE_CELL
    # A staining artifact has no class, whatever its cells or the image edge give.
    disposition[rows.index.isin(artifacts)] = STAINING_ARTIFACT
    if absorbed:
        rows["merged_into_uuid"] = pd.Series(absorbed, dtype="string").reindex(rows.index)
        disposition[rows.index.isin(absorbed)] = MERGED
    rows["disposition"] = pd.array(disposition, dtype="string")
    # The class in the scientific tables: the rule's class, except that an object cut by the acquisition edge keeps its
    # served class; an object without a qualifying cell, or a staining artifact, has none.
    edge = rows.disposition.eq(ACQUISITION_EDGE_CUT)
    artifact = rows.disposition.eq(STAINING_ARTIFACT)
    rows["final_class"] = rows.rule_class.where(~edge, rows.served_class).mask(artifact).astype("string")
    rows["counted_class"] = rows.final_class.where(rows.disposition.eq(CLASSIFIED)).astype("string")
    rows["class_changed"] = rows.final_class.notna() & rows.final_class.ne(rows.served_class)
    rows["class_changed"] = rows.class_changed.fillna(False).astype(bool)
    changed = [(tag, uid, cls) for uid, cls in rows.loc[rows.class_changed, "final_class"].items()]
    names = rename_changed([(tag, name) for name in objects.new_name], changed)
    rows["final_name"] = rows.served_name.copy()
    for (_, uid), name in names.items():
        rows.at[uid, "final_name"] = name
    rows.loc[rows.final_class.isna(), "final_name"] = pd.NA
    rows["renamed"] = rows.final_name.notna() & rows.final_name.ne(rows.served_name)
    rows["renamed"] = rows.renamed.fillna(False).astype(bool)
    # The one qualifying cell of each counted Single, and the counted Singles whose outline holds other cells. An
    # object cut by the acquisition edge keeps its served class and outline, so it names no single cell even when its
    # cells would give a Single. The served rule keeps every served outline, and its Singles may hold no qualifying
    # cell or two.
    rows["single_cell_uuid"] = pd.array([pd.NA] * len(rows), dtype="string")
    reshape = pd.Series(False, index=rows.index)
    if rule == "qc-endocrine":
        singles = rows.rule_class.eq(SINGLE).fillna(False)
        one = qualifying.loc[qualifying.assigned_core_uuid.isin(rows.index[singles])]
        if one.assigned_core_uuid.duplicated().any() or len(one) != int(singles.sum()):
            raise ValueError(f"{tag}: a Single does not hold exactly one qualifying cell")
        counted = rows.counted_class.eq(SINGLE).fillna(False)
        cell = pd.Series(one.index, index=one.assigned_core_uuid).reindex(rows.index).where(counted)
        rows["single_cell_uuid"] = pd.array(cell, dtype="string")
        reshape = counted & rows.core_cells_all.gt(1)
    rows["outline"] = pd.array(["single_cell" if r else "object" for r in reshape], dtype="string")
    check_calls(rows, labels, rule)
    return rows.reset_index()


def check_calls(rows, labels, rule):
    """Invariants: every class agrees with the qualifying count and the core area, every object without a counted
    class carries its disposition, and every counted Single holds one cell."""
    per_type = rows[["qc_endocrine__" + label for label in labels]].sum(axis=1)
    if not per_type.eq(rows.qc_endocrine_core_cells).all():
        raise ValueError("Per-type counts do not add up to the qualifying count")
    if not (rows.qc_endocrine_core_cells.le(rows.core_cells_qc) & rows.core_cells_qc.le(rows.core_cells_all)).all():
        raise ValueError("Qualifying cells exceed QC-passing or assigned cells")
    if rows.core_complete.isna().any() or rows.core_complete.astype(bool).eq(rows.edge_cut.astype(bool)).any():
        raise ValueError("An object lacks its core completeness")
    if rule == "served" and (rows.core_complete.ne(rows.served_core_complete).any()
                             or rows.edge_member_cell.ne(rows.served_edge_member_cell).any()
                             or rows.outline_crosses_inset.ne(rows.served_outline_crosses_inset).any()):
        raise ValueError("The served rule changed a core completeness or an edge flag")
    if rule == "qc-endocrine":
        reach = rows.outline_reaches_image_edge.astype(bool)
        if rows.core_complete.astype(bool).eq(reach | rows.edge_member_cell.astype(bool)).any():
            raise ValueError("A core completeness disagrees with the image-edge rule")
        # Checks independent of the rule's own test. An outline that crosses the stored 5 µm inset reaches the image
        # edge (the inset and the reach limit are separate polygons). A field corrected to where the image holds valid
        # data lies inside the audit's, so every flag the audit set stays set.
        if (rows.outline_crosses_inset & ~reach).any():
            raise ValueError("An outline crossing the 5 µm inset does not reach the image edge")
        if ((rows.served_edge_member_cell & ~rows.edge_member_cell).any()
                or (rows.served_outline_crosses_inset & ~rows.outline_crosses_inset).any()):
            raise ValueError("The image edge cleared an edge flag of the audit")
    if rule == "qc-endocrine":
        expected = [classify_object(a, n) for a, n in zip(rows.core_area_um2, rows.qc_endocrine_core_cells)]
        if [None if pd.isna(c) else c for c in rows.rule_class] != expected:
            raise ValueError("A rule class disagrees with its qualifying count and area")
    disposition = rows.disposition.astype(object)
    edge = disposition.eq(ACQUISITION_EDGE_CUT)
    artifact = disposition.eq(STAINING_ARTIFACT)
    merged = disposition.eq(MERGED)
    if rule == "served" and artifact.any():
        raise ValueError("The served rule marked a staining artifact")
    if rows.final_class[artifact].notna().any():
        raise ValueError("A staining artifact has a class")
    if rows.core_cells_all[merged].ne(0).any() or rows.final_class[merged].notna().any():
        raise ValueError("An absorbed object still has a class or cells")
    ruled = ~edge & ~artifact & ~merged
    if not (rows.final_class[ruled].fillna("") == rows.rule_class[ruled].fillna("")).all():
        raise ValueError("A final class differs from the rule's class outside the acquisition edge")
    if not (rows.final_class[edge].eq(rows.served_class[edge]).all() and rows.final_name[edge].eq(rows.served_name[edge]).all()):
        raise ValueError("An object cut by the acquisition edge was reclassified or renamed")
    named = rows.loc[rows.final_class.notna()]
    if not all(name.rsplit("_", 1)[0] == PREFIX[cls] for name, cls in zip(named.final_name, named.final_class)):
        raise ValueError("A final name does not match its class")
    if named.final_name.duplicated().any():
        raise ValueError("Duplicate final name")
    if (disposition.isin([NO_QC_ENDOCRINE_CELL, STAINING_ARTIFACT, MERGED]).ne(rows.final_class.isna()).any()
            or disposition.eq(NO_QC_ENDOCRINE_CELL).ne(rows.rule_class.isna() & ~artifact & ~merged).any()):
        raise ValueError("An object without a final class lacks its disposition")
    if (rule == "served" and edge.any()
            or rule == "qc-endocrine" and edge.ne(rows.rule_class.notna() & rows.edge_cut & ~artifact).any()):
        raise ValueError("An object cut by the acquisition edge lacks its disposition")
    counted = disposition.eq(CLASSIFIED)
    if not (rows.counted_class.notna().eq(counted).all() and rows.counted_class[counted].eq(rows.final_class[counted]).all()):
        raise ValueError("A counted class differs from the final class of a counted object")
    if rule == "qc-endocrine" and not rows.core_complete[counted].astype(bool).all():
        raise ValueError("A counted object reaches the image edge")
    if rule == "served":
        if rows.outline.ne("object").any() or rows.single_cell_uuid.notna().any():
            raise ValueError("The served rule changed an outline")
        return
    singles = rows.counted_class.eq(SINGLE).fillna(False)
    if rows.single_cell_uuid.notna().ne(singles).any():
        raise ValueError("The single-cell field is not set on exactly the counted Singles")
    if (rows.outline.eq("single_cell") & ~singles).any() or (singles & rows.core_cells_all.gt(1) & rows.outline.ne("single_cell")).any():
        raise ValueError("A counted Single holds more than one cell")


def single_cell_cores(calls, outlines):
    """The whole-cell outline of each Single that takes it, from the exported cell outlines."""
    take = calls.loc[calls.outline.eq("single_cell"), ["object_id", "donor", "single_cell_uuid"]]
    frames = []
    for tag, rows in take.groupby("donor", sort=True):
        cells = pd.read_parquet(outlines / f"{tag}.parquet").set_index("cell_uuid", verify_integrity=True)
        missing = set(rows.single_cell_uuid) - set(cells.index)
        if missing:
            raise ValueError(f"{tag}: no exported outline for {sorted(missing)[:3]}")
        picked = cells.loc[rows.single_cell_uuid.astype(str)]
        shapes = shapely.from_wkb(picked.cell_wkb.to_numpy())
        if not (shapely.is_valid(shapes).all() and (shapely.get_type_id(shapes) == 3).all() and (shapely.area(shapes) > 0).all()):
            raise ValueError(f"{tag}: a Single's cell outline is not one valid polygon")
        if any(part.interiors for outline in shapes for part in shapely.get_parts(outline)):
            raise ValueError(f"{tag}: a Single's cell outline contains an interior ring")
        frames.append(pd.DataFrame({"object_id": rows.object_id.to_numpy(), "donor": tag,
                                    "cell_uuid": rows.single_cell_uuid.astype(str).to_numpy(),
                                    "core_wkb": picked.cell_wkb.to_numpy(), "area_px": picked.area_px.to_numpy()}))
    cores = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=CORE_COLUMNS)
    return cores[CORE_COLUMNS].sort_values(["donor", "object_id"], ignore_index=True)


def summarize(calls):
    """final_classes: every object with a class in the scientific tables, edge-cut objects included with their served
    class; counted_classes: the objects counted and served; rule_classes: what each object's count alone gives."""
    final = calls.final_class.fillna("none").value_counts()
    ruled = calls.rule_class.fillna("none").value_counts()
    edge = calls.disposition.eq(ACQUISITION_EDGE_CUT)
    counted = calls.counted_class.fillna("not_counted").value_counts()
    disposition = calls.disposition.value_counts()

    def matrix(column, empty):
        table = pd.crosstab(calls.served_class, calls[column].fillna(empty))
        return {s: {f: int(v) for f, v in row.items() if v} for s, row in table.iterrows()}

    classed = calls.final_class.notna()
    complete, served_complete = calls.core_complete.astype(bool), calls.served_core_complete.astype(bool)
    return dict(
        objects=len(calls), classified=int(calls.counted_class.notna().sum()),
        no_qc_endocrine_cell=int(disposition.get(NO_QC_ENDOCRINE_CELL, 0)),
        acquisition_edge_cut=int(disposition.get(ACQUISITION_EDGE_CUT, 0)),
        staining_artifact=int(disposition.get(STAINING_ARTIFACT, 0)),
        core_complete_changes=dict(
            served_incomplete_now_complete=int((classed & complete & ~served_complete).sum()),
            served_complete_now_incomplete=int((classed & ~complete & served_complete).sum()),
            now_complete_by_rule_class={k: int(v) for k, v in
                                        calls.loc[classed & complete & ~served_complete, "rule_class"].value_counts().items()}),
        acquisition_edge_cut_by_class={k: int(v) for k, v in calls.loc[edge, "final_class"].value_counts().items()},
        edge_flags_added=dict(
            edge_member_cell=int((calls.edge_member_cell & ~calls.served_edge_member_cell).sum()),
            outline_crosses_inset=int((calls.outline_crosses_inset & ~calls.served_outline_crosses_inset).sum())),
        acquisition_edge_cut_by_rule_class={k: int(v) for k, v in calls.loc[edge, "rule_class"].value_counts().items()},
        rule_classes={k: int(ruled.get(k, 0)) for k in ["Islet", "EndocrineCluster", SINGLE, "none"]},
        final_classes={k: int(final.get(k, 0)) for k in ["Islet", "EndocrineCluster", SINGLE, "none"]},
        counted_classes={k: int(counted.get(k, 0)) for k in ["Islet", "EndocrineCluster", SINGLE, "not_counted"]},
        class_changes=int(calls.class_changed.sum()), renamed=int(calls.renamed.sum()),
        singles_given_their_cell_outline=int(calls.outline.eq("single_cell").sum()),
        served_to_final=matrix("final_class", "none"), served_to_counted=matrix("counted_class", "not_counted"),
        singles_by_type={c.split("__", 1)[1]: int(calls.loc[calls.counted_class.eq(SINGLE).fillna(False), c].sum())
                         for c in calls.columns if c.startswith("qc_endocrine__")})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inventory", type=Path, required=True, help="typing inventory directory, one parquet per donor")
    parser.add_argument("--objects", type=Path, required=True, help="object table directory, one parquet per donor")
    parser.add_argument("--roster", type=Path, required=True, help="retired_clusters.csv (donor, object_uuid)")
    parser.add_argument("--vocabulary", type=Path, required=True, help="app/shiny_app/config/v33_cell_labels.json")
    parser.add_argument("--cell-outlines", type=Path, help="cell outline directory (qupath/cell_outlines.py); "
                        "required by the qc-endocrine rule")
    parser.add_argument("--geometry", type=Path, help="object geometry directory (core_wkb in level-0 pixels), one "
                        "parquet per donor; required by the qc-endocrine rule")
    parser.add_argument("--image-edge", type=Path, help="the 2026-12-02 image-edge audit folder (fields/<donor>.json "
                        "and .geojson, cells/<donor>.parquet); required by the qc-endocrine rule")
    parser.add_argument("--staining-artifacts", type=Path, help="staining_artifact_objects.csv (donor, object_uuid, "
                        "served_name, basis): objects the owner identifies as staining artifacts; qc-endocrine rule only")
    parser.add_argument("--reviewed-geometry", type=Path)
    parser.add_argument("--reviewed-geometry-sha256")
    parser.add_argument("--rule", choices=["qc-endocrine", "served"], required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.out.exists() and any(args.out.iterdir()):
        parser.error(f"{args.out} is not empty")
    if args.rule == "qc-endocrine" and not (args.cell_outlines and args.geometry and args.image_edge):
        parser.error("the qc-endocrine rule needs --cell-outlines, --geometry and --image-edge")
    if args.staining_artifacts and args.rule != "qc-endocrine":
        parser.error("--staining-artifacts applies to the qc-endocrine rule only")
    if bool(args.reviewed_geometry) != bool(args.reviewed_geometry_sha256) or (
            args.reviewed_geometry and args.rule != "qc-endocrine"):
        parser.error("reviewed geometry requires both its folder and receipt SHA-256 under qc-endocrine")
    labels = endocrine_labels(json.loads(args.vocabulary.read_text()))
    roster = pd.read_csv(args.roster, dtype=str)
    if roster.duplicated(["donor", "object_uuid"]).any():
        raise ValueError("Duplicate retirement")
    tags = sorted(p.stem for p in args.objects.glob("*.parquet"))
    if sorted(p.stem for p in args.inventory.glob("*.parquet")) != tags or not tags:
        raise ValueError("Inventory and object donors differ")
    if not set(roster.donor) <= set(tags):
        raise ValueError("Roster names an unknown donor")
    reviewed = (ReviewedGeometry(args.reviewed_geometry, args.reviewed_geometry_sha256, tags,
                                 args.image_edge / "verification.json") if args.reviewed_geometry else None)
    artifacts = pd.DataFrame(columns=["donor", "object_uuid", "served_name", "basis"])
    if args.staining_artifacts:
        artifacts = pd.read_csv(args.staining_artifacts, dtype=str, keep_default_na=False)
        if list(artifacts.columns) != ["donor", "object_uuid", "served_name", "basis"]:
            raise ValueError("The staining-artifact list needs the columns donor, object_uuid, served_name and basis")
        if artifacts.object_uuid.duplicated().any() or artifacts.eq("").any().any():
            raise ValueError("The staining-artifact list repeats an object or leaves a field empty")
        if not set(artifacts.donor) <= set(tags) or artifacts.object_uuid.isin(roster.object_uuid).any():
            raise ValueError("The staining-artifact list names an unknown donor or a retired object")
    frames, inputs, limits, insets = [], {}, {}, {}
    geometry_edits, ring_audits, assignment_changes, core_closures = [], [], [], []
    for tag in tags:
        cells = pd.read_parquet(args.inventory / f"{tag}.parquet", columns=CELL_COLUMNS)
        objects = pd.read_parquet(args.objects / f"{tag}.parquet")
        retired = roster.loc[roster.donor.eq(tag), "object_uuid"]
        listed = artifacts.loc[artifacts.donor.eq(tag)].set_index("object_uuid")
        if not listed.index.isin(objects.index).all() or not listed.served_name.eq(
                objects.new_name.reindex(listed.index)).all():
            raise ValueError(f"{tag}: a staining artifact is not the served object its list names")
        inputs[tag] = dict(inventory_sha256=sha256(args.inventory / f"{tag}.parquet"),
                           objects_sha256=sha256(args.objects / f"{tag}.parquet"))
        reaches = members = crosses = None
        absorbed = {}
        if args.rule == "qc-endocrine":
            # Each object's own outline against the image edge: its served core outline before any reshaping.
            geometry_path = args.geometry / f"{tag}.parquet"
            geometry = pd.read_parquet(geometry_path, columns=["core_wkb"])
            if not set(objects.index) <= set(geometry.index):
                raise ValueError(f"{tag}: an object lacks its outline")
            visible, insets[tag], dx, dy = image_edge.fields(args.image_edge, tag)
            limits[tag] = image_edge.reach_limit(visible, dx, dy)
            shapes = shapely.from_wkb(geometry.loc[objects.index, "core_wkb"].to_numpy())
            reaches = pd.Series(image_edge.reaches_image_edge(shapes, limits[tag]), index=objects.index)
            shapely.prepare(insets[tag])
            crosses = pd.Series(~shapely.covers(insets[tag], shapes), index=objects.index)
            # The object's cells crossing the inset, by the current assignment. On the audit's field they and the
            # outlines crossing the inset are the audit's flags; a field cut to where the image holds valid data lies
            # inside the audit's and can only add to them.
            crossing = pd.read_parquet(args.image_edge / "cells" / f"{tag}.parquet", columns=["outside_visible_inset"])
            if not cells.index.isin(crossing.index).all():
                raise ValueError(f"{tag}: a cell lacks its image-edge test")
            crossed = set(cells.assigned_core_uuid[crossing.outside_visible_inset.reindex(cells.index).to_numpy(dtype=bool)].dropna())
            source_members = pd.Series(objects.index.isin(crossed), index=objects.index)
            corrected = image_edge.correction(args.image_edge, tag) is not None
            served_member = objects.corrected_edge_member_cell.astype(bool)
            served_cross = objects.corrected_outline_crosses_inset.astype(bool)
            if (served_member & ~source_members).any() or (not corrected and source_members.ne(served_member).any()):
                raise ValueError(f"{tag}: the edge audit's member-cell flag differs from the current cell assignment")
            if (served_cross & ~crosses).any() or (not corrected and crosses.ne(served_cross).any()):
                raise ValueError(f"{tag}: the edge audit's inset-crossing flag differs from the object outlines")

            outline_path = args.cell_outlines / f"{tag}.parquet"
            outline_manifest = json.loads((args.cell_outlines / "cell_outlines.json").read_text())
            certified_outlines = outline_manifest["donors"].get(tag)
            if (certified_outlines is None or certified_outlines.get("outlines_sha256") != sha256(outline_path)
                    or "selection" not in certified_outlines
                    or certified_outlines["selection"].get("geometry_sha256") != sha256(geometry_path)):
                raise ValueError(f"{tag}: pre-QC cell outlines are not bound to the served core geometry")
            cell_outlines = pd.read_parquet(outline_path).set_index("cell_uuid", verify_integrity=True)
            if not cell_outlines.index.isin(cells.index).all():
                raise ValueError(f"{tag}: pre-QC cell outlines include unknown inventory cells")
            physical = dict(zip(geometry.index, shapely.from_wkb(geometry.core_wkb.to_numpy())))
            original_areas = shapely.area(shapely.from_wkb(geometry.loc[objects.index, "core_wkb"].to_numpy())) * dx * dy
            if not (abs(original_areas - objects.core_area_um2.to_numpy(dtype=float))
                    <= 1e-10 * objects.core_area_um2.to_numpy(dtype=float)).all():
                raise ValueError(f"{tag}: object areas differ from their served core geometries")
            retired_ids = set(retired)
            artifact_ids = set(listed.index)
            edge_cut_ids = set(objects.index[reaches | source_members])
            fillable_ids = set(objects.index) - retired_ids - artifact_ids - edge_cut_ids
            tissue = image_edge.tissue(args.image_edge, tag)
            candidates = dict(physical)
            if reviewed:
                preview, projected, absorbed, parents, destinations = reviewed.donor(tag)
                if not (set(projected.index) | set(absorbed)) <= fillable_ids:
                    raise ValueError(f"{tag}: a reviewed edit touches a retired, artifact or edge-cut object")
                cells["assigned_core_uuid"], delta = reconcile_membership(
                    tag, cells, projected, absorbed, parents, destinations, labels)
                assignment_changes.extend(delta.to_dict("records"))
                additions = {}
                for uid, row in preview.loc[projected.index].iterrows():
                    candidate = shapely.from_wkb(row.core_wkb)
                    if (not candidate.is_valid or candidate.geom_type not in {"Polygon", "MultiPolygon"}
                            or candidate.is_empty or not shapely.covers(insets[tag], candidate)
                            or image_edge.reaches_image_edge([candidate], limits[tag])[0]
                            or abs(candidate.area * dx * dy - row.area_um2) > 1e-8
                            or abs(row.area_um2 - projected.at[uid, "proposed_area_um2"]) > 1e-8):
                        raise ValueError(f"{tag}/{uid}: invalid reviewed core geometry")
                    candidates[uid] = candidate
                    additions[uid] = candidate.difference(physical[uid])
            else:
                all_additions, _ = ring_additions_by_object(physical, tissue)
                reshaping = cell_outline_singles(cells, labels)
                additions = {uid: outline for uid, outline in all_additions.items()
                             if uid in fillable_ids - reshaping}
            # Owner, 2026-12-08: "Objects should not have holes in them"; 2026-12-09: "There is no such thing as a
            # zero-area object ... Fill these holes." Every object that keeps an outline of its own gets one without
            # rings: a ring of zero area is removed, a hole is filled also where a Tissue hole or a neighbouring
            # exclusion left it, and a bay whose mouth QuPath's 0.01-pixel grid closes is filled as the hole it becomes
            # there (object_geometry.close_core). An edge-cut object keeps its scientific outline (filled for display
            # only), and an object absorbed by a merge has no outline of its own.
            absorbed_ids = set(absorbed) if reviewed else set()
            cell_tree = shapely.STRtree(shapely.from_wkb(cell_outlines.cell_wkb.to_numpy()))
            # A Single whose outline holds other detections takes its one qualifying cell's outline (call_donor), so
            # its own outline is not kept and is not closed.
            takes_cell_outline = cell_outline_singles(cells, labels)
            closures = {}
            for uid in sorted(fillable_ids - absorbed_ids - takes_cell_outline):
                current = (candidates[uid] if reviewed else
                           physical[uid].union(additions[uid]) if uid in additions else physical[uid])
                closed, rings, bay_px = close_core(current)
                if closed is current:
                    continue
                if (image_edge.reaches_image_edge([closed], limits[tag])[0]
                        != image_edge.reaches_image_edge([current], limits[tag])[0]):
                    raise ValueError(f"{tag}/{uid}: closing the outline changes its image-edge reach")
                closures[uid] = closed.difference(current)
                candidates[uid] = closed
                additions[uid] = closed.difference(physical[uid])
                core_closures.append(dict(object_id=uid, donor=tag, rings_removed=rings, bay_area_um2=bay_px * dx * dy,
                                          added_area_um2=closures[uid].area * dx * dy))
            live_ids = sorted(set(candidates) - absorbed_ids - retired_ids)
            live_shapes = [candidates[uid] for uid in live_ids]
            live_tree = shapely.STRtree(live_shapes)
            for uid, added in closures.items():
                for i in live_tree.query(added, predicate="intersects"):
                    if live_ids[i] != uid and added.intersection(live_shapes[i]).area > 1e-8:
                        raise ValueError(f"{tag}/{uid}: a closed hole reaches the core of {live_ids[i]}")
            if reviewed and closures:
                # The reviewed memberships stand; a cell the closed area now holds at the pick share joins it.
                assigned = cells.assigned_core_uuid.dropna().astype(str).to_dict()
                moves, conflicts = reassociate_added_area(
                    dict(zip(live_ids, live_shapes)), {u: a for u, a in closures.items() if not a.is_empty},
                    cell_tree, cell_outlines.index.to_numpy(), assigned)
                if conflicts:
                    raise ValueError(f"{tag}: closed holes have ambiguous or previously assigned cell owners: "
                                     f"{list(conflicts.items())[:5]}")
                if moves:
                    move_series = pd.Series(moves, dtype="string")
                    cells.loc[move_series.index, "assigned_core_uuid"] = move_series
                    recorded = {row["cell_uuid"]: row for row in assignment_changes if row["donor"] == tag}
                    for cell, uid in sorted(moves.items()):
                        if cell in recorded:
                            recorded[cell]["final_core_uuid"] = uid
                        else:
                            assignment_changes.append(dict(donor=tag, cell_uuid=cell, previous_core_uuid=None,
                                                           final_core_uuid=uid))
            for uid, added in additions.items():
                candidate = candidates[uid] if reviewed or uid in closures else physical[uid].union(added)
                if not reviewed and (not candidate.is_valid or candidate.is_empty or candidate.area <= 0
                        or not candidate.envelope.equals(physical[uid].envelope)
                        or physical[uid].difference(candidate).area > 1e-8
                        or candidate.difference(physical[uid]).symmetric_difference(added).area > 1e-8
                        or image_edge.reaches_image_edge([candidate], limits[tag])[0] != reaches.at[uid]):
                    raise ValueError(f"{tag}/{uid}: interior-ring filling changed geometry outside its holes or edge reach")
                candidates[uid] = candidate
                objects.at[uid, "core_area_um2"] = candidate.area * dx * dy
                blob = candidate.wkb
                source = physical[uid].wkb
                geometry_edits.append(dict(
                    object_id=uid, donor=tag, source_core_sha256=hashlib.sha256(source).hexdigest(),
                    candidate_core_sha256=hashlib.sha256(blob).hexdigest(), source_core_wkb=source,
                    candidate_core_wkb=blob, added_wkb=added.wkb,
                    source_area_um2=physical[uid].area * dx * dy, candidate_area_um2=candidate.area * dx * dy,
                    added_area_um2=added.area * dx * dy))
            empty = shapely.GeometryCollection()
            for uid, original in physical.items():
                applied = additions.get(uid, empty)
                for part_number, part in enumerate(shapely.get_parts(original)):
                    for ring_number, ring in enumerate(part.interiors):
                        hole = shapely.Polygon(ring)
                        filled = hole.intersection(applied)
                        protected = hole.difference(filled)
                        disposition = ("acquisition_edge_preserved" if uid in edge_cut_ids else
                                       "retired_or_staining_artifact" if uid in retired_ids | artifact_ids else
                                       "single_cell_outline" if uid in takes_cell_outline else
                                       "partially_filled" if not filled.is_empty and not protected.is_empty else
                                       "filled" if not filled.is_empty else "protected")
                        ring_audits.append(dict(
                            object_id=uid, donor=tag, part_number=part_number, ring_number=ring_number,
                            disposition=disposition, hole_wkb=hole.wkb, filled_wkb=filled.wkb,
                            protected_wkb=protected.wkb, hole_area_um2=hole.area * dx * dy,
                            filled_area_um2=filled.area * dx * dy, protected_area_um2=protected.area * dx * dy))
            if not reviewed:
                assigned = cells.assigned_core_uuid.dropna().astype(str).to_dict()
                moves, conflicts = reassociate_added_area(
                    candidates, additions, cell_tree, cell_outlines.index.to_numpy(), assigned)
                if conflicts:
                    raise ValueError(f"{tag}: ring fills have ambiguous or previously assigned cell owners: "
                                     f"{list(conflicts.items())[:5]}")
                if moves:
                    move_series = pd.Series(moves, dtype="string")
                    cells.loc[move_series.index, "assigned_core_uuid"] = move_series
                    assignment_changes.extend(dict(donor=tag, cell_uuid=cell, previous_core_uuid=None, final_core_uuid=uid)
                                              for cell, uid in sorted(moves.items()))
            final_crossed = set(cells.assigned_core_uuid[
                crossing.outside_visible_inset.reindex(cells.index).to_numpy(dtype=bool)].dropna())
            members = pd.Series(objects.index.isin(final_crossed), index=objects.index)
            newly_edge_cut_fills = set(additions) & set(objects.index[reaches | members]) - edge_cut_ids
            if newly_edge_cut_fills:
                raise ValueError(f"{tag}: ring-fill reassociation makes a candidate core acquisition-edge cut: "
                                 f"{sorted(newly_edge_cut_fills)[:5]}")
            inputs[tag].update(geometry_sha256=sha256(geometry_path),
                               cell_outlines_sha256=sha256(outline_path),
                               cell_outline_selection=certified_outlines["selection"],
                               tissue_sha256=sha256(args.image_edge / "qupath-layers" / f"{tag}.geojson"),
                               image_field_sha256=sha256(args.image_edge / "fields" / f"{tag}.geojson"),
                               image_field_calibration_sha256=sha256(args.image_edge / "fields" / f"{tag}.json"),
                               image_edge_cells_sha256=sha256(args.image_edge / "cells" / f"{tag}.parquet"),
                               image_field_corrected=corrected,
                               edge_member_cell_added=int((members & ~served_member).sum()),
                               outline_crosses_inset_added=int((crosses & ~served_cross).sum()))
        frames.append(call_donor(tag, cells, objects, retired, labels, args.rule, reaches, members, crosses,
                                 artifacts=listed.index, absorbed=absorbed))
        if args.rule == "qc-endocrine":
            reshaped = set(frames[-1].loc[frames[-1].outline.eq("single_cell"), "object_id"])
            closed_here = {row["object_id"] for row in core_closures if row["donor"] == tag}
            if reshaped & closed_here:
                raise ValueError(f"{tag}: a Single given its cell's outline had its own outline closed")
    calls = pd.concat(frames, ignore_index=True)
    if calls.object_id.duplicated().any():
        raise ValueError("Object UUID repeated across donors")
    cores = single_cell_cores(calls, args.cell_outlines) if args.rule == "qc-endocrine" else pd.DataFrame(columns=CORE_COLUMNS)
    for tag, rows in cores.groupby("donor"):
        # A counted Single's cell lies inside the 5 µm inset, or it would have cut its object (the cell rule); its
        # exported whole-cell outline must lie inside the stored inset too.
        if not shapely.covers(insets[tag], shapely.from_wkb(rows.core_wkb.to_numpy())).all():
            raise ValueError(f"{tag}: a Single's cell outline crosses the 5 µm inset")
        # A Single's outline is its cell's segmentation, which is not changed: it must already have no hole.
        outlines = shapely.from_wkb(rows.core_wkb.to_numpy())
        holed = [uid for uid, outline in zip(rows.object_id, outlines) if interior_rings(outline) or interior_rings(
            shapely.set_precision(outline, DISPLAY_GRID_PX, mode="valid_output"))]
        if holed:
            raise ValueError(f"{tag}: a Single's cell outline has a hole: {holed[:5]}")
    retained = set(calls.loc[calls.final_class.notna(), "object_id"])
    geometry_edits = [row for row in geometry_edits if row["object_id"] in retained]
    assignment_changes = [row for row in assignment_changes if row["final_core_uuid"] in retained
                          or (reviewed and pd.isna(row["final_core_uuid"]))]
    args.out.mkdir(parents=True, exist_ok=True)
    geometry_edits = pd.DataFrame(geometry_edits, columns=GEOMETRY_EDIT_COLUMNS)
    ring_audits = pd.DataFrame(ring_audits, columns=RING_AUDIT_COLUMNS)
    assignment_changes = pd.DataFrame(assignment_changes, columns=ASSIGNMENT_COLUMNS)
    ring_summary = dict(
        rings=len(ring_audits), cores_filled=len(geometry_edits),
        rings_with_filled_area=int(ring_audits.filled_area_um2.gt(0).sum()),
        rings_with_protected_area=int(ring_audits.protected_area_um2.gt(0).sum()),
        acquisition_edge_rings_preserved=int(ring_audits.disposition.eq("acquisition_edge_preserved").sum()),
        filled_area_um2=float(ring_audits.filled_area_um2.sum()),
        protected_area_um2=float(ring_audits.protected_area_um2.sum()),
        reassociated_cells=len(assignment_changes))
    retained_closures = [row for row in core_closures if row["object_id"] in retained]
    closure_summary = dict(
        objects=len(retained_closures), rings_removed=int(sum(r["rings_removed"] for r in retained_closures)),
        added_area_um2=float(sum(r["added_area_um2"] for r in retained_closures)),
        bay_area_um2=float(sum(r["bay_area_um2"] for r in retained_closures)), by_object=retained_closures)
    calls.to_parquet(args.out / "object_calls.parquet", index=False, compression="zstd")
    cores.to_parquet(args.out / "single_cell_cores.parquet", index=False, compression="zstd")
    geometry_edits.to_parquet(args.out / "core_geometry_edits.parquet", index=False, compression="zstd")
    ring_audits.to_parquet(args.out / "core_ring_audit.parquet", index=False, compression="zstd")
    assignment_changes.to_parquet(args.out / "cell_assignment_changes.parquet", index=False, compression="zstd")
    changes = calls.loc[calls.class_changed | calls.disposition.ne(CLASSIFIED) | calls.outline.eq("single_cell")
                        | calls.core_complete.ne(calls.served_core_complete)
                        | calls.edge_member_cell.ne(calls.served_edge_member_cell)
                        | calls.outline_crosses_inset.ne(calls.served_outline_crosses_inset)]
    changes.to_csv(args.out / "object_call_changes.csv", index=False)
    receipt = dict(
        rule=args.rule, rule_text=classify_object.__doc__.strip() if args.rule == "qc-endocrine" else "served classes kept",
        edge_rule_text=image_edge.__doc__.strip() if args.rule == "qc-endocrine" else "served core completeness kept",
        endocrine_labels=labels, roster_sha256=sha256(args.roster), vocabulary_sha256=sha256(args.vocabulary),
        staining_artifacts_sha256=sha256(args.staining_artifacts) if args.staining_artifacts else None,
        staining_artifacts=artifacts[["donor", "object_uuid", "served_name"]].to_dict("records"),
        cell_outlines_sha256=sha256(args.cell_outlines / "cell_outlines.json") if args.cell_outlines else None,
        **({"reviewed_geometry_sha256": reviewed.sha256} if reviewed else {}),
        inputs=inputs, totals=summarize(calls), core_ring_fills=ring_summary, core_closures=closure_summary,
        by_donor={tag: summarize(group) for tag, group in calls.groupby("donor")},
        outputs={name: sha256(args.out / name)
                 for name in ["object_calls.parquet", "single_cell_cores.parquet", "core_geometry_edits.parquet",
                              "core_ring_audit.parquet", "cell_assignment_changes.parquet", "object_call_changes.csv"]})
    (args.out / "object_calls.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(receipt["totals"], indent=1))


if __name__ == "__main__":
    main()
