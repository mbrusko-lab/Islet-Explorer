"""Export the whole-cell outlines of the cells that give an endocrine object its class.

A Single holds exactly one cell, and an object that the object call makes a Single takes the outline of its one
QC-passing endocrine intra cell (owner, 2026-12-07; endocrine_object_call.py). Cell outlines exist only in the QuPath
project. This step reads the served generation's certified project (output/v33_recompute_20261204/qupath/
owner-working-project) without saving it: each donor's hierarchy must match its certificate before and after the
read. For every donor it writes the level-0 pixel outline of each intra cell (assigned to an endocrine object) that
passes cell QC and carries one of the four endocrine identities:

  RUN/cell_outlines/<donor>.parquet   cell_uuid, cell_wkb, area_px
  RUN/cell_outlines/cell_outlines.json  inputs, counts and output hashes

Usage: cell_outlines.py --inventory DIR --vocabulary FILE [--workers N]. Environment: the generation's variables
(roots.py) and V33_QUPATH. Run with the typing Python.
"""
import argparse
import concurrent.futures
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd
import shapely

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import roots  # noqa: E402
from qupath_step import qupath  # noqa: E402

SERVED = roots.OUTPUT / "v33_recompute_20261204/qupath"
PROJECT = SERVED / "owner-working-project"
OUT = roots.RUN / "cell_outlines"
CELL_COLUMNS = ["assigned_core_uuid", "qc_typing_eligible", "phenotype"]


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def endocrine_labels(vocabulary):
    labels = [label for label, broad in vocabulary["terminal_to_broad"].items() if broad == "Endocrine"]
    if len(set(labels)) != 4:
        raise ValueError(f"Expected the four endocrine identities, found {labels}")
    return labels


def qualifying(cells, labels):
    """Intra cells that pass cell QC and carry an endocrine identity: the cells that set an object's class."""
    passed = cells.qc_typing_eligible.astype("boolean").fillna(False).astype(bool)
    return cells.index[cells.assigned_core_uuid.notna() & passed & cells.phenotype.isin(labels)]


def export(task):
    tag, inventory, labels, entry, certified = task
    hierarchy = PROJECT / "data" / str(entry) / "data.qpdata"
    if digest(hierarchy) != certified:
        raise RuntimeError(f"{tag}: the served project's hierarchy differs from its certificate")
    cells = pd.read_parquet(inventory / f"{tag}.parquet", columns=CELL_COLUMNS)
    wanted = sorted(qualifying(cells, labels))
    listed = OUT / "lists" / f"{tag}.tsv.gz"
    pd.DataFrame({"cell_uuid": wanted}).to_csv(listed, index=False, sep="\t")
    raw = OUT / "raw" / f"{tag}.tsv.gz"
    if not raw.exists():
        qupath("export_cell_outlines.groovy", tag, [PROJECT, tag, listed, raw], raw)
    if digest(hierarchy) != certified:
        raise RuntimeError(f"{tag}: the served project's hierarchy changed while it was read")
    table = pd.read_csv(raw, sep="\t", dtype={"cell_uuid": str, "cell_wkb_hex": str})
    if not table.cell_uuid.is_unique or sorted(table.cell_uuid) != wanted:
        raise RuntimeError(f"{tag}: the exported cells differ from the listed cells")
    shapes = shapely.from_wkb(table.cell_wkb_hex.map(bytes.fromhex).to_numpy())
    if not (shapely.is_valid(shapes).all() and (shapely.area(shapes) > 0).all()):
        raise RuntimeError(f"{tag}: an exported outline is invalid or empty")
    if not (abs(shapely.area(shapes) - table.area_px.to_numpy()) <= 1e-6 * table.area_px.to_numpy()).all():
        raise RuntimeError(f"{tag}: an exported area differs from its outline")
    out = pd.DataFrame({"cell_uuid": table.cell_uuid, "cell_wkb": shapely.to_wkb(shapes),
                        "area_px": table.area_px.astype(float)}).sort_values("cell_uuid", ignore_index=True)
    out.to_parquet(OUT / f"{tag}.parquet", index=False, compression="zstd")
    return tag, dict(cells=len(out), inventory_sha256=digest(inventory / f"{tag}.parquet"), hierarchy_sha256=certified,
                     list_sha256=digest(listed), raw_sha256=digest(raw), outlines_sha256=digest(OUT / f"{tag}.parquet"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inventory", type=Path, required=True, help="typing inventory directory, one parquet per donor")
    parser.add_argument("--vocabulary", type=Path, required=True, help="app/shiny_app/config/v33_cell_labels.json")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    labels = endocrine_labels(json.loads(args.vocabulary.read_text()))
    acquisitions = json.loads((SERVED / "inputs/native-acquisitions.json").read_text())
    certificate = {row["donor"]: row["hierarchy_sha256"] for row in json.loads((SERVED / "verified.json").read_text())["donors"]}
    tags = sorted(p.stem for p in args.inventory.glob("*.parquet"))
    if not tags or set(tags) != set(acquisitions) or set(tags) != set(certificate):
        raise ValueError("The inventory, the project and its certificate hold different donors")
    for folder in ("lists", "raw"):
        (OUT / folder).mkdir(parents=True, exist_ok=True)
    (roots.RUN / "qupath/logs").mkdir(parents=True, exist_ok=True)
    tasks = [(tag, args.inventory, labels, acquisitions[tag]["entry_id"], certificate[tag]) for tag in tags]
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        donors = dict(pool.map(export, tasks))
    receipt = dict(source_project=str(PROJECT), certificate_sha256=digest(SERVED / "verified.json"),
                   vocabulary_sha256=digest(args.vocabulary), endocrine_labels=labels,
                   cells=sum(row["cells"] for row in donors.values()), donors=donors,
                   code_sha256={name: digest(HERE / name) for name in ("cell_outlines.py", "export_cell_outlines.groovy")})
    (OUT / "cell_outlines.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("Exported", receipt["cells"], "cell outlines from", len(donors), "donors", flush=True)


if __name__ == "__main__":
    main()
