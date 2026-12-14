"""Build final donor-level app inputs using the registered v33 object and assay producer."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import os
import sys
import time

import roots
ROOT = roots.RUN
PROJECT = roots.DATA_CHECKOUT
BASE = roots.KI67 / "deployment"
SCI = ROOT / "scientific"
STAGE = ROOT / "analysis-source"
SHARDS = ROOT / "source-shards"
ADAPTER = ROOT / "app-producer"
sys.path.insert(0, str(roots.CODE / "ki67_deployment"))
import pandas as pd
import pyarrow as pa
import assemble_pubapp_sources as producer
import object_calls
from build_scientific_inputs import digest
from finalize_cell_annotations import COLS, enrich


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".next.json")
    temp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
    temp.replace(path)


def read(path):
    return json.loads(path.read_bytes())


def link_dir(target, source):
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        target.symlink_to(source.resolve(), target_is_directory=True)
    assert target.samefile(source)


def wait_file(path, timeout=43200):
    deadline = time.monotonic() + timeout
    while not path.is_file():
        if time.monotonic() >= deadline:
            raise TimeoutError(str(path))
        time.sleep(4)


def science_path(tag, kind):
    return SCI / kind / (tag + ".parquet")


def verified_geometry(tag):
    spec = read(ROOT / "component_counts" / (tag + ".json"))
    return all(spec[key] == digest(path) for key, path in {
        "source_geometry_sha256": science_path(tag, "geometry"),
        "components_sha256": ROOT / "component_counts" / (tag + ".parquet"),
        "gson_sha256": STAGE / "gson" / (tag.split("_")[-1] + ".geojson.gz"),
    }.items())


def annotations(tag):
    case = str(int(tag.split("_")[-1]))
    inv = pd.read_parquet(science_path(tag, "inventory"), columns=[
        "phenotype", "public_broad_class", "edge_adjusted_physical_eligible", *COLS])
    reference = inv.loc[inv.edge_adjusted_physical_eligible].copy()
    if not object_calls.served():
        # The cells of objects cut by the acquisition edge, which the app shows with served objects only
        # (assemble_pubapp_sources.reparent_edge_zone); verify_source_closure.py rebuilds these fields independently.
        shown = pd.read_parquet(SHARDS / "edge_cut" / (tag + ".parquet")).set_index("cell_uuid")
        assert list(shown.columns) == producer.SHOWN and shown.index.is_unique and shown.index.isin(reference.index).all(), tag
        for column in producer.SHOWN:
            reference[column] = reference[column].astype("string")
            reference.loc[shown.index, column] = shown[column]
    path = STAGE / "cell_types" / (case + ".parquet")
    frame = pd.read_parquet(path).set_index("object_id")
    producer.save(enrich(frame, reference).rename_axis("object_id").reset_index(), path, False)
    cells = sorted((STAGE / "cells").glob(case + "_*.csv"))
    for path in [STAGE / "donors" / (case + ".csv"), *cells]:
        frame = pd.read_csv(path, low_memory=False)
        producer.atomic_csv(enrich(frame, reference), path)
    return {"physical": len(reference), "object_csvs": len(cells)}


def build_donor(tag):
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    producer.OUT = ADAPTER
    producer.anatomy_path = science_path
    producer.valid_components = verified_geometry
    evidence_path = SHARDS / "verified" / (tag + ".json")
    donor_receipt = SCI / "receipts" / (tag + ".json")
    geometry_receipt = ROOT / "component_counts" / (tag + ".json")
    bindings = {str(p): digest(p) for p in [
        donor_receipt, geometry_receipt, ROOT / "typing/READY.json",
        BASE / "assays" / (tag + ".parquet"), BASE / "assays" / (tag + ".scales.csv"),
        Path(producer.__file__), Path(__file__),
    ]}
    for kind in ("objects", "inventory", "geometry", "memberships", "structure_coverage", "spatial_cells"):
        path = science_path(tag, kind)
        bindings[str(path)] = digest(path)
    if evidence_path.is_file() and read(evidence_path)["inputs"] == bindings and (SHARDS / (tag + ".h5ad")).is_file():
        return tag
    labels, frequencies = FREQUENCIES
    producer.donor_source(tag, SCI, STAGE, SHARDS, labels, frequencies, METADATA)
    checks = annotations(tag)
    dump(evidence_path, {"donor": tag, "inputs": bindings, **checks,
                         "h5ad_sha256": digest(SHARDS / (tag + ".h5ad")),
                         "features_sha256": digest(SHARDS / "features" / (tag + ".parquet"))})
    return tag


def run():
    global FREQUENCIES, METADATA
    started = time.monotonic()
    assert digest(BASE / "data-v33-ki67-384d2c5553bc/manifest.json") == read(ROOT / "recompute_input.json")["baseline_sha256"]["data"]
    for name, upstream in {"assays": BASE / "assays", "component_counts": ROOT / "component_counts"}.items():
        (ROOT / "component_counts").mkdir(exist_ok=True)
        link_dir(ADAPTER / name, upstream)
    STAGE.mkdir(parents=True, exist_ok=True)
    link_dir(STAGE / "images", BASE / "analysis-source/images")
    producer.setup_folder(STAGE)
    SHARDS.mkdir(exist_ok=True)
    METADATA = producer.get_donor_meta()
    # All physical cells, identities and eligibility are retained under the twelve object retirements.
    # Recheck the cohort reference frequencies independently against final inventory in the compiler.
    # The run's scientific inventory: its edge-adjusted eligibilities are those of the run's image edge.
    FREQUENCIES = producer.prepare_cohort(SCI)
    labels, frequencies = FREQUENCIES
    dump(SHARDS / "reference_frequencies.json", {"labels": labels, "frequencies": frequencies})
    wait_file(ROOT / "typing/READY.json")
    ready = read(ROOT / "typing/READY.json")
    tags = sorted(ready["donors"])
    assert len(tags) == 20
    pending = set(tags)
    running = {}
    with ProcessPoolExecutor(8) as pool:
        while pending or running:
            for tag in sorted(pending.copy()):
                if len(running) >= 8:
                    break
                if not all(p.is_file() for p in [SCI / "receipts" / (tag + ".json"), ROOT / "component_counts" / (tag + ".json"),
                            science_path(tag, "spatial_cells"), science_path(tag, "structure_coverage")]):
                    continue
                running[pool.submit(build_donor, tag)] = tag
                pending.remove(tag)
            for job in list(running):
                if job.done():
                    tag = running.pop(job)
                    print("Donor source verified", job.result(), time.monotonic() - started, flush=True)
            if pending or running:
                time.sleep(2)
    dump(SHARDS / "all_donors.json", {"donors": tags, "typing_ready_sha256": digest(ROOT / "typing/READY.json"),
                                      "donor_receipts": {t: digest(SHARDS / "verified" / (t + ".json")) for t in tags}})


if __name__ == "__main__":
    run()
