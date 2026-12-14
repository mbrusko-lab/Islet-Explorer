"""Benchmark donor parallelism on the eight donors in the signed exclusion roster."""
import concurrent.futures
import csv
import hashlib
import json
import multiprocessing
import os
import resource
import sys
import tempfile
import threading
import time
from pathlib import Path
from statistics import median

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS", "ARROW_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd
import psutil
import pyarrow
import shapely
from shapely.geometry import shape

import roots
HERE = roots.RUN / "preflight"
DEPLOYMENT = roots.KI67 / "deployment"
SCIENCE = DEPLOYMENT / "scientific"
EDGE = roots.EDGE_AUDIT  # the benchmark measured the audit's fields; the spatial delta reads the run's (image_edges)
ROSTER = DEPLOYMENT / "analysis-source/macrophage_intra_reportability.csv"
REFERENCE_PITCH = 0.3774  # The producers store centroids as pixel coordinates multiplied by this factor.


def digest_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def canonical_digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def paths(donor):
    return {
        "geometry": SCIENCE / "geometry" / f"{donor}.parquet",
        "cells": SCIENCE / "spatial_cells" / f"{donor}.parquet",
        "members": SCIENCE / "memberships" / f"{donor}.parquet",
        "coverage": EDGE / "qupath-layers" / f"{donor}.geojson",
        "calibration": EDGE / "fields" / f"{donor}.json",
    }


def donor_run(task):
    donor, removed = task
    pyarrow.set_cpu_count(1)
    pyarrow.set_io_thread_count(1)
    begin = time.perf_counter()
    initial_cpu = time.process_time()
    source = paths(donor)
    geometry = pd.read_parquet(source["geometry"], columns=["new_class", "new_name", "core_wkb"], use_threads=False)
    cells = pd.read_parquet(source["cells"], columns=["x_um", "y_um", "assigned_core_uuid",
                                                      "edge_adjusted_physical_eligible"], use_threads=False)
    members = pd.read_parquet(source["members"], columns=["cell_uuid", "endocrine_object_uuid", "region"],
                              use_threads=False)
    cal = json.loads(source["calibration"].read_text())
    pitch = cal["x_um_per_pixel"]
    assert abs(pitch - cal["y_um_per_pixel"]) < 1e-12
    features = json.loads(source["coverage"].read_text())["features"]
    tissue, = (shape(f["geometry"]) for f in features if f["properties"]["name"] == "Tissue")
    read_done = time.perf_counter()
    rss_after_read = psutil.Process().memory_info().rss / 2**20
    owners = geometry.loc[geometry.new_class.isin(["Islet", "EndocrineCluster"])]
    assert set(removed) <= set(owners.index)
    surviving = owners.drop(index=removed)
    cores = shapely.from_wkb(surviving.core_wkb.to_numpy())
    core_tree = shapely.STRtree(cores)
    dead = shapely.from_wkb(owners.loc[removed].core_wkb.to_numpy())
    neighbor_rows = np.unique(core_tree.query(dead, predicate="dwithin", distance=20 / pitch)[1])
    point_tree = shapely.STRtree(shapely.points(cells[["x_um", "y_um"]].to_numpy() / REFERENCE_PITCH))
    has_owner = cells.assigned_core_uuid.isin(surviving.index).to_numpy()
    eligible = cells.edge_adjusted_physical_eligible.to_numpy(dtype=bool)
    index_done = time.perf_counter()
    rss_after_index = psutil.Process().memory_info().rss / 2**20
    results = []
    for idx in neighbor_rows:
        uuid = surviving.index[idx]
        expanded = cores[idx].buffer(20 / pitch)
        obstacles = cores[core_tree.query(expanded, predicate="intersects")]
        peri = expanded.difference(shapely.union_all(obstacles)).intersection(tissue)
        rows = point_tree.query(peri, predicate="covers")
        rows = rows[~has_owner[rows]]
        found = set(cells.index[rows])
        signed = set(members.loc[members.endocrine_object_uuid.eq(uuid) & members.region.eq("peri"), "cell_uuid"])
        gained, lost = found - signed, signed - found
        results.append({
            "uuid": uuid, "name": surviving.at[uuid, "new_name"],
            "new_peri_shape_sha256": hashlib.sha256(shapely.normalize(peri).wkb).hexdigest(),
            "member_sha256": canonical_digest(sorted(found)),
            "eligible_member_sha256": canonical_digest(sorted(cells.index[rows[eligible[rows]]])),
            "gained": sorted(gained), "gained_eligible": sorted(x for x in gained if cells.at[x, "edge_adjusted_physical_eligible"]),
            "lost": sorted(lost),
        })
    end = time.perf_counter()
    scientific = {"donor": donor, "retired": sorted(removed), "cells_read": len(cells), "owners_before": len(owners),
                  "retained_neighbors": results}
    return scientific, {"read_parse_s": read_done - begin, "index_s": index_done - read_done,
                        "intersections_memberships_s": end - index_done, "cpu_s": time.process_time() - initial_cpu,
                        "phase_end_rss_mib": {"read_parse": rss_after_read, "index": rss_after_index,
                                              "intersections_memberships": psutil.Process().memory_info().rss / 2**20},
                        "worker_lifetime_peak_rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}


def benchmark(workers, tasks):
    parent = psutil.Process()
    peak_pss, samples = 0, 0
    done = threading.Event()

    def sample():
        nonlocal peak_pss, samples
        while not done.is_set():
            total = 0
            for proc in [parent, *parent.children(recursive=True)]:
                try:
                    total += proc.memory_full_info().pss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue
            peak_pss = max(peak_pss, total)
            samples += 1
            done.wait(0.1)

    start = time.perf_counter()
    # Start workers before adding the sampling thread. Each pool starts from the same parent.
    with concurrent.futures.ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
        jobs = [pool.submit(donor_run, t) for t in tasks]
        thread = threading.Thread(target=sample)
        thread.start()
        try:
            results = [f.result() for f in jobs]
        finally:
            done.set()
            thread.join()
    wall = time.perf_counter() - start
    data = [r[0] for r in results]
    return data, {"workers": workers, "wall_s": wall, "peak_process_tree_pss_mib": round(peak_pss / 2**20, 1),
                  "memory_samples": samples, "result_sha256": canonical_digest(data),
                  "donor_resource_use": {item["donor"]: perf for item, perf in results}}


def main():
    selected = {}
    with ROSTER.open() as stream:
        for row in csv.DictReader(stream):
            if row["qc_measured_intra_macrophage_ratio"] == "1.0":
                selected.setdefault(row["donor"], []).append(row["object_uuid"])
    assert len(selected) == 8 and sum(map(len, selected.values())) == 12
    tasks = sorted(selected.items(), key=lambda t: -paths(t[0])["cells"].stat().st_size)
    manifest = {tag: {role: {"path": str(p), "sha256": digest_file(p)} for role, p in paths(tag).items()}
                for tag, _ in tasks}
    evidence, runs = None, []
    for workers in (1, 2, 4, 6, 8, 4, 8, 2, 1, 6, 6, 1, 8, 4, 2):
        actual, run = benchmark(workers, tasks)
        if evidence is None:
            evidence = actual
        assert actual == evidence, "Geometry or cell membership depends on concurrency"
        runs.append(run)
        print(f"{workers} workers: {run['wall_s']:.2f} s, {run['peak_process_tree_pss_mib']} MiB PSS", flush=True)
    neighbor_results = [r for donor in evidence for r in donor["retained_neighbors"]]
    counts = {"affected_neighbor_objects": len(neighbor_results), "new_peri_memberships": sum(len(r["gained"]) for r in neighbor_results),
              "new_eligible_peri_memberships": sum(len(r["gained_eligible"]) for r in neighbor_results),
              "lost_neighbor_memberships": sum(len(r["lost"]) for r in neighbor_results)}
    assert list(counts.values()) == [7, 5, 3, 0], counts
    wall = {n: median(t["wall_s"] for t in runs if t["workers"] == n) for n in (1, 2, 4, 6, 8)}
    report = {"benchmark_scope": "Read signed donor tables, build spatial indexes for all centers, reconstruct surviving peri neighbors of the approved exclusions from tissue and surviving outlines, and compare their memberships and eligibility against the pre-exclusion ledger.",
              "cache_conditions": "Whole-file source hashes are computed before timings. Repeats share OS page cache. Timings include worker creation and a PSS sampler; no cold-storage, QuPath JVM, GPU, or graph benchmark.",
              "script_sha256": digest_file(Path(__file__)), "python": sys.executable,
              "versions": {"shapely": shapely.__version__, "pyarrow": pyarrow.__version__, "numpy": np.__version__, "pandas": pd.__version__},
              "internal_threads_per_worker": 1, "roster_sha256": digest_file(ROSTER), "source_manifest": manifest,
              "source_manifest_sha256": canonical_digest(manifest), "counts": counts, "donor_results": evidence,
              "trials": runs, "median_wall_s": wall, "fastest_tested_workers": min(wall, key=wall.get),
              "result_sha256": canonical_digest(evidence)}
    # Publish only complete receipts, on the same filesystem.
    with tempfile.NamedTemporaryFile(mode="w", dir=HERE, delete=False) as receipt:
        json.dump(report, receipt, indent=2)
        receipt.write("\n")
    Path(receipt.name).replace(HERE / "geometry-benchmark.json")
    print(json.dumps({"counts": counts, "median_wall_s": wall, "workers": report["fastest_tested_workers"]}))


if __name__ == "__main__":
    main()
