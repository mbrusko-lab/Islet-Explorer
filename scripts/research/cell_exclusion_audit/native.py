"""Re-rasterize all native outlines, preserving the producer's overlap order and ID."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import ijson
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / 'output/cell_exclusion_audit_20261202'
RAW = Path('/data/panc_CODEX/Islet-Explorer/data/development/uniform-20donor-20261029-v19-qc-work')
DEV = REPO / 'data/development'
PROJECT = DEV / 'qupath-review-v33-native/project.qpproj'
sys.path.insert(0, str(REPO / 'scripts/uniform/typing'))
from redsea_cells import rasterize, geometry_qc
from codex_typing import GEOMETRY_QC

AUDITED_QC = {**GEOMETRY_QC, "min_cell_area_um2": 20.0, "missing_geometry_policy": "exclude"}


def run(entry):
    tag = entry['imageName']
    meta = entry['serverBuilder']['metadata']
    file = RAW / 'cell_geojson' / (tag + '.geojson')
    with file.open('rb') as src:
        first = src.read(1)
        src.seek(0)
        iterator = ijson.items(src, 'features.item' if first == b'{' else 'item', use_float=True)
        cell, nuc, ids, present = rasterize(iterator, (meta['height'], meta['width']))
    n = len(ids)
    # Chunk bincount to avoid a second whole-slide int64 copy.
    def sizes(raster):
        counts = np.zeros(n + 1, dtype='int64')
        for block in np.array_split(raster, 16):
            counts += np.bincount(block.ravel(), minlength=n + 1)
        return counts[1:]
    cp, npix = sizes(cell), sizes(nuc)
    del cell, nuc
    columns = ['Object ID', 'Centroid X µm', 'Centroid Y µm', 'Cell: Area µm^2', 'Cell: Solidity']
    measurements = pd.read_parquet(RAW / 'cells' / (tag + '.parquet'), columns=columns)
    replay, _ = geometry_qc(ids, present, measurements, cp, npix, cfg=AUDITED_QC)
    replay['has_native_nucleus'] = present
    replay.to_parquet(OUT / 'replay' / (tag + '.parquet'),index=False)
    print(tag, n, flush=True)


if __name__ == '__main__':
    (OUT/'replay').mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(run, json.loads(PROJECT.read_text())['images']))
