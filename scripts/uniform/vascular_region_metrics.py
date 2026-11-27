"""Measure exploratory CD34 masks within frozen core/peri geometry and at analyzed cell centroids."""
import argparse
import gzip
import json
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import tifffile

from vascular_comparison import fill


def local_geometry(geom, origin):
    polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    return {'type': 'MultiPolygon', 'coordinates': [[np.asarray(ring) - origin for ring in poly] for poly in polys]}


def measure(root, vascular, out, donor):
    tag = donor.image
    with gzip.open(root / 'gson' / f'{int(donor.donor):04d}.geojson.gz', 'rt') as f:
        features = json.load(f)['features']
    cores, unions = {}, {}
    for f in features:
        props = f['properties']
        cls = props['classification']['name']
        if cls == 'Islet':
            cores[props['name']] = f['geometry']
        if cls == 'IsletExpanded':
            unions[props['name'].removesuffix('_exp20um')] = f['geometry']
    if cores.keys() != unions.keys():
        raise ValueError(f'{tag}: missing core or expanded geometry')
    del features
    combined = tifffile.imread(vascular / (tag + '.tif'))
    binary = (combined >> 1).astype(np.uint8)
    _, components = cv2.connectedComponents(binary, connectivity=8)
    pitch = np.array([donor.pixel_width_um, donor.pixel_height_um])
    # Native mask coordinates use the registered OME grid. Use the assembly calibration for its saved centroids.
    from assemble_uniform import PX
    cells = pd.read_parquet(root / 'cell_types' / f'{int(donor.donor)}.parquet',
                            columns=['object_id','x_um','y_um'])
    coords = np.rint(cells[['x_um','y_um']].to_numpy() / PX).astype(int)
    assert np.allclose(pitch[0], pitch[1]) and np.all((coords >= 0) & (coords < combined.shape[::-1]))
    distance = cv2.distanceTransform(1-binary, cv2.DIST_L2, cv2.DIST_MASK_PRECISE)
    cells['distance_to_cd34_candidate_um'] = distance[coords[:, 1], coords[:, 0]] * pitch[0]
    cells[['object_id','distance_to_cd34_candidate_um']].to_parquet(out / f'{tag}.parquet', index=False)
    records = []
    for name, g in cores.items():
        u = unions[name]
        poly = u['coordinates'] if u['type'] == 'MultiPolygon' else [u['coordinates']]
        corners = np.concatenate([p[0] for p in poly])
        x0, y0 = np.maximum(np.floor(corners.min(axis=0)).astype(int)-1, 0)
        x1, y1 = np.minimum(np.ceil(corners.max(axis=0)).astype(int)+2, combined.shape[::-1])
        sl = np.s_[y0:y1, x0:x1]
        core = np.zeros((y1-y0, x1-x0), np.uint8)
        union = core.copy()
        fill(core, local_geometry(g, [x0,y0]))
        fill(union, local_geometry(u, [x0,y0]))
        union |= core
        for region, mask in [('islet_core', core), ('islet_band', union & (1-core)), ('islet_union', union)]:
            area = mask.sum() * pitch.prod()
            code = combined[sl][mask != 0]
            overlap = np.bincount(code, minlength=4) * pitch.prod()
            ids = np.unique(components[sl][(mask != 0) & (binary[sl] != 0)])
            cd34 = overlap[2]+overlap[3]
            records.append(dict(case_id=int(donor.donor), islet_key=name, type=region, region_um2=area,
                                cd31_only_um2=overlap[1], cd34_only_um2=overlap[2], shared_um2=overlap[3],
                                cd34_candidate_um2=cd34, cd34_candidate_count=len(ids),
                                cd34_candidate_density=cd34/area if area else np.nan))
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('root','vascular','out'):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    cv2.setNumThreads(4)
    rows = []
    for d in pd.read_csv(a.vascular / 'vascular_comparison.csv').itertuples():
        rows.extend(measure(a.root, a.vascular, a.out, d))
        print(d.image, flush=True)
    pd.DataFrame(rows).to_csv(a.out / 'vascular_region_metrics.csv', index=False)


if __name__ == '__main__':
    main()
