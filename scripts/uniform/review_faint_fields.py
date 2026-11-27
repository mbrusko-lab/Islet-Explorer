"""Sample native-resolution fields for annotation, saving raw images separately from segmentation evidence."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from xml.etree import ElementTree

import cv2
import numpy as np
from PIL import Image, ImageDraw
import tifffile

import redraw_tissue
from vascular_comparison import raster

MARKERS = {'Tissue': ('DAPI', 'ColIV', 'VIM'), 'endocrine': ('INS', 'GCG', 'CHGA', 'SST'),
           'Nerve': ('B3TUBB',), 'Capillary': ('CD31',), 'Lymphatic': ('PDPN',), 'Collagen IV': ('ColIV',)}
DS = 8
SIDE = 256


def project(features, cls, size):
    projected = []
    for f in features:
        label = f['properties']['classification']['name']
        if not (label == cls or cls == 'endocrine' and label in ('Islet', 'EndocrineSingle')):
            continue
        geom = f['geometry']
        polygons = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
        polys = [[(np.asarray(ring)[:, :2] / DS).tolist() for ring in poly] for poly in polygons]
        projected.append(dict(properties={'classification': {'name': cls}},
                              geometry={'type': 'MultiPolygon', 'coordinates': polys}))
    return raster(projected, cls, size)


def draw(raw, mask, color):
    rgb = np.repeat(raw[:, :, None], 3, axis=2)
    edge = cv2.morphologyEx(mask.astype(np.uint8), cv2.MORPH_GRADIENT, np.ones((3, 3), np.uint8))
    rgb[edge != 0] = color
    return Image.fromarray(rgb)


def fields(raw, mask, tissue, cls, seed):
    # Choose spatially separate test fields. The selection stratum is not a reference annotation.
    k = SIDE // DS
    region = (cv2.dilate(tissue, np.ones((15, 15), np.uint8)) if cls == 'Tissue' else tissue)
    peak = cv2.dilate(raw, np.ones((3, 3), np.uint8))
    lo, hi = np.quantile(peak[(region != 0) & (peak > 0)], [.55, .92])
    h, w = raw.shape
    rng = np.random.default_rng(seed)
    chosen = []
    for name, candidates in [('outside_outline', (mask == 0) & (peak >= lo) & (peak < hi)),
                             ('bright_control', (mask > 0) & (peak >= hi)),
                             ('background_control', (mask == 0) & (peak < lo))]:
        valid = candidates & (region != 0)
        valid[:k//2] = valid[-k//2:] = False
        valid[:, :k//2] = valid[:, -k//2:] = False
        for _, x, y in chosen:
            valid[max(y-k, 0):y+k+1, max(x-k, 0):x+k+1] = False
        ys, xs = np.nonzero(valid)
        if len(xs):
            idx = rng.integers(len(xs))
            chosen.append((name, int(xs[idx]), int(ys[idx])))
    return chosen


def scaled(a, hi):
    return (255 * np.sqrt(np.clip(a.astype(np.float32) / max(float(hi), 1), 0, 1))).astype(np.uint8)


def one(args, row, partition):
    name = row['image_name']
    out = args.output / name
    out.mkdir(exist_ok=True, parents=True)
    img = next((args.root / 'images').glob(name + '.ome.tif*'))
    with gzip.open(args.root / 'gson' / (name.split('_')[-1] + '.geojson.gz')) as f:
        geo = json.load(f)['features']
    records = []
    with tifffile.TiffFile(img) as t:
        levels = t.series[0].levels
        channels = [c.get('Name') for c in ElementTree.fromstring(t.ome_metadata).findall('.//{*}Channel')]
        tissue = project(geo, 'Tissue', levels[3].shape[-2:])
        for cls, markers in MARKERS.items():
            mask = tissue if cls == 'Tissue' else project(geo, cls, tissue.shape)
            inds = [channels.index(m) for m in markers]
            low = [levels[3].pages[i].asarray() for i in inds]
            limits = [np.percentile(v[tissue != 0], 99.5) for v in low]
            signal = np.maximum.reduce([scaled(a, hi) for a, hi in zip(low, limits)])
            field_list = fields(signal, mask, tissue, cls, int(row['case_id']))
            diagnostic = None
            if cls == 'Tissue':
                dapi, stroma, _ = redraw_tissue.channels(img)
                diagnostic = redraw_tissue.content_mask(dapi, stroma)
            elif cls == 'endocrine':
                diagnostic = np.load(args.endocrine_fit / (name + '.mask.npy'), mmap_mode='r')
            final = np.zeros(levels[0].shape[-2:], np.uint8)
            for typ in (['Islet','EndocrineSingle'] if cls == 'endocrine' else [cls]):
                final |= raster(geo, typ, final.shape)
            planes = [levels[0].pages[i].asarray() for i in inds]
            key = cls.replace(' ', '_')
            draw(signal, mask, [255, 100, 0]).save(out / (key + '_whole.png'))
            for stratum, cx, cy in field_list:
                x, y = cx*DS-SIDE//2, cy*DS-SIDE//2
                sl = np.s_[y:y+SIDE, x:x+SIDE]
                raw = np.maximum.reduce([scaled(a[sl], hi) for a, hi in zip(planes, limits)])
                cut = final[sl]
                stem = key + '_' + stratum
                Image.fromarray(raw).save(out / (stem + '_raw.png'))
                diag = Image.new('RGB', (SIDE * (3 if diagnostic is not None else 2), SIDE + 21))
                label = ImageDraw.Draw(diag)
                diag.paste(Image.fromarray(raw), (0, 21))
                label.text((2, 3), 'Raw ' + '/'.join(markers), fill='white')
                ix = 1
                if diagnostic is not None:
                    ds = DS if cls == 'Tissue' else 2
                    crop = diagnostic[y//ds:(y+SIDE)//ds, x//ds:(x+SIDE)//ds]
                    m = cv2.resize(crop.astype(np.uint8), (SIDE,SIDE), interpolation=cv2.INTER_NEAREST)
                    diag.paste(draw(raw, m, [30,180,255]), (SIDE,21))
                    label.text((SIDE+2, 3), 'Content mask' if cls == 'Tissue' else 'Classifier mask', fill='white')
                    ix += 1
                label.text((ix*SIDE+2, 3), 'Reviewed outline', fill='white')
                diag.paste(draw(raw, cut, [255,100,0]), (ix*SIDE,21))
                diag.save(out / (stem + '_trace.png'))
                records.append(dict(image=name, cohort=row['cohort'], partition=partition, target=cls,
                                    stratum=stratum, x_px=x, y_px=y, size_px=SIDE, channels='/'.join(markers),
                                    raw=name+'/'+stem+'_raw.png', trace=name+'/'+stem+'_trace.png'))
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ('root', 'endocrine_fit', 'output'):
        p.add_argument(field, type=Path)
    a = p.parse_args()
    cohort = list(csv.DictReader(Path(__file__).with_name('cohort.csv').open()))
    a.output.mkdir(exist_ok=True, parents=True)
    # Keep acquisition groups and disease cohorts represented without splitting an image between sets.
    seen = {}
    with (a.output / 'fields.csv').open('w') as fh:
        writer = None
        for row in cohort:
            stratum = row['cohort'], row['donor_status']
            index = seen.get(stratum, 0)
            seen[stratum] = index + 1
            split = 'calibration' if index % 2 == 0 else 'held_out'
            rows = one(a, row, split)
            if writer is None:
                writer = csv.DictWriter(fh, fieldnames=rows[0])
                writer.writeheader()
            writer.writerows(rows)
            fh.flush()
            print(row['image_name'], split, len(rows), flush=True)


if __name__ == '__main__':
    main()
