"""Extract the pre-polygon classifier and the accepted outline on the same native review fields."""
import argparse
import csv
import gzip
import json
from itertools import groupby
from pathlib import Path
from xml.etree import ElementTree

import cv2
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, median_filter
import tifffile

from review_faint_fields import MARKERS, DS
import redraw_tissue
from vascular_comparison import raster

PAD = 20


def collagen_grid(record):
    grid = np.zeros(record['grid_shape'], np.float32)
    for b in record['block_diagnostics']:
        if b.get('threshold_log') is not None:
            grid[b['row'], b['column']] = b['threshold_log']
    filled = grid.copy()
    for b in record['block_diagnostics']:
        filled[b['row'], b['column']] = grid[b['nearest_valid_row'], b['nearest_valid_column']]
    return np.expm1(median_filter(filled, 3, mode='nearest')).astype(np.float32)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('root', 'run', 'fields'):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    cols = json.loads((a.root/'collagen_iv_provenance.json').read_text())['images']
    thresholds = json.loads((a.run/'structures/thresholded.json').read_text())
    with (a.fields/'fields.csv').open() as f:
        rows = list(csv.DictReader(f))
    for tag, group in groupby(rows, key=lambda r:r['image']):
        rows_donor = list(group)
        image = next((a.root/'images').glob(tag+'.ome.tif*'))
        with gzip.open(a.root/'gson'/(tag.split('_')[-1]+'.geojson.gz')) as fh:
            geo = json.load(fh)['features']
        with tifffile.TiffFile(image) as t:
            names = [c.get('Name') for c in ElementTree.fromstring(t.ome_metadata).findall('.//{*}Channel')]
            planes = t.series[0].pages
            shape = t.series[0].shape[-2:]
            tissue = raster(geo,'Tissue',shape)
            for target, records in groupby(rows_donor, key=lambda r:r['target']):
                records = list(records)
                marker = list(MARKERS[target])
                if target=='Nerve':
                    marker.append('INS')
                raw = [planes[names.index(m)].asarray() for m in marker]
                classes = ['Islet','EndocrineSingle'] if target=='endocrine' else [target]
                outline = tissue if target=='Tissue' else np.bitwise_or.reduce([raster(geo,c,shape) for c in classes])
                if target=='Tissue':
                    dapi, stroma, _ = redraw_tissue.channels(image)
                    diag = redraw_tissue.content_mask(dapi,stroma)
                if target=='endocrine':
                    diag = np.load(a.run/'fit'/(tag+'.mask.npy'),mmap_mode='r')
                for row in records:
                    x,y,k = [int(row[j]) for j in ('x_px','y_px','size_px')]
                    prefix = a.fields / row['raw'][:-8]
                    save = lambda name,v: Image.fromarray(v.astype(np.uint8)*255).save(str(prefix)+'_'+name+'.png')
                    zone = np.s_[y:y+k,x:x+k]
                    padded = np.s_[y-PAD:y+k+PAD,x-PAD:x+k+PAD]
                    crop = [v[padded] for v in raw]
                    if crop[0].shape != (k+2*PAD,k+2*PAD):
                        crop = [cv2.copyMakeBorder(v,PAD,PAD,PAD,PAD,cv2.BORDER_REFLECT)[y:y+k+2*PAD,x:x+k+2*PAD] for v in raw]
                    save('outline',outline[zone])
                    save('tissue',tissue[zone])
                    if target in ('Tissue','endocrine'):
                        ds = DS if target=='Tissue' else 2
                        cut = diag[y//ds:(y+k)//ds,x//ds:(x+k)//ds]
                        save('classifier',cv2.resize((cut>0).astype(np.uint8),(k,k),interpolation=cv2.INTER_NEAREST))
                    elif target=='Collagen IV':
                        block = cols[tag]['block_native_px']
                        grid = collagen_grid(cols[tag])
                        yy,xx = np.indices((k,k),np.float32)
                        level = cv2.remap(grid,(xx+x+.5)/block-.5,(yy+y+.5)/block-.5,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
                        smooth = gaussian_filter(cv2.medianBlur(crop[0],3).astype(np.float32),2)[PAD:-PAD,PAD:-PAD]
                        save('classifier',(smooth>=level)&(tissue[zone]>0))
                    elif row['cohort']=='addition' and target in ('Nerve','Capillary'):
                        smooth = gaussian_filter(crop[0].astype(np.float32),thresholds['sigma_px'])[PAD:-PAD,PAD:-PAD]
                        save('classifier',(smooth>=thresholds['reference_raw_threshold'][target])&(tissue[zone]>0))
                    else:
                        if target=='Lymphatic':
                            crop[0]=cv2.medianBlur(crop[0],3)
                        arr = np.stack(crop)
                        tifffile.imwrite(str(prefix)+'_input.ome.tif', arr, photometric='minisblack',
                            metadata={'axes':'CYX','PhysicalSizeX':.3774258,'PhysicalSizeY':.3774258,
                                      'PhysicalSizeXUnit':'µm','PhysicalSizeYUnit':'µm','Channel':{'Name':marker}})
        print(tag, flush=True)


if __name__=='__main__':
    main()
