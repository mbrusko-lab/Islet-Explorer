"""Screen all four sides for connected multichannel black padding on registered images."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from urllib.parse import unquote,urlparse
import numpy as np
import pandas as pd
import shapely
from scipy import ndimage
import tifffile as tf
from native import DEV, PROJECT, OUT

def source(entry):
    corrected=DEV/'physical-marker-measurements/images'/(entry['imageName']+'.ome.tiff')
    return corrected if corrected.is_file() else Path(unquote(urlparse(entry['serverBuilder']['uri']).path))

def run(entry):
    tag=entry['imageName']
    meta=entry['serverBuilder']['metadata']
    names=[c['name'] for c in meta['channels']]
    step=8
    with tf.TiffFile(source(entry)) as t:
        pages=t.series[0].pages
        for k,m in enumerate(['DAPI','NaKATPase','panCK']):
            a=pages[names.index(m)].asarray(maxworkers=3)
            h,w=a.shape
            pooled=np.maximum.reduceat(np.maximum.reduceat(a,np.arange(0,h,step),axis=0),np.arange(0,w,step),axis=1)
            blank=(pooled==0) if k==0 else blank & (pooled==0)
            del a
    seed=np.zeros_like(blank)
    seed[[0,-1],:]=blank[[0,-1],:]
    seed[:,[0,-1]]=blank[:,[0,-1]]
    pad=ndimage.binary_propagation(seed,mask=blank)
    # Pixel-block distance is approximate. Keep image-rectangle contact as a separate continuous measure.
    dist=ndimage.distance_transform_edt(~pad)*step if pad.any() else np.full(blank.shape,np.inf)
    pitch=meta['pixelCalibration']['pixelWidth']['value']
    np.savez_compressed(OUT/'margins'/(tag+'.npz'),padding=pad)
    records=[]
    for chunk in pd.read_csv(OUT/'v33'/(tag+'.tsv.gz'),sep='\t',usecols=['object_id','cell_wkb'],chunksize=10000):
        g=shapely.from_wkb(chunk.cell_wkb.to_numpy())
        b=shapely.bounds(g)
        xy,ix=shapely.get_coordinates(g,return_index=True)
        pos=np.clip((xy/step).astype(int),[0,0],[dist.shape[1]-1,dist.shape[0]-1])
        nearest=np.full(len(g),np.inf)
        np.minimum.at(nearest,ix,dist[pos[:,1],pos[:,0]])
        records.append(pd.DataFrame({'object_id':chunk.object_id,'min_vertex_to_padding_um':nearest*pitch,
                          'rectangle_margin_um':np.min(np.column_stack([b[:,0],b[:,1],w-b[:,2],h-b[:,3]]),axis=1)*pitch}))
    pd.concat(records).to_parquet(OUT/'margins'/(tag+'.parquet'),index=False)
    print(tag,int(pad.sum()),flush=True)
if __name__=='__main__':
    (OUT/'margins').mkdir(exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(run,json.loads(PROJECT.read_text())['images']))
