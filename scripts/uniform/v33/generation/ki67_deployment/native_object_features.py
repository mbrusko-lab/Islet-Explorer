"""Reconstruct registered nearest-islet and native object measurements from the active same-image polygons."""
import numpy as np
import pandas as pd
import shapely
import json
from pathlib import Path
from functools import lru_cache
import roots

@lru_cache
def native_calibration(tag):
    src=roots.OUTPUT/'v33_halo_review_20261203/native-project'
    entry=next(r for r in json.loads((src/'project.qpproj').read_text())['images'] if r['imageName']==tag)
    px=entry['serverBuilder']['metadata']['pixelCalibration']
    native=src/'data'/str(entry['entryID'])/'server.json'
    if native.is_file():
        assert px==json.loads(native.read_text())['metadata']['pixelCalibration']
    assert px['pixelWidth']['unit']==px['pixelHeight']['unit']=='µm'
    return px['pixelWidth']['value'],px['pixelHeight']['value']

def nearest_islets(geometry,pixel_um=.3774,window_um=3000.):
    result=pd.DataFrame(index=geometry.index)
    for col in ['nearest_islet_centroid_um','nearest_islet_edge_um']:result[col]=np.nan
    for col in ['nearest_centroid_islet_uuid','nearest_edge_islet_uuid']:result[col]=pd.Series(pd.NA,index=result.index,dtype='string')
    islets=geometry.loc[geometry.new_class.eq('Islet')].sort_index()
    if len(islets)<2:return result
    areas=shapely.from_wkb(islets.core_wkb.to_numpy())
    boundaries=shapely.boundary(areas);points=shapely.centroid(areas)
    xy=shapely.get_coordinates(points);tree=shapely.STRtree(boundaries)
    span=window_um/pixel_um
    for i,uid in enumerate(islets.index):
        delta=xy-xy[i];indices=np.flatnonzero((np.abs(delta)<=span).all(axis=1));indices=indices[indices!=i]
        if indices.size:
            distances=np.linalg.norm(delta[indices],axis=1);k=np.argmin(distances)
            result.at[uid,'nearest_islet_centroid_um']=distances[k]*pixel_um
            result.at[uid,'nearest_centroid_islet_uuid']=islets.index[indices[k]]
        indices=np.sort(tree.query(boundaries[i],predicate='dwithin',distance=span))
        indices=indices[indices!=i]
        if indices.size:
            d=shapely.distance(boundaries[i],boundaries[indices]);k=np.argmin(d)
            result.at[uid,'nearest_islet_edge_um']=d[k]*pixel_um
            result.at[uid,'nearest_edge_islet_uuid']=islets.index[indices[k]]
    return result
