"""Conservative physical crosswalk for October cells whose IDs changed after resegmentation."""
from concurrent.futures import ProcessPoolExecutor
import json
import ijson
import shapely
from shapely.geometry import shape
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from native import OUT,RAW

OLD=RAW.parent/'uniform-20donor-20261015'
def run(tag):
    old=pd.read_parquet(OLD/'cells'/(tag+'.parquet'),columns=['Object ID','Centroid X µm','Centroid Y µm']).set_index('Object ID')
    d=pd.read_parquet(OUT/'ledger'/(tag+'.parquet'),columns=['x_um','y_um','disposition'])
    r=pd.DataFrame(index=old.index).rename_axis('oct15_id')
    shared=r.index.isin(d.index)
    if shared.all():
        r['current_uuid']=r.index
        r['match_basis']='same UUID'
    else:
        assert not shared.any()
        a,b=old.to_numpy(),d[['x_um','y_um']].to_numpy()
        distance,j=cKDTree(b).query(a)
        _,reverse=cKDTree(a).query(b)
        keep=(distance<=2)&(reverse[j]==np.arange(len(a)))
        r['centroid_distance_um']=distance
        r['match_basis']='unresolved'
        lookup={u:k for k,u in enumerate(r.index[keep])}
        pos=np.flatnonzero(keep)
        oldgeoms=np.empty(len(pos),object)
        with (OLD/'cell_geojson'/(tag+'.geojson')).open('rb') as f:
            prefix='features.item' if f.read(1)==b'{' else 'item'
            f.seek(0)
            for feat in ijson.items(f,prefix,use_float=True):
                k=lookup.get(feat['id'])
                if k is not None:oldgeoms[k]=shape(feat['geometry'])
        assert not shapely.is_missing(oldgeoms).any()
        src=pd.read_csv(OUT/'v33'/(tag+'.tsv.gz'),usecols=['object_id','cell_wkb'],sep='\t').set_index('object_id')
        newgeoms=shapely.from_wkb(src.loc[d.index[j[keep]],'cell_wkb'].to_numpy())
        for arr in [oldgeoms,newgeoms]:
            bad=~shapely.is_valid(arr)
            arr[bad]=shapely.make_valid(arr[bad])
        overlap=shapely.area(shapely.intersection(oldgeoms,newgeoms))
        iou=overlap/(shapely.area(oldgeoms)+shapely.area(newgeoms)-overlap)
        r.loc[r.index[keep],'candidate_iou']=iou
        hit=pos[iou>=.70]
        r.loc[r.index[hit],'current_uuid']=d.index[j[hit]].to_numpy()
        r.loc[r.index[hit],'match_basis']='reciprocal centroid + IoU ≥0.70'
    r['disposition']=r.current_uuid.map(d.disposition).fillna('historical match unresolved')
    assert r.current_uuid.dropna().is_unique
    r.to_parquet(OUT/'historical'/f'{tag}.parquet')
    print(tag,r.disposition.value_counts().to_dict(),flush=True)
    return r.groupby(['match_basis','disposition']).size().rename('n').reset_index().assign(donor=tag)
if __name__=='__main__':
    (OUT/'historical').mkdir(exist_ok=True)
    a,b=[{e['image_name']:e['image_path'] for e in json.loads((path/'project_manifest.json').read_text())['entries']} for path in [OLD,RAW]]
    assert a==b
    with ProcessPoolExecutor(5) as pool:
        pd.concat(pool.map(run,sorted(a))).to_csv(OUT/'historical_census.csv',index=False)
