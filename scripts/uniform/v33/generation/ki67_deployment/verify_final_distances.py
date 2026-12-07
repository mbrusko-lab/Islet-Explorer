"""Independently compute nearest current boundary on all cell centres."""
import hashlib,json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import shapely
from build_scientific_inputs import OUT, SCI, digest
END=OUT/'endocrine-retirements/final-rims'
CACHE=OUT/'final-state-audit/boundary_distances'
KEYS=['x_um','y_um','assigned_core_uuid']
def source_hash(cells):
    return hashlib.sha256(pd.util.hash_pandas_object(cells[KEYS],index=True).to_numpy('uint64').tobytes()).hexdigest()

def calculate(points,cores,assigned):
    if cores.empty:return np.full(len(points),np.nan)
    lines=[]
    for ring in shapely.get_parts(shapely.boundary(shapely.from_wkb(cores.core_wkb.to_numpy()))):
        vertices=shapely.get_coordinates(ring)
        for begin in range(0,len(vertices)-1,6):
            lines.append(shapely.LineString(vertices[begin:begin+7]))
    result=np.full(len(points),np.nan)
    indices,dist=shapely.STRtree(lines).query_nearest(points,return_distance=True,all_matches=False)
    assert len(np.unique(indices[0]))==len(points)
    result[indices[0]]=dist*.3774
    result[assigned.isin(cores.index).to_numpy()]*=-1
    return result

def donor(tag):
    f=tag+'.parquet'
    geompath=END/'scientific/geometry'/f
    cores=pd.read_parquet(geompath,columns=['core_wkb','new_class'])
    src=pd.read_parquet(SCI/'spatial_cells'/f,columns=KEYS+['signed_dist','signed_dist_islet'])
    expected=pd.read_parquet(END/'scientific/inventory'/f,columns=['assigned_core_uuid'])
    pd.testing.assert_series_equal(expected.assigned_core_uuid,src.assigned_core_uuid,check_dtype=False)
    points=shapely.points(src[['x_um','y_um']].to_numpy()/.3774)
    out=src[KEYS].copy()
    for col,names in [('signed_dist',['Islet','EndocrineCluster']),('signed_dist_islet',['Islet'])]:
        out[col]=calculate(points,cores.loc[cores.new_class.isin(names)],src.assigned_core_uuid)
        np.testing.assert_allclose(src[col],out[col],rtol=0,atol=1e-7,equal_nan=True)
    p=CACHE/f;out.to_parquet(p,compression='zstd')
    result=dict(donor=tag,points=len(src),geometry_sha256=digest(geompath),values_sha256=digest(p),inputs=source_hash(src))
    p.with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(tag,len(src),flush=True)
if __name__=='__main__':
    CACHE.mkdir(exist_ok=True,parents=True)
    tags=sorted(p.stem for p in (END/'scientific/geometry').glob('*.parquet'))
    assert len(tags)==20
    with ProcessPoolExecutor(6) as pool:list(pool.map(donor,tags))
