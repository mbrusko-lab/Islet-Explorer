"""Make valid QuPath 0.7 display polygons and independently compare every cell's inclusion with the signed source."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip, json, sys
import numpy as np
import pandas as pd
import shapely
from build_scientific_inputs import RETIREMENTS, SCI, digest
OUT=RETIREMENTS/'native-precision'
STEP=.01
def native_storage(geometries):
    return shapely.transform(geometries,lambda xy:xy.astype(np.float32).astype(np.float64))

def packed_pairs(tree,shapes,total):
    indices=tree.query(shapes,predicate='intersects')
    return np.sort(indices[0].astype('int64')*total+indices[1])

def build(tag):
    f=tag+'.parquet'
    geometry_path=RETIREMENTS/'scientific/geometry'/f
    obj=pd.read_parquet(geometry_path)
    cell=pd.read_parquet(SCI/'spatial_cells'/f,columns=['x_um','y_um'])
    points=shapely.points(cell.to_numpy()/.3774)
    tree=shapely.STRtree(points)
    rows=[];exceptions=[];summaries=[]
    for region,key,keep in [('intra','core_wkb',np.ones(len(obj),dtype=bool)),('combined','core_plus_peri_wkb',obj.new_class.ne('EndocrineSingle'))]:
        series=obj.loc[keep,key]
        raw=shapely.from_wkb(series.to_numpy())
        areas_only=raw.copy()
        for idx in np.flatnonzero(shapely.get_type_id(raw)==7):
            parts=[g for g in shapely.get_parts(raw[idx]) if shapely.get_dimensions(g)==2]
            areas_only[idx]=shapely.union_all(parts)
        candidate=shapely.set_precision(areas_only,STEP,mode='valid_output')
        assert shapely.is_valid(candidate).all() and not np.any(shapely.is_empty(candidate))
        exact=packed_pairs(tree,raw,len(cell));emitted=packed_pairs(tree,native_storage(candidate),len(cell))
        only_old=np.setdiff1d(exact,emitted);only_new=np.setdiff1d(emitted,exact)
        for why,ids in [('inside_source_only',only_old),('inside_native_only',only_new)]:
            for encoded in ids:
                i,j=divmod(int(encoded),len(cell))
                x,y=points[j].x,points[j].y
                square=shapely.set_precision(shapely.box(x-.011,y-.011,x+.011,y+.011),STEP)
                if why=='inside_source_only':candidate[i]=shapely.union(candidate[i],square,grid_size=STEP)
                else:candidate[i]=shapely.difference(candidate[i],square,grid_size=STEP)
                exceptions.append({'donor':tag,'region':region,'object_id':series.index[i],'cell_uuid':cell.index[j],'difference':why})
        emitted=packed_pairs(tree,native_storage(candidate),len(cell))
        assert np.array_equal(exact,emitted),(tag,region,len(np.setxor1d(exact,emitted)))
        candidate_native=native_storage(candidate)
        assert np.all(shapely.is_valid(candidate_native)),(tag,region)
        assert np.all(shapely.is_valid(candidate)) and not np.any(shapely.is_empty(candidate))
        areas=np.abs(shapely.area(raw)-shapely.area(candidate))
        max_area=np.max(areas)
        # Snapping can remove zero-width slivers. The symmetric difference must remain entirely within one native coordinate step of the signed boundary.
        for i,(before,after) in enumerate(zip(areas_only,candidate_native)):
            if before.equals_exact(after,0):continue
            diff=shapely.symmetric_difference(before,shapely.set_precision(after,0))
            if not diff.is_empty:
                unaccounted=shapely.difference(diff,shapely.buffer(before.boundary,4*STEP,quad_segs=4))
                assert unaccounted.area<1e-7,(tag,series.index[i],region,unaccounted.area)
        summaries.append(dict(region=region,objects=len(raw),pairs=len(exact),corrected_grid_cases=len(only_old)+len(only_new),final_membership_differences=0,max_area_change_px2=float(max_area)))
        rows.extend((uid,region,bytes(source).hex(),out.hex()) for uid,source,out in zip(series.index,series,shapely.to_wkb(candidate)))
    out=OUT/(tag+'.tsv.gz');temp=out.with_suffix('.partial.gz')
    pd.DataFrame(rows,columns=['object_id','region','source_wkb_hex','display_wkb_hex']).to_csv(temp,sep='\t',index=False,compression={'method':'gzip','mtime':0});temp.replace(out)
    pd.DataFrame(exceptions,columns=['donor','region','object_id','cell_uuid','difference']).to_csv(OUT/(tag+'.differences.csv'),index=False)
    record={'donor':tag,'geometry_sha256':digest(geometry_path),'file_sha256':digest(out),'cells':len(cell),'regions':summaries,'differences':len(exceptions)}
    (OUT/(tag+'.json')).write_text(json.dumps(record,indent=2)+'\n')
    print(tag,[(r['region'],r['corrected_grid_cases']) for r in summaries],flush=True)
    return record

if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    tags=sys.argv[1:] or sorted(p.stem for p in (RETIREMENTS/'scientific/geometry').glob('*.parquet'))
    with ProcessPoolExecutor(6) as pool:reports=list(pool.map(build,tags))
    if len(tags)==20:
        (OUT/'readback.json').write_text(json.dumps({'anatomy_manifest_sha256':digest(RETIREMENTS/'manifest.json'),'donors':reports},indent=2)+'\n')
