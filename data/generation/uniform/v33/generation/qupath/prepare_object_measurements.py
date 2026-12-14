"""Prepare independently checked native annotation values from final object polygons and memberships."""
from concurrent.futures import ThreadPoolExecutor
import json
import pandas as pd
import shapely
from build_scientific_inputs import OUT,SCI,FINAL,RETIREMENTS,anatomy_path,digest
from native_object_features import nearest_islets,native_calibration
DEST=RETIREMENTS/'native-features'
def build(tag):
    file=tag+'.parquet'
    geom=pd.read_parquet(anatomy_path(tag,'geometry'))
    obj=pd.read_parquet(anatomy_path(tag,'objects')).loc[geom.index]
    member=pd.read_parquet(anatomy_path(tag,'memberships'))
    width,height=native_calibration(tag);area_scale=width*height
    f=nearest_islets(geom,(width+height)/2);f['pixel_width_um']=width;f['pixel_height_um']=height
    f['name']=geom.new_name;f['object_class']=geom.new_class
    f['core_complete']=obj.corrected_core_complete;f['neighborhood_complete_20']=obj.neighborhood_complete_20
    f['core_area_um2']=shapely.area(shapely.from_wkb(geom.core_wkb.to_numpy()))*area_scale
    nonsingle=geom.new_class.ne('EndocrineSingle')
    core=shapely.from_wkb(geom.loc[nonsingle,'core_wkb'].to_numpy());outer=shapely.from_wkb(geom.loc[nonsingle,'core_plus_peri_wkb'].to_numpy())
    f.loc[nonsingle,'union_area_um2']=shapely.area(shapely.union(outer,core))*area_scale
    f.loc[nonsingle,'peri_area_um2']=shapely.area(shapely.difference(outer,core))*area_scale
    for r in ['core','peri']:
        row=member[member.region.eq(r)]
        for suffix,seg in [('all',row),('physical',row[row.edge_adjusted_physical_eligible]),('nuclear',row[row.edge_adjusted_nucleus_eligible])]:
            f[r+'_'+suffix]=seg.endocrine_object_uuid.value_counts().reindex(f.index,fill_value=0)
    path=DEST/(tag+'.tsv.gz');temp=path.with_suffix('.partial.gz')
    f.rename_axis('object_id').to_csv(temp,sep='\t',compression={'method':'gzip','mtime':0});temp.replace(path)
    return {'donor':tag,'file_sha256':digest(path),'geometry_sha256':digest(anatomy_path(tag,'geometry')),'memberships_sha256':digest(anatomy_path(tag,'memberships')),'core_count':len(f),'islets':int(geom.new_class.eq('Islet').sum()),'bands':int(nonsingle.sum())}
if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    tags=sorted(p.stem for p in (RETIREMENTS/'scientific/geometry').glob('*.parquet'));assert len(tags)==20
    with ThreadPoolExecutor(4) as pool:rows=list(pool.map(build,tags))
    (DEST/'verified.json').write_text(json.dumps({'anatomy_manifest_sha256':digest(RETIREMENTS/'manifest.json'),'donors':rows},indent=2)+'\n')
