"""Build the PubApp's native QuPath geometry input and component counts for the v33 region tables."""
import gzip
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
import pandas as pd
import shapely
from build_scientific_inputs import CANDIDATE, OUT, SINGLES, save, anatomy_path, digest, RETIREMENTS
LAYERS={'Lymphatic':'pdpn','Capillary':'cd31','CD34 sensitive':'cd34','Nerve':'nerve','Collagen IV':'collagen'}
def geometry_sources(tag):
    return {'source_geometry_sha256':digest(anatomy_path(tag,'geometry')),
            'native_anatomy_manifest_sha256':digest(RETIREMENTS/'manifest.json'),
            'native_structures_sha256':digest(OUT/'native-structures'/(tag+'.tsv.gz'))}

def valid_components(tag):
    path=OUT/'component_counts'/(tag+'.json')
    if not path.exists():return False
    rec=json.loads(path.read_text())
    required=geometry_sources(tag)
    for key,value in required.items():
        if rec.get(key)!=value:return False
    return (rec.get('components_sha256')==digest(OUT/'component_counts'/(tag+'.parquet'))
            and rec.get('gson_sha256')==digest(OUT/'analysis-source/gson'/(tag.split('_')[1]+'.geojson.gz')))

def one(tag):
    signature=geometry_sources(tag)
    source=OUT/'native-structures'/(tag+'.tsv.gz')
    structures=pd.read_csv(source,sep='\t')
    assert structures.object_id.is_unique
    objects=pd.read_parquet(anatomy_path(tag,'objects'))
    geom=pd.read_parquet(anatomy_path(tag,'geometry')).loc[objects.index]
    count=objects.reviewed_core_cells_all.copy()
    if tag in SINGLES and SINGLES[tag]['latest']['core_uuid'] in count.index:
        count.loc[SINGLES[tag]['latest']['core_uuid']]=1
    assert count.min()>0 and geom.index.is_unique
    records=[]
    output=OUT/'analysis-source/gson';output.mkdir(exist_ok=True,parents=True)
    case=int(tag.split('_')[1])
    with gzip.open(output/(f'{case:04d}.geojson.gz.partial'),'wt',compresslevel=1) as handle:
        handle.write('{"type":"FeatureCollection","features":[')
        first=True
        def emit(uid,props,g):
            nonlocal first
            if not first:handle.write(',')
            first=False
            handle.write('{"type":"Feature","id":'+json.dumps(uid)+',"properties":'+json.dumps(props,separators=(',',':'))+',"geometry":'+shapely.to_geojson(g)+'}')
        whole=shapely.from_wkb(geom.core_wkb.to_numpy())
        owners=np.flatnonzero(geom.new_class.ne('EndocrineSingle'))
        outer=shapely.from_wkb(geom.iloc[owners].core_plus_peri_wkb.to_numpy())
        outer=shapely.union(outer,whole[owners])
        bands=shapely.difference(outer,whole[owners])
        for idx,r in enumerate(geom.itertuples()):
            uid=r.Index
            cl='EndocrineSingle' if r.new_class=='EndocrineSingle' else 'Islet'
            emit(uid,{'name':r.new_name,'object_class':r.new_class,'classification':{'name':cl},
                      'qupath_object_id':uid,'assigned_instanseg_cells':int(count.at[uid]),
                      'core_complete':bool(objects.at[uid,'corrected_core_complete']),
                      'endocrine_evidence_review_flag':bool(objects.at[uid,'endocrine_evidence_review_flag']) if 'endocrine_evidence_review_flag' in objects else False,
                      'endocrine_evidence_review_reason':str(objects.at[uid,'endocrine_evidence_review_reason']) if 'endocrine_evidence_review_reason' in objects and pd.notna(objects.at[uid,'endocrine_evidence_review_reason']) else None},whole[idx])
        for i,g in zip(owners,outer):
            r=geom.iloc[i];uid=geom.index[i]
            emit(uid+'_exp20um',{'name':r.new_name+'_exp20um','object_class':r.new_class,'classification':{'name':'IsletExpanded'},'parent_core_uuid':uid},g)
        for cl,rows in structures.groupby('structure',sort=False):
            shapes=shapely.from_wkb(rows.wkb.to_numpy())
            for uid,g in zip(rows.object_id,shapes):
                emit(uid,{'classification':{'name':cl}},g)
            if cl=='Tissue':
                tissue_um2=float(shapely.area(shapely.union_all(shapes))*.3774**2)
                continue
            if cl not in LAYERS:raise ValueError(cl)
            shapes=shapely.make_valid(shapes)
            tree=shapely.STRtree(shapes)
            for reg,ids,polys in [('core',np.arange(len(geom)),whole),('peri',owners,bands),('core_plus_peri',owners,outer)]:
                i,j=tree.query(polys,predicate='intersects')
                true=shapely.area(shapely.intersection(polys[i],shapes[j]))>0
                counts=np.bincount(i[true],minlength=len(ids))
                records.extend(zip(geom.index[ids],[reg]*len(ids),[LAYERS[cl]]*len(ids),counts))
        handle.write(']}')
    (output/(f'{case:04d}.geojson.gz.partial')).replace(output/(f'{case:04d}.geojson.gz'))
    frame=pd.DataFrame(records,columns=['object_id','region','structure_mask','component_count'])
    assert not frame.duplicated(['object_id','region','structure_mask']).any()
    save(frame,OUT/'component_counts'/(tag+'.parquet'),False)
    assert signature==geometry_sources(tag)
    payload={**signature,'donor':tag,'tissue_area_mm2':tissue_um2/1e6,'shapes':len(structures),'objects':len(geom),'bands':len(owners),
             'components_sha256':digest(OUT/'component_counts'/(tag+'.parquet')),'gson_sha256':digest(output/(f'{case:04d}.geojson.gz'))}
    record=OUT/'component_counts'/(tag+'.json');pending=record.with_suffix('.partial.json')
    pending.write_text(json.dumps(payload)+'\n');pending.replace(record)
    print(tag,len(geom),flush=True)
if __name__=='__main__':
    tags=sys.argv[1:] or sorted(p.stem for p in (CANDIDATE/'objects').glob('*.parquet'))
    with ProcessPoolExecutor(3) as pool:list(pool.map(one,tags))
