"""Reconstruct scientific measurements from the signed final cell and object states."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape
from build_scientific_inputs import OUT, SCI, FINAL, PROJECT, CANDIDATE, digest

import roots
sys.path.insert(0,str(roots.CODE/'data_checkout_uniform'))
from final_state import verify_memberships, verify_counts, require
from endocrine_composition import targeted_halo_exclusions

EDGE=roots.IMAGE_EDGE  # the run's image edge: the bands are clipped to its analysis Tissue
FOLDERS=['inventory','objects','geometry','memberships','spatial_cells','drilldown','structure_coverage']
CONTEXT=['assigned_core_uuid','display_parent','display_name','display_region','native_parent_kind']
PUBLIC=['phenotype','public_broad_class','subtype_status','subtype','disposition','qc_typing_eligible',
        'qc_nucleus_eligible','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible','Ki67_pos']

def exclusions(tag,anatomy):
    dead=pd.read_csv(CANDIDATE.parent/'decisions/excluded_objects.csv')
    excluded=pd.read_csv(CANDIDATE.parent/'decisions/excluded_cells.csv')
    retired=set(dead.loc[dead.donor.eq(tag),'object_uuid'])
    joined=OUT/'anatomy/native'/(tag+'.ledger.tsv')
    if joined.is_file():
        log=pd.read_csv(joined,sep='\t')
        retired.update(log.loc[log.retires,'previous_core'])
    r=pd.read_csv(anatomy/'native'/(tag+'.retired.tsv'),sep='\t')
    retired.update(r.object_id)
    if tag=='T1D_6533':
        require(r.loc[r.object_name.eq('Cluster_147'),'object_id'].tolist()==['2c4a31f0-7186-47db-be1a-b91717545908'],'Cluster_147 missing from retirement ledger')
    additional=targeted_halo_exclusions().get(tag,{'objects':set(),'cells':set()})
    return retired | additional['objects'],set(excluded.loc[excluded.donor.eq(tag),'cell_uuid']) | additional['cells']

def verify_geometry(tag,cells,objects,geo,members,spatial,area):
    cal=json.loads((EDGE/'fields'/(tag+'.json')).read_text())
    pitch=cal['x_um_per_pixel']
    tissue=shape(next(v['geometry'] for v in json.loads((EDGE/'qupath-layers'/(tag+'.geojson')).read_text())['features'] if v['properties']['name']=='Tissue'))
    require(geo.index.equals(objects.index) and geo.new_class.equals(objects.new_class) and geo.new_name.equals(objects.new_name),'Object names, UUIDs and classes disagree with contours')
    valid=geo.new_class.ne('EndocrineSingle')
    require(geo.core_plus_peri_wkb.notna().eq(valid).all(),'Expansion zone inconsistent with final object class')
    owners=geo.index[valid]
    cores=shapely.from_wkb(geo.loc[valid,'core_wkb'].to_numpy())
    objtree=shapely.STRtree(cores)
    pts=shapely.points(spatial.loc[cells.index,['x_um','y_um']].to_numpy()/.3774)
    tree=shapely.STRtree(pts)
    in_core=cells.assigned_core_uuid.isin(owners).to_numpy()
    found=members.loc[members.region.eq('peri')].groupby('endocrine_object_uuid').cell_uuid.agg(set)
    for uid,core,ext in zip(owners,cores,shapely.from_wkb(geo.loc[valid,'core_plus_peri_wkb'].to_numpy())):
        buf=core.buffer(20/pitch)
        adjacent=cores[objtree.query(buf,predicate='intersects')]
        rim=buf.intersection(tissue).difference(shapely.union_all(adjacent))
        error=ext.difference(core).symmetric_difference(rim).area*pitch**2
        require(error<=1.e-5,f'{tag} {uid} rim differs by {error:g} µm²')
        hits=tree.query(rim,predicate='covers')
        require(set(cells.index[hits[~in_core[hits]]])==found.get(uid,set()),f'{tag} {uid} has incorrect peri membership')
    require(set(area.object_id)==set(geo.index),'Coverage references stale/missing objects')
    require(not area.duplicated(['object_id','region','structure_mask']).any(),'Duplicate coverage key')
    require(area.object_name.eq(area.object_id.map(geo.new_name)).all() and area.object_class.eq(area.object_id.map(geo.new_class)).all(),'Stale coverage name/class')

def check_donor(job):
    tag,anatomy,ready,science=job
    f=tag+'.parquet'
    paths={d:SCI/d/f for d in FOLDERS}
    hashes={d:digest(path) for d,path in paths.items()}
    receipt=SCI/'receipts'/(tag+'.json')
    require(digest(receipt)==science['donor_receipts'][tag],'Donor receipt changed')
    receipt=json.loads(receipt.read_text())
    require(receipt['input_inventory']==ready['inventory_sha256'][tag]==digest(FINAL/f),'Typing inventory changed')
    require(hashes['geometry']==digest(anatomy/'scientific/geometry'/f)==receipt['source_geometry_sha256'],'Final geometry generation differs')
    require(hashes['structure_coverage']==digest(anatomy/'scientific/structure_coverage'/f),'Stale structure coverage')
    obj=pd.read_parquet(paths['objects'])
    geo=pd.read_parquet(paths['geometry'])
    cells=pd.read_parquet(paths['inventory'],columns=PUBLIC+CONTEXT)
    pd.testing.assert_frame_equal(cells,pd.read_parquet(FINAL/f,columns=PUBLIC+CONTEXT),check_dtype=False)
    members=pd.read_parquet(paths['memberships'])
    removed,removed_cells=exclusions(tag,anatomy)
    verify_memberships(cells,obj,members,removed,removed_cells)
    verify_counts(cells,obj,members,json.loads((PROJECT/'app/shiny_app/config/v33_cell_labels.json').read_text()))
    spatial=pd.read_parquet(paths['spatial_cells'])
    common=spatial.columns.intersection(cells.columns)
    pd.testing.assert_frame_equal(spatial.loc[cells.index,common],cells[common],check_dtype=False)
    from verify_final_distances import CACHE, source_hash, KEYS
    distances=CACHE/f
    proof=json.loads(distances.with_suffix('.json').read_text())
    require(proof['geometry_sha256']==hashes['geometry'] and proof['values_sha256']==digest(distances)
            and proof['inputs']==source_hash(spatial), 'Nearest-boundary proof belongs to other contours or cell positions')
    direct=pd.read_parquet(distances)
    pd.testing.assert_frame_equal(spatial[KEYS],direct[KEYS],check_dtype=False)
    np.testing.assert_allclose(spatial[['signed_dist','signed_dist_islet']],direct[['signed_dist','signed_dist_islet']],rtol=0,atol=1e-7)
    area=pd.read_parquet(paths['structure_coverage'])
    verify_geometry(tag,cells,obj,geo,members,spatial,area)
    drill=pd.read_parquet(paths['drilldown']).rename(columns={'object_id':'endocrine_object_uuid'})
    keys=['cell_uuid','endocrine_object_uuid','region']
    pd.testing.assert_frame_equal(drill[keys].sort_values(keys).reset_index(drop=True),members[keys].sort_values(keys).reset_index(drop=True))
    for c in drill.columns.intersection(cells.columns):
        pd.testing.assert_series_equal(drill[c],drill.cell_uuid.map(cells[c]),check_names=False,check_dtype=False)
    require(hashes=={d:digest(path) for d,path in paths.items()},'Inputs changed during verification')
    return dict(donor=tag,cells=len(cells),objects=len(obj),memberships=len(members),peri_regions=int(geo.core_plus_peri_wkb.notna().sum()),
                excluded_object_ids=len(removed),excluded_cell_ids=len(removed_cells),file_sha256=hashes)

def run():
    tr=FINAL.parent/'READY.json'
    sr=SCI/'READY.json'
    typing_sha=digest(tr)
    science_sha=digest(sr)
    ready=json.loads(tr.read_text())
    science=json.loads(sr.read_text())
    require(science['typing_ready_sha256']==typing_sha,'Scientific tables do not use current typing')
    anatomy=Path(ready['anatomy_manifest_path']).parent
    require(digest(anatomy/'manifest.json')==ready['anatomy_manifest_sha256'],'Anatomy manifest changed')
    tags=sorted(ready['inventory_sha256'])
    require(set(tags)==set(science['donor_receipts']) and len(tags)==20,'Cohort incomplete')
    with ProcessPoolExecutor(4) as pool:
        donors=list(pool.map(check_donor,[(t,anatomy,ready,science) for t in tags]))
    require(digest(tr)==typing_sha and digest(sr)==science_sha,'Release changed during audit')
    summary={'pass':True,'typing_ready_sha256':typing_sha,'scientific_ready_sha256':science_sha,
             'anatomy_manifest_sha256':ready['anatomy_manifest_sha256'],'donors':donors,
             'validator_sha256':digest(Path(__file__)),'count_rules_sha256':digest(roots.CODE/'data_checkout_uniform/final_state.py')}
    target=SCI/'final_state_verification.json'
    tmp=target.with_suffix('.building')
    tmp.write_text(json.dumps(summary,indent=2)+'\n')
    tmp.replace(target)
    return summary

if __name__=='__main__':
    run()
