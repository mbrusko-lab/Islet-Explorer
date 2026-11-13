"""Current complete tissue tile census with accepted per-image categorical marker states."""
import argparse
from pathlib import Path
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import shapely
import tifffile
from app_h6_h8_current_20261104 import APP,AUD,OUT,DATA,BY,SHARED,ENDO,PX,ROOT,donor_ids,tags,load_edge

GROUPS=json.loads((APP/'uniform_release.json').read_text())['label_groups']
REFERENCE=Path(json.loads((ROOT/'tmp/component-build-20261102-v2/build-config.json').read_text())['structure_source'])
ENDPOINTS=['small_beta_cluster_observed','small_beta_cluster_lower','small_beta_cluster_upper','small_beta_cluster_wholecells','small_beta_cluster_area','small_beta_islet','large_beta_islet','beta_single']

def census_for_case(case):
    tag=tags()[case];status={'Aab':'Aab+','ND':'ND','T1D':'T1D'}[tag.split('_')[0]]
    cells=pd.read_parquet(APP/'cell_types'/f'{case}.parquet')
    edge=load_edge(case)
    cells=cells.merge(edge[['object_id','edge_analysis_eligible','endocrine_object_id']],on='object_id',validate='1:1')
    assert len(cells)==int(edge.served.sum())
    flags=pd.read_parquet(SHARED/'edge/objects'/f'{case}.parquet')
    objects=pd.read_parquet(BY/f'{case}_geometry.parquet')
    objects=objects.merge(flags[['object_id','object_name','core_complete']],on='object_name',validate='1:1',how='outer',indicator=True)
    if not objects._merge.eq('both').all():raise ValueError(f'{tag} live geometry/edge inventory differs')
    objects=objects.drop(columns=['_merge']);objects['donor_status']=status
    audit=pd.read_csv(AUD/'objects.csv',usecols=['image','object_name','single_associated_cell_id'])
    single=audit[(audit.image==tag)&audit.single_associated_cell_id.notna()].set_index('object_name').single_associated_cell_id
    source_geoms=json.loads((REFERENCE/'islets'/f'{tag}.geojson').read_text())['features'];whole={f['properties']['name']:f['properties'].get('measurements',{}).get('Whole cells',np.nan) for f in source_geoms}
    objects['annotation_whole_cells']=objects.object_name.map(whole)
    cells['measured']=cells.edge_analysis_eligible
    cells['beta']=cells.measured & cells.phenotype.eq('Beta cell');cells['endocrine']=cells.measured & cells.phenotype.isin(ENDO)
    grouped=cells[cells.endocrine_object_id.notna()].groupby('endocrine_object_id').agg(measured_cells=('measured','sum'),n_beta=('beta','sum'),n_endocrine=('endocrine','sum'))
    source_counts=edge[edge.endocrine_object_id.notna()].groupby('endocrine_object_id').size().rename('source_cells')
    objects=objects.merge(grouped,left_on='object_id',right_index=True,how='left').merge(source_counts,left_on='object_id',right_index=True,how='left')
    for col in ['measured_cells','n_beta','n_endocrine','source_cells']:objects[col]=objects[col].fillna(0).astype(int)
    assoc=objects.object_name.map(single);elig=cells.set_index('object_id');ix=assoc.notna()
    assert ix.sum()==objects.object_class.eq('EndocrineSingle').sum()
    for field,target in [('measured','measured_cells'),('beta','n_beta'),('endocrine','n_endocrine')]:
        objects.loc[ix,target]=assoc[ix].map(elig[field]).fillna(False).astype(int)
    objects.loc[ix,'source_cells']=1
    objects['unknown_cells']=np.maximum(objects.source_cells-objects.measured_cells,objects.annotation_whole_cells.fillna(0)-objects.measured_cells).clip(lower=0).astype(int)
    cluster=objects.object_class.eq('EndocrineCluster');small=objects.n_endocrine.between(2,9);beta=objects.n_beta.gt(0)
    objects['small_beta_cluster_observed']=cluster&small&beta
    objects['small_beta_cluster_lower']=cluster&objects.n_endocrine.ge(2)&(objects.n_endocrine+objects.unknown_cells).le(9)&beta
    objects['small_beta_cluster_upper']=cluster&objects.n_endocrine.le(9)&(objects.n_endocrine+objects.unknown_cells).ge(2)&(beta|objects.unknown_cells.gt(0))
    objects['small_beta_cluster_wholecells']=cluster&objects.source_cells.between(2,9)&beta
    objects['small_beta_cluster_area']=cluster&objects.core_area_um2.lt(1000)&beta
    objects['small_beta_islet']=objects.object_class.eq('Islet')&small&beta
    objects['large_beta_islet']=objects.object_class.eq('Islet')&objects.n_endocrine.ge(10)&beta
    objects['beta_single']=objects.object_class.eq('EndocrineSingle')&beta
    tissue=shapely.from_wkb((BY/f'{case}_tissue.wkb').read_bytes());outline=shapely.from_wkb(objects.geometry_wkb.to_numpy())
    with tifffile.TiffFile(APP/'images'/f'{tag}.ome.tiff') as f:height,width=f.pages[0].imagelength*PX,f.pages[0].imagewidth*PX
    acquisition=shapely.box(0,0,width,height)
    valid=tissue.intersection(acquisition.buffer(-5)).difference(shapely.union_all(outline[~objects.core_complete]))
    shapely.prepare(valid)
    objects['density_eligible']=objects.core_complete&shapely.covers(valid,shapely.points(objects.centroid_x_um,objects.centroid_y_um))
    markers=['CK19_pos','panCK_pos','SMA_pos','VIM_pos']
    binary=pd.read_parquet(BY/f'{case}_binary_calls.parquet',columns=['object_id',*markers])
    cells=cells.merge(binary,on='object_id',validate='1:1')
    cells=cells.loc[cells.measured&shapely.covers(valid,shapely.points(cells.x_um,cells.y_um))].copy()
    cells['immune']=cells.phenotype.isin(GROUPS['immune'])
    cells['extraendocrine']=cells.endocrine_object_id.isna() & ~cells.object_id.isin(single)
    cells['field_marker_missing_cells']=cells.extraendocrine & cells[markers].isna().any(axis=1)
    cells['epithelial_positive_cells']=cells.extraendocrine & cells[['CK19_pos','panCK_pos']].eq(1).any(axis=1)
    cells['stromal_positive_cells']=cells.extraendocrine & cells[['SMA_pos','VIM_pos']].eq(1).any(axis=1)
    cells['extraendocrine_cells']=cells.extraendocrine.astype(int);cells['immune_cells']=cells.immune.astype(int)
    donor={'case_id':case,'donor_status':status,'geometric_objects':len(objects),'valid_tissue_area_mm2':valid.area/1e6,'full_tissue_area_mm2':tissue.area/1e6,'valid_tissue_cells':len(cells),'density_eligible_objects':int(objects.density_eligible.sum())}
    for endpoint in ENDPOINTS:donor[endpoint]=int(objects.loc[objects.density_eligible,endpoint].sum())
    frames=[]
    for grid in (100,200,400):
        nx,ny=int(np.ceil(width/grid)),int(np.ceil(height/grid));xx,yy=np.meshgrid(np.arange(nx),np.arange(ny));x,y=xx.ravel(),yy.ravel()
        boxes=shapely.box(x*grid,y*grid,(x+1)*grid,(y+1)*grid)
        areas=shapely.area(shapely.intersection(boxes,valid));keep=areas>1e-8
        tiles=pd.DataFrame(dict(case_id=case,donor_status=status,grid_um=grid,tile_x=x,tile_y=y,x_min_um=x*grid,y_min_um=y*grid,valid_area_um2=areas))
        cell_index=np.floor_divide(cells.y_um,grid).astype(int)*nx+np.floor_divide(cells.x_um,grid).astype(int)
        obj_index=np.floor_divide(objects.centroid_y_um,grid).astype(int)*nx+np.floor_divide(objects.centroid_x_um,grid).astype(int)
        for name in ['immune_cells','epithelial_positive_cells','stromal_positive_cells','field_marker_missing_cells','extraendocrine_cells']:
            tiles[name]=np.bincount(cell_index,weights=cells[name],minlength=nx*ny).astype(int)
        tiles['all_geometric_objects']=np.bincount(obj_index,minlength=nx*ny)
        for name in ENDPOINTS:
            eligible=objects.density_eligible
            tiles[name]=np.bincount(obj_index[eligible],weights=objects.loc[eligible,name],minlength=nx*ny).astype(int)
        tiles=tiles[keep].copy();tiles['tile_id']=str(case)+'_'+str(grid)+'_'+tiles.tile_x.astype(str)+'_'+tiles.tile_y.astype(str)
        for name in ['immune_cells','epithelial_positive_cells','stromal_positive_cells',*ENDPOINTS]:tiles[name+'_density_mm2']=1e6*tiles[name]/tiles.valid_area_um2
        for name in ENDPOINTS:assert int(tiles[name].sum())==donor[name]
        assert np.isclose(tiles.valid_area_um2.sum(),valid.area,rtol=1e-8)
        frames.append(tiles)
    objects.drop(columns='geometry_wkb').to_parquet(BY/f'{case}_census.parquet',index=False)
    pd.concat(frames,ignore_index=True).to_parquet(BY/f'{case}_tiles.parquet',index=False)
    return donor

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cases',type=int,nargs='*');p.add_argument('--workers',type=int,default=2);args=p.parse_args();cases=args.cases or donor_ids()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(census_for_case,cases):
            (BY/f"{result['case_id']}_census.json").write_text(json.dumps(result,indent=2)+'\n');print(result['case_id'],result['geometric_objects'],result['small_beta_cluster_observed'],flush=True)
