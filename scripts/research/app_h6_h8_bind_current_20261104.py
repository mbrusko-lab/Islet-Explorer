"""Join fresh per-donor measurements to edge-corrected live objects and tissue tiles."""
import argparse,json
import numpy as np
import pandas as pd
from app_h6_h8_current_20261104 import APP,DATA,BY,OUT,SHARED,donor_ids

def combine(pattern):
    files=sorted(BY.glob(pattern));assert len(files)==20,(pattern,len(files))
    return pd.concat([pd.read_parquet(f) for f in files],ignore_index=True)

def bind_six(base):
    graph=combine('*_graphs.parquet');d=base.merge(graph.drop(columns=['case_id']),on='islet_id',validate='1:1')
    assert np.array_equal(d.n_endocrine_core,d.n_endocrine_nodes) and np.array_equal(d.n_beta_core,d.n_beta_nodes)
    d['eligible']=d.core_complete&d.neighborhood_complete_20&d.neighborhood_complete_100&d.combined_spatially_informative
    d['beta_fraction']=d.n_beta_nodes/d.n_endocrine_nodes;d['delta_fraction']=d.n_delta_nodes/d.n_endocrine_nodes
    d['other_endocrine_fraction']=(d.n_endocrine_nodes-d.n_beta_nodes-d.n_alpha_nodes-d.n_delta_nodes)/d.n_endocrine_nodes
    d['log_core_area']=np.log(d.core_area_um2);d['log_nearby_immune']=np.log1p(d.n_immune_nearby);d['log_core_immune']=np.log1p(d.n_immune_core)
    d['excess_percentage_points']=100*d.combined_excess;d['observed_adjacency_percent']=100*d.combined_observed;d['permuted_adjacency_percent']=100*d.combined_null_mean
    d.to_parquet(DATA/'h6_graph_objects.parquet',index=False);d[d.eligible].to_csv(DATA/'h6_model_cohort.csv',index=False)

def bind_seven(base):
    structures=combine('*_neurovascular.parquet');images=combine('*_historical_image.parquet')
    assert structures.islet_id.is_unique and images.islet_id.is_unique
    images=images.drop(columns=['case_id','donor_status']).add_prefix('image_').rename(columns={'image_islet_id':'islet_id'})
    d=base.merge(structures.drop(columns=['case_id']),on='islet_id',validate='1:1').merge(images,on='islet_id',validate='1:1')
    assert len(d)==len(base)
    for k in ['nerve_area_fraction','cd31_area_fraction','nerve_vessel_overlap','nerve_near_cd31_20um','nerve_near_cd31_10um','nerve_near_cd31_5um']:
        assert d[k].dropna().between(-1e-9,1+1e-9).all(),k
    d['eligible']=d.core_complete&d.neighborhood_complete_20;d['log_core_area']=np.log(d.core_area_um2);d['log_perimeter']=np.log(d.core_perimeter_um)
    d['log_nearby_immune_density']=np.log1p(1e6*d.n_immune_nearby/(d.core_area_um2+d.peri_area_um2));d['log1p_beta_density']=np.log1p(d.beta_density_mm2)
    d.to_parquet(DATA/'h7_geometry_objects.parquet',index=False);d[d.eligible].to_csv(DATA/'h7_model_cohort.csv',index=False)

def bind_eight(base):
    objects=combine('*_census.parquet');tiles=combine('*_tiles.parquet');donors=pd.DataFrame([json.loads(p.read_text()) for p in sorted(BY.glob('*_census.json'))]);assert len(donors)==20
    both=base[['islet_id','n_cells_core','n_endocrine_core','n_beta_core']].merge(objects[['islet_id','measured_cells','n_endocrine','n_beta']],on='islet_id',validate='1:1',how='left')
    assert np.array_equal(both.n_beta_core,both.n_beta) and np.array_equal(both.n_endocrine_core,both.n_endocrine) and np.array_equal(both.n_cells_core,both.measured_cells)
    geo=['umap_1','umap_2','pt_rank','pseudotime','leiden_0.5','in_composition_embedding']
    objects=objects.merge(base[['islet_id',*geo]],on='islet_id',how='left',validate='1:1');objects['in_composition_embedding']=objects.in_composition_embedding.eq(True)
    objects['tile_id']=objects.case_id.astype(str)+'_200_'+np.floor(objects.centroid_x_um/200).astype(int).astype(str)+'_'+np.floor(objects.centroid_y_um/200).astype(int).astype(str)
    fields=['valid_area_um2','small_beta_cluster_observed_density_mm2','immune_cells_density_mm2','epithelial_positive_cells_density_mm2','stromal_positive_cells_density_mm2']
    objects=objects.merge(tiles.loc[tiles.grid_um.eq(200),['tile_id',*fields]],on='tile_id',how='left',validate='m:1');assert objects.loc[objects.density_eligible,'valid_area_um2'].notna().all()
    counts=objects[objects.density_eligible].groupby('tile_id').agg(eligible_objects=('islet_id','size'),embedded_objects=('in_composition_embedding','sum'));counts['nonembedded_objects']=counts.eligible_objects-counts.embedded_objects
    tiles=tiles.merge(counts,left_on='tile_id',right_index=True,how='left');ix=tiles.grid_um.eq(200)
    for col in counts:tiles.loc[ix,col]=tiles.loc[ix,col].fillna(0)
    objects.to_parquet(DATA/'h8_full_object_census.parquet',index=False);objects.to_csv(DATA/'h8_full_object_census.csv',index=False)
    tiles.to_parquet(DATA/'h8_all_tissue_tiles.parquet',index=False);tiles.to_csv(DATA/'h8_all_tissue_tiles.csv',index=False);donors.to_csv(DATA/'h8_donor_census.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['H6','H7','H8']);opt=p.parse_args()
    if not (SHARED/'edge/edge_manifest.json').is_file():raise ValueError('Fresh edge audit is not complete')
    base=pd.read_parquet(SHARED/'objects.parquet');assert len(base)==4848
    {'H6':bind_six,'H7':bind_seven,'H8':bind_eight}[opt.stage](base)
