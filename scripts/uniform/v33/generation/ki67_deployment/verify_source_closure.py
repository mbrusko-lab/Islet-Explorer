"""Independently reconstruct each per-islet and per-donor export from final spatial membership and cell data."""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import shapely
import object_calls
from assemble_pubapp_sources import OUT,SCI,STAGE,SUMMARY,FLAGS,CONTEXT,a
from public_vocabulary import vocabulary
from final_state_guard import filehash,final_state
from verified_reference_tables import verify as verify_references
from build_scientific_inputs import RETIREMENTS

PARENTS=['assigned_core_uuid','display_parent','display_name','display_region','native_parent_kind']
IDENTITY=['phenotype','public_broad_class','subtype_status','subtype','identity_resolution','rule_version','broad_evidence_ref','evidence_ref']

def strings_equal(left,right,column):
    a=left.astype('string').fillna('').to_numpy();b=right.astype('string').fillna('').to_numpy()
    if not np.array_equal(a,b):raise ValueError(f'{column} differs in {np.count_nonzero(a!=b)} cell/object records')

def compare_cell_fields(frame,src):
    ref=src.loc[frame.index]
    for col in IDENTITY+PARENTS:
        strings_equal(frame[col],ref[col],col)

def served_view(tag,physical,spatial,members,obj,edge_cut):
    """The parent fields the app shows for each cell, rebuilt from the scientific tables. Owner, 2026-12-07: an object
    cut by the acquisition edge is not served. Its intra cells, and the band cells of an edge-cut Islet or Cluster, are
    shown with served objects only: a cell's served core parent, else the nearest served band (by distance to the
    band's core), else none; core for an Islet or Cluster, peri in a served band, else tissue. Every cell stays listed."""
    served=obj.drop(index=edge_cut)
    view=physical[PARENTS].copy()
    if not len(edge_cut):
        return view,pd.Index([])
    peri=members.loc[members.region.eq('peri')]
    cut=obj.index[obj.new_class.isin(['Islet','EndocrineCluster'])].intersection(edge_cut)
    zone=physical.index[physical.assigned_core_uuid.isin(edge_cut)].union(pd.Index(peri.loc[peri.endocrine_object_uuid.isin(cut),'cell_uuid'])).intersection(physical.index)
    geo=pd.read_parquet(SCI/'geometry'/(tag+'.parquet'),columns=['core_wkb'])
    near=peri.loc[peri.cell_uuid.isin(zone)&peri.endocrine_object_uuid.isin(served.index),['cell_uuid','endocrine_object_uuid']].copy()
    xy=spatial.loc[near.cell_uuid,['x_um','y_um']].to_numpy()/.3774
    near['d']=[shapely.from_wkb(w).distance(shapely.Point(x,y)) for w,(x,y) in zip(geo.loc[near.endocrine_object_uuid,'core_wkb'],xy)]
    nearest=near.sort_values(['d','endocrine_object_uuid']).groupby('cell_uuid').endocrine_object_uuid.first().reindex(zone)
    core=physical.loc[zone,'assigned_core_uuid'].where(lambda c:c.isin(served.index))
    named=core.where(core.isin(served.index[served.new_class.ne('EndocrineSingle')]))
    view.loc[zone,'assigned_core_uuid']=core
    view.loc[zone,'display_parent']=core.where(core.notna(),nearest)
    view.loc[zone,'native_parent_kind']=np.where(core.notna(),'core',np.where(nearest.notna(),'peri','tissue'))
    view.loc[zone,'display_region']=np.where(named.notna(),'core',np.where(nearest.notna(),'peri','tissue'))
    view.loc[zone,'display_name']=named.where(named.notna(),nearest).map(served.new_name)
    return view,zone

def donor(tag):
    case=int(tag.rsplit('_',1)[1]);file=tag+'.parquet'
    inv=pd.read_parquet(SCI/'inventory'/file)
    spatial=pd.read_parquet(SCI/'spatial_cells'/file)
    physical=inv.loc[inv.edge_adjusted_physical_eligible]
    members=pd.read_parquet(SCI/'memberships'/file)
    obj=pd.read_parquet(SCI/'objects'/file)
    edge_cut=pd.Index(object_calls.edge_cut(tag))
    view,zone=served_view(tag,physical,spatial,members,obj,edge_cut)
    listed=physical.copy();listed[PARENTS]=view
    active=obj.drop(index=edge_cut).loc[lambda o:o.new_class.isin(['Islet','EndocrineCluster'])]
    members=members.loc[members.edge_adjusted_physical_eligible & members.endocrine_object_uuid.isin(active.index)].copy()
    native=pd.read_parquet(OUT/'assays'/file)
    tissue=pd.read_csv(STAGE/'donors'/(str(case)+'.csv'),low_memory=False).set_index('cell_uuid')
    cells=pd.read_parquet(STAGE/'cell_types'/(str(case)+'.parquet')).set_index('object_id')
    assert tissue.index.is_unique and cells.index.is_unique and set(listed.index)==set(tissue.index)==set(cells.index)
    compare_cell_fields(tissue,listed);compare_cell_fields(cells,listed)
    edge_names=set(obj.loc[edge_cut,'new_name'])
    assert not tissue.display_name.isin(edge_names).any() and not tissue.display_parent.isin(edge_cut).any() and not tissue.assigned_core_uuid.isin(edge_cut).any()
    for name,axis in [('X_centroid','x_um'),('Y_centroid','y_um')]:
        np.testing.assert_allclose(tissue[name],spatial.loc[tissue.index,axis],atol=1e-6,rtol=0)
    # The served signed distances: none for a cell inside an Islet or Cluster cut by the image edge (and none to the
    # Islets for a cell inside a cut Islet); every other cell has its scientific distance.
    dist=pd.read_parquet(SUMMARY/'distance'/file).set_index('cell_uuid')
    assert dist.index.is_unique and set(dist.index)==set(listed.index)
    cut=obj.loc[edge_cut,'new_class'];unmeasured={}
    for column,classes in [('signed_dist',cut.index[cut.ne('EndocrineSingle')]),('signed_dist_islet',cut.index[cut.eq('Islet')])]:
        inside=physical.loc[dist.index,'assigned_core_uuid'].isin(classes).to_numpy()
        got=dist[column].to_numpy(dtype=float);want=spatial.loc[dist.index,column].to_numpy(dtype=float)
        assert np.isnan(got[inside]).all() and np.isfinite(want).all(),(tag,column)
        np.testing.assert_allclose(got[~inside],want[~inside],rtol=0,atol=1e-7)
        unmeasured[column]=int(inside.sum())
    expected_keys={str(case)+'_'+name:uid for uid,name in active.new_name.items()}
    cell_paths={p.stem:p for p in (STAGE/'cells').glob(str(case)+'_*.csv')}
    graph_paths={p.stem:p for p in (SUMMARY/'trajectory_cells').glob(str(case)+'_*.csv')}
    reference_context=pd.read_parquet(RETIREMENTS/'scientific/structure_context'/file).loc[spatial.index]
    for column in reference_context.columns.intersection(spatial.columns):
        pd.testing.assert_series_equal(spatial[column],reference_context[column],check_dtype=False)
    for col,dst in CONTEXT.items():
        uids=tissue.index
        np.testing.assert_allclose(tissue[dst],reference_context.loc[uids,col].fillna(0),equal_nan=True)
    assert set(expected_keys)==set(cell_paths)==set(graph_paths),(set(cell_paths)-set(expected_keys),set(expected_keys)-set(cell_paths))
    exports=[]
    for key,uid in expected_keys.items():
        f=pd.read_csv(cell_paths[key],low_memory=False)
        assert f.qupath_object_id.eq(uid).all()
        graph=pd.read_csv(graph_paths[key],low_memory=False)
        parent=f.loc[f.subtype_status.eq('assigned'),graph.columns]
        for c in graph.columns:
            if c.startswith('crossed_frac_'):
                got=pd.to_numeric(graph[c],errors='raise').to_numpy(dtype=float,na_value=np.nan)
                want=pd.to_numeric(parent[c],errors='raise').to_numpy(dtype=float,na_value=np.nan)
                np.testing.assert_allclose(got,want,atol=1e-10,rtol=0,err_msg=key+' '+c)
            else:strings_equal(graph[c],parent[c],c)
        exports.append(f)
    f=pd.concat(exports,ignore_index=True)
    k=['qupath_object_id','cell_region','cell_uuid']
    expected=members.rename(columns={'endocrine_object_uuid':'qupath_object_id','region':'cell_region'}).set_index(k)
    actual=f.set_index(k)
    assert actual.index.is_unique and expected.index.is_unique and actual.index.sort_values().equals(expected.index.sort_values())
    f=f.set_index('cell_uuid',drop=False);compare_cell_fields(f,listed)
    for c in FLAGS:
        np.testing.assert_array_equal(f[c],physical.loc[f.index,c])
    for c in ['Ki67_pos',*a.MARKERS]:
        if c=='Ki67_pos':ref=spatial.loc[f.index,c]
        else:ref=native.loc[f.index,c]
        np.testing.assert_allclose(f[c].to_numpy(dtype=float,na_value=np.nan),ref.to_numpy(dtype=float,na_value=np.nan),equal_nan=True,rtol=1e-7,atol=1e-7)
    for c,dest in CONTEXT.items():
        np.testing.assert_allclose(f[dest],spatial.loc[f.index,c].fillna(0),rtol=1e-7,atol=1e-7)
    core=f.loc[f.cell_region.eq('core')].copy();spec=vocabulary()[0]
    ids=pd.Index(active.index)
    specific=set(spec['terminal_to_native'])|set(spec['dispositions'])
    use=~(core.subtype_status.eq('undetermined')&core.public_broad_class.notna()&core.phenotype.isin(specific))
    for name in ['islet_explorer.h5ad','adata_ins_root.h5ad']:
        h=ad.read_h5ad(STAGE/name,backed='r');sub=h.obs.loc[h.obs.imageid.astype(int).eq(case)].copy()
        assert sub.qupath_object_id.is_unique and set(sub.qupath_object_id)==set(ids)
        uid=sub.qupath_object_id.to_numpy();indices=h.obs_names.get_indexer(sub.index)
        assert np.all(indices==np.sort(indices))
        for field in ['core','peri']:
            selected=f.loc[f.cell_region.eq(field)]
            region_counts=selected.groupby('qupath_object_id').size().reindex(uid,fill_value=0)
            np.testing.assert_array_equal(sub['total_cells_'+field],region_counts)
            for label in spec['figure_classes']:
                group=selected.loc[selected.public_broad_class.eq(label)].groupby('qupath_object_id').size().reindex(uid,fill_value=0)
                np.testing.assert_array_equal(sub['n_broad_'+field+'__'+label],group)
        columns=h.uns['phenotype_names'].tolist()
        counts=pd.crosstab(core.loc[use,'qupath_object_id'],core.loc[use,'phenotype']).reindex(index=uid,columns=columns,fill_value=0)
        np.testing.assert_array_equal(np.asarray(h.obsm['phenotype_counts'])[indices],counts)
        means=core.groupby('qupath_object_id')[list(h.var_names)].mean().reindex(uid)
        np.testing.assert_allclose(h.X[indices],means,rtol=1e-6,atol=1e-7,equal_nan=True)
        np.testing.assert_array_equal(sub.in_composition_embedding,active.loc[uid,'eligible_pair_current'])
        h.file.close()
    return {'donor':tag,'source_cells':len(tissue),'objects':len(active),'complete_core_peri_records':len(f),'parent_fields':PARENTS,
            'acquisition_edge_cut':len(edge_cut),'cells_shown_without_the_edge_cut_objects':len(zone),
            'cells_inside_an_edge_cut_object_without_a_signed_distance':unmeasured,
            'cell_csv_sha256':{k:filehash(v) for k,v in cell_paths.items()}}

def main():
    typing=OUT.parent/'typing/READY.json';binding=final_state(SCI,typing)
    manifest=json.loads((STAGE/'uniform_release.json').read_text())
    assert manifest['typing_ready_sha256']==filehash(typing) and manifest['independent_final_state_sha256']==binding
    assert json.loads((OUT/'cell_export_verification.json').read_text())['source_sha256']==filehash(typing)
    references=verify_references(STAGE,SCI,manifest)
    reportability=manifest['macrophage_intra_reportability']
    assert reportability['typing_ready_sha256']==filehash(typing) and reportability['scientific_ready_sha256']==filehash(SCI/'READY.json')
    assert reportability['sha256']==filehash(STAGE/reportability['file'])
    endpoint=pd.read_csv(STAGE/reportability['file'])
    assert endpoint.object_uuid.is_unique and len(endpoint)==reportability['objects']
    assert not endpoint.biological_intra_macrophage_fraction.eq(1.).any()
    assert endpoint.loc[endpoint.intra_macrophage_reportability.eq('Source-reviewed unreportable'),'biological_intra_macrophage_fraction'].isna().all()
    assert endpoint.qc_measured_intra_macrophage_ratio.eq(1).sum()==reportability['raw_macrophage_only']
    native=json.loads((RETIREMENTS/'native-verification/verification.json').read_text())
    assert len(native)==20 and all(r['inputs']['typing_ready_sha256']==filehash(typing) for r in native)
    grid_manifest=RETIREMENTS/'native-precision/readback.json'
    grid=json.loads(grid_manifest.read_text())
    assert grid['anatomy_manifest_sha256']==filehash(RETIREMENTS/'manifest.json')
    grids={r['donor']:r for r in grid['donors']}
    assert set(grids)=={r['donor'] for r in native}
    for record in native:
        tag=record['donor'];native_grid=grids[tag]
        assert record['inputs']['native_precision']==native_grid['file_sha256']==filehash(RETIREMENTS/'native-precision'/(tag+'.tsv.gz'))
        assert native_grid['geometry_sha256']==filehash(RETIREMENTS/'scientific/geometry'/(tag+'.parquet'))
        assert native_grid['cells']==record['reopened_cells']
        assert sum(r['objects'] for r in native_grid['regions'])==record['native_display_count']
        assert all(r['final_membership_differences']==0 for r in native_grid['regions'])
    tags=sorted(json.loads(typing.read_text())['donors'])
    with ThreadPoolExecutor(3) as pool:check=list(pool.map(donor,tags))
    assert final_state(SCI,typing)==binding
    proof={'pass':True,'typing_ready_sha256':filehash(typing),'scientific_ready_sha256':filehash(SCI/'READY.json'),
           'independent_final_state_sha256':binding,'uniform_release_sha256':filehash(STAGE/'uniform_release.json'),
           'donors':check,'active_h5ad_sha256':filehash(STAGE/'islet_explorer.h5ad'),'trajectory_h5ad_sha256':filehash(STAGE/'adata_ins_root.h5ad'),
           'graph_inputs_sha256':filehash(STAGE/'barlow_islet_features.csv'),
           'native_reopened_annotations_sha256':filehash(RETIREMENTS/'native-verification/verification.json'),
           'native_precision_manifest_sha256':filehash(grid_manifest),
           'native_rounded_border_corrections':sum(r['corrected_grid_cases'] for d in grid['donors'] for r in d['regions']),
           'native_final_cell_membership_differences':0,'macrophage_endpoint_sha256':reportability['sha256'],
           'reference_sha256':references}
    (OUT/'source_closure.json').write_text(json.dumps(proof,indent=2)+'\n')
if __name__=='__main__':main()
