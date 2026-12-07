"""Fit the registered object embeddings and publish validated analytical inputs after the twelve exclusions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import os
import shutil
import sys
import anndata as ad
import numpy as np
import pandas as pd
from app_source_donors import BASE, PROJECT, ROOT, SCI, STAGE, SHARDS, dump, read, wait_file, producer, digest
import compile_cohort as registered
import roots
sys.path.insert(0, str(roots.CODE / "data_checkout_uniform"))
from verified_label_counts import census
from endocrine_composition import require_valid_composition
from single_object_census import current_table_file

AUDIT = ROOT / 'embedding-audit'


def feature_tables(tags, schema):
    frame = registered.collect(SHARDS, tags, 'features')
    assert frame.qupath_object_id.is_unique and len(frame) == 5011
    assert not frame.qupath_object_id.isin(pd.read_csv(ROOT/'retired_clusters.csv').object_uuid).any()
    named = frame[['n_core_' + c for c in producer.ENDO]].sum(axis=1)
    assert frame.n_endocrine_core.eq(named).all()
    assert frame.eligible_pair_current.eq(frame.core_complete & named.gt(0) & frame.total_cells_peri.gt(0)).all()
    extra = [prefix + label for label in schema['broad_only_to_native'] if label not in schema['terminal_to_native']
             for prefix in ['core_', 'peri_'] if prefix + label in frame]
    graph_frame = frame.drop(columns=extra)
    used, _ = registered.overlap.engine.phenotype_inputs(graph_frame)
    assert list(used) == read(BASE/'embedding-audit/actual_trajectory_features.json')['paga_phenotypes']
    features = registered.augment(graph_frame, SHARDS/'trajectory_cells')
    producer.atomic_csv(features, STAGE/'barlow_islet_features.csv')
    producer.atomic_csv(registered.collect(SHARDS,tags,'lookup'),STAGE/'islet_spatial_lookup.csv')
    dump(AUDIT/'actual_trajectory_features.json', {'composition':producer.ENDO,'paga_phenotypes':used,
         'eligible_pairs':int(frame.eligible_pair_current.sum()),'feature_sha256':digest(STAGE/'barlow_islet_features.csv'),
         'eligible_uuids':frame.loc[frame.eligible_pair_current,'qupath_object_id'].tolist()})
    return frame


def atlas_tables(tags, labels, frequencies, schema):
    atlas=ad.concat([ad.read_h5ad(SHARDS/(tag+'.h5ad')) for tag in tags],join='outer',merge='same')
    assert atlas.obs_names.is_unique and atlas.n_obs==5011
    atlas.obs.index.name=None
    for key,values in {'phenotype_names':labels,'public_broad_classes':schema['figure_classes'],
                       'endocrine_labels':producer.ENDO,'morphology_names':list(producer.a.MORPHOLOGY)}.items():
        atlas.uns[key]=np.asarray(values,dtype=object)
    atlas.uns.update(public_cell_label_schema=schema['schema'],public_cell_label_schema_sha256=digest(registered.CONTRACT),
                     endocrine_group_contract='named_four/1',reference_frequencies=frequencies,
                     case_to_imageid={str(int(t.split('_')[-1])):int(t.split('_')[-1]) for t in tags})
    eligibility=atlas.obs.eligible_pair_current.to_numpy(dtype=bool)
    assert np.isfinite(atlas.X).any(axis=1)[eligibility].all()
    fit,missing=producer.a.protein_fit_input(atlas[eligibility],True)
    fitted,info=registered.fit_embedding(fit,donor_correction='harmony')
    atlas=producer.a.restore_protein_inventory(atlas,fitted)
    dump(AUDIT/'protein.json',{'imputation':missing,'embedding':info})
    atlas,info=registered.composition.fit_composition_embedding(atlas,min_core_cells=1)
    np.testing.assert_array_equal(atlas.obs.in_composition_embedding,eligibility)
    dump(AUDIT/'composition.json',info)
    atlas.uns['data_provenance']={'version':'v33','typing_sha256':digest(ROOT/'typing/READY.json'),
        'scientific_sha256':digest(SCI/'READY.json'),'source_sha256':digest(Path(__file__)),
        'retired_roster_sha256':digest(ROOT/'retired_clusters.csv'),
        'composition_builder_sha256':digest(registered.SOURCE)}
    def store(name):
        final=STAGE/name
        partial=final.with_suffix('.next.h5ad')
        with ad.settings.override(allow_write_nullable_strings=True):
            atlas.write_h5ad(partial,compression='gzip')
        backed=ad.read_h5ad(partial,backed='r')
        try:
            assert backed.obs_names.equals(atlas.obs_names) and backed.shape==atlas.shape
        finally: backed.file.close()
        partial.replace(final)
    store('adata_ins_root.h5ad')
    for name, folder, cols in [('composition','comp',producer.a.COMP_COLS),('markers','markers',producer.a.MARKER_COLS),('targets','targets',producer.a.TARGET_COLS)]:
        registered.groovy(atlas,name,registered.collect(SHARDS,tags,folder),cols)
    store('islet_explorer.h5ad')
    neighbors=[c for c in atlas.obs if c.startswith(('peri_','immune_','enrich_z_','min_dist_','cd8_','tcell_','total_cells'))]
    producer.atomic_csv(atlas.obs[['islet_id','imageid','object_class',*neighbors]],STAGE/'neighborhood_metrics.csv')
    return int(eligibility.sum())


def combine_distance(tags,folder,filename):
    target=STAGE/filename; tmp=target.with_suffix('.next.csv')
    with tmp.open('w') as stream:
        for i,tag in enumerate(tags):
            pd.read_parquet(SHARDS/folder/(tag+'.parquet')).to_csv(stream,index=False,header=i==0)
    tmp.replace(target)


def checked_reportability(tags,baseline):
    path=BASE/'analysis-source/macrophage_intra_reportability.csv'
    assert digest(path)==baseline['sha256']
    previous=pd.read_csv(path)
    roster=pd.read_csv(ROOT/'retired_clusters.csv')
    old=previous.set_index(['donor','object_uuid'],verify_integrity=True)
    exclusions=pd.MultiIndex.from_frame(roster[['donor','object_uuid']])
    assert len(exclusions)==12 and old.loc[exclusions].qc_measured_intra_macrophage_ratio.eq(1).all()
    retained=old.drop(exclusions)
    current=[]
    for tag in tags:
        obj=pd.read_parquet(SCI/'objects'/(tag+'.parquet'),columns=['new_name','new_class','physical_core'])
        cells=pd.read_parquet(SCI/'inventory'/(tag+'.parquet'),columns=['assigned_core_uuid','edge_adjusted_physical_eligible','phenotype','subtype_status'])
        members=pd.read_parquet(SCI/'memberships'/(tag+'.parquet'),filters=[('region','==','core')])
        assert members.cell_uuid.is_unique
        parents=members.set_index('cell_uuid').endocrine_object_uuid.sort_index()
        pd.testing.assert_series_equal(parents,cells.assigned_core_uuid.dropna().sort_index(),check_dtype=False,check_names=False)
        phys=cells[cells.edge_adjusted_physical_eligible & cells.assigned_core_uuid.notna()]
        total=phys.assigned_core_uuid.value_counts().reindex(obj.index,fill_value=0)
        mac=phys.loc[phys.phenotype.isin(producer.MACRO) & phys.subtype_status.eq('assigned'),'assigned_core_uuid'].value_counts().reindex(obj.index,fill_value=0)
        np.testing.assert_array_equal(total,obj.physical_core)
        check=pd.DataFrame(dict(donor=tag,object_uuid=obj.index,object_name=obj.new_name,object_class=obj.new_class,
                             intra_cells=total,intra_macrophages=mac))
        current.append(check.reset_index(drop=True))
    current=pd.concat(current,ignore_index=True)
    require_valid_composition(current)
    out=current.set_index(['donor','object_uuid'],verify_integrity=True)
    assert out.index.sort_values().equals(retained.index.sort_values())
    src=retained.loc[out.index].copy()
    for dest,column in [('qc_eligible_intra_cells','intra_cells'),('qc_measured_intra_macrophages','intra_macrophages'),
                        ('object_name','object_name'),('object_class','object_class')]:
        np.testing.assert_array_equal(src[dest],out[column])
    ratio=out.intra_macrophages.div(out.intra_cells.where(out.intra_cells>0))
    np.testing.assert_allclose(src.qc_measured_intra_macrophage_ratio,ratio,equal_nan=True)
    src['qc_measured_intra_macrophage_ratio']=ratio
    frame=src.reset_index()[list(previous.columns)]
    target=STAGE/path.name
    producer.atomic_csv(frame,target)
    review=frame.intra_macrophage_reportability
    return {**baseline,'sha256':digest(target),'objects':len(frame),'typing_ready_sha256':digest(ROOT/'typing/READY.json'),
        'scientific_ready_sha256':digest(SCI/'READY.json'),'source_reviewed':int(review.str.startswith('Source-reviewed').sum()),
        'source_unreportable':int(review.eq('Source-reviewed unreportable').sum()),'source_reportable':int(review.eq('Source-reviewed reportable').sum()),
        'missing_denominator':int(ratio.isna().sum()),'raw_macrophage_only':int(ratio.eq(1).sum()),
        'biologically_reported_at_100_percent':int(frame.biological_intra_macrophage_fraction.eq(1).sum()),
        'authorized_retirement_roster_sha256':digest(ROOT/'retired_clusters.csv')}


def main():
    wait_file(SHARDS/'all_donors.json')
    wait_file(SCI/'READY.json')
    tags=sorted(read(SHARDS/'all_donors.json')['donors'])
    AUDIT.mkdir(exist_ok=True)
    refs=read(SHARDS/'reference_frequencies.json')
    labels,frequencies=producer.prepare_cohort(SCI)
    assert labels==refs['labels'] and frequencies==refs['frequencies']
    schema=producer.verified_labels(labels)
    with ThreadPoolExecutor(3) as pool:
        features=pool.submit(feature_tables,tags,schema)
        distance=pool.submit(combine_distance,tags,'distance','cell_distance.csv')
        kde=pool.submit(combine_distance,tags,'kde','signed_distance_kde.csv')
        eligible=atlas_tables(tags,labels,frequencies,schema)
        frame=features.result();distance.result();kde.result()
    assert eligible==int(frame.eligible_pair_current.sum())
    wait_file(SCI/'final_state_verification.json')
    proof=read(SCI/'final_state_verification.json')
    typed=ROOT/'typing/READY.json'
    assert proof['pass'] and proof['typing_ready_sha256']==digest(typed) and proof['scientific_ready_sha256']==digest(SCI/'READY.json')
    summary=read(BASE/'analysis-source/uniform_release.json')
    for name in ['donor_metadata.csv','protein_phenotype_rules.csv']:
        shutil.copyfile(BASE/'analysis-source'/name,STAGE/name)
    counts=census(typed.parent/'inventory',typed)
    dump(STAGE/'verified_cell_label_counts.json',counts)
    census_table=current_table_file(SHARDS,STAGE,tags)
    assert int(census_table.singles.sum())==4738
    pair_records=set(zip(frame.qupath_object_id,frame.islet_id))
    assert len(pair_records)==5011
    audit=read(BASE/'analysis-source/endocrine_object_audit.json')
    retired=set(pd.read_csv(ROOT/'retired_clusters.csv').object_uuid)
    audit['retained_uncertain']=[r for r in audit['retained_uncertain'] if r['object_id'] not in retired]
    audit['authorized_object_retirements']=sorted(retired)
    audit['retirement_roster_sha256']=digest(ROOT/'retired_clusters.csv')
    dump(STAGE/'endocrine_object_audit.json',audit)
    summary['endocrine_evidence'].update(retained_uncertain=len(audit['retained_uncertain']),audit_sha256=digest(STAGE/'endocrine_object_audit.json'))
    summary['macrophage_intra_reportability']=checked_reportability(tags,summary['macrophage_intra_reportability'])
    sig={'typing_ready_sha256':digest(typed),'scientific_ready_sha256':digest(SCI/'READY.json')}
    summary['single_object_census'].update(**sig,sha256=digest(STAGE/'endocrine_objects_by_donor.csv'))
    summary.update(**sig,objects=len(frame),eligible_pairs=eligible,embedding_objects=eligible,
                   independent_final_state_sha256=digest(SCI/'final_state_verification.json'),
                   source_object_features=digest(SCI/'features/core_peri_by_object.parquet'),
                   verified_cell_label_counts=counts,verified_cell_label_counts_sha256=digest(STAGE/'verified_cell_label_counts.json'),
                   object_retirements={'count':12,'roster_sha256':digest(ROOT/'retired_clusters.csv'),
                       'spatial_changes_sha256':digest(ROOT/'spatial_delta/verification.json')})
    dump(STAGE/'uniform_release.json',summary)
    print('Verified source for',len(frame),'objects and',eligible,'fitted UUIDs',flush=True)

if __name__=='__main__':
    main()
