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
census = roots.checkout_module("verified_label_counts").census  # this checkout's, with the run's image edge
from endocrine_composition import require_valid_composition
from single_object_census import current_table_file, schema as census_schema
import object_calls

AUDIT = ROOT / 'embedding-audit'
OBJECT_INVENTORY = ('Endocrine objects classed by their intra whole cells that pass cell QC and are typed Beta, Alpha, Delta '
                    'or CHGA+ hormone-negative, counted before the edge inset: one makes a Single; two or more make a Cluster, '
                    'or an Islet at a core area of at least 962 µm². Objects with none are not served. A Single holds one cell, '
                    'and its outline is that cell\'s whole-cell outline. Objects cut by the acquisition edge are not counted or '
                    'served. Graphs require a complete islet or cluster with at least one measured, named intra endocrine cell '
                    'and at least one measured peri cell.')


def owners():
    """Islets and Clusters the app serves: counted objects only."""
    return object_calls.counted_owners()


def not_served():
    """Objects the app does not serve: those without a class (no qualifying cell, or a staining artifact) and those cut
    by the acquisition edge."""
    calls = object_calls.calls()
    return set(calls.index[calls.counted_class.isna()])


CLASS_TYPES = {'Beta cell': 'qc_endocrine_Beta_cell', 'Alpha cell': 'qc_endocrine_Alpha_cell',
               'Delta cell': 'qc_endocrine_Delta_cell', 'CHGA+ hormone-negative': 'qc_endocrine_CHGAplus_hormone-negative'}


def object_class_table(census):
    """One row per served object with the counts that give its class, for the release builder and the app loader
    (app/shiny_app/R/object_class_rule.R). Objects without a qualifying cell and objects cut by the acquisition edge
    are not served and not listed."""
    calls = object_calls.calls()
    kept = calls.loc[calls.counted_class.notna()].copy()
    assert sorted(c.split('__', 1)[1] for c in calls if c.startswith('qc_endocrine__')) == sorted(CLASS_TYPES)
    # The served object as the scientific tables hold it: a Single that took its cell's outline has that outline's
    # area, and every Single holds one cell (owner, 2026-12-07).
    served = pd.concat([pd.read_parquet(SCI / 'objects' / (tag + '.parquet'),
                                        columns=['new_class', 'new_name', 'core_area_um2', 'reviewed_core_cells_all'])
                        for tag in sorted(kept.donor.unique())]).loc[kept.index]
    assert served.new_class.eq(kept.counted_class).all() and served.new_name.eq(kept.final_name).all()
    same = kept.outline.eq('object').to_numpy()
    np.testing.assert_array_equal(served.core_area_um2.to_numpy()[same], kept.core_area_um2.to_numpy()[same])
    table = pd.DataFrame({'case_id': kept.donor.str.rsplit('_', n=1).str[1].astype(int),
                          'object_uuid': kept.index.astype(str), 'object_name': kept.final_name.astype(str),
                          'object_class': kept.counted_class.astype(str), 'core_area_um2': served.core_area_um2.astype(float),
                          'intra_cells': served.reviewed_core_cells_all.astype('int64'),
                          'qc_endocrine_core_cells': kept.qc_endocrine_core_cells.astype('int64'),
                          **{dst: kept['qc_endocrine__' + src].astype('int64') for src, dst in CLASS_TYPES.items()}})
    singles = table.object_class.eq('EndocrineSingle')
    assert table.intra_cells[singles].eq(1).all() and table.intra_cells.ge(table.qc_endocrine_core_cells).all()
    table = table.sort_values(['case_id', 'object_uuid'], kind='stable').reset_index(drop=True)
    singles = table.object_class.eq('EndocrineSingle')
    by_donor = table.groupby('case_id').object_class.value_counts().unstack(fill_value=0)
    census = census.set_index('case_id')
    for column, cls in [('islets', 'Islet'), ('clusters', 'EndocrineCluster'), ('singles', 'EndocrineSingle')]:
        assert by_donor.get(cls, pd.Series(0, index=by_donor.index)).reindex(census.index, fill_value=0).eq(census[column]).all(), column
    for src, dst in CLASS_TYPES.items():
        typed = table.loc[singles & table[dst].eq(1)].groupby('case_id').size().reindex(census.index, fill_value=0)
        assert typed.eq(census['singles_' + src.replace(' ', '_').replace('+', 'plus')]).all(), src
    path = STAGE / 'endocrine_object_classes.csv'
    table.to_csv(path, index=False)
    reread = pd.read_csv(path, float_precision='round_trip')
    assert reread.core_area_um2.equals(table.core_area_um2) and len(reread) == len(table)
    return {'schema': 'pancfloyd.endocrine_object_classes/1', 'file': path.name, 'sha256': digest(path),
            'classified': len(table)}


def feature_tables(tags, schema):
    frame = registered.collect(SHARDS, tags, 'features')
    assert frame.qupath_object_id.is_unique and len(frame) == owners()
    assert not frame.qupath_object_id.isin(pd.read_csv(ROOT/'retired_clusters.csv').object_uuid).any()
    assert not frame.qupath_object_id.isin(not_served()).any()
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
    assert atlas.obs_names.is_unique and atlas.n_obs==owners()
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
    if not object_calls.served():
        atlas.uns['data_provenance']['object_call_sha256']=object_calls.receipt_sha256()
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
    calls=object_calls.calls()
    # Objects without a qualifying cell and objects cut by the acquisition edge are not served.
    gone=calls.counted_class.isna()
    removed=pd.MultiIndex.from_arrays([calls.donor[gone],calls.index[gone]],names=['donor','object_uuid'])
    retained=retained.drop(removed)
    current=[]
    for tag in tags:
        obj=pd.read_parquet(SCI/'objects'/(tag+'.parquet'),columns=['new_name','new_class','physical_core']).drop(index=object_calls.edge_cut(tag))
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
    # Names and classes are those of the served data except where the object call changed the class. A reshaped
    # Single holds one endocrine cell: its counts are measured again, and a review of its former outline's
    # macrophage fraction no longer applies, so it is a standard measured endpoint.
    uids=out.index.get_level_values('object_uuid')
    reshaped=uids.isin(calls.index[calls.outline.eq('single_cell')])
    stable=~uids.isin(calls.index[calls.class_changed])&~reshaped
    for dest,column in [('qc_eligible_intra_cells','intra_cells'),('qc_measured_intra_macrophages','intra_macrophages'),
                        ('object_name','object_name'),('object_class','object_class')]:
        np.testing.assert_array_equal(src[dest][stable],out[column][stable])
    ratio=out.intra_macrophages.div(out.intra_cells.where(out.intra_cells>0))
    np.testing.assert_allclose(src.qc_measured_intra_macrophage_ratio[~reshaped],ratio[~reshaped],equal_nan=True)
    if not object_calls.served():
        src['object_name']=out.object_name;src['object_class']=out.object_class
        assert out.intra_cells[reshaped].le(1).all() and out.intra_macrophages[reshaped].eq(0).all()
        for dest,column in [('qc_eligible_intra_cells','intra_cells'),('qc_measured_intra_macrophages','intra_macrophages')]:
            src.loc[reshaped,dest]=out.loc[reshaped,column].to_numpy()
        src.loc[reshaped,'biological_intra_macrophage_fraction']=ratio[reshaped].to_numpy()
        src.loc[reshaped,'intra_macrophage_reportability']='Standard measured endpoint'
        src.loc[reshaped,['intra_macrophage_review_status','intra_macrophage_review_reason']]=np.nan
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
        'authorized_retirement_roster_sha256':digest(ROOT/'retired_clusters.csv'),
        **({} if object_calls.served() else {'object_call_sha256':object_calls.receipt_sha256()})}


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
    assert int(census_table.singles.sum())==object_calls.counted_totals()['singles']
    pair_records=set(zip(frame.qupath_object_id,frame.islet_id))
    assert len(pair_records)==owners()
    audit=read(BASE/'analysis-source/endocrine_object_audit.json')
    retired=set(pd.read_csv(ROOT/'retired_clusters.csv').object_uuid)
    audit['retained_uncertain']=[r for r in audit['retained_uncertain'] if r['object_id'] not in retired|not_served()]
    if not object_calls.served():
        calls=object_calls.calls()
        for r in audit['retained_uncertain']:r['object_name']=calls.at[r['object_id'],'final_name']
    audit['authorized_object_retirements']=sorted(retired)
    audit['retirement_roster_sha256']=digest(ROOT/'retired_clusters.csv')
    dump(STAGE/'endocrine_object_audit.json',audit)
    summary['endocrine_evidence'].update(retained_uncertain=len(audit['retained_uncertain']),audit_sha256=digest(STAGE/'endocrine_object_audit.json'))
    summary['macrophage_intra_reportability']=checked_reportability(tags,summary['macrophage_intra_reportability'])
    sig={'typing_ready_sha256':digest(typed),'scientific_ready_sha256':digest(SCI/'READY.json')}
    summary['single_object_census'].update(**sig,sha256=digest(STAGE/'endocrine_objects_by_donor.csv'))
    if not object_calls.served():
        summary['single_object_census'].update(schema=census_schema(),objects=int(census_table.singles.sum()))
        summary.update(singles_counted_not_analysed=int(census_table.singles.sum()),object_inventory=OBJECT_INVENTORY,
                       object_call={'rule':object_calls.rule(),'receipt_sha256':object_calls.receipt_sha256(),
                                    **object_class_table(census_table),'no_qc_endocrine_cell':int(object_calls.calls().disposition.eq('no_qc_endocrine_cell').sum()),
                                    'staining_artifact':int(object_calls.calls().disposition.eq('staining_artifact').sum()),
                                    'acquisition_edge_cut':int(object_calls.calls().disposition.eq(object_calls.EDGE_CUT).sum()),
                                    'singles_given_their_cell_outline':int(object_calls.calls().outline.eq('single_cell').sum()),
                                    'class_changes':int(object_calls.calls().class_changed.sum())})
        assert summary['object_call']['classified']==object_calls.counted_totals()['all_objects']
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
