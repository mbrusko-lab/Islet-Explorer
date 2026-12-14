"""Seal cohort tables, verify the assay inputs and independently reconstruct native donor memberships and counts."""
from cohort import *
import copy
from collections import Counter
import verify_final_state as validator
import verify_final_distances as distvalidator
SOURCES=jd(OLD/'measurements/verification.json')
def verify_assays():
    dest=NEW/'measurements'
    for child in (OLD/'measurements').iterdir():
        if child.is_dir():share_dir(child,dest/child.name)
    rows=[]
    for row in SOURCES['donors']:
        tag=row['donor']; f=tag+'.parquet'
        cfg=jd(NEW/'anatomy_receipts'/(tag+'.json'))
        assert cfg['cells']==row['rows']
        for kind,rec in row['assays'].items():
            assert sha(dest/kind/f)==rec['output_sha256']
        assert sha(DEP/'assays'/f)==row['published_assay_sha256'] and sha(DEP/'assays'/(tag+'.scales.csv'))==row['display_scale_sha256']
        spec=STRUCT[tag]
        assert sha(DEP/'native-structures'/(tag+'.tsv.gz'))==spec['native_components_sha256']
        assay_inv=read(TYP/'inventory'/f,['edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible','Ki67_pos'])
        # The run's image edge: on an image whose field it corrects, the cells outside the corrected inset are not
        # analysis cells. Every other value is the sealed generation's.
        before=image_edges.refresh(read(BASE/'typing/inventory'/f,list(assay_inv)),tag)
        pd.testing.assert_frame_equal(assay_inv,before);physical=int(assay_inv.edge_adjusted_physical_eligible.sum())
        if tag in image_edges.corrected():row=dict(row,physical=physical,physical_on_the_audit_field=row['physical'])
        assert row['physical']==physical
        rows.append(row)
    v=copy.deepcopy(SOURCES)
    if image_edges.corrected():
        assert SOURCES['physical']==sum(r['physical'] for r in SOURCES['donors'])
        v.update(donors=rows,physical=sum(r['physical'] for r in rows),image_edge_sha256=image_edges.record_sha256())
    v.update(anatomy_manifest_sha256=sha(TYP/'anatomy/manifest.json'),typing_ready_sha256=sha(TYP/'READY.json'),source_measurement_verification_sha256=sha(OLD/'measurements/verification.json'),evidence='All donor and cell IDs and physical, nuclear and Ki67 gates are exact across the object-only change. Reopened the original three assay tables and the display assays and scales by SHA-256 for every donor.')
    writej(dest/'verification.json',v)
    print('MEASUREMENTS',len(rows),flush=True)
def active_lineage(lin, byid, calls, excluded):
    merges=calls.loc[calls.disposition.eq(object_calls.MERGED),'merged_into_uuid']
    lin=lin.copy()
    absorbed=lin.object_id.isin(merges.index)
    assert set(lin.loc[absorbed,'object_id'])==set(merges.index)
    lin.loc[absorbed,'object_id']=lin.loc[absorbed,'object_id'].map(merges).to_numpy()
    keep=~lin.object_id.isin(excluded)
    assert keep[absorbed].all()
    lin=lin.loc[keep].copy()
    assert set(lin.object_id)==set(byid.index)
    for col in ['new_name','new_class']:
        stale=lin[col].ne(lin.object_id.map(byid[col]))
        assert lin.loc[stale & ~absorbed.loc[lin.index],'object_id'].isin(calls.index[calls.class_changed]).all()
        lin.loc[stale,col]=lin.loc[stale,'object_id'].map(byid[col]).to_numpy()
    for col in ['image','new_name','new_class']:assert lin[col].eq(lin.object_id.map(byid[col])).all()
    return lin.drop_duplicates() if len(merges) else lin
def combine():
    tags=sorted(TBASE['donors'])
    rows=[jd(NEW/'receipts'/(tag+'.json')) for tag in tags]
    assert all(row['source_ready_sha256']==sha(TYP/'READY.json') for row in rows)
    obs=pd.concat([read(NEW/'objects'/(tag+'.parquet')).reset_index() for tag in tags],ignore_index=True)
    excluded=set(ROSTER.object_uuid)|{uid for tag in tags for uid in object_calls.unclassed(tag)}
    assert obs.object_id.is_unique and not obs.object_id.isin(excluded).any()
    save(obs,NEW/'features/core_peri_by_object.parquet',False)
    cov=pd.concat([read(NEW/'structure_coverage'/(tag+'.parquet')) for tag in tags],ignore_index=True)
    assert set(cov.object_id)==set(obs.object_id) and not cov.duplicated(['image','object_id','region','structure_mask']).any()
    save(cov,NEW/'features/structure_coverage.parquet',False)
    lin=active_lineage(read(OLD/'lineage/active_source_to_object.parquet'),obs.set_index('object_id'),object_calls.calls(),excluded)
    save(lin,NEW/'lineage/active_source_to_object.parquet',False)
    counts=pd.DataFrame([{k:v for k,v in r.items() if k not in ['files_sha256','retired','unclassed','class_changes','singles_given_their_cell_outline','acquisition_edge_cut','core_completeness_changes','image_edge']} for r in rows])
    counts['repaired_single']=counts.donor.map({tag:jd(OLD/'receipts'/(tag+'.json'))['repaired_single'] for tag in tags})
    tmp=NEW/'features/donor_census.partial.csv';counts.to_csv(tmp,index=False);tmp.replace(NEW/'features/donor_census.csv')
    active=obs.new_class.ne('EndocrineSingle');expect=expected_cohort()
    cohort={'islets':int(obs.new_class.eq('Islet').sum()),'clusters':int(obs.new_class.eq('EndocrineCluster').sum()),'singles':int((~active).sum()),'cell_outlines':int(counts.cells.sum()),'all_objects':len(obs),'islets_and_clusters':int(active.sum()),'eligible_intra_memberships_islets_clusters':int(obs.loc[active,'physical_core'].sum()),'eligible_peri_memberships_islets_clusters':int(obs.loc[active,'physical_peri'].sum()),'all_memberships_including_singles':int(counts.memberships.sum())}
    assert cohort==expect
    # Carry forward the native source interpretation and update measurements from the final intra membership.
    report_path=DEP/'analysis-source/macrophage_intra_reportability.csv'
    report=pd.read_csv(report_path).set_index('object_uuid',verify_integrity=True).loc[obs.object_id].copy()
    denom=obs.physical_core.to_numpy();mac=(obs['core_count__Macrophage_LGALS3+']+obs['core_count__Macrophage_LGALS3-']).to_numpy()
    val=np.divide(mac,denom,out=np.full(len(denom),np.nan),where=denom>0)
    # A reshaped Single holds one endocrine cell: its counts are measured again, and a review of its former outline's
    # macrophage fraction no longer applies, so it is a standard measured endpoint.
    reshaped=obs.object_id.isin(object_calls.calls().index[object_calls.calls().outline.eq('single_cell')]).to_numpy()
    # An object holding an intra cell outside the corrected inset of an image whose field the run corrects is cut by
    # the image edge and not served; its counts are measured again.
    recounted=obs.object_id.isin([u for r in rows for u in r.get('image_edge',{}).get('objects_with_newly_ineligible_intra_cells',[])]).to_numpy()
    assert obs.object_id[recounted].isin([u for t in tags for u in object_calls.edge_cut(t)]).all()
    member_delta=DELTA/'membership_delta.parquet'
    assert sha(member_delta)==jd(DELTA/'verification.json')['outputs'][member_delta.name]['sha256']
    membership=read(member_delta,['endocrine_object_uuid','source_region_key','edge_adjusted_physical_eligible'])
    changed_intra=membership.source_region_key.eq('core')&membership.edge_adjusted_physical_eligible
    keep=~reshaped&~recounted&~obs.object_id.isin(membership.loc[changed_intra,'endocrine_object_uuid']).to_numpy()
    np.testing.assert_array_equal(denom[keep],report.qc_eligible_intra_cells.to_numpy()[keep]);np.testing.assert_array_equal(mac[keep],report.qc_measured_intra_macrophages.to_numpy()[keep])
    np.testing.assert_allclose(val[keep],report.qc_measured_intra_macrophage_ratio.to_numpy()[keep],equal_nan=True)
    if reshaped.any():
        assert (denom[reshaped]<=1).all() and (mac[reshaped]==0).all()
        report.loc[reshaped,'intra_macrophage_reportability']='Standard measured endpoint'
        report.loc[reshaped,['intra_macrophage_review_status','intra_macrophage_review_reason']]=np.nan
    available=~report.intra_macrophage_reportability.eq('Source-reviewed unreportable').to_numpy()
    bio=np.where(available,val,np.nan);np.testing.assert_allclose(bio[keep],report.biological_intra_macrophage_fraction.to_numpy()[keep],equal_nan=True)
    if not object_calls.served():report['object_name']=obs.new_name.to_numpy();report['object_class']=obs.new_class.to_numpy()
    report['qc_eligible_intra_cells']=denom;report['qc_measured_intra_macrophages']=mac;report['qc_measured_intra_macrophage_ratio']=val;report['biological_intra_macrophage_fraction']=bio;report.index.name='object_uuid'
    rpath=NEW/'features/macrophage_intra_reportability.csv';report.reset_index().to_csv(rpath,index=False)
    replays={'source_sha256':sha(DEP/'structural-correction/verification.json'),'anatomy_sha256':sha(TYP/'anatomy/manifest.json'),'layers':LAYERS,'changed_contours':len(read(DELTA/'surviving_peri_contours.parquet')),'source_method':'Corrected registered native pixels, with PDPN as lymphatic mask in every donor. Changed object areas were measured from their final calibrated footprints. Equivalent pixel-run and GDAL polygon intersections were compared independently.','donors':{tag:jd(NEW/'anatomy_receipts'/(tag+'.json')) for tag in tags}}
    writej(NEW/'structure_verification.json',replays)
    rt=dict(typing_ready_sha256=sha(TYP/'READY.json'),anatomy_manifest_sha256=sha(TYP/'anatomy/manifest.json'),registered_structure_replay_sha256=sha(NEW/'structure_verification.json'),measurement_verification_sha256=sha(NEW/'measurements/verification.json'),object_table_sha256=sha(NEW/'features/core_peri_by_object.parquet'),donor_census_sha256=sha(NEW/'features/donor_census.csv'),structure_coverage_sha256=sha(NEW/'features/structure_coverage.parquet'),active_source_lineage_sha256=sha(NEW/'lineage/active_source_to_object.parquet'),macrophage_intra_reportability_sha256=sha(rpath),macrophage_interpretation_source_sha256=sha(report_path),objects=len(obs),cells=int(counts.cells.sum()),memberships=int(counts.memberships.sum()),eligible_pairs=int(counts.eligible_pairs.sum()),cohort=cohort,donor_receipts={tag:sha(NEW/'receipts'/(tag+'.json')) for tag in tags})
    writej(NEW/'READY.json',rt)
    print('COHORT',cohort,'eligible_pairs',rt['eligible_pairs'],flush=True)
ORIGINAL_EXCLUSIONS=validator.exclusions
def current_exclusions(tag,unused):
    retired,removed=ORIGINAL_EXCLUSIONS(tag,DEP/'endocrine-retirements/final-rims')
    return retired|set(ROSTER.loc[ROSTER.donor.eq(tag),'object_uuid'])|set(object_calls.unclassed(tag)),removed
def audit(tag):
    ready=jd(TYP/'READY.json');science=jd(NEW/'READY.json');physical=jd(NEW/'receipts'/(tag+'.json'));f=tag+'.parquet'
    validator.SCI=NEW;validator.FINAL=TYP/'inventory';validator.exclusions=current_exclusions;distvalidator.CACHE=NEW/'signed_distances'
    result=validator.check_donor((tag,TYP/'anatomy',ready,science))
    parity=read(NEW/'inventory'/f);typed=read(TYP/'inventory'/f)
    pd.testing.assert_frame_equal(parity[typed.columns],typed,check_dtype=False)
    baseline=image_edges.refresh(read(BASE/'typing/inventory'/f),tag)
    pd.testing.assert_frame_equal(typed.drop(columns=PARENT),baseline.drop(columns=PARENT),check_dtype=False)
    flags=pd.read_parquet(NEW/'memberships'/f,columns=['endocrine_object_uuid','cell_uuid','region','edge_adjusted_physical_eligible'])
    obj=read(NEW/'objects'/f,['new_class','eligible_pair_current']);use=flags.endocrine_object_uuid.isin(obj.index[obj.new_class.ne('EndocrineSingle')])&flags.edge_adjusted_physical_eligible
    result.update(intra_eligible=int((use & flags.region.eq('core')).sum()),peri_eligible=int((use & flags.region.eq('peri')).sum()),graph_eligible=int(obj.eligible_pair_current.sum()),unique_physical_cells=physical['physical'],changed_boundary_distances=physical['changed_boundary_distances'],physical_peri_contours_independently_reconstructed=result['peri_regions'])
    writej(NEW/'independent_receipts'/(tag+'.json'),result);print('VERIFIED',tag,flush=True)
    return result
def verify():
    ctx=multiprocessing.get_context('fork');tags=sorted(TBASE['donors'])
    with ProcessPoolExecutor(8,mp_context=ctx,initializer=init) as pool:rows=list(pool.map(audit,tags))
    expect=expected_cohort()
    assert sum(r['intra_eligible'] for r in rows)==expect['eligible_intra_memberships_islets_clusters'] and sum(r['peri_eligible'] for r in rows)==expect['eligible_peri_memberships_islets_clusters']
    assert jd(TYP/'verified_label_counts.json')['cohort']==jd(BASE/'typing/verified_label_counts.json')['cohort']
    report={'pass':True,'typing_ready_sha256':sha(TYP/'READY.json'),'scientific_ready_sha256':sha(NEW/'READY.json'),'anatomy_manifest_sha256':sha(TYP/'anatomy/manifest.json'),'donors':rows,'validator_sha256':sha(Path(validator.__file__)),'count_rules_sha256':sha(roots.CODE/'data_checkout_uniform/final_state.py'),'typed_label_counts_sha256':sha(TYP/'verified_label_counts.json'),'receipts_sha256':{r['donor']:sha(NEW/'independent_receipts'/(r['donor']+'.json')) for r in rows}}
    writej(NEW/'final_state_verification.json',report);print('VERIFIED COHORT',sha(NEW/'final_state_verification.json'),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['measurements','combine','verify']);args=parser.parse_args()
    {'measurements':verify_assays,'combine':combine,'verify':verify}[args.stage]()
