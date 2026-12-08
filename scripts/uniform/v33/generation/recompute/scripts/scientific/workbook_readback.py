"""Independent numerical verification of the eight workbook exports against final evidence."""
import os,sys
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[v]='1'
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib,json
from itertools import combinations
import numpy as np
import pandas as pd
import h5py
from scipy.stats import t,rankdata,ttest_ind,false_discovery_control
from sklearn.metrics.cluster import contingency_matrix
import roots;ROOT=roots.RUN;SCI=ROOT/'scientific';ANA=ROOT/'analysis';APP=ROOT/'analysis-source'
import object_calls
DEP=roots.KI67/'deployment'
E=['Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative']
G=['ND','Aab+','T1D']
def csv(name):return pd.read_csv(ANA/(name+'.csv'),float_precision='round_trip')
def wb(name):return csv('workbook_'+name)
def jsonin(p):return json.loads(p.read_bytes())
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def close(v,w):np.testing.assert_allclose(np.asarray(v,dtype=float),np.asarray(w,dtype=float),rtol=1e-9,atol=2e-10,equal_nan=True)
def caseid(tag):return int(tag.split('_')[1])
def status(tag):return 'Aab+' if tag.startswith('Aab') else tag.split('_')[0]
rawlevel=roots.DATA_CHECKOUT/'data/development/v33-pubapp-handoff/qupath-snapshot/review/phenotype_levels.csv'
if not rawlevel.is_file():rawlevel=roots.WORK_CHECKOUT/'data/development/v33-pubapp-handoff/qupath-snapshot/review/phenotype_levels.csv'
nki=pd.read_csv(rawlevel).query('marker=="Ki67"').set_index('image').level_raw
def donor(tag):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    f=tag+'.parquet'
    inv=pd.read_parquet(SCI/'inventory'/f,columns=['phenotype','public_broad_class','subtype_status','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible','Ki67_pos'])
    d=inv.loc[inv.edge_adjusted_physical_eligible].copy();assert d.index.is_unique
    broad=d.subtype_status.eq('undetermined')&d.public_broad_class.notna()
    assert not d.loc[broad,'phenotype'].isin(['Panel undetected','Unresolved identity']).any()
    assert d.loc[d.phenotype.isin(['Panel undetected','Unresolved identity']),'public_broad_class'].isna().all()
    obj=pd.read_parquet(SCI/'objects'/f,columns=['new_name','new_class','core_area_um2','corrected_core_complete'])
    obj=obj[obj.new_class.ne('EndocrineSingle')].copy()
    m=pd.read_parquet(SCI/'memberships'/f,columns=['cell_uuid','endocrine_object_uuid','region','edge_adjusted_physical_eligible'])
    m=m.loc[m.endocrine_object_uuid.isin(obj.index) & m.edge_adjusted_physical_eligible].copy()
    m['phen']=m.cell_uuid.map(d.phenotype);assert m.phen.notna().all()
    intra=m.loc[m.region.eq('core')];assert intra.cell_uuid.is_unique
    counts=pd.crosstab(intra.endocrine_object_uuid,intra.phen).reindex(obj.index,fill_value=0)
    four=counts.reindex(columns=E,fill_value=0);n=counts.sum(axis=1);pn=m.loc[m.region.eq('peri')].endocrine_object_uuid.value_counts().reindex(obj.index,fill_value=0)
    obj['n']=n;obj['pn']=pn;obj['four']=four.sum(axis=1);obj['fit']=obj.corrected_core_complete&obj.four.gt(0)&pn.gt(0)
    obs=wb('object_scores').set_index('object_uuid');selected=obj[obj.fit];ids=selected.index
    assert set(obs.index[obs.case_id==caseid(tag)])==set(ids)
    rows=obs.loc[ids];assert rows.donor_status.eq(status(tag)).all()
    assert rows.object_key.eq(selected.new_name).all() and rows.object_class.eq(selected.new_class).all()
    close(rows.area_um2,selected.core_area_um2);close(rows.n_intra_physical,selected.n);close(rows.n_peri_physical,selected.pn);close(rows.n_typed_intra_endocrine,selected.four)
    close(rows[['frac_alpha','frac_beta','frac_delta','frac_chga']],four.loc[ids].div(selected.four,axis=0))
    z=counts.loc[ids].copy();z['cluster']=rows.leiden_cluster
    cluster=z.groupby('cluster').sum();cluster['n_objects']=rows.leiden_cluster.value_counts();cluster['case_id']=caseid(tag)
    # The CHGA+ endpoint counts served objects. An object cut by the acquisition edge keeps its cells in the scientific
    # tables uncounted (owner, 2026-12-07); under the owner's rule its core is incomplete, and no counted object's is.
    edge=obj.index.intersection(object_calls.edge_cut(tag))
    if not object_calls.served():
        counted=obj.index.difference(edge).difference(object_calls.no_qc_endocrine_cell(tag))
        assert not obj.loc[edge,'corrected_core_complete'].any() and obj.loc[counted,'corrected_core_complete'].all(),tag
    c=four.drop(index=edge).sum();endpoints=[{'endpoint':'chga_hormone_negative','numerator':int(c.iloc[-1]),'denominator':int(c.sum())},{'endpoint':'unclassified','numerator':int(d.phenotype.eq('Panel undetected').sum()),'denominator':len(d)}]
    for e in endpoints:e.update(case_id=caseid(tag),donor_status=status(tag),percent=100*e['numerator']/e['denominator'])
    # Reconstruct calls from source REDSEA compartments and section thresholds, independently of the workbook's positive gates.
    profile=wb('marker_profiles');markers=sorted(set(profile.marker)-{'Ki67'});assert len(markers)==30
    lev=pd.read_csv(DEP/'assays'/(tag+'.scales.csv')).set_index('marker').loc[markers]
    names=[lev.at[k,'measurement']+'__'+k for k in markers]
    raw=pd.read_parquet(SCI/'measurements/redsea'/f,columns=names+['Nucleus__Ki67']).loc[d.index]
    nuc=raw.pop('Nucleus__Ki67');raw.columns=markers
    valid=raw.notna();positive=raw.gt(lev.level_raw,axis=1)&valid
    valid['Ki67']=d.edge_adjusted_nucleus_eligible&np.isfinite(nuc)
    positive['Ki67']=valid.Ki67&nuc.gt(nki.loc[tag])
    assert d.Ki67_pos.notna().equals(valid.Ki67)
    close(d.Ki67_pos.fillna(0),positive.Ki67)
    nn=valid.groupby(d.phenotype).sum();pos=positive.groupby(d.phenotype).sum();tot=d.phenotype.value_counts()
    per=nn.stack().rename('callable').to_frame().join(pos.stack().rename('positive')).rename_axis(['source_phenotype','marker']).reset_index();per['total_physical']=per.source_phenotype.map(tot);per['n_donors_callable']=per.callable.gt(0).astype(int)
    return tag,endpoints,cluster,per,{'physically_eligible':len(d),'broad_only':int(broad.sum()),'unclassified':int(d.phenotype.eq('Panel undetected').sum()),'unresolved':int(d.phenotype.eq('Unresolved identity').sum()),'missing_ki67_with_another_marker_positive':int(((~valid.Ki67)&positive[markers].any(axis=1)).sum())}

def ari(first,second):
    v=contingency_matrix(first,second)
    pairs=lambda n:np.sum(n*(n-1)/2)
    mixed=pairs(v);u=pairs(v.sum(axis=0));w=pairs(v.sum(axis=1));total=v.sum()*(v.sum()-1)/2
    chance=u*w/total;return (mixed-chance)/((u+w)/2-chance)
def main():
    ready=jsonin(ANA/'workbook_ready.json');proof=jsonin(SCI/'final_state_verification.json');assert proof['pass'] and len(proof['donors'])==20
    assert len(ready['files'])==8
    for filename,digest in ready['files'].items():assert sha(ANA/filename)==sha(APP/filename)==digest
    assert sha(ANA/'workbook_ready.json')==sha(APP/'workbook_ready.json')
    tags=sorted(p.stem for p in (SCI/'inventory').glob('*.parquet'));assert len(tags)==20
    with ProcessPoolExecutor(4) as ex:results=list(ex.map(donor,tags))
    ep=pd.DataFrame([x for _,e,*_ in results for x in e]);keys=['endpoint','case_id']
    w=wb('endpoints').set_index(keys).sort_index();e=ep.set_index(keys).sort_index()
    pd.testing.assert_index_equal(w.index,e.index);assert w.donor_status.equals(e.donor_status);close(w[['numerator','denominator','percent']],e[['numerator','denominator','percent']])
    allp=pd.concat([r[3] for r in results]).groupby(['source_phenotype','marker']).sum()
    marker=wb('marker_profiles').set_index(['source_phenotype','marker']).sort_index()
    pd.testing.assert_index_equal(allp.index,marker.index);close(marker[allp.columns],allp);close(marker.percent,100*allp.positive/allp.callable.replace(0,np.nan));close(marker.missing,allp.total_physical-allp.callable)
    display=marker.reset_index();assert np.array_equal(display.phenotype,display.source_phenotype.replace({'Panel undetected':'Unclassified'}))
    x=pd.concat([r[2] for r in results]).fillna(0)
    comp=wb('cluster_composition').set_index(['leiden_cluster','source_phenotype'])
    for cluster,by in x.groupby(level='cluster'):
        ph=by.drop(columns=['case_id','n_objects']);s=ph.sum();n=s.sum();endo=s[E].sum();out=comp.loc[cluster].loc[s.index]
        close(out.numerator,s);close(out.denominator,n);close(out.n_donors,ph.gt(0).sum());close(out.n_donors_total,len(by));close(out.n_objects,by.n_objects.sum());close(out.percent,100*s/n);close(out.endocrine_denominator,endo);close(out.loc[E,'percent_of_typed_endocrine'],100*s.loc[E]/endo)
        assert out.loc[~out.index.isin(E),'percent_of_typed_endocrine'].isna().all()
    o=wb('object_scores').set_index('object_uuid');dpt=csv('paga_dpt_by_object').set_index('object_uuid').loc[o.index]
    close(o[['pseudotime_raw','paga_cluster','paga_x','paga_y']],dpt[['pseudotime_raw','paga_cluster','paga_x','paga_y']]);close(o.pseudotime_rank,(rankdata(o.pseudotime_raw)-.5)/len(o))
    assert o.loc[o.is_dpt_root].index.tolist()==[ready['root_uuid']] and o.loc[o.is_dpt_root,'pseudotime_raw'].iat[0]==0
    d=wb('donor_scores').set_index('case_id').sort_index();meta=pd.read_csv(APP/'donor_metadata.csv').set_index('case_id').loc[d.index]
    close(meta.age_years_npod,d.age_years);assert d.sex.equals(meta.sex)
    for k,sub in o.groupby('case_id'):
        v=sub.pseudotime_raw;row=d.loc[k];assert sub.donor_status.eq(row.donor_status).all()
        close([row.n_objects,row.min_score,row.q25,row.median_score,row.q75,row.max_score],[len(v),*np.quantile(v,[0,.25,.5,.75,1])])
    model=wb('model'); contrasts=wb('contrasts'); omissions=csv('endpoint_contrasts_donor_omissions')
    for omitted in [None,*d.index]:
        q=d.drop(omitted) if omitted is not None else d
        mat=np.c_[np.ones(len(q)),q.donor_status.eq('Aab+'),q.donor_status.eq('T1D'),q.age_years,q.sex.eq('Male')].astype(float);y=q.median_score
        inv=np.linalg.inv(mat.T@mat);b=inv@mat.T@y.to_numpy();h=np.diag(mat@inv@mat.T);u=(y-mat@b)/(1-h);bread=inv@mat.T
        se=np.sqrt(np.diag(bread@(np.square(u.to_numpy())[:,None]*bread.T)));df=len(y)-len(b)
        rows=model[model.omitted_donor.isna() if omitted is None else model.omitted_donor.eq(omitted)].set_index('term_code').loc[['const','group_AAb','group_T1D','age_years','male']]
        close(rows.n_donors,len(y));close(rows.residual_df,df);close(rows.estimate,b);close(rows.ci_low,b-t.ppf(.975,df)*se);close(rows.ci_high,b+t.ppf(.975,df)*se);close(rows.p_value,2*t.sf(np.abs(b)/se,df))
        c=contrasts if omitted is None else omissions[omissions.omitted_donor.eq(omitted)];assert len(c)==6
        pv=[]
        for row in c.itertuples():
            a=ep.loc[ep.case_id.isin(q.index)&ep.endpoint.eq(row.endpoint)&ep.donor_status.eq(row.group_a),'percent'];b_=ep.loc[ep.case_id.isin(q.index)&ep.endpoint.eq(row.endpoint)&ep.donor_status.eq(row.group_b),'percent'];v=ttest_ind(a,b_,equal_var=False);ci=v.confidence_interval();pv.append(v.pvalue)
            assert G.index(row.group_a)>G.index(row.group_b)
            close([row.estimate_pp,row.ci_low_pp,row.ci_high_pp,row.p_value,row.n_group_a,row.n_group_b],[a.mean()-b_.mean(),ci.low,ci.high,v.pvalue,len(a),len(b_)])
        close(c.p_adj,false_discovery_control(pv,method='bh'))
    ref=pd.read_parquet(ANA/'composition-fits/reference.parquet').set_index('object_uuid');r=ready['selected_resolution'];close(o.umap1,ref.loc[o.index,'umap1']);close(o.umap2,ref.loc[o.index,'umap2']);close(o.leiden_cluster,ref.loc[o.index,f'leiden_{r}'])
    stability=wb('leiden_stability');assert len(stability)==100;assert set(stability.resolution)=={.3,.5,.8,1.};assert stability.selected.equals(stability.resolution.eq(r))
    for (kind,repl),g in stability.groupby(['perturbation','replicate']):
        lab=pd.read_parquet(ANA/'composition-fits'/f'{kind}-{repl}.parquet').set_index('object_uuid')
        subset=ref if kind=='seed' else ref.loc[ref.case_id.astype(int)!=int(repl)]
        assert set(lab.index)==set(subset.index)
        for row in g.itertuples():
            k=f'leiden_{row.resolution}';close([row.ari,row.n_shared,row.n_clusters],[ari(ref.loc[lab.index,k],lab[k]),len(lab),lab[k].nunique()])
    chosen=jsonin(ANA/'leiden_ready.json');graph=jsonin(ANA/'paga_ready.json')
    score={}
    for k,s in stability.groupby('resolution'):
        score[str(k)]=(s.loc[s.perturbation.eq('seed')&s.replicate.ne(0),'ari'].median()+s.loc[s.perturbation.eq('donor_omission'),'ari'].median())/2
    assert float(max(score,key=score.get))==r==chosen['selected_resolution'];assert graph['source_sha256']==sha(APP/'barlow_islet_features.csv')
    evidence={x[0]:x[4] for x in results}
    report={'pass':True,'workbook_ready_sha256':sha(ANA/'workbook_ready.json'),'workbook_files_sha256':ready['files'],'scientific_verification_sha256':sha(SCI/'final_state_verification.json'),'independent_donor_eligibility_identity_check':'All 20 final physical inventories were reopened; prior and current complete typed inventory data were equal outside five authorized parent/display fields in the independent final-science audit. The checksum-bound class census was also reproduced.','donor_cell_checks':evidence,'objects_by_uuid':len(o),'donors':len(d),'group_donor_counts':d.donor_status.value_counts().to_dict(),'endpoint_groups':{endpoint:g.donor_status.value_counts().to_dict() for endpoint,g in ep.groupby('endpoint')},'marker_profile_rows':len(marker),'cluster_profile_rows':len(comp),'cluster_selection_score':score,'selected_resolution':r,'composition_neighbors':chosen['n_neighbors'],'trajectory_neighbors':graph['n_neighbors'],'trajectory_metric':graph['feature_metric'],'trajectory_root':ready['root_uuid'],'raw_trajectory_features':graph['n_features'],'contrast_effects':contrasts[['endpoint','group_a','group_b','estimate_pp','ci_low_pp','ci_high_pp','p_value','p_adj']].to_dict('records'),'donor_omitted_contrasts':[{**dict(endpoint=eq,group_a=a,group_b=b_),**dict(minimum_pp=float(gr.estimate_pp.min()),maximum_pp=float(gr.estimate_pp.max()),minimum_q=float(gr.p_adj.min()),maximum_q=float(gr.p_adj.max()))} for (eq,a,b_),gr in omissions.groupby(['endpoint','group_a','group_b'])],'score_effects':model.loc[model.omitted_donor.isna(),['term_code','estimate','ci_low','ci_high','p_value']].to_dict('records'),'leiden_seed_and_omission_scope':{'random_seeds':[0,1,2,3,4],'canonical_seed':0,'replicate_resolution_metrics':len(stability),'selected_cluster_count':int(ref[f'leiden_{r}'].nunique()),'composition_metric':'Euclidean on four cohort-standardized endocrine fractions','composition_leiden_iterations':2,'trajectory_source_software':graph['software'],'composition_scanpy':chosen['software'],'trajectory_PAGA_leiden_resolution':graph['leiden_resolution']},'model':'Independent matrix solution reproduced all five coefficients and HC3 t intervals for the full model and all 20 donor omissions. Effects are raw score differences, age per year, with ND and female as reference. Model P values are exploratory and unadjusted.','contrasts':'Group A mean donor percentage minus group B mean, in percentage points. Welch intervals and BH across the six planned endpoint comparisons independently reproduced, including all 20 donor omissions.','held_out_scope':'All 20 donor-omitted compositional Leiden graphs and five canonical/random seeds were keyed by UUID and ARI independently recomputed. The OLS and endpoint omissions remove a donor from the summary model. The PAGA/diffusion scores are shared full-cohort scores; these omission checks do not estimate out-of-sample diffusion trajectories.','producer_sha256':sha(Path(__file__))};path=SCI/'workbook_readback.json';tmp=path.with_suffix('.writing.json');tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(path)
    print('Verified',len(marker),'calibrated marker rows;',len(comp),'cluster compositions;',len(o),'objects;',len(d),'donors;',sum(x['missing_ki67_with_another_marker_positive'] for x in evidence.values()),'Ki67-missing cells with observed positive alternative markers.',flush=True)
if __name__=='__main__':main()
