"""Join the two registered object graphs and estimate pre-specified donor-level exploratory outcomes."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import json
import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import t as student
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import roots;ROOT=roots.RUN;OUT=ROOT/'analysis';STAGE=ROOT/'analysis-source'
import object_calls
TERMS={'const':'Intercept (ND female, age 0 years)','group_AAb':'AAb+ vs ND','group_T1D':'T1D vs ND','age_years':'Age (per year)','male':'Male vs female'}
GROUPS=('ND','Aab+','T1D'); ENDO=('Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative')
FILES=('object_scores','donor_scores','model','leiden_stability','endpoints','contrasts','cluster_composition','marker_profiles')
def sha(p):return sha256(Path(p).read_bytes()).hexdigest()
def save(d,name):d.to_csv(OUT/(name+'.csv'),index=False)

def model_rows(donors):
    rows=[];metadata=[]
    for omit in [None,*donors.case_id]:
        x=donors if omit is None else donors[donors.case_id!=omit];good=x.dropna(subset=['median_score','age_years','sex','donor_status']).copy()
        assert good.sex.isin(['Female','Male']).all() and set(good.donor_status)==set(GROUPS)
        design=pd.DataFrame({'const':1.,'group_AAb':(good.donor_status=='Aab+').astype(float),'group_T1D':(good.donor_status=='T1D').astype(float),'age_years':good.age_years,'male':(good.sex=='Male').astype(float)},index=good.index)
        assert np.linalg.matrix_rank(design)==len(TERMS)
        m=sm.OLS(good.median_score,design).fit(cov_type='HC3',use_t=True);ci=m.conf_int()
        for term in design:
            rows.append(dict(term=TERMS[term],term_code=term,estimate=m.params[term],ci_low=ci.loc[term,0],ci_high=ci.loc[term,1],p_value=m.pvalues[term],omitted_donor='' if omit is None else omit,n_donors=len(good),residual_df=m.df_resid,method='Unweighted donor medians, OLS; HC3 t interval'))
        metadata.append(dict(omitted_donor='' if omit is None else omit,r_squared=m.rsquared,n_donors=len(good),n_missing=len(x)-len(good),excluded_missing='|'.join(x.loc[~x.case_id.isin(good.case_id),'case_id'].astype(str))))
    return pd.DataFrame(rows),pd.DataFrame(metadata)

def contrasts(d,omit=None):
    rows=[]
    for ep,g in d.groupby('endpoint'):
        for ref,test in combinations(GROUPS,2):
            a=g.loc[g.donor_status==test,'percent'].dropna();b=g.loc[g.donor_status==ref,'percent'].dropna();assert min(len(a),len(b))>=2
            va=a.var()/len(a);vb=b.var()/len(b);delta=a.mean()-b.mean();se=np.sqrt(va+vb)
            if se>0:
                df=(va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1));q=student.ppf(.975,df);p=2*student.sf(abs(delta)/se,df)
            else:
                df=np.inf;q=0.;p=1. if delta==0 else 0.
            rows.append(dict(endpoint=ep,group_a=test,group_b=ref,estimate_pp=delta,ci_low_pp=delta-q*se,ci_high_pp=delta+q*se,p_value=p,n_group_a=len(a),n_group_b=len(b),omitted_donor='' if omit is None else omit))
    frame=pd.DataFrame(rows);frame['p_adj']=multipletests(frame.p_value,method='fdr_bh')[1];return frame

def run():
    a=ad.read_h5ad(STAGE/'islet_explorer.h5ad');obs=a.obs.reset_index(drop=True).copy();assert len(obs)==object_calls.counted_owners() and obs.qupath_object_id.is_unique
    retirement=pd.read_csv(ROOT/'retired_clusters.csv');assert not set(obs.qupath_object_id)&set(retirement.object_uuid)
    ids=obs.qupath_object_id.astype(str);names=list(a.uns['phenotype_names']);counts=pd.DataFrame(np.asarray(a.obsm['phenotype_counts']),columns=names,index=ids);assert np.isfinite(counts).all().all() and (counts.to_numpy()==counts.to_numpy().astype(int)).all();counts=counts.astype(int)
    assert np.array_equal(counts.sum(axis=1),obs.total_cells_core)
    den=counts[list(ENDO)].sum(axis=1);assert np.array_equal(den.to_numpy(),obs.n_endocrine_core)
    diag=json.loads((OUT/'leiden_ready.json').read_text());trajectory=json.loads((OUT/'paga_ready.json').read_text());r=diag['selected_resolution'];plot=pd.read_csv(OUT/'paga_dpt_by_object.csv',float_precision='round_trip').set_index('object_uuid')
    features=STAGE/'barlow_islet_features.csv';h5=STAGE/'islet_explorer.h5ad';assert diag['source_sha256']==sha(h5) and trajectory['source_sha256']==sha(features)
    fitted=obs.in_composition_embedding.to_numpy(bool);assert set(ids[fitted])==set(plot.index) and np.array_equal(fitted,obs.eligible_pair_current)
    assert set(ids)==set(pd.read_csv(features,usecols=['qupath_object_id']).qupath_object_id)
    objects=pd.DataFrame(dict(object_uuid=ids,case_id=obs.imageid.astype(int),donor_status=obs.donor_status.astype(str),object_key=obs.base_islet_id.astype(str),object_class=obs.object_class.astype(str),area_um2=obs.core_area_um2,n_intra_physical=obs.total_cells_core,n_peri_physical=obs.total_cells_peri,n_typed_intra_endocrine=den.to_numpy(),core_complete=obs.core_complete.to_numpy(bool),fitted=fitted))
    objects['reason']=np.select([~objects.core_complete,objects.n_intra_physical.eq(0),objects.n_typed_intra_endocrine.eq(0),objects.n_peri_physical.eq(0)],['Incomplete intra','No physically eligible intra cell','No four-typed intra endocrine cell','No physically eligible peri cell'],default='Fitted');assert (objects.reason=='Fitted').equals(objects.fitted)
    save(objects,'object_score_eligibility');fit=objects[fitted].copy().set_index('object_uuid');fit['total_cells_core']=fit.n_intra_physical;fit['total_cells_peri']=fit.n_peri_physical;fit['is_dpt_root']=fit.index==trajectory['root_uuid'];assert fit.is_dpt_root.sum()==1
    fit=fit.join(plot[['pseudotime_raw','pseudotime_rank','paga_cluster','paga_x','paga_y']].rename(columns={'pseudotime_rank':'pseudotime_rank'}),validate='one_to_one');fit['leiden_cluster']=obs.loc[fitted,f'leiden_{r}'].astype(str).to_numpy();fit['umap1']=a.obsm['X_umap'][fitted,0];fit['umap2']=a.obsm['X_umap'][fitted,1]
    for lab,axis in zip(ENDO,['frac_alpha','frac_beta','frac_delta','frac_chga']):fit[axis]=counts.loc[fit.index,lab]/den.loc[fit.index]
    assert np.isfinite(fit[['pseudotime_raw','paga_x','paga_y','umap1','umap2']]).all().all();save(fit.reset_index(),'workbook_object_scores')
    pd.crosstab(fit.leiden_cluster,fit.paga_cluster).rename_axis('composition_leiden').to_csv(OUT/'composition_leiden_by_paga_state.csv')
    meta=pd.read_csv(STAGE/'donor_metadata.csv')[['case_id','age_years_npod','sex']].rename(columns={'age_years_npod':'age_years'});assert len(meta)==20 and meta.case_id.is_unique
    donor=fit.groupby(['case_id','donor_status']).agg(n_objects=('pseudotime_raw','size'),median_score=('pseudotime_raw','median'),q25=('pseudotime_raw',lambda v:v.quantile(.25)),q75=('pseudotime_raw',lambda v:v.quantile(.75)),min_score=('pseudotime_raw','min'),max_score=('pseudotime_raw','max')).reset_index().merge(meta,validate='one_to_one');assert len(donor)==20
    save(donor,'workbook_donor_scores');model,model_info=model_rows(donor);save(model,'workbook_model');save(model_info,'model_donor_covariate_completeness')
    bins=np.linspace(0.,1.,21);objd=fit.reset_index()[['case_id','donor_status','pseudotime_raw']].copy();objd['bin']=pd.cut(objd.pseudotime_raw,bins,labels=False,include_lowest=True);hist=objd.groupby(['case_id','bin'],observed=True).size().reindex(pd.MultiIndex.from_product([donor.case_id,range(20)],names=['case_id','bin']),fill_value=0).rename('n').reset_index();hist['score_from']=bins[hist.bin];hist['score_to']=bins[hist.bin+1];save(hist,'donor_score_histogram')
    core=counts.copy();core['case_id']=objects.case_id.to_numpy();core['donor_status']=objects.donor_status.to_numpy();by=core.groupby(['case_id','donor_status'])[list(ENDO)].sum();chga=by.reset_index()[['case_id','donor_status']].copy();chga['endpoint']='chga_hormone_negative';chga['numerator']=by[ENDO[-1]].to_numpy();chga['denominator']=by.sum(axis=1).to_numpy();chga['percent']=100*chga.numerator/chga.denominator
    # Recover the four endocrine donor counts independently from physical single-cell UUID memberships, of the served
    # objects: an object cut by the acquisition edge keeps its cells in the scientific tables uncounted.
    per_case=[]
    for f in sorted((ROOT/'scientific/drilldown').glob('*.parquet')):
        d=pd.read_parquet(f,columns=['object_id','cell_uuid','region','object_class','edge_adjusted_physical_eligible','phenotype']);intra=d.loc[d.region.isin(['core','intra']) & d.edge_adjusted_physical_eligible & d.object_class.isin(['Islet','EndocrineCluster']) & d.phenotype.isin(ENDO) & ~d.object_id.isin(object_calls.edge_cut(f.stem))]
        assert not intra.cell_uuid.duplicated().any();vec=intra.phenotype.value_counts().reindex(ENDO,fill_value=0);cid=int(f.stem.split('_')[1]);assert np.array_equal(vec,by.loc[cid].iloc[0]);per_case.append(cid)
    assert len(per_case)==20
    endpoint=pd.concat([pd.read_csv(OUT/'cell-profile-current/unclassified_by_donor.csv'),chga],ignore_index=True);assert len(endpoint)==40;save(endpoint,'workbook_endpoints');save(contrasts(endpoint),'workbook_contrasts');save(pd.concat([contrasts(endpoint[endpoint.case_id!=cid],cid) for cid in donor.case_id]),'endpoint_contrasts_donor_omissions')
    cluster=counts.loc[fit.index].join(fit[['case_id','leiden_cluster']]); bycluster=cluster.groupby(['leiden_cluster','case_id'])[names].sum();rows=[]
    for cl,g in bycluster.groupby(level='leiden_cluster'):
        vals=g.sum(axis=0);total=vals.sum();four=vals[list(ENDO)].sum()
        for phen in names:
            n=int(vals[phen]);rows.append(dict(leiden_cluster=cl,phenotype='Unclassified' if phen=='Panel undetected' else phen,source_phenotype=phen,percent=100*n/total,n_donors=int(g[phen].gt(0).sum()),n_donors_total=len(g),numerator=n,denominator=int(total),endocrine_denominator=int(four),percent_of_typed_endocrine=100*n/four if phen in ENDO else np.nan,n_objects=int((fit.leiden_cluster==cl).sum())))
    dot=pd.DataFrame(rows);assert np.allclose(dot.groupby('leiden_cluster').percent.sum(),100);save(dot,'workbook_cluster_composition');save(bycluster.reset_index(),'cluster_by_donor_intra_cell_counts')
    chga_clusters=dot.loc[dot.source_phenotype==ENDO[-1],['leiden_cluster','n_objects','numerator','endocrine_denominator','percent_of_typed_endocrine','n_donors','n_donors_total']].copy()
    pooled=100*chga_clusters.numerator.sum()/chga_clusters.endocrine_denominator.sum()
    chga_clusters['cohort_percent_of_fitted_typed_endocrine']=pooled
    chga_clusters['difference_from_cohort_pp']=chga_clusters.percent_of_typed_endocrine-pooled
    chga_clusters['interpretation']='Descriptive. The CHGA-positive hormone-negative fraction is one of four features fitted in this embedding.'
    save(chga_clusters.sort_values('percent_of_typed_endocrine',ascending=False),'chga_cluster_description')
    fi={('workbook_'+suffix+'.csv'):sha(OUT/('workbook_'+suffix+'.csv')) for suffix in FILES};raw={key:sha(p) for key,p in [('trajectory_features',features),('h5ad',h5),('retired_clusters',ROOT/'retired_clusters.csv'),('spatial_delta',ROOT/'spatial_delta/verification.json'),('donor_metadata',STAGE/'donor_metadata.csv'),('typing_ready',ROOT/'typing/READY.json'),('science_ready',ROOT/'scientific/READY.json'),('measured_marker_denominators',OUT/'cell-profile-current/receipt.json')]}
    ready=dict(files=fi,input_sha256=raw,paga_ready_sha256=sha(OUT/'paga_ready.json'),stability_ready_sha256=sha(OUT/'leiden_ready.json'),selected_resolution=r,root_uuid=trajectory['root_uuid'],root_islet_id=trajectory['root_islet_id'],root_donor=trajectory['root_case'],root_method=trajectory['root_method'],features=trajectory['features'],layout_key=trajectory['layout'],n_without_inputs=trajectory['n_without_inputs'],n_profiles=trajectory['n_profiles'],n_objects=len(objects),n_fitted=len(fit),n_donors=len(donor),physically_eligible_tissue_cells=int(endpoint.loc[endpoint.endpoint=='unclassified','denominator'].sum()),named_intra_endocrine_cells=int(chga.denominator.sum()),trajectory_description='Cross-sectional tissue similarity to donor-balanced beta-rich ND profiles. One median per donor in the exploratory model.',contrast_definition='Mean donor percentage in group_a minus group_b; pointwise Welch t 95% interval; BH over six pre-specified pairwise tests.',cluster_composition_denominator='All physically eligible intra cells of graph-fitted Islets/Clusters in the indicated composition Leiden cluster.',marker_denominator='Unique physically eligible tissue cells of the indicated source phenotype with a finite registered call for this variable. Ki67 uses its separate callable nuclear state.')
    dst=OUT/'workbook_ready.json';tmp=dst.with_suffix('.tmp');tmp.write_text(json.dumps(ready,indent=2)+'\n');tmp.replace(dst);print(json.dumps(ready,indent=2),flush=True)
if __name__=='__main__':run()
