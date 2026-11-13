#!/usr/bin/env python3
"""Read saved measurements; reproduce fits and add authorized diagnostic checks."""
from pathlib import Path
import hashlib
import json
import itertools
import warnings
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_residual_mpl')
import numpy as np
import pandas as pd
from scipy import stats
import scipy
import statsmodels.api as sm
from statsmodels.stats.oneway import anova_oneway
from residual_influence_common_20261106 import regression_diagnostics, donor_deletion_tests, donor_tests as common_donor_tests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'output/revised_hypotheses_20261106/h6_h8'
OUT=ROOT/'output/residual_influence_20261106/h6_h8'
GROUPS=['ND','Aab+','T1D']
CLASSES=['Islet','EndocrineCluster']
MODELS=[]; RESIDUALS=[]; NORMALITY=[]; TESTS=[]; DIAGNOSTICS=[]; COEFFICIENTS=[]; DELETIONS=[]
EXTENDED=False


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normality(x,meta,level):
    x=np.asarray(x,dtype=float)
    row=dict(meta,level=level,n=len(x),shapiro_w=np.nan,p_value=np.nan,reason='')
    if len(x)<3:row['reason']='Fewer than three observations'
    elif np.ptp(x)<=1e-12:row['reason']='Constant values'
    else:
        with warnings.catch_warnings(record=True) as ww:
            a=stats.shapiro(x)
        row.update(shapiro_w=float(a.statistic),p_value=float(a.pvalue))
        row['reason']='; '.join(str(w.message) for w in ww)
    NORMALITY.append(row)


def model(d,h,cl,endpoint,y,x,controls):
    for case,a0 in d.groupby('case_id',sort=True):
        a=a0.dropna(subset=[y,x,*controls]).copy()
        varying=[v for v in controls if len(a)>1 and a[v].std()>1e-12]
        variables=[x,*varying]
        meta=dict(hypothesis=h,object_class=cl,endpoint=endpoint,case_id=int(case),
                  donor_status=a0.donor_status.iloc[0])
        rec=dict(meta,n_objects=len(a),residual_df=len(a)-len(variables)-1,
                 controls=';'.join(varying),reason='',response=y,exposure=x)
        if len(a)<len(variables)+2:rec['reason']='Insufficient residual degrees of freedom'
        elif a[x].std()<=1e-12:rec['reason']='No exposure variation'
        else:
            X=sm.add_constant(a[variables]-a[variables].mean(),has_constant='add')
            if np.linalg.matrix_rank(X)<X.shape[1]:rec['reason']='Redundant varying predictors'
            else:
                fit=sm.OLS(a[y],X).fit()
                constant=bool(a[y].std()<=1e-12)
                ci=fit.conf_int().loc[x]
                rec.update(value=0. if constant else float(fit.params[x]),
                           lower=np.nan if constant else float(ci.iloc[0]),
                           upper=np.nan if constant else float(ci.iloc[1]),
                           standard_error=np.nan if constant else float(fit.bse[x]),constant_response=constant,
                           residual_ss=float(np.sum(fit.resid**2)),response_min=float(a[y].min()),
                           response_max=float(a[y].max()))
                labels=a[[c for c in ['case_id','donor_status','islet_id','object_name','tile_id'] if c in a]].copy()
                diag,rows,deleted,coefficients=regression_diagnostics(a[y],X,labels=labels,meta=meta,target=x,extended=EXTENDED)
                if EXTENDED:
                    deleted['record_index']=a.index
                    if 'full_design_identifiable_after_deletion' in deleted:
                        deleted=deleted.drop(columns=['coefficient_identifiable'],errors='ignore')
                    else:deleted=deleted.rename(columns={'coefficient_identifiable':'full_design_identifiable_after_deletion'})
                    DELETIONS.append(deleted)
                else:assert deleted.empty
                DIAGNOSTICS.append(diag);COEFFICIENTS.append(coefficients)
                rows['record_index']=a.index
                rows['observed']=a[y].to_numpy();rows['fitted']=fit.fittedvalues.to_numpy()
                rows['residual']=fit.resid.to_numpy();rows['exposure']=a[x].to_numpy()
                rows['residual_df']=rec['residual_df']
                RESIDUALS.append(rows)
                NORMALITY.append(dict(meta,level='within-donor model residuals',n=len(a),
                    shapiro_w=diag['shapiro_W'],p_value=diag['shapiro_p'],
                    reason='Constant response' if constant else 'Fewer than three residual degrees of freedom' if rec['residual_df']<3 else ''))
        MODELS.append(rec)


def reconstruct_models():
    h6=pd.read_csv(SOURCE/'data/h6_objects.csv')
    h7=pd.read_csv(SOURCE/'data/h7_objects.csv')
    for cl in CLASSES:
        d=h6[h6.object_class.eq(cl)]
        model(d,'H6',cl,'simple','beta_density_mm2','combined_pp',[])
        model(d,'H6',cl,'immune_adjusted','beta_density_mm2','combined_pp',['log_nearby_immune'])
        for comp in ['alpha','delta']:
            model(d,'H6',cl,comp+'_simple','beta_density_mm2',comp+'_pp',[])
        d=h7[h7.object_class.eq(cl)]
        variants={'primary':('image_nerve_near_cd31_20um',True),
                  'geometry20':('nerve_near_cd31_20um',False),
                  'geometry10':('nerve_near_cd31_10um',False),
                  'geometry5':('nerve_near_cd31_5um',False),
                  'gap43':('image_gap43_nerve_near_cd31_20um',True)}
        for name,(x,isimage) in variants.items():
            controls=[('image_' if isimage else '')+c+'_percent' for c in ['nerve_area_fraction','cd31_area_fraction']]+['log_nearby_immune_density']
            model(d,'H7',cl,name,'log1p_beta_density',x+'_percent',controls)
    d=pd.read_csv(SOURCE/'data/h8_continuous_inputs.csv')
    for variant,a in d.groupby('model',sort=False):
        for field in ['immune','epithelial','stromal']:
            controls=[c+'_log' for c in ['immune','epithelial','stromal'] if c!=field]+['area_log','missing_fraction']
            model(a,'H8','EndocrineCluster',variant+'_'+field+'_continuous','response',field+'_log',controls)
    result=pd.DataFrame(MODELS)
    prior=pd.read_csv(SOURCE/'audit/donor_model_status.csv')
    keys=['hypothesis','object_class','endpoint','case_id']
    merged=result.merge(prior,on=keys,suffixes=('_reproduced','_previous'),validate='one_to_one',how='outer',indicator=True)
    assert merged._merge.eq('both').all()
    assert (merged.n_objects_reproduced==merged.n_objects_previous).all()
    assert (merged.residual_df_reproduced==merged.residual_df_previous).all()
    assert merged.reason_reproduced.fillna('').eq(merged.reason_previous.fillna('')).all()
    valid=merged.value_previous.notna()
    err=np.abs(merged.loc[valid,'value_reproduced']-merged.loc[valid,'value_previous'])
    assert np.allclose(merged.loc[valid,'value_reproduced'],merged.loc[valid,'value_previous'],rtol=1e-9,atol=1e-8)
    result.to_csv(OUT/'data/model_reconstruction.csv',index=False)
    pd.DataFrame(DIAGNOSTICS).to_csv(OUT/'statistics/regression_diagnostics.csv',index=False)
    pd.concat(COEFFICIENTS,ignore_index=True).to_csv(OUT/'statistics/model_coefficients.csv',index=False)
    merged.to_csv(OUT/'audit/coefficient_comparison.csv',index=False)
    pd.concat(RESIDUALS,ignore_index=True).to_csv(OUT/'data/observations_fitted_residuals.csv.gz',index=False,compression='gzip')
    if EXTENDED:
        pd.concat(DELETIONS,ignore_index=True).to_csv(OUT/'data/object_deletion_diagnostics.csv.gz',index=False,compression='gzip')
    return result,dict(fitted_coefficients=int(valid.sum()),maximum_absolute_coefficient_error=float(err.max()),
                       all_fit_cohorts_identical=True,all_residual_degrees_of_freedom_identical=True)


def paired_reconciliation(values):
    f=pd.read_csv(SOURCE/'data/h8_donor_field_summaries.csv')
    keys=['model','field','case_id','donor_status']
    p=f.pivot(index=keys,columns='field_group',values='cluster_density_mm2').reset_index()
    p['endpoint']=p.model+'_'+p.field+'_paired'
    p['reproduced_value']=p.Higher-p.Lower
    q=p.merge(values[values.hypothesis.eq('H8') & values.kind.eq('paired')],on=['endpoint','case_id','donor_status'],validate='one_to_one')
    q['difference']=q.reproduced_value-q.value
    assert len(q)==420 and np.allclose(q.reproduced_value,q.value,atol=1e-10,rtol=1e-10)
    q.to_csv(OUT/'audit/h8_paired_summary_reproduction.csv',index=False)
    return {'paired_donor_differences':len(q),'maximum_absolute_paired_difference_error':float(q.difference.abs().max())}


def bh(p,m):
    p=np.asarray(p);order=np.argsort(p)
    out=np.empty(len(p));out[order]=np.minimum.accumulate((p[order]*m/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    return out


def donor_tests(values,analysis='full_population',with_parametric=False):
    for key,z in values.groupby(['hypothesis','object_class','endpoint'],sort=False):
        meta=z.iloc[0];groups={g:z[z.donor_status.eq(g)] for g in GROUPS}
        def add(test,comparison,p,stat,a,b=None,target='',estimate=np.nan,lower=np.nan,upper=np.nan,df1=np.nan,df2=np.nan):
            slots=int(meta.overall_slots if test in ['Kruskal–Wallis','Welch ANOVA'] else meta.pair_slots if test in ['Mann–Whitney U','Welch t-test'] else meta.within_slots)
            if np.isfinite(p):
                rec={k:meta[k] for k in ['hypothesis','object_class','endpoint','label','units','family','kind','primary']}
                rec.update(analysis=analysis,test=test,comparison=comparison,p_value=float(p),statistic=float(stat),
                    n_donors=len(a)+(len(b) if b is not None else 0),n_1=len(a),n_2=len(b) if b is not None else 0,
                    n_objects=int(a.n_objects.sum()+(b.n_objects.sum() if b is not None else 0)),planned_slots=slots,
                    test_target=target,estimate=estimate,lower=lower,upper=upper,df1=df1,df2=df2)
                TESTS.append(rec)
        for g,a in groups.items():
            x=a.value.to_numpy()
            if analysis=='full_population':
                normality(x,dict(hypothesis=key[0],object_class=key[1],endpoint=key[2],donor_status=g),'donor coefficients or paired differences')
            if len(a)<2 or meta.kind=='measurement':continue
            if np.any(np.abs(x)>1e-12):
                nz=x[x!=0]
                if len(nz)<=20:
                    ranks=stats.rankdata(abs(nz));total=float(ranks.sum());positive=float(ranks[nz>0].sum())
                    observed=min(positive,total-positive);sums=np.array([0.])
                    for rank in ranks:sums=np.r_[sums,sums+rank]
                    p=float(np.mean(np.minimum(sums,total-sums)<=observed+1e-12));statistic=observed
                    method='Exact signed-rank distribution; zero differences omitted'
                else:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        r=stats.wilcoxon(x,zero_method='wilcox',alternative='two-sided',method='approx')
                    p=float(r.pvalue);statistic=float(r.statistic);method='Normal approximation'
                add('Wilcoxon signed-rank',g+' versus zero',p,statistic,a,target='Symmetric donor-value distribution centered on zero; rank test, not mean test')
                TESTS[-1]['rank_method']=method
            if with_parametric and np.std(x,ddof=1)>1e-12:
                r=stats.ttest_1samp(x,0);se=stats.sem(x);half=stats.t.ppf(.975,len(x)-1)*se
                add('Paired t-test' if meta.kind=='paired' else 'One-sample t-test',g+' versus zero',r.pvalue,r.statistic,a,
                    target='Mean donor value is zero',estimate=float(x.mean()),lower=float(x.mean()-half),upper=float(x.mean()+half),df1=len(x)-1)
        if all(len(groups[g])>=2 for g in GROUPS):
            xs=[groups[g].value.to_numpy() for g in GROUPS]
            if np.ptp(np.concatenate(xs))>1e-12:
                r=stats.kruskal(*xs)
                add('Kruskal–Wallis','ND vs Aab+ vs T1D',r.pvalue,r.statistic,z,target='Donor-value rank distributions across diseases',df1=2)
            if with_parametric and all(np.var(x,ddof=1)>1e-20 for x in xs):
                r=anova_oneway(xs,use_var='unequal',welch_correction=True)
                add('Welch ANOVA','ND vs Aab+ vs T1D',r.pvalue,r.statistic,z,target='Mean donor values across diseases',df1=float(r.df_num),df2=float(r.df_denom))
        for ga,gb in itertools.combinations(GROUPS,2):
            a,b=groups[ga],groups[gb]
            if len(a)<2 or len(b)<2:continue
            x,y=a.value.to_numpy(),b.value.to_numpy()
            method='exact' if len(np.unique(np.r_[x,y]))==len(x)+len(y) and min(len(x),len(y))<=8 else 'asymptotic'
            r=stats.mannwhitneyu(x,y,alternative='two-sided',method=method)
            add('Mann–Whitney U',ga+' vs '+gb,r.pvalue,r.statistic,a,b,target='Relative ordering of donor values; not necessarily a difference in means')
            TESTS[-1]['rank_method']=method
            if with_parametric:
                vx=np.var(x,ddof=1)/len(x);vy=np.var(y,ddof=1)/len(y)
                if vx+vy>1e-24:
                    df=(vx+vy)**2/(vx*vx/(len(x)-1)+vy*vy/(len(y)-1));diff=x.mean()-y.mean()
                    half=stats.t.ppf(.975,df)*np.sqrt(vx+vy);r=stats.ttest_ind(x,y,equal_var=False)
                    add('Welch t-test',ga+' vs '+gb,r.pvalue,r.statistic,a,b,target='Difference in mean donor values',
                        estimate=float(diff),lower=float(diff-half),upper=float(diff+half),df1=float(df))


def omission_sensitivity(values):
    rows=[];allcases=values[['case_id','donor_status']].drop_duplicates()
    for _,z in values.groupby(['hypothesis','object_class','endpoint'],sort=False):
        first=z.iloc[0]
        meta={k:first[k] for k in ['hypothesis','object_class','endpoint','family','label','units','primary']}
        q=donor_deletion_tests(z,meta)
        # For a donor absent from an endpoint, retain that endpoint unchanged so
        # the complete family is compared under the same cohort-wide omission.
        for case,status in allcases.itertuples(index=False,name=None):
            if case not in set(z.case_id):
                extra=common_donor_tests(z,dict(meta,omitted_case_id=str(case),omitted_group=status))
                q=pd.concat([q,extra],ignore_index=True)
        if q.empty:continue
        if first.kind=='measurement':q=q[~q.kind.eq('within')].copy()
        q['planned_slots']=q.kind.map({'omnibus':int(first.overall_slots),'pair':int(first.pair_slots),'within':int(first.within_slots)})
        if first.kind=='paired':q.loc[q.test.eq('One-sample t-test'),'test']='Paired t-test'
        q['source_kind']=first.kind
        rows.append(q)
    result=pd.concat(rows,ignore_index=True)
    for _,a in result.groupby(['omitted_case_id','family','test'],sort=False):
        slots=a.planned_slots.unique();assert len(slots)==1 and len(a)<=slots[0]
        result.loc[a.index,'p_adjusted']=bh(a.p_value,int(slots[0]))
    result.to_csv(OUT/'statistics/donor_omission_sensitivity.csv',index=False)
    primary=result[result.primary.eq(True)&(result.kind.eq('omnibus')|result.comparison.eq('T1D versus zero'))].copy()
    primary.to_csv(OUT/'statistics/primary_and_T1D_donor_omissions.csv',index=False)
    summary=primary.groupby(['hypothesis','object_class','endpoint','test','comparison'],sort=False).agg(
        omissions=('omitted_case_id','size'),minimum_p=('p_value','min'),maximum_p=('p_value','max'),
        minimum_BH=('p_adjusted','min'),maximum_BH=('p_adjusted','max'),minimum_estimate=('estimate','min'),maximum_estimate=('estimate','max')).reset_index()
    summary.to_csv(OUT/'statistics/primary_omission_ranges.csv',index=False)
    return dict(donor_omission_comparisons=len(result),omitted_donors=int(result.omitted_case_id.nunique()))


def verify_influential_records():
    d=pd.read_csv(OUT/'data/object_deletion_diagnostics.csv.gz',low_memory=False)
    obs=pd.read_csv(OUT/'data/observations_fitted_residuals.csv.gz',low_memory=False)
    source={h:pd.read_csv(SOURCE/'data'/name) for h,name in [('H6','h6_objects.csv'),('H7','h7_objects.csv'),('H8','h8_continuous_inputs.csv')]}
    tiles=pd.read_csv(ROOT/'output/app_hypotheses_20261104/h6_h8/data/h8_all_tissue_tiles.csv')
    tiles=tiles.set_index(['grid_um','case_id','tile_id'])
    targets={'primary':'small_beta_cluster_observed','grid100':'small_beta_cluster_observed','grid400':'small_beta_cluster_observed',
             'identity_lower':'small_beta_cluster_lower','identity_upper':'small_beta_cluster_upper','wholecell':'small_beta_cluster_wholecells','area_size':'small_beta_cluster_area'}
    keys=['hypothesis','object_class','endpoint','case_id'];selected=[]
    for _,a in d.groupby(keys,sort=False):
        available=a[a.coefficient_change.notna()]
        if available.empty:continue
        selected.append(available.loc[[available.coefficient_change.abs().idxmax()]].assign(selection='Largest absolute single-record coefficient change'))
        if a.hypothesis.iloc[0]=='H6' and a.donor_status.iloc[0]=='T1D' and a.deleted_residual_df.iloc[0]==0:
            selected.append(a.assign(selection='All records in T1D H6 fit with one residual degree of freedom'))
    selected=pd.concat(selected,ignore_index=True)
    verified=[]
    for _,r in selected.iterrows():
        src=source[r.hypothesis].loc[int(r.record_index)]
        assert int(src.case_id)==int(r.case_id)
        record=r.to_dict();record['source_case_id_verified']=True
        if r.hypothesis in ['H6','H7']:
            assert str(src.object_name)==str(r.object_name)
            for c in ['object_name','n_beta_core','core_area_um2','beta_density_mm2','n_immune_nearby','n_endocrine_core',
                      'combined_excess','image_nerve_area_um2','image_cd31_area_um2','image_nerve_near_cd31_20um']:
                if c in src:record['source_'+c]=src[c]
            expected=float(src.n_beta_core)/(float(src.core_area_um2)/1e6)
            assert np.isclose(expected,src.beta_density_mm2,rtol=1e-10,atol=1e-8)
            record['count_area_density_verified']=True
        else:
            assert str(src.tile_id)==str(r.tile_id)
            raw=tiles.loc[(int(src.grid_um),int(src.case_id),src.tile_id)]
            target=targets[src.model];count=int(raw[target]);area=float(raw.valid_area_um2)/1e6
            assert np.isclose(count/area,src.response,rtol=1e-10,atol=1e-8)
            record.update(source_grid_um=int(src.grid_um),source_tile_id=src.tile_id,source_target=target,
                          source_target_count=count,source_valid_area_mm2=area,source_density=count/area,count_area_density_verified=True)
        verified.append(record)
    verified=pd.DataFrame(verified)
    verified.to_csv(OUT/'audit/influential_record_source_verification.csv',index=False)
    summary=pd.read_csv(OUT/'statistics/regression_diagnostics.csv')
    fields=['hypothesis','object_class','endpoint','case_id','donor_status','n','residual_df','max_leverage','max_cooks_distance',
            'deletion_min','deletion_max','deletion_sign_changes','deletion_inference_unavailable',
            'estimate','lower','upper','HC3_lower','HC3_upper','HC3_covariance_error','max_change_deletion_refit_error']
    summary[fields].to_csv(OUT/'statistics/influence_summary.csv',index=False)
    predictions=obs.groupby(keys+['donor_status'],sort=False).agg(
        records=('observed','size'),zero_observations=('observed',lambda x:int(x.eq(0).sum())),
        negative_fitted_values=('fitted',lambda x:int(x.lt(-1e-12).sum())),maximum_absolute_residual=('residual',lambda x:float(x.abs().max()))).reset_index()
    predictions.to_csv(OUT/'statistics/residual_record_summary.csv',index=False)
    coefficients=pd.read_csv(OUT/'statistics/model_coefficients.csv')
    scales=coefficients.groupby(keys,sort=False).HC3_SE.apply(lambda a:float((a*a).max())).reset_index(name='covariance_scale')
    covariance=summary.merge(scales,on=keys,validate='one_to_one')
    covariance['scaled_covariance_error']=covariance.HC3_covariance_error/covariance.covariance_scale
    assert covariance.scaled_covariance_error.dropna().max()<1e-10
    covariance[keys+['HC3_covariance_error','covariance_scale','scaled_covariance_error']].to_csv(OUT/'audit/HC3_covariance_validation.csv',index=False)
    return dict(verified_influential_records=len(verified),all_selected_record_counts_and_areas_verified=True,
        maximum_HC3_covariance_error=float(summary.HC3_covariance_error.max()),
        maximum_scaled_HC3_covariance_error=float(covariance.scaled_covariance_error.max()),
        maximum_object_deletion_refit_error=float(summary.max_change_deletion_refit_error.max()))


def paired_tile_influence():
    tiles=pd.read_csv(ROOT/'output/app_hypotheses_20261104/h6_h8/data/h8_all_tissue_tiles.csv')
    fields=pd.read_csv(SOURCE/'data/h8_donor_field_summaries.csv')
    cols={'immune':'immune_cells','epithelial':'epithelial_positive_cells','stromal':'stromal_positive_cells'}
    rows=[]
    for (variant,field,case),f in fields.groupby(['model','field','case_id'],sort=False):
        lower=f[f.field_group.eq('Lower')].iloc[0];higher=f[f.field_group.eq('Higher')].iloc[0]
        a=tiles[tiles.grid_um.eq(lower.grid_um)&tiles.case_id.eq(case)].copy()
        high=a[cols[field]+'_density_mm2'].gt(lower.cutoff_cells_mm2)
        area=a.valid_area_um2.to_numpy()/1e6;count=a[lower.target].to_numpy()
        assert int(count.sum())==int(lower.target_clusters+higher.target_clusters)
        assert abs(area.sum()-lower.valid_area_mm2-higher.valid_area_mm2)<1e-10
        full=higher.cluster_density_mm2-lower.cluster_density_mm2
        deleted=np.where(high,
            (higher.target_clusters-count)/(higher.valid_area_mm2-area)-lower.cluster_density_mm2,
            higher.cluster_density_mm2-(lower.target_clusters-count)/(lower.valid_area_mm2-area))
        q=a[['case_id','donor_status','tile_id','grid_um','valid_area_um2']].copy()
        q['endpoint']=variant+'_'+field+'_paired';q['field_group']=np.where(high,'Higher','Lower')
        q['cutoff_cells_mm2']=lower.cutoff_cells_mm2;q['target_clusters']=count
        q['full_difference']=full;q['single_tile_omitted_difference']=deleted;q['change']=deleted-full
        q['sign_changed']=np.sign(deleted)!=np.sign(full);rows.append(q)
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(OUT/'data/h8_paired_tile_omission.csv.gz',index=False,compression='gzip')
    summaries=[];selected=[]
    for (ep,case,status),a in d.groupby(['endpoint','case_id','donor_status'],sort=False):
        i=a.change.abs().idxmax();r=a.loc[i];selected.append(r)
        summaries.append(dict(endpoint=ep,case_id=case,donor_status=status,tiles=len(a),
            full_difference=float(a.full_difference.iloc[0]),minimum_single_tile_omitted=float(a.single_tile_omitted_difference.min()),
            maximum_single_tile_omitted=float(a.single_tile_omitted_difference.max()),sign_changes=int(a.sign_changed.sum()),
            largest_change_tile_id=r.tile_id,largest_absolute_change=float(abs(r.change)),
            tile_target_count=int(r.target_clusters),tile_valid_area_mm2=float(r.valid_area_um2/1e6)))
    pd.DataFrame(summaries).to_csv(OUT/'statistics/h8_paired_tile_influence_summary.csv',index=False)
    pd.DataFrame(selected).to_csv(OUT/'audit/h8_largest_change_tiles.csv',index=False)
    return dict(paired_tile_omission_records=len(d),paired_tile_summaries=len(summaries),
                paired_tile_field_cutoffs_and_assignments_fixed=True)


def verify_rank_tests():
    values=pd.read_csv(OUT/'data/donor_values_unchanged.csv');tests=pd.read_csv(OUT/'statistics/tests.csv');rows=[]
    for key,z in values.groupby(['hypothesis','object_class','endpoint'],sort=False):
        for _,r in common_donor_tests(z).iterrows():
            name={'Kruskal-Wallis':'Kruskal–Wallis','Mann-Whitney U':'Mann–Whitney U'}.get(r.test,r.test)
            if name not in ['Kruskal–Wallis','Mann–Whitney U','Wilcoxon signed-rank']:continue
            comparison=r.comparison.replace(' versus ',' vs ') if name=='Mann–Whitney U' else r.comparison
            a=tests[tests.hypothesis.eq(key[0])&tests.object_class.eq(key[1])&tests.endpoint.eq(key[2])&tests.test.eq(name)&tests.comparison.eq(comparison)&tests.analysis.eq('full_population')]
            if a.empty:
                assert z.kind.iloc[0]=='measurement' and name=='Wilcoxon signed-rank';continue
            assert len(a)==1
            rows.append(dict(hypothesis=key[0],object_class=key[1],endpoint=key[2],test=name,comparison=comparison,p_error=abs(float(a.p_value.iloc[0])-r.p_value)))
    q=pd.DataFrame(rows);assert q.p_error.max()<1e-12
    q.to_csv(OUT/'audit/shared_rank_test_verification.csv',index=False)
    return dict(shared_rank_tests_reproduced=len(q),maximum_shared_rank_p_error=float(q.p_error.max()))


def refresh_constant_reporting():
    """A constant response has an algebraic coefficient, not a zero-width CI."""
    d=pd.read_csv(OUT/'statistics/regression_diagnostics.csv');keys=['hypothesis','object_class','endpoint','case_id']
    constant=d.response_constant.eq(True)
    fields=[c for c in ['SE','lower','upper','p_value','HC3_SE','HC3_lower','HC3_upper','HC3_p'] if c in d]
    d.loc[constant,fields]=np.nan;d.to_csv(OUT/'statistics/regression_diagnostics.csv',index=False)
    c=pd.read_csv(OUT/'statistics/model_coefficients.csv')
    marks=d.loc[constant,keys].assign(constant=True)
    c=c.merge(marks,on=keys,how='left',validate='many_to_one')
    c.loc[c.constant.eq(True),[f for f in fields if f in c]]=np.nan
    c.drop(columns=['constant']).to_csv(OUT/'statistics/model_coefficients.csv',index=False)
    m=pd.read_csv(OUT/'data/model_reconstruction.csv')
    m.loc[m.constant_response.eq(True),['standard_error','lower','upper']]=np.nan
    m.to_csv(OUT/'data/model_reconstruction.csv',index=False)
    audit=pd.read_csv(OUT/'audit/coefficient_comparison.csv')
    audit.loc[audit.constant_response.eq(True),[c for c in ['lower_reproduced','upper_reproduced','standard_error_reproduced'] if c in audit]]=np.nan
    audit.to_csv(OUT/'audit/coefficient_comparison.csv',index=False)
    (OUT/'audit/constant_response_reporting_correction.json').write_text(json.dumps(dict(
        affected_models=int(constant.sum()),change='Undefined first-stage SE, CI and p are missing, rather than zero-width intervals.',
        algebraic_coefficients_retained=True,donor_primary_values_and_tests_unchanged=True,
        corrected_models=d.loc[constant,keys].to_dict('records')),indent=2)+'\n')
    return {'constant_response_reporting_corrected_models':int(constant.sum())}


def report_tables():
    t=pd.read_csv(OUT/'statistics/tests.csv');old=pd.read_csv(SOURCE/'statistics/tests.csv')
    q=t[t.primary.eq(True)&t.analysis.eq('full_population')&(t.comparison.eq('ND vs Aab+ vs T1D')|t.comparison.eq('T1D versus zero'))].copy()
    keys=['hypothesis','object_class','endpoint','test','comparison']
    columns=['p_value','p_adjusted','estimate','lower','upper']
    a=old[keys+columns].rename(columns={c:'previous_'+c for c in columns})
    q=q.merge(a,on=keys,how='left',validate='one_to_one')
    q['existing_primary_test_unchanged']=np.where(q.previous_p_value.notna(),np.isclose(q.p_value,q.previous_p_value,rtol=1e-9,atol=1e-10),False)
    q.to_csv(OUT/'statistics/primary_before_after_and_rank_companions.csv',index=False)
    if (OUT/'statistics/h8_paired_tile_influence_summary.csv').exists():
        d=pd.read_csv(OUT/'statistics/h8_paired_tile_influence_summary.csv');rows=[]
        for (ep,status),z in d.groupby(['endpoint','donor_status']):
            mean=z.full_difference.mean();n=len(z)
            rows.append(dict(endpoint=ep,donor_status=status,n_donors=n,full_mean=mean,
                minimum_mean_after_one_tile_omitted=mean+((z.minimum_single_tile_omitted-z.full_difference)/n).min(),
                maximum_mean_after_one_tile_omitted=mean+((z.maximum_single_tile_omitted-z.full_difference)/n).max()))
        pd.DataFrame(rows).to_csv(OUT/'statistics/h8_group_mean_single_tile_sensitivity.csv',index=False)


def figures():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                        'axes.spines.right':False,'svg.fonttype':'none'})
    r=pd.read_csv(OUT/'data/observations_fitted_residuals.csv.gz',low_memory=False)
    summaries=pd.read_csv(OUT/'statistics/regression_diagnostics.csv')
    manifest=[]
    specs=[('H6','Islet','immune_adjusted','Endocrine-adjacency model residuals — T1D islets','β cells/mm²'),
           ('H7','Islet','primary','Nerve–vessel proximity model residuals — T1D islets','ln(1 + β cells/mm²)'),
           ('H7','EndocrineCluster','primary','Nerve–vessel proximity model residuals — T1D endocrine clusters','ln(1 + β cells/mm²)'),
           ('H8','EndocrineCluster','primary_immune_continuous','Continuous tissue-field model residuals — T1D','Small β-bearing clusters/mm²')]
    for h,cl,ep,title,unit in specs:
        q=r[r.hypothesis.eq(h)&r.object_class.eq(cl)&r.endpoint.eq(ep)&r.donor_status.eq('T1D')]
        cases=sorted(q.case_id.unique())
        fig,axes=plt.subplots(2,3,figsize=(14,8.1));axes=axes.ravel()
        details=[]
        for ax,case in zip(axes,cases):
            d=q[q.case_id.eq(case)];s=summaries[summaries.hypothesis.eq(h)&summaries.object_class.eq(cl)&summaries.endpoint.eq(ep)&summaries.case_id.eq(case)].iloc[0]
            ax.scatter(d.fitted,d.residual,s=18 if len(d)<100 else 10,color='#34854f',alpha=.7,linewidths=.2,edgecolors='white')
            ax.axhline(0,color='#666666',lw=.8);ax.set_title('Donor '+str(int(case)))
            ax.set_xlabel('Fitted '+unit);ax.set_ylabel('Observed − fitted\n'+unit)
            details.append(f'Donor {case}: n={len(d)}, residual df={int(s.residual_df)}'+(f', Shapiro–Wilk W={s.shapiro_W:.4g}, p={s.shapiro_p:.4g}.' if np.isfinite(s.shapiro_p) else ', residual normality test omitted because '+('the response is constant.' if s.response_constant else 'fewer than three residual degrees of freedom remain.')))
        for ax in axes[len(cases):]:ax.set_visible(False)
        fig.suptitle(title,fontsize=16);fig.tight_layout(rect=[.02,0,.995,.96])
        stem=h.lower()+'_'+cl.lower()+'_t1d_residuals'
        png=OUT/'figures'/f'{stem}.png';svg=OUT/'figures'/f'{stem}.svg'
        fig.savefig(png,dpi=180);fig.savefig(svg);plt.close(fig)
        legend=('Each point is one existing '+('valid-area tile' if h=='H8' else 'eligible object')+'. Residuals equal observed minus fitted outcome from the unchanged full-population donor model. '
                'The horizontal line denotes zero residual. All records are displayed; separate panel ranges retain the original measurement units. '
                'Shapiro–Wilk values are descriptive diagnostics, not a rule for choosing or switching tests. Models with fewer than three residual degrees of freedom or constant outcomes have no residual-normality test. '
                'No observation or donor is removed. '+('This continuous field model is a sensitivity; the fixed paired field contrast remains the primary analysis. ' if h=='H8' else '')+' '.join(details))
        (OUT/'figures'/f'{stem}_legend.txt').write_text(legend+'\n')
        manifest.append(dict(hypothesis=h,object_class=cl,title=title,path=str(png),svg=str(svg),legend=legend,analysis=ep))
        if 'leverage' in r.columns:
            extended_figures(q,summaries,h,cl,ep,unit,cases,manifest)
    donor_comparison_figures(manifest)
    (OUT/'diagnostic_figure_manifest_all.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    main=[m for m in manifest if (m['hypothesis']!='H6' and m['path'].endswith('_residuals.png')) or
          (m['hypothesis']=='H6' and (m['path'].endswith('_influence.png') or m['path'].endswith('_ordinary_HC3.png'))) or
          (m['hypothesis']=='H8' and m['path'].endswith('_ordinary_HC3.png')) or m['path'].endswith('_rank_comparisons.png')]
    (OUT/'figure_manifest.json').write_text(json.dumps(main,indent=2,ensure_ascii=False)+'\n')


def donor_comparison_figures(manifest):
    values=pd.read_csv(OUT/'data/donor_values_unchanged.csv')
    tests=pd.read_csv(OUT/'statistics/tests.csv');tests=tests[tests.analysis.eq('full_population')]
    colors={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
    specs=[('H6','Islet','Immune-adjusted endocrine-adjacency association',[
               ('immune_adjusted','Islets','β-density coefficient\n(cells/mm² per percentage point excess adjacency)')]),
           ('H8','EndocrineCluster','Small β-bearing cluster-density differences between tissue fields',[
               ('primary_immune_paired','Immune fields','Higher − lower cluster density\n(clusters/mm² valid tissue)'),
               ('primary_epithelial_paired','Epithelial fields','Higher − lower cluster density\n(clusters/mm² valid tissue)'),
               ('primary_stromal_paired','Stromal fields','Higher − lower cluster density\n(clusters/mm² valid tissue)')])]
    for h,cl,title,panels in specs:
        fig,axes=plt.subplots(1,len(panels),figsize=(6.7 if len(panels)==1 else 15,6.5),squeeze=False)
        paragraphs=[]
        for panel,(ep,subtitle,ylabel) in enumerate(panels):
            ax=axes[0,panel];d=values[values.hypothesis.eq(h)&values.object_class.eq(cl)&values.endpoint.eq(ep)]
            t=tests[tests.hypothesis.eq(h)&tests.object_class.eq(cl)&tests.endpoint.eq(ep)]
            extrema=[];group_sizes=[]
            for i,g in enumerate(GROUPS):
                a=d[d.donor_status.eq(g)].sort_values('case_id');y=a.value.to_numpy();n=len(y)
                if n<2:continue
                half=stats.t.ppf(.975,n-1)*stats.sem(y);mean=float(y.mean())
                ax.scatter(i+np.linspace(-.14,.14,n),y,s=45,color=colors[g],alpha=.9,zorder=3,edgecolors='white',linewidths=.6)
                ax.errorbar(i,mean,yerr=half,fmt='_',markersize=19,color='#222222',capsize=5,lw=1.3,zorder=4)
                extrema.extend([float(y.min()),float(y.max()),mean-half,mean+half]);group_sizes.append(f'{g}: n={n}')
            ax.axhline(0,color='#999999',lw=.8,zorder=1);ax.set_xticks(range(3),GROUPS);ax.set_xlim(-.55,2.55)
            ax.set_ylabel(ylabel);ax.set_title(subtitle);ax.set_xlabel('Disease state')
            low,high=min(extrema),max(extrema);span=max(high-low,1e-5)
            rankpairs=t[t.test.eq('Mann–Whitney U')].copy();starred=rankpairs[rankpairs.p_adjusted.lt(.05)]
            for j,(_,row) in enumerate(starred.iterrows()):
                ga,gb=row.comparison.split(' vs ');x1,x2=GROUPS.index(ga),GROUPS.index(gb)
                yy=high+(.10+.14*j)*span
                ax.plot([x1,x1,x2,x2],[yy-.025*span,yy,yy,yy-.025*span],color='#333333',lw=.9)
                mark='***' if row.p_adjusted<.001 else '**' if row.p_adjusted<.01 else '*'
                ax.text((x1+x2)/2,yy+.012*span,mark,ha='center',va='bottom',fontsize=14)
            ax.set_ylim(low-.09*span,high+(.12+.14*len(starred))*span)
            details=[subtitle+'; '+', '.join(group_sizes)+'.']
            for test in ['Welch ANOVA','Kruskal–Wallis']:
                rr=t[t.test.eq(test)&t.comparison.eq('ND vs Aab+ vs T1D')]
                if len(rr):r=rr.iloc[0];details.append(f'{test}: p={r.p_value:.6g}, within-family BH={r.p_adjusted:.6g}.')
            for _,r in rankpairs.iterrows():details.append(f'{r.comparison}, Mann–Whitney p={r.p_value:.6g}, BH={r.p_adjusted:.6g}.')
            rr=t[t.test.isin(['One-sample t-test','Paired t-test'])&t.comparison.eq('T1D versus zero')]
            if len(rr):
                r=rr.iloc[0];details.append(f'T1D mean={r.estimate:.6g}, 95% CI [{r.lower:.6g}, {r.upper:.6g}]; {r.test.lower()} p={r.p_value:.6g}, BH={r.p_adjusted:.6g}.')
            rr=t[t.test.eq('Wilcoxon signed-rank')&t.comparison.eq('T1D versus zero')]
            if len(rr):r=rr.iloc[0];details.append(f'T1D signed-rank p={r.p_value:.6g}, BH={r.p_adjusted:.6g}.')
            paragraphs.append(' '.join(details))
        fig.suptitle(title,fontsize=16);fig.tight_layout(rect=[.015,0,1,.94])
        stem=h.lower()+'_'+cl.lower()+'_rank_comparisons';png=OUT/'figures'/f'{stem}.png';svg=OUT/'figures'/f'{stem}.svg'
        fig.savefig(png,dpi=180);fig.savefig(svg);plt.close(fig)
        definition=('Each donor coefficient is from the existing two-predictor regression of core β-cell density on excess β–α/δ adjacency and ln(1+nearby immune count). Excess adjacency is the observed edge fraction minus its mean over the existing 1,999 composition-preserving label permutations, expressed in percentage points. The current graph eligibility and all eligible donors are unchanged. ' if h=='H6' else
            'The target is an accepted endocrine cluster with 2–9 typed endocrine core cells and at least one accepted β cell. Each donor value is the existing higher-minus-lower cluster density, calculated as summed target count/summed valid tissue area in each field. Field categories use each donor’s original median, with ties lower. Immune fields use accepted immune-cell density; epithelial fields use CK19-or-panCK-positive extraendocrine cell density; stromal fields use SMA-or-VIM-positive extraendocrine cell density. Immune is primary; epithelial and stromal fields are secondary. These are relative within-donor field categories, not a shared absolute exposure threshold. ')
        legend=definition+'Dots are donors; horizontal means and 95% t confidence intervals are unchanged from the mean-based analysis. Rank tests assess distributions/orderings and are companion analyses, not replacements for tests of means. Asterisks show within-family BH-adjusted Mann–Whitney pairs (*<.05, **<.01, ***<.001); the separate ten-hypothesis adjustment is reported in the primary inventory. No data point is removed. '+' '.join(paragraphs)
        (OUT/'figures'/f'{stem}_legend.txt').write_text(legend+'\n')
        manifest.append(dict(hypothesis=h,object_class=cl,title=title,path=str(png),svg=str(svg),legend=legend,analysis='Donor rank companions'))


def extended_figures(q,summaries,h,cl,ep,unit,cases,manifest):
    class_name='islets' if cl=='Islet' else 'endocrine clusters'
    descriptors={'H6':'Adjacency','H7':'Proximity','H8':'Continuous tissue-field'}
    for mode in ['qq','influence','ordinary_HC3']:
        fig,axes=plt.subplots(2,3,figsize=(14,8.1));axes=axes.ravel();notes=[]
        for ax,case in zip(axes,cases):
            d=q[q.case_id.eq(case)];s=summaries[summaries.hypothesis.eq(h)&summaries.object_class.eq(cl)&summaries.endpoint.eq(ep)&summaries.case_id.eq(case)].iloc[0]
            ax.set_title('Donor '+str(int(case)))
            if mode=='qq':
                if np.ptp(d.residual)>1e-12:
                    (theoretical,ordered),(slope,intercept,_)=stats.probplot(d.residual,dist='norm')
                    ax.scatter(theoretical,ordered,s=17,color='#34854f',alpha=.75)
                    ax.plot(theoretical,intercept+slope*theoretical,color='#555555',lw=.8)
                    ax.set_xlabel('Theoretical normal quantile');ax.set_ylabel('Ordered residual\n'+unit)
                else:
                    ax.text(.5,.5,'Constant response',ha='center',va='center',transform=ax.transAxes);ax.set_axis_off()
                notes.append(f'Donor {case}: n={int(s.n)}, residual df={int(s.residual_df)}.')
            elif mode=='influence':
                if np.isfinite(d.standardized_residual).any():
                    colors=np.where(d.cook_flag,'#bb4938','#34854f')
                    ax.scatter(d.leverage,d.standardized_residual,c=colors,s=20,alpha=.75,linewidths=.3,edgecolors='white')
                    ax.axhline(0,color='#666666',lw=.7)
                    # The conventional guide can exceed 1 for very small fits.
                    guide=float(d.leverage_reference.iloc[0])
                    if guide<=1:ax.axvline(guide,color='#888888',linestyle=':',lw=.8)
                    ax.set_xlabel('Leverage');ax.set_ylabel('Standardized residual')
                    if h=='H6':
                        row=d.loc[d.cooks_distance.idxmax()]
                        name=str(row.object_name) if pd.notna(row.get('object_name')) else str(row.get('islet_id',''))
                        ax.annotate(name,(row.leverage,row.standardized_residual),fontsize=8,ha='right',xytext=(-4,7),textcoords='offset points')
                else:
                    ax.text(.5,.5,'Constant response',ha='center',va='center',transform=ax.transAxes);ax.set_axis_off()
                notes.append(f'Donor {case}: residual df={int(s.residual_df)}, maximum leverage={s.max_leverage:.4g}, maximum Cook distance={s.max_cooks_distance:.4g}, Cook reference=4/{int(s.n)}.')
            else:
                if s.response_constant:
                    ax.text(.5,.5,'Constant response\nHC3 interval not calculated',ha='center',va='center',transform=ax.transAxes);ax.set_axis_off()
                else:
                    for i,(lab,lo,hi) in enumerate([('Ordinary',s.lower,s.upper),('HC3',s.HC3_lower,s.HC3_upper)]):
                        ax.errorbar(i,s.estimate,yerr=[[s.estimate-lo],[hi-s.estimate]],fmt='o',color=['#3d7199','#ac633b'][i],capsize=4)
                    ax.set_xticks([0,1],['Ordinary','HC3']);ax.set_xlim(-.5,1.5)
                    labels={'H6':'Adjacency coefficient\nβ cells/mm² per percentage point',
                            'H7':'Proximity coefficient\nln(1 + β cells/mm²) per percentage point',
                            'H8':'Cluster-density coefficient\nclusters/mm² per\nln(1 + immune cells/mm²)'}
                    ax.axhline(0,color='#666666',lw=.8);ax.set_ylabel(labels[h])
                notes.append(f'Donor {case}: estimate={s.estimate:.5g}, ordinary 95% CI [{s.lower:.5g}, {s.upper:.5g}], HC3 95% CI [{s.get("HC3_lower",np.nan):.5g}, {s.get("HC3_upper",np.nan):.5g}], residual df={int(s.residual_df)}.')
        for ax in axes[len(cases):]:ax.set_visible(False)
        titles={'qq':f'{descriptors[h]} residual normal quantiles — T1D {class_name}',
                'influence':f'{descriptors[h]} model influence — T1D {class_name}',
                'ordinary_HC3':f'{descriptors[h]} coefficient intervals — T1D {class_name}'}
        title=titles[mode];fig.suptitle(title,fontsize=15);fig.tight_layout(rect=[.02,0,.995,.96])
        stem=h.lower()+'_'+cl.lower()+'_t1d_'+mode
        png=OUT/'figures'/f'{stem}.png';svg=OUT/'figures'/f'{stem}.svg'
        fig.savefig(png,dpi=180);fig.savefig(svg);plt.close(fig)
        descriptions={
            'qq':'Each point compares an ordered raw model residual with a theoretical normal quantile. The reference line is fitted to those quantiles. With one or two residual degrees of freedom the points do not supply a useful independent shape assessment. ',
            'influence':'Each point is one existing object or tile. Red indicates Cook distance greater than the conventional 4/n reference; the dotted vertical line is 2p/n leverage when that value is at most one. These guides flag records for verification, not deletion. In adjacency panels the object with greatest Cook distance is labeled; all selected-record identities are retained in the accompanying verification table. All records remain in the model. ',
            'ordinary_HC3':'The same fitted coefficient is shown with ordinary and HC3 heteroscedasticity-robust 95% t intervals, using the same residual degrees of freedom. First-stage uncertainty changes; donor point estimates and mean-based group tests do not. HC3 does not add residual information to fits with one residual degree of freedom. '
        }
        legend=descriptions[mode]+'Separate panel ranges preserve visibility and show complete intervals/points. '+('The continuous H8 model remains a sensitivity; the paired field contrast remains primary. ' if h=='H8' else '')+' '.join(notes)
        (OUT/'figures'/f'{stem}_legend.txt').write_text(legend+'\n')
        manifest.append(dict(hypothesis=h,object_class=cl,title=title,path=str(png),svg=str(svg),legend=legend,analysis=ep))


def methods():
    text='''Existing models and data are retained. Every original eligible H6/H7 object and every original positive-valid-area H8 tile is used. Physical islets and endocrine clusters remain separate. Exact centered OLS design matrices reproduce all 706 fitted target coefficients; all 420 fixed paired field differences and all 433 earlier donor t/ANOVA tests are checked against the saved results. No accepted measurement, cell identity, marker threshold, tissue denominator, source export, eligibility criterion, field split, or primary model changes.

The primary Welch ANOVA, Welch pairwise t tests, and one-sample/paired donor t tests remain reported. Uniform companion Kruskal–Wallis, Mann–Whitney U and Wilcoxon signed-rank tests use those same donor values and the same existing planned family sizes, separately for each test and analysis. Rank tests concern ranks/distributions; signed-rank tests additionally assume symmetric differences and do not automatically test the arithmetic mean. They are companions, not interchangeable replacements for the mean-based tests. Exact signed-rank distributions are enumerated for these small donor samples, using average ranks for ties and omitting zero differences from the rank statistic. Mann–Whitney uses exact calculations for untied small groups, otherwise the tie-aware approximation. No test is selected because of its p value. The H7 sensitivity omits only the previously identified constant-response donor 6563 from the primary islet donor comparison; the unchanged complete-population primary and unchanged cluster comparison remain visible.

Every donor is then omitted in turn as a separately labeled sensitivity, across every existing endpoint and variant. The same original donor values are used, and the original complete-population analysis is retained. No reduced sample is selected as a preferred result. Family sizes and memberships remain fixed within each omission; an endpoint lacking the omitted donor is carried through unchanged. Ranges across omission results describe dependence on donors, not a new confidence interval. Donor-level omission is distinct from object-level influence diagnostics.

For every H8 paired endpoint, each tile is also omitted individually from its original field, then the two count/area densities and their difference are recalculated arithmetically. The original donor median cutoff and all remaining field assignments stay fixed; no threshold is selected or recomputed from the outcome. All 420 donor-field endpoints receive the same check. The reported minimum/maximum changes are sensitivity ranges, not confidence intervals. The full-data paired contrast and all its statistical tests remain unchanged.

Shapiro–Wilk checks are reported for donor coefficient/paired-difference distributions and model residuals. Residual checks require at least three residual degrees of freedom and nonconstant outcomes. Their values are descriptive diagnostics; fitted residuals are dependent, and five or six donor observations cannot establish a distributional assumption. These checks do not select a model or gate reporting. Raw residual-versus-fitted scatterplots display all T1D records for the H6/H7 primary models and H8 continuous immune sensitivity. No significance statement appears in a plot title. Local precedent for Shapiro–Wilk is papers_Rippa2025.txt, lines 1331–1337, already identified by the coordinating analyst. Cook distance, leverage, normal Q–Q plots, object-level deletion diagnostics and robust standard errors are not executed while permission remains pending.

No biological interpretation or Prism export is added. No observation is removed from a primary analysis. Source files are hashed before and after execution. Statistical output is saved separately from the unchanged earlier package.
'''
    (OUT/'methods.txt').write_text(text)
    if EXTENDED or (OUT/'audit/extended_methods_execution.json').exists():
        text=text.replace('Cook distance, leverage, normal Q–Q plots, object-level deletion diagnostics and robust standard errors are not executed while permission remains pending.',
            'The user approved standard diagnostics and corrections on 2026-11-06. Cook distance, leverage, normal Q–Q plots, single-object/tile deletion coefficients and HC3 robust intervals are calculated uniformly. The conventional 4/n Cook and 2p/n leverage guides select records for verification, never removal. Fixed-design deletion coefficients are checked by an independent refit for the largest change in each model. At near-unit leverage, the complete original design is not identifiable after deletion; this alone does not establish that the target exposure would be unidentifiable under a newly reduced control model. A deletion leaving zero residual degrees of freedom supplies a point estimate only, without a test or confidence interval. HC3 intervals are omitted for constant responses or near-unit leverage, never replaced by zero uncertainty. Largest-change records and all observations in T1D H6 fits with one residual degree of freedom are verified against existing counts and areas. The original complete-population donor coefficients and disease tests remain unchanged; changing first-stage standard errors does not itself change tests of the unweighted donor coefficients.')
        (OUT/'methods.txt').write_text(text)


def main(reconstruct=True):
    for folder in ['data','statistics','audit','figures']:(OUT/folder).mkdir(parents=True,exist_ok=True)
    sources=[SOURCE/'data/h6_objects.csv',SOURCE/'data/h7_objects.csv',SOURCE/'data/h8_continuous_inputs.csv',
        SOURCE/'data/h8_donor_field_summaries.csv',SOURCE/'statistics/donor_values.csv',SOURCE/'statistics/tests.csv',
        SOURCE/'audit/donor_model_status.csv',ROOT/'output/app_hypotheses_20261104/h6_h8/data/h8_all_tissue_tiles.csv']
    hashes={str(p):digest(p) for p in sources}
    specification=dict(
        source_measurements_unchanged=True,original_primary_analyses_retained=True,no_valid_record_deletions=True,
        methods_executed=['Exact OLS reconstruction','Shapiro–Wilk diagnostic','Kruskal–Wallis','Mann–Whitney U','Wilcoxon signed-rank',
                          'Separate H7 primary sensitivity omitting constant-response donor 6563'],
        methods_pending_permission=['Cook distance','Leverage','Normal Q–Q plots','Heteroscedasticity-robust standard errors'],
        h8_median_rule_fixed='Within-donor median; ties Lower; counts summed / valid area summed',
        rank_tests_are_companions_not_automatic_replacements=True,normality_tests_not_used_to_select_methods=True,
        BH_families='Current family memberships and planned slots, separately for every test and analysis',
        scipy_version=scipy.__version__,new_Prism_exports=False)
    specpath=OUT/'analysis_specification_before_diagnostics.json'
    if not specpath.exists():specpath.write_text(json.dumps(specification,indent=2)+'\n')
    if EXTENDED:
        auth=ROOT/'output/residual_influence_20261106/audit/extended_methods_authorization.json'
        assert auth.exists()
        (OUT/'audit/extended_methods_execution.json').write_text(json.dumps(dict(
            authorization=str(auth),authorization_sha256=digest(auth),
            methods=['Cook distance','Leverage','Normal Q–Q plots','HC3 intervals','Single-object/tile fixed-design deletion coefficients'],
            all_fitted_models_included=True,complete_population_primary_retained=True,
            largest_change_records_verified_against_saved_counts_and_areas=True),indent=2)+'\n')
    if reconstruct:
        models,validation=reconstruct_models()
    else:
        validation=json.loads((OUT/'validation.json').read_text())
        previous_normality=pd.read_csv(OUT/'statistics/shapiro_wilk_diagnostics.csv')
        NORMALITY.extend(previous_normality[previous_normality.level.eq('within-donor model residuals')].to_dict('records'))
    values=pd.read_csv(SOURCE/'statistics/donor_values.csv')
    validation.update(paired_reconciliation(values))
    donor_tests(values,with_parametric=True)
    # Keep the complete population primary; show this zero-response sensitivity separately.
    sensitivity=values[values.hypothesis.eq('H7') & values.endpoint.eq('primary')].copy()
    sensitivity=sensitivity[~(sensitivity.object_class.eq('Islet') & sensitivity.case_id.eq(6563))]
    donor_tests(sensitivity,'H7_primary_constant_response_donor_omitted',with_parametric=True)
    tests=pd.DataFrame(TESTS)
    for _,a in tests.groupby(['analysis','family','test'],sort=False):
        slots=a.planned_slots.unique();assert len(slots)==1 and len(a)<=slots[0]
        tests.loc[a.index,'p_adjusted']=bh(a.p_value,int(slots[0]))
    tests.to_csv(OUT/'statistics/tests.csv',index=False)
    pd.DataFrame(NORMALITY).to_csv(OUT/'statistics/shapiro_wilk_diagnostics.csv',index=False)
    values.to_csv(OUT/'data/donor_values_unchanged.csv',index=False)
    prior=pd.read_csv(SOURCE/'statistics/tests.csv')
    keys=['hypothesis','object_class','endpoint','test','comparison']
    reproduced=tests[tests.analysis.eq('full_population') & tests.test.isin(prior.test.unique())]
    check=prior.merge(reproduced,on=keys,suffixes=('_previous','_reproduced'),validate='one_to_one',how='outer',indicator=True)
    assert check._merge.eq('both').all()
    assert np.allclose(check.p_value_previous,check.p_value_reproduced,rtol=1e-9,atol=1e-10)
    assert np.allclose(check.p_adjusted_previous,check.p_adjusted_reproduced,rtol=1e-9,atol=1e-10)
    check.to_csv(OUT/'audit/previous_and_reproduced_parametric_tests.csv',index=False)
    primary=tests[tests.primary.eq(True) & (tests.comparison.eq('ND vs Aab+ vs T1D') | tests.comparison.eq('T1D versus zero'))]
    primary.to_csv(OUT/'statistics/primary_and_T1D_comparisons.csv',index=False)
    omission_spec=OUT/'donor_omission_analysis_specification.json'
    if not omission_spec.exists():omission_spec.write_text(json.dumps(dict(
        authorized_scope='Original approved plan and current influence request; coordinating analyst instruction 2026-11-06',
        every_donor_omitted_in_turn=True,all_endpoints_and_variants_included=True,
        complete_population_primary_unchanged=True,no_omission_selected_by_result=True,
        correction_families_preserved_within_each_omission=True,
        object_deletion_and_extended_diagnostics_still_pending=True),indent=2)+'\n')
    validation.update(omission_sensitivity(values))
    validation.update(verify_rank_tests())
    if EXTENDED:
        validation.update(refresh_constant_reporting())
        validation.update(verify_influential_records())
        validation.update(paired_tile_influence())
    report_tables()
    assert all(digest(Path(p))==h for p,h in hashes.items())
    validation.update(status='passed',original_parametric_tests_reproduced=len(check),
        maximum_parametric_p_value_error=float((check.p_value_previous-check.p_value_reproduced).abs().max()),
        no_source_changes=True,no_primary_changes=True,no_record_deletion_from_primary=True,
        extended_diagnostics_executed=EXTENDED,pending_methods_not_executed=not EXTENDED,no_Prism_exports=True)
    (OUT/'source_provenance.json').write_text(json.dumps(hashes,indent=2)+'\n')
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    figures();methods()
    print(json.dumps(validation,indent=2))


if __name__=='__main__':
    import sys
    EXTENDED='--extended' in sys.argv
    if '--additional-checks' in sys.argv:
        provenance=json.loads((OUT/'source_provenance.json').read_text())
        assert all(digest(Path(p))==h for p,h in provenance.items())
        validation=json.loads((OUT/'validation.json').read_text())
        validation.update(refresh_constant_reporting());validation.update(verify_influential_records())
        validation.update(paired_tile_influence());validation.update(verify_rank_tests())
        report_tables()
        assert all(digest(Path(p))==h for p,h in provenance.items())
        (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
        figures();methods();print(json.dumps(validation,indent=2))
    elif '--figures-only' in sys.argv:figures();methods()
    else:main(reconstruct='--statistics-only' not in sys.argv)
