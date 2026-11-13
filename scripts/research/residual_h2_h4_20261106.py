#!/usr/bin/env python3
"""Residual/influence review of the saved common-unit H2-H4 analyses.

Writes only into output/residual_influence_20261106/h2_h4. No valid observed
object or donor is removed from the population analysis.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
from datetime import datetime, timezone
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_nov_mpl')
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from residual_influence_common_20261106 import (
    regression_diagnostics, donor_tests, donor_distribution_checks,
    donor_deletion_tests, planned_bh,
)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'output/residual_influence_20261106/h2_h4'
PREV = ROOT/'output/revised_hypotheses_20261106/h2_h4'
SOURCE = ROOT/'output/app_hypotheses_20261104/h1_h4/data'
LYMPH = ROOT/'output/remaining_hypotheses_20261105/h2_h4/data/h3_lymphatic_objects.parquet'
GROUPS = ['ND','Aab+','T1D']
CLASSES = ['Islet','EndocrineCluster']
META = ['hypothesis','variant','object_class','case_id','donor_status']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def initialize():
    for d in ['data','statistics','audit','figures']:
        (OUT/d).mkdir(parents=True, exist_ok=True)
    spec = {
        'specified_at': datetime.now(timezone.utc).isoformat(),
        'scope': 'Exact saved revised H2/H4 donor regressions, H3 lymphatic donor regressions, and H3 paired density differences; both physical classes separate.',
        'primary_population': 'Unchanged eligible objects and all originally fitted donors; no valid observation deletion.',
        'first_stage': 'Reconstruct all 320 saved donor regressions and all 120 donor paired-compartment differences; save response, centered design columns, fitted values and residuals.',
        'constant_responses': 'Keep constant-zero outcomes in the population summaries; explicitly identify them as providing no response variation for a within-donor association. Any varying-response-only comparison is separately labeled sensitivity.',
        'rank_comparisons': 'Kruskal-Wallis across three disease states, two-sided Mann-Whitney rank-sum between all disease pairs, and two-sided Wilcoxon signed-rank against zero within disease. Run uniformly for all slope/difference variants; do not choose by observed p value or a preliminary normality test.',
        'rank_meaning': 'Rank comparisons concern distributions rather than equality of means. Within-disease signed-rank tests assume symmetry of the donor coefficient/difference distribution; constant zeros contribute no signed ranks.',
        'multiplicity': 'Preserve revised hypothesis/family/scope planned slots, with rank tests forming separate method families. Primary has 2 omnibus, 6 pairwise and 6 within-state slots per hypothesis. Companion variants remain distinct sensitivity families.',
        'pending_methods': ['Cook distance','leverage','QQ plot','heteroskedasticity-robust standard errors'],
        'pending_methods_status': 'Do not execute until parent confirms user authorization.',
        'model_selection': 'No outcome-driven specification or p-value selection; no unannounced replacement of original primary model.',
        'outputs': 'Actual diagnostic figures, donor comparison figures, manuscript legends, internal numerical tables, methods and source validation. No Prism exports or biological interpretation.',
    }
    path=OUT/'analysis_specification_before_diagnostics.json'
    if not path.exists(): path.write_text(json.dumps(spec,indent=2)+'\n')


def read_objects(path):
    d=pd.read_parquet(path).copy()
    d['case_id']=d.case_id.astype(str)
    return d


def designs():
    h2=read_objects(SOURCE/'h2_analysis_objects.parquet')
    h4=read_objects(SOURCE/'h4_analysis_objects.parquet')
    lymph=read_objects(LYMPH)
    for cls in CLASSES:
        a=h2[h2.object_class.eq(cls)].copy()
        for width in [2,5]:
            x=f'coverage_{width}um_percent';a[x]=100*a[f'coliv_coverage_{width}um']
            for y in ['core_density','log_density']:
                variant='primary' if width==2 and y=='core_density' else f'band{width}_{y}'
                yield from split_design(a,'H2',variant,cls,x,y,['peri_density_log'])
        for variant in ['primary','CK19','all_exocrine']:
            a=h4[h4.object_class.eq(cls)&h4.variant.eq(variant)].copy()
            a['macrophage_share_percent']=100*a.myeloid_fraction
            a['log_positive_pool']=np.log1p(a.positive_pool_density_mm2)
            a['log_immune']=np.log1p(a.immune_density_mm2)
            yield from split_design(a,'H4',variant,cls,'macrophage_share_percent','beta_density_mm2',['log_positive_pool','log_immune'])
        a=lymph[lymph.object_class.eq(cls)].copy()
        a['vessel_area_percent']=100*a.peri_capillary_area_fraction
        yield from split_design(a,'H3','lymphatic_distance',cls,'log_lymphatic_distance','immune_density_peri_mm2',['vessel_area_percent'])


def split_design(d,h,variant,cls,x,y,controls):
    d=d[np.isfinite(d[[x,y]+controls]).all(axis=1)].copy()
    for (case,status),a in d.groupby(['case_id','donor_status'],sort=True):
        varying=[c for c in controls if a[c].std(ddof=1)>1e-12]
        names=[x]+varying
        X=np.column_stack([np.ones(len(a))]+[(a[c]-a[c].mean()).to_numpy() for c in names])
        meta=dict(hypothesis=h,variant=variant,object_class=cls,case_id=str(case),donor_status=status)
        meta['fit_id']='|'.join([h,variant,cls,str(case)])
        yield meta,a,names,X,a[y].to_numpy(),x,y


def reconstruct():
    reference=pd.read_csv(PREV/'statistics/donor_coefficients.csv',dtype={'case_id':str})
    fits=[];observations=[]
    for meta,a,names,X,y,x,response in designs():
        ref=reference
        for k in ['hypothesis','variant','object_class','case_id']: ref=ref[ref[k].eq(meta[k])]
        assert len(ref)==1,meta
        assert np.linalg.matrix_rank(X)==X.shape[1] and len(y)>X.shape[1]
        fit=sm.OLS(y,X).fit()
        independent=np.linalg.lstsq(X,y,rcond=None)[0]
        maxdiff=np.max(np.abs(fit.params-independent))
        assert np.isclose(fit.params[1],ref.iloc[0].estimate,rtol=1e-10,atol=1e-9)
        assert np.isclose(fit.bse[1],ref.iloc[0].SE,rtol=1e-10,atol=1e-9)
        constant=bool(np.std(y,ddof=1)<1e-12)
        fits.append(dict(**meta,n_objects=len(y),parameters=X.shape[1],residual_df=int(fit.df_resid),
                         response=response,exposure=x,controls=';'.join(names[1:]),
                         response_constant=constant,informative_response_variation=not constant,
                         estimate=fit.params[1],SE=np.nan if constant else fit.bse[1],
                         lower=np.nan if constant else fit.conf_int()[1,0],upper=np.nan if constant else fit.conf_int()[1,1],
                         saved_coefficient_difference=fit.params[1]-ref.iloc[0].estimate,
                         independent_coefficient_difference=maxdiff,
                         residual_sum_squares=np.sum(fit.resid**2),
                         diagnostic_label='Constant response; no slope variation information' if constant else 'Varying response'))
        q=pd.DataFrame({**meta,'observation_index':np.arange(len(a)),
                        'object_id':a.islet_id.to_numpy(),'response':y,'fitted':fit.fittedvalues,
                        'residual':fit.resid,'exposure_raw':a[x].to_numpy(),
                        'intercept':X[:,0],'design_exposure':X[:,1]})
        for j,name in enumerate(names[1:],2):q[f'design_control_{j-1}']=X[:,j]
        observations.append(q)
    fits=pd.DataFrame(fits);obs=pd.concat(observations,ignore_index=True)
    assert len(fits)==len(reference)==320
    fits.to_csv(OUT/'statistics/fit_reconstruction.csv',index=False)
    obs.to_parquet(OUT/'data/fitted_observations.parquet',index=False)
    # Independently recompute paired compartments from unchanged object inputs.
    h3=read_objects(SOURCE/'h3_analysis_objects.parquet')
    allcomp=[]
    for (cls,width),a in h3.groupby(['object_class','width_um']):
        d=a.groupby(['case_id','donor_status'])[['n_near','n_reference','near_area_um2','reference_area_um2']].sum().reset_index()
        d['object_class']=cls;d['width_um']=width
        d['near_density_mm2']=d.n_near*1e6/d.near_area_um2
        d['reference_density_mm2']=d.n_reference*1e6/d.reference_area_um2
        d['difference']=d.near_density_mm2-d.reference_density_mm2
        allcomp.append(d)
    comp=pd.concat(allcomp,ignore_index=True)
    referencecomp=pd.read_csv(PREV/'data/h3_donor_compartments.csv',dtype={'case_id':str})
    joined=comp.merge(referencecomp,on=['case_id','donor_status','object_class','width_um'],suffixes=('_new','_old'))
    assert len(joined)==120
    maxcomp=float(np.max(np.abs(joined.difference_new-joined.difference_old)))
    assert maxcomp<1e-8
    comp.to_csv(OUT/'data/h3_donor_compartments.csv',index=False)
    values=pd.read_csv(PREV/'statistics/donor_values.csv',dtype={'case_id':str})
    values.to_csv(OUT/'data/donor_values.csv',index=False)
    sources=[SOURCE/f'h{h}_analysis_objects.parquet' for h in [2,3,4]]+[LYMPH,PREV/'statistics/donor_coefficients.csv',PREV/'statistics/tests.csv',PREV/'statistics/donor_values.csv']
    validation={'status':'passed','donor_regressions_reconstructed':len(fits),'fitted_observations':len(obs),
                'paired_compartment_rows':len(comp),'maximum_compartment_difference':maxcomp,
                'maximum_saved_coefficient_difference':float(fits.saved_coefficient_difference.abs().max()),
                'maximum_independent_coefficient_difference':float(fits.independent_coefficient_difference.max()),
                'constant_response_fits':int(fits.response_constant.sum()),
                'source_files':[{'path':str(p),'sha256':sha(p)} for p in sources],
                'Prism_exports':0,'biological_interpretation':False}
    (OUT/'audit/reconstruction_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2))
    return fits,obs,values,comp


def diagnostics(fits,values,extended=False,donor_deletion=False):
    summaries=[];observations=[];deleted=[];coefficients=[]
    for meta,a,names,X,y,x,response in designs():
        design=pd.DataFrame(X,columns=['Intercept']+names)
        labels=a[['case_id','donor_status','islet_id']].reset_index(drop=True)
        summary,obs,deletion,coef=regression_diagnostics(y,design,labels=labels,
            meta={**meta,'response':response},target=x,extended=extended)
        summary['informative_response_variation']=not summary['response_constant']
        summaries.append(summary);observations.append(obs);coefficients.append(coef)
        if len(deletion):deleted.append(deletion)
    summ=pd.DataFrame(summaries)
    summ.to_csv(OUT/'statistics/regression_diagnostics.csv',index=False)
    pd.concat(observations,ignore_index=True).to_parquet(OUT/'data/observation_diagnostics.parquet',index=False)
    pd.concat(coefficients,ignore_index=True).to_csv(OUT/'statistics/coefficient_diagnostics.csv',index=False)
    if deleted:pd.concat(deleted,ignore_index=True).to_parquet(OUT/'data/observation_deletion_diagnostics.parquet',index=False)
    tests=[];dist=[];donordel=[]
    associations=values[values.endpoint.isin(['slope','difference'])].copy()
    keys=['hypothesis','variant','object_class','endpoint','endpoint_label','family','units']
    for kval,d in associations.groupby(keys,sort=False):
        meta=dict(zip(keys,kval));meta['population']='All fitted donors'
        tests.append(donor_tests(d,meta));dist.append(donor_distribution_checks(d,meta))
        if extended or donor_deletion:donordel.append(donor_deletion_tests(d,meta))
        if meta['hypothesis']=='H4':
            f=fits[fits.hypothesis.eq('H4')&fits.variant.eq(meta['variant'])&fits.object_class.eq(meta['object_class'])]
            ids=f.loc[f.informative_response_variation,'case_id']
            sens=d[d.case_id.isin(ids)].copy()
            smeta={**meta,'population':'Varying-response donors only; separate sensitivity'}
            tests.append(donor_tests(sens,smeta));dist.append(donor_distribution_checks(sens,smeta))
    tests=pd.concat(tests,ignore_index=True)
    tests['method_family']=np.where(tests.test.isin(['Kruskal-Wallis','Mann-Whitney U','Wilcoxon signed-rank']),'rank','ordinary')
    tests['p_adjusted']=np.nan;tests['planned_family_tests']=0;tests['adjustment_family']=''
    for g,idx in tests.groupby(['hypothesis','family','kind','method_family','population']).groups.items():
        h,fam,kind,method,pop=g
        nends=len(associations[associations.hypothesis.eq(h)&associations.family.eq(fam)][['variant','object_class','endpoint']].drop_duplicates())
        slots=nends*(1 if kind=='omnibus' else 3)
        tests.loc[idx,'p_adjusted']=planned_bh(tests.loc[idx,'p_value'],slots)
        tests.loc[idx,'planned_family_tests']=slots
        tests.loc[idx,'adjustment_family']=f'{h}; {fam}; {kind}; {method}; {pop}; {slots} planned tests'
    tests.to_csv(OUT/'statistics/donor_comparisons.csv',index=False)
    pd.concat(dist,ignore_index=True).to_csv(OUT/'statistics/donor_distribution_checks.csv',index=False)
    if donordel:pd.concat(donordel,ignore_index=True).to_csv(OUT/'statistics/donor_deletion_comparisons.csv',index=False)
    return summ,tests


COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
CLASSLABEL={'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
TITLES={'H2':'Boundary coverage and core immune density','H3':'Vessel-near and reference immune density','H4':'LGALS3-positive source allocation and β-cell density'}
YLABELS={'H2':'Core immune cells/mm²\nper percentage point coverage',
         'H3':'Vessel-near minus reference\nimmune cells/mm²',
         'H4':'β cells/mm² core per percentage point\nmacrophage source share'}


def save_plot(fig,manifest,h,cls,stem,title,legend,role):
    fig.suptitle(title,fontsize=15)
    for i,ax in enumerate(fig.axes):
        ax.text(-.11,1.025,chr(65+i),transform=ax.transAxes,fontweight='bold',fontsize=11,va='bottom')
    p=OUT/'figures'/f'{stem}.png';fig.savefig(p,dpi=210,bbox_inches='tight',facecolor='white')
    fig.savefig(p.with_suffix('.svg'),bbox_inches='tight',facecolor='white');plt.close(fig)
    p.with_name(stem+'_legend.txt').write_text(legend+'\n')
    manifest.append(dict(hypothesis=h,object_class=cls,title=title,path=str(p),svg=str(p.with_suffix('.svg')),legend=legend,role=role))


def short_stats(t):
    out=[]
    for r in t.itertuples():
        s=f'{r.test}, {r.comparison}: n={int(r.n_donors)}, statistic={r.statistic:.5g}, raw p={r.p_value:.6g}'
        if hasattr(r,'p_adjusted') and np.isfinite(r.p_adjusted):s+=f', BH p={r.p_adjusted:.6g}'
        if hasattr(r,'estimate') and np.isfinite(r.estimate):s+=f', estimate={r.estimate:.5g}, 95% CI [{r.lower:.5g}, {r.upper:.5g}]'
        out.append(s+'.')
    return ' '.join(out)


def donor_panel(ax,d,title,ylabel,t,constant_ids=()):
    extent=[]
    for k,g in enumerate(GROUPS):
        a=d[d.donor_status.eq(g)].sort_values('case_id')
        x=k+np.linspace(-.11,.11,len(a));y=a.value.to_numpy()
        flag=a.case_id.isin(constant_ids).to_numpy()
        ax.scatter(x[~flag],y[~flag],c=COLORS[g],s=34,zorder=3)
        if flag.any():ax.scatter(x[flag],y[flag],facecolors='white',edgecolors=COLORS[g],linewidths=1.8,s=47,zorder=4)
        m=y.mean();ci=stats.t.ppf(.975,len(y)-1)*stats.sem(y)
        ax.errorbar(k,m,yerr=ci,fmt='_',color='black',capsize=4,ms=18,lw=1.1,zorder=4)
        extent.extend([*y,m-ci,m+ci])
    ax.axhline(0,c='#888',ls='--',lw=.8)
    lo,hi=min(extent),max(extent);span=max(hi-lo,1e-6);top=hi+.08*span
    pairs=t[t.test.eq('Mann-Whitney U')&t.kind.eq('pair')&t.p_adjusted.lt(.05)]
    for r in pairs.itertuples():
        i,j=GROUPS.index(r.group_1),GROUPS.index(r.group_2)
        ax.plot([i,i,j,j],[top,top+.025*span,top+.025*span,top],c='black',lw=.8)
        ax.text((i+j)/2,top+.03*span,'***' if r.p_adjusted<.001 else '**' if r.p_adjusted<.01 else '*',ha='center');top+=.14*span
    ax.set(xticks=range(3),xticklabels=GROUPS,ylabel=ylabel,title=title,xlim=(-.4,2.4),ylim=(lo-.12*span,top+.12*span))


def figures(fits,values,tests,summary):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    manifest=[]
    common=('Each point is a donor. Black marks show the arithmetic mean and individual 95% t confidence interval. '
            'All valid observations remain in the original population analysis. Ordinary Welch ANOVA/t-tests and uniform rank companions are reported separately; '
            'rank tests compare distributions, and signed-rank tests additionally assume symmetry. Rank comparisons were not selected by a normality-test p value. '
            'Stars, if present, mark BH-adjusted Mann-Whitney disease-pair p<0.05 (*), <0.01 (**), or <0.001 (***). '
            'Omnibus, disease-pair and within-disease results have separate 2-, 6- and 6-slot families per method, spanning both physical classes. ')
    for h in ['H2','H3','H4']:
        nrow=2 if h=='H4' else 1
        fig,axes=plt.subplots(nrow,2,figsize=(11,4.6*nrow),squeeze=False,constrained_layout=True)
        legend=common;panel=0
        for i,cls in enumerate(CLASSES):
            d=values[values.hypothesis.eq(h)&values.variant.eq('primary')&values.object_class.eq(cls)&values.endpoint.isin(['slope','difference'])]
            t=tests[tests.hypothesis.eq(h)&tests.variant.eq('primary')&tests.object_class.eq(cls)&tests.population.eq('All fitted donors')]
            f=fits[fits.hypothesis.eq(h)&fits.variant.eq('primary')&fits.object_class.eq(cls)]
            zeros=f.loc[~f.informative_response_variation,'case_id'].tolist()
            donor_panel(axes[0,i],d,CLASSLABEL[cls],YLABELS[h],t,zeros)
            legend+=f' {CLASSLABEL[cls]}, all donors: '+short_stats(t)
            if h=='H4':
                d=d[~d.case_id.isin(zeros)]
                t=tests[tests.hypothesis.eq(h)&tests.variant.eq('primary')&tests.object_class.eq(cls)&tests.population.str.startswith('Varying-response')]
                donor_panel(axes[1,i],d,CLASSLABEL[cls]+' · varying-response sensitivity',YLABELS[h],t)
                legend+=f' {CLASSLABEL[cls]}, separate varying-response sensitivity: '+short_stats(t)
        if h=='H4':legend+=' Hollow points identify donor 6563, whose β-density response is constantly zero and therefore supplies no within-donor response variation. The top row retains that donor; the bottom row is a separately specified sensitivity with five T1D donors. No accepted object was deleted from the source data.'
        save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_ordinary_rank_comparisons',TITLES[h],legend,'disease comparisons')
    # T1D first-stage residual displays: every primary fit, including constant zero responses.
    obs=pd.read_parquet(OUT/'data/observation_diagnostics.parquet')
    for h in ['H2','H4']:
        for cls in CLASSES:
            q=obs[obs.hypothesis.eq(h)&obs.variant.eq('primary')&obs.object_class.eq(cls)&obs.donor_status.eq('T1D')]
            fig,axes=plt.subplots(2,3,figsize=(12,7.2),constrained_layout=True)
            legend=('Each point is one accepted endocrine object in the stated donor. Residual is observed minus fitted response from the unchanged ordinary regression. '
                    'The horizontal line is zero residual. Axes retain response units and each panel uses its own data range. '
                    'These are checks on first-stage fits; hypothesis comparisons use independent donor summaries and do not require every object-level fit to pass a normality test. ')
            for ax,(case,a) in zip(axes.flat,q.groupby('case_id',sort=True)):
                ax.scatter(a.fitted,a.residual,s=18,c=COLORS['T1D'],alpha=.7)
                ax.axhline(0,c='#888',ls='--',lw=.8)
                ax.set(title=f'Donor {case}',xlabel='Fitted density (cells/mm²)',ylabel='Residual (cells/mm²)')
                ax.xaxis.set_major_locator(plt.MaxNLocator(4))
                s=summary[summary.hypothesis.eq(h)&summary.variant.eq('primary')&summary.object_class.eq(cls)&summary.case_id.eq(case)].iloc[0]
                legend+=f'Donor {case}: {s.n} objects, {s.residual_df} residual degrees of freedom, residual RMSE={s.residual_rmse:.6g}; '
                if s.response_constant:legend+='constant-zero response, so a residual normality test is not calculated. '
                else:legend+=f'Shapiro-Wilk W={s.shapiro_W:.6g}, raw p={s.shapiro_p:.6g}. '
            save_plot(fig,manifest,h,cls,h.lower()+'_'+cls.lower()+'_t1d_residuals',TITLES[h]+' · T1D '+CLASSLABEL[cls].lower(),legend,'residual diagnostics')
    # All-donor deletion diagnostics are prespecified; no donor is removed from the final population.
    deletion_path=OUT/'statistics/donor_deletion_comparisons.csv'
    if deletion_path.exists():
        deletion=pd.read_csv(deletion_path,dtype={'omitted_case_id':str})
        for h in ['H2','H3','H4']:
            fig,axes=plt.subplots(1,2,figsize=(13,4.8),constrained_layout=True)
            legend=('The first point is the full six-donor T1D mean and individual 95% t confidence interval; each remaining point recomputes that mean after omitting the named T1D donor once. '
                    'This is a diagnostic prescribed in the original plan. All six donors remain in the population result, and no donor is selected for exclusion. '
                    'Omission results are individually reported raw tests without treating repeated subsets as independent confirmations. ')
            for ax,cls in zip(axes,CLASSES):
                full=tests[tests.hypothesis.eq(h)&tests.variant.eq('primary')&tests.object_class.eq(cls)&tests.population.eq('All fitted donors')&tests.test.eq('One-sample t-test')&tests.group_1.eq('T1D')].iloc[0]
                d=deletion[deletion.hypothesis.eq(h)&deletion.variant.eq('primary')&deletion.object_class.eq(cls)&deletion.test.eq('One-sample t-test')&deletion.group_1.eq('T1D')&deletion.omitted_group.eq('T1D')].sort_values('omitted_case_id')
                labels=['All six']+['Omit '+str(v) for v in d.omitted_case_id]
                est=np.r_[full.estimate,d.estimate];low=np.r_[full.lower,d.lower];high=np.r_[full.upper,d.upper]
                ax.errorbar(range(len(est)),est,yerr=[est-low,high-est],fmt='o',capsize=3,c=COLORS['T1D'],ms=5)
                ax.axhline(0,c='#888',ls='--',lw=.8);ax.axhline(full.estimate,c='#444',ls=':',lw=.8)
                ax.set(xticks=range(len(est)),xticklabels=labels,ylabel=YLABELS[h],title=CLASSLABEL[cls]);ax.tick_params(axis='x',rotation=45)
                legend+=f' {CLASSLABEL[cls]} full mean={full.estimate:.6g}, 95% CI [{full.lower:.6g}, {full.upper:.6g}], raw p={full.p_value:.6g}. '
                for rr in d.itertuples():legend+=f'Omit {rr.omitted_case_id}: n={int(rr.n_donors)}, mean={rr.estimate:.6g}, 95% CI [{rr.lower:.6g}, {rr.upper:.6g}], raw p={rr.p_value:.6g}. '
            save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_t1d_donor_omission',TITLES[h]+' · T1D donor omission',legend,'donor influence diagnostics')
    if 'cooks_distance' in obs.columns:
        for h in ['H2','H4']:
            fig,axes=plt.subplots(3,2,figsize=(11.5,11.2),constrained_layout=True)
            legend=('In each physical class, the displayed T1D primary fit is the one with the largest maximum Cook distance, as specified before the extended diagnostics. '
                    'A-B show residual versus fitted response; C-D show normal Q-Q plots of residuals; E-F show Cook distance by original within-fit row order. '
                    'The Cook-distance reference is 4/n and is a screening guide only. No observation is deleted from the population analysis. ')
            for col,cls in enumerate(CLASSES):
                s=summary[summary.hypothesis.eq(h)&summary.variant.eq('primary')&summary.object_class.eq(cls)&summary.donor_status.eq('T1D')&~summary.response_constant].sort_values('max_cooks_distance',ascending=False).iloc[0]
                a=obs[obs.fit_id.eq(s.fit_id)].copy()
                axes[0,col].scatter(a.fitted,a.residual,c=COLORS['T1D'],s=23,alpha=.75)
                axes[0,col].axhline(0,c='#888',ls='--',lw=.8)
                axes[0,col].set(title=f'{CLASSLABEL[cls]} · donor {s.case_id}',xlabel='Fitted density (cells/mm²)',ylabel='Residual (cells/mm²)')
                (theory,ordered),(slope,intercept,corr)=stats.probplot(a.residual,dist='norm')
                axes[1,col].scatter(theory,ordered,c=COLORS['T1D'],s=20)
                axes[1,col].plot(theory,intercept+slope*theory,c='#555',lw=1)
                axes[1,col].set(xlabel='Theoretical normal quantile',ylabel='Ordered residual (cells/mm²)')
                axes[2,col].scatter(a.row_number,a.cooks_distance,c=COLORS['T1D'],s=24)
                axes[2,col].axhline(4/len(a),c='#888',ls='--',lw=.8)
                axes[2,col].set(xlabel='Object row in fitted cohort',ylabel='Cook distance')
                maximum=a.sort_values('cooks_distance',ascending=False).iloc[0]
                legend+=f'{CLASSLABEL[cls]}: donor {s.case_id}, n={s.n}, residual df={s.residual_df}, maximum Cook distance={s.max_cooks_distance:.6g}, maximum leverage={s.max_leverage:.6g}; largest-Cook object {maximum.islet_id}, observed response={maximum.observed:.6g}, fitted response={maximum.fitted:.6g}. '
            save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_t1d_influence_diagnostics',TITLES[h]+' · T1D fit diagnostics',legend,'extended residual and influence diagnostics')
            fig,axes=plt.subplots(1,2,figsize=(12.5,4.7),constrained_layout=True)
            legend=('Each point is the unchanged target coefficient from an individual T1D donor fit. Blue intervals use ordinary regression standard errors; orange intervals use heteroskedasticity-robust HC3 standard errors, with the same residual-df t reference. '
                    'The coefficient itself is identical under both covariance estimates. This correction applies to first-stage coefficient uncertainty; the equal-donor disease and within-state comparisons use between-donor variability and therefore are not recalculated by substituting first-stage standard errors. '
                    'A constant-zero outcome supplies no within-donor response variation and is omitted only from this interval-method comparison, while remaining in the population figures and separately labeled sensitivity. ')
            for ax,cls in zip(axes,CLASSES):
                s=summary[summary.hypothesis.eq(h)&summary.variant.eq('primary')&summary.object_class.eq(cls)&summary.donor_status.eq('T1D')&summary.HC3_SE.notna()].sort_values('case_id')
                x=np.arange(len(s))
                ax.errorbar(x-.08,s.estimate,yerr=[s.estimate-s.lower,s.upper-s.estimate],fmt='o',capsize=3,c='#3778a8',ms=4,label='Ordinary')
                ax.errorbar(x+.08,s.estimate,yerr=[s.estimate-s.HC3_lower,s.HC3_upper-s.estimate],fmt='o',capsize=3,c='#c26736',ms=4,label='HC3')
                ax.axhline(0,c='#888',ls='--',lw=.8);ax.set(xticks=x,xticklabels=s.case_id,ylabel=YLABELS[h],xlabel='Donor',title=CLASSLABEL[cls]);ax.legend(frameon=False,fontsize=9)
                for rr in s.itertuples():legend+=f'{CLASSLABEL[cls]} donor {rr.case_id}: coefficient={rr.estimate:.6g}, ordinary 95% CI [{rr.lower:.6g}, {rr.upper:.6g}], raw p={rr.p_value:.6g}; HC3 95% CI [{rr.HC3_lower:.6g}, {rr.HC3_upper:.6g}], raw p={rr.HC3_p:.6g}. '
            save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_t1d_standard_errors',TITLES[h]+' · T1D coefficient intervals',legend,'ordinary and robust uncertainty')
    (OUT/'figure_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return manifest


def source_audit_and_summary():
    summ=pd.read_csv(OUT/'statistics/regression_diagnostics.csv',dtype={'case_id':str})
    obs=pd.read_parquet(OUT/'data/observation_diagnostics.parquet')
    dels=pd.read_parquet(OUT/'data/observation_deletion_diagnostics.parquet')
    records=[]
    for meta,a,names,X,y,x,response in designs():
        o=obs[obs.fit_id.eq(meta['fit_id'])];d=dels[dels.fit_id.eq(meta['fit_id'])]
        choices={}
        if o.cooks_distance.notna().any():choices['maximum Cook distance']=int(o.loc[o.cooks_distance.idxmax(),'row_number'])
        if d.coefficient_change.notna().any():choices['maximum absolute slope change']=int(d.loc[d.coefficient_change.abs().idxmax(),'row_number'])
        for reason,row in choices.items():
            original=a.iloc[row];saved=o[o.row_number.eq(row)].iloc[0]
            if meta['hypothesis']=='H2':
                width=2 if meta['variant'].startswith('band2') or meta['variant']=='primary' else 5
                direct_y=1e6*original.n_immune_core/original.core_area_um2
                if response=='log_density':direct_y=np.log1p(direct_y)
                direct_x=100*original[f'coliv_area_{width}um_um2']/original[f'nonvascular_band_area_{width}um_um2']
                denominator=original[f'nonvascular_band_area_{width}um_um2']
            elif meta['hypothesis']=='H4':
                direct_y=1e6*original.n_beta_core/original.core_area_um2
                direct_x=100*original.n_macrophage_positive/(original.n_macrophage_positive+original.n_epithelial_positive)
                denominator=original.n_macrophage_positive+original.n_epithelial_positive
            else:
                direct_y=1e6*original.n_immune_peri/original.peri_area_um2
                direct_x=np.log1p(original.lymphatic_boundary_distance_um)
                denominator=original.peri_area_um2
            matches=bool(np.isclose(direct_y,saved.observed,rtol=1e-9,atol=1e-8) and np.isclose(direct_x,original[x],rtol=1e-9,atol=1e-8))
            rec={**meta,'selection_reason':reason,'row_number':row,'object_id':original.islet_id,
                 'observed_response':saved.observed,'source_response_reconstructed':direct_y,'exposure':original[x],
                 'source_exposure_reconstructed':direct_x,'exposure_denominator':denominator,
                 'core_area_um2':original.core_area_um2,'peri_area_um2':original.peri_area_um2,
                 'core_immune_count':original.n_immune_core,'peri_immune_count':original.n_immune_peri,
                 'core_beta_count':original.n_beta_core,'leverage':saved.leverage,'Cook_distance':saved.cooks_distance,
                 'source_values_match':matches,'core_complete':original.core_complete,
                 'no_observation_excluded':True,'audit_scope':'Source values and arithmetic only; accepted segmentation identities unchanged'}
            for c in ['n_macrophage_positive','n_epithelial_positive','positive_pool','immune_density_mm2','positive_pool_density_mm2']:
                if c in original.index:rec[c]=original[c]
            records.append(rec)
    records=pd.DataFrame(records);assert records.source_values_match.all()
    records.to_csv(OUT/'statistics/influential_object_source_audit.csv',index=False)
    deletion=pd.read_csv(OUT/'statistics/donor_deletion_comparisons.csv',dtype={'omitted_case_id':str})
    tests=pd.read_csv(OUT/'statistics/donor_comparisons.csv')
    # Repeat BH within each same-omitted-donor scenario, retaining original family slots.
    deletion['method_family']=np.where(deletion.test.isin(['Kruskal-Wallis','Mann-Whitney U','Wilcoxon signed-rank']),'rank','ordinary')
    deletion['p_adjusted']=np.nan;deletion['planned_family_tests']=0
    for g,idx in deletion.groupby(['hypothesis','family','kind','method_family','omitted_case_id']).groups.items():
        h,fam,kind,method,case=g
        t=tests[tests.hypothesis.eq(h)&tests.family.eq(fam)&tests.kind.eq(kind)&tests.method_family.eq(method)&tests.population.eq('All fitted donors')]
        slots=int(t.planned_family_tests.iloc[0])
        deletion.loc[idx,'p_adjusted']=planned_bh(deletion.loc[idx,'p_value'],slots)
        deletion.loc[idx,'planned_family_tests']=slots
    deletion.to_csv(OUT/'statistics/donor_deletion_comparisons.csv',index=False)
    ranges=[]
    for kval,d in deletion.groupby(['hypothesis','variant','object_class','test','comparison'],dropna=False):
        h,var,cls,test,comparison=kval
        ranges.append(dict(hypothesis=h,variant=var,object_class=cls,test=test,comparison=comparison,
            omissions=len(d),min_p=d.p_value.min(),max_p=d.p_value.max(),min_BH_p=d.p_adjusted.min(),max_BH_p=d.p_adjusted.max(),
            minimum_estimate=d.estimate.min() if 'estimate' in d else np.nan,maximum_estimate=d.estimate.max() if 'estimate' in d else np.nan,
            raw_significant_omissions=int((d.p_value<.05).sum()),BH_significant_omissions=int((d.p_adjusted<.05).sum())))
    pd.DataFrame(ranges).to_csv(OUT/'statistics/donor_omission_ranges.csv',index=False)
    rec=json.loads((OUT/'audit/reconstruction_validation.json').read_text())
    independent=pd.read_csv(OUT/'audit/independent_R_donor_tests.csv') if (OUT/'audit/independent_R_donor_tests.csv').exists() else pd.DataFrame()
    coef=pd.read_csv(OUT/'statistics/coefficient_diagnostics.csv')
    cov_scale=coef.assign(HC3_variance=coef.HC3_SE**2).groupby('fit_id').HC3_variance.max()
    relative=summ.set_index('fit_id').HC3_covariance_error/cov_scale
    validation={**rec,'extended_diagnostics_complete':bool(summ.extended_diagnostics.all()),
                'source_audit_rows':len(records),'all_influential_object_source_values_match':bool(records.source_values_match.all()),
                'HC3_covariances_verified':int(summ.HC3_covariance_error.notna().sum()),
                'max_HC3_covariance_error':summ.HC3_covariance_error.max(),
                'max_HC3_covariance_relative_error':float(relative.max()),
                'max_object_deletion_refit_error':summ.max_change_deletion_refit_error.max(),
                'donor_comparisons':len(tests),'donor_omission_comparisons':len(deletion),
                'independent_R_tests':len(independent),'max_independent_R_p_error':independent.p_difference.max() if len(independent) else None,
                'original_sources_unchanged':all(sha(v['path'])==v['sha256'] for v in rec['source_files']),
                'valid_donors_or_objects_deleted_from_primary':0,'all_figure_paths_exist':all(Path(x['path']).exists() for x in json.loads((OUT/'figure_manifest.json').read_text()))}
    validation['constant_response_inferential_fields_blank']=bool(summ.loc[summ.response_constant,['SE','lower','upper','p_value','HC3_SE','HC3_lower','HC3_upper','HC3_p']].isna().all().all())
    assert validation['constant_response_inferential_fields_blank']
    validation['analysis_script_sha256']=sha(Path(__file__))
    validation['shared_utility_sha256']=sha(ROOT/'scripts/research/residual_influence_common_20261106.py')
    primary=tests[tests.family.eq('primary')].copy()
    primary.to_csv(OUT/'statistics/primary_comparisons.csv',index=False)
    ranges_df=pd.DataFrame(ranges)
    p=ranges_df[ranges_df.variant.eq('primary')&ranges_df.test.eq('Welch ANOVA')]
    change_rows=summ[summ.variant.eq('primary')&summ.donor_status.eq('T1D')&summ.HC3_p.notna()&((summ.p_value<.05)!=(summ.HC3_p<.05))]
    result_changes={'primary_disease_comparisons':primary[primary.kind.eq('omnibus')][['hypothesis','object_class','population','test','p_value','p_adjusted']].to_dict('records'),
                    'T1D_primary_comparisons':primary[primary.group_1.eq('T1D')&primary.kind.eq('within')][['hypothesis','object_class','population','test','n_donors','estimate','lower','upper','p_value','p_adjusted']].to_dict('records'),
                    'all_primary_disease_omissions_raw_p_above_05':bool((p.min_p>.05).all()),'primary_disease_omission_ranges':p.to_dict('records'),
                    'T1D_first_stage_HC3_significance_changes':change_rows[['hypothesis','object_class','case_id','estimate','lower','upper','p_value','HC3_lower','HC3_upper','HC3_p']].to_dict('records'),
                    'biological_interpretation':False,'Prism_exports':0}
    def clean(v):
        if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
        if isinstance(v,list):return [clean(x) for x in v]
        if isinstance(v,float) and not np.isfinite(v):return None
        return v
    (OUT/'result_changes.json').write_text(json.dumps(clean(result_changes),indent=2,allow_nan=False)+'\n')
    (OUT/'audit/validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    return validation


def main():
    p=argparse.ArgumentParser();p.add_argument('--stage',choices=['prepare','diagnostics','audit'],default='prepare')
    p.add_argument('--extended',action='store_true',help='Only after the parent confirms authorization for extended diagnostics.')
    p.add_argument('--donor-deletion',action='store_true',help='Original-plan donor omission checks; no permanent exclusion.')
    p.add_argument('--figures-only',action='store_true')
    args=p.parse_args()
    initialize()
    if args.stage=='audit':
        print(json.dumps(source_audit_and_summary(),indent=2));return
    if args.figures_only:
        fits=pd.read_csv(OUT/'statistics/fit_reconstruction.csv',dtype={'case_id':str});values=pd.read_csv(OUT/'data/donor_values.csv',dtype={'case_id':str})
        tests=pd.read_csv(OUT/'statistics/donor_comparisons.csv');summary=pd.read_csv(OUT/'statistics/regression_diagnostics.csv',dtype={'case_id':str})
        figures(fits,values,tests,summary);return
    fits,obs,values,comp=reconstruct()
    if args.stage=='diagnostics':
        d,t=diagnostics(fits,values,extended=args.extended,donor_deletion=args.donor_deletion)
        print('Diagnosed fits:',len(d),'donor comparisons:',len(t),'extended:',args.extended)
        figures(fits,values,t,d)


if __name__=='__main__':main()
