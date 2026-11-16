"""Residual, distribution and influence checks of saved H1 and H5 analyses."""
from pathlib import Path
import argparse, hashlib, json, os
os.environ.setdefault('MPLCONFIGDIR','/tmp/islet_nov_mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from residual_influence_common_20261106 import regression_diagnostics, donor_tests, donor_distribution_checks, donor_deletion_tests, planned_bh

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'output/revised_hypotheses_20261106/h1'
OUT=ROOT/'output/residual_influence_20261106/h1_h5'
GROUPS=['ND','Aab+','T1D'];COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
CLASSES={'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
MANIFEST=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})

def save(fig,stem,title,legend,h='H1'):
    fig.suptitle(title,fontsize=15)
    p=OUT/'figures'/f'{stem}.png'
    fig.savefig(p,dpi=180,bbox_inches='tight',facecolor='white');fig.savefig(p.with_suffix('.svg'),bbox_inches='tight',facecolor='white');plt.close(fig)
    p.with_name(stem+'_legend.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis=h,path=str(p),svg=str(p.with_suffix('.svg')),title=title,legend=legend))

def adjust(t,subtype_count,omission=False):
    t=t.copy();t['p_adjusted']=np.nan
    extra=['omitted_case_id'] if omission else []
    for keys,idx in t.groupby(['hypothesis','scope','variant','test',*extra],dropna=False).groups.items():
        h,scope,var,test=keys[:4]
        mult=1 if test in ['Welch ANOVA','Kruskal-Wallis'] else 3
        slots=(2 if scope in ['Broad immune','H5 primary'] else subtype_count)*mult
        t.loc[idx,'p_adjusted']=planned_bh(t.loc[idx,'p_value'],slots)
        t.loc[idx,'planned_slots']=slots
        t.loc[idx,'adjustment_family']=f'{h}; {scope}; {var}; {test}; {slots} planned comparisons'+('; one omitted donor '+str(keys[4]) if omission else '')
    return t

def h1(extended):
    data=pd.read_parquet(SRC/'data/model_inputs.parquet')
    co=pd.read_csv(SRC/'statistics/donor_coefficients.csv',dtype={'case_id':str})
    # Count prespecified endpoints from the mapping, including unestimable fits.
    subtype_count=0
    if co.subtype_scope.eq('Immune subtypes').any():
        mapping=pd.read_csv(SRC/'data/subtype_mapping.csv')
        subtype_count=int(mapping.subtype_id.ne('all_immune').sum())
    co=co[co.estimable].copy();co['fit_id']=co.object_class+'|'+co.subtype_id+'|'+co.variant+'|'+co.case_id
    lookup=co.set_index('fit_id');summaries=[];obs=[];deletions=[];coefficients=[]
    for fit_id,a in data.groupby('fit_id',sort=False):
        r=lookup.loc[fit_id]
        meta=dict(hypothesis='H1',fit_id=fit_id,object_class=r.object_class,subtype_id=r.subtype_id,
                  variant=r.variant,case_id=r.case_id,donor_status=r.donor_status,scope=r.subtype_scope)
        X=pd.DataFrame({'Intercept':np.ones(len(a)),'core_fraction_percent':a.core_fraction_percent.to_numpy()})
        if r.field_adjustment_active:X['log_field_density']=a.log_field_density.to_numpy()
        s,o,d,c=regression_diagnostics(a.beta_density_mm2,X,a[['islet_id']],meta,target='core_fraction_percent',extended=extended)
        s['saved_estimate_error']=abs(s['estimate']-r.value)
        assert np.isclose(s['estimate'],r.value,rtol=1e-8,atol=1e-8)
        summaries.append(s);obs.append(o);coefficients.append(c)
        if len(d):deletions.append(d)
    sums=pd.DataFrame(summaries);observations=pd.concat(obs,ignore_index=True)
    sums.to_csv(OUT/'statistics/h1_model_diagnostics.csv',index=False)
    observations.to_parquet(OUT/'data/h1_residual_observations.parquet',index=False)
    pd.concat(coefficients,ignore_index=True).to_csv(OUT/'statistics/h1_coefficient_uncertainty.csv',index=False)
    if deletions:pd.concat(deletions,ignore_index=True).to_parquet(OUT/'data/h1_object_deletion.parquet',index=False)
    tests=[];dist=[];omit=[]
    for (cl,sid,var),d in co.groupby(['object_class','subtype_id','variant'],sort=False):
        meta=dict(hypothesis='H1',object_class=cl,subtype_id=sid,variant=var,scope=d.subtype_scope.iloc[0])
        tests.append(donor_tests(d,meta));dist.append(donor_distribution_checks(d,meta))
        omit.append(donor_deletion_tests(d,meta))
    tests=adjust(pd.concat(tests,ignore_index=True),subtype_count);dist=pd.concat(dist,ignore_index=True)
    # Omission families include unchanged endpoints too. Recreate all family
    # comparisons under each omitted donor, even when that donor did not enter
    # a particular original endpoint, rather than shrinking the family.
    omission=[]
    for case in sorted(co.case_id.unique()):
        for (cl,sid,var),d in co.groupby(['object_class','subtype_id','variant'],sort=False):
            meta=dict(hypothesis='H1',object_class=cl,subtype_id=sid,variant=var,scope=d.subtype_scope.iloc[0],omitted_case_id=case,
                      omitted_group=co.loc[co.case_id.eq(case),'donor_status'].iloc[0],omission_affected_endpoint=bool(d.case_id.eq(case).any()))
            omission.append(donor_tests(d[d.case_id.ne(case)],meta))
    omission=adjust(pd.concat(omission,ignore_index=True),subtype_count,omission=True)
    tests.to_csv(OUT/'statistics/h1_tests.csv',index=False);dist.to_csv(OUT/'statistics/h1_donor_distributions.csv',index=False)
    omission.to_csv(OUT/'statistics/h1_donor_omission_tests.csv',index=False)
    make_h1_plots(sums,observations,co,tests,extended)
    return dict(fits=len(sums),residual_rows=len(observations),max_saved_estimate_error=float(sums.saved_estimate_error.max()),tests=len(tests),donor_omission_tests=len(omission),constant_response_models=int(sums.response_constant.sum()))

def make_h1_plots(sums,obs,co,tests,extended):
    for cl in CLASSES:
        q=co[co.object_class.eq(cl)&co.subtype_id.eq('all_immune')&co.variant.eq('field_adjusted')]
        fig,ax=plt.subplots(figsize=(9.5,5),layout='constrained')
        for i,g in enumerate(GROUPS):
            a=q[q.donor_status.eq(g)].sort_values('case_id');xs=i+np.linspace(-.17,.17,len(a))
            ax.scatter(xs,a.value,c=COLORS[g],s=35)
            for j,(x,r) in enumerate(zip(xs,a.itertuples())):
                if g=='T1D':ax.annotate(r.case_id,(x,r.value),xytext=(5,5+10*(j%2)),textcoords='offset points',fontsize=8)
            if len(a)>1:
                margin=stats.t.ppf(.975,len(a)-1)*stats.sem(a.value)
                ax.errorbar(i,a.value.mean(),yerr=margin,c='#222',fmt='_',ms=24,capsize=4)
        ax.axhline(0,c='#888',ls='--',lw=.7);ax.set(xticks=range(3),xticklabels=GROUPS,ylabel='β cells/mm² per percentage point\nof core immune fraction',xlim=(-.6,2.6))
        tt=tests[tests.object_class.eq(cl)&tests.subtype_id.eq('all_immune')&tests.variant.eq('field_adjusted')]
        lo,hi=ax.get_ylim();span=hi-lo;cursor=hi
        for r in tt[tt.test.eq('Mann-Whitney U')&tt.p_adjusted.lt(.05)].itertuples():
            i,j=GROUPS.index(r.group_1),GROUPS.index(r.group_2)
            ax.plot([i,i,j,j],[cursor,cursor+.035*span,cursor+.035*span,cursor],c='#222',lw=.9)
            symbol='***' if r.p_adjusted<.001 else '**' if r.p_adjusted<.01 else '*'
            ax.text((i+j)/2,cursor+.035*span,symbol,ha='center',va='bottom');cursor+=.14*span
        ax.set_ylim(lo,cursor+.09*span)
        stats_text=' '.join(f'{r.test}, {r.comparison}: p={r.p_value:.5g}, BH p={r.p_adjusted:.5g}.' for r in tt.itertuples())
        save(fig,'h1_'+cl+'_donor_associations','Immune localization: donor associations - '+CLASSES[cl].lower(),
             'Every point is an original full-data donor coefficient; T1D points are labeled by donor ID for the influence review. All donor IDs and values are retained in the accompanying tables. Black bars show the mean and individual 95% t confidence interval. All accepted eligible observations remain in the model. '
             'Ordinary Welch/t comparisons assess mean coefficients; rank companions assess donor coefficient distributions or signed ranks and are not identical null hypotheses. '
             'Asterisks indicate BH-adjusted Mann-Whitney pairwise p<.05 (*), <.01 (**), or <.001 (***); the mean and confidence bars do not change to rank statistics. '
             'BH correction families are kept separate by test type, broad immune versus subtype scope, and model variant. '+stats_text)
        t=obs[obs.object_class.eq(cl)&obs.subtype_id.eq('all_immune')&obs.variant.eq('field_adjusted')&obs.donor_status.eq('T1D')]
        ids=sorted(t.case_id.unique());fig,axes=plt.subplots(len(ids),2 if extended else 1,figsize=(11 if extended else 7,2.5*len(ids)),squeeze=False,layout='constrained')
        for i,case in enumerate(ids):
            a=t[t.case_id.eq(case)];s=sums[sums.fit_id.eq(a.fit_id.iloc[0])].iloc[0]
            ax=axes[i,0];ax.scatter(a.fitted,a.residual,c=COLORS['T1D'],s=28);ax.axhline(0,c='#777',lw=.8)
            ax.set(title=f'Donor {case}: {len(a)} objects, {int(s.residual_df)} residual df',xlabel='Fitted β-cell density (cells/mm²)',ylabel='Residual (cells/mm²)')
            if extended:
                ax=axes[i,1];z=a.standardized_residual.dropna().to_numpy()
                if len(z):stats.probplot(z,dist='norm',plot=ax)
                ax.set(title=f'Normal Q-Q plot: {len(z)} finite residuals',xlabel='Normal theoretical quantile',ylabel='Standardized residual')
        save(fig,'h1_'+cl+'_T1D_residuals','Immune localization model residuals - T1D '+CLASSES[cl].lower(),
             'Residual is observed minus fitted β-cell density. Each row is one T1D donor in the full field-adjusted model. Different donor panels use their own axis scales. '
             'The fitted model uses core immune fraction and surrounding-field immune density. No islet or donor was removed because of its residual. '
             'A fit with one residual degree of freedom has insufficient independent residual information to assess distribution shape; normality p values are not reported for fits with fewer than three residual degrees of freedom. '
             +('Q-Q panels compare finite standardized residuals with normal quantiles; they are diagnostic displays, not hypothesis-test p values. At unit leverage a standardized residual is undefined and is omitted from the Q-Q panel; that object remains in the original residual plot and primary model.' if extended else ''))
        if extended:
            d=pd.read_parquet(OUT/'data/h1_object_deletion.parquet');d=d[d.object_class.eq(cl)&d.subtype_id.eq('all_immune')&d.variant.eq('field_adjusted')&d.donor_status.eq('T1D')]
            fig,axes=plt.subplots(1,len(ids),figsize=(3.5*len(ids),4.5),layout='constrained',squeeze=False)
            for ax,case in zip(axes.flat,ids):
                a=d[d.case_id.eq(case)].copy();s=sums[sums.object_class.eq(cl)&sums.subtype_id.eq('all_immune')&sums.variant.eq('field_adjusted')&sums.case_id.eq(case)].iloc[0]
                ax.scatter(np.arange(len(a)),a.deleted_estimate,s=22,c=COLORS['T1D']);ax.axhline(s.estimate,c='#222',lw=1.2);ax.axhline(0,c='#aaa',ls='--',lw=.7)
                ax.set(title=f'Donor {case}',xlabel='Omitted object index',ylabel='Refitted coefficient')
            save(fig,'h1_'+cl+'_T1D_object_influence','Single-object influence on immune-localization coefficients - T1D '+CLASSES[cl].lower(),
                 'Points show the coefficient after omitting each object once; the solid horizontal line is the full-data coefficient, and the dashed line is zero. Coefficient units are β cells/mm² per percentage point core immune fraction. '
                 'Axes differ between donors to show the actual range. These are diagnostic refits, not replacement analyses or confidence intervals. Object IDs are saved with each deletion. '
                 'For original four-object fits, a deletion leaves zero residual degrees of freedom: the coefficient can be computed, but no valid residual-variance estimate, t test or confidence interval is reported. A deletion that makes the full original design rank deficient has no plotted coefficient; this is not a deletion from the primary analysis. All objects remain in the primary results.')

def h5():
    d=pd.read_csv(ROOT/'output/remaining_hypotheses_20261105/h5/data/donor_values.csv',dtype={'case_id':str})
    distribution=[]
    for (cl,endpoint),a in d.groupby(['object_class','endpoint']):
        distribution.append(donor_distribution_checks(a,dict(hypothesis='H5',object_class=cl,endpoint=endpoint)))
    pd.concat(distribution,ignore_index=True).to_csv(OUT/'statistics/h5_donor_distributions.csv',index=False)
    primary=d[d.endpoint.eq('beta_presence_percent')];tests=[];omission=[]
    for cl,a in primary.groupby('object_class'):
        meta=dict(hypothesis='H5',object_class=cl,endpoint='beta_presence_percent',scope='H5 primary',variant='primary')
        tt=donor_tests(a,meta);oo=donor_deletion_tests(a,meta)
        tests.append(tt[tt.kind.ne('within')]);omission.append(oo[oo.kind.ne('within')])
    # H5's existing correction family is per physical class, unlike H1's
    # two-class family; preserve that declaration for this unchanged endpoint.
    tests=pd.concat(tests,ignore_index=True);omission=pd.concat(omission,ignore_index=True)
    for table,extra in [(tests,[]),(omission,['omitted_case_id'])]:
        for keys,idx in table.groupby(['object_class','test',*extra]).groups.items():
            slots=1 if keys[1] in ['Welch ANOVA','Kruskal-Wallis'] else 3
            table.loc[idx,'p_adjusted']=planned_bh(table.loc[idx,'p_value'],slots)
            table.loc[idx,'adjustment_family']=f'H5 {keys[0]}; {keys[1]}; {slots} comparisons'
            table.loc[idx,'planned_slots']=slots
    tests.to_csv(OUT/'statistics/h5_primary_tests.csv',index=False)
    omission.to_csv(OUT/'statistics/h5_donor_omission_tests.csv',index=False)
    return dict(donor_endpoint_rows=len(d),primary_tests=len(tests),omission_tests=len(omission))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--extended',action='store_true');args=parser.parse_args()
    if args.extended:assert (OUT.parent/'audit/extended_methods_authorization.json').exists(),'Owner authorization record required'
    for p in ['data','statistics','figures','audit']:(OUT/p).mkdir(parents=True,exist_ok=True)
    result={'H1':h1(args.extended),'H5':h5(),'extended':args.extended,'source_changed':False,'Prism_exports':0}
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
