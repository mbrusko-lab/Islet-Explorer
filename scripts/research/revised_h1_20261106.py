"""Common-unit H1 regressions using saved accepted measurements only."""
from pathlib import Path
import hashlib
import itertools
import json
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_nov_mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.oneway import anova_oneway
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from macrophage_subtype_measurements import pool_subtype_objects

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'output/revised_hypotheses_20261106/h1'
BASE = ROOT/'output/app_hypotheses_20261104/h1_h4/data/h1_analysis_objects.csv'
SUB = ROOT/'output/h1_immune_subtypes_20261105/data/h1_subtype_objects.csv'
MAP = SUB.with_name('subtype_mapping.csv')
GROUPS = ['ND','Aab+','T1D']
COLORS = dict(zip(GROUPS,['#3778a8','#c26736','#34854f']))
CLASS = {'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
MANIFEST = []
COORDS = []
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'svg.fonttype':'none'})


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fit_group(d, adjusted, meta):
    rows=[]; inputs=[]
    for case,q in d.groupby('case_id',sort=True):
        q=q.dropna(subset=['immune_localization_fraction','beta_density_mm2','immune_density_field20_100_mm2']).copy()
        x=q.immune_localization_fraction.to_numpy()*100
        y=q.beta_density_mm2.to_numpy()
        z=np.log1p(q.immune_density_field20_100_mm2.to_numpy())
        active=bool(adjusted and len(z)>1 and np.std(z,ddof=1)>1e-12)
        X=np.column_stack([np.ones(len(q)),x,z]) if active else np.column_stack([np.ones(len(q)),x])
        rank=np.linalg.matrix_rank(X) if len(q) else 0
        residual_df=len(q)-X.shape[1]
        row={**meta,'case_id':case,'donor_status':q.donor_status.iloc[0] if len(q) else '',
             'n_objects':len(q),'parameters':X.shape[1],'rank':rank,'residual_df':residual_df,
             'field_adjustment_active':active,'estimable':False,'reason':'',
             'value':np.nan,'SE':np.nan,'lower':np.nan,'upper':np.nan}
        if len(q)<3 or residual_df<1:
            row['reason']='Insufficient observations for positive residual degrees of freedom'
        elif rank!=X.shape[1]:
            row['reason']='Exposure or nuisance term is not independently estimable'
        else:
            fit=sm.OLS(y,X).fit()
            # Independent residualization verifies the exposure coefficient.
            nuisance=X[:,[0,2]] if active else X[:,[0]]
            xr=x-nuisance@np.linalg.lstsq(nuisance,x,rcond=None)[0]
            yr=y-nuisance@np.linalg.lstsq(nuisance,y,rcond=None)[0]
            direct=float(xr@yr/(xr@xr))
            assert np.isclose(direct,fit.params[1],rtol=1e-8,atol=1e-8)
            row.update(estimable=True,value=float(fit.params[1]),SE=float(fit.bse[1]),
                       lower=float(fit.conf_int()[1,0]),upper=float(fit.conf_int()[1,1]),
                       independent_slope=direct,independent_error=abs(direct-fit.params[1]),
                       response_constant=bool(np.ptp(y)==0))
            q['fit_id']='|'.join(str(meta[k]) for k in ['object_class','subtype_id','variant'])+'|'+str(case)
            q['core_fraction_percent']=x;q['log_field_density']=z
            q['model_variant']=meta['variant'];q['field_adjustment_active']=active
            inputs.append(q)
        rows.append(row)
    return rows,inputs


def compare(values, meta):
    rows=[]; means=[]
    samples={g:values.loc[values.donor_status.eq(g),'value'].to_numpy(float) for g in GROUPS}
    def add(test,comparison,n,stat,p,estimate=np.nan,lower=np.nan,upper=np.nan,df1=np.nan,df2=np.nan,group_1='',group_2=''):
        if np.isfinite(p) and np.isfinite(stat):
            rows.append({**meta,'test':test,'comparison':comparison,'n_donors':n,'statistic':stat,
                         'df1':df1,'df2':df2,'estimate':estimate,'lower':lower,'upper':upper,
                         'p_value':p,'group_1':group_1,'group_2':group_2})
    for g,x in samples.items():
        n=len(x)
        if n<2: continue
        mean=x.mean();se=x.std(ddof=1)/np.sqrt(n);margin=stats.t.ppf(.975,n-1)*se
        means.append({**meta,'donor_status':g,'n_donors':n,'mean':mean,'lower':mean-margin,'upper':mean+margin})
        if se>0:
            t=mean/se;p=2*stats.t.sf(abs(t),n-1)
            add('One-sample t-test',g+' association versus zero',n,t,p,mean,mean-margin,mean+margin,df2=n-1,group_1=g)
    if all(len(x)>=2 and x.var(ddof=1)>0 for x in samples.values()):
        result=anova_oneway(list(samples.values()),use_var='unequal',welch_correction=True)
        add('Welch ANOVA','ND vs Aab+ vs T1D',sum(map(len,samples.values())),result.statistic,result.pvalue,df1=result.df_num,df2=result.df_denom)
    for g,h in itertools.combinations(GROUPS,2):
        x,y=samples[g],samples[h]
        if len(x)<2 or len(y)<2:continue
        a=x.var(ddof=1)/len(x);b=y.var(ddof=1)/len(y)
        if a+b<=0:continue
        diff=x.mean()-y.mean();se=np.sqrt(a+b)
        df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1))
        t=diff/se;p=2*stats.t.sf(abs(t),df);margin=stats.t.ppf(.975,df)*se
        independent=stats.ttest_ind(x,y,equal_var=False)
        assert np.isclose(p,independent.pvalue,atol=1e-12)
        add('Welch t-test',g+' minus '+h,len(x)+len(y),t,p,diff,diff-margin,diff+margin,df2=df,group_1=g,group_2=h)
    return rows,means


def adjust(tests, subtype_count=0):
    tests['adjustment_family']='';tests['p_adjusted']=np.nan;tests['planned_slots']=0
    for (sid,var,kind),idx in tests.groupby(['subtype_scope','variant','test']).groups.items():
        if kind not in ['Welch ANOVA','Welch t-test','One-sample t-test']:continue
        multiplier={'Welch ANOVA':1,'Welch t-test':3,'One-sample t-test':3}[kind]
        slots=(2 if sid=='Broad immune' else subtype_count)*multiplier
        p=tests.loc[idx,'p_value'].to_numpy();assert len(p)<=slots
        q=multipletests(np.r_[p,np.ones(slots-len(p))],method='fdr_bh')[1][:len(p)]
        tests.loc[idx,'p_adjusted']=q
        tests.loc[idx,'adjustment_family']=f'H1 {sid}; {var}; {kind}; {slots} planned comparisons'
        tests.loc[idx,'planned_slots']=slots
    assert np.isfinite(tests.p_adjusted).all()
    return tests


def foundation(raw):
    endpoints=[('immune_density_core_mm2','Core immune density','Immune cells/mm² core',1),
               ('immune_density_peri_mm2','Peri immune density','Immune cells/mm² peri tissue',1),
               ('immune_density_field20_100_mm2','Surrounding immune density','Immune cells/mm² surrounding tissue',1),
               ('immune_localization_fraction','Core immune allocation','Immune cells in core (%)\nof core + peri immune cells',100)]
    values=[];records=[]
    for cl in CLASS:
        q=raw[raw.object_class.eq(cl)&raw.n_beta_core.gt(0)]
        for col,label,unit,mult in endpoints:
            d=q.groupby(['case_id','donor_status'])[col].mean().mul(mult).rename('value').reset_index()
            d['object_class']=cl;d['endpoint']=col;values.append(d)
            meta=dict(hypothesis='H1',object_class=cl,subtype_id='all_immune',subtype_scope='Measurement',
                      variant='measurement',endpoint=col,endpoint_label=label,units=unit)
            rr,_=compare(d,meta);records.extend(r for r in rr if r['test']!='One-sample t-test')
    t=pd.DataFrame(records);v=pd.concat(values,ignore_index=True)
    for test,idx in t.groupby('test').groups.items():
        n=8 if test=='Welch ANOVA' else 24
        p=t.loc[idx,'p_value'].to_numpy()
        t.loc[idx,'p_adjusted']=multipletests(np.r_[p,np.ones(n-len(p))],method='fdr_bh')[1][:len(p)]
        t.loc[idx,'adjustment_family']=f'H1 measurement foundations; {test}; {n} planned comparisons'
        t.loc[idx,'planned_slots']=n
    for cl in CLASS:
        fig,axes=plt.subplots(2,2,figsize=(11.5,8.5),layout='constrained');parts=[]
        for ax,(col,label,unit,_) in zip(axes.flat,endpoints):
            vv=v[v.object_class.eq(cl)&v.endpoint.eq(col)];tt=t[t.object_class.eq(cl)&t.endpoint.eq(col)]
            dots(ax,vv,tt,label,unit,'h1_foundation_'+cl+'_'+col)
            parts.append(label+'. '+statistics_legend(tt))
        save(fig,'h1_'+cl+'_regional_measurements','Immune measurements around β-containing '+CLASS[cl].lower(),
             'Each point is the donor arithmetic mean across eligible β-containing objects; black marks show the mean across donors and 95% t confidence intervals. '
             'Core is the endocrine polygon, peri the tissue-supported 0–20 µm band, and surrounding tissue the 20–100 µm field excluding all endocrine cores and peri bands. '
             'Density uses the actual compartment area, and immune allocation uses core/(core+peri) accepted immune cells. '
             'These are object-associated measurements; overlapping neighborhoods are not treated as unique whole-section counts. '
             'The surrounding-field measurement is the regional-exposure variable in the revised regression. '
             'Welch ANOVA and pairwise Welch t-tests compare disease groups; BH families have eight overall and 24 pairwise planned comparisons across four measurements and two physical classes. '
             'Asterisks mark corrected pairwise p<.05, .01 and .001. '+' '.join(parts),cl)
    v.to_csv(OUT/'data/regional_measurements_by_donor.csv',index=False)
    return t


def stars(p):
    return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''


def dots(ax,vals,tt,title,ylabel,context):
    pairs=tt[tt.test.eq('Welch t-test')]
    active=[g for g in GROUPS if g in set(pairs.group_1)|set(pairs.group_2)]
    if len(active)<2:return False
    extent=[]
    for i,g in enumerate(active):
        q=vals[vals.donor_status.eq(g)].sort_values('case_id');y=q.value.to_numpy()
        x=i+np.linspace(-.13,.13,len(q));ax.scatter(x,y,color=COLORS[g],s=29,zorder=3)
        m=y.mean();e=stats.t.ppf(.975,len(y)-1)*stats.sem(y)
        ax.errorbar(i,m,yerr=e,fmt='_',ms=22,c='#222',capsize=4,lw=1.3,zorder=4)
        extent.extend([*y,m-e,m+e])
        for xx,r in zip(x,q.itertuples()):COORDS.append(dict(figure=context,case_id=r.case_id,donor_status=g,x=xx,y=r.value))
    lo,hi=min(extent),max(extent);span=max(hi-lo,1e-4);cursor=hi+.12*span
    for r in pairs.itertuples():
        if stars(r.p_adjusted):
            i,j=active.index(r.group_1),active.index(r.group_2)
            ax.plot([i,i,j,j],[cursor,cursor+.025*span,cursor+.025*span,cursor],c='#222',lw=.8)
            ax.text((i+j)/2,cursor+.025*span,stars(r.p_adjusted),ha='center',va='bottom');cursor+=.16*span
    ax.axhline(0,ls='--',c='#999',lw=.7)
    ax.set(xticks=range(len(active)),xticklabels=active,ylabel=ylabel,title=title,
           ylim=(min(lo-.10*span,0),cursor+.07*span),xlim=(-.45,len(active)-.55))
    assert all(ax.get_ylim()[0]<=y<=ax.get_ylim()[1] for y in extent)
    return True


def counts_legend(counts):
    parts=[]
    for group in GROUPS:
        if group not in counts:continue
        value=counts[group]
        if isinstance(value,dict):
            details=', '.join(f'{int(value[key])} {key}' for key in ['donors','objects'] if key in value)
        else:
            details=f'{int(value)} donors'
        parts.append(group+': '+details)
    return '; '.join(parts)


def statistics_legend(tt):
    parts=[]
    for r in tt.itertuples():
        s=f'{r.comparison}: {r.test}, n={int(r.n_donors)} donors, p={r.p_value:.5g}, BH-adjusted p={r.p_adjusted:.5g}'
        if np.isfinite(r.estimate):s+=f', estimate {r.estimate:.5g} (95% CI {r.lower:.5g} to {r.upper:.5g})'
        parts.append(s+'.')
    return ' '.join(parts)


def save(fig,stem,title,legend,cl):
    fig.suptitle(title,fontsize=15)
    p=OUT/'figures'/f'{stem}.png'
    fig.savefig(p,dpi=190,bbox_inches='tight',facecolor='white')
    fig.savefig(p.with_suffix('.svg'),bbox_inches='tight',facecolor='white');plt.close(fig)
    p.with_name(stem+'_legend.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis='H1',title=title,path=str(p),svg=str(p.with_suffix('.svg')),legend=legend,object_class=cl))


def figures(raw,co,tests,labels):
    units='β cells/mm² per percentage point\nof core immune fraction'
    common=('Colored points are donors; black marks show group means and 95% t confidence intervals. '
            'Disease comparisons use Welch ANOVA and two-sided Welch t-tests, with equal donor weight. '
            'Separate one-sample t-tests compare mean donor associations with zero. Asterisks indicate BH-adjusted pairwise p<0.05 (*), <0.01 (**), or <0.001 (***). '
            'Regressions use β-cell density in cells/mm² and core/(core+peri) immune fraction in percent; there is no donor-specific standardization. '
            'The adjusted model adds log1p immune density in surrounding 20–100 µm tissue, excluding all endocrine cores and their 20-µm bands. '
            'Thus the adjustment addresses regional immune exposure, not every original geometry or nearby-burden term. ')
    broad=co[co.subtype_id.eq('all_immune')&co.estimable]
    for cl in CLASS:
        fig,axes=plt.subplots(1,3,figsize=(14.5,4.9),layout='constrained')
        chunks=[]
        variants=[('field_adjusted','A  Regional-field adjusted'),('unadjusted','B  Unadjusted'),('all_objects_field_adjusted','C  Including β-absent objects')]
        for ax,(v,title) in zip(axes,variants):
            a=broad[broad.object_class.eq(cl)&broad.variant.eq(v)]
            tt=tests[tests.object_class.eq(cl)&tests.subtype_id.eq('all_immune')&tests.variant.eq(v)]
            if not dots(ax,a,tt,title,units,'h1_'+cl+'_'+v):ax.remove();continue
            ns=a.groupby('donor_status').agg(donors=('case_id','size'),objects=('n_objects','sum')).to_dict('index')
            chunks.append(title+'. '+counts_legend(ns)+'. '+statistics_legend(tt))
        save(fig,'h1_'+cl+'_associations','Immune localization and β-cell density — '+CLASS[cl].lower(),common+
             'Panels A and B include objects containing at least one accepted β cell and at least one nearby immune cell. '
             'C includes eligible β-absent objects in addition; it does not fit a β-density association within β-absent objects alone. '
             'Broad-immune corrections retain two physical-class overall comparisons, six pairs, and six within-state tests as distinct families per model. '+' '.join(chunks),cl)
        q=raw[raw.object_class.eq(cl)&raw.n_beta_core.gt(0)].copy()
        eligible=set(broad[broad.object_class.eq(cl)&broad.variant.eq('field_adjusted')].case_id)
        q=q[q.case_id.isin(eligible)]
        fig,axes=plt.subplots(1,3,figsize=(14,4.7),layout='constrained')
        for ax,g in zip(axes,GROUPS):
            a=q[q.donor_status.eq(g)]
            ax.scatter(a.immune_localization_fraction*100,a.beta_density_mm2,s=17,alpha=.48,c=COLORS[g],linewidths=0)
            ax.set(title=g,xlabel='Immune cells in core (%)\nof core + peri immune cells',ylabel='Core β-cell density (cells/mm²)')
        save(fig,'h1_'+cl+'_measured_scatter','Measured localization and β-cell density — '+CLASS[cl].lower(),
             'Each point is one β-containing endocrine object entering an estimable regional-field-adjusted donor regression. '
             'These panels show measured values; there is no pooled regression line or pooled p value. The donor-level disease comparisons and regional-exposure adjustment are shown in the association figure. '
             'Immune-cell identities, areas, and complete-neighborhood eligibility are unchanged. '+counts_legend(q.groupby('donor_status').agg(objects=('islet_id','size'),donors=('case_id','nunique')).to_dict('index'))+'.',cl)
    # Subtypes remain separated from the broad union and from physical clusters.
    for family,ids in [('immune_types',labels[labels.subtype_family.isin(['nonmacrophage','macrophage_aggregate'])].subtype_id.tolist()),
                       ('macrophage_profiles',labels[labels.subtype_family.eq('macrophage_profile')].subtype_id.tolist())]:
        ids=[sid for sid in ids if len(tests[tests.subtype_id.eq(sid)&tests.variant.eq('field_adjusted')&tests.test.eq('Welch t-test')])]
        if not ids:continue
        nr=int(np.ceil(len(ids)/3));fig,axes=plt.subplots(nr,3,figsize=(15,4.0*nr+.6),layout='constrained',squeeze=False)
        legend=[]
        for ax,sid in zip(axes.flat,ids):
            a=co[co.subtype_id.eq(sid)&co.variant.eq('field_adjusted')&co.estimable]
            tt=tests[tests.subtype_id.eq(sid)&tests.variant.eq('field_adjusted')]
            label=labels.set_index('subtype_id').loc[sid,'subtype_label'].replace(' LGALS3','\nLGALS3')
            dots(ax,a,tt,label,units,'h1_subtype_'+sid)
            legend.append(label.replace('\n',' ')+'; '+counts_legend(a.groupby('donor_status').size().to_dict())+'. '+statistics_legend(tt))
        for ax in list(axes.flat)[len(ids):]:ax.remove()
        save(fig,'h1_'+family+'_adjusted','Immune-subtype localization and β-cell density — islets',common+
             'Each subtype uses its own accepted core, peri and outer-field counts in β-containing physical Islets. Objects with no nearby cells of that subtype have undefined localization and do not enter its fit. '
             'Only subtypes and disease groups with a calculated comparison are plotted. Zero-variance field covariates are omitted and recorded. '
             'Secondary adjustment includes all planned subtypes and their three disease pairs and within-state tests, separately. '
             'All macrophages includes both Gal3 phenotypes. The broad immune union has its own comparison family. '+' '.join(legend),'Islet')


def main():
    for d in ['data','statistics','figures','audit']:(OUT/d).mkdir(parents=True,exist_ok=True)
    spec=json.loads((OUT.parent/'analysis_revision_specification.json').read_text())['H1']
    (OUT/'analysis_specification_before_fit.json').write_text(json.dumps(spec,indent=2)+'\n')
    raw=pd.read_csv(BASE,dtype={'case_id':str})
    sub,labels=pool_subtype_objects(pd.read_csv(SUB,dtype={'case_id':str}),pd.read_csv(MAP))
    assert len(raw)==3639 and raw.islet_id.is_unique and raw.case_id.nunique()==20
    broad=sub[sub.subtype_id.eq('all_immune')].set_index('islet_id').sort_index()
    original=raw[raw.object_class.eq('Islet')].set_index('islet_id').sort_index()
    cols=['n_beta_core','beta_density_mm2','n_immune_core','n_immune_peri','immune_density_field20_100_mm2']
    np.testing.assert_allclose(broad[cols],original[cols],rtol=1e-12)
    co=[];inputs=[]
    for cl in CLASS:
        for var in ['field_adjusted','unadjusted','all_objects_field_adjusted']:
            q=raw[raw.object_class.eq(cl)&raw.n_immune_nearby.gt(0)].copy()
            if var!='all_objects_field_adjusted':q=q[q.n_beta_core.gt(0)]
            meta=dict(hypothesis='H1',object_class=cl,subtype_id='all_immune',subtype_scope='Broad immune',variant=var)
            r,z=fit_group(q,var!='unadjusted',meta);co+=r;inputs+=z
    for sid in labels.loc[labels.subtype_id.ne('all_immune'),'subtype_id']:
        q=sub[sub.subtype_id.eq(sid)&sub.n_beta_core.gt(0)&sub.n_immune_nearby.gt(0)].copy()
        for var in ['field_adjusted','unadjusted']:
            meta=dict(hypothesis='H1',object_class='Islet',subtype_id=sid,subtype_scope='Immune subtypes',variant=var)
            r,z=fit_group(q,var!='unadjusted',meta);co+=r;inputs+=z
    co=pd.DataFrame(co);co.to_csv(OUT/'statistics/donor_coefficients.csv',index=False)
    pd.concat(inputs,ignore_index=True).to_parquet(OUT/'data/model_inputs.parquet',index=False)
    alltests=[];allmeans=[]
    keys=['hypothesis','object_class','subtype_id','subtype_scope','variant']
    for k,q in co[co.estimable].groupby(keys):
        r,m=compare(q,dict(zip(keys,k)));alltests+=r;allmeans+=m
    tests=adjust(pd.DataFrame(alltests),int(labels.subtype_id.ne('all_immune').sum()))
    tests['endpoint']='Localization–β-density slope'
    foundations=foundation(raw)
    pd.concat([tests,foundations],ignore_index=True).to_csv(OUT/'statistics/tests.csv',index=False)
    pd.DataFrame(allmeans).to_csv(OUT/'statistics/group_means.csv',index=False)
    raw.to_parquet(OUT/'data/broad_immune_objects.parquet',index=False)
    labels.to_csv(OUT/'data/subtype_mapping.csv',index=False)
    figures(raw,co,tests,labels)
    pd.DataFrame(COORDS).to_csv(OUT/'audit/plotted_donor_coordinates.csv',index=False)
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')
    methods=('Accepted source measurements are reused from the current 20-donor app release and previously verified complete-neighborhood H1 inputs. '
             'Physical Islets and EndocrineClusters are analyzed separately. Broad immune union includes accepted T cells, B cells, macrophage profiles and Hematopoietic CD45+ cells. '
             'Core fraction is core immune count divided by the unique core-plus-peri immune count, expressed as percent. Core β density uses accepted β-cell count divided by core area. '
             'The surrounding field is tissue 20–100 µm from the core, excluding endocrine cores and their peri bands; it is not the whole tissue section.\n\n'
             'The revised primary model within each donor is ordinary linear regression: β density ~ core fraction (%) + log1p surrounding immune density. '
             'This restores the regional exposure condition while using only two predictors and common measurement units. It does not claim adjustment for every original geometry or nearby-burden term. '
             'A constant field covariate adds no within-donor adjustment and is omitted. Positive residual degrees of freedom and independent exposure variation are required; failed fits remain audit-only. '
             'The same β-positive population is used for unadjusted companion fits; a broad-immune all-object companion also includes β-absent objects. '
             'β-absent-only immune fraction and core immune-density comparisons are unchanged and available in the preceding subtype report.\n\n'
             'Disease comparisons use Welch ANOVA and two-sided Welch t-tests on one coefficient per donor, with equal weight. Within-disease association tests use one-sample donor t-tests, separately. '
             'Pointwise confidence intervals are 95% t intervals. Prespecified within-hypothesis BH families are recorded for each test. The ten-hypothesis inventory is separate from figure correction families. '
             'Subtype fits use existing Islet subtype counts and subtype-specific regional fields; physical-cluster subtype inputs are not reconstructed. '
             'Sparse subtype comparisons that cannot be calculated are omitted from public plots and statistics. There are no zero-as-missing replacements.\n\n'
             'Methods are represented in the existing local-paper inventory: ordinary regression (ProtocolForRapid5Plex p26; Heide p23), Welch comparisons (Seay, Tissue distribution and clonal diversity, p17). '
             'No new meaningful-effect cutoff or equivalence test is introduced. Estimates, confidence intervals and p values are reported without assigning biological if–then branches. No Prism exports.')
    (OUT/'methods.txt').write_text(methods+'\n')
    sources={str(p.relative_to(ROOT)):digest(p) for p in [BASE,SUB,MAP]}
    validation=dict(status='passed',sources=sources,broad_subtype_source_reconciliation=True,
                    donor_fits=int(co.estimable.sum()),fit_attempts=len(co),calculated_tests=len(tests)+len(foundations),
                    independent_residualization_max_error=float(co.independent_error.max()),
                    figures=len(MANIFEST),all_plotted_donor_values_and_intervals_visible=True,
                    source_data_changed=False,Prism_exports=0,biological_interpretation=False)
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2))
    print(tests[(tests.subtype_id=='all_immune')&(tests.test=='Welch ANOVA')][['object_class','variant','n_donors','p_value','p_adjusted']].to_string(index=False))


if __name__=='__main__':main()
