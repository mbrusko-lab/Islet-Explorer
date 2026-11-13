#!/usr/bin/env python3
"""Common-unit donor analyses of unchanged, accepted H2–H4 measurements."""
from pathlib import Path
import hashlib
import itertools
import json
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_nov_mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.oneway import anova_oneway
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'output/revised_hypotheses_20261106/h2_h4'
SRC = ROOT/'output/app_hypotheses_20261104/h1_h4/data'
PREV = ROOT/'output/remaining_hypotheses_20261105/h2_h4'
GROUPS = ['ND', 'Aab+', 'T1D']
COLORS = {'ND':'#3778a8', 'Aab+':'#c26736', 'T1D':'#34854f'}
CLASSES = ['Islet', 'EndocrineCluster']
CLABEL = {'Islet':'Islets', 'EndocrineCluster':'Endocrine clusters'}
KEYS = ['hypothesis','variant','object_class','endpoint','endpoint_label','family','units']
VALUES, COEFS, OMITTED, MODEL_CHECKS, SOURCES, COMPARTMENTS = [], [], [], [], [], []
MANIFEST, PLOT_CHECKS = [], []
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                     'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})

def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def source(path):
    path = Path(path)
    SOURCES.append({'path':str(path),'sha256':sha(path)})
    d = pd.read_parquet(path)
    d['case_id'] = d.case_id.astype(str)
    return d

def add_values(d, h, variant, cls, endpoint, label, family, units):
    for r in d.itertuples():
        VALUES.append(dict(hypothesis=h, variant=variant, object_class=cls,
            endpoint=endpoint, endpoint_label=label, family=family, units=units,
            case_id=r.case_id, donor_status=r.donor_status, n_objects=r.n_objects,
            value=float(r.value)))

def measurement(d, h, cls, column, label, units, variant='primary', family='measurements'):
    q = d[np.isfinite(d[column])]
    a = q.groupby(['case_id','donor_status'])[column].agg(['mean','size']).reset_index()
    a = a.rename(columns={'mean':'value','size':'n_objects'})
    add_values(a,h,variant,cls,column,label,family,units)

def model(d, h, variant, cls, x, y, controls, label, units, family):
    d = d[np.isfinite(d[[x,y]+controls]).all(axis=1)].copy()
    records = []
    for (case,status), a in d.groupby(['case_id','donor_status']):
        varying = [c for c in controls if a[c].std(ddof=1)>1e-12]
        names = [x]+varying
        # Centering improves conditioning and leaves common-unit slopes unchanged.
        X = np.column_stack([np.ones(len(a))]+[(a[c]-a[c].mean()).to_numpy() for c in names])
        rank = np.linalg.matrix_rank(X)
        if not a[x].std(ddof=1)>1e-12 or rank != X.shape[1] or len(a)<=rank:
            OMITTED.append(dict(hypothesis=h,variant=variant,object_class=cls,case_id=case,
                n_objects=len(a),parameters=X.shape[1],rank=int(rank),reason='No varying identifiable exposure with positive residual degrees of freedom'))
            continue
        fit = sm.OLS(a[y].to_numpy(),X).fit()
        b = float(fit.params[1]); se=float(fit.bse[1]); df=int(fit.df_resid)
        lower,upper = fit.conf_int()[1]
        independent = np.linalg.lstsq(X,a[y].to_numpy(),rcond=None)[0][1]
        MODEL_CHECKS.append(abs(b-independent))
        row = dict(hypothesis=h,variant=variant,object_class=cls,case_id=case,
            donor_status=status,n_objects=len(a),parameters=X.shape[1],residual_df=df,
            estimate=b,SE=se,lower=float(lower),upper=float(upper),
            formula=y+' ~ '+ ' + '.join(names),exposure=x,response=y,
            exposure_sd=float(a[x].std(ddof=1)),response_sd=float(a[y].std(ddof=1)),
            response_constant=bool(a[y].std(ddof=1)<1e-12),units=units)
        COEFS.append(row)
        records.append(dict(case_id=case,donor_status=status,n_objects=len(a),value=b))
    if records:
        add_values(pd.DataFrame(records),h,variant,cls,'slope',label,family,units)

def prepare():
    h2 = source(SRC/'h2_analysis_objects.parquet')
    h3 = source(SRC/'h3_analysis_objects.parquet')
    h4 = source(SRC/'h4_analysis_objects.parquet')
    lymph = source(PREV/'data/h3_lymphatic_objects.parquet')
    for cls in CLASSES:
        d = h2[h2.object_class.eq(cls)].copy()
        d['coverage_percent'] = d.coliv_coverage_2um*100
        for width in [2,5]:
            x=f'coverage_{width}um_percent';d[x]=d[f'coliv_coverage_{width}um']*100
            for response in ['core_density','log_density']:
                variant='primary' if width==2 and response=='core_density' else f'band{width}_{response}'
                units='Core immune cells/mm² per percentage point coverage' if response=='core_density' else 'ln(1+core immune cells/mm²) per percentage point coverage'
                model(d,'H2',variant,cls,x,response,['peri_density_log'],
                      'Coverage–core immune density association',units,'primary' if variant=='primary' else 'sensitivity')
        for c,label,unit in [('coverage_percent','ColIV boundary coverage','%'),
            ('immune_density_core_mm2','Core immune density','Immune cells/mm² core'),
            ('immune_density_peri_mm2','Peri immune density','Immune cells/mm² peri'),
            ('immune_density_field20_100_mm2','Surrounding immune density','Immune cells/mm², 20–100 µm field')]:
            measurement(d,'H2',cls,c,label,unit)
        for variant in ['primary','CK19','all_exocrine']:
            a=h4[h4.object_class.eq(cls)&h4.variant.eq(variant)].copy()
            a['macrophage_share_percent']=100*a.myeloid_fraction
            a['log_positive_pool']=np.log1p(a.positive_pool_density_mm2)
            a['log_immune']=np.log1p(a.immune_density_mm2)
            model(a,'H4',variant,cls,'macrophage_share_percent','beta_density_mm2',
                  ['log_positive_pool','log_immune'],'Source allocation–β-cell density association',
                  'β cells/mm² core per percentage point macrophage source share','primary' if variant=='primary' else 'sensitivity')
            if variant=='primary':
                for c,label,unit in [('macrophage_share_percent','LGALS3+ macrophage source share','%'),
                    ('positive_pool_density_mm2','Combined LGALS3+ source density','LGALS3+ source cells/mm² core + peri'),
                    ('immune_density_mm2','Nearby immune density','Immune cells/mm² core + peri'),
                    ('n_macrophage_positive','LGALS3+ macrophages','Mean cells per object neighborhood'),
                    ('n_epithelial_positive','LGALS3+ epithelial cells','Mean cells per object neighborhood')]:
                    measurement(a,'H4',cls,c,label,unit)
        for width in [10,5,20]:
            a = h3[h3.object_class.eq(cls)&h3.width_um.eq(width)].copy()
            a['n_objects']=1
            c = a.groupby(['case_id','donor_status'])[['n_near','n_reference','near_area_um2','reference_area_um2','n_objects']].sum().reset_index()
            c['near_density_mm2']=c.n_near*1e6/c.near_area_um2
            c['reference_density_mm2']=c.n_reference*1e6/c.reference_area_um2
            c['difference']=c.near_density_mm2-c.reference_density_mm2
            c['width_um']=width;c['object_class']=cls
            COMPARTMENTS.append(c)
            variant='primary' if width==10 else f'width{width}'
            a=c.rename(columns={'difference':'value'})
            add_values(a,'H3',variant,cls,'difference','Vessel-near minus reference immune density',
                       'primary' if width==10 else 'sensitivity','Immune cells/mm²')
            if width==10:
                for col,label in [('near_density_mm2','Vessel-near immune density'),('reference_density_mm2','Reference immune density')]:
                    add_values(c.rename(columns={col:'value'}),'H3','primary',cls,col,label,'measurements','Immune cells/mm²')
        a=lymph[lymph.object_class.eq(cls)].copy()
        a['vessel_area_percent']=100*a.peri_capillary_area_fraction
        model(a,'H3','lymphatic_distance',cls,'log_lymphatic_distance','immune_density_peri_mm2',
            ['vessel_area_percent'],'Lymphatic distance–peri immune density association',
            'Peri immune cells/mm² per ln(1+distance in µm)','lymphatic_alternative')
        for c,label,unit in [('lymphatic_boundary_distance_um','Nearest lymphatic boundary distance','µm'),
            ('vessel_area_percent','Peri vessel area','% of peri area'),('immune_density_peri_mm2','Peri immune density','Immune cells/mm² peri')]:
            measurement(a,'H3',cls,c,label,unit,'lymphatic_distance','lymphatic_measurements')
    return h2,h3,h4,lymph

def welch_anova(arrays):
    n=np.array([len(x) for x in arrays]); means=np.array([np.mean(x) for x in arrays]); var=np.array([np.var(x,ddof=1) for x in arrays])
    if min(n)<2 or np.any(var<=0): return None
    k=len(arrays);w=n/var;wm=np.sum(w*means)/sum(w)
    B=np.sum((1-w/sum(w))**2/(n-1))
    F=np.sum(w*(means-wm)**2)/(k-1)/(1+2*(k-2)*B/(k*k-1))
    df2=(k*k-1)/(3*B);p=stats.f.sf(F,k-1,df2)
    independent=anova_oneway(arrays,use_var='unequal')
    assert abs(p-independent.pvalue)<1e-10
    return F,k-1,df2,p

def calculate_tests(values):
    rows=[];means=[]
    for keys,d in values.groupby(KEYS,sort=False):
        meta=dict(zip(KEYS,keys));arrays={g:d.loc[d.donor_status.eq(g),'value'].to_numpy() for g in GROUPS}
        for g,x in arrays.items():
            if len(x)<2: continue
            mid=np.mean(x);se=stats.sem(x);ci=stats.t.ppf(.975,len(x)-1)*se
            means.append(dict(**meta,donor_status=g,n_donors=len(x),mean=mid,SE=se,lower=mid-ci,upper=mid+ci))
        base=dict(**meta,n_donors=len(d),n_1=np.nan,n_2=np.nan,group_1='',group_2='',estimate=np.nan,lower=np.nan,upper=np.nan)
        omnibus=welch_anova(list(arrays.values()))
        if omnibus:
            F,df1,df2,p=omnibus
            rows.append(dict(base,test='Welch ANOVA',comparison='ND vs Aab+ vs T1D',scope='disease_omnibus',statistic=F,df1=df1,df2=df2,p_value=p))
        for g1,g2 in itertools.combinations(GROUPS,2):
            a,b=arrays[g1],arrays[g2]
            if min(len(a),len(b))<2 or np.var(a,ddof=1)+np.var(b,ddof=1)==0: continue
            t=stats.ttest_ind(a,b,equal_var=False);ci=t.confidence_interval()
            r=dict(base,n_donors=len(a)+len(b),n_1=len(a),n_2=len(b),group_1=g1,group_2=g2,
                estimate=np.mean(a)-np.mean(b),lower=ci.low,upper=ci.high)
            rows.append(dict(r,test='Welch t-test',comparison=g1+' vs '+g2,scope='disease_pair',statistic=t.statistic,df1=1,df2=t.df,p_value=t.pvalue))
        if meta['endpoint'] in ['slope','difference']:
            for g,x in arrays.items():
                if len(x)<2 or np.var(x,ddof=1)==0: continue
                t=stats.ttest_1samp(x,0);ci=t.confidence_interval()
                r=dict(base,n_donors=len(x),n_1=len(x),n_2=0,group_1=g,estimate=x.mean(),lower=ci.low,upper=ci.high)
                rows.append(dict(r,test='Paired t-test' if meta['endpoint']=='difference' else 'One-sample t-test',
                    comparison=g+(' near vs reference' if meta['endpoint']=='difference' else ' association vs zero'),
                    scope='within_disease',statistic=t.statistic,df1=1,df2=t.df,p_value=t.pvalue))
    tests=pd.DataFrame(rows)
    tests['p_adjusted']=np.nan;tests['adjustment_family']='';tests['planned_family_tests']=0
    for (h,fam,scope),idx in tests.groupby(['hypothesis','family','scope']).groups.items():
        # Both physical classes belong to the same declared hypothesis family.
        n_end=len(values[values.hypothesis.eq(h)&values.family.eq(fam)][['variant','object_class','endpoint']].drop_duplicates())
        planned=n_end*(3 if scope in ['disease_pair','within_disease'] else 1)
        p=tests.loc[idx,'p_value'].to_numpy();q=multipletests(np.r_[p,np.ones(planned-len(p))],method='fdr_bh')[1][:len(p)]
        tests.loc[idx,'p_adjusted']=q;tests.loc[idx,'planned_family_tests']=planned
        tests.loc[idx,'adjustment_family']=f'{h}: {fam}; {scope}; both physical classes; {planned} planned tests'
    assert np.isfinite(tests[['p_value','p_adjusted']]).all().all()
    return tests,pd.DataFrame(means)

def pick(d,h,cls,endpoint,variant='primary'):
    return d[d.hypothesis.eq(h)&d.object_class.eq(cls)&d.endpoint.eq(endpoint)&d.variant.eq(variant)]

def stars(p): return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''

def panel(ax,h,cls,endpoint,title,ylabel,variant='primary'):
    d=pick(VAL,h,cls,endpoint,variant);m=pick(MEANS,h,cls,endpoint,variant)
    if d.empty: ax.remove();return
    shown=[]
    for i,g in enumerate(GROUPS):
        q=d[d.donor_status.eq(g)].sort_values('case_id');r=m[m.donor_status.eq(g)].iloc[0]
        ys=q.value.to_numpy();ax.scatter(i+np.linspace(-.12,.12,len(ys)),ys,s=28,c=COLORS[g],zorder=3)
        ax.errorbar(i,r['mean'],yerr=[[r['mean']-r.lower],[r.upper-r['mean']]],fmt='_',ms=18,c='black',capsize=4,lw=1.2,zorder=4)
        shown.extend([*ys,r.lower,r.upper])
    if endpoint in ['slope','difference']: ax.axhline(0,c='#888',ls='--',lw=.8)
    low,high=min(shown),max(shown);span=max(high-low,abs(high)*.1,1e-6)
    pairs=pick(TESTS,h,cls,endpoint,variant);pairs=pairs[pairs.scope.eq('disease_pair')&pairs.p_adjusted.lt(.05)]
    y=high+.12*span
    for r in pairs.itertuples():
        a,b=GROUPS.index(r.group_1),GROUPS.index(r.group_2)
        ax.plot([a,a,b,b],[y,y+.025*span,y+.025*span,y],c='black',lw=.8)
        ax.text((a+b)/2,y+.035*span,stars(r.p_adjusted),ha='center',va='bottom');y+=.16*span
    ax.set(xticks=range(3),xticklabels=GROUPS,title=title,ylabel=ylabel,xlim=(-.45,2.45),ylim=(low-.12*span,y+.12*span))
    PLOT_CHECKS.append(dict(hypothesis=h,object_class=cls,endpoint=endpoint,variant=variant,all_points_and_intervals_visible=all(ax.get_ylim()[0]<=v<=ax.get_ylim()[1] for v in shown)))

def statistics_legend(h,cls,items):
    chunks=[]
    for i,(endpoint,variant,label) in enumerate(items):
        t=pick(TESTS,h,cls,endpoint,variant)
        chunks.append(f'{chr(65+i)}: {label}.')
        for r in t.itertuples():
            desc=f'{r.comparison}, {r.test}, n={int(r.n_donors)}, statistic={r.statistic:.4g}, df={r.df2:.4g}'
            if r.scope=='disease_omnibus':desc=f'{r.comparison}, Welch F({int(r.df1)}, {r.df2:.4g})={r.statistic:.4g}, n={int(r.n_donors)}'
            if np.isfinite(r.estimate):desc+=f', estimate={r.estimate:.4g}, 95% CI [{r.lower:.4g}, {r.upper:.4g}]'
            chunks.append(desc+f', raw p={r.p_value:.5g}, BH p={r.p_adjusted:.5g}.')
    return ' '.join(chunks)

COMMON=('Each dot is one donor; horizontal marks show group means with individual 95% t confidence intervals. '
        'All displayed analyses retain 7 ND, 7 Aab+ and 6 T1D donors. '
        'ND, Aab+ and T1D are compared directly by Welch ANOVA and pairwise Welch t-tests. Donors have equal weight. '
        'The regression-coefficient comparisons ask whether within-donor associations differ between diseases; '
        'the separate within-disease one-sample tests ask whether the mean association differs from zero. '
        'Asterisks mark BH-adjusted pairwise p<.05 (*), <.01 (**), or <.001 (***). '
        'Primary omnibus, pairwise and within-disease tests have separate 2-, 6- and 6-test families spanning both physical classes. '
        'Measurements, sensitivities and the lymphatic alternative have separate declared families. '
        'Absence of a bracket does not suppress a calculated nonsignificant comparison. ')

def save(fig,h,cls,stem,title,legend):
    fig.suptitle(title,fontsize=15)
    path=OUT/'figures'/f'{stem}.png'
    fig.savefig(path,dpi=200,bbox_inches='tight',facecolor='white');fig.savefig(path.with_suffix('.svg'),bbox_inches='tight',facecolor='white');plt.close(fig)
    leg=path.with_name(stem+'_legend.txt');leg.write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis=h,object_class=cls,title=title,path=str(path),svg=str(path.with_suffix('.svg')),legend=legend,legend_path=str(leg)))

def make_panel_figure(h,cls,stem,title,items,method,ncols=3):
    # item: endpoint, variant, title, axis label
    nrows=int(np.ceil(len(items)/ncols));fig,axes=plt.subplots(nrows,ncols,figsize=(4.6*ncols,4.3*nrows),squeeze=False,layout='constrained')
    for i,(ax,item) in enumerate(zip(axes.flat,items)):
        endpoint,variant,heading,ylabel=item;panel(ax,h,cls,endpoint,heading,ylabel,variant)
        ax.text(-.17,1.06,chr(65+i),transform=ax.transAxes,fontsize=14,fontweight='bold')
    for ax in axes.flat[len(items):]:ax.remove()
    legend=COMMON+method+' '+statistics_legend(h,cls,[(e,v,t) for e,v,t,_ in items])
    save(fig,h,cls,stem,title,legend)

def figures():
    for cls in CLASSES:
        slug=cls.lower()
        items=[('coverage_percent','primary','ColIV boundary coverage','Boundary coverage (%)'),
            ('immune_density_core_mm2','primary','Core immune cells','Immune cells/mm² core'),
            ('immune_density_peri_mm2','primary','Peri immune cells','Immune cells/mm² peri'),
            ('immune_density_field20_100_mm2','primary','Surrounding immune cells','Immune cells/mm²\n20–100 µm surrounding tissue'),
            ('slope','primary','Coverage–immune association','Core immune cells/mm²\nper percentage point coverage')]
        method=('The accepted ±2-µm nonvascular ColIV boundary-coverage measurement and immune-exposed object cohort are unchanged. '
            'The model is core immune cells/mm² ~ coverage (%) + ln(1+peri immune cells/mm²), fitted separately within each donor. '
            'No predictor is divided by a donor-specific standard deviation. Zero core/peri counts remain included where eligible. '
            'Measurement panels summarize donor means across the same accepted object cohort; the association panel uses the calculated donor coefficients. ')
        make_panel_figure('H2',cls,f'h2_{slug}_primary','Boundary coverage and immune localization — '+CLABEL[cls].lower(),items,method)
        items=[('slope','band5_core_density','Wider coverage band: ±5 µm','Core immune cells/mm²\nper percentage point coverage'),
            ('slope','band2_log_density','Log immune density: ±2 µm','ln(1+core immune cells/mm²)\nper percentage point coverage'),
            ('slope','band5_log_density','Log immune density: ±5 µm','ln(1+core immune cells/mm²)\nper percentage point coverage')]
        make_panel_figure('H2',cls,f'h2_{slug}_sensitivities','Boundary association across existing definitions — '+CLABEL[cls].lower(),items,method+'All three existing alternatives are shown independently of their p-values. ')
        c=COMP[COMP.object_class.eq(cls)&COMP.width_um.eq(10)]
        fig,axes=plt.subplots(1,4,figsize=(17.5,4.8),layout='constrained')
        for j,g in enumerate(GROUPS):
            a=c[c.donor_status.eq(g)].sort_values('case_id')
            for r in a.itertuples():axes[j].plot([0,1],[r.near_density_mm2,r.reference_density_mm2],'o-',color=COLORS[g],lw=.9,alpha=.8,ms=4)
            axes[j].set(xticks=[0,1],xticklabels=['Vessel-near','Reference'],ylabel='Immune cells/mm²',title=g)
            tests=pick(TESTS,'H3',cls,'difference');r=tests[tests.scope.eq('within_disease')&tests.group_1.eq(g)].iloc[0]
            if stars(r.p_adjusted):axes[j].text(.5,.96,stars(r.p_adjusted),ha='center',va='top',transform=axes[j].transAxes,fontsize=15)
        panel(axes[3],'H3',cls,'difference','Disease comparison','Vessel-near − reference\nimmune cells/mm²')
        for i,ax in enumerate(axes):ax.text(-.17,1.06,chr(65+i),transform=ax.transAxes,fontsize=14,fontweight='bold')
        method=('A–C: lines connect the two measured compartment densities in each donor. Immune counts and eligible areas are summed separately '
            'within each donor, and density is count/summed area. Both compartments lie in the inner 10-µm endocrine boundary band; '
            'vessel-near tissue is within 10 µm of a boundary-crossing capillary, and the reference is the remaining eligible band. '
            'Paired t-tests compare these densities within disease; their adjusted significance is marked in A–C. '
            'D compares the paired donor density differences between diseases. This is the approved observed-compartment comparison, not a spatial-randomization claim. ')
        leg=COMMON+method+' '+statistics_legend('H3',cls,[('difference','primary','Paired donor difference')])
        save(fig,'H3',cls,f'h3_{slug}_primary','Vessel-associated immune localization — '+CLABEL[cls].lower(),leg)
        items=[('difference','width5','5-µm compartments','Vessel-near − reference\nimmune cells/mm²'),('difference','width20','20-µm compartments','Vessel-near − reference\nimmune cells/mm²')]
        make_panel_figure('H3',cls,f'h3_{slug}_widths','Vessel localization across existing widths — '+CLABEL[cls].lower(),items,
            'The existing 5- and 20-µm paired compartments use the same accepted count/area definitions as the primary 10-µm comparison. Each width retains its original eligible objects and donor denominators. All variants are shown; no width is selected by statistical significance. ',ncols=2)
        items=[('lymphatic_boundary_distance_um','lymphatic_distance','Lymphatic proximity','Boundary-to-lymphatic distance (µm)'),
            ('vessel_area_percent','lymphatic_distance','Local vessel abundance','Vessel area (% of peri area)'),
            ('immune_density_peri_mm2','lymphatic_distance','Peri immune cells','Immune cells/mm² peri'),
            ('slope','lymphatic_distance','Distance–immune association','Peri immune cells/mm²\nper ln(1+distance in µm)')]
        make_panel_figure('H3',cls,f'h3_{slug}_lymphatic','Lymphatic distance and peri immune cells — '+CLABEL[cls].lower(),items,
            'Nearest distance is from the endocrine boundary to an accepted lymphatic polygon; contact is zero. '
            'Within each donor, peri immune cells/mm² is regressed on ln(1+distance in µm), adjusting for the percentage of peri area covered by accepted vessel polygons. '
            'Distance transformation and physical units are identical in every donor. Complete core/peri regions include zero immune counts. ',ncols=2)
        items=[('macrophage_share_percent','primary','LGALS3+ source allocation','Macrophage share of positive\nsource cells (%)'),
            ('positive_pool_density_mm2','primary','Positive-source abundance','LGALS3+ source cells/mm²\ncore + peri tissue'),
            ('immune_density_mm2','primary','Nearby immune cells','Immune cells/mm²\ncore + peri tissue'),
            ('n_macrophage_positive','primary','Positive macrophages','Mean LGALS3+ macrophages\nper object neighborhood'),
            ('n_epithelial_positive','primary','Positive epithelial cells','Mean LGALS3+ epithelial cells\nper object neighborhood'),
            ('slope','primary','Source–β-cell association','β cells/mm² core per percentage\npoint macrophage source share')]
        method=('LGALS3-positive source allocation is accepted positive macrophages divided by positive macrophages plus qualifying epithelial cells, expressed as percent. '
            'Primary epithelial sources are accepted Exocrine cells positive for ECAD or panCK. Source counts cover core + 20-µm peri; the source pool must be nonzero. '
            'Within-donor ordinary regression models β cells/mm² core using macrophage share (%), ln(1+combined positive-source cells/mm²), and ln(1+nearby immune cells/mm²). '
            'All slopes use common physical units. This is the approved binary-positive source-count endpoint, not quantitative LGALS3 or INS intensity. '
            'The general β-cell-density disease plot is shown once in the endocrine-quantity analysis, not repeated here. ')
        make_panel_figure('H4',cls,f'h4_{slug}_primary','LGALS3-positive sources and β-cell association — '+CLABEL[cls].lower(),items,method)
        items=[('slope','CK19','CK19 epithelial source','β cells/mm² core per percentage\npoint macrophage source share'),
            ('slope','all_exocrine','All-Exocrine epithelial source','β cells/mm² core per percentage\npoint macrophage source share')]
        make_panel_figure('H4',cls,f'h4_{slug}_sources','LGALS3 association across existing source definitions — '+CLABEL[cls].lower(),items,method+'Both established epithelial-source alternatives are retained. ',ncols=2)

def main():
    for d in ['data','statistics','figures','audit']:(OUT/d).mkdir(parents=True,exist_ok=True)
    assert (OUT/'analysis_specification_before_fit.json').exists()
    prepare()
    global VAL,TESTS,MEANS,COMP
    VAL=pd.DataFrame(VALUES);TESTS,MEANS=calculate_tests(VAL);COMP=pd.concat(COMPARTMENTS,ignore_index=True)
    pd.DataFrame(COEFS).to_csv(OUT/'statistics/donor_coefficients.csv',index=False)
    VAL.to_csv(OUT/'statistics/donor_values.csv',index=False)
    MEANS.to_csv(OUT/'statistics/group_means.csv',index=False)
    TESTS.to_csv(OUT/'statistics/tests.csv',index=False)
    COMP.to_csv(OUT/'data/h3_donor_compartments.csv',index=False)
    pd.DataFrame(OMITTED).to_csv(OUT/'audit/unestimated_donors.csv',index=False)
    primary=TESTS[TESTS.variant.eq('primary')&TESTS.family.eq('primary')&TESTS.object_class.eq('Islet')&TESTS.scope.eq('disease_omnibus')]
    assert len(primary)==3
    primary.to_csv(OUT/'primary_comparisons.csv',index=False)
    figures()
    assert all(x['all_points_and_intervals_visible'] for x in PLOT_CHECKS)
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')
    (OUT/'audit/plot_validation.json').write_text(json.dumps(PLOT_CHECKS,indent=2)+'\n')
    assert max(MODEL_CHECKS)<1e-8
    for s in SOURCES:assert sha(s['path'])==s['sha256']
    validation=dict(status='passed',source_files=SOURCES,source_files_unchanged=True,
        physical_classes_separate=True,donor_coefficients=len(COEFS),independently_reconstructed_coefficients=len(MODEL_CHECKS),
        maximum_coefficient_difference=max(MODEL_CHECKS),tests=len(TESTS),figures=len(MANIFEST),
        model_units='Common units, no donor-specific SD scaling',unestimated_donors=len(OMITTED),
        all_public_statistics_finite=True,all_plotted_points_and_intervals_visible=True,
        biological_interpretation=False,Prism_exports=0)
    (OUT/'source_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({k:v for k,v in validation.items() if k!='source_files'},indent=2))

if __name__=='__main__':main()
