#!/usr/bin/env python3
"""Repeat existing H6 analyses after the authorized neighborhood eligibility correction."""
from pathlib import Path
import hashlib, json, os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MPLCONFIGDIR','/tmp/h6_edge_corrected_mpl')
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import residual_h6_h8_20261106 as diag
import revised_h6_h8_20261106 as previous

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'output/h6_edge_corrected_20261106'
OUT=RUN/'models'
OLD=ROOT/'output/revised_hypotheses_20261106/h6_h8'
OLD_DIAG=ROOT/'output/residual_influence_20261106/h6_h8'
SOURCE=ROOT/'output/app_hypotheses_20261104/h6_h8/data'
GROUPS=['ND','Aab+','T1D']
CLASSES=['Islet','EndocrineCluster']
LABELS={'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
MANIFEST=[]
SOURCES={}

def read(p):
    p=Path(p)
    with p.open('rb') as f:SOURCES[str(p)]=hashlib.file_digest(f,'sha256').hexdigest()
    return pd.read_csv(p)

def spec():
    OUT.mkdir(parents=True,exist_ok=True)
    specification=dict(
      authorization='User requests removing the unnecessary H6 100µm exclusion and correcting negligible20µm support loss, then repeating existing analyses.',
      input=str(RUN/'data/h6_model_cohort.csv'),
      primary='Within-donor centered OLS: core beta density ~ combined excess adjacency percentage points + ln(1+core+peri immune count). Equal-donor disease comparison.',
      companions=['unadjusted combined slope','unadjusted alpha slope','unadjusted delta slope','donor mean excess adjacency','fixed-cutpoint composition/size matched difference'],
      no_new_methods=True,primary_immune_adjusted=True,
      matched='Retain saved interior beta-fraction, delta-fraction and log-core-area tertile boundaries; outer intervals extend to infinity. Reproduce old assignments and physical-class strata before new calculations.',
      families={'primary':[2,6,6],'unadjusted':[2,6,6],'components':[4,12,12],'matched':[2,6,6],'measurement':[2,6,0]},
      test_methods=['Welch ANOVA','Welch t-test','one-sample or paired t-test','Kruskal–Wallis','Mann–Whitney U','Wilcoxon signed-rank'],
      diagnostics=['Shapiro–Wilk','residual versus fitted','normal quantiles','Cook distance','leverage','HC3 t intervals','all single-object omission coefficient checks','all donor omission comparisons'],
      single_object_donor='Retain measurements and descriptive points. No regression slope or within-donor test is calculated from one object.',
      no_Prism_exports=True,no_pipeline_rebuild=True,no_influence_based_primary_exclusions=True,
      BH='Preserve planned slots separately by endpoint family and test type; parent report updates original ten-hypothesis family.')
    path=OUT/'analysis_specification_before_fit.json'
    if not path.exists():path.write_text(json.dumps(specification,indent=2,ensure_ascii=False)+'\n')

def matched_assignments(d,bounds):
    a=d.copy();keys=['case_id','donor_status','object_class']
    for col in ['beta_fraction','delta_fraction','log_core_area']:
        cut=bounds[bounds.measurement.eq(col)].sort_values('edge_number').edge_value.to_numpy()
        assert len(cut)==4
        key=col+'_stratum';keys.append(key)
        a[key]=pd.cut(a[col],[-np.inf,*cut[1:-1],np.inf],labels=False,right=True).astype(int)
    a['positive_excess']=a.combined_excess.gt(0)
    ag=a.groupby(keys+['positive_excess']).agg(density=('beta_density_mm2','mean'),n=('islet_id','size')).reset_index()
    p=ag[ag.positive_excess].merge(ag[~ag.positive_excess],on=keys,suffixes=('_positive','_nonpositive'),validate='1:1')
    p['difference']=p.density_positive-p.density_nonpositive
    p['n']=p.n_positive+p.n_nonpositive
    p['paired_stratum_id']=p[keys].astype(str).agg('|'.join,axis=1)
    a=a.merge(p[keys+['paired_stratum_id']],on=keys,how='left',validate='m:1')
    return a,p,keys

def old_matched_check(bounds):
    old=read(OLD/'data/h6_objects.csv')
    a,p,keys=matched_assignments(old,bounds)
    assignments=read(SOURCE/'h6_matched_beta_density_assignments.csv')
    sk=[c for c in keys if c.endswith('_stratum')]
    q=a[['islet_id',*sk]].merge(assignments[['islet_id',*sk]],on='islet_id',suffixes=('_reproduced','_previous'),validate='1:1')
    for col in sk:assert q[col+'_reproduced'].eq(q[col+'_previous']).all(),col
    saved=read(ROOT/'output/remaining_hypotheses_20261105/h6_h8/data/h6_matched_strata.csv')
    merged=p.merge(saved,on=keys,suffixes=('_reproduced','_previous'),validate='1:1',how='outer',indicator=True)
    assert merged._merge.eq('both').all()
    assert np.allclose(merged.difference_reproduced,merged.difference_previous,atol=1e-8,rtol=1e-10)
    assert merged.n_reproduced.eq(merged.n_previous).all()
    q.to_csv(OUT/'audit/old_matched_assignments_reproduction.csv',index=False)
    merged.to_csv(OUT/'audit/old_matched_strata_reproduction.csv',index=False)
    return dict(old_matched_assignment_rows=len(q),old_matched_strata=len(merged),old_matched_maximum_error=float((merged.difference_reproduced-merged.difference_previous).abs().max()))

def models(d):
    diag.OUT=OUT;diag.EXTENDED=True
    for name in ['MODELS','RESIDUALS','NORMALITY','TESTS','DIAGNOSTICS','COEFFICIENTS','DELETIONS']:setattr(diag,name,[])
    previous.VALUES=[]
    for cl in CLASSES:
        q=d[d.object_class.eq(cl)]
        previous.donor_measure(q,'H6',cl,'mean_excess','combined_pp','Composition-corrected adjacency','percentage points','H6_measurement')
        diag.model(q,'H6',cl,'simple','beta_density_mm2','combined_pp',[])
        diag.model(q,'H6',cl,'immune_adjusted','beta_density_mm2','combined_pp',['log_nearby_immune'])
        for c in ['alpha','delta']:diag.model(q,'H6',cl,c+'_simple','beta_density_mm2',c+'_pp',[])
    result=pd.DataFrame(diag.MODELS)
    metadata={
      'simple':('Unadjusted adjacency–β-density association','H6_unadjusted_companion',(2,6,6),False),
      'immune_adjusted':('Immune-adjusted adjacency–β-density association','H6_primary',(2,6,6),True),
      'alpha_simple':('Alpha adjacency–β-density association','H6_components',(4,12,12),False),
      'delta_simple':('Delta adjacency–β-density association','H6_components',(4,12,12),False)}
    for (cl,ep),q in result[result.reason.eq('')].groupby(['object_class','endpoint'],sort=False):
        label,family,slots,primary=metadata[ep]
        previous.add_values(q[['case_id','donor_status','n_objects','value']],'H6',cl,ep,label,'β cells/mm² per percentage-point excess adjacency',family,slots,'slope',primary)
    result.to_csv(OUT/'data/model_reconstruction.csv',index=False)
    pd.DataFrame(diag.DIAGNOSTICS).to_csv(OUT/'statistics/regression_diagnostics.csv',index=False)
    pd.concat(diag.COEFFICIENTS,ignore_index=True).to_csv(OUT/'statistics/model_coefficients.csv',index=False)
    pd.concat(diag.RESIDUALS,ignore_index=True).to_csv(OUT/'data/observations_fitted_residuals.csv.gz',index=False,compression='gzip')
    pd.concat(diag.DELETIONS,ignore_index=True).to_csv(OUT/'data/object_deletion_diagnostics.csv.gz',index=False,compression='gzip')
    return result

def statistics(values):
    diag.donor_tests(values,with_parametric=True)
    t=pd.DataFrame(diag.TESTS)
    for _,a in t.groupby(['analysis','family','test'],sort=False):
        slots=a.planned_slots.unique();assert len(slots)==1 and len(a)<=slots[0]
        t.loc[a.index,'p_adjusted']=diag.bh(a.p_value,int(slots[0]))
    t['adjustment_family']=t.family+'; '+t.test+'; '+t.planned_slots.astype(str)+' planned slots'
    t.to_csv(OUT/'statistics/tests.csv',index=False)
    pd.DataFrame(diag.NORMALITY).to_csv(OUT/'statistics/shapiro_wilk_diagnostics.csv',index=False)
    values.to_csv(OUT/'statistics/donor_values.csv',index=False)
    means=[]
    for (cl,ep,g),a in values.groupby(['object_class','endpoint','donor_status']):
        n=len(a);mean=a.value.mean();half=stats.t.ppf(.975,n-1)*stats.sem(a.value) if n>1 else np.nan
        means.append(dict(hypothesis='H6',object_class=cl,endpoint=ep,donor_status=g,n_donors=n,n_objects=int(a.n_objects.sum()),mean=mean,lower=mean-half,upper=mean+half))
    pd.DataFrame(means).to_csv(OUT/'statistics/group_means.csv',index=False)
    return t

def comparisons(values,t,model):
    old=read(OLD_DIAG/'statistics/tests.csv');old=old[old.hypothesis.eq('H6') & old.analysis.eq('full_population')]
    pd.concat([old.assign(cohort_stage='previous'),t.assign(cohort_stage='corrected')],ignore_index=True).to_csv(OUT/'statistics/tests_by_cohort.csv',index=False)
    keys=['hypothesis','object_class','endpoint','test','comparison']
    fields=['p_value','p_adjusted','estimate','lower','upper','n_donors','n_objects']
    q=t.merge(old[keys+fields],on=keys,how='outer',validate='1:1',suffixes=('_corrected','_previous'),indicator=True)
    q.to_csv(OUT/'statistics/all_comparisons_before_after.csv',index=False)
    q[q.endpoint.eq('immune_adjusted')].to_csv(OUT/'statistics/primary_before_after.csv',index=False)
    q[q.comparison.eq('T1D versus zero')].to_csv(OUT/'statistics/T1D_before_after.csv',index=False)
    oldv=read(OLD/'statistics/donor_values.csv');oldv=oldv[oldv.hypothesis.eq('H6')]
    v=values.merge(oldv[['hypothesis','object_class','endpoint','case_id','value','n_objects']],on=['hypothesis','object_class','endpoint','case_id'],how='outer',validate='1:1',suffixes=('_corrected','_previous'),indicator=True)
    v.to_csv(OUT/'statistics/donor_values_before_after.csv',index=False)
    oldmodel=read(OLD_DIAG/'data/model_reconstruction.csv');oldmodel=oldmodel[oldmodel.hypothesis.eq('H6')]
    model.merge(oldmodel,on=['hypothesis','object_class','endpoint','case_id'],how='outer',validate='1:1',suffixes=('_corrected','_previous'),indicator=True).to_csv(OUT/'statistics/donor_models_before_after.csv',index=False)
    return q

def audit(d,model,values):
    diagnostics=pd.DataFrame(diag.DIAGNOSTICS)
    coeff=pd.concat(diag.COEFFICIENTS,ignore_index=True)
    deletions=pd.concat(diag.DELETIONS,ignore_index=True)
    selected=[]
    keys=['hypothesis','object_class','endpoint','case_id']
    for _,a in deletions.groupby(keys,sort=False):
        available=a[a.coefficient_change.notna()]
        if len(available):selected.append(available.loc[[available.coefficient_change.abs().idxmax()]].assign(selection='Largest absolute object-omission coefficient change'))
        if a.donor_status.iloc[0]=='T1D' and a.deleted_residual_df.iloc[0]==0:selected.append(a.assign(selection='All objects in T1D model with one residual df'))
    selected=pd.concat(selected,ignore_index=True)
    for i,r in selected.iterrows():
        z=d.loc[int(r.record_index)]
        assert int(z.case_id)==int(r.case_id) and z.islet_id==r.islet_id
        assert np.isclose(z.beta_density_mm2,z.n_beta_core*1e6/z.core_area_um2)
        for c in ['n_beta_core','n_endocrine_core','core_area_um2','beta_density_mm2','n_immune_nearby','combined_excess','newly_included']:selected.loc[i,'source_'+c]=z[c]
    selected.to_csv(OUT/'audit/influential_record_source_verification.csv',index=False)
    fields=keys+['donor_status','n','residual_df','max_leverage','max_cooks_distance','deletion_min','deletion_max','deletion_sign_changes','deletion_inference_unavailable','estimate','lower','upper','HC3_lower','HC3_upper','HC3_covariance_error','max_change_deletion_refit_error']
    diagnostics[fields].to_csv(OUT/'statistics/influence_summary.csv',index=False)
    scale=coeff.groupby(keys).HC3_SE.apply(lambda x:float((x*x).max())).reset_index(name='covariance_scale')
    cv=diagnostics.merge(scale,on=keys,validate='1:1');cv['scaled_covariance_error']=cv.HC3_covariance_error/cv.covariance_scale
    assert cv.scaled_covariance_error.dropna().max()<1e-10
    cv[keys+['HC3_covariance_error','covariance_scale','scaled_covariance_error']].to_csv(OUT/'audit/HC3_covariance_validation.csv',index=False)
    old=read(OLD/'data/h6_objects.csv')
    invariant=[]
    oldm=read(OLD_DIAG/'data/model_reconstruction.csv');oldm=oldm[oldm.hypothesis.eq('H6')]
    for _,r in model[model.reason.eq('')].iterrows():
        before=set(old.loc[old.case_id.eq(r.case_id)&old.object_class.eq(r.object_class),'islet_id'])
        after=set(d.loc[d.case_id.eq(r.case_id)&d.object_class.eq(r.object_class),'islet_id'])
        if before==after:
            p=oldm[oldm.case_id.eq(r.case_id)&oldm.object_class.eq(r.object_class)&oldm.endpoint.eq(r.endpoint)].iloc[0]
            assert np.isclose(r.value,p.value,rtol=1e-9,atol=1e-8)
            invariant.append(dict(case_id=r.case_id,object_class=r.object_class,endpoint=r.endpoint,absolute_error=abs(r.value-p.value)))
    pd.DataFrame(invariant).to_csv(OUT/'audit/unchanged_model_cohort_coefficients.csv',index=False)
    result=dict(fitted_models=len(diagnostics),verified_influential_records=len(selected),unchanged_model_cohorts_verified=len(invariant),
      maximum_coefficient_reconstruction_error=float(diagnostics.reconstruction_error.max()),maximum_scaled_HC3_covariance_error=float(cv.scaled_covariance_error.max()),
      maximum_object_deletion_refit_error=float(diagnostics.max_change_deletion_refit_error.max()),all_included_beta_density_values_verified=True)
    result.update(diag.omission_sensitivity(values))
    return result

def selected(t,cl,ep):return t[t.object_class.eq(cl)&t.endpoint.eq(ep)]

def stars(p):return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''

def test_text(t):
    parts=[]
    for r in t.itertuples():
        s=f'{r.comparison}: {r.test}, n={r.n_donors} donors, p={r.p_value:.5g}, within-family BH p={r.p_adjusted:.5g}'
        if np.isfinite(r.estimate):s+=f'; estimate={r.estimate:.5g}, 95% CI [{r.lower:.5g}, {r.upper:.5g}]'
        parts.append(s+'.')
    return ' '.join(parts)

def save(fig,stem,title,legend,cl,analysis,main=True):
    fig.suptitle(title,fontsize=16)
    fig.tight_layout(rect=[.015,0,.99,.94])
    png=OUT/'figures'/f'{stem}.png';svg=OUT/'figures'/f'{stem}.svg'
    fig.savefig(png,dpi=190,facecolor='white');fig.savefig(svg,facecolor='white');plt.close(fig)
    (OUT/'figures'/f'{stem}_legend.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis='H6',object_class=cl,title=title,path=str(png),svg=str(svg),legend=legend,analysis=analysis,main=main))

def disease_panel(ax,values,t,cl,ep,title,ylabel):
    d=values[values.object_class.eq(cl)&values.endpoint.eq(ep)];tt=selected(t,cl,ep)
    pairs=tt[tt.test.eq('Mann–Whitney U')]
    groups=[g for g in GROUPS if any(g in c.split(' vs ') for c in pairs.comparison)]
    if not groups:return None
    extrema=[];counts=[]
    for i,g in enumerate(groups):
        q=d[d.donor_status.eq(g)].sort_values('case_id');mean=q.value.mean();half=stats.t.ppf(.975,len(q)-1)*stats.sem(q.value)
        ax.scatter(i+np.linspace(-.13,.13,len(q)),q.value,s=40,c=COLORS[g],edgecolors='white',linewidths=.5,zorder=3)
        ax.errorbar(i,mean,yerr=half,fmt='_',ms=18,c='#222222',capsize=4,zorder=4)
        extrema.extend([*q.value,mean-half,mean+half]);counts.append(f'{g}: {len(q)} donors/{int(q.n_objects.sum())} objects')
    if not d.kind.eq('measurement').all():ax.axhline(0,c='#888888',lw=.8)
    lo,hi=min(extrema),max(extrema);span=max(hi-lo,.01);top=hi
    for j,r in enumerate(pairs[pairs.p_adjusted.lt(.05)].itertuples()):
        ga,gb=r.comparison.split(' vs ');a,b=groups.index(ga),groups.index(gb);yy=hi+(.12+.16*j)*span
        ax.plot([a,a,b,b],[yy-.025*span,yy,yy,yy-.025*span],c='#333333',lw=.9)
        ax.text((a+b)/2,yy+.012*span,stars(r.p_adjusted),ha='center',va='bottom',fontsize=13);top=yy+.08*span
    ax.set(xticks=range(len(groups)),xticklabels=groups,xlim=(-.5,len(groups)-.5),ylim=(lo-.1*span,top+.12*span),title=title,ylabel=ylabel,xlabel='Disease state')
    assert all(ax.get_ylim()[0]<=y<=ax.get_ylim()[1] for y in extrema)
    return ', '.join(counts)+'. '+test_text(tt)

DEFINITION=('The cohort removes the inherited 100-µm completeness requirement and permits no more than one calibrated source-pixel area outside acquisition support in the 20-µm neighborhood. All other core/graph thresholds remain fixed, for every disease group and physical class. The existing 20-µm endocrine centroid graph and 1,999 composition-preserving permutations are reused. Excess adjacency is observed β–α/δ edge fraction minus the permutation mean, in percentage points. ')
PLOT_METHOD=('Each dot is one independent donor. Horizontal markers and bars show arithmetic means and 95% t confidence intervals. Disease differences use Welch ANOVA and two-sided Welch t tests; rank comparisons are companion analyses of distributions/orderings. Asterisks denote within-family BH-adjusted Mann–Whitney pairs (*<.05, **<.01, ***<.001). The separate original ten-hypothesis adjustment appears in the parent report. Nonsignificant comparisons remain visible. ')

def figures(d,values,t):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    unit='β-density coefficient\n(cells/mm² per percentage-point excess adjacency)'
    for cl in CLASSES:
        specs=[('immune_adjusted','Immune-adjusted association',unit)]
        groups=selected(t,cl,'immune_adjusted');groups=groups[groups.test.eq('Mann–Whitney U')]
        if len(groups):
            fig,ax=plt.subplots(figsize=(7,6.5));detail=disease_panel(ax,values,t,cl,'immune_adjusted',LABELS[cl],unit)
            legend=DEFINITION+PLOT_METHOD+'The primary donor regression models core β-cell density using excess adjacency and ln(1+core+peri immune count), plus an intercept. Donors have equal weight. Donor 6563 has one eligible Islet; it supplies a descriptive measurement but cannot supply a regression slope and is absent from this coefficient comparison. '+detail
            save(fig,'h6_'+cl.lower()+'_primary','Immune-adjusted endocrine-adjacency association',legend,cl,'immune_adjusted')
        specs=[('mean_excess','Measured adjacency','Observed − expected adjacency\n(percentage points)'),('simple','Unadjusted association',unit),('matched','Composition/size-matched contrast','β density: positive − nonpositive excess\n(cells/mm² core)')]
        specs=[q for q in specs if selected(t,cl,q[0]).test.eq('Mann–Whitney U').any()]
        if specs:
            fig,axes=plt.subplots(1,len(specs),figsize=(5.2*len(specs),5.5),squeeze=False);details=[]
            for i,(ax,(ep,title,yl)) in enumerate(zip(axes.flat,specs)):
                details.append(title+': '+disease_panel(ax,values,t,cl,ep,title,yl));ax.text(-.13,1.04,chr(65+i),transform=ax.transAxes,fontweight='bold')
            legend=DEFINITION+PLOT_METHOD+'Mean adjacency uses every donor with a defined measurement, including a single eligible object. Unadjusted slopes contain one exposure and an intercept; they do not condition on immune burden. Matched contrasts hold the earlier interior tertile cutpoints fixed for β fraction, δ fraction and log core area; within donor and physical class, strata containing both positive and nonpositive excess adjacency contribute positive-minus-nonpositive β-density differences, averaged equally across paired strata. Outer bins extend to cover new values beyond the historical range. Matched contrasts do not additionally condition on immune burden. Each panel uses its own existing BH family. '+' '.join(details)
            title='Endocrine adjacency and β-cell density — '+LABELS[cl].lower()
            if len(specs)==1 and specs[0][0]=='mean_excess':
                title='Endocrine-cluster adjacency' if cl=='EndocrineCluster' else 'Measured endocrine adjacency'
                legend=DEFINITION+PLOT_METHOD+'The plotted value is each donor’s mean excess adjacency across its eligible endocrine clusters. No T1D endocrine cluster meets the fixed graph thresholds, so only the estimable ND/Aab+ disease comparison is shown. This measurement comparison uses its existing separate two-overall/six-pair BH family. '+' '.join(details)
            save(fig,'h6_'+cl.lower()+'_companions',title,legend,cl,'measurement_unadjusted_matched',False)
        specs=[(c+'_simple',name+' adjacency association',unit) for c,name in [('alpha','α'),('delta','δ')] if selected(t,cl,c+'_simple').test.eq('Mann–Whitney U').any()]
        if specs:
            fig,axes=plt.subplots(1,len(specs),figsize=(6*len(specs),5.8),squeeze=False);details=[]
            for ax,(ep,title,yl) in zip(axes.flat,specs):details.append(title+': '+disease_panel(ax,values,t,cl,ep,title,yl))
            legend=DEFINITION+PLOT_METHOD+'Separate α and δ measurements use their saved permutation means. These secondary donor regressions contain one exposure and an intercept, and retain the planned four-overall/twelve-pair/twelve-within-state BH families. '+' '.join(details)
            save(fig,'h6_'+cl.lower()+'_components','Separate α and δ adjacency — '+LABELS[cl].lower(),legend,cl,'components',False)
    raw=d[d.donor_status.eq('T1D') & d.object_class.eq('Islet')]
    fig,axes=plt.subplots(2,3,figsize=(14,8.6));notes=[]
    for ax,(case,q) in zip(axes.flat,raw.groupby('case_id',sort=True)):
        ax.scatter(q.combined_pp,q.beta_density_mm2,s=42,c=COLORS['T1D'],edgecolors='white',linewidths=.5,zorder=3)
        new=q[q.newly_included]
        if len(new):
            ax.scatter(new.combined_pp,new.beta_density_mm2,s=85,facecolors='none',edgecolors='#bb4938',linewidths=1.5,zorder=4)
            for r in new.itertuples():ax.annotate(r.object_name,(r.combined_pp,r.beta_density_mm2),xytext=(5,6),textcoords='offset points',fontsize=9)
        ax.set(title=f'Donor {case}',xlabel='Excess β–α/δ adjacency\n(percentage points)',ylabel='Core β-cell density (cells/mm²)')
        ax.margins(x=.2,y=.2)
        notes.append(f'Donor {case}: {len(q)} eligible islets, {int(q.n_beta_core.sum())} β cells, {len(new)} newly included.')
    legend=DEFINITION+'Each point is one eligible T1D Islet. Orange outlines mark newly included objects; their object names are shown. All axes use the stated physical units with ranges adapted to each donor. Points show raw measured values; the association statistics use the immune-adjusted donor model. Donor 6563 has only Islet_49 and therefore no estimable donor regression slope. '+' '.join(notes)
    save(fig,'h6_t1d_observed_objects','Measured adjacency and β-cell density in T1D islets',legend,'Islet','observed_objects')
    before_after=pd.read_csv(OUT/'statistics/donor_values_before_after.csv')
    before_after=before_after[before_after.object_class.eq('Islet')&before_after.endpoint.eq('immune_adjusted')&before_after.donor_status.eq('T1D')].sort_values('case_id')
    fig,ax=plt.subplots(figsize=(9,5.5));notes=[]
    for i,r in enumerate(before_after.itertuples()):
        ax.plot([r.value_previous,r.value_corrected],[i-.1,i+.1],c='#888888',lw=1,zorder=1)
        ax.scatter(r.value_previous,i-.1,s=60,facecolors='white',edgecolors='#3778a8',linewidths=1.5,zorder=3,label='Previous eligibility' if i==0 else None)
        ax.scatter(r.value_corrected,i+.1,s=60,c=COLORS['T1D'],edgecolors='white',linewidths=.5,zorder=3,label='Corrected eligibility' if i==0 else None)
        notes.append(f'Donor {int(r.case_id)}: {int(r.n_objects_previous)}→{int(r.n_objects_corrected)} islets; coefficient {r.value_previous:.6g}→{r.value_corrected:.6g}.')
    ax.axvline(0,c='#999999',lw=.8);ax.set(yticks=range(len(before_after)),yticklabels=['Donor '+str(int(c)) for c in before_after.case_id],xlabel='Immune-adjusted β-density coefficient\n(cells/mm² per percentage-point excess adjacency)',ylabel='T1D donor')
    ax.invert_yaxis();ax.margins(x=.12,y=.15);ax.legend(frameon=False,loc='best')
    legend=DEFINITION+'Open blue circles show previous donor coefficients; filled green circles show coefficients after the eligibility correction. Each short connecting segment follows the same donor. These are point estimates; their full ordinary and HC3 confidence intervals are shown separately. The model specification is identical before and after. Donor 6563 is not plotted here because one eligible Islet cannot supply a slope. '+' '.join(notes)
    save(fig,'h6_t1d_coefficients_before_after','T1D donor associations before and after correction',legend,'Islet','before_after_primary_coefficients')
    residuals=pd.read_csv(OUT/'data/observations_fitted_residuals.csv.gz')
    q=residuals[residuals.object_class.eq('Islet') & residuals.endpoint.eq('immune_adjusted') & residuals.donor_status.eq('T1D')]
    summaries=pd.read_csv(OUT/'statistics/regression_diagnostics.csv');extra=[]
    diag.extended_figures(q,summaries,'H6','Islet','immune_adjusted','β cells/mm²',sorted(q.case_id.unique()),extra)
    for m in extra:
        m['legend']=m['legend'].replace('Each point is one existing object or tile.','Each point is one eligible islet.')
        m['legend']=DEFINITION+m['legend']+' Donor 6563 has one eligible Islet and no fitted donor slope, so it has no regression diagnostic panel.'
        if m['path'].endswith('_influence.png'):m['legend']+=' Near-coincident points can overlap; all four donor 6550 objects are plotted.'
        m['main']=not m['path'].endswith('_qq.png')
        Path(m['path']).with_name(Path(m['path']).stem+'_legend.txt').write_text(m['legend']+'\n')
    MANIFEST.extend(extra)
    fig,axes=plt.subplots(2,3,figsize=(14,8.4));notes=[]
    for ax,(case,z) in zip(axes.flat,q.groupby('case_id',sort=True)):
        ax.scatter(z.fitted,z.residual,s=28,c=COLORS['T1D'],edgecolors='white',linewidths=.4);ax.axhline(0,c='#888888',lw=.8)
        ax.set(title=f'Donor {case}',xlabel='Fitted β-cell density (cells/mm²)',ylabel='Observed − fitted\nβ-cell density (cells/mm²)')
        notes.append(f'Donor {case}: n={len(z)}, residual df={int(z.residual_df.iloc[0])}.')
    axes.flat[-1].set_visible(False)
    save(fig,'h6_t1d_residuals','Adjacency model residuals in T1D islets',DEFINITION+'Each dot is an eligible Islet from the immune-adjusted primary donor regression. All records remain included. With one or two residual degrees of freedom, the plots cannot provide a useful independent assessment of residual-distribution shape. '+' '.join(notes),'Islet','residuals',False)
    (OUT/'figure_manifest.json').write_text(json.dumps([m for m in MANIFEST if m.get('main',True)],indent=2,ensure_ascii=False)+'\n')
    (OUT/'figure_manifest_all.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')

def methods_text():
    text=DEFINITION+'''The source coordinate calibration is 0.3774 micrometres per pixel, so the newly allowed missing support is at most 0.14243076 square micrometres. Core completeness, >=10 endocrine cells, >=2 beta cells, >=2 alpha-plus-delta cells, a nonempty graph, and combined permutation SD>1e-12 are retained. No cell identities, counts, geometries, graph edges, permutations, tissue denominators, or app embeddings are refit. The parent cohort receipt supplies the physical calibration and exact new support rule.

The immune-adjusted donor slope remains primary. It models core beta density as a function of excess beta–alpha/delta adjacency in percentage points and ln(1+core-plus-peri immune count), with an intercept. Within-donor centering changes the intercept only. Constant controls are omitted; a varying exposure, full-rank design, and positive residual degrees of freedom are required. All eligible observations are retained. One eligible object is insufficient for a donor association, so donor6563 contributes a descriptive mean adjacency and point but no regression slope.

Companions retain the prior unadjusted combined slope, separate unadjusted alpha/delta slopes, donor mean excess adjacency, and composition/size-matched density difference. Matching preserves old interior cutpoints and reproduces all previous assignments and paired strata before new calculations. Equal-donor comparisons retain Welch ANOVA/t tests and rank companions; mean and rank targets are distinguished. Planned BH slots remain2/6/6 for each primary, simple, or matched family,4/12/12 for component models, and2/6/0 for measurement. Adjustments are separate for each test type. The parent report handles the original ten-hypothesis family.

Previously authorized Shapiro–Wilk, residual plots, normal quantiles, Cook distance, leverage, HC3 t intervals, all single-object omission coefficients, and all donor omissions are repeated uniformly. No diagnostic selects deletions for the primary cohort. HC3 changes coefficient uncertainty, not donor point estimates; it does not increase the residual degrees of freedom. When deleting an object leaves zero residual degrees of freedom, only a coefficient is available. A rank-deficient full design after deletion supplies no full-design coefficient. Single-object comparisons and unavailable slopes are not treated as zero coefficients.

Only the new output directory is written. Previous reports and accepted source files are preserved. No Prism exports or biological interpretations are created.
'''
    (OUT/'methods.txt').write_text(text)

def main():
    spec()
    for f in ['data','statistics','audit','figures']:(OUT/f).mkdir(exist_ok=True)
    d=read(RUN/'data/h6_model_cohort.csv')
    assert d.islet_id.is_unique and set(d.object_class).issubset(set(CLASSES))
    old=read(OLD/'data/h6_objects.csv');assert set(old.islet_id).issubset(set(d.islet_id))
    for comp in ['combined','alpha','delta']:d[comp+'_pp']=100*d[comp+'_excess']
    d['newly_included']=~d.islet_id.isin(old.islet_id)
    assert np.isfinite(d[['beta_density_mm2','combined_pp','log_nearby_immune']]).all().all()
    assert np.allclose(d.beta_density_mm2,d.n_beta_core*1e6/d.core_area_um2)
    d.to_csv(OUT/'data/h6_objects.csv',index=False)
    bounds=read(SOURCE/'h6_matched_beta_density_boundaries.csv')
    validation=old_matched_check(bounds)
    a,p,keys=matched_assignments(d,bounds)
    a.to_csv(OUT/'data/h6_matched_assignments.csv',index=False);p.to_csv(OUT/'data/h6_matched_strata.csv',index=False)
    bounds.to_csv(OUT/'data/h6_matched_fixed_boundaries.csv',index=False)
    model=models(d)
    for cl in CLASSES:
        q=p[p.object_class.eq(cl)].groupby(['case_id','donor_status']).agg(value=('difference','mean'),n_objects=('n','sum')).reset_index()
        previous.add_values(q,'H6',cl,'matched','Composition/size-matched β-density difference','β cells/mm²','H6_matched',(2,6,6),'paired')
    values=pd.concat(previous.VALUES,ignore_index=True)
    t=statistics(values);comparisons(values,t,model)
    validation.update(audit(d,model,values))
    counts=d.groupby(['object_class','case_id','donor_status']).agg(eligible_objects=('islet_id','size'),newly_included=('newly_included','sum'),beta_cells=('n_beta_core','sum')).reset_index()
    primary=model[model.endpoint.eq('immune_adjusted')][['object_class','case_id','reason','residual_df']]
    counts=counts.merge(primary,on=['object_class','case_id'],how='left',validate='1:1')
    counts['donor_slope_fitted']=counts.reason.eq('')
    counts.to_csv(OUT/'data/donor_eligible_and_fitted_counts.csv',index=False)
    figures(d,values,t);methods_text()
    for p,h in SOURCES.items():
        with Path(p).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h
    (OUT/'source_provenance.json').write_text(json.dumps(SOURCES,indent=2)+'\n')
    validation.update(status='passed',eligible_objects=len(d),newly_eligible_objects=int(d.newly_included.sum()),no_previous_eligible_objects_lost=True,
       single_object_6563_retained=True,single_object_6563_has_no_slope=bool(model.loc[model.case_id.eq(6563),'value'].isna().all()),
       source_files_unchanged=True,Prism_exports=0,main_figures=sum(m.get('main',True) for m in MANIFEST),all_figures=len(MANIFEST))
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2))

if __name__=='__main__':
    import sys
    if '--prepare-only' in sys.argv:spec();print('Prepared specification; no input read and no models fitted.')
    elif '--figures-only' in sys.argv:
        diag.OUT=OUT
        d=pd.read_csv(OUT/'data/h6_objects.csv');v=pd.read_csv(OUT/'statistics/donor_values.csv');t=pd.read_csv(OUT/'statistics/tests.csv')
        comparisons(v,t,pd.read_csv(OUT/'data/model_reconstruction.csv'));figures(d,v,t)
        p=OUT/'validation.json';j=json.loads(p.read_text());j.update(main_figures=sum(m.get('main',True) for m in MANIFEST),all_figures=len(MANIFEST));p.write_text(json.dumps(j,indent=2)+'\n')
        print('Rebuilt figures and before/after reporting only; no models or tests fitted.')
    else:main()
