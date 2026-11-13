#!/usr/bin/env python3
"""Propagate endpoint-specific acquisition support to existing H9/H10 analyses."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MPLCONFIGDIR','/tmp/filter_corrected_h9_h10_mpl')
import argparse, hashlib, json, shutil
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import revised_h9_h10_20261106 as h9old
import remaining_h9_h10_20261105 as figures
import app_h9_h10_20261026 as approved
import residual_h9_h10_20261106 as diagnostic

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/hypotheses_filter_corrected_20261106/h9_h10'
OLD=ROOT/'output/revised_hypotheses_20261106/h9_h10'
OLD_DIAG=ROOT/'output/residual_influence_20261106/h9_h10'
H2=ROOT/'output/hypotheses_filter_corrected_20261106/h2_h4/data/h2_analysis_objects.parquet'
H2COEF=ROOT/'output/hypotheses_filter_corrected_20261106/h2_h4/statistics/donor_coefficients.csv'
ORIGINAL_H2=ROOT/'output/app_hypotheses_20261104/h1_h4/data/h2_analysis_objects.csv'
MANIFEST=[];SOURCES={}

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def bind(p):
    p=Path(p).resolve();SOURCES[str(p.relative_to(ROOT))]=sha(p);return p
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n')

def setup():
    for name in ['data','statistics','figures','audit/h10/data','diagnostics/data','diagnostics/statistics','diagnostics/audit','diagnostics/figures']:(OUT/name).mkdir(parents=True,exist_ok=True)
    decisions=[
      ['H9 primary','Aab+ and T1D donors','Retain','Original disease contrast; ND is not the target contrast.'],
      ['H9 primary','Inherited 100-µm, positive field-area and finite outer-field restrictions','Remove through corrected H2 input','Only core/20-µm local density and ColIV coverage enter the primary slope.'],
      ['H9 common-object and four-donor sensitivity','Measured 20–100-µm field plus shared covariate ranges','Retain with common geometric tolerance','Outer-field exposure is explicitly part of these approved sensitivities.'],
      ['H9 four-donor sensitivity','Donor β quantity inside Aab+/T1D overlap and original fixed joint bounds','Retain','This is the approved comparable-quantity sensitivity, not an arbitrary primary exclusion.'],
      ['H9/H10 tissue β quantity','Unique accepted β cells inside sampled tissue, excluding original cell/nuclear image-border geometry','Retain unchanged','Complete cell measurements and tissue membership define the count; this is not an object-neighborhood filter.'],
      ['H10 score aggregation','Inherited H2 100-µm/outer-field filters','Remove through corrected H2 membership','Score uses only local ColIV coverage and defined core/(core+peri) immune localization.'],
      ['H10 score aggregation','Positive nearby immune count, finite coverage/localization, core/20-µm support','Retain with pixel-area support tolerance','The approved immune localization fraction is undefined for no nearby immune cells.'],
      ['H10 measured OLS','19 measured C-peptide donors','Retain','Below-limit donor 6550 has a bound, not a measured positive concentration.'],
      ['H10 censored sensitivity','All 20 donors and exact <0.02-ng/mL likelihood contribution','Retain','Preserve proper censoring; never impute the bound.'],
      ['H10 baseline and score','Approved clinical predictors, equal score weights, both physical classes in fixed donor means','Retain','No predictor or score optimization; clinical analysis has donors as units.'],
      ['H10 dependencies','H6 adjacency / H7 neurovascular features','No dependency','Neither measurement is a baseline predictor or fixed score component.']]
    pd.DataFrame(decisions,columns=['analysis','filter_or_dependency','decision','reason']).to_csv(OUT/'audit/filter_decisions.csv',index=False)
    spec={'scope':'H9/H10 only; existing measurements; source outputs immutable; no pipeline rebuild or Prism exports',
      'H9':'Corrected common-unit H2 donor coefficients; all13 Aab+/T1D primary ANCOVA, interaction diagnostic, common-object-range ANCOVA and original four-donor Welch sensitivity; physical classes separate.',
      'H9_overlap':'Sampled tissue beta quantity unchanged. Center at observed shared-range midpoint; four-donor IDs and historical four-donor joint bounds fixed.',
      'H9_shared_exposure':'Common-object sensitivity uses only valid measured 20–100-µm exposure, finite values, and full 100-µm support allowing the root-defined negligible geometric shortfall. Primary does not use outer-field support.',
      'H10':'Reaggregate existing fixed components as arithmetic donor means over corrected H2 local eligible objects. Preserve weights 0.5*(z(coverage)-z(localization)), accepted tissue beta quantity, age and admission glucose.',
      'models':'Same ordinary nested F, disease-conditioned sensitivity, censored likelihood with/without disease, HC3 t intervals and existing complete donor-omission diagnostics. No test/model selection.',
      'prediction':'All held-out preprocessing refit on training donors; 19 measured donors (18 training per fold), optional donor-omission prediction check uses18/17. Censored donor is unscored.',
      'families':'H9 two physical-class slots separately per named analysis and ordinary/HC3; H10 one primary and three sensitivities separately ordinary/HC3 companions.',
      'if_then':'No meaningful-effect threshold, biological interpretation, or branch assignment added.',
      'original_specs':[str(OLD/'analysis_specification_before_fit.json'),str(OLD_DIAG/'analysis_specification.json')],
      'Prism_exports':0,'new_methods':False}
    p=OUT/'analysis_specification_before_fit.json'
    if not p.exists():write(p,spec)

def donor_inputs(objects):
    old=pd.read_csv(bind(OLD/'data/donor_inputs.csv')).sort_values('case_id').reset_index(drop=True)
    previous=pd.read_csv(bind(ORIGINAL_H2))
    fields={'immune_exposed_objects':('islet_id','size'),'mean_boundary_coverage':('coliv_coverage_2um','mean'),
      'mean_immune_localization':('immune_localization_fraction','mean'),'core_immune_cells':('n_immune_core','sum')}
    reproduced=previous.groupby('case_id').agg(**fields)
    np.testing.assert_allclose(old.set_index('case_id').loc[reproduced.index,list(fields)],reproduced,rtol=1e-12,atol=1e-10)
    assert set(previous.islet_id)<=set(objects.islet_id)
    assert objects.islet_id.is_unique and (objects.n_immune_nearby>0).all()
    np.testing.assert_allclose(objects.immune_localization_fraction,objects.n_immune_core/(objects.n_immune_core+objects.n_immune_peri))
    new=objects.groupby('case_id').agg(**fields)
    d=old.copy().set_index('case_id');d.loc[new.index,list(fields)]=new;d=d.reset_index()
    unchanged=[c for c in old if c not in fields]
    pd.testing.assert_frame_equal(d[unchanged],old[unchanged],check_dtype=False)
    assert len(d)==20 and d.loc[d.C_peptide_censored,'case_id'].tolist()==[6550]
    d.to_csv(OUT/'data/donor_inputs.csv',index=False)
    changes=old[['case_id','donor_status',*fields]].merge(d[['case_id',*fields]],on='case_id',suffixes=('_previous','_corrected'),validate='1:1')
    for f in fields:changes[f+'_change']=changes[f+'_corrected']-changes[f+'_previous']
    changes.to_csv(OUT/'statistics/donor_input_changes.csv',index=False)
    objects[['islet_id','case_id','donor_status','object_class','coliv_coverage_2um','immune_localization_fraction','n_immune_core']].to_csv(OUT/'data/h10_score_object_membership.csv',index=False)
    write(OUT/'audit/donor_input_validation.json',{'status':'passed','previous_score_objects':len(previous),'corrected_score_objects':len(objects),'previous_means_reproduced':True,'no_previous_object_lost':True,'clinical_and_tissue_quantity_columns_unchanged':unchanged,'mean_components_changed_donors':int(np.any(np.abs(changes[['mean_boundary_coverage_change','mean_immune_localization_change']].to_numpy())>1e-14,axis=1).sum())})
    return d

def h9(d,objects):
    h9old.OUT=OUT;h9old.MANIFEST=[];h9old.NUMERIC=[]
    target=d[d.donor_status.isin(h9old.GROUPS)].copy();lo,hi=h9old.overlap(target,'tissue_beta_density_mm2');midpoint=(lo+hi)/2
    bounds0={r['object_class']:r for r in json.loads(bind(OLD/'audit/h9_support.json').read_text())}
    reference=pd.read_csv(bind(H2COEF));rows=[];slopes=[];supports=[]
    for cls in h9old.CLASSES:
        q=objects[objects.object_class.eq(cls)&objects.case_id.isin(target.case_id)].copy()
        primary=h9old.object_slopes(q,'full_H2_source').merge(target[['case_id','tissue_beta_density_mm2']],on='case_id',validate='1:1')
        ref=reference[reference.hypothesis.eq('H2')&reference.variant.eq('primary')&reference.object_class.eq(cls)]
        compare=primary.merge(ref[['case_id','estimate']],on='case_id',suffixes=('','_H2'),validate='1:1');assert len(compare)==13
        np.testing.assert_allclose(compare.estimate,compare.estimate_H2,atol=1e-8,rtol=1e-9)
        fit,condition=h9old.donor_model(primary,midpoint);rows.append(h9old.model_record(fit,cls,'primary_ANCOVA',len(q),condition))
        inter,condi=h9old.donor_model(primary,midpoint,True);rows.append(h9old.model_record(inter,cls,'interaction_diagnostic',len(q),condi,'disease_by_beta'))
        support_column='neighborhood_complete_100_with_pixel_tolerance'
        assert support_column in q,'Corrected 100-µm support must be explicitly joined for genuine outer-field sensitivities.'
        field_cols=['coliv_coverage_2um','immune_density_peri_mm2','immune_density_field20_100_mm2']
        field=q[q[support_column]].replace([np.inf,-np.inf],np.nan).dropna(subset=field_cols).copy()
        joint=field.copy();bounds={}
        for col in field_cols:
            low,high=h9old.overlap(field,col);bounds[col]=[float(low),float(high)];joint=joint[joint[col].between(low,high)]
        sens=h9old.object_slopes(joint,'common_object_ranges').merge(target[['case_id','tissue_beta_density_mm2']],on='case_id',validate='1:1');assert len(sens)==13
        js,jc=h9old.donor_model(sens,midpoint);rows.append(h9old.model_record(js,cls,'common_object_ranges',len(joint),jc))
        ids=target[target.tissue_beta_density_mm2.between(lo,hi)].case_id
        restricted=field[field.case_id.isin(ids)].copy()
        for col,(low,high)in bounds0[cls]['four_donor_object_bounds'].items():
            if col!='tissue_beta_density_mm2':restricted=restricted[restricted[col].between(low,high)]
        four=h9old.object_slopes(restricted,'four_donor_joint_range').merge(target[['case_id','tissue_beta_density_mm2']],on='case_id',validate='1:1')
        assert four.groupby('donor_status').size().to_dict()=={'Aab+':2,'T1D':2};rows.append(h9old.welch_record(four,cls))
        for table in [primary,sens,four]:
            table.loc[table.response_constant,['SE','lower','upper']]=np.nan
            table['object_class']=cls;slopes.append(table)
        for name,table in [('full_H2',q),('common_range',joint),('four_donor',restricted)]:table.to_parquet(OUT/'data'/f'{cls}_{name}_objects.parquet',index=False)
        s={'object_class':cls,'beta_shared_range':[float(lo),float(hi)],'beta_midpoint':float(midpoint),'primary_donors':primary.case_id.astype(int).tolist(),'primary_n_objects':len(q),'primary_donor_df':float(fit.df_resid),'primary_condition_number_scaled':condition,'common_object_bounds':bounds,'field_complete_objects':len(field),'common_object_n':len(joint),'common_range_constant_response_donors':sens.loc[sens.response_constant,'case_id'].astype(int).tolist(),'four_donor_ids':four.case_id.astype(int).tolist(),'four_donor_n_objects':len(restricted),'four_donor_object_bounds':bounds0[cls]['four_donor_object_bounds'],'group_beta_ranges':{g:[float(target.loc[target.donor_status.eq(g),'tissue_beta_density_mm2'].min()),float(target.loc[target.donor_status.eq(g),'tissue_beta_density_mm2'].max())]for g in h9old.GROUPS}}
        supports.append(s)
    tests=pd.DataFrame(rows)
    for _,ix in tests.groupby('family').groups.items():assert len(ix)==2;tests.loc[ix,'p_adjusted']=multipletests(tests.loc[ix,'p_value'],method='fdr_bh')[1]
    tests['adjustment_family']='Two physical classes separately for each named analysis'
    tests.to_csv(OUT/'statistics/h9_tests.csv',index=False);pd.concat(slopes,ignore_index=True).to_csv(OUT/'statistics/h9_donor_coefficients.csv',index=False);write(OUT/'audit/h9_support.json',supports)
    return tests

def h10(d):
    approved.OUT=OUT/'audit';_,ordinary,censored=approved.h10(d);run=OUT/'audit/h10/data';rows=[]
    spec=json.loads((OUT/'audit/h10/analysis_specification.json').read_text());spec['status']='Approved methods rerun after corrected object eligibility';spec['score_aggregation']='Arithmetic donor means over corrected local H2 immune-exposed objects; fixed components/weights, no 100-µm field gate';write(OUT/'audit/h10/analysis_specification.json',spec)
    for r in ordinary.itertuples():rows.append(dict(hypothesis='H10',analysis=r.analysis,object_class='Donor',comparison='Addition of fixed spatial score',test='Nested OLS partial F test',n_donors=r.donors,estimate=r.score_coefficient,lower=r.score_lower_95,upper=r.score_upper_95,statistic=r.statistic,df1=r.df_numerator,df2=r.df_denominator,p_value=r.p_value))
    coefficients=pd.read_csv(run/'censored_model_coefficients.csv')
    for r in censored.itertuples():
        a=coefficients[coefficients.analysis.eq(r.analysis)&coefficients.model.eq('augmented')&coefficients.term.eq('spatial_score')].iloc[0]
        rows.append(dict(hypothesis='H10',analysis=r.analysis,object_class='Donor',comparison='Addition of fixed spatial score',test='Censored likelihood-ratio test',n_donors=r.n_donors,estimate=a.estimate,lower=a.lower_95,upper=a.upper_95,statistic=r.statistic,df1=r.df,df2=np.nan,p_value=r.p_value))
    tests=pd.DataFrame(rows);tests['p_adjusted']=tests.p_value;sens=tests.analysis.ne('clinical');tests.loc[sens,'p_adjusted']=multipletests(tests.loc[sens,'p_value'],method='fdr_bh')[1];tests['adjustment_family']=np.where(sens,'Three planned sensitivity tests','Single prespecified primary')
    tests.to_csv(OUT/'statistics/h10_tests.csv',index=False);ordinary.to_csv(OUT/'statistics/h10_model_comparisons.csv',index=False)
    for name in ['clinical_held_out_predictions.csv','clinical_disease_conditioned_held_out_predictions.csv','clinical_model_metrics.csv','clinical_disease_conditioned_model_metrics.csv','clinical_held_out_error_by_group.csv','clinical_disease_conditioned_held_out_error_by_group.csv','fixed_score_and_clinical_measurements.csv','clinical_coefficients.csv','clinical_disease_conditioned_coefficients.csv','censored_model_coefficients.csv']:shutil.copy2(run/name,OUT/'data'/('h10_'+name))
    figures.OUT=OUT;figures.MANIFEST=[];figures.clinical_figures(d,tests,ordinary,run)
    count=int(d.immune_exposed_objects.sum());suffix=f' Eligibility correction: the fixed component means now use {count:,} local immune-exposed objects; no outer-field support is required. Both physical classes remain in the established donor aggregation; no score weights or clinical predictors change.'
    for m in figures.MANIFEST:
        m['legend']=m['legend'].replace('Score components are the original donor means over current eligible objects.','Score components are arithmetic donor means over corrected local eligible objects.')+suffix
        if Path(m['path']).stem=='clinical_score_coefficients':m['legend']+=' '+' '.join(f'{r.analysis}: estimate={r.estimate:.6g}, 95% CI [{r.lower:.6g},{r.upper:.6g}], {r.test}, statistic={r.statistic:.6g}, raw p={r.p_value:.6g}, BH p={r.p_adjusted:.6g}, n={r.n_donors} donors.'for r in tests.itertuples())
        Path(m['legend_path']).write_text(m['legend']+'\n');MANIFEST.append(m)
    return tests

def diagnostics():
    diagnostic.SOURCE=OUT;diagnostic.OUT=OUT/'diagnostics';diagnostic.MANIFEST=[]
    models,donors=diagnostic.reconstruct();diagnostic.basic_residuals(models);diagnostic.prediction_reconstruction(donors);diagnostic.donor_omissions(models,donors)
    summary,obs=diagnostic.shared_diagnostics(models,True);robust=diagnostic.robust_comparisons(summary)
    robust['method']=robust.method.str.replace('Retained unchanged censored likelihood-ratio test','Corrected-input censored likelihood-ratio test',regex=False)
    robust['adjustment_family']=robust.adjustment_family.str.replace('two retained censored likelihood tests','two corrected-input censored likelihood tests',regex=False)
    robust.to_csv(OUT/'statistics/ordinary_and_HC3_comparisons.csv',index=False);robust.to_csv(diagnostic.OUT/'statistics/ordinary_and_HC3_comparisons.csv',index=False)
    diagnostic.diagnostic_figures(summary,obs,True);diagnostic.omission_figures()
    for m in diagnostic.MANIFEST:m['main']=False;MANIFEST.append(m)
    write(diagnostic.OUT/'figure_manifest.json',diagnostic.MANIFEST)
    write(diagnostic.OUT/'validation.json',{'status':'passed','models':len(models),'donor_omission_fits':len(pd.read_csv(diagnostic.OUT/'statistics/donor_omission_coefficients.csv')),'reduced_cohort_held_out_rows':len(pd.read_csv(diagnostic.OUT/'data/h10_reduced_cohort_held_out_predictions.csv')),'HC3_covariance_max_error':float(summary.HC3_covariance_error.max()),'clinical_scaling_training_only':True,'censored_outcome_not_scored':True})
    return robust

def before_after(tests,robust):
    old=pd.read_csv(bind(OLD/'statistics/tests.csv'));keys=['hypothesis','object_class','analysis'];cols=['estimate','lower','upper','p_value','p_adjusted','n_donors']
    result=tests.merge(old[keys+cols],on=keys,validate='1:1',suffixes=('_corrected','_previous'),how='outer',indicator=True);assert result._merge.eq('both').all();result.to_csv(OUT/'statistics/tests_before_after.csv',index=False)
    previous=pd.read_csv(bind(OLD_DIAG/'statistics/ordinary_and_HC3_comparisons.csv'));robust.merge(previous[keys+cols],on=keys,validate='1:1',suffixes=('_corrected','_previous')).to_csv(OUT/'statistics/HC3_tests_before_after.csv',index=False)
    allerror=[];allpred=[]
    for label in ['clinical','clinical_disease_conditioned']:
        f='h10_'+label+'_held_out_error_by_group.csv';a=pd.read_csv(OUT/'data'/f);b=pd.read_csv(bind(OLD/'data'/f));allerror.append(a.merge(b,on=['analysis','group','model'],validate='1:1',suffixes=('_corrected','_previous')))
        f='h10_'+label+'_held_out_predictions.csv';a=pd.read_csv(OUT/'data'/f);b=pd.read_csv(bind(OLD/'data'/f))
        matched=a.merge(b,on=['analysis','case_id','donor_status'],validate='1:1',suffixes=('_corrected','_previous'))
        np.testing.assert_allclose(matched.baseline_prediction_corrected,matched.baseline_prediction_previous,rtol=1e-12,atol=1e-12)
        allpred.append(matched)
    error=pd.concat(allerror);error.to_csv(OUT/'statistics/h10_prediction_error_before_after.csv',index=False);pd.concat(allpred).to_csv(OUT/'data/h10_individual_heldout_before_after.csv',index=False)
    f='h10_T1D_observations_predictions.csv';a=pd.read_csv(OUT/'data'/f);b=pd.read_csv(bind(OLD/'data'/f));a.merge(b,on=['case_id','donor_status','C_peptide_ng_mL','C_peptide_censored','prediction_basis'],validate='1:1',suffixes=('_corrected','_previous')).to_csv(OUT/'statistics/h10_all_six_T1D_before_after.csv',index=False)
    return result,error

def save(fig,hyp,title,stem,legend,cls='Donor'):
    fig.suptitle(title,fontsize=15);fig.tight_layout(rect=(0,0,1,.94));p=OUT/'figures'/f'{stem}.png';fig.savefig(p,dpi=190,facecolor='white');fig.savefig(p.with_suffix('.svg'),facecolor='white');plt.close(fig);leg=p.with_name(stem+'_legend.txt');leg.write_text(legend+'\n');MANIFEST.append(dict(hypothesis=hyp,title=title,path=str(p),svg=str(p.with_suffix('.svg')),legend_path=str(leg),legend=legend,object_class=cls,main=True))

def updated_figures(tests,robust,changes,errors):
    slopes=pd.read_csv(OUT/'statistics/h9_donor_coefficients.csv');supports={s['object_class']:s for s in json.loads((OUT/'audit/h9_support.json').read_text())}
    for cls,label in h9old.CLASSES.items():
        s=supports[cls];d=slopes[slopes.object_class.eq(cls)&slopes.variant.eq('full_H2_source')];fit,_=h9old.donor_model(d,s['beta_midpoint']);fig,axes=plt.subplots(1,3,figsize=(16,5.6),gridspec_kw={'width_ratios':[1.15,1.1,.85]})
        lo,hi=s['beta_shared_range'];axes[0].axvspan(lo,hi,color='#ddd',alpha=.7)
        for g in h9old.GROUPS:
            q=d[d.donor_status.eq(g)];axes[0].scatter(q.tissue_beta_density_mm2,q.estimate,c=h9old.COLORS[g],label=g,s=42)
            xx=np.linspace(q.tissue_beta_density_mm2.min(),q.tissue_beta_density_mm2.max(),100);X=pd.DataFrame({'Intercept':1.,'Aab_minus_T1D':float(g=='Aab+'),'beta_quantity':xx-s['beta_midpoint']});axes[0].plot(xx,fit.predict(X),c=h9old.COLORS[g])
            for r in q[q.tissue_beta_density_mm2.between(lo,hi)].itertuples():axes[0].annotate(str(r.case_id),(r.tissue_beta_density_mm2,r.estimate),xytext=(4,5),textcoords='offset points',fontsize=8)
        axes[0].set(xlabel='Sampled tissue β-cell density (cells/mm²)',ylabel='Coverage coefficient\n(immune cells/mm² per percentage point)',title='All 13 donors');axes[0].legend(frameon=False)
        order=['primary_ANCOVA','common_object_ranges','four_donor_joint_range'];labels=['All local objects','Shared exposure ranges','Four donors in shared ranges'];detail=[]
        for i,(a,title)in enumerate(zip(order,labels)):
            row=tests[tests.hypothesis.eq('H9')&tests.object_class.eq(cls)&tests.analysis.eq(a)].iloc[0]
            ax=axes[1]if i<2 else axes[2];position=i if i<2 else 0
            ax.errorbar(row.estimate,position-.10,xerr=[[row.estimate-row.lower],[row.upper-row.estimate]],fmt='o',c='#333',capsize=4,label='Ordinary 95% CI'if i==0 else None)
            if row.p_adjusted<.05:ax.annotate(h9old.stars(row.p_adjusted),(row.upper,position-.10),xytext=(5,0),textcoords='offset points',va='center')
            detail.append(f'{a}: n={int(row.n_donors)}, estimate={row.estimate:.6g}, 95% CI [{row.lower:.6g},{row.upper:.6g}], raw p={row.p_value:.6g}, BH p={row.p_adjusted:.6g}.')
            rr=robust[robust.hypothesis.eq('H9')&robust.object_class.eq(cls)&robust.analysis.eq(a)]
            if len(rr):
                z=rr.iloc[0];ax.errorbar(z.estimate,position+.10,xerr=[[z.estimate-z.lower],[z.upper-z.estimate]],fmt='s',c='#3778a8',capsize=4,label='HC3 95% CI'if i==0 else None);detail.append(f'HC3 {a}: 95% CI [{z.lower:.6g},{z.upper:.6g}], raw p={z.p_value:.6g}, BH p={z.p_adjusted:.6g}.')
        for ax in axes[1:]:ax.axvline(0,c='#888',ls='--',lw=.8);ax.set_xlabel('Aab+ − T1D coverage coefficient\n(immune cells/mm² per percentage point)')
        axes[1].set(yticks=range(2),yticklabels=labels[:2],title='All 13 donors: adjusted contrasts',ylim=(-.5,1.5));axes[1].invert_yaxis();axes[1].legend(frameon=False,fontsize=8)
        axes[2].set(yticks=[-.1],yticklabels=['Welch'],title='Four donors in shared ranges',ylim=(-.5,.5))
        z=tests[tests.hypothesis.eq('H9')&tests.object_class.eq(cls)&tests.analysis.eq('interaction_diagnostic')].iloc[0];detail.append(f'Separate disease×β diagnostic: estimate={z.estimate:.6g}, 95% CI [{z.lower:.6g},{z.upper:.6g}], p={z.p_value:.6g}, BH p={z.p_adjusted:.6g}.')
        legend=f'Each scatter point is one donor (7 Aab+, 6 T1D). Donor slopes model core immune density using ColIV boundary coverage in percentage points and ln(1+peri immune density). Corrected local eligibility supplies {s["primary_n_objects"]} {label.lower()}; no 100-µm gate enters the primary model. The shaded β-quantity overlap is {lo:.5g}–{hi:.5g} cells/mm²; the four in-range donors are labeled. Parallel lines are the primary disease-plus-β-quantity ANCOVA and stop at each disease range. This is a model-adjusted comparison under a common linear β relationship. Shared-exposure sensitivity retains {s["common_object_n"]} objects with valid measured 100-µm support and overlapping coverage/peri/outer-field ranges. The original four-donor sensitivity uses {s["four_donor_n_objects"]} objects and Welch’s t test with no donor β covariate. Its separate horizontal scale shows its complete interval while keeping the all-donor estimates readable. All contrast intervals are shown without clipping; HC3 changes uncertainty only. BH uses two physical-class slots separately for each analysis/method; stars indicate BH p<.05/.01/.001. The interaction diagnostic does not select the primary model. '+' '.join(detail)
        save(fig,'H9',label+': matrix association and β-cell quantity',cls+'_matrix_beta_quantity',legend,cls)
    fig,axes=plt.subplots(1,2,figsize=(11,5));details=[]
    for ax,(hyp,analysis,title)in zip(axes,[('H9','primary_ANCOVA','Matrix association'),('H10','clinical','Added fixed spatial score')]):
        q=changes[changes.hypothesis.eq(hyp)&changes.analysis.eq(analysis)].copy()
        for i,r in enumerate(q.itertuples()):
            for offset,suffix,color,marker in [(-.09,'previous','#3778a8','o'),(.09,'corrected','#34854f','s')]:
                e=getattr(r,'estimate_'+suffix);lo=getattr(r,'lower_'+suffix);hi=getattr(r,'upper_'+suffix);ax.errorbar(e,i+offset,xerr=[[e-lo],[hi-e]],fmt=marker,color=color,capsize=4,label=suffix.capitalize()if i==0 else None)
            details.append(f'{hyp} {r.object_class}: previous estimate={r.estimate_previous:.6g}, 95% CI [{r.lower_previous:.6g},{r.upper_previous:.6g}], p={r.p_value_previous:.6g}, BH p={r.p_adjusted_previous:.6g}; corrected estimate={r.estimate_corrected:.6g}, 95% CI [{r.lower_corrected:.6g},{r.upper_corrected:.6g}], p={r.p_value_corrected:.6g}, BH p={r.p_adjusted_corrected:.6g}.')
        labels=q.object_class.map({'Islet':'Islets','EndocrineCluster':'Endocrine clusters','Donor':'Fixed score'})
        ax.axvline(0,c='#888',ls='--',lw=.8);ax.set(yticks=range(len(q)),yticklabels=labels,xlabel='Aab+ − T1D coverage coefficient\n(immune cells/mm² per percentage point)'if hyp=='H9'else'Score coefficient for ln C-peptide',title=title,ylim=(-.5,len(q)-.5));ax.legend(frameon=False)
    save(fig,'H9/H10','Primary estimates before and after eligibility correction','primary_before_after','Points and bars are the same prespecified primary contrast/coefficient with ordinary 95% intervals. Only required local-object eligibility changes; donor populations, β quantity, model specifications and correction families remain fixed. H9 units are immune cells/mm² per percentage-point coverage; H10 uses ln C-peptide per fixed score unit. No p-value selection occurs. '+' '.join(details))
    fig,axes=plt.subplots(1,2,figsize=(12,5));details=[]
    for ax,(analysis,title)in zip(axes,[('clinical','Clinical baseline'),('clinical_disease_conditioned','Also disease-adjusted')]):
        q=errors[errors.analysis.eq(analysis)&errors.group.isin(['All','T1D'])]
        positions=[];labels=[]
        for i,r in enumerate(q.itertuples()):
            ax.plot([i-.1,i+.1],[r.rmse_previous,r.rmse_corrected],c='#bbb',lw=1);ax.scatter(i-.1,r.rmse_previous,c='#3778a8',label='Previous'if i==0 else None);ax.scatter(i+.1,r.rmse_corrected,c='#34854f',marker='s',label='Corrected'if i==0 else None);positions.append(i);labels.append(r.group+'\n'+r.model)
            details.append(f'{analysis} {r.group} {r.model}: RMSE {r.rmse_previous:.6g}→{r.rmse_corrected:.6g}; MAE {r.mae_previous:.6g}→{r.mae_corrected:.6g}, n={r.donors_corrected}.')
        ax.set(xticks=positions,xticklabels=labels,ylabel='Held-out RMSE (ln C-peptide units)',title=title);ax.legend(frameon=False)
    save(fig,'H10','Prediction errors before and after eligibility correction','prediction_errors_before_after','Each point is an error summary over the same measured donors, with every held-out fit and transformation trained on the other18 donors. All uses19 measured donors; T1D uses5. The below-limit donor is not scored. Baseline inputs are unchanged; augmented score means use corrected local objects. These summaries have no new significance test. '+' '.join(details))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--prepare-only',action='store_true');parser.add_argument('--render-only',action='store_true');parser.add_argument('--support-table',type=Path);args=parser.parse_args();setup()
    if args.prepare_only:return
    if args.render_only:
        existing=json.loads((OUT/'figure_manifest.json').read_text());MANIFEST.extend([m for m in existing if m['hypothesis']=='H10'and m.get('main',True)and Path(m['path']).stem!='prediction_errors_before_after']+[m for m in existing if not m.get('main',True)])
        updated_figures(pd.read_csv(OUT/'statistics/tests.csv'),pd.read_csv(OUT/'statistics/ordinary_and_HC3_comparisons.csv'),pd.read_csv(OUT/'statistics/tests_before_after.csv'),pd.read_csv(OUT/'statistics/h10_prediction_error_before_after.csv'));write(OUT/'figure_manifest.json',MANIFEST);return
    obj=pd.read_parquet(bind(H2));obj.case_id=obj.case_id.astype(int)
    shared=pd.read_parquet(bind(ROOT/'output/hypotheses_filter_corrected_20261106/shared/objects.parquet')).set_index('islet_id')
    field='immune_density_field20_100_mm2'
    expected=obj.islet_id.map(shared[field]);finite=obj[field].notna()
    np.testing.assert_allclose(obj.loc[finite,field],expected[finite],rtol=1e-12,atol=1e-10)
    restored=obj[field].isna()&expected.notna()
    obj.loc[restored,['islet_id',field]].assign(restored_density=expected[restored].values).to_csv(OUT/'audit/H9_restored_existing_outer_field_density.csv',index=False)
    obj.loc[restored,field]=expected[restored]
    if 'peri_density_log'not in obj:obj['peri_density_log']=np.log1p(obj.immune_density_peri_mm2)
    if 'core_density'not in obj:obj['core_density']=obj.immune_density_core_mm2
    if 'neighborhood_complete_100_with_pixel_tolerance'not in obj:
        assert args.support_table and args.support_table.exists();s=pd.read_parquet(bind(args.support_table))if args.support_table.suffix=='.parquet'else pd.read_csv(bind(args.support_table))
        field='neighborhood_complete_100_with_pixel_tolerance'
        if field not in s:s=s.rename(columns={'neighborhood_complete_100_corrected':field})
        assert field in s;s=s[['islet_id',field]];obj=obj.merge(s,on='islet_id',validate='1:1');assert obj[field].notna().all()
    obj.to_parquet(OUT/'data/corrected_h2_objects.parquet',index=False)
    d=donor_inputs(obj);t9=h9(d,obj);t10=h10(d);tests=pd.concat([t9,t10],ignore_index=True);tests.to_csv(OUT/'statistics/tests.csv',index=False)
    robust=diagnostics();changes,error=before_after(tests,robust);updated_figures(tests,robust,changes,error)
    for m in MANIFEST:m.setdefault('main',True)
    write(OUT/'figure_manifest.json',MANIFEST)
    tests[(tests.hypothesis.eq('H9')&tests.analysis.eq('primary_ANCOVA'))|(tests.hypothesis.eq('H10')&tests.analysis.eq('clinical'))].to_csv(OUT/'statistics/primary_comparisons.csv',index=False)
    assert all(sha(ROOT/p)==h for p,h in SOURCES.items());write(OUT/'source_provenance.json',SOURCES)
    write(OUT/'validation.json',{'status':'passed','tests':len(tests),'ordinary_and_HC3_comparisons':len(robust),'H9_donors':13,'H10_measured':19,'H10_censored':20,'source_files_unchanged':True,'training_only_scaling':True,'figures':len(MANIFEST),'pipeline_rebuild':False,'Prism_exports':0})
    (OUT/'methods.txt').write_text('H9 and H10 retain their approved donor-level tests and correction families. H9 primary uses corrected local H2 slopes; H10 fixed component means use corrected local immune-exposed H2 objects. No 100-µm support or outer-field value is required for these local quantities. The H9 shared-field sensitivities retain measured 100-µm support and shared exposure ranges. Tissue β quantity, clinical metadata, score weights, censor handling and model predictor sets are unchanged. Ordinary, HC3 and censored results have separately identified methods; all held-out transformations are learned on training donors. All full-data and omission models retain their established populations. No branch assignment, pipeline rebuild or Prism export. Detailed filter decisions are in audit/filter_decisions.csv and before-fit specification.\n')
    print(json.dumps({'status':'passed','objects':len(obj),'tests':len(tests),'figures':len(MANIFEST)}))

if __name__=='__main__':main()
