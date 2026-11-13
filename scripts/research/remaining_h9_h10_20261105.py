#!/usr/bin/env python3
"""Current-data conditional matrix and clinical tests; calculated outputs only."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_nov_mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import app_h9_h10_20261026 as approved

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/remaining_hypotheses_20261105/h9_h10'
OLD = ROOT / 'output/app_hypotheses_20261104/h9_h10'
H2 = ROOT / 'output/remaining_hypotheses_20261105/h2_h4'
APP = ROOT / 'data/development/uniform-20donor-20261102-component-app-v2'
SHARED = ROOT / 'output/app_hypotheses_20261104/shared/objects.parquet'
GROUPS = ['ND', 'Aab+', 'T1D']
COLORS = {'ND':'#3778a8', 'Aab+':'#c26736', 'T1D':'#34854f'}
CLASS_LABEL = {'Islet':'Islets', 'EndocrineCluster':'Endocrine clusters'}
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10,
                     'axes.spines.top':False, 'axes.spines.right':False,
                     'svg.fonttype':'none', 'axes.labelsize':10})
MANIFEST = []


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def setup():
    for name in ['data', 'statistics', 'figures', 'audit/h10/data', 'audit/h9']:
        (OUT/name).mkdir(parents=True, exist_ok=True)


def specification():
    spec = {
        'H9': {'primary':'Aab+ minus T1D in minimally conditioned H2 donor coverage slopes, adjusted for tissue beta density, separately for physical Islets and EndocrineClusters.',
               'support':'Donors inside common tissue beta-density range; object coverage, peri immune density and outer-field density within both disease ranges; at least two donors per group and positive residual df.',
               'object_model':'H2 response scaling fixed within class; within-donor standardized coverage and log1p peri immune density; intercept plus those two terms, constant peri term omitted.',
               'donor_model':'coverage slope ~ disease + sampled tissue beta density',
               'secondary':'Aab single versus multiple autoantibody Welch comparison; age association adjusted for disease across all finite H2 donor slopes.',
               'multiplicity':'BH over two planned physical-class primary contrasts; separately BH over two Aab-count contrasts and two age contrasts. No all-range extrapolated primary substitute.'},
        'H10': {'primary':'Unchanged approved nested OLS of ln C-peptide, 19 measured donors.',
                'baseline':['tissue_beta_density_mm2', 'age_years_npod', 'admission_glucose_mg_dL'],
                'added_score':'0.5 * (z(mean_boundary_coverage) - z(mean_immune_localization))',
                'score_aggregation':'Original fixed arithmetic donor means over all 3,639 current H2-eligible objects, preserving the approved donor clinical score.',
                'prediction':'Leave one donor out; fit scaling on training donors only; no imputation or feature selection.',
                'sensitivity':'Disease indicators in both ordinary models; all-20-donor normal censored likelihood at <0.02, with/without disease indicators.',
                'multiplicity':'One prespecified primary F-test; BH across the three planned added-score sensitivity tests.',
                'INS_endpoints':0},
        'display':'Only finite calculated tests and their supporting measurements. No unavailable comparison placeholders. Non-significant calculated tests retained.',
        'branch_judgments':'Not assigned; original biological conditional branches remain unchanged.',
        'Prism_exports':0}
    (OUT/'analysis_specification_before_fit.json').write_text(json.dumps(spec, indent=2)+'\n')


def verify_sources():
    prior = json.loads((OLD/'provenance.json').read_text())
    checks = []
    for path, expected in prior['sources'].items():
        if path.startswith('scripts/'):
            continue
        actual = sha(ROOT/path)
        assert actual == expected, path
        checks.append({'source':path, 'sha256':actual})
    bindings = pd.read_csv(OLD/'census/source_bindings.csv')
    for r in bindings.itertuples():
        for path, expected in [(APP/'cell_types'/f'{r.case_id}.parquet', r.cells_sha256),
                               (APP/'gson'/f'{r.case_id:04d}.geojson.gz', r.geometry_sha256),
                               (ROOT/r.edge_source, r.edge_sha256)]:
            assert sha(path) == expected, path
    d = pd.read_csv(OLD/'h10/data/donor_inputs.csv')
    assert len(d)==20 and d.case_id.is_unique
    assert d.groupby('donor_status').size().to_dict()=={'Aab+':7,'ND':7,'T1D':6}
    assert d.loc[d.C_peptide_censored, 'case_id'].tolist()==[6550]
    d.to_csv(OUT/'data/donor_inputs.csv', index=False)
    (OUT/'source_validation.json').write_text(json.dumps({'status':'passed', 'sources':checks,
        'cell_geometry_and_edge_hashes':20, 'donors':20, 'served_cells':3199606,
        'input_donors_sha256':sha(OLD/'h10/data/donor_inputs.csv'), 'pipeline_rebuilt':False}, indent=2)+'\n')
    return d


def save(fig, stem, hypothesis, title, legend, object_class='Donor'):
    fig.suptitle(title, fontsize=15, y=.995)
    fig.tight_layout(rect=(0, .035, 1, .955))
    png = OUT/'figures'/f'{stem}.png'
    svg = png.with_suffix('.svg')
    fig.savefig(png, dpi=190, facecolor='white')
    fig.savefig(svg, facecolor='white')
    plt.close(fig)
    leg = OUT/'figures'/f'{stem}_legend.txt'
    leg.write_text(legend+'\n')
    MANIFEST.append({'hypothesis':hypothesis, 'title':title, 'path':str(png),
                     'svg':str(svg), 'legend':legend, 'legend_path':str(leg),
                     'object_class':object_class})


def stars(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


def h10(d):
    approved.OUT = OUT/'audit'
    primary, ordinary, censored = approved.h10(d)
    run = OUT/'audit/h10/data'
    table = []
    for r in ordinary.itertuples():
        table.append({'hypothesis':'H10','analysis':r.analysis,'object_class':'Donor',
                      'comparison':'Addition of fixed spatial score','test':'Nested OLS partial F test',
                      'n_donors':r.donors,'estimate':r.score_coefficient,'lower':r.score_lower_95,
                      'upper':r.score_upper_95,'statistic':r.statistic,'df1':r.df_numerator,
                      'df2':r.df_denominator,'p_value':r.p_value})
    co = pd.read_csv(run/'censored_model_coefficients.csv')
    for r in censored.itertuples():
        v = co[co.analysis.eq(r.analysis)&co.model.eq('augmented')&co.term.eq('spatial_score')].iloc[0]
        table.append({'hypothesis':'H10','analysis':r.analysis,'object_class':'Donor',
                      'comparison':'Addition of fixed spatial score','test':'Censored likelihood-ratio test',
                      'n_donors':r.n_donors,'estimate':v.estimate,'lower':v.lower_95,'upper':v.upper_95,
                      'statistic':r.statistic,'df1':r.df,'df2':None,'p_value':r.p_value})
    tests = pd.DataFrame(table)
    tests['p_adjusted'] = tests.p_value
    sens = tests.analysis.ne('clinical')
    tests.loc[sens,'p_adjusted'] = multipletests(tests.loc[sens,'p_value'], method='fdr_bh')[1]
    tests['adjustment_family'] = np.where(sens,'Three planned sensitivity tests','Single prespecified primary')
    assert np.isfinite(tests[['p_value','p_adjusted','estimate','lower','upper']]).all().all()
    tests.to_csv(OUT/'statistics/h10_tests.csv',index=False)
    ordinary.to_csv(OUT/'statistics/h10_model_comparisons.csv',index=False)
    # Keep only calculation-bearing public tables; fit internals remain in audit.
    files = ['clinical_held_out_predictions.csv','clinical_disease_conditioned_held_out_predictions.csv',
             'clinical_model_metrics.csv','clinical_disease_conditioned_model_metrics.csv',
             'clinical_held_out_error_by_group.csv','clinical_disease_conditioned_held_out_error_by_group.csv',
             'fixed_score_and_clinical_measurements.csv','clinical_coefficients.csv',
             'clinical_disease_conditioned_coefficients.csv','censored_model_coefficients.csv']
    for file in files:
        shutil.copy2(run/file, OUT/'data'/('h10_'+file))
    # Verify the approved unchanged calculation reproduces previous current-data fits.
    prior = pd.read_csv(OLD/'h10/data/ordinary_model_comparisons.csv')
    columns = ['p_value','statistic','score_coefficient','score_lower_95','score_upper_95',
               'baseline_held_out_rmse','augmented_held_out_rmse']
    ordinary = ordinary.sort_values('analysis').reset_index(drop=True)
    prior = prior.sort_values('analysis').reset_index(drop=True)
    np.testing.assert_allclose(ordinary[columns], prior[columns], atol=1e-11, rtol=1e-10)
    validation = {'status':'passed','ordinary_max_difference':float(np.max(abs(ordinary[columns].to_numpy()-prior[columns].to_numpy()))),
                  'measured_donors':19,'censored_donors':1,'censor_case':6550,
                  'training_only_scaling':True,'no_censor_bound_imputation':True}
    (OUT/'audit/h10_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    clinical_figures(d, tests, ordinary, run)
    state_profiles(d)
    return tests


def clinical_figures(d, tests, comparisons, run):
    definition = ('Baseline: sampled tissue β-cell density, age and admission glucose. The augmented model adds the fixed score '
                  '0.5 × [z(mean ColIV boundary coverage) − z(mean core immune fraction)]. Score components are the original '
                  'donor means over current eligible objects. No score weights or predictors are selected from these results. ')
    score = pd.read_csv(run/'fixed_score_and_clinical_measurements.csv')
    fig, axes = plt.subplots(1,3,figsize=(13.5,4.6))
    for g in GROUPS:
        q = score[score.donor_status.eq(g)]
        measured = q[~q.C_peptide_censored]
        axes[0].scatter(measured.tissue_beta_density_mm2, measured.C_peptide_ng_mL, c=COLORS[g],label=g,s=37)
        axes[1].scatter(measured.spatial_score_all20_display, measured.C_peptide_ng_mL,c=COLORS[g],s=37)
        axes[2].scatter(q.mean_boundary_coverage*100,q.mean_immune_localization*100,c=COLORS[g],s=37)
    c = score[score.C_peptide_censored].iloc[0]
    for ax,x in [(axes[0],c.tissue_beta_density_mm2),(axes[1],c.spatial_score_all20_display)]:
        ax.scatter([x],[c.C_peptide_ng_mL],marker='v',s=60,facecolors='none',edgecolors=COLORS[c.donor_status])
        ax.set_yscale('log')
        ax.set_ylabel('Recorded C-peptide (ng/mL)')
    axes[0].set_xlabel('Tissue β-cell density (cells/mm²)')
    axes[1].set_xlabel('Fixed spatial score')
    axes[2].set(xlabel='Mean ColIV boundary coverage (%)',ylabel='Mean core immune fraction (%)')
    axes[0].legend(frameon=False)
    save(fig,'clinical_measurements','H10','Clinical measurements and fixed score components',
         'Each point is one donor: 7 ND, 7 Aab+, 6 T1D. Open downward triangles identify donor 6550 at its recorded <0.02 ng/mL bound. '
         'The bound is not treated as an observed concentration. Sampled β density uses unique accepted edge-eligible cells divided by sampled tissue area. '
         'Core immune fraction is core immune count/(core+peri immune count). '+definition+
         'All-20-donor scaling is used only for this score display; the tested clinical models and held-out preprocessing are reported separately.')
    for label,title in [('clinical','Donor-held-out C-peptide predictions'),
                        ('clinical_disease_conditioned','Donor-held-out predictions with disease covariates')]:
        q = pd.read_csv(run/f'{label}_held_out_predictions.csv')
        r = comparisons.set_index('analysis').loc[label]
        fig,axes = plt.subplots(1,3,figsize=(13,4.8))
        vals = q[['observed','baseline_prediction','augmented_prediction']].to_numpy()
        lo,hi = vals.min(), vals.max(); pad=.08*(hi-lo)
        for ax,name,heading in zip(axes[:2],['baseline','augmented'],['Baseline','With spatial score']):
            for g in GROUPS:
                v=q[q.donor_status.eq(g)]
                ax.scatter(v.observed,v[name+'_prediction'],c=COLORS[g],s=38,label=g)
            ax.plot([lo-pad,hi+pad],[lo-pad,hi+pad],ls='--',c='#888',lw=.8)
            ax.set(title=heading,xlabel='Measured ln C-peptide',ylabel='Predicted ln C-peptide',
                   xlim=(lo-pad,hi+pad),ylim=(lo-pad,hi+pad))
        for r0 in q.itertuples():
            axes[2].plot([0,1],[abs(r0.baseline_error),abs(r0.augmented_error)],'o-',c=COLORS[r0.donor_status],alpha=.65,lw=.8,ms=3)
        axes[2].set(xticks=[0,1],xticklabels=['Baseline','With score'],ylabel='Absolute held-out error\n(ln C-peptide units)')
        axes[0].legend(frameon=False)
        t=tests[tests.analysis.eq(label)].iloc[0]
        save(fig,label+'_predictions','H10',title,
             definition+'Nineteen measured donors (7 ND, 7 Aab+, 5 T1D). Every prediction uses the other 18 donors; all predictor and score-component scaling is fitted on those training donors. '
             'Dashed lines indicate equality. Connected error points identify the same donor in both models. '+
             ('Disease indicators are included in both models. ' if 'disease' in label else '')+
             f'Full-sample nested F({int(t.df1)},{int(t.df2)})={t.statistic:.6g}, raw p={t.p_value:.6g}, displayed adjusted p={t.p_adjusted:.6g}. '
             f'Held-out RMSE: baseline {r.baseline_held_out_rmse:.6g}; augmented {r.augmented_held_out_rmse:.6g}. The F-test and prediction errors are separate quantities.')
    t = pd.read_csv(run/'all_six_T1D_observations_and_predictions.csv').sort_values('case_id')
    # Publish no undefined error for the censored observation.
    t[['case_id','donor_status','C_peptide_ng_mL','C_peptide_censored',
       'baseline_predicted_median_ng_mL','augmented_predicted_median_ng_mL','prediction_basis']].to_csv(OUT/'data/h10_T1D_observations_predictions.csv',index=False)
    ix=np.arange(6); m=~t.C_peptide_censored
    fig,ax=plt.subplots(figsize=(10,5))
    ax.scatter(ix[m]-.16,t.loc[m,'C_peptide_ng_mL'],c='#222',s=45,label='Measured')
    ax.scatter(ix,t.baseline_predicted_median_ng_mL,c='#3778a8',s=43,marker='s',label='Baseline prediction')
    ax.scatter(ix+.16,t.augmented_predicted_median_ng_mL,c='#c26736',s=43,marker='D',label='With spatial score')
    censix=ix[~m][0]
    ax.scatter(censix-.16,.02,facecolors='none',edgecolors='#222',marker='v',s=65,label='Below 0.02')
    ax.annotate('',xy=(censix-.16,.01),xytext=(censix-.16,.018),arrowprops={'arrowstyle':'->','color':'#222'})
    v=t[['C_peptide_ng_mL','baseline_predicted_median_ng_mL','augmented_predicted_median_ng_mL']].to_numpy()
    ax.set(xticks=ix,xticklabels=t.case_id.astype(str),xlabel='T1D donor',ylabel='C-peptide (ng/mL)',yscale='log',
           ylim=(min(.008,v.min()*.6),v.max()*1.6))
    ax.legend(frameon=False,ncol=2,fontsize=9)
    save(fig,'T1D_clinical_predictions','H10','Individual T1D measurements and predictions',
         'The five measured T1D donors have predictions from the other 18 measured donors. Donor 6550 contributes a bound (<0.02 ng/mL), shown by the open triangle and downward arrow; '
         'its predictions are fitted on all 19 measured donors and no error is assigned to the bound. Predictions are exponentiated predicted log concentrations (ng/mL). '+definition+
         'Every observed value, bound and prediction is included in the displayed logarithmic axis.')
    fig,ax=plt.subplots(figsize=(9.4,4.8))
    labels=['Clinical baseline','Also disease-adjusted','Censored clinical','Censored + disease']
    rows=tests.set_index('analysis').loc[['clinical','clinical_disease_conditioned','censored','censored_disease_conditioned']]
    for i,r in enumerate(rows.itertuples()):
        ax.errorbar(r.estimate,i,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt='o',capsize=4,c='#333')
        if stars(r.p_adjusted):ax.text(r.upper+.02,i,stars(r.p_adjusted),va='center')
    ax.axvline(0,c='#999',ls='--',lw=.8)
    ax.set(yticks=range(4),yticklabels=labels,xlabel='Fixed spatial-score coefficient for ln C-peptide\n(95% confidence interval)')
    ax.invert_yaxis()
    save(fig,'clinical_score_coefficients','H10','Fixed spatial-score coefficients',
         'Ordinary models use 19 measured donors and Student t confidence intervals; censored models use all 20 donors and observed-information Wald intervals. '+definition+
         'Donor 6550 contributes P[ln(C-peptide)<ln(0.02)] to the censored likelihood. The clinical baseline test is the single primary test; the other three added-score tests use BH correction across three. '
         'Stars mark corrected p<0.05 (*), p<0.01 (**) or p<0.001 (***). Exact estimates, intervals and test results accompany this figure.')


def state_profiles(d):
    full = pd.read_parquet(SHARED)
    full['case_id'] = full.case_id.astype(int)
    order = d.assign(order=d.donor_status.map(dict(zip(GROUPS,range(3))))).sort_values(['order','case_id'])
    for cls in CLASS_LABEL:
        q=full[full.object_class.eq(cls)&full.eligible_plotted&full['leiden_0.5'].notna()].copy()
        q['cluster']=q['leiden_0.5'].astype(int)
        clusters=sorted(full['leiden_0.5'].dropna().astype(int).unique())
        count=pd.crosstab(q.case_id,q.cluster).reindex(index=order.case_id,columns=clusters,fill_value=0)
        if (count.sum(axis=1)==0).any():
            count=count.loc[count.sum(axis=1)>0]
        occ=count.div(count.sum(axis=1),axis=0)*100
        assert 0<len(occ)<=20 and np.allclose(occ.sum(axis=1),100)
        matrix=occ.to_numpy()
        fig,ax=plt.subplots(figsize=(9,8))
        im=ax.imshow(matrix,aspect='auto',vmin=0,vmax=100,cmap='viridis')
        rows=order.set_index('case_id').loc[occ.index]
        ax.set(xticks=range(len(clusters)),xticklabels=clusters,xlabel='Saved composition cluster (Leiden 0.5)',
               yticks=range(len(rows)),yticklabels=[f'{r.donor_status}  {case}  (n={int(count.loc[case].sum())})' for case,r in rows.iterrows()])
        fig.colorbar(im,ax=ax,label='Donor objects in cluster (%)')
        occ.rename_axis('case_id').reset_index().to_csv(OUT/'data'/f'{cls}_donor_cluster_occupancy.csv',index=False)
        save(fig,f'{cls}_clinical_donor_states','H10',f'{CLASS_LABEL[cls]}: donor composition states',
             f'Rows identify the {len(rows)} clinical donors with measured {CLASS_LABEL[cls].lower()} in this profile; n is the number of objects in the denominator. Percentages use each donor’s {CLASS_LABEL[cls].lower()} with complete core and 20-µm peri regions in the saved app composition embedding. '
             'The saved Leiden 0.5 labels and coordinates are unchanged. Occupancy is shown as a supporting donor profile and is not selected as a clinical model predictor.',cls)


def additional_profiles(d):
    """Fixed original follow-ups; these do not alter either primary model."""
    antibody_fields=['AAb_GADA','AAb_IA2A','AAb_mIAA','AAb_ZnT8A']
    clinical_fields={'HbA1c_percent':'HbA1c (%)','peak_glucose_mg_dL':'Peak glucose (mg/dL)',
        'BMI':'BMI (kg/m²)','ICU_days':'ICU stay (days)','transit_time_min':'Transit time (min)',
        'RIN':'RNA integrity number','pancreas_weight_g':'Pancreas weight (g)'}
    spec={'H9':{'fields':antibody_fields,'model':'Welch comparison of antibody-positive minus antibody-negative full-H2 donor slopes within Aab+ donors, separately by physical class',
                 'minimum_donors_per_category':2,'BH_family_size':8},
          'H10':{'fields':list(clinical_fields),'model':'Separate ordinary regression: recorded variable ~ intercept + unchanged all-20 display spatial score',
                 'BH_family_size':7,'purpose':'Supporting donor profiles; no clinical C-peptide predictor or score selection'}}
    (OUT/'additional_profile_specification_before_fit.json').write_text(json.dumps(spec,indent=2)+'\n')
    co=pd.read_csv(H2/'statistics/donor_coefficients.csv')
    co=co[co.hypothesis.eq('H2')&co.variant.eq('primary')&co.donor_status.eq('Aab+')]
    co=co.merge(d[['case_id']+antibody_fields],on='case_id',validate='many_to_one')
    rows=[];pending=[];omitted=[]
    for cls in CLASS_LABEL:
        q=co[co.object_class.eq(cls)]
        for field in antibody_fields:
            pos=q.loc[q[field].eq(True),'estimate'];neg=q.loc[q[field].eq(False),'estimate']
            if min(len(pos),len(neg))<2 or pos.var()/len(pos)+neg.var()/len(neg)<=0:
                omitted.append({'hypothesis':'H9','object_class':cls,'field':field,'positive':len(pos),'negative':len(neg),'reason':'Fewer than two donors per category or no estimated variance'});continue
            t=stats.ttest_ind(pos,neg,equal_var=False)
            se=np.sqrt(pos.var()/len(pos)+neg.var()/len(neg))
            df=(pos.var()/len(pos)+neg.var()/len(neg))**2/((pos.var()/len(pos))**2/(len(pos)-1)+(neg.var()/len(neg))**2/(len(neg)-1))
            est=pos.mean()-neg.mean();ci=est+np.array([-1,1])*stats.t.ppf(.975,df)*se
            rows.append({'hypothesis':'H9','analysis':'antibody_specificity','object_class':cls,'comparison':field+' positive minus negative',
                'test':'Welch t-test','n_donors':len(pos)+len(neg),'estimate':est,'SE':se,'lower':ci[0],'upper':ci[1],
                'statistic':t.statistic,'df1':1,'df2':df,'p_value':t.pvalue,'family':'antibody_specificity'})
            pending.append((cls,field,q))
    h9=pd.DataFrame(rows)
    if len(h9):
        h9['p_adjusted']=multipletests(np.r_[h9.p_value,np.ones(8-len(h9))],method='fdr_bh')[1][:len(h9)]
        h9['adjustment_family']='Eight planned antibody-specificity tests (four flags × two physical classes)'
        for cls in CLASS_LABEL:
            plans=[r for r in pending if r[0]==cls]
            if not plans:continue
            fig,axes=plt.subplots(1,len(plans),figsize=(6*len(plans),4.8),squeeze=False);leg=[]
            for ax,(_,field,q) in zip(axes[0],plans):
                for i,value in enumerate([False,True]):
                    v=q[q[field].eq(value)]
                    ax.scatter(i+np.linspace(-.1,.1,len(v)),v.estimate,c=COLORS['Aab+'],s=42)
                    for x,r in zip(i+np.linspace(-.1,.1,len(v)),v.itertuples()):ax.annotate(str(r.case_id),(x,r.estimate),xytext=(3,3),textcoords='offset points',fontsize=8)
                ax.set(xticks=[0,1],xticklabels=['Negative','Positive'],xlabel=field.replace('AAb_',''),ylabel='Coverage–immune-density slope')
                r=h9[h9.object_class.eq(cls)&h9.comparison.eq(field+' positive minus negative')].iloc[0]
                if stars(r.p_adjusted):ax.text(.5,.98,stars(r.p_adjusted),transform=ax.transAxes,ha='center',va='top')
                leg.append(f'{field.replace("AAb_","")}: positive minus negative slope estimate {r.estimate:.6g}, 95% CI [{r.lower:.6g}, {r.upper:.6g}], Welch t({r.df2:.6g})={r.statistic:.6g}, raw p={r.p_value:.6g}, BH p={r.p_adjusted:.6g}.')
            save(fig,f'{cls}_antibody_specificity','H9',f'{CLASS_LABEL[cls]}: coverage association by antibody specificity',
                 'Each labeled point is one of the seven Aab+ donors. The response is the full eligible-object H2 donor coverage slope. Both displayed antibodies have two positive and five negative donors. The comparison is not restricted to the H9 primary shared-support subset. '+
                 ' '.join(leg)+' The correction retains eight planned tests: four recorded antibodies in each of two physical classes. Only calculable comparisons are displayed.',cls)
    score=pd.read_csv(OUT/'data/h10_fixed_score_and_clinical_measurements.csv')
    profile=d.merge(score[['case_id','spatial_score_all20_display']],on='case_id',validate='one_to_one')
    crows=[];fits=[]
    for field,label in clinical_fields.items():
        q=profile[['case_id','donor_status','spatial_score_all20_display',field]].dropna()
        x=sm.add_constant(q.spatial_score_all20_display)
        if len(q)<=2 or np.linalg.matrix_rank(x)<2 or q[field].std(ddof=1)<=1e-12:
            omitted.append({'hypothesis':'H10','field':field,'reason':'Insufficient observations, rank or outcome variation'});continue
        fit=sm.OLS(q[field],x).fit();ci=fit.conf_int().loc['spatial_score_all20_display']
        if not np.isfinite(fit.pvalues.iloc[1]):continue
        crows.append({'hypothesis':'H10','analysis':'clinical_profile','object_class':'Donor','comparison':field+' versus fixed spatial score',
            'test':'Ordinary linear regression','n_donors':len(q),'estimate':fit.params.iloc[1],'SE':fit.bse.iloc[1],'lower':ci.iloc[0],'upper':ci.iloc[1],
            'statistic':fit.tvalues.iloc[1],'df1':1,'df2':fit.df_resid,'p_value':fit.pvalues.iloc[1],'family':'clinical_profile'})
        fits.append((field,label,q,fit))
    h10=pd.DataFrame(crows)
    if len(h10):
        h10['p_adjusted']=multipletests(np.r_[h10.p_value,np.ones(7-len(h10))],method='fdr_bh')[1][:len(h10)]
        h10['adjustment_family']='Seven fixed supporting clinical-profile associations'
        for start in [0,4]:
            plans=fits[start:start+4]
            if not plans:continue
            fig,axes=plt.subplots(1,len(plans),figsize=(4.5*len(plans),4.8),squeeze=False);legend=[]
            for ax,(field,label,q,fit) in zip(axes[0],plans):
                for g in GROUPS:
                    v=q[q.donor_status.eq(g)];ax.scatter(v.spatial_score_all20_display,v[field],c=COLORS[g],label=g,s=37)
                xx=np.linspace(q.spatial_score_all20_display.min(),q.spatial_score_all20_display.max(),100)
                ax.plot(xx,fit.params.iloc[0]+fit.params.iloc[1]*xx,c='#555',lw=1)
                ax.set(xlabel='Fixed spatial score',ylabel=label)
                r=h10[h10.comparison.eq(field+' versus fixed spatial score')].iloc[0]
                if stars(r.p_adjusted):ax.text(.95,.98,stars(r.p_adjusted),transform=ax.transAxes,ha='right',va='top')
                legend.append(f'{label}: n={len(q)}, slope {r.estimate:.6g}, 95% CI [{r.lower:.6g}, {r.upper:.6g}], t({r.df2:g})={r.statistic:.6g}, raw p={r.p_value:.6g}, BH p={r.p_adjusted:.6g}.')
            axes[0,0].legend(frameon=False,fontsize=8)
            save(fig,f'clinical_profile_{start//4+1}','H10','Recorded donor variables and the fixed spatial score',
                 'Each point is one donor with both recorded measurements. Lines are separate single-predictor ordinary linear regressions on the unchanged all-20-donor display score. These supporting profiles do not change the approved C-peptide model, score weights or clinical predictor set. No values are imputed. '+
                 ' '.join(legend)+' BH correction uses the seven fixed recorded-variable associations; stars mark adjusted p<0.05, p<0.01 and p<0.001.')
    pd.concat([h9,h10],ignore_index=True).to_csv(OUT/'statistics/additional_profile_tests.csv',index=False)
    profile.to_csv(OUT/'data/clinical_profile_measurements.csv',index=False)
    co.to_csv(OUT/'data/antibody_profile_donor_slopes.csv',index=False)
    (OUT/'audit/additional_profile_omissions.json').write_text(json.dumps(omitted,indent=2)+'\n')


def overlap(q, column):
    a=q.loc[q.donor_status.eq('Aab+'),column].dropna()
    t=q.loc[q.donor_status.eq('T1D'),column].dropna()
    if not len(a) or not len(t):return (np.inf,-np.inf)
    return max(a.min(),t.min()),min(a.max(),t.max())


def z(x):
    sd=x.std(ddof=1)
    return (x-x.mean())/sd if np.isfinite(sd) and sd>1e-12 else np.zeros(len(x))


def h9(d):
    obj=pd.read_parquet(H2/'data/h2_objects.parquet')
    co=pd.read_csv(H2/'statistics/donor_coefficients.csv')
    co=co[co.hypothesis.eq('H2')&co.variant.eq('primary')].copy()
    scales=pd.read_csv(H2/'statistics/response_scaling.csv')
    validation=json.loads((OUT/'source_validation.json').read_text())
    validation['new_H2_sources']=[{'source':str(H2/name),'sha256':sha(H2/name)} for name in
        ['data/h2_objects.parquet','statistics/donor_coefficients.csv','statistics/response_scaling.csv']]
    (OUT/'source_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    scopes=[];rows=[];donorpoints=[];objects_public=[];audit=[];follow=[]
    for cls in CLASS_LABEL:
        q=obj[obj.object_class.eq(cls)].copy()
        donors=co[co.object_class.eq(cls)].merge(d[['case_id','donor_status','tissue_beta_density_mm2','age_years_npod','n_aab']],on=['case_id','donor_status'],validate='one_to_one')
        target=donors[donors.donor_status.isin(['Aab+','T1D'])].copy()
        lo,hi=overlap(target,'tissue_beta_density_mm2')
        shared=target[target.tissue_beta_density_mm2.between(lo,hi)].copy()
        s=q[q.case_id.isin(shared.case_id)].copy()
        bound={'tissue_beta_density_mm2':[lo,hi]}
        joint=np.ones(len(s),bool)
        for col in ['coliv_coverage_2um','immune_density_peri_mm2','immune_density_field20_100_mm2']:
            low,high=overlap(s,col);bound[col]=[low,high]
            joint &= s[col].between(low,high).to_numpy()
        s=s[joint].copy()
        sc=scales[scales.hypothesis.eq('H2')&scales.variant.eq('primary')&scales.object_class.eq(cls)].iloc[0]
        estimates=[]
        for (case,g),v in s.groupby(['case_id','donor_status']):
            if len(v)<3 or v.n_immune_core.sum()<=0 or v.coliv_coverage_2um.std(ddof=1)<=1e-12:continue
            x=pd.DataFrame({'Intercept':np.ones(len(v)),'coverage':z(v.coliv_coverage_2um)},index=v.index)
            if v.peri_density_log.std(ddof=1)>1e-12:x['peri_immune_density']=z(v.peri_density_log)
            if np.linalg.matrix_rank(x)<x.shape[1] or len(v)<=x.shape[1]:continue
            y=(v.core_density-sc.response_mean)/sc.response_sd
            fit=sm.OLS(y,x).fit()
            if not np.isfinite(fit.params.coverage):continue
            estimates.append({'case_id':case,'donor_status':g,'slope':fit.params.coverage,'n_objects':len(v)})
        a=pd.DataFrame(estimates)
        if not len(a):
            audit.append({'class':cls,'bounds':bound,'status':'no calculable joint-support donor slopes'});continue
        a=a.merge(shared[['case_id','tissue_beta_density_mm2']],on='case_id',validate='one_to_one')
        x=pd.DataFrame({'Intercept':np.ones(len(a)),'Aab_minus_T1D':a.donor_status.eq('Aab+').astype(float),
                        'beta_density':z(a.tissue_beta_density_mm2)})
        enough=all(a.groupby('donor_status').size().reindex(['Aab+','T1D'],fill_value=0)>=2)
        calculable=enough and np.linalg.matrix_rank(x)==3 and len(a)>3
        audit.append({'class':cls,'bounds':bound,'shared_donors':shared.case_id.tolist(),
                      'joint_support_donors':a.case_id.tolist(),'n_objects':len(s),'calculated':bool(calculable)})
        if calculable:
            fit=sm.OLS(a.slope,x).fit();ci=fit.conf_int().loc['Aab_minus_T1D']
            if np.isfinite(fit.pvalues.Aab_minus_T1D):
                rows.append({'hypothesis':'H9','analysis':'shared_range','object_class':cls,
                    'comparison':'Aab+ minus T1D at shared beta quantity and local exposure','test':'Donor linear-model coefficient',
                    'n_donors':len(a),'n_objects':int(a.n_objects.sum()),'estimate':fit.params.Aab_minus_T1D,
                    'SE':fit.bse.Aab_minus_T1D,'lower':ci.iloc[0],'upper':ci.iloc[1],'statistic':fit.tvalues.Aab_minus_T1D,
                    'df1':1,'df2':fit.df_resid,'p_value':fit.pvalues.Aab_minus_T1D,'family':'primary'})
                a['object_class']=cls;donorpoints.append(a)
                s=s[s.case_id.isin(a.case_id)].copy();s['object_class']=cls;objects_public.append(s)
                scopes.append((cls,a,s,bound,fit))
        # Original same-data donor followups using full H2 donor relationships.
        aab=donors[donors.donor_status.eq('Aab+')].copy()
        aab['aab_group']=np.where(aab.n_aab.eq(1),'Single Aab','Multiple Aab')
        one=aab.loc[aab.aab_group.eq('Single Aab'),'estimate'];multi=aab.loc[aab.aab_group.eq('Multiple Aab'),'estimate']
        if len(one)>=2 and len(multi)>=2 and (one.var()/len(one)+multi.var()/len(multi))>0:
            t=stats.ttest_ind(one,multi,equal_var=False);se=np.sqrt(one.var()/len(one)+multi.var()/len(multi))
            df=(one.var()/len(one)+multi.var()/len(multi))**2/((one.var()/len(one))**2/(len(one)-1)+(multi.var()/len(multi))**2/(len(multi)-1))
            ci=(one.mean()-multi.mean())+np.array([-1,1])*stats.t.ppf(.975,df)*se
            rows.append({'hypothesis':'H9','analysis':'Aab_number','object_class':cls,'comparison':'Single minus multiple Aab',
                         'test':'Welch t-test','n_donors':len(aab),'estimate':one.mean()-multi.mean(),'SE':se,
                         'lower':ci[0],'upper':ci[1],'statistic':t.statistic,'df1':1,'df2':df,'p_value':t.pvalue,'family':'Aab_number'})
            follow.append((cls,'Aab_number',aab))
        xx=pd.DataFrame({'Intercept':np.ones(len(donors)),'age':z(donors.age_years_npod),
                         'Aab+':donors.donor_status.eq('Aab+').astype(float),'T1D':donors.donor_status.eq('T1D').astype(float)})
        if len(donors)>4 and np.linalg.matrix_rank(xx)==4:
            fit=sm.OLS(donors.estimate,xx).fit();ci=fit.conf_int().loc['age']
            if np.isfinite(fit.pvalues.age):
                rows.append({'hypothesis':'H9','analysis':'age','object_class':cls,'comparison':'Age coefficient adjusted for disease',
                             'test':'Donor linear-model coefficient','n_donors':len(donors),'estimate':fit.params.age,'SE':fit.bse.age,
                             'lower':ci.iloc[0],'upper':ci.iloc[1],'statistic':fit.tvalues.age,'df1':1,'df2':fit.df_resid,
                             'p_value':fit.pvalues.age,'family':'age'})
                follow.append((cls,'age',donors))
    tests=pd.DataFrame(rows)
    if len(tests):
        tests['p_adjusted']=np.nan
        for family,ix in tests.groupby('family').groups.items():
            # Retain two planned physical classes, including an omitted noncalculable contrast.
            pvals=tests.loc[ix,'p_value'].to_numpy();order=np.argsort(pvals)
            sorted_adjusted=np.minimum.accumulate((pvals[order]*2/np.arange(1,len(pvals)+1))[::-1])[::-1]
            adjusted=np.empty(len(pvals));adjusted[order]=np.minimum(1,sorted_adjusted)
            tests.loc[ix,'p_adjusted']=adjusted
        tests['adjustment_family']='Two planned physical-class tests per endpoint'
        tests.to_csv(OUT/'statistics/h9_tests.csv',index=False)
    (OUT/'audit/h9/support_checks.json').write_text(json.dumps(audit,indent=2)+'\n')
    if donorpoints:pd.concat(donorpoints).to_csv(OUT/'data/h9_shared_support_donor_slopes.csv',index=False)
    if objects_public:pd.concat(objects_public).to_parquet(OUT/'data/h9_shared_support_objects.parquet',index=False)
    for cls,a,s,bound,fit in scopes:
        rr=tests[tests.object_class.eq(cls)&tests.analysis.eq('shared_range')].iloc[0]
        fig,axes=plt.subplots(1,3,figsize=(13.5,4.8))
        for g in ['Aab+','T1D']:
            aa=a[a.donor_status.eq(g)];ss=s[s.donor_status.eq(g)]
            axes[0].scatter(ss.coliv_coverage_2um*100,ss.immune_density_core_mm2,c=COLORS[g],s=10,alpha=.4,label=g)
            axes[1].scatter(aa.tissue_beta_density_mm2,aa.slope,c=COLORS[g],s=48,label=g)
            for r in aa.itertuples():axes[1].annotate(str(r.case_id),(r.tissue_beta_density_mm2,r.slope),xytext=(4,4),textcoords='offset points',fontsize=8)
        axes[0].set(xlabel='ColIV boundary coverage (%)',ylabel='Core immune cells/mm²')
        axes[1].set(xlabel='Tissue β cells/mm²',ylabel='Coverage–immune-density slope\n(conditioned on peri immune density)')
        axes[2].errorbar([0],[rr.estimate],yerr=[[rr.estimate-rr.lower],[rr.upper-rr.estimate]],fmt='o',c='#333',capsize=5)
        axes[2].axhline(0,c='#999',ls='--',lw=.8)
        axes[2].set(xticks=[0],xticklabels=['Aab+ minus T1D'],ylabel='Adjusted difference in donor slopes\n(95% confidence interval)',xlim=(-.6,.6))
        if stars(rr.p_adjusted):axes[2].text(0,rr.upper,stars(rr.p_adjusted),ha='center',va='bottom')
        axes[0].legend(frameon=False)
        save(fig,f'{cls}_conditional_coverage','H9',f'{CLASS_LABEL[cls]}: matrix coverage at shared β-cell quantity',
             f'First panel: {len(s)} individual objects from {len(a)} donors in the common tissue β-density range {bound["tissue_beta_density_mm2"][0]:.4g}–{bound["tissue_beta_density_mm2"][1]:.4g} cells/mm², also restricted to common ColIV coverage, peri immune-density and 20–100 µm field-density ranges. '
             'Second panel: each included donor’s H2 coverage slope refitted in these joint ranges, using globally class-standardized core immune density and within-donor standardized coverage and log1p peri immune density. '
             'Third panel: donor-level Aab+ minus T1D slope difference adjusted for tissue β density. '+
             f'Estimate {rr.estimate:.6g}, 95% CI [{rr.lower:.6g}, {rr.upper:.6g}], t({rr.df2:g})={rr.statistic:.6g}, raw p={rr.p_value:.6g}, BH p={rr.p_adjusted:.6g}; correction across two planned physical classes. '
             'Every comparison uses donors as independent units; no full-range extrapolation replaces this contrast.',cls)
        # Saved full-cohort rank pseudotime is reused without reranking subsets.
        p=s[s.in_composition_embedding&s.pt_rank.notna()]
        if len(p):
            fig,axes=plt.subplots(1,2,figsize=(11,4.5))
            im=axes[0].scatter(p.umap_1,p.umap_2,c=p.coliv_coverage_2um*100,cmap='viridis',vmin=0,vmax=100,s=18)
            fig.colorbar(im,ax=axes[0],label='ColIV boundary coverage (%)')
            for g in ['Aab+','T1D']:
                v=p[p.donor_status.eq(g)]
                axes[1].scatter(v.pt_rank,v.coliv_coverage_2um*100,c=COLORS[g],s=16,alpha=.6,label=g)
            axes[0].set(xlabel='Saved composition UMAP 1',ylabel='Saved composition UMAP 2')
            axes[1].set(xlabel='App rank pseudotime',ylabel='ColIV boundary coverage (%)',xlim=(0,1))
            axes[1].legend(frameon=False)
            save(fig,f'{cls}_conditional_app_states','H9',f'{CLASS_LABEL[cls]}: conditional comparison on app representations',
                 f'The {len(p)} displayed objects are the embedding-eligible subset of the measured shared-support comparison. Saved UMAP coordinates and full-fit app rank pseudotime are unchanged; no replacement embedding, time ordering or subset reranking is fitted. Both physical classes use the full 0–1 rank-pseudotime axis. Color reports the same ±2 µm nonvascular ColIV boundary coverage used in the conditional comparison. These views display the measurements supporting the calculated donor comparison.',cls)
    for cls,analysis,dataset in follow:
        rr=tests[tests.object_class.eq(cls)&tests.analysis.eq(analysis)].iloc[0]
        fig,ax=plt.subplots(figsize=(7,4.6))
        if analysis=='Aab_number':
            for i,g in enumerate(['Single Aab','Multiple Aab']):
                v=dataset[dataset.aab_group.eq(g)].estimate
                ax.scatter(i+np.linspace(-.12,.12,len(v)),v,c=COLORS['Aab+'],s=43)
            ax.set(xticks=[0,1],xticklabels=['Single Aab','Multiple Aab'],ylabel='H2 coverage–immune-density slope')
            title=f'{CLASS_LABEL[cls]}: coverage association by autoantibody number'
            legend='Each point is an Aab+ donor’s full eligible-object H2 coverage slope. Single-autoantibody and multiple-autoantibody groups use the recorded donor metadata. '
        else:
            for g in GROUPS:
                v=dataset[dataset.donor_status.eq(g)]
                ax.scatter(v.age_years_npod,v.estimate,c=COLORS[g],s=43,label=g)
            ax.set(xlabel='Donor age (years)',ylabel='H2 coverage–immune-density slope')
            ax.legend(frameon=False)
            title=f'{CLASS_LABEL[cls]}: coverage association and donor age'
            legend='Each point is a donor’s full eligible-object H2 coverage slope. Age is continuous, with no age cutpoint; the linear-model age coefficient is adjusted for disease and expressed per one donor-age standard deviation. '
        if stars(rr.p_adjusted):ax.text(.5,.98,stars(rr.p_adjusted),transform=ax.transAxes,ha='center',va='top')
        legend+=f'{rr.test}: estimate {rr.estimate:.6g}, 95% CI [{rr.lower:.6g}, {rr.upper:.6g}], statistic {rr.statistic:.6g}, df={rr.df2:.6g}, raw p={rr.p_value:.6g}, BH p={rr.p_adjusted:.6g}. BH correction retains two planned physical-class tests for this endpoint.'
        save(fig,f'{cls}_{analysis}_followup','H9',title,legend,cls)
    return tests


def finish():
    stats_files=[OUT/'statistics/h9_tests.csv',OUT/'statistics/h10_tests.csv',OUT/'statistics/additional_profile_tests.csv']
    rows=[pd.read_csv(p) for p in stats_files if p.exists()]
    tests=pd.concat(rows,ignore_index=True)
    assert np.isfinite(tests.p_value).all() and np.isfinite(tests.p_adjusted).all()
    tests.to_csv(OUT/'statistics/tests.csv',index=False)
    primary=tests[((tests.hypothesis.eq('H9'))&tests.analysis.eq('shared_range')&tests.object_class.eq('Islet'))|
                  ((tests.hypothesis.eq('H10'))&tests.analysis.eq('clinical'))].copy()
    primary['model']=np.where(primary.hypothesis.eq('H9'),
        'Shared-support H2 donor slope ~ disease + tissue beta density',
        'ln(C-peptide) ~ tissue beta density + age + admission glucose; augmented adds fixed spatial score')
    primary[['hypothesis','comparison','test','p_value','n_donors','object_class','model']].to_csv(OUT/'primary_comparisons.csv',index=False)
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')
    conditions=json.loads((OLD/'original_if_then_conditions.json').read_text())
    (OUT/'audit/original_if_then_conditions.json').write_text(json.dumps(conditions,indent=2)+'\n')
    ledger=[{'hypothesis':'H9','component':'Shared-range class-separated coverage contrast','execution':'completed with finite comparisons only','branch_judgment':'not assigned','output':'statistics/h9_tests.csv'},
            {'hypothesis':'H9','component':'Continuous age and single/multiple Aab follow-ups','execution':'completed with finite comparisons only','branch_judgment':'not assigned','output':'statistics/h9_tests.csv'},
            {'hypothesis':'H9','component':'Antibody specificity','execution':'completed for calculable recorded-flag comparisons; noncalculable contrasts retained only in internal audit','branch_judgment':'not assigned','output':'statistics/additional_profile_tests.csv'},
            {'hypothesis':'H9','component':'Broad B/T/myeloid and lineage-marker image source followups','execution':'partial: saved donor composition states displayed; no new CD35/HLA-DR source-image analysis','branch_judgment':'not assigned'},
            {'hypothesis':'H10','component':'Nested clinical models and donor-held-out prediction','execution':'completed','branch_judgment':'not assigned','output':'statistics/h10_tests.csv'},
            {'hypothesis':'H10','component':'Disease-conditioned and properly censored sensitivity','execution':'completed','branch_judgment':'not assigned','output':'statistics/h10_tests.csv'},
            {'hypothesis':'H10','component':'Recorded clinical and procurement-variable profiles','execution':'completed for seven fixed continuous measurements, without changing the clinical prediction models','branch_judgment':'not assigned','output':'statistics/additional_profile_tests.csv'},
            {'hypothesis':'H10','component':'Quantitative INS followup','execution':'superseded by owner direction; not run','branch_judgment':'not assigned'}]
    (OUT/'audit/if_then_execution.json').write_text(json.dumps(ledger,indent=2)+'\n')
    (OUT/'execution_audit.json').write_text(json.dumps(ledger,indent=2)+'\n')
    methods = [
        'Current accepted component-v2 app data; original identities, tissue masks, acquisition-edge eligibility and saved app representations are reused.',
        'H9: separately for Islets and EndocrineClusters, retain Aab+ and T1D donors in their common sampled tissue beta-density range. Restrict their objects to the common ColIV coverage, peri immune-density and 20–100 µm immune-field ranges. Refit the minimally conditioned H2 model within each event-bearing donor: globally class-standardized core immune density versus within-donor standardized ColIV coverage and log1p peri immune density, with an intercept. Omit a constant peri term. Require full rank and positive residual degrees of freedom. Compare those donor slopes by ordinary regression on disease and tissue beta density; require at least two event-bearing donors per group.',
        'H9 same-data follow-ups: Welch comparison of full-H2 donor slopes for single versus multiple Aab donors; continuous-age coefficient adjusted for disease across all donors. BH correction separately retains two planned physical-class tests for each endpoint. No unsupported extrapolated group comparison is substituted.',
        'H10: repeat the approved fixed clinical model. The baseline predicts natural-log measured C-peptide using tissue beta density, age and admission glucose; the augmented model adds 0.5 times standardized donor mean ColIV coverage minus standardized donor mean core immune fraction. Score means retain the original 3,639 eligible-object aggregation and fixed equal weights. The primary nested-model F-test uses 19 measured donors. Donor-held-out prediction refits all scaling on the 18 training donors. Report RMSE and absolute errors separately from the association test.',
        'H10 sensitivities: include disease indicators in both ordinary models, and fit the approved censored-normal likelihood to all 20 donors with and without disease indicators. Donor6550 contributes the probability below0.02ng/mL, not a measured value at the bound. These three added-score sensitivity tests use BH correction across three; primary F-test has one prespecified test.',
        'Additional original follow-up profiles: within Aab+ donors, compare full-H2 donor coverage slopes for recorded antibody-positive versus antibody-negative categories by Welch t-test, requiring at least two donors in each category; BH retains four antibody flags times two physical classes. Seven separate single-predictor ordinary regressions relate the unchanged all-20 display spatial score to HbA1c, peak glucose, BMI, ICU days, transit time, RIN and pancreas weight, with BH across seven. Only measured complete pairs and finite tests are published; these supporting profile associations do not alter or select the C-peptide model.',
        'Plots show points for independent donors, individual objects as measurement foundations, ordinary confidence intervals, real recorded measurements/bounds, and unchanged app UMAP/pseudotime/Leiden state views. Only calculated comparisons are in the public tables; no selection by significance. Exact statistical outputs are in statistics/tests.csv and figure legends.',
        'No biological interpretation, independent support/exclusion branch judgment, new cell typing, data pipeline rebuild, quantitative INS endpoint or Prism export. Original if–then follow-ups are tracked in execution_audit.json without biological branch assignment.'
    ]
    (OUT/'methods.txt').write_text('\n\n'.join(methods)+'\n')
    validation={'status':'passed','figures':len(MANIFEST),'calculated_tests':len(tests),
                'all_figure_paths_exist':all(Path(r['path']).exists() for r in MANIFEST),
                'no_unavailable_public_comparison_rows':True,'interpretation_added':False,'Prism_exports':0,
                'method_sources':['Previously approved nested ordinary C-peptide regressions and censored sensitivity; app_based_hypothesis_plan_20261026.md',
                                  'Simple linear regression: local ProtocolForRapid5Plex.pdf p26, Heide.pdf p23; Welch tests: local Seay tissue-distribution paper p17']}
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--stage',choices=['h10','h9','all'],default='all');args=parser.parse_args()
    setup();specification();d=verify_sources()
    if args.stage!='all' and (OUT/'figure_manifest.json').exists():
        MANIFEST.extend(json.loads((OUT/'figure_manifest.json').read_text()))
        remove='H10' if args.stage=='h10' else 'H9'
        MANIFEST[:]=[r for r in MANIFEST if r['hypothesis']!=remove]
    if args.stage in ['h10','all']:h10(d)
    if args.stage in ['h9','all']:h9(d)
    if args.stage=='all':additional_profiles(d)
    finish()


if __name__=='__main__':main()
