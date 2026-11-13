"""Assemble the H6 correction report from verified saved results; no models."""
from pathlib import Path
import json
import html
import hashlib
import os
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h6_edge_corrected_20261106'
MODELS=OUT/'models'

def relative(p):return os.path.relpath(Path(p),OUT)
def fmt(v):
    if pd.isna(v):return '—'
    if isinstance(v,(float,np.floating)):return f'{v:.6g}'
    return str(v)
def table(df):
    return '<div class="scroll">'+df.map(fmt).to_html(index=False,border=0,escape=True)+'</div>'
def figure(f):
    return f'<figure><h3>{html.escape(f["title"])}</h3><a href="{relative(f["path"])}"><img loading="lazy" src="{relative(f["path"])}" alt="{html.escape(f["title"])}"></a><figcaption>{html.escape(f["legend"])}</figcaption></figure>'

def main():
    tests=pd.read_csv(MODELS/'statistics/tests.csv')
    prior=pd.read_csv(ROOT/'output/residual_influence_20261106/statistics/ten_primary_method_comparison.csv')
    ten=prior.copy()
    for c in ['ordinary_p','ordinary_q','check_p','check_q','ordinary_ten_BH','check_ten_BH']:
        ten[c+'_previous']=ten[c]
    primary=tests[tests.object_class.eq('Islet') & tests.endpoint.eq('immune_adjusted')]
    h6=ten.hypothesis.eq('H6')
    for name,method in [('ordinary','Welch ANOVA'),('check','Kruskal–Wallis')]:
        q=primary[primary.test.eq(method)]
        assert len(q)==1
        ten.loc[h6,name+'_p']=q.p_value.iloc[0]
        ten.loc[h6,name+'_q']=q.p_adjusted.iloc[0]
    ten['ordinary_ten_BH']=multipletests(ten.ordinary_p,method='fdr_bh')[1]
    ten['check_ten_BH']=multipletests(ten.check_p,method='fdr_bh')[1]
    assert np.array_equal(ten.loc[~h6,'ordinary_p'],prior.loc[~h6,'ordinary_p'])
    assert np.array_equal(ten.loc[~h6,'check_p'],prior.loc[~h6,'check_p'])
    ten.to_csv(OUT/'statistics/ten_primary_method_comparison_updated.csv',index=False)
    pd.DataFrame({'hypothesis':ten.hypothesis,
      'ordinary_ten_BH_previous':prior.ordinary_ten_BH,'ordinary_ten_BH_corrected':ten.ordinary_ten_BH,
      'check_ten_BH_previous':prior.check_ten_BH,'check_ten_BH_corrected':ten.check_ten_BH}).to_csv(OUT/'statistics/ten_test_adjustments_before_after.csv',index=False)
    before_after=pd.read_csv(MODELS/'statistics/primary_before_after.csv')
    p=before_after[before_after.object_class.eq('Islet')]
    statscols=['test','comparison','p_value_previous','p_value_corrected','p_adjusted_previous','p_adjusted_corrected']
    omnibus=p[p.test.isin(['Welch ANOVA','Kruskal–Wallis'])][statscols].copy()
    for i,r in omnibus.iterrows():
        k='ordinary' if r.test=='Welch ANOVA' else 'check'
        omnibus.loc[i,'ten_test_BH_previous']=ten.loc[h6,k+'_ten_BH_previous'].iloc[0]
        omnibus.loc[i,'ten_test_BH_corrected']=ten.loc[h6,k+'_ten_BH'].iloc[0]
    names={'test':'Test','comparison':'Comparison','p_value_previous':'Previous p','p_value_corrected':'Corrected p',
      'p_adjusted_previous':'Previous within-H6 BH p','p_adjusted_corrected':'Corrected within-H6 BH p',
      'ten_test_BH_previous':'Previous ten-test BH p','ten_test_BH_corrected':'Corrected ten-test BH p'}
    omnibus=omnibus.rename(columns=names)
    omnibus.to_csv(OUT/'statistics/H6_primary_change_summary.csv',index=False)
    t=p[p.comparison.eq('T1D versus zero')][statscols].rename(columns=names)
    pair=p[p.comparison.eq('Aab+ vs T1D')][statscols].rename(columns=names)
    groups=pd.read_csv(OUT/'data/group_eligibility_counts.csv')
    groups=groups[['donor_status','object_class','previous_eligible','corrected_eligible','newly_included']]
    groups.columns=['Disease','Physical class','Previous eligible','Corrected eligible','Added']
    counts=pd.read_csv(OUT/'data/donor_eligibility_counts.csv')
    tc=counts[counts.donor_status.eq('T1D') & counts.object_class.eq('Islet')][['case_id','previous_eligible','corrected_eligible']].copy()
    dm=pd.read_csv(MODELS/'statistics/donor_models_before_after.csv')
    dm=dm[dm.object_class.eq('Islet') & dm.endpoint.eq('immune_adjusted') & dm.donor_status_corrected.eq('T1D')]
    tc=tc.merge(dm[['case_id','n_objects_corrected','value_previous','value_corrected','reason_corrected']],on='case_id',validate='one_to_one')
    tc['Association model']=np.where(tc.value_corrected.notna(),'Fitted','Measured object only; one islet')
    tc=tc.rename(columns={'case_id':'Donor','previous_eligible':'Previous eligible islets','corrected_eligible':'Corrected eligible islets',
        'value_previous':'Previous coefficient','value_corrected':'Corrected coefficient'}).drop(columns=['n_objects_corrected','reason_corrected'])
    mean=pd.read_csv(MODELS/'statistics/group_means.csv')
    mean=mean[mean.object_class.eq('Islet') & mean.endpoint.eq('immune_adjusted') & mean.donor_status.eq('T1D')].iloc[0]
    all_manifest=MODELS/'figure_manifest_all.json'
    mainfig=json.loads((all_manifest if all_manifest.exists() else MODELS/'figure_manifest.json').read_text())
    figures=list(mainfig)
    supplemental=MODELS/'supplemental_figure_manifest.json'
    if supplemental.exists():figures+=json.loads(supplemental.read_text())
    # Extra diagnostic figures may be recorded separately by the model runner.
    for stem in ['h6_t1d_residuals','h6_islet_t1d_qq']:
        path=MODELS/'figures'/f'{stem}.png';leg=path.with_name(stem+'_legend.txt')
        if path.exists() and leg.exists() and str(path) not in {f['path'] for f in figures}:
            figures.append({'title':'T1D model residuals' if stem=='h6_t1d_residuals' else 'T1D normal Q–Q plots','path':str(path),'legend':leg.read_text(),'main':False})
    assert len({f['path'] for f in figures})==len(figures)
    for f in figures:assert Path(f['path']).is_file() and f['legend'].strip()
    (OUT/'figure_manifest.json').write_text(json.dumps(figures,indent=2,ensure_ascii=False)+'\n')
    overview=ROOT/'output/h1_multipanel_20261105/dataset_overview/figures/dataset_overview.png'
    head=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
      '<title>Corrected endocrine adjacency analysis — 6 November 2026</title>',
      '<style>body{font:16px/1.55 system-ui,sans-serif;color:#192631;max-width:1250px;margin:2rem auto;padding:0 1.2rem}h1,h2,h3{line-height:1.25}img{width:100%;height:auto}figure{margin:2.5rem 0}figcaption{font-size:14px;line-height:1.55}table{width:100%;border-collapse:collapse;font-size:14px;margin:.8rem 0 1.8rem}td,th{padding:.55rem;text-align:left;border-bottom:1px solid #d5dee4;vertical-align:top}th{background:#edf2f6}tr:nth-child(even){background:#f8fafc}.scroll{overflow:auto}summary{cursor:pointer;font-weight:700;padding:.8rem 0}.note{border-left:4px solid #3778a8;background:#f2f7fb;padding:1rem}a{color:#176198}</style>',
      '<h1>Corrected endocrine-adjacency analysis</h1><p>6 November 2026. H6 rerun with the accepted 20-donor data, after removing unused 100-µm acquisition support and allowing a negligible 20-µm geometric shortfall. Physical islets and endocrine clusters remain separate. No biological interpretation or conditional branch assignment is made.</p>',
      '<h2>Dataset overview</h2>',figure({'title':'Complete 20-donor dataset','path':str(overview),'legend':overview.with_name('dataset_overview_legend.txt').read_text()}),
      '<h2>Eligibility corrections and cohort</h2><p>The 100-µm criterion is removed from H6. At 20 µm, a neighborhood may have at most one source-image pixel area outside the acquisition rectangle: 0.3774² = 0.14243076 µm². This same rule is applied to every donor and both physical classes. Existing core-edge flags and graph cell-count requirements are retained. No cell identities, geometries, counts, areas, adjacency values, or saved spatial-reference calculations are regenerated.</p>',
      table(groups),'<p>All 766 previous eligible objects remain; 51 enter, giving 817 total. Fifty enter through removal of 100-µm support. The 20-µm allowance adds only <strong>6563_Islet_49</strong>, whose missing area is 0.062591 µm² (0.000158%). T1D has no eligible endocrine-cluster graphs.</p>',
      '<h2>T1D inclusion and donor coefficients</h2>',table(tc[['Donor','Previous eligible islets','Corrected eligible islets','Association model']]),
      table(tc.loc[tc['Corrected coefficient'].notna(),['Donor','Previous coefficient','Corrected coefficient']]),
      '<p>The 38 eligible T1D islets come from six donors. The existing within-donor model is estimable for 37 islets across five donors. Donor 6563 contributes its actual measurement to the raw-data plot and donor mean-adjacency summaries; one object cannot estimate its adjusted association. The two four-islet donors remain unchanged.</p>',
      '<h2>Primary disease comparisons: previous versus corrected</h2>',table(omnibus),
      '<p>Welch ANOVA compares mean donor coefficients. Kruskal–Wallis compares their rank distributions. Their correction families remain separate. Within-H6 omnibus correction reserves two physical-class comparisons; the ten-test correction contains the same ten primary hypotheses as the preceding report, with only H6’s raw p value replaced.</p>',
      '<h3>Aab+ versus T1D</h3>',table(pair),
      '<p>The pairwise correction reserves six comparisons across physical classes. The pairwise rank result crosses its adjusted 0.05 threshold; the corresponding Welch comparison and ten-hypothesis omnibus result remain above 0.05. These comparisons assess different statistical targets and are all retained.</p>',
      '<h3>T1D association versus zero</h3>',table(t),
      f'<p>The corrected mean donor coefficient is {mean["mean"]:.6g}, with 95% t confidence interval {mean["lower"]:.6g} to {mean["upper"]:.6g}, in β cells/mm² per percentage-point excess adjacency. The previous mean was −308.171263. Only donor 6520’s T1D coefficient changes. The signed-rank raw p value remains 0.0625; adjusted p values also reflect updates elsewhere in the prespecified family.</p>',
      '<h2>Measured data and revised figures</h2>']
    preferred=['h6_t1d_observed_objects.png','h6_islet_primary.png']
    ordered=sorted(figures,key=lambda f:preferred.index(Path(f['path']).name) if Path(f['path']).name in preferred else 2)
    for f in ordered:
        if f.get('main',True):head.append(figure(f))
    extras=[f for f in ordered if not f.get('main',True)]
    if extras:head+=['<details><summary>Companion analyses and diagnostic figures</summary>',*[figure(f) for f in extras],'</details>']
    ranges=pd.read_csv(MODELS/'statistics/primary_omission_ranges.csv')
    head+=['<h2>Residual and influence checks</h2><p>Ordinary and HC3 coefficient intervals, residual plots, Cook’s distance, leverage, every-object coefficient deletion and every-donor omission were repeated for the corrected cohort. These diagnostics do not remove observations from the primary analyses.</p>',
      table(ranges[['test','comparison','minimum_p','maximum_p','minimum_BH','maximum_BH']]),
      '<p>After omitting each donor in turn, the primary T1D mean-association and signed-rank tests remain above 0.05. The disease rank comparison’s within-H6 adjusted p ranges across 0.05. The four-islet fits retain their previous uncertainty and influence limitations. No equivalence margin was specified, so nonsignificance does not activate the original “meaningful effect excluded” branch.</p>',
      '<details><summary>Every calculated comparison, before and after</summary>']
    alltests=pd.read_csv(MODELS/'statistics/all_comparisons_before_after.csv')
    head+=[table(alltests[['object_class','endpoint',*statscols]].rename(columns=names)),'</details>',
      '<h3>Comparisons crossing the within-H6 adjusted 0.05 threshold</h3>',
      table(alltests.loc[alltests.p_adjusted_previous.notna() & alltests.p_adjusted_corrected.notna() &
        alltests.p_adjusted_previous.lt(.05).ne(alltests.p_adjusted_corrected.lt(.05)),
        ['object_class','endpoint',*statscols]].rename(columns=names)),
      '<p>These are the three threshold crossings among the 90 calculated comparisons. None is a T1D-only test. The ordinary one-sample and rank-based tests remain separately reported.</p>',
      '<details><summary>All ten primary-comparison adjustments</summary>',
      table(ten[['hypothesis','object_class','ordinary_p','ordinary_ten_BH_previous','ordinary_ten_BH','check_p','check_ten_BH_previous','check_ten_BH']]),'</details>',
      '<h2>Methods, records and verification</h2><p>Adjacency is the saved observed β–α/δ contact fraction minus its fixed-composition spatial-reference mean, expressed in percentage points. The primary donor regression remains β-cell density ~ excess adjacency + log1p(core+peri immune count). Existing unadjusted, α/δ-specific and matched-composition/size companions are rerun. Matched-stratum interior cutpoints remain fixed and the prior assignments reproduce before adding new objects. All saved source measurements remain unchanged. No Prism exports were created.</p><ul>']
    links={'analysis_specification_before_fit.json':'Approved corrections and analysis specification',
      'data/newly_included_objects.csv':'All 51 newly included objects',
      'models/statistics/tests.csv':'All corrected statistics',
      'models/statistics/all_comparisons_before_after.csv':'All before/after comparisons',
      'models/statistics/donor_models_before_after.csv':'Every donor-model change and fitting status',
      'statistics/ten_primary_method_comparison_updated.csv':'Updated ten-comparison correction family',
      'models/methods.txt':'Complete model methods',
      'audit/cohort_validation.json':'Cohort preservation checks',
      'models/validation.json':'Model and influence validation',
      'audit/independent_cohort/root_cohort_exact_comparison.json':'Independent eligibility and source-value checks',
      'audit/independent_statistics/independent_review.json':'Independent OLS, HC3, R statistics and influence verification'}
    for path,label in links.items():
        assert (OUT/path).is_file()
        head.append(f'<li><a href="{path}">{label}</a></li>')
    head+=['</ul><p>Earlier results remain preserved in the <a href="../residual_influence_20261106/index.html">preceding H1–H10 report</a>. H1–H5 and H7–H10 were not refitted; their raw p values are unchanged.</p></html>']
    (OUT/'index.html').write_text('\n'.join(head))
    validation={'status':'pending_final_review','figures':len(figures),'main_figures':sum(f.get('main',True) for f in figures),
      'supplemental_figures':sum(not f.get('main',True) for f in figures),'dataset_overview_first':True,
      'H6_only_raw_p_values_changed_in_ten_family':True,'Prism_exports':0,'pipeline_rebuilt':False,
      'H6_ordinary_ten_BH':float(ten.loc[h6,'ordinary_ten_BH'].iloc[0]),'H6_rank_ten_BH':float(ten.loc[h6,'check_ten_BH'].iloc[0])}
    (OUT/'package_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
