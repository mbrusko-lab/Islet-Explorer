"""Assemble the eligibility audit and verified reruns; does not fit any model."""
from pathlib import Path
import os, json, html, re
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/hypotheses_filter_corrected_20261106'

def rel(p): return os.path.relpath(Path(p),OUT)
def read(p): return pd.read_csv(OUT/p)
def fmt(x):
    if pd.isna(x):return '—'
    return f'{x:.6g}' if isinstance(x,(float,np.floating)) else str(x)
def table(d):return '<div class="scroll">'+d.map(fmt).to_html(index=False,border=0)+'</div>'
def fig(f):
    return '<figure><h3>'+html.escape(f['title'])+'</h3><a href="'+rel(f['path'])+'"><img loading="lazy" src="'+rel(f['path'])+'" alt="'+html.escape(f['title'])+'"></a><figcaption>'+html.escape(f['legend'])+'</figcaption></figure>'
def one(d,**keys):
    for k,v in keys.items():d=d[d[k].eq(v)]
    assert len(d)==1,(keys,len(d))
    return d.iloc[0]

def primary():
    old=pd.read_csv(ROOT/'output/h6_edge_corrected_20261106/statistics/ten_primary_method_comparison_updated.csv')
    old=old.drop(columns=[x for x in old if x.endswith('_previous') or x in ['estimate','lower','upper']])
    now=old.copy()
    h1=read('h1_h5/h1/diagnostics/statistics/h1_tests.csv')
    h234=read('h2_h4/primary_comparisons.csv')
    h5=read('h1_h5/h5/statistics/calculated_tests.csv')
    h7=read('h7_h8/statistics/tests.csv')
    h910=read('h9_h10/statistics/primary_comparisons.csv')
    hc3=read('h9_h10/statistics/ordinary_and_HC3_comparisons.csv')
    for h in ['H1','H2','H3','H4','H5','H7','H9','H10']:
        i=now.index[now.hypothesis.eq(h)][0]
        for method in ['ordinary','check']:
            test='Welch ANOVA' if method=='ordinary' else 'Kruskal-Wallis'
            if h=='H1':r=one(h1,object_class='Islet',variant='field_adjusted',test=test)
            elif h in ['H2','H3','H4']:r=one(h234,hypothesis=h,object_class='Islet',test=test)
            elif h=='H5':r=one(h5,object_class='Islet',endpoint='beta_presence_percent',test=test)
            elif h=='H7':r=one(h7,object_class='Islet',endpoint='primary',test=test.replace('-','–') if method=='check' else test)
            else:
                src=h910 if method=='ordinary' else hc3
                r=one(src,hypothesis=h,object_class='Islet' if h=='H9' else 'Donor',analysis='primary_ANCOVA' if h=='H9' else 'clinical')
            now.loc[i,method+'_p']=r.p_value
            now.loc[i,method+'_q']=r['p_bh_family' if h=='H5' else 'p_adjusted']
            now.loc[i,'n_donors']=r.n_donors
            if method=='check':now.loc[i,'correction_family']=r.get('adjustment_family',f'{h}; original within-hypothesis family')
    for method in ['ordinary','check']:
        now[method+'_ten_BH']=multipletests(now[method+'_p'],method='fdr_bh')[1]
    assert np.allclose(now.loc[now.hypothesis.isin(['H1','H5','H6','H8']),'ordinary_p'],old.loc[old.hypothesis.isin(['H1','H5','H6','H8']),'ordinary_p'],atol=1e-12)
    now.to_csv(OUT/'statistics/ten_primary_method_comparison.csv',index=False)
    keep=['hypothesis','object_class','ordinary_test','check_test','ordinary_p','ordinary_q','ordinary_ten_BH','check_p','check_q','check_ten_BH']
    joined=old[keep].merge(now[keep],on=['hypothesis','object_class','ordinary_test','check_test'],suffixes=('_previous','_corrected'),validate='one_to_one')
    joined.to_csv(OUT/'statistics/ten_primary_before_after.csv',index=False)
    return joined

def changes():
    specs=[('H1','h1_h5/h1/statistics/before_after.csv','p_adjusted_previous','p_adjusted_corrected'),
      ('H1','h1_h5/beta_absent/statistics/before_after.csv','p_for_figure','p_adjusted'),
      ('','h2_h4/statistics/comparisons_before_after.csv','p_adjusted_previous','p_adjusted_corrected'),
      ('','h2_h4/statistics/measurement_tests_before_after.csv','p_adjusted_previous','p_adjusted_corrected'),
      ('H5','h1_h5/h5/statistics/before_after.csv','p_bh_family_previous','p_bh_family_corrected'),
      ('H7','h7_h8/statistics/all_comparisons_before_after.csv','p_adjusted_previous','p_adjusted_corrected'),
      ('','h9_h10/statistics/tests_before_after.csv','p_adjusted_previous','p_adjusted_corrected'),
      ('','h9_h10/statistics/HC3_tests_before_after.csv','p_adjusted_previous','p_adjusted_corrected')]
    parts=[]
    for hyp,path,q1,q2 in specs:
        d=read(path)
        d=d[d.p_value_corrected.notna()].copy()
        if 'hypothesis' not in d:d['hypothesis']=hyp
        if 'comparison' not in d:d['comparison']=d.comparison_key
        if 'test' not in d:d['test']=d.method
        if 'object_class' not in d:d['object_class']='Islet'
        d['variant']=d.get('variant',d.get('analysis',''))
        d['endpoint']=d.get('endpoint','')
        d['subtype_id']=d.get('subtype_id','')
        d['population']=d.get('population','')
        d['adjusted_p_previous']=d[q1];d['adjusted_p_corrected']=d[q2]
        d['source_table']=path
        parts.append(d[['hypothesis','object_class','variant','endpoint','subtype_id','population','test','comparison','p_value_previous','p_value_corrected','adjusted_p_previous','adjusted_p_corrected','source_table']])
    all_=pd.concat(parts,ignore_index=True)
    all_['newly_calculable']=all_.p_value_previous.isna()&all_.p_value_corrected.notna()
    all_['adjusted_threshold_crossing']=all_.adjusted_p_previous.notna()&all_.adjusted_p_corrected.notna()&all_.adjusted_p_previous.lt(.05).ne(all_.adjusted_p_corrected.lt(.05))
    all_.to_csv(OUT/'statistics/all_comparisons_before_after.csv',index=False)
    cross=all_[all_.adjusted_threshold_crossing].copy()
    cross.to_csv(OUT/'statistics/adjusted_threshold_crossings.csv',index=False)
    return all_,cross

def t1d():
    a=read('h1_h5/h1/statistics/before_after.csv');a=a[a.object_class.eq('Islet')&a.variant.eq('field_adjusted')&a.comparison.eq('T1D versus zero')]
    b=read('h2_h4/statistics/comparisons_before_after.csv');b=b[b.object_class.eq('Islet')&b.variant.eq('primary')&b.comparison.eq('T1D versus zero')&b.population.eq('All fitted donors')]
    c=read('h7_h8/statistics/primary_before_after.csv');c=c[c.object_class.eq('Islet')&c.comparison.eq('T1D versus zero')]
    cols=['hypothesis','test','comparison','n_donors_corrected','estimate_previous','estimate_corrected','lower_corrected','upper_corrected','p_value_previous','p_value_corrected','p_adjusted_previous','p_adjusted_corrected']
    out=pd.concat([x[cols] for x in [a,b,c]],ignore_index=True)
    out.to_csv(OUT/'statistics/T1D_primary_associations_before_after.csv',index=False)
    return out

def filters():
    rows=[
      ('All local endpoints','Negligible acquisition shortfall','Allow ≤1 source-image pixel area (0.14243076 µm²) outside an expanded acquisition boundary, uniformly across donors/classes.','Core-truncation flags remain unchanged; no cell/geometry retyping.'),
      ('H1 adjusted association','20–100 µm field','Retain the field support actually used; replace arbitrary ≥1000 µm² with positive measured area (no additional objects from the area change).','β-positive primary unchanged. All-β-status companion adds two β-absent islets.'),
      ('H1 β-absent core density','Inherited 100-µm and immune-exposure gates','Use core-complete islets, including zero immune counts.','397 β-absent islets; individual subtype counts come from current accepted app measurements.'),
      ('H1 β-absent core fraction','Inherited 100-µm field gate','Use complete core+20 µm with nonzero subtype count in core+peri.','Zero/zero fractions remain undefined; no artificial zeros.'),
      ('H2 matrix–immune association','Unused 100-µm field and field-area/density gates','Remove; retain core+20 µm and actual measured variables.','Retain immune exposure because the approved H2 target is immune-exposed objects.'),
      ('H3 vessel-adjacent contrast','Unused peri, 100-µm field and local immune-exposure gates','Use core completeness and positive measured near-vessel/reference compartment areas.','Zero immune counts are valid. A genuine absence of either compartment remains ineligible.'),
      ('H3 lymphatic measurements','Paired-table membership','Include saved core+peri measurements with valid support, including five zero-count clusters.','No vessel-crossing requirement for this separate measurement.'),
      ('H4 LGALS3 source association','Unused 100-µm field gate','Remove; retain core+20 µm and an actual positive source denominator.','Zero/zero source fractions remain undefined.'),
      ('H5 core quantities','Paired core–peri table membership','Restore five core-complete clusters from saved accepted core counts.','Islet quantities unchanged. Five unembedded clusters do not receive invented app states.'),
      ('H5 app-state occupancy','20-µm numerical edge loss','Apply the common one-pixel allowance to saved state membership.','Keep actual embedding availability; pseudotime/clusters are not refitted.'),
      ('H6 adjacency','Already corrected in preceding report','Carry forward the completed removal of 100-µm support and the uniform 20-µm allowance.','No further H6 change in this report.'),
      ('H7 neurovascular proximity','20-µm numerical edge loss and paired-table membership','Apply allowance; retain actual nerve-area denominator for proximity. Restore measurable zero abundance from five unpaired clusters.','Saved image/structure measurements unchanged; no zero-imputed proximity.'),
      ('H8 small-cluster fields','All edge/target/zero-tile gates audited','No unnecessary restriction found; unchanged. Every zero-target tile retained.','Five-µm valid-tissue inset defines the existing measurement area; no 20/100/250-µm gate.'),
      ('H9 disease coefficient','Inherited H2 cohort','Propagate corrected H2 donor coefficients.','Field-adjusted/common-object sensitivities retain the outer field they actually use; apply pixel tolerance there.'),
      ('H10 clinical prediction','Inherited H2 score cohort','Reaggregate the fixed spatial-score inputs from corrected eligible objects; refit score-augmented models/predictions.','Clinical/censoring data and baseline models unchanged; score formula remains fixed.')]
    d=pd.DataFrame(rows,columns=['Analysis','Audited restriction','Correction or retained requirement','Scope'])
    d.to_csv(OUT/'audit/filter_decisions_summary.csv',index=False)
    return d

def inclusion_counts():
    d=read('h2_h4/statistics/cohort_counts_before_after.csv')
    d=d[d.hypothesis.eq('H2')|(d.hypothesis.eq('H3')&d.width_um.eq(10))|(d.hypothesis.eq('H4')&d.variant.eq('primary'))]
    d=d.pivot(index=['hypothesis','object_class','case_id','donor_status'],columns='version',values='n_objects').reset_index().rename(columns={'Previous':'previous','Corrected':'corrected'})
    h7=read('h7_h8/data/h7_donor_membership_before_after.csv');h7=h7[h7.endpoint.eq('primary')].copy();h7['hypothesis']='H7'
    d=pd.concat([d,h7[d.columns]],ignore_index=True)
    d['change']=d.corrected-d.previous
    d.to_csv(OUT/'statistics/affected_primary_object_counts_by_donor.csv',index=False)
    sums=d.groupby(['hypothesis','object_class'],sort=False)[['previous','corrected','change']].sum().reset_index()
    sums.to_csv(OUT/'statistics/affected_primary_object_counts.csv',index=False)
    return sums,d[d.donor_status.eq('T1D')&d.object_class.eq('Islet')]

def manifests():
    out=[]
    for block in ['h1_h5','h2_h4','h7_h8','h9_h10']:
        p=OUT/block/'figure_manifest.json'
        if block=='h7_h8':p=OUT/block/'figure_manifest_all.json'
        for f in json.loads(p.read_text()):
            if 'main' not in f:f['main']=Path(f['path']).stem.endswith('_primary')
            if block=='h1_h5' and Path(f['path']).stem=='islets_occupancy':f['main']=True
            f['status']='Rerun or unchanged measurement shown in corrected analysis'
            if f.get('hypothesis')=='H8':
                f['main']=Path(f['path']).stem in ['h8_paired_immune_fields','h8_immune_field_difference']
                f['status']='Audited and unchanged'
            out.append(f)
        extra=OUT/block/'supplemental_figure_manifest.json'
        if extra.exists():
            out.extend([dict(f,main=False) for f in json.loads(extra.read_text()) if f['path'] not in {x['path'] for x in out}])
    for f in json.loads((ROOT/'output/h6_edge_corrected_20261106/figure_manifest.json').read_text()):
        f['hypothesis']='H6';f['status']='Previously corrected; unchanged in this audit';out.append(f)
    for f in json.loads((ROOT/'output/revised_hypotheses_20261106/h6_h8/figure_manifest.json').read_text()):
        if f['hypothesis']=='H8' and f['path'] not in {x['path'] for x in out}:
            f['main']=Path(f['path']).stem in ['h8_paired_immune_fields','h8_immune_field_difference'];f['status']='Audited and unchanged';out.append(f)
    assert len(set(f['path'] for f in out))==len(out)
    for f in out:assert Path(f['path']).exists() and f['legend'].strip(),f
    (OUT/'figure_manifest.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    return out

def main():
    for p in ['statistics','audit']:(OUT/p).mkdir(exist_ok=True)
    ten=primary();all_,cross=changes();tt=t1d();ff=filters();figures=manifests();counts,tcounts=inclusion_counts()
    overview=ROOT/'output/h1_multipanel_20261105/dataset_overview/figures/dataset_overview.png'
    parts=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Hypothesis eligibility corrections — 6 November 2026</title>',
      '<style>body{font:16px/1.55 system-ui,sans-serif;color:#192631;max-width:1280px;margin:2rem auto;padding:0 1.2rem}h1,h2,h3{line-height:1.25}img{width:100%;height:auto}figure{margin:2.4rem 0}figcaption{font-size:14px;line-height:1.55}table{width:100%;border-collapse:collapse;font-size:14px;margin:1rem 0 2rem}td,th{padding:.55rem;text-align:left;border-bottom:1px solid #d5dee4;vertical-align:top}th{background:#edf2f6}tr:nth-child(even){background:#f8fafc}.scroll{overflow:auto}summary{cursor:pointer;font-weight:700;padding:.8rem 0}a{color:#176198}nav{display:flex;flex-wrap:wrap;gap:1rem}.note{background:#f2f7fb;padding:1rem}</style>',
      '<h1>Hypothesis eligibility corrections</h1><p>6 November 2026 · Accepted 20-donor component-v2 app data. This report audits H1–H5 and H7–H10, reruns affected analyses, and carries forward the already corrected H6. It presents measurements and statistical changes without biological interpretation or assignment of conditional hypothesis outcomes. The data pipeline was not rebuilt; no Prism exports were created.</p>',
      '<nav>'+''.join(f'<a href="#H{i}">H{i}</a>' for i in range(1,11))+'</nav>',
      '<h2>Dataset overview</h2>',fig({'title':'Complete 20-donor dataset','path':str(overview),'legend':overview.with_name('dataset_overview_legend.txt').read_text()}),
      '<h2>Which restrictions changed</h2>',table(ff),
      '<p>The common allowance is at most one source-image pixel area, not a 20-µm edge margin. It restores 14 previously excluded paired islet/cluster objects at 20 µm (one islet and 13 clusters), two islets at 100 µm, and one islet at 250 µm. Eligibility still depends on the compartments an endpoint actually uses. All genuinely truncated cores remain excluded. Saved counts and areas are preserved; three previously masked outer-field densities were recovered by dividing their saved counts by saved areas.</p>',
      '<h3>Included objects in affected primary analyses</h3>',table(counts),
      '<details><summary>T1D islet counts, by donor and affected hypothesis</summary>',table(tcounts[['hypothesis','case_id','previous','corrected','change']]),'</details>',
      '<h2>Primary comparisons before and after</h2><p>H1–H7 compare donor coefficients or donor summaries across ND, Aab+, and T1D; H8 compares donor field differences across those groups. H9 tests the Aab+–T1D adjusted disease coefficient; H10 tests addition of the fixed spatial score. The prespecified primary physical class is Islet except H8 (small endocrine clusters) and H10 (donors). Separate endocrine-cluster results are shown under each hypothesis.</p>']
    display=ten[['hypothesis','ordinary_test','ordinary_p_previous','ordinary_p_corrected','ordinary_ten_BH_corrected','check_test','check_p_previous','check_p_corrected','check_ten_BH_corrected']].copy()
    display.columns=['Hypothesis','Mean-based test','Previous p','Corrected p','Corrected ten-test BH p','Companion test','Previous companion p','Corrected companion p','Corrected companion ten-test BH p']
    parts+=[table(display),'<p>The ten-primary-comparison BH families are updated separately for the mean-based tests and their rank/HC3 companions. No primary comparison changes its adjusted 0.05 status. Within-hypothesis corrections remain the original planned families, including reserved slots for uncalculable comparisons; the families are not reduced to obtain smaller adjusted p values.</p>',
      '<h3>Comparisons crossing an adjusted 0.05 threshold</h3>',table(cross.drop(columns=['source_table','newly_calculable','adjusted_threshold_crossing'])),
      '<p>These crossings concern companion comparisons, not a replacement primary endpoint. Newly calculable comparisons are listed separately in the complete results, with no invented previous p value.</p>',
      '<h3>T1D primary islet associations</h3><p>One-sample t-tests and signed-rank tests compare T1D donor coefficients with zero. They are distinct from the disease comparisons above.</p>',table(tt),
      '<p>H5 is a disease comparison of measured composition/β-cell presence, not a T1D slope test. H9 compares Aab+ with T1D. H10 has too few uncensored T1D outcomes for a separate fitted T1D clinical model; all six T1D measurements/predictions remain explicitly shown below. The unchanged H6 and H8 statistics remain in their figure legends and linked audit reports.</p>']
    notes={
      'H1':'The β-positive primary and subtype regressions keep the same objects and numerical measurements. The all-β-status adjusted companion gains two β-absent islets. β-absent core density now includes all 397 core-complete islets, versus 353 previously; the core fraction uses the 20-µm neighborhood it actually needs. Zero immune counts are included in density. Unchanged β-positive subtype figures remain available in the linked prior report.',
      'H2':'The unused 100-µm acquisition/outer-field requirements are removed. The approved immune-exposed target, actual core/peri areas, and measured ColIV coverage remain. The corrected donor coefficients also feed H9 and H10.',
      'H3':'Vessel-adjacent contrasts now use core support and their measured near/reference areas. They do not need an unrelated complete peri or 100-µm field. The 10-µm contrast remains primary; 5- and 20-µm contrasts remain companions. Lymphatic measurements are reported separately.',
      'H4':'The unused 100-µm acquisition requirement is removed. Core+20-µm support and a positive LGALS3 source denominator remain required. The recovered 6563 islet contains β cells, so that donor is no longer a constant-zero response in these corrected models.',
      'H5':'Five core-complete clusters omitted by paired-table membership are restored to core quantity/composition summaries. Islet quantity results are unchanged and are not repeated as an additional generic β-cell figure. Saved app-state occupancy uses corrected 20-µm support without refitting the embedding.',
      'H6':'The preceding H6 correction is carried forward unchanged. It already removed the unnecessary 100-µm requirement and restored 6563_Islet_49 using the same pixel-area allowance. The six T1D donors supply 38 eligible islets; five donors with 37 islets have estimable donor regressions, while the remaining one-islet donor is shown as measured data.',
      'H7':'The common 20-µm allowance restores measured objects. Proximity requires actual nonzero nerve area; zero nerve/vessel abundance is a valid measurement and is retained in abundance panels. The saved image and geometry proximity definitions remain separate.',
      'H8':'No eligible-object, tile, or measured-area change was needed. All zero-target tiles are retained, and every saved paired-field difference was independently reproduced. The plots below are unchanged, audited results.',
      'H9':'Corrected H2 donor coefficients are used in the disease comparison adjusted for tissue β-cell quantity. The common-object/field and restricted-range companions keep the actual support and range requirements of their own questions.',
      'H10':'The fixed spatial score is reaggregated from the corrected local cohort. Ordinary, HC3, censored, and donor-held-out calculations are rerun as previously specified. Clinical measurements, censoring flags, and baseline predictions are unchanged.'}
    for h in [f'H{i}' for i in range(1,11)]:
        parts+=[f'<h2 id="{h}">{h}</h2><p>'+notes[h]+'</p>']
        chosen=[f for f in figures if f.get('hypothesis')==h or (h=='H9' and f.get('hypothesis')=='H9/H10')]
        parts.extend(fig(f) for f in chosen if f.get('main',True))
        extras=[f for f in chosen if not f.get('main',True)]
        if extras:parts+=['<details><summary>Companion plots and residual/influence checks</summary>',*[fig(f) for f in extras],'</details>']
        if h=='H10':parts+=['<details><summary>Held-out prediction errors before and after</summary>',table(read('h9_h10/statistics/h10_prediction_error_before_after.csv')),'</details>']
    parts+=['<h2>Statistics and verification records</h2><p>Independent numerical checks, including R checks, reproduce the recalculated mean/rank tests, HC3 comparisons, and censored/held-out results. Influential observations were checked against saved source measurements rather than removed solely because they were influential. Confidence intervals and donor/object omission checks are retained. Nonsignificance alone does not select the original “meaningful effect excluded” branch; no such branch is assigned here.</p><ul>']
    links={
      'statistics/all_comparisons_before_after.csv':'Complete matched before/after statistics and newly calculable comparisons',
      'statistics/ten_primary_before_after.csv':'All ten primary tests and both correction families',
      'statistics/T1D_primary_associations_before_after.csv':'T1D primary association statistics before and after',
      'audit/filter_decisions_summary.csv':'Filter audit, by endpoint',
      'audit/all_negligible_support_corrections.csv':'Every negligible support correction',
      'h1_h5/beta_absent/data/measurement_object_membership.csv':'β-absent endpoint-specific object membership',
      'h1_h5/h5/audit/recovered_unpaired_core_counts.csv':'Five restored core-count records',
      'h2_h4/statistics/cohort_counts_before_after.csv':'H2–H4 donor/class inclusion counts before and after',
      'h2_h4/audit/removed_measurement_endpoints.csv':'Retired unused outer-field display endpoints (original BH slots retained)',
      'h2_h4/audit/nonpaired_local_measurements_audit.csv':'Five unpaired clusters: measured areas and cells',
      'h7_h8/audit/h7_object_membership_all_variants.csv':'H7 membership for every definition',
      'h7_h8/audit/h8_tiles_and_target_counts.csv':'H8 retained zero tiles and target counts',
      'h9_h10/statistics/h10_all_six_T1D_before_after.csv':'All six T1D clinical records and prediction changes',
      '../h6_edge_corrected_20261106/index.html':'Previously completed H6 correction',
      '../residual_influence_20261106/index.html':'Previous complete analyses and unchanged subtype plots'}
    for p,label in links.items():
        assert (OUT/p).is_file(),p
        parts.append(f'<li><a href="{p}">{label}</a></li>')
    parts+=['</ul><details><summary>All calculated before/after comparisons</summary>',table(all_),'</details></html>']
    (OUT/'index.html').write_text('\n'.join(parts))
    missing=[]
    for target in re.findall(r'(?:href|src)="([^"]+)"','\n'.join(parts)):
        if not target.startswith('#') and not (OUT/target).exists():missing.append(target)
    assert not missing,missing
    val={'status':'awaiting_final_review','figures':len(figures),'main_figures':sum(f.get('main',True) for f in figures),'all_figures_have_legends':True,'all_links_resolve':True,'dataset_overview_first':True,'matched_adjusted_threshold_crossings':len(cross),'newly_calculable_tests':int(all_.newly_calculable.sum()),'pipeline_rebuilt':False,'Prism_exports':0}
    (OUT/'package_validation.json').write_text(json.dumps(val,indent=2)+'\n');print(json.dumps(val,indent=2))

if __name__=='__main__':main()
