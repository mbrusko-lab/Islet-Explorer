"""H1/H5 eligibility corrections using existing counts, states and saved geometry."""
from pathlib import Path
import os,json,hashlib,subprocess,sys
os.environ.setdefault('MPLCONFIGDIR','/tmp/islet_filter_mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import revised_h1_20261106 as h1
from macrophage_subtype_measurements import current_subtypes
from h1_immune_subtype_inputs_20261105 import mappings as source_subtype_mapping
import residual_h1_h5_20261106 as residual
import remaining_h5_20261105 as h5
from residual_influence_common_20261106 import donor_tests,planned_bh

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/hypotheses_filter_corrected_20261106/h1_h5'
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
OLD=ROOT/'output/app_hypotheses_20261104'
GROUPS=['ND','Aab+','T1D'];COLORS=dict(zip(GROUPS,['#3778a8','#c26736','#34854f']))
MANIFEST=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})

def save(fig,stem,title,legend,hyp,main=True):
    p=OUT/'figures'/f'{stem}.png';fig.suptitle(title,fontsize=15)
    fig.savefig(p,dpi=180,bbox_inches='tight',facecolor='white');fig.savefig(p.with_suffix('.svg'),bbox_inches='tight');plt.close(fig)
    p.with_name(stem+'_legend.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis=hyp,path=str(p),svg=str(p.with_suffix('.svg')),title=title,legend=legend,main=main))

def panel(ax,v,t,title,unit):
    pairs=t[t.test.eq('Welch t-test')]
    allowed=set(pairs.group_1.dropna())|set(pairs.group_2.dropna())
    groups=[g for g in GROUPS if g in allowed]
    if not groups:ax.set_visible(False);return False
    extent=[0.]
    for i,g in enumerate(groups):
        y=v[v.donor_status.eq(g)].sort_values('case_id').value.to_numpy()
        mean=y.mean();ci=stats.t.ppf(.975,len(y)-1)*stats.sem(y)
        ax.scatter(i+np.linspace(-.13,.13,len(y)),y,c=COLORS[g],s=26,zorder=3)
        ax.errorbar(i+.20,mean,yerr=ci,fmt='_',ms=13,color='#222',capsize=3)
        extent.extend([*y,mean-ci,mean+ci])
    low,high=min(extent),max(extent);span=max(high-low,1e-3);cursor=high+.08*span
    for r in pairs.itertuples():
        if r.p_adjusted<.05:
            a,b=groups.index(r.group_1),groups.index(r.group_2)
            ax.plot([a,a,b,b],[cursor,cursor+.025*span,cursor+.025*span,cursor],c='#222',lw=.8)
            star='***' if r.p_adjusted<.001 else '**' if r.p_adjusted<.01 else '*'
            ax.text((a+b)/2,cursor+.025*span,star,ha='center',va='bottom');cursor+=.18*span
    ax.set(xticks=range(len(groups)),xticklabels=groups,title=title,ylabel=unit,ylim=(low-.08*span,cursor+.1*span),xlim=(-.4,len(groups)-.4))
    return True

def legend_stats(t):
    return ' '.join(f'{r.test}, {r.comparison}: p={r.p_value:.6g}, BH p={r.p_adjusted:.6g}.' for r in t.itertuples())

def compare(v,keys,adjuster):
    rows=[]
    for key,z in v.groupby(keys,dropna=False,sort=False):
        key=(key,) if not isinstance(key,tuple) else key
        t=donor_tests(z,dict(zip(keys,key)))
        if not len(t):continue
        t=t[t.kind.ne('within')].copy()
        # Preserve the established exclusion of tests comparing wholly constant identical values.
        keep=[]
        for r in t.itertuples():
            groups=GROUPS if r.kind=='omnibus' else [r.group_1,r.group_2]
            keep.append(np.ptp(z[z.donor_status.isin(groups)].value.to_numpy())>0)
        rows.append(t.loc[keep])
    return adjuster(pd.concat(rows,ignore_index=True))

def audit_h1_regressions(d):
    dest=OUT/'h1';h1.OUT=dest
    for p in ['data','statistics','figures','audit']:(dest/p).mkdir(parents=True,exist_ok=True)
    use=d.core_complete & d.neighborhood_complete_20_corrected & d.neighborhood_complete_100_corrected & d.n_immune_nearby.gt(0) & d.core_area_um2.gt(0) & d.peri_area_um2.gt(0) & d.field20_100_area_um2.gt(0) & np.isfinite(d.immune_density_field20_100_mm2)
    raw=d[use].copy()
    for name,val in [('log_area',np.log(raw.core_area_um2)),('log_area_ratio',np.log(raw.peri_area_um2/raw.core_area_um2)),('log_nearby',np.log1p(raw.n_immune_nearby)),('log_field',np.log1p(raw.immune_density_field20_100_mm2))]:raw[name]=val
    raw.to_parquet(dest/'data/broad_immune_objects.parquet',index=False)
    old=pd.read_parquet(ROOT/'output/revised_hypotheses_20261106/h1/data/broad_immune_objects.parquet');old.case_id=old.case_id.astype(str)
    assert set(old.islet_id).issubset(set(raw.islet_id))
    assert set(old.loc[old.n_beta_core.gt(0),'islet_id'])==set(raw.loc[raw.n_beta_core.gt(0),'islet_id'])
    # The eligibility check here compares broad-immune beta-positive objects.
    original_beta=old[old.n_beta_core.gt(0)].set_index('islet_id')
    new_beta=raw[raw.n_beta_core.gt(0)].set_index('islet_id')
    cols=['n_beta_core','beta_density_mm2','n_immune_core','n_immune_peri','n_immune_nearby','immune_localization_fraction','immune_density_field20_100_mm2']
    # The prior revised input passed through CSV; only float serialization differs.
    np.testing.assert_allclose(original_beta[cols].sort_index(),new_beta[cols].sort_index(),rtol=1e-12,atol=1e-10)
    rows=[];inputs=[]
    for cl in ['Islet','EndocrineCluster']:
        for var in ['field_adjusted','unadjusted','all_objects_field_adjusted']:
            q=raw[raw.object_class.eq(cl)].copy()
            if var!='all_objects_field_adjusted':q=q[q.n_beta_core.gt(0)]
            meta=dict(hypothesis='H1',object_class=cl,subtype_id='all_immune',subtype_scope='Broad immune',variant=var)
            rr,zz=h1.fit_group(q,var!='unadjusted',meta);rows+=rr;inputs+=zz
    co=pd.DataFrame(rows);co.to_csv(dest/'statistics/donor_coefficients.csv',index=False)
    pd.concat(inputs,ignore_index=True).to_parquet(dest/'data/model_inputs.parquet',index=False)
    rt=[];gm=[]
    for key,z in co[co.estimable].groupby(['hypothesis','object_class','subtype_id','subtype_scope','variant']):
        rr,mm=h1.compare(z,dict(zip(['hypothesis','object_class','subtype_id','subtype_scope','variant'],key)));rt+=rr;gm+=mm
    tt=h1.adjust(pd.DataFrame(rt));tt.to_csv(dest/'statistics/tests.csv',index=False)
    pd.DataFrame(gm).to_csv(dest/'statistics/group_means.csv',index=False)
    labels=pd.read_csv(ROOT/'output/revised_hypotheses_20261106/h1/data/subtype_mapping.csv')
    h1.MANIFEST=[];h1.figures(raw,co,tt,labels)
    # The linked historical report records the subtype taxonomy used for that run.
    MANIFEST.extend([dict(f,main='associations' in Path(f['path']).name) for f in h1.MANIFEST])
    residual.SRC=dest;residual.OUT=dest/'diagnostics';residual.MANIFEST=[]
    for sub in ['data','statistics','figures','audit']:(residual.OUT/sub).mkdir(parents=True,exist_ok=True)
    diag=residual.h1(True)
    for f in residual.MANIFEST:MANIFEST.append(dict(f,main=False))
    prior=pd.read_csv(ROOT/'output/residual_influence_20261106/h1_h5/statistics/h1_tests.csv')
    prior=prior[prior.subtype_id.eq('all_immune')]
    now=pd.read_csv(residual.OUT/'statistics/h1_tests.csv')
    keys=['hypothesis','object_class','subtype_id','variant','test','comparison']
    joined=prior.merge(now,on=keys,suffixes=('_previous','_corrected'),how='outer',validate='one_to_one')
    joined.to_csv(dest/'statistics/before_after.csv',index=False)
    primary=joined[joined.variant.eq('field_adjusted')]
    assert np.allclose(primary.p_value_previous,primary.p_value_corrected,atol=1e-12)
    added=raw[~raw.islet_id.isin(old.islet_id)]
    added.to_csv(dest/'audit/added_all_beta_objects.csv',index=False)
    return {'old_objects':len(old),'corrected_objects':len(raw),'added_objects':len(added),'primary_beta_positive_objects_unchanged':True,'diagnostics':diag}

def absence(d):
    dest=OUT/'beta_absent'
    for x in ['data','statistics','audit']:(dest/x).mkdir(parents=True,exist_ok=True)
    f=pd.read_csv(APP/'barlow_islet_features.csv',dtype={'case_id':str})
    labels=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']
    mapping,_=current_subtypes(pd.DataFrame(source_subtype_mapping(labels)))
    q=d[d.object_class.eq('Islet') & d.core_complete & d.n_beta_core.eq(0)].copy()
    q=q.merge(f[['islet_id']+[p+x for x in labels for p in ['n_core_','n_peri_']]],on='islet_id',validate='one_to_one')
    # All included counts are already in the app; sum reconciliation proves no ignored cell-edge subtraction.
    assert np.array_equal(q[[f'n_core_{x}' for x in labels]].sum(axis=1),q.n_immune_core)
    p=q[q.neighborhood_complete_20_corrected]
    assert np.array_equal(p[[f'n_peri_{x}' for x in labels]].sum(axis=1),p.n_immune_peri)
    vals=[];objects=[]
    for m in mapping.to_dict('records'):
        labs=json.loads(m['raw_labels']);a=q.copy()
        a['subtype_core']=a[[f'n_core_{x}' for x in labs]].sum(axis=1)
        a['subtype_peri']=a[[f'n_peri_{x}' for x in labs]].sum(axis=1)
        a['immune_density_core_mm2']=a.subtype_core*1e6/a.core_area_um2
        a['immune_localization_fraction']=a.subtype_core/(a.subtype_core+a.subtype_peri).replace(0,np.nan)
        meta={k:m[k] for k in ['subtype_id','subtype_label','subtype_family']}
        for ep in ['immune_density_core_mm2','immune_localization_fraction']:
            z=a if ep=='immune_density_core_mm2' else a[a.neighborhood_complete_20_corrected & (a.subtype_core+a.subtype_peri).gt(0)]
            z=z[np.isfinite(z[ep])].copy()
            for (case,group),b in z.groupby(['case_id','donor_status']):vals.append({**meta,'endpoint':ep,'case_id':case,'donor_status':group,'n_objects':len(b),'value':b[ep].mean(),'beta_subset':'beta_absent'})
            for row in z[['islet_id','case_id',ep]].to_dict('records'):objects.append({**meta,'endpoint':ep,**row})
    v=pd.DataFrame(vals);v.to_csv(dest/'data/donor_values.csv',index=False);pd.DataFrame(objects).to_csv(dest/'data/measurement_object_membership.csv',index=False)
    leaf_count=int(mapping.mutually_exclusive_leaf.sum())
    def adjust(t, planned_leaf_count=leaf_count):
        t['p_adjusted']=np.nan
        leaf=t.subtype_family.isin(['nonmacrophage','macrophage_profile'])
        for (ep,test),ix in t[leaf].groupby(['endpoint','test']).groups.items():
            n=planned_leaf_count*(3 if t.loc[ix,'kind'].iloc[0]=='pair' else 1);t.loc[ix,'p_adjusted']=planned_bh(t.loc[ix,'p_value'],n);t.loc[ix,'planned_slots']=n
        for key,ix in t[~leaf].groupby(['endpoint','test','subtype_id']).groups.items():
            n=3 if t.loc[ix,'kind'].iloc[0]=='pair' else 1;t.loc[ix,'p_adjusted']=planned_bh(t.loc[ix,'p_value'],n);t.loc[ix,'planned_slots']=n
        return t
    keys=['subtype_id','subtype_label','subtype_family','endpoint']
    t=compare(v,keys,adjust);t.to_csv(dest/'statistics/tests.csv',index=False)
    old=pd.read_csv(ROOT/'output/h1_immune_subtypes_simple_20261105/statistics/combined_tests.csv')
    old=old[old.endpoint.isin(['immune_density_core_mm2','immune_localization_fraction'])].copy()
    old['test']=old.test.replace({'Welch one-way ANOVA':'Welch ANOVA','Wilcoxon rank-sum':'Mann-Whitney U'})
    def norm(s):return s.str.replace(' versus ',' vs ',regex=False).str.replace(' minus ',' vs ',regex=False)
    old['comparison_key']=norm(old.comparison);t['comparison_key']=norm(t.comparison)
    before=old.merge(t,on=['subtype_id','endpoint','test','comparison_key'],suffixes=('_previous','_corrected'),how='outer',validate='one_to_one')
    before.to_csv(dest/'statistics/before_after.csv',index=False)
    # Reproduce prior mean comparisons with the same helpers before accepting the new inputs.
    ov=pd.read_csv(ROOT/'output/h1_immune_subtypes_simple_20261105/statistics/donor_values.csv');ov=ov[ov.endpoint.isin(['immune_density_core_mm2','immune_localization_fraction']) & ov.available].copy()
    historical_leaf_count=int(ov.loc[ov.subtype_family.isin(['nonmacrophage','macrophage_profile']), 'subtype_id'].nunique())
    ot=compare(ov,keys,lambda tests:adjust(tests,historical_leaf_count));ot['comparison_key']=norm(ot.comparison)
    check=old.merge(ot,on=['subtype_id','endpoint','test','comparison_key'],suffixes=('_source','_reproduced'),validate='one_to_one',how='outer',indicator=True)
    assert check._merge.eq('both').all(),check.loc[check._merge.ne('both'),['subtype_id','endpoint','test','comparison_key','_merge']]
    assert np.allclose(check.p_value_source,check.p_value_reproduced,atol=1e-10)
    assert np.allclose(check.p_for_figure,check.p_adjusted,atol=1e-10)
    check.to_csv(dest/'audit/previous_result_reproduction.csv',index=False)
    groups=[('reference',['all_immune','macrophage_all']),('nonmacrophage',mapping[mapping.subtype_family.eq('nonmacrophage')].subtype_id.tolist()),('macrophage',mapping[mapping.subtype_family.eq('macrophage_profile')].subtype_id.tolist())]
    names=mapping.set_index('subtype_id').subtype_label.to_dict()
    for family,sids in groups:
        for ep in ['immune_density_core_mm2','immune_localization_fraction']:
            chosen=[sid for sid in sids if len(t[t.subtype_id.eq(sid)&t.endpoint.eq(ep)&t.test.eq('Welch t-test')])]
            if not chosen:continue
            nc=min(3,len(chosen));nr=int(np.ceil(len(chosen)/nc));fig,axes=plt.subplots(nr,nc,figsize=(4.3*nc,3.7*nr),layout='constrained',squeeze=False)
            lines=[]
            for ax,sid in zip(axes.flat,chosen):
                a=v[v.subtype_id.eq(sid)&v.endpoint.eq(ep)].copy();tt=t[t.subtype_id.eq(sid)&t.endpoint.eq(ep)]
                if ep=='immune_localization_fraction':a.value*=100
                panel(ax,a,tt,names[sid],'Core immune cells/mm²' if ep=='immune_density_core_mm2' else 'Immune cells in core (%)\nof core + peri immune cells')
                lines.append(names[sid]+': '+legend_stats(tt))
            for ax in list(axes.flat)[len(chosen):]:ax.set_visible(False)
            title=('Core immune density' if ep=='immune_density_core_mm2' else 'Core immune fraction')+' in islets without β cells'
            legend=(f'Each point is a donor arithmetic mean; black marks are equal-donor means and 95% t confidence intervals. Core density includes every core-complete β-absent islet, including zero immune counts. Fraction requires a complete 20-µm neighborhood with the common one-pixel-area allowance and a nonzero count of that subtype in core+peri. Neither measurement requires a 100-µm field. Core fractions are displayed in percent; tests use their unchanged fractional values. Asterisks show pairwise Welch-test BH p<.05/.01/.001. The {leaf_count} mutually exclusive subtypes have {leaf_count} omnibus and {3*leaf_count} pairwise BH slots per endpoint/test. The broad and pooled-macrophage aggregates have separate three-pair families. Only calculable comparisons appear. '+' '.join(lines))
            save(fig,f'beta_absent_{family}_{ep}',title,legend,'H1',family=='reference')
    return {'core_beta_absent_islets':len(q),'previous_test_rows_reproduced':len(check),'new_tests':len(t),'max_prior_p_error':float(abs(check.p_value_source-check.p_value_reproduced).max())}

def endocrine(d):
    dest=OUT/'h5'
    for name in ['data','statistics','audit','figures']:(dest/name).mkdir(parents=True,exist_ok=True)
    census=pd.read_parquet(OLD/'h6_h8/data/h8_full_object_census.parquet')
    extras=census[census.object_class.isin(['Islet','EndocrineCluster']) & ~census.islet_id.isin(d.islet_id)].copy()
    assert len(extras)==5 and extras.core_complete.all()
    records=[]
    endo={'beta':'Beta cell','alpha':'Alpha cell','delta':'Delta cell','chga_hormone_negative':'CHGA+ hormone-negative'}
    for case,extra in extras.groupby('case_id'):
        case=str(case);cells=pd.read_parquet(APP/'cell_types'/f'{case}.parquet',columns=['object_id','phenotype'])
        edge=pd.read_parquet(OLD/'shared/edge/cells'/f'{case}.parquet',columns=['object_id','endocrine_object_id','edge_analysis_eligible'])
        cells=cells.merge(edge,on='object_id',validate='one_to_one');cells=cells[cells.edge_analysis_eligible]
        for r in extra.to_dict('records'):
            a=cells[cells.endocrine_object_id.eq(r['object_id'])];row={k:r.get(k,np.nan) for k in d.columns}
            row.update(case_id=case,core_complete=True,in_composition_embedding=False,eligible_plotted=False,n_cells_core=len(a),total_cells_core=len(a),n_endocrine_core=int(a.phenotype.isin(endo.values()).sum()))
            for key,lab in endo.items():
                n=int(a.phenotype.eq(lab).sum());row['n_'+key+'_core']=n;row[key+'_density_mm2']=n*1e6/r['core_area_um2'];row[key+'_endocrine_fraction']=n/row['n_endocrine_core'] if row['n_endocrine_core'] else np.nan
            row['beta_presence']=int(row['n_beta_core']>0)
            assert row['n_beta_core']==r['n_beta'] and row['n_endocrine_core']==r['n_endocrine'] and len(a)==r['measured_cells']
            records.append(row)
    full=pd.concat([d,pd.DataFrame(records)],ignore_index=True)
    full['eligible_plotted']=full.in_composition_embedding.eq(True)&full.core_complete&full.neighborhood_complete_20_corrected.eq(True)
    assert len(full)==4853 and full.islet_id.is_unique
    full.to_parquet(dest/'data/all_objects.parquet',index=False);pd.DataFrame(records).to_csv(dest/'audit/recovered_unpaired_core_counts.csv',index=False)
    # Existing R comparisons and plotting code run unchanged on the corrected analysis input.
    h5.OUT=dest;h5.SOURCE=dest/'data/all_objects.parquet';h5.MANIFEST=[]
    argv=sys.argv;sys.argv=[sys.argv[0]]
    try:h5.main()
    finally:sys.argv=argv
    # The unchanged plotting runner predates restoration of unpaired core objects.
    # Correct only its quantity/composition wording; saved embedding occupancy is still paired.
    for path in list(dest.rglob('*.txt'))+list(dest.rglob('*.json')):
        content=path.read_text()
        content=content.replace('core-complete paired objects','core-complete objects')
        content=content.replace('named endocrine count >0','total accepted endocrine count >0')
        path.write_text(content)
    for f in h5.MANIFEST:
        f['legend']=f['legend'].replace('core-complete paired objects','core-complete objects')
    for f in h5.MANIFEST:
        stem=Path(f['path']).stem
        if stem in ['islets_quantity','islets_composition']:continue
        MANIFEST.append(dict(f,main=stem=='clusters_quantity'))
    prior=pd.read_csv(ROOT/'output/remaining_hypotheses_20261105/h5/statistics/calculated_tests.csv')
    now=pd.read_csv(dest/'statistics/calculated_tests.csv')
    join=prior.merge(now,on=['object_class','endpoint','test','comparison'],suffixes=('_previous','_corrected'),how='outer',validate='one_to_one')
    join.to_csv(dest/'statistics/before_after.csv',index=False)
    core=join[join.object_class.eq('Islet')&~join.endpoint.str.startswith('cluster_')]
    assert np.allclose(core.p_value_previous,core.p_value_corrected,atol=1e-12)
    oldvals=pd.read_csv(ROOT/'output/remaining_hypotheses_20261105/h5/data/donor_values.csv',dtype={'case_id':str})
    newvals=pd.read_csv(dest/'data/donor_values.csv',dtype={'case_id':str})
    oldvals.merge(newvals,on=['object_class','endpoint','case_id'],suffixes=('_previous','_corrected'),how='outer',validate='one_to_one').to_csv(dest/'statistics/donor_values_before_after.csv',index=False)
    return {'source_paired_objects':len(d),'all_core_quantity_objects':len(full),'recovered_clusters':5,'tests':len(now),'islet_quantity_tests_unchanged':True}

def main():
    for p in ['data','statistics','audit','figures']:(OUT/p).mkdir(parents=True,exist_ok=True)
    spec={'scope':'H1 and H5 using saved data only','H1_primary':'Retain actual 100-µm field needed by adjusted regression, core+20 support, nonzero core+peri immune denominator and requested beta-positive subset; replace 1000µm² field minimum with any positive measured area (zero current exclusions). Same-cohort unadjusted fit retains identical objects for controlled adjustment comparison.',
      'H1_all_beta':'Same necessary field requirements with pixel-area support tolerance; two newly accepted objects have zero beta cells.',
      'H1_beta_absent':'Core immune density requires core only, includes zero counts; immune fractions require core+20 only and nonzero subtype denominator. Remove irrelevant field100/area/exposure restriction from core-density summaries.',
      'H1_subtypes':'Prior beta-positive subtype reports document the taxonomy of their run. Current subtype analyses pool macrophage counts by Gal3 before computing each fraction or density. Beta-absent core and peri counts come from the app.',
      'H5_quantity':'All core-complete physical islets and clusters; remove paired-peri availability requirement by recovering five existing full-census clusters. No new cells/geometry.',
      'H5_states':'Retain actual saved embedding availability and core+20 requirement because saved representation uses core/peri; use pixel-area tolerance. No embedding refit.',
      'methods':'Existing Welch/ordinary/rank/HC3 methods and prespecified correction families; no biological interpretation or significance-selected eligibility.',
      'Prism_exports':0,'pipeline_rebuilt':False}
    (OUT/'analysis_specification_before_fit.json').write_text(json.dumps(spec,indent=2)+'\n')
    d=pd.read_parquet(OUT.parent/'shared/objects.parquet');d.case_id=d.case_id.astype(str)
    result={'H1':audit_h1_regressions(d),'H1_beta_absent':absence(d),'H5':endocrine(d)}
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')
    result.update(status='passed',figures=len(MANIFEST),source_measurements_changed=False,Prism_exports=0,pipeline_rebuilt=False)
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
