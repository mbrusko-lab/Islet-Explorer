#!/usr/bin/env python3
"""Independent direct-count/density, source, uncertainty and delivery validator.

Does not import the analysis implementation or fit outcome regressions. It
reconstructs quantities from the bound prior input counts and actual areas.
"""
from pathlib import Path
from html.parser import HTMLParser
import argparse
import hashlib
import itertools
import json
import re
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy import stats

GROUPS=['ND','Aab+','T1D']
REGIONS={'core':('n_immune_core','core_area_um2'),'peri20':('n_immune_peri','peri_area_um2'),'field20_100':('n_immune_field20_100','field20_100_area_um2')}
EKEYS=['object_class','scope','subtype_id','subtype_label','compartment']
DKEYS=['case_id','donor_status',*EKEYS]
SIZES=['<50 um','50-<100 um','>=100 um']
FORBIDDEN=['immune_localization_fraction','immune_ratio','core_fraction_percent','allocation_10pp','slope']


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def dump(path,value):
    def default(x):
        if isinstance(x,(np.integer,np.floating,np.bool_)):return x.item()
        if isinstance(x,Path):return str(x)
        raise TypeError(type(x).__name__)
    Path(path).write_text(json.dumps(value,indent=2,default=default)+'\n')


def close(a,b,label):
    np.testing.assert_allclose(np.asarray(a,dtype=float),np.asarray(b,dtype=float),atol=1e-8,rtol=1e-9,equal_nan=True,err_msg=label)


def source(previous):
    selection=json.loads((previous/'source_selection.json').read_text())
    assert selection['authorized_for_analysis'] is True and selection['unreviewed_v22_used'] is False
    assert '20261102-component-app-v2' in selection['app_root']
    assert sha(Path(selection['app_root'])/'uniform_release.json')==selection['uniform_release_sha256']
    assert sha(Path(selection['production_data_root'])/'manifest.json')==selection['production_manifest_sha256']
    checked=0
    for item in json.loads((previous/'inputs/source_audits.json').read_text()):
        assert item['all_core_band_tissue_geometries_equal']
        for path,want in item['input_sha256'].items():
            assert sha(path)==want,path
            checked+=1
    assert checked==80
    objects=pd.read_parquet(previous/'inputs/objects.parquet')
    typed=pd.read_parquet(previous/'inputs/subtypes.parquet')
    mapping=pd.read_csv(previous/'inputs/subtype_mapping.csv')
    for d in [objects,typed]:d['case_id']=d.case_id.astype(str)
    assert len(objects)==4853 and objects.islet_id.is_unique and objects.case_id.nunique()==20
    assert not objects.case_id.eq('78').any()
    assert len(mapping)==9 and mapping.mutually_exclusive_leaf.sum()==7
    leaves=set(mapping.loc[mapping.mutually_exclusive_leaf,'subtype_id'])
    for name,_ in REGIONS.values():
        sums=typed[typed.subtype_id.isin(leaves)].groupby('islet_id')[name].sum().reindex(objects.islet_id)
        np.testing.assert_array_equal(sums,objects[name])
    assert not typed.duplicated(['islet_id','subtype_id']).any()
    members=pd.read_parquet(previous/'inputs/memberships.parquet')
    assert not members.duplicated(['case_id','islet_id','compartment','object_id']).any()
    for compartment in ['core','peri']:
        sub=members[members.compartment.eq(compartment)]
        counts=sub.groupby('islet_id').size().reindex(objects.islet_id,fill_value=0)
        np.testing.assert_array_equal(counts,objects['n_cells_'+compartment])
    beta=members[members.compartment.eq('core')&members.phenotype.eq('Beta cell')].groupby('islet_id').size().reindex(objects.islet_id,fill_value=0)
    np.testing.assert_array_equal(beta,objects.n_beta_core)
    return selection,objects,typed,mapping,checked


def common(objects):
    flags=['core_complete','neighborhood_complete_20_corrected','neighborhood_complete_100_corrected']
    for col in flags:assert objects[col].isin([True,False]).all()
    areas=[area for _,area in REGIONS.values()]
    mask=objects[flags].all(axis=1)&np.isfinite(objects[areas]).all(axis=1)&objects[areas].gt(0).all(axis=1)
    mask &= objects.object_class.isin(['Islet','EndocrineCluster'])
    return mask


def expected_long(objects,typed,mapping,matched=True):
    source=objects.set_index('islet_id')
    ids=set(objects.loc[common(objects),'islet_id'])
    allowed=set(mapping.loc[mapping.mutually_exclusive_leaf|mapping.subtype_id.eq('all_immune'),'subtype_id'])
    rows=[]
    for region,(count,area) in REGIONS.items():
        q=typed[typed.subtype_id.isin(allowed)].copy()
        if matched:q=q[q.islet_id.isin(ids)]
        else:
            keep=q.core_complete&q[area].gt(0)&np.isfinite(q[area])
            if region!='core':keep &= q.neighborhood_complete_20_corrected
            if region=='field20_100':keep &= q.neighborhood_complete_100_corrected
            q=q[keep]
        cols=['case_id','donor_status','object_class','islet_id','subtype_id','subtype_label','n_beta_core']
        z=q[cols].copy();z['scope']=np.where(z.subtype_id.eq('all_immune'),'primary','secondary')
        z['compartment']=region;z['count']=q[count];z['area_um2']=q[area]
        rows.append(z)
    q=objects[objects.islet_id.isin(ids)] if matched else objects[objects.core_complete&objects.core_area_um2.gt(0)]
    z=q[['case_id','donor_status','object_class','islet_id','n_beta_core']].copy()
    z=z.assign(subtype_id='beta_cells',subtype_label='Beta cells',scope='primary',compartment='core')
    z['count']=z.n_beta_core;z['area_um2']=q.core_area_um2;rows.append(z)
    d=pd.concat(rows,ignore_index=True)
    d['density_mm2']=d['count']*1e6/d.area_um2
    d['beta_density_mm2']=d.n_beta_core*1e6/d.islet_id.map(source.core_area_um2)
    diameter=np.sqrt(4*d.islet_id.map(source.core_area_um2)/np.pi)
    d['size_bin']=pd.cut(diameter,[0,50,100,np.inf],right=False,labels=SIZES).astype('string')
    return d


def check_donors(actual,long,cohort,endpoints,size='All sizes',subset='all'):
    data=long if size=='All sizes' else long[long.size_bin.eq(size)]
    if subset=='positive':data=data[data.n_beta_core.gt(0)]
    if subset=='absent':data=data[data.n_beta_core.eq(0)]
    grouped=data.groupby(DKEYS,observed=True)
    summaries=grouped.agg(n_objects=('islet_id','size'),mean_density=('density_mm2','mean'),median_density=('density_mm2','median'),mean_count=('count','mean'),total_membership_count=('count','sum'),mean_area_um2=('area_um2','mean'),total_sampled_area_um2=('area_um2','sum'),n_zero=('count',lambda x:int(x.eq(0).sum())))
    grid=cohort.assign(_key=1).merge(endpoints.assign(_key=1),on='_key').drop(columns='_key')
    expected=grid.merge(summaries.reset_index(),on=DKEYS,how='left',validate='one_to_one').set_index(DKEYS).sort_index()
    for col in ['n_objects','total_membership_count','total_sampled_area_um2','n_zero']:expected[col]=expected[col].fillna(0)
    expected['area_weighted_density']=expected.total_membership_count*1e6/expected.total_sampled_area_um2.where(expected.n_objects.gt(0))
    assert not actual.duplicated(DKEYS).any()
    value=actual.set_index(DKEYS).sort_index()
    assert value.index.equals(expected.index)
    for col in expected:close(value[col],expected[col],f'{size}/{subset}/{col}')
    assert value.loc[value.n_objects.eq(0),'mean_density'].isna().all()


def manual_bh(values):
    p=np.asarray(values,float);observed=np.isfinite(p);work=np.where(observed,p,1.)
    order=np.argsort(work,kind='stable');n=len(work)
    adjusted=np.minimum.accumulate((work[order]*n/np.arange(1,n+1))[::-1])[::-1]
    q=np.empty(n);q[order]=np.minimum(adjusted,1.)
    q[~observed]=np.nan
    return q


def tests_and_uncertainty(tests,donors):
    assert len(tests)==200
    planned={('primary','Welch ANOVA'):8,('primary','Welch t-test'):24,('secondary','Welch ANOVA'):42,('secondary','Welch t-test'):126}
    for key,size in planned.items():
        part=tests[tests.scope.eq(key[0])&tests.test.eq(key[1])]
        assert len(part)==size and part.planned_slots.eq(size).all()
        close(part.p_adjusted,manual_bh(part.p_value),str(key)+' BH')
    estimated=0;unavailable=0
    for test in tests.itertuples(index=False):
        part=donors
        for k in EKEYS:part=part[part[k].eq(getattr(test,k))]
        group_names=GROUPS if test.test=='Welch ANOVA' else [test.group_1,test.group_2]
        groups=[part.loc[part.donor_status.eq(g)&part.n_objects.gt(0),'mean_density'].to_numpy(float) for g in group_names]
        ns=np.array([len(a) for a in groups]);variances=np.array([np.var(a,ddof=1) if len(a)>1 else np.nan for a in groups])
        valid=bool((ns>=2).all() and np.isfinite(variances).all())
        if len(groups)==3:valid=valid and bool((variances>0).all())
        else:valid=valid and bool(np.sum(variances/ns)>0)
        assert test.n_donors==ns.sum()
        if not valid:
            unavailable+=1
            assert test.status=='not_estimable' and str(test.reason).strip()
            assert all(pd.isna(getattr(test,k)) for k in ['p_value','p_adjusted','statistic','estimate','SE','lower','upper'])
            continue
        estimated+=1;assert test.status=='estimated'
        means=np.array([a.mean() for a in groups])
        if len(groups)==2:
            terms=variances/ns;se=np.sqrt(terms.sum());df=terms.sum()**2/np.sum(terms**2/(ns-1))
            difference=means[0]-means[1];t=difference/se;p=2*stats.t.sf(abs(t),df)
            margin=stats.t.ppf(.975,df)*se
            close([test.estimate,test.SE,test.df_den,test.statistic,test.p_value,test.lower,test.upper],[difference,se,df,t,p,difference-margin,difference+margin],'Welch absolute difference and CI')
            close([test.mean_A_minus_B,test.ci_lower,test.ci_upper],[difference,difference-margin,difference+margin],'difference aliases')
        else:
            k=len(groups);weights=ns/variances;weight_sum=weights.sum();center=np.sum(weights*means)/weight_sum
            correction=np.sum((1-weights/weight_sum)**2/(ns-1))
            F=(np.sum(weights*(means-center)**2)/(k-1))/(1+2*(k-2)/(k*k-1)*correction)
            denominator_df=(k*k-1)/(3*correction);p=stats.f.sf(F,k-1,denominator_df)
            close([test.statistic,test.df_num,test.df_den,test.p_value],[F,k-1,denominator_df,p],'independent Welch F formula')
    return estimated,unavailable


def check_correlations(actual,long):
    assert len(actual)==960
    assert not any(re.search(r'(^p$|p_value|p_adjusted|pval|^p_)',c) for c in actual)
    checked=0
    for r in actual.itertuples(index=False):
        d=long
        for k in ['case_id',*EKEYS]:d=d[d[k].eq(getattr(r,k))]
        assert r.n_objects==len(d)
        valid=len(d)>=5 and d.density_mm2.nunique()>1 and d.beta_density_mm2.nunique()>1
        if valid:
            # Separate scipy Spearman implementation; only its rho is retained.
            rho=stats.spearmanr(d.density_mm2,d.beta_density_mm2).statistic
            close(r.rho,rho,'donor Spearman rho');assert r.status=='estimated';checked+=1
        else:assert pd.isna(r.rho) and r.status=='not_estimable'
    return checked


class Links(HTMLParser):
    def __init__(self):super().__init__();self.targets=[]
    def handle_starttag(self,tag,attrs):
        self.targets.extend(v for k,v in attrs if k in ['href','src'] and v)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--previous',type=Path,required=True);parser.add_argument('--analysis',type=Path,required=True)
    parser.add_argument('--check-only',action='store_true',help='Check all available final outputs without writing validation or delivery files')
    args=parser.parse_args();previous=args.previous.resolve();root=args.analysis.resolve()
    checks={};selection,objects,typed,mapping,n_source_hash=source(previous)
    checks['current_accepted_source_and_80_fresh_input_hashes']=True
    checks['all_seven_exclusive_immune_leaves_and_UUID_core_peri_beta_counts_reconcile']=True
    matched=objects[common(objects)]
    assert len(matched)==4244 and matched.object_class.eq('Islet').sum()==1276 and matched.object_class.eq('EndocrineCluster').sum()==2968
    assert matched.n_immune_nearby.eq(0).sum()==603 and matched.n_beta_core.eq(0).sum()==2381
    assert matched.case_id.nunique()==20 and not matched.n_cells_core.eq(0).any()
    checks['matched_4244_objects_all20_donors_and_observed_zeros_retained']=True
    statsroot=root/'statistics'
    protocol_path=statsroot/'analysis_protocol.json';protocol=json.loads(protocol_path.read_text())
    assert protocol['source_binding']==selection and protocol['no_ratio_or_slope_endpoint'] is True
    assert protocol['planned_families']=={'primary_omnibus':8,'primary_pairs':24,'secondary_omnibus':42,'secondary_pairs':126}
    for path,want in protocol['input_sha256'].items():assert sha(path)==want,path
    script=Path(__file__).with_name('h1_direct_compartment_statistics_20261118.py')
    assert sha(script)==protocol['script_sha256'],'Analysis script changed after its recorded computation'
    expected=expected_long(objects,typed,mapping)
    actual=pd.read_parquet(statsroot/'data/matched_object_densities.parquet')
    assert not set(FORBIDDEN)&set(actual)
    keys=['islet_id','subtype_id','compartment']
    assert len(actual)==len(expected)==106100 and not actual.duplicated(keys).any()
    a=actual.set_index(keys).sort_index();e=expected.set_index(keys).sort_index()
    assert a.index.equals(e.index)
    for col in ['count','area_um2','density_mm2','beta_density_mm2','n_beta_core']:close(a[col],e[col],col)
    for col in ['case_id','donor_status','object_class','size_bin','scope']:assert a[col].astype(str).equals(e[col].astype(str)),col
    cohort=objects[['case_id','donor_status']].drop_duplicates()
    endpoints=expected[EKEYS].drop_duplicates();assert len(endpoints)==50
    donors=pd.read_csv(statsroot/'statistics/donor_densities.csv',dtype={'case_id':str})
    assert len(donors)==1000
    check_donors(donors,expected,cohort,endpoints)
    checks['independent_object_counts_areas_densities_and_1000_donor_summaries']=True
    group_summary=pd.read_csv(statsroot/'statistics/group_density_summaries.csv')
    assert len(group_summary)==150 and not group_summary.duplicated([*EKEYS,'donor_status']).any()
    for r in group_summary.itertuples(index=False):
        q=donors[donors.donor_status.eq(r.donor_status)&donors.n_objects.gt(0)]
        for k in EKEYS:q=q[q[k].eq(getattr(r,k))]
        values=q.mean_density.to_numpy(float);n=len(values)
        assert r.n_donors==n and r.n_objects==q.n_objects.sum()
        mean=values.mean() if n else np.nan
        sd=np.std(values,ddof=1) if n>1 else np.nan
        se=sd/np.sqrt(n) if n>1 else np.nan
        margin=stats.t.ppf(.975,n-1)*se if n>1 else np.nan
        close([r.mean_of_donor_means,r.sd,r.SE,r.lower,r.upper],[mean,sd,se,mean-margin,mean+margin],'equal-donor group mean and descriptive CI')
    checks['all_150_equal_donor_group_means_and_descriptive_CIs_reproduced']=True
    size=pd.read_csv(statsroot/'statistics/size_donor_densities.csv',dtype={'case_id':str})
    for size_bin,subset in itertools.product(SIZES,['all','positive','absent']):
        check_donors(size[size.size_bin.eq(size_bin)&size.beta_subset.eq(subset)],expected,cohort,endpoints,size_bin,subset)
    beta=pd.read_csv(statsroot/'statistics/beta_present_absent_donor_densities.csv',dtype={'case_id':str})
    for subset in ['all','positive','absent']:check_donors(beta[beta.beta_subset.eq(subset)],expected,cohort,endpoints,subset=subset)
    sensitivity=pd.read_csv(statsroot/'statistics/endpoint_support_sensitivity.csv',dtype={'case_id':str})
    check_donors(sensitivity,expected_long(objects,typed,mapping,matched=False),cohort,endpoints)
    checks['all_descriptive_size_beta_and_endpoint_support_summaries_reproduced']=True
    tests=pd.read_csv(statsroot/'statistics/disease_tests.csv')
    estimated,unavailable=tests_and_uncertainty(tests,donors)
    checks['all_200_planned_tests_BH_families_and_absolute_Welch_CIs_reconstructed']=True
    independent_path=statsroot/'audit/independent_R_primary_density_comparisons.csv'
    if independent_path.exists():
        independent=pd.read_csv(independent_path)
        join=['object_class','subtype_id','compartment','test','comparison']
        assert len(independent)==32 and not independent.duplicated(join).any()
        compared=tests[tests.scope.eq('primary')].merge(independent,on=join,how='outer',validate='one_to_one',indicator=True)
        assert compared._merge.eq('both').all()
        for left,right in [('p_value','p_R'),('p_adjusted','q_R'),('statistic','statistic_R'),('df_num','df_num_R'),('df_den','df_den_R'),('mean_A_minus_B','mean_A_minus_B_R'),('ci_lower','ci_lower_R'),('ci_upper','ci_upper_R')]:
            close(compared[left],compared[right],'independent R '+left)
        checks['all_32_primary_outputs_also_match_independent_R']=True
    corr=pd.read_csv(statsroot/'statistics/within_donor_spearman.csv',dtype={'case_id':str})
    n_rho=check_correlations(corr,expected)
    checks['donor_Spearman_recomputed_with_no_object_level_p_output']=True
    foundation=pd.read_csv(root/'data/donor_count_area_foundations.csv',dtype={'case_id':str})
    grouped=matched.groupby(['case_id','donor_status','object_class'],observed=True)
    for field in ['n_beta_core','n_immune_core','n_immune_peri','n_immune_field20_100','core_area_um2','peri_area_um2','field20_100_area_um2','beta_density_mm2','immune_density_core_mm2','immune_density_peri_mm2','immune_density_field20_100_mm2']:
        close(foundation.set_index(['case_id','donor_status','object_class']).sort_index()[field],grouped[field].mean().sort_index(),field+' foundation')
    raw=pd.read_csv(root/'data/matched_object_measurements.csv',dtype={'case_id':str}).set_index('islet_id').sort_index()
    assert raw.index.equals(matched.set_index('islet_id').sort_index().index) and not set(FORBIDDEN)&set(raw)
    checks['raw_count_area_exports_match_same_observed_objects']=True
    # Order is checked without treating file times as proof of preregistration.
    statistic_files=[statsroot/'data/matched_object_densities.parquet',statsroot/'statistics/donor_densities.csv',statsroot/'statistics/disease_tests.csv']
    assert all(protocol_path.stat().st_mtime_ns<=p.stat().st_mtime_ns for p in statistic_files)
    checks['source_protocol_hashes_and_local_write_order_consistent']=True
    test_path=root/'focused_tests.xml'
    xml=ET.parse(test_path).getroot();cases=list(xml.iter('testcase'))
    assert cases and not list(xml.iter('failure')) and not list(xml.iter('error')) and not list(xml.iter('skipped'))
    checks['focused_test_XML_receipt_has_only_passing_tests']=True
    copied=json.loads((root/'context/unchanged_context_bindings.json').read_text())
    assert len(copied)==8
    for original,want in copied.items():
        original=Path(original);assert sha(original)==want and sha(root/'context'/original.name)==want
        for extra in [original.with_suffix('.svg'),original.with_name(original.stem+'_legend.txt')]:
            if extra.exists():assert sha(extra)==sha(root/'context'/extra.name)
    checks['all_eight_context_images_and_available_sidecars_unchanged']=True
    html=(root/'index.html').read_text();links=Links();links.feed(html)
    local=[]
    for target in links.targets:
        parsed=urlsplit(target)
        if parsed.scheme or not parsed.path:continue
        path=(root/unquote(parsed.path)).resolve()
        assert path.exists(),target
        local.append(str(path))
    for filename in ['direct_counts','direct_areas','direct_compartment_densities','paired_compartment_donor_trajectories','islet_beta_immune_scatter','cluster_beta_immune_scatter','immune_leaf_direct_densities_islet','immune_leaf_direct_densities_endocrinecluster','direct_immune_densities_by_size_islet','direct_immune_densities_by_size_endocrinecluster']:
        for suffix in ['.png','.svg','_legend.txt']:assert (root/'figures'/f'{filename}{suffix}').exists(),filename+suffix
    checks['complete_report_local_links_and_all_direct_figure_exports_exist']=True
    summary={'status':'passed','checks':checks,'source_hashes_freshly_checked':n_source_hash,'v22_used':False,'source_root':selection['app_root'],
        'matched_objects':len(matched),'matched_islets':1276,'matched_clusters':2968,'zero_nearby_immune_objects_retained':603,'zero_beta_objects_retained':2381,
        'planned_test_rows':len(tests),'estimated_tests':estimated,'unavailable_tests_preserved':unavailable,'donor_correlations_recomputed':n_rho,'correlation_p_outputs':0,
        'focused_tests':len(cases),'context_images_hash_verified':len(copied),'direct_figures':10,'local_report_targets_verified':len(local),
        'independent_R_primary_check_present':independent_path.exists(),
        'protocol_write_order_caveat':'Local mtime ordering and source/script hashes are consistent with the reported pre-calculation specification; mtimes alone do not prove prospective preregistration.',
        'earlier_agent_reported_geometry_check':{'objects':32,'donors':['112','6505','6520','6550'],'result':'passed','scope':'Agent reported independent areas and field UUID recount during read-only audit; not rerun or newly proven by this validation script.'},
        'Prism_exports':0,'hypothesis_regressions_refitted_by_validator':0,'source_mutations_by_validator':0}
    if not args.check_only:
        dump(root/'final_validation.json',summary)
        selected_scripts=[script,Path(__file__),Path(__file__).with_name('h1_direct_compartment_figures_20261118.py'),Path(__file__).with_name('h1_direct_compartment_report_20261118.py')]
        outputs=[p for p in root.rglob('*') if p.is_file() and p.name not in ['delivery_manifest.json']]
        references=[previous/'source_selection.json',previous/'inputs/input_protocol.json',previous/'inputs/source_audits.json',previous/'inputs/objects.parquet',previous/'inputs/subtypes.parquet',previous/'inputs/memberships.parquet',previous/'inputs/subtype_mapping.csv']
        manifest={'validation':summary,'files_sha256':{str(p.resolve()):sha(p) for p in selected_scripts+outputs+references}}
        dump(root/'delivery_manifest.json',manifest)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
