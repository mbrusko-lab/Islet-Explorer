#!/usr/bin/env python3
"""Independent verification of beta-absent immune donor means and R tests."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'output/h1_beta_absent_immune_20261105'
SOURCE = ROOT/'output/h1_beta_subsets_20261105/data/h1_beta_absent_objects.csv'
S = OUT/'statistics'
GROUPS = ['ND','Aab+','T1D']
ENDPOINTS = ['immune_localization_fraction','immune_density_core_mm2']
raw = pd.read_csv(SOURCE)
saved_raw = pd.read_csv(OUT/'data/h1_beta_absent_objects.csv')
pd.testing.assert_frame_equal(raw,saved_raw)
donor = pd.read_csv(S/'h1_immune_donor_means.csv')
errors = []


def check(actual, expected):
    a,b = np.asarray(actual,dtype=float),np.asarray(expected,dtype=float)
    assert np.allclose(a,b,atol=1e-9,rtol=1e-10), (a,b)
    errors.append(float(np.max(np.abs(a-b))))


def bh(p):
    p=np.asarray(p);order=np.argsort(p)
    q=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    out=np.empty(len(p));out[order]=np.minimum(q,1)
    return out


check(raw.immune_localization_fraction,raw.n_immune_core/(raw.n_immune_core+raw.n_immune_peri))
check(raw.immune_density_core_mm2,1e6*raw.n_immune_core/raw.core_area_um2)
assert raw.n_beta_core.eq(0).all() and raw.object_class.eq('Islet').all()
assert len(donor)==36 and not donor[['endpoint','case_id']].duplicated().any()
for ep in ENDPOINTS:
    expected=raw.groupby(['case_id','donor_status'])[ep].mean()
    current=donor[donor.endpoint.eq(ep)].set_index(['case_id','donor_status']).sort_index()
    check(current.value,expected.loc[current.index])
    vals=[current.reset_index().query('donor_status == @g').value.to_numpy() for g in GROUPS]
    n=np.array([len(x) for x in vals]);assert np.array_equal(n,[5,7,6])
    means=np.array([x.mean() for x in vals]);var=np.array([x.var(ddof=1) for x in vals])
    w=n/var;k=len(vals);wm=np.sum(w*means)/w.sum()
    B=np.sum((1-w/w.sum())**2/(n-1))
    F=np.sum(w*(means-wm)**2)/(k-1)/(1+2*(k-2)*B/(k*k-1))
    df2=(k*k-1)/(3*B);p=stats.f.sf(F,k-1,df2)
    q=pd.read_csv(S/'h1_immune_welch_omnibus.csv').query('endpoint == @ep').iloc[0]
    check([q.F,q.df_num,q.df_den,q.p_value],[F,k-1,df2,p])
    q=pd.read_csv(S/'h1_immune_kruskal_wallis.csv').query('endpoint == @ep').iloc[0]
    kw=stats.kruskal(*vals);check([q.statistic,q.p_value],[kw.statistic,kw.pvalue])
    gm=pd.read_csv(S/'h1_immune_group_means.csv').query('endpoint == @ep').set_index('donor_status')
    for g,x in zip(GROUPS,vals):
        se=x.std(ddof=1)/np.sqrt(len(x));margin=stats.t.ppf(.975,len(x)-1)*se
        q=gm.loc[g];check([q['mean'],q.SE,q.lower,q.upper],[x.mean(),se,x.mean()-margin,x.mean()+margin])
    for name in ['welch_pairwise','wilcoxon_pairwise']:
        rows=pd.read_csv(S/f'h1_immune_{name}.csv').query('endpoint == @ep')
        pvalues=[]
        for r in rows.itertuples():
            x,y=vals[GROUPS.index(r.group_1)],vals[GROUPS.index(r.group_2)]
            if name=='welch_pairwise':
                t=stats.ttest_ind(x,y,equal_var=False);ci=t.confidence_interval()
                check([r.mean_difference,r.t,r.df,r.lower,r.upper,r.p_value],
                      [x.mean()-y.mean(),t.statistic,t.df,ci.low,ci.high,t.pvalue])
                pvalues.append(t.pvalue)
            else:
                ties=len(np.unique(np.concatenate([x,y])))<len(x)+len(y)
                t=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic' if ties else 'exact',use_continuity=True)
                check([r.statistic,r.p_value],[t.statistic,t.pvalue]);pvalues.append(t.pvalue)
        check(rows.p_BH,bh(pvalues))
availability=pd.read_csv(OUT/'data/h1_immune_donor_availability.csv')
assert len(availability)==20 and availability.included.sum()==18 and availability.n_islets.sum()==353
assert set(availability.loc[~availability.included,'case_id'])=={6356,6539}
report={'status':'passed','source_rows':353,'donors':18,'endpoints':2,
        'donor_endpoint_rows':36,'donors_by_disease':{'ND':5,'Aab+':7,'T1D':6},
        'islets_by_disease':{'ND':14,'Aab+':101,'T1D':238},
        'donors_without_beta_absent_islets':[6356,6539],
        'maximum_numeric_difference':max(errors),
        'independent_methods':'Pandas arithmetic donor means; direct Welch F formula; SciPy Welch, Kruskal-Wallis, and Mann-Whitney tests; direct BH calculation',
        'prism_export_created':False}
(OUT/'validation_statistics.json').write_text(json.dumps(report,indent=2)+'\n')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
provenance={'source':str(SOURCE),'source_sha256':sha(SOURCE),
            'source_release':'pubapps-2026-11-ui-corrections-22bb011',
            'source_basis':'Current accepted H1 cohort, physical Islets, n_beta_core == 0',
            'aggregation':'Arithmetic mean of per-islet endpoint values within donor; equal-donor group means',
            'outputs':{str(p.relative_to(OUT)):sha(p) for p in sorted(OUT.rglob('*.csv'))}}
(OUT/'source_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
print(json.dumps(report,indent=2))
