#!/usr/bin/env python3
"""Independent NumPy/SciPy verification of the separate R donor-slope analyses."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/h1_separated_20261105'
S = OUT / 'statistics'
original = pd.read_csv(ROOT / 'output/app_hypotheses_20261104/h1_h4/data/h1_analysis_objects.csv')
donors = pd.read_csv(S / 'h1_donor_coefficients.csv')
GROUPS = ['ND', 'Aab+', 'T1D']
controls = ['immune_localization_fraction', 'log_area', 'log_area_ratio', 'log_nearby', 'log_field']
errors = []


def check(actual, expected):
    actual, expected = np.asarray(actual, dtype=float), np.asarray(expected, dtype=float)
    assert np.allclose(actual, expected, atol=1e-10, rtol=1e-9), (actual, expected)
    errors.append(float(np.max(np.abs(actual-expected))))


def bh(p):
    p = np.asarray(p)
    order = np.argsort(p)
    adjusted = np.minimum.accumulate((p[order]*len(p)/np.arange(1, len(p)+1))[::-1])[::-1]
    result = np.empty(len(p))
    result[order] = np.minimum(adjusted, 1)
    return result


assert len(original) == 3639 and len(donors) == 40 and donors.estimable.all()
byclass = original.groupby('object_class')
assert byclass.size().to_dict() == {'EndocrineCluster': 2420, 'Islet': 1219}
fit_results = []
for cls, raw in byclass:
    response = (raw.beta_density_mm2 - raw.beta_density_mm2.mean())/raw.beta_density_mm2.std(ddof=1)
    for case, subset in raw.groupby('case_id'):
        y = response.loc[subset.index].to_numpy()
        z = subset[controls].to_numpy()
        z = (z-z.mean(axis=0))/z.std(axis=0, ddof=1)
        X = np.column_stack([np.ones(len(z)), z])
        coef, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
        assert rank == X.shape[1]
        row = donors[donors.object_class.eq(cls) & donors.case_id.eq(case)].iloc[0]
        check(row.standardized_beta, coef[1])
        assert row.n_objects == len(subset)
        fit_results.append((cls, case, coef[1]))
    ds = donors[donors.object_class.eq(cls)]
    vals = [ds.loc[ds.donor_status.eq(g), 'standardized_beta'].to_numpy() for g in GROUPS]
    n = np.array([len(v) for v in vals])
    means = np.array([np.mean(v) for v in vals])
    variances = np.array([np.var(v, ddof=1) for v in vals])
    weights = n/variances
    k = len(vals)
    weighted_mean = np.sum(weights*means)/weights.sum()
    B = np.sum((1-weights/weights.sum())**2/(n-1))
    F = np.sum(weights*(means-weighted_mean)**2)/(k-1)/(1+2*(k-2)*B/(k*k-1))
    df2 = (k*k-1)/(3*B)
    p = stats.f.sf(F, k-1, df2)
    wr = pd.read_csv(S / 'h1_welch_omnibus.csv').query('object_class == @cls').iloc[0]
    check([wr.F, wr.df_num, wr.df_den, wr.p_value], [F, k-1, df2, p])
    kr = pd.read_csv(S / 'h1_kruskal_wallis.csv').query('object_class == @cls').iloc[0]
    kw = stats.kruskal(*vals)
    check([kr.statistic, kr.p_value], [kw.statistic, kw.pvalue])
    pw = pd.read_csv(S / 'h1_welch_pairwise.csv').query('object_class == @cls')
    ps = []
    for r in pw.itertuples():
        x, y = vals[GROUPS.index(r.group_1)], vals[GROUPS.index(r.group_2)]
        result = stats.ttest_ind(x, y, equal_var=False)
        interval = result.confidence_interval()
        check([r.mean_difference, r.t, r.df, r.p_value, r.lower, r.upper],
              [x.mean()-y.mean(), result.statistic, result.df, result.pvalue, interval.low, interval.high])
        ps.append(result.pvalue)
    check(pw.p_BH, bh(ps))
    group = pd.read_csv(S / 'h1_group_means.csv').query('object_class == @cls')
    cond = pd.read_csv(S / 'h1_conditional_slopes.csv').query('object_class == @cls')
    cps = []
    for g, values in zip(GROUPS, vals):
        t = stats.ttest_1samp(values, 0)
        ci = t.confidence_interval()
        r = group[group.donor_status.eq(g)].iloc[0]
        check([r['mean'], r.lower, r.upper], [values.mean(), ci.low, ci.high])
        r = cond[cond.donor_status.eq(g)].iloc[0]
        check([r.estimate, r.lower, r.upper, r.p_value], [values.mean(), ci.low, ci.high, t.pvalue])
        cps.append(t.pvalue)
    check(cond.p_BH, bh(cps))

coords = pd.read_csv(OUT / 'data/h1_disease_comparison_plot_coordinates.csv')
assert len(coords) == 52
points = coords[coords.kind.eq('donor')].merge(donors, on=['object_class', 'case_id'], validate='one_to_one')
assert len(points) == 40
check(points.y, points.standardized_beta)
assert not list(OUT.rglob('*.pzfx')) and not list(OUT.rglob('*.prism'))
report = dict(status='passed', original_objects=3639, donor_models=40,
              max_numeric_difference=max(errors), plot_coordinates=52,
              independent_methods='NumPy least squares, direct Welch F formula, SciPy tests and intervals',
              prism_exports=0)
(OUT / 'validation_independent.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
