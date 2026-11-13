#!/usr/bin/env python3
"""Common-unit donor ANCOVA and unchanged approved clinical models."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_nov_mpl')
import json
import hashlib
import shutil
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import remaining_h9_h10_20261105 as previous

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/revised_hypotheses_20261106/h9_h10'
OLD = ROOT / 'output/remaining_hypotheses_20261105/h9_h10'
H2 = ROOT / 'output/remaining_hypotheses_20261105/h2_h4/data/h2_objects.parquet'
NEW_H2 = ROOT / 'output/revised_hypotheses_20261106/h2_h4/statistics/donor_coefficients.csv'
GROUPS = ['Aab+', 'T1D']
COLORS = {'Aab+': '#c26736', 'T1D': '#34854f'}
CLASSES = {'Islet': 'Islets', 'EndocrineCluster': 'Endocrine clusters'}
MANIFEST = []
NUMERIC = []
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'svg.fonttype': 'none'})


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def setup():
    for name in ['data', 'statistics', 'figures', 'audit', 'audit/h10/data']:
        (OUT / name).mkdir(parents=True, exist_ok=True)
    spec = {
        'date': '2026-11-06',
        'H9_primary': 'All 13 Aab+/T1D donor H2 coverage coefficients in common units; donor ANCOVA of coefficient on disease and sampled tissue beta density. Physical Islets and EndocrineClusters remain separate.',
        'H2_object_model': 'Core immune cells/mm² ~ coverage (%) + ln(1 + peri immune cells/mm²), with intercept within donor; variables centered without variance standardization. Coefficient is cells/mm² per percentage-point coverage.',
        'beta_center': 'Midpoint of observed Aab+/T1D beta-density range intersection, using covariates only.',
        'H9_primary_assumption': 'A common linear relationship between sampled tissue beta quantity and the donor coverage coefficient; the disease coefficient is model-adjusted, not a matched-pair estimate. Fit uses all observed donors; prediction lines stop at each group observed beta range.',
        'H9_diagnostic': 'Separate beta quantity by disease interaction in all 13 donors, reported without selecting the primary model based on its p value.',
        'H9_sensitivities': [
            'Recalculate slopes after restricting all 13 donors to common observed coverage, peri immune density and 20–100 micrometer field-density ranges; repeat donor ANCOVA.',
            'Use the original four donors in common beta quantity and their original joint object ranges; compare common-unit donor coefficients by Welch t test, without the previously overparameterized beta-adjustment model.'
        ],
        'H9_multiplicity': 'BH across the two planned physical classes separately for primary, interaction diagnostic, joint-object-range sensitivity and four-donor sensitivity.',
        'H10': 'Rerun unchanged approved fixed-score nested ordinary log-C-peptide regression, donor-held-out prediction, disease-conditioned model, and existing properly censored sensitivity. No score/feature selection.',
        'H10_multiplicity': 'One approved primary F test; separate BH over its three prespecified sensitivity tests.',
        'new_meaningful_effect_threshold': False, 'biological_branch_assignments': False,
        'pipeline_rebuild': False, 'Prism_exports': 0,
        'literature_basis': ['Drotar2025 local PDF pp7,19 (ordinary ANCOVA)', 'Heide local PDF p23 (linear regression)', 'Seay et al local paper p17 (Welch comparisons)', 'H10 original explicit user approval retained']
    }
    (OUT / 'analysis_specification_before_fit.json').write_text(json.dumps(spec, indent=2) + '\n')


def verify_sources():
    old = json.loads((OLD / 'source_validation.json').read_text())
    checks = []
    for item in old['sources']:
        path = ROOT / item['source']
        assert sha(path) == item['sha256'], path
        checks.append(item)
    for path in [H2, OLD / 'data/donor_inputs.csv', OLD / 'audit/h9/support_checks.json']:
        checks.append({'source': str(path), 'sha256': sha(path)})
    if NEW_H2.exists():
        checks.append({'source': str(NEW_H2), 'sha256': sha(NEW_H2), 'role': 'Independently matched common-unit H2 coefficients'})
    d = pd.read_csv(OLD / 'data/donor_inputs.csv')
    assert len(d) == 20 and d.case_id.is_unique
    assert d.groupby('donor_status').size().to_dict() == {'Aab+': 7, 'ND': 7, 'T1D': 6}
    d.to_csv(OUT / 'data/donor_inputs.csv', index=False)
    (OUT / 'source_validation.json').write_text(json.dumps({'status': 'passed', 'sources': checks,
        'accepted_source': 'uniform-20donor-20261102-component-app-v2',
        'measurements_changed': False, 'pipeline_rebuilt': False}, indent=2) + '\n')
    return d


def overlap(d, col):
    return (max(d.loc[d.donor_status.eq(g), col].min() for g in GROUPS),
            min(d.loc[d.donor_status.eq(g), col].max() for g in GROUPS))


def object_slopes(objects, variant):
    rows = []
    for (case, group), d in objects.groupby(['case_id', 'donor_status']):
        d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=['core_density', 'coliv_coverage_2um', 'peri_density_log'])
        y = d.core_density.to_numpy(float)
        exposure = d.coliv_coverage_2um.to_numpy(float) * 100
        assert np.std(exposure, ddof=1) > 0, (case, variant)
        x = pd.DataFrame({'Intercept': np.ones(len(d)), 'coverage_percent': exposure - exposure.mean()})
        if d.peri_density_log.std(ddof=1) > 1e-12:
            x['peri_log_density'] = d.peri_density_log.to_numpy() - d.peri_density_log.mean()
        assert np.linalg.matrix_rank(x) == x.shape[1] and len(d) > x.shape[1]
        fit = sm.OLS(y, x).fit()
        check = np.linalg.lstsq(x.to_numpy(), y, rcond=None)[0]
        err = float(np.max(abs(check - fit.params.to_numpy())))
        NUMERIC.append({'analysis': 'object_coverage_slope', 'case_id': int(case), 'variant': variant, 'max_coefficient_error': err})
        ci = fit.conf_int().loc['coverage_percent']
        rows.append({'case_id': case, 'donor_status': group, 'variant': variant,
            'estimate': fit.params.coverage_percent, 'SE': fit.bse.coverage_percent,
            'lower': ci.iloc[0], 'upper': ci.iloc[1], 'n_objects': len(d),
            'n_core_immune': int(d.n_immune_core.sum()), 'residual_df': fit.df_resid,
            'response_constant': bool(np.ptp(y) == 0)})
    return pd.DataFrame(rows)


def donor_model(d, midpoint, interaction=False):
    x = pd.DataFrame({'Intercept': np.ones(len(d)),
        'Aab_minus_T1D': d.donor_status.eq('Aab+').to_numpy(float),
        'beta_quantity': d.tissue_beta_density_mm2.to_numpy() - midpoint})
    if interaction:
        x['disease_by_beta'] = x.Aab_minus_T1D * x.beta_quantity
    fit = sm.OLS(d.estimate.to_numpy(), x).fit()
    xx = x.copy()
    for c in xx.columns[1:]:
        xx[c] = (xx[c] - xx[c].mean()) / xx[c].std(ddof=1)
    assert np.linalg.matrix_rank(x) == x.shape[1] and fit.df_resid > 0
    y = d.estimate.to_numpy()
    coef = np.linalg.lstsq(x.to_numpy(), y, rcond=None)[0]
    resid = y - x.to_numpy() @ coef
    cov = np.linalg.inv(x.to_numpy().T @ x.to_numpy()) * np.sum(resid**2) / fit.df_resid
    se = np.sqrt(np.diag(cov))
    p = 2 * stats.t.sf(abs(coef / se), fit.df_resid)
    NUMERIC.append({'analysis': 'donor_ANCOVA_interaction' if interaction else 'donor_ANCOVA',
        'max_coefficient_error': float(np.max(abs(coef - fit.params.to_numpy()))),
        'max_p_error': float(np.max(abs(p - fit.pvalues.to_numpy())))})
    return fit, float(np.linalg.cond(xx.to_numpy()))


def model_record(fit, cls, analysis, n_objects, condition, term='Aab_minus_T1D'):
    ci = fit.conf_int().loc[term]
    return {'hypothesis': 'H9', 'analysis': analysis, 'object_class': cls,
        'comparison': 'Beta quantity × disease interaction' if term == 'disease_by_beta' else 'Aab+ minus T1D coverage coefficient adjusted for tissue beta quantity',
        'test': 'Ordinary ANCOVA interaction t-test' if term == 'disease_by_beta' else 'Ordinary ANCOVA disease coefficient t-test',
        'n_donors': int(fit.nobs), 'n_1': 7, 'n_2': 6, 'n_objects': int(n_objects),
        'estimate': float(fit.params[term]), 'SE': float(fit.bse[term]), 'lower': float(ci.iloc[0]), 'upper': float(ci.iloc[1]),
        'statistic': float(fit.tvalues[term]), 'df1': 1, 'df2': float(fit.df_resid), 'p_value': float(fit.pvalues[term]),
        'condition_number_scaled_diagnostic': condition,
        'units': 'Difference in core immune cells/mm² per percentage-point ColIV coverage' + (' per tissue beta cell/mm²' if term == 'disease_by_beta' else ''),
        'family': analysis}


def welch_record(d, cls):
    a = d.loc[d.donor_status.eq('Aab+'), 'estimate'].to_numpy()
    b = d.loc[d.donor_status.eq('T1D'), 'estimate'].to_numpy()
    t = stats.ttest_ind(a, b, equal_var=False)
    va, vb = np.var(a, ddof=1) / len(a), np.var(b, ddof=1) / len(b)
    se = np.sqrt(va + vb)
    df = (va + vb)**2 / (va**2 / (len(a)-1) + vb**2 / (len(b)-1))
    est = np.mean(a) - np.mean(b)
    ci = est + np.array([-1, 1]) * stats.t.ppf(.975, df) * se
    assert np.isclose(t.pvalue, 2 * stats.t.sf(abs(est/se), df))
    return {'hypothesis': 'H9', 'analysis': 'four_donor_joint_range', 'object_class': cls,
        'comparison': 'Aab+ minus T1D within common beta quantity and object ranges', 'test': 'Welch t-test',
        'n_donors': len(d), 'n_1': len(a), 'n_2': len(b), 'n_objects': int(d.n_objects.sum()),
        'estimate': est, 'SE': se, 'lower': ci[0], 'upper': ci[1], 'statistic': t.statistic,
        'df1': 1, 'df2': df, 'p_value': t.pvalue,
        'units': 'Difference in core immune cells/mm² per percentage-point ColIV coverage',
        'family': 'four_donor_joint_range'}


def save(fig, cls, title, stem, legend):
    png = OUT / 'figures' / (stem + '.png')
    fig.savefig(png, dpi=210, bbox_inches='tight', facecolor='white')
    fig.savefig(png.with_suffix('.svg'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    leg = png.with_name(stem + '_legend.txt'); leg.write_text(legend + '\n')
    MANIFEST.append({'hypothesis': 'H9', 'object_class': cls, 'title': title, 'path': str(png),
        'svg': str(png.with_suffix('.svg')), 'legend_path': str(leg), 'legend': legend})


def stars(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


def h9(d):
    obj = pd.read_parquet(H2)
    target = d[d.donor_status.isin(GROUPS)].copy()
    lo, hi = overlap(target, 'tissue_beta_density_mm2'); midpoint = (lo + hi) / 2
    previous_bounds = {x['class']: x['bounds'] for x in json.loads((OLD / 'audit/h9/support_checks.json').read_text())}
    table, supports, all_slopes, contexts = [], [], [], []
    revised_h2 = pd.read_csv(NEW_H2) if NEW_H2.exists() else None
    for cls, label in CLASSES.items():
        q = obj[obj.object_class.eq(cls) & obj.case_id.isin(target.case_id)].copy()
        primary = object_slopes(q, 'full_H2_source').merge(target[['case_id', 'tissue_beta_density_mm2']], on='case_id', validate='one_to_one')
        assert len(primary) == 13
        if revised_h2 is not None:
            reference = revised_h2[revised_h2.hypothesis.eq('H2') & revised_h2.variant.eq('primary') & revised_h2.object_class.eq(cls)]
            compare = primary.merge(reference[['case_id', 'estimate']], on='case_id', suffixes=('', '_H2'), validate='one_to_one')
            assert len(compare) == 13
            np.testing.assert_allclose(compare.estimate, compare.estimate_H2, atol=1e-9, rtol=1e-10)
            NUMERIC.append({'analysis': 'independent_revised_H2_match', 'object_class': cls, 'n_donors': len(compare), 'max_coefficient_error': float(np.max(abs(compare.estimate - compare.estimate_H2)))})
        fit, condition = donor_model(primary, midpoint)
        table.append(model_record(fit, cls, 'primary_ANCOVA', len(q), condition))
        interactive, condition_i = donor_model(primary, midpoint, True)
        table.append(model_record(interactive, cls, 'interaction_diagnostic', len(q), condition_i, 'disease_by_beta'))
        joint = q.copy(); bounds = {}
        for col in ['coliv_coverage_2um', 'immune_density_peri_mm2', 'immune_density_field20_100_mm2']:
            low, high = overlap(q, col); bounds[col] = [float(low), float(high)]
            joint = joint[joint[col].between(low, high)]
        sensitivity = object_slopes(joint, 'common_object_ranges').merge(target[['case_id', 'tissue_beta_density_mm2']], on='case_id', validate='one_to_one')
        assert len(sensitivity) == 13
        js, jc = donor_model(sensitivity, midpoint)
        table.append(model_record(js, cls, 'common_object_ranges', len(joint), jc))
        restricted_ids = target[target.tissue_beta_density_mm2.between(lo, hi)].case_id
        restricted = q[q.case_id.isin(restricted_ids)].copy()
        for col, (low, high) in previous_bounds[cls].items():
            if col != 'tissue_beta_density_mm2':
                restricted = restricted[restricted[col].between(low, high)]
        four = object_slopes(restricted, 'four_donor_joint_range').merge(target[['case_id', 'tissue_beta_density_mm2']], on='case_id', validate='one_to_one')
        assert four.groupby('donor_status').size().to_dict() == {'Aab+': 2, 'T1D': 2}
        table.append(welch_record(four, cls))
        for frame in [primary, sensitivity, four]:
            frame['object_class'] = cls; all_slopes.append(frame)
        q.to_parquet(OUT / 'data' / (cls + '_full_H2_objects.parquet'), index=False)
        joint.to_parquet(OUT / 'data' / (cls + '_common_range_objects.parquet'), index=False)
        restricted.to_parquet(OUT / 'data' / (cls + '_four_donor_objects.parquet'), index=False)
        support = {'object_class': cls, 'beta_shared_range': [float(lo), float(hi)], 'beta_midpoint': float(midpoint),
            'primary_donors': primary.case_id.astype(int).tolist(), 'primary_n_objects': len(q),
            'primary_donor_df': float(fit.df_resid), 'primary_condition_number_scaled': condition,
            'group_beta_ranges': {g: [float(target.loc[target.donor_status.eq(g), 'tissue_beta_density_mm2'].min()), float(target.loc[target.donor_status.eq(g), 'tissue_beta_density_mm2'].max())] for g in GROUPS},
            'primary_objects_by_donor': {str(int(k)): int(v) for k, v in q.groupby('case_id').size().items()},
            'common_object_bounds': bounds, 'common_object_n': len(joint),
            'common_range_constant_response_donors': sensitivity.loc[sensitivity.response_constant, 'case_id'].astype(int).tolist(),
            'four_donor_ids': four.case_id.astype(int).tolist(), 'four_donor_n_objects': len(restricted),
            'four_donor_object_bounds': previous_bounds[cls]}
        supports.append(support)
        contexts.append((cls, primary, four, fit, support))
    tests = pd.DataFrame(table)
    tests['p_adjusted'] = np.nan
    for family, ix in tests.groupby('family').groups.items():
        assert len(ix) == 2
        tests.loc[ix, 'p_adjusted'] = multipletests(tests.loc[ix, 'p_value'], method='fdr_bh')[1]
    tests['adjustment_family'] = 'Two physical classes, separately for each named analysis'
    tests.to_csv(OUT / 'statistics/h9_tests.csv', index=False)
    pd.concat(all_slopes, ignore_index=True).to_csv(OUT / 'statistics/h9_donor_coefficients.csv', index=False)
    (OUT / 'audit/h9_support.json').write_text(json.dumps(supports, indent=2) + '\n')
    for cls, primary, four, fit, support in contexts:
        make_h9_figure(cls, primary, four, fit, support, tests)
    return tests


def make_h9_figure(cls, primary, four, fit, support, tests):
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 5.0), layout='constrained')
    lo, hi = support['beta_shared_range']; midpoint = support['beta_midpoint']
    axes[0].axvspan(lo, hi, color='#dedede', alpha=.65, label='Shared β-quantity range')
    for group in GROUPS:
        v = primary[primary.donor_status.eq(group)]
        axes[0].scatter(v.tissue_beta_density_mm2, v.estimate, c=COLORS[group], s=42, label=group, zorder=3)
        grid = np.linspace(v.tissue_beta_density_mm2.min(), v.tissue_beta_density_mm2.max(), 100)
        xx = pd.DataFrame({'Intercept': np.ones(len(grid)), 'Aab_minus_T1D': float(group == 'Aab+'), 'beta_quantity': grid-midpoint})
        axes[0].plot(grid, fit.predict(xx), c=COLORS[group], lw=1.3)
        for r in v[v.tissue_beta_density_mm2.between(lo, hi)].itertuples():
            axes[0].annotate(str(r.case_id), (r.tissue_beta_density_mm2, r.estimate), xytext=(4, 6), textcoords='offset points', fontsize=8)
    axes[0].set(xlabel='Sampled tissue β-cell density (cells/mm²)', ylabel='Coverage coefficient\n(immune cells/mm² per percentage point)', title='A  All donors: β-quantity adjustment')
    axes[0].legend(frameon=False, fontsize=8)
    for i, group in enumerate(GROUPS):
        v = four[four.donor_status.eq(group)].sort_values('case_id')
        yy = v.estimate.to_numpy(); mean = yy.mean()
        axes[1].scatter(i + np.linspace(-.08, .08, len(v)), yy, c=COLORS[group], s=45, zorder=3)
        axes[1].plot([i-.16, i+.16], [mean, mean], color='#222', lw=1.3)
        for x, r in zip(i + np.linspace(-.08, .08, len(v)), v.itertuples()):
            axes[1].annotate(str(r.case_id), (x, r.estimate), xytext=(5, 2), textcoords='offset points', fontsize=8)
    axes[1].set(xticks=[0,1], xticklabels=['Aab+', 'T1D'], xlim=(-.5,1.5),
                ylabel='Coverage coefficient\n(immune cells/mm² per percentage point)', title='B  Four donors in shared ranges')
    named = [('primary_ANCOVA', 'All donors'), ('common_object_ranges', 'Common object ranges')]
    selected = tests[tests.object_class.eq(cls)].set_index('analysis')
    for i, (key, label) in enumerate(named):
        r = selected.loc[key]
        axes[2].errorbar(r.estimate, i, xerr=[[r.estimate-r.lower], [r.upper-r.estimate]], fmt='o', color='#333', capsize=4)
        if stars(r.p_adjusted): axes[2].annotate(stars(r.p_adjusted), (r.upper, i), xytext=(5,0), textcoords='offset points', va='center')
    axes[2].axvline(0, color='#999', ls='--', lw=.8)
    axes[2].set(yticks=range(len(named)), yticklabels=[x[1] for x in named], xlabel='Aab+ − T1D coverage coefficient\n(95% confidence interval)', title='C  β-quantity-adjusted contrasts', ylim=(-.5,1.5))
    axes[2].invert_yaxis()
    for ax in axes[:2]: ax.axhline(0, color='#999', ls='--', lw=.8)
    title = CLASSES[cls] + ': matrix association and sampled β-cell quantity'
    fig.suptitle(title, fontsize=15)
    detail = []
    for key in ['primary_ANCOVA', 'common_object_ranges', 'four_donor_joint_range', 'interaction_diagnostic']:
        r = selected.loc[key]
        detail.append(f'{key}: n={int(r.n_donors)} donors, estimate={r.estimate:.6g}, 95% CI [{r.lower:.6g}, {r.upper:.6g}], t({r.df2:.6g})={r.statistic:.6g}, raw p={r.p_value:.6g}, BH p={r.p_adjusted:.6g}.')
    legend = ('A. Each point is one donor: 7 Aab+ and 6 T1D. Each donor coefficient comes from ordinary within-donor regression of core immune density (cells/mm²) on ColIV boundary coverage (%) and ln(1 + peri immune density), without donor-specific variance scaling. '
        f'The gray band is the observed shared sampled β-density range {lo:.4g}–{hi:.4g} cells/mm²; the four donors within that range are labeled. '
        f'The primary ordinary donor ANCOVA uses all 13 donors, with disease and β density centered at {midpoint:.4g} cells/mm²; residual df=10. '
        'Its parallel fitted lines assume a common linear β-quantity relationship and stop at each group’s observed range. The disease contrast is model-adjusted, not a matched-pair estimate. '
        f'B. The original four-donor joint-range sensitivity contains 2 donors per group and {support["four_donor_n_objects"]} objects; points are donor slopes and black marks are group means. '
        'Its group comparison is Welch’s t test, with no additional donor β covariate; its complete contrast interval is reported below. C. The primary adjusted contrast and all-donor common-object-range adjusted sensitivity are displayed with their 95% confidence intervals. '
        f'The common-object-range sensitivity retains {support["common_object_n"]} objects; its zero-response donor IDs are {support["common_range_constant_response_donors"]}. '
        'A separate disease-by-β-quantity interaction diagnostic is reported without selecting the primary model from its p value. BH correction is across two physical classes separately for each named analysis. Asterisks indicate adjusted p<.05 (*), <.01 (**), or <.001 (***). '
        'All tests use donors as independent units. App UMAP, pseudotime and composition-state context for these measured objects is shown with the matrix-coverage figures; it does not supply additional independent observations. ' + ' '.join(detail))
    save(fig, cls, title, cls + '_matrix_beta_quantity', legend)


def h10(d):
    # Reuse the already approved models and clinical figures in an isolated output root.
    previous.OUT = OUT
    previous.MANIFEST = []
    previous.state_profiles = lambda _: None
    tests = previous.h10(d)
    for r in previous.MANIFEST:
        r['legend'] += ' This approved clinical model was rerun unchanged on 6 November 2026; no new score weights, feature selection, or outcome-derived thresholds were introduced.'
        Path(r['legend_path']).write_text(r['legend'] + '\n')
        MANIFEST.append(r)
    before = pd.read_csv(OLD / 'statistics/h10_tests.csv').sort_values('analysis')
    now = tests.sort_values('analysis')
    cols = ['estimate', 'lower', 'upper', 'statistic', 'p_value', 'p_adjusted']
    np.testing.assert_allclose(now[cols], before[cols], atol=1e-8, rtol=1e-8)
    NUMERIC.append({'analysis': 'H10_unchanged_approved_tests', 'max_difference': float(np.max(abs(now[cols].to_numpy()-before[cols].to_numpy())))})
    for stem in ['clinical', 'clinical_disease_conditioned']:
        a = pd.read_csv(OUT / 'data' / ('h10_' + stem + '_held_out_predictions.csv')).sort_values('case_id')
        b = pd.read_csv(OLD / 'data' / ('h10_' + stem + '_held_out_predictions.csv')).sort_values('case_id')
        num = a.select_dtypes(include=np.number).columns
        np.testing.assert_allclose(a[num], b[num], atol=1e-9, rtol=1e-10)
        NUMERIC.append({'analysis': 'H10_' + stem + '_held_out_predictions', 'max_difference': float(np.max(abs(a[num].to_numpy()-b[num].to_numpy())))})
    return tests


def main():
    setup(); d = verify_sources()
    h9_tests = h9(d); h10_tests = h10(d)
    tests = pd.concat([h9_tests, h10_tests], ignore_index=True)
    assert np.isfinite(tests[['estimate', 'lower', 'upper', 'p_value', 'p_adjusted']].to_numpy(float)).all()
    tests.to_csv(OUT / 'statistics/tests.csv', index=False)
    primary = tests[(tests.hypothesis.eq('H9') & tests.analysis.eq('primary_ANCOVA') & tests.object_class.eq('Islet')) |
                    (tests.hypothesis.eq('H10') & tests.analysis.eq('clinical'))]
    primary.to_csv(OUT / 'primary_comparisons.csv', index=False)
    (OUT / 'figure_manifest.json').write_text(json.dumps(MANIFEST, indent=2, ensure_ascii=False) + '\n')
    methods = [
        'Current accepted 20-donor component-v2 measurements are reused without retyping, annotation changes or pipeline rebuilding. Physical islets and endocrine clusters remain separate.',
        'H9 correction: the primary donor model uses all 13 Aab+/T1D donors rather than first discarding every donor outside the overlapping beta-density interval. Their within-donor H2 slopes are in common physical units: core immune cells/mm² per percentage-point ColIV coverage, conditioned on ln(1 + peri immune cells/mm²). Inputs are centered, not variance-standardized. The ordinary donor ANCOVA is slope ~ disease + sampled tissue beta density; beta density is centered at the midpoint of its observed group-range intersection. This is a model-adjusted comparison under a common linear beta-quantity relationship, not matching. The observed overlap and all donor points are shown, and fitted lines stop at each group observed range.',
        'H9 sensitivities: retain all 13 donors but restrict objects to the observed group intersections for ColIV coverage, peri immune density and 20–100 micrometer field immune density, then repeat the ANCOVA; retain the original four donors and original joint object ranges but replace the prior three-parameter donor model with a two-group Welch t test. A separately fitted disease-by-beta-quantity interaction is reported as a diagnostic without choosing the primary model by its p value. All-zero core immune responses yield a descriptive zero slope where the design is full rank; those donor IDs are explicitly recorded. BH correction uses two planned physical-class comparisons separately for each named analysis.',
        'H10 is rerun unchanged using the approved nested ordinary model of natural-log measured C-peptide in 19 donors: baseline sampled tissue beta density, age, admission glucose; augmented adds the fixed score 0.5 × [z(mean ColIV coverage) − z(mean core immune fraction)]. The mean score components retain their original 3,639-object aggregation. Leave-one-donor-out prediction refits all scaling on the other 18 donors. Model F tests and held-out prediction errors are separate reported quantities. Disease indicators are included in a sensitivity; the approved censored-normal likelihood includes all 20 donors with or without disease indicators. The below-limit donor contributes probability below 0.02 ng/mL, never a fabricated measured concentration. The primary F test is one test; three sensitivities have their separate BH family.',
        'Method precedent: ordinary regression and ANCOVA appear in local Drotar2025 (PDF pp7,19) and Heide (p23); Welch tests are represented in the local Seay study (p17). Clinical nested regression, held-out prediction and censored sensitivity were explicitly approved previously. No new statistical method, post hoc meaningful-effect cutoff, score optimization or equivalence test is introduced.',
        'Only calculated comparisons are plotted, including nonsignificant comparisons. Exact estimates, confidence intervals, tests, donor counts and adjustment families accompany the figures and statistical table. General beta-density disease panels and composition-state heatmaps are not repeated. No biological interpretation or if–then branch is assigned; no Prism export is made.'
    ]
    (OUT / 'methods.txt').write_text('\n\n'.join(methods) + '\n')
    execution = [
        {'hypothesis': 'H9', 'component': 'Model-adjusted Aab+ versus T1D coverage association', 'execution': 'All13 donor ANCOVA in common physical units; shared-range support explicitly displayed', 'biological_branch': 'Not assigned'},
        {'hypothesis': 'H9', 'component': 'Joint local-exposure ranges and restricted beta-range comparison', 'execution': 'Separate all13 common-object sensitivity and four-donor Welch sensitivity; interaction diagnostic does not select the main model', 'biological_branch': 'Not assigned'},
        {'hypothesis': 'H10', 'component': 'Approved nested regression, held-out errors, proper censoring', 'execution': 'Rerun unchanged and verified against previous calculations', 'biological_branch': 'Not assigned'},
        {'hypothesis': 'H9/H10', 'component': 'Original if meaningful effect excluded', 'execution': 'No equivalence or effect-exclusion claim; no post hoc effect threshold', 'biological_branch': 'Not assigned'}
    ]
    (OUT / 'execution_audit.json').write_text(json.dumps(execution, indent=2) + '\n')
    validation = {'status': 'passed', 'calculated_tests': len(tests), 'figures': len(MANIFEST), 'primary_H9_n': 13,
        'H9_shared_sensitivity_n': 4, 'H10_measured_n': 19, 'H10_censored_sensitivity_n': 20,
        'numerical_checks': NUMERIC, 'original_scientific_outputs_modified': False, 'Prism_exports': 0}
    (OUT / 'validation.json').write_text(json.dumps(validation, indent=2) + '\n')
    print(tests[['hypothesis','analysis','object_class','n_donors','estimate','lower','upper','df2','p_value','p_adjusted']].to_string(index=False))


if __name__ == '__main__':
    main()
