#!/usr/bin/env python3
"""Read saved H9/H10 measurements; audit unchanged regression specifications.

All outputs are separate from scientific input/results. Additional diagnostic
methods are opt-in and require the recorded authorization supplied by the root
task. No valid donor is removed from the primary analysis.
"""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_residual_h9_h10_mpl')
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import h10_approved_models_20261026 as clinical
from residual_influence_common_20261106 import regression_diagnostics

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'output/revised_hypotheses_20261106/h9_h10'
OUT = ROOT / 'output/residual_influence_20261106/h9_h10'
COLORS = {'ND': '#377eb8', 'Aab+': '#c26736', 'T1D': '#34854f'}
CLASSES = {'Islet': 'Islets', 'EndocrineCluster': 'Endocrine clusters'}
MANIFEST = []
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'svg.fonttype': 'none'})


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n')


def setup():
    for folder in ['audit', 'data', 'statistics', 'figures']:
        (OUT / folder).mkdir(parents=True, exist_ok=True)
    inputs = [SOURCE / p for p in [
        'data/donor_inputs.csv', 'statistics/h9_donor_coefficients.csv',
        'statistics/h9_tests.csv', 'statistics/h10_tests.csv',
        'audit/h9_support.json', 'audit/h10/analysis_specification.json',
        'data/h10_clinical_coefficients.csv',
        'data/h10_clinical_disease_conditioned_coefficients.csv',
        'data/h10_clinical_held_out_predictions.csv',
        'data/h10_clinical_disease_conditioned_held_out_predictions.csv',
        'data/h10_clinical_held_out_error_by_group.csv',
        'data/h10_clinical_disease_conditioned_held_out_error_by_group.csv',
        'data/h10_T1D_observations_predictions.csv',
        'audit/h10/data/clinical_fitted_values.csv',
        'audit/h10/data/clinical_disease_conditioned_fitted_values.csv',
        'audit/h10/data/censored_model_coefficients.csv',
        'audit/h10/data/censored_model_diagnostics.csv',
        'audit/h10/data/censored_likelihood_comparisons.csv',
    ]]
    records = [{'path': str(p), 'sha256': sha(p)} for p in inputs]
    write_json(OUT / 'audit/source_manifest.json', records)
    return records


def h9_design(d, midpoint, interaction=False):
    x = pd.DataFrame({'Intercept': np.ones(len(d)),
                      'Aab_minus_T1D': d.donor_status.eq('Aab+').to_numpy(float),
                      'beta_quantity': d.tissue_beta_density_mm2.to_numpy() - midpoint},
                     index=d.index)
    if interaction:
        x['disease_by_beta'] = x.Aab_minus_T1D * x.beta_quantity
    return x


def reconstruct():
    """No influence, leverage, robust covariance, or Q-Q calls are made here."""
    models, validation = [], []
    slopes = pd.read_csv(SOURCE / 'statistics/h9_donor_coefficients.csv')
    tests = pd.read_csv(SOURCE / 'statistics/h9_tests.csv')
    supports = {d['object_class']: d for d in json.loads((SOURCE / 'audit/h9_support.json').read_text())}
    for cls in CLASSES:
        for analysis, variant, interaction in [
                ('primary_ANCOVA', 'full_H2_source', False),
                ('common_object_ranges', 'common_object_ranges', False),
                ('interaction_diagnostic', 'full_H2_source', True)]:
            d = slopes[(slopes.object_class == cls) & (slopes.variant == variant)].sort_values('case_id').reset_index(drop=True)
            midpoint = supports[cls]['beta_midpoint']
            x = h9_design(d, midpoint, interaction)
            fit = sm.OLS(d.estimate, x).fit()
            target = 'disease_by_beta' if interaction else 'Aab_minus_T1D'
            ref = tests[(tests.object_class == cls) & (tests.analysis == analysis)].iloc[0]
            ci = fit.conf_int().loc[target]
            current = np.array([fit.params[target], ci.iloc[0], ci.iloc[1], fit.pvalues[target]])
            expected = ref[['estimate', 'lower', 'upper', 'p_value']].to_numpy(float)
            np.testing.assert_allclose(current, expected, rtol=1e-10, atol=1e-9)
            meta = dict(hypothesis='H9', object_class=cls, analysis=analysis,
                        model='donor_ANCOVA', model_id=f'H9_{cls}_{analysis}', target=target,
                        primary=analysis == 'primary_ANCOVA')
            models.append(dict(meta=meta, data=d, x=x, y=d.estimate, fit=fit,
                               midpoint=midpoint, interaction=interaction))
            validation.append(dict(**meta, maximum_reconstruction_error=float(np.max(abs(current - expected))),
                                   n_donors=len(d), residual_df=float(fit.df_resid), full_rank=True))
    donors = pd.read_csv(SOURCE / 'data/donor_inputs.csv').sort_values('case_id').reset_index(drop=True)
    assert donors.case_id.is_unique and len(donors) == 20
    donors['log_c_peptide'] = np.log(donors.C_peptide_ng_mL)
    measured = donors[~donors.C_peptide_censored].copy().reset_index(drop=True)
    assert len(measured) == 19 and measured.donor_status.eq('T1D').sum() == 5
    h10tests = pd.read_csv(SOURCE / 'statistics/h10_tests.csv')
    for disease in [False, True]:
        label = 'clinical_disease_conditioned' if disease else 'clinical'
        coefficients = pd.read_csv(SOURCE / f'data/h10_{label}_coefficients.csv')
        values = pd.read_csv(SOURCE / f'audit/h10/data/{label}_fitted_values.csv')
        fits = {}
        for augmented in [False, True]:
            model = 'augmented' if augmented else 'baseline'
            x, _ = clinical.design(measured, measured, augmented, disease)
            fit = sm.OLS(measured.log_c_peptide, x).fit()
            fits[model] = fit
            ref = coefficients[coefficients.model == model].set_index('term').loc[x.columns]
            np.testing.assert_allclose(fit.params, ref.estimate, atol=1e-12, rtol=1e-12)
            refvalues = values[values.model == model].set_index('case_id').loc[measured.case_id]
            np.testing.assert_allclose(fit.fittedvalues, refvalues.fitted, atol=1e-12, rtol=1e-12)
            np.testing.assert_allclose(fit.resid, refvalues.residual, atol=1e-12, rtol=1e-12)
            meta = dict(hypothesis='H10', object_class='Donor', analysis=label,
                        model=model, model_id=f'H10_{label}_{model}',
                        target='spatial_score' if augmented else 'tissue_beta_density_mm2_z',
                        primary=not disease)
            models.append(dict(meta=meta, data=measured, x=x, y=measured.log_c_peptide,
                               fit=fit, disease=disease, augmented=augmented))
            validation.append(dict(**meta, maximum_reconstruction_error=float(np.max(abs(fit.params - ref.estimate))),
                                   n_donors=len(measured), residual_df=float(fit.df_resid), full_rank=True))
        f, p, dfnum = fits['augmented'].compare_f_test(fits['baseline'])
        ref = h10tests[h10tests.analysis == label].iloc[0]
        np.testing.assert_allclose([f, p, dfnum, fits['augmented'].df_resid],
                                   [ref.statistic, ref.p_value, ref.df1, ref.df2], atol=1e-12, rtol=1e-12)
    pd.DataFrame(validation).to_csv(OUT / 'audit/model_reconstruction.csv', index=False)
    return models, donors


def basic_residuals(models):
    observations, summaries, by_group = [], [], []
    for m in models:
        meta, d, fit = m['meta'], m['data'], m['fit']
        residual = np.asarray(fit.resid)
        q = d[['case_id', 'donor_status']].copy()
        for k, v in meta.items():
            q[k] = v
        q['observed'] = np.asarray(m['y'])
        q['fitted'] = np.asarray(fit.fittedvalues)
        q['residual'] = residual
        q['squared_residual'] = residual**2
        observations.append(q)
        normal = stats.shapiro(residual)
        summaries.append(dict(**meta, n_donors=len(d), n_parameters=int(fit.df_model + 1),
                              residual_df=float(fit.df_resid), residual_mean=float(residual.mean()),
                              residual_sd=float(residual.std(ddof=1)),
                              residual_rmse=float(np.sqrt(np.mean(residual**2))),
                              residual_min=float(residual.min()), residual_max=float(residual.max()),
                              shapiro_W=float(normal.statistic), shapiro_p=float(normal.pvalue)))
        for group, part in q.groupby('donor_status'):
            by_group.append(dict(**meta, donor_status=group, n_donors=len(part),
                                 mean_residual=float(part.residual.mean()),
                                 residual_sd=float(part.residual.std(ddof=1)),
                                 residual_rmse=float(np.sqrt(part.squared_residual.mean()))))
    pd.concat(observations, ignore_index=True).to_csv(OUT / 'data/model_residuals.csv', index=False)
    pd.DataFrame(summaries).to_csv(OUT / 'statistics/residual_summary.csv', index=False)
    pd.DataFrame(by_group).to_csv(OUT / 'statistics/residual_summary_by_disease.csv', index=False)


def heldout(data, disease):
    """Re-fit all preprocessing in every fold; never reuse full-fit scales."""
    predictions = []
    label = 'clinical_disease_conditioned' if disease else 'clinical'
    for case in data.case_id:
        train = data[data.case_id != case]
        test = data[data.case_id == case]
        row = dict(case_id=int(case), donor_status=test.donor_status.iloc[0], analysis=label,
                   observed=float(test.log_c_peptide.iloc[0]), training_donors=len(train))
        for augmented in [False, True]:
            model = 'augmented' if augmented else 'baseline'
            x, _ = clinical.design(train, train, augmented, disease)
            xt, _ = clinical.design(train, test, augmented, disease)
            assert case not in train.case_id.to_numpy() and np.linalg.matrix_rank(x) == x.shape[1]
            fit = sm.OLS(train.log_c_peptide, x).fit()
            pred = float(fit.predict(xt).iloc[0])
            row[model + '_prediction'] = pred
            row[model + '_error'] = pred - row['observed']
            row[model + '_squared_error'] = row[model + '_error']**2
        row['augmented_minus_baseline_squared_error'] = row['augmented_squared_error'] - row['baseline_squared_error']
        predictions.append(row)
    return pd.DataFrame(predictions)


def prediction_reconstruction(donors):
    measured = donors[~donors.C_peptide_censored].copy()
    tables, errors, validations = [], [], []
    for disease in [False, True]:
        pred = heldout(measured, disease)
        label = 'clinical_disease_conditioned' if disease else 'clinical'
        ref = pd.read_csv(SOURCE / f'data/h10_{label}_held_out_predictions.csv').set_index('case_id').loc[pred.case_id]
        for col in ['baseline_prediction', 'augmented_prediction', 'baseline_error', 'augmented_error']:
            np.testing.assert_allclose(pred[col], ref[col], atol=1e-12, rtol=1e-12)
            validations.append(dict(analysis=label, column=col,
                                    maximum_reconstruction_error=float(np.max(abs(pred[col].to_numpy() - ref[col].to_numpy())))))
        tables.append(pred)
        for group, part in [('All', pred)] + list(pred.groupby('donor_status')):
            for model in ['baseline', 'augmented']:
                errors.append(dict(analysis=label, donor_status=group, model=model, n_donors=len(part),
                                   rmse=float(np.sqrt(part[model + '_squared_error'].mean())),
                                   mae=float(part[model + '_error'].abs().mean())))
    pd.concat(tables, ignore_index=True).to_csv(OUT / 'data/h10_held_out_predictions.csv', index=False)
    pd.DataFrame(errors).to_csv(OUT / 'statistics/h10_held_out_error_by_group.csv', index=False)
    pd.DataFrame(validations).to_csv(OUT / 'audit/held_out_reconstruction.csv', index=False)


def donor_omissions(models, donors):
    """Uniform leave-one-donor-out sensitivity, never a revised primary set."""
    coefficients, scaling, support = [], [], []
    for m in models:
        d, meta, fit = m['data'], m['meta'], m['fit']
        target = meta['target']
        for case in d.case_id:
            train = d[d.case_id != case].copy()
            group = d.loc[d.case_id == case, 'donor_status'].iloc[0]
            if meta['hypothesis'] == 'H9':
                x = h9_design(train, m['midpoint'], m['interaction'])
                response = train.estimate
                ranges = train.groupby('donor_status').tissue_beta_density_mm2.agg(['min', 'max'])
                lo, hi = float(ranges['min'].max()), float(ranges['max'].min())
                inside = train.tissue_beta_density_mm2.between(lo, hi)
                support.append(dict(**meta, omitted_case_id=int(case), omitted_group=group,
                                    overlap_lower=lo, overlap_upper=hi, overlap_exists=lo <= hi,
                                    n_Aab_overlap=int((inside & train.donor_status.eq('Aab+')).sum()),
                                    n_T1D_overlap=int((inside & train.donor_status.eq('T1D')).sum())))
            else:
                x, sc = clinical.design(train, train, m['augmented'], m['disease'])
                response = train.log_c_peptide
                sc = sc.assign(**meta, omitted_case_id=int(case))
                scaling.append(sc)
            assert np.linalg.matrix_rank(x) == x.shape[1]
            subfit = sm.OLS(response, x).fit()
            ci = subfit.conf_int().loc[target]
            coefficients.append(dict(**meta, omitted_case_id=int(case), omitted_group=group,
                                     remaining_donors=len(train), residual_df=float(subfit.df_resid),
                                     estimate=float(subfit.params[target]), SE=float(subfit.bse[target]),
                                     lower=float(ci.iloc[0]), upper=float(ci.iloc[1]),
                                     p_value=float(subfit.pvalues[target]),
                                     full_estimate=float(fit.params[target]),
                                     coefficient_change=float(subfit.params[target] - fit.params[target]),
                                     full_sample_scaling_reused=False if meta['hypothesis'] == 'H10' else None))
    pd.DataFrame(coefficients).to_csv(OUT / 'statistics/donor_omission_coefficients.csv', index=False)
    pd.DataFrame(support).to_csv(OUT / 'data/h9_donor_omission_support.csv', index=False)
    pd.concat(scaling, ignore_index=True).to_csv(OUT / 'audit/h10_donor_omission_scaling.csv', index=False)

    measured = donors[~donors.C_peptide_censored].copy()
    all_predictions, performance = [], []
    for disease in [False, True]:
        for omitted in measured.case_id:
            reduced = measured[measured.case_id != omitted]
            pred = heldout(reduced, disease)
            assert pred.training_donors.eq(17).all() and len(pred) == 18
            pred['omitted_case_id'] = int(omitted)
            pred['omitted_group'] = measured.loc[measured.case_id == omitted, 'donor_status'].iloc[0]
            all_predictions.append(pred)
            for group, part in [('All', pred)] + list(pred.groupby('donor_status')):
                br = float(np.sqrt(part.baseline_squared_error.mean()))
                ar = float(np.sqrt(part.augmented_squared_error.mean()))
                bm, am = float(part.baseline_error.abs().mean()), float(part.augmented_error.abs().mean())
                performance.append(dict(analysis=pred.analysis.iloc[0], omitted_case_id=int(omitted),
                                        omitted_group=pred.omitted_group.iloc[0], evaluation_group=group,
                                        n_evaluated_donors=len(part), training_donors=17,
                                        baseline_rmse=br, augmented_rmse=ar, augmented_minus_baseline_rmse=ar-br,
                                        baseline_mae=bm, augmented_mae=am, augmented_minus_baseline_mae=am-bm))
    pd.concat(all_predictions, ignore_index=True).to_csv(OUT / 'data/h10_reduced_cohort_held_out_predictions.csv', index=False)
    pd.DataFrame(performance).to_csv(OUT / 'statistics/h10_reduced_cohort_prediction_error.csv', index=False)


def shared_diagnostics(models, extended):
    summaries, observations, deletion, coefficients = [], [], [], []
    for m in models:
        a, b, c, d = regression_diagnostics(m['y'], m['x'],
                                           labels=m['data'][['case_id', 'donor_status']],
                                           meta=m['meta'], target=m['meta']['target'], extended=extended)
        summaries.append(a); observations.append(b); coefficients.append(d)
        if len(c):
            deletion.append(c)
    pd.DataFrame(summaries).to_csv(OUT / 'statistics/shared_model_diagnostics.csv', index=False)
    pd.concat(observations, ignore_index=True).to_csv(OUT / 'data/shared_diagnostic_observations.csv', index=False)
    pd.concat(coefficients, ignore_index=True).to_csv(OUT / 'statistics/model_coefficients.csv', index=False)
    if deletion:
        pd.concat(deletion, ignore_index=True).to_csv(OUT / 'data/fixed_design_donor_deletion.csv', index=False)
    return pd.DataFrame(summaries), pd.concat(observations, ignore_index=True)


def robust_comparisons(summary):
    rows = []
    old = pd.read_csv(SOURCE / 'statistics/h9_tests.csv')
    for r in summary[summary.hypothesis == 'H9'].itertuples():
        prior = old[(old.analysis == r.analysis) & (old.object_class == r.object_class)].iloc[0]
        rows.append(dict(hypothesis='H9', analysis=r.analysis, object_class=r.object_class,
                         method='HC3 covariance, coefficient t test', comparison=prior.comparison,
                         n_donors=r.n, residual_df=r.residual_df, estimate=r.estimate,
                         SE=r.HC3_SE, statistic=r.estimate/r.HC3_SE,
                         statistic_type='t', df1=1, df2=r.residual_df,
                         lower=r.HC3_lower, upper=r.HC3_upper, p_value=r.HC3_p,
                         ordinary_lower=prior.lower, ordinary_upper=prior.upper,
                         ordinary_p=prior.p_value, ordinary_p_adjusted=prior.p_adjusted))
    h9 = pd.DataFrame(rows)
    for _, ix in h9.groupby('analysis').groups.items():
        assert len(ix) == 2
        h9.loc[ix, 'p_adjusted'] = multipletests(h9.loc[ix, 'p_value'], method='fdr_bh')[1]
    h9['adjustment_family'] = 'Two physical classes within the named HC3 analysis'
    old10 = pd.read_csv(SOURCE / 'statistics/h10_tests.csv')
    h10 = []
    for prior in old10.itertuples():
        ordinary = prior.analysis in ['clinical', 'clinical_disease_conditioned']
        if ordinary:
            r = summary[(summary.hypothesis == 'H10') & (summary.analysis == prior.analysis) & (summary.model == 'augmented')].iloc[0]
            lower, upper, p = r.HC3_lower, r.HC3_upper, r.HC3_p
            method = 'HC3 covariance, added-score t test (equivalent one-term Wald F)'
            statistic = r.estimate / r.HC3_SE
            se = r.HC3_SE
            wald_f = statistic**2
            np.testing.assert_allclose(stats.f.sf(wald_f, 1, r.residual_df), p, atol=1e-12)
        else:
            lower, upper, p = prior.lower, prior.upper, prior.p_value
            method = 'Retained unchanged censored likelihood-ratio test'
            statistic, se, wald_f = prior.statistic, np.nan, np.nan
        h10.append(dict(hypothesis='H10', analysis=prior.analysis, object_class='Donor',
                        method=method, comparison='Addition of fixed spatial score', n_donors=prior.n_donors,
                        residual_df=prior.df2, estimate=prior.estimate, lower=lower, upper=upper,
                        SE=se, statistic=statistic, statistic_type='t' if ordinary else 'likelihood ratio chi-squared',
                        df1=1, df2=prior.df2, equivalent_wald_F=wald_f,
                        ordinary_statistic=prior.statistic,
                        ordinary_statistic_type='Nested OLS partial F' if ordinary else 'likelihood ratio chi-squared',
                        p_value=p, ordinary_lower=prior.lower, ordinary_upper=prior.upper,
                        ordinary_p=prior.p_value, ordinary_p_adjusted=prior.p_adjusted))
    h10 = pd.DataFrame(h10)
    primary = h10.analysis == 'clinical'
    h10.loc[primary, 'p_adjusted'] = h10.loc[primary, 'p_value']
    h10.loc[primary, 'adjustment_family'] = 'Single approved primary, HC3 uncertainty companion'
    h10.loc[~primary, 'p_adjusted'] = multipletests(h10.loc[~primary, 'p_value'], method='fdr_bh')[1]
    h10.loc[~primary, 'adjustment_family'] = 'Three approved sensitivity slots: HC3 disease-conditioned ordinary model plus two retained censored likelihood tests'
    result = pd.concat([h9, h10], ignore_index=True)
    result.to_csv(OUT / 'statistics/ordinary_and_HC3_comparisons.csv', index=False)
    return result


def save_figure(fig, hypothesis, title, stem, legend, object_class='Donor'):
    png = OUT / 'figures' / (stem + '.png')
    fig.savefig(png, dpi=190, bbox_inches='tight', facecolor='white')
    fig.savefig(png.with_suffix('.svg'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    leg = png.with_name(stem + '_legend.txt')
    leg.write_text(legend + '\n')
    MANIFEST.append(dict(hypothesis=hypothesis, title=title, path=str(png),
                         svg=str(png.with_suffix('.svg')), legend_path=str(leg), legend=legend,
                         object_class=object_class))


def diagnostic_panel(ax, part, summary, kind):
    colors = part.donor_status.map(COLORS)
    if kind == 'residual':
        ax.scatter(part.fitted, part.residual, c=colors, s=35)
        ax.axhline(0, color='#777777', lw=.8, linestyle='--')
        label_indices = set(part.residual.abs().nlargest(3).index)
        if 'cook_flag' in part:
            label_indices.update(part.index[part.cook_flag | part.leverage_flag])
        for r in part.loc[sorted(label_indices)].itertuples():
            ax.annotate(str(r.case_id), (r.fitted, r.residual), xytext=(3, 3), textcoords='offset points', fontsize=7)
        ax.set(xlabel='Fitted value', ylabel='Observed − fitted', title='Residuals versus fitted values')
    elif kind == 'QQ':
        order = np.argsort(part.standardized_residual.to_numpy())
        residual = part.standardized_residual.to_numpy()[order]
        theoretical = stats.norm.ppf((np.arange(len(part)) + .5) / len(part))
        ax.scatter(theoretical, residual, c=colors.to_numpy()[order], s=35)
        lo = min(theoretical.min(), residual.min()); hi = max(theoretical.max(), residual.max())
        ax.plot([lo, hi], [lo, hi], color='#777777', lw=.8, linestyle='--')
        for i in [0, len(order)-1]:
            ax.annotate(str(part.iloc[order[i]].case_id), (theoretical[i], residual[i]), xytext=(3, 3), textcoords='offset points', fontsize=8)
        ax.set(xlabel='Normal theoretical quantile', ylabel='Standardized residual', title='Normal Q–Q plot')
    elif kind == 'cook':
        idx = np.arange(len(part))
        ax.vlines(idx, 0, part.cooks_distance, color=colors, lw=1.3)
        ax.scatter(idx, part.cooks_distance, c=colors, s=28)
        ax.axhline(4/len(part), color='#777777', lw=.8, linestyle='--')
        ax.set(xticks=idx, xticklabels=part.case_id.astype(str), xlabel='Donor', ylabel="Cook's distance", title='Donor influence')
        ax.tick_params(axis='x', labelrotation=60, labelsize=7)
    else:
        for i, group in enumerate(['ND', 'Aab+', 'T1D']):
            q = part[part.donor_status == group]
            ax.scatter(np.repeat(i, len(q)), q.residual, color=COLORS[group], s=35)
        ax.axhline(0, color='#777777', lw=.8, linestyle='--')
        ax.set(xticks=range(3), xticklabels=['ND', 'Aab+', 'T1D'], ylabel='Observed − fitted', title='Residuals by disease')


def diagnostic_figures(summary, obs, extended):
    selected = [
        ('H9', 'Matrix-association model residuals', 'h9_primary_residuals',
         [f'H9_{cls}_primary_ANCOVA' for cls in CLASSES], ['Islets', 'Endocrine clusters']),
        ('H10', 'C-peptide model residuals', 'h10_primary_residuals',
         ['H10_clinical_baseline', 'H10_clinical_augmented'], ['Baseline', 'Baseline + fixed score']),
        ('H10', 'C-peptide model residuals with disease covariates', 'h10_disease_residuals',
         ['H10_clinical_disease_conditioned_baseline', 'H10_clinical_disease_conditioned_augmented'],
         ['Baseline + disease', 'Baseline + disease + fixed score'])]
    for hypothesis, title, stem, ids, labels in selected:
        kinds = ['residual', 'QQ', 'cook'] if extended else ['residual', 'group']
        fig, axes = plt.subplots(2, len(kinds), figsize=(5.0*len(kinds), 8.0), layout='constrained')
        stats_text = []
        for row, (model_id, label) in enumerate(zip(ids, labels)):
            part = obs[obs.model_id == model_id].sort_values('case_id')
            s = summary[summary.model_id == model_id].iloc[0]
            for col, kind in enumerate(kinds):
                diagnostic_panel(axes[row, col], part, s, kind)
                axes[row, col].set_title(label + '\n' + axes[row, col].get_title())
            stats_text.append(f'{label}: n={int(s.n)}, residual df={int(s.residual_df)}, Shapiro–Wilk W={s.shapiro_W:.4g}, p={s.shapiro_p:.4g}.')
        fig.suptitle(title, fontsize=15)
        legend = ('Each point is one donor; blue ND, orange Aab+, green T1D. Residuals are observed minus full-model fitted values. '
                  'Residual panels label the three largest absolute residuals and any donors exceeding Cook’s distance 4/n or leverage 2p/n, where p includes the intercept. '
                  + ('H9 outcomes are donor-specific common-unit coverage coefficients; separate models adjust for sampled tissue β-cell density and disease. ' if hypothesis == 'H9' else
                     'C-peptide is analyzed on the natural-log scale; these fitted residuals are not held-out prediction errors. The baseline predictors and fixed score are unchanged. '))
        if extended:
            legend += ('Q–Q plots compare internally standardized residuals with normal quantiles; the dashed diagonal is a visual reference. '
                       "Cook’s distance describes the combined influence of each donor on the fitted coefficients; dashed 4/n is a reference, not a donor-exclusion rule. ")
        legend += 'Shapiro–Wilk is a descriptive assumption check; its p value is not a model-selection rule. ' + ' '.join(stats_text) + ' All valid donors remain in the primary model.'
        save_figure(fig, hypothesis, title, stem, legend, 'Separate Islet and EndocrineCluster' if hypothesis == 'H9' else 'Donor')


def omission_figures():
    coef = pd.read_csv(OUT / 'statistics/donor_omission_coefficients.csv')
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 7.5), layout='constrained')
    legend_parts = []
    for ax, cls in zip(axes, CLASSES):
        q = coef[(coef.hypothesis == 'H9') & (coef.object_class == cls) & (coef.analysis == 'primary_ANCOVA')].sort_values('omitted_case_id')
        y = np.arange(len(q))
        for j, r in enumerate(q.itertuples()):
            ax.errorbar(r.estimate, j, xerr=[[r.estimate-r.lower], [r.upper-r.estimate]], fmt='o',
                        color=COLORS[r.omitted_group], capsize=2, markersize=4)
        ax.axvline(q.full_estimate.iloc[0], color='#333333', lw=1, linestyle='--')
        ax.axvline(0, color='#aaaaaa', lw=.8)
        ax.set(yticks=y, yticklabels=q.omitted_case_id.astype(str), ylabel='Omitted donor (diagnostic only)',
               xlabel='Aab+ − T1D coverage coefficient\n(immune cells/mm² per percentage point)', title=CLASSES[cls])
        ax.invert_yaxis()
        legend_parts.append(f'{CLASSES[cls]}: full estimate {q.full_estimate.iloc[0]:.4g}; omission estimates {q.estimate.min():.4g} to {q.estimate.max():.4g}.')
    title = 'Matrix-association estimates after omitting each donor'
    fig.suptitle(title, fontsize=15)
    legend = ('Each row repeats the same disease-plus-β-quantity ANCOVA using the other 12 donors, with no donor selected for exclusion. '
              'Points and horizontal bars are the Aab+ minus T1D coefficient and ordinary 95% t confidence interval (9 residual df). '
              'Orange indicates an omitted Aab+ donor; green an omitted T1D donor. The dashed line is the complete 13-donor estimate. '
              'The original midpoint is retained for centering; this does not change the main disease coefficient. '
              'Omissions assess dependence on individual donors and do not replace the complete-cohort model. ' + ' '.join(legend_parts))
    save_figure(fig, 'H9', title, 'h9_donor_omission', legend, 'Separate Islet and EndocrineCluster')

    errors = pd.read_csv(OUT / 'statistics/h10_reduced_cohort_prediction_error.csv')
    full = pd.read_csv(OUT / 'statistics/h10_held_out_error_by_group.csv')
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.0), layout='constrained')
    parts = []
    for i, analysis in enumerate(['clinical', 'clinical_disease_conditioned']):
        for j, group in enumerate(['All', 'T1D']):
            q = errors[(errors.analysis == analysis) & (errors.evaluation_group == group)].sort_values('omitted_case_id')
            f = full[(full.analysis == analysis) & (full.donor_status == group)].set_index('model')
            full_delta = f.loc['augmented', 'rmse'] - f.loc['baseline', 'rmse']
            ax = axes[i, j]; idx = np.arange(len(q))
            ax.scatter(idx, q.augmented_minus_baseline_rmse, color=q.omitted_group.map(COLORS), s=32)
            ax.axhline(0, color='#777777', lw=.8)
            ax.axhline(full_delta, color='#333333', linestyle='--', lw=1)
            ax.set(xticks=idx, xticklabels=q.omitted_case_id.astype(str), xlabel='Omitted donor (diagnostic only)',
                   ylabel='RMSE with score − baseline RMSE\n(natural-log C-peptide)',
                   title=('Disease-conditioned' if i else 'Primary') + (' — all measured donors' if group == 'All' else ' — T1D donors'))
            ax.tick_params(axis='x', labelrotation=60, labelsize=8)
            parts.append(f'{"Disease-conditioned" if i else "Primary"}, {group}: complete-cohort difference {full_delta:.4g}; omission range {q.augmented_minus_baseline_rmse.min():.4g} to {q.augmented_minus_baseline_rmse.max():.4g}.')
    title = 'Stability of held-out prediction after omitting each donor'
    fig.suptitle(title, fontsize=15)
    legend = ('Each point first omits the indicated donor from the 19 measured donors, then repeats leave-one-donor-out prediction on all remaining 18 donors. '
              'Each inner model is trained on 17 donors with means and standard deviations recomputed solely from those 17. All 19 omissions are shown. '
              'The dashed line uses the complete 19-donor cohort, whose inner training sets contain 18 donors. Positive differences indicate greater prediction error after adding the fixed score. '
              'Colors show the omitted donor’s disease: blue ND, orange Aab+, green T1D. T1D panels evaluate five measured T1D donors, or four when a T1D donor is omitted. '
              'The censored T1D donor is not assigned a measured concentration or prediction error. Differences are descriptive stability measurements, without a significance test or confidence interval. '
              + ' '.join(parts))
    save_figure(fig, 'H10', title, 'h10_donor_omission_prediction_error', legend)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--advanced-diagnostics', action='store_true')
    parser.add_argument('--authorization-file', type=Path)
    parser.add_argument('--render-only', action='store_true')
    args = parser.parse_args()
    authorization = None
    if args.advanced_diagnostics:
        assert args.authorization_file and args.authorization_file.is_file(), 'Recorded authorization is required for additional methods.'
        authorization = json.loads(args.authorization_file.read_text())
        assert authorization.get('approved') is True, 'Additional methods were not approved.'
    if args.render_only:
        summary = pd.read_csv(OUT / 'statistics/shared_model_diagnostics.csv')
        observations = pd.read_csv(OUT / 'data/shared_diagnostic_observations.csv')
        assert bool(summary.extended_diagnostics.all()) == bool(args.advanced_diagnostics)
        if args.advanced_diagnostics:
            robust_comparisons(summary)
        diagnostic_figures(summary, observations, extended=args.advanced_diagnostics)
        omission_figures()
        write_json(OUT / 'figure_manifest.json', MANIFEST)
        validation = json.loads((OUT / 'validation.json').read_text())
        validation['script_sha256'] = sha(__file__)
        validation['rerendered_from_saved_results'] = True
        write_json(OUT / 'validation.json', validation)
        print(json.dumps({'status': 'rerendered_saved_results', 'figures': len(MANIFEST)}))
        return
    source_hashes = setup()
    spec = dict(status='Authorized residual and influence diagnostics' if args.advanced_diagnostics else 'Residual reconstruction; further methods remain authorization-gated',
                H9='Six saved donor ANCOVA models: primary, shared-object-range sensitivity and interaction diagnostic for two physical classes.',
                H10='Four saved ordinary clinical models; original 19 measured donors, baseline and fixed-score augmented with/without disease indicators.',
                residuals='Observed minus fitted; no leverage or studentization in basic summaries. Shapiro-Wilk is a diagnostic, not an automatic model-selection rule.',
                held_out='Existing leave-one-donor-out predictions independently reproduced with training-only transformations.',
                censoring='Saved 20-donor likelihood sensitivities remain unchanged; censored donor has no ordinary residual and no measured-outcome prediction error.',
                no_primary_donor_deletion=True, pipeline_rebuilt=False, Prism_exports=0,
                local_precedent='Rippa2025 local paper Statistics section: Shapiro-Wilk for normality; original hypothesis plan: leave-one-donor-out stability.',
                advanced_diagnostics_requested=bool(args.advanced_diagnostics),
                advanced_method_authorization=authorization,
                omission_scope='Every donor is omitted in turn as a diagnostic only. Reduced-cohort H10 prediction repeats every inner held-out fit with 17 training donors and training-only scaling. No primary donor deletion or weight change.')
    write_json(OUT / 'analysis_specification.json', spec)
    models, donors = reconstruct()
    basic_residuals(models)
    prediction_reconstruction(donors)
    donor_omissions(models, donors)
    summary, observations = shared_diagnostics(models, extended=args.advanced_diagnostics)
    if args.advanced_diagnostics:
        robust_comparisons(summary)
    diagnostic_figures(summary, observations, extended=args.advanced_diagnostics)
    omission_figures()
    write_json(OUT / 'figure_manifest.json', MANIFEST)
    retained = pd.read_csv(SOURCE / 'statistics/h10_tests.csv')
    retained = retained[retained.analysis.str.startswith('censored')]
    write_json(OUT / 'audit/censored_sensitivities_retained.json', dict(
        status='Unchanged properly censored likelihood models retained',
        ordinary_residual_not_defined_for_censored_case=6550,
        censor_bound_ng_mL=0.02, censor_bound_imputed=False,
        tests=json.loads(retained.to_json(orient='records')),
        note='HC3 is applied only to ordinary models. No ordinary residual, squared error, Q-Q point, or Cook distance is assigned to the censored observation.'))
    methods = (spec['H9'] + '\n\n' + spec['H10'] + '\n\n' + spec['residuals'] + '\n\n'
               + spec['omission_scope'] + '\n\n'
               + 'H9 omission models retain the fixed original centering midpoint; all remaining donors are fitted. H10 omission models repeat the same fixed score formula with scales learned from the remaining donors. '
               'H10 fixed-design influence calculations, when authorized, retain full-model scales and are distinct from the fully refitted score calculations. '
               'Clinical baseline target-coefficient diagnostics are diagnostic tables only; the H10 hypothesis test remains the added-score comparison.\n\n'
               + spec['censoring'] + '\n\n')
    if args.advanced_diagnostics:
        methods += ('Authorized extended diagnostics: internally standardized residual Q-Q plots, leverage, Cook distance and HC3 standard errors using residual-df t intervals. '
                    'References Cook>4/n and leverage>2p/n flag review only. No donor is removed because of a diagnostic value. '
                    'HC3 keeps fitted coefficients identical; independent sandwich calculations verify its covariance. '
                    'H9 HC3 BH correction retains two physical-class slots separately for each named analysis. '
                    'H10 HC3 primary is a single comparison; its disease-conditioned companion shares the existing three-sensitivity family with the two unchanged censored likelihood tests. '
                    'HC3 is a sensitivity to nonconstant residual variance, not a cure for poor overlap, a nonlinear mean relationship, sparse donors, or acquisition confounding.\n')
    (OUT / 'methods.txt').write_text(methods)
    assert all(sha(x['path']) == x['sha256'] for x in source_hashes)
    status = 'passed_extended_diagnostics' if args.advanced_diagnostics else 'passed_basic_reconstruction'
    write_json(OUT / 'validation.json', dict(status=status, models=len(models),
              source_hashes_unchanged=True, measured_clinical_donors=19, censored_donor=6550,
              training_only_prediction_scaling=True, advanced_methods_run=bool(args.advanced_diagnostics),
              reduced_cohort_held_out_rows=684, individual_ordinary_donor_omission_fits=154,
              figures=len(MANIFEST), script_sha256=sha(__file__),
              shared_utility_sha256=sha(ROOT / 'scripts/research/residual_influence_common_20261106.py')))
    print(json.dumps({'status': status, 'models': len(models), 'output': str(OUT)}))


if __name__ == '__main__':
    main()
