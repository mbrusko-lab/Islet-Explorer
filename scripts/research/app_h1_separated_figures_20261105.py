#!/usr/bin/env python3
"""Review figures for H1 repeated separately by physical endocrine object class."""
import hashlib
import html
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/h1_separated_20261105'
FIG = OUT / 'figures'
STAT = OUT / 'statistics'
GROUPS = ['ND', 'Aab+', 'T1D']
CLASSES = ['Islet', 'EndocrineCluster']
LABELS = {'Islet': 'Islets', 'EndocrineCluster': 'Endocrine clusters'}
COLORS = {'ND': '#3778a8', 'Aab+': '#c26736', 'T1D': '#34854f'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
                     'axes.titlesize': 12, 'axes.labelsize': 11})


def load(name):
    return pd.read_csv(STAT / f'h1_{name}.csv')


def clean(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(length=3)


def stars(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


def save(fig, stem, legend):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f'{stem}.png', dpi=180, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    (FIG / f'{stem}_legend.txt').write_text(legend + '\n')


def comparisons():
    donor = load('donor_coefficients')
    means = load('group_means')
    pairwise = load('welch_pairwise')
    omnibus = load('welch_omnibus')
    coordinates = []
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.3), layout='constrained',
                             gridspec_kw={'width_ratios': [1.12, 1]})
    fig.suptitle('Core immune distribution and β-cell density', fontsize=16)
    low = min(donor.standardized_beta.min(), means.lower.min())
    high = max(donor.standardized_beta.max(), means.upper.max())
    span = high - low
    difference_low = pairwise.lower.min()
    difference_high = pairwise.upper.max()
    padding = (difference_high - difference_low) * .12
    legends = []
    for row, cls in enumerate(CLASSES):
        ax, bx = axes[row]
        ds = donor[donor.object_class.eq(cls)]
        gs = means[means.object_class.eq(cls)].set_index('donor_status')
        ps = pairwise[pairwise.object_class.eq(cls)]
        omnibus_row = omnibus[omnibus.object_class.eq(cls)].iloc[0]
        ax.axhline(0, color='#888888', ls='--', lw=.9)
        for i, group in enumerate(GROUPS):
            z = ds[ds.donor_status.eq(group)].sort_values('case_id')
            xpos = i + np.linspace(-.14, .14, len(z))
            ax.scatter(xpos, z.standardized_beta, s=32, color=COLORS[group], zorder=3)
            for x, r in zip(xpos, z.itertuples()):
                coordinates.append(dict(object_class=cls, panel='donor_slopes', kind='donor',
                                        case_id=r.case_id, label=group, x=x, y=r.standardized_beta))
            r = gs.loc[group]
            ax.errorbar(i+.25, r['mean'], yerr=[[r['mean']-r.lower], [r.upper-r['mean']]],
                        color='#1f1f1f', fmt='D', ms=5, capsize=4, lw=1.4, zorder=4)
            coordinates.append(dict(object_class=cls, panel='donor_slopes', kind='group_mean',
                                    label=group, x=i+.25, y=r['mean'], lower=r.lower, upper=r.upper))
        ax.set(title=LABELS[cls], ylabel='β-cell density versus core immune fraction\n(adjusted standardized slope)',
               xticks=range(3), xticklabels=[f'{g}\n{int(gs.loc[g,"n_donors"])} donors' for g in GROUPS],
               xlim=(-.45, 2.55), ylim=(low-.12*span, high+.20*span))
        if stars(omnibus_row.p_value):
            height = high + .08*span
            ax.plot([0, 2], [height, height], c='#222222', lw=1)
            for i in range(3):
                ax.plot([i, i], [height-.025*span, height], c='#222222', lw=1)
            ax.text(1, height, stars(omnibus_row.p_value), ha='center', va='bottom')
        bx.axvline(0, color='#888888', ls='--', lw=.9)
        labels = []
        for j, r in enumerate(ps.itertuples()):
            label = f'{r.group_1} − {r.group_2}'
            labels.append(label)
            bx.errorbar(r.mean_difference, j,
                        xerr=[[r.mean_difference-r.lower], [r.upper-r.mean_difference]],
                        fmt='o', ms=6, capsize=4, color='#315c77', lw=1.4)
            if stars(r.p_BH):
                bx.annotate(stars(r.p_BH), (r.mean_difference, j), xytext=(0, 8),
                            textcoords='offset points', ha='center')
            coordinates.append(dict(object_class=cls, panel='pairwise_differences', kind='difference',
                                    label=label, x=r.mean_difference, y=j, lower=r.lower, upper=r.upper))
        bx.set(title=LABELS[cls] + ' · disease comparisons',
               xlabel='Difference in mean standardized slope\n(first group minus second)',
               yticks=range(3), yticklabels=labels, ylim=(2.5, -.5),
               xlim=(difference_low-padding, difference_high+padding))
        for axis in (ax, bx):
            clean(axis)
        legends.append(f'{LABELS[cls]}: {int(omnibus_row.n_objects):,} objects, 20 donors. '
                       f'Welch ANOVA F(2, {omnibus_row.df_den:.4f}) = {omnibus_row.F:.4f}, '
                       f'p = {omnibus_row.p_value:.6f}. ' + ' '.join(
                           f'{r.group_1} vs {r.group_2}: raw p = {r.p_value:.6f}, '
                           f'BH-adjusted p = {r.p_BH:.6f}.' for r in ps.itertuples()))
    fig.text(.30, -.012, 'Colored points: individual donors     Black diamonds and bars: mean and 95% CI',
             ha='center', fontsize=10)
    pd.DataFrame(coordinates).to_csv(OUT / 'data/h1_disease_comparison_plot_coordinates.csv', index=False)
    legend = ('Each colored point is one donor-specific adjusted association between core β-cell density '
              '(cells/mm²) and the fraction of nearby immune cells inside the core. Nearby comprises the '
              'core plus the 0–20 µm peri band outside its boundary. Islets and physical endocrine clusters '
              'are fitted separately. Controls are log core area, log peri/core area ratio, log(1 + nearby '
              'immune count), and log(1 + 20–100 µm outer-field immune density). Predictors are standardized '
              'within donor and physical class, and the response across all included objects within that class. '
              'One donor has zero β cells in all included islets and remains in the analysis. '
              'Black diamonds show equal-donor group means with individual 95% t confidence intervals. '
              'Right panels show first-minus-second mean differences with individual 95% Welch intervals. '
              'Overall significance symbols use the unadjusted Welch ANOVA p value. Pairwise symbols use '
              'BH adjustment over three disease comparisons separately in each physical class '
              '(* p < .05, ** p < .01, *** p < .001). No symbol is drawn when the relevant p value is ≥ .05. '
              'Confidence intervals are individual, not multiplicity-adjusted. ' + ' '.join(legends))
    save(fig, 'h1_separated_disease_comparisons', legend)


def measurements():
    d = pd.read_csv(OUT / 'data/h1_modeled_objects.csv')
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 7.3), sharex=True, sharey=True,
                             layout='constrained')
    fig.suptitle('Core immune distribution and β-cell density', fontsize=16)
    for row, cls in enumerate(CLASSES):
        for col, group in enumerate(GROUPS):
            ax = axes[row, col]
            q = d[d.object_class.eq(cls) & d.donor_status.eq(group)]
            ax.scatter(q.immune_localization_fraction*100, q.beta_density_mm2,
                       s=15, alpha=.33, color=COLORS[group], linewidths=0)
            ax.set_title(group)
            if col == 0:
                ax.set_ylabel(LABELS[cls] + '\nCore β-cell density (cells/mm²)')
            if row == 1:
                ax.set_xlabel('Immune cells inside the core (%)\nof core + 0–20 µm peri immune cells')
            ax.set_xlim(-3.5, 103.5)
            ax.set_xticks([0, 25, 50, 75, 100])
            ax.set_ylim(-1300, 40000)
            ax.set_yticks([0, 10000, 20000, 30000, 40000])
            ax.ticklabel_format(axis='y', style='plain', useOffset=False)
            clean(ax)
    counts = load('counts')
    legend = ('Each point is one physical endocrine object in the corresponding disease group. '
              'Top row: islets. Bottom row: endocrine clusters. Horizontal position is 100 × core immune '
              'count / (core immune count + immune count in the 0–20 µm peri band). Vertical position is '
              'core β-cell count divided by core area in mm². All panels use identical axes and retain '
              'zero counts and overlapping observations. No line or object-level significance test is fitted '
              'to this descriptive display. The disease comparisons use the donor-specific adjusted slopes '
              'shown separately. ' + ' '.join(
                  f'{LABELS[r.object_class]}, {r.donor_status}: {r.n_objects:,} objects from {r.n_donors} donors.'
                  for r in counts.itertuples()))
    save(fig, 'h1_separated_object_measurements', legend)


def review():
    chunks = ['<!doctype html><html lang="en"><meta charset="utf-8"><title>H1 by physical object class</title>',
              '<style>body{font-family:system-ui,sans-serif;max-width:1150px;margin:35px auto;padding:0 25px;'
              'line-height:1.5;color:#202b33}img{width:100%;height:auto}table{border-collapse:collapse;'
              'margin:20px 0;width:100%;font-size:14px}th,td{padding:8px 10px;text-align:left;border-bottom:1px solid #ddd}'
              'th{background:#eef2f5}figcaption{font-size:14px}h2{margin-top:38px}</style>',
              '<h1>H1 repeated separately for islets and endocrine clusters</h1>',
              '<p>November 5, 2026. Existing eligible measurements from the 20-donor component dataset. '
              'The release linkage was verified against the November 4 production receipt. '
              'A fresh live-server confirmation on November 5 was unavailable because authentication failed.</p>',
              '<p>Both classes retain all 20 donors: 7 ND, 7 Aab+, 6 T1D. Models are refitted separately '
              'using the existing donor-slope method and covariates. Standardization is repeated within '
              'each physical class. These tests compare disease states within class. They do not test '
              'an islet-versus-cluster difference.</p>']
    tables = [('Welch one-way ANOVA', 'welch_omnibus',
               ['object_class', 'n_objects', 'n_donors', 'F', 'df_num', 'df_den', 'p_value']),
              ('Pairwise Welch t-tests', 'welch_pairwise',
               ['object_class', 'group_1', 'group_2', 'mean_difference', 'lower', 'upper', 'p_value', 'p_BH']),
              ('Original rank-test comparator', 'kruskal_wallis',
               ['object_class', 'statistic', 'df', 'p_value']),
              ('Pairwise Wilcoxon rank-sum tests', 'wilcoxon_pairwise',
               ['object_class', 'group_1', 'group_2', 'statistic', 'p_value', 'p_BH']),
              ('Within-disease mean slopes and one-sample t-tests', 'conditional_slopes',
               ['object_class', 'donor_status', 'estimate', 'lower', 'upper', 'p_value', 'p_BH'])]
    for title, name, cols in tables:
        table = load(name)[cols].replace({'object_class': LABELS})
        chunks += [f'<h2>{html.escape(title)}</h2>', table.to_html(index=False, border=0, float_format=lambda x: f'{x:.6f}')]
        if 'pairwise' in name or 'conditional' in name:
            chunks.append('<p>BH adjustment covers three tests separately within each physical class. '
                          'Intervals, where shown, are individual 95% confidence intervals.</p>')
    stems = ['h1_separated_disease_comparisons', 'h1_separated_object_measurements',
             'islets_app_profiles', 'endocrine_clusters_app_profiles']
    for stem in stems:
        png = FIG / f'{stem}.png'
        legend = FIG / f'{stem}_legend.txt'
        if png.exists() and legend.exists():
            chunks.append('<figure><img src="figures/' + stem + '.png" alt="' +
                          html.escape(stem.replace('_', ' ')) + '"><figcaption>' +
                          html.escape(legend.read_text()) + '</figcaption></figure>')
    chunks += ['<h2>Methods</h2><p>' + '</p><p>'.join(html.escape(x) for x in
               (STAT / 'methods.txt').read_text().splitlines()) + '</p>', '</html>']
    (OUT / 'review.html').write_text('\n'.join(chunks))
    original = ROOT / 'output/app_hypotheses_20261104/h1_h4/data/h1_analysis_objects.csv'
    digest = lambda p: hashlib.file_digest(p.open('rb'), 'sha256').hexdigest()
    provenance = {'input': str(original), 'input_sha256': digest(original),
                  'source_release': 'pubapps-2026-11-ui-corrections-22bb011',
                  'eligible_objects': 3639, 'islets': 1219, 'endocrine_clusters': 2420,
                  'donors_in_each_class': 20, 'prism_export_created': False,
                  'statistics_sha256': {p.name: digest(p) for p in sorted(STAT.glob('*.csv'))}}
    (OUT / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')


if __name__ == '__main__':
    comparisons()
    measurements()
    review()
