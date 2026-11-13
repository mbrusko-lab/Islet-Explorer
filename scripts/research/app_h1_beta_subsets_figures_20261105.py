#!/usr/bin/env python3
"""Review-only H1 figures for islets separated by presence of accepted beta cells."""
from pathlib import Path
import html
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/h1_beta_subsets_20261105'
FIG = OUT / 'figures'
GROUPS = ['ND', 'Aab+', 'T1D']
COLORS = {'ND':'#3778a8', 'Aab+':'#c26736', 'T1D':'#34854f'}
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11, 'axes.titlesize':12})


def table(name):
    return pd.read_csv(OUT / 'statistics' / f'h1_{name}.csv')


def clean(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(length=3)


def stars(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


def save(fig, stem, legend):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f'{stem}.png', dpi=180, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    (FIG / f'{stem}_legend.txt').write_text(legend+'\n')


def comparison():
    donors = table('donor_coefficients').query('beta_subset == "beta_positive" and estimable == True')
    means = table('group_means').query('beta_subset == "beta_positive"').set_index('donor_status')
    pw = table('welch_pairwise').query('beta_subset == "beta_positive"')
    omnibus = table('welch_omnibus').query('beta_subset == "beta_positive"').iloc[0]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.3, 5.2), layout='constrained',
                                 gridspec_kw={'width_ratios':[1.15, 1]})
    fig.suptitle('Core immune distribution and β-cell density\nIslets with at least one β cell', fontsize=15)
    coords = []
    ax.axhline(0, color='#888888', lw=.9, ls='--')
    for i, g in enumerate(GROUPS):
        q = donors[donors.donor_status.eq(g)].sort_values('case_id')
        positions = i+np.linspace(-.14, .14, len(q))
        ax.scatter(positions, q.standardized_beta, color=COLORS[g], s=33, zorder=3)
        for x, r in zip(positions, q.itertuples()):
            coords.append(dict(panel='donor_slopes', kind='donor', case_id=r.case_id,
                               label=g, x=x, y=r.standardized_beta))
        r = means.loc[g]
        ax.errorbar(i+.25, r['mean'], yerr=[[r['mean']-r.lower], [r.upper-r['mean']]],
                    color='#222222', fmt='D', ms=5, capsize=4, lw=1.3, zorder=4)
        coords.append(dict(panel='donor_slopes', kind='mean', label=g, x=i+.25,
                           y=r['mean'], lower=r.lower, upper=r.upper))
    lo = min(donors.standardized_beta.min(), means.lower.min())
    hi = max(donors.standardized_beta.max(), means.upper.max())
    span = hi-lo
    if stars(omnibus.p_value):
        h = hi+.07*span
        ax.plot([0,2], [h,h], c='#222222', lw=1)
        for x in range(3):
            ax.plot([x,x], [h-.025*span,h], c='#222222', lw=1)
        ax.text(1,h,stars(omnibus.p_value), ha='center', va='bottom')
    ax.set(title='Donor-specific associations', xlim=(-.4,2.55), ylim=(lo-.06*span,hi+.19*span),
           xticks=range(3), xticklabels=[f'{g}\n{int(means.loc[g,"n_donors"])} donors' for g in GROUPS],
           ylabel='β-cell density versus core immune fraction\n(adjusted standardized slope)')
    bx.axvline(0, color='#888888', lw=.9, ls='--')
    labels = []
    for j,r in enumerate(pw.itertuples()):
        label = f'{r.group_1} − {r.group_2}'
        labels.append(label)
        bx.errorbar(r.mean_difference, j, xerr=[[r.mean_difference-r.lower], [r.upper-r.mean_difference]],
                    fmt='o', ms=6, color='#315c77', capsize=4, lw=1.3)
        if stars(r.p_BH):
            bx.annotate(stars(r.p_BH), (r.mean_difference,j), xytext=(0,10),
                        textcoords='offset points', ha='center')
        coords.append(dict(panel='pairwise_differences', kind='difference', label=label,
                           x=r.mean_difference, y=j, lower=r.lower, upper=r.upper))
    bx.set(title='Disease comparisons', yticks=range(3), yticklabels=labels, ylim=(2.5,-.5),
           xlabel='Difference in mean standardized slope\n(first group minus second)')
    bx.margins(x=.12)
    for axis in (ax,bx):clean(axis)
    fig.text(.28,-.02,'Colored points: donors     Black diamonds and bars: mean and 95% CI',
             ha='center',fontsize=10)
    pd.DataFrame(coords).to_csv(OUT/'data/h1_beta_positive_comparison_coordinates.csv',index=False)
    legend = ('One colored point is one estimable donor-specific adjusted slope relating core β-cell '
              'density to the fraction of nearby immune cells in the islet core. The source subset '
              'contains 866 β-cell-containing islets from 19 donors. Disease tests use 17 donor slopes '
              '(7 ND, 7 Aab+, 3 T1D), representing 858 islets. T1D donors 6550 and 6551 each have only '
              'four β-cell-containing islets, insufficient for the existing six-parameter model. Their '
              'eight islets remain in raw plots. Donor 6563 has no β-cell-containing islets. The two '
              'seven-islet T1D fits have one residual degree of freedom each. Controls are log core '
              'area, log peri/core area ratio, log(1 + nearby immune count), and log(1 + 20–100 µm '
              'outer-field immune density). Response standardization uses all 866 source islets; '
              'predictors are standardized within donor in this subset. Black diamonds and bars show '
              'equal-donor group means and individual 95% t confidence intervals. The right panel '
              'shows first-minus-second group differences with individual 95% Welch intervals. '
              f'The three-group bracket denotes Welch ANOVA F(2, {omnibus.df_den:.6f}) = '
              f'{omnibus.F:.6f}, p = {omnibus.p_value:.8f}. Pairwise symbols use BH-adjusted p values '
              'across the three disease comparisons (* p < .05, ** p < .01, *** p < .001). '
              'Intervals are not multiplicity-adjusted. ' + ' '.join(
                  f'{r.group_1} vs {r.group_2}: raw p = {r.p_value:.8f}, BH p = {r.p_BH:.8f}.'
                  for r in pw.itertuples()))
    save(fig, 'h1_beta_positive_disease_comparison', legend)


def raw_measurements():
    data = pd.read_csv(OUT/'data/h1_modeled_objects.csv')
    fig, axes = plt.subplots(2,3,figsize=(12.5,7),sharex=True,sharey='row',layout='constrained',
                             gridspec_kw={'height_ratios':[2.2,1]})
    fig.suptitle('Core immune distribution and β-cell density in islets',fontsize=15)
    for row,subset in enumerate(['beta_positive','beta_absent']):
        for col,g in enumerate(GROUPS):
            ax=axes[row,col]
            q=data[data.beta_subset.eq(subset)&data.donor_status.eq(g)]
            ax.scatter(q.immune_localization_fraction*100,q.beta_density_mm2,
                       s=22,color=COLORS[g],alpha=.48,linewidths=0)
            ax.set_title(g)
            ax.set_xlim(-3,103)
            ax.set_xticks([0,25,50,75,100])
            if row==0:
                ax.set_ylim(-650,20000)
                ax.set_yticks([0,5000,10000,15000,20000])
            else:
                ax.set_ylim(-.5,.5)
                ax.set_yticks([0])
                ax.set_xlabel('Immune cells inside the core (%)\nof core + 0–20 µm peri immune cells')
            if col==0:
                ax.set_ylabel('At least one β cell\nCore β-cell density (cells/mm²)' if row==0
                              else 'No β cells\nCore β cells/mm²')
            clean(ax)
    counts=table('counts')
    note=' '.join(f'{r.beta_subset.replace("_"," ")}, {r.donor_status}: {r.n_objects} islets '
                  f'from {r.n_donors_present} donors.' for r in counts.itertuples())
    legend=('One point is one eligible physical islet. Top row retains all 866 islets with at least '
            'one accepted β cell. Bottom row retains all 353 islets with none; their β-cell density '
            'is exactly zero and points overlap at their measured coordinates. Each row shares its '
            'vertical scale across disease groups. The lower row has only the zero-density tick. '
            'Horizontal position is 100 × core immune count / (core + 0–20 µm peri immune count). '
            'No object-level significance tests are fitted to these raw scatterplots. The lower '
            'subset has no response variation, so a β-density association and its group-comparison '
            'p values are unavailable. '+note)
    save(fig,'h1_beta_subsets_raw_measurements',legend)


def review():
    counts=table('counts').rename(columns={'n_objects':'Islets','n_donors_present':'Donors with islets',
                                          'n_estimable_donors':'Estimable donor slopes'})
    sections=['<!doctype html><html lang="en"><meta charset="utf-8"><title>H1 by beta-cell presence</title>',
              '<style>body{font-family:system-ui,sans-serif;max-width:1160px;margin:35px auto;padding:0 25px;'
              'line-height:1.5;color:#202b33}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;'
              'font-size:14px;margin:20px 0}th,td{padding:8px 10px;text-align:left;border-bottom:1px solid #ddd}'
              'th{background:#edf2f5}h2{margin-top:34px}figcaption{font-size:14px}</style>',
              '<h1>H1 in islets with and without β cells</h1><p>November 5, 2026. Physical islets only, '
              'partitioned from the previous eligible 1,219-islet H1 cohort. Current accepted cell '
              'identities, geometry and eligibility are reused. No Prism export has been made.</p>',
              '<p>The β-cell-containing subset repeats the previous adjusted donor-slope analysis. '
              'The β-cell-absent subset has an identically zero response, so its β-density association '
              'is not estimable. No alternate immune endpoint has been substituted.</p>',
              counts[['beta_subset','donor_status','Islets','Donors with islets','Estimable donor slopes']].to_html(index=False,border=0),
              '<p>All 42 β-cell-containing T1D islets remain in raw figures. The disease tests use 34 '
              'islets from three T1D donors. Two other T1D donors have four eligible islets each, '
              'insufficient for the six-parameter adjusted model. Two of the three fitted T1D donors '
              'have seven islets and one residual degree of freedom each.</p>']
    tables=[('Welch ANOVA','welch_omnibus',['beta_subset','n_donors','n_objects','F','df_num','df_den','p_value','status']),
            ('Pairwise Welch t-tests','welch_pairwise',['beta_subset','group_1','group_2','mean_difference','lower','upper','p_value','p_BH']),
            ('Kruskal-Wallis comparator','kruskal_wallis',['beta_subset','statistic','df','p_value','status']),
            ('Pairwise Wilcoxon tests','wilcoxon_pairwise',['beta_subset','group_1','group_2','statistic','p_value','p_BH']),
            ('Within-disease mean slopes','conditional_slopes',['beta_subset','donor_status','n_donors','estimate','lower','upper','p_value','p_BH'])]
    for title,name,cols in tables:
        sections += [f'<h2>{title}</h2>',table(name)[cols].to_html(index=False,border=0,na_rep='Unavailable',float_format=lambda x:f'{x:.6f}')]
    sections.append('<p>Omnibus p values are unadjusted. Pairwise p values use BH adjustment across '
                    'three disease comparisons. Within-disease one-sample tests use a separate '
                    'three-test BH family. Confidence intervals are individual 95% intervals.</p>')
    for stem in ['h1_beta_positive_disease_comparison','h1_beta_subsets_raw_measurements',
                 'beta_positive_app_profiles','beta_absent_app_profiles']:
        p=FIG/f'{stem}.png';leg=FIG/f'{stem}_legend.txt'
        if p.exists() and leg.exists():
            sections.append(f'<figure><img src="figures/{stem}.png" alt="{stem.replace("_"," ")}">'
                            f'<figcaption>{html.escape(leg.read_text())}</figcaption></figure>')
    methods=OUT/'statistics/methods.txt'
    if methods.exists():
        sections.append('<h2>Methods</h2><p>'+'</p><p>'.join(html.escape(s) for s in methods.read_text().splitlines())+'</p>')
    sections.append('</html>')
    (OUT/'review.html').write_text('\n'.join(sections))


if __name__=='__main__':
    comparison()
    raw_measurements()
    review()
