"""Show the existing panel G values at full and enlarged scales; no tests/refits."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'output/h1_beta_subsets_20261105/statistics'
OUT = ROOT / 'output/h1_multipanel_20261105/figures'
donors = pd.read_csv(SOURCE / 'h1_donor_coefficients.csv')
donors = donors[donors.beta_subset.eq('beta_positive') & donors.estimable]
means = pd.read_csv(SOURCE / 'h1_group_means.csv')
means = means[means.beta_subset.eq('beta_positive')].set_index('donor_status')
pair = pd.read_csv(SOURCE / 'h1_welch_pairwise.csv')
pair = pair[pair.beta_subset.eq('beta_positive') & pair.group_1.eq('ND') & pair.group_2.eq('Aab+')].iloc[0]
palette = {'ND': '#3778a8', 'Aab+': '#c26736', 'T1D': '#34854f'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.labelsize': 11})
fig, axes = plt.subplots(1, 2, figsize=(9.5, 5.0))
fig.subplots_adjust(left=.10, right=.98, bottom=.20, top=.80, wspace=.42)
fig.suptitle('Adjusted association in β-containing islets', fontsize=15, y=.97)
for ax, groups, title in zip(axes, [['ND', 'Aab+', 'T1D'], ['ND', 'Aab+']],
                             ['All disease groups', 'ND and Aab+: enlarged scale']):
    ax.axhline(0, color='#a2a2a2', lw=.8, ls='--', zorder=0)
    for i, group in enumerate(groups):
        values = donors[donors.donor_status.eq(group)].sort_values('case_id')
        x = i + np.linspace(-.14, .14, len(values))
        ax.scatter(x, values.standardized_beta, color=palette[group], s=45, zorder=3)
        r = means.loc[group]
        ax.errorbar(i+.25, r['mean'], yerr=[[r['mean']-r.lower], [r.upper-r['mean']]],
                    fmt='D', ms=5, color='#222', lw=1.4, capsize=4, zorder=4)
    ax.set(title=title, xticks=range(len(groups)),
           xticklabels=[f'{g}\n{int(means.loc[g,"n_donors"])} donors' for g in groups],
           xlim=(-.4, len(groups)-.45), ylabel='Adjusted association\n(standardized slope)')
axes[0].set_ylim(-4.2, 6.5)
axes[1].set_ylim(-.28, .18)
axes[1].set_yticks([-.2, -.1, 0, .1])
axes[1].plot([0, 0, 1, 1], [.135, .145, .145, .135], color='#222', lw=1.1)
symbol = '**' if .001 <= pair.p_BH < .01 else '*' if pair.p_BH < .05 else ''
axes[1].text(.5, .146, symbol, ha='center', va='bottom', fontsize=14)
fig.text(.5, .035, 'Colored points: donors     Black diamonds and bars: group means and 95% CIs',
         ha='center', fontsize=10)
fig.savefig(OUT / 'panel_G_enlarged_comparison.png', dpi=240, facecolor='white')
plt.close(fig)
