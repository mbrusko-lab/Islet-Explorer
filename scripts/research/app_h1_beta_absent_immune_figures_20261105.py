#!/usr/bin/env python3
"""Display the approved immune endpoints in beta-cell-absent islets."""
from pathlib import Path
import html
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'output/h1_beta_absent_immune_20261105'
FIG = OUT/'figures'
GROUPS = ['ND','Aab+','T1D']
COLORS = {'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
ENDPOINTS = [('immune_localization_fraction',100,'Core immune fraction',
              'Immune cells in core (%)\nof core + 0–20 µm peri immune cells'),
             ('immune_density_core_mm2',1,'Core immune-cell density','Core immune cells/mm²')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':13})


def load(name):
    return pd.read_csv(OUT/'statistics'/f'h1_immune_{name}.csv')


def stars(p):
    return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''


def clean(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(length=3)


def save(fig,stem,legend):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG/f'{stem}.png',dpi=180,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    (FIG/f'{stem}_legend.txt').write_text(legend+'\n')


def main():
    donors=load('donor_means')
    means=load('group_means')
    omnibus=load('welch_omnibus')
    pairs=load('welch_pairwise')
    coords=[]
    fig,axes=plt.subplots(1,2,figsize=(11,4.9),layout='constrained')
    fig.suptitle('Immune cells in islets without β cells',fontsize=16)
    notes=[]
    for ax,(endpoint,mult,title,ylabel) in zip(axes,ENDPOINTS):
        d=donors[donors.endpoint.eq(endpoint)]
        gm=means[means.endpoint.eq(endpoint)].set_index('donor_status')
        p=omnibus[omnibus.endpoint.eq(endpoint)].iloc[0]
        ps=pairs[pairs.endpoint.eq(endpoint)]
        ax.axhline(0,color='#999999',lw=.8,ls='--')
        for i,g in enumerate(GROUPS):
            q=d[d.donor_status.eq(g)].sort_values('case_id')
            positions=i+np.linspace(-.14,.14,len(q))
            ax.scatter(positions,q.value*mult,color=COLORS[g],s=37,zorder=3)
            for x,r in zip(positions,q.itertuples()):
                coords.append(dict(endpoint=endpoint,kind='donor',case_id=r.case_id,donor_status=g,
                                   x=x,y=r.value*mult,n_islets=r.n_islets))
            r=gm.loc[g]
            ax.errorbar(i+.25,r['mean']*mult,
                        yerr=[[(r['mean']-r.lower)*mult],[(r.upper-r['mean'])*mult]],
                        fmt='D',color='#222222',ms=5,capsize=4,lw=1.4,zorder=4)
            coords.append(dict(endpoint=endpoint,kind='group_mean',donor_status=g,x=i+.25,
                               y=r['mean']*mult,lower=r.lower*mult,upper=r.upper*mult))
        low=min(0,float(gm.lower.min()*mult))
        high=max(float(d.value.max()*mult),float(gm.upper.max()*mult))
        span=high-low
        ax.set(title=title,ylabel=ylabel,xlim=(-.4,2.55),ylim=(low-.07*span,high+.13*span),
               xticks=range(3),xticklabels=[f'{g}\n{int(gm.loc[g,"n_donors"])} donors' for g in GROUPS])
        cursor=high+.07*span
        if stars(p.p_value):
            ax.plot([0,2],[cursor,cursor],color='#222222',lw=1)
            for i in range(3):ax.plot([i,i],[cursor-.02*span,cursor],color='#222222',lw=1)
            ax.text(1,cursor,stars(p.p_value),ha='center',va='bottom')
            cursor+=.12*span
        for r in ps.itertuples():
            if stars(r.p_BH):
                i,j=GROUPS.index(r.group_1),GROUPS.index(r.group_2)
                ax.plot([i,i,j,j],[cursor,cursor+.02*span,cursor+.02*span,cursor],color='#222222',lw=1)
                ax.text((i+j)/2,cursor+.02*span,stars(r.p_BH),ha='center',va='bottom')
                cursor+=.12*span
        ax.set_ylim(low-.07*span,max(high+.13*span,cursor+.05*span))
        clean(ax)
        notes.append(f'{title}: Welch ANOVA F({p.df_num:g}, {p.df_den:.6f}) = {p.F:.6f}, '
                     f'p = {p.p_value:.8f}. '+' '.join(
                         f'{r.group_1} vs {r.group_2}: raw p = {r.p_value:.8f}, BH p = {r.p_BH:.8f}.'
                         for r in ps.itertuples()))
    fig.text(.5,-.015,'Colored points: donor means     Black diamonds and bars: group mean and 95% CI',
             ha='center',fontsize=10)
    pd.DataFrame(coords).to_csv(OUT/'data/h1_immune_plot_coordinates.csv',index=False)
    legend=('Each colored point is the arithmetic mean of the eligible β-cell-absent islets for one donor. '
            'Left: 100 × core immune-cell count / (core + 0–20 µm peri immune-cell count), calculated '
            'per islet and then averaged within donor. Right: core immune-cell count / whole core area '
            'in mm², calculated per islet and then averaged within donor. Every included donor receives '
            'equal weight in the disease-group mean. ND has 14 islets from 5 donors, Aab+ 101 from 7, '
            'and T1D 238 from 6. Two ND donors have no eligible β-cell-absent islets and therefore no '
            'value for these endpoints; they are not assigned zeros. Black diamonds and bars show '
            'group means and individual untransformed 95% t confidence intervals. Some interval limits '
            'extend below zero; all observed values are nonnegative. No object-level independence is '
            'assumed by the disease tests. Omnibus p values are unadjusted. Pairwise Welch t-test p '
            'values are BH-adjusted over three pairs separately for each endpoint. Significance '
            'symbols, when present, use * p < .05, ** p < .01, *** p < .001. '+' '.join(notes))
    save(fig,'beta_absent_immune_disease_comparisons',legend)

    raw=pd.read_csv(ROOT/'output/h1_beta_subsets_20261105/data/h1_beta_absent_objects.csv')
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    fig.suptitle('Immune measurements in individual islets without β cells',fontsize=15)
    for ax,(endpoint,mult,title,ylabel) in zip(axes,ENDPOINTS):
        for i,g in enumerate(GROUPS):
            q=raw[raw.donor_status.eq(g)].sort_values('islet_id')
            positions=i+np.random.default_rng(20261105+i).uniform(-.19,.19,len(q))
            ax.scatter(positions,q[endpoint]*mult,s=17,alpha=.4,color=COLORS[g],linewidths=0)
        ymax=float(raw[endpoint].max()*mult)
        ax.set(title=title,ylabel=ylabel,xlim=(-.45,2.45),ylim=(-.035*ymax,1.08*ymax),
               xticks=range(3),xticklabels=[f'{g}\n{sum(raw.donor_status.eq(g))} islets' for g in GROUPS])
        clean(ax)
    save(fig,'beta_absent_immune_individual_islets',
         'Each point is one of the 353 H1-eligible physical islets containing no accepted β cells. '
         'Horizontal jitter separates points within disease categories and does not represent a '
         'measurement. All zero observations are retained. Left: percentage of nearby immune cells '
         'inside the core. Right: immune cells per mm² of core. Statistical tests use the donor means '
         'shown in the separate disease-comparison figure, not individual islets as independent replicates.')
    review()


def review():
    chunks=['<!doctype html><html lang="en"><meta charset="utf-8"><title>Immune cells in beta-cell-absent islets</title>',
            '<style>body{font-family:system-ui,sans-serif;max-width:1160px;margin:35px auto;padding:0 25px;'
            'line-height:1.5;color:#202b33}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;'
            'font-size:14px;margin:20px 0}th,td{padding:8px 10px;text-align:left;border-bottom:1px solid #ddd}'
            'th{background:#edf2f5}h2{margin-top:34px}figcaption{font-size:14px}</style>',
            '<h1>Immune cells in islets without β cells</h1><p>November 5, 2026. Both endpoints were '
            'requested by the owner. The existing 353-islet β-cell-absent subset is retained: ND, '
            '14 islets from 5 donors; Aab+, 101 from 7; T1D, 238 from 6. Eligibility comes from the '
            'previous H1 cohort, including at least one nearby immune cell. Each donor contributes '
            'one arithmetic mean of the per-islet endpoint values. These are direct disease-group '
            'comparisons of immune measurements, not β-cell-density association tests.</p>',
            '<p>Fraction values in the statistical tables are on the 0–1 scale; the figure displays '
            'percentages. Density values are cells/mm². Omnibus p values are unadjusted. Pairwise '
            'BH adjustment covers three disease comparisons separately for each endpoint. '
            'Group and pairwise confidence intervals are individual 95% intervals.</p>']
    tables=[('Welch one-way ANOVA','welch_omnibus'),('Pairwise Welch t-tests','welch_pairwise'),
            ('Group means','group_means'),('Kruskal-Wallis comparator','kruskal_wallis'),
            ('Pairwise Wilcoxon rank-sum tests','wilcoxon_pairwise')]
    for title,name in tables:
        d=load(name)
        d=d.drop(columns=[c for c in ['adjustment_family','method','test'] if c in d])
        chunks += [f'<h2>{title}</h2>',d.to_html(index=False,border=0,float_format=lambda x:f'{x:.6f}')]
    for stem in ['beta_absent_immune_disease_comparisons','beta_absent_immune_individual_islets']:
        chunks.append(f'<figure><img src="figures/{stem}.png" alt="Immune-cell measurements">'
                      f'<figcaption>{html.escape((FIG/f"{stem}_legend.txt").read_text())}</figcaption></figure>')
    methods=OUT/'statistics/methods.txt'
    if methods.exists():chunks.append('<h2>Methods</h2><p>'+'</p><p>'.join(html.escape(x) for x in methods.read_text().splitlines())+'</p>')
    chunks.append('</html>')
    (OUT/'review.html').write_text('\n'.join(chunks))


if __name__=='__main__':main()
