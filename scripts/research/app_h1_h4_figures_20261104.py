#!/usr/bin/env python3
"""Plot current object measurements, donor means and donor-replicated comparisons."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/app_hypotheses_20261104/h1_h4'; DATA=OUT/'data'; FIG=OUT/'figures'; STATS=OUT/'statistics'
GROUPS=['ND','Aab+','T1D']; COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
MEASURE={'H1':('immune_localization_fraction','Immune cells in core / immune cells in\n(core + 0–20 µm peri band)','beta_density_mm2','Core β cells/mm²','Immune localization and β-cell density'),
'H2':('coliv_coverage_2um','ColIV-positive nonvascular boundary area (%)','core_density','Core immune cells/mm²','Boundary ColIV coverage and core immune-cell density'),
'H4':('myeloid_fraction','Macrophage share of LGALS3-positive source cells (%)','beta_density_mm2','Core β cells/mm²','LGALS3-positive cell source and β-cell density')}
manifest=[]


def relative(p):return str(p.relative_to(ROOT))

def save(fig,h,stem,legend,source,statistics=()):
    for fmt in ['png','pdf','svg']:fig.savefig(FIG/f'{stem}.{fmt}',dpi=180,bbox_inches='tight')
    plt.close(fig);path=FIG/f'{stem}_legend.txt';path.write_text(legend.strip()+'\n')
    manifest.append(dict(hypothesis=h,stem=stem,figure=relative(FIG/f'{stem}.png'),legend=relative(path),plot_data=';'.join(relative(x) for x in source),statistics=';'.join(relative(x) for x in statistics)))

def clean(ax):ax.spines[['right','top']].set_visible(False);ax.tick_params(length=3)

def welch_means():
    """Plot the additional mean-slope comparison using the published donor fits."""
    donor_file = STATS / 'h1_primary_donor_coefficients.csv'
    group_file = STATS / 'h1_welch_group_means.csv'
    pair_file = STATS / 'h1_welch_pairwise.csv'
    omnibus_file = STATS / 'h1_welch_omnibus.csv'
    donors = pd.read_csv(donor_file).sort_values('case_id')
    groups = pd.read_csv(group_file).set_index('donor_status').loc[GROUPS]
    pairs = pd.read_csv(pair_file)
    test = pd.read_csv(omnibus_file).iloc[0]
    fig, (ax, contrast) = plt.subplots(1, 2, figsize=(10.2, 4.5), layout='constrained')
    fig.suptitle('Core immune fraction and β-cell density', fontsize=14)
    coordinates = []
    ax.axhline(0, color='#888888', lw=.8, ls='--')
    for i, g in enumerate(GROUPS):
        subset = donors[donors.donor_status.eq(g)]
        positions = i + np.linspace(-.14, .14, len(subset))
        ax.scatter(positions, subset.standardized_beta, color=COLORS[g], s=28,
                   label='Donor' if i == 0 else None)
        for x, row in zip(positions, subset.itertuples()):
            coordinates.append(dict(panel='slopes', kind='donor', label=g, case_id=row.case_id,
                                    x=x, y=row.standardized_beta))
        mean, lo, hi = groups.loc[g, ['mean','lower','upper']]
        x = i + .25
        ax.errorbar(x, mean, yerr=[[mean-lo],[hi-mean]], fmt='D', color='#222222',
                    capsize=4, ms=4.5, label='Group mean (95% CI)' if i == 0 else None)
        coordinates.append(dict(panel='slopes', kind='group mean', label=g, x=x, y=mean,
                                lower=lo, upper=hi))
    ax.set(title='Donor slopes by disease group', ylabel='Adjusted standardized slope',
           xticks=range(3), xticklabels=[f'{g}\n(n = {int(groups.loc[g,"n_donors"])})' for g in GROUPS],
           xlim=(-.4, 2.55))
    ax.legend(loc='lower left', bbox_to_anchor=(0,-.28), ncol=2, frameon=False, fontsize=8)
    ymin, ymax = ax.get_ylim()
    if test.p_value < .05:
        height = ymax + .03*(ymax-ymin)
        ax.plot([0,2],[height,height], lw=.9, color='#222222')
        for i in range(3):ax.plot([i,i],[height-.024*(ymax-ymin),height], lw=.9, color='#222222')
        stars = '***' if test.p_value < .001 else '**' if test.p_value < .01 else '*'
        ax.text(1,height,stars,ha='center',va='bottom')
        ax.set_ylim(ymin,height+.095*(ymax-ymin))
    contrast.axvline(0,color='#888888',ls='--',lw=.8)
    labels = []
    for j,r in enumerate(pairs.itertuples()):
        label=f'{r.group_1} − {r.group_2}'
        labels.append(label)
        contrast.errorbar(r.mean_difference,j,xerr=[[r.mean_difference-r.lower],[r.upper-r.mean_difference]],
                          fmt='o',color='#245777',capsize=4,ms=5,lw=1.3)
        coordinates.append(dict(panel='differences',kind='pairwise difference',label=label,
                                x=r.mean_difference,y=j,lower=r.lower,upper=r.upper))
        if r.p_BH < .05:
            contrast.annotate('*',(r.mean_difference,j),xytext=(0,6),textcoords='offset points',ha='center')
    contrast.set(title='Pairwise differences', yticks=range(len(pairs)), yticklabels=labels,
                 ylim=(len(pairs)-.45,-.55),xlabel='Difference in mean standardized slope\n(first group minus second)')
    for axis in (ax,contrast):clean(axis)
    plot_file=DATA/'h1_welch_plot_coordinates.csv'
    pd.DataFrame(coordinates).to_csv(plot_file,index=False)
    legend=(f'One colored point is one donor’s adjusted slope relating core β-cell density to the fraction of nearby immune cells inside the endocrine object. Nearby includes the core and the 0–20 µm peri band. Each of the {int(test.n_donors)} donors contributes one slope, weighted equally within its group mean. Black diamonds and bars show group means and pointwise 95% t intervals. '
            f'The bracket spanning all three groups refers to the additional Welch one-way ANOVA, F({test.df_num:g}, {test.df_den:.3f}) = {test.F:.4f}, p = {test.p_value:.5f} (* p < 0.05). '
            'The right panel shows first-minus-second mean differences with pointwise 95% Welch intervals. Two-sided pairwise p-values are BH-adjusted across the three pairs for significance symbols. ')
    legend+=' '.join(f'{r.group_1} vs {r.group_2}: p = {r.p_value:.5f}, BH p = {r.p_BH:.5f}.' for r in pairs.itertuples())
    save(fig,'H1','h1_welch_donor_slopes',legend,[donor_file,plot_file],[omnibus_file,group_file,pair_file])

def scatter(raw,h,stem,x,xlabel,y,ylabel,title,definition,percent=False):
    d=raw[['islet_id','case_id','donor_status','object_class',x,y]].copy().dropna(subset=[x,y])
    d['x']=d[x]*(100 if percent else 1);d['y']=d[y];d['x_measurement']=x;d['y_measurement']=y
    p=DATA/f'{stem}_objects.csv';d.to_csv(p,index=False)
    donor=d.groupby(['case_id','donor_status']).agg(x=('x','mean'),y=('y','mean'),n_objects=('islet_id','size')).reset_index();dp=DATA/f'{stem}_donors.csv';donor.to_csv(dp,index=False)
    fig,axes=plt.subplots(2,3,figsize=(12.6,7.0),sharex='row',sharey='row',constrained_layout=True)
    fig.suptitle(title,fontsize=15)
    for k,g in enumerate(GROUPS):
        a=d[d.donor_status.eq(g)];t=donor[donor.donor_status.eq(g)];color=COLORS[g]
        axes[0,k].scatter(a.x,a.y,s=13,color=color,alpha=.23,linewidths=0,rasterized=True)
        axes[0,k].set_title(g,fontsize=12)
        axes[1,k].scatter(t.x,t.y,s=33,color=color,alpha=.95,zorder=3)
        axes[1,k].set_xlabel(xlabel,fontsize=9,wrap=True)
        for row in (0,1):clean(axes[row,k])
    axes[0,0].set_ylabel('Individual objects\n'+ylabel);axes[1,0].set_ylabel('Donor means\n'+ylabel)
    # Show full measured limits. A small negative axis margin retains zero-valued observations.
    for row in (0,1):
        values = d if row == 0 else donor
        ymax=max(1e-12,float(values.y.max())); axes[row,0].set_ylim(-.035*ymax,1.05*ymax)
        if x=='immune_localization_fraction' and row==0:
            axes[row,0].set_xlim(-.035,1.035); axes[row,0].set_xticks([0,.25,.5,.75,1.0])
        elif x=='immune_localization_fraction':
            low,high=values.x.min(),values.x.max();pad=max(.01,(high-low)*.06)
            axes[row,0].set_xlim(max(0,low-pad),min(1,high+pad)); axes[row,0].xaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,2,2.5,5,10]))
        elif percent:axes[row,0].set_xlim(-3.5,103.5)
        else:
            xmax=max(1e-12,float(values.x.max())); axes[row,0].set_xlim(-.035*xmax,1.05*xmax)
    counts=d.groupby('donor_status').agg(objects=('islet_id','size'),donors=('case_id','nunique')).reindex(GROUPS)
    note=' '.join(f'{g}: {row.objects} objects, {row.donors} donors.' for g,row in counts.iterrows())
    zeros=d.assign(x_zero=d.x.eq(0),y_zero=d.y.eq(0),both_zero=d.x.eq(0)&d.y.eq(0)).groupby('donor_status').agg(objects=('islet_id','size'),x_zero=('x_zero','sum'),y_zero=('y_zero','sum'),both_zero=('both_zero','sum')).reindex(GROUPS).reset_index()
    zp=DATA/f'{stem}_zero_counts.csv';zeros.to_csv(zp,index=False)
    note+=' Exact zero counts by disease (x zero, y zero, both zero): '+', '.join(f'{r.donor_status} ({r.x_zero}, {r.y_zero}, {r.both_zero})' for r in zeros.itertuples())+'. Overlapping markers retain their measured coordinates.'
    limits=' The localization object row displays the entire 0–1 scale. The donor row uses the range of all 20 donor means.' if x=='immune_localization_fraction' else ''
    save(fig,h,stem,f'{title}. Top row: each point is one current release endocrine object. Bottom row: one point per donor, arithmetic means of the plotted object values for that donor. Axis limits are shared across disease groups within each row; the object and donor rows have their own scales. {limits} {definition} No line is fitted to these descriptive plots. {note}',[p,dp,zp])

def brackets(ax,pairs):
    significant=pairs[pairs.p_BH.lt(.05)]
    if significant.empty:return
    lo,hi=ax.get_ylim();delta=(hi-lo)*.085
    for i,row in enumerate(significant.itertuples()):
        if row.group_1 not in GROUPS or row.group_2 not in GROUPS:continue
        x=GROUPS.index(row.group_1);y=GROUPS.index(row.group_2);height=hi+(i+.3)*delta
        ax.plot([x,x,y,y],[height,height+.18*delta,height+.18*delta,height],color='#303030',linewidth=.9)
        ax.text((x+y)/2,height+.20*delta,'***' if row.p_BH<.001 else '**' if row.p_BH<.01 else '*',ha='center',va='bottom')
    ax.set_ylim(lo,hi+(len(significant)+.7)*delta)

def donor_compartments():
    z=pd.read_csv(DATA/'h3_donor_compartments.csv');d=z[z.width_um.eq(10)].copy();p=DATA/'h3_paired_densities_plot.csv';d.to_csv(p,index=False)
    fig,axs=plt.subplots(1,3,figsize=(10.5,3.5),constrained_layout=True,sharey=True);fig.suptitle('Core immune cells near capillary crossings')
    for ax,g in zip(axs,GROUPS):
        for r in d[d.donor_status.eq(g)].itertuples():ax.plot([0,1],[r.reference_density_mm2,r.near_density_mm2],color=COLORS[g],alpha=.75,marker='o',lw=1.1,markersize=4)
        ax.set_xticks([0,1],['Remaining\nboundary band','Near capillary\ncrossings']);ax.set_xlim(-.2,1.2);ax.set_title(g);clean(ax)
    axs[0].set_ylabel('Immune cells/mm²');save(fig,'H3','h3_paired_donor_densities','Within each donor, cell counts are summed and divided by the summed measured area of each compartment. Paired points join densities in the remaining 10 µm inner boundary band and in its region within 10 µm of a capillary crossing. Zero-event compartments with positive area remain zero. Exact paired Wilcoxon signed-rank tests are supplied separately. '+(STATS/'h3_paired_tests.csv').read_text(),[p],[STATS/'h3_paired_tests.csv'])

def comparisons():
    prim=pd.read_csv(OUT/'primary_comparisons.csv');fig,axs=plt.subplots(2,2,figsize=(11,7),constrained_layout=True);fig.suptitle('Disease comparisons of donor-level relationships')
    titles=['Immune localization and β-cell density','Boundary ColIV and core immune density','Near-crossing minus reference immune density','LGALS3-positive source fraction and β-cell density'];plot=[];stat=[OUT/'primary_comparisons.csv'];notes=[]
    for ax,h,title in zip(axs.flat,['H1','H2','H3','H4'],titles):
        lo=h.lower();p=prim[prim.hypothesis.eq(h)].iloc[0];ax.axhline(0,c='#888888',lw=.8,ls='--');ax.set_title(title,fontsize=11)
        if h=='H3':
            d=pd.read_csv(DATA/'h3_paired_densities_plot.csv').rename(columns={'difference_density_mm2':'value'});pairs=STATS/'h3_width10_pairwise.csv';ylabel='Difference (immune cells/mm²)'
            for i,g in enumerate(GROUPS):
                z=d[d.donor_status.eq(g)].sort_values('case_id');pos=i+np.linspace(-.11,.11,len(z));ax.scatter(pos,z.value,c=COLORS[g],s=23)
                ax.plot([i-.21,i+.21],[z.value.median()]*2,c='#1c1c1c',lw=1.7)
                plot.extend(dict(hypothesis=h,kind='donor',case_id=r.case_id,donor_status=g,value=r.value,x_position=x) for r,x in zip(z.itertuples(),pos))
            notes.append('H3 horizontal bars are donor medians of the near-minus-reference difference.')
        else:
            donor=STATS/f'{lo}_donor_coefficients.csv';conditional=STATS/f'{lo}_primary_conditional_slopes.csv';pairs=STATS/f'{lo}_primary_pairwise.csv';stat.extend([donor,conditional]);d=pd.read_csv(donor);c=pd.read_csv(conditional);ylabel='Adjusted standardized coefficient (β)'
            for i,g in enumerate(GROUPS):
                z=d[d.donor_status.eq(g)&d.estimable].sort_values('case_id');pos=i+np.linspace(-.14,.14,len(z));ax.scatter(pos,z.standardized_beta,c=COLORS[g],alpha=.48,s=20)
                plot.extend(dict(hypothesis=h,kind='donor',case_id=r.case_id,donor_status=g,value=r.standardized_beta,x_position=x) for r,x in zip(z.itertuples(),pos))
                q=c[c.donor_status.eq(g)].iloc[0];ax.errorbar(i+.21,q.estimate,[[q.estimate-q.lower],[q.upper-q.estimate]],fmt='D',color=COLORS[g],markersize=4,capsize=3,lw=1.4)
                plot.append(dict(hypothesis=h,kind='conditional estimate',case_id=np.nan,donor_status=g,value=q.estimate,x_position=i+.21,lower=q.lower,upper=q.upper))
            notes.append(f'{h} conditional points/95% CIs: {c.method.iloc[0]}.')
        ax.set_xticks(range(3),GROUPS);ax.set_xlim(-.4,2.45);ax.set_ylabel(ylabel);clean(ax);brackets(ax,pd.read_csv(pairs));stat.append(pairs);notes.append(f'{h} {p.test}, p={p.p_value:.7g}, {p.n_donors} donors, {p.n_objects} objects.')
    source=DATA/'direct_disease_comparison_plot.csv';pd.DataFrame(plot).to_csv(source,index=False)
    save(fig,'H1–H4','direct_disease_comparisons','Individual points show independently fitted within-donor adjusted coefficients for H1/H2/H4 or paired compartment density differences for H3. Diamonds are disease-specific conditional estimates with 95% CIs. Within each hypothesis, pairwise brackets use BH-adjusted p values across the three disease contrasts (* <0.05, ** <0.01, *** <0.001). '+' '.join(notes),[source],stat)

def sensitivities(h,variants,titles):
    fig,axs=plt.subplots(1,len(variants),figsize=(3.5*len(variants),3.6),sharey=True,constrained_layout=True);data=[];stat=[]
    if h=='H3':fig.suptitle('Crossing distance and nearby immune-cell density')
    elif h=='H2':fig.suptitle('ColIV boundary coverage and core immune-cell density')
    else:fig.suptitle('LGALS3-positive source cells and β-cell density')
    for ax,v,title in zip(axs,variants,titles):
        ax.set_title(title,fontsize=10);ax.axhline(0,c='#888888',lw=.8,ls='--');ax.set_xticks(range(3),GROUPS);clean(ax)
        if h=='H3':
            z=pd.read_csv(DATA/'h3_donor_compartments.csv').query('width_um==@v');path=STATS/f'h3_width{v}_pairwise.csv';stat.append(path)
            for i,g in enumerate(GROUPS):
                q=z[z.donor_status.eq(g)].sort_values('case_id');positions=i+np.linspace(-.13,.13,len(q));ax.scatter(positions,q.difference_density_mm2,s=25,c=COLORS[g],alpha=.7);ax.plot([i-.16,i+.16],[q.difference_density_mm2.median()]*2,c='#222222')
                data.extend(dict(variant=v,case_id=r.case_id,donor_status=g,x_position=x,value=r.difference_density_mm2) for r,x in zip(q.itertuples(),positions))
        else:
            z=pd.read_csv(STATS/f'{h.lower()}_{v}_conditional_slopes.csv');path=STATS/f'{h.lower()}_{v}_pairwise.csv';stat.extend([STATS/f'{h.lower()}_{v}_conditional_slopes.csv',path])
            for i,g in enumerate(GROUPS):
                r=z[z.donor_status.eq(g)].iloc[0];ax.errorbar(i,r.estimate,[[r.estimate-r.lower],[r.upper-r.estimate]],fmt='o',color=COLORS[g],capsize=4);data.append(dict(variant=v,donor_status=g,x_position=i,value=r.estimate,lower=r.lower,upper=r.upper,method=r.method))
        ax.set_xlim(-.4,2.4);brackets(ax,pd.read_csv(path))
    axs[0].set_ylabel('Difference (immune cells/mm²)' if h=='H3' else 'Adjusted standardized coefficient (β)');p=DATA/f'{h.lower()}_sensitivities_plot.csv';pd.DataFrame(data).to_csv(p,index=False)
    if h=='H2':note='Compare ±2/5 µm symmetric outline bands and raw or log1p core immune density. Coverage excludes capillary and non-tissue pixels. Points are conditional adjusted coefficients with 95% CI.'
    elif h=='H3':note='Within donor near-minus-reference densities for inner boundary widths 5/10/20 µm. Bars indicate medians. Each donor uses summed counts divided by summed area.'
    else:note='The three source definitions use accepted macrophages and either ECAD/panCK-positive Exocrine cells, CK19-positive Exocrine cells, or all Exocrine cells. Each response is core Beta-cell density; source membership and LGALS3 positivity use accepted binary calls. Points are conditional adjusted coefficients with 95% CI.'
    save(fig,h,f'{h.lower()}_sensitivities',note+' Pairwise brackets use BH-adjusted p values within the three disease contrasts of each specification. Exact contrasts are supplied separately.',[p],stat)

def companion_estimates():
    path=STATS/'h1_companion_estimates.csv';diagnostic=STATS/'h1_companion_diagnostics.csv';values=pd.read_csv(path)
    values['display_group']=np.where(values.scope.eq('separate T1D'),'T1D-only fit',values.group)
    groups=['Pooled','ND','Aab+','T1D','T1D-only fit'];display_colors={**COLORS,'Pooled':'#555555','T1D-only fit':COLORS['T1D']}
    parts=[('presence','Presence of β cells','Odds ratio'),('positive_density','Density in β-positive objects','Density ratio'),('reciprocal_shared','Core immune localization, shared peri','Odds ratio'),('reciprocal_exclusive','Core immune localization, exclusive peri','Odds ratio')]
    fig,axs=plt.subplots(2,2,figsize=(11,6.8),constrained_layout=True);fig.suptitle('β-cell quantity and core immune localization')
    for ax,(kind,title,unit) in zip(axs.flat,parts):
        z=values[values.kind.eq(kind)].set_index('display_group').loc[groups].reset_index()
        ax.axhline(1,color='#888888',lw=.8,ls='--');ax.set_title(title,fontsize=10);ax.set_ylabel(unit);ax.set_xticks(range(5),groups,fontsize=8);ax.set_xlim(-.36,4.36);clean(ax)
        for i,r in enumerate(z.itertuples()):ax.errorbar(i,r.ratio,[[r.ratio-r.lower],[r.upper-r.ratio]],fmt='o',color=display_colors[r.display_group],capsize=3,lw=1.25)
    p=DATA/'h1_companion_plot.csv';values['x_position']=values.display_group.map({g:i for i,g in enumerate(groups)});values.to_csv(p,index=False)
    save(fig,'H1','h1_companion_estimates','Points and 95% Wald confidence intervals from the three previously planned H1 checks. The first two panels show odds of any accepted Beta cell and the Gamma-log density ratio among objects with at least one Beta cell per within-donor standard deviation of core immune localization. The reciprocal panels model core versus peri immune counts with a log(core area / peri area) offset. Their exposure is log2(1 + core Beta cells per mm² / 1000). Shared peri counts include all eligible memberships. Exclusive peri ownership uses the nearest boundary of any core-complete object covering the immune cell, with stable name tie-breaking. Each model adjusts core area, peri/core area ratio, nearby immune count, regional immune density and object class, with a donor random intercept. Pooled fits adjust disease; the ND, Aab+ and T1D columns come from a single disease-interaction fit; T1D-only fits estimate controls separately in six T1D donors. The T1D-only positive-density fit has 79 objects and a singular donor intercept. All 12 model diagnostics and all cohort-specific estimates, confidence intervals and p values are supplied in the two statistics files. These companion results are reported separately from the primary direct comparison.',[p],[path,diagnostic])


def main():
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'svg.fonttype':'none'})
    for h in MEASURE:
        d=pd.read_parquet(DATA/f'{h.lower()}_analysis_objects.parquet')
        if h=='H4':d=d[d.variant.eq('primary')]
        x,xlabel,y,ylabel,title=MEASURE[h]; notes={'H1':'Nearby is the union of core and 0–20 µm peri immune cells, counted once within each object. Objects with no nearby immune cells have undefined localization and are excluded from this comparison.', 'H2':'Coverage is the percent of non-capillary tissue in a symmetric ±2 µm boundary band occupied by accepted Collagen IV polygons. Outcome is immune cells per mm² of the measured core. The cohort requires a nonzero nearby immune pool.', 'H4':'Exposure is the percent of LGALS3-positive source cells that are macrophages. The other source comprises Exocrine cells positive for ECAD or panCK. Both sources pool the core and 0–20 µm peri neighborhood. Objects require a positive source denominator. The revised endpoint measures cell counts.'}
        scatter(d,h,f'{h.lower()}_raw_scatter',x,xlabel,y,ylabel,title,notes[h],percent=h in ['H2','H4'])
    d=pd.read_parquet(DATA/'h1_regional_scatter_objects.parquet')
    for name,x,desc in [('core','immune_density_core_mm2','Core'),('peri','immune_density_peri_mm2','Peri (0–20 µm)'),('outer','immune_density_field20_100_mm2','Outer (20–100 µm)')]:
        scatter(d,'H1',f'h1_{name}_immune_density',x,desc+' immune cells/mm²','beta_density_mm2','Core β cells/mm²',desc+' immune-cell density and core β-cell density','The common regional display includes all core/20/100-µm-complete paired objects with at least 1000 µm² valid outer-field area. Measured zero counts remain zero, including objects with no nearby immune cells. The outer field excludes endocrine objects and their immediate neighborhoods.')
    donor_compartments();comparisons();companion_estimates()
    if (STATS/'h1_welch_omnibus.csv').is_file():
        welch_means()
    sensitivities('H2',['primary','band5_core_density','band2_log_density','band5_log_density'],['±2 µm; raw density','±5 µm; raw density','±2 µm; log(1 + density)','±5 µm; log(1 + density)'])
    sensitivities('H3',[5,10,20],['5 µm','10 µm','20 µm']);sensitivities('H4',['primary','CK19','all_exocrine'],['ECAD or panCK','CK19','All Exocrine'])
    pd.DataFrame(manifest).to_csv(OUT/'figure_manifest.csv',index=False)

if __name__=='__main__':
    if sys.argv[1:]==['--welch-only']:
        plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'svg.fonttype':'none'})
        welch_means()
        path=OUT/'figure_manifest.csv'
        current=pd.read_csv(path,keep_default_na=False)
        pd.concat([current[current.stem.ne('h1_welch_donor_slopes')],pd.DataFrame(manifest)],
                  ignore_index=True).to_csv(path,index=False)
    else:
        main()
