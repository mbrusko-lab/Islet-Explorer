#!/usr/bin/env python3
"""Assemble source images, measurement foundations, and existing H1 tests."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h1_multipanel_20261105'
DATA=OUT/'data'
FIG=OUT/'figures'
GROUPS=['ND','Aab+','T1D']
COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
POS=ROOT/'output/h1_beta_subsets_20261105/statistics'
ABS=ROOT/'output/h1_beta_absent_immune_20261105/statistics'
REGIONS=['core','peri20','outer20_100']
REGION_LABELS=['Core','Peri\n0–20\nµm','Surround.\n20–100\nµm']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':12,
                     'axes.labelsize':11,'xtick.labelsize':10,'ytick.labelsize':10,
                     'pdf.fonttype':42,'svg.fonttype':'none'})
COORDINATES=[]


def clean(ax):
    ax.spines[['right','top']].set_visible(False)
    ax.tick_params(length=3)


def label(ax,letter,title):
    ax.set_title(title,loc='left',pad=10,fontweight='normal')
    ax.text(-.17,1.065,letter,transform=ax.transAxes,fontsize=17,fontweight='bold',va='bottom')


def star(p):
    return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''


def disease_dots(ax,donors,means,field,mult,panel,ylabel):
    ax.axhline(0,color='#aaa',lw=.7,ls='--')
    means=means.set_index('donor_status')
    for i,g in enumerate(GROUPS):
        d=donors[donors.donor_status.eq(g)].sort_values('case_id')
        x=i+np.linspace(-.14,.14,len(d))
        ax.scatter(x,d[field]*mult,s=28,color=COLORS[g],zorder=4)
        for xx,r in zip(x,d.to_dict('records')):
            COORDINATES.append(dict(panel=panel,kind='donor',case_id=r['case_id'],donor_status=g,
                                    x=xx,y=r[field]*mult))
        r=means.loc[g]
        ax.errorbar(i+.25,r['mean']*mult,yerr=[[(r['mean']-r.lower)*mult],[(r.upper-r['mean'])*mult]],
                    fmt='D',ms=4,color='#222222',lw=1.25,capsize=3,zorder=5)
        COORDINATES.append(dict(panel=panel,kind='group_mean',donor_status=g,x=i+.25,
                                y=r['mean']*mult,lower=r.lower*mult,upper=r.upper*mult))
    ax.set(xlim=(-.4,2.55),xticks=range(3),
           xticklabels=[f'{g}\n{int(means.loc[g,"n_donors"])} donors' for g in GROUPS],ylabel=ylabel)
    lo=min(float(donors[field].min()*mult),float(means.lower.min()*mult))
    hi=max(float(donors[field].max()*mult),float(means.upper.max()*mult))
    span=hi-lo
    ax.set_ylim(lo-.06*span,hi+.12*span)
    clean(ax)


def region_row(fig,spec,subset,letter,title,raw,counts):
    grid=spec.subgridspec(1,3,wspace=.36)
    for col,g in enumerate(GROUPS):
        ax=fig.add_subplot(grid[0,col])
        d=raw[raw.beta_subset.eq(subset)&raw.donor_status.eq(g)&raw.available]
        wide=d.pivot(index='case_id',columns='region',values='immune_density_mm2').reindex(columns=REGIONS)
        for case,values in wide.iterrows():
            ax.plot(range(3),values.values,'o-',ms=3,lw=.75,color=COLORS[g],alpha=.42)
            for x,value in enumerate(values):
                COORDINATES.append(dict(panel=letter,kind='donor_region',case_id=case,
                                        donor_status=g,region=REGIONS[x],x=x,y=value))
        avg=wide.mean()
        ax.plot(range(3),avg.values,'D-',ms=4.5,lw=1.7,color='#202020')
        n=counts[counts.beta_subset.eq(subset)&counts.donor_status.eq(g)].iloc[0]
        ax.set(title=f'{g} · {int(n.n_donors_available)} donors',xlim=(-.25,2.35),ylim=(-180,6200),
               xticks=range(3),xticklabels=REGION_LABELS,yticks=[0,2000,4000,6000])
        ax.tick_params(axis='x',labelsize=8.5)
        ax.set_title(f'{g} · {int(n.n_donors_available)} donors',fontsize=10.5)
        if col==0:
            ax.set_ylabel('Immune cells/mm²')
            ax.text(-.35,1.18,letter,transform=ax.transAxes,fontsize=17,fontweight='bold')
            ax.text(0,1.18,title,transform=ax.transAxes,fontsize=12,fontweight='normal')
        else:ax.tick_params(labelleft=False)
        clean(ax)


def main(pdf=False):
    FIG.mkdir(exist_ok=True)
    raw=pd.read_csv(DATA/'h1_islet_objects.csv')
    presence=pd.read_csv(DATA/'h1_beta_presence_by_donor.csv')
    regions=pd.read_csv(DATA/'h1_region_density_by_donor.csv')
    counts=pd.read_csv(DATA/'h1_subset_counts_by_disease.csv')
    examples=json.loads((OUT/'examples/manifest.json').read_text())
    fig=plt.figure(figsize=(13.5,16.5))
    gs=fig.add_gridspec(4,6,height_ratios=[3.5,2.9,2.8,3.1],
                        left=.075,right=.985,bottom=.055,top=.945,wspace=.72,hspace=.68)
    fig.suptitle('Immune localization in islets with and without β cells',fontsize=19,y=.985)
    for col,(letter,subset,title) in enumerate([('A','beta_positive','Islet containing β cells'),
                                                ('B','beta_absent','Islet without β cells')]):
        ax=fig.add_subplot(gs[0,col*2:col*2+2])
        item=next(x for x in examples if x['subset']==subset)
        ax.imshow(plt.imread(item['panel_png']))
        ax.set_axis_off()
        label(ax,letter,title)
    ax=fig.add_subplot(gs[0,4:6])
    for i,g in enumerate(GROUPS):
        q=presence[presence.donor_status.eq(g)].sort_values('case_id')
        x=i+np.linspace(-.14,.14,len(q));y=q.beta_positive_islet_fraction*100
        ax.scatter(x,y,color=COLORS[g],s=28)
        ax.plot([i-.22,i+.22],[y.mean()]*2,color='#222',lw=2)
        for xx,r in zip(x,q.itertuples()):
            COORDINATES.append(dict(panel='C',kind='donor',case_id=r.case_id,
                                    donor_status=g,x=xx,y=r.beta_positive_islet_fraction*100))
    ax.set(xticks=range(3),xticklabels=['ND\n7 donors','Aab+\n7 donors','T1D\n6 donors'],
           ylabel='Islets with ≥1 β cell (%)\nof eligible islets',ylim=(-4,105),xlim=(-.4,2.4))
    label(ax,'C','β-cell presence');clean(ax)
    # Keys sit immediately below the two image examples; all inferential text is in the legend.
    fig.text(.075,.758,'Channels:  DAPI blue · CHGA green · CD45 red',fontsize=10)
    fig.text(.075,.744,'Boundaries: core yellow · peri cyan · surrounding lilac',fontsize=10)
    fig.text(.075,.730,'Cell rings: accepted immune white · β cells green',fontsize=10)
    region_row(fig,gs[1,:3],'beta_positive','D','Islets with ≥1 β cell',regions,counts)
    region_row(fig,gs[1,3:],'beta_absent','E','Islets without β cells',regions,counts)

    positive=raw[raw.n_beta_core.ge(1)]
    sub=gs[2,:].subgridspec(1,3,wspace=.28)
    for col,g in enumerate(GROUPS):
        ax=fig.add_subplot(sub[0,col])
        q=positive[positive.donor_status.eq(g)]
        ax.scatter(q.immune_localization_fraction*100,q.beta_density_mm2,
                   s=10,color=COLORS[g],alpha=.4,linewidths=0,rasterized=True)
        ax.set(title=f'{g} · {len(q)} islets',xlim=(-3,103),ylim=(-650,20000),
               xticks=[0,25,50,75,100],xlabel='Immune cells in core (%)\nof core + peri immune cells')
        if col==0:
            ax.set_ylabel('Core β cells/mm²')
            ax.text(-.17,1.18,'F',transform=ax.transAxes,fontsize=17,fontweight='bold')
            ax.text(0,1.18,'Islets with ≥1 β cell: individual measurements',transform=ax.transAxes,fontsize=12)
        else:ax.tick_params(labelleft=False)
        clean(ax)
        for r in q.itertuples():
            COORDINATES.append(dict(panel='F',kind='islet',case_id=r.case_id,islet_id=r.islet_id,
                                    donor_status=g,x=r.immune_localization_fraction*100,y=r.beta_density_mm2))

    d=pd.read_csv(POS/'h1_donor_coefficients.csv').query('beta_subset == "beta_positive" and estimable == True')
    m=pd.read_csv(POS/'h1_group_means.csv').query('beta_subset == "beta_positive"')
    ax=fig.add_subplot(gs[3,:2]);disease_dots(ax,d,m,'standardized_beta',1,'G','Adjusted association\n(standardized slope)')
    label(ax,'G','β-containing islets')
    om=pd.read_csv(POS/'h1_welch_omnibus.csv').query('beta_subset == "beta_positive"').iloc[0]
    pw=pd.read_csv(POS/'h1_welch_pairwise.csv').query('beta_subset == "beta_positive"')
    lo,hi=ax.get_ylim();span=hi-lo;cursor=hi
    if star(om.p_value):
        ax.plot([0,2],[cursor,cursor],color='#222',lw=1)
        for i in range(3):ax.plot([i,i],[cursor-.025*span,cursor],color='#222',lw=1)
        ax.text(1,cursor,'Overall '+star(om.p_value),ha='center',va='bottom',fontsize=10);cursor+=.14*span
    for r in pw.itertuples():
        if star(r.p_BH):
            a,b=GROUPS.index(r.group_1),GROUPS.index(r.group_2)
            ax.plot([a,a,b,b],[cursor,cursor+.02*span,cursor+.02*span,cursor],color='#222',lw=1)
            ax.text((a+b)/2,cursor+.02*span,star(r.p_BH),ha='center',va='bottom');cursor+=.15*span
    ax.set_ylim(lo,cursor+.03*span)
    for col,(letter,endpoint,mult,title,ylabel) in enumerate([
        ('H','immune_localization_fraction',100,'Islets without β cells','Core immune fraction (%)\nof core + peri immune cells'),
        ('I','immune_density_core_mm2',1,'Islets without β cells','Core immune cells/mm²')],start=1):
        d=pd.read_csv(ABS/'h1_immune_donor_means.csv').query('endpoint == @endpoint')
        m=pd.read_csv(ABS/'h1_immune_group_means.csv').query('endpoint == @endpoint')
        ax=fig.add_subplot(gs[3,col*2:col*2+2]);disease_dots(ax,d,m,'value',mult,letter,ylabel)
        label(ax,letter,title)
    fig.text(.075,.012,'Points in C–E and G–I represent donors; points in F represent islets. '
             'Black diamonds and bars in G–I show means and 95% CIs.',fontsize=10.5)
    fig.savefig(FIG/'Figure_2_immune_localization.png',dpi=250,facecolor='white')
    if pdf:
        (OUT/'.review').mkdir(exist_ok=True)
        fig.savefig(OUT/'.review/Figure_2_vector.pdf',facecolor='white')
    plt.close(fig)
    pd.DataFrame(COORDINATES).to_csv(DATA/'main_figure_coordinates.csv',index=False)
    write_legend(examples)


def write_legend(examples):
    paragraphs=[
        ('Figure 2. Immune localization in islets with and without beta cells.',
         'The figure uses 1,219 physical islets from the existing H1-eligible cohort: 452 ND, 487 Aab+, '
         'and 280 T1D islets from 7, 7, and 6 donors. Eligibility requires the previously accepted cell '
         'identities, complete core and surrounding acquisition support, at least one immune cell in '
         'core plus peri, and an outer-field area of at least 1,000 square micrometres. The islet subset '
         'is distinct from the complete dataset shown in Figure 1.'),
        ('A-B. Authentic image examples and analysis regions.',
         'Both examples are from T1D donor 6533, with identical channel display limits and approximately '
         '375-micrometre fields. A is Islet 63, containing 60 accepted beta cells; B is Islet 46, with none. '
         'Each was selected closest to its beta-status subset median core area within that donor. '
         'DAPI is blue, CHGA green, and CD45 red. Yellow outlines mark the core, cyan the 0-20-micrometre '
         'peri boundary, and lilac the 20-100-micrometre surrounding-tissue region. Distances are from '
         'the islet boundary. Regions are clipped to accepted tissue geometry; other Islet/Cluster '
         'cores and their peri bands are removed from the surrounding region. The surrounding region '
         'is not a separately identified exocrine compartment. White rings mark accepted immune-cell '
         'centroids, including T cells, B cells, macrophage profiles and Hematopoietic CD45+ cells; '
         'green rings mark accepted focal-core beta-cell centroids. Identities come from the app labels, '
         'not a new CD45 gate or displayed channel brightness. Immune membership uses source '
         'identities before the display grouping used in Figure 1. Scale bars are 50 micrometres. Images '
         'illustrate technique and are not quantitative between-donor protein-intensity comparisons. '
         'Core/peri/surrounding immune counts are 27/36/81 in A and 2/12/76 in B.'),
        ('C. Beta-cell presence defines the two analysis subsets.',
         'Each point is a donor percentage of eligible islets containing at least one beta cell. '
         'Horizontal bars are equal-donor means. There are 866 beta-containing islets (ND 438, Aab+ '
         '386, T1D 42) and 353 beta-absent islets (ND 14, Aab+ 101, T1D 238). No new significance '
         'test is attached to this descriptive cohort panel.'),
        ('D-E. Regional immune density supplies the spatial background.',
         'Each thin connected line belongs to one donor. Its points are arithmetic means of per-islet '
         'immune density in core, peri and surrounding tissue, using the same eligible islets across '
         'all three regions. Density is immune-cell count divided by the actual region area in square '
         'millimetres. Black diamonds and lines are equal-donor group means. D includes 19 donors '
         '(7 ND, 7 Aab+, 5 T1D); E includes 18 (5 ND, 7 Aab+, 6 T1D). A donor with no islets in '
         'a subset contributes no value, not a zero. Shared axes display every observed donor mean. '
         'No new between-region tests were performed.'),
        ('F. Individual measurements underlying the beta-containing-islet association.',
         'Each point is one islet. The horizontal value is 100 times core immune-cell count divided '
         'by core plus peri immune-cell count. This is a count fraction, not an area-normalized '
         'density. The vertical value is beta-cell count divided by core area in square millimetres. '
         'All 866 beta-containing islets remain visible, including those from donors whose adjusted '
         'slope cannot be estimated. No object-level independence is assumed by the disease tests.'),
        ('G. Existing adjusted association and disease comparison.',
         'Each colored point is one donor-specific adjusted slope. The response is core beta-cell '
         'density standardized across the 866 beta-containing islets. Immune fraction and covariates '
         'are standardized within donor. Controls are log core area, log peri/core area ratio, '
         'log(1 + nearby immune count), and log(1 + surrounding immune density). Surrounding density '
         'is displayed in D; the other three inputs are displayed in the companion figure. '
         'The disease tests use 17 estimable donor slopes (7 ND, 7 Aab+, 3 T1D), representing 858 '
         'islets. T1D donors 6550 and 6551 each have four beta-containing islets, insufficient for '
         'the six-parameter donor model; donor 6563 has none. T1D donors 6520 and 6534 have one '
         'residual degree of freedom each. Black diamonds and bars show equal-donor means and '
         '95% t confidence intervals for each disease-group mean. All points and interval limits are displayed.'),
        ('H-I. Existing immune-endpoint comparisons in beta-absent islets.',
         'Each colored point is one donor arithmetic mean of its per-islet immune fraction (H) or '
         'core immune density (I). Black diamonds and bars show group means and 95% t confidence '
         'intervals for each disease-group mean. The comparisons use 5 ND, 7 Aab+, and 6 T1D donors. These are direct comparisons '
         'of immune measurements without the covariate adjustment used in G. Negative interval '
         'limits are mathematical confidence limits, not negative observed counts or densities.'),
        ('Statistics and symbols.',
         'All inferential results are reused from the approved preceding analyses. Welch one-way '
         'ANOVA supplies the omnibus test. Pairwise Welch t-tests use BH adjustment across the three '
         'disease comparisons separately for each endpoint. Omnibus p values are unadjusted. '
         'A three-pronged bracket marks the omnibus result; a two-group bracket marks a pairwise '
         'result. Symbols are * p < 0.05, ** p < 0.01 and *** p < 0.001. Intervals are individual '
         '95% intervals. Exact Welch and rank-comparator results are supplied in the adjacent table. '
         'No biological interpretation or original-plan branch assignment is added.')]
    (OUT/'Figure_2_legend.json').write_text(json.dumps(paragraphs,indent=2)+'\n')
    (OUT/'Figure_2_legend.txt').write_text('\n\n'.join(f'{h}\n{t}' for h,t in paragraphs)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--pdf',action='store_true')
    args=parser.parse_args();main(args.pdf)
