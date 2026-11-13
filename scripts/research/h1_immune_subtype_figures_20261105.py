"""Plot accepted subtype measurements and completed models without interpretation."""
from pathlib import Path
import html
import json
import os
import re
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h1_immune_subtypes_20261105'
FIG=OUT/'figures'
DATA=OUT/'data'
STAT=OUT/'statistics'
GROUPS=['ND','Aab+','T1D']
COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
ASSOC='adjusted_beta_density_slope'
FRACTION='immune_localization_fraction'
DENSITY='immune_density_core_mm2'
ENDPOINT_LABELS={ASSOC:'β-containing: adjusted association',FRACTION:'β-absent: core immune fraction',DENSITY:'β-absent: core immune density'}
mapping=pd.read_csv(DATA/'subtype_mapping.csv').sort_values('plot_order')
raw=pd.read_csv(DATA/'h1_subtype_objects.csv',dtype={'case_id':str})
values=pd.read_csv(STAT/'donor_values.csv',dtype={'case_id':str})
means=pd.read_csv(STAT/'group_means.csv')
tests=pd.read_csv(STAT/'combined_tests.csv')
counts=pd.read_csv(STAT/'counts.csv')
regional=pd.read_csv(DATA/'subtype_regional_density_by_donor.csv',dtype={'case_id':str})
COORDS=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,
                     'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,
                     'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})

def short_label(subtype):
    row=mapping.set_index('subtype_id').loc[subtype]
    if row.subtype_family=='macrophage_profile':
        return row.subtype_label.replace(' LGALS3','\nLGALS3')
    return {'macrophage_all':'All macrophages',
            'hematopoietic_cd45_unsubtyped':'CD45+ (unsubtyped)',
            't_cell_unsubtyped':'T cells (unsubtyped)'}.get(subtype,row.subtype_label)

def star(p):
    if not np.isfinite(p):return ''
    return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''

def dots(ax,subtype,endpoint,groups=GROUPS,context=''):
    d=values[values.subtype_id.eq(subtype)&values.endpoint.eq(endpoint)]
    d=d[d.available & np.isfinite(d.value)]
    m=means[means.subtype_id.eq(subtype)&means.endpoint.eq(endpoint)].set_index('donor_status')
    mult=100 if endpoint==FRACTION else 1
    yvalues=[0.]
    ax.axhline(0,color='#aaa',lw=.7,ls='--',zorder=0)
    ns=[]
    for x,g in enumerate(groups):
        q=d[d.donor_status.eq(g)].sort_values('case_id')
        xx=x+np.linspace(-.14,.14,len(q))
        yy=q.value.to_numpy()*mult
        ax.scatter(xx,yy,s=23,color=COLORS[g],zorder=4)
        yvalues.extend(yy)
        for px,r in zip(xx,q.itertuples()):
            COORDS.append(dict(figure=context,subtype_id=subtype,endpoint=endpoint,kind='donor',
                               case_id=r.case_id,donor_status=g,x=px,y=r.value*mult))
        r=m.loc[g]
        if np.isfinite(r['mean']):
            yvalues.append(r['mean']*mult)
            if np.isfinite(r.lower) and np.isfinite(r.upper):
                ax.errorbar(x+.25,r['mean']*mult,
                            yerr=[[(r['mean']-r.lower)*mult],[(r.upper-r['mean'])*mult]],
                            fmt='D',ms=4,color='#222',lw=1.1,capsize=3,zorder=5)
                yvalues.extend([r.lower*mult,r.upper*mult])
            else:ax.plot(x+.25,r['mean']*mult,'D',ms=4,color='#222')
            COORDS.append(dict(figure=context,subtype_id=subtype,endpoint=endpoint,kind='group_mean',
                               donor_status=g,x=x+.25,y=r['mean']*mult,lower=r.lower*mult,upper=r.upper*mult))
        ns.append(int(r.n_donors))
    lo,hi=min(yvalues),max(yvalues);span=hi-lo
    if span<1e-10:lo,hi,span=(-.05,.05,.1) if endpoint==ASSOC else (-.03,1,1.03)
    cursor=hi+.10*span
    t=tests[tests.subtype_id.eq(subtype)&tests.endpoint.eq(endpoint)]
    if len(groups)==3:
        a=t[t.test.eq('Welch one-way ANOVA')].iloc[0]
        if star(a.p_for_figure):
            ax.plot([0,2],[cursor,cursor],color='#222',lw=.8)
            for i in range(3):ax.plot([i,i],[cursor-.025*span,cursor],color='#222',lw=.8)
            ax.text(1,cursor,'Overall '+star(a.p_for_figure),ha='center',va='bottom',fontsize=8)
            cursor+=.19*span
    for r in t[t.test.eq('Welch t-test')].itertuples():
        if r.group_1 in groups and r.group_2 in groups and star(r.p_for_figure):
            a,b=groups.index(r.group_1),groups.index(r.group_2)
            ax.plot([a,a,b,b],[cursor,cursor+.025*span,cursor+.025*span,cursor],lw=.8,color='#222')
            ax.text((a+b)/2,cursor+.025*span,star(r.p_for_figure),ha='center',va='bottom',fontsize=10)
            cursor+=.19*span
    ax.set(xticks=range(len(groups)),xticklabels=[f'{g}\nn={n}' for g,n in zip(groups,ns)],
           xlim=(-.4,len(groups)-.4),ylim=(lo-.07*span,cursor+.11*span))
    ax.tick_params(length=3)
    if sum(ns)==0:ax.text(.5,.5,'Not estimable',transform=ax.transAxes,ha='center',color='#555',fontsize=10)
    return ns

def summary(ids,endpoint,stem,title,detail=False):
    cols=3 if len(ids)<=6 else 4;rows=int(np.ceil(len(ids)/cols))
    fig,axes=plt.subplots(rows,cols,figsize=(12.2,3.6*rows+1.1),squeeze=False)
    fig.subplots_adjust(left=.075,right=.985,bottom=.12,top=.88,wspace=.38,hspace=.58)
    fig.suptitle(title,fontsize=17,y=.975)
    fig.text(.5,.925,'ND and Aab+ on an enlarged scale' if detail else 'ND, Aab+, and T1D',ha='center',fontsize=11)
    ylabel={ASSOC:'Adjusted association\n(standardized slope)',FRACTION:'Subtype immune cells in core (%)\nof core + peri subtype cells',DENSITY:'Core subtype immune cells/mm²'}[endpoint]
    for i,(ax,subtype) in enumerate(zip(axes.flat,ids)):
        dots(ax,subtype,endpoint,GROUPS[:2] if detail else GROUPS,stem)
        ax.set_title(short_label(subtype),pad=9)
        if i%cols==0:ax.set_ylabel(ylabel)
    for ax in list(axes.flat)[len(ids):]:ax.axis('off')
    fig.text(.075,.060,'Points: donors; n: donors used. Black diamonds and bars: group means and 95% CIs. Each panel has its own y-axis.',fontsize=9)
    fig.text(.075,.028,'Subtype symbols: BH correction across 17 subtypes (overall) or 51 disease pairs. Pooled macrophages use their own comparison family.',fontsize=8.7)
    path=FIG/f'{stem}.png';fig.savefig(path,dpi=200,facecolor='white');plt.close(fig)
    return path

def region_plot(ax,subtype,subset,context):
    q=regional[regional.subtype_id.eq(subtype)&regional.beta_subset.eq(subset)&regional.available]
    order=['core','peri20','outer20_100']
    hi=0
    for g in GROUPS:
        t=q[q.donor_status.eq(g)].pivot(index='case_id',columns='region',values='immune_density_mm2').reindex(columns=order)
        for donor,r in t.iterrows():
            ax.plot(range(3),r.to_numpy(),'o-',color=COLORS[g],alpha=.20,lw=.65,ms=2.7)
            for i,y in enumerate(r):
                COORDS.append(dict(figure=context,subtype_id=subtype,endpoint='regional_'+subset,kind='donor_region',
                                   case_id=donor,donor_status=g,region=order[i],x=i,y=y))
        if len(t):
            ax.plot(range(3),t.mean().to_numpy(),'D-',color=COLORS[g],lw=1.7,ms=4,label=f'{g}: {len(t)} donors')
            hi=max(hi,float(t.max().max()))
    ax.set(xticks=range(3),xticklabels=['Core','Peri\n0–20 µm','Surrounding\n20–100 µm'],
           ylabel='Subtype immune cells/mm²',ylim=(-.025*max(hi,1),max(hi,1)*1.15),xlim=(-.15,2.18))
    ax.legend(frameon=False,fontsize=8,loc='upper left',ncol=3,handlelength=1)

def per_type(subtype):
    q=raw[raw.subtype_id.eq(subtype)]
    fig=plt.figure(figsize=(12,16))
    gs=fig.add_gridspec(4,6,left=.08,right=.975,top=.915,bottom=.065,hspace=.72,wspace=.75)
    label=mapping.set_index('subtype_id').loc[subtype,'subtype_label']
    family=mapping.set_index('subtype_id').loc[subtype,'subtype_family']
    title=('Macrophage phenotype: '+label) if family=='macrophage_profile' else label
    fig.suptitle(title,fontsize=17,y=.982)
    fig.text(.5,.95,'Individual islets → regional immune density → adjusted disease comparison → islets without β cells',ha='center',fontsize=10)
    p=q[q.beta_subset.eq('beta_positive')&q.subtype_present_nearby]
    for i,g in enumerate(GROUPS):
        ax=fig.add_subplot(gs[0,2*i:2*i+2]);a=p[p.donor_status.eq(g)]
        ax.scatter(a.immune_localization_fraction*100,a.beta_density_mm2,color=COLORS[g],alpha=.45,s=11,linewidths=0)
        ax.set(title=f'{g} · {len(a)} islets / {a.case_id.nunique()} donors',xlim=(-3,103),ylim=(-650,20000),
               xlabel='Subtype cells in core (%)\nof core + peri subtype cells')
        if i==0:ax.set_ylabel('Core β cells/mm²')
        else:ax.tick_params(labelleft=False)
        ax.text(-.16,1.08,'ABC'[i],transform=ax.transAxes,fontweight='bold',fontsize=14)
        for r in a.itertuples():COORDS.append(dict(figure=subtype,subtype_id=subtype,endpoint='raw_association',kind='islet',
                                                  case_id=r.case_id,islet_id=r.islet_id,donor_status=g,x=r.immune_localization_fraction*100,y=r.beta_density_mm2))
    for i,(subset,title) in enumerate([('beta_positive','Regional density: islets with β cells'),('beta_absent','Regional density: islets without β cells')]):
        ax=fig.add_subplot(gs[1,3*i:3*i+3]);region_plot(ax,subtype,subset,subtype)
        ax.set_title(title,pad=10)
        ax.text(-.14,1.08,'DE'[i],transform=ax.transAxes,fontweight='bold',fontsize=14)
    for i,groups in enumerate([GROUPS,GROUPS[:2]]):
        ax=fig.add_subplot(gs[2,3*i:3*i+3]);dots(ax,subtype,ASSOC,groups,subtype)
        ax.set(title='Adjusted association: all disease groups' if i==0 else 'Adjusted association: ND–Aab+ enlarged',
               ylabel='Adjusted association\n(standardized slope)')
        ax.text(-.14,1.08,'FG'[i],transform=ax.transAxes,fontweight='bold',fontsize=14)
    for i,endpoint in enumerate([FRACTION,DENSITY]):
        ax=fig.add_subplot(gs[3,3*i:3*i+3]);dots(ax,subtype,endpoint,GROUPS,subtype)
        ax.set(title='Islets without β cells',ylabel='Core subtype immune fraction (%)' if i==0 else 'Core subtype immune cells/mm²')
        ax.text(-.14,1.08,'HI'[i],transform=ax.transAxes,fontweight='bold',fontsize=14)
    fig.text(.08,.025,'A–C: islets with this subtype nearby. D–E: all eligible islets, including zero counts. F–I: donor values; black means and 95% CIs.',fontsize=9)
    path=FIG/f'detail_{subtype}.png';fig.savefig(path,dpi=180,facecolor='white');plt.close(fig)
    return path

COMMON_LEGEND=[
('Cohort and immune identities','The base cohort is the same 1,219 eligible physical islets: 866 contain at least one accepted β cell and 353 contain none. Cell identities, acquisition-edge flags, and core/peri/surrounding geometry are unchanged. The 17 mutually exclusive immune phenotypes follow the app’s source labels. The 12 macrophage phenotypes are also pooled as an additional macrophage analysis. All immune cells are retained as a reference that reproduces the previous results. Endocrine clusters are not pooled with physical islets.'),
('Measurements and denominators','Each subtype fraction is its core cell count divided by its core-plus-peri count. Islets with no cells of that subtype in core plus peri have an undefined fraction and are excluded only from analyses requiring that fraction. Density is subtype cell count divided by the actual region area in mm²; zero counts remain zero densities. Regional plots use all eligible islets within each β-cell subset. Donor values are arithmetic means of the per-islet values, followed by equal-donor group means.'),
('Regions and image examples','Core is the whole islet outline. Peri is the existing 0–20 µm region outside the core. Surrounding tissue is the tissue-clipped 20–100 µm annulus after exclusion of other islet/cluster cores and peri regions. It is not a separately segmented exocrine compartment. The images below illustrate these unchanged regions using all-immune rings; they are not subtype-specific image selections. Scale bars are 50 µm; DAPI blue, CHGA green, CD45 red; core yellow, peri cyan, surrounding lilac; accepted immune cells white rings and β cells green rings.'),
('Adjusted association in islets containing β cells','A separate donor regression uses β-cell density as the response and subtype core fraction as the exposure, adjusting for log core area, log peri/core area ratio, log(1 + nearby subtype count), and log(1 + surrounding subtype density). The response is standardized across subtype-present β-containing islets; predictors are standardized within donor. The original six-parameter model is retained. Full rank and positive residual degrees of freedom are required. Scaling and included islets can differ by subtype; disease comparisons are within each subtype. An enlarged ND–Aab+ view repeats the same values on a narrower axis.'),
('Islets without β cells','The two approved outcomes remain core immune fraction and core immune density, now for each subtype. Fraction comparisons average defined fractions per donor. Density comparisons include all 353 β-absent islets, including subtype-zero islets. A donor with no islets in a β-cell subset contributes no value. These direct comparisons of donor means use no covariate adjustment.'),
('Statistics and plotting symbols','Welch one-way ANOVA and pairwise Welch t-tests compare donor-level values. Kruskal–Wallis and Wilcoxon rank-sum results are supplied as the existing alternative tests. For the 17 individual subtypes, figure symbols use BH correction over 17 planned overall tests or 51 planned disease-pair tests, separately for each endpoint and test family. All-immune and pooled-macrophage references retain three-pair BH correction and unadjusted overall tests. Raw p values, the original within-subtype correction, and the across-subtype correction are all reported. * p < 0.05; ** p < 0.01; *** p < 0.001. “Overall” marks a three-group test; a two-group bracket marks that pair. Unavailable tests remain explicitly not estimable. Black diamonds and bars show group means and individual 95% t confidence intervals; every plotted point and interval is included in each axis range. Single-donor groups have no group confidence interval. Mathematical t intervals can extend below zero or above 100%; observed densities remain nonnegative and observed fractions remain between 0 and 100%.')]

def url(path):return os.path.relpath(path,OUT)
def table(frame):
    return frame.to_html(index=False,classes='data',border=0,na_rep='—',float_format=lambda x:f'{x:.6g}')
def img(path,alt):return f'<a href="{html.escape(url(path))}"><img src="{html.escape(url(path))}" alt="{html.escape(alt)}"></a>'

def write_html(paths,details):
    overview=ROOT/'output/h1_multipanel_20261105/dataset_overview'
    f1=overview/'figures/dataset_overview.png'
    pieces=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Immune-subtype islet analysis</title><style>body{margin:0;background:#f3f5f7;color:#20262d;font:16px/1.5 system-ui,sans-serif}main{max-width:1400px;margin:auto;padding:24px}section,header{background:white;padding:28px;margin:0 0 24px;border-radius:6px}h1{font-size:28px}h2{font-size:23px}h3{font-size:18px}img{width:100%;display:block}a{color:#215b83}p{max-width:1100px}nav{display:flex;gap:16px;flex-wrap:wrap}.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:12px;margin:14px 0}th,td{padding:7px;text-align:left;vertical-align:top;border-bottom:1px solid #dce2e7}th{background:#eaf0f3}tr:nth-child(even){background:#f7f9fa}.examples{display:grid;grid-template-columns:1fr 1fr;gap:18px}.note{font-size:14px;color:#53606a}summary{cursor:pointer;font-weight:bold}.subtypes{columns:3}@media(max-width:800px){main{padding:8px}section,header{padding:16px}.examples{grid-template-columns:1fr}.subtypes{columns:1}}</style><main><header><h1>Immune-subtype islet analysis</h1><p>Repeat of the established analysis using current app immune identities. Physical islets remain separate from endocrine clusters. Prepared 5 November 2026.</p><nav><a href="#dataset">Dataset overview</a><a href="#methods">Measurements and methods</a><a href="#summary">Disease comparisons</a><a href="#details">Each subtype</a><a href="#files">Files</a></nav></header>''',
            '<section id="dataset"><h2>Figure 1. Complete dataset overview</h2>',img(f1,'Complete 20-donor dataset'),
            '<p>'+html.escape((overview/'figures/dataset_overview_legend.txt').read_text())+'</p></section>',
            '<section id="methods"><h2>Measurements and methods</h2>']
    for title,body in COMMON_LEGEND:pieces.append(f'<h3>{html.escape(title)}</h3><p>{html.escape(body)}</p>')
    pieces.append('<div class="examples">')
    for subset in ['beta_positive','beta_absent']:
        path=ROOT/f'output/h1_multipanel_20261105/examples/{subset}_chga_regions_cells.png'
        pieces.append(img(path,'Region example with all immune cells'))
    pieces.append('</div><p class="note">T1D donor 6533: Islet 63 contains β cells; Islet 46 contains none. These are the same image examples used in the preceding figure.</p></section><section id="summary"><h2>Disease comparisons</h2>')
    for title,path in paths:pieces.extend([f'<h3>{html.escape(title)}</h3>',img(path,title)])
    pieces.append('</section><section id="details"><h2>Subtype measurements, coverage, and statistics</h2><ul class="subtypes">')
    for r in mapping.itertuples():pieces.append(f'<li><a href="#{r.subtype_id}">{html.escape(r.subtype_label)}</a></li>')
    pieces.append('</ul></section>')
    for r in mapping.itertuples():
        sid=r.subtype_id
        pieces.extend([f'<section id="{sid}"><h2>{html.escape(r.subtype_label)}</h2>',img(details[sid],r.subtype_label),
                       '<p class="note">A–C: individual β-containing islets with this subtype in core or peri. D–E: regional densities including zero counts. F: adjusted donor associations; G: the same ND–Aab+ values enlarged. H–I: β-absent donor fractions and core densities. n in F–I counts donors used. Colored points/lines identify ND, Aab+, and T1D consistently. No significance symbol is assigned to an unavailable test.</p>',
                       '<h3>Sample sizes</h3><div class="scroll">'])
        c=counts[counts.subtype_id.eq(sid)].copy();c['endpoint']=c.endpoint.map(ENDPOINT_LABELS)
        c=c[['endpoint','donor_status','n_base_islets','n_donors_available','n_islets_available','n_donors_analyzed','n_islets_analyzed','n_unestimable_donors']]
        c=c.rename(columns={'endpoint':'Measurement','donor_status':'Disease','n_base_islets':'Eligible islets',
            'n_donors_available':'Donors with measurements','n_islets_available':'Islets with measurements',
            'n_donors_analyzed':'Analyzed donors','n_islets_analyzed':'Analyzed islets',
            'n_unestimable_donors':'Donors without an estimate'})
        pieces.extend([table(c),'</div><h3>Statistics</h3><div class="scroll">'])
        t=tests[tests.subtype_id.eq(sid)].copy();t['endpoint']=t.endpoint.map(ENDPOINT_LABELS)
        t['degrees_of_freedom']=[f'{a:g}, {b:.5g}' if np.isfinite(a) else f'{d:.5g}' if np.isfinite(d) else '—'
                                 for a,b,d in zip(t.df_num,t.df_den,t.df)]
        t=t[['endpoint','test','comparison','n_donors','statistic','degrees_of_freedom','p_value','p_BH_within_subtype','p_BH_across_subtypes','p_for_figure','status','reason']]
        t=t.rename(columns={'endpoint':'Measurement','test':'Test','comparison':'Comparison','n_donors':'Donors',
             'statistic':'Statistic','degrees_of_freedom':'Degrees of freedom','p_value':'Raw p',
             'p_BH_within_subtype':'BH p: three disease pairs','p_BH_across_subtypes':'BH p: across subtypes',
             'p_for_figure':'p used for symbols','status':'Test availability','reason':'Reason if unavailable'})
        pieces.extend([table(t),'</div><details><summary>Donor values and model availability</summary><div class="scroll">'])
        v=values[values.subtype_id.eq(sid)].copy();v['endpoint']=v.endpoint.map(ENDPOINT_LABELS)
        v=v[['endpoint','case_id','donor_status','n_base_islets','n_islets','value','available','reason']].rename(columns={
            'endpoint':'Measurement','case_id':'Donor','donor_status':'Disease','n_base_islets':'Eligible islets',
            'n_islets':'Islets with measurements','value':'Donor value','available':'Available','reason':'Reason if unavailable'})
        pieces.extend([table(v),'</div><p class="note">Donor values use standardized slopes, fractions from 0 to 1, or cells/mm² as appropriate. Fraction plots display percentages.</p></details></section>'])
    pieces.append('<section id="files"><h2>Analysis files</h2><ul>')
    links=[(OUT/'statistics/combined_tests.csv','All test results'),(OUT/'statistics/group_means.csv','Group means and confidence intervals'),
           (OUT/'statistics/donor_coefficients.csv','Donor coefficients and model availability'),(DATA/'subtype_mapping.csv','Exact source subtype definitions'),
           (OUT/'source_validation.json','Count and source validation'),(OUT/'statistics/validation.json','Model validation'),
           (OUT/'statistics/methods.txt','Statistical methods'),(ROOT/'output/pdf/Immune_subtype_islet_analysis_20261105.pdf','Figure and statistics PDF')]
    for path,label in links:pieces.append(f'<li><a href="{html.escape(url(path))}">{html.escape(label)}</a></li>')
    pieces.append('</ul><p class="note">Source: the November 2 component-app data matched to the November 4 production data receipt. No retyping, pipeline rebuild, biological interpretation, or Prism export was performed.</p></section></main></html>')
    (OUT/'index.html').write_text(''.join(pieces))
    (OUT/'figure_legends.json').write_text(json.dumps(COMMON_LEGEND,indent=2,ensure_ascii=False)+'\n')

def main():
    FIG.mkdir(exist_ok=True)
    broad=mapping[mapping.subtype_family.isin(['nonmacrophage','macrophage_aggregate'])].subtype_id.tolist()
    mac=mapping[mapping.subtype_family.eq('macrophage_profile')].subtype_id.tolist()
    paths=[]
    for prefix,ids,label in [('broad',broad,'Immune cell classes'),('macrophage',mac,'Macrophage phenotypes')]:
        for detail in [False,True]:
            stem=f'{prefix}_association_'+('detail' if detail else 'full')
            title=f'{label}: adjusted associations in β-containing islets'
            paths.append((title+(' — ND–Aab+ detail' if detail else ''),summary(ids,ASSOC,stem,title,detail)))
        for endpoint,suffix,title in [(FRACTION,'fraction','core immune fraction'),(DENSITY,'density','core immune density')]:
            stem=f'{prefix}_beta_absent_{suffix}';caption=f'{label}: {title} in islets without β cells'
            paths.append((caption,summary(ids,endpoint,stem,caption)))
    details={sid:per_type(sid) for sid in mapping.subtype_id}
    pd.DataFrame(COORDS).to_csv(DATA/'figure_coordinates.csv',index=False)
    write_html(paths,details)
    print(json.dumps({'summary_figures':len(paths),'subtype_details':len(details),'coordinate_rows':len(COORDS),'html':str(OUT/'index.html')}))

if __name__=='__main__':main()
