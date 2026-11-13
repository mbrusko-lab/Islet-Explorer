"""Separate physical-class endocrine quantity and app-state comparisons."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/remaining_hypotheses_20261105/h5'
SOURCE=ROOT/'output/app_hypotheses_20261104/shared/objects.parquet'
GROUPS=['ND','Aab+','T1D']
COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
NAMES={'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
ENDO=['beta','alpha','delta','chga_hormone_negative']
LABELS={'beta':'β cells','alpha':'α cells','delta':'δ cells','chga_hormone_negative':'CHGA+ hormone-negative cells'}
MANIFEST=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})


def save(fig,stem,title,legend,cl):
    path=OUT/'figures'/f'{stem}.png'
    fig.savefig(path,dpi=180,bbox_inches='tight',facecolor='white')
    fig.savefig(path.with_suffix('.svg'),bbox_inches='tight',facecolor='white')
    plt.close(fig)
    path.with_suffix('.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis='H5',title=title,path=str(path),legend=legend,object_class=cl))


def star(p):return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''


def means_plot(ax,values,tests,endpoint,title,ylabel):
    z=values[values.endpoint.eq(endpoint)]
    ps=tests[tests.endpoint.eq(endpoint)&tests.test.eq('Welch t-test')]
    allowed=set(ps.group_1).union(ps.group_2)
    groups=[g for g in GROUPS if g in allowed]
    if not groups:return False
    limits=[0.]
    for i,g in enumerate(groups):
        a=z[z.donor_status.eq(g)].sort_values('case_id');v=a.value.to_numpy();n=len(v)
        mean=v.mean();ci=stats.t.ppf(.975,n-1)*stats.sem(v)
        ax.scatter(i+np.linspace(-.12,.12,n),v,color=COLORS[g],s=26,zorder=3)
        ax.errorbar(i+.22,mean,yerr=ci,fmt='D',color='#222',ms=4,capsize=3)
        limits.extend(v.tolist()+[mean-ci,mean+ci])
    lo,hi=min(limits),max(limits);span=max(hi-lo,1e-6);cursor=hi+.08*span
    for r in ps.itertuples():
        if star(r.p_bh_family):
            a,b=groups.index(r.group_1),groups.index(r.group_2)
            ax.plot([a,a,b,b],[cursor,cursor+.02*span,cursor+.02*span,cursor],color='#222',lw=.8)
            ax.text((a+b)/2,cursor+.02*span,star(r.p_bh_family),ha='center',va='bottom')
            cursor+=.18*span
    ns=[int(z.donor_status.eq(g).sum()) for g in groups]
    ax.set(xticks=range(len(groups)),xticklabels=[f'{g}\nn={n}' for g,n in zip(groups,ns)],
           xlim=(-.4,len(groups)-.4),ylim=(lo-.07*span,cursor+.13*span),title=title,ylabel=ylabel)
    return True


def main():
    for folder in ['data','statistics','figures','audit']:(OUT/folder).mkdir(parents=True,exist_ok=True)
    d=pd.read_parquet(SOURCE);d.case_id=d.case_id.astype(str)
    clusters=sorted(d['leiden_0.5'].dropna().unique().astype(int))
    spec={'hypothesis':'H5','amendment':'Accepted count/composition replacement; quantitative INS endpoint superseded',
          'physical_classes':['Islet','EndocrineCluster'],'primary':'Percent core-complete paired objects with at least one accepted beta cell',
          'secondary':['four endocrine fractions','beta density','CHGA+ hormone-negative density','occupancy of every saved Leiden 0.5 state'],
          'statistical_unit':'donor','tests':['Welch ANOVA','Welch t-test','Kruskal-Wallis','Wilcoxon rank-sum'],
          'families':'Within each physical class and test: primary one omnibus/3 disease pairs; secondary 6+11 endpoints and 3*(6+11) pairs. Planned sizes retained for uncomputed tests.',
          'selection':'Calculated Welch pairwise tests determine shown endpoints/groups; never significance.',
          'occupancy_denominator':'Core-and-20um-complete paired objects in saved composition embedding, within physical class and donor',
          'quantity_denominator':'All core-complete paired objects within physical class and donor; endocrine fractions defined only when named endocrine count >0',
          'saved_states':[int(x) for x in clusters]}
    plots_only = '--plots-only' in sys.argv
    if not plots_only:
        (OUT/'analysis_specification_before_fit.json').write_text(json.dumps(spec,indent=2))
    rows=[];occ=[]
    for (cl,case,g),z in d[d.core_complete].groupby(['object_class','case_id','donor_status'],observed=True):
        iso=z[z.eligible_plotted]
        measures={'beta_presence_percent':(100*z.beta_presence.mean(),len(z))}
        for k in ENDO:
            v=z[k+'_endocrine_fraction'].dropna();measures[k+'_endocrine_percent']=(100*v.mean(),len(v))
        for k in ['beta','chga_hormone_negative']:
            measures[k+'_density_mm2']=(z[k+'_density_mm2'].mean(),len(z))
        for cluster in clusters:
            n=int(iso['leiden_0.5'].eq(cluster).sum());v=100*n/len(iso) if len(iso) else np.nan
            measures[f'cluster_{cluster}_occupancy_percent']=(v,len(iso))
            occ.append(dict(object_class=cl,case_id=case,donor_status=g,cluster=int(cluster),n_objects=n,denominator=len(iso),value=v))
        for endpoint,(value,n) in measures.items():
            if np.isfinite(value):rows.append(dict(object_class=cl,case_id=case,donor_status=g,endpoint=endpoint,value=value,n_objects=n,family='primary' if endpoint=='beta_presence_percent' else 'secondary'))
    values=pd.DataFrame(rows);occupancy=pd.DataFrame(occ)
    if not plots_only:
        values.to_csv(OUT/'data/donor_values.csv',index=False)
        occupancy.to_csv(OUT/'data/donor_state_occupancy.csv',index=False)
    assert np.allclose(occupancy[occupancy.denominator.gt(0)].groupby(['object_class','case_id']).value.sum(),100)
    if not plots_only:
        d[d.core_complete].to_parquet(OUT/'data/core_complete_objects.parquet',index=False)
        subprocess.run(['Rscript',str(ROOT/'scripts/research/remaining_h5_tests_20261105.R'),str(OUT)],check=True)
    tests=pd.read_csv(OUT/'statistics/calculated_tests.csv')
    selected=set(zip(tests.loc[tests.test.eq('Welch t-test'),'object_class'],tests.loc[tests.test.eq('Welch t-test'),'endpoint']))
    legend=('Each point is one donor; black diamonds and bars are means and 95% t confidence intervals. Physical islets and endocrine clusters are analyzed separately. '
            'Quantity includes all core-complete paired objects; density is the donor mean of object cell counts divided by core area. Composition is the donor mean fraction among the four accepted endocrine cell types. '
            'Saved composition-state occupancy uses the donor’s core-and-20-µm-complete objects of that physical class in the existing embedding. '
            'Welch one-way ANOVA and two-sided Welch t-tests compare disease groups; calculated Kruskal–Wallis and Wilcoxon tests are also supplied. '
            'Stars mark pairwise BH-corrected p values: *<0.05, **<0.01, ***<0.001. Primary beta presence uses three planned pairs; secondary endpoints use 51 planned pairs per physical class. Only calculated comparisons appear, including nonsignificant comparisons.')
    for cl in NAMES:
        v=values[values.object_class.eq(cl)];t=tests[tests.object_class.eq(cl)];z=d[d.object_class.eq(cl)&d.eligible_plotted]
        stem='islets' if cl=='Islet' else 'clusters'
        suites=[('quantity',[('beta_presence_percent','Objects containing β cells','Objects with ≥1 β cell (%)'),('beta_density_mm2','β-cell density','Core β cells/mm²'),('chga_hormone_negative_density_mm2','CHGA+ hormone-negative density','Core CHGA+ hormone-negative cells/mm²')]),
                ('composition',[(k+'_endocrine_percent',LABELS[k],'Core endocrine cells (%)') for k in ENDO])]
        for key,items in suites:
            items=[x for x in items if (cl,x[0]) in selected]
            if not items:continue
            fig,axes=plt.subplots(1,len(items),figsize=(4.1*len(items),4.4),layout='constrained',squeeze=False)
            for ax,item in zip(axes.flat,items):means_plot(ax,v,t,*item)
            title=NAMES[cl]+': endocrine '+key;fig.suptitle(title,fontsize=15)
            save(fig,stem+'_'+key,title,legend,cl)
        eligible_clusters=[c for c in clusters if (cl,f'cluster_{c}_occupancy_percent') in selected]
        if eligible_clusters:
            cols=3;nr=(len(eligible_clusters)+cols-1)//cols
            fig,axes=plt.subplots(nr,cols,figsize=(12.3,3.8*nr),layout='constrained',squeeze=False)
            for ax,c in zip(axes.flat,eligible_clusters):means_plot(ax,v,t,f'cluster_{c}_occupancy_percent',f'Composition state {c}','Embedded objects (%)')
            for ax in list(axes.flat)[len(eligible_clusters):]:ax.set_visible(False)
            title=NAMES[cl]+': composition-state occupancy';fig.suptitle(title,fontsize=15)
            save(fig,stem+'_occupancy',title,legend,cl)
        fig,axes=plt.subplots(2,3,figsize=(13,8),layout='constrained')
        for g in GROUPS:
            q=z[z.donor_status.eq(g)];axes[0,0].scatter(q.umap_1,q.umap_2,c=COLORS[g],s=12,label=f'{g}: {len(q)} objects',alpha=.6)
        axes[0,0].legend(frameon=False,fontsize=8);axes[0,0].set_title('Disease groups')
        for ax,col,title,cmap in [(axes[0,1],'leiden_0.5','Saved composition states','tab20'),(axes[0,2],'pt_rank','App rank pseudotime','viridis')]:
            if col=='leiden_0.5':cmap=ListedColormap(plt.get_cmap('tab20')(np.arange(11)))
            q=z[np.isfinite(z[col].astype(float))];s=ax.scatter(q.umap_1,q.umap_2,c=q[col].astype(float),cmap=cmap,s=12,vmin=0,vmax=10 if col=='leiden_0.5' else 1)
            fig.colorbar(s,ax=ax,label=title,ticks=range(11) if col=='leiden_0.5' else None);ax.set_title(title)
        for ax in axes[0]:ax.set(xlabel='UMAP 1',ylabel='UMAP 2',xlim=(d.umap_1.min()-1,d.umap_1.max()+1),ylim=(d.umap_2.min()-1,d.umap_2.max()+1))
        for ax,col,title in zip(axes[1],['beta_endocrine_fraction','chga_hormone_negative_endocrine_fraction','immune_localization_fraction'],['β-cell fraction','CHGA+ hormone-negative fraction','Core immune fraction']):
            for g in GROUPS:
                q=z[z.donor_status.eq(g)&np.isfinite(z.pt_rank)&np.isfinite(z[col])]
                ax.scatter(q.pt_rank,q[col]*100,color=COLORS[g],alpha=.4,s=12)
            ax.set(xlabel='App rank pseudotime',ylabel=title+' (%)',title=title,xlim=(0,1),ylim=(-3,103))
        title=NAMES[cl]+': saved app states and measured fractions';fig.suptitle(title,fontsize=15)
        save(fig,stem+'_app_states',title,'Fixed app UMAP coordinates, Leiden 0.5 labels and full-fit rank pseudotime snapshot; no representation was refitted or reranked. One point is an object with a complete core and 20-µm neighborhood. Lower panels show existing endocrine composition or core/(core+peri) immune fraction against app rank pseudotime. These are descriptive views of the measured objects; they do not provide an independent hypothesis test of features used to construct pseudotime.',cl)
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False))
    (OUT/'methods.txt').write_text(legend+'\nThe original quantitative INS endpoint is superseded by the approved count/composition amendment.\n')
    validation=dict(status='passed',source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        source_objects=len(d),core_complete_by_class=d.groupby('object_class').core_complete.sum().astype(int).to_dict(),
        donor_values=len(values),calculated_tests=len(tests),figures=len(MANIFEST),state_occupancy_sums_to_100=True,
        source_retyped=False,app_representation_refitted=False,prism_exports=0,interpretation_added=False)
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2));print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
