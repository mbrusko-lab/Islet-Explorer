#!/usr/bin/env python3
"""Current-data H6–H8 figures; no interpretation or Prism files."""
from pathlib import Path
import os,json,hashlib,gzip,xml.etree.ElementTree as ET
os.environ.setdefault('MPLCONFIGDIR','/tmp/islet_nov_mpl')
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection,PatchCollection
from matplotlib.patches import Rectangle
ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'output/app_hypotheses_20261104/h6_h8'
OUT=ROOT/'output/remaining_hypotheses_20261105/h6_h8'
FIG=OUT/'figures';FIG.mkdir(exist_ok=True,parents=True)
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
STATES=['ND','Aab+','T1D'];COLORS={'ND':'#4477AA','Aab+':'#CC6633','T1D':'#228833'}
CLASS={'Islet':'Islets','EndocrineCluster':'Endocrine clusters','EndocrineSingle':'Endocrine singles','Tissue':'Tissue'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.labelsize':11,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
vals=pd.read_csv(OUT/'statistics/donor_values.csv',dtype={'case_id':str})
means=pd.read_csv(OUT/'statistics/group_means.csv')
tests=pd.read_csv(OUT/'statistics/tests.csv')
objects=pd.read_csv(OUT/'data/model_objects.csv',dtype={'case_id':str})
manifest=[];bounds=[]

def select(frame,h,cl,endpoint):
    return frame[frame.hypothesis.eq(h)&frame.object_class.eq(cl)&frame.endpoint.eq(endpoint)]

def ptext(x):return f'{x:.3g}'

def statistical_legend(h,panels):
    chunks=[]
    for i,(cl,endpoint,title,ylab,scale) in enumerate(panels):
        d=select(tests,h,cl,endpoint)
        chunks.append(f'{chr(65+i)}. {title} ({CLASS[cl]}).')
        for r in d[d.test.isin(['Welch ANOVA','Welch t-test','One-sample t-test'])].itertuples():
            txt=f'{r.test}, {r.comparison}: n={int(r.n_donors)} donors, p={ptext(r.p_value)}, BH q={ptext(r.p_adjusted)}'
            if np.isfinite(r.estimate):txt+=f', estimate={r.estimate*scale:.4g}, 95% CI [{r.lower*scale:.4g}, {r.upper*scale:.4g}]'
            chunks.append(txt+'.')
    return ' '.join(chunks)

def save(fig,h,title,stem,legend,cl):
    for ext in ['png','svg']:fig.savefig(FIG/f'{stem}.{ext}',dpi=170,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    leg=FIG/f'{stem}_legend.txt';leg.write_text(legend+'\n')
    manifest.append({'hypothesis':h,'title':title,'path':str(FIG/f'{stem}.png'),'svg':str(FIG/f'{stem}.svg'),'legend':legend,'legend_path':str(leg),'object_class':cl})

def disease_panel(ax,h,cl,endpoint,title,ylabel,scale=1):
    d=select(vals,h,cl,endpoint);m=select(means,h,cl,endpoint)
    states=[g for g in STATES if g in set(d.donor_status)]
    if not states:raise ValueError((h,cl,endpoint,'not calculable'))
    plotted=[]
    for i,g in enumerate(states):
        v=d[d.donor_status.eq(g)].sort_values('case_id');y=v.value.to_numpy()*scale
        ax.scatter(i+np.linspace(-.11,.11,len(y)),y,s=29,color=COLORS[g],edgecolors='white',linewidths=.35,zorder=3)
        r=m[m.donor_status.eq(g)].iloc[0];mid=r['mean']*scale;lo=r.lower*scale;hi=r.upper*scale
        ax.errorbar(i,mid,[[mid-lo],[hi-mid]],fmt='none',ecolor='#222222',capsize=4,lw=1.3,zorder=4)
        ax.plot([i-.16,i+.16],[mid,mid],color='#222222',lw=1.6,zorder=4)
        plotted.extend([*y,lo,hi])
    if d.kind.iloc[0]=='slope':ax.axhline(0,color='#999999',lw=.8,ls='--')
    low,high=min(plotted),max(plotted);span=high-low if high>low else max(abs(low)*.15,.1)
    low-=span*.1;high+=span*.12
    pairs=select(tests,h,cl,endpoint);pairs=pairs[pairs.test.eq('Welch t-test')&pairs.p_adjusted.lt(.05)]
    step=span*.14
    for r in pairs.itertuples():
        a,b=states.index(r.group_1),states.index(r.group_2);y=high
        ax.plot([a,a,b,b],[y,y+step*.2,y+step*.2,y],lw=.9,color='black')
        ax.text((a+b)/2,y+step*.24,'***'if r.p_adjusted<.001 else'**'if r.p_adjusted<.01 else'*',ha='center',va='bottom',fontsize=12)
        high+=step
    ax.set_ylim(low,high+span*.10);ax.set_xlim(-.45,len(states)-.55)
    ax.set(xticks=range(len(states)),xticklabels=[f'{g}\n(n={sum(d.donor_status.eq(g))})'for g in states],ylabel=ylabel,title=title)
    bounds.append({'hypothesis':h,'class':cl,'endpoint':endpoint,'all_points_and_intervals_visible':all(ax.get_ylim()[0]<=y<=ax.get_ylim()[1]for y in plotted),'groups':states})

def disease_figure(h,title,stem,panels,method,cl):
    panels=[p for p in panels if len(select(vals,h,p[0],p[1]))]
    if not panels:return
    nc=2 if len(panels)==4 else min(3,len(panels));nr=int(np.ceil(len(panels)/nc))
    fig,axes=plt.subplots(nr,nc,figsize=(4.0*nc,4.1*nr),squeeze=False,layout='constrained')
    for i,(a,p) in enumerate(zip(axes.flat,panels)):
        obj,end,ttl,yl,sc=p;disease_panel(a,h,obj,end,ttl,yl,sc);a.text(-.18,1.07,chr(65+i),transform=a.transAxes,fontweight='bold',fontsize=14)
    for a in axes.flat[len(panels):]:a.remove()
    fig.suptitle(title,fontsize=15)
    common='Each colored point is one donor; horizontal marks are group means and bars are 95% t confidence intervals. Donors have equal weight. Disease comparisons use two-sided Welch t tests and Welch ANOVA where calculated; Kruskal–Wallis and Wilcoxon rank-sum results accompany them in statistics/tests.csv. Asterisks denote BH-adjusted pairwise q<0.05 (*), q<0.01 (**), or q<0.001 (***); absence of a bracket does not suppress the calculated comparison. Only groups participating in a calculated disease comparison are displayed. '
    save(fig,h,title,stem,common+method+' '+statistical_legend(h,panels),cl)

def primary_figures():
    for cl in ['Islet','EndocrineCluster']:
        slug=cl.lower()
        ps=[(cl,'measurement_combined_excess','Excess β–α/δ adjacency','Observed − permuted adjacency (%)',100),(cl,'measurement_nearby_density','Nearby immune density','Core + 20-µm peri immune cells/mm²',1),(cl,'primary','Adjacency–β-density association','Adjusted standardized coefficient',1)]
        disease_figure('H6',f'Endocrine adjacency — {CLASS[cl].lower()}',f'h6_{slug}_main',ps,'The adjacency denominator is all endocrine centroid-neighbor edges within 20 µm. Excess is observed β–α/δ edge fraction minus the mean of 1,999 existing within-object label permutations preserving cell counts and geometry. Primary donor OLS uses β-cell density as response and excess adjacency as exposure, adjusting for β fraction and log1p unique core+peri immune count. The outcome is standardized across objects of this physical class and predictors within donor. Constant controls are omitted. Coefficient one-sample t tests against zero are given in this legend and the table, separately from disease comparisons. Counts and densities use accepted typed cells and corrected complete-region measurements. The plotted measurement cohort preserves the existing graph eligibility; it is larger than the subset with a calculated donor slope. H6 requires β-bearing objects. The general core β-cell-density disease comparison appears once in the endocrine-quantity figure for this physical class (H5). H6 uses its graph-eligible β-bearing cohort; those separate donor β-density values and tests remain in the statistical tables.',cl)
        ps=[(cl,f'{c}_component',f'{lab} adjacency','Adjusted standardized coefficient',1)for c,lab in [('alpha','α'),('delta','δ')]]
        disease_figure('H6',f'α and δ adjacency — {CLASS[cl].lower()}',f'h6_{slug}_components',ps,'Separate α and δ excess-adjacency exposures use the same outcome, controls and fixed-composition permutation data as the combined measurement. Component comparisons have their own declared BH family.',cl)
        disease_figure('H6',f'Composition and size matched β-cell density — {CLASS[cl].lower()}',f'h6_{slug}_matched',[(cl,'matched_composition_size','Positive versus nonpositive excess','Within-stratum β-density difference\n(cells/mm² core)',1)],'The established current-data tertile boundaries for β fraction, δ fraction and log core area are retained. Within each donor and physical class, strata containing both positive and nonpositive excess adjacency contribute the positive-minus-nonpositive mean β-density difference. Each donor value averages its paired strata equally. The zero comparison is a donor-level paired-difference test, not a standardized regression coefficient. No new cutoffs are selected. Group comparisons use their own declared BH family.',cl)
        ps=[(cl,'measurement_image_nerve_near_cd31_20um','Nerve–vessel proximity','Peri nerve area within 20 µm\nof vessels (%)',100),(cl,'measurement_image_nerve_area_fraction','Nerve abundance','B3TUBB-positive peri area (%)',100),(cl,'measurement_image_cd31_area_fraction','Vessel abundance','Vessel-supported peri area (%)',100),(cl,'primary','Proximity–β-density association','Adjusted standardized coefficient',1)]
        disease_figure('H7',f'Neurovascular proximity — {CLASS[cl].lower()}',f'h7_{slug}_main',ps,'Primary proximity uses the previously computed INS-independent B3TUBB mask from each current TIFF (cached per-image threshold, components ≥2 µm²) and current accepted capillary geometry. It is the fraction of nerve-mask area in tissue-supported 0–20 µm peri tissue lying within 20 µm of a vessel; all endocrine outlines are excluded. Primary donor OLS models log1p core β-cell density, including zero-β objects, using proximity, nerve area fraction, vessel area fraction and log1p nearby immune density. The outcome is standardized across this physical class and predictors within donor. A missing nerve mask area leaves proximity undefined and contributes no proximity estimate. Measurement panels retain their finite denominators; the conditional model uses complete covariates. No cross-image INS intensity is used. The general core β-cell-density disease comparison appears once in the endocrine-quantity figure for this physical class (H5). H7 uses its complete-neighborhood measurement cohort; those separate donor β-density values and tests remain in the statistical tables.',cl)
        names=[('geometry20','Accepted masks: 20 µm'),('geometry10','Accepted masks: 10 µm'),('geometry5','Accepted masks: 5 µm'),('gap43','GAP43-supported: 20 µm')]
        disease_figure('H7',f'Neurovascular sensitivity checks — {CLASS[cl].lower()}',f'h7_{slug}_sensitivities',[(cl,e,l,'Adjusted standardized coefficient',1)for e,l in names],'The first three panels use accepted nerve/capillary geometry and corresponding abundance covariates. The final panel restricts the B3TUBB mask to GAP43-positive area and uses image-mask abundance controls. The response is log1p β-cell density including zeros; nearby immune density remains a control. These four companion models have a separate declared BH family.',cl)
    census=[('EndocrineCluster','density_small_beta_cluster_observed','Small β-bearing clusters'),('Islet','density_small_beta_islet','Small β-bearing islets'),('Islet','density_large_beta_islet','Larger β-bearing islets'),('EndocrineSingle','density_beta_single','β-bearing single cells')]
    disease_figure('H8','β-bearing endocrine objects in the tissue census','h8_census',[(cl,e,l,'Objects/mm² valid tissue',1)for cl,e,l in census],'The endpoint is an accepted EndocrineCluster with 2–9 typed endocrine core cells, including at least one β cell. Small Islets use the same endocrine-count range; larger Islets have ≥10 endocrine cells. Singles are donor-level density companions. Counts are divided by each donor’s valid sampled tissue area. Physical classes remain distinct. This census includes objects outside the composition embedding. Missing-identity and eligibility sensitivities are reported separately.','Separate physical classes')
    panels=[('Tissue','measurement_area','Sampled tissue denominator','Valid tissue area (mm²)',1),('Tissue','measurement_tiles','Complete tile census','Number of 200-µm tissue tiles',1),('Tissue','measurement_zero_object','Tiles without endocrine objects','Zero-object tiles (%)',1),('Tissue','measurement_immune_cells','Immune field','Immune cells/mm² valid tissue',1),('Tissue','measurement_epithelial_positive_cells','Epithelial-marker field','CK19+ or panCK+ cells/mm²',1),('Tissue','measurement_stromal_positive_cells','Stromal-marker field','SMA+ or VIM+ cells/mm²',1)]
    disease_figure('H8','Tissue coverage and measured fields','h8_tissue_foundation',panels,'Each positive-area 200-µm tile enters the census, including tiles with zero endocrine objects and zero endpoint objects. Zero-object tiles have no geometric endocrine object centroid. Field densities use summed cell counts divided by summed valid area. Epithelial/stromal fields use accepted per-image binary-positive calls in extraendocrine cells. These six foundation measurements form their own six-overall/18-pair BH family.','Tissue')
    fields=[('immune','Immune cells'),('epithelial','CK19+ or panCK+ cells'),('stromal','SMA+ or VIM+ cells')]
    disease_figure('H8','Tissue fields and small β-bearing cluster density','h8_primary',[( 'EndocrineCluster',f'primary_200um_{e}',l,'Adjusted standardized coefficient',1)for e,l in fields],'The primary 200-µm donor OLS response is small β-bearing Cluster count per mm² valid tile area. Predictors are log1p immune, extraendocrine epithelial-marker-positive and stromal-marker-positive densities, log valid area, and missing positive-state fraction when variable. Outcome standardization uses all tiles; predictors are standardized within donor. All 8,501 positive-area tiles are retained, including zero-object tiles. Each coefficient conditions on the other fields. The primary disease comparison concerns the immune coefficient; epithelial/stromal coefficients are secondary. One-sample donor t tests give the within-disease conditional estimates.','EndocrineCluster')
    sens=[('grid100','100-µm grid'),('grid400','400-µm grid'),('identity_lower','Lower identity bound'),('identity_upper','Upper identity bound'),('wholecell_size','Whole-cell size'),('area_size','Geometric area size')]
    for field,lab in fields:
        disease_figure('H8',f'{lab}: census sensitivity checks',f'h8_{field}_sensitivities',[('EndocrineCluster',f'{e}_{field}',l,'Adjusted standardized coefficient',1)for e,l in sens],'All models retain every positive-area tile at the stated grid and use the same conditional field model. Identity bounds retain the established uncertainty treatment for cells/objects with incomplete identity. The whole-cell and geometric area definitions are the previously computed alternative small-object classifications. Each sensitivity model has its declared three-field overall and nine-pair BH families.','EndocrineCluster')

def state_fig(h,cl,d,feature,label,stem):
    d=d[np.isfinite(d.umap_1)&np.isfinite(d.umap_2)&np.isfinite(d[feature])].copy()
    if d.empty:return
    d['leiden_num']=pd.to_numeric(d['leiden_0.5'],errors='coerce')
    fig,axes=plt.subplots(2,3,figsize=(12.5,7.5),layout='constrained')
    lo,hi=d[feature].min(),d[feature].max();labels=sorted(d.leiden_num.dropna().unique());cmap=plt.get_cmap('tab20')
    xlo,xhi=d.umap_1.min(),d.umap_1.max();ylo,yhi=d.umap_2.min(),d.umap_2.max()
    for i,g in enumerate(STATES):
        a=axes[0,i];b=axes[1,i];q=d[d.donor_status.eq(g)]
        sc=a.scatter(q.umap_1,q.umap_2,c=q[feature],cmap='viridis',vmin=lo,vmax=hi,s=15,alpha=.85,edgecolors='none')
        a.set(title=f'{g} · {len(q)} objects',xlabel='Saved UMAP 1',ylabel='Saved UMAP 2',xlim=(xlo-1,xhi+1),ylim=(ylo-1,yhi+1))
        for j,l in enumerate(labels):
            r=q[q.leiden_num.eq(l)&np.isfinite(q.pt_rank)]
            b.scatter(r.pt_rank,r[feature],s=13,alpha=.7,color=cmap(int(l)),label=str(int(l)))
        b.set(xlabel='App rank pseudotime',ylabel=label,xlim=(0,1),ylim=(lo-(hi-lo)*.05,hi+(hi-lo)*.05))
        for ax,letter in [(a,chr(65+i)),(b,chr(68+i))]:ax.text(-.17,1.05,letter,transform=ax.transAxes,fontweight='bold',fontsize=13)
    fig.colorbar(sc,ax=list(axes[0]),label=label,shrink=.85)
    fig.legend([plt.Line2D([],[],ls='',marker='o',color=cmap(int(l)))for l in labels],[f'Leiden {int(l)}'for l in labels],loc='outside lower center',ncols=min(6,len(labels)),frameon=False)
    title=f'{label} in app composition states — {CLASS[cl].lower()}'
    fig.suptitle(title,fontsize=14)
    legend=f'Each point is one {CLASS[cl].lower()} object with saved app coordinates and the displayed measurement. Top panels share UMAP axes and color limits; bottom panels show the same measured feature against the saved full-fit rank of diffusion pseudotime (pt_rank), with colors identifying saved Leiden 0.5 clusters. No coordinates, pseudotime or clusters were refitted, reranked or inferred from these measurements. The mapping is descriptive; it does not add statistical comparisons. The endocrine composition input includes β-cell measurements, so the supporting state view is not independent confirmation of a β-density relationship. Classes are shown separately. Numbered tissue/census objects without embedding coordinates remain included in the disease analyses and census. Data: data/{stem}.csv.'
    d.to_csv(OUT/'data'/f'{stem}.csv',index=False)
    save(fig,h,title,stem,legend,cl)

def states():
    for h in ['H6','H7']:
        for cl in ['Islet','EndocrineCluster']:
            d=objects[(objects.hypothesis.eq(h))&(objects.object_class.eq(cl))&(objects.model.eq('primary'))].copy()
            if not len(select(vals,h,cl,'primary')):continue
            published=set(select(vals,h,cl,'primary').case_id);d=d[d.case_id.isin(published)]
            d['exposure_percent']=100*d.exposure_value
            label='Excess β–α/δ adjacency (%)'if h=='H6'else'Peri nerve–vessel proximity (%)'
            state_fig(h,cl,d,'exposure_percent',label,f'{h.lower()}_{cl.lower()}_app_states')
    d=pd.read_parquet(SRC/'data/h8_full_object_census.parquet');d=d[d.density_eligible].copy()
    d['immune_log_density']=np.log1p(d.immune_cells_density_mm2)
    for cl in ['Islet','EndocrineCluster']:state_fig('H8',cl,d[d.object_class.eq(cl)],'immune_log_density','log1p tile immune density',f'h8_{cl.lower()}_app_states')

def graph_examples():
    d=pd.read_csv(SRC/'data/h6_model_cohort.csv',dtype={'case_id':str});d=d[d.object_class.eq('Islet')]
    pal={'Beta cell':'#4477AA','Alpha cell':'#CC6633','Delta cell':'#228833','CHGA+ hormone-negative':'#999999'}
    fig,axes=plt.subplots(1,3,figsize=(12.5,4.3),layout='constrained');rows=[]
    for a,g in zip(axes,STATES):
        q=d[d.donor_status.eq(g)].sort_values(['n_endocrine_nodes','islet_id']);r=q.iloc[len(q)//2]
        n=pd.read_parquet(SRC/f'data/by_donor/{r.case_id}_graph_nodes.parquet');n=n[n.islet_id.eq(r.islet_id)]
        e=pd.read_parquet(SRC/f'data/by_donor/{r.case_id}_graph_edges.parquet');e=e[e.islet_id.eq(r.islet_id)].copy();p=n.set_index('object_id')
        for j,col in [('1','source_id'),('2','target_id')]:
            for xy in ['x','y']:e[xy+j]=e[col].map(p[xy+'_um'])
        a.add_collection(LineCollection(e[['x1','y1','x2','y2']].to_numpy().reshape(-1,2,2),colors='#bbbbbb',linewidths=.7))
        a.scatter(n.x_um,n.y_um,c=n.phenotype.map(pal),s=33,zorder=3);a.autoscale();a.set_aspect('equal');a.invert_yaxis();a.set(title=f'{g} · {r.islet_id}',xlabel='Tissue x (µm)',ylabel='Tissue y (µm)')
        rows.append({'donor_status':g,'case_id':r.case_id,'islet_id':r.islet_id,'nodes':len(n),'edges':len(e),'selection':'Median endocrine-node count within disease; object ID breaks ties'})
    fig.legend([plt.Line2D([],[],ls='',marker='o',color=c)for c in pal.values()],pal.keys(),loc='outside lower center',ncols=4,frameon=False)
    title='Measured endocrine-cell neighborhoods';fig.suptitle(title,fontsize=15)
    pd.DataFrame(rows).to_csv(OUT/'data/h6_examples.csv',index=False)
    save(fig,'H6',title,'h6_cell_graph_examples','These are current measured cell-coordinate maps, not microscopy images. Each point is an accepted typed endocrine cell; each line connects two endocrine centroids separated by at most 20 µm. The graph and the label counts remain fixed during the existing 1,999 permutations; only labels are permuted. One eligible Islet per disease is selected by median endocrine-node count, with object ID breaking ties. All plotted cell and graph records are cached in the current-data source folder.','Islet')

def h8_maps():
    from h8_grid_examples_20261105 import build_figures
    manifest.extend(build_figures())
    from h8_counted_tissue_images_20261105 import build_figures as counted_images
    manifest.extend(counted_images())

def image_examples():
    from h7_image_examples_20261105 import build_figures
    manifest.extend(build_figures())


def raw_relationships():
    specifications=[]
    for h in ['H6','H7']:
        for cl in ['Islet','EndocrineCluster']:
            allowed=select(vals,h,cl,'primary')
            if allowed.empty:continue
            d=objects[objects.hypothesis.eq(h)&objects.object_class.eq(cl)&objects.model.eq('primary')&objects.case_id.isin(set(allowed.case_id))].copy()
            d['x']=d.exposure_value*100;d['y']=d.response_value
            xl='Excess β–α/δ adjacency (% of all edges)'if h=='H6'else'Peri nerve area within 20 µm of vessels (%)'
            yl='Core β-cell density (cells/mm²)'if h=='H6'else'log1p core β-cell density (cells/mm²)'
            specifications.append((h,cl,d,xl,yl))
    t=pd.read_parquet(SRC/'data/h8_all_tissue_tiles.parquet');t=t[t.grid_um.eq(200)].copy();t['x']=t.immune_cells_density_mm2;t['y']=t.small_beta_cluster_observed_density_mm2
    specifications.append(('H8','EndocrineCluster',t,'Immune-cell density (cells/mm² valid tissue)','Small β-bearing clusters/mm² valid tissue'))
    for h,cl,d,xlabel,ylabel in specifications:
        fig,axes=plt.subplots(1,3,figsize=(12.5,4.1),sharex=True,sharey=True,layout='constrained');detail=[]
        for i,(ax,g)in enumerate(zip(axes,STATES)):
            q=d[d.donor_status.eq(g)];ax.scatter(q.x,q.y,s=10,alpha=.3,color=COLORS[g],edgecolors='none',rasterized=True)
            ax.set(title=f'{g} · {len(q):,} '+('tiles'if h=='H8'else'objects'),xlabel=xlabel,ylabel=ylabel if i==0 else'');ax.text(-.15,1.05,chr(65+i),transform=ax.transAxes,fontweight='bold',fontsize=13)
            detail.append(f'{g}: {len(q)} observations, {q.case_id.nunique()} donors, {int(q.y.eq(0).sum())} observations at zero outcome.')
        title=('Immune field and small β-bearing cluster density'if h=='H8'else f'Measured spatial exposure and β-cell density — {CLASS[cl].lower()}')
        fig.suptitle(title,fontsize=14);stem=f'{h.lower()}_{cl.lower()}_measured_relationship'
        save(fig,h,title,stem,'Each point shows one measured object or tile in the conditional-analysis cohort, with unadjusted observed coordinates. Disease panels have common axes and all points remain within view. Coincident points overlap. These scatter panels display the input relationship; they do not add a separate unadjusted statistical test. The conditional donor models and direct disease comparisons appear in the companion coefficient figures and statistics/tests.csv. '+('Every positive-area 200-µm tile enters, including zero-object tiles. 'if h=='H8'else'')+' '.join(detail),cl)

def finalize():
    primary=[]
    for h,cl,ep in [('H6','Islet','primary'),('H7','Islet','primary'),('H8','EndocrineCluster','primary_200um_immune')]:
        q=select(tests,h,cl,ep);q=q[q.test.eq('Welch ANOVA')]
        for r in q.itertuples():primary.append({'hypothesis':h,'comparison':r.comparison+' in '+r.label,'test':r.test,'p_value':r.p_value,'n_donors':r.n_donors,'object_class':cl,'model':ep})
    pd.DataFrame(primary).to_csv(OUT/'primary_comparisons.csv',index=False)
    (OUT/'figure_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (OUT/'audit/plot_validation.json').write_text(json.dumps(bounds,indent=2)+'\n')
    assert all(b['all_points_and_intervals_visible']for b in bounds)
    paths=[SRC/'data'/f for f in ['h6_model_cohort.csv','h7_model_cohort.csv','h8_all_tissue_tiles.csv','h8_donor_census.csv','h8_full_object_census.parquet']]
    provenance={'accepted_app_root':str(APP),'measurement_source':str(SRC),'input_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest()for p in paths},'saved_app_states':str(SRC.parent/'shared/app_states.parquet'),'no_pipeline_changes':True,'no_prism_exports':True,'no_ins_intensity_outcome':True}
    (OUT/'source_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(f'Saved {len(manifest)} figures and {len(bounds)} fully visible disease panels',flush=True)

if __name__=='__main__':
    primary_figures();states();graph_examples();h8_maps();image_examples();raw_relationships();finalize()
