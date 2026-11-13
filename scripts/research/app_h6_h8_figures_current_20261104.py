"""Direct disease comparisons and physical maps for the November live-data rerun."""
from pathlib import Path
import json,hashlib,os
os.environ.setdefault('MPLCONFIGDIR','/tmp/panc-current-h678-mpl')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection,PatchCollection
from matplotlib.patches import Rectangle
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from app_h6_h8_current_20261104 import OUT,DATA,BY,SHARED,STATES

FIG=OUT/'figures';MODELS=OUT/'models';FIG.mkdir(exist_ok=True)
COLOR=dict(zip(STATES,['#4477AA','#CC6633','#228833']))
plt.rcParams.update({'font.size':11,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
manifest=[]

def save(fig,stem,caption,files):
    paths={}
    for ext in ['png','pdf','svg']:
        path=FIG/f'{stem}.{ext}';fig.savefig(path,dpi=175,bbox_inches='tight');paths[ext]=str(path)
    plt.close(fig);legend=FIG/f'{stem}_legend.txt';legend.write_text(caption.strip()+'\n')
    manifest.append({'stem':stem,**paths,'legend':str(legend),'data_csv':[str(p)for p in files]})

def brackets(ax,pairs,q_col='p_bh'):
    y0,y1=ax.get_ylim();step=max((y1-y0)*.10,1e-3);y=y1
    for _,r in pairs.iterrows():
        q=r[q_col]
        if not np.isfinite(q) or q>=.05:continue
        if 'group1' in r:a,b=r.group1,r.group2
        else:a,b=r.comparison.replace('(','').replace(')','').split(' - ')
        left,right=STATES.index(a),STATES.index(b);ax.plot([left,left,right,right],[y,y+.2*step,y+.2*step,y],lw=1,color='black')
        ax.text((left+right)/2,y+.23*step,'***'if q<.001 else '**'if q<.01 else '*',ha='center');y+=step
    if y>y1:ax.set_ylim(y0,y+step*.35)

def effect(ax,slopes,pairs):
    for i,g in enumerate(STATES):
        row=slopes.loc[slopes.donor_status==g].iloc[0];e=row.estimate
        if not np.isfinite(e):continue
        ax.scatter(i,e,s=52,color=COLOR[g],zorder=2)
        if np.isfinite(row.lower) and np.isfinite(row.upper):ax.errorbar(i,e,[[e-row.lower],[row.upper-e]],fmt='none',ecolor=COLOR[g],lw=1.6,capsize=4)
    ax.axhline(0,color='#888888',ls='--',lw=1);ax.set(xticks=range(3),xticklabels=STATES,ylabel='Adjusted standardized coefficient (β)');brackets(ax,pairs)

def slope_fig(h,title,measurement,features):
    s=pd.read_csv(MODELS/f'{h}_slopes.csv');pairs=pd.read_csv(MODELS/f'{h}_pairs.csv');g=pd.read_csv(MODELS/f'{h}_global.csv');sel=g[g.model.eq('primary')].iloc[0]
    fig,ax=plt.subplots(figsize=(6.5,4.9),layout='constrained');effect(ax,s[s.model.eq('primary')],pairs[pairs.model.eq('primary')]);ax.set_title(title)
    text=f'{measurement} Points give the adjusted coefficient in each disease group. Bars span the 95% confidence interval where estimable. Continuous predictors were standardized within donor and the outcome across objects. The primary comparison uses {sel.test.lower()} with {int(sel.n_donors)} donors and {int(sel.n_objects)} endocrine objects. The model is {sel.method}. The primary p value is {sel.p_value:.6g}. The three disease contrasts use Benjamini–Hochberg correction as a family. Within-state tests form a separate three-test family. Brackets mark BH q<0.05. {features}'
    save(fig,f'{h.lower()}_beta_density_by_disease',text,[MODELS/f'{h}_slopes.csv',MODELS/f'{h}_pairs.csv',MODELS/f'{h}_global.csv'])

def maps(d,base,field,label,stem,caption):
    d=d.assign(case_id=d.case_id.astype(str));base=base.assign(case_id=base.case_id.astype(str))
    f,axes=plt.subplots(5,4,figsize=(14.8,17),layout='constrained');donors=base[['case_id','donor_status']].drop_duplicates();donors['sort']=donors.donor_status.map({g:i for i,g in enumerate(STATES)});donors=donors.sort_values(['sort','case_id'])
    q=d[np.isfinite(d[field])];lo=q[field].min();hi=q[field].max();data=[]
    for a,r in zip(axes.flat,donors.itertuples()):
        b=base[base.case_id==r.case_id][['case_id','islet_id','donor_status','centroid_x_um','centroid_y_um']].merge(q[q.case_id==r.case_id][['islet_id',field]],on='islet_id',how='left',validate='1:1');data.append(b)
        a.scatter(b.centroid_x_um,b.centroid_y_um,c='#dddddd',s=4);p=b[b[field].notna()];sc=a.scatter(p.centroid_x_um,p.centroid_y_um,c=p[field],cmap='viridis',vmin=lo,vmax=hi,s=11);a.invert_yaxis();a.set_aspect('equal');a.set(title=f'{r.donor_status} · {r.case_id}',xlabel='x (µm)',ylabel='y (µm)')
    f.colorbar(sc,ax=list(axes.flat),label=label,shrink=.5);path=DATA/f'{stem}_plot_data.csv';pd.concat(data).to_csv(path,index=False)
    save(f,stem,caption+' Each panel shows one donor in calibrated tissue coordinates. Gray points are the other paired endocrine objects in that donor. Color shares a scale across donors.',[path])

def h6(base):
    d=pd.read_csv(DATA/'h6_model_cohort.csv');slope_fig('H6','Endocrine adjacency and β-cell density','The response is core Beta-cell count per mm². The predictor is the excess proportion of Beta–Alpha/Delta centroid-neighbor edges above the fixed-geometry permutation mean.','The model adjusts for Beta, Delta and other endocrine fractions, log core area and log1p core and nearby immune counts.')
    p=d.groupby(['case_id','donor_status']).agg(observed_percent=('observed_adjacency_percent','mean'),permuted_percent=('permuted_adjacency_percent','mean'),objects=('islet_id','size')).reset_index();p.to_csv(DATA/'h6_donor_observed_permuted.csv',index=False)
    tests=[];f,axes=plt.subplots(1,3,figsize=(9.7,4.4),layout='constrained');f.suptitle('Observed and permuted endocrine adjacency')
    for a,g in zip(axes,STATES):
        sub=p[p.donor_status.eq(g)];delta=sub.observed_percent-sub.permuted_percent
        for r in sub.itertuples():a.plot([0,1],[r.permuted_percent,r.observed_percent],'-o',color=COLOR[g],alpha=.75,ms=4)
        pval=wilcoxon(delta,alternative='two-sided',method='auto').pvalue if len(delta)>1 else np.nan
        tests.append({'donor_status':g,'donors':len(sub),'mean_observed_percent':sub.observed_percent.mean(),'mean_permuted_percent':sub.permuted_percent.mean(),'p_value':pval});a.set(title=g,xticks=[0,1],xticklabels=['Permuted','Observed'],ylabel='β–α/δ adjacency (%)')
    t=pd.DataFrame(tests);t['p_bh']=multipletests(t.p_value,method='fdr_bh')[1];t.to_csv(MODELS/'H6_paired_permutation_tests.csv',index=False)
    for ax,row in zip(axes,t.itertuples()):
        if np.isfinite(row.p_bh) and row.p_bh<.05:
            low,high=ax.get_ylim();step=(high-low)*.1;ax.plot([0,0,1,1],[high,high+.2*step,high+.2*step,high],lw=1,color='black');ax.text(.5,high+.25*step,'***' if row.p_bh<.001 else '**' if row.p_bh<.01 else '*',ha='center');ax.set_ylim(low,high+step*1.6)
    save(f,'h6_observed_permuted','Each connected pair shows one donor’s mean observed and permuted combined Beta–Alpha/Delta edge percentages. Per-object permutations preserve every cell coordinate, edge and endocrine label count. The graph connects endocrine centroids within 20 µm. The null uses 1999 permutations per object and the previously fixed seed. Paired Wilcoxon tests compare donor means within each state, with BH across the three states. Asterisks mark paired BH q<0.05. The accompanying table gives every test and donor count.',[DATA/'h6_donor_observed_permuted.csv',MODELS/'H6_paired_permutation_tests.csv'])
    maps(d,base,'excess_percentage_points','Excess β–α/δ adjacency (percentage points)','h6_tissue_adjacency','Colored points identify eligible objects with spatially informative excess adjacency.')

def graph_examples():
    d=pd.read_csv(DATA/'h6_model_cohort.csv');selected=d.sort_values(['case_id','n_endocrine_nodes','islet_id']).groupby('case_id').tail(1)
    palette={'Beta cell':'#4477AA','Alpha cell':'#CC6633','Delta cell':'#228833','CHGA+ hormone-negative':'#999999'}
    fig,axes=plt.subplots(5,4,figsize=(14,16),layout='constrained');ns=[];es=[]
    for ax,r in zip(axes.flat,selected.itertuples()):
        nodes=pd.read_parquet(BY/f'{r.case_id}_graph_nodes.parquet');nodes=nodes[nodes.islet_id.eq(r.islet_id)].copy();edges=pd.read_parquet(BY/f'{r.case_id}_graph_edges.parquet');edges=edges[edges.islet_id.eq(r.islet_id)].copy();points=nodes.set_index('object_id')
        for suffix,column in [('1','source_id'),('2','target_id')]:
            for direction in ['x','y']:edges[direction+suffix+'_um']=edges[column].map(points[direction+'_um'])
        segments=edges[['x1_um','y1_um','x2_um','y2_um']].to_numpy().reshape(-1,2,2)
        ax.add_collection(LineCollection(segments,colors='#d0d0d0',lw=.32));ax.scatter(nodes.x_um,nodes.y_um,c=nodes.phenotype.map(palette),s=8,zorder=2);ax.autoscale();ax.invert_yaxis();ax.set_aspect('equal');ax.set(title=r.islet_id,xlabel='x (µm)',ylabel='y (µm)');ns.append(nodes.assign(case_id=r.case_id,donor_status=r.donor_status));es.append(edges.assign(case_id=r.case_id,donor_status=r.donor_status))
    for ax in axes.flat[len(ns):]:ax.axis('off')
    fig.legend(handles=[plt.Line2D([],[],ls='',marker='o',color=c,label=k)for k,c in palette.items()],loc='outside lower center',ncols=4)
    a=DATA/'h6_contact_example_cells.csv';b=DATA/'h6_contact_example_edges.csv';pd.concat(ns).to_csv(a,index=False);pd.concat(es).to_csv(b,index=False)
    save(fig,'h6_current_cell_graphs','The largest graph by endocrine cell count in each eligible donor is shown, with object ID breaking ties. Each line connects two endocrine centroids within 20 µm. Point colors identify current exclusive endocrine calls. These same fixed edges and label counts define the permutation measurement. Every plotted cell UUID and edge coordinate is supplied.',[a,b])

def h7(base):
    d=pd.read_csv(DATA/'h7_model_cohort.csv');slope_fig('H7','Nerve–capillary proximity and β-cell density','The response is log1p Beta cells per mm² of core, including objects with zero Beta cells. Proximity is the proportion of accepted Nerve area in the 20 µm peri region within 20 µm of accepted Capillary geometry.','The model adjusts for Nerve and Capillary area fractions, core area, perimeter and nearby immune density. Peri area is tissue-clipped and excludes all endocrine outlines. Proximity is undefined where peri Nerve area is zero.')
    s=pd.read_csv(MODELS/'H7_slopes.csv');p=pd.read_csv(MODELS/'H7_pairs.csv');g=pd.read_csv(MODELS/'H7_global.csv')
    names={'distance_10um':'10 µm proximity','distance_5um':'5 µm proximity','overlap':'Direct overlap','historical_B3TUBB':'B3TUBB mask','historical_GAP43':'GAP43-supported mask'}
    f,axes=plt.subplots(1,5,figsize=(16.8,4.5),layout='constrained');f.suptitle('Neurovascular measurements and β-cell density')
    for ax,(model,title) in zip(axes,names.items()):effect(ax,s[s.model.eq(model)],p[p.model.eq(model)]);ax.set_title(title)
    save(f,'h7_proximity_sensitivities','Points and 95% intervals give disease-specific adjusted coefficients for the same log1p core Beta-cell density. The first three panels use current accepted Nerve and Capillary geometry. The two image companions use each current TIFF’s B3TUBB Otsu threshold and the existing 2 µm² component filter. The last restricts that nerve mask to GAP43-positive area. Both image panels use 20 µm Capillary proximity and their corresponding image-mask area covariates. Each model includes zero-Beta objects with measurable exposure. The five sensitivity interaction p values form one BH family. Tables provide cohorts, contrasts, raw p values and adjusted q values.',[MODELS/'H7_slopes.csv',MODELS/'H7_pairs.csv',MODELS/'H7_global.csv'])
    maps(d,base,'nerve_near_cd31_20um','Peri Nerve area within 20 µm of Capillary (fraction)','h7_tissue_proximity','Colored points identify complete 20 µm neighborhoods with measured peri Nerve area.')

def h8():
    co=pd.read_csv(MODELS/'H8_donor_field_coefficients.csv');ot=pd.read_csv(MODELS/'H8_disease_field_overall_tests.csv');pt=pd.read_csv(MODELS/'H8_disease_field_pairwise_tests.csv');spec='primary_200um'
    f,axes=plt.subplots(1,3,figsize=(12.5,4.7),layout='constrained');f.suptitle('Tissue fields and small β-containing cluster density')
    for ax,field,name in zip(axes,['immune','epithelial','stromal'],['Immune cells','CK19+ or panCK+','SMA+ or VIM+']):
        for j,state in enumerate(STATES):
            d=co[(co.model==spec)&(co.field==field)&(co.donor_status==state)].sort_values('case_id');v=d.standardized_beta
            ax.boxplot(v,positions=[j],widths=.45,showfliers=False,medianprops={'color':'black'},boxprops={'color':COLOR[state]});ax.scatter(j+np.linspace(-.10,.10,len(v)),v,s=28,color=COLOR[state],zorder=3)
        ax.axhline(0,color='#888',ls='--',lw=1);ax.set(title=name,xticks=range(3),xticklabels=STATES,ylabel='Adjusted donor coefficient (β)');brackets(ax,pt[(pt.model==spec)&(pt.field==field)],'p_BH_all_nine')
    save(f,'h8_tissue_fields_by_disease','Each point is one donor’s adjusted regression coefficient from the 200 µm grid. The response counts Beta-containing Clusters with 2–9 named endocrine cells per mm² of valid tissue. Tile covariates are log1p immune-cell density, extraendocrine CK19- or panCK-positive cell density, extraendocrine SMA- or VIM-positive cell density and log valid area. Positive states are the current app’s per-image binary calls. All positive-area tiles enter, including zero-object tiles. Boxes are quartiles, center lines are medians and whiskers extend to 1.5 IQR. The primary disease comparison is Kruskal–Wallis on the immune coefficient. Three field omnibus tests and nine pairwise Wilcoxon comparisons each have their own BH family. Brackets use the nine-pair q values.',[MODELS/'H8_donor_field_coefficients.csv',MODELS/'H8_disease_field_overall_tests.csv',MODELS/'H8_disease_field_pairwise_tests.csv'])
    models=['primary_200um','grid100','grid400','identity_lower','identity_upper','wholecell_size','area_size'];labels=['200 µm','100 µm','400 µm','Identity lower','Identity upper','Whole-cell size','Area size']
    f,ax=plt.subplots(figsize=(11,4.8),layout='constrained');ax.set_title('Small β-containing clusters and immune-cell density')
    for j,state in enumerate(STATES):
        for i,model in enumerate(models):
            v=co[(co.field=='immune')&(co.model==model)&(co.donor_status==state)].standardized_beta;x=i+(j-1)*.24
            ax.scatter(x+np.linspace(-.045,.045,len(v)),v,color=COLOR[state],s=17,label=state if i==0 else None);ax.plot([x-.085,x+.085],[v.median()]*2,color=COLOR[state],lw=2)
    ax.axhline(0,color='#888',ls='--',lw=1);ax.set(xticks=range(7),xticklabels=labels,ylabel='Adjusted donor coefficient (β)');ax.legend(frameon=False)
    save(f,'h8_immune_field_sensitivities','Each point gives the current donor regression coefficient for the immune field. Horizontal marks give group medians. Labels identify three grid sizes, lower/upper missing-identity bounds and two alternative small-object definitions. The accompanying tables contain exact coefficients and disease comparisons.',[MODELS/'H8_donor_field_coefficients.csv',MODELS/'H8_disease_field_overall_tests.csv',MODELS/'H8_disease_field_pairwise_tests.csv'])
    tiles=pd.read_parquet(DATA/'h8_all_tissue_tiles.parquet');tiles=tiles[tiles.grid_um.eq(200)].copy();path=DATA/'h8_primary_map_tiles.csv';tiles.to_csv(path,index=False)
    f,axes=plt.subplots(5,4,figsize=(14.8,17),layout='constrained');lo=0;hi=np.log1p(tiles.small_beta_cluster_observed_density_mm2).max()
    donor=tiles[['case_id','donor_status']].drop_duplicates().assign(sort=lambda x:x.donor_status.map({g:i for i,g in enumerate(STATES)})).sort_values(['sort','case_id'])
    for a,r in zip(axes.flat,donor.itertuples()):
        d=tiles[tiles.case_id==r.case_id];c=PatchCollection([Rectangle((v.x_min_um,v.y_min_um),200,200) for v in d.itertuples()],cmap='viridis',edgecolor='none');c.set_clim(lo,hi);c.set_array(np.log1p(d.small_beta_cluster_observed_density_mm2));a.add_collection(c);a.autoscale();a.invert_yaxis();a.set_aspect('equal');a.set(title=f'{r.donor_status} · {r.case_id}',xlabel='x (µm)',ylabel='y (µm)')
    f.colorbar(c,ax=list(axes.flat),label='log1p small β-containing Cluster density (objects/mm²)',shrink=.5);save(f,'h8_tissue_tiles','The current full 200 µm tissue grid is displayed for every donor, including tiles containing zero endocrine objects. Tile color encodes log1p target counts per valid tissue area. The displayed grid square has its nominal footprint. Counts use the measured tissue-supported area after acquisition and incomplete-object exclusions.',[path])

def primary_results():
    rows=[]
    for h,question in [('H6','Excess adjacency and Beta-density slope across ND, Aab+ and T1D'),('H7','Nerve–capillary proximity and log Beta-density slope across ND, Aab+ and T1D')]:
        r=pd.read_csv(MODELS/f'{h}_global.csv').query("model=='primary'").iloc[0];rows.append({'hypothesis':h,'comparison':question,'test':r.test,'p_value':r.p_value,'n_donors':r.n_donors,'n_objects':r.n_objects,'status':r.status})
    t=pd.read_csv(MODELS/'H8_disease_field_overall_tests.csv');r=t[(t.model=='primary_200um')&(t.field=='immune')].iloc[0];n=len(pd.read_csv(DATA/'h8_primary_map_tiles.csv',usecols=['tile_id']))
    rows.append({'hypothesis':'H8','comparison':'Small Beta-bearing Cluster density and local immune-cell density across ND, Aab+ and T1D','test':'Kruskal–Wallis on donor regression coefficients','p_value':r.p,'n_donors':r.donors,'n_objects':n,'status':'estimated; n_objects counts positive-area tissue tiles'})
    pd.DataFrame(rows).to_csv(OUT/'primary_tests.csv',index=False)

if __name__=='__main__':
    from app_h6_h8_scatter_current_20261104 import add_all
    base=pd.read_parquet(SHARED/'objects.parquet');h6(base);graph_examples();h7(base);h8();primary_results()
    add_all(save)
    (OUT/'figure_manifest.json').write_text(json.dumps({'figures':manifest},indent=2)+'\n')
