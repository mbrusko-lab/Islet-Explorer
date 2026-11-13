#!/usr/bin/env python3
"""Scientific figures from the completed H2-H4 minimal models; no interpretation."""
from pathlib import Path
import json,hashlib,math,textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'output/remaining_hypotheses_20261105/h2_h4';FIG=OUT/'figures';STAT=OUT/'statistics';DATA=OUT/'data'
GROUPS=['ND','Aab+','T1D'];COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'};CLASSES=['Islet','EndocrineCluster'];CLASSLABEL={'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
values=pd.read_csv(STAT/'donor_values.csv',dtype={'case_id':str});means=pd.read_csv(STAT/'group_means.csv');tests=pd.read_csv(STAT/'comparisons.csv');conditional=pd.read_csv(STAT/'conditional_associations.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
manifest=[];coordinates=[];bounds=[]

def save(fig,stem,hyp,cl,title,legend):
 if stem.endswith('_primary') or stem.endswith('_sensitivities'):
  family='sensitivity' if stem.endswith('_sensitivities') else None
  selected=tests[tests.hypothesis.eq(hyp)&tests.object_class.eq(cl)&tests.test.isin(['Welch ANOVA','Welch t-test'])]
  selected=selected[selected.family.eq(family)]if family else selected[selected.variant.eq('primary')]
  if hyp=='H4' and stem.endswith('_primary'):selected=selected[~selected.endpoint.eq('beta_density_mm2')]
  details=[]
  for r in selected.itertuples():
   details.append(f'{r.endpoint_label} ({r.variant}), {r.comparison}: {r.test}, n={int(r.n_donors)}, p={r.p_value:.4g}, BH p={r.p_BH:.4g}'+(f', difference={r.estimate:.4g}, 95% CI {r.lower:.4g} to {r.upper:.4g}'if np.isfinite(r.estimate) else '')+'.')
  cs=conditional[conditional.hypothesis.eq(hyp)&conditional.object_class.eq(cl)]
  cs=cs[cs.family.eq(family)]if family else cs[cs.variant.eq('primary')]
  for r in cs[cs.test.isin(['One-sample t-test','Paired t-test'])].itertuples():details.append(f'{r.donor_status} ({r.variant}), {r.test}: n={r.n_donors}, mean={r.estimate:.4g}, 95% CI {r.lower:.4g} to {r.upper:.4g}, p={r.p_value:.4g}, BH p={r.p_BH:.4g}.')
  legend+='\n\nCalculated statistics. '+' '.join(details)
 for ext in ['png','svg']:fig.savefig(FIG/f'{stem}.{ext}',dpi=190,facecolor='white',bbox_inches='tight')
 plt.close(fig);path=FIG/f'{stem}.png';(FIG/f'{stem}_legend.txt').write_text(legend+'\n')
 manifest.append(dict(hypothesis=hyp,title=title,path=str(path),legend=legend,object_class=cl))

def stars(p):return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''
def select(d,h,cl,e,v='primary'):
 return d[d.hypothesis.eq(h)&d.object_class.eq(cl)&d.endpoint.eq(e)&d.variant.eq(v)]

def dots(ax,h,cl,e,label,v='primary',context=''):
 t=select(tests,h,cl,e,v);p=t[t.test.eq('Welch t-test')];groups=[g for g in GROUPS if g in set(p.group_1)|set(p.group_2)]
 if not groups:ax.remove();return
 d=select(values,h,cl,e,v);m=select(means,h,cl,e,v).set_index('donor_status');mult=100 if e in ['coliv_coverage_2um','myeloid_fraction'] else 1
 yy=[0.];ns=[]
 for i,g in enumerate(groups):
  q=d[d.donor_status.eq(g)].sort_values('case_id');x=i+np.linspace(-.16,.16,len(q));y=q.value.to_numpy()*mult
  ax.scatter(x,y,c=COLORS[g],s=25,zorder=3);r=m.loc[g];lo=r.lower*mult;hi=r.upper*mult;mu=r['mean']*mult
  ax.errorbar(i+.23,mu,yerr=[[mu-lo],[hi-mu]],fmt='D',color='#222',ms=4,lw=1.1,capsize=3,zorder=4)
  yy.extend([*y,lo,hi]);ns.append(len(q))
  coordinates.extend([dict(figure=context,panel=e,variant=v,donor_status=g,x=float(a),y=float(b))for a,b in zip(x,y)])
  coordinates.extend([dict(figure=context,panel=e,variant=v,donor_status=g,x=i+.23,y=float(k)) for k in [lo,hi]])
 lo=min(yy);hi=max(yy);span=max(hi-lo,1e-3);cursor=hi+.12*span
 o=t[t.test.eq('Welch ANOVA')]
 if len(groups)==3 and len(o) and stars(o.iloc[0].p_BH):
  ax.plot([0,2],[cursor,cursor],c='#222',lw=.8);ax.text(1,cursor,'Overall '+stars(o.iloc[0].p_BH),ha='center',va='bottom',fontsize=9);cursor+=.2*span
 for r in p.itertuples():
  if stars(r.p_BH):
   a,b=groups.index(r.group_1),groups.index(r.group_2);ax.plot([a,a,b,b],[cursor,cursor+.025*span,cursor+.025*span,cursor],c='#222',lw=.8);ax.text((a+b)/2,cursor+.025*span,stars(r.p_BH),ha='center',va='bottom',fontsize=11);cursor+=.18*span
 ax.axhline(0,c='#bbb',ls='--',lw=.7);ax.set(xticks=range(len(groups)),xticklabels=[f'{g}\nn={n}'for g,n in zip(groups,ns)],ylabel=label,ylim=(lo-.07*span,cursor+.13*span),xlim=(-.4,len(groups)-.4))
 bounds.append(dict(figure=context,panel=e,variant=v,ylim=list(ax.get_ylim()),xlim=list(ax.get_xlim())))

def raw_scatter(ax,d,x,y,xlabel,ylabel):
 for g in GROUPS:
  q=d[d.donor_status.eq(g)];ax.scatter(q[x],q[y],s=8,c=COLORS[g],alpha=.4,lw=0,label=g)
 ax.set(xlabel=xlabel,ylabel=ylabel);ax.legend(frameon=False,fontsize=8)

def primary(h,cl):
 d=pd.read_parquet(DATA/f'{h.lower()}_objects.parquet');d=d[d.object_class.eq(cl)]
 if h=='H4':d=d[d.variant.eq('primary')]
 stem=f'{h.lower()}_{cl}_primary';title={'H2':'Collagen IV boundary coverage and immune localization','H3':'Vessel-adjacent and reference boundary immune density','H4':'LGALS3-positive cellular sources and β-cell density'}[h]+' · '+CLASSLABEL[cl]
 if h=='H4':
  fig=plt.figure(figsize=(16,8.8));gs=fig.add_gridspec(2,4)
  axs=np.array([fig.add_subplot(gs[0,i])for i in range(4)]+[fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1]),fig.add_subplot(gs[1,2:4])])
  labels=[('n_macrophage_positive','LGALS3+ macrophages\nper core + peri'),('n_epithelial_positive','LGALS3+ epithelial cells\nper core + peri'),('myeloid_fraction','Macrophage share of\nLGALS3+ source cells (%)'),('positive_pool_density_mm2','LGALS3+ source cells/mm²\nin core + peri'),('immune_density_mm2','Immune cells/mm²\nin core + peri'),('slope','β-cell density vs source allocation\n(conditional standardized slope)')]
 else:fig,axs=plt.subplots(2,3,figsize=(13.7,8.8));labels=[('coliv_coverage_2um','ColIV boundary coverage (%)\nwithin ±2 µm'),('immune_density_peri_mm2','Peri immune cells/mm²\n0–20 µm outside core'),('immune_density_field20_100_mm2','Surrounding immune cells/mm²\n20–100 µm outside core'),('immune_density_core_mm2','Core immune cells/mm²'),('slope','Core immune density vs coverage\n(conditional standardized slope)')]
 if h in ['H2','H4']:
  for i,(e,label)in enumerate(labels):dots(axs.flat[i],h,cl,e,label,context=stem);axs.flat[i].set_title(chr(65+i),loc='left',fontweight='bold')
  if h=='H2':raw_scatter(axs.flat[-1],d.assign(coverage_percent=d.coliv_coverage_2um*100),'coverage_percent','core_density','ColIV boundary coverage (%)','Core immune cells/mm²')
  else:raw_scatter(axs.flat[-1],d.assign(allocation_percent=d.myeloid_fraction*100),'allocation_percent','beta_density_mm2','LGALS3+ macrophage source share (%)','Core β cells/mm²')
  axs.flat[-1].set_title(chr(65+len(labels)),loc='left',fontweight='bold')
 else:
  plt.close(fig);fig=plt.figure(figsize=(13.7,8.8));gs=fig.add_gridspec(2,3);axs=[fig.add_subplot(gs[0,i])for i in range(3)];a=pd.read_csv(DATA/f'h3_{cl}_width10_compartments.csv')
  for ax,g in zip(axs,GROUPS):
   q=a[a.donor_status.eq(g)];ax.plot(np.tile([0,1],(len(q),1)).T,q[['near_density_mm2','reference_density_mm2']].to_numpy().T,c=COLORS[g],alpha=.35,lw=.7,marker='o',ms=3)
   ax.plot([0,1],q[['near_density_mm2','reference_density_mm2']].mean(),c=COLORS[g],lw=2,marker='D',ms=5)
   hi=q[['near_density_mm2','reference_density_mm2']].max().max();span=max(hi,1)
   z=conditional[(conditional.hypothesis.eq(h))&conditional.object_class.eq(cl)&conditional.variant.eq('primary')&conditional.donor_status.eq(g)&conditional.test.eq('Paired t-test')]
   if len(z)and stars(z.iloc[0].p_BH):ax.plot([0,1],[hi+.1*span]*2,c='#222');ax.text(.5,hi+.1*span,stars(z.iloc[0].p_BH),ha='center')
   ax.set(title=f'{g} · {len(q)} donors',xticks=[0,1],xticklabels=['Vessel-near','Reference'],ylabel='Inner boundary immune cells/mm²',ylim=(-.02*span,hi+.3*span))
  ax=fig.add_subplot(gs[1,0]);dots(ax,h,cl,'difference','Vessel-near − reference\nimmune cells/mm²',context=stem)
  ax=fig.add_subplot(gs[1,1]);raw_scatter(ax,d[d.width_um.eq(10)],'reference_density_mm2','near_density_mm2','Reference immune cells/mm²','Vessel-near immune cells/mm²')
  ax=fig.add_subplot(gs[1,2]);example=OUT/'examples'/f'h3_{cl}.png'
  if example.exists():ax.imshow(plt.imread(example));ax.axis('off');ax.set_title('Measured boundary compartments')
  else:ax.remove()
 fig.suptitle(title,fontsize=17,y=1.01);fig.subplots_adjust(left=.07,right=.985,bottom=.12,top=.92,wspace=.5,hspace=.65)
 fig.text(.07,.015,'Points: donors; diamonds: means and 95% CIs. Scatter panels: individual endocrine objects. Exact tests and definitions are in the legend.',fontsize=10)
 legend=method_legend(h,cl)+(' Primary dot plots are donor means, except the conditional slope panel. Scatter points are individual objects; they are not independent disease replicates.' if h!='H3' else ' First row connects each donor’s two compartment densities; bold lines are disease means. Disease tests compare donor near-minus-reference differences.')
 if h=='H4':legend+=' The general core β-cell-density disease comparison appears once in the endocrine-quantity figure for this physical class (H5). H4 uses its LGALS3-positive-source cohort; its separate donor β-density values and tests remain in the statistical tables. The source-allocation versus β-density scatter and conditional coefficient remain here.'
 if h=='H3' and (OUT/'examples/figure_manifest.json').exists():legend+=' '+next(z['legend']for z in json.loads((OUT/'examples/figure_manifest.json').read_text())if z['hypothesis']=='H3')
 save(fig,stem,h,cl,title,legend)

def method_legend(h,cl):
 common=f'{CLASSLABEL[cl]} are analyzed separately from the other physical class. Disease comparisons use donor values with equal donor weight, Welch one-way ANOVA and two-sided Welch t-tests. Stars denote BH-adjusted p<0.05 (*), p<0.01 (**) or p<0.001 (***). Primary slope/difference pair tests use three-comparison BH; foundational endpoint tests use a separate prespecified family across the displayed measurements. Full raw p values, corrected p values, estimates and intervals accompany the figure. Only calculated comparisons are displayed; nonsignificant calculated comparisons are retained. '
 defs={'H2':'ColIV coverage is the fraction of nonvascular tissue pixels covered by the accepted ColIV structure within a symmetric ±2 µm band around the endocrine boundary. Core immune density is count/core area. Each donor regression retains coverage and log1p(peri immune density), with an intercept. Response is standardized across eligible objects of this physical class, predictors within donor. Surrounding tissue is the tissue-clipped 20–100 µm band excluding other endocrine cores and peri bands. The core is the whole endocrine object, peri is 0–20 µm outside it. ', 'H3':'Vessel-near is the part of the inner 10 µm boundary band within 10 µm of a CD31-supported capillary crossing; reference is the complementary inner boundary band. Densities sum each donor’s eligible immune counts and divide by summed compartment area. Donors with zero counts retain zero density. Within-disease paired t-tests compare these densities, with BH over ND/Aab+/T1D and the separately supplied all-donor comparison. ', 'H4':'LGALS3 positivity uses the existing binary marker calls and accepted identities. Source allocation is LGALS3+ macrophage count divided by LGALS3+ macrophage plus qualifying epithelial count in core + 20 µm peri. Epithelial cells are accepted Exocrine cells positive for ECAD or panCK. Absolute source counts and density are shown. Each donor regression retains source allocation, log1p(combined positive-source density), and log1p(nearby immune density), with an intercept. No fluorescence-intensity endpoint is used. '}
 return defs[h]+common

def sensitivities(h,cl):
 q=tests[tests.hypothesis.eq(h)&tests.object_class.eq(cl)&tests.family.eq('sensitivity')&tests.test.eq('Welch t-test')];variants=q.variant.unique().tolist()
 if not variants:return
 fig,axs=plt.subplots(1,len(variants),figsize=(4.8*len(variants),4.8),squeeze=False)
 for ax,v in zip(axs.flat,variants):
  dots(ax,h,cl,'difference'if h=='H3'else'slope','Density difference (cells/mm²)'if h=='H3'else'Conditional coefficient\n(standardized slope)',v,context=f'{h}_{cl}_sensitivities')
  names={'band2_log_density':'±2 µm; log1p core density','band5_core_density':'±5 µm; core density','band5_log_density':'±5 µm; log1p core density','width5':'5 µm boundary band','width20':'20 µm boundary band','CK19':'CK19+ Exocrine source','all_exocrine':'All Exocrine source'};ax.set_title(names[v])
 title={'H2':'Boundary measurement sensitivities','H3':'Boundary-band width sensitivities','H4':'Epithelial source-definition sensitivities'}[h]+' · '+CLASSLABEL[cl];fig.suptitle(title,y=1.02,fontsize=16);fig.subplots_adjust(wspace=.4,bottom=.18)
 fig.text(.05,.025,'Points: donors; black diamonds and bars: group means and 95% CIs.',fontsize=10)
 save(fig,f'{h.lower()}_{cl}_sensitivities',h,cl,title,method_legend(h,cl)+' Sensitivity comparisons use BH across the prespecified sensitivity variants within physical class and test family.')

def app_views(h,cl):
 d=pd.read_parquet(DATA/f'{h.lower()}_objects.parquet');d=d[d.object_class.eq(cl)]
 if h=='H3':d=d[d.width_um.eq(10)];x='difference_density_mm2';label='Vessel-near − reference immune cells/mm²'
 elif h=='H2':x='coliv_coverage_2um';label='ColIV boundary coverage'
 else:d=d[d.variant.eq('primary')];x='myeloid_fraction';label='LGALS3+ macrophage source share'
 d=d[np.isfinite(d[x])];embedded=d[d.in_composition_embedding&np.isfinite(d.umap_1)&np.isfinite(d.umap_2)];dpt=d[np.isfinite(d.pt_rank)]
 fig,axs=plt.subplots(3,3,figsize=(13.2,12.7));vmin,vmax=float(embedded[x].min()),float(embedded[x].max())
 if h!='H3':vmin,vmax=0,1
 xlim=(embedded.umap_1.min()-1,embedded.umap_1.max()+1);ylim=(embedded.umap_2.min()-1,embedded.umap_2.max()+1)
 for j,g in enumerate(GROUPS):
  q=embedded[embedded.donor_status.eq(g)];s=axs[0,j].scatter(q.umap_1,q.umap_2,c=q[x],cmap='viridis',vmin=vmin,vmax=vmax,s=12,lw=0);axs[0,j].set(title=f'{g} · {len(q)} objects',xlabel='Saved composition UMAP 1',ylabel='Saved composition UMAP 2',xlim=xlim,ylim=ylim);fig.colorbar(s,ax=axs[0,j],shrink=.8,label=label)
  q=dpt[dpt.donor_status.eq(g)];axs[1,j].scatter(q.pt_rank,q[x],c=COLORS[g],s=9,alpha=.4,lw=0);axs[1,j].set(xlabel='App rank pseudotime',xlim=(0,1),ylabel=label,title=f'{g} · {len(q)} objects')
  q=embedded[embedded.donor_status.eq(g)];a=q.groupby(['case_id','leiden_0.5'])[x].mean().reset_index();clusters=list(range(11));ns=[]
  for i,c in enumerate(clusters):
   vals=a.loc[a['leiden_0.5'].eq(c),x];axs[2,j].scatter(i+np.linspace(-.15,.15,len(vals)),vals,c=COLORS[g],s=17);ns.append(len(vals))
  axs[2,j].set(xticks=range(len(clusters)),xticklabels=[str(int(c))for c in clusters],xlabel='Saved Leiden cluster',ylabel=f'Donor mean {label.lower()}',title=g)
  axs[2,j].tick_params(axis='x',labelsize=8)
  feature_lo,feature_hi=(0,1)if h!='H3'else(float(d[x].min()),float(d[x].max()))
  feature_span=max(feature_hi-feature_lo,1e-8)
  for row in [1,2]:axs[row,j].set_ylim(feature_lo-.03*feature_span,feature_hi+.03*feature_span)
 title={'H2':'Boundary coverage across the app composition map','H3':'Boundary immune density across the app composition map','H4':'LGALS3-positive source allocation across the app composition map'}[h]+' · '+CLASSLABEL[cl]
 fig.suptitle(title,fontsize=16,y=1.01);fig.subplots_adjust(left=.07,right=.97,bottom=.08,top=.94,wspace=.58,hspace=.55);fig.text(.07,.015,'Saved coordinates, pseudotime and Leiden labels are reused. UMAP and pseudotime points are objects; cluster points are donor means.',fontsize=10)
 save(fig,f'{h.lower()}_{cl}_app_states',h,cl,title,method_legend(h,cl)+' These supporting views reuse the app’s saved composition UMAP, full-fit rank pseudotime (pt_rank, 0–1) and Leiden 0.5 labels (IDs0–10). Raw DPT values remain unchanged in the source tables. No embedding or trajectory is refitted, and no additional significance test is attached to these views. Cluster points average eligible objects within donor and saved cluster; groups and coordinates are not pooled across physical classes.')

def lymphatic(cl):
 if not (DATA/'h3_lymphatic_objects.parquet').exists():return
 fig,axs=plt.subplots(2,2,figsize=(10,8.5));stem=f'h3_{cl}_lymphatic'
 labels=[('lymphatic_boundary_distance_um','Nearest lymphatic distance\nfrom core boundary (µm)'),('peri_capillary_area_fraction','Capillary union area / peri area'),('immune_density_peri_mm2','Peri immune cells/mm²'),('slope','Peri immune density vs lymphatic distance\n(conditional standardized slope)')]
 for i,(e,label)in enumerate(labels):dots(axs.flat[i],'H3',cl,e,label,'lymphatic_distance',context=stem);axs.flat[i].set_title(chr(65+i),loc='left',fontweight='bold')
 title='Lymphatic proximity and peri immune density · '+CLASSLABEL[cl];fig.suptitle(title,fontsize=15,y=1.01);fig.subplots_adjust(wspace=.5,hspace=.5,left=.12,bottom=.12,top=.92)
 legend='Nearest lymphatic distance is the shortest distance from the endocrine core boundary to an accepted lymphatic polygon, zero for contact. Blood-vessel burden is accepted capillary union area divided by peri area. Peri is the tissue-clipped 0–20 µm outside the core. Donor-specific linear regression models peri immune density against log1p lymphatic distance, conditioning on peri blood-vessel burden; response is standardized across eligible objects of each physical class and predictors within donor. Plots A–C show donor mean measured values and D donor coefficients. Dots are donors, black diamonds and bars are group means and 95% CIs. Disease comparisons use Welch ANOVA and Welch t-tests. Stars denote BH-adjusted p<0.05 (*), 0.01 (**), 0.001 (***). The three disease pairs form a separate alternative family; foundational measurement pairs form their own nine-comparison family. '
 for r in tests[tests.hypothesis.eq('H3')&tests.object_class.eq(cl)&tests.variant.eq('lymphatic_distance')&tests.test.isin(['Welch ANOVA','Welch t-test'])].itertuples():legend+=f'{r.endpoint_label}: {r.comparison}, {r.test}, n={r.n_donors}, p={r.p_value:.4g}, BH p={r.p_BH:.4g}. '
 save(fig,stem,'H3',cl,title,legend)

def main():
 for h in ['H2','H3','H4']:
  for cl in CLASSES:
   primary(h,cl);sensitivities(h,cl);app_views(h,cl)
 examplemanifest=OUT/'examples/figure_manifest.json'
 if examplemanifest.exists():manifest.extend(json.loads(examplemanifest.read_text()))
 for cl in CLASSES:lymphatic(cl)
 for b in bounds:
  q=[r for r in coordinates if r['figure']==b['figure'] and r['panel']==b['panel'] and r['variant']==b['variant']]
  assert all(b['ylim'][0]<=r['y']<=b['ylim'][1] and b['xlim'][0]<=r['x']<=b['xlim'][1] for r in q)
 (OUT/'figure_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n');pd.DataFrame(coordinates).to_csv(OUT/'audit/figure_coordinates.csv',index=False)
 (OUT/'legends.json').write_text(json.dumps([dict(title=r['title'],path=r['path'],legend=r['legend'])for r in manifest],indent=2,ensure_ascii=False)+'\n')
 (OUT/'figure_validation.json').write_text(json.dumps(dict(status='passed',figures=len(manifest),donor_coordinates_and_CI_limits=len(coordinates),all_bounds_passed=True,prism_exports=0),indent=2)+'\n')
 print('Figures:',len(manifest),'coordinates:',len(coordinates))
if __name__=='__main__':main()
