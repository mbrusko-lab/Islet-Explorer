#!/usr/bin/env python3
"""Revised common-unit donor analyses and paired field summaries; accepted inputs only."""
from pathlib import Path
import hashlib
import json
import itertools
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/islet_nov_mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.oneway import anova_oneway
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT/'output/app_hypotheses_20261104/h6_h8/data'
OUT = ROOT/'output/revised_hypotheses_20261106/h6_h8'
GROUPS = ['ND','Aab+','T1D']
COLORS = {'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
CLASSES = ['Islet','EndocrineCluster']
CLASS_LABEL = {'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
VALUES=[]; STATUS=[]; TESTS=[]; MEANS=[]; MANIFEST=[]; PANEL_QA=[]; MODEL_ERRORS=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                    'axes.spines.right':False,'axes.titleweight':'normal','svg.fonttype':'none'})


def add_values(d,h,cl,endpoint,label,units,family,slots=(2,6,6),kind='slope',primary=False):
    if not len(d): return
    q=d.copy()
    for name,val in dict(hypothesis=h,object_class=cl,endpoint=endpoint,label=label,units=units,
                         family=family,overall_slots=slots[0],pair_slots=slots[1],within_slots=slots[2],
                         kind=kind,primary=primary).items():q[name]=val
    VALUES.append(q)


def fit_donors(d,h,cl,endpoint,label,y,x,controls,units,family,slots=(2,6,6),primary=False):
    records=[]
    for case,a0 in d.groupby('case_id',sort=True):
        a=a0.dropna(subset=[y,x,*controls]).copy()
        varying=[v for v in controls if len(a)>1 and a[v].std()>1e-12]
        variables=[x,*varying]
        rec=dict(hypothesis=h,object_class=cl,endpoint=endpoint,case_id=case,
                 donor_status=a0.donor_status.iloc[0],n_objects=len(a),
                 n_events=int(a.n_beta_core.sum()) if 'n_beta_core' in a else None,
                 controls=';'.join(varying),reason='',residual_df=len(a)-len(variables)-1)
        if len(a)<len(variables)+2:rec['reason']='Insufficient residual degrees of freedom'
        elif a[x].std()<=1e-12:rec['reason']='No exposure variation'
        else:
            # Centering changes the intercept only; every coefficient keeps common measurement units.
            xx=a[variables]-a[variables].mean()
            X=sm.add_constant(xx,has_constant='add')
            if np.linalg.matrix_rank(X)<X.shape[1]:rec['reason']='Redundant varying predictors'
            else:
                fit=sm.OLS(a[y],X).fit()
                coef=float(fit.params[x]);ci=fit.conf_int().loc[x]
                independent=np.linalg.lstsq(X.to_numpy(),a[y].to_numpy(),rcond=None)[0][1]
                MODEL_ERRORS.append(abs(coef-independent))
                if a[y].std()<=1e-12:coef=0.;ci=pd.Series([0.,0.])
                rec.update(value=coef,lower=float(ci.iloc[0]),upper=float(ci.iloc[1]),
                           standard_error=float(fit.bse[x]),r_squared=float(fit.rsquared) if a[y].std()>1e-12 else None)
                records.append(dict(case_id=case,donor_status=rec['donor_status'],n_objects=len(a),value=coef))
        STATUS.append(rec)
    add_values(pd.DataFrame(records),h,cl,endpoint,label,units,family,slots,'slope',primary)


def donor_measure(d,h,cl,endpoint,column,label,units,family,slots=(2,6,0)):
    q=d.dropna(subset=[column]).groupby(['case_id','donor_status'])[column].agg(['mean','size']).reset_index()
    q=q.rename(columns={'mean':'value','size':'n_objects'})
    add_values(q,h,cl,endpoint,label,units,family,slots,'measurement')


def h6():
    d=pd.read_csv(SRC/'h6_model_cohort.csv')
    for comp in ['combined','alpha','delta']:d[comp+'_pp']=100*d[comp+'_excess']
    for cl in CLASSES:
        q=d[d.object_class.eq(cl)].copy()
        donor_measure(q,'H6',cl,'mean_excess','combined_pp','Composition-corrected adjacency','percentage points','H6_measurement')
        fit_donors(q,'H6',cl,'simple','Unadjusted adjacency–β-density association','beta_density_mm2','combined_pp',[],
                   'β cells/mm² per percentage-point excess adjacency','H6_unadjusted_companion')
        fit_donors(q,'H6',cl,'immune_adjusted','Immune-adjusted adjacency–β-density association','beta_density_mm2','combined_pp',['log_nearby_immune'],
                   'β cells/mm² per percentage-point excess adjacency','H6_primary',primary=True)
        for comp in ['alpha','delta']:
            fit_donors(q,'H6',cl,comp+'_simple',f'{comp} adjacency–β-density association','beta_density_mm2',comp+'_pp',[],
                       'β cells/mm² per percentage-point excess adjacency','H6_components',(4,12,12))
    matched=pd.read_csv(ROOT/'output/remaining_hypotheses_20261105/h6_h8/data/h6_matched_strata.csv')
    for cl in CLASSES:
        a=matched[matched.object_class.eq(cl)]
        q=a.groupby(['case_id','donor_status']).agg(value=('difference','mean'),n_objects=('n','sum')).reset_index()
        add_values(q,'H6',cl,'matched','Composition/size-matched β-density difference','β cells/mm²','H6_matched',(2,6,6),'paired')
    d.to_csv(OUT/'data/h6_objects.csv',index=False)


def h7():
    d=pd.read_csv(SRC/'h7_model_cohort.csv')
    variants={'primary':('image_nerve_near_cd31_20um',True),
              'geometry20':('nerve_near_cd31_20um',False),'geometry10':('nerve_near_cd31_10um',False),
              'geometry5':('nerve_near_cd31_5um',False),'gap43':('image_gap43_nerve_near_cd31_20um',True)}
    labels={'primary':'Image B3TUBB: 20 µm','geometry20':'Accepted geometry: 20 µm',
            'geometry10':'Accepted geometry: 10 µm','geometry5':'Accepted geometry: 5 µm','gap43':'GAP43-supported: 20 µm'}
    fractions=set(v[0] for v in variants.values())|{'image_nerve_area_fraction','image_cd31_area_fraction','nerve_area_fraction','cd31_area_fraction'}
    for c in fractions:d[c+'_percent']=100*d[c]
    for cl in CLASSES:
        q=d[d.object_class.eq(cl)].copy()
        for name,col,title in [('proximity','image_nerve_near_cd31_20um_percent','Nerve–vessel proximity'),
                              ('nerve_abundance','image_nerve_area_fraction_percent','Peri nerve abundance'),
                              ('vessel_abundance','image_cd31_area_fraction_percent','Peri vessel abundance')]:
            donor_measure(q,'H7',cl,'mean_'+name,col,title,'percent','H7_measurements',(6,18,0))
        for name,(x,isimage) in variants.items():
            controls=[('image_'if isimage else '')+c+'_percent' for c in ['nerve_area_fraction','cd31_area_fraction']]+['log_nearby_immune_density']
            fit_donors(q,'H7',cl,name,labels[name],'log1p_beta_density',x+'_percent',controls,
                       'ln(1 + β cells/mm²) per percentage-point proximity',
                       'H7_primary'if name=='primary'else'H7_definitions',(2,6,6)if name=='primary'else(8,24,24),name=='primary')
    d.to_csv(OUT/'data/h7_objects.csv',index=False)


def h8():
    tiles=pd.read_csv(SRC/'h8_all_tissue_tiles.csv')
    assert (tiles.valid_area_um2>0).all()
    variants=[('primary',200,'small_beta_cluster_observed'),('grid100',100,'small_beta_cluster_observed'),
              ('grid400',400,'small_beta_cluster_observed'),('identity_lower',200,'small_beta_cluster_lower'),
              ('identity_upper',200,'small_beta_cluster_upper'),('wholecell',200,'small_beta_cluster_wholecells'),
              ('area_size',200,'small_beta_cluster_area')]
    fields={'immune':'immune_cells','epithelial':'epithelial_positive_cells','stromal':'stromal_positive_cells'}
    summaries=[]; assignments=[];continuous=[]
    for name,grid,target in variants:
        d=tiles[tiles.grid_um.eq(grid)].copy()
        d['response']=d[target]/(d.valid_area_um2/1e6)
        d['area_log']=np.log(d.valid_area_um2)
        d['missing_fraction']=d.field_marker_missing_cells/d.extraendocrine_cells.clip(lower=1)
        for field,col in fields.items():d[field+'_log']=np.log1p(d[col+'_density_mm2'])
        for field,col in fields.items():
            values=[]
            for case,a in d.groupby('case_id',sort=True):
                cutoff=float(a[col+'_density_mm2'].median())
                high=a[col+'_density_mm2'].gt(cutoff)
                if not high.any() or high.all():continue
                counts=[];areas=[];densities=[]
                for value,label in [(False,'Lower'),(True,'Higher')]:
                    b=a[high.eq(value)]
                    area=float(b.valid_area_um2.sum()/1e6);count=int(b[target].sum())
                    summaries.append(dict(model=name,grid_um=grid,target=target,field=field,case_id=case,
                        donor_status=a.donor_status.iloc[0],field_group=label,cutoff_cells_mm2=cutoff,
                        tiles=len(b),zero_target_tiles=int(b[target].eq(0).sum()),valid_area_mm2=area,
                        target_clusters=count,cluster_density_mm2=count/area,
                        field_cells=int(b[col].sum()),field_density_mm2=float(b[col].sum()/area)))
                    counts.append(count);areas.append(area);densities.append(count/area)
                assert sum(counts)==int(a[target].sum())
                assert abs(sum(areas)-a.valid_area_um2.sum()/1e6)<1e-10
                values.append(dict(case_id=case,donor_status=a.donor_status.iloc[0],n_objects=len(a),value=densities[1]-densities[0]))
                if name=='primary':
                    aa=a[['case_id','donor_status','tile_id','valid_area_um2',target,col+'_density_mm2']].copy()
                    aa['field']=field;aa['cutoff_cells_mm2']=cutoff;aa['field_group']=np.where(high,'Higher','Lower');assignments.append(aa)
            family='H8_immune_primary'if name=='primary'and field=='immune'else'H8_secondary_fields'if name=='primary'else'H8_grid_checks'if name.startswith('grid')else'H8_endpoint_checks'
            slots=(1,3,3)if family=='H8_immune_primary'else(2,6,6)if family=='H8_secondary_fields'else(6,18,18)if family=='H8_grid_checks'else(12,36,36)
            add_values(pd.DataFrame(values),'H8','EndocrineCluster',name+'_'+field+'_paired',f'{field.capitalize()} field contrast: {name}',
                       'small β-bearing clusters/mm²','H8_'+family[3:],slots,'paired',name=='primary'and field=='immune')
            # Retain original continuous covariate model as a common-unit sensitivity.
            other=[f+'_log'for f in fields if f!=field]+['area_log','missing_fraction']
            fit_donors(d,'H8','EndocrineCluster',name+'_'+field+'_continuous',f'{field.capitalize()} continuous association: {name}',
                       'response',field+'_log',other,'clusters/mm² per ln(1 + field cells/mm²)',
                       'H8_continuous_primary'if name=='primary'else'H8_continuous_variants',(3,9,9)if name=='primary'else(18,54,54))
        continuous.append(d[['case_id','donor_status','tile_id','response','area_log','missing_fraction',*[f+'_log'for f in fields]]].assign(model=name,grid_um=grid))
    pd.DataFrame(summaries).to_csv(OUT/'data/h8_donor_field_summaries.csv',index=False)
    pd.concat(assignments,ignore_index=True).to_csv(OUT/'data/h8_primary_field_assignments.csv',index=False)
    pd.concat(continuous,ignore_index=True).to_csv(OUT/'data/h8_continuous_inputs.csv',index=False)


def adjusted(p,m):
    p=np.asarray(p);order=np.argsort(p);ranked=p[order]
    values=np.minimum.accumulate((ranked*m/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    out=np.empty(len(p));out[order]=values;return out


def statistics():
    values=pd.concat(VALUES,ignore_index=True)
    for key,z in values.groupby(['hypothesis','object_class','endpoint'],sort=False):
        meta=z.iloc[0]
        def row(test,comparison,a,b=None,st=np.nan,df1=np.nan,df2=np.nan,p=np.nan,estimate=np.nan,lo=np.nan,hi=np.nan):
            rr={k:meta[k]for k in ['hypothesis','object_class','endpoint','label','units','family','kind','primary']}
            rr.update(test=test,comparison=comparison,n_donors=len(a)+(len(b)if b is not None else 0),
                      n_1=len(a),n_2=len(b)if b is not None else 0,n_objects=int(a.n_objects.sum()+(b.n_objects.sum()if b is not None else 0)),
                      statistic=st,df1=df1,df2=df2,p_value=p,estimate=estimate,lower=lo,upper=hi,
                      planned_slots=int(meta.overall_slots if test=='Welch ANOVA'else meta.pair_slots if test=='Welch t-test'else meta.within_slots))
            if np.isfinite(p):TESTS.append(rr)
        groups={g:z[z.donor_status.eq(g)]for g in GROUPS}
        for g,a in groups.items():
            if len(a)<2:continue
            x=a.value.to_numpy();se=stats.sem(x);half=stats.t.ppf(.975,len(x)-1)*se
            MEANS.append(dict(hypothesis=key[0],object_class=key[1],endpoint=key[2],donor_status=g,n_donors=len(a),
                              mean=float(x.mean()),lower=float(x.mean()-half),upper=float(x.mean()+half)))
            if meta.kind!='measurement'and np.std(x,ddof=1)>1e-12:
                t=stats.ttest_1samp(x,0)
                row('Paired t-test'if meta.kind=='paired'else'One-sample t-test',g+' versus zero',a,
                    st=float(t.statistic),df1=len(x)-1,p=float(t.pvalue),estimate=float(x.mean()),lo=float(x.mean()-half),hi=float(x.mean()+half))
        if all(len(groups[g])>=2 and groups[g].value.var()>1e-20 for g in GROUPS):
            a=anova_oneway([groups[g].value.to_numpy()for g in GROUPS],use_var='unequal',welch_correction=True)
            row('Welch ANOVA','ND vs Aab+ vs T1D',z,st=float(a.statistic),df1=float(a.df_num),df2=float(a.df_denom),p=float(a.pvalue))
        for ga,gb in itertools.combinations(GROUPS,2):
            a,b=groups[ga],groups[gb]
            if len(a)<2 or len(b)<2:continue
            x,y=a.value.to_numpy(),b.value.to_numpy();vx=x.var(ddof=1)/len(x);vy=y.var(ddof=1)/len(y)
            if vx+vy<=1e-24:continue
            se=np.sqrt(vx+vy);df=(vx+vy)**2/(vx*vx/(len(x)-1)+vy*vy/(len(y)-1));diff=x.mean()-y.mean();half=stats.t.ppf(.975,df)*se
            t=stats.ttest_ind(x,y,equal_var=False);assert abs(t.pvalue-2*stats.t.sf(abs(diff/se),df))<1e-10
            row('Welch t-test',ga+' vs '+gb,a,b,float(t.statistic),float(df),p=float(t.pvalue),estimate=float(diff),lo=float(diff-half),hi=float(diff+half))
    tests=pd.DataFrame(TESTS)
    for _,a in tests.groupby(['family','test']):
        slots=a.planned_slots.unique();assert len(slots)==1 and slots[0]>=len(a),(a.family.iloc[0],a.test.iloc[0],slots,len(a))
        tests.loc[a.index,'p_adjusted']=adjusted(a.p_value,int(slots[0]))
    tests['adjustment_family']=tests.family+'; '+tests.test+'; '+tests.planned_slots.astype(str)+' planned slots'
    tests['analysis']=tests.endpoint
    tests.to_csv(OUT/'statistics/tests.csv',index=False)
    values.to_csv(OUT/'statistics/donor_values.csv',index=False)
    pd.DataFrame(MEANS).to_csv(OUT/'statistics/group_means.csv',index=False)
    pd.DataFrame(STATUS).to_csv(OUT/'audit/donor_model_status.csv',index=False)
    return values,tests,pd.DataFrame(MEANS)


def stars(p):return '***'if p<.001 else'**'if p<.01 else'*'if p<.05 else''


def subset(df,h,cl,e):return df[df.hypothesis.eq(h)&df.object_class.eq(cl)&df.endpoint.eq(e)]


def plot_groups(values,tests,h,cl,e):
    t=subset(tests,h,cl,e);pairs=t[t.test.eq('Welch t-test')]
    groups=set()
    for comp in pairs.comparison:
        groups.update(comp.split(' vs '))
    return [g for g in GROUPS if g in groups]


def panel(ax,values,tests,means,h,cl,e,title,ylabel):
    d=subset(values,h,cl,e);t=subset(tests,h,cl,e);m=subset(means,h,cl,e)
    groups=plot_groups(values,tests,h,cl,e)
    all_y=[]
    for i,g in enumerate(groups):
        q=d[d.donor_status.eq(g)].sort_values('case_id');r=m[m.donor_status.eq(g)].iloc[0]
        ax.scatter(i+np.linspace(-.1,.1,len(q)),q.value,c=COLORS[g],s=32,zorder=3,edgecolors='white',linewidths=.4)
        ax.errorbar(i,r['mean'],yerr=[[r['mean']-r.lower],[r.upper-r['mean']]],fmt='_',ms=17,color='#222',capsize=4,zorder=4)
        all_y.extend([*q.value,r.lower,r.upper])
    if d.kind.iloc[0]!='measurement':ax.axhline(0,color='#888',ls='--',lw=.8)
    lo,hi=min(all_y),max(all_y);span=max(hi-lo,abs(hi)*.2,.01);top=hi+.1*span
    for r in t[t.test.eq('Welch t-test')&t.p_adjusted.lt(.05)].itertuples():
        ga,gb=r.comparison.split(' vs ')
        if ga not in groups or gb not in groups:continue
        x1,x2=groups.index(ga),groups.index(gb)
        ax.plot([x1,x1,x2,x2],[top,top+.03*span,top+.03*span,top],c='black',lw=.8)
        ax.text((x1+x2)/2,top+.035*span,stars(r.p_adjusted),ha='center',va='bottom')
        top+=.15*span
    ax.set(xticks=range(len(groups)),xticklabels=groups,xlim=(-.45,len(groups)-.55),ylim=(lo-.1*span,top+.1*span),title=title,ylabel=ylabel)
    PANEL_QA.append(dict(hypothesis=h,object_class=cl,endpoint=e,groups=groups,all_points_and_intervals_visible=all(ax.get_ylim()[0]<=v<=ax.get_ylim()[1]for v in all_y)))


def stat_legend(t):
    pieces=[]
    for r in t.itertuples():
        text=f'{r.label}, {r.comparison}: {r.test}, n={r.n_donors} donors, p={r.p_value:.4g}, BH-adjusted p={r.p_adjusted:.4g}'
        if np.isfinite(r.estimate):text+=f'; estimate={r.estimate:.5g}, 95% CI [{r.lower:.5g}, {r.upper:.5g}] {r.units}'
        pieces.append(text+'.')
    return ' '.join(pieces)


def save(fig,h,cl,stem,title,legend):
    fig.suptitle(title,fontsize=15)
    fig.tight_layout(rect=(0,0,1,.94))
    for ext in ['png','svg']:fig.savefig(OUT/'figures'/f'{stem}.{ext}',dpi=190,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    (OUT/'figures'/f'{stem}_legend.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis=h,object_class=cl,title=title,path=str(OUT/'figures'/f'{stem}.png'),svg=str(OUT/'figures'/f'{stem}.svg'),legend=legend))


COMMON=('Each colored point is one independent donor; bars show the mean and individual 95% Student t confidence interval. '
        'Donors receive equal weight. Disease comparisons use Welch ANOVA and two-sided Welch t tests. '
        'Asterisks show BH-adjusted pairwise p<0.05 (*), <0.01 (**), or <0.001 (***). '
        'Within-disease tests against zero are separate from disease differences. All calculated comparisons, including nonsignificant comparisons, are reported. ')


def disease_figure(v,t,m,h,cl,stem,title,panels,method):
    panels=[q for q in panels if plot_groups(v,t,h,cl,q[0])]
    if not panels:return
    nc=min(3,len(panels));nc=2 if len(panels)==4 else nc;nr=int(np.ceil(len(panels)/nc))
    fig,axes=plt.subplots(nr,nc,figsize=(4.4*nc,4.3*nr),squeeze=False)
    for i,(ax,(e,ttl,yl)) in enumerate(zip(axes.flat,panels)):
        panel(ax,v,t,m,h,cl,e,ttl,yl);ax.text(-.16,1.06,chr(65+i),transform=ax.transAxes,fontweight='bold',fontsize=13)
    for ax in axes.flat[len(panels):]:ax.remove()
    selected=t[t.hypothesis.eq(h)&t.object_class.eq(cl)&t.endpoint.isin([q[0]for q in panels])]
    ntext=[]
    for e,_,_ in panels:
        q=subset(v,h,cl,e);groups=plot_groups(v,t,h,cl,e)
        ntext.append(e+': '+', '.join(f'{g} {sum(q.donor_status.eq(g))} donors/{int(q.loc[q.donor_status.eq(g),"n_objects"].sum())} objects or tiles'for g in groups)+'.')
    save(fig,h,cl,stem,title,COMMON+method+' '+' '.join(ntext)+' '+stat_legend(selected))


def h8_paired_figure(v,t,m):
    d=pd.read_csv(OUT/'data/h8_donor_field_summaries.csv')
    d=d[d.model.eq('primary')&d.field.eq('immune')]
    fig,axes=plt.subplots(2,3,figsize=(13.5,8.7))
    for j,g in enumerate(GROUPS):
        q=d[d.donor_status.eq(g)]
        for i,(col,yl) in enumerate([('field_density_mm2','Immune cells/mm² valid tissue'),('cluster_density_mm2','Small β-bearing clusters/mm² valid tissue')]):
            ax=axes[i,j]
            for case,a in q.groupby('case_id'):
                a=a.set_index('field_group').loc[['Lower','Higher']]
                ax.plot([0,1],a[col],marker='o',c=COLORS[g],alpha=.8,lw=.9,ms=4)
            ax.set(xticks=[0,1],xticklabels=['Lower immune','Higher immune'],ylabel=yl,title=g if i==0 else '')
            ax.text(-.16,1.05,chr(65+3*i+j),transform=ax.transAxes,fontweight='bold',fontsize=13)
            if i==1:
                test=t[t.hypothesis.eq('H8')&t.endpoint.eq('primary_immune_paired')&t.test.eq('Paired t-test')&t.comparison.eq(g+' versus zero')]
                if len(test)and test.p_adjusted.iloc[0]<.05:
                    hi=q[col].max();pad=max(hi*.12,1);ax.plot([0,0,1,1],[hi+pad,hi+1.2*pad,hi+1.2*pad,hi+pad],c='black',lw=.8)
                    ax.text(.5,hi+1.3*pad,stars(test.p_adjusted.iloc[0]),ha='center');ax.set_ylim(top=hi+2*pad)
    selected=t[t.hypothesis.eq('H8')&t.endpoint.eq('primary_immune_paired')&t.test.eq('Paired t-test')]
    counts=[]
    for g in GROUPS:
        a=d[d.donor_status.eq(g)];counts.append(f'{g}: {a.case_id.nunique()} donors, {int(a.target_clusters.sum())} target clusters, {int(a.tiles.sum())} tiles, {a.valid_area_mm2.sum():.4f} mm² valid tissue.')
    legend=('Each connected pair is one donor, with the same 200-µm tiles classified from immune density alone before calculating cluster-density contrasts. '
            'Lower fields have immune density ≤ that donor’s median; higher fields have density above the median. Ties remain lower. '
            'These are relative within-donor categories, not universal immune thresholds. Panels A–C show the measured immune burden of each field; D–F show count divided by total valid field area. '
            'Y axes are scaled separately by disease to retain visibility of the low T1D counts; tick values give the absolute units. '
            'All positive-valid-area tiles are retained, including zero-target tiles. The target is an accepted EndocrineCluster with 2–9 typed endocrine core cells including ≥1 β cell. '
            'Every target count and valid-area sum reconciles across the two fields. '+' '.join(counts)+' '
            'Two-sided paired donor t tests compare higher with lower fields; BH adjustment uses three disease-specific tests. Asterisks mark adjusted significance. '
            +stat_legend(selected))
    save(fig,'H8','EndocrineCluster','h8_paired_immune_fields','Immune burden and counted small β-bearing clusters',legend)


def figures(v,t,m):
    for cl in CLASSES:
        simple_units='β-density change (cells/mm²)\nper percentage-point excess adjacency'
        disease_figure(v,t,m,'H6',cl,'h6_'+cl.lower()+'_primary','Endocrine adjacency — '+CLASS_LABEL[cl].lower(),
            [('mean_excess','Composition-corrected adjacency','Observed − expected adjacency\n(percentage points)'),
             ('immune_adjusted','Immune-adjusted association',simple_units),('simple','Unadjusted β-density association',simple_units),
             ('matched','Composition/size-matched contrast','β density: positive − nonpositive excess\n(cells/mm²)')],
            'The original centroid-neighbor graph and 1,999 composition-preserving permutations are unchanged. Excess adjacency is observed β–α/δ edge fraction minus its permutation mean. '
            'Simple donor regressions contain one exposure and an intercept; immune-adjusted primary regressions additionally include ln(1+core+peri immune count). '
            'The primary across-disease test concerns the immune-adjusted β-density slopes, not mean adjacency. The simple unadjusted slopes are a companion. Matched differences reuse the existing composition/size strata. '
            'Graph eligibility is unchanged (≥10 endocrine cells, ≥2 β cells, ≥2 α/δ cells and informative permutations). No T1D cluster panel is generated without eligible T1D clusters. '
            'Common measurement units replace donor-specific SD scaling. Unadjusted slopes do not establish an effect at equal immune exposure. Each panel has a separate declared comparison family.')
        disease_figure(v,t,m,'H6',cl,'h6_'+cl.lower()+'_components','Separate α and δ adjacency — '+CLASS_LABEL[cl].lower(),
            [('alpha_simple','α adjacency association',simple_units),('delta_simple','δ adjacency association',simple_units)],
            'Simple one-exposure regressions use the existing separate α and δ excess-adjacency measurements, identical eligibility and raw β density. '
            'Components are secondary and share the planned four-overall/twelve-pair/twelve-within-state family. No quantitative INS measurement is used.')
        disease_figure(v,t,m,'H7',cl,'h7_'+cl.lower()+'_primary','Nerve–vessel proximity — '+CLASS_LABEL[cl].lower(),
            [('mean_proximity','Nerve–vessel proximity','Nerve area within 20 µm of vessels (%)'),
             ('mean_nerve_abundance','Nerve abundance','Peri B3TUBB-positive area (%)'),
             ('mean_vessel_abundance','Vessel abundance','Vessel-supported peri area (%)'),
             ('primary','Adjusted β-density association','Change in ln(1 + β cells/mm²)\nper percentage-point proximity')],
            'INS-independent current image B3TUBB masks and accepted vessel geometry are reused. The measured area is tissue-supported 0–20-µm peri tissue after excluding endocrine outlines. '
            'Donor OLS response is ln(1+core β-cell density), with proximity, separate nerve/vessel area percentages, and ln(1+nearby immune density). '
            'Zero-β objects are retained. Undefined proximity is missing, not zero. All coefficients retain common units; no donor-specific scaling is used. '
            'Measurement and coefficient tests have separate declared families. The original mean β-density plot is not repeated.')
        disease_figure(v,t,m,'H7',cl,'h7_'+cl.lower()+'_definitions','Nerve-definition comparisons — '+CLASS_LABEL[cl].lower(),
            [(e,lab,'Change in ln(1 + β cells/mm²)\nper percentage-point proximity')for e,lab in
             [('geometry20','Accepted geometry: 20 µm'),('geometry10','Accepted geometry: 10 µm'),('geometry5','Accepted geometry: 5 µm'),('gap43','GAP43-supported: 20 µm')]],
            'All pre-existing alternative definitions are retained and refitted in common units. Geometry variants use their corresponding nerve/vessel abundance covariates; GAP43 uses image-mask abundance. '
            'Nearby immune burden remains a control. These four definitions are secondary, with eight-overall/twenty-four-pair/twenty-four-within-state planned slots; none was selected by its p value.')
    h8_paired_figure(v,t,m)
    disease_figure(v,t,m,'H8','EndocrineCluster','h8_immune_field_difference','Small-cluster density difference between immune fields',
        [('primary_immune_paired','Higher minus lower immune fields','Small β-bearing cluster-density difference\n(clusters/mm² valid tissue)')],
        'Each donor difference is cluster count/total valid area in higher-immune tiles minus the corresponding rate in lower-immune tiles. '
        'The median split is defined from that donor’s immune density alone; ties are lower. This is an absolute density difference, not a rate ratio. '
        'The primary disease ANOVA has one planned slot, pairwise comparisons three, and within-disease paired t tests three separate slots. '
        'The test answers whether this within-donor field contrast differs by disease. It does not itself establish equal epithelial/stromal context.')
    disease_figure(v,t,m,'H8','EndocrineCluster','h8_other_fields','Small-cluster density differences across measured tissue fields',
        [(f'primary_{f}_paired',f.capitalize()+' fields','Higher − lower cluster density\n(clusters/mm² valid tissue)')for f in ['epithelial','stromal']],
        'The same outcome-independent within-donor median classification is applied separately to CK19/panCK-positive extraendocrine cell density and SMA/VIM-positive extraendocrine cell density. '
        'Cell identities and marker flags are unchanged. These are separate secondary fields, with two overall, six pairwise and six within-state slots. All zero-target tiles remain included.')
    disease_figure(v,t,m,'H8','EndocrineCluster','h8_grid_sensitivity','Immune-field contrast at alternate grid sizes',
        [(f'{e}_immune_paired',lab,'Higher − lower cluster density\n(clusters/mm² valid tissue)')for e,lab in [('grid100','100-µm tiles'),('grid400','400-µm tiles')]],
        'Existing 100- and 400-µm tile measurements are reused. Immune, epithelial and stromal field contrasts are calculated for both grids and share six-overall/eighteen-pair/eighteen-within-state secondary slots; the immune contrasts are shown here. '
        'Each donor/grid median is determined from its field measurement without using cluster outcomes. Counts and valid areas are summed, preserving all zero-target tiles.')
    disease_figure(v,t,m,'H8','EndocrineCluster','h8_definition_sensitivity','Immune-field contrasts under existing cluster definitions',
        [(f'{e}_immune_paired',lab,'Higher − lower cluster density\n(clusters/mm² valid tissue)')for e,lab in [('identity_lower','Lower identity bound'),('identity_upper','Upper identity bound'),('wholecell','Whole-cell size'),('area_size','Geometric size')]],
        'The four previously specified identity/size alternatives use the same 200-µm field assignments and valid tissue areas. '
        'Immune, epithelial and stromal contrasts are calculated for each definition; twelve-overall/thirty-six-pair/thirty-six-within-state secondary slots are retained. No identity, size or exclusion threshold is changed.')
    disease_figure(v,t,m,'H8','EndocrineCluster','h8_continuous_common_units','Continuous field associations in common measurement units',
        [(f'primary_{f}_continuous',f.capitalize()+' density','Cluster-density change\nper ln(1 + field cells/mm²)')for f in ['immune','epithelial','stromal']],
        'This is the original continuous association model refitted as a sensitivity without response or donor-specific predictor SD scaling. '
        'Response is small-cluster density; predictors are ln(1+immune density), ln(1+epithelial density), ln(1+stromal density), ln(valid tile area), and the missing-marker fraction when variable. '
        'The model describes a linear density association, not a count-distribution likelihood. All zero-target tiles are retained. Three field tests, nine disease pairs and nine within-state tests form separate families.')
    disease_figure(v,t,m,'H8','EndocrineCluster','h8_continuous_sensitivities','Continuous immune associations across existing definitions',
        [(f'{e}_immune_continuous',lab,'Cluster-density change\nper ln(1 + immune cells/mm²)')for e,lab in [('grid100','100-µm tiles'),('grid400','400-µm tiles'),('identity_lower','Lower identity bound'),('identity_upper','Upper identity bound'),('wholecell','Whole-cell size'),('area_size','Geometric size')]],
        'All six existing grid/identity/size continuous sensitivity models are refitted in common units with the original epithelial, stromal, area and missing-marker controls. '
        'All three field coefficients are calculated for every variant; the immune coefficients are shown. Eighteen overall, fifty-four pairwise and fifty-four within-state planned slots form separate secondary families.')


def main():
    assert (OUT/'analysis_specification_before_fit.json').exists()
    provenance=json.loads((OUT/'source_provenance.json').read_text())
    for r in provenance['sources']:assert hashlib.sha256(Path(r['source']).read_bytes()).hexdigest()==r['sha256']
    h6();h7();h8();v,t,m=statistics();figures(v,t,m)
    (OUT/'figure_manifest.json').write_text(json.dumps(MANIFEST,indent=2,ensure_ascii=False)+'\n')
    (OUT/'audit/panel_bounds.json').write_text(json.dumps(PANEL_QA,indent=2)+'\n')
    assert all(x['all_points_and_intervals_visible']for x in PANEL_QA)
    validation=dict(status='passed',donor_coefficients_reproduced=len(MODEL_ERRORS),maximum_independent_coefficient_error=max(MODEL_ERRORS),
                    figures=len(MANIFEST),calculated_tests=len(t),source_hashes_unchanged=True,all_points_and_intervals_visible=True,
                    no_Prism_exports=True,biological_interpretation_added=False)
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
