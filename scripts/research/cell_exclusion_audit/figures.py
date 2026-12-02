"""Render the audit presentation and its individual figures from saved source tables."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import PercentFormatter, FuncFormatter
from PIL import Image
from native import OUT,PROJECT
from ledger import RELEASE

INK='#172e40'; TEAL='#097877'; GOLD='#c28a31'; PLUM='#8b496d'; GRAY='#687b89'
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':INK,'text.color':INK,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlesize':13,'axes.titlepad':12,'axes.edgecolor':'#a9b5bb','xtick.color':GRAY,'ytick.color':INK,'pdf.fonttype':42})
def page(title,subtitle):
    f=plt.figure(figsize=(13.2,8.1),facecolor='white')
    f.text(.055,.935,title,fontsize=24,weight='bold')
    f.text(.056,.885,subtitle,fontsize=12,color=GRAY)
    return f
def footer(f,text):
    f.text(.055,.036,text,fontsize=10,color=GRAY)
def save(f,name,pdf):
    f.savefig(OUT/'figures'/(name+'.png'),dpi=160)
    pdf.savefig(f); plt.close(f)
def horiz(ax,labels,values,color=TEAL):
    ys=np.arange(len(values));ax.barh(ys,values,color=color,height=.59)
    ax.set_yticks(ys,labels);ax.invert_yaxis();ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True)
def run():
    (OUT/'figures').mkdir(exist_ok=True)
    census=pd.read_csv(RELEASE/'census.csv').set_index('image')
    c=census[['objects_detected','not_analysis_eligible','excluded','analysed','tissue_area_mm2']].copy()
    c['pct_geometry']=100*c.not_analysis_eligible/c.objects_detected
    c['pct_identity']=100*c.excluded/c.objects_detected
    c['pct_total']=c.pct_geometry+c.pct_identity
    c.sort_values('pct_total').to_csv(OUT/'donor_census.csv')
    ru=pd.read_csv(OUT/'rules.csv')
    names={'cell_area_below_min':'Area <20 µm²','nucleus_fills_cell':'Nucleus fills cell','missing_nucleus_geometry':'No nuclear outline','marker conflict':'Marker conflict','nucleus_raster_empty':'Empty nuclear raster','raster_empty':'Empty cell raster','duplicate_detection':'Duplicate'}
    scenarios=pd.read_csv(OUT/'scenarios.csv')
    det=pd.read_csv(OUT/'detector_estimates.csv')
    with PdfPages(OUT/'exclusion_audit.pdf') as pdf:
        f=page('23.9% of original detections were excluded','20 pancreatic tissue images  •  3,525,977 original UUIDs  •  Frozen v29 analysis reconciled to saved v33 classes')
        gs=f.add_gridspec(1,2,left=.08,right=.96,top=.79,bottom=.16,wspace=.34,width_ratios=[.94,1.4])
        ax=f.add_subplot(gs[0]); total=c.objects_detected.sum();qc=c.not_analysis_eligible.sum();conf=c.excluded.sum()
        for i,(height,bottom,color) in enumerate([(total,0,INK),(qc,total-qc,GOLD),(conf,total-qc-conf,PLUM),(total-qc-conf,0,TEAL)]):
            ax.bar(i,height/1e6,bottom=bottom/1e6,color=color,width=.70)
            ax.text(i,(height+bottom)/1e6+.06,f'{height/1e6:.3f}M',ha='center',fontsize=10)
        ax.set_xticks(range(4),['Original','Geometry\nloss','Typing\nloss','Analyzed']);ax.set_ylim(0,3.95);ax.set_ylabel('Detections (millions)');ax.set_title('Cohort reconciliation')
        bx=f.add_subplot(gs[1]);d=c.sort_values('pct_total',ascending=False); yy=np.arange(len(d))
        bx.barh(yy,d.pct_geometry,color=GOLD,label='Geometry');bx.barh(yy,d.pct_identity,left=d.pct_geometry,color=PLUM,label='Typing')
        bx.set_yticks(yy,d.index,fontsize=9);bx.invert_yaxis();bx.set_xlim(0,33);bx.set_xlabel('Percent of original detections');bx.set_title('Exclusions by donor')
        for i,r in enumerate(d.itertuples()):bx.text(r.pct_total+.3,i,f'{r.pct_total:.1f}%',va='center',fontsize=8)
        bx.legend(loc='lower right',frameon=False,fontsize=9)
        footer(f,'735,973 failed geometry QC. Another 106,464 passed geometry QC and were excluded during typing.');save(f,'01_attrition',pdf)

        f=page('Three geometry rules account for most losses','Triggered rules overlap. Waiving a rule changes eligibility only where it was the sole recorded barrier.')
        gs=f.add_gridspec(1,2,left=.16,right=.95,top=.76,bottom=.2,wspace=.48,width_ratios=[1.12,1])
        ax=f.add_subplot(gs[0]);s=ru.groupby('rule')[['triggered','sole']].sum().sort_values('triggered',ascending=False)
        y=np.arange(len(s));ax.barh(y-.18,s.triggered/1000,.32,color='#9fb6c3',label='Triggered');ax.barh(y+.18,s.sole/1000,.32,color=TEAL,label='Sole barrier')
        ax.set_yticks(y,[names[k] for k in s.index]);ax.invert_yaxis();ax.set_xlabel('Thousands of detections');ax.set_title('Effect of one rule');ax.legend(frameon=False,loc='lower right')
        ax=f.add_subplot(gs[1]);ks=['missing_nucleus_geometry','nucleus_fills_cell','cell_area_below_min','marker conflict']
        mat=ru.pivot(index='donor',columns='rule',values='triggered').loc[d.index,ks].div(c.objects_detected.loc[d.index],axis=0)*100
        im=ax.imshow(mat,aspect='auto',cmap='GnBu',vmin=0,vmax=16);ax.set_yticks(np.arange(len(mat)),mat.index,fontsize=8)
        ax.set_xticks(range(4),['Missing\nnucleus','Filled\nnucleus','Area\nfloor','Marker\nconflict'],fontsize=9)
        ax.set_title('Percent of each donor’s detections');f.colorbar(im,ax=ax,shrink=.78,format='%g%%')
        footer(f,'193,696 detections failed both the area floor and filled-nucleus rule. Another 18,696 had only the area and missing-nucleus flags.');save(f,'02_exclusion_rules',pdf)

        f=page('Marker conflict usually meant insufficient lineage evidence','All 106,464 passed geometry QC. The recorded typing decision explains which analyses can use them.')
        ax=f.add_axes([.31,.30,.62,.43]);cs=pd.read_csv(OUT/'conflict_rules.csv').query("disposition=='marker conflict'").groupby('rule').cells.sum()
        ks=['shared_marker_only','no_supported_specific_lineage','endocrine_signal_outside_object','competing_supported_types']
        horiz(ax,['Shared markers only','No supported specific lineage','Endocrine signal outside object','Competing supported types'],cs[ks].values,color=[TEAL,TEAL,GOLD,PLUM])
        for i,v in enumerate(cs[ks]):ax.text(v+800,i,f'{v:,}  ({v/cs.sum():.1%})',va='center')
        ax.set_xlim(0,87000);ax.set_xlabel('Detections');ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v/1000:g}k'))
        footer(f,'An unresolved-identity category would allow physical-cell density to be evaluated independently of named phenotype counts.');save(f,'03_typing',pdf)

        f=page('The independent DAPI test distinguishes exclusion reasons','1,000 excluded detections and 500 retained controls  •  Sample-weighted estimates  •  Raw DAPI segmented without the saved outlines')
        ax=f.add_axes([.25,.25,.64,.50]);order=['Analyzed controls','Marker conflict','Area only','Filled nucleus only','Area + filled nucleus','Missing nucleus only']
        s=det.query("metric=='single_match'").set_index('group').loc[order];z=det.query("metric=='shift_control'").set_index('group').loc[order]
        y=np.arange(len(s));ax.errorbar(s.estimate,y,xerr=[s.estimate-s.lo,s.hi-s.estimate],fmt='o',ms=8,capsize=4,color=TEAL,label='One aligned nucleus')
        ax.scatter(z.estimate,y,marker='x',color=PLUM,s=65,label='Same outline shifted locally')
        ax.set_yticks(y,[f'{g}  (n={n})' for g,n in zip(order,s.n)]);ax.invert_yaxis();ax.set_xlim(0,1);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Fraction with one matching DAPI object');ax.grid(axis='x',alpha=.2)
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.19),ncol=2,frameon=False)
        footer(f,'Intervals use donor and field resampling weights. An aligned nucleus supports nuclear presence. Cell boundaries and lineage require additional evidence.');save(f,'04_independent_image_test',pdf)

        f=page('Small cells on both sides of 20 µm² have nuclear signal','Independent size study  •  20 randomly sampled detections per size bin per donor  •  2,400 total  •  Other geometry rules held fixed')
        gs=f.add_gridspec(1,2,left=.08,right=.96,top=.76,bottom=.21,wspace=.29)
        ax=f.add_subplot(gs[0]);size=pd.read_csv(OUT/'cutoff_estimates.csv');s=size.query("metric=='single_match'").sort_values('group')
        x=np.arange(len(s));ax.errorbar(x,s.estimate,yerr=[s.estimate-s.lo,s.hi-s.estimate],color=TEAL,fmt='o-',capsize=4)
        ax.axvline(2.5,color=GOLD,ls='--');ax.set_xticks(x,s.group,rotation=20);ax.set_ylim(0,1);ax.yaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Reported cell area (µm²)');ax.set_ylabel('One matching DAPI object');ax.set_title('Nuclear evidence near the cutoff')
        ax=f.add_subplot(gs[1]);ss=scenarios[scenarios.scenario.str.startswith('floor ')].copy();ss['floor']=ss.scenario.str.split().str[1].astype(int)
        for _,g in ss.groupby('donor'):
            g=g.sort_values('floor');ax.plot(g.floor,g.density_change,color='#b9cbd0',lw=1)
        med=ss.groupby('floor').density_change.median();ax.plot(med.index,med,color=TEAL,lw=3,label='Donor median');ax.legend(frameon=False)
        ax.set_title('Density if added cells prove usable');ax.set_xlabel('Area floor (µm²)');ax.set_ylabel('Additional detections per mm²')
        footer(f,'A 15 µm² floor adds 45,967 candidates. Holding new identities unresolved, it adds zero eligible core/peri pairs. The upper bound is 30 pairs.');save(f,'05_area_sensitivity',pdf)

        f=page('Source pixels show both matches and misses','Each pair shows raw DAPI and the same field with outlines. Orange = native cell, cyan = native nucleus, green = independent DAPI match.')
        ex=pd.read_csv(OUT/'image_examples.csv');gs=f.add_gridspec(5,2,left=.16,right=.95,top=.79,bottom=.12,hspace=.28,wspace=.13)
        for k,r in ex.iterrows():
            ax=f.add_subplot(gs[k//2,k%2]);im=Image.open(OUT/'detector_views'/(r.review_id+'.png'));w,h=im.size
            # Central 80 px crop per panel with the same magnification in both halves.
            rad=40;mid=h//2;rgb=np.asarray(im);image=np.concatenate([rgb[mid-rad:mid+rad,mid-rad:mid+rad],rgb[mid-rad:mid+rad,h+mid-rad:h+mid+rad]],axis=1)
            ax.imshow(image,interpolation='nearest');ax.axis('off')
            if k<2:ax.set_title(['One match','No unique match'][k],fontsize=11)
            if k%2==0:ax.text(-.12,.50,['Analyzed','Marker conflict','Area only','Filled nucleus','Missing nucleus'][k//2],ha='right',va='center',transform=ax.transAxes)
            ax.text(1.03,.45,r.donor+'\n'+r.object_id[:8],fontsize=8,transform=ax.transAxes)
        footer(f,'Each square spans about 30 µm. Examples were selected within outcome, including a retained cell missed by the detector. Full UUIDs are in image_examples.csv.');save(f,'06_raw_examples',pdf)

        key=pd.read_parquet(OUT/'review_key.parquet').merge(pd.read_csv(OUT/'image_test.csv'),on='review_id')
        f=page('Exclusion patterns vary within each tissue section','Color shows the local exclusion fraction. Rings mark sampled excluded cells with one independently detected nucleus.')
        gs=f.add_gridspec(1,2,left=.075,right=.90,top=.75,bottom=.22,wspace=.20)
        maps=[]
        for i,tag in enumerate([d.index[-1],d.index[0]]):
            ax=f.add_subplot(gs[i]);df=pd.read_parquet(OUT/'ledger'/(tag+'.parquet'),columns=['x_um','y_um','disposition']);x,y=df.x_um/1000,df.y_um/1000
            g=df.assign(x=(x/.15).astype(int),y=(y/.15).astype(int),excluded=df.disposition.ne('analyzed')).groupby(['y','x']).excluded.agg(['mean','size']).reset_index()
            maps.append(g.assign(donor=tag));z=g.pivot(index='y',columns='x',values='mean').reindex(index=range(g.y.max()+1),columns=range(g.x.max()+1));n=g.pivot(index='y',columns='x',values='size').reindex_like(z)
            im=ax.imshow(z.where(n>=20),extent=[0,z.shape[1]*.15,z.shape[0]*.15,0],cmap='viridis',vmin=0,vmax=.6,interpolation='none');match=key[(key.donor==tag)&(key['sample']=='probability')&(key.disposition!='analyzed')&key['matches_0.85'].eq(1)]
            ax.scatter(match.x_um/1000,match.y_um/1000,s=28,facecolors='none',edgecolors='orangered',lw=1.2);ax.set_title(f'{tag}    {c.loc[tag,"pct_total"]:.1f}% excluded');ax.set_xlabel('mm');ax.set_ylabel('mm')
        pd.concat(maps).to_csv(OUT/'spatial_plot_data.csv',index=False)
        f.colorbar(im,cax=f.add_axes([.925,.32,.012,.33]),format=PercentFormatter(1))
        footer(f,'150 µm bins with at least 20 detections. The registered black-padding screen flagged 9,656 detections across the cohort, including 6,368 analyzed cells.');save(f,'07_spatial',pdf)
        from appendix import add
        add(pdf,page,save,footer)
if __name__=='__main__':run()
