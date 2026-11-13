#!/usr/bin/env python3
"""Display the already-used H1 covariates without additional hypothesis tests."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, StrMethodFormatter

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h1_multipanel_20261105'
GROUPS=['ND','Aab+','T1D']
COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
FIELDS=[('mean_core_area_um2','Core area','Islet core area (µm²)'),
        ('mean_peri_core_area_ratio','Peri/core area ratio','0–20 µm peri area / core area'),
        ('mean_nearby_immune_count','Nearby immune cells','Immune cells in core + peri')]


def main():
    data=pd.read_csv(OUT/'data/h1_covariates_by_donor.csv')
    data=data[data.beta_subset.eq('beta_positive')&data.available].copy()
    assert len(data)==19 and data.case_id.nunique()==19
    assert data.groupby('donor_status').size().to_dict()=={'ND':7,'Aab+':7,'T1D':5}
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'axes.labelsize':10})
    fig,axes=plt.subplots(1,3,figsize=(11.6,4.1),layout='constrained')
    fig.suptitle('Other adjustment variables in islets with β cells',fontsize=14)
    means=[];coordinates=[]
    for ax,(field,title,label) in zip(axes,FIELDS):
        for i,g in enumerate(GROUPS):
            d=data[data.donor_status.eq(g)].sort_values('case_id')
            x=i+np.linspace(-.13,.13,len(d));values=d[field]
            ax.scatter(x,values,color=COLORS[g],s=31,zorder=3)
            for xpos,row in zip(x,d.itertuples()):
                coordinates.append(dict(field=field,kind='donor',case_id=row.case_id,donor_status=g,
                                        x=xpos,y=getattr(row,field),n_islets=row.n_islets))
            mean=values.mean();se=values.std(ddof=1)/np.sqrt(len(values))
            margin=t.ppf(.975,len(values)-1)*se
            means.append(dict(field=field,donor_status=g,n_donors=len(values),n_islets=d.n_islets.sum(),
                              mean=mean,lower=mean-margin,upper=mean+margin))
            ax.errorbar(i+.24,mean,yerr=margin,fmt='D',color='#222222',ms=4.5,capsize=3,lw=1.25,zorder=4)
            coordinates.append(dict(field=field,kind='group_mean',donor_status=g,x=i+.24,y=mean,
                                    lower=mean-margin,upper=mean+margin))
        ax.set(title=title,ylabel=label,xlim=(-.4,2.55),xticks=range(3),
               xticklabels=[f'{g}\n{sum(data.donor_status.eq(g))} donors' for g in GROUPS])
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(length=3)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}' if field!='mean_peri_core_area_ratio' else '{x:g}'))
        low,high=ax.get_ylim();ax.set_ylim(min(0,low),high*1.05 if high>0 else 1)
    fig.text(.5,-.025,'Colored points: donor means     Black diamonds and bars: group mean and 95% CI',
             ha='center',fontsize=9)
    figures=OUT/'figures';figures.mkdir(exist_ok=True)
    fig.savefig(figures/'h1_model_covariates.png',dpi=180,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    pd.DataFrame(means).to_csv(OUT/'data/h1_covariate_group_means.csv',index=False)
    pd.DataFrame(coordinates).to_csv(OUT/'data/h1_covariate_plot_coordinates.csv',index=False)
    legend=('Each colored point is the arithmetic mean of one donor’s per-islet values in the '
            'β-cell-containing subset. The panels show the other three adjustment variables underlying '
            'the H1 donor-slope analysis: whole core area, actual 0–20 µm peri area divided by core '
            'area, and immune-cell count in core plus peri. These readable raw values correspond '
            'to log(core area), log(peri/core area ratio), and log(1 + nearby immune count) in the '
            'fitted model. The fourth covariate, log(1 + surrounding 20–100 µm immune density), is '
            'shown as a raw density in the main regional-density panels. All 866 β-cell-containing '
            'islets from 19 donors are represented: ND 438 from 7 donors, Aab+ 386 from 7, T1D '
            '42 from 5. The adjusted association is estimable in only 17 donors; two T1D donors '
            'have four islets each and cannot support the existing six-parameter model. They remain '
            'in this descriptive display. Black diamonds show equal-donor group means with '
            'individual 95% t confidence intervals. No additional hypothesis tests were performed.')
    (figures/'h1_model_covariates_legend.txt').write_text(legend+'\n')


if __name__=='__main__':main()
