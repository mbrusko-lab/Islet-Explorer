"""Display the measured H6, H7 and H8 quantities in their original units."""
import json
import os
from dataclasses import dataclass

os.environ.setdefault('MPLCONFIGDIR', '/tmp/panc-current-h678-mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from app_h6_h8_current_20261104 import OUT, DATA, STATES

COLORS = dict(zip(STATES, ['#4477AA', '#CC6633', '#228833']))

@dataclass(frozen=True)
class Measurement:
    name: str
    file: str
    identifier: str
    unit: str
    x: str
    y: str
    xlabel: str
    ylabel: str
    heading: str
    definition: str
    context: tuple

SPECIFICATIONS = (
    Measurement('h6', 'h6_model_cohort.csv', 'islet_id', 'endocrine objects',
                'excess_percentage_points', 'beta_density_mm2',
                'Excess β–α/δ adjacency (percentage points)', 'Core β-cell density (cells/mm²)',
                'Endocrine adjacency and β-cell density',
                'Excess adjacency is 100 times the observed fraction of all endocrine neighbor edges that connect Beta to Alpha or Delta, minus 100 times the mean fraction from 1,999 within-object label permutations. Neighbor edges connect endocrine centroids within 20 µm. The vertical axis is the number of Beta cells divided by measured core area. Eligible graphs contain at least ten endocrine cells, at least two Beta cells, at least two Alpha or Delta cells and informative permuted variability.',
                ('n_endocrine_nodes','n_edges','n_beta_core','core_area_um2','combined_observed','combined_null_mean')),
    Measurement('h7', 'h7_model_cohort.csv', 'islet_id', 'endocrine objects',
                'nerve_near_cd31_20um', 'beta_density_mm2',
                'Peri nerve area within 20 µm of capillaries (%)', 'Core β-cell density (cells/mm²)',
                'Nerve–capillary proximity and β-cell density',
                'The horizontal axis is the percentage of accepted Nerve annotation area in the 0–20 µm peri region that lies within 20 µm of accepted Capillary geometry. The denominator is tissue-supported peri Nerve area after excluding all endocrine outlines. Objects with zero peri Nerve area have undefined proximity and are outside the primary cohort. The vertical axis divides core Beta-cell count by measured core area. Zero-Beta objects are included.',
                ('n_beta_core','core_area_um2','peri_assessed_area_um2','nerve_area_um2','cd31_area_um2')),
    Measurement('h8', 'h8_primary_map_tiles.csv', 'tile_id', 'tissue tiles',
                'immune_cells_density_mm2', 'small_beta_cluster_observed_density_mm2',
                'Immune-cell density (cells/mm² of valid tissue)', 'Small β-containing cluster density\n(clusters/mm² of valid tissue)',
                'Immune-cell density and small β-containing clusters',
                'Each 200 µm tile contributes its accepted immune-cell count and small Beta-containing Cluster count, each divided by that tile’s measured valid tissue area. The target Cluster has two to nine named endocrine cells with at least one Beta cell. All positive-valid-area tiles enter, including tiles with zero cells or zero target Clusters.',
                ('immune_cells','small_beta_cluster_observed','valid_area_um2','tile_x','tile_y')),
)

def limits(values):
    low = float(values.min())
    high = float(values.max())
    pad = max(0.035 * (high - low), 1e-4)
    return low - pad, high + pad

def aggregate_donors(measurement, data):
    groups = data.groupby(['case_id','donor_status'], sort=False)
    result = groups.agg(n_observations=('x','size'), x=('x','mean'), y=('y','mean')).reset_index()
    if measurement.name == 'h8':
        counts = groups.agg(immune_cells=('immune_cells','sum'), target_clusters=('small_beta_cluster_observed','sum'),
                            valid_area_um2=('valid_area_um2','sum')).reset_index()
        result = result.merge(counts, on=['case_id','donor_status'], validate='one_to_one')
        result['x'] = 1e6 * result.immune_cells / result.valid_area_um2
        result['y'] = 1e6 * result.target_clusters / result.valid_area_um2
    return result

def zero_summary(data, measurement, level):
    rows=[]
    for state in STATES:
        z=data[data.donor_status.eq(state)]
        xzero=z.x.eq(0);yzero=z.y.eq(0)
        row={'level':level,'donor_status':state,'n':len(z),'x_zero':int(xzero.sum()),
             'y_zero':int(yzero.sum()),'both_zero':int((xzero&yzero).sum())}
        if measurement.name=='h7':
            full=np.isclose(z.x,100.,atol=1.e-8,rtol=0)
            row.update(x_full_proximity=int(full.sum()),full_proximity_and_y_zero=int((full&yzero).sum()))
        rows.append(row)
    return pd.DataFrame(rows)

def make_scatter(measurement, save):
    columns=['case_id','donor_status',measurement.identifier,measurement.x,measurement.y,*measurement.context]
    data=pd.read_csv(DATA/measurement.file,usecols=columns)
    data=data.loc[np.isfinite(data[measurement.x])&np.isfinite(data[measurement.y])].copy()
    data['x']=data[measurement.x]*(100 if measurement.name=='h7' else 1)
    data['y']=data[measurement.y]
    donors=aggregate_donors(measurement,data)
    zero=pd.concat([zero_summary(data,measurement,'individual'),zero_summary(donors,measurement,'donor')],ignore_index=True)
    stem=measurement.name+'_raw_scatter'
    files=[DATA/f'{stem}_observations.csv',DATA/f'{stem}_donors.csv',DATA/f'{stem}_overlap.csv']
    data.to_csv(files[0],index=False);donors.to_csv(files[1],index=False);zero.to_csv(files[2],index=False)
    fig,axes=plt.subplots(2,3,figsize=(12.2,7.4),sharex='row',sharey='row',layout='constrained')
    fig.suptitle(measurement.heading,fontsize=16)
    for row,frame in enumerate([data,donors]):
        for col,state in enumerate(STATES):
            sub=frame.loc[frame.donor_status.eq(state)];ax=axes[row,col]
            ax.scatter(sub.x,sub.y,s=12 if row==0 else 38,alpha=.25 if row==0 else .94,
                       color=COLORS[state],lw=0,rasterized=row==0)
            ax.set_xlim(*limits(frame.x));ax.set_ylim(*limits(frame.y));ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
            if row==0:ax.set_title(state,fontsize=12)
            else:ax.set_xlabel(measurement.xlabel,fontsize=10)
            if col==0:
                unit='Tissue tiles' if measurement.name=='h8' else 'Endocrine objects'
                ax.set_ylabel((unit if row==0 else 'Donors')+'\n'+measurement.ylabel,fontsize=10)
    summary_note=('Each lower-row point divides that donor’s total immune-cell and target Cluster counts by its summed valid tile area.' if measurement.name=='h8'
                  else 'Each lower-row point is the arithmetic mean of that donor’s plotted object values on each axis.')
    count_note=[]
    for state in STATES:
        z=zero[(zero.level=='individual')&zero.donor_status.eq(state)].iloc[0]
        nd=int(donors.donor_status.eq(state).sum())
        text=f'{state} has {z.n:,} {measurement.unit} from {nd} donors, with {z.x_zero:,} at x=0, {z.y_zero:,} at y=0 and {z.both_zero:,} at both zero.'
        if measurement.name=='h7':text+=f' At 100% proximity there are {int(z.x_full_proximity):,} objects, of which {int(z.full_proximity_and_y_zero):,} have zero Beta cells.'
        count_note.append(text)
    caption=(measurement.heading+'. The upper row shows one point per eligible '+('tissue tile' if measurement.name=='h8' else 'endocrine object')+'. '+measurement.definition+' '+summary_note+' Axes share limits across disease groups within each row. The donor row uses its own limits on both axes to show the observed donor range. Coordinates retain their measured values, so coincident points overlap. '+' '.join(count_note))
    if measurement.name=='h7':caption+=' The 100% counts allow 10⁻⁸ percentage points for polygon arithmetic roundoff.'
    caption+=' The companion CSVs give every coordinate and the overlap counts for both rows. These are descriptive measurements.'
    save(fig,stem,caption,files)

def matched_composition_size(save):
    source = pd.read_csv(DATA / 'h6_model_cohort.csv')
    variables = ['beta_fraction', 'delta_fraction', 'log_core_area']
    assignments = source[['case_id', 'donor_status', 'islet_id', 'combined_excess', 'beta_density_mm2', *variables]].copy()
    boundaries = []
    stratum_keys = []
    for column in variables:
        key = column + '_stratum'
        assignments[key], edges = pd.qcut(assignments[column], 3, labels=False, duplicates='drop', retbins=True)
        stratum_keys.append(key)
        for edge_number, value in enumerate(edges):
            boundaries.append({'measurement':column, 'edge_number':edge_number, 'edge_value':value,
                               'n_at_edge':int(assignments[column].eq(value).sum()), 'n_unique_intervals':len(edges)-1})
    assignments['positive_excess'] = assignments.combined_excess.gt(0)
    keys = ['case_id', 'donor_status', *stratum_keys]
    signed = assignments.groupby([*keys,'positive_excess']).agg(n_objects=('islet_id','size'),mean_density=('beta_density_mm2','mean')).reset_index()
    positive = signed.loc[signed.positive_excess, [*keys,'n_objects','mean_density']].rename(columns={'n_objects':'positive_objects','mean_density':'positive_excess'})
    nonpositive = signed.loc[~signed.positive_excess, [*keys,'n_objects','mean_density']].rename(columns={'n_objects':'nonpositive_objects','mean_density':'nonpositive_excess'})
    pairs = nonpositive.merge(positive, on=keys, how='inner', validate='one_to_one')
    pairs['paired_stratum_id'] = pairs[keys].astype(str).agg('|'.join,axis=1)
    assignments = assignments.merge(pairs[[*keys,'paired_stratum_id']], on=keys, how='left', validate='many_to_one')
    donors = pairs.groupby(['case_id','donor_status']).agg(paired_strata=('paired_stratum_id','size'),
              positive_objects=('positive_objects','sum'),nonpositive_objects=('nonpositive_objects','sum'),
              positive_excess=('positive_excess','mean'),nonpositive_excess=('nonpositive_excess','mean')).reset_index()
    stem='h6_matched_beta_density'
    files=[DATA/f'{stem}_strata.csv', DATA/f'{stem}_donors.csv', DATA/f'{stem}_assignments.csv', DATA/f'{stem}_boundaries.csv']
    for path,table in zip(files,[pairs,donors,assignments,pd.DataFrame(boundaries)]):table.to_csv(path,index=False)
    assert pairs.paired_stratum_id.is_unique and assignments.islet_id.is_unique
    assert int(pairs.positive_objects.sum()+pairs.nonpositive_objects.sum())==int(assignments.paired_stratum_id.notna().sum())
    fig,axes=plt.subplots(1,3,figsize=(10.7,4.6),sharey=True,layout='constrained')
    fig.suptitle('β-cell density within composition and size strata')
    detail=[]
    for state,ax in zip(STATES,axes):
        group=pairs[pairs.donor_status.eq(state)]
        for row in group.itertuples():
            ax.plot([0,1],[row.nonpositive_excess,row.positive_excess],'-o',lw=1.0,color=COLORS[state],alpha=.45,ms=3)
        ax.set_title(state);ax.set_xticks([0,1],['Nonpositive excess','Positive excess']);ax.set_xlim(-.18,1.18)
        detail.append(f'{state} contributes {len(group)} strata from {group.case_id.nunique()} donors, with {int(group.nonpositive_objects.sum())} nonpositive and {int(group.positive_objects.sum())} positive objects.')
    axes[0].set_ylabel('Mean core β-cell density (cells/mm²)')
    caption=('Each line connects mean core Beta-cell densities for two excess-adjacency groups within one donor and one composition/size stratum. '
             f'Tertiles were recomputed using all {len(assignments)} eligible endocrine objects, pooling disease states for the boundaries on Beta fraction, Delta fraction and log core area. '
             'The three interval assignments are crossed within donor. Equal values remain in the same interval, with interior boundaries included in the lower interval and the overall minimum included in the first. Duplicate cut values are dropped by the original quantile procedure. '
             f'The current data produced three intervals on each variable. Excess adjacency above zero is positive. Values at or below zero are nonpositive. Of {signed[keys].drop_duplicates().shape[0]} occupied donor/tertile combinations, {len(pairs)} contain both groups and contribute a line. '+ ' '.join(detail)+' The files include every eligible object, each cut value and tie count, each plotted stratum and the equal-stratum means within donor. This is a descriptive comparison.')
    save(fig,stem,caption,files)

def add_all(save):
    for measurement in SPECIFICATIONS:make_scatter(measurement,save)
    matched_composition_size(save)

if __name__=='__main__':
    import app_h6_h8_figures_current_20261104 as reporting
    manifest_path=OUT/'figure_manifest.json';current=json.loads(manifest_path.read_text())
    add_all(reporting.save)
    updates={r['stem']:r for r in reporting.manifest}
    current['figures']=[r for r in current['figures'] if r['stem'] not in updates]+list(updates.values())
    manifest_path.write_text(json.dumps(current,indent=2)+'\n')
