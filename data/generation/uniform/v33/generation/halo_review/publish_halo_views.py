"""Export active object, cell, phenotype and structure views behind a local scatter/drill-down."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
import numpy as np
import pandas as pd
import shapely
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

import roots
HERE=roots.OUTPUT/'v33_halo_review_20261203/scripts'
BASE=HERE.parents[1]/'v33_instanseg_restored_20261203'
V33=(roots.WORK_CHECKOUT / 'output/full_dataset_v33_consolidation_20261202')
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def uniform_signed_distance(geometry, points, assigned, classes):
    """Match the uniform app's closest-boundary distance and its recorded core-membership sign."""
    subset=geometry.loc[geometry.new_class.isin(classes)]
    if not len(subset):return np.full(len(points),np.nan)
    rings=shapely.get_parts(shapely.boundary(shapely.from_wkb(subset.core_wkb.to_numpy())))
    # Index short line segments so a large Islet perimeter does not force a scan of all its vertices per cell.
    coords,ring_index=shapely.get_coordinates(rings,return_index=True)
    shared=ring_index[1:]==ring_index[:-1]
    edges=shapely.linestrings(np.stack([coords[:-1][shared],coords[1:][shared]],axis=1))
    tree=shapely.STRtree(edges)
    result=shapely.distance(points,edges[tree.nearest(points)])*.3774
    result[assigned.isin(subset.index).to_numpy()]*=-1
    return result

def donor(args):
    stage,tag=args;sci=stage/'scientific';file=tag+'.parquet'
    m=pd.read_parquet(sci/'memberships'/file);inv=pd.read_parquet(sci/'inventory'/file)
    obj=pd.read_parquet(sci/'objects'/file);geo=pd.read_parquet(sci/'geometry'/file)
    context=pd.read_parquet(sci/'structure_context'/file)
    assert context.index.equals(inv.index)
    xy=pd.read_parquet(V33/'eligibility-and-margins/approved-input-join'/file,columns=['x_um','y_um'])
    cells=m.rename(columns={'endocrine_object_uuid':'object_id'}).copy()
    cells.insert(2,'object_name',cells.object_id.map(obj.new_name));cells.insert(3,'object_class',cells.object_id.map(obj.new_class))
    cells=cells.join(inv[['phenotype','disposition','Ki67_pos','qc_typing_eligible','qc_nucleus_eligible','native_parent_kind','display_region','display_name','assigned_core_uuid']],on='cell_uuid',validate='many_to_one')
    cells=cells.join(xy,on='cell_uuid',validate='many_to_one').join(context,on='cell_uuid',validate='many_to_one')
    assert np.isfinite(cells[['x_um','y_um']].to_numpy()).all() and cells.loc[cells.edge_adjusted_physical_eligible,'phenotype'].notna().all()
    assert not cells.duplicated(['cell_uuid','object_id']).any() and cells.object_name.notna().all()
    for reg in ['core','peri']:
        ct=cells.loc[cells.region.eq(reg)&cells.edge_adjusted_physical_eligible].groupby('object_id').size()
        assert ct.reindex(obj.index,fill_value=0).eq(obj['physical_'+reg].fillna(0)).all()
    for reg in ['core','peri']:
        endpoint=cells[cells.region.eq(reg)&cells.edge_adjusted_physical_eligible&cells.edge_adjusted_nucleus_eligible]
        groups=endpoint.groupby('object_id').Ki67_pos
        for col,data in [('callable_ki67',groups.count()),('positive_ki67',groups.sum())]:
            assert data.reindex(obj.index,fill_value=0).eq(obj[reg+'_'+col].fillna(0)).all()
    cells.to_parquet(sci/'drilldown'/file,compression='zstd',index=False)
    view=cells[['object_id','cell_uuid','region','phenotype','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible','Ki67_pos','x_um','y_um']]
    arr={}
    for uid,g in view.groupby('object_id',sort=False):
        typed=g.drop(columns='object_id').copy()
        for c in ['x_um','y_um']:typed[c]=typed[c].round(3)
        arr[uid]=typed.to_numpy(dtype=object,na_value=None).tolist()
    # Donor-scoped scripts can be opened offline from a local HTML page.
    with (sci/'views/drilldown_data'/f'{tag}.js').open('w') as stream:
        stream.write('window.haloDrill['+json.dumps(tag)+']=')
        json.dump(arr,stream,separators=(',',':'),allow_nan=False)
        stream.write(';\n')
    # Downstream donor-spatial tables include ordinary tissue cells as well as core/peri cells.
    tissue=inv[['phenotype','disposition','qc_typing_eligible','qc_nucleus_eligible','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible','Ki67_pos','assigned_core_uuid','display_parent','display_name','display_region']].join(xy,validate='one_to_one').join(context,validate='one_to_one')
    centroids=shapely.points(tissue[['x_um','y_um']].to_numpy()/.3774)
    tissue['signed_dist']=uniform_signed_distance(geo,centroids,inv.assigned_core_uuid,['Islet','EndocrineCluster'])
    tissue['signed_dist_islet']=uniform_signed_distance(geo,centroids,inv.assigned_core_uuid,['Islet'])
    tissue.to_parquet(sci/'spatial_cells'/file,compression='zstd')
    p=shapely.centroid(shapely.from_wkb(geo.core_wkb.to_numpy()));cal=json.loads((V33/'image-edge/fields'/f'{tag}.json').read_text());lookup=geo[['image','new_name','new_class','core_area_um2']].copy()
    lookup['centroid_x_um']=shapely.get_x(p)*cal['x_um_per_pixel'];lookup['centroid_y_um']=shapely.get_y(p)*cal['y_um_per_pixel']
    return lookup.reset_index(),len(cells)

def plot(axes,path):
    font=font_manager.findfont('Arial',fallback_to_default=False);assert Path(font).is_file()
    plt.rcParams.update({'font.family':'Arial','text.color':'black','axes.labelcolor':'black','axes.titlecolor':'black','xtick.color':'black','ytick.color':'black','font.size':10})
    fig,ax=plt.subplots(figsize=(7.4,4.8),layout='constrained')
    colors={'ND':'#446891','Aab':'#ba7927','T1D':'#7e4472'}
    for group,g in axes.groupby(axes.image.str.split('_').str[0],sort=False):
        ax.scatter(g.macrophage_core_pct,g.lymphatic_core_peri_area_pct,s=13,c=colors[group],alpha=.62,linewidths=0,label=group)
    ax.set(xlabel='Macrophages in the core (%)',ylabel='Lymphatic area in core + peri (%)',title='Core macrophages and lymphatic area')
    ax.set_xlim(-2,102);ax.set_ylim(-1.5, max(5,1.05*axes.lymphatic_core_peri_area_pct.max()));ax.set_xticks([0,20,40,60,80,100])
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='0.9',linewidth=.6);ax.set_axisbelow(True);ax.legend(loc='upper left',bbox_to_anchor=(1,1),title='Donor group',frameon=False)
    fig.savefig(path,dpi=175,facecolor='white');plt.close(fig)

def main():
    import time
    while (HERE.parent/'.hold-scientific-publication').exists():
        time.sleep(2)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage',required=True,type=Path);p.add_argument('--decisions',required=True,type=Path);p.add_argument('--workers',type=int,default=6);a=p.parse_args();sci=a.stage/'scientific'
    for folder in ['drilldown','spatial_cells','views/drilldown_data']:(sci/folder).mkdir(parents=True,exist_ok=True)
    tags=sorted(x.stem for x in (sci/'objects').glob('*.parquet'));assert len(tags)==20
    with ProcessPoolExecutor(a.workers) as pool:checked=list(pool.map(donor,[(a.stage,t) for t in tags]))
    objects=pd.read_parquet(sci/'features/core_peri_by_object.parquet')
    lookup=pd.concat([t for t,n in checked],ignore_index=True)
    lookup.to_parquet(sci/'views/spatial_lookup.parquet',compression='zstd',index=False)
    fields=['image','object_id','new_name','new_class','physical_core','physical_peri','core_known_endocrine','core_count__Macrophage_LGALS3+','core_count__Macrophage_LGALS3-']
    axes=objects[fields].copy().rename(columns={'new_name':'object_name','new_class':'object_class'})
    axes['macrophage_core_pct']=100*(axes['core_count__Macrophage_LGALS3+']+axes['core_count__Macrophage_LGALS3-'])/axes.physical_core.replace(0,np.nan)
    area=pd.read_parquet(sci/'features/structure_coverage.parquet');area=area[area.region.eq('core_plus_peri') & area.structure_mask.eq('pdpn')]
    area=area[['image','object_id','region_area_um2','structure_area_um2','structure_area_pct']].rename(columns={'structure_area_pct':'lymphatic_core_peri_area_pct'})
    axes=axes.merge(area,on=['image','object_id'],how='left',validate='one_to_one')
    traced=pd.read_csv(BASE/'scientific/features/reported_79_candidate_axes.csv')
    axes['previous_reported_point']=axes.object_id.isin(traced.object_id)
    axes.to_parquet(sci/'views/macrophage_lymphatic_axes.parquet',compression='zstd',index=False)
    reported=axes[axes.previous_reported_point].merge(traced[['image','object_id','v28_key','v28_macrophage_core_pct','v28_lymphatic_core_peri_area_pct']],on=['image','object_id'],validate='one_to_one')
    reported.to_csv(sci/'views/active_reported_points.csv',index=False)
    # The old restoration table is a dated audit. Construct a current subset with actual active memberships.
    restored=pd.read_parquet(BASE/'restored_cores.parquet',columns=['image','object_id'])
    r=objects.merge(restored,on=['image','object_id'],validate='one_to_one')
    r.to_csv(sci/'views/active_restored_objects.csv',index=False)
    plotted=axes.dropna(subset=['macrophage_core_pct','lymphatic_core_peri_area_pct']).copy()
    plotted.to_csv(sci/'views/plotted_points.csv',index=False)
    plot(plotted,sci/'views/macrophage_lymphatic_scatter.png')
    pts=plotted[['image','object_id','object_name','object_class','physical_core','core_known_endocrine','macrophage_core_pct','lymphatic_core_peri_area_pct','previous_reported_point']]
    html=(HERE/'halo_scatter_template.html').read_text().replace('__POINTS__',pts.to_json(orient='values',double_precision=11)).replace('__BOUNDARY_REVIEW__','{}').replace('__GATE_LINK__','')
    (sci/'views/macrophage_lymphatic_scatter.html').write_text(html)
    dead=pd.read_csv(a.decisions/'excluded_cells.csv');removed=pd.read_csv(a.decisions/'excluded_objects.csv')
    for tag in tags:
        cell_ids=set(dead.loc[dead.donor.eq(tag),'cell_uuid']); obj_ids=set(removed.loc[removed.donor.eq(tag),'object_uuid'])
        t=pd.read_parquet(sci/'spatial_cells'/f'{tag}.parquet');assert not set(t.index)&cell_ids
        assert not set(t.display_parent.dropna())&obj_ids and not set(t.assigned_core_uuid.dropna())&obj_ids
        m=pd.read_parquet(sci/'drilldown'/f'{tag}.parquet',columns=['cell_uuid','object_id','assigned_core_uuid'])
        assert not set(m.cell_uuid)&cell_ids and not set(m.object_id)&obj_ids and not set(m.assigned_core_uuid.dropna())&obj_ids
        raw=(sci/'views/drilldown_data'/f'{tag}.js').read_text()
        assert not any(key in raw for key in obj_ids|cell_ids)
    for table in [axes,reported,plotted,lookup,r]:assert not set(removed.object_uuid)&set(table.object_id)
    reported_plotted=plotted[plotted.previous_reported_point]
    result={'objects':len(axes),'plotted_objects':len(plotted),'all_plotted_exact_100':int(plotted.macrophage_core_pct.eq(100).sum()),
            'reported_objects_remaining':len(reported),'reported_measurable_points':len(reported_plotted),
            'reported_exact_100':int(reported_plotted.macrophage_core_pct.eq(100).sum()),'retained_restorations':len(r),'donor_drilldown_memberships':sum(n for t,n in checked),
            'denominator':'All edge-adjusted physically eligible core cells. Positive immune-graph and nuclear endpoint prerequisites remain endpoint specific. Unmeasured macrophage fractions and inapplicable Single peri areas are missing.',
            'signed_distances':'For every retained cell, signed_dist is its closest Islet or Cluster boundary and signed_dist_islet its closest Islet boundary at the uniform app’s archived 0.3774 µm/pixel scale. Each is negative for cells assigned to a core of the included type. The separate native QuPath measurement follows its original centroid and class convention.',
            'figure_and_downloads':'All plotted points have finite X and Y. The downloadable visible point table and local HTML drill-down read exclusively from the rebuilt candidate UUIDs.',
            'inputs':{'halo_decisions':{p.name:sha(p) for p in a.decisions.glob('*') if p.is_file()},'features':sha(sci/'features/core_peri_by_object.parquet'),'area':sha(sci/'features/structure_coverage.parquet')},
            'script_sha256':sha(Path(__file__)),'plot_template_sha256':sha(HERE/'halo_scatter_template.html')}
    (sci/'views/receipt.json').write_text(json.dumps(result,indent=2)+'\n');print(result['objects'],result['plotted_objects'],result['donor_drilldown_memberships'])
if __name__=='__main__':main()
