#!/usr/bin/env python3
"""Remove endpoint-irrelevant eligibility gates; preserve accepted measurements."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, gzip, hashlib, json, os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MPLCONFIGDIR','/tmp/islet_nov_mpl')
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape
from scipy import stats
import matplotlib.pyplot as plt
import revised_h2_h4_20261106 as R
import residual_h2_h4_20261106 as D
from h1_features_20261022 import geometry, PIXEL_UM
from residual_influence_common_20261106 import planned_bh

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/hypotheses_filter_corrected_20261106/h2_h4'
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
RUN=ROOT/'output/app_hypotheses_20261104'
OLD=ROOT/'output/revised_hypotheses_20261106/h2_h4'
OLDRES=ROOT/'output/residual_influence_20261106/h2_h4'
GEOM=RUN/'h1_h4/geometry'
SOURCES=[]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    SOURCES.append({'path':str(p),'sha256':sha(p)})
    d=pd.read_parquet(p)
    if 'case_id' in d:d['case_id']=d.case_id.astype(str)
    return d

def initialize():
    for f in ['data','statistics','audit','figures']:(OUT/f).mkdir(parents=True,exist_ok=True)
    decisions=[
      dict(hypothesis='H2',filter='Core geometry and complete 20 µm support',decision='retain with calibrated area tolerance',reason='Core outcome, peri covariate and boundary measurement require this local acquisition support.'),
      dict(hypothesis='H2',filter='100 µm completeness, ≥1000 µm² field area and finite field density',decision='remove',reason='The approved current regression does not use the 20–100 µm field.'),
      dict(hypothesis='H2',filter='At least one core/peri immune cell',decision='retain',reason='Original H2 primary explicitly concerns immune-exposed objects. Zero-exposure objects are enumerated separately; no-exposure status is not an undefined localization fraction recoded to zero.'),
      dict(hypothesis='H3',filter='20/100 µm completeness, field area/density and nearby immune presence',decision='remove from paired-compartment analysis',reason='Both paired compartments are inside the accepted core. Zero immune counts are valid density measurements.'),
      dict(hypothesis='H3',filter='Core eligibility, measured crossing and positive near/reference area',decision='retain',reason='The paired contrast requires both defined observed compartments. No crossing or zero-area compartment cannot supply this contrast.'),
      dict(hypothesis='H3 lymphatic',filter='Core eligibility and complete20 µm support',decision='retain with calibrated area tolerance',reason='Peri immune density and local vessel-area fraction require observed peri support. No immune-presence gate.'),
      dict(hypothesis='H4',filter='100 µm completeness',decision='remove',reason='All source counts and immune controls use core+20 µm; the response uses core.'),
      dict(hypothesis='H4',filter='Core eligibility, complete20 µm support and positive source pool',decision='retain with calibrated area tolerance',reason='The source-share denominator must be positive; accepted binary calls and source identities are unchanged.'),
      dict(hypothesis='All',filter='β-cell presence, app embedding/pseudotime membership',decision='do not impose',reason='These models include β-absent objects and all eligible physical objects. App state is available context, not an eligibility requirement.'),
    ]
    spec={'specified_at':datetime.now(timezone.utc).isoformat(),'decisions':decisions,
      'source_selection_code':'scripts/research/app_h1_h4_inputs_20261104.py:38–91; remaining_h2_h4_20261105_lymphatic.py:12',
      'original_hypothesis_plan':'docs/T1D_research_hypotheses_20261022.md, H2–H4; subsequent common-unit/paired-compartment and binary-source amendments retained',
      'calibrated_tolerance':'Missing requested expanded acquisition area ≤ one native image pixel area (.3774²=.14243076 µm²), uniformly per donor and physical class. Existing core flags and geometry are unchanged.',
      'model_and_methods':'Exactly revised common-unit models and residual-review Welch/ordinary, Kruskal-Wallis/Mann-Whitney/exact signed-rank, HC3 and influence diagnostics; no outcome-based selection.',
      'H2':'Core immune cells/mm² ~ boundary coverage percent + ln(1+peri immune cells/mm²); primary±2 µm, companions±5 µm and log response.',
      'H3':'Primary10 µm donor sum-count/sum-area near-minus-reference paired density; 5/20 µm companions. Lymphatic alternative retains ordinary peri density ~ log1p distance + peri vessel area percent.',
      'H4':'β cells/mm² ~ macrophage share of LGALS3+ sources percent + log1p positive pool density + log1p nearby immune density; primary ECAD-or-panCK epithelial source, CK19/all-exocrine companions.',
      'families':'Same distinct hypothesis/family/kind/method planned slots spanning both physical classes; primary2 omnibus,6 pairwise,6 within-disease. Measurement, width/source, lymphatic and varying-response sensitivities separate.',
      'source_recovery':'Join existing all-object coverage/regions/memberships and binary states. Only missing lymphatic distances/union areas are computed from unchanged accepted geometry.',
      'constant_response':'Retain algebraic zero coefficient in population; no fabricated SE/CI/p. Varying-response-only sensitivity separate.',
      'if_then':'No biological interpretation or conditional-branch assignment.', 'Prism_exports':0}
    p=OUT/'analysis_specification_before_fit.json'
    if not p.exists():p.write_text(json.dumps(spec,indent=2)+'\n')
    pd.DataFrame(decisions).to_csv(OUT/'audit/filter_decisions.csv',index=False)

def recover_inputs():
    d=read(RUN/'shared/objects.parquet')
    edges=pd.concat([read(p) for p in sorted((RUN/'shared/edge/objects').glob('*.parquet'))],ignore_index=True)
    edges['islet_id']=edges.case_id+'_'+edges.object_name
    edges=edges.set_index('islet_id').loc[d.islet_id].reset_index()
    assert np.array_equal(edges.core_complete,d.core_complete)
    area=PIXEL_UM**2
    for width in [20,100,250]:
        missing=edges[f'neighborhood_requested_area_{width}_um2']-edges[f'neighborhood_observed_area_{width}_um2']
        d[f'missing_expanded_area_{width}_um2']=missing.to_numpy()
        d[f'complete_{width}_pixel_tolerance']=missing.to_numpy()<=area
        assert (d[f'complete_{width}_pixel_tolerance']|~d[f'neighborhood_complete_{width}']).all()
    shared=read(ROOT/'output/hypotheses_filter_corrected_20261106/shared/objects.parquet').set_index('islet_id').loc[d.islet_id]
    for width in [20,100,250]:
        assert np.array_equal(d[f'complete_{width}_pixel_tolerance'],shared[f'neighborhood_complete_{width}_corrected'])
    d.to_parquet(OUT/'data/all_object_eligibility.parquet',index=False)
    cells=pd.concat([read(p) for p in sorted((RUN/'shared/edge/cells').glob('*.parquet'))],ignore_index=True)[['case_id','object_id','edge_analysis_eligible']]
    coverage=pd.concat([read(p) for p in sorted(GEOM.glob('*_coverage.parquet'))],ignore_index=True).drop(columns='core_perimeter_um')
    local=d.core_complete & d.complete_20_pixel_tolerance & d.core_area_um2.gt(0) & d.peri_area_um2.gt(0)
    h2=d[local&d.n_immune_nearby.gt(0)].merge(coverage,on=['case_id','islet_id'],validate='one_to_one')
    h2=h2[np.isfinite(h2.coliv_coverage_2um)].copy()
    h2['core_density']=h2.n_immune_core*1e6/h2.core_area_um2
    h2['peri_density_log']=np.log1p(h2.n_immune_peri*1e6/h2.peri_area_um2)
    h2['log_density']=np.log1p(h2.core_density)
    zero=d[local&d.n_immune_nearby.eq(0)].merge(coverage,on=['case_id','islet_id'],validate='one_to_one')
    zero.to_parquet(OUT/'data/h2_zero_exposure_objects.parquet',index=False)
    regions=pd.concat([read(p) for p in sorted(GEOM.glob('*_regions.parquet'))],ignore_index=True)
    full_edges=read(ROOT/'output/hypotheses_filter_corrected_20261106/shared/edge_support.parquet')
    extra=full_edges[full_edges.core_complete&full_edges.object_class.isin(R.CLASSES)&~full_edges.islet_id.isin(d.islet_id)]
    extra_check=regions[regions.islet_id.isin(extra.islet_id)].copy()
    assert len(extra_check)==3*len(extra)==15 and extra_check.status.eq('no_crossing').all()
    extra_check.to_csv(OUT/'audit/h3_core_only_objects_outside_paired_table.csv',index=False)
    mem=pd.concat([read(p) for p in sorted(GEOM.glob('*_memberships.parquet'))],ignore_index=True)
    mem=mem.merge(cells,on=['case_id','object_id'],validate='many_to_one',how='left');assert mem.edge_analysis_eligible.notna().all()
    ev=mem[mem.edge_analysis_eligible].groupby(['islet_id','width_um','compartment']).size().unstack(fill_value=0).reset_index().rename(columns={'near':'n_near','reference':'n_reference'})
    h3=regions[regions.status.eq('measured')&regions.near_area_um2.gt(0)&regions.reference_area_um2.gt(0)].merge(d[d.core_complete],on=['case_id','islet_id'],validate='many_to_one').merge(ev,on=['islet_id','width_um'],how='left',validate='one_to_one')
    h3[['n_near','n_reference']]=h3[['n_near','n_reference']].fillna(0).astype(int)
    assert (h3.n_near+h3.n_reference<=h3.n_immune_core).all()
    for k in ['near','reference']:h3[k+'_density_mm2']=h3['n_'+k]*1e6/h3[k+'_area_um2']
    h3['difference_density_mm2']=h3.near_density_mm2-h3.reference_density_mm2
    binary=read(RUN/'h1_h4/data/binary_source_memberships.parquet').merge(cells,on=['case_id','object_id'],validate='many_to_one',how='left')
    assert binary.edge_analysis_eligible.notna().all();binary=binary[binary.edge_analysis_eligible].copy()
    binary['macrophage']=binary.phenotype.str.contains('Macrophage',regex=False)
    binary['endocrine']=binary.phenotype.isin(['Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative'])
    counts=binary.groupby(['islet_id','cell_region']).size().unstack(fill_value=0)
    check=d[local].set_index('islet_id').join(counts).fillna({'core':0,'peri':0})
    assert np.array_equal(check.n_cells_core,check.core) and np.array_equal(check.n_cells_peri,check.peri)
    all_h4=[]
    for variant,ep in {'primary':binary.ECAD_pos.eq(1)|binary.panCK_pos.eq(1),'CK19':binary.CK19_pos.eq(1),'all_exocrine':pd.Series(True,index=binary.index)}.items():
        b=binary.copy();b['epithelial']=b.phenotype.eq('Exocrine')&ep
        for k in ['macrophage','epithelial','endocrine']:b[k+'_positive']=b[k]&b.LGALS3_pos.eq(1)
        count=b.groupby('islet_id')[['macrophage','epithelial','endocrine','macrophage_positive','epithelial_positive','endocrine_positive']].sum().add_prefix('n_').reset_index()
        a=d[local].merge(count,on='islet_id',how='left',validate='one_to_one');a[count.columns[1:]]=a[count.columns[1:]].fillna(0).astype(int)
        a['positive_pool']=a.n_macrophage_positive+a.n_epithelial_positive
        a['myeloid_fraction']=a.n_macrophage_positive/a.positive_pool.replace(0,np.nan)
        for num,den in [('n_macrophage','myeloid_density_mm2'),('n_epithelial','epithelial_density_mm2'),('positive_pool','positive_pool_density_mm2'),('n_immune_nearby','immune_density_mm2')]:a[den]=a[num]*1e6/(a.core_area_um2+a.peri_area_um2)
        a['variant']=variant;all_h4.append(a)
    all_h4=pd.concat(all_h4,ignore_index=True);all_h4.to_parquet(OUT/'data/h4_complete_object_counts.parquet',index=False)
    h4=all_h4[all_h4.positive_pool.gt(0)].copy()
    oldlymph=read(ROOT/'output/remaining_hypotheses_20261105/h2_h4/data/h3_lymphatic_objects.parquet')
    new=d[local&~d.islet_id.isin(oldlymph.islet_id)].copy();lrows=[]
    for case,a in new.groupby('case_id'):
        cores,expanded,tissue,repairs,path=geometry(APP,int(case));SOURCES.append({'path':str(path),'sha256':sha(path)})
        raw=json.loads(gzip.decompress(path.read_bytes()))['features'];polys={'Lymphatic':[],'Capillary':[]}
        for f in raw:
            cl=f['properties'].get('classification',{}).get('name')
            if cl in polys:polys[cl].append(shapely.transform(shapely.make_valid(shape(f['geometry'])),lambda p:p*PIXEL_UM))
        trees={k:shapely.STRtree(v)for k,v in polys.items()}
        for r in a.itertuples():
            core=cores[r.object_name][1];peri=expanded[r.object_name].difference(core)
            assert np.isclose(peri.area,r.peri_area_um2,rtol=1e-9,atol=1e-6)
            j=trees['Lymphatic'].nearest(core.boundary)if polys['Lymphatic']else None
            dist=core.boundary.distance(polys['Lymphatic'][j])if j is not None else np.nan
            inds=trees['Capillary'].query(peri,predicate='intersects');area=shapely.union_all([polys['Capillary'][i].intersection(peri)for i in inds]).area if len(inds)else 0
            lrows.append(dict(islet_id=r.islet_id,lymphatic_boundary_distance_um=dist,peri_capillary_area_fraction=area/peri.area,peri_capillary_area_um2=area,log_lymphatic_distance=np.log1p(dist)))
    fields=['islet_id','lymphatic_boundary_distance_um','peri_capillary_area_fraction','peri_capillary_area_um2','log_lymphatic_distance']
    lm=pd.concat([oldlymph[fields],pd.DataFrame(lrows)],ignore_index=True)
    lymph=d[local].merge(lm,on='islet_id',validate='one_to_one');lymph=lymph[np.isfinite(lymph[fields[1:]+['immune_density_peri_mm2']]).all(axis=1)]
    audits=[];countrows=[];added=[]
    for h,newobj,oldpath,key in [('H2',h2,RUN/'h1_h4/data/h2_analysis_objects.parquet',['islet_id']),('H3',h3,RUN/'h1_h4/data/h3_analysis_objects.parquet',['islet_id','width_um']),('H4',h4,RUN/'h1_h4/data/h4_analysis_objects.parquet',['islet_id','variant']),('H3 lymphatic',lymph,ROOT/'output/remaining_hypotheses_20261105/h2_h4/data/h3_lymphatic_objects.parquet',['islet_id'])]:
        old=read(oldpath);oldkeys=pd.MultiIndex.from_frame(old[key]);newkeys=pd.MultiIndex.from_frame(newobj[key]);assert oldkeys.isin(newkeys).all()
        cols=[c for c in old if c in newobj and pd.api.types.is_numeric_dtype(old[c]) and not c.startswith('log_')]
        before=old.set_index(key).sort_index();after=newobj.set_index(key).loc[before.index]
        for c in cols:
            if c in key:continue
            assert np.allclose(before[c],after[c],equal_nan=True,rtol=1e-12,atol=1e-9),(h,c)
        audits.append({'hypothesis':h,'prior_rows':len(old),'corrected_rows':len(newobj),'prior_rows_retained':True,'shared_numeric_columns_equal':len(cols)})
        extra=newobj.loc[~newkeys.isin(oldkeys)].copy();extra['hypothesis']=h;added.append(extra)
        for version,a in [('Previous',old),('Corrected',newobj)]:
            extra_group=['width_um']if h=='H3'else['variant']if h=='H4'else[]
            c=a.groupby(['case_id','donor_status','object_class']+extra_group).size().rename('n_objects').reset_index();c['hypothesis']=h;c['version']=version;countrows.append(c)
    for h,a in [('h2',h2),('h3',h3),('h4',h4)]:a.to_parquet(OUT/f'data/{h}_analysis_objects.parquet',index=False)
    lymph.to_parquet(OUT/'data/h3_lymphatic_objects.parquet',index=False)
    pd.concat(added,ignore_index=True).to_parquet(OUT/'data/newly_included_objects.parquet',index=False)
    pd.concat(countrows,ignore_index=True).to_csv(OUT/'statistics/cohort_counts_before_after.csv',index=False)
    (OUT/'audit/input_validation.json').write_text(json.dumps({'status':'passed','comparisons':audits,'sources':SOURCES,'zero_exposure_H2_rows':len(zero),'new_lymphatic_measurements':len(lrows)},indent=2)+'\n')
    print(json.dumps(audits,indent=2),flush=True)

def configure():
    R.OUT=OUT;R.SRC=OUT/'data';R.PREV=OUT
    D.OUT=OUT;D.PREV=OUT;D.SOURCE=OUT/'data';D.LYMPH=OUT/'data/h3_lymphatic_objects.parquet'

def recover_nonpaired_local_measurements():
    """Recover five zero-peri-cell objects without treating empty counts as missing."""
    audit=OUT/'audit/nonpaired_recovery_specification_before_refit.json'
    if not audit.exists():audit.write_text(json.dumps({'specified_at':datetime.now(timezone.utc).isoformat(),'scope':'Five accepted core clusters outside paired table; original all-source geometry and accepted cell labels','H2':'Zero immune exposure; include in separate zero-exposure inventory only','H3':'Existing no_crossing at every width; exclude paired contrast for its actual required compartment definition','H3_lymphatic':'Positive peri area and zero peri immune count are valid; recover nearest lymphatic distance and include','H4':'No accepted macrophage or Exocrine cell in core or peri; source pool necessarily zero independent of marker positivity, so exclude source-share model','model_changes':'None; repeat existing models after this measurement recovery'},indent=2)+'\n')
    base=pd.read_parquet(OUT/'data/all_object_eligibility.parquet');base['case_id']=base.case_id.astype(str)
    paired=read(RUN/'shared/objects.parquet')
    edges=read(ROOT/'output/hypotheses_filter_corrected_20261106/shared/edge_support.parquet')
    missing=edges[edges.core_complete&edges.object_class.isin(R.CLASSES)&~edges.islet_id.isin(paired.islet_id)]
    assert len(missing)==5
    full=pd.read_csv(RUN/'h6_h8/data/h8_full_object_census.csv',dtype={'case_id':str}).set_index('islet_id')
    new=[];members=[];local_checks=[];sourcefiles=[{'path':str(p),'sha256':sha(p)}for p in [RUN/'h6_h8/data/h8_full_object_census.csv',APP/'uniform_release.json']]
    for case,a in missing.groupby('case_id'):
        cores,expanded,tissue,repairs,path=geometry(APP,int(case));sourcefiles.append({'path':str(path),'sha256':sha(path)})
        cpath=APP/'cell_types'/f'{case}.parquet';fpath=RUN/'shared/edge/cells'/f'{case}.parquet'
        cells=read(cpath);flags=read(fpath);cells=cells[flags.set_index('object_id').loc[cells.object_id,'edge_analysis_eligible'].to_numpy(bool)]
        pts=shapely.points(cells[['x_um','y_um']].to_numpy());tree=shapely.STRtree(pts)
        immune=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']
        raw=json.loads(gzip.decompress(path.read_bytes()))['features'];polys={'Lymphatic':[],'Capillary':[]}
        for f in raw:
            cl=f['properties'].get('classification',{}).get('name')
            if cl in polys:polys[cl].append(shapely.transform(shapely.make_valid(shape(f['geometry'])),lambda p:p*PIXEL_UM))
        trees={k:shapely.STRtree(v)for k,v in polys.items()}
        for r in a.itertuples():
            core=cores[r.object_name][1];peri=expanded[r.object_name].difference(core)
            ci=cells[cells.cell_region.eq('core')&cells.islet_name.eq(r.object_name)]
            pi=tree.query(peri,predicate='covers');pi=pi[~cells.iloc[pi].cell_region.eq('core').to_numpy()];pc=cells.iloc[pi]
            assert len(pc)==0 and not ci.phenotype.isin(immune).any() and peri.area>0
            assert not ci.phenotype.str.contains('Macrophage',regex=False).any()and not ci.phenotype.eq('Exocrine').any()
            assert len(ci)==full.at[r.islet_id,'measured_cells']
            for cell in ci.itertuples():members.append({'case_id':case,'islet_id':r.islet_id,'object_id':cell.object_id,'cell_region':'core','phenotype':cell.phenotype,'H4_primary_source_identity':False})
            row={c:np.nan for c in base.columns};row.update({k:getattr(r,k)for k in ['case_id','islet_id','object_name','object_class','core_complete','neighborhood_complete_20','neighborhood_complete_100','neighborhood_complete_250','distance_to_image_edge_um','exclusion_reason']})
            row.update(donor_status=full.at[r.islet_id,'donor_status'],core_area_um2=core.area,peri_area_um2=peri.area,core_perimeter_um=core.length,core_distance_to_tissue_edge_um=core.distance(tissue.boundary),centroid_x_um=core.centroid.x,centroid_y_um=core.centroid.y,tissue_area_mm2=tissue.area/1e6,total_cells_core=len(ci),total_cells_peri=0,n_cells_core=len(ci),n_cells_peri=0,n_immune_core=0,n_immune_peri=0,n_immune_nearby=0,immune_localization_fraction=np.nan,immune_density_core_mm2=0.,immune_density_peri_mm2=0.,n_endocrine_core=int(ci.phenotype.isin(['Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative']).sum()),in_composition_embedding=False,eligible_plotted=False)
            for key,label in {'beta':'Beta cell','alpha':'Alpha cell','delta':'Delta cell','chga_hormone_negative':'CHGA+ hormone-negative'}.items():
                n=int(ci.phenotype.eq(label).sum());row['n_'+key+'_core']=n;row[key+'_density_mm2']=n*1e6/core.area;row[key+'_endocrine_fraction']=n/row['n_endocrine_core']if row['n_endocrine_core']else np.nan
            row['beta_presence']=int(row['n_beta_core']>0);row['n_core_CHGAplus_hormone-negative']=row['n_chga_hormone_negative_core']
            for width in [20,100,250]:row[f'complete_{width}_pixel_tolerance']=getattr(r,f'neighborhood_complete_{width}_corrected');row[f'missing_expanded_area_{width}_um2']=getattr(r,f'missing_{width}um_area_um2')
            j=trees['Lymphatic'].nearest(core.boundary)if polys['Lymphatic']else None
            dist=core.boundary.distance(polys['Lymphatic'][j])if j is not None else np.nan
            inds=trees['Capillary'].query(peri,predicate='intersects');area=shapely.union_all([polys['Capillary'][i].intersection(peri)for i in inds]).area if len(inds)else 0
            row.update(lymphatic_boundary_distance_um=dist,peri_capillary_area_fraction=area/peri.area,peri_capillary_area_um2=area,log_lymphatic_distance=np.log1p(dist));new.append(row)
            local_checks.append({'islet_id':r.islet_id,'core_area_um2':core.area,'peri_area_um2':peri.area,'n_core':len(ci),'n_peri':len(pc),'n_immune_core':0,'n_immune_peri':0,'n_beta_core':row['n_beta_core'],'H4_positive_source_pool':0,'lymphatic_boundary_distance_um':dist,'peri_capillary_area_um2':area})
    new=pd.DataFrame(new);assert np.isfinite(new.lymphatic_boundary_distance_um).all()
    base=base[~base.islet_id.isin(new.islet_id)];pd.concat([base,new[base.columns]],ignore_index=True).to_parquet(OUT/'data/all_object_eligibility.parquet',index=False)
    lm=pd.read_parquet(OUT/'data/h3_lymphatic_objects.parquet');lm=lm[~lm.islet_id.isin(new.islet_id)];lm=pd.concat([lm,new[lm.columns]],ignore_index=True);assert len(lm)==4621;lm.to_parquet(OUT/'data/h3_lymphatic_objects.parquet',index=False)
    z=pd.read_parquet(OUT/'data/h2_zero_exposure_objects.parquet');z=z[~z.islet_id.isin(new.islet_id)]
    coverage=pd.concat([read(p)for p in GEOM.glob('*_coverage.parquet')],ignore_index=True).drop(columns='core_perimeter_um')
    nz=new.drop(columns=['lymphatic_boundary_distance_um','peri_capillary_area_fraction','peri_capillary_area_um2','log_lymphatic_distance']).merge(coverage,on=['case_id','islet_id'],validate='one_to_one');pd.concat([z,nz[z.columns]],ignore_index=True).to_parquet(OUT/'data/h2_zero_exposure_objects.parquet',index=False)
    counts=pd.read_csv(OUT/'statistics/cohort_counts_before_after.csv',dtype={'case_id':str});counts=counts[~(counts.hypothesis.eq('H3 lymphatic')&counts.version.eq('Corrected'))];c=lm.groupby(['case_id','donor_status','object_class']).size().rename('n_objects').reset_index();c['hypothesis']='H3 lymphatic';c['version']='Corrected';pd.concat([counts,c],ignore_index=True).to_csv(OUT/'statistics/cohort_counts_before_after.csv',index=False)
    pd.DataFrame(members).to_csv(OUT/'audit/nonpaired_accepted_core_cell_identities.csv',index=False);pd.DataFrame(local_checks).to_csv(OUT/'audit/nonpaired_local_measurements_audit.csv',index=False)
    new.to_parquet(OUT/'data/recovered_nonpaired_local_objects.parquet',index=False)
    (OUT/'audit/nonpaired_recovery_validation.json').write_text(json.dumps({'status':'passed','restored_lymphatic_rows':5,'H2_primary_rows_added':0,'H3_paired_rows_added':0,'H4_source_share_rows_added':0,'accepted_core_cells_verified':len(members),'all_five_have_zero_peri_cells_and_positive_peri_area':True,'source_files':sourcefiles+SOURCES},indent=2)+'\n')
    iv=json.loads((OUT/'audit/input_validation.json').read_text());iv['nonpaired_local_recovery']={'rows':5,'H3_lymphatic_final_rows':len(lm),'accepted_geometric_local_inventory':4853}
    for rec in iv['comparisons']:
        if rec['hypothesis']=='H3 lymphatic':rec['corrected_rows']=len(lm)
    (OUT/'audit/input_validation.json').write_text(json.dumps(iv,indent=2)+'\n')
    print('FIVE NONPAIRED CLUSTERS RECOVERED; lymphatic rows',len(lm),flush=True)

def preserve_measurement_family_slots(tests):
    # Removing the unused field display must not reduce the previously declared
    # H2 measurement multiplicity family: two reserved field endpoints remain.
    for scope in ['disease_omnibus','disease_pair']:
        idx=tests.index[tests.hypothesis.eq('H2')&tests.family.eq('measurements')&tests.scope.eq(scope)]
        slots=8 if scope=='disease_omnibus'else 24
        tests.loc[idx,'p_adjusted']=planned_bh(tests.loc[idx,'p_value'],slots)
        tests.loc[idx,'planned_family_tests']=slots
        tests.loc[idx,'adjustment_family']=f'H2: measurements; {scope}; both physical classes; {slots} original planned tests; unused outer-field slots retained'
    return tests

def additional_audits():
    d=pd.read_parquet(OUT/'data/all_object_eligibility.parquet');rows=[]
    local=d.core_complete&d.complete_20_pixel_tolerance&d.core_area_um2.gt(0)&d.peri_area_um2.gt(0)
    for h in ['h2','h3','h4']:
        a=pd.read_parquet(OUT/f'data/{h}_analysis_objects.parquet')
        primary=a[a.width_um.eq(10)]if h=='h3'else a[a.variant.eq('primary')]if h=='h4'else a
        old=pd.read_parquet(RUN/f'h1_h4/data/{h}_analysis_objects.parquet')
        old=old[old.width_um.eq(10)]if h=='h3'else old[old.variant.eq('primary')]if h=='h4'else old
        q=d[['case_id','islet_id','object_class','donor_status','core_complete','complete_20_pixel_tolerance','neighborhood_complete_100','n_immune_nearby','field20_100_area_um2']].copy()
        q['hypothesis']=h.upper();q['previous_primary_included']=q.islet_id.isin(old.islet_id);q['corrected_primary_included']=q.islet_id.isin(primary.islet_id)
        q['added']=q.corrected_primary_included&~q.previous_primary_included
        q['old_100_support_failed']=~q.neighborhood_complete_100
        q['old_field_area_failed']=q.field20_100_area_um2.lt(1000)
        q['zero_nearby_immune']=q.n_immune_nearby.eq(0)
        rows.append(q)
    pd.concat(rows,ignore_index=True).to_csv(OUT/'audit/every_object_primary_eligibility.csv',index=False)
    obs=pd.read_parquet(OUT/'data/observation_diagnostics.parquet');checks=[]
    for meta,a,names,X,y,x,response in D.designs():
        q=obs[obs.fit_id.eq(meta['fit_id'])]
        choices=[('maximum leverage',int(q.loc[q.leverage.idxmax(),'row_number']))]
        if q.cooks_distance.notna().any():choices.append(('maximum Cook distance',int(q.loc[q.cooks_distance.idxmax(),'row_number'])))
        for reason,i in choices:
            r=a.iloc[i]
            if meta['hypothesis']=='H2':
                width=2 if meta['variant']=='primary'or meta['variant'].startswith('band2')else 5
                yy=1e6*r.n_immune_core/r.core_area_um2;yy=np.log1p(yy)if response=='log_density'else yy
                xx=100*r[f'coliv_area_{width}um_um2']/r[f'nonvascular_band_area_{width}um_um2']
            elif meta['hypothesis']=='H4':yy=1e6*r.n_beta_core/r.core_area_um2;xx=100*r.n_macrophage_positive/r.positive_pool
            else:yy=1e6*r.n_immune_peri/r.peri_area_um2;xx=np.log1p(r.lymphatic_boundary_distance_um)
            matches=bool(np.isclose(yy,y[i],rtol=1e-10,atol=1e-8)and np.isclose(xx,r[x],rtol=1e-10,atol=1e-8));assert matches
            checks.append({**meta,'selection_reason':reason,'islet_id':r.islet_id,'response':yy,'exposure':xx,'core_immune':r.n_immune_core,'peri_immune':r.n_immune_peri,'beta_count':r.n_beta_core,'source_arithmetic_matches':matches})
    pd.DataFrame(checks).to_csv(OUT/'audit/influential_object_source_checks.csv',index=False)
    deletion=pd.read_csv(OUT/'statistics/donor_deletion_comparisons.csv');deletion['method_family']=np.where(deletion.test.isin(['Kruskal-Wallis','Mann-Whitney U','Wilcoxon signed-rank']),'rank','ordinary')
    deletion['p_adjusted']=np.nan;deletion['planned_family_tests']=0
    values=pd.read_csv(OUT/'statistics/donor_values.csv');values=values[values.endpoint.isin(['slope','difference'])]
    for (h,fam,kind,method,case),idx in deletion.groupby(['hypothesis','family','kind','method_family','omitted_case_id']).groups.items():
        nends=len(values[values.hypothesis.eq(h)&values.family.eq(fam)][['variant','object_class','endpoint']].drop_duplicates());slots=nends*(1 if kind=='omnibus'else 3)
        deletion.loc[idx,'p_adjusted']=planned_bh(deletion.loc[idx,'p_value'],slots);deletion.loc[idx,'planned_family_tests']=slots
    deletion.to_csv(OUT/'statistics/donor_deletion_comparisons.csv',index=False)
    (OUT/'audit/additional_validation.json').write_text(json.dumps({'status':'passed','influential_source_checks':len(checks),'all_source_arithmetic_matches':True,'donor_omission_tests':len(deletion),'donor_omission_BH_uses_unchanged_slots':True},indent=2)+'\n')

def fit_models():
    configure()
    # The surrounding field is no longer a required or shared H2 measurement.
    original=R.measurement
    def measured(d,h,cls,column,*a,**kw):
        if h=='H2' and column=='immune_density_field20_100_mm2':return
        return original(d,h,cls,column,*a,**kw)
    R.measurement=measured
    R.prepare()
    values=pd.DataFrame(R.VALUES);tests,means=R.calculate_tests(values);tests=preserve_measurement_family_slots(tests);comp=pd.concat(R.COMPARTMENTS,ignore_index=True)
    coeff=pd.DataFrame(R.COEFS);coeff['informative_response_variation']=~coeff.response_constant
    for c in ['SE','lower','upper']:coeff.loc[coeff.response_constant,c]=np.nan
    coeff.to_csv(OUT/'statistics/donor_coefficients.csv',index=False)
    values.to_csv(OUT/'statistics/donor_values.csv',index=False)
    tests.to_csv(OUT/'statistics/tests.csv',index=False);means.to_csv(OUT/'statistics/group_means.csv',index=False)
    comp.to_csv(OUT/'data/h3_donor_compartments.csv',index=False)
    pd.DataFrame(R.OMITTED).to_csv(OUT/'audit/unestimated_donors.csv',index=False)
    print('COMMON-UNIT COEFFICIENTS READY',len(coeff),flush=True)
    # Same approved diagnostics and ordinary/rank comparisons as the previous report.
    summary,ranktests=D.diagnostics(coeff,values,extended=True,donor_deletion=True)
    summary.to_csv(OUT/'statistics/regression_diagnostics.csv',index=False)
    coeff=coeff.merge(summary[['hypothesis','variant','object_class','case_id','p_value','HC3_SE','HC3_lower','HC3_upper','HC3_p']],on=['hypothesis','variant','object_class','case_id'],validate='one_to_one')
    coeff.to_csv(OUT/'statistics/donor_coefficients.csv',index=False)
    a=pd.read_csv(OLDRES/'statistics/donor_comparisons.csv');b=ranktests
    key=['hypothesis','variant','object_class','endpoint','family','population','test','comparison','kind','method_family']
    joined=a.merge(b,on=key,how='outer',suffixes=('_previous','_corrected'),validate='one_to_one')
    joined['adjusted_005_crossing']=joined.p_adjusted_previous.lt(.05)!=joined.p_adjusted_corrected.lt(.05)
    joined.to_csv(OUT/'statistics/comparisons_before_after.csv',index=False)
    previous_measurements=pd.read_csv(OLD/'statistics/tests.csv')
    measurement_families=['measurements','lymphatic_measurements']
    previous_measurements=previous_measurements[previous_measurements.family.isin(measurement_families)]
    current_measurements=tests[tests.family.isin(measurement_families)]
    measurement_keys=['hypothesis','variant','object_class','endpoint','endpoint_label','family','units','scope','test','comparison']
    mm=previous_measurements.merge(current_measurements,on=measurement_keys,how='outer',suffixes=('_previous','_corrected'),indicator=True,validate='one_to_one')
    excluded=mm[mm._merge.eq('left_only')].copy()
    assert len(excluded)==8 and excluded.hypothesis.eq('H2').all() and excluded.endpoint.eq('immune_density_field20_100_mm2').all()
    excluded['exclusion_reason']='Unused outer-field display removed; its two original endpoint slots remain reserved in the H2 measurement BH family.'
    excluded.to_csv(OUT/'audit/removed_measurement_endpoints.csv',index=False)
    mm=mm[~mm._merge.eq('left_only')].copy();mm['adjusted_005_crossing']=mm.p_adjusted_previous.lt(.05)!=mm.p_adjusted_corrected.lt(.05)
    mm.to_csv(OUT/'statistics/measurement_tests_before_after.csv',index=False)
    oldval=pd.read_csv(OLD/'statistics/donor_values.csv',dtype={'case_id':str})
    oldval.merge(values,on=['hypothesis','variant','object_class','endpoint','case_id','donor_status'],how='outer',suffixes=('_previous','_corrected'),validate='one_to_one').to_csv(OUT/'statistics/donor_values_before_after.csv',index=False)
    ranktests[ranktests.variant.eq('primary')&ranktests.object_class.eq('Islet')&ranktests.kind.eq('omnibus')&ranktests.population.eq('All fitted donors')].to_csv(OUT/'primary_comparisons.csv',index=False)
    validation={'status':'passed','donor_coefficients':len(coeff),'maximum_independent_coefficient_difference':max(R.MODEL_CHECKS),'all_previous_source_files_unchanged':all(sha(s['path'])==s['sha256']for s in json.loads((OUT/'audit/input_validation.json').read_text())['sources']),'constant_response_fits':int(coeff.response_constant.sum()),'no_valid_observation_dropped_by_diagnostic':True,'Prism_exports':0,'biological_interpretation':False}
    (OUT/'audit/model_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    additional_audits()
    print(json.dumps(validation,indent=2),flush=True)

def load_results():
    configure();R.VAL=pd.read_csv(OUT/'statistics/donor_values.csv',dtype={'case_id':str});R.TESTS=pd.read_csv(OUT/'statistics/tests.csv');R.MEANS=pd.read_csv(OUT/'statistics/group_means.csv');R.COMP=pd.read_csv(OUT/'data/h3_donor_compartments.csv',dtype={'case_id':str})
    return pd.read_csv(OUT/'statistics/donor_comparisons.csv'),pd.read_csv(OUT/'statistics/regression_diagnostics.csv',dtype={'case_id':str})

def make_figures():
    ranktests,summary=load_results();manifest=[]
    R.COMMON=('Each point is one donor; black marks show means and individual 95% t confidence intervals. Physical islets and endocrine clusters are analyzed separately. Donors have equal weight. All valid observations remain included. Welch ANOVA and pairwise Welch t-tests compare disease groups; separate one-sample tests compare mean associations or paired differences with zero. Stars mark BH-adjusted Welch disease-pair p<.05 (*), <.01 (**), <.001 (***). Primary omnibus, pairwise and within-disease families have2,6 and6 slots spanning both classes. Measurement and sensitivity families remain separate. ')
    methods={
      'H2':'Core immune density is regressed within donor on nonvascular ColIV boundary coverage (%) and ln(1+peri immune density). The primary band is±2 µm. Eligibility retains accepted cores,20 µm support within one source-pixel area, finite required measurements and at least one core/peri immune cell. The unused100 µm and field-area/density gates are removed. Zero-exposure objects are separately enumerated. ',
      'H3':'Near and reference compartments are inside the accepted core. Counts and compartment areas are summed within donor before division. The primary inner-boundary width is10 µm;5 and20 µm are retained companions. Both compartments require positive area and a measured crossing. Unused peri/100 µm/field/immune-exposure gates are removed; zero immune counts remain valid. ',
      'H4':'LGALS3-positive macrophage source share is positive macrophages divided by positive macrophages plus qualifying positive epithelial cells. Primary epithelial cells are accepted Exocrine positive for ECAD or panCK. Counts cover core+20 µm. Within-donor β-density regression adjusts for log1p positive-pool density and log1p nearby immune density. Core,20 µm support and a positive source pool remain required; the unused100 µm gate is removed. Accepted binary marker states and phenotypes are unchanged. '}
    for cls in R.CLASSES:
        slug=cls.lower();label=R.CLABEL[cls].lower()
        R.make_panel_figure('H2',cls,f'h2_{slug}_primary','Boundary coverage and immune localization — '+label,[('coverage_percent','primary','ColIV boundary coverage','Boundary coverage (%)'),('immune_density_core_mm2','primary','Core immune cells','Immune cells/mm² core'),('immune_density_peri_mm2','primary','Peri immune cells','Immune cells/mm² peri'),('slope','primary','Coverage–immune association','Core immune cells/mm²\nper percentage point coverage')],methods['H2'],ncols=2)
        R.make_panel_figure('H2',cls,f'h2_{slug}_sensitivities','Boundary association across existing definitions — '+label,[('slope','band5_core_density','Coverage band±5 µm','Core immune cells/mm²\nper percentage point coverage'),('slope','band2_log_density','Log density, band±2 µm','ln(1+core immune cells/mm²)\nper percentage point coverage'),('slope','band5_log_density','Log density, band±5 µm','ln(1+core immune cells/mm²)\nper percentage point coverage')],methods['H2'])
        c=R.COMP[R.COMP.object_class.eq(cls)&R.COMP.width_um.eq(10)]
        fig,axes=plt.subplots(1,4,figsize=(17.5,4.8),layout='constrained')
        for j,g in enumerate(R.GROUPS):
            for r in c[c.donor_status.eq(g)].itertuples():axes[j].plot([0,1],[r.near_density_mm2,r.reference_density_mm2],'o-',color=R.COLORS[g],lw=.9,alpha=.8,ms=4)
            axes[j].set(xticks=[0,1],xticklabels=['Vessel-near','Reference'],ylabel='Immune cells/mm²',title=g)
            t=R.pick(R.TESTS,'H3',cls,'difference');q=t[t.scope.eq('within_disease')&t.group_1.eq(g)]
            if len(q)and R.stars(q.iloc[0].p_adjusted):axes[j].text(.5,.96,R.stars(q.iloc[0].p_adjusted),transform=axes[j].transAxes,ha='center',va='top')
        R.panel(axes[3],'H3',cls,'difference','Disease comparison','Vessel-near − reference\nimmune cells/mm²')
        for i,ax in enumerate(axes):ax.text(-.15,1.06,chr(65+i),transform=ax.transAxes,fontweight='bold',fontsize=13)
        R.save(fig,'H3',cls,f'h3_{slug}_primary','Vessel-associated immune localization — '+label,R.COMMON+methods['H3']+'Lines pair the two compartments in each donor. Stars inA–C are paired-t within-disease tests. '+R.statistics_legend('H3',cls,[('difference','primary','Paired difference')]))
        R.make_panel_figure('H3',cls,f'h3_{slug}_widths','Vessel localization across existing widths — '+label,[('difference','width5','5-µm compartments','Vessel-near − reference\nimmune cells/mm²'),('difference','width20','20-µm compartments','Vessel-near − reference\nimmune cells/mm²')],methods['H3'],ncols=2)
        R.make_panel_figure('H3',cls,f'h3_{slug}_lymphatic','Lymphatic distance and peri immune cells — '+label,[('lymphatic_boundary_distance_um','lymphatic_distance','Lymphatic proximity','Boundary-to-lymphatic distance (µm)'),('vessel_area_percent','lymphatic_distance','Local vessel abundance','Vessel area (% of peri area)'),('immune_density_peri_mm2','lymphatic_distance','Peri immune cells','Immune cells/mm² peri'),('slope','lymphatic_distance','Distance–immune association','Peri immune cells/mm²\nper ln(1+distance in µm)')],'Accepted core+20 µm cohort including zero immune counts. Peri immune density is regressed on log1p nearest accepted lymphatic-boundary distance and peri capillary union area percent. Only the uniform one-pixel area tolerance changes this cohort. ',ncols=2)
        R.make_panel_figure('H4',cls,f'h4_{slug}_primary','LGALS3-positive sources and β-cell association — '+label,[('macrophage_share_percent','primary','LGALS3+ source allocation','Macrophage share of positive\nsource cells (%)'),('positive_pool_density_mm2','primary','Positive-source abundance','LGALS3+ source cells/mm²\ncore + peri tissue'),('immune_density_mm2','primary','Nearby immune cells','Immune cells/mm²\ncore + peri tissue'),('n_macrophage_positive','primary','Positive macrophages','Mean LGALS3+ macrophages\nper object neighborhood'),('n_epithelial_positive','primary','Positive epithelial cells','Mean LGALS3+ epithelial cells\nper object neighborhood'),('slope','primary','Source–β-cell association','β cells/mm² core per percentage\npoint macrophage source share')],methods['H4'])
        R.make_panel_figure('H4',cls,f'h4_{slug}_sources','LGALS3 association across existing source definitions — '+label,[('slope','CK19','CK19 epithelial source','β cells/mm² core per percentage\npoint macrophage source share'),('slope','all_exocrine','All-Exocrine epithelial source','β cells/mm² core per percentage\npoint macrophage source share')],methods['H4'],ncols=2)
    manifest.extend(R.MANIFEST)
    # Compact primary rank comparison and exact T1D before/after donor values.
    oldvalues=pd.read_csv(OLD/'statistics/donor_values.csv',dtype={'case_id':str})
    for h in ['H2','H3','H4']:
        fig,axes=plt.subplots(2,2,figsize=(12,9),layout='constrained');legend=methods[h]
        legend+='Top row: corrected donor coefficients/differences, means and95% t intervals. Stars use BH-adjusted Mann-Whitney pairwise comparisons with the same six planned slots. Rank and ordinary results are reported separately. Bottom row: each T1D donor before and after the filter correction; points are estimates, not confidence intervals. '
        for j,cls in enumerate(R.CLASSES):
            d=R.VAL[R.VAL.hypothesis.eq(h)&R.VAL.variant.eq('primary')&R.VAL.object_class.eq(cls)&R.VAL.endpoint.isin(['slope','difference'])]
            t=ranktests[ranktests.hypothesis.eq(h)&ranktests.variant.eq('primary')&ranktests.object_class.eq(cls)&ranktests.population.eq('All fitted donors')]
            zeros=summary.loc[summary.hypothesis.eq(h)&summary.variant.eq('primary')&summary.object_class.eq(cls)&summary.response_constant,'case_id'].tolist()
            D.donor_panel(axes[0,j],d,R.CLABEL[cls],D.YLABELS[h],t,zeros)
            old=oldvalues[oldvalues.hypothesis.eq(h)&oldvalues.variant.eq('primary')&oldvalues.object_class.eq(cls)&oldvalues.endpoint.isin(['slope','difference'])&oldvalues.donor_status.eq('T1D')].set_index('case_id')
            new=d[d.donor_status.eq('T1D')].set_index('case_id');ids=sorted(set(old.index)|set(new.index));x=np.arange(len(ids))
            for pos,case in enumerate(ids):
                if case in old.index and case in new.index:axes[1,j].plot([pos-.12,pos+.12],[old.at[case,'value'],new.at[case,'value']],c='#999',lw=.8)
            axes[1,j].scatter(x-.12,old.reindex(ids).value,facecolors='white',edgecolors='#3778a8',label='Previous',s=42,zorder=3)
            axes[1,j].scatter(x+.12,new.reindex(ids).value,c='#34854f',label='Corrected',s=34,zorder=3)
            axes[1,j].axhline(0,c='#888',ls='--',lw=.8);axes[1,j].set(xticks=x,xticklabels=ids,title='T1D · '+R.CLABEL[cls].lower(),xlabel='Donor',ylabel=D.YLABELS[h]);axes[1,j].legend(frameon=False)
            legend+=R.CLABEL[cls]+': '+D.short_stats(t)
            for case in ids:legend+=f" Donor{case}: previous {old.at[case,'value']:.6g}, corrected {new.at[case,'value']:.6g}."
        D.save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_rank_and_t1d_before_after',D.TITLES[h],legend,'ordinary/rank comparisons and T1D before/after')
    # Reassess uncertainty in each corrected T1D primary regression, without selecting/removing observations.
    for h in ['H2','H4']:
        fig,axes=plt.subplots(1,2,figsize=(12.5,4.8),layout='constrained');legend=methods[h]+'Each point is a T1D donor regression coefficient. Ordinary and HC3 intervals use the same estimate and residual-df t reference. Constant responses have no inferential interval; no valid observation is deleted. '
        for ax,cls in zip(axes,R.CLASSES):
            s=summary[summary.hypothesis.eq(h)&summary.variant.eq('primary')&summary.object_class.eq(cls)&summary.donor_status.eq('T1D')&summary.HC3_SE.notna()].sort_values('case_id');x=np.arange(len(s))
            ax.errorbar(x-.08,s.estimate,yerr=[s.estimate-s.lower,s.upper-s.estimate],fmt='o',capsize=3,c='#3778a8',label='Ordinary',ms=4)
            ax.errorbar(x+.08,s.estimate,yerr=[s.estimate-s.HC3_lower,s.HC3_upper-s.estimate],fmt='o',capsize=3,c='#c26736',label='HC3',ms=4)
            ax.axhline(0,c='#888',ls='--',lw=.8);ax.set(xticks=x,xticklabels=s.case_id,xlabel='Donor',ylabel=D.YLABELS[h],title=R.CLABEL[cls]);ax.legend(frameon=False)
            for r in s.itertuples():legend+=f'{cls} donor{r.case_id}: n={r.n}, residual df={r.residual_df}, coefficient={r.estimate:.6g}, ordinary95%CI[{r.lower:.6g},{r.upper:.6g}], raw p={r.p_value:.6g}; HC3 95%CI[{r.HC3_lower:.6g},{r.HC3_upper:.6g}], raw p={r.HC3_p:.6g}. '
        D.save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_t1d_intervals',D.TITLES[h]+' · T1D coefficient intervals',legend,'corrected ordinary and HC3 intervals')
    obs=pd.read_parquet(OUT/'data/observation_diagnostics.parquet')
    for h in ['H2','H4']:
        fig,axes=plt.subplots(3,2,figsize=(11.5,11.2),layout='constrained')
        legend=methods[h]+'For each physical class, this diagnostic shows the T1D primary fit with largest maximum Cook distance, using the same diagnostic display rule as the preceding report. Rows show residual versus fitted density, normal Q-Q residual plot, and Cook distance by original within-fit object order. The horizontal Cook reference4/n is a screening guide; no observation is deleted. '
        for j,cls in enumerate(R.CLASSES):
            s=summary[summary.hypothesis.eq(h)&summary.variant.eq('primary')&summary.object_class.eq(cls)&summary.donor_status.eq('T1D')].sort_values('max_cooks_distance',ascending=False).iloc[0]
            q=obs[obs.fit_id.eq(s.fit_id)]
            axes[0,j].scatter(q.fitted,q.residual,s=22,c=R.COLORS['T1D'],alpha=.75);axes[0,j].axhline(0,c='#888',ls='--',lw=.8);axes[0,j].set(title=f'{R.CLABEL[cls]} · donor {s.case_id}',xlabel='Fitted density (cells/mm²)',ylabel='Residual (cells/mm²)')
            (theory,ordered),(slope,intercept,corr)=stats.probplot(q.residual,dist='norm');axes[1,j].scatter(theory,ordered,c=R.COLORS['T1D'],s=20);axes[1,j].plot(theory,intercept+slope*theory,c='#555',lw=1);axes[1,j].set(xlabel='Theoretical normal quantile',ylabel='Ordered residual (cells/mm²)')
            axes[2,j].scatter(q.row_number,q.cooks_distance,s=23,c=R.COLORS['T1D']);axes[2,j].axhline(4/len(q),c='#888',ls='--',lw=.8);axes[2,j].set(xlabel='Object row in fitted cohort',ylabel='Cook distance')
            largest=q.sort_values('cooks_distance',ascending=False).iloc[0];legend+=f'{R.CLABEL[cls]} donor {s.case_id}: n={s.n}, residual df={s.residual_df}, maximum Cook distance={s.max_cooks_distance:.6g}, maximum leverage={s.max_leverage:.6g}; largest-Cook object {largest.islet_id}, observed={largest.observed:.6g}, fitted={largest.fitted:.6g}. '
        D.save_plot(fig,manifest,h,'Separate physical classes',h.lower()+'_t1d_diagnostics',D.TITLES[h]+' · T1D fit diagnostics',legend,'corrected residual and influence diagnostics')
    # Keep manuscript captions readable without changing their numeric content.
    replacements={'have2,6 and6':'have 2, 6 and 6','families have2':'families have 2','primary±2':'primary ±2','band is±2':'band is ±2','support20':'support 20','core+20':'core + 20','unused100':'unused 100','width is10':'width is 10',';5 and20':'; 5 and 20','inA–C':'in A–C','core+20':'core + 20','reference4/n':'reference 4/n','and95%':'and 95%','ordinary95%CI':'ordinary 95% CI','95%CI[':'95% CI [','donor6550':'donor 6550'}
    for f in manifest:
        legend=f['legend']
        for before,after in replacements.items():legend=legend.replace(before,after)
        import re
        legend=re.sub(r'\b(Donor|donor)(\d)',r'\1 \2',legend)
        legend+=' Disease groups contain 7 ND, 7 Aab+ and 6 T1D donors. '
        if f['hypothesis']=='H2':legend+='The H2 measurement family retains its original 8 omnibus and 24 pairwise slots, including the two unused outer-field endpoints.'
        if f['object_class']=='EndocrineCluster':legend=legend.replace('Only the uniform one-pixel area tolerance changes this cohort.','The uniform one-pixel area tolerance and recovery of five measurable peri regions containing zero cells correct the previous cohort selection.')
        if Path(f['path']).stem=='h4_rank_and_t1d_before_after':legend+=' The previous donor 6563 coefficients were algebraic zeros from constant-zero responses; no confidence interval is assigned to those previous coefficients. The corrected cohorts include the restored nonzero β-cell observations.'
        f['legend']=legend
        path=Path(f.get('legend_path',str(Path(f['path']).with_name(Path(f['path']).stem+'_legend.txt'))));path.write_text(legend+'\n');f['legend_path']=str(path)
    (OUT/'figure_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    assert all(v['all_points_and_intervals_visible']for v in R.PLOT_CHECKS)
    (OUT/'audit/plot_validation.json').write_text(json.dumps(R.PLOT_CHECKS,indent=2)+'\n')
    methodtext=json.dumps(json.loads((OUT/'analysis_specification_before_fit.json').read_text()),indent=2)+'\n'
    if (OUT/'audit/nonpaired_recovery_specification_before_refit.json').exists():methodtext+='\n'+(OUT/'audit/nonpaired_recovery_specification_before_refit.json').read_text()
    (OUT/'methods.txt').write_text(methodtext)
    print('FIGURES READY',len(manifest),flush=True)

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--phase',choices=['inputs','nonpaired','fit','figures','audit','all'],default='all');args=cli.parse_args();initialize()
    if args.phase in ['inputs','all']:recover_inputs()
    if args.phase in ['nonpaired','all']:recover_nonpaired_local_measurements()
    if args.phase in ['fit','all']:fit_models()
    if args.phase in ['figures','all']:make_figures()
    if args.phase=='audit':configure();additional_audits()
