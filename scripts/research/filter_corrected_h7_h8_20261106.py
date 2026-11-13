#!/usr/bin/env python3
"""Audit H7/H8 filters and repeat only analyses with changed membership."""
from pathlib import Path
import os,json,hashlib
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MPLCONFIGDIR','/tmp/filter_h7_h8_mpl')
import numpy as np
import pandas as pd
from scipy import stats
import shapely
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import residual_h6_h8_20261106 as diag
import revised_h6_h8_20261106 as oldcode

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'output/hypotheses_filter_corrected_20261106'
OUT=RUN/'h7_h8'
SRC=ROOT/'output/app_hypotheses_20261104/h6_h8/data'
SH=ROOT/'output/app_hypotheses_20261104/shared'
OLD=ROOT/'output/revised_hypotheses_20261106/h6_h8'
OLD_DIAG=ROOT/'output/residual_influence_20261106/h6_h8'
GROUPS=['ND','Aab+','T1D'];CLASSES=['Islet','EndocrineCluster']
COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
LABELS={'Islet':'Islets','EndocrineCluster':'Endocrine clusters'}
VARIANTS={'primary':('image_nerve_near_cd31_20um',True),'geometry20':('nerve_near_cd31_20um',False),'geometry10':('nerve_near_cd31_10um',False),'geometry5':('nerve_near_cd31_5um',False),'gap43':('image_gap43_nerve_near_cd31_20um',True)}
VARLABEL={'primary':'Image B3TUBB: 20 µm','geometry20':'Accepted geometry: 20 µm','geometry10':'Accepted geometry: 10 µm','geometry5':'Accepted geometry: 5 µm','gap43':'GAP43-supported: 20 µm'}
HASHES={};MANIFEST=[]

def path(p):
    p=Path(p)
    with p.open('rb') as f:HASHES[str(p)]=hashlib.file_digest(f,'sha256').hexdigest()
    return p

def read(p):
    p=path(p);return pd.read_parquet(p) if p.suffix=='.parquet' else pd.read_csv(p)

def prepare():
    for f in ['data','statistics','audit','figures','carried_forward/h8']:(OUT/f).mkdir(parents=True,exist_ok=True)
    decisions=dict(
      scope='H7/H8 filter audit and affected analyses; H6 corrected outputs remain unchanged.',
      H7={'correct':'Permit at most one calibrated coordinate-pixel area missing from the required20µm neighborhood, uniformly across all groups/classes.',
        'retain':['core completeness','defined measured nerve proximity and control values','varying exposure, full-rank regression design and positive residual df'],
        'not_required_or_used':['100µm or250µm support','beta positivity','pseudotime or embedding membership'],
        'image_definitions_retained':'Saved per-image B3TUBB Otsu thresholds,2µm² component floor, exclusion of endocrine outlines, tissue-supported peri mask, accepted vessel geometry. Missing nerve area makes proximity undefined, not zero.',
        'models':'Primary centered donor OLS: ln(1+beta density) ~ proximity percent + nerve area percent + vessel area percent + ln(1+nearby immune density). Retain all5definitions.',
        'constant_response_sensitivity':'Do not automatically carry forward omission of donor6563; reassess the original constant-response criterion in the corrected cohort. Complete-population models remain primary.'},
      H8={'decision':'Retain existing measured-field definition; no20/100/250µm neighborhood filter is used.',
        'retain':['complete object cores','valid tissue denominator=tissue intersect5µm image inset minus incomplete-object outlines','matched numerator/denominator membership','fixed endpoint definitions','all valid-area tiles including zero target counts','fixed donor-median field categories and tie rule'],
        'audit_before_carry_forward':'Reconcile all10080object IDs/core flags, valid geometry/centroid membership, field areas, counts across grids, and all420paired summaries. Carry tests and plots unchanged if exact.',
        'why_5um_is_retained':'This is the original common tissue sampling footprint used for field cells, target counts and area denominators. It is not an inherited unused neighborhood flag. All complete accepted objects must be shown to remain represented.'},
      statistics='Retain ordinary and rank comparisons, all existing BH family sizes, HC3, residual/Cook/leverage and all donor/object-omission diagnostics. No p-dependent method or exclusion choice.',
      no_pipeline_rebuild=True,no_Prism_exports=True,no_source_changes=True)
    f=OUT/'filter_decisions_before_fit.json'
    if not f.exists():f.write_text(json.dumps(decisions,indent=2,ensure_ascii=False)+'\n')

def h7_cohort():
    a=read(SRC/'h7_geometry_objects.parquet');s=read(RUN/'shared/edge_support.parquet')
    a['in_previous_shared_base']=True
    census=read(SRC/'h8_full_object_census.parquet')
    absent=census[census.object_class.isin(CLASSES)&~census.islet_id.isin(a.islet_id)]
    local=read(RUN/'h2_h4/audit/nonpaired_local_measurements_audit.csv').set_index('islet_id')
    unpaired=[]
    for case,q in absent.groupby('case_id',sort=True):
        nv=read(SRC/'by_donor'/f'{int(case)}_neurovascular.parquet').set_index('islet_id')
        im=read(SRC/'by_donor'/f'{int(case)}_historical_image.parquet').set_index('islet_id')
        edge=s.set_index('islet_id')
        for r in q.itertuples():
            z={k:getattr(r,k) for k in ['islet_id','case_id','object_name','object_class','donor_status','core_area_um2','core_perimeter_um','centroid_x_um','centroid_y_um']}
            z.update(n_beta_core=r.n_beta,n_endocrine_core=r.n_endocrine,n_cells_core=r.measured_cells,
              beta_density_mm2=1e6*r.n_beta/r.core_area_um2,log1p_beta_density=np.log1p(1e6*r.n_beta/r.core_area_um2),
              eligible=False,in_previous_shared_base=False)
            loc=local.loc[r.islet_id];assert np.isclose(loc.core_area_um2,r.core_area_um2) and loc.n_beta_core==r.n_beta
            z.update(peri_area_um2=loc.peri_area_um2,n_immune_core=int(loc.n_immune_core),n_immune_peri=int(loc.n_immune_peri),
              n_immune_nearby=int(loc.n_immune_core+loc.n_immune_peri),n_cells_peri=int(loc.n_peri))
            z['log_nearby_immune_density']=np.log1p(1e6*z['n_immune_nearby']/(z['core_area_um2']+z['peri_area_um2']))
            for f in ['core_complete','neighborhood_complete_20','neighborhood_complete_100','neighborhood_complete_250','exclusion_reason']:z[f]=edge.at[r.islet_id,f]
            z.update(nv.loc[r.islet_id].drop(labels=['case_id']).to_dict())
            z.update({'image_'+k:v for k,v in im.loc[r.islet_id].drop(labels=['case_id','donor_status']).to_dict().items()})
            assert z['image_nerve_area_um2']==z['nerve_area_um2']==0 and z['image_cd31_area_um2']==z['cd31_area_um2']==0
            unpaired.append(z)
    assert len(unpaired)==5
    pd.DataFrame(unpaired).to_csv(OUT/'audit/h7_unpaired_saved_measurements.csv',index=False)
    a=pd.concat([a,pd.DataFrame(unpaired)],ignore_index=True)
    extra=['neighborhood_complete_20_corrected','missing_20um_area_um2','missing_20um_area_percent','pixel_area_um2']
    d=a.merge(s[['islet_id',*extra]],on='islet_id',validate='1:1');assert len(d)==len(a)==4853
    d['case_id']=d.case_id.astype(int)
    d['eligible_previous']=d.eligible;d['eligible_corrected']=d.core_complete&d.neighborhood_complete_20_corrected
    d['newly_included']=d.eligible_corrected&~d.eligible_previous
    assert (~d.eligible_previous|d.eligible_corrected).all()
    membership=[]
    for name,(x,image) in VARIANTS.items():
        controls=[('image_'if image else '')+c for c in ['nerve_area_fraction','cd31_area_fraction']]+['log_nearby_immune_density']
        required=['log1p_beta_density',x,*controls]
        finite=np.isfinite(d[required]).all(axis=1)
        q=d[['islet_id','case_id','donor_status','object_class','core_complete','neighborhood_complete_20','neighborhood_complete_20_corrected','eligible_previous','eligible_corrected','newly_included','n_beta_core',x]].copy()
        q['endpoint']=name;q['model_inputs_finite']=finite
        q['included_previous']=d.eligible_previous&finite;q['included_corrected']=d.eligible_corrected&finite
        q['first_exclusion']=np.select([~d.core_complete,~d.neighborhood_complete_20_corrected,d[x].isna(),~finite],['incomplete_core','incomplete20um_support','undefined_nerve_proximity','other_model_input_nonfinite'],default='included')
        membership.append(q)
    membership=pd.concat(membership,ignore_index=True);membership.to_csv(OUT/'audit/h7_object_membership_all_variants.csv',index=False)
    counts=membership.groupby(['object_class','endpoint','case_id','donor_status']).agg(previous=('included_previous','sum'),corrected=('included_corrected','sum')).reset_index()
    counts['change']=counts.corrected-counts.previous;counts.to_csv(OUT/'data/h7_donor_membership_before_after.csv',index=False)
    d[d.newly_included&d.in_previous_shared_base].to_csv(OUT/'audit/h7_newly_supported_objects.csv',index=False)
    d[d.newly_included].to_csv(OUT/'audit/h7_newly_included_objects.csv',index=False)
    d.to_csv(OUT/'audit/h7_candidate_objects.csv',index=False)
    q=d[d.eligible_corrected].reset_index(drop=True)
    fractions={v[0] for v in VARIANTS.values()}|{'image_nerve_area_fraction','image_cd31_area_fraction','nerve_area_fraction','cd31_area_fraction'}
    for c in fractions:q[c+'_percent']=100*q[c]
    q.to_csv(OUT/'data/h7_objects.csv',index=False)
    return q,dict(H7_previous_eligible=int(d.eligible_previous.sum()),H7_corrected_eligible=len(q),H7_newly_supported=int((d.newly_included&d.in_previous_shared_base).sum()),H7_additional_unpaired_abundance_objects=len(unpaired),H7_newly_included_total=int(d.newly_included.sum()),H7_no_previous_objects_lost=True)

def h8_audit():
    c=read(SRC/'h8_full_object_census.parquet');t=read(SRC/'h8_all_tissue_tiles.parquet')
    edge=read(RUN/'shared/edge_support.parquet');assert c.islet_id.is_unique and edge.islet_id.is_unique
    q=c.merge(edge[['islet_id','core_complete']],on='islet_id',validate='1:1',suffixes=('_saved','_current'),how='outer',indicator=True)
    assert len(q)==10080 and q._merge.eq('both').all() and q.core_complete_saved.eq(q.core_complete_current).all()
    assert c.density_eligible.eq(c.core_complete).all()
    cluster=c.object_class.eq('EndocrineCluster');small=c.n_endocrine.between(2,9);beta=c.n_beta.gt(0)
    expected={'small_beta_cluster_observed':cluster&small&beta,
      'small_beta_cluster_lower':cluster&c.n_endocrine.ge(2)&(c.n_endocrine+c.unknown_cells).le(9)&beta,
      'small_beta_cluster_upper':cluster&c.n_endocrine.le(9)&(c.n_endocrine+c.unknown_cells).ge(2)&(beta|c.unknown_cells.gt(0)),
      'small_beta_cluster_wholecells':cluster&c.source_cells.between(2,9)&beta,
      'small_beta_cluster_area':cluster&c.core_area_um2.lt(1000)&beta,
      'small_beta_islet':c.object_class.eq('Islet')&small&beta,
      'large_beta_islet':c.object_class.eq('Islet')&c.n_endocrine.ge(10)&beta,
      'beta_single':c.object_class.eq('EndocrineSingle')&beta}
    for name,mask in expected.items():assert c[name].eq(mask).all()
    geom_rows=[];tile_rows=[]
    for case,a in c.groupby('case_id',sort=True):
        case=int(case);g=read(SRC/'by_donor'/f'{case}_geometry.parquet')
        g=g.merge(a[['islet_id','core_complete','density_eligible']],on='islet_id',validate='1:1');assert len(g)==len(a)
        md=json.loads(path(SH/'edge/audits'/f'{case}.json').read_text());px=md['pixel_um']
        tissue=shapely.from_wkb(path(SRC/'by_donor'/f'{case}_tissue.wkb').read_bytes())
        outlines=shapely.from_wkb(g.geometry_wkb.to_numpy());acq=shapely.box(0,0,md['image_width']*px,md['image_height']*px)
        bad=shapely.union_all(outlines[~g.core_complete.to_numpy()])
        valid=tissue.intersection(acq.buffer(-5)).difference(bad)
        centers=shapely.points(g.centroid_x_um,g.centroid_y_um)
        reconstructed=g.core_complete.to_numpy()&shapely.covers(valid,centers)
        assert np.array_equal(reconstructed,g.density_eligible)
        no_inset=tissue.intersection(acq).difference(bad)
        geom_rows.append(dict(case_id=case,objects=len(g),core_complete=int(g.core_complete.sum()),retained=int(reconstructed.sum()),
          additional_complete_objects_removed_by_footprint=int((g.core_complete&~reconstructed).sum()),valid_area_um2=valid.area,
          area_excluded_by_preserved5um_inset_um2=no_inset.area-valid.area,object_membership_identical=True))
        for grid,b in t[t.case_id.eq(case)].groupby('grid_um'):
            assert np.isclose(b.valid_area_um2.sum(),valid.area,rtol=1e-8,atol=1e-5)
            for name in expected:assert int(b[name].sum())==int(a.loc[a.density_eligible,name].sum())
            tile_rows.append(dict(case_id=case,grid_um=int(grid),tiles=len(b),valid_area_um2=float(b.valid_area_um2.sum()),
              minimum_tile_area_um2=float(b.valid_area_um2.min()),zero_target_tiles=int(b.small_beta_cluster_observed.eq(0).sum()),
              targets=int(b.small_beta_cluster_observed.sum()),all_endpoint_counts_reconciled=True))
        fields=['immune_cells','epithelial_positive_cells','stromal_positive_cells','field_marker_missing_cells','extraendocrine_cells']
        sums=t[t.case_id.eq(case)].groupby('grid_um')[fields].sum();assert sums.eq(sums.iloc[0]).all().all()
    pd.DataFrame(geom_rows).to_csv(OUT/'audit/h8_geometry_and_footprint_reconciliation.csv',index=False)
    pd.DataFrame(tile_rows).to_csv(OUT/'audit/h8_tiles_and_target_counts.csv',index=False)
    c[['islet_id','case_id','donor_status','object_class','core_complete','density_eligible',*expected]].to_csv(OUT/'audit/h8_object_membership_unchanged.csv',index=False)
    saved=read(OLD/'data/h8_donor_field_summaries.csv');checks=[]
    fields={'immune':'immune_cells','epithelial':'epithelial_positive_cells','stromal':'stromal_positive_cells'}
    for (model,field,case),a in saved.groupby(['model','field','case_id'],sort=False):
        grid=int(a.grid_um.iloc[0]);target=a.target.iloc[0];b=t[t.case_id.eq(case)&t.grid_um.eq(grid)]
        col=fields[field];median=float(b[col+'_density_mm2'].median());high=b[col+'_density_mm2'].gt(median)
        for ishigh,label in [(False,'Lower'),(True,'Higher')]:
            z=b[high.eq(ishigh)];r=a[a.field_group.eq(label)].iloc[0]
            assert median==r.cutoff_cells_mm2 or np.isclose(median,r.cutoff_cells_mm2)
            assert len(z)==r.tiles and int(z[target].sum())==r.target_clusters and int(z[target].eq(0).sum())==r.zero_target_tiles
            area=z.valid_area_um2.sum()/1e6;density=z[target].sum()/area
            assert np.isclose(area,r.valid_area_mm2,rtol=1e-12,atol=1e-12) and np.isclose(density,r.cluster_density_mm2,rtol=1e-12,atol=1e-12)
            checks.append(dict(model=model,field=field,case_id=case,field_group=label,tiles=len(z),targets=int(z[target].sum()),area_mm2=area,density=density,exact_counts_and_close_area_density=True))
    pd.DataFrame(checks).to_csv(OUT/'audit/h8_all_paired_fields_reproduced.csv',index=False)
    files={'tests.csv':OLD_DIAG/'statistics/tests.csv','donor_values.csv':OLD/'statistics/donor_values.csv',
      'group_means.csv':OLD/'statistics/group_means.csv','regression_diagnostics.csv':OLD_DIAG/'statistics/regression_diagnostics.csv',
      'donor_omission_sensitivity.csv':OLD_DIAG/'statistics/donor_omission_sensitivity.csv'}
    for name,p in files.items():
        a=read(p);a=a[a.hypothesis.eq('H8')]
        if 'analysis'in a:a=a[a.analysis.eq('full_population')]
        a.to_csv(OUT/'carried_forward/h8'/name,index=False)
    manifests=[]
    for p in [OLD_DIAG/'figure_manifest.json',OLD/'figure_manifest.json']:
        a=json.loads(path(p).read_text())
        for m in a:
            if m['hypothesis']!='H8':continue
            m=dict(m,carried_forward=True,membership_unchanged=True,main=False)
            for f in ['path','svg']:path(m[f])
            manifests.append(m)
    (OUT/'carried_forward/h8/figure_manifest.json').write_text(json.dumps(manifests,indent=2,ensure_ascii=False)+'\n')
    return dict(H8_objects=len(c),H8_retained_objects=int(c.density_eligible.sum()),H8_extra_complete_objects_excluded=0,
      H8_tile_membership_unchanged=True,H8_paired_field_summaries_reproduced=len(checks),H8_hypothesis_tests_rerun=0,H8_models_refitted=0)

def h7_models(d):
    diag.OUT=OUT;diag.EXTENDED=True
    for name in ['MODELS','RESIDUALS','NORMALITY','TESTS','DIAGNOSTICS','COEFFICIENTS','DELETIONS']:setattr(diag,name,[])
    oldcode.VALUES=[]
    for cl in CLASSES:
        q=d[d.object_class.eq(cl)]
        for name,col,label in [('proximity','image_nerve_near_cd31_20um_percent','Nerve–vessel proximity'),('nerve_abundance','image_nerve_area_fraction_percent','Peri nerve abundance'),('vessel_abundance','image_cd31_area_fraction_percent','Peri vessel abundance')]:
            oldcode.donor_measure(q,'H7',cl,'mean_'+name,col,label,'percent','H7_measurements',(6,18,0))
        for ep,(x,img) in VARIANTS.items():
            controls=[('image_'if img else '')+c+'_percent' for c in ['nerve_area_fraction','cd31_area_fraction']]+['log_nearby_immune_density']
            diag.model(q,'H7',cl,ep,'log1p_beta_density',x+'_percent',controls)
    m=pd.DataFrame(diag.MODELS)
    for (cl,ep),a in m[m.reason.eq('')].groupby(['object_class','endpoint'],sort=False):
        oldcode.add_values(a[['case_id','donor_status','n_objects','value']],'H7',cl,ep,VARLABEL[ep],'ln(1 + β cells/mm²) per percentage-point proximity',
          'H7_primary'if ep=='primary'else'H7_definitions',(2,6,6)if ep=='primary'else(8,24,24),'slope',ep=='primary')
    v=pd.concat(oldcode.VALUES,ignore_index=True)
    m.to_csv(OUT/'data/model_reconstruction.csv',index=False)
    pd.DataFrame(diag.DIAGNOSTICS).to_csv(OUT/'statistics/regression_diagnostics.csv',index=False)
    pd.concat(diag.COEFFICIENTS,ignore_index=True).to_csv(OUT/'statistics/model_coefficients.csv',index=False)
    pd.concat(diag.RESIDUALS,ignore_index=True).to_csv(OUT/'data/observations_fitted_residuals.csv.gz',index=False,compression='gzip')
    pd.concat(diag.DELETIONS,ignore_index=True).to_csv(OUT/'data/object_deletion_diagnostics.csv.gz',index=False,compression='gzip')
    return m,v,statistical_tables(v)

def statistical_tables(v):
    diag.TESTS=[]
    diag.donor_tests(v,with_parametric=True)
    tests=pd.DataFrame(diag.TESTS)
    for _,a in tests.groupby(['analysis','family','test'],sort=False):
        slots=a.planned_slots.unique();assert len(slots)==1 and len(a)<=slots[0]
        tests.loc[a.index,'p_adjusted']=diag.bh(a.p_value,int(slots[0]))
    tests.to_csv(OUT/'statistics/tests.csv',index=False);v.to_csv(OUT/'statistics/donor_values.csv',index=False)
    pd.DataFrame(diag.NORMALITY).to_csv(OUT/'statistics/shapiro_wilk_diagnostics.csv',index=False)
    means=[]
    for (cl,ep,g),a in v.groupby(['object_class','endpoint','donor_status']):
        n=len(a);mean=a.value.mean();half=stats.t.ppf(.975,n-1)*stats.sem(a.value)if n>1 else np.nan
        means.append(dict(hypothesis='H7',object_class=cl,endpoint=ep,donor_status=g,n_donors=n,n_objects=int(a.n_objects.sum()),mean=mean,lower=mean-half,upper=mean+half))
    pd.DataFrame(means).to_csv(OUT/'statistics/group_means.csv',index=False)
    return tests

def comparisons(d,m,v,t):
    oldt=read(OLD_DIAG/'statistics/tests.csv');oldt=oldt[oldt.hypothesis.eq('H7')&oldt.analysis.eq('full_population')]
    keys=['hypothesis','object_class','endpoint','test','comparison'];cols=['p_value','p_adjusted','estimate','lower','upper','n_donors','n_objects']
    q=t.merge(oldt[keys+cols],on=keys,how='outer',validate='1:1',suffixes=('_corrected','_previous'),indicator=True)
    q.to_csv(OUT/'statistics/all_comparisons_before_after.csv',index=False)
    q[q.endpoint.eq('primary')].to_csv(OUT/'statistics/primary_before_after.csv',index=False)
    q[q.comparison.eq('T1D versus zero')].to_csv(OUT/'statistics/T1D_before_after.csv',index=False)
    pd.concat([oldt.assign(cohort_stage='previous'),t.assign(cohort_stage='corrected')],ignore_index=True).to_csv(OUT/'statistics/tests_by_cohort.csv',index=False)
    oldv=read(OLD/'statistics/donor_values.csv');oldv=oldv[oldv.hypothesis.eq('H7')]
    v.merge(oldv[['hypothesis','object_class','endpoint','case_id','value','n_objects']],on=['hypothesis','object_class','endpoint','case_id'],how='outer',validate='1:1',suffixes=('_corrected','_previous'),indicator=True).to_csv(OUT/'statistics/donor_values_before_after.csv',index=False)
    oldm=read(OLD_DIAG/'data/model_reconstruction.csv');oldm=oldm[oldm.hypothesis.eq('H7')]
    mm=m.merge(oldm,on=['hypothesis','object_class','endpoint','case_id'],how='outer',validate='1:1',suffixes=('_corrected','_previous'),indicator=True)
    mm.to_csv(OUT/'statistics/donor_models_before_after.csv',index=False)
    unchanged=mm.n_objects_corrected.eq(mm.n_objects_previous)
    assert np.allclose(mm.loc[unchanged,'value_corrected'],mm.loc[unchanged,'value_previous'],rtol=1e-8,atol=1e-10)
    c=pd.DataFrame(diag.DIAGNOSTICS);deletions=pd.concat(diag.DELETIONS,ignore_index=True);selected=[]
    for _,a in deletions.groupby(['object_class','endpoint','case_id'],sort=False):
        a=a[a.coefficient_change.notna()]
        if len(a):selected.append(a.loc[[a.coefficient_change.abs().idxmax()]])
    a=pd.concat(selected,ignore_index=True)
    for i,r in a.iterrows():
        z=d.loc[int(r.record_index)];assert int(z.case_id)==int(r.case_id) and z.islet_id==r.islet_id
        assert np.isclose(z.n_beta_core*1e6/z.core_area_um2,z.beta_density_mm2)
        for f in ['n_beta_core','core_area_um2','beta_density_mm2','image_nerve_area_um2','image_nerve_near_cd31_20um','newly_included']:a.loc[i,'source_'+f]=z[f]
    a.to_csv(OUT/'audit/influential_record_source_verification.csv',index=False)
    current_constant=c[c.response_constant.eq(True)]
    (OUT/'audit/constant_response_sensitivity_status.json').write_text(json.dumps(dict(previous_Islet6563_constant_models=5,current_constant_models=len(current_constant),
      special_constant_donor_omission_repeated=False,reason='Previous Islet6563 now has a measured beta-positive object; no donor meets the former constant-response omission criterion. All donor omissions remain available as uniform diagnostics.'),indent=2)+'\n')
    omission=diag.omission_sensitivity(v)
    return dict(H7_fitted_models=len(c),H7_unchanged_model_cohorts_verified=int(unchanged.sum()),H7_changed_model_cohorts=int((~unchanged).sum()),
      H7_maximum_coefficient_reconstruction_error=float(c.reconstruction_error.max()),H7_maximum_object_omission_refit_error=float(c.max_change_deletion_refit_error.max()),H7_verified_influential_records=len(a),H7_current_constant_models=len(current_constant),**omission)

def textstats(t):
    bits=[]
    for r in t.itertuples():
        s=f'{r.comparison}: {r.test}, n={r.n_donors} donors, p={r.p_value:.5g}, within-family BH p={r.p_adjusted:.5g}'
        if np.isfinite(r.estimate):s+=f'; estimate={r.estimate:.5g},95% CI[{r.lower:.5g},{r.upper:.5g}]'
        bits.append(s+'.')
    return ' '.join(bits)

METHOD=('All disease groups and physical classes use complete object cores and the same corrected 20-µm support rule, allowing at most 0.14243076 µm² outside acquisition support (one 0.3774-µm source-coordinate pixel). The existing per-image B3TUBB masks, 2-µm² component floor, accepted vessel geometry and tissue-supported peri denominators are reused. Primary donor regressions model ln(1 + core β-cell density) using the percentage of peri B3TUBB area within 20 µm of vessels, nerve area percentage, vessel area percentage and ln(1 + nearby immune density), plus an intercept. Zero-β objects are retained; proximity is undefined when its nerve denominator is absent. ')
PLOT=('Dots represent independent donors; horizontal marks and bars show arithmetic means and 95% t confidence intervals. Welch ANOVA/t tests assess means; rank companions assess distributions/orderings. Stars denote within-family BH-adjusted Mann–Whitney pairs (*<.05, **<.01, ***<.001). All calculable nonsignificant comparisons remain reported. The parent report updates the separate original ten-hypothesis family. ')

def save(fig,stem,title,legend,cl,analysis,main=True):
    fig.suptitle(title,fontsize=16);fig.tight_layout(rect=[.015,0,.99,.94])
    png=OUT/'figures'/f'{stem}.png';svg=OUT/'figures'/f'{stem}.svg'
    fig.savefig(png,dpi=185,facecolor='white');fig.savefig(svg,facecolor='white');plt.close(fig)
    (OUT/'figures'/f'{stem}_legend.txt').write_text(legend+'\n')
    MANIFEST.append(dict(hypothesis='H7',object_class=cl,title=title,path=str(png),svg=str(svg),legend=legend,analysis=analysis,main=main))

def panel(ax,v,t,cl,ep,title,ylabel):
    a=v[v.object_class.eq(cl)&v.endpoint.eq(ep)];tt=t[t.object_class.eq(cl)&t.endpoint.eq(ep)];ext=[];counts=[]
    for j,g in enumerate(GROUPS):
        q=a[a.donor_status.eq(g)].sort_values('case_id');assert len(q)>=2
        mean=q.value.mean();half=stats.t.ppf(.975,len(q)-1)*stats.sem(q.value)
        ax.scatter(j+np.linspace(-.13,.13,len(q)),q.value,c=COLORS[g],s=34,zorder=3,edgecolors='white',linewidths=.5)
        ax.errorbar(j,mean,yerr=half,fmt='_',ms=18,c='#222222',capsize=4,zorder=4);ext.extend([*q.value,mean-half,mean+half]);counts.append(f'{g}:{len(q)} donors/{int(q.n_objects.sum())} objects')
    ax.axhline(0,c='#999999',lw=.7)
    lo,hi=min(ext),max(ext);span=max(hi-lo,.001);top=hi
    for k,r in enumerate(tt[tt.test.eq('Mann–Whitney U')&tt.p_adjusted.lt(.05)].itertuples()):
        aa,bb=r.comparison.split(' vs ');x1,x2=GROUPS.index(aa),GROUPS.index(bb);y=hi+(.12+.16*k)*span
        ax.plot([x1,x1,x2,x2],[y-.02*span,y,y,y-.02*span],c='#333333',lw=.8)
        ax.text((x1+x2)/2,y+.01*span,'***'if r.p_adjusted<.001 else'**'if r.p_adjusted<.01 else'*',ha='center');top=y+.07*span
    ax.set(xticks=range(3),xticklabels=GROUPS,xlim=(-.5,2.5),ylim=(lo-.1*span,top+.12*span),title=title,ylabel=ylabel,xlabel='Disease state')
    return title+': '+', '.join(counts)+'. '+textstats(tt)

def figures(d,v,t):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    unit='β-density coefficient\nln(1 + β cells/mm²) per percentage-point proximity'
    fig,axes=plt.subplots(1,2,figsize=(12,6));notes=[]
    for ax,cl in zip(axes,CLASSES):notes.append(panel(ax,v,t,cl,'primary',LABELS[cl],unit))
    save(fig,'h7_primary_disease','Nerve–vessel proximity and β-cell density',METHOD+PLOT+'Islets and endocrine clusters are analyzed separately. '+' '.join(notes),'Both','primary')
    for cl in CLASSES:
        fig,axes=plt.subplots(1,3,figsize=(15,5.5));notes=[]
        for ax,(ep,title,yl) in zip(axes,[('mean_proximity','Measured proximity','Peri nerve area within 20 µm\nof vessels (%)'),('mean_nerve_abundance','Peri nerve area','Nerve area / assessed peri area (%)'),('mean_vessel_abundance','Peri vessel area','Vessel area / assessed peri area (%)')]):notes.append(panel(ax,v,t,cl,ep,title,yl))
        extra=' Five core-complete clusters absent from the paired app feature table have valid measured zero nerve/vessel abundance and are included in those two summaries; their undefined proximity is excluded from the proximity mean.'if cl=='EndocrineCluster'else''
        save(fig,'h7_'+cl.lower()+'_measurements','Measured neurovascular features — '+LABELS[cl].lower(),METHOD+PLOT+'Measurement means have their own six-overall/eighteen-pair BH family.'+extra+' '+' '.join(notes),cl,'measurements',False)
        fig,axes=plt.subplots(2,2,figsize=(12,10));notes=[]
        for ax,ep in zip(axes.flat,['geometry20','geometry10','geometry5','gap43']):notes.append(panel(ax,v,t,cl,ep,VARLABEL[ep],unit))
        save(fig,'h7_'+cl.lower()+'_definitions','Alternative neurovascular measurements — '+LABELS[cl].lower(),METHOD+PLOT+'Accepted-geometry and GAP43-supported definitions retain their original exposure and abundance controls. Secondary variants share eight-overall/twenty-four-pair/twenty-four-within-state BH families. '+' '.join(notes),cl,'definitions',False)
    q=d[d.object_class.eq('Islet')&d.donor_status.eq('T1D')&d.image_nerve_near_cd31_20um.notna()]
    fig,axes=plt.subplots(2,3,figsize=(14,8.8));notes=[]
    for ax,(case,a) in zip(axes.flat,q.groupby('case_id',sort=True)):
        ax.scatter(a.image_nerve_near_cd31_20um_percent,a.log1p_beta_density,s=28,c=COLORS['T1D'],edgecolors='white',linewidths=.3)
        new=a[a.newly_included]
        if len(new):
            ax.scatter(new.image_nerve_near_cd31_20um_percent,new.log1p_beta_density,s=75,facecolors='none',edgecolors='#bc4e32',linewidths=1.6)
            for r in new.itertuples():ax.annotate(r.object_name,(r.image_nerve_near_cd31_20um_percent,r.log1p_beta_density),xytext=(-6,7),ha='right',textcoords='offset points',fontsize=9)
        ax.set(title=f'Donor {case}',xlabel='Peri nerve area within 20 µm of vessels (%)',ylabel='ln(1 + core β-cell density [cells/mm²])');ax.margins(.1)
        notes.append(f'Donor {case}: {len(a)} islets, {int(a.n_beta_core.gt(0).sum())} β-positive islets, {int(a.n_beta_core.sum())} β cells.')
    save(fig,'h7_t1d_observed_islets','Measured neurovascular proximity in T1D islets',METHOD+'Each dot is one Islet with defined primary proximity. Orange outline identifies a newly admitted object. Axes show measured variables before covariate adjustment, with separate vertical ranges by donor. All zero-β observations remain. Coincident measurements can overlap. '+' '.join(notes),'Islet','observed')
    q=d[d.object_class.eq('EndocrineCluster')&d.donor_status.eq('T1D')&d.image_nerve_near_cd31_20um.notna()]
    fig,axes=plt.subplots(2,3,figsize=(14,8.8));notes=[]
    for ax,(case,a) in zip(axes.flat,q.groupby('case_id',sort=True)):
        ax.scatter(a.image_nerve_near_cd31_20um_percent,a.log1p_beta_density,s=19,c=COLORS['T1D'],alpha=.65,edgecolors='white',linewidths=.2)
        new=a[a.newly_included]
        if len(new):
            ax.scatter(new.image_nerve_near_cd31_20um_percent,new.log1p_beta_density,s=75,facecolors='none',edgecolors='#bc4e32',linewidths=1.4,zorder=4)
            for r in new[new.image_nerve_near_cd31_20um_percent.lt(99)].itertuples():ax.annotate(r.object_name,(r.image_nerve_near_cd31_20um_percent,r.log1p_beta_density),xytext=(6,7),textcoords='offset points',fontsize=9)
        ax.set(title=f'Donor {case}',xlabel='Peri nerve area within 20 µm of vessels (%)',ylabel='ln(1 + core β-cell density [cells/mm²])');ax.margins(.1)
        notes.append(f'Donor {case}: {len(a)} clusters, {int(a.n_beta_core.gt(0).sum())} β-positive clusters, {int(a.n_beta_core.sum())} β cells; newly included with defined primary proximity: '+(', '.join(new.object_name)if len(new)else'none')+'.')
    save(fig,'h7_t1d_observed_clusters','Measured neurovascular proximity in T1D endocrine clusters',METHOD+'Each dot is one endocrine cluster with defined primary proximity. Orange outlines identify newly admitted measured objects. Points show raw model variables before covariate adjustment. All zero-β clusters remain; coincident points can overlap. '+' '.join(notes),'EndocrineCluster','observed',False)
    ba=pd.read_csv(OUT/'statistics/donor_values_before_after.csv');ba=ba[ba.endpoint.eq('primary')&ba.donor_status.eq('T1D')]
    fig,axes=plt.subplots(1,2,figsize=(12,6));notes=[]
    for ax,cl in zip(axes,CLASSES):
        a=ba[ba.object_class.eq(cl)].sort_values('case_id')
        for i,r in enumerate(a.itertuples()):
            ax.plot([r.value_previous,r.value_corrected],[i-.1,i+.1],c='#888888',lw=.8)
            ax.scatter(r.value_previous,i-.1,s=45,facecolors='white',edgecolors='#3778a8',label='Previous'if i==0 else None)
            ax.scatter(r.value_corrected,i+.1,s=45,c=COLORS['T1D'],label='Corrected'if i==0 else None)
            notes.append(f'{LABELS[cl]}, donor {int(r.case_id)}: {r.value_previous:.6g}→{r.value_corrected:.6g}; objects {int(r.n_objects_previous)}→{int(r.n_objects_corrected)}.')
        ax.set(yticks=range(len(a)),yticklabels=[str(int(x))for x in a.case_id],xlabel='Proximity coefficient\nln(1 + β cells/mm²) per percentage point',ylabel='T1D donor',title=LABELS[cl]);ax.invert_yaxis();ax.axvline(0,c='#999999',lw=.8);ax.legend(frameon=False)
    save(fig,'h7_t1d_coefficients_before_after','T1D donor associations before and after correction',METHOD+'Open blue points are previous coefficients; filled green points are corrected coefficients. Lines follow the same donor. Confidence intervals are provided separately. The earlier algebraic zero coefficient for Islet donor 6563 came from an entirely zero response; its corrected cohort contains one β-positive Islet. '+' '.join(notes),'Both','before_after')
    r=pd.read_csv(OUT/'data/observations_fitted_residuals.csv.gz');s=pd.read_csv(OUT/'statistics/regression_diagnostics.csv')
    for cl in CLASSES:
        z=r[r.object_class.eq(cl)&r.endpoint.eq('primary')&r.donor_status.eq('T1D')];extra=[]
        diag.extended_figures(z,s,'H7',cl,'primary','ln(1 + β cells/mm²)',sorted(z.case_id.unique()),extra)
        for m in extra:
            m['legend']=METHOD+m['legend'].replace('Each point is one existing object or tile.','Each point is one eligible '+LABELS[cl].lower().rstrip('s')+'.')
            m['main']=cl=='Islet'and m['path'].endswith('_ordinary_HC3.png')
            Path(m['path']).with_name(Path(m['path']).stem+'_legend.txt').write_text(m['legend']+'\n')
        MANIFEST.extend(extra)
    carried=json.loads((OUT/'carried_forward/h8/figure_manifest.json').read_text())
    (OUT/'figure_manifest.json').write_text(json.dumps([m for m in MANIFEST if m.get('main',True)],indent=2,ensure_ascii=False)+'\n')
    (OUT/'figure_manifest_all.json').write_text(json.dumps(MANIFEST+carried,indent=2,ensure_ascii=False)+'\n')

def main(audit_only=False):
    prepare();d,validation=h7_cohort();validation.update(h8_audit())
    (OUT/'audit/filter_membership_validation_before_fit.json').write_text(json.dumps(validation,indent=2)+'\n')
    if audit_only:
        (OUT/'audit/source_sha256_before_fit.json').write_text(json.dumps(HASHES,indent=2)+'\n');print(json.dumps(validation,indent=2));return
    m,v,t=h7_models(d);validation.update(comparisons(d,m,v,t));figures(d,v,t)
    for p,h in HASHES.items():
        with Path(p).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h
    (OUT/'source_provenance.json').write_text(json.dumps(HASHES,indent=2)+'\n')
    validation.update(source_files_unchanged=True,Prism_exports=0,status='passed',primary_H7='primary',H8_statistics_carried_forward=True)
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    (OUT/'methods.txt').write_text(METHOD+PLOT+'\nH7 ordinary/rank tests, all HC3/object-omission diagnostics and all donor omissions retain prior methods and BH families. The previously constant Islet donor6563 is retained and no longer meets the constant-response omission criterion. H8 membership, counts, denominator geometry, field definitions, paired summaries, tests and figures are unchanged; see audit proofs and carried_forward/h8.\n')
    print(json.dumps(validation,indent=2))

def refresh_measurements():
    """Add measured-zero unpaired objects; preserve all fitted models verbatim."""
    prepare()
    amendment=dict(reason='Inventory audit found five core-complete clusters missing from the paired app feature base but with saved neurovascular measurements.',
      decision='Include valid zero nerve/vessel abundance values in foundation donor means. Every proximity denominator is zero, so no association model receives these five objects.',
      model_refits=0,p_value_selection=False,original_decisions_preserved=True)
    (OUT/'audit/unpaired_measurement_amendment_before_update.json').write_text(json.dumps(amendment,indent=2)+'\n')
    oldobjects=pd.read_csv(OUT/'data/h7_objects.csv');oldtests=pd.read_csv(OUT/'statistics/tests.csv')
    d,counts=h7_cohort()
    assert list(d.islet_id.iloc[:len(oldobjects)])==list(oldobjects.islet_id)
    for ep,(x,img) in VARIANTS.items():
        controls=[('image_'if img else '')+c+'_percent' for c in ['nerve_area_fraction','cd31_area_fraction']]+['log_nearby_immune_density']
        required=['log1p_beta_density',x+'_percent',*controls]
        assert set(d.dropna(subset=required).islet_id)==set(oldobjects.dropna(subset=required).islet_id)
    v=pd.read_csv(OUT/'statistics/donor_values.csv');v=v[~v.kind.eq('measurement')]
    oldcode.VALUES=[]
    for cl in CLASSES:
        q=d[d.object_class.eq(cl)]
        for name,col,label in [('proximity','image_nerve_near_cd31_20um_percent','Nerve–vessel proximity'),('nerve_abundance','image_nerve_area_fraction_percent','Peri nerve abundance'),('vessel_abundance','image_cd31_area_fraction_percent','Peri vessel abundance')]:
            oldcode.donor_measure(q,'H7',cl,'mean_'+name,col,label,'percent','H7_measurements',(6,18,0))
    v=pd.concat([v,*oldcode.VALUES],ignore_index=True)
    diag.OUT=OUT;diag.NORMALITY=pd.read_csv(OUT/'statistics/shapiro_wilk_diagnostics.csv').query('level == "within-donor model residuals"').to_dict('records')
    diag.DIAGNOSTICS=pd.read_csv(OUT/'statistics/regression_diagnostics.csv').to_dict('records')
    diag.DELETIONS=[pd.read_csv(OUT/'data/object_deletion_diagnostics.csv.gz')]
    t=statistical_tables(v);m=pd.read_csv(OUT/'data/model_reconstruction.csv');m['reason']=m.reason.fillna('')
    keys=['hypothesis','object_class','endpoint','test','comparison']
    q=t[~t.kind.eq('measurement')].merge(oldtests[~oldtests.kind.eq('measurement')],on=keys,validate='1:1',suffixes=('_new','_before'))
    assert np.allclose(q.p_value_new,q.p_value_before,atol=1e-14,rtol=1e-12) and np.allclose(q.p_adjusted_new,q.p_adjusted_before,atol=1e-14,rtol=1e-12)
    checks=comparisons(d,m,v,t);figures(d,v,t)
    vp=OUT/'validation.json';validation=json.loads(vp.read_text());validation.update(counts);validation.update(checks)
    validation.update(unpaired_model_memberships_identical=True,unpaired_model_refits=0,unpaired_nonmeasurement_tests_identical=True)
    vp.write_text(json.dumps(validation,indent=2)+'\n')
    sp=OUT/'source_provenance.json';sources=json.loads(sp.read_text());sources.update(HASHES);sp.write_text(json.dumps(sources,indent=2)+'\n')
    print(json.dumps(validation,indent=2))

if __name__=='__main__':
    import sys
    if '--prepare-only'in sys.argv:prepare();print('Specification prepared; no fits.')
    elif '--figures-only'in sys.argv:
        diag.OUT=OUT;figures(pd.read_csv(OUT/'data/h7_objects.csv'),pd.read_csv(OUT/'statistics/donor_values.csv'),pd.read_csv(OUT/'statistics/tests.csv'))
    elif '--refresh-measurements'in sys.argv:refresh_measurements()
    else:main('--audit-only'in sys.argv)
