#!/usr/bin/env python3
"""Independent numerical and provenance checks; factual execution inventory."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'output/remaining_hypotheses_20261105/h2_h4';SRC=ROOT/'output/app_hypotheses_20261104/h1_h4';APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
 stat=OUT/'statistics';co=pd.read_csv(stat/'donor_coefficients.csv',dtype={'case_id':str});sc=pd.read_csv(stat/'response_scaling.csv');comparisons=pd.read_csv(stat/'comparisons.csv');val=pd.read_csv(stat/'donor_values.csv')
 bindings=[];tables={}
 for h in ['H2','H3','H4']:
  source=SRC/'data'/f'{h.lower()}_analysis_objects.parquet';copy=OUT/'data'/f'{h.lower()}_objects.parquet';assert sha(source)==sha(copy)
  tables[h]=pd.read_parquet(copy);tables[h]['case_id']=tables[h].case_id.astype(str)
  bindings.append({'source':str(source),'copy':str(copy),'sha256':sha(source),'exact_copy':True,'source_csv':str(source.with_suffix('.csv')),'source_csv_sha256':sha(source.with_suffix('.csv'))})
 lymph=pd.read_parquet(OUT/'data/h3_lymphatic_objects.parquet');lymph['case_id']=lymph.case_id.astype(str)
 errors=[]
 for r in co.itertuples():
  d=lymph if r.hypothesis=='H3'else tables[r.hypothesis];d=d[d.object_class.eq(r.object_class)&d.case_id.eq(r.case_id)].copy()
  if r.hypothesis=='H4':d=d[d.variant.eq(r.variant)];d['log_positive_pool']=np.log1p(d.positive_pool_density_mm2);d['log_immune']=np.log1p(d.immune_density_mm2)
  y,pred=r.formula.split(' ~ ');pred=pred.split(' + ');d=d[[y]+pred].dropna();scrow=sc[sc.hypothesis.eq(r.hypothesis)&sc.variant.eq(r.variant)&sc.object_class.eq(r.object_class)].iloc[0]
  X=np.column_stack([np.ones(len(d))]+[(d[p]-d[p].mean())/d[p].std(ddof=1)for p in pred]);Y=(d[y]-scrow.response_mean)/scrow.response_sd
  b=np.linalg.lstsq(X,Y,rcond=None)[0];errors.append(abs(b[1]-r.estimate));assert len(d)==r.n_objects and abs(b[1]-r.estimate)<1e-8
 p_errors=[]
 for r in comparisons[comparisons.test.eq('Welch t-test')].itertuples():
  d=val[val.hypothesis.eq(r.hypothesis)&val.object_class.eq(r.object_class)&val.variant.eq(r.variant)&val.endpoint.eq(r.endpoint)]
  a=d[d.donor_status.eq(r.group_1)].value.to_numpy();b=d[d.donor_status.eq(r.group_2)].value.to_numpy();p=stats.ttest_ind(a,b,equal_var=False).pvalue;p_errors.append(abs(p-r.p_value));assert abs(p-r.p_value)<1e-10
 for r in comparisons[comparisons.test.eq('Welch ANOVA')].itertuples():
  d=val[val.hypothesis.eq(r.hypothesis)&val.object_class.eq(r.object_class)&val.variant.eq(r.variant)&val.endpoint.eq(r.endpoint)];a=[d[d.donor_status.eq(g)].value.to_numpy()for g in ['ND','Aab+','T1D']];n=np.array([len(v)for v in a]);m=np.array([v.mean()for v in a]);v=np.array([v.var(ddof=1)for v in a]);w=n/v;mu=(w*m).sum()/w.sum();k=len(a);B=(((1-w/w.sum())**2)/(n-1)).sum();F=((w*(m-mu)**2).sum()/(k-1))/(1+2*(k-2)*B/(k*k-1));df2=(k*k-1)/(3*B);p=stats.f.sf(F,k-1,df2);assert abs(p-r.p_value)<1e-10;p_errors.append(abs(p-r.p_value))
 for cl in ['Islet','EndocrineCluster']:
  for width in [5,10,20]:
   d=tables['H3'];d=d[d.object_class.eq(cl)&d.width_um.eq(width)];a=d.groupby('case_id')[['n_near','n_reference','near_area_um2','reference_area_um2']].sum();a['difference_density_mm2']=a.n_near/a.near_area_um2*1e6-a.n_reference/a.reference_area_um2*1e6;b=pd.read_csv(OUT/'data'/f'h3_{cl}_width{width}_compartments.csv',dtype={'case_id':str}).set_index('case_id');assert np.allclose(a.difference_density_mm2,b.loc[a.index].difference_density_mm2,rtol=1e-10,atol=1e-8)
 geom=[]
 for p in (SRC/'geometry').glob('*_binding.json'):
  b=json.loads(p.read_text());f=ROOT/b['geometry_file'];assert sha(f)==b['geometry_sha256'];geom.append({'case_id':b['case_id'],'source':str(f),'sha256':sha(f)})
 primary=comparisons[comparisons.object_class.eq('Islet')&comparisons.variant.eq('primary')&comparisons.family.eq('primary')&comparisons.test.eq('Welch ANOVA')].copy();primary['model']=primary.hypothesis.map({'H2':'Welch ANOVA of donor standardized coverage coefficients from core immune density ~ ColIV coverage + log1p(peri immune density)','H3':'Welch ANOVA of donor vessel-near minus reference immune density (inner10µm boundary compartments)','H4':'Welch ANOVA of donor standardized allocation coefficients from beta density ~ LGALS3-positive macrophage allocation + log1p(combined source density) + log1p(nearby immune density)'});assert set(primary.hypothesis)=={'H2','H3','H4'};primary[['hypothesis','comparison','test','p_value','n_donors','object_class','model']].to_csv(OUT/'primary_comparisons.csv',index=False)
 validation={'status':'passed','source_root':str(APP),'unchanged_input_parquets':bindings,'current_geometry_bindings':geom,'independent_numpy_coefficients_checked':len(co),'maximum_coefficient_difference':max(errors),'independent_scipy_Welch_tests_checked':len(p_errors),'maximum_p_difference':max(p_errors),'H3_donor_area_weighted_recalculations_checked':120,'all_public_p_finite':bool(np.isfinite(comparisons.p_value).all()),'all_public_adjusted_p_finite':bool(np.isfinite(comparisons.p_BH).all()),'prism_exports':0,'interpretation_assigned':False}
 (OUT/'source_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
 methods='''Current accepted source: uniform-20donor-20261102-component-app-v2. The November4 accepted H2–H4 measurements are reused unchanged. November5 analysis-only lymphatic distances use the same accepted geometry and cell-derived immune counts. No served app file, cell type, positivity rule, embedding, or pseudotime is changed.

Physical Islet and EndocrineCluster are analyzed separately. ND has7 donors, Aab+7, and T1D6. Donors receive equal weight in disease comparisons. All computed comparisons are retained independent of p value. A comparison without a valid statistic is absent from public tables and figures; its reason is retained internally.

H2: within each donor and physical class, ordinary linear regression of core immune density on nonvascular ColIV boundary coverage and log1p(peri immune density). The primary band is ±2µm; ±5µm and log1p core density are sensitivities. Response is standardized across eligible objects of the physical class/variant and predictors within donor. This separates the coverage coefficient from the measured peri exposure. Existing zero-core/zero-peri values are retained within the accepted immune-exposed cohort.

H3: within donor, immune counts and compartment areas are summed separately for the vessel-near and reference inner boundary compartments. Density=count/summed area. The primary width is10µm, with5 and20µm sensitivities. The response for disease comparisons is donor vessel-near density minus reference density. Within-disease paired tests are supplied separately. The lymphatic alternative uses the nearest distance from the endocrine core boundary to accepted lymphatic polygons, zero for contact; peri immune density is regressed on log1p distance, conditional on accepted capillary union area/peri area. Complete core and20µm-peri objects are included, including zero immune counts. This is a separate proximity analysis, not an area replacement for lymphatic distance.

H4: binary LGALS3-positive macrophage count / (LGALS3-positive macrophage + qualifying epithelial count) in core+peri. Qualifying primary epithelial cells are accepted Exocrine cells positive for ECAD or panCK; CK19-positive and all-Exocrine alternatives are retained. Within-donor ordinary linear regression of beta-cell density on source allocation, log1p combined positive-source density, and log1p nearby immune density. Source pool must be nonzero. Absolute source counts and densities are displayed. No quantitative fluorescence endpoint is used.

For each regression, a constant control is omitted because its level cannot vary within donor. Exposure must vary, model matrix must have full column rank, and residual degrees of freedom must be positive. There is no added arbitrary object-count threshold. Group differences use Welch ANOVA and pairwise two-sided Welch t-tests; Kruskal–Wallis and Wilcoxon rank-sum results are supplied as existing rank alternatives. Mean donor coefficients are tested against zero within ND/Aab+/T1D and all donors. H3 paired Wilcoxon results accompany paired t-tests. No mixed-model fallback cascade is used.

BH families are separate by hypothesis, physical class and test type. Primary disease pairs form a3-test family; sensitivity pairs span all prespecified variants in that hypothesis/class. Foundational measurements form their own family. H3 lymphatic disease pairs form a separate3-test family and its three foundational measurements form a9-pair family. Conditional association tests span4 scopes per variant. The parent report also preserves the original10-slot primary inventory separately; these figure-level p values are unchanged by that separate summary adjustment.

Figures show donor dots, group means and95% t confidence intervals; object scatterplots have no object-level disease test. Saved composition UMAP, full-fit rank pseudotime (pt_rank0–1), and Leiden0.5 cluster IDs0–10 are reused as supporting views without refitting. Authentic TIFF image examples use fixed full-image channel display ranges; exact selected-object H3 areas/counts and H4 source counts are checked against analysis inputs. Source hashes, pixel hashes and selection rules are recorded. No interpretation, supported/excluded branch, or Prism export is produced.
'''
 (OUT/'methods.txt').write_text(methods)
 audit=[]
 def entry(h,step,status,detail,paths=()):audit.append({'hypothesis':h,'original_step':step,'status':status,'execution':detail,'paths':[str(OUT/p)for p in paths],'biological_branch_assigned':False})
 entry('H2','Conditional boundary association and direct disease comparisons','completed_amended','Accepted coverage endpoint, minimal peri-conditioned ordinary donor regressions; separate physical classes.',['statistics/donor_coefficients.csv','statistics/comparisons.csv','statistics/conditional_associations.csv'])
 entry('H2','Boundary-band sensitivity','completed','±5µm coverage and log1p core-density sensitivity.',['figures/h2_Islet_sensitivities.png','figures/h2_EndocrineCluster_sensitivities.png'])
 entry('H2','Gap-centered immune positions versus perimeter randomization; gap versus vessel entry','not_run','Current approved coverage endpoint is not a reconstructed membrane topology. No new randomization method introduced. H3 separately supplies current vessel-near comparisons.')
 entry('H2','Shifted annulus; raw versus corrected channel comparison','partial','Existing±2/±5µm widths compared; shifted-center and raw-versus-corrected channel analyses not run.',['statistics/comparisons.csv'])
 entry('H2','Coverage-by-exposure interaction and matrix/adhesion secondary marker contexts','not_run','Minimal model retains peri immune burden; no added interaction or marker expansion in this pass.')
 entry('H3','Capillary crossing localization relative to spatial null','completed_amended','Prior approved paired observed vessel-near/reference densities retained;10µm primary and5/20µm sensitivities, donor replication, separate physical classes. No spatial randomization claimed.',['data/h3_Islet_width10_compartments.csv','statistics/conditional_associations.csv'])
 entry('H3','Lymphatic proximity versus peri immune retention, blood burden conditioned','completed','Nearest accepted lymphatic-boundary distance versus peri immune density, conditioning on peri capillary union area fraction.',['data/h3_lymphatic_objects.parquet','h3_lymphatic_specification_before_fit.json','figures/h3_Islet_lymphatic.png','figures/h3_EndocrineCluster_lymphatic.png'])
 entry('H3','Capillary–ColIV gaps; vessel-adjacent HLADR+ immune-negative stroma; peri-lymphatic B/T aggregates','not_run','These specialized follow-up endpoints are not reconstructed in this pass; no result or negative conclusion assigned.')
 entry('H3','Equal-area reference and alternate structural masks','partial','Measured reference compartment area is explicitly used as denominator; width sensitivities run. Equal-area resampling and alternate masks not run.',['statistics/comparisons.csv'])
 entry('H4','Source-specific LGALS3 association','completed_amended','Existing binary-positive source allocation replaces quantitative signal. Combined source density and nearby immune density retained; absolute counts shown.',['statistics/donor_coefficients.csv','figures/h4_Islet_primary.png','figures/h4_EndocrineCluster_primary.png'])
 entry('H4','Epithelial source-definition sensitivity','completed','CK19-positive and all-Exocrine source alternatives.',['figures/h4_Islet_sensitivities.png','figures/h4_EndocrineCluster_sensitivities.png'])
 entry('H4','Composition-matched LGALS3 neighborhoods; core/peri/distal contrasts; CD163/HLADR jointly; endocrine-source secondary endpoint','partial','Accepted core+peri binary memberships and source counts retained, with saved composition-state displays. Matching, distal-source models, joint CD163/HLADR modeling and separate endocrine-source hypothesis tests not run.',['data/h4_objects.parquet','figures/h4_Islet_app_states.png','figures/h4_EndocrineCluster_app_states.png'])
 for h in ['H2','H3','H4']:entry(h,'If supported / if meaningful effect excluded','not_assigned','User requested plots and statistics without interpretation. No branch is assigned from statistical significance or nonsignificance; no meaningful-effect threshold invented.')
 (OUT/'execution_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
 print('Validated',len(co),'coefficients,',len(p_errors),'Welch tests,',len(geom),'current geometry bindings')
if __name__=='__main__':main()
