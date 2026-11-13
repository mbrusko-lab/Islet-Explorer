#!/usr/bin/env python3
"""Independent numerical and execution checks for the H6–H8 repeat."""
from pathlib import Path
import json
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/remaining_hypotheses_20261105/h6_h8'
SRC=ROOT/'output/app_hypotheses_20261104/h6_h8'
def z(x):
    a=np.asarray(x,float);s=a.std(ddof=1)
    return (a-a.mean())/s if s>1e-12 else np.zeros(len(a))
audit=pd.read_csv(OUT/'audit/donor_model_status.csv',dtype={'case_id':str})
spec=pd.read_csv(OUT/'data/model_specifications.csv')
errors=[]
for r in spec.itertuples():
    d=pd.read_csv(SRC/'data'/f'{r.hypothesis.lower()}_model_cohort.csv',dtype={'case_id':str})
    controls=r.controls.split(';');d=d[d.object_class.eq(r.object_class)].dropna(subset=[r.response,r.exposure,*controls]).copy();d['response_z']=z(d[r.response])
    for donor,a in d.groupby('case_id'):
        saved=audit[audit.hypothesis.eq(r.hypothesis)&audit.object_class.eq(r.object_class)&audit.model.eq(r.endpoint)&audit.case_id.eq(donor)]
        if saved.empty or not np.isfinite(saved.value.iloc[0]):continue
        vary=[v for v in controls if a[v].std(ddof=1)>1e-12]
        X=np.column_stack([np.ones(len(a)),z(a[r.exposure]),*[z(a[v])for v in vary]])
        y=a.response_z.to_numpy();coef=0 if np.std(y,ddof=1)<=1e-12 else np.linalg.lstsq(X,y,rcond=None)[0][1]
        errors.append(abs(coef-saved.value.iloc[0]))
assert max(errors)<1e-10
old=pd.read_csv(SRC/'models/H8_donor_field_coefficients.csv',dtype={'case_id':str})
old['endpoint_new']=old.model+'_'+old.field
new=pd.read_csv(OUT/'statistics/donor_values.csv',dtype={'case_id':str});new=new[new.hypothesis.eq('H8')&new.kind.eq('slope')]
join=new.merge(old,left_on=['case_id','endpoint'],right_on=['case_id','endpoint_new'],validate='1:1')
error_h8=(join.value-join.standardized_beta).abs().max();assert error_h8<1e-10
t=pd.read_csv(OUT/'statistics/tests.csv');assert np.isfinite(t.p_value).all()and np.isfinite(t.p_adjusted).all()
v=pd.read_csv(OUT/'statistics/donor_values.csv');m=pd.read_csv(OUT/'statistics/group_means.csv');keys=['hypothesis','object_class','endpoint','donor_status']
assert not m.duplicated(keys).any();assert not v.duplicated(keys+['case_id']).any()
for r in t[t.test.eq('Welch t-test')].itertuples():
    q=v[v.hypothesis.eq(r.hypothesis)&v.object_class.eq(r.object_class)&v.endpoint.eq(r.endpoint)]
    assert sum(q.donor_status.eq(r.group_1))==r.n_1 and sum(q.donor_status.eq(r.group_2))==r.n_2
    assert r.lower<=r.estimate<=r.upper
tiles=pd.read_parquet(SRC/'data/h8_all_tissue_tiles.parquet');tiles=tiles[tiles.grid_um.eq(200)]
den=pd.read_csv(OUT/'data/tile_denominators.csv');den=den[den.model.eq('primary_200um')]
assert den.tiles.sum()==len(tiles)==8501
assert den.zero_object_tiles.sum()==sum(tiles.all_geometric_objects.eq(0))==4472
assert den.endpoint_count.sum()==tiles.small_beta_cluster_observed.sum()==1002
image=json.loads((OUT/'audit/current_image_example_validation.json').read_text());assert all(r['exact_measurement_match']for r in image)
mf=json.loads((OUT/'figure_manifest.json').read_text());assert all(Path(r[k]).exists()for r in mf for k in ['path','svg','legend_path'])
assert all(r['all_points_and_intervals_visible']for r in json.loads((OUT/'audit/plot_validation.json').read_text()))
validation={'status':'passed','independently_recomputed_H6_H7_donor_coefficients':len(errors),'maximum_absolute_coefficient_error':max(errors),'H8_coefficients_matched_to_established_model':len(join),'maximum_H8_absolute_error':error_h8,'primary_tiles':len(tiles),'zero_object_tiles':int(den.zero_object_tiles.sum()),'zero_endpoint_tiles':int(den.zero_endpoint_tiles.sum()),'small_beta_cluster_count':int(den.endpoint_count.sum()),'finite_statistical_comparisons':len(t),'figures':len(mf),'image_measurements_reproduced':len(image),'all_published_mean_intervals_visible':True,'no_prism_files':not bool(list(OUT.rglob('*prism*')))}
(OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
methods='''Current data and analysis units
The accepted source is data/development/uniform-20donor-20261102-component-app-v2. Existing current measurements in output/app_hypotheses_20261104/h6_h8 are reused. Cell typing, tissue/structure geometry, edge exclusions and the data-serving pipeline are unchanged. Islets and EndocrineClusters remain separate physical classes. Saved full-fit UMAP, rank pseudotime (pt_rank), and Leiden 0.5 labels provide supporting views without refitting. Leiden IDs 0–10 use tab20 color indices 0–10 consistently. No quantitative INS outcome, Prism export, or biological interpretation is included.

H6
The exposure is the observed fraction of endocrine centroid-neighbor edges joining Beta to Alpha/Delta minus its mean over 1,999 fixed-composition label permutations. The existing 20-micrometer graph and cohort eligibility are retained: complete measured regions, at least 10 endocrine cells, at least 2 Beta cells and at least 2 Alpha/Delta cells, with informative permutation variance. The response is core Beta-cell count divided by core area. A separate ordinary least-squares regression in each donor conditions on Beta fraction and log1p unique nearby immune count. Alpha and Delta excesses are separate companion models. The matched composition/size companion preserves the established current-data tertile assignments for Beta fraction, Delta fraction and log core area, then crosses strata within donor and physical class. Positive-minus-nonpositive excess group density differences are averaged equally across matched strata in each donor. Historical INS-response and true-boundary analyses are not relabeled as current Beta-density results.

H7
The primary exposure is observed 20-micrometer proximity measured using the INS-independent B3TUBB image mask, cached current-image Otsu thresholds, a 2-square-micrometer minimum component area, and current capillary geometry. The denominator is measured B3TUBB nerve area in tissue-supported 0–20 micrometer peri tissue after excluding all endocrine outlines. Zero nerve area has undefined proximity. The response is log1p core Beta-cell density, retaining zero-Beta objects. Each donor OLS includes separate nerve area fraction, vessel area fraction and log1p nearby immune density. This simplifies the earlier model's additional area/perimeter terms without changing the measurement. Accepted-geometry 20/10/5 micrometer proximity and image GAP43-supported 20-micrometer proximity are separate companions. Three current-TIFF display ROIs reuse exactly the established extraction helper and cached thresholds; their proximity values reproduce the source values exactly. This is an observed-proximity analysis, not a spatial-null alignment claim.

H8
All positive-valid-area tiles enter the primary 200-micrometer grid, including zero-object tiles. The endpoint is a Beta-bearing EndocrineCluster with 2–9 typed endocrine core cells. Counts are divided by valid tile tissue area. The donor OLS response is standardized Cluster density; predictors are within-donor standardized log1p immune-cell density, extraendocrine CK19-or-panCK-positive cell density, extraendocrine SMA-or-VIM-positive cell density and log valid area. The missing binary-marker-state fraction is retained if variable. The existing 100/400 micrometer grids, identity bounds and alternative whole-cell/geometric size definitions are preserved. The 420 conditional field coefficients reproduce the established current-data model within numerical tolerance. Islet and Single donor-density companions remain separately labeled. The full census, including smaller nonembedded objects, is retained.

Statistical reporting
For H6/H7 donor OLS, the response is standardized across eligible objects of each physical class/specification and predictors within donor. Constant within-donor controls are omitted because they add no within-donor conditioning. Varying predictors must be full rank and leave positive residual degrees of freedom; exclusions are recorded internally without outcome-based selection. Donor estimates are compared by two-sided Welch t tests and Welch ANOVA, with Kruskal–Wallis/Wilcoxon comparators. One-sample donor t tests against zero accompany conditional coefficient estimates and matched differences within each disease. Donors have equal weight. Figures display donor points, means and 95% t intervals. Stars denote BH-adjusted pairwise comparisons, while every calculated nonsignificant comparison remains in the table and legends. Uncalculable comparisons and their empty plot groups are omitted. H6 Cluster measurements have calculable ND/Aab+ comparisons; its conditional model does not produce a calculable disease comparison. That model is therefore absent from the public figures/statistics.

Declared multiplicity
H6/H7 primary conditional coefficients each preserve two class-overall slots, six pairwise slots and six within-state slots. H6 Alpha/Delta companions use four overall, 12 pairwise and 12 within-state slots. H6 matched differences have two/six/six separate slots. H7 four companions use eight/24/24. Each H8 grid/identity/size model has three field-overall, nine pairwise and nine within-state slots. H6 measurement foundations have six overall/18 pairwise slots; H7 measurement foundations have eight/24. H8 four natural-density endpoints have four/12, and six tissue/field foundations have six/18. BH is applied separately by declared family and test type, retaining the planned slot count when some comparisons cannot be calculated. The parent report separately applies the original ten-hypothesis multiplicity family to the primary Islet H6, primary Islet H7 and primary Cluster immune-field H8 comparisons in primary_comparisons.csv.

Execution record
execution_audit.json records completed, superseded and partial original-plan components. Neither an if-supported branch nor an if-meaningful-effect-excluded branch is assigned. Source provenance, per-donor model status, finite statistics, image reproduction checks and independent coefficient verification accompany the figures.
'''
(OUT/'methods.txt').write_text(methods)
entries=[]
def entry(h,component,status,detail,paths):entries.append({'hypothesis':h,'component':component,'status':status,'detail':detail,'paths':[str(ROOT/p)if not str(p).startswith('/')else str(p)for p in paths],'biological_branch':'not assigned'})
base='output/remaining_hypotheses_20261105/h6_h8/'
entry('H6','Combined fixed-composition adjacency and Beta-density conditional/disease comparisons','completed','Existing permutation measurements retained. Simplified donor regressions, alpha/delta components and separate physical-class disease comparisons calculated where possible.',[base+'statistics/tests.csv',base+'data/model_specifications.csv',base+'audit/donor_model_status.csv'])
entry('H6','Composition/size matched comparison','completed','Existing current-data tertile assignments retained; matched strata crossed within donor and physical class; donor density differences compared where calculable.',[base+'data/h6_matched_strata.csv',base+'figures/h6_islet_matched.png'])
entry('H6','Within-Beta INS abundance','superseded','The accepted amended endpoint is Beta quantity; historical INS-response tests are not carried forward.',['docs/app_based_hypothesis_plan_20261026.md'])
entry('H6','True cell-boundary contact, contact-by-immune and added neurovascular conditioning','partial','Alpha/delta contributions and nearby immune conditioning are calculated. Current-source true cell-boundary contact measurements are absent; historical October measurements are not substituted. Additional interaction/neurovascular models are not part of this minimal-model repeat.',[base+'data/model_specifications.csv','output/app_hypotheses_20261104/original_plan_execution_audit.csv'])
entry('H7','INS-independent observed nerve-vessel proximity versus Beta quantity','completed','Current B3TUBB mask measurements, zero-Beta objects, separate abundance conditioning, current-image examples and direct disease comparisons are included.',[base+'statistics/tests.csv',base+'audit/current_image_example_validation.json',base+'figures/h7_current_image_examples.png'])
entry('H7','Original within-Beta INS and excess-over-spatial-null endpoint','superseded','Approved observed-proximity and Beta-quantity substitutions are used. No spatial-null or hormone-intensity inference is claimed.',['docs/app_based_hypothesis_plan_20261026.md'])
entry('H7','Distance, GAP43, core/peri/distal length/alignment and uncertain-image omissions','partial','Accepted-geometry 20/10/5 micrometer and GAP43-supported companions are calculated. Full core/peri/distal length/alignment, overlap-model and uncertainty-based omission analyses are not added to the minimal repeat.',[base+'data/model_specifications.csv',base+'statistics/tests.csv'])
entry('H8','Complete tissue census, primary immune-field model and epithelial/stromal companions','completed','All 8,501 primary tiles, 4,472 zero-object tiles and 1,002 target Clusters retained. Donor tissue/field denominators, original-unit measurements and conditional estimates are displayed.',[base+'data/tile_denominators.csv',base+'figures/h8_tissue_foundation.png',base+'figures/h8_primary.png'])
entry('H8','100/400 micrometer, identity, whole-cell/geometric size, object-class and Single companions','completed','Existing definitions retained; each calculated comparison retained including nonsignificant results.',[base+'statistics/tests.csv',base+'figures/h8_census.png'])
entry('H8','Small-Cluster hormone composition/CHGA, age-matched subsets and Ki67 followups','partial','Saved composition-state links retained; class-specific composition is addressed in H5. Dedicated small-Cluster CHGA composition, age-matched H8 subsets and validated nuclear Ki67 analyses are not added to this current-data minimal repeat.',[base+'figures/h8_endocrinecluster_app_states.png','docs/T1D_research_hypotheses_20261022.md'])
entry('H6–H8','Original if-supported and if-meaningful-effect-excluded conditions','not assigned','Original conditions remain linked; no biological interpretation or branch decision is made. Numerical tests and confidence intervals are supplied for review.',['docs/T1D_research_hypotheses_20261022.md','docs/app_based_hypothesis_plan_20261026.md',base+'statistics/tests.csv'])
(OUT/'execution_audit.json').write_text(json.dumps(entries,indent=2)+'\n')
print(json.dumps(validation,indent=2))
