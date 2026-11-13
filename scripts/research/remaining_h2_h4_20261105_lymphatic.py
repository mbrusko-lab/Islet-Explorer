#!/usr/bin/env python3
"""Analysis-only lymphatic distances from unchanged accepted geometry."""
from pathlib import Path
import gzip,json,hashlib,concurrent.futures
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape
from h1_features_20261022 import geometry,PIXEL_UM
ROOT=Path(__file__).resolve().parents[2];APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2';OUT=ROOT/'output/remaining_hypotheses_20261105/h2_h4'
def worker(case):
 source=pd.read_parquet(ROOT/'output/app_hypotheses_20261104/shared/objects.parquet');d=source[source.case_id.eq(case)&source.neighborhood_complete_20&source.core_complete].copy();d=d[np.isfinite(d.immune_density_peri_mm2)]
 cores,expanded,tissue,repairs,path=geometry(APP,int(case));features=json.loads(gzip.decompress(path.read_bytes()))['features'];shapes={'Lymphatic':[],'Capillary':[]}
 for f in features:
  cls=f['properties'].get('classification',{}).get('name')
  if cls in shapes:shapes[cls].append(shapely.transform(shapely.make_valid(shape(f['geometry'])),lambda p:p*PIXEL_UM))
 trees={k:shapely.STRtree(v)for k,v in shapes.items()};rows=[]
 for r in d.itertuples():
  core=cores[r.object_name][1];peri=expanded[r.object_name].difference(core)
  nearest=trees['Lymphatic'].nearest(core.boundary)if shapes['Lymphatic']else None
  distance=core.boundary.distance(shapes['Lymphatic'][nearest])if nearest is not None else np.nan
  inds=trees['Capillary'].query(peri,predicate='intersects');area=shapely.union_all([shapes['Capillary'][i].intersection(peri)for i in inds]).area if len(inds)else 0
  assert np.isclose(peri.area,r.peri_area_um2,rtol=1e-9,atol=1e-6)
  rows.append(dict(islet_id=r.islet_id,lymphatic_boundary_distance_um=distance,peri_capillary_area_fraction=area/peri.area,peri_capillary_area_um2=area))
 d=d.merge(pd.DataFrame(rows),on='islet_id',validate='one_to_one');d['log_lymphatic_distance']=np.log1p(d.lymphatic_boundary_distance_um)
 binding={'case_id':int(case),'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'lymphatic_shapes':len(shapes['Lymphatic']),'capillary_shapes':len(shapes['Capillary']),'objects':len(d)}
 return d,binding
def main():
 spec={'hypothesis':'H3','variant':'lymphatic_distance','status':'specified_before_geometry_and_fitting','endpoint':'Peri immune cells/mm² versus log1p nearest distance from core boundary to accepted lymphatic polygon, conditional on capillary union area / peri area','model':'Within donor and physical class ordinary linear regression; response standardized across eligible objects of that class; predictors standardized within donor; intercept, distance, peri capillary area fraction. Constant control omitted; variable exposure and full rank required.','eligibility':'Current core_complete and neighborhood_complete_20, finite peri immune density; do not require nonzero immune count.','tests':'Separate alternative family for each physical class: Welch ANOVA; 3 pairwise Welch tests BH; rank counterparts separate; conditional one-sample t tests BH across ND/Aab+/T1D/all donors.','interpretation':'None; no if-then result assignment.'}
 (OUT/'h3_lymphatic_specification_before_fit.json').write_text(json.dumps(spec,indent=2)+'\n')
 source=pd.read_parquet(ROOT/'output/app_hypotheses_20261104/shared/objects.parquet');result=[];bindings=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=2)as pool:
  for d,b in pool.map(worker,sorted(source.case_id.unique())):result.append(d);bindings.append(b);print(b['case_id'],b['objects'],flush=True)
 d=pd.concat(result,ignore_index=True);d.to_parquet(OUT/'data/h3_lymphatic_objects.parquet',index=False);d.to_csv(OUT/'data/h3_lymphatic_objects.csv',index=False)
 (OUT/'audit/h3_lymphatic_geometry_bindings.json').write_text(json.dumps(bindings,indent=2)+'\n')
if __name__=='__main__':main()
