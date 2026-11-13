"""Measure the November neighborhoods using current cell IDs, outlines and labels."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import shapely
from shapely import STRtree
from shapely.affinity import scale
from shapely.geometry import shape

from app_states import ROOT,APP,OUT,sha
sys.path.insert(0,str(ROOT/"scripts/research"))
from h1_features_20261022 import geometry, density, union_local, PIXEL_UM

SOURCE=ROOT/"tmp/hypotheses_20261104_edge_inputs"
ENDO={"beta":"Beta cell","alpha":"Alpha cell","delta":"Delta cell","chga_hormone_negative":"CHGA+ hormone-negative"}
def donor_measurements(case):
    manifest=json.loads((APP/"uniform_release.json").read_text())
    feature=pd.read_csv(APP/"barlow_islet_features.csv",dtype={"case_id":str}).query("case_id == @case").set_index("islet_id")
    hood=pd.read_csv(APP/"neighborhood_metrics.csv").set_index("islet_id")
    cells=pd.read_parquet(APP/"cell_types"/f"{case}.parquet")
    flags=pd.read_parquet(OUT/"edge/cells"/f"{case}.parquet")
    assert not cells.object_id.duplicated().any() and not flags.object_id.duplicated().any()
    keeps=flags.set_index("object_id").loc[cells.object_id,"edge_analysis_eligible"].to_numpy(bool)
    e=pd.read_parquet(OUT/"edge/objects"/f"{case}.parquet").set_index("object_name")
    tag=e.image.iloc[0]
    source_context=pd.read_parquet(SOURCE/"typing/context"/f"{tag}.parquet",
                                   columns=["object_id","islet_num","qc_analysis_eligible"])
    assert set(source_context.loc[source_context.qc_analysis_eligible,"object_id"])==set(cells.object_id),tag
    region=cells.cell_region.eq("core").to_numpy()
    owner=cells.islet_name.astype("string").fillna("").to_numpy()
    assert (source_context.set_index("object_id").loc[cells.loc[region,"object_id"],"islet_num"].to_numpy()==owner[region]).all()
    labs=cells.phenotype.astype(str).to_numpy()
    immune=np.isin(labs,manifest["label_groups"]["immune"])
    pts=shapely.points(cells[["x_um","y_um"]].to_numpy());tree=STRtree(pts)
    cores,exp,tissue,invalid,path=geometry(APP,int(case))
    features=json.loads((SOURCE/"inputs/tissue"/f"{tag}.geojson").read_text())["features"]
    source_tissue=shapely.union_all([shapely.make_valid(shape(f["geometry"])) for f in features if f["properties"]["classification"]["name"]=="Tissue"])
    source_tissue=scale(source_tissue,xfact=PIXEL_UM,yfact=PIXEL_UM,origin=(0,0))
    tissue_error=tissue.symmetric_difference(source_tissue).area
    assert tissue_error < 1e-4, (case,tissue_error)
    names=list(cores)
    ex=np.asarray([exp[n] for n in names],dtype=object);etree=STRtree(ex)
    out=[]
    for name in names:
        identifier=f"{case}_{name}"
        if identifier not in feature.index:continue
        core=cores[name][1];band=exp[name].difference(core);f=feature.loc[identifier];h=hood.loc[identifier]
        raw_ci=np.flatnonzero(region & (owner==name))
        raw_pi=tree.query(band,predicate="covers");raw_pi=raw_pi[~region[raw_pi]]
        assert (len(raw_ci),len(raw_pi))==(f.total_cells_core,f.total_cells_peri),identifier
        assert (immune[raw_ci].sum(),immune[raw_pi].sum())==(h.immune_count_core,h.immune_count_peri),identifier
        ci=raw_ci[keeps[raw_ci]];pi=raw_pi[keeps[raw_pi]]
        ca=core.area;pa=band.area
        assert np.isclose(ca,e.at[name,"core_area_um2"],atol=1.e-6,rtol=1.e-8),identifier
        ic,ip=int(immune[ci].sum()),int(immune[pi].sum())
        row={"case_id":case,"islet_id":identifier,"object_name":name,"donor_status":f.donor_status,
             "object_class":f.object_class,"core_area_um2":ca,"peri_area_um2":pa,"core_perimeter_um":core.length,
             "core_distance_to_tissue_edge_um":core.distance(tissue.boundary),
             "centroid_x_um":core.centroid.x,"centroid_y_um":core.centroid.y,"tissue_area_mm2":tissue.area/1e6,
             "total_cells_core":len(ci),"total_cells_peri":len(pi),"n_cells_core":len(ci),"n_cells_peri":len(pi),
             "n_immune_core":ic,"n_immune_peri":ip,"n_immune_nearby":ic+ip,
             "immune_localization_fraction":ic/(ic+ip) if ic+ip else np.nan,
             "immune_density_core_mm2":density(ic,ca),"immune_density_peri_mm2":density(ip,pa),
             "n_endocrine_core":int(np.isin(labs[ci],list(ENDO.values())).sum())}
        for k in ["core_complete","neighborhood_complete_20","neighborhood_complete_100","neighborhood_complete_250","distance_to_image_edge_um","exclusion_reason"]:
            row[k]=e.at[name,k]
        for key,identity in ENDO.items():
            n=int((labs[ci]==identity).sum())
            assert (labs[raw_ci]==identity).sum()==f["n_core_"+identity],identifier
            row["n_"+key+"_core"]=n
            row[key+"_density_mm2"]=density(n,ca)
            row[key+"_endocrine_fraction"]=n/row["n_endocrine_core"] if row["n_endocrine_core"] else np.nan
        row["beta_presence"]=int(row["n_beta_core"]>0)
        row["n_core_CHGAplus_hormone-negative"]=row["n_chga_hormone_negative_core"]
        for lo,hi in [(20,100),(100,250)]:
            outer=core.buffer(hi);ring=outer.difference(core.buffer(lo)).intersection(tissue)
            ring=ring.difference(union_local(etree,ex,outer))
            ids=tree.query(ring,predicate="covers") if not ring.is_empty else np.array([],dtype=int)
            ids=ids[keeps[ids]]
            n=int(immune[ids].sum());prefix=f"field{lo}_{hi}"
            row[prefix+"_area_um2"]=ring.area
            row["n_immune_"+prefix]=n
            row["immune_density_"+prefix+"_mm2"]=density(n,ring.area) if row[f"neighborhood_complete_{hi}"] else np.nan
        out.append(row)
    frame=pd.DataFrame(out)
    assert len(frame)==len(feature) and frame.islet_id.is_unique
    frame.to_parquet(OUT/"per_donor"/f"{case}.parquet",index=False)
    return {"case_id":case,"paired_objects":len(frame),"accepted_cells":len(cells),
            "cell_edge_exclusions":int((~keeps).sum()),"tissue_area_mm2":tissue.area/1e6,
            "edge_source_vs_served_tissue_difference_um2":tissue_error,
            "geojson_sha256":sha(path),"cell_types_sha256":sha(APP/"cell_types"/f"{case}.parquet")}

def main():
    assert (OUT/"edge/edge_manifest.json").exists()
    (OUT/"per_donor").mkdir(exist_ok=True)
    cases=[str(x) for x in pd.read_csv(APP/"census.csv").case_id]
    with ProcessPoolExecutor(5) as pool: audit=list(pool.map(donor_measurements,cases))
    d=pd.concat([pd.read_parquet(OUT/"per_donor"/f"{c}.parquet") for c in cases],ignore_index=True)
    d=d.merge(pd.read_parquet(OUT/"app_states.parquet"),on="islet_id",validate="one_to_one")
    d["eligible_plotted"]=d.in_composition_embedding&d.core_complete&d.neighborhood_complete_20
    assert len(d)==len(pd.read_csv(APP/"barlow_islet_features.csv")) and d.case_id.nunique()==20 and d.islet_id.is_unique
    d.to_parquet(OUT/"objects.parquet",index=False);d.to_csv(OUT/"objects.csv",index=False)
    pd.DataFrame(audit).to_csv(OUT/"donor_source_audit.csv",index=False)
    counts=d.groupby(["case_id","donor_status"]).agg(paired=("islet_id","size"),core_complete=("core_complete","sum"),mapped=("eligible_plotted","sum"))
    counts.to_csv(OUT/"cohort.csv")
    print(counts.sum(),flush=True)

if __name__=="__main__":
    main()
