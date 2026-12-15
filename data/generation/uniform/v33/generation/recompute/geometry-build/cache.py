"""Pack changed donor sources with the standard release read/write settings and reopen every geometry."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
import roots
from build_geometry_sources import BASE,CACHE,COUNTS,GSON,HERE,OLD,RUN,SCI,LAYERS,plan,read,share,sha,write_json
import object_calls
import numpy as np
import pandas as pd
import shapely

BUILDER = roots.checkout_path(
    RUN/"app-source",
    "data/generation/build_release_data.R",
    "scripts/build_release_data.R",
)
GP = CACHE/"geometry"


def unpack(blob):
    assert blob[:2] == b"GP"
    envelope = (blob[3] >> 1) & 7
    return blob[{0:8,1:40,2:56,3:56,4:72}[envelope]:]


def pack(tag):
    r=read(COUNTS/(tag+".json"));case=r["case_id"]
    path=GP/(case+".gpkg")
    if r["gson_sha256"] != r["baseline_gson_sha256"]:
        tmp=path.with_suffix(".writing.gpkg")
        if tmp.exists():
            raise RuntimeError("Partial cache from a different invocation: "+str(tmp))
        subprocess.run(["Rscript",str(roots.CODE/"recompute/geometry-build/pack_donor.R"),str(BUILDER),str(GSON/(case+".geojson.gz")),str(tmp)],check=True)
        tmp.replace(path)
    else:
        assert r["gson_sha256"] == r["baseline_gson_sha256"]
        share(OLD/"geometry"/path.name,path)
    print("packed",tag,flush=True)


def audit(tag):
    r=read(COUNTS/(tag+".json"));case=r["case_id"]
    g=GP/(case+".gpkg")
    # The cache holds the served (counted) objects: an object cut by the acquisition edge is not served.
    geometry=pd.read_parquet(SCI/"geometry"/(tag+".parquet")).drop(index=r.get("acquisition_edge_cut",[])).sort_index()
    native=pd.read_csv(BASE/"native-structures"/(tag+".tsv.gz"),sep="\t").set_index("object_id",verify_integrity=True)
    props=pd.read_parquet(HERE/"receipts"/(tag+".properties.parquet"))
    structural_keys=set(native.index)
    seen=set();counts={}
    compare_native_ids=[];compare_native_wkb=[]
    with sqlite3.connect(f"file:{g}?mode=ro",uri=True) as db:
        assert list(db.execute("pragma quick_check")) == [("ok",)]
        assert db.execute("select count(*) from gpkg_extensions where extension_name='gpkg_rtree_index' and table_name='segmentation'").fetchone() == (1,)
        current=db.execute("SELECT count(*),count(DISTINCT id) FROM segmentation").fetchone()
        assert current[0] == current[1] == r["shapes"]+r["objects"]+r["bands"]
        for key,name,cls,layer,parent,uid,n_assigned,complete,flag,reason,blob in db.execute(
                "select id,name,object_class,classification,parent_core_uuid,qupath_object_id,assigned_instanseg_cells,core_complete,endocrine_evidence_review_flag,endocrine_evidence_review_reason,geom from segmentation"):
            assert key not in seen
            seen.add(key)
            layer=json.loads(layer)["name"]
            counts[layer]=counts.get(layer,0)+1
            wkb=unpack(blob)
            if key in structural_keys:
                assert pd.isna(name) and pd.isna(cls) and pd.isna(parent) and pd.isna(uid)
                assert native.at[key,"structure"]==layer
                if wkb.hex().upper() != native.at[key,"wkb"].upper():
                    compare_native_ids.append(key);compare_native_wkb.append(wkb)
                continue
            has_peri = key.endswith("_exp20um")
            obj=key.removesuffix("_exp20um")
            assert cls==geometry.at[obj,"new_class"] and name==geometry.at[obj,"new_name"]+("_exp20um" if has_peri else "")
            intra=shapely.from_wkb(geometry.at[obj,"core_wkb"])
            if has_peri:
                assert layer=="IsletExpanded" and parent==obj and uid is None and cls!="EndocrineSingle"
                expected=shapely.from_wkb(geometry.at[obj,"core_plus_peri_wkb"]).union(intra)
            else:
                assert uid==key and parent is None and layer==("EndocrineSingle" if cls=="EndocrineSingle" else "Islet")
                assert n_assigned==props.at[obj,"assigned_instanseg_cells"] and complete==props.at[obj,"core_complete"] and flag==props.at[obj,"endocrine_evidence_review_flag"]
                expected_reason=props.at[obj,"endocrine_evidence_review_reason"]
                assert (reason is None and pd.isna(expected_reason)) or reason==expected_reason
                expected=intra
            assert shapely.from_wkb(wkb).equals(expected), (tag,key)
    owners=geometry.index[geometry.new_class.ne("EndocrineSingle")]
    assert seen == structural_keys | set(geometry.index) | set(owners+"_exp20um")
    assert all(uid not in seen and uid+"_exp20um" not in seen for uid in r["retired"]+r.get("unclassed",[])+r.get("acquisition_edge_cut",[]))
    for i in range(0,len(compare_native_ids),2000):
        ids=compare_native_ids[i:i+2000]
        actual=shapely.from_wkb(compare_native_wkb[i:i+2000])
        expected=shapely.from_wkb(native.loc[ids,"wkb"].to_numpy())
        same=shapely.equals_exact(actual,expected,0,normalize=True)
        if not same.all():
            assert shapely.equals(actual[~same],expected[~same]).all(),(tag,np.asarray(ids)[~same])
    assert len(structural_keys)==r["shapes"] and set(native.structure)==set(LAYERS)|{"Tissue"}
    write_json(HERE/"receipts"/(tag+".cache.json"), dict(case_id=case,donor=tag,gpkg_sha256=sha(g),
         source_gson_sha256=r["gson_sha256"],source_geometry_sha256=r["source_geometry_sha256"],
         features=current[0],layer_counts=counts,verified_structure_features=len(structural_keys),exact_native_wkb=len(structural_keys)-len(compare_native_ids),
         full_geometry_comparisons=len(compare_native_ids),native_masks=len(r["native_masks"]),numeric_endocrine_geometry_matches=r["objects"]+r["bands"],
         source_component_receipt_sha256=sha(COUNTS/(tag+".json")),reused_baseline_cache=g.samefile(OLD/"geometry"/g.name)))
    print("audited",tag,current[0],flush=True)


def seal():
    sourcehash=[];records=[];art=[]
    source_proto=read(OLD/"manifest.json")["artifacts"]["geometry"]
    pg=OLD/"geometry"
    oldhash="\n".join(p.name+"  "+sha(p) for p in sorted(pg.glob("*.gpkg")))
    assert hashlib.sha256(oldhash.encode()).hexdigest()==source_proto["sha256"]
    for f in sorted(GP.glob("*.gpkg")):
        tag=next(t for t in read(RUN/"recompute_input.json")["donor_census_expected"] if t.endswith("_"+f.stem))
        r=read(COUNTS/(tag+".json"));a=read(HERE/"receipts"/(tag+".cache.json"))
        assert r["gson_sha256"]==a["source_gson_sha256"]==sha(GSON/(f.stem+".geojson.gz"))
        assert a["gpkg_sha256"]==sha(f)
        assert a["source_component_receipt_sha256"]==sha(COUNTS/(tag+".json"))
        columns = {"reviewed_core_cells_all":"assigned_instanseg_cells","corrected_core_complete":"core_complete",
                   "endocrine_evidence_review_flag":"endocrine_evidence_review_flag","endocrine_evidence_review_reason":"endocrine_evidence_review_reason"}
        feature_path=SCI/"objects"/(tag+".parquet")
        feature=pd.read_parquet(feature_path,columns=list(columns)).rename(columns=columns).drop(index=r.get("acquisition_edge_cut",[])).sort_index()
        props=pd.read_parquet(HERE/"receipts"/(tag+".properties.parquet")).sort_index()
        assert feature.index.tolist()==props.index.tolist()
        for col in columns.values():
            assert (props[col].eq(feature[col]) | (props[col].isna() & feature[col].isna())).all(),(tag,col)
        a["official_objects_sha256"]=sha(feature_path)
        anatomy=SCI/"anatomy_receipts"/(tag+".json")
        masks=read(anatomy)["structure_masks_sha256"]
        assert masks=={k:v["file_sha256"] for k,v in r["native_masks"].items()},tag
        a["scientific_anatomy_receipt_sha256"]=sha(anatomy)
        records.append(a)
        art.append(f.name+"  "+a["gpkg_sha256"])
        sourcehash.append(dict(path="gson/"+f.stem+".geojson.gz",bytes=(GSON/(f.stem+".geojson.gz")).stat().st_size,sha256=r["gson_sha256"]))
    owners=object_calls.counted_owners()
    assert len(records)==20 and sum(r["layer_counts"]["IsletExpanded"] for r in records)==owners
    verify = dict(gpkg_donors=20, native_masks=sum(r["native_masks"] for r in records),
        native_structure_features=sum(r["verified_structure_features"] for r in records),
        retained_islets_and_clusters=owners,changed_peri_boundaries=sum(len(read(COUNTS/(r["donor"]+".json"))["updated_peri"]) for r in records),
        excluded_clusters=sum(len(read(COUNTS/(r["donor"]+".json"))["retired"]) for r in records),
        gpkg_reused_donors=sum(r["reused_baseline_cache"] for r in records),baseline_runtime_geometry_tree_sha256=source_proto["sha256"],
        donor_receipts=records,spatial_delta_sha256=sha(RUN/"spatial_delta/verification.json"))
    if object_calls.served():
        assert (verify["native_masks"],verify["changed_peri_boundaries"],verify["excluded_clusters"],verify["gpkg_reused_donors"])==(100,7,12,12)
    else:
        # The spatial delta lists every Islet and Cluster whose band changed, in the scientific tables. An object cut
        # by the acquisition edge keeps its band there (a neighbour's class change can change it) but is not served,
        # so the served receipts list the other objects only.
        contours=pd.read_parquet(RUN/"spatial_delta/surviving_peri_contours.parquet",columns=["donor","object_uuid"])
        edge={uid for r in records for uid in object_calls.edge_cut(r["donor"])}
        served_contours=set(contours.object_uuid[~contours.object_uuid.isin(edge)])
        updated={uid for r in records for uid in read(COUNTS/(r["donor"]+".json"))["updated_peri"]}
        assert updated==served_contours,(len(updated-served_contours),len(served_contours-updated))
        assert (verify["native_masks"],verify["changed_peri_boundaries"],verify["excluded_clusters"])==(100,len(served_contours),12)
        verify.update(object_call_sha256=object_calls.receipt_sha256(),unclassed_objects=sum(len(read(COUNTS/(r["donor"]+".json"))["unclassed"]) for r in records),
                      acquisition_edge_cut_objects=len(edge),edge_cut_changed_peri_boundaries=int(contours.object_uuid.isin(edge).sum()))
    write_json(HERE/"verification.json",verify)
    tree=dict(type="tree",relative_path="geometry",sha256=hashlib.sha256("\n".join(art).encode()).hexdigest(),
            file_count=len(records),bytes=sum(p.stat().st_size for p in GP.glob("*.gpkg")),startup_verify=True,
            feature_counts={r["case_id"]:r["features"] for r in records})
    write_json(CACHE/"manifest.json",dict(artifacts={"geometry":tree},canonical_sources=sourcehash,
        independent_geometry_verification_sha256=sha(HERE/"verification.json")))


if __name__=="__main__":
    pa=argparse.ArgumentParser()
    pa.add_argument("stage",choices=["pack","audit","seal"])
    pa.add_argument("tags",nargs="*")
    pa.add_argument("--workers",type=int,default=8)
    args=pa.parse_args()
    GP.mkdir(exist_ok=True,parents=True)
    if args.stage=="seal":
        seal()
    else:
        tags=args.tags or sorted(read(RUN/"recompute_input.json")["donor_census_expected"])
        with ProcessPoolExecutor(args.workers) as workers:
            list(workers.map(pack if args.stage=="pack" else audit,tags))
