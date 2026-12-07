"""Count each retained anatomical Single once using final intra membership and endpoint eligibility."""
import hashlib
import json
from pathlib import Path
import pandas as pd

import roots
HERE=roots.KI67/'deployment'
SCHEMA="pancfloyd.single_object_membership/1"
NAMED={"Beta cell":"singles_Beta_cell","Alpha cell":"singles_Alpha_cell","Delta cell":"singles_Delta_cell","CHGA+ hormone-negative":"singles_CHGAplus_hormone-negative"}
BROAD="singles_Endocrine_subtype_undetermined"
NONENDO="singles_other_supported_lineage"
UNRESOLVED="singles_unresolved_identity"
SILENT="singles_panel_undetected"
MISSING="singles_missing_identity"
MULTI="singles_multiple_eligible_cells"
ZERO="singles_no_eligible_cells"
CATEGORIES=[*NAMED.values(),BROAD,NONENDO,UNRESOLVED,SILENT,MISSING,MULTI,ZERO]
FLAGS=["edge_adjusted_physical_eligible","edge_adjusted_nucleus_eligible"]
COLS=["assigned_core_uuid","phenotype","public_broad_class","subtype_status",*FLAGS]

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def classify(objects,membership,inventory):
    singles=objects.loc[objects.new_class.eq("EndocrineSingle"),["new_name","physical_core","reviewed_core_cells_all"]]
    assert singles.index.is_unique and inventory.index.is_unique
    memb=membership[membership.region.eq("core") & membership.endocrine_object_uuid.isin(singles.index)].set_index("cell_uuid",verify_integrity=True)
    cells=inventory.loc[memb.index,COLS]
    assert cells.assigned_core_uuid.eq(memb.endocrine_object_uuid).all()
    assert cells[FLAGS].notna().all().all() and cells[FLAGS].eq(memb[FLAGS]).all().all()
    assert (~cells.edge_adjusted_nucleus_eligible|cells.edge_adjusted_physical_eligible).all()
    counts=cells.groupby("assigned_core_uuid").agg(assigned_outlines=("phenotype","size"),eligible_cells=(FLAGS[0],"sum"),eligible_nuclei=(FLAGS[1],"sum")).reindex(singles.index,fill_value=0)
    assert singles.physical_core.eq(counts.eligible_cells).all() and singles.reviewed_core_cells_all.eq(counts.assigned_outlines).all()
    out=singles[["new_name"]].rename(columns={"new_name":"object_name"}).join(counts)
    one_ids=out.index[out.eligible_cells.eq(1)]
    one=cells[cells.edge_adjusted_physical_eligible & cells.assigned_core_uuid.isin(one_ids)].rename_axis("eligible_cell_uuid").reset_index().set_index("assigned_core_uuid",verify_integrity=True)
    out=out.join(one[["eligible_cell_uuid","phenotype","public_broad_class","subtype_status"]])
    out["category"]=pd.Series(pd.NA,index=out.index,dtype="string")
    out.loc[out.eligible_cells.eq(0),"category"]=ZERO
    out.loc[out.eligible_cells.gt(1),"category"]=MULTI
    one=out.eligible_cells.eq(1)
    endocrine=one & out.public_broad_class.eq("Endocrine").fillna(False)
    named=endocrine & out.subtype_status.eq("assigned").fillna(False)
    out.loc[named,"category"]=out.loc[named,"phenotype"].map(NAMED)
    out.loc[endocrine & out.subtype_status.eq("undetermined").fillna(False),"category"]=BROAD
    out.loc[one & out.public_broad_class.notna() & ~endocrine,"category"]=NONENDO
    unidentified=one & out.public_broad_class.isna()
    out.loc[unidentified & out.phenotype.eq("Unresolved identity").fillna(False),"category"]=UNRESOLVED
    out.loc[unidentified & out.phenotype.eq("Panel undetected").fillna(False),"category"]=SILENT
    out.loc[unidentified & out.phenotype.isna(),"category"]=MISSING
    if out.category.isna().any():raise ValueError("Unrecognized Single cell identity "+str(out.loc[out.category.isna(),["phenotype","public_broad_class","subtype_status"]].value_counts(dropna=False).to_dict()))
    return out.rename_axis("object_uuid")

def summarize(rows):
    counts=rows.category.value_counts().reindex(CATEGORIES,fill_value=0)
    assert counts.sum()==len(rows)
    physical=rows.eligible_cells.gt(0);nuclear=rows.eligible_nuclei.gt(0)
    return dict(single_census_schema=SCHEMA,**{k:int(v) for k,v in counts.items()},singles_with_eligible_cells=int(physical.sum()),singles_one_eligible_cell=int(rows.eligible_cells.eq(1).sum()),singles_with_eligible_nuclei=int(nuclear.sum()),singles_with_eligible_cells_without_eligible_nuclei=int((physical & ~nuclear).sum()))

def manifest_entry(science,stage,n):
    name="endocrine_objects_by_donor.csv"
    return dict(schema=SCHEMA,file=name,sha256=sha(stage/name),objects=int(n),typing_ready_sha256=sha(science.parent.parent/"typing/READY.json"),scientific_ready_sha256=sha(science/"READY.json"))

def current_table_file(shards,stage,tags):
    table=pd.DataFrame([json.loads((shards/(t+".json")).read_text()) for t in tags])
    assert table.single_census_schema.eq(SCHEMA).all() and table.case_id.is_unique
    assert table[CATEGORIES].sum(axis=1).eq(table.singles).all()
    dst=stage/"endocrine_objects_by_donor.csv";tmp=dst.with_suffix(".next.csv");table.to_csv(tmp,index=False);tmp.replace(dst)
    return table

def refresh_private():
    science=HERE/"scientific";stage=HERE/"analysis-source";shards=HERE/"source-shards";audit=HERE/"single-census";audit.mkdir(exist_ok=True)
    closure=json.loads((science/"final_state_verification.json").read_text());assert closure["pass"] and closure["scientific_ready_sha256"]==sha(science/"READY.json")
    ledgers=[];pending={};sources={}
    for d in closure["donors"]:
        t=d["donor"];f=t+".parquet"
        paths={k:science/k/f for k in ["objects","memberships","inventory"]}
        for k,path in paths.items():assert sha(path)==d["file_sha256"][k]
        objects=pd.read_parquet(paths["objects"],columns=["new_class","new_name","physical_core","reviewed_core_cells_all"])
        members=pd.read_parquet(paths["memberships"],columns=["region","cell_uuid","endocrine_object_uuid",*FLAGS])
        inv=pd.read_parquet(paths["inventory"],columns=COLS)
        out=classify(objects,members,inv).assign(donor=t);ledgers.append(out.reset_index())
        old=json.loads((shards/(t+".json")).read_text());base={k:v for k,v in old.items() if k in ["case_id","donor_status","tissue_area_mm2","islets","clusters","singles","islets_per_mm2","clusters_per_mm2","singles_per_mm2"]}
        assert base["singles"]==len(out) and base["islets"]==objects.new_class.eq("Islet").sum() and base["clusters"]==objects.new_class.eq("EndocrineCluster").sum()
        pending[t]={**base,**summarize(out)};sources[t]={k:d["file_sha256"][k] for k in paths}
    ledger=pd.concat(ledgers,ignore_index=True)
    assert len(pending)==20 and ledger.object_uuid.is_unique
    for t,r in pending.items():
        p=shards/(t+".json");tmp=p.with_suffix(".next");tmp.write_text(json.dumps(r,indent=2)+"\n");tmp.replace(p)
    table=current_table_file(shards,stage,sorted(pending));ledger.to_parquet(audit/"object_categories.parquet",index=False,compression="zstd")
    meta=manifest_entry(science,stage,len(ledger));rec={**meta,"donors":len(pending),"object_ledger_sha256":sha(audit/"object_categories.parquet"),"source_by_donor":sources,"totals":summarize(ledger)}
    (audit/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n");print(meta,table[CATEGORIES].sum().to_dict())

if __name__=="__main__":refresh_private()
