"""Count each retained anatomical Single once using final intra membership and endpoint eligibility.

Under the served object rule this is census schema 1. Under the QC-endocrine object rule (object_calls.py) every
counted Single holds exactly one cell, a QC-passing intra cell of the four endocrine types, which gives the Single its
type: schema 2 counts the Singles by that type and splits them by whether that cell passes the 5 µm edge inset.
Objects cut by the acquisition edge are not counted.
"""
import hashlib
import json
from pathlib import Path
import pandas as pd

import roots
import object_calls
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
SCHEMA_V2="pancfloyd.single_object_membership/2"
EDGE_SPLIT=["singles_endocrine_cell_edge_eligible","singles_endocrine_cell_edge_excluded"]

def schema():
    return SCHEMA if object_calls.served() else SCHEMA_V2

def categories():
    return CATEGORIES if object_calls.served() else list(NAMED.values())

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def classify(objects,membership,inventory):
    if not object_calls.served():return classify_typed(objects,membership,inventory)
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

def classify_typed(objects,membership,inventory):
    """Schema 2: each Single's type is that of its one QC-passing endocrine intra cell, counted before the edge inset."""
    singles=objects.loc[objects.new_class.eq("EndocrineSingle"),["new_name","physical_core","reviewed_core_cells_all"]]
    assert singles.index.is_unique and inventory.index.is_unique
    # Only counted Singles are served (an object cut by the acquisition edge is not), and a Single holds one cell.
    counted=object_calls.calls().counted_class.reindex(singles.index)
    if not counted.eq("EndocrineSingle").fillna(False).all():raise ValueError("The census was given a Single that is not counted")
    if not singles.reviewed_core_cells_all.eq(1).all():raise ValueError("A Single holds more than one cell: "+str(singles.loc[singles.reviewed_core_cells_all.ne(1),"new_name"].head().tolist()))
    memb=membership[membership.region.eq("core") & membership.endocrine_object_uuid.isin(singles.index)].set_index("cell_uuid",verify_integrity=True)
    cells=inventory.loc[memb.index,[*COLS,"qc_typing_eligible"]]
    assert cells.assigned_core_uuid.eq(memb.endocrine_object_uuid).all()
    assert cells[FLAGS].notna().all().all() and cells[FLAGS].eq(memb[FLAGS]).all().all()
    counts=cells.groupby("assigned_core_uuid").agg(assigned_outlines=("phenotype","size"),eligible_cells=(FLAGS[0],"sum"),eligible_nuclei=(FLAGS[1],"sum")).reindex(singles.index,fill_value=0)
    assert singles.physical_core.eq(counts.eligible_cells).all() and singles.reviewed_core_cells_all.eq(counts.assigned_outlines).all()
    passed=cells.qc_typing_eligible.astype("boolean").fillna(False).astype(bool)
    qualifying=cells.loc[passed & cells.phenotype.isin(list(NAMED))]
    per=qualifying.assigned_core_uuid.value_counts().reindex(singles.index,fill_value=0)
    if not per.eq(1).all():raise ValueError("A Single does not hold exactly one QC-passing endocrine intra cell: "+str(per[per.ne(1)].head().to_dict()))
    one=qualifying.rename_axis("endocrine_cell_uuid").reset_index().set_index("assigned_core_uuid",verify_integrity=True)
    out=singles[["new_name"]].rename(columns={"new_name":"object_name"}).join(counts).join(one[["endocrine_cell_uuid","phenotype",*FLAGS]])
    out["category"]=out.phenotype.map(NAMED).astype("string")
    assert out.category.notna().all()
    return out.rename_axis("object_uuid")

def summarize(rows):
    if not object_calls.served():
        counts=rows.category.value_counts().reindex(list(NAMED.values()),fill_value=0)
        assert counts.sum()==len(rows)
        # An object reaching the image edge is not counted (owner, 2026-12-08), so every counted Single's cell lies
        # inside the 5 µm inset of the image field: physically eligible once it passes cell QC.
        edge=rows[FLAGS[0]].astype(bool)
        if not edge.all():raise ValueError("A counted Single's cell lies within the 5 µm edge inset: "+str(rows.index[~edge][:5].tolist()))
        return dict(single_census_schema=SCHEMA_V2,**{k:int(v) for k,v in counts.items()},
                    singles_endocrine_cell_edge_eligible=int(edge.sum()),singles_endocrine_cell_edge_excluded=int((~edge).sum()))
    counts=rows.category.value_counts().reindex(CATEGORIES,fill_value=0)
    assert counts.sum()==len(rows)
    physical=rows.eligible_cells.gt(0);nuclear=rows.eligible_nuclei.gt(0)
    return dict(single_census_schema=SCHEMA,**{k:int(v) for k,v in counts.items()},singles_with_eligible_cells=int(physical.sum()),singles_one_eligible_cell=int(rows.eligible_cells.eq(1).sum()),singles_with_eligible_nuclei=int(nuclear.sum()),singles_with_eligible_cells_without_eligible_nuclei=int((physical & ~nuclear).sum()))

def manifest_entry(science,stage,n):
    name="endocrine_objects_by_donor.csv"
    return dict(schema=schema(),file=name,sha256=sha(stage/name),objects=int(n),typing_ready_sha256=sha(science.parent.parent/"typing/READY.json"),scientific_ready_sha256=sha(science/"READY.json"))

def current_table_file(shards,stage,tags):
    table=pd.DataFrame([json.loads((shards/(t+".json")).read_text()) for t in tags])
    assert table.single_census_schema.eq(schema()).all() and table.case_id.is_unique
    assert table[categories()].sum(axis=1).eq(table.singles).all()
    if not object_calls.served():
        assert table[EDGE_SPLIT].sum(axis=1).eq(table.singles).all()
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
