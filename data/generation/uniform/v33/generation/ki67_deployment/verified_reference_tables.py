"""Bind the app's accepted phenotype definitions and per-object Single census to an exact scientific generation."""
import json
from pathlib import Path
import pandas as pd
from final_state_guard import filehash
from single_object_census import CATEGORIES, summarize, manifest_entry

import roots
HERE = roots.KI67 / 'deployment'
RULES = "protein_phenotype_rules.csv"

def rules_entry(stage):
    return {"file": RULES, "sha256": filehash(stage / RULES)}

def verify(stage, science, manifest):
    receipt = json.loads((HERE / "single-census/receipt.json").read_text())
    features = manifest["single_object_census"]
    census = pd.read_csv(stage / features["file"])
    assert features == {k: receipt[k] for k in features}
    assert features == manifest_entry(science, stage, census.singles.sum())
    assert features["schema"] == "pancfloyd.single_object_membership/1"
    assert census.case_id.is_unique and len(census) == receipt["donors"] == 20
    assert (census[CATEGORIES].sum(axis=1) == census.singles).all()
    ledger_path = HERE / "single-census/object_categories.parquet"
    assert filehash(ledger_path) == receipt["object_ledger_sha256"]
    ledger = pd.read_parquet(ledger_path)
    assert ledger.object_uuid.is_unique and len(ledger) == features["objects"]
    assert summarize(ledger) == receipt["totals"]
    for donor, data in ledger.groupby("donor"):
        case_id = int(donor.rsplit("_", 1)[1])
        row = census.loc[census.case_id.eq(case_id)].iloc[0]
        for column, value in summarize(data).items():
            assert row[column] == value, (donor, column)
    assert manifest["phenotype_rule_reference"] == rules_entry(stage)
    return {p: filehash(stage / p) for p in (RULES, features["file"], "uniform_release.json")}

def bind_reviewed():
    stage = HERE / "analysis-source"
    science = HERE / "scientific"
    receipt = json.loads((HERE / "single-census/receipt.json").read_text())
    path = stage / "uniform_release.json"
    manifest = json.loads(path.read_text())
    assert manifest["typing_ready_sha256"] == filehash(HERE.parent / "typing/READY.json")
    assert manifest["scientific_ready_sha256"] == filehash(science / "READY.json")
    manifest["single_object_census"] = manifest_entry(science, stage, receipt["objects"])
    manifest["phenotype_rule_reference"] = rules_entry(stage)
    verify(stage, science, manifest)
    tmp = path.with_suffix(".reviewed.partial")
    tmp.write_text(json.dumps(manifest, indent=2) + "\n")
    tmp.replace(path)
    print(json.dumps(verify(stage, science, manifest)), flush=True)

if __name__ == "__main__":
    bind_reviewed()
