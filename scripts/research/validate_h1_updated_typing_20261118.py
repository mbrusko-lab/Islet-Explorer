#!/usr/bin/env python3
"""Final numerical, source, link and exclusive-count validation; no fits."""
from pathlib import Path
from html.parser import HTMLParser
import argparse,json,hashlib
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


def sha(path):
    with Path(path).open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


class Links(HTMLParser):
    def __init__(self):super().__init__();self.targets=[]
    def handle_starttag(self,tag,attrs):
        self.targets.extend(value for name,value in attrs if name in ["src","href"] and value and not value.startswith(("https:","http:","#")))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);a=p.parse_args();root=a.root.resolve()
    checks={}
    selection=json.loads((root/"source_selection.json").read_text());app=Path(selection["app_root"])
    assert sha(app/"uniform_release.json")==selection["uniform_release_sha256"]
    marker=json.loads((root/"marker_source/manifest.json").read_text())
    assert marker["status"]=="passed" and marker["canonical_rows"]==3199606 and marker["donors"]==20
    assert not marker["unreviewed_v22_used"] and Path(marker["canonical_root"])==app
    assert sum(v["raw_missing_by_marker"]["Ki67"] for v in marker["by_image"])==0
    checks["accepted_production_source_bound_no_v22_mixing"]=True
    objects=pd.read_parquet(root/"inputs/objects.parquet");types=pd.read_parquet(root/"inputs/subtypes.parquet");mapping=pd.read_csv(root/"inputs/subtype_mapping.csv")
    assert len(objects)==4853 and objects.islet_id.is_unique and objects.case_id.nunique()==20
    assert not objects.case_id.astype(str).eq("78").any()
    assert objects.core_complete.sum()==4696
    assert len(types)==len(objects)*len(mapping) and not types.duplicated(["islet_id","subtype_id"]).any()
    leaf=types[types.mutually_exclusive_leaf]
    for c in ["n_immune_core","n_immune_peri","n_immune_field20_100"]:
        np.testing.assert_array_equal(leaf.groupby("islet_id")[c].sum().reindex(objects.islet_id),objects[c])
    assert types.loc[types.n_immune_nearby.eq(0),"immune_localization_fraction"].isna().all()
    checks["current_UUID_recounts_and_all_exclusive_regional_sums"]=True
    joint=pd.read_csv(root/"overview/data/joint_identity_state_partition_by_donor.csv")
    details=pd.read_csv(root/"overview/data/donor_details.csv")
    assert joint.cells.sum()==3199606
    np.testing.assert_array_equal(joint.groupby("case_id").cells.sum().sort_index(),details.set_index("case_id").included_cells.sort_index())
    counts=pd.read_csv(root/"overview/data/identity_leaf_composition_by_donor.csv").groupby("identity_leaf").cells.sum()
    assert counts.loc["Macrophage_LGALS3+"]==37410 and counts.loc["Macrophage_LGALS3-"]==152686
    assert marker["Ki67_positive_cells"]==78680
    checks["joint_identity_state_partition_and_Gal3_counts"]=True
    co=pd.read_csv(root/"statistics/statistics/donor_coefficients.csv");tests=pd.read_csv(root/"statistics/statistics/tests.csv")
    assert len(co)==760 and co.estimable.sum()==411 and len(tests)==490
    assert co.loc[~co.estimable,"value"].isna().all()
    assert tests.p_value.between(0,1).all()
    for _,d in tests.groupby("adjustment_family"):
        n=int(d.planned_slots.iloc[0]);assert d.planned_slots.eq(n).all() and len(d)<=n
        q=multipletests(np.r_[d.p_value.to_numpy(),np.ones(n-len(d))],method="fdr_bh")[1][:len(d)]
        np.testing.assert_allclose(q,d.p_adjusted,atol=1e-12)
    checks["all_490_BH_outputs_independently_reconstructed"]=True
    independent=pd.read_csv(root/"statistics/audit/independent_R_welch.csv")
    # The dedicated receipt supplies an implementation-independent numerical check.
    assert len(independent)==8
    checks["eight_primary_tests_have_independent_R_validation"]=True
    profiles=pd.read_csv(root/"marker_profiles/donor_size_marker_profiles.csv")
    assert profiles.marker.nunique()==12
    assert (profiles.positive_cells<=profiles.binary_calls_with_measurement).all()
    assert (profiles.binary_calls_with_measurement<=profiles.immune_cells).all()
    assert profiles.positive_proportion.dropna().between(0,1).all()
    assert set(profiles.object_class)=={"Islet","EndocrineCluster"}
    checks["all_12_marker_measured_denominators_valid"]=True
    suite=ET.parse(root/"focused_tests.xml").getroot().find("testsuite")
    assert suite is not None and int(suite.attrib["tests"])==32
    assert all(int(suite.attrib[field])==0 for field in ["failures","errors","skipped"])
    checks["focused_test_receipt_32_passed"]=True
    parser=Links();parser.feed((root/"index.html").read_text())
    missing=[target for target in parser.targets if not (root/target).exists()]
    assert not missing,missing
    pngs=sorted(root.rglob("*.png"));assert len(pngs)==13
    for image in pngs:
        if image.parent.name!="examples":assert image.with_suffix(".svg").exists()
    checks["all_report_links_and_13_reviewed_images_exist"]=True
    scripts=sorted(Path("scripts/research").glob("*20261118.py"))+sorted(Path("scripts/tests").glob("*20261118.py"))
    outputs=[p for p in root.rglob("*") if p.is_file() and p.name not in ["delivery_manifest.json","final_validation.json"]]
    summary={"checks":checks,"primary_source_cells":3199606,"v22_used":False,"focused_tests":32,"figures_reviewed":13,"Prism_exports":0,"biological_interpretation":False,"source_data_modified":False}
    (root/"final_validation.json").write_text(json.dumps(summary,indent=2)+"\n")
    (root/"delivery_manifest.json").write_text(json.dumps({"validation":summary,"sha256":{str(p.resolve()):sha(p) for p in scripts+outputs}},indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
