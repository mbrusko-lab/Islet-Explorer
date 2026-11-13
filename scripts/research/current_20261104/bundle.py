"""Verify current deliverables and package data, figures, statistics and source."""
from pathlib import Path
import ast
import hashlib
import json
import shutil
import zipfile
import pandas as pd
import numpy as np
from pypdf import PdfReader
from primary_table import ROOT,OUT

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def copy_source():
    source=OUT/"source";scriptdir=ROOT/"scripts/research"
    pending=list((scriptdir/"current_20261104").glob("*.py"))
    pending.extend(p for p in scriptdir.glob("*20261104*") if p.suffix in {".R",".py"})
    pending.extend(scriptdir/s for s in ["app_h5_20261026.R","h1_edge_eligibility_20261024.py"])
    copied=set()
    while pending:
        p=pending.pop()
        if p in copied:continue
        dest=source/p.relative_to(ROOT);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest);copied.add(p)
        if p.suffix==".py":
            for node in ast.walk(ast.parse(p.read_text())):
                mods=[a.name for a in node.names] if isinstance(node,ast.Import) else [node.module] if isinstance(node,ast.ImportFrom) and node.module else []
                for mod in mods:
                    other=scriptdir/(mod.split(".")[0]+".py")
                    if other.exists():pending.append(other)
    runtime=ROOT/"app/shiny_app/python/paga_pseudotime.py";dest=source/runtime.relative_to(ROOT)
    dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(runtime,dest)
    docs=source/"docs";(docs/"evidence").mkdir(parents=True,exist_ok=True)
    for name in ["docs/app_based_hypothesis_plan_20261026.md","docs/T1D_research_hypotheses_20261022.md","docs/evidence/pubapps_live_20261104_ui_corrections.json","docs/evidence/release_parity_pubapps_ui_corrections_20261104.json"]:
        shutil.copy2(ROOT/name,source/name)

def main():
    copy_source()
    figures=pd.read_csv(OUT/"figure_index.csv")
    tests=pd.read_csv(OUT/"primary_statistics.csv")
    prism=json.loads((OUT/"prism/validation.json").read_text())
    assert len(tests)==tests.hypothesis.nunique()==10 and tests.p_value.notna().all()
    assert prism['figures']==len(figures) and prism['numeric_roundtrip_exact'] and prism['row_identity_roundtrip_exact']
    assert sha(OUT/"prism/App_Hypotheses_plot_data.pzfx")==prism['prism_sha256']
    source_hashes=json.loads((OUT/"prism/source_hashes.json").read_text())
    assert all(sha(OUT/p)==v for p,v in source_hashes.items())
    assert all((OUT/p).is_file() for col in ['png','pdf','svg','legend'] for p in figures[col])
    parts=[p for v in figures.source_tables for p in v.split(';')]
    assert all((OUT/p).is_file() for p in parts)
    tissue=pd.read_csv(OUT/"shared/accepted_tissue_comparison.csv")
    geo=pd.read_csv(OUT/"shared/donor_source_audit.csv")
    assert len(tissue)==len(geo)==20 and tissue.same_bytes.all() and not tissue.geometry_difference_um2.any() and not geo.edge_source_vs_served_tissue_difference_um2.any()
    states=pd.read_csv(OUT/"shared/app_states.csv",float_precision="round_trip").set_index("islet_id").sort_index()
    objects=pd.read_csv(OUT/"shared/objects.csv",float_precision="round_trip").set_index("islet_id").sort_index()
    assert objects.index.equals(states.index)
    for cname in ["umap_1","umap_2","pt_rank","pseudotime","leiden_0.5"]:
        assert np.allclose(objects[cname].astype(float),states[cname].astype(float),equal_nan=True),cname
    pdf=OUT/"H1-H10_figures_and_statistics.pdf";pages=len(PdfReader(pdf).pages)
    assert pages==len(figures)+2
    layout=json.loads((OUT/"pdf_layout_validation.json").read_text());assert layout['pdf_sha256']==sha(pdf) and not layout['outside_words'] and layout['rendered_pages']==pages
    audit=pd.read_csv(OUT/"original_plan_execution_audit.csv");assert len(audit)>0 and audit.hypothesis.nunique()==10
    summary={'release':json.load(open(OUT/'shared/app_states_provenance.json'))['live_release'],'current_accepted_cells':int(geo.accepted_cells.sum()),'geometry_checks':{'tissue_outlines_matched_to_reviewed_files':len(tissue),'source_cell_and_endocrine_geometry_hashes_verified':40,'served_vs_source_tissue_difference_um2_total':float(geo.edge_source_vs_served_tissue_difference_um2.sum())},'paired_objects':len(objects),'donors':objects.case_id.nunique(),'complete_core_paired_objects':int(objects.core_complete.sum()),'complete_core_peri_embedded':int(objects.eligible_plotted.sum()),'figure_sets':len(figures),'pdf_pages':pages,'statistics':len(tests),'prism_tables':prism['tables'],'prism_exact_numeric_values':prism['numeric_values'],'execution_audit_items':len(audit),'plan_item_status_counts':audit.execution_status.value_counts().to_dict(),'pdf_sha256':sha(pdf)}
    (OUT/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    (OUT/'README.md').write_text('''# H1–H10 · 4 November 2026\n\nOpen index.html for the figures, full legends and links to exact plot data. The vector PDF book places primary statistics and measurement definitions first. primary_statistics.csv gives donor counts, observation units, tests, p-values and the ten-primary BH adjustment. Each comparison has separate supporting data and tests in its hypothesis folder. H1 also includes a subsequent Welch one-way ANOVA of mean donor slopes, with individual 95% Welch confidence intervals and BH adjustment across the three two-sided pairwise tests. See h1_h4/statistics/h1_welch_omnibus.csv and h1_h4/statistics/h1_welch_pairwise.csv. The native GraphPad Prism tables are in prism/App_Hypotheses_plot_data.pzfx. The previously approved hypothesis plan and original proposal are under source/docs. original_plan_execution_audit.csv records current execution and amendments.\n\nThe production release is pubapps-2026-11-ui-corrections-22bb011. The 20 tissue outlines match the accepted review files byte for byte, and the research and served tissue geometries have zero symmetric-difference area. The 20 cell and 20 endocrine-object geometry inputs match the production component build hashes. The app provides 3,199,606 eligible cells and 4,848 paired objects, with endpoint-specific acquisition and exposure eligibility. The acquisition audit records all 10,080 source endocrine objects including Singles. Its exposure support is based on the acquired image rectangle. See shared/edge/edge_manifest.json and shared/donor_source_audit.csv. The separate app DPT and composition populations are 1,398 and 1,392 objects.\n\nH2 and H7 use accepted structural geometry. H4 uses LGALS3-positive source-cell counts, H5 uses categorical beta presence, and H8 uses marker-positive context-cell densities. Each source definition is described in the legend and analysis specification. H9 uses four donors and one residual degree of freedom in the shared range. The 20-donor censored C-peptide sensitivity is separate from the H10 19-donor primary comparison. Branch judgments remain unassigned.\n\nThe source directory records analysis scripts for use in this repository with the production dataset and retained image components. The archive includes analysis inputs, derived records and results. Production image files and the software environment are referenced in provenance records.\n''')
    files=sorted(p for p in OUT.rglob('*') if p.is_file() and not any(x.startswith('.') or x=='__pycache__' for x in p.relative_to(OUT).parts) and p.name!='package_manifest.csv' and p.suffix!='.log')
    manifest=pd.DataFrame([{'file':str(p.relative_to(OUT)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files])
    manifest.to_csv(OUT/'package_manifest.csv',index=False)
    archive=OUT.parent/'Islet_Explorer_H1-H10_20261104.zip'
    tmp=archive.with_suffix('.partial')
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for p in [*files,OUT/'package_manifest.csv']:z.write(p,Path('Islet_Explorer_H1-H10_20261104')/p.relative_to(OUT))
    with zipfile.ZipFile(tmp) as z:
        assert z.testzip() is None and len(z.infolist())==len(files)+1
    tmp.replace(archive)
    print(json.dumps({**summary,'archive_bytes':archive.stat().st_size,'files':len(files)+1,'archive_sha256':sha(archive)},indent=2))
if __name__=="__main__":main()
