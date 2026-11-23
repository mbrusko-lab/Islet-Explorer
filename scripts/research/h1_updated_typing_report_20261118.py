#!/usr/bin/env python3
"""Assemble the bound H1 continuation report; no model fitting or source edits."""
from pathlib import Path
import argparse
import json
import html
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GROUPS=["ND","Aab+","T1D"]
COLORS={"ND":"#3778a8","Aab+":"#c26736","T1D":"#34854f"}


def beta_absent(root):
    d=pd.read_csv(root/"statistics/statistics/donor_values.csv")
    d=d[(d.subtype_id=="all_immune")&(d.variant=="beta_absent")]
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.5))
    for ax,endpoint,label,factor in [(axes[0],"immune_density_core_mm2","Core immune cells/mm²",1),(axes[1],"immune_localization_fraction","Core / (core + peri) immune cells (%)",100)]:
        z=d[d.endpoint==endpoint]
        extent=[0.]
        for i,group in enumerate(GROUPS):
            part=z[z.donor_status==group];values=part.value.dropna().to_numpy(float)*factor
            if not len(values):continue
            mean=values.mean();ci=stats.t.ppf(.975,len(values)-1)*stats.sem(values) if len(values)>1 else np.nan
            ax.scatter(i+np.linspace(-.10,.10,len(values)),values,color=COLORS[group],s=30)
            ax.errorbar(i+.17,mean,yerr=ci,fmt="_",ms=14,capsize=3,color="#222222")
            extent.extend([*values,mean-ci,mean+ci])
        lo,hi=min(extent),max(extent);span=max(hi-lo,1.)
        ax.set(xticks=range(3),xticklabels=GROUPS,ylabel=label,ylim=(lo-.08*span,hi+.17*span))
        for i,group in enumerate(GROUPS):
            part=z[z.donor_status==group]
            observed=part[np.isfinite(part.value)]
            ax.text(i,hi+.08*span,f"n={observed.case_id.nunique()}",ha="center",fontsize=9)
        ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("Immune measurements in islets without accepted Beta cells",fontsize=14)
    fig.tight_layout(rect=[0,0,1,.93])
    dest=root/"statistics/figures/beta_absent_immune_measurements"
    for ext in ["png","svg"]:fig.savefig(dest.with_suffix("."+ext),dpi=180,facecolor="white")
    plt.close(fig)
    dest.with_name(dest.name+"_legend.txt").write_text("Each dot is one donor's arithmetic object mean among physical Islets without accepted Beta cells. Black marks show equal-donor means and 95% t intervals. Density uses core-complete objects, including observed zero immune counts; fraction additionally requires complete 20 µm support and a nonzero core+peri immune pool. Neither endpoint requires a 100 µm field. Density: 397 objects / 18 donors (ND 5, Aab+ 7, T1D 6); fraction: 383 objects / 18 donors. Exact counts, values and Welch/rank comparisons are saved in the source statistics tables. No pairwise Welch comparison meets its BH threshold, so no asterisk is drawn. No biological interpretation or Prism exports.\n")


def figure(path,title,legend=None):
    caption=title
    if legend and legend.exists():caption+=" "+legend.read_text().strip()
    return f'<figure><a href="{html.escape(path)}"><img src="{html.escape(path)}" alt="{html.escape(title)}"></a><figcaption>{html.escape(caption)}</figcaption></figure>'


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);a=p.parse_args();root=a.root.resolve()
    selection=json.loads((root/"source_selection.json").read_text())
    marker_manifest=json.loads((root/"marker_source/manifest.json").read_text())
    if marker_manifest["canonical_rows"]!=3199606 or marker_manifest["unreviewed_v22_used"] or not marker_manifest["source_is_current_accepted_production"]:
        raise ValueError("This dated report narrative is bound to the accepted production source, not the v22 rebuild")
    beta_absent(root)
    tests=pd.read_csv(root/"statistics/statistics/tests.csv")
    primary=tests[(tests.scope=="Broad immune")&(tests.variant=="field_adjusted")&(tests.test.isin(["Welch ANOVA","Welch t-test"]))]
    table=primary[["object_class","test","comparison","p_value","p_adjusted"]].copy()
    table.columns=["Physical object","Test","Comparison","p","BH q"]
    for c in ["p","BH q"]:table[c]=table[c].map(lambda x:f"{x:.6g}")
    group=pd.read_csv(root/"statistics/statistics/group_means.csv")
    group=group[(group.subtype_id=="all_immune")&(group.variant=="field_adjusted")][["object_class","donor_status","n_donors","mean","lower","upper"]]
    group.columns=["Physical object","Disease","Donors with an estimable slope","Mean slope","95% CI lower","95% CI upper"]
    for c in group.columns[3:]:group[c]=group[c].map(lambda x:f"{x:.3f}")
    inventory=pd.read_csv(root/"size_profiles/physical_class_size_inventory.csv")
    inventory.columns=["Physical object","Equivalent core diameter","Source objects","Core-complete objects"]
    body=["""<h1>Immune localization with the published Gal3 typing update</h1>
<p class="date">18 November 2026 · 20 donors · source-bound recounts and established statistical methods</p>
<div class="notice"><strong>Scientific input:</strong> the currently accepted public-app data, with <strong>3,199,606 cells</strong> and the November 16 Gal3-positive/Gal3-negative macrophage mapping. The separate <strong>v22 rebuild (2,790,004 cells)</strong> is recorded as awaiting owner review and is <strong>not used</strong> here. Its additional QC and interior-signal changes must not be attributed to this report.</div>
<p>The continuation recalculates cell counts from persistent IDs, keeps physical islets and endocrine clusters separate, retains calibrated binary Ki67 calls, and supplies immune-type and marker profiles across geometric sizes. The primary broad-immune disease comparisons give <strong>BH q=0.0665 for islets</strong> and <strong>q=0.5423 for clusters</strong>. No biological interpretation, quantitative INS endpoint, source-data change, or Prism export is made.</p>
<h2>1. Current dataset and counting</h2>
<p>The source contains 7 ND, 7 Aab+ and 6 T1D donors. Each cell occupies one canonical identity leaf and one joint identity-by-Ki67 category. The seven immune leaves include hematopoietic CD45+, unresolved T cells, CD8a T cells, CD4 T cells, B cells, and two macrophage categories. There are <strong>37,410 Gal3-positive</strong> and <strong>152,686 Gal3-negative macrophages</strong>; CD4 is not a macrophage subtype. Broad immune and pooled macrophage totals are reference sums, never additional stacked categories.</p>""",
          figure("overview/figures/cohort_cell_type_overview.png","Complete cohort and donor-balanced cell-type proportions.",root/"overview/figures/cohort_cell_type_overview_legend.txt"),
          figure("overview/figures/immune_identity_ki67_overview.png","Immune identities and delivered binary nuclear Ki67 calls.",root/"overview/figures/immune_identity_ki67_overview_legend.txt"),
          """<p>The marker replay verifies all 3,199,606 current IDs and all 20 source/calibration bindings. For all 30 accepted markers, positive-call group counts and Ki67 group counts exactly match the served data by donor, original phenotype and region. Nuclear Ki67 has no missing raw measurements in this source; its <strong>78,680 positive calls</strong> match canonical, raw-threshold replay and original identity records exactly. Marker-positive profiles are overlapping attributes and do not create extra identity categories. ColIV remains structural and receives no invented positive-cell flag.</p>
<h2>2. Visible measurement foundations</h2>
<p>These two pre-existing examples from donor 6533 were selected nearest the median core area within Beta-present and Beta-absent eligible islets, before the present subtype comparison. They are reused unchanged after geometry, canonical-source hashes, all displayed counts and region-area checks passed. CD45 is red, CHGA green, DAPI blue; the core boundary is yellow, the 0–20 µm peri boundary cyan, and the 20–100 µm independent surrounding field lilac. White rings mark accepted immune centroids; green rings mark accepted Beta centroids. Image intensities are display-only.</p><div class="examples">""",
          figure("examples/beta_positive_chga_regions_cells.png","Beta-present islet: 6533_Islet_63. Core Beta cells: 60; core immune: 27; peri immune: 36; independent-field immune: 81."),
          figure("examples/beta_absent_chga_regions_cells.png","Beta-absent islet: 6533_Islet_46. Core Beta cells: 0; core immune: 2; peri immune: 12; independent-field immune: 76."),
          """</div><p>All 4,853 physical objects are reconstructed from current IDs and verified geometry. <strong>157 incomplete cores are withheld</strong>: 79 islets and 78 clusters. No additional current canonical cell fails the explicit cached acquisition-edge cell check. The 20/100 µm support flags retain the previously established one-source-pixel-area allowance; substantive core-damage flags are unchanged. Current outcomes, immune counts, regional fields and denominators are recounted rather than inherited from old analyses.</p>
<h2>3. Size, identity and binary state profiles</h2>
<p>Equivalent diameter is √(4×core area/π), using &lt;50, 50–&lt;100, and ≥100 µm bins. Size and Ki67 results below are descriptive. There are <strong>1,389 core-complete islets</strong> and <strong>3,307 core-complete clusters</strong>. All clusters in this dataset are &lt;50 µm; the larger cluster bins are empty, not measured zeros.</p>""",
          inventory.to_html(index=False,border=0),
          figure("size_profiles/immune_types_size_islet.png","Islet immune composition and absolute density by size.",root/"size_profiles/immune_types_size_islet_legend.txt"),
          figure("size_profiles/immune_types_size_endocrinecluster.png","Cluster immune composition and absolute density by size.",root/"size_profiles/immune_types_size_endocrinecluster_legend.txt"),
          figure("size_profiles/ki67_size_identity_islet.png","Islet Ki67 profiles by identity and size.",root/"size_profiles/ki67_size_identity_islet_legend.txt"),
          figure("size_profiles/ki67_size_identity_endocrinecluster.png","Cluster Ki67 profiles by identity and size.",root/"size_profiles/ki67_size_identity_endocrinecluster_legend.txt"),
          """<h2>4. All immune-associated markers</h2>
<p>CD45, CD3e, CD8a, CD4, CD20, CD68, CD163, HLADR, CD35, LGALS3, CD44 and VIM are included. Existing per-image typing/display thresholds are replayed; the old common 0.10 threshold is not introduced. IDs connect marker calls to the same counted cells. Profile denominators include measured cells only, and peri IDs are deduplicated within donor×physical class×size×compartment. A cell may be present in different spatial bins; these profiles are not added to a donor census. Core profiles require core completeness; peri profiles also require 20 µm support.</p>""",
          figure("marker_profiles/islet_immune_marker_profiles.png","Islet immune-marker profiles.",root/"marker_profiles/islet_immune_marker_profiles_legend.txt"),
          figure("marker_profiles/cluster_immune_marker_profiles.png","Cluster immune-marker profiles.",root/"marker_profiles/cluster_immune_marker_profiles_legend.txt"),
          """<h2>5. Established donor-level comparisons</h2>
<p>The latest November 6 method is preserved. In Beta-present, type-exposed objects, each donor receives an ordinary regression of Beta density (cells/mm²) on immune core/(core+peri) allocation (in percentage points) and log1p(independent 20–100 µm immune density). One coefficient per donor enters disease comparisons. Physical islets and clusters are separate. The coefficient is not a correlation or a rate ratio. This model and population differ from the historical October Poisson analysis.</p>
<p>Welch ANOVA and pairwise Welch tests compare donor coefficients. Primary broad-immune families contain 2 physical-class omnibus and 6 pairwise slots separately. Secondary leaf comparisons retain 14 omnibus and 42 pairwise slots, with test type and adjusted/unadjusted variants separate. Unsupported tests retain missing values; family sizes are not reduced after observing support. Size/state profiles introduce no new inferential family.</p>""",
          group.to_html(index=False,border=0),
          figure("statistics/figures/immune_location_donor_associations.png","Broad immune localization and Beta density.",root/"statistics/figures/immune_location_donor_associations_legend.txt"),
          table.to_html(index=False,border=0),
          figure("statistics/figures/macrophage_location_donor_associations.png","Gal3 macrophage comparisons in Beta-containing islets.",root/"statistics/figures/macrophage_location_donor_associations_legend.txt"),
          """<p>For the field-adjusted leaf comparisons, the smallest Welch disease-comparison q is 0.1199: Gal3-negative islets, ND versus Aab+ (nominal p=0.002855). Thus no field-adjusted leaf Welch disease comparison reaches BH q&lt;0.05. This reports the comparison output without assigning a biological explanation.</p>
<h2>6. Islets without accepted Beta cells</h2>
<p>Core density includes 397 Beta-absent, core-complete islets from 18 donors (ND: 5 donors/20 objects; Aab+: 7/116; T1D: 6/261), including zero immune counts. Allocation uses 383 objects from 18 donors with complete 20 µm support and a nonzero immune pool. Neither endpoint requires a 100 µm field. Broad-immune Welch omnibus p=q=0.8433 for density and 0.7723 for allocation; all corresponding pairwise adjusted p-values exceed 0.65.</p>""",
          figure("statistics/figures/beta_absent_immune_measurements.png","Beta-absent islet measurements.",root/"statistics/figures/beta_absent_immune_measurements_legend.txt"),
          """<h2>Validation and files</h2>
<p>All 20 donor geometry/UUID bindings pass. Exclusive immune leaves sum exactly to broad counts in cores, peri bands and independent fields. Current source thresholds reproduce served marker-count groups exactly; 31 scaled source profiles match deterministic drilldown checks with maximum absolute error 2.95×10⁻⁸. These profile checks are technical parity checks; INS is not used as a quantitative endpoint or figure. All 32 focused tests pass. Independent base-R checks reproduce all 8 primary Welch comparisons with maximum absolute p difference 3.89×10⁻¹⁶. Raw assay availability and state partitions are retained in the audit files.</p>
<p>There are 760 donor-model slots, 411 estimable fits, and 490 calculated test rows across primary/secondary and companion families. These are dependent analyses of this cohort. Support and uncertainty are retained; unestimable fits are not interpreted as evidence of no relationship. No biological result interpretation, new source typing, segmentation, threshold fitting, live-service change or Prism export is made.</p>
<ul><li><a href="source_selection.json">Exact source selection</a> · <a href="../updated_typing_source_audit_20261118/README.md">Production-versus-v22 source audit</a></li>
<li><a href="statistics/analysis_protocol.json">Specification written before fitting</a> · <a href="statistics/analysis_summary.json">Execution counts</a></li>
<li><a href="statistics/statistics/tests.csv">All statistical comparisons</a> · <a href="statistics/statistics/donor_coefficients.csv">Donor coefficients</a> · <a href="statistics/statistics/donor_values.csv">Donor values</a></li>
<li><a href="size_profiles/physical_class_size_inventory.csv">Size inventory</a> · <a href="size_profiles/donor_type_size_composition_density.csv">Type-size values</a> · <a href="size_profiles/ki67_donor_type_size_compartment.csv">Ki67-size values</a></li>
<li><a href="marker_profiles/donor_size_marker_profiles.csv">Marker profiles and measured denominators</a> · <a href="marker_source/README.md">Marker-source replay audit</a></li>
<li><a href="overview/data/joint_identity_state_partition_by_donor.csv">Exclusive identity-by-state census</a> · <a href="examples/current_binding.json">Image-example binding</a></li></ul>
<p class="notice">The newer v22 candidate is a different 2,790,004-cell scientific input. Its additional QC, changed identities and 4,798 paired-object metadata cannot be simulated by pooling this report's counts. A v22 analysis requires selecting that generation, binding its accepted evidence and repeating the current-ID recounts.</p>"""]
    content="\n".join(body)
    css="body{font:16px/1.55 system-ui,sans-serif;color:#203441;background:#f4f7f9;margin:0}main{max-width:1150px;margin:0 auto;background:white;padding:36px 44px}h1{font-size:30px;line-height:1.2}h2{margin-top:42px;border-bottom:1px solid #dae2e8;padding-bottom:8px}p.date{color:#627586}.notice{background:#eef4f8;border-left:4px solid #337da5;padding:14px 18px;margin:20px 0}figure{margin:24px 0}img{width:100%;height:auto}figcaption{font-size:13px;color:#4c6170;margin-top:9px}.examples{display:grid;grid-template-columns:1fr 1fr;gap:20px}table{border-collapse:collapse;width:100%;font-size:14px;margin:18px 0}th,td{text-align:left;border-bottom:1px solid #dae2e8;padding:9px}th{background:#eef4f8}a{color:#17658a}@media(max-width:800px){main{padding:20px}.examples{display:block}}@media print{main{padding:0}figure{break-inside:avoid}h2{break-after:avoid}}"
    (root/"index.html").write_text(f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Immune localization with the published Gal3 typing update</title><style>{css}</style><main>{content}</main></html>')
    summary={"date":"2026-11-18","scientific_source":"accepted current public-app Gal3 categories,3,199,606cells","unreviewed_v22_used":False,"primary_broad_Welch_omnibus":{"Islet":{"p":.033255,"q":.066510},"EndocrineCluster":{"p":.542320,"q":.542320}},"exclusive_immune_leaves":7,"quantitative_INS_endpoints":0,"biological_interpretation":False,"Prism_exports":0,"app_root":selection["app_root"],"report":"index.html"}
    (root/"continuation_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("Wrote source-labeled report with cohort overview, image foundations, size/state/marker profiles and statistical comparisons.")


if __name__=="__main__":main()
