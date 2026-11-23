#!/usr/bin/env python3
"""Present direct compartment measurements; preserve the allocation analysis."""
from pathlib import Path
import argparse
import hashlib
import html
import json
import os
import shutil

os.environ.setdefault("MPLCONFIGDIR", "/tmp/islet-direct-report-mpl")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, StrMethodFormatter

GROUPS = ["ND", "Aab+", "T1D"]
COLORS = {"ND": "#3778a8", "Aab+": "#c26736", "T1D": "#34854f"}
CLASSES = {"Islet": "Physical islets", "EndocrineCluster": "Endocrine clusters"}
REGIONS = {"core": "Core", "peri": "Peri: 0–20 µm", "field20_100": "Surrounding: 20–100 µm"}


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def matched_objects(objects):
    flag_columns = ["core_complete", "neighborhood_complete_20_corrected", "neighborhood_complete_100_corrected"]
    for col in flag_columns:
        if not objects[col].isin([True, False]).all():
            raise ValueError("Missing or invalid acquisition-support flag")
    return objects[flag_columns].all(axis=1) & objects[["core_area_um2", "peri_area_um2", "field20_100_area_um2"]].gt(0).all(axis=1)


def save(fig, path, legend):
    for ext in ["png", "svg"]:
        fig.savefig(path.with_suffix("." + ext), dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    path.with_name(path.name + "_legend.txt").write_text(legend + "\n")


def donor_measurements(objects, out):
    matched = objects[matched_objects(objects)].copy()
    columns = ["n_beta_core", "n_immune_core", "n_immune_peri", "n_immune_field20_100", "core_area_um2", "peri_area_um2", "field20_100_area_um2", "beta_density_mm2", "immune_density_core_mm2", "immune_density_peri_mm2", "immune_density_field20_100_mm2"]
    donor = matched.groupby(["case_id", "donor_status", "object_class"], observed=True)[columns].mean().reset_index()
    counts = matched.groupby(["case_id", "object_class"], observed=True).size().rename("n_objects").reset_index()
    donor = donor.merge(counts, on=["case_id", "object_class"], validate="one_to_one")
    donor.to_csv(out / "donor_count_area_foundations.csv", index=False)
    keep = ["case_id", "donor_status", "object_class", "islet_id", "size_bin", "equivalent_diameter_um", "beta_presence", *columns]
    matched[keep].to_csv(out / "matched_object_measurements.csv", index=False)
    return donor, matched


def foundation_figures(donor, out):
    count_rows = [("n_beta_core", "Beta cells / core"), ("n_immune_core", "Immune cells / core"), ("n_immune_peri", "Immune cells / peri band"), ("n_immune_field20_100", "Immune cells /\nsurrounding field")]
    area_rows = [("core_area_um2", "Core area (µm²)"), ("peri_area_um2", "Peri band area (µm²)"), ("field20_100_area_um2", "Surrounding field area (µm²)")]
    for stem, rows, title in [("counts", count_rows, "Actual cell counts in each compartment"), ("areas", area_rows, "Measured area in each compartment")]:
        fig, axes = plt.subplots(len(rows), 2, figsize=(10.5, 2.45 * len(rows)), squeeze=False)
        for j, (kind, pretty) in enumerate(CLASSES.items()):
            for i, (column, label) in enumerate(rows):
                ax = axes[i, j]
                for k, group in enumerate(GROUPS):
                    d = donor[(donor.object_class == kind) & (donor.donor_status == group)].sort_values("case_id")
                    values = d[column].to_numpy(float)
                    ax.scatter(k + np.linspace(-.12, .12, len(values)), values, color=COLORS[group], s=24)
                    if len(values):
                        ax.plot([k - .19, k + .19], [values.mean()] * 2, color="#222222", lw=2)
                ax.set_xticks(range(3), GROUPS)
                ax.set_ylabel(label)
                ax.set_ylim(bottom=-.02 * max(ax.get_ylim()[1], 1))
                ax.spines[["top", "right"]].set_visible(False)
                if i == 0:
                    ax.set_title(pretty)
        fig.suptitle(title, fontsize=16)
        fig.tight_layout(rect=[0, .04, 1, .97])
        fig.text(.07, .012, "Each dot = one donor's mean per matched object. Black marks = equal-donor group means. Observed zeros remain.", fontsize=9)
        save(fig, out / f"direct_{stem}", "The same complete-core, 20-µm and 100-µm supported focal objects contribute to every compartment. Each point is one donor's arithmetic mean of observed per-object counts or areas. Black marks are arithmetic disease means across donors. Counts in overlapping peri bands/fields are object memberships and are not summed as a unique tissue census. These are descriptive foundations, without additional tests. Accepted public-app Gal3 typing; separate v22/v23 candidates are not used.")


def object_scatter(matched, out):
    for kind, pretty in CLASSES.items():
        d = matched[matched.object_class == kind]
        fig, axes = plt.subplots(1, 3, figsize=(14, 4.6), sharey=True)
        for ax, (region, label) in zip(axes, REGIONS.items()):
            for group in GROUPS:
                z = d[d.donor_status == group]
                ax.scatter(z[f"immune_density_{region}_mm2"], z.beta_density_mm2, color=COLORS[group], alpha=.25, s=12, label=group, rasterized=True)
            ax.set_xlabel("Immune cells/mm²")
            ax.set_title(label)
            ax.set_xlim(left=-.02 * max(ax.get_xlim()[1], 1))
            ax.set_ylim(bottom=-.02 * max(ax.get_ylim()[1], 1))
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
            ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].set_ylabel("Beta cells/mm² of core")
        axes[-1].legend(frameon=False, title="Disease group")
        fig.suptitle(f"{pretty}: directly observed immune and beta densities", fontsize=15)
        fig.tight_layout(rect=[0, .09, 1, .95])
        fig.text(.06, .025, "One point = one matched object; all zeros and the full data range are shown. These object plots are descriptive.\nDonors are the units of disease comparisons. No pooled-object regression or object-level p-value is used.", fontsize=9)
        stem = "islet" if kind == "Islet" else "cluster"
        save(fig, out / f"{stem}_beta_immune_scatter", "Horizontal axes show separately observed core, peri (0–20 µm) and independent surrounding-field (20–100 µm) immune densities. The vertical axis is accepted beta-cell count per core area. All axes use cells/mm² on a linear scale; beta-absent and immune-zero objects remain. Points are focal objects, colored by donor disease group. Objects are nested within donors, and peri/field samples may overlap. No inference from pooled object points is made. These plots are not conditional associations; size and other compartments are not adjusted. Core beta and core immune density share a core-area denominator. No quantitative INS intensity is used.")


def figure(path, title, caption=""):
    links = ""
    if not Path(path).name.startswith("beta_"):
        stem = str(Path(path).with_suffix(""))
        links = f' <a href="{html.escape(stem)}_legend.txt">Detailed legend</a> · <a href="{html.escape(stem)}.svg">SVG</a>'
    return f'<figure><a href="{html.escape(path)}"><img src="{html.escape(path)}" alt="{html.escape(title)}"></a><figcaption><strong>{html.escape(title)}</strong> {html.escape(caption)}{links}</figcaption></figure>'


def copy_context(previous, root):
    destination = root / "context"
    destination.mkdir(exist_ok=True)
    sources = [previous / "overview/figures/cohort_cell_type_overview.png", previous / "overview/figures/immune_identity_ki67_overview.png", *sorted((previous / "examples").glob("*.png")), *sorted((previous / "marker_profiles").glob("*.png")), *sorted((previous / "size_profiles").glob("ki67_size*.png"))]
    receipt = {}
    for source in sources:
        shutil.copy2(source, destination / source.name)
        receipt[str(source.resolve())] = sha(source)
        svg = source.with_suffix(".svg")
        if svg.exists():
            shutil.copy2(svg, destination / svg.name)
        legend = source.with_name(source.stem + "_legend.txt")
        if legend.exists():
            shutil.copy2(legend, destination / legend.name)
    (destination / "unchanged_context_bindings.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return destination


def build_report(previous, root, donor, matched):
    stats = root / "statistics/statistics"
    data = pd.read_csv(stats / "donor_densities.csv", dtype={"case_id": str})
    tests = pd.read_csv(stats / "disease_tests.csv")
    tests.to_csv(root / "data/all_disease_tests.csv", index=False)
    # Use only the new, direct endpoint table; never import old allocation tests.
    primary = data[data.scope.eq("primary")].copy()
    primary["donor_status"] = pd.Categorical(primary.donor_status, categories=GROUPS, ordered=True)
    density_table = primary.groupby(["object_class", "subtype_label", "compartment", "donor_status"], observed=True).mean_density.agg(["count", "mean"]).reset_index()
    density_table.columns = ["Physical class", "Cell measurement", "Compartment", "Disease", "Donors", "Mean density (cells/mm²)"]
    density_table["Mean density (cells/mm²)"] = density_table["Mean density (cells/mm²)"].map(lambda v: f"{v:,.1f}")
    (root / "data/direct_primary_density_table.csv").write_text(density_table.to_csv(index=False))
    primary_tests = tests[tests.scope.eq("primary")].copy()
    omnibus = primary_tests[primary_tests.test.eq("Welch ANOVA")][["object_class", "subtype_label", "compartment", "p_value", "p_adjusted", "status"]].copy()
    omnibus.columns = ["Physical class", "Cells", "Compartment", "Welch p", "BH q", "Support"]
    for col in ["Welch p", "BH q"]:
        omnibus[col] = omnibus[col].map(lambda v: f"{v:.4g}" if pd.notna(v) else "not estimable")
    pairs = primary_tests[primary_tests.test.eq("Welch t-test")][["object_class", "subtype_label", "compartment", "comparison", "mean_A_minus_B", "ci_lower", "ci_upper", "p_adjusted", "status"]].copy()
    pairs.columns = ["Physical class", "Cells", "Compartment", "Difference", "Cells/mm²", "95% CI lower (unadjusted)", "95% CI upper (unadjusted)", "BH q", "Support"]
    for col in ["Cells/mm²", "95% CI lower (unadjusted)", "95% CI upper (unadjusted)"]:
        pairs[col] = pairs[col].map(lambda v: f"{v:,.1f}" if pd.notna(v) else "not estimable")
    pairs["BH q"] = pairs["BH q"].map(lambda v: f"{v:.4g}" if pd.notna(v) else "not estimable")
    for table in [density_table, omnibus, pairs]:
        table["Physical class"] = table["Physical class"].map(CLASSES)
        table["Compartment"] = table["Compartment"].map({"core": "Core", "peri20": "Peri: 0–20 µm", "field20_100": "Surrounding: 20–100 µm"})
    totals = matched.groupby(["object_class", "donor_status"], observed=True).size().rename("Matched objects").reset_index()
    totals.columns = ["Physical class", "Disease", "Matched objects"]
    example_rows = []
    objects = pd.read_parquet(previous / "inputs/objects.parquet")
    for key in ["6533_Islet_63", "6533_Islet_46"]:
        row = objects.set_index("islet_id").loc[key]
        for token, label in REGIONS.items():
            example_rows.append({"Example": key, "Compartment": label, "Immune cells": int(row[f"n_immune_{token}"]), "Area (µm²)": round(row[f"{token}_area_um2"], 1), "Immune cells/mm²": round(row[f"immune_density_{token}_mm2"], 1), "Beta cells (core)": int(row.n_beta_core) if token == "core" else "—"})
    example_table = pd.DataFrame(example_rows).to_html(index=False, border=0)
    nzero = int(matched.n_immune_nearby.eq(0).sum())
    nbeta0 = int(matched.n_beta_core.eq(0).sum())
    body = ['<h1>Beta cells and immune cells: direct compartment measurements</h1>', '<p class="date">18 November 2026 · revised presentation following owner review</p>', '<div class="notice">The allocation ratio and its regression slope have been replaced. Every main immune measurement is shown separately as <strong>cells/mm² in core, peri band and surrounding field</strong>, alongside beta cells/mm² of core. Direct cell counts and sampled areas are visible below. This revision uses the current accepted public-app Gal3 typing: <strong>3,199,606 cells / 20 donors</strong>. Separate candidate rebuilds are not used.</div>', '<h2>Complete cohort</h2>', figure('context/cohort_cell_type_overview.png', 'Current cohort and cell-type proportions.', 'Each source cell has one identity. The disease bars give equal weight to each donor. This overview describes the entire source; the spatial analyses below have their own explicit eligibility.'), '<h2>What was measured in the image</h2>', '<p>Core, the 0–20 µm peri band, and the 20–100 µm surrounding field are separately measured. Previously selected, source-bound image examples are preserved: CD45 red, CHGA green, DAPI blue; core yellow, peri cyan and surrounding field lilac. White rings mark immune-cell centroids. These are images of different objects, not a time sequence.</p>', '<div class="examples">', figure('context/beta_positive_chga_regions_cells.png', 'Example with accepted beta cells: donor 6533, Islet 63.'), figure('context/beta_absent_chga_regions_cells.png', 'Example without accepted beta cells: donor 6533, Islet 46.'), '</div>', example_table, '<h2>Counts and sampled areas</h2>', f'<p>The main analysis uses <strong>{len(matched):,} focal objects</strong> with complete supported cores and both surrounding regions. Identical objects contribute to all three immune compartments and the beta measurement. The sample includes <strong>{nzero:,} objects with no nearby immune cells</strong> and <strong>{nbeta0:,} with zero beta cells</strong>; zeros are retained. Physical islets and endocrine clusters are analyzed separately.</p>', totals.to_html(index=False, border=0), '<p>Each dot below is a donor mean across its matched objects. Cell counts and sampled areas are shown independently. Density is calculated for each object as its cell count divided by its own measured area, then averaged within the donor. It is not derived by dividing the donor mean count by donor mean area. Shared peri/field samples may overlap; their summed counts are memberships, not unique tissue-wide cell totals.</p>', '<details><summary>Show direct cell counts and measured areas</summary>', figure('figures/direct_counts.png', 'Actual cell counts per object.', 'Disease groups are shown in separate positions; no compartment is hidden inside a combined denominator.'), figure('figures/direct_areas.png', 'Measured area per object.', 'Area is shown because equal cell counts in differently sized compartments do not imply equal densities.'), '</details>', '<h2>Direct density comparisons</h2>', '<p>The vertical axes use ordinary cells/mm². One point is one donor; black marks show the equal-donor group mean and 95% confidence interval. The lines in the compartment profile connect the same donor across independently visible measurements. These comparisons are cross-sectional: a higher group mean is not evidence that cells moved between compartments or that an individual donor changed over time.</p>']
    body.insert(body.index('<h2>Counts and sampled areas</h2>') + 1,
                '<p>The source contains 4,853 physical objects. Acquisition-edge checks exclude 157 incomplete cores, leaving 4,696 core-complete objects; 4,621 have complete 20 µm peri support, and 4,244 have all three measured compartments. Source cell eligibility and the established one-source-pixel-area allowance in the completeness flags are retained. No boundary is redrawn and no cell is retyped.</p>')
    main_figures = ['direct_compartment_densities', 'paired_compartment_donor_trajectories']
    for stem in main_figures:
        if not (root / "figures" / f"{stem}.png").exists():
            raise FileNotFoundError(f"Required direct presentation figure missing: {stem}")
        body.append(figure(f'figures/{stem}.png', stem.replace('_', ' ').capitalize() + '.', 'Complete detailed legend and source values are linked below.'))
    body.extend(['<details><summary>Show exact group means and donor numbers</summary>', density_table.to_html(index=False, border=0), '</details>', '<h2>Density versus beta-cell density</h2>', '<p>These scatterplots show the actual quantities. One point is an object; disease comparisons use donors as replicates. No slope per percentage point, allocation ratio, or pooled-object p-value is used. The descriptive within-donor Spearman correlations in the exported table summarize monotonic association, require at least five objects and variation in both measurements, and are not adjusted for size or the other compartments. Core beta and core immune densities share an area denominator. These views do not independently settle the original conditional H1 question.</p>', figure('figures/islet_beta_immune_scatter.png', 'Physical islets: beta density and each immune compartment.'), figure('figures/cluster_beta_immune_scatter.png', 'Endocrine clusters: beta density and each immune compartment.'), '<h2>Immune identities and object size</h2>', '<p>All seven immune identities remain exclusive, including Gal3-positive and Gal3-negative macrophages. Their densities are displayed independently, rather than being replaced by cell-type percentages. Size uses equivalent core diameter: &lt;50, 50–&lt;100 and ≥100 µm. Empty larger cluster bins remain unobserved. These size displays are descriptive.</p>'])
    for stem in ['immune_leaf_direct_densities_islet', 'immune_leaf_direct_densities_endocrinecluster', 'direct_immune_densities_by_size_islet', 'direct_immune_densities_by_size_endocrinecluster']:
        if not (root / "figures" / f"{stem}.png").exists():
            raise FileNotFoundError(stem)
        body.append('<details><summary>' + html.escape(stem.replace('_', ' ').capitalize()) + '</summary>' + figure(f'figures/{stem}.png', stem.replace('_', ' ').capitalize() + '.') + '</details>')
    body.extend(['<h2>All markers and binary Ki67 states</h2>', '<p>These unchanged source-bound context figures retain all 12 immune-associated markers and the accepted binary nuclear Ki67 calls. Marker positivity and Ki67 are attributes of the exclusive identities. Their percentage denominators are measured cells in each explicitly shown compartment, and are distinct from the retired core-allocation ratio. Core-complete objects contribute to core profiles; peri profiles additionally require 20 µm support. These profiles intentionally use their previously stated larger eligibility populations, rather than the matched 100 µm sample used for the density comparisons.</p>'])
    for stem in ['immune_identity_ki67_overview', 'islet_immune_marker_profiles', 'cluster_immune_marker_profiles', 'ki67_size_identity_islet', 'ki67_size_identity_endocrinecluster']:
        body.append('<details><summary>' + html.escape(stem.replace('_', ' ').capitalize()) + '</summary>' + figure(f'context/{stem}.png', stem.replace('_', ' ').capitalize() + '.', 'Copied unchanged with source bindings and detailed legend alongside this image.') + '</details>')
    body.extend(['<h2>Statistics, uncertainty and files</h2>', '<p>New Welch disease comparisons test the direct donor densities. Primary families contain eight omnibus and 24 pairwise tests; seven-leaf secondary families contain 42 omnibus and 126 pairwise slots. Benjamini–Hochberg correction is applied separately to each planned family. Unsupported tests retain missing values and their planned slots. Pairwise estimates and confidence intervals use absolute differences in cells/mm². Nonsignificance does not establish that a compartment is unchanged. The revised endpoints and inclusion of zero-beta/zero-immune objects mean the previous allocation-regression q-values cannot be reused.</p>', omnibus.to_html(index=False, border=0), '<details><summary>Absolute disease differences and 95% confidence intervals (cells/mm²)</summary>', pairs.to_html(index=False, border=0), '</details>', '<ul><li><a href="statistics/analysis_protocol.json">Specification written before calculations</a> · <a href="statistics/analysis_summary.json">Execution and support summary</a></li><li><a href="statistics/statistics/disease_tests.csv">Direct density tests and absolute differences</a> · <a href="statistics/statistics/donor_densities.csv">Donor density measurements</a></li><li><a href="data/matched_object_measurements.csv">Every matched object: counts, areas and densities</a> · <a href="data/donor_count_area_foundations.csv">Donor counts and areas</a></li><li><a href="statistics/statistics/within_donor_spearman.csv">Descriptive within-donor correlations</a> · <a href="statistics/statistics/endpoint_support_sensitivity.csv">Maximum-support sensitivity</a></li><li><a href="statistics/statistics/size_donor_densities.csv">Size-stratified donor data</a></li><li><a href="context/unchanged_context_bindings.json">Unchanged overview, image and marker bindings</a> · <a href="../h1_updated_typing_20261118/source_selection.json">Exact scientific source</a></li></ul>', '<p>Source typing, state thresholds, image geometry and live services are unchanged. No quantitative INS intensity endpoint, biological interpretation or Prism export is made. The prior allocation analysis remains preserved as a historical output; this report supersedes its presentation.</p>'])
    css = 'body{font:16px/1.55 system-ui,sans-serif;color:#203441;background:#f3f6f8;margin:0}main{max-width:1150px;margin:auto;background:white;padding:32px 40px}h1{font-size:30px;line-height:1.2}h2{margin-top:40px;border-bottom:1px solid #d8e1e7;padding-bottom:8px}.date,figcaption{color:#526a79}.notice{background:#edf4f9;border-left:4px solid #3778a8;padding:16px}figure{margin:24px 0}img{width:100%;height:auto}figcaption{font-size:13px}table{border-collapse:collapse;width:100%;font-size:14px;margin:18px 0}td,th{padding:8px;text-align:left;border-bottom:1px solid #d8e1e7}th{background:#eef4f8}details{margin:18px 0}summary{cursor:pointer;font-weight:600;color:#17658a}.examples{display:grid;grid-template-columns:1fr 1fr;gap:20px}a{color:#17658a}@media(max-width:800px){main{padding:20px}.examples{display:block}}'
    (root / 'index.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Direct compartment measurements</title><style>' + css + '</style><main>' + '\n'.join(body) + '</main></html>')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous', type=Path, required=True)
    p.add_argument('--analysis', type=Path, required=True)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--figures-only', action='store_true')
    mode.add_argument('--report-only', action='store_true')
    a = p.parse_args()
    root = a.analysis.resolve()
    for sub in ['data', 'figures']:
        (root / sub).mkdir(parents=True, exist_ok=True)
    objects = pd.read_parquet(a.previous / 'inputs/objects.parquet')
    if a.report_only:
        donor = pd.read_csv(root / 'data/donor_count_area_foundations.csv', dtype={'case_id': str})
        matched = objects[matched_objects(objects)].copy()
    else:
        donor, matched = donor_measurements(objects, root / 'data')
        foundation_figures(donor, root / 'figures')
        object_scatter(matched, root / 'figures')
        copy_context(a.previous, root)
    if not a.figures_only:
        build_report(a.previous, root, donor, matched)
    print(json.dumps({'matched_objects': len(matched), 'donors': matched.case_id.nunique(), 'allocation_metrics_used': False, 'report_written': not a.figures_only}))


if __name__ == '__main__':
    main()
