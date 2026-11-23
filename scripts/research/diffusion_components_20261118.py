"""Plot DC1–DC5 and descriptive associations with the actual app graph inputs.

Run with the app Python environment. Reads the production-bound source without
modifying it; all generated files go to output/diffusion_components_20261118.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import importlib.util
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/islet_dc5_numba")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/islet_dc5_matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/diffusion_components_20261118"
RECEIPT = ROOT / "docs/evidence/production_promotion_20261116.json"
SELECTION = ROOT / "output/h1_updated_typing_20261118/source_selection.json"
MODULE = ROOT / "app/shiny_app/python/paga_pseudotime.py"
COLORS = {"ND": "#4477AA", "Aab+": "#CC6633", "T1D": "#228833"}
MARKERS = {"ND": "o", "Aab+": "^", "T1D": "s"}
INK = "#263442"


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_figure(fig, stem):
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=250, facecolor="white")
    plt.close(fig)


def readable_feature(feature):
    region, name = feature.split("_", 1)
    name = name.replace("Endothelium Blood Vessel", "Blood-vessel endothelium")
    name = name.replace("Endothelium Lymphatic", "Lymphatic endothelium")
    name = name.replace("CHGA+ hormone-negative", "CHGA+ hormone-negative")
    if "Macrophage_" in name:
        lineage, state = name.split("Macrophage_", 1)
        lineage = lineage.replace("CD163", " CD163")
        state = state.replace("LGALS3", "Gal3").replace("CD4", " CD4")
        name = f"Macrophage {lineage} / {state}"
    return f"{region.capitalize()} · {name}"


def pairwise_figure(objects, metadata):
    fig, axes = plt.subplots(4, 4, figsize=(12.8, 11.2))
    fig.subplots_adjust(left=.075, right=.975, bottom=.085, top=.895,
                        wspace=.37, hspace=.43)
    fig.suptitle("Diffusion components 1–5", x=.075, y=.972, ha="left", fontsize=20)
    fig.text(.075, .937, "Current composition graph · each point is one endocrine object",
             fontsize=11, color=INK)
    limits = {}
    for dc in range(1, 6):
        values = objects[f"DC{dc}"]
        lo, hi = float(values.min()), float(values.max())
        pad = .07 * (hi-lo)
        limits[dc] = (lo-pad, hi+pad)
    draw = objects.sample(frac=1, random_state=42)
    root = objects.loc[objects.is_root_profile].iloc[0]
    for row in range(4):
        ydc = row+2
        for col in range(4):
            ax = axes[row, col]
            xdc = col+1
            if xdc >= ydc:
                ax.set_axis_off()
                continue
            # Interleave small shuffled batches so no status always covers the others.
            for start in range(0, len(draw), 40):
                batch = draw.iloc[start:start+40]
                for status in COLORS:
                    d = batch.loc[batch.donor_status.eq(status)]
                    ax.scatter(d[f"DC{xdc}"], d[f"DC{ydc}"], s=9,
                               c=COLORS[status], alpha=.62, linewidths=0,
                               marker=MARKERS[status], zorder=2)
            ax.scatter(root[f"DC{xdc}"], root[f"DC{ydc}"], marker="*",
                       s=140, facecolor=INK, edgecolor="white", linewidth=.65, zorder=5)
            ax.set(xlabel=f"DC{xdc}", ylabel=f"DC{ydc}",
                   xlim=limits[xdc], ylim=limits[ydc])
            ax.xaxis.set_major_locator(MaxNLocator(3))
            ax.yaxis.set_major_locator(MaxNLocator(3))
            for axis in (ax.xaxis, ax.yaxis):
                formatter = ScalarFormatter(useMathText=True)
                formatter.set_powerlimits((-3, 3))
                axis.set_major_formatter(formatter)
            ax.grid(alpha=.15, linewidth=.5, zorder=0)
            ax.spines[["top", "right"]].set_visible(False)
    counts = objects.donor_status.value_counts()
    handles = [Line2D([], [], color=COLORS[s], marker=MARKERS[s], linestyle="",
                      markersize=6, label=f"{s}   n = {counts[s]:,}") for s in COLORS]
    handles.append(Line2D([], [], color=INK, marker="*", linestyle="", markersize=10,
                          label="Selected ND root"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.59, .88),
               frameon=False, fontsize=11, labelspacing=.85)
    fig.text(.6, .66, f"{len(objects):,} objects · {objects.case_id.nunique()} donors\n"
             f"{metadata['n_features']} core/peri composition inputs\n\n"
             "Raw, unitless diffusion coordinates\nStationary component omitted\n\n"
             "The root is selected using DC1–DC3.\nThe same root is marked in every panel.",
             fontsize=10, color=INK, linespacing=1.55, va="top")
    fig.text(.075, .025, "No pseudotime ranking or point jitter. Component signs are arbitrary; all panels use one saved orientation.",
             fontsize=9, color=INK)
    save_figure(fig, "diffusion_components_1_to_5")


def association_figure(correlations):
    fig, axes = plt.subplots(5, 1, figsize=(12.8, 15.5), sharex=True)
    fig.subplots_adjust(left=.455, right=.94, bottom=.075, top=.918, hspace=.5)
    fig.suptitle("Input features associated with DC1–DC5", x=.055, y=.975,
                 ha="left", fontsize=19)
    fig.text(.055, .947, "Eight largest absolute Spearman correlations per component · core and peri kept separate",
             fontsize=10.5, color=INK)
    for component, ax in zip([f"DC{i}" for i in range(1, 6)], axes):
        top = correlations.loc[correlations.component.eq(component)].sort_values(
            ["abs_rho", "feature"], ascending=[False, True]).head(8).iloc[::-1]
        y = np.arange(len(top))
        vals = top.spearman_rho.to_numpy()
        ax.barh(y, vals, color=["#4477AA" if v >= 0 else "#CC6633" for v in vals],
                height=.68, linewidth=0)
        ax.set_yticks(y, [readable_feature(f) for f in top.feature], fontsize=9)
        ax.set_title(component, loc="left", fontsize=13, pad=7)
        ax.axvline(0, color=INK, linewidth=.7)
        ax.set_xlim(-1.17, 1.17)
        ax.set_xticks([-1, -.5, 0, .5, 1])
        ax.tick_params(axis="y", length=0, pad=7)
        ax.tick_params(axis="x", labelbottom=True, labelsize=9)
        ax.xaxis.grid(True, alpha=.15, linewidth=.5)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
        for yi, value in zip(y, vals):
            offset = .025 if value >= 0 else -.025
            ax.text(value+offset, yi, f"{value:+.2f}", ha="left" if value >= 0 else "right",
                    va="center", fontsize=9, color=INK)
    axes[-1].set_xlabel("Spearman correlation with diffusion coordinate (ρ)", fontsize=11)
    fig.text(.055, .025,
             "Descriptive associations with the features that built the map; these are not additive loadings or independent effects.\n"
             "Component signs are arbitrary. Spearman correlations can miss non-monotonic feature relationships.",
             fontsize=9, color=INK, linespacing=1.5)
    save_figure(fig, "diffusion_component_feature_associations")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    receipt = json.loads(RECEIPT.read_text())
    selection = json.loads(SELECTION.read_text())
    source = Path(selection["app_root"])
    feature_path = source / "barlow_islet_features.csv"
    verified = receipt["scientific_validation"]["verified_data_files"]
    assert sha(feature_path) == verified["barlow_islet_features"]["sha256"]
    assert sha(source / "uniform_release.json") == verified["uniform_release"]["sha256"]
    released_code = subprocess.check_output(
        ["git", "show", f"{receipt['revision']}:app/shiny_app/python/paga_pseudotime.py"], cwd=ROOT)
    assert hashlib.sha256(released_code).hexdigest() == sha(MODULE)
    spec = importlib.util.spec_from_file_location("app_diffusion_components", MODULE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module._FEATURES_CSV = str(feature_path)
    print("Computing the current app neighbor graph and diffusion map", flush=True)
    ctx = module._context(10, None, None)
    if "error" in ctx:
        raise RuntimeError(ctx["error"])
    pt = module._ensure_dpt(ctx)
    if isinstance(pt, dict):
        raise RuntimeError(pt)
    a, sub, inv = ctx["A"], ctx["sub"], ctx["inv"]
    coords = np.asarray(a.obsm["X_diffmap"])
    assert coords.shape[1] == 10 and np.isfinite(coords).all()
    assert len(sub) == 1398 and len(ctx["features"]) == 53
    assert len(np.unique(inv)) == len(sub), "Review profile weighting if duplicate profiles appear"
    assert sub.islet_id.is_unique and sub.case_id.nunique() == 20
    assert np.isfinite(pt).all()
    objects = sub[["islet_id", "case_id", "donor_status", "object_class",
                   "total_cells_core", "total_cells_peri", "n_endocrine_core"]].copy()
    objects["profile_id"] = inv
    objects["is_root_profile"] = inv == ctx["root"]
    for j in range(10):
        objects["DC0_stationary" if j == 0 else f"DC{j}"] = coords[inv, j]
    objects["dpt_from_root"] = a.obs.dpt_pseudotime.to_numpy()[inv]
    objects["pseudotime_oriented"] = pt
    objects["pseudotime_rank"] = (pd.Series(pt).rank().to_numpy()-.5) / len(pt)
    objects.to_csv(OUT / "diffusion_coordinates.csv", index=False)
    pd.DataFrame({"component": ["DC0_stationary"]+[f"DC{i}" for i in range(1,10)],
                  "eigenvalue": a.uns["diffmap_evals"]}).to_csv(OUT / "diffusion_eigenvalues.csv", index=False)
    correlations = []
    for j, f in itertools.product(range(1, 6), ctx["features"]):
        feature_index = ctx["features"].index(f)
        rho = float(spearmanr(np.asarray(a.X)[:, feature_index], coords[:, j]).statistic)
        assert np.isfinite(rho)
        correlations.append(dict(component=f"DC{j}", feature=f,
                                 region=f.split("_",1)[0], phenotype=f.split("_",1)[1],
                                 spearman_rho=rho, abs_rho=abs(rho), n_profiles=int(a.n_obs)))
    correlations = pd.DataFrame(correlations)
    correlations.to_csv(OUT / "feature_component_associations.csv", index=False)
    correlations.pivot(index="feature", columns="component", values="spearman_rho").to_csv(
        OUT / "feature_component_associations_wide.csv")
    sub[["islet_id", *ctx["features"]]].to_csv(OUT / "graph_input_features.csv", index=False)
    root_row = objects.loc[objects.is_root_profile].iloc[0]
    assert root_row.donor_status == "ND"
    nd = np.flatnonzero(a.obs.has_nd.to_numpy())
    centroid = coords[nd, 1:4].mean(axis=0)
    assert int(nd[np.argmin(np.linalg.norm(coords[nd, 1:4]-centroid, axis=1))]) == ctx["root"]
    versions = {p: importlib.metadata.version(p) for p in
                ["scanpy", "anndata", "numpy", "scipy", "pandas", "matplotlib", "numba", "umap-learn", "scikit-learn"]}
    metadata = dict(source_root=str(source), production_release=receipt["release"],
                    production_revision=receipt["revision"],
                    source_hashes={str(p.relative_to(ROOT)): sha(p) for p in
                                   [feature_path, source/"uniform_release.json", MODULE, RECEIPT, Path(__file__)]},
                    python=sys.executable, versions=versions,
                    n_objects=len(objects), n_profiles=int(a.n_obs), n_features=len(ctx["features"]),
                    n_donors=int(objects.case_id.nunique()), donor_status_counts=objects.donor_status.value_counts().to_dict(),
                    features=ctx["features"], n_neighbors=15, metric="cosine", n_diffmap_components=10,
                    plotted_columns=[1,2,3,4,5], root_profile=int(ctx["root"]),
                    root_islet_id=str(root_row.islet_id), root_donor=str(root_row.case_id),
                    root_selection="ND-containing profile nearest the ND centroid in raw diffusion columns 1:4",
                    pseudotime_direction_flipped=bool(ctx["flipped"]),
                    component_signs="As returned by Scanpy; no plotting sign flips or rank transforms",
                    feature_associations="Spearman rho on unique fitted profiles; top eight by absolute rho per component",
                    inference="Descriptive input-feature associations; no p-values, causal effects, or PCA loadings",
                    checks="Source and released-code hashes match; 1398 unique finite profiles; 53 features; ND root independently verified")
    (OUT / "provenance.json").write_text(json.dumps(metadata, indent=2)+"\n")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.labelsize": 10, "axes.labelcolor": INK,
                         "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                         "axes.edgecolor": "#A6AEB7", "svg.fonttype": "none"})
    pairwise_figure(objects, metadata)
    association_figure(correlations)
    captions = (
        "Figure 1. Diffusion components 1–5. Ten pairwise projections of the first five nontrivial "
        "diffusion coordinates from the current app's 15-neighbor cosine graph of 53 core/peri "
        "composition features. All 1,398 eligible endocrine objects from 20 donors are shown: "
        "571 ND, 527 Aab+, and 300 T1D. Every fitted profile is unique. Coordinates are the raw "
        "Scanpy X_diffmap columns 1–5; stationary column 0 is omitted. Colors and shapes denote "
        "donor status. The star marks the same selected ND root in every panel, chosen in DC1–DC3 "
        "only; closeness in a two-dimensional projection does not reproduce the full root criterion. "
        "There is no jitter, rank transform, or sign reorientation. Component signs are arbitrary.\n\n"
        "Figure 2. Input-feature associations. The eight strongest absolute Spearman correlations "
        "between each diffusion coordinate and the 53 actual graph inputs are displayed, with signs "
        "retained. Each input is log1p(region phenotype count / max(core endocrine count,1)); "
        "the endocrine denominator comprises Beta, Alpha, Delta, and CHGA+ hormone-negative cells. "
        "Core and 20-micrometer peri features remain separate. All 265 associations are exported. "
        "Correlations describe features already used to construct the map; they are not additive "
        "contributions, causal effects, independent validation, or PCA loadings. Correlation signs "
        "refer to the same saved coordinate orientation as Figure 1. Spearman correlations can miss "
        "non-monotonic feature relationships. No inferential tests are shown.\n")
    (OUT / "figure_captions.txt").write_text(captions)
    print(json.dumps({"output": str(OUT), "objects": len(objects), "features":len(ctx["features"]),
                      "root":str(root_row.islet_id), "eigenvalues":np.asarray(a.uns["diffmap_evals"]).tolist(),
                      "top_features":correlations.sort_values("abs_rho",ascending=False).groupby("component").head(3).to_dict("records")},indent=2), flush=True)


if __name__ == "__main__":
    main()
