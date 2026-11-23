"""Refit the app trajectory on graph inputs in the current typing format.

Owner, 2026-11-18: "The trajectory/pseudotime needs to be updated to the current
typing format. There should not be peri-islet features for the endocrine classes,
core exocrine, or 12 macrophage subtypes. Also the qc classes should not be
entered into the pseudotime pipeline."

Runs the working-tree app module (app/shiny_app/python/paga_pseudotime.py) on the
accepted public-app feature table, without modifying it, and writes to
output/trajectory_current_typing_20261118:

  * the disposition of every stored class-by-region column (input, summed into a
    Gal3 subclass, or left out, with the rule);
  * diffusion coordinates, eigenvalues, pseudotime and input associations, with
    the two figures of diffusion_components_20261118.py redrawn on the new fit;
  * a per-object comparison with that earlier fit (53 inputs);
  * the objects that reach ten core cells only with QC-class cells.

Run with the app Python environment. The earlier output folder is not changed.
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

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/trajectory_current_typing_20261118"
EARLIER_OUT = ROOT / "output/diffusion_components_20261118"
EARLIER_SCRIPT = ROOT / "scripts/research/diffusion_components_20261118.py"
RECEIPT = ROOT / "docs/evidence/production_promotion_20261116.json"
SELECTION = ROOT / "output/h1_updated_typing_20261118/source_selection.json"
MODULE = ROOT / "app/shiny_app/python/paga_pseudotime.py"
MIN_CORE_CELLS = 10

# Display names (owner, 2026-10-27 and 2026-11-13): broad name first, superscript signs.
DISPLAY = {"Beta cell": "Endocrine Beta", "Alpha cell": "Endocrine Alpha", "Delta cell": "Endocrine Delta",
           "CHGA+ hormone-negative": "Endocrine CHGA⁺ hormone-negative",
           "CD8a Tcell": "T Cell CD8a⁺", "CD4 Tcell": "T Cell CD4⁺", "B cell": "B Cell",
           "Macrophage_LGALS3+": "Macrophage Gal3⁺", "Macrophage_LGALS3-": "Macrophage Gal3⁻",
           "Endothelium Blood Vessel": "Blood-vessel endothelium",
           "Endothelium Lymphatic": "Lymphatic endothelium"}


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def readable_feature(feature):
    region, name = feature.split("_", 1)
    return f"{region.capitalize()} · {DISPLAY.get(name, name)}"


def disposition(module, frame, fitted):
    """Every stored class-by-region column: what the input rule does with it, and its cells."""
    rows = []
    for column in [c for c in frame.columns if c.startswith(("core_", "peri_"))]:
        region, label = column.split("_", 1)
        cls = module.trajectory_class(label)
        allowed = module.trajectory_feature_allowed(region, label)
        if allowed:
            rule = "input" if cls == label else "summed by Gal3 sign"
        elif module.is_qc_class(cls):
            rule = "left out: QC class"
        elif cls in module.RETIRED_PHENOTYPES:
            rule = "left out: retired label"
        elif cls in module.ENDOCRINE_CLASSES:
            rule = "left out: endocrine class in the peri-islet band"
        else:
            rule = "left out: exocrine class in the core"
        cells = fitted[f"n_{column}"]
        rows.append(dict(region=region, source_label=label, graph_input=f"{region}_{cls}" if allowed else "",
                         disposition=rule, cells_in_fitted_objects=int(cells.sum()),
                         fitted_objects_with_cells=int((cells > 0).sum())))
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    receipt = json.loads(RECEIPT.read_text())
    selection = json.loads(SELECTION.read_text())
    source = Path(selection["app_root"])
    feature_path = source / "barlow_islet_features.csv"
    verified = receipt["scientific_validation"]["verified_data_files"]
    assert sha(feature_path) == verified["barlow_islet_features"]["sha256"]
    assert sha(source / "uniform_release.json") == verified["uniform_release"]["sha256"]
    released = subprocess.check_output(
        ["git", "show", f"{receipt['revision']}:app/shiny_app/python/paga_pseudotime.py"], cwd=ROOT)
    released_sha = hashlib.sha256(released).hexdigest()
    earlier_provenance = json.loads((EARLIER_OUT / "provenance.json").read_text())
    assert earlier_provenance["source_hashes"][str(MODULE.relative_to(ROOT))] == released_sha
    assert earlier_provenance["source_hashes"][str(feature_path.relative_to(ROOT))] == sha(feature_path)

    module = load(MODULE, "app_trajectory_current_typing")
    module._FEATURES_CSV = str(feature_path)
    print("Computing the neighbor graph and diffusion map on the current-typing inputs", flush=True)
    ctx = module._context(MIN_CORE_CELLS, None, None)
    if "error" in ctx:
        raise RuntimeError(ctx["error"])
    pt = module._ensure_dpt(ctx)
    if isinstance(pt, dict):
        raise RuntimeError(pt)
    a, sub, inv = ctx["A"], ctx["sub"], ctx["inv"]
    coords = np.asarray(a.obsm["X_diffmap"])
    features = ctx["features"]
    frame = pd.read_csv(feature_path)
    fitted = frame.loc[frame.total_cells_core >= MIN_CORE_CELLS].reset_index(drop=True)
    assert ctx["n_without_inputs"] == 0 and list(sub.islet_id) == list(fitted.islet_id)
    assert coords.shape[1] == 10 and np.isfinite(coords).all() and np.isfinite(pt).all()
    assert sub.islet_id.is_unique and sub.case_id.nunique() == 20
    assert len(np.unique(inv)) == len(sub), "Review profile weighting if duplicate profiles appear"

    # ---- the input rule, column by column ---------------------------------------------------
    table = disposition(module, frame, fitted)
    table.to_csv(OUT / "input_disposition.csv", index=False)
    names, matrix = module.trajectory_inputs(fitted)
    assert names == features, "No input column is constant on the fitted objects"
    assert sorted(set(table.graph_input) - {""}) == sorted(features)
    for label in fitted.columns[fitted.columns.str.startswith("n_core_")].str[len("n_core_"):]:
        cls = module.trajectory_class(label)
        expect_core = not (module.is_qc_class(cls) or cls in module.RETIRED_PHENOTYPES
                           or cls in module.EXOCRINE_CLASSES)
        expect_peri = not (module.is_qc_class(cls) or cls in module.RETIRED_PHENOTYPES
                           or cls in module.ENDOCRINE_CLASSES)
        assert (f"core_{cls}" in features) == expect_core, label
        assert (f"peri_{cls}" in features) == expect_peri, label
    assert not [f for f in features if "CD68" in f or "CD163" in f or "CD4+" in f or "CD4-" in f]
    denominator = fitted.n_endocrine_core.clip(lower=1)
    for name in [f for f in features if "Macrophage_LGALS3" in f]:
        region, sign = name.split("_", 1)[0], name[-1]
        members = [c for c in fitted.columns if c.startswith(f"n_{region}_") and f"Macrophage_LGALS3{sign}" in c]
        assert len(members) == 6
        expected = np.log1p(fitted[members].sum(axis=1) / denominator)
        assert np.abs(matrix[:, features.index(name)] - expected).max() < 1e-12

    # ---- coordinates, pseudotime, associations ----------------------------------------------
    objects = sub[["islet_id", "case_id", "donor_status", "object_class",
                   "total_cells_core", "total_cells_peri", "n_endocrine_core"]].copy()
    objects["profile_id"] = inv
    objects["is_root_profile"] = inv == ctx["root"]
    for j in range(10):
        objects["DC0_stationary" if j == 0 else f"DC{j}"] = coords[inv, j]
    objects["dpt_from_root"] = a.obs.dpt_pseudotime.to_numpy()[inv]
    objects["pseudotime_oriented"] = pt
    objects["pseudotime_rank"] = (pd.Series(pt).rank().to_numpy() - .5) / len(pt)
    objects.to_csv(OUT / "diffusion_coordinates.csv", index=False)
    pd.DataFrame({"component": ["DC0_stationary"] + [f"DC{i}" for i in range(1, 10)],
                  "eigenvalue": a.uns["diffmap_evals"]}).to_csv(OUT / "diffusion_eigenvalues.csv", index=False)
    correlations = []
    for j, f in itertools.product(range(1, 6), features):
        rho = float(spearmanr(np.asarray(a.X)[:, features.index(f)], coords[:, j]).statistic)
        assert np.isfinite(rho)
        correlations.append(dict(component=f"DC{j}", feature=f, region=f.split("_", 1)[0],
                                 phenotype=f.split("_", 1)[1], spearman_rho=rho, abs_rho=abs(rho),
                                 n_profiles=int(a.n_obs)))
    correlations = pd.DataFrame(correlations)
    correlations.to_csv(OUT / "feature_component_associations.csv", index=False)
    correlations.pivot(index="feature", columns="component", values="spearman_rho").to_csv(
        OUT / "feature_component_associations_wide.csv")
    pd.concat([sub[["islet_id"]], pd.DataFrame(matrix, columns=features)], axis=1).to_csv(
        OUT / "graph_input_features.csv", index=False)
    root_row = objects.loc[objects.is_root_profile].iloc[0]
    assert root_row.donor_status == "ND"
    nd = np.flatnonzero(a.obs.has_nd.to_numpy())
    centroid = coords[nd, 1:4].mean(axis=0)
    assert int(nd[np.argmin(np.linalg.norm(coords[nd, 1:4] - centroid, axis=1))]) == ctx["root"]

    # ---- comparison with the earlier fit (53 inputs, same objects) ---------------------------
    earlier = pd.read_csv(EARLIER_OUT / "diffusion_coordinates.csv")
    both = earlier.merge(objects, on="islet_id", suffixes=("_earlier", "_current"), validate="one_to_one")
    assert len(both) == len(objects) == len(earlier)
    shift = (both.pseudotime_rank_current - both.pseudotime_rank_earlier).abs()
    comparison = both[["islet_id", "case_id_current", "donor_status_current", "object_class_current"]].rename(
        columns=lambda c: c.removesuffix("_current"))
    comparison["pseudotime_earlier"] = both.pseudotime_oriented_earlier
    comparison["pseudotime_current"] = both.pseudotime_oriented_current
    comparison["pseudotime_rank_earlier"] = both.pseudotime_rank_earlier
    comparison["pseudotime_rank_current"] = both.pseudotime_rank_current
    comparison["absolute_rank_change"] = shift
    comparison.to_csv(OUT / "comparison_with_earlier_fit.csv", index=False)
    by_status = {status: float(spearmanr(g.pseudotime_oriented_earlier, g.pseudotime_oriented_current).statistic)
                 for status, g in both.groupby("donor_status_current")}
    summary = dict(
        objects=len(both), inputs_earlier=earlier_provenance["n_features"], inputs_current=len(features),
        root_earlier=earlier_provenance["root_islet_id"], root_current=str(root_row.islet_id),
        direction_flipped_earlier=earlier_provenance["pseudotime_direction_flipped"],
        direction_flipped_current=bool(ctx["flipped"]),
        pseudotime_spearman=float(spearmanr(both.pseudotime_oriented_earlier,
                                            both.pseudotime_oriented_current).statistic),
        pseudotime_spearman_by_donor_status=by_status,
        absolute_rank_change=dict(median=float(shift.median()), p90=float(shift.quantile(.9)),
                                  max=float(shift.max())),
        component_absolute_spearman={f"DC{j}": abs(float(spearmanr(both[f"DC{j}_earlier"],
                                                                   both[f"DC{j}_current"]).statistic))
                                     for j in range(1, 6)},
        beta_ratio_spearman_earlier=float(spearmanr(both.pseudotime_oriented_earlier,
                                                    fitted["core_Beta cell"]).statistic),
        beta_ratio_spearman_current=float(spearmanr(pt, fitted["core_Beta cell"]).statistic))
    (OUT / "comparison_with_earlier_fit.json").write_text(json.dumps(summary, indent=2) + "\n")

    # ---- QC-class cells and the ten-core-cell rule (not changed; reported) -------------------
    qc_labels = [c[len("n_core_"):] for c in frame.columns if c.startswith("n_core_")
                 and module.is_qc_class(c[len("n_core_"):])]
    census = frame[["islet_id", "case_id", "donor_status", "object_class", "total_cells_core",
                    "n_endocrine_core"]].copy()
    census["core_cells_in_qc_classes"] = frame[[f"n_core_{label}" for label in qc_labels]].sum(axis=1)
    census["core_cells_outside_qc_classes"] = census.total_cells_core - census.core_cells_in_qc_classes
    dependent = census.loc[(census.total_cells_core >= MIN_CORE_CELLS)
                           & (census.core_cells_outside_qc_classes < MIN_CORE_CELLS)]
    dependent.to_csv(OUT / "fitted_objects_reaching_ten_cells_with_qc_classes.csv", index=False)
    eligibility = dict(
        rule_applied=f"{MIN_CORE_CELLS} or more core cells of any class (unchanged)",
        qc_classes_counted=qc_labels, fitted_objects=len(fitted),
        fitted_objects_below_ten_without_qc_cells=len(dependent),
        by_object_class=dependent.object_class.value_counts().to_dict(),
        by_donor_status=dependent.donor_status.value_counts().to_dict(),
        fitted_objects_without_named_endocrine_cells=int((fitted.n_endocrine_core == 0).sum()))

    versions = {p: importlib.metadata.version(p) for p in
                ["scanpy", "anndata", "numpy", "scipy", "pandas", "matplotlib", "numba", "umap-learn",
                 "scikit-learn"]}
    metadata = dict(
        owner_direction="2026-11-18: current typing format; no peri-islet endocrine, core exocrine or "
                        "twelve macrophage subtype inputs; no QC class in the pseudotime pipeline",
        input_policy=module.TRAJECTORY_INPUT_POLICY, source_root=str(source),
        production_release=receipt["release"], production_revision=receipt["revision"],
        module_matches_production_release=sha(MODULE) == released_sha,
        production_module_sha256=released_sha,
        source_hashes={str(p.relative_to(ROOT)): sha(p) for p in
                       [feature_path, source / "uniform_release.json", MODULE, RECEIPT, EARLIER_SCRIPT,
                        Path(__file__)]},
        python=sys.executable, versions=versions, n_objects=len(objects), n_profiles=int(a.n_obs),
        n_features=len(features), n_donors=int(objects.case_id.nunique()),
        donor_status_counts=objects.donor_status.value_counts().to_dict(),
        object_class_counts=objects.object_class.value_counts().to_dict(), features=features,
        disposition_counts=table.disposition.value_counts().to_dict(),
        n_neighbors=15, metric="cosine", n_diffmap_components=10, plotted_columns=[1, 2, 3, 4, 5],
        root_profile=int(ctx["root"]), root_islet_id=str(root_row.islet_id), root_donor=str(root_row.case_id),
        root_selection="ND-containing profile nearest the ND centroid in raw diffusion columns 1:4",
        pseudotime_direction_flipped=bool(ctx["flipped"]),
        component_signs="As returned by Scanpy; no plotting sign flips or rank transforms",
        feature_associations="Spearman rho on unique fitted profiles; top eight by absolute rho per component",
        inference="Descriptive input-feature associations; no p-values, causal effects, or PCA loadings",
        comparison_with_earlier_fit=summary, ten_core_cell_rule=eligibility,
        served_data_changed=False, live_services_changed=False)
    (OUT / "provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")

    # ---- the two figures of the earlier script, redrawn on this fit --------------------------
    figures = load(EARLIER_SCRIPT, "diffusion_component_figures")
    figures.OUT = OUT
    figures.readable_feature = readable_feature
    figures.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 10,
                                 "axes.labelcolor": figures.INK, "text.color": figures.INK,
                                 "xtick.color": figures.INK, "ytick.color": figures.INK,
                                 "axes.edgecolor": "#A6AEB7", "svg.fonttype": "none"})
    figures.pairwise_figure(objects, metadata)
    figures.association_figure(correlations)
    counts = objects.donor_status.value_counts()
    core = [f for f in features if f.startswith("core_")]
    peri = [f for f in features if f.startswith("peri_")]
    captions = (
        f"Figure 1. Diffusion components 1–5, current typing format. Ten pairwise projections of the first "
        f"five nontrivial diffusion coordinates from the 15-neighbor cosine graph of {len(features)} composition "
        f"inputs. All {len(objects):,} endocrine objects with ten or more core cells from "
        f"{objects.case_id.nunique()} donors are shown: {counts['ND']} ND, {counts['Aab+']} Aab+, and "
        f"{counts['T1D']} T1D. Every fitted profile is unique. Coordinates are the raw Scanpy X_diffmap columns "
        "1–5; stationary column 0 is omitted. Colors and shapes denote donor status. The star marks the same "
        "selected ND root in every panel, chosen in DC1–DC3 only; closeness in a two-dimensional projection "
        "does not reproduce the full root criterion. There is no jitter, rank transform, or sign reorientation. "
        "Component signs are arbitrary.\n\n"
        f"Figure 2. Input associations, current typing format. The eight strongest absolute Spearman "
        f"correlations between each diffusion coordinate and the {len(features)} graph inputs are displayed, "
        "with signs retained. Each input is log1p(region class count / max(core endocrine count, 1)); the "
        "endocrine denominator comprises Beta, Alpha, Delta, and CHGA⁺ hormone-negative cells. "
        f"The {len(core)} core inputs are the four endocrine classes, T Cell CD8a⁺, T Cell CD4⁺, B Cell, "
        "Stromal, blood-vessel endothelium, Neural, lymphatic endothelium, Macrophage Gal3⁺ and Macrophage "
        f"Gal3⁻. The {len(peri)} inputs of the 20-micrometer peri-islet band are Exocrine and the same nine "
        "non-endocrine classes. Macrophage Gal3⁺ and Gal3⁻ are the sums of the six source labels of each "
        "Gal3 sign, taken before the log. Peri-islet endocrine classes, core Exocrine, and the Conflict, Doublet "
        "suspected, Tissue, Unclassified, Hematopoietic CD45⁺, Hematopoietic CD45⁻ and unresolved T cell "
        f"labels are not inputs. All {len(correlations)} associations are exported. Correlations describe inputs "
        "already used to construct the map; they are not additive contributions, causal effects, independent "
        "validation, or PCA loadings. Correlation signs refer to the same saved coordinate orientation as "
        "Figure 1. Spearman correlations can miss non-monotonic relationships. No inferential tests are shown.\n")
    (OUT / "figure_captions.txt").write_text(captions)
    print(json.dumps({"output": str(OUT), "objects": len(objects), "inputs": len(features),
                      "root": str(root_row.islet_id), "comparison": summary, "ten_core_cell_rule": eligibility,
                      "disposition": metadata["disposition_counts"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
