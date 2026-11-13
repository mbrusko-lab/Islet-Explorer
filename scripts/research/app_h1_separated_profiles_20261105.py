#!/usr/bin/env python3
"""Separate physical-object profiles using the saved November app states."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "output/app_hypotheses_20261104"
OUT = ROOT / "output/h1_separated_20261105"
GROUPS = ["ND", "Aab+", "T1D"]
COLORS = ["#4477AA", "#CC6633", "#228833"]
CLASSES = [("Islet", "islets", "Islets"),
           ("EndocrineCluster", "endocrine_clusters", "Endocrine clusters")]
FEATURES = [("immune_localization_fraction", "Immune cells in core /\nimmune cells in (core + peri)", "Fraction"),
            ("beta_density_mm2", "Core β-cell density\n(cells/mm²)", "Cells/mm²")]
MIDPOINTS = (np.arange(20) + .5) / 20


def summaries(frame, clusters):
    pt = frame.loc[frame.pt_rank.notna()].copy()
    pt["bin"] = np.minimum((20 * pt.pt_rank).astype(int), 19)
    pt["mid"] = (pt["bin"] + .5) / 20
    embedded = frame.loc[frame.in_composition_embedding].copy()
    curves, donor_curves, donor_clusters, matrices = [], [], [], {}
    for field, _, _ in FEATURES:
        curve = pt.groupby(["donor_status", "mid"])[field].agg(["mean", "count"]).reset_index()
        curves.append(curve.assign(feature=field))
        donor_curves.append(pt.groupby(["case_id", "donor_status", "mid"])[field]
                            .agg(["mean", "count"]).reset_index().assign(feature=field))
        means = embedded.groupby(["case_id", "donor_status", "leiden_0.5"])[field]
        means = means.agg(["mean", "count"]).reset_index()
        donor_clusters.append(means.assign(feature=field))
        matrices[field] = (means.groupby(["donor_status", "leiden_0.5"])["mean"].mean()
                           .unstack().reindex(index=GROUPS, columns=clusters))
    return dict(pt=pt, embedded=embedded, curves=pd.concat(curves, ignore_index=True),
                donor_curves=pd.concat(donor_curves, ignore_index=True),
                donor_clusters=pd.concat(donor_clusters, ignore_index=True), matrices=matrices)


def main():
    fig_dir, data_dir = OUT / "figures", OUT / "data"
    fig_dir.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(SOURCE / "h1_h4/data/h1_analysis_objects.csv")
    app = pd.read_parquet(SOURCE / "shared/app_states.parquet").set_index("islet_id")
    assert frame.islet_id.is_unique and len(frame) == 3639
    for field in ["pt_rank", "leiden_0.5"]:
        assert np.allclose(frame[field], app.loc[frame.islet_id, field].astype(float), equal_nan=True)
    assert frame.core_complete.all() and frame.neighborhood_complete_20.all()
    clusters = sorted(app["leiden_0.5"].dropna().astype(int).unique())
    prepared = {kind: summaries(frame.loc[frame.object_class.eq(kind)], clusters)
                for kind, _, _ in CLASSES}
    limits = {}
    for field, _, _ in FEATURES:
        max_curve = max(float(p["curves"].loc[p["curves"].feature.eq(field), "mean"].max())
                        for p in prepared.values())
        max_heat = max(float(p["matrices"][field].max().max()) for p in prepared.values())
        limits[field] = (1.05, 1.0) if field == "immune_localization_fraction" else (max_curve * 1.06, max_heat)

    records = []
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
                         "svg.fonttype": "none"})
    for kind, slug, title in CLASSES:
        q = frame.loc[frame.object_class.eq(kind)].copy()
        p = prepared[kind]
        fig, axes = plt.subplots(2, 2, figsize=(11.6, 6.9), layout="constrained",
                                 gridspec_kw={"width_ratios": [1.05, 1]})
        fig.suptitle(f"Immune distribution and β-cell density in {title.lower()}", fontsize=14)
        for row, (field, label, unit) in enumerate(FEATURES):
            ax, heat = axes[row]
            values = p["curves"].loc[p["curves"].feature.eq(field)]
            for group, color in zip(GROUPS, COLORS):
                series = values.loc[values.donor_status.eq(group)].set_index("mid")["mean"].reindex(MIDPOINTS)
                ax.plot(series.index, series.values, "o-", color=color, ms=3.5, lw=1.2, label=group)
            ax.set(xlabel="App pseudotime rank", ylabel=label, xlim=(0, 1),
                   ylim=(-.025 * limits[field][0], limits[field][0]))
            ax.spines[["top", "right"]].set_visible(False)
            if row == 0:
                ax.set_title("Means by pseudotime bin", loc="left", pad=9)
                ax.legend(loc="upper left", frameon=False, ncol=3, fontsize=9)
            cmap = plt.get_cmap("viridis").copy()
            cmap.set_bad("#e4e4e4")
            im = heat.imshow(p["matrices"][field], cmap=cmap, aspect="auto", vmin=0, vmax=limits[field][1])
            heat.set(xlabel="App composition cluster (Leiden 0.5)", yticks=range(3), yticklabels=GROUPS,
                     xticks=range(len(clusters)), xticklabels=clusters)
            if row == 0:
                heat.set_title("Equal-donor means by composition cluster", loc="left", pad=9)
            colorbar = fig.colorbar(im, ax=heat, shrink=.82, pad=.025)
            colorbar.set_label(unit)
        png = fig_dir / f"{slug}_app_profiles.png"
        fig.savefig(png, dpi=180)
        plt.close(fig)
        objects_file = data_dir / f"h1_profiles_{slug}_objects.csv"
        q[["islet_id", "case_id", "donor_status", "object_class", "pt_rank", "leiden_0.5",
           "in_composition_embedding", *[f for f, _, _ in FEATURES]]].to_csv(objects_file, index=False)
        for name in ["curves", "donor_curves", "donor_clusters"]:
            p[name].to_csv(data_dir / f"h1_profiles_{slug}_{name}.csv", index=False)
        for field, _, _ in FEATURES:
            p["matrices"][field].to_csv(data_dir / f"h1_profiles_{slug}_{field}_heatmap.csv")
        counts = {key: {g: {"objects": int((p[key].donor_status == g).sum()),
                            "donors": int(p[key].loc[p[key].donor_status.eq(g), "case_id"].nunique())}
                        for g in GROUPS} for key in ["pt", "embedded"]}
        text_counts = []
        for key, label in [("pt", "Pseudotime"), ("embedded", "Composition clusters")]:
            text_counts.append(label + ": " + ", ".join(
                f"{g}, {counts[key][g]['objects']} objects from {counts[key][g]['donors']} donors" for g in GROUPS) + ".")
        legend = (
            f"{title} from the current H1 eligible cohort ({len(q):,} objects from {q.case_id.nunique()} donors). "
            "Physical object categories are analyzed separately. The first row measures the number of immune cells "
            "inside the object divided by the number inside the object plus its 0-20 µm peri band. "
            "The second row measures core β-cell count divided by core area in mm². "
            f"Left panels show arithmetic object means within 20 fixed bins of the existing app pseudotime rank "
            f"({len(p['pt']):,} objects from {p['pt'].case_id.nunique()} donors). "
            "Empty bins appear as gaps, without interpolation. "
            f"Right panels average each donor's mean equally within disease group and saved Leiden 0.5 composition cluster "
            f"({len(p['embedded']):,} objects from {p['embedded'].case_id.nunique()} donors). "
            "Gray cells have no eligible objects. The physical endocrine-cluster category is distinct from a Leiden composition cluster. "
            "Pseudotime ranks and Leiden assignments are retained from the app and were not refitted for either physical class. "
            "The islet and endocrine-cluster figures share the same vertical scales and heatmap color scales for each measurement. "
            "The trajectory/embedding subsets are smaller than the H1 disease-comparison cohort. "
            + " ".join(text_counts) + " No statistical tests are performed in these descriptive panels."
        )
        (fig_dir / f"{slug}_app_profiles_legend.txt").write_text(legend + "\n")
        records.append({"object_class": kind, "png": str(png.relative_to(ROOT)), "objects": len(q),
                        "pseudotime_objects": len(p["pt"]), "embedded_objects": len(p["embedded"]),
                        "counts": counts})
    (data_dir / "h1_profiles_counts.json").write_text(json.dumps(records, indent=2) + "\n")
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()
