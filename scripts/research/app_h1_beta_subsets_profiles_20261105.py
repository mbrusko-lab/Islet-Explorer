#!/usr/bin/env python3
"""Describe beta-positive and beta-absent islets in the unchanged app states."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from app_h1_separated_profiles_20261105 import summaries, GROUPS, COLORS, FEATURES, MIDPOINTS

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "output/h1_separated_20261105/data/h1_islet_objects.csv"
APP_STATES = ROOT / "output/app_hypotheses_20261104/shared/app_states.parquet"
OUT = ROOT / "output/h1_beta_subsets_20261105"


def main():
    fig_dir, data_dir = OUT / "figures", OUT / "data"
    fig_dir.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(SOURCE)
    states = pd.read_parquet(APP_STATES).set_index("islet_id")
    assert len(frame) == 1219 and frame.islet_id.is_unique and frame.object_class.eq("Islet").all()
    assert np.allclose(frame.beta_density_mm2, frame.n_beta_core * 1e6 / frame.core_area_um2)
    for field in ["pt_rank", "leiden_0.5"]:
        assert np.allclose(frame[field], states.loc[frame.islet_id, field].astype(float), equal_nan=True)
    assert frame.core_complete.all() and frame.neighborhood_complete_20.all()
    clusters = sorted(states["leiden_0.5"].dropna().astype(int).unique())
    subsets = [("beta_positive", "Islets with ≥1 β cell", frame.loc[frame.n_beta_core.ge(1)]),
               ("beta_absent", "Islets with no β cells", frame.loc[frame.n_beta_core.eq(0)])]
    assert [len(q) for _, _, q in subsets] == [866, 353]
    prepared = {slug: summaries(q, clusters) for slug, _, q in subsets}
    limits = {}
    for field, _, _ in FEATURES:
        maximum_curve = max(float(p["curves"].loc[p["curves"].feature.eq(field), "mean"].max())
                            for p in prepared.values())
        maximum_heatmap = max(float(p["matrices"][field].max().max()) for p in prepared.values())
        limits[field] = (1.05, 1.0) if field == "immune_localization_fraction" else (maximum_curve * 1.06, maximum_heatmap)
    records = []
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10})
    for slug, title, q in subsets:
        p = prepared[slug]
        fig, axes = plt.subplots(2, 2, figsize=(11.6, 6.9), layout="constrained",
                                 gridspec_kw={"width_ratios": [1.05, 1]})
        fig.suptitle(title, fontsize=15)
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
            fig.colorbar(im, ax=heat, shrink=.82, pad=.025).set_label(unit)
        fig.savefig(fig_dir / f"{slug}_app_profiles.png", dpi=180)
        plt.close(fig)
        q[["islet_id", "case_id", "donor_status", "object_class", "n_beta_core", "pt_rank", "leiden_0.5",
           "in_composition_embedding", *[f for f, _, _ in FEATURES]]].to_csv(
               data_dir / f"h1_profiles_{slug}_objects.csv", index=False)
        for name in ["curves", "donor_curves", "donor_clusters"]:
            p[name].to_csv(data_dir / f"h1_profiles_{slug}_{name}.csv", index=False)
        for field, _, _ in FEATURES:
            p["matrices"][field].to_csv(data_dir / f"h1_profiles_{slug}_{field}_heatmap.csv")
        counts = {key: {g: {"objects": int((p[key].donor_status == g).sum()),
                            "donors": int(p[key].loc[p[key].donor_status.eq(g), "case_id"].nunique())}
                        for g in GROUPS} for key in ["pt", "embedded"]}
        detail = []
        for key, label in [("pt", "Pseudotime"), ("embedded", "Composition clusters")]:
            detail.append(label + ": " + ", ".join(
                f"{g}, {counts[key][g]['objects']} islets from {counts[key][g]['donors']} donors" for g in GROUPS) + ".")
        legend = (
            f"{title}. The full subset contains {len(q):,} physical Islet objects from {q.case_id.nunique()} donors. "
            "Subsets are defined by accepted core Beta-cell count (at least one versus zero), without changing the original H1 eligibility. "
            "The first row shows immune cells in the islet core divided by immune cells in the core plus the 0-20 µm peri band. "
            "The second row shows core Beta-cell count divided by core area in mm². "
            f"Left panels show arithmetic object means within 20 fixed bins of the existing app pseudotime rank "
            f"({len(p['pt']):,} islets from {p['pt'].case_id.nunique()} donors). Empty bins appear as gaps without interpolation. "
            f"Right panels average each donor's mean equally within disease group and saved Leiden 0.5 composition cluster "
            f"({len(p['embedded']):,} islets from {p['embedded'].case_id.nunique()} donors). Gray cells have no eligible islets. "
            "Saved pseudotime and Leiden assignments were not refitted for these subsets. Both figures use the same vertical and color scales "
            "for each measurement. The trajectory and embedding subsets are smaller than the full Beta-count subsets. "
            + " ".join(detail) + " No statistical tests or association fits are performed in these descriptive panels."
        )
        if slug == "beta_absent":
            assert (q.beta_density_mm2 == 0).all()
            legend += " All Beta-cell density values are exactly zero by subset definition. Disease-group curves overlap at zero wherever their bins coincide."
        (fig_dir / f"{slug}_app_profiles_legend.txt").write_text(legend + "\n")
        records.append({"subset": slug, "objects": len(q), "donors": int(q.case_id.nunique()),
                        "pseudotime_objects": len(p["pt"]), "embedded_objects": len(p["embedded"]),
                        "counts": counts})
    (data_dir / "h1_profiles_counts.json").write_text(json.dumps(records, indent=2) + "\n")
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()
