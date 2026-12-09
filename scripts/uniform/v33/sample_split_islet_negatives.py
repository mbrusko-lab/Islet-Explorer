"""Select risk-enriched and fixed-seed comparison fields outside the v33 split-islet flags."""

import argparse
import hashlib
import json
from itertools import combinations
from pathlib import Path

import pandas as pd
import shapely
from screen_split_islets import outlines


def sample_donor(release, review, audit, tag):
    _, objects, _ = outlines(release, review, tag)
    pitch = json.loads(
        (
            release.parents[1] / "data/development/v33-pubapp-handoff/donor_inputs.json"
        ).read_text()
    )[tag]["native_pitch_um_xy"][0]
    index = pd.read_csv(audit / "review_fields.csv")
    positive = set()
    for s in index.loc[index.donor.eq(tag), "members"]:
        positive.update(frozenset(p) for p in combinations(s.split(";"), 2))
    weak = pd.read_csv(audit / "ancestry/current.csv").query("donor==@tag")
    rank = weak.groupby("component")["rank"].min()
    weak = weak[weak.component.map(rank).eq(4)]
    geom = objects.to_numpy()
    source_rows = pd.read_parquet(audit / "discovery" / tag / "pairs.parquet")

    def key(members):
        stable_ids = (tag + " " + " ".join(sorted(members))).encode()
        return hashlib.sha256(stable_ids).hexdigest()[:12]

    i, j = shapely.STRtree(geom).query(geom, predicate="dwithin", distance=20 / pitch)
    pairs = []
    for a, b in zip(i, j):
        if a >= b:
            continue
        ids = frozenset([objects.index[a], objects.index[b]])
        if ids in positive:
            continue
        ga, gb = geom[a], geom[b]
        small, big = sorted([ga, gb], key=lambda g: g.area)
        if small.area * pitch**2 < 150 or big.area * pitch**2 < 650:
            continue
        seam = small.boundary.intersection(big.buffer(3 / pitch)).length / small.length
        gap = small.distance(big) * pitch
        pairs.append(
            {
                "members": ids,
                "key": key(ids),
                "small": small.area * pitch**2,
                "gap": gap,
                "seam": seam,
            }
        )
    negative = pd.DataFrame(pairs)
    chosen = []
    used = set()

    def pick(records, reason):
        for _, r in records.iterrows():
            mem = r["members"]
            if used.intersection(mem):
                continue
            chosen.append((mem, reason))
            used.update(mem)
            return

    if not negative.empty:
        pick(
            negative.sort_values(
                ["seam", "small", "gap", "key"], ascending=[False, False, True, True]
            ),
            "longest close border",
        )
    rows = []
    for r in weak.itertuples():
        ids = frozenset(r.current_uuids.split(";"))
        if any(frozenset(p) in positive for p in combinations(ids, 2)):
            continue
        if objects.loc[sorted(ids)].map(lambda g: g.area * pitch**2).max() < 650:
            continue
        rows.append(
            {
                "members": ids,
                "gap": r.max_join_gap_um,
                "support": r.min_overlap_fraction,
                "objects": len(ids),
                "key": key(ids),
            }
        )
    if rows:
        pick(
            pd.DataFrame(rows).sort_values(
                ["gap", "support", "objects", "key"],
                ascending=[True, False, False, True],
            ),
            "weak classifier component",
        )
    if not source_rows.empty:
        near = source_rows.loc[
            (source_rows.min_area_um2 >= 150)
            & (source_rows.max_area_um2 >= 650)
            & (source_rows.gap_um <= 20)
        ].copy()
        near["members"] = [
            frozenset(t)
            for t in near[["first", "second"]].itertuples(index=False, name=None)
        ]
        near = near[~near.members.isin(positive)]
        if len(near):
            near["key"] = near.members.map(key)
            pick(
                near.sort_values(
                    ["bridge_density", "contact_fraction", "key"],
                    ascending=[False, False, True],
                ),
                "subthreshold stain bridge",
            )
    if not negative.empty:
        pick(negative.sort_values("key"), "fixed-seed close substantial pair")
    rows = []
    for mem, reason in chosen:
        geoms = objects.loc[sorted(mem)].to_numpy()
        bounds = shapely.total_bounds(geoms) * pitch
        rows.append(
            {
                "donor": tag,
                "field_id": key(mem),
                "members": ";".join(sorted(mem)),
                "objects": len(mem),
                "stratum": reason,
                "x_um": (bounds[0] + bounds[2]) / 2,
                "y_um": (bounds[1] + bounds[3]) / 2,
                "min_area_um2": shapely.area(geoms).min() * pitch**2,
                "max_area_um2": shapely.area(geoms).max() * pitch**2,
            }
        )
    return pd.DataFrame(rows), {
        "donor": tag,
        "eligible_close_pairs": len(negative),
        "weak_components": weak.component.nunique(),
        "sampled": len(rows),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for n in ["release", "review", "audit", "output"]:
        p.add_argument(n, type=Path)
    a = p.parse_args()
    release, review, audit, out = map(
        Path.resolve, [a.release, a.review, a.audit, a.output]
    )
    out.mkdir(parents=True, exist_ok=True)
    donors = sorted(
        json.loads(
            (
                release.parents[1]
                / "data/development/v33-pubapp-handoff/donor_inputs.json"
            ).read_text()
        )
    )
    rows = []
    counts = []
    for donor in donors:
        data, c = sample_donor(release, review, audit, donor)
        rows.append(data)
        counts.append(c)
    fields = pd.concat(rows, ignore_index=True)
    fields.to_csv(out / "review_fields.csv", index=False)
    pd.DataFrame(counts).to_csv(out / "sampling.csv", index=False)


if __name__ == "__main__":
    main()
