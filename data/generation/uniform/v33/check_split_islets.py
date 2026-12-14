"""Check every current endocrine object for an islet fragmented across multiple UUIDs."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

import audit_split_ancestry as ancestry
import pandas as pd
import screen_split_islets as imaging
import shapely
from scipy.cluster.hierarchy import DisjointSet
from write_split_islet_review import verify_sources


def render_tables(release, review, destination):
    """Group overlapping alerts into fields. A field does not assert that all its objects belong together."""
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    inputs = json.loads((bundle / "donor_inputs.json").read_text())
    declared = {
        x["imageName"]
        for x in json.loads((review / "qupath/project.qpproj").read_text())["images"]
    }
    census = (
        pd.read_csv(destination / "ancestry/census.csv")
        .query('state=="current"')
        .set_index("donor")
    )
    if (
        declared != set(inputs)
        or declared != set(census.index)
        or not census.index.is_unique
    ):
        raise ValueError("Project donors and audited donors do not agree")
    imaging.aggregate(release, review, destination / "discovery")
    if (destination / "visual/source_geometry.json").exists():
        verify_sources(destination)
    atlas = pd.read_csv(destination / "ancestry/current.csv")
    fields = []
    summaries = []
    control_rows = []
    controls = json.loads(
        Path(__file__).with_name("split_islet_controls.json").read_text()
    )
    historic = pd.read_csv(destination / "ancestry/previous.csv")
    for donor in sorted(inputs):
        before, geoms, cross = imaging.outlines(release, review, donor)
        image_folder = destination / "discovery" / donor
        obj = pd.read_parquet(image_folder / "objects.parquet")
        if (
            not obj.index.is_unique
            or set(obj.index) != set(geoms.index)
            or int(census.at[donor, "objects"]) != len(geoms)
        ):
            raise ValueError(
                f"{donor} endocrine census does not match the checked UUIDs"
            )
        regions = pd.read_csv(image_folder / "islands.csv")
        ann = atlas.loc[atlas.donor.eq(donor)]
        current_ids = set(geoms.index)
        evidence = []
        for row in regions.itertuples():
            evidence.append(
                (
                    "stain",
                    row.candidate_id,
                    set(row.members.split(";")),
                    int(row.high_support_pairs),
                )
            )
        for row in ann.loc[ann["rank"] < 4].itertuples():
            evidence.append(
                (
                    "classifier",
                    str(row.component),
                    set(row.current_uuids.split(";")),
                    int(row.rank == 1),
                )
            )
        links = DisjointSet()
        for kind, ref, ids, score in evidence:
            if len(ids) < 2 or not ids <= current_ids:
                raise ValueError(f"{donor} has a candidate group with invalid members")
            first = min(ids)
            links.add(first)
            for uid in ids:
                links.add(uid)
                links.merge(first, uid)
        core_names = pd.read_parquet(
            review / "objects" / (donor + ".parquet"), columns=["new_name"]
        ).new_name
        donor_rows = []
        pitch = inputs[donor]["native_pitch_um_xy"][0]
        for ids in links.subsets():
            src = [e for e in evidence if e[2] & ids]
            sources = {e[0] for e in src}
            mechanisms_agree = any(
                len(i[2] & j[2]) >= 2
                for i in src
                if i[0] == "stain"
                for j in src
                if j[0] == "classifier"
            )
            strong_stain = any(e[0] == "stain" and e[3] for e in src)
            if mechanisms_agree:
                priority = "both screens"
            elif strong_stain:
                priority = "strong stain continuity"
            elif "stain" in sources:
                priority = "stain screen"
            else:
                priority = "classifier screen"
            selected = sorted(ids)
            bounds = shapely.total_bounds(geoms.loc[selected].to_numpy()) * pitch
            key = sha256((donor + " " + " ".join(selected)).encode()).hexdigest()[:12]
            donor_rows.append(
                {
                    "donor": donor,
                    "field_id": key,
                    "screen": priority,
                    "members": ";".join(selected),
                    "objects": len(ids),
                    "object_names": ";".join(core_names.loc[selected]),
                    "x_um": round((bounds[0] + bounds[2]) / 2, 1),
                    "y_um": round((bounds[1] + bounds[3]) / 2, 1),
                    "width_um": round(bounds[2] - bounds[0], 1),
                    "height_um": round(bounds[3] - bounds[1], 1),
                    "stain_groups": ";".join(
                        sorted({e[1] for e in src if e[0] == "stain"})
                    ),
                    "classifier_components": ";".join(
                        sorted({e[1] for e in src if e[0] == "classifier"})
                    ),
                }
            )
        fields.extend(donor_rows)
        summaries.append(
            {
                "donor": donor,
                "previous_objects": len(before),
                "current_objects": len(geoms),
                "nearby_pairs_sharing_stain_region": len(
                    pd.read_parquet(image_folder / "pairs.parquet")
                ),
                "stain_groups": len(regions),
                "classifier_components": ann.loc[
                    ann["rank"] < 4, "component"
                ].nunique(),
                "weak_only_classifier_components": len(
                    set(ann.loc[ann["rank"] == 4, "component"])
                    - set(ann.loc[ann["rank"] < 4, "component"])
                ),
                "fields": len(donor_rows),
                "both_screens": sum(x["screen"] == "both screens" for x in donor_rows),
                "flagged_objects": len(links),
            }
        )
        for ref in controls["confirmed_islands"].get(donor, []):
            ids = set(ref["members"])
            prior = pd.read_parquet(image_folder / "before/objects.parquet").loc[
                sorted(ids)
            ]
            same = prior.broad.nunique() == 1 and prior.broad.iloc[0] > 0
            prior_evidence = pd.read_parquet(
                image_folder / "before/review_pairs.parquet"
            )
            connected = prior_evidence.loc[
                prior_evidence["first"].isin(ids) & prior_evidence.second.isin(ids)
            ]
            classifier = historic[historic.donor.eq(donor) & historic["rank"].lt(4)]
            exact = any(set(u.split(";")) == ids for u in classifier.current_uuids)
            successors = cross.current_uuid.loc[sorted(ids)].unique()
            passed = bool(
                same and len(connected) > 0 and exact and len(successors) == 1
            )
            control_rows.append(
                {
                    "donor": donor,
                    "control": ref["object_name"],
                    "kind": "confirmed island",
                    "original_objects": len(ids),
                    "shared_image_region": bool(same),
                    "linked_fragments": len(
                        set(connected["first"]) | set(connected.second)
                    ),
                    "exact_classifier_group": exact,
                    "pass_check": passed,
                }
            )
        for a, b in controls["distinct_islands"].get(donor, []):
            ua, ub = cross.at[a, "current_uuid"], cross.at[b, "current_uuid"]
            rowa, rowb = obj.loc[ua], obj.loc[ub]
            separate_maps = rowa.broad != rowb.broad or rowa.broad == 0
            same_flag = any({ua, ub} <= e[2] for e in evidence)
            control_rows.append(
                {
                    "donor": donor,
                    "control": core_names[ua] + " / " + core_names[ub],
                    "kind": "distinct islands",
                    "shared_image_region": not separate_maps,
                    "pass_check": bool(ua != ub and not same_flag),
                }
            )
    names = [
        "donor",
        "field_id",
        "screen",
        "members",
        "objects",
        "object_names",
        "x_um",
        "y_um",
        "width_um",
        "height_um",
        "stain_groups",
        "classifier_components",
    ]
    queue = pd.DataFrame(fields, columns=names).sort_values(["donor", "x_um", "y_um"])
    table = pd.DataFrame(summaries)
    checks = pd.DataFrame(control_rows)
    expected = json.loads((review / "verification.json").read_text())["current_objects"]
    if table.current_objects.sum() != expected:
        raise ValueError("Checked census differs from native verification")
    queue.to_csv(destination / "review_fields.csv", index=False)
    table.to_csv(destination / "donor_counts.csv", index=False)
    checks.to_csv(destination / "controls.csv", index=False)
    if not checks.pass_check.all():
        raise ValueError(
            "Split-islet control failed: "
            + ", ".join(checks.loc[~checks.pass_check, "control"])
        )
    return queue, table, checks


def run(release, review, archive, dest, workers):
    import subprocess
    import sys

    if (dest / "visual/source_geometry.json").exists():
        # Preserve the link between completed visual review and its exact inputs.
        imaging.aggregate(release, review, dest / "discovery")
        verify_sources(dest)
    dest.mkdir(exist_ok=True, parents=True)
    subprocess.run(
        [
            sys.executable,
            ancestry.__file__,
            str(release),
            str(review),
            str(archive),
            str(dest / "ancestry"),
            "--workers",
            str(workers),
        ],
        check=True,
    )
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    donors = sorted(json.loads((bundle / "donor_inputs.json").read_text()))
    with ProcessPoolExecutor(workers) as pool:
        futures = [
            pool.submit(imaging.screen, release, review, dest / "discovery", donor)
            for donor in donors
        ]
        for job in futures:
            job.result()
    from render_split_islet_check import render

    result = render_tables(release, review, dest)
    render(release, review, dest, workers)
    render(release, review, dest, workers, distinguish_members=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release", type=Path)
    p.add_argument("review", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--summarize-existing", action="store_true")
    a = p.parse_args()
    release, review = a.release.resolve(), a.review.resolve()
    dest = a.out.resolve() if a.out else review / "split-islet-audit"
    if a.summarize_existing:
        render_tables(release, review, dest)
    else:
        run(release, review, a.archive.resolve(), dest, a.workers)
