"""Assemble the eight registered workbook tables and their provenance from the pinned fit.

Three tables change (objects, donors, donor model) and five are copied byte for byte from the predecessor release.
The object roster, UMAP, Leiden clusters and endocrine fractions are the predecessor's; only the trajectory
columns are replaced.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent / "recompute/scripts")]
import roots  # noqa: E402
import workbook_donor_results  # noqa: E402  (the generation's donor model, model_rows)

NEW = Path(os.environ["V33_PSEUDOTIME"])
PRODUCER = roots.REPO / "data/generation/uniform/balanced_pseudotime.py"
SRC, OLD, FIT, OUT = NEW / "analysis-source", NEW / "predecessor", NEW / "analysis" / "fit", NEW / "analysis"
METHOD = "nd_reference_balanced_percentile"
UNCHANGED = ["workbook_leiden_stability.csv", "workbook_endpoints.csv", "workbook_contrasts.csv",
             "workbook_cluster_composition.csv", "workbook_marker_profiles.csv"]
RETIRED = ["root_uuid", "root_islet_id", "root_donor", "root_method", "root_policy", "geometric_reference_uuid",
           "nd_comparator_uuid", "root_object_key", "reference_selection", "paga_ready_sha256", "features",
           "n_without_inputs", "n_profiles"]
INPUT_COLUMNS = ["z_beta", "z_alpha", "z_delta", "z_chga", "z_cd8a_t", "z_cd4_t", "z_b",
                 "z_macrophage_gal3_pos", "z_macrophage_gal3_neg"]
NUMERIC = ["pseudotime_raw", "pseudotime_rank", "paga_x", "paga_y", "score_endocrine", "score_immune",
           "donor_weight", *INPUT_COLUMNS, "one_cell_shift"]
FLAGS = ["few_endocrine_cells", "outside_nd_size_range"]


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def table(path):
    return pd.read_csv(path, float_precision="round_trip")


def read_json(path):
    return json.loads(Path(path).read_text())


def save_json(path, value):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def plain(value):
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return None if value is pd.NA else value


def feature_records(features):
    """Rows of the feature table for JSON: missing values as null, donor counts as integers."""
    rows = features.astype(object).where(features.notna(), None).to_dict("records")
    for row in rows:
        for key in ("n_donors", "n_t1d_donors", "n_donors_same_sign"):
            if row[key] is not None:
                row[key] = int(row[key])
        row["estimable"] = bool(row["estimable"])
    return rows


def check_inputs():
    for line in (NEW / "inputs.sha256").read_text().splitlines():
        checksum, name = line.split(maxsplit=1)
        assert digest(NEW / name) == checksum, name
    prev = read_json(OLD / "workbook_ready.json")
    assert all(digest(OLD / name) == checksum for name, checksum in prev["files"].items())
    assert digest(SRC / "barlow_islet_features.csv") == prev["input_sha256"]["trajectory_features"]
    assert digest(SRC / "donor_metadata.csv") == prev["input_sha256"]["donor_metadata"]
    return prev


def register():
    prev = check_inputs()
    fit = read_json(FIT / "balanced_ready.json")
    assert fit["method"] == METHOD and fit["passed"] and all(g["passed"] for g in fit["guards"].values())
    assert all(digest(FIT / name) == checksum for name, checksum in fit["files"].items())
    assert fit["features_sha256"] == digest(SRC / "barlow_islet_features.csv")
    assert fit["producer_sha256"] == digest(PRODUCER)
    assert fit["display_graph"] is not None and fit["display_graph"]["layout_key"] == "X_draw_graph_fa"

    prior = table(OLD / "workbook_object_scores.csv").set_index("object_uuid", verify_integrity=True)
    scores = table(FIT / "balanced_object_scores.csv").set_index("object_uuid", verify_integrity=True)
    fitted = prior.index[prior.fitted]
    source = table(SRC / "barlow_islet_features.csv")
    assert len(prior) == int(source.eligible_pair_current.sum()) and len(scores) == len(fitted)
    assert set(fitted) == set(scores.index)
    scores = scores.loc[fitted]
    # The producer's cohort table and the registered roster describe the same objects.
    for old, new in [("case_id", "case_id"), ("donor_status", "donor_status"), ("object_class", "object_class"),
                     ("n_typed_intra_endocrine", "n_endocrine")]:
        assert (prior.loc[fitted, old].to_numpy() == scores[new].to_numpy()).all(), old
    assert ((prior.loc[fitted, "total_cells_core"] + prior.loc[fitted, "total_cells_peri"]).to_numpy()
            == scores.n_cells.to_numpy()).all()
    assert np.allclose(prior.loc[fitted, "area_um2"], scores.area_um2, rtol=1e-12, atol=0)

    objects = prior.drop(columns=["is_dpt_root", "pseudotime_raw", "pseudotime_rank", "paga_cluster", "paga_x",
                                  "paga_y"]).copy()
    values = scores.rename(columns={"score": "pseudotime_raw", "pseudotime": "pseudotime_rank"})
    for name in NUMERIC:
        objects[name] = np.nan
        objects.loc[fitted, name] = values[name].to_numpy(float)
    objects["paga_cluster"] = pd.array([pd.NA] * len(objects), dtype="Int64")
    objects.loc[fitted, "paga_cluster"] = values.paga_cluster.to_numpy(int)
    for name in FLAGS:
        objects[name] = pd.array([pd.NA] * len(objects), dtype="boolean")
        objects.loc[fitted, name] = values[name].to_numpy(bool)
    order = [c for c in prior.columns if c != "is_dpt_root"]
    objects = objects[order + [c for c in objects.columns if c not in order]]
    trajectory = [*NUMERIC, "paga_cluster", *FLAGS]
    assert objects.loc[~objects.fitted, trajectory].isna().all().all()
    assert objects.loc[objects.fitted, trajectory].notna().all().all()
    assert np.isfinite(objects.loc[objects.fitted, NUMERIC]).all().all()

    scored = objects[objects.fitted].reset_index()
    by = scored.groupby(["case_id", "donor_status"])
    donor = by.pseudotime_raw.agg(
        n_objects="size", median_score="median", q25=lambda x: x.quantile(.25), q75=lambda x: x.quantile(.75),
        min_score="min", max_score="max").reset_index()
    rank = by.pseudotime_rank.agg(median_pseudotime="median", q25_pseudotime=lambda x: x.quantile(.25),
                                  q75_pseudotime=lambda x: x.quantile(.75)).reset_index()
    halves = by[["score_endocrine", "score_immune"]].median().rename(
        columns={"score_endocrine": "median_score_endocrine", "score_immune": "median_score_immune"}).reset_index()
    keys = ["case_id", "donor_status"]
    roster = objects.groupby(keys).size().rename("n_composition_objects").reset_index()
    summaries = donor.merge(rank, on=keys, validate="one_to_one").merge(halves, on=keys, validate="one_to_one")
    donor = roster.merge(summaries, on=keys, how="left", validate="one_to_one")[
        [*summaries.columns, "n_composition_objects"]]
    donor["n_objects"] = donor.n_objects.fillna(0).astype(int)
    donor["retained_share"] = donor.n_objects / donor.n_composition_objects
    meta = table(SRC / "donor_metadata.csv")[["case_id", "age_years_npod", "sex"]].rename(
        columns={"age_years_npod": "age_years"})
    donor = donor.merge(meta, on="case_id", validate="one_to_one")
    assert len(donor) == 20 and donor.n_objects.sum() == len(fitted) and donor.n_composition_objects.sum() == len(prior)
    fitted_donors = donor.loc[donor.n_objects.gt(0)]
    produced = table(FIT / "balanced_donors.csv").set_index("case_id", verify_integrity=True)
    assert set(produced.index) == set(fitted_donors.case_id) and len(fitted_donors) == fit["n_donors"]
    produced = produced.loc[fitted_donors.case_id]
    assert np.allclose(produced.median_pseudotime, fitted_donors.median_pseudotime, rtol=0, atol=1e-12)
    assert (produced.n_eligible_objects.to_numpy() == fitted_donors.n_composition_objects.to_numpy()).all()

    model, completeness = workbook_donor_results.model_rows(fitted_donors)

    objects.reset_index().to_csv(OUT / "workbook_object_scores.csv", index=False)
    donor.to_csv(OUT / "workbook_donor_scores.csv", index=False)
    model.to_csv(OUT / "workbook_model.csv", index=False)
    completeness.to_csv(OUT / "model_donor_covariate_completeness.csv", index=False)
    for name in [*UNCHANGED, "leiden_ready.json", "object_score_eligibility.csv"]:
        shutil.copyfile(OLD / name, OUT / name)
    assert set(prev["files"]) == {"workbook_object_scores.csv", "workbook_donor_scores.csv", "workbook_model.csv",
                                  *UNCHANGED}
    # The object call of 2026-12-07 changed these tables' objects, so they are not compared with a live release.
    live = "not applicable: recomputed by this generation"

    features = table(FIT / "balanced_features.csv")
    ready = {key: value for key, value in prev.items() if key not in RETIRED}
    ready.update(
        method=METHOD,
        files={name: digest(OUT / name) for name in prev["files"]},
        n_fitted=int(objects.fitted.sum()), n_donors=int(len(fitted_donors)),
        guards_passed=True, guards=fit["guards"],
        inputs=fit["settings"]["inputs"], settings=fit["settings"],
        reference=dict(status=fit["settings"]["reference_status"], n_donors=fit["n_reference_donors"],
                       n_objects=fit["n_reference_objects"]),
        fitted_by_status=fit["fitted_by_status"], half_scales=fit["half_scales"],
        donor_weight="Every fitted donor carries the same total weight; a fitted object's weight is "
                     "1 / (fitted donors x fitted objects of its donor).",
        retained_share_by_donor={str(r.case_id): dict(donor_status=r.donor_status, n_fitted=int(r.n_objects),
                                                      n_composition_objects=int(r.n_composition_objects),
                                                      retained_share=float(r.retained_share))
                                 for r in donor.itertuples()},
        layout_key=fit["display_graph"]["layout_key"], display_graph=fit["display_graph"],
        feature_roles=fit["feature_roles"], feature_results=feature_records(features),
        measurements={key: fit[key] for key in [
            "input_share_of_score_variance", "spearman_between_halves", "donor_weighted_correlation_between_halves",
            "leave_one_input_out_spearman", "leave_one_donor_out", "size_association_within_donor", "tails",
            "setting_variants", "no_effect_simulation", "relabelling_test", "disease_states", "beta_share", "flags",
            "one_cell_changes"]},
        fit=dict(balanced_ready_sha256=digest(FIT / "balanced_ready.json"), files=fit["files"],
                 producer_sha256=fit["producer_sha256"], software=fit["software"],
                 image="e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2"),
        predecessor=dict(workbook_ready_sha256=digest(OLD / "workbook_ready.json"),
                         unchanged_tables=UNCHANGED, unchanged_tables_equal_live_dev_release=live),
        trajectory_description=fit["description"],
        column_definitions=dict(
            pseudotime_rank="Donor-balanced percentile of the score among the fitted objects, 0-1.",
            pseudotime_raw="The score: mean of the two half-scores; 0 is the ND mean.",
            score_endocrine="Endocrine-composition half of the score.", score_immune="Immune half of the score.",
            donor_weight="The object's share of the axis.",
            one_cell_shift="Largest change in the object's percentile when one of its cells is added, removed or "
                           "called another input class, everything else unchanged.",
            few_endocrine_cells="One or two typed intra endocrine cells.",
            outside_nd_size_range="Endocrine or total cell count outside the range of the ND objects.",
            paga="paga_x, paga_y and paga_cluster are the display graph of the two half-scores."))
    save_json(OUT / "workbook_ready.json", plain(ready))
    reopened = read_json(OUT / "workbook_ready.json")
    assert all(digest(OUT / name) == value for name, value in reopened["files"].items())
    assert not set(RETIRED) & set(reopened) and len(reopened["files"]) == 8
    print("registered", {name: value[:16] for name, value in reopened["files"].items()})


if __name__ == "__main__":
    if sys.argv[1:] != ["register", METHOD]:
        raise SystemExit(f"Use: register {METHOD}")
    register()
