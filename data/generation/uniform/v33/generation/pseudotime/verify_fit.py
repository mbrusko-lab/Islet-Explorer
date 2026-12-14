"""Reopen the registered workbook files and check them against the source table, without the producer's code."""
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

NEW = Path(os.environ["V33_PSEUDOTIME"])
SRC, OLD, OUT = NEW / "analysis-source", NEW / "predecessor", NEW / "analysis"
METHOD = "nd_reference_balanced_percentile"
TRAJECTORY = ["pseudotime_raw", "pseudotime_rank", "paga_cluster", "paga_x", "paga_y", "score_endocrine",
              "score_immune", "donor_weight", "one_cell_shift", "few_endocrine_cells", "outside_nd_size_range"]
KEPT = ["case_id", "donor_status", "object_key", "object_class", "area_um2", "n_intra_physical", "n_peri_physical",
        "n_typed_intra_endocrine", "core_complete", "fitted", "reason", "total_cells_core", "total_cells_peri",
        "leiden_cluster", "umap1", "umap2", "frac_alpha", "frac_beta", "frac_delta", "frac_chga", "n_intra_beta"]


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def table(path):
    return pd.read_csv(path, float_precision="round_trip")


def weighted_percentile(score, weight):
    """Share of the weight below a value plus half the weight tied with it."""
    frame = pd.DataFrame({"score": score, "weight": weight})
    tied = frame.groupby("score").weight.sum().sort_index()
    below = tied.cumsum() - tied
    return (frame.score.map(below) + .5 * frame.score.map(tied)).to_numpy()


def verify():
    ready = json.loads((OUT / "workbook_ready.json").read_text())
    assert ready["method"] == METHOD and ready["guards_passed"] and len(ready["files"]) == 8
    assert all(digest(OUT / name) == checksum for name, checksum in ready["files"].items())
    assert not [key for key in ready if key.startswith("root_") or key in ("geometric_reference_uuid", "nd_comparator_uuid")]

    objects = table(OUT / "workbook_object_scores.csv").set_index("object_uuid", verify_integrity=True)
    catalog = table(OUT / "object_score_eligibility.csv").set_index("object_uuid", verify_integrity=True)
    source = table(SRC / "barlow_islet_features.csv").set_index("qupath_object_id", verify_integrity=True)
    prior = table(OLD / "workbook_object_scores.csv").set_index("object_uuid", verify_integrity=True)
    assert len(source) == len(catalog) and len(objects) == int(source.eligible_pair_current.sum())
    assert "is_dpt_root" not in objects
    # The cohort, recounted from the source table: an eligible pair with at least one typed intra beta cell.
    cohort = source.loc[source.eligible_pair_current & source["n_core_Beta cell"].gt(0)]
    GROUPS = {k: int(v) for k, v in cohort.donor_status.value_counts().items()}
    assert set(objects.index) == set(source.index[source.eligible_pair_current])
    assert (objects.index == prior.index).all()
    pd.testing.assert_frame_equal(objects[KEPT], prior[KEPT])       # roster, UMAP, Leiden, fractions unchanged

    # Cohort: an eligible intra-peri pair and at least one typed intra beta cell, recounted from the source table.
    beta = source.loc[objects.index, "n_core_Beta cell"]
    assert (beta.to_numpy() == objects.n_intra_beta.to_numpy()).all()
    assert (objects.fitted.to_numpy() == (beta.to_numpy() > 0)).all()
    fitted = objects[objects.fitted]
    n_donors = fitted.case_id.nunique()
    assert len(fitted) == len(cohort) == ready["n_fitted"] and n_donors == cohort.case_id.nunique() == ready["n_donors"]
    assert fitted.donor_status.value_counts().to_dict() == GROUPS == ready["fitted_by_status"]
    inputs = [entry["column"] for entry in ready["inputs"]]
    assert len(inputs) == 9
    assert objects.loc[~objects.fitted, TRAJECTORY + inputs].isna().all().all()
    assert fitted[TRAJECTORY + inputs].notna().all().all()

    # Every donor has the same share of the axis; objects of one donor share one weight.
    donors = fitted.groupby("case_id").donor_weight
    assert np.allclose(donors.sum(), 1 / n_donors, rtol=0, atol=1e-12)
    assert (donors.nunique() == 1).all()
    assert np.allclose(fitted.donor_weight, 1 / (n_donors * fitted.groupby("case_id").case_id.transform("size")), rtol=1e-12)

    # Pseudotime is the donor-weighted percentile of the score.
    rebuilt = weighted_percentile(fitted.pseudotime_raw.to_numpy(), fitted.donor_weight.to_numpy())
    percentile_error = float(np.abs(rebuilt - fitted.pseudotime_rank).max())
    assert percentile_error <= 1e-12 and fitted.pseudotime_rank.between(0, 1).all()

    # The score is the mean of the two halves; each half is the signed, centred, scaled sum of its inputs.
    assert (np.round((fitted.score_endocrine + fitted.score_immune) / 2, 9) == fitted.pseudotime_raw).all()
    weight = fitted.donor_weight.to_numpy()
    nd = (fitted.donor_status == "ND").to_numpy()
    nd_weight = np.where(nd, 1 / fitted.groupby("case_id").case_id.transform("size").to_numpy(), 0.)
    nd_weight /= nd_weight.sum()
    half_error = centre_error = 0.
    for half in ("endocrine", "immune"):
        total = np.zeros(len(fitted))
        for entry in ready["inputs"]:
            if entry["half"] != half:
                continue
            z = fitted[entry["column"]].to_numpy()
            centre = float((nd_weight * z).sum())
            centre_error = max(centre_error, abs(centre - entry["reference_mean"]))
            total += entry["direction"] * (z - centre)
        scale = np.sqrt((weight * (total - (weight * total).sum()) ** 2).sum())
        assert abs(scale - ready["half_scales"][half]) <= 1e-12
        half_error = max(half_error, float(np.abs(total / scale - fitted[f"score_{half}"]).max()))
    assert half_error <= 1e-12 and centre_error <= 1e-12
    assert abs(float((nd_weight * fitted.pseudotime_raw).sum())) <= 1e-8        # zero is the ND mean
    assert (fitted.few_endocrine_cells == (fitted.n_typed_intra_endocrine <= 2)).all()

    # Donor table and the five tables that do not change.
    donor = table(OUT / "workbook_donor_scores.csv").set_index("case_id", verify_integrity=True)
    composition = objects.groupby("case_id").size()
    assert len(donor) == 20 and set(donor.index) == set(composition.index)
    by_donor = fitted.groupby("case_id").pseudotime_rank
    np.testing.assert_array_equal(donor.n_objects, by_donor.size().reindex(donor.index, fill_value=0))
    np.testing.assert_array_equal(donor.n_composition_objects, composition.loc[donor.index])
    assert np.allclose(donor.median_pseudotime, by_donor.median().reindex(donor.index), rtol=0, atol=1e-15, equal_nan=True)
    summary_fields = ["median_score", "q25", "q75", "min_score", "max_score", "median_pseudotime",
                      "q25_pseudotime", "q75_pseudotime", "median_score_endocrine", "median_score_immune"]
    assert donor.loc[donor.n_objects.eq(0), summary_fields].isna().all().all()
    assert np.allclose(donor.retained_share, donor.n_objects / donor.n_composition_objects)
    for name in ready["predecessor"]["unchanged_tables"]:
        assert digest(OUT / name) == digest(OLD / name), name

    yield_donor = (objects.groupby(["case_id", "donor_status", "object_class"]).fitted
                   .agg(n_composition_objects="size", n_fitted="sum").reset_index())
    yield_group = (objects.groupby(["donor_status", "object_class"]).fitted
                   .agg(n_composition_objects="size", n_fitted="sum").reset_index())
    for frame in (yield_donor, yield_group):
        frame["retained_share"] = frame.n_fitted / frame.n_composition_objects
    yield_donor.to_csv(OUT / "yield_by_donor_class.csv", index=False)
    yield_group.to_csv(OUT / "yield_by_group_class.csv", index=False)
    receipt = dict(method=METHOD, n_anatomical=len(catalog), n_composition_objects=len(objects), n_fitted=len(fitted),
                   n_donors=n_donors, fitted_by_status=GROUPS, max_abs_percentile_error=percentile_error,
                   max_abs_half_score_error=half_error, max_abs_reference_mean_error=centre_error,
                   nd_weighted_mean_score=float((nd_weight * fitted.pseudotime_raw).sum()),
                   distinct_scores=int(fitted.pseudotime_raw.nunique()),
                   pseudotime_range=[float(fitted.pseudotime_rank.min()), float(fitted.pseudotime_rank.max())],
                   workbook_ready_sha256=digest(OUT / "workbook_ready.json"), files=ready["files"],
                   checks=["counts", "cohort recounted from the source table", "excluded objects empty",
                           "equal donor totals", "percentile rebuilt from score and weights",
                           "halves rebuilt from the nine input scores", "zero is the ND mean",
                           "roster, UMAP, Leiden and fractions equal the predecessor",
                           "five unchanged tables byte-identical"])
    tmp = OUT / "trajectory_science_verification.pending"
    tmp.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    tmp.replace(OUT / "trajectory_science_verification.json")
    print(json.dumps({k: v for k, v in receipt.items() if k not in ("files", "checks")}, indent=2))


if __name__ == "__main__":
    verify()
