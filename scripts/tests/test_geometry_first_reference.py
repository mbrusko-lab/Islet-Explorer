"""Native-UUID endpoint candidates stay fixed when diagnostic labels change."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "app/shiny_app/python"))
import paga_pseudotime as trajectory


def rows(n):
    return pd.DataFrame({"qupath_object_id": [f"uuid_{i:03}" for i in range(n)],
                         "case_id": ["donor_a"] * n, "object_class": "Islet", "islet_id": [f"obj_{i}" for i in range(n)]})


def test_support_medoid_and_post_freeze_comparator():
    ds = rows(100)
    ds.loc[3:4, "case_id"] = ["donor_b", "donor_c"]
    ds.loc[95:, "case_id"] = "donor_d"
    dm = np.arange(100, dtype=float).reshape(-1, 1)
    compute = lambda table: trajectory._geometric_references(dm, [.5], np.arange(100), table)
    blind = compute(ds)
    assert blind["selected_endpoint"] == "A"
    assert blind["geometric_reference_uuid"] == "uuid_003"
    assert blind["endpoints"]["A"]["n_donors_in_window"] == 3
    assert blind["nearest_nd"] is None
    ds["donor_status"] = "T1D"
    ds.loc[[3, 99], "donor_status"] = "ND"
    ds.loc[3, "object_class"] = "EndocrineCluster"
    ds["frac_beta"] = np.linspace(1, 0, 100)
    outside = compute(ds)
    assert outside["endpoints"] == blind["endpoints"]
    assert outside["selected_medoid"] == blind["selected_medoid"]
    assert outside["nd_comparator_uuid"] is None  # ND cluster at the medoid and an ND islet outside the window.
    assert outside["nearest_nd"] is None
    ds.loc[[2, 4], "donor_status"] = "ND"
    for nd_donor in ds["case_id"].unique():
        assigned = ds.assign(donor_status=np.where(ds["case_id"] == nd_donor, "ND", "T1D"))
        refs = compute(assigned)
        assert refs["selected_endpoint"] == blind["selected_endpoint"]
        assert refs["selected_medoid"] == blind["selected_medoid"]
    tied = compute(ds)
    assert tied["nd_comparator_uuid"] == "uuid_002"
    assert tied["nearest_nd"]["distance_to_medoid"] == 1
    assert tied["nearest_nd"]["in_selected_window"]


def test_diameter_and_profile_ties_use_native_uuid_independent_of_row_order():
    ds = rows(5)
    ds["qupath_object_id"] = ["d", "b", "c", "a", "x"]
    dm = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=float)
    inv = np.array([0, 1, 2, 3, 3])
    for order in (np.arange(5), np.array([4, 3, 0, 2, 1])):
        result = trajectory._geometric_references(-dm, [.5, .5], inv[order], ds.iloc[order])
        assert result["geometric_reference_uuid"] == "a"
        assert [e["tip_uuid"] for e in result["endpoints"].values()] == ["a", "d"]
        assert result["endpoints"]["A"]["n_objects_in_window"] == 2
    bad = ds.copy()
    bad.loc[1, "qupath_object_id"] = "a"
    with pytest.raises(ValueError, match="unique native"):
        trajectory._geometric_references(dm, [.5, .5], inv, bad)


def test_tied_support_uses_all_donor_proximity_before_tip_uuid():
    ds = rows(40)
    ds.loc[2:3, "case_id"] = ["donor_b", "donor_c"]
    ds.loc[38:, "case_id"] = "donor_d"
    ds.loc[0, "qupath_object_id"] = "z"
    ds.loc[39, "qupath_object_id"] = "a"
    result = trajectory._geometric_references(np.arange(40).reshape(-1, 1), [.5], np.arange(40), ds)
    assert result["selected_endpoint"] == "B"
    assert result["endpoints"]["B"]["tip_uuid"] == "z"
    assert result["endpoints"]["A"]["n_donors_in_window"] == result["endpoints"]["B"]["n_donors_in_window"]
