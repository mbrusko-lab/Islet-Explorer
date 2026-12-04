"""Root selection is geometric, ND-eligible, reproducible and shared with destiny."""
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

from test_live_trajectory_features import COMPONENT_LABELS, feature_table, fit, reset_module, trajectory


def example():
    # A diameter with an isolated tissue profile on the left and a locally
    # supported ND neighborhood. Very unequal donor sampling must not move the
    # local root toward the donor with extra copies of one profile.
    x = np.r_[[-2.], np.linspace(-1, 1, 199)]
    dm = np.column_stack([np.ones(200), x])
    inv = np.r_[np.arange(200), [3, 3, 3]]
    sub = pd.DataFrame({"case_id": np.where(inv % 2 == 0, "2", "1"),
                        "donor_status": np.where((inv < 30) & (inv > 0), "ND", "T1D"),
                        "islet_id": [f"islet_{i:03}" for i in range(len(inv))]})
    return dm, np.array([1., .8]), inv, sub


def test_root_near_supported_tip_is_immune_to_repeated_objects_and_coordinate_sign():
    dm, ev, inv, d = example()
    root, islet, donor = trajectory._peripheral_root(dm, ev, inv, d)
    assert 0 < root < 10
    assert d.loc[d.islet_id == islet, "donor_status"].item() == "ND"
    dup = np.r_[np.arange(len(inv)), np.repeat([4], 55)]
    extra = d.iloc[dup].copy()
    extra["irrelevant_age"] = np.arange(len(extra))
    extra.donor_status = extra.donor_status.replace("T1D", "Aab+")
    assert trajectory._peripheral_root(-dm, ev, inv[dup], extra) == (root, islet, donor)


def test_interior_nd_only_uses_nearest_eligible_object_and_reports_its_identity():
    dm, ev, inv, d = example()
    d["donor_status"] = "Aab+"
    with pytest.raises(ValueError, match="No ND"):
        trajectory._peripheral_root(dm, ev, inv, d)
    # One shared profile, including a non-ND first row and two ND objects.
    shared = np.flatnonzero(inv == 3)
    d.loc[shared[-2:], "donor_status"] = "ND"
    d.loc[shared[-2:], "case_id"] = ["2", "1"]
    d.loc[shared[-2:], "islet_id"] = ["z", "a"]
    assert trajectory._peripheral_root(dm, ev, inv, d) == (3, "a", "1")
    d["donor_status"] = "T1D"
    d.loc[[72, 81, 110], "donor_status"] = "ND"
    assert trajectory._peripheral_root(dm, ev, inv, d)[0] in (72, 110)



def test_public_root_uuid_and_zero_score_on_real_scanpy_graph():
    data = feature_table(COMPONENT_LABELS)
    data["qupath_object_id"] = ["uuid-" + str(i) for i in range(len(data))]
    try:
        with tempfile.TemporaryDirectory() as directory:
            result, ctx = fit(data, directory, "nd_edge")
        assert "error" not in result
        pos = result["root_object_index"]
        assert result["islet_id"][pos] == result["root_islet_id"]
        assert result["object_uuid"][pos] == result["root_uuid"]
        assert ctx["sub"].iloc[pos].donor_status == "ND"
        assert result["pseudotime"][pos] == 0
        np.testing.assert_array_equal(result["pseudotime"], ctx["A"].obs["dpt_pseudotime"].to_numpy()[ctx["inv"]])
    finally:
        reset_module()


def test_shared_profile_has_tied_scores_and_only_one_named_root_even_when_beta_increases():
    dm, ev, inv, data = example()
    data["donor_status"] = "T1D"
    tied = np.flatnonzero(inv == 3)
    data.loc[tied[-2:], "donor_status"] = "ND"
    data.loc[tied[-2:], "islet_id"] = ["z_ND", "a_ND"]
    data["qupath_object_id"] = ["uuid-" + str(i) for i in range(len(data))]
    delta = np.abs(dm[:, 1] - dm[3, 1])
    raw = delta / delta.max()
    data["n_core_Beta cell"] = raw[inv] * 100
    data["n_endocrine_core"] = 100
    graph = SimpleNamespace(n_obs=len(dm), obs=pd.DataFrame(index=range(len(dm))),
                            obsm={"X_diffmap": dm}, uns={"diffmap_evals": ev})
    def dpt(graph):
        assert graph.uns["iroot"] == 3
        graph.obs["dpt_pseudotime"] = raw
    sc = SimpleNamespace(tl=SimpleNamespace(diffmap=lambda *args, **kwargs: None, dpt=dpt))
    ctx = dict(sc=sc, A=graph, sub=data, inv=inv, features=["x"], n_without_inputs=0)
    with patch.object(trajectory, "_context", return_value=ctx):
        result = trajectory.compute_pseudotime()
    np.testing.assert_array_equal(result["pseudotime"], raw[inv])
    assert sum(np.asarray(result["pseudotime"]) == 0) == len(tied)
    assert result["root_islet_id"] == "a_ND"
    assert result["root_object_index"] == tied[-1]
    assert result["root_uuid"] == result["object_uuid"][tied[-1]]
