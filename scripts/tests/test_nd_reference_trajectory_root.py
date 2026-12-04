"""Root selection is geometric, ND-eligible, reproducible and shared with destiny."""
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from test_live_trajectory_features import COMPONENT_LABELS, feature_table, fit, reset_module, trajectory


def example():
    # The left endpoint has greater donor support. Three objects share one profile.
    dm = np.column_stack([np.ones(200), np.arange(200, dtype=float)])
    inv = np.r_[np.arange(200), [3, 3, 3]]
    sub = pd.DataFrame({"case_id": np.where(inv < 10, inv % 2, 2).astype(str),
                        "donor_status": "T1D", "object_class": "Islet",
                        "qupath_object_id": [f"uuid_{i:03}" for i in range(len(inv))],
                        "islet_id": [f"islet_{i:03}" for i in range(len(inv))]})
    return dm, np.array([1., .8]), inv, sub


def test_public_fit_reports_missing_in_window_nd_islet():
    dm, ev, inv, data = example()
    data.loc[199, "donor_status"] = "ND"
    graph = SimpleNamespace(n_obs=len(dm), obsm={"X_diffmap": dm}, uns={"diffmap_evals": ev})
    ctx = dict(sc=SimpleNamespace(), A=graph, sub=data, inv=inv)
    with patch.object(trajectory, "_context", return_value=ctx):
        result = trajectory.compute_pseudotime()
    assert "No eligible ND anatomical islet" in result["error"]
    assert result["root_policy"] == "nd_after_geometric_endpoint"
    assert result["geometric_reference_uuid"] in set(data.qupath_object_id)
    assert result["nd_comparator_uuid"] is result["root_uuid"] is None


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
        assert ctx["sub"].iloc[pos].object_class == "Islet"
        assert result["nd_comparator_uuid"] == result["root_uuid"]
        assert result["root_policy"] == "nd_after_geometric_endpoint"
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
    data.loc[tied[-1], "qupath_object_id"] = "a_uuid_first"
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
