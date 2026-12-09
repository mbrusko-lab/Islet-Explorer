"""Exercise native-geometry and member identity checks for reviewed split islands."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from shapely import box, union_all

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform/v33"))
from recheck_endocrine import confirmed_split_groups, fit_confirmed_group


def test_confirmed_split_requires_disjoint_known_uuids_and_reviewed_footprint():
    members = pd.Series({"first": box(1, 2, 2, 3), "second": box(4, 2, 5, 3)})
    row = {
        "member_uuids": ["second", "first"],
        "footprint_wkb": box(1, 2, 5, 3).wkb_hex,
    }
    groups = confirmed_split_groups([row], "A", members)
    assert groups[0][0] == ("first", "second")
    with pytest.raises(ValueError, match="repeated member"):
        confirmed_split_groups([row, row], "A", members)
    with pytest.raises(ValueError, match="missing, retired"):
        confirmed_split_groups(
            [{**row, "member_uuids": ["missing", "second"]}], "A", members
        )
    with pytest.raises(ValueError, match="misses a listed member"):
        confirmed_split_groups(
            [{**row, "footprint_wkb": box(1, 2, 2, 3).wkb_hex}], "A", members
        )


def test_new_core_fits_whole_cells_and_preserves_neighbors_and_tissue():
    members = pd.Series({"a": box(1, 3, 3, 7), "b": box(7, 3, 9, 7)})
    roi = box(1, 3, 9, 7)
    tissue = box(0, 0, 10, 10)
    shapes = np.array([box(4, 4, 5, 5), box(6, 4, 7, 5)])
    parent = pd.Series([None, "outside"], index=["gained", "occupied"])
    result, added = fit_confirmed_group(
        roi, members, pd.Series(dtype=object), tissue, shapes, parent
    )
    assert list(added) == ["gained"]
    assert result.covers(shapes[0]) and result.intersection(shapes[1]).area == 0
    assert result.covers(union_all(members))
    with pytest.raises(ValueError, match="unlisted endocrine"):
        fit_confirmed_group(
            roi, members, pd.Series([shapes[0]]), tissue, shapes, parent
        )
    with pytest.raises(ValueError, match="no continuous"):
        fit_confirmed_group(
            roi,
            members,
            pd.Series(dtype=object),
            union_all([members.a, members.b]),
            shapes,
            parent,
        )
