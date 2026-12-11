# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Tests for geographic transport candidate generation and selection."""

import pandas as pd
import pytest

from scripts.geographic_transport import (
    build_geographic_candidates,
    select_geographic_corridors,
)


def buses(coords):
    return pd.DataFrame(
        coords, columns=["x", "y"], index=[f"b{i}" for i in range(len(coords))]
    )


def pairs(candidates):
    return set(zip(candidates.bus0, candidates.bus1))


@pytest.mark.parametrize(
    "coords, expected",
    [
        ([], set()),
        ([(10, 50)], set()),
        ([(10, 50), (11, 50)], {("b0", "b1")}),
        ([(0, 0), (1, 0), (2, 0), (3, 0)], {("b0", "b1"), ("b1", "b2"), ("b2", "b3")}),
        ([(0, 0), (0, 0), (1, 0)], {("b0", "b1"), ("b0", "b2")}),
        ([(0, 0), (2, 0), (1, 0.1)], {("b0", "b2"), ("b1", "b2")}),
    ],
)
def test_candidate_selection(coords, expected):
    b = buses(coords)
    candidates = build_geographic_candidates(b)
    assert pairs(select_geographic_corridors(candidates, b.index)) == expected


def test_minimum_degree():
    b = buses([(0, 0), (2, 0), (1, 0.1)])
    c = build_geographic_candidates(b)
    assert len(select_geographic_corridors(c, b.index, min_degree=2)) == 3
    assert len(select_geographic_corridors(c, b.index, min_degree=0)) == 3


def test_eligibility_filter_is_respected():
    b = buses([(0, 0), (2, 0), (1, 0.1)])
    c = build_geographic_candidates(b)
    allowed = ~c.bus0.eq("b0") & ~c.bus1.eq("b0")
    assert pairs(select_geographic_corridors(c, b.index, 2, allowed)) == {("b1", "b2")}


def test_antimeridian():
    b = buses([(179, 0), (-179, 0), (170, 0)])
    c = select_geographic_corridors(build_geographic_candidates(b), b.index)
    assert pairs(c) == {("b0", "b1"), ("b0", "b2")}
    assert c.loc[c.bus0.eq("b0") & c.bus1.eq("b1"), "length"].item() == pytest.approx(
        222.39, abs=0.01
    )


def test_global_geometry():
    b = buses([(0, 0), (90, 0), (180, 0), (-90, 0), (0, 90), (0, -90)])
    c = select_geographic_corridors(build_geographic_candidates(b), b.index)
    assert len(c) == 12
    assert (c.length < 11000).all()
    assert set(c.bus0) | set(c.bus1) == set(b.index)


def test_antipodal_diagonal():
    b = buses([(0, 0), (90, 0), (180, 0), (-90, 0)])
    c = select_geographic_corridors(build_geographic_candidates(b), b.index)
    assert len(c) == 4
    assert (c.length < 11000).all()


@pytest.mark.parametrize("coords", [[(0, 91)], [(float("nan"), 0)]])
def test_invalid_coordinates(coords):
    with pytest.raises(ValueError, match="Invalid geographic"):
        build_geographic_candidates(buses(coords))
