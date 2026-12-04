# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from prepare_sector_network import align_temporal_profile


@pytest.mark.parametrize("aggregation", ["mean", "max"])
@pytest.mark.parametrize("offset", [0, 1])
def test_temporal_profile_alignment(aggregation, offset):
    index = pd.date_range(f"2023-01-01 {offset:02d}:00", periods=24, freq="h")

    profile = pd.DataFrame({"node": range(24)}, index=index)
    snapshots = index[::3]

    result = align_temporal_profile(profile, snapshots, aggregation)

    assert result.index.equals(snapshots)

    if aggregation == "mean":
        assert result["node"].tolist() == list(range(1, 24, 3))
        assert result["node"].sum() * 3 == profile["node"].sum()
    else:
        assert result["node"].tolist() == list(range(2, 24, 3))


def test_already_aligned_profile():
    index = pd.date_range("2023-01-01", periods=24, freq="h")
    profile = pd.DataFrame({"node": range(24)}, index=index)

    pd.testing.assert_frame_equal(
        align_temporal_profile(profile, index, "mean"), profile
    )
