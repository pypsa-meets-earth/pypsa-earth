# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Geographic candidate corridors independent of the electricity topology.

Inspired by the Gabriel/Delaunay corridor selection in PyPSA-Eur PR #2351.
Unit-sphere geometry avoids a Europe-specific projection and longitude seams.
Lengths are great-circle distances, not routed road distances.
"""

import logging

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, Delaunay, KDTree

logger = logging.getLogger(__name__)


def _candidate_edges(points):
    """Return candidate index pairs on the sphere, including degenerate layouts."""
    if len(points) <= 3:
        return np.column_stack(np.triu_indices(len(points), 1))

    centered = points - points.mean(axis=0)
    _, singular, axes = np.linalg.svd(centered, full_matrices=False)
    rank = np.count_nonzero(singular > singular[0] * 1e-10)
    if rank == 1:
        order = np.argsort(centered @ axes[0])
        return np.sort(np.column_stack([order[:-1], order[1:]]), axis=1)
    if rank == 2:
        triangles = Delaunay(centered @ axes[:2].T, qhull_options="QJ").simplices
    else:
        triangles = ConvexHull(points, qhull_options="QJ").simplices
    edges = np.concatenate(
        [triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [0, 2]]]
    )
    return np.unique(np.sort(edges, axis=1), axis=0)


def build_geographic_candidates(buses: pd.DataFrame) -> pd.DataFrame:
    """Build undirected candidates from bus x/y coordinates in EPSG:4326.

    Return bus0, bus1, great-circle length in km and a spherical Gabriel flag.
    Co-located buses are linked to a representative rather than triangulated twice.
    No land/sea or infrastructure eligibility is assumed here.
    """
    buses = buses.sort_index()
    if not buses.index.is_unique:
        raise ValueError("Bus names must be unique.")
    coords = buses[["x", "y"]].to_numpy(dtype=float)
    if not np.isfinite(coords).all() or (np.abs(coords[:, 1]) > 90).any():
        raise ValueError("Invalid geographic bus coordinates.")
    lon, lat = np.deg2rad(coords).T
    xyz = np.column_stack(
        [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
    )
    points, inverse = np.unique(xyz.round(12), axis=0, return_inverse=True)
    representatives = np.full(len(points), len(buses), dtype=int)
    np.minimum.at(representatives, inverse, np.arange(len(buses)))
    edges = _candidate_edges(points)
    a, b = points[edges[:, 0]], points[edges[:, 1]]
    midpoint = (a + b) / 2
    radius = np.linalg.norm(a - b, axis=1) / 2
    if len(edges):
        nearest = KDTree(points).query(midpoint)[0]
        gabriel = nearest >= radius - 1e-10
        # Antipodal endpoints have no unique shortest great-circle arc.
        if len(points) > 2:
            gabriel &= radius < 1 - 1e-12
        length = 6371.0 * 2 * np.arcsin(np.clip(radius, 0, 1))
    else:
        gabriel = np.empty(0, dtype=bool)
        length = np.empty(0)
    pairs = representatives[edges]
    duplicate = np.flatnonzero(representatives[inverse] != np.arange(len(buses)))
    pairs = np.concatenate(
        [pairs, np.column_stack([representatives[inverse[duplicate]], duplicate])]
    )
    names = buses.index.to_numpy()[np.sort(pairs, axis=1)]
    return pd.DataFrame(
        {
            "bus0": names[:, 0],
            "bus1": names[:, 1],
            "length": np.r_[length, np.zeros(len(duplicate))],
            "gabriel_edge": np.r_[gabriel, np.ones(len(duplicate), dtype=bool)],
        }
    )


def select_geographic_corridors(
    candidates: pd.DataFrame,
    buses: pd.Index,
    min_degree: int = 1,
    allowed: pd.Series | None = None,
) -> pd.DataFrame:
    """Select allowed Gabriel edges, then shortest edges up to a minimum degree.

    A zero minimum degree retains all allowed candidates. Eligibility is supplied
    by the caller; excluded corridors are never restored during augmentation.
    """
    if not isinstance(min_degree, (int, np.integer)) or min_degree < 0:
        raise ValueError("min_degree must be a non-negative integer.")
    if allowed is None:
        allowed = pd.Series(True, index=candidates.index)
    else:
        allowed = (
            allowed.reindex(candidates.index, fill_value=False)
            .fillna(False)
            .astype(bool)
        )
    if min_degree == 0:
        return candidates.loc[allowed].copy()
    selected = allowed & candidates.gabriel_edge
    degree = dict.fromkeys(buses, 0)
    for u, v in candidates.loc[selected, ["bus0", "bus1"]].itertuples(
        index=False, name=None
    ):
        degree[u] += 1
        degree[v] += 1
    remaining = candidates.loc[allowed & ~selected].sort_values("length", kind="stable")
    for i, row in remaining.iterrows():
        if min(degree[row.bus0], degree[row.bus1]) < min_degree:
            selected.at[i] = True
            degree[row.bus0] += 1
            degree[row.bus1] += 1
    unmet = sum(d < min_degree for d in degree.values())
    if unmet:
        logger.warning(
            "%d of %d buses have fewer than %d eligible corridors.",
            unmet,
            len(degree),
            min_degree,
        )
    return candidates.loc[selected].copy()
