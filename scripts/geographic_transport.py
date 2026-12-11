# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Construct geographic transport corridors independently of the electricity grid.

The existing electricity topology is not necessarily representative of the
infrastructure available for transporting other energy carriers, such as solid
biomass, hydrogen or carbon dioxide. This module provides a reusable method
for identifying candidate corridors based exclusively on geographic locations.

Methodology
-----------
1. Transform longitude and latitude coordinates into three-dimensional
   Cartesian coordinates on a unit sphere.
2. Construct candidate edges from the convex hull of the spherical points,
   corresponding to a spherical Delaunay triangulation. For degenerate
   configurations, use a lower-dimensional triangulation or connect adjacent
   points along the principal axis.
3. Identify Gabriel edges using the empty-diameter-ball criterion: an edge
   belongs to the Gabriel graph if no other location lies strictly inside
   the ball having that edge as its diameter. A KD-tree accelerates this test.
4. Calculate great-circle distances from the chord lengths, assuming an Earth
   radius of 6371 km.
5. Retain eligible Gabriel edges and, where necessary, add the shortest
   remaining eligible Delaunay edges until the requested minimum node degree
   is reached or no further eligible edges are available.

Differences from PyPSA-Eur
-------------------------
The approach is inspired by the geographic corridor selection introduced in
PyPSA-Eur PR #2351:
https://github.com/PyPSA/pypsa-eur/pull/2351

Instead of relying on a planar projection designed for Europe, the spherical
representation supports global applications without longitude discontinuities
at the antimeridian or coordinate singularities at the poles.

Small and geometrically degenerate configurations are handled explicitly.
Co-located buses are connected to a representative through zero-length edges.
Antipodal edges are excluded from the Gabriel graph when additional locations
exist, because their shortest great-circle route is not unique.

Limitations
-----------
The resulting corridors are geographic candidates, not existing or verified
transport routes. Great-circle distances do not account for terrain, detours,
infrastructure availability, borders or maritime crossings.

Carrier-specific eligibility restrictions can be supplied externally.
The minimum-degree requirement is a local connectivity criterion and does not
guarantee that the resulting graph is globally connected.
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
    """Construct undirected spherical Delaunay and Gabriel candidate edges.

    Parameters
    ----------
    buses : pandas.DataFrame
        Geographic locations indexed by unique bus names, with longitude
        and latitude in the x and y columns respectively (EPSG:4326).

    Returns
    -------
    pandas.DataFrame
        Candidate corridors with columns bus0, bus1, length and gabriel_edge.
        Length is the great-circle distance in kilometres.
        The gabriel_edge flag identifies candidates satisfying the
        empty-diameter-ball criterion.

    Notes
    -----
    Coincident locations are linked to a common representative through
    zero-length edges. No carrier-specific or infrastructure eligibility
    restrictions are applied at this stage.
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
    """Select a sparse geographic transport graph from candidate corridors.

    Parameters
    ----------
    candidates : pandas.DataFrame
        Candidate corridors containing endpoint names, great-circle lengths
        and Gabriel edge flags.
    buses : pandas.Index
        All locations to be considered when evaluating node degrees.
    min_degree : int, default 1
        Desired minimum number of incident corridors per location.
        A value of zero retains all eligible candidate edges.
    allowed : pandas.Series, optional
        Boolean eligibility mask indexed by candidate corridor.
        If omitted, all candidates are eligible.

    Returns
    -------
    pandas.DataFrame
        Selected undirected corridors.

    Notes
    -----
    Eligible Gabriel edges are retained first. Remaining eligible edges
    are considered in ascending order of length and added whenever at
    least one endpoint has not reached the requested minimum degree.

    Excluded corridors are never restored during augmentation. A warning
    is issued if the minimum degree cannot be achieved. This procedure
    does not guarantee global graph connectivity.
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
