# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Geographic corridor proxies for spatial solid biomass transport."""

import logging

import numpy as np
import pandas as pd
import shapely
from geographic_transport import (
    build_geographic_candidates,
    select_geographic_corridors,
)
from pyproj import Geod
from shapely.affinity import translate
from shapely.geometry import LineString, Point

logger = logging.getLogger(__name__)

GEOD = Geod(a=6371000, b=6371000)


def offshore_distance(start, end, offshore):
    """Estimate offshore distance in km along a sampled great-circle arc."""
    _, _, distance = GEOD.inv(*start, *end)

    if distance == 0:
        return 0.0

    # Sample the geodesic at intervals no longer than 10 km.
    count = max(0, int(np.ceil(distance / 10000)) - 1)
    intermediate = GEOD.npts(*start, *end, count) if count else []
    coords = np.array([start, *intermediate, end])

    # Unwrap longitudes to avoid artificial lines across the antimeridian.
    coords[:, 0] = np.rad2deg(np.unwrap(np.deg2rad(coords[:, 0])))
    line = LineString(coords)
    intersection = line.intersection(offshore)

    return GEOD.geometry_length(intersection) / 1000


def build_biomass_transport_corridors(
    buses,
    regions,
    length_factor=1.0,
    min_degree=1,
    max_offshore_distance=np.inf,
    offshore_shapes=None,
):
    """Build directed geographic biomass transport corridors.

    Parameters
    ----------
    buses : pandas.DataFrame
        Model locations indexed by bus name, with x/y in EPSG:4326.
    regions : geopandas.GeoSeries
        Onshore regions indexed by model location.
    length_factor : float
        Multiplier applied to great-circle distances to approximate detours.
    min_degree : int
        Minimum desired number of corridors per node.
        Zero selects all eligible Delaunay edges.
    max_offshore_distance : float
        Maximum offshore portion of a corridor in km.
        Infinite by default.
    offshore_shapes : geopandas.GeoSeries, optional
        Offshore polygons required when applying a finite distance limit.

    Returns
    -------
    pandas.DataFrame
        Directed corridors with bus0, bus1 and length in km.

    Notes
    -----
    Corridors are geographic proxies rather than verified transport routes.
    The minimum degree may remain unmet when offshore restrictions apply.
    """
    if not np.isfinite(length_factor) or length_factor <= 0:
        raise ValueError("Transport length factor must be finite and positive.")

    if np.isnan(max_offshore_distance) or max_offshore_distance <= 0:
        raise ValueError("Maximum offshore distance must be positive.")

    if regions.crs is None:
        raise ValueError("Onshore regions must have a coordinate reference system.")

    if not buses.index.is_unique or not regions.index.is_unique:
        raise ValueError("Bus and onshore region names must be unique.")

    regions = regions.to_crs("EPSG:4326").make_valid().dropna()
    regions = regions.loc[~regions.is_empty]

    locations = buses[["x", "y"]].astype(float).copy()

    if not np.isfinite(locations).all().all() or locations.y.abs().gt(90).any():
        raise ValueError("Invalid biomass transport bus coordinates.")

    locations["x"] = locations.x.where(
        locations.x.between(-180, 180),
        (locations.x + 180) % 360 - 180,
    )

    # Move coastal centroids onto their corresponding onshore regions.
    for name in locations.index.intersection(regions.index):
        point = Point(*locations.loc[name])
        region = regions.loc[name]

        if not region.covers(point):
            point = region.representative_point()
            locations.loc[name, ["x", "y"]] = [point.x, point.y]

    candidates = build_geographic_candidates(locations)

    if np.isfinite(max_offshore_distance):
        if offshore_shapes is None or offshore_shapes.crs is None:
            raise ValueError("A finite offshore limit requires offshore shapes.")

        offshore = offshore_shapes.to_crs(4326).make_valid().union_all()

        # Include adjacent longitude copies for antimeridian crossings.
        offshore = shapely.union_all(
            [translate(offshore, xoff=offset) for offset in (-360, 0, 360)]
        )

        distances = [
            offshore_distance(
                locations.loc[u].to_numpy(),
                locations.loc[v].to_numpy(),
                offshore,
            )
            for u, v in zip(candidates.bus0, candidates.bus1)
        ]

        candidates = candidates.loc[np.asarray(distances) <= max_offshore_distance]

    forward = select_geographic_corridors(
        candidates,
        locations.index,
        min_degree=min_degree,
    )[["bus0", "bus1", "length"]].copy()

    forward["length"] *= length_factor
    reverse = forward.rename(columns={"bus0": "bus1", "bus1": "bus0"})

    return pd.concat([forward, reverse], ignore_index=True)
