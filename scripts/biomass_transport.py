# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Geographic corridor proxies for spatial solid biomass transport."""

import logging

import numpy as np
import pandas as pd
from geographic_transport import (
    build_geographic_candidates,
    select_geographic_corridors,
)
from shapely.geometry import Point

logger = logging.getLogger(__name__)


def build_biomass_transport_corridors(
    buses,
    regions,
    length_factor=1.0,
    min_degree=1,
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
    Returns
    -------
    pandas.DataFrame
        Directed corridors with bus0, bus1 and length in km.

    Notes
    -----
    Corridors are geographic proxies rather than verified transport routes.
    """
    if not np.isfinite(length_factor) or length_factor <= 0:
        raise ValueError("Transport length factor must be finite and positive.")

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

    forward = select_geographic_corridors(
        candidates,
        locations.index,
        min_degree=min_degree,
    )[["bus0", "bus1", "length"]].copy()

    forward["length"] *= length_factor
    reverse = forward.rename(columns={"bus0": "bus1", "bus1": "bus0"})

    return pd.concat([forward, reverse], ignore_index=True)
