# SPDX-FileCopyrightText:  PyPSA-Earth Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Clusters global building footprints to onshore bus regions and estimates usable
solar rooftop PV area.

Relevant Settings
-----------------

```yaml
crs:
  distance_crs:
  geo_crs:
sector:
  solar_rooftop:
    enable:
    install_ratio:
    tolerance:
```

Inputs
------

- `data/global_buildings/{country}_global_buildings_raw.parquet`: Country-level
  building footprints containing area (`area`) and centroid coordinates (`x`, `y`).
- `resources/{run}/bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson`:
  Onshore bus Voronoi/GADM shapes used for spatial aggregation.

Outputs
-------

- `resources/{run}/solar_rooftop/solar_rooftop_layout_elec_s{simpl}_{clusters}_{country}.csv`:
  Aggregated usable solar rooftop area per onshore bus region.

Description
-----------

Processes country-level global building data to compute the usable rooftop area
available for solar PV installations based on size-dependent installation ratios,
then spatially assigns each building to its intersecting (or nearest within
`tolerance` km) onshore bus shape and writes the aggregated area per region to CSV.
"""

from __future__ import annotations

import os
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
from _helpers import (
    configure_logging,
    create_logger,
)
from shapely import Point

logger = create_logger(__name__)


def calculate_solar_rooftop_area(
    df: pd.DataFrame,
    country_code: str,
    shapes: gpd.GeoDataFrame,
    output: str | os.PathLike,
    crs: dict[str, Any],
    install_ratio: dict[float, float],
    tolerance: float = 100,
) -> None:
    """
    Calculate the usable solar rooftop area for buildings within a country.

    Only a portion of each rooftop can be allocated for PV installation based on
    its size: smaller buildings host lower PV shares while larger buildings can
    dedicate a greater share of their rooftop. This follows the methodology of
    Hideaki Obane (https://eneken.ieej.or.jp/data/12710.pdf).

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame containing building areas (`area`) and centroid geometries
        (`center`).
    country_code : str
        ISO2 country code used to filter `shapes`.
    shapes : gpd.GeoDataFrame
        GeoDataFrame of regional shapes indexed by region `name` with
        `"country"` and `"geometry"` columns.
    output : str | os.PathLike
        File path to save the calculated solar rooftop area CSV.
    crs : dict[str, Any]
        Dictionary containing coordinate reference systems for `"distance_crs"`
        and `"geo_crs"`.
    install_ratio : dict[float, float]
        Mapping of minimum building area thresholds (in m^2) to usable solar
        rooftop installation ratios.
    tolerance : float, default 100
        Maximum distance in kilometers for nearest-shape spatial join of
        buildings not directly intersecting a region polygon.
    """
    distance_crs = crs["distance_crs"]
    geo_crs = crs["geo_crs"]

    keys = np.array(sorted(install_ratio.keys()))
    values = np.array([install_ratio[k] for k in keys])

    def get_ratio(area: float) -> float:
        # find the largest key <= area
        idx = int(np.searchsorted(keys, area, side="right")) - 1
        if idx < 0:
            return np.nan
        return float(values[idx])

    df["usefull_area"] = df["area"] * df["area"].apply(get_ratio)
    gdf = gpd.GeoDataFrame(df, geometry="center", crs=geo_crs).to_crs(distance_crs)
    shapes_country = shapes[shapes.country == country_code].to_crs(distance_crs)

    joined = gpd.sjoin(gdf, shapes_country, how="left", predicate="intersects")
    unmatched = joined[joined.name.isna()]
    unmatched = unmatched.drop(["name", "country"], axis=1)

    if not unmatched.empty:
        nearest = gpd.sjoin_nearest(
            unmatched,
            shapes_country,
            max_distance=tolerance * 1e3,
        )

        # Replace the unmatched rows in `joined` with the nearest results
        matched = joined[joined.name.notna()]
        joined = pd.concat([matched, nearest], ignore_index=True)

    usefull_area = joined.groupby("name")["usefull_area"].sum()
    shapes_country["usefull_area"] = shapes_country.index.map(usefull_area)

    # Save file
    shapes_country["usefull_area"].to_csv(output)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "cluster_global_buildings", simpl="", clusters=10, country="NG"
        )

    configure_logging(snakemake)
    country_code = snakemake.wildcards.country

    # Retrieve files
    logger.info(f"Reading Global Buildings for {country_code}")
    df = pd.read_parquet(snakemake.input.country_buildings)
    df["center"] = df.apply(lambda row: Point(row["x"], row["y"]), axis=1)

    shapes = gpd.read_file(snakemake.input.regions_onshore).set_index("name")[
        ["country", "geometry"]
    ]

    if snakemake.params.solar_rooftop_enable:
        logger.info(f"Calculate solar rooftop area for {country_code}")

        calculate_solar_rooftop_area(
            df,
            country_code,
            shapes,
            snakemake.output.solar_rooftop_layout,
            crs=snakemake.params.crs,
            install_ratio=snakemake.params.install_ratio,
            tolerance=snakemake.params.tolerance,
        )
