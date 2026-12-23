# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Adds hydrogen export infrastructure and demand profiles to a sector-coupled network.

Relevant Settings
-----------------

```yaml
build_shape_options:
  gadm_layer_id:
clustering:
  alternative_clustering:
crs:
  area_crs:
  geo_crs:
export:
  endogenous:
  endogenous_price:
  store:
  store_capital_costs:
  h2export:
  export_profile:
snapshots:
```

Inputs
------

- `resources/{run}/export_ports.csv`: Table of candidate hydrogen export port
  locations and coordinates.
- `resources/{run}/costs_{planning_horizons}_sec.csv`: Sector-coupled
  technology cost assumptions used when export storage capital costs are enabled.
- `resources/{run}/ship_profile.csv`: Hourly hydrogen shipping export profile
  (used when `export.export_profile` is `"ship"`).
- `results/{run}/prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.nc`:
  Pre-optimization sector-coupled PyPSA network.
- `resources/{run}/bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson`:
  Onshore bus Voronoi/GADM shapes used to map port locations to network buses
  and position the export bus.

Outputs
-------

- `results/{run}/prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_export.nc`:
  Sector-coupled PyPSA network augmented with an `H2 export bus`, port-to-export
  links, optional hydrogen export storage, and exogenous or endogenous export
  demand.

Description
-----------

Reads a sector-coupled pre-network, identifies hydrogen buses located at export
ports (falling back to all hydrogen buses if no ports match), creates a
dedicated `H2 export bus` connected via extendable links, optionally adds an
`H2 export store`, and attaches either an endogenous export revenue generator
or an exogenous resampled hydrogen export load profile.
"""

from __future__ import annotations

import logging
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import pypsa
from _helpers import locate_bus, read_csv_nafix

logger = logging.getLogger(__name__)


def select_ports(n: pypsa.Network) -> pd.DataFrame:
    """
    Select hydrogen buses corresponding to configured export port locations.

    Maps port coordinates from `snakemake.input.export_ports` onto onshore bus
    regions using `locate_bus`. If no ports fall within the modelled regions,
    all hydrogen buses in the network are returned as export nodes.

    Parameters
    ----------
    n : pypsa.Network
        Sector-coupled network containing hydrogen buses (`carrier == "H2"`).

    Returns
    -------
    pd.DataFrame
        Subset of `n.buses` corresponding to the selected hydrogen export buses,
        indexed by `"Bus"`.
    """
    ports = read_csv_nafix(
        snakemake.input.export_ports,
        index_col=None,
        keep_default_na=False,
    ).squeeze()

    gadm_layer_id = snakemake.params.gadm_layer_id

    ports = locate_bus(
        ports,
        countries,
        gadm_layer_id,
        snakemake.input.shapes_path,
        snakemake.params.alternative_clustering,
    )

    # TODO: revise if ports quantity and property by shape become relevant
    # drop duplicated entries
    gcol = f"gadm_{gadm_layer_id}"
    ports_sel = ports.loc[~ports[gcol].duplicated(keep="first")].set_index(gcol)

    # Select the hydrogen buses based on nodes with ports. If no ports exist,
    # print info and set all nodes as export.
    if ports_sel.empty:
        hydrogen_buses_ports = n.buses[n.buses.carrier == "H2"]
        logger.info(
            "No hydrogen export ports are found. Setting all hydrogen buses as export nodes"
        )
    else:
        hydrogen_buses_ports = n.buses.loc[ports_sel.index + " H2"]

    hydrogen_buses_ports.index.name = "Bus"

    return hydrogen_buses_ports


def add_export(
    n: pypsa.Network,
    hydrogen_buses_ports: pd.DataFrame,
    export_profile: pd.Series,
    crs: dict[str, Any],
) -> None:
    """
    Add hydrogen export bus, links, optional store, and export demand to `n`.

    Parameters
    ----------
    n : pypsa.Network
        Sector-coupled network to modify in place.
    hydrogen_buses_ports : pd.DataFrame
        Hydrogen buses selected as export hubs (from `select_ports`).
    export_profile : pd.Series
        Time series of exogenous hydrogen export demand in MW indexed by
        `n.snapshots`. Used when `export.endogenous` is `False`.
    crs : dict[str, Any]
        Coordinate reference system configuration containing `"area_crs"` and
        `"geo_crs"` keys for computing the export bus position.

    Raises
    ------
    ValueError
        If `export.store` is enabled and `export.store_capital_costs` is neither
        `"no_costs"` nor `"standard_costs"`.
    """
    country_shape = gpd.read_file(snakemake.input["shapes_path"])
    # Compute centroids in the equal-area CRS and convert them back to
    # the geographic CRS (required since `.centroid` is CRS dependent)
    centroids = country_shape.to_crs(crs["area_crs"]).centroid.to_crs(crs["geo_crs"])

    # Get coordinates of the most western and northern region centroids and add
    # a buffer of 2 degrees (equiv. to approx 220 km)
    x_export = centroids.x.min() - 2
    y_export = centroids.y.max() + 2

    # add export bus
    n.add(
        "Bus",
        "H2 export bus",
        carrier="H2 export",
        location="Earth",
        x=x_export,
        y=y_export,
    )

    # add export links
    logger.info("Adding export links")
    n.add(
        "Link",
        name=hydrogen_buses_ports.index + " export",
        bus0=hydrogen_buses_ports.index,
        bus1="H2 export bus",
        p_nom_extendable=True,
    )

    export_links = n.links[n.links.index.str.contains("export")]
    logger.info(export_links)

    # add store depending on config settings
    if snakemake.params.store:
        if snakemake.params.store_capital_costs == "no_costs":
            capital_cost = 0
        elif snakemake.params.store_capital_costs == "standard_costs":
            capital_cost = costs.at[
                "hydrogen storage tank type 1 including compressor", "fixed"
            ]
        else:
            msg = (
                f"Value '{snakemake.params.store_capital_costs}' for "
                "['export']['store_capital_costs'] is not valid. "
                "Expected 'no_costs' or 'standard_costs'."
            )
            logger.error(msg)
            raise ValueError(msg)

        n.add(
            "Store",
            "H2 export store",
            bus="H2 export bus",
            e_nom_extendable=True,
            carrier="H2",
            e_initial=0,  # actually not required, since e_cyclic=True
            marginal_cost=0,
            capital_cost=capital_cost,
            e_cyclic=True,
        )

    if snakemake.params.export_endogenous:
        # add endogenous export by implementing a negative generation
        n.add(
            "Generator",
            "H2 export load",
            bus="H2 export bus",
            carrier="H2 export",
            sign=-1,
            p_nom_extendable=True,
            marginal_cost=snakemake.params.endogenous_price * (-1),
        )
    else:
        # add exogenous export by implementing a load
        n.add(
            "Load",
            "H2 export load",
            bus="H2 export bus",
            carrier="H2 export",
            p_set=export_profile,
        )


def create_export_profile() -> pd.Series:
    """
    Create and resample the exogenous hydrogen export demand profile.

    Generates either a flat (`"constant"`) profile from the configured annual
    demand `export.h2export` (in TWh) or loads an hourly shipping schedule
    (`"ship"`) from `snakemake.input.ship_profile`, then resamples it to match
    `n.snapshots` while preserving the annualized export volume.

    Returns
    -------
    pd.Series
        Resampled hydrogen export demand time series (in MW) indexed by
        `n.snapshots`.

    Raises
    ------
    ValueError
        If `export.export_profile` is neither `"constant"` nor `"ship"`, or if
        the resampled annualized export volume deviates from `export.h2export`
        by more than 0.001 TWh.
    """
    # convert TWh to MWh
    export_h2 = snakemake.params.h2export * 1e6
    export_type = snakemake.params.export_profile

    if export_type == "constant":
        export_profile_val = export_h2 / 8760
        snapshots = pd.date_range(freq="h", **snakemake.params.snapshots)
        export_profile = pd.Series(export_profile_val, index=snapshots)
    elif export_type == "ship":
        # Import hydrogen export ship profile and check if it matches the export
        # demand obtained from config
        ship_df = read_csv_nafix(snakemake.input.ship_profile, index_col=0)
        ship_df.index = pd.to_datetime(ship_df.index)
        export_profile = pd.Series(ship_df["profile"], index=ship_df.index)
    else:
        msg = (
            f"Unsupported export_profile '{export_type}'. "
            "Expected 'constant' or 'ship'."
        )
        logger.error(msg)
        raise ValueError(msg)

    # Resample to temporal resolution defined in wildcard "sopts"
    sel_export = export_profile[n.snapshots]
    pu_profile_export = sel_export / (1e-6 + sel_export.sum())
    export_profile = pu_profile_export * export_profile.mean() * len(n.snapshots)

    annual_export = export_profile.mean() * 8760
    msg = (
        f"The yearly export demand is {export_h2 / 1e6} TWh, profile generated "
        f"based on {export_type} with total demand {round(annual_export / 1e6, ndigits=0)} "
        f"method and resampled to {len(n.snapshots)} snapshots."
    )

    if np.abs(export_h2 - annual_export) / 1e6 > 0.001:
        raise ValueError(msg)

    logger.info(msg)
    return export_profile


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "add_export",
            simpl="",
            clusters="6",
            ll="copt",
            opts="Co2L-4H",
            planning_horizons="2030",
            sopts="144h",
            discountrate="0.071",
            # configfiles="test/config.test1.yaml",
        )

    n = pypsa.Network(snakemake.input.network)
    countries = list(n.buses.country[n.buses.country != ""].unique())

    # Create export profile
    export_profile = create_export_profile()

    # Prepare the costs dataframe
    Nyears = n.snapshot_weightings.generators.sum() / 8760

    costs = read_csv_nafix(snakemake.input.costs, index_col=0)

    # get hydrogen export buses/ports
    hydrogen_buses_ports = select_ports(n)

    # add export value and components to network
    add_export(n, hydrogen_buses_ports, export_profile, snakemake.params.crs)

    n.export_to_netcdf(snakemake.output.network)

    logger.info("Network successfully exported")
