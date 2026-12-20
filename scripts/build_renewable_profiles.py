#!/usr/bin/env python
# -*- coding: utf-8 -*-

# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-
"""
Calculates for each network node the (i) installable capacity (based on land-
use), (ii) the available generation time series (based on weather data), and
(iii) the average distance from the node for onshore wind, AC-connected
offshore wind, DC-connected offshore wind and solar PV generators. For hydro
generators, it calculates the expected inflows. In addition for offshore wind
it calculates the fraction of the grid connection which is under water.

Relevant settings
-----------------

.. code:: yaml

    snapshots:

    atlite:
        nprocesses:

    renewable:
        {technology}:
            cutout:
            copernicus:
                grid_codes:
                distance:
                distance_grid_codes:
            natura:
            max_depth:
            max_shore_distance:
            min_shore_distance:
            capacity_per_sqkm:
            correction_factor:
            potential:
            min_p_max_pu:
            clip_p_max_pu:
            resource:
            clip_min_inflow:

.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`snapshots_cf`, :ref:`atlite_cf`, :ref:`renewable_cf`

Inputs
------

- ``data/copernicus/PROBAV_LC100_global_v3.0.1_2019-nrt_Discrete-Classification-map_EPSG-4326.tif``: `Copernicus Land Service <https://land.copernicus.eu/global/products/lc>`_ inventory on 23 land use classes (e.g. forests, arable land, industrial, urban areas) based on UN-FAO classification. See `Table 4 in the PUM <https://land.copernicus.eu/global/sites/cgls.vito.be/files/products/CGLOPS1_PUM_LC100m-V3_I3.4.pdf>`_ for a list of all classes.

    .. image:: /img/copernicus.png
        :width: 33 %

- ``data/gebco/GEBCO_2021_TID.nc``: A `bathymetric <https://en.wikipedia.org/wiki/Bathymetry>`_ data set with a global terrain model for ocean and land at 15 arc-second intervals by the `General Bathymetric Chart of the Oceans (GEBCO) <https://www.gebco.net/data_and_products/gridded_bathymetry_data/>`_.

    .. image:: /img/gebco_2021_grid_image.jpg
        :width: 50 %

    **Source:** `GEBCO <https://www.gebco.net/data_and_products/images/gebco_2019_grid_image.jpg>`_

- ``resources/natura.tiff``: confer :ref:`natura`
- ``resources/offshore_shapes.geojson``: confer :ref:`shapes`
- ``resources/.geojson``: (if not offshore wind), confer :ref:`busregions`
- ``resources/regions_offshore.geojson``: (if offshore wind), :ref:`busregions`
- ``"cutouts/" + config["renewable"][{technology}]['cutout']``: :ref:`cutout`
- ``networks/base.nc``: :ref:`base`

Outputs
-------

- ``resources/profile_{technology}.nc``, except hydro technology, with the following structure

    ===================  ==========  =========================================================
    Field                Dimensions  Description
    ===================  ==========  =========================================================
    profile              bus, time   the per unit hourly availability factors for each node
    -------------------  ----------  ---------------------------------------------------------
    weight               bus         sum of the layout weighting for each node
    -------------------  ----------  ---------------------------------------------------------
    p_nom_max            bus         maximal installable capacity at the node (in MW)
    -------------------  ----------  ---------------------------------------------------------
    potential            y, x        layout of generator units at cutout grid cells inside the
                                     Voronoi cell (maximal installable capacity at each grid
                                     cell multiplied by capacity factor)
    -------------------  ----------  ---------------------------------------------------------
    average_distance     bus         average distance of units in the Voronoi cell to the
                                     grid node (in km)
    -------------------  ----------  ---------------------------------------------------------
    underwater_fraction  bus         fraction of the average connection distance which is
                                     under water (only for offshore)
    ===================  ==========  =========================================================

- ``resources/profile_hydro.nc`` for the hydro technology
    ===================  ================  ========================================================
    Field                Dimensions        Description
    ===================  ================  ========================================================
    inflow               plant, time       Inflow to the state of charge (in MW),
                                           e.g. due to river inflow in hydro reservoir.
    ===================  ================  ========================================================

    - **profile**

    .. image:: /img/profile_ts.png
        :width: 33 %
        :align: center

    - **p_nom_max**

    .. image:: /img/p_nom_max_hist.png
        :width: 33 %
        :align: center

    - **potential**

    .. image:: /img/potential_heatmap.png
        :width: 33 %
        :align: center

    - **average_distance**

    .. image:: /img/distance_hist.png
        :width: 33 %
        :align: center

    - **underwater_fraction**

    .. image:: /img/underwater_hist.png
        :width: 33 %
        :align: center

Description
-----------

This script leverages on atlite function to derivate hourly time series for an entire year
for solar, wind (onshore and offshore), and hydro data.

This script functions at two main spatial resolutions: the resolution of the
network nodes and their `Voronoi cells
<https://en.wikipedia.org/wiki/Voronoi_diagram>`_, and the resolution of the
cutout grid cells for the weather data. Typically the weather data grid is
finer than the network nodes, so we have to work out the distribution of
generators across the grid cells within each Voronoi cell. This is done by
taking account of a combination of the available land at each grid cell and the
capacity factor there.

This uses the Copernicus land use data,
Natura2000 nature reserves and GEBCO bathymetry data.

.. image:: /img/eligibility.png
    :width: 50 %
    :align: center

To compute the layout of generators in each node's Voronoi cell, the
installable potential in each grid cell is multiplied with the capacity factor
at each grid cell. This is done since we assume more generators are installed
at cells with a higher capacity factor.

.. image:: /img/offwinddc-gridcell.png
    :width: 50 %
    :align: center

.. image:: /img/offwindac-gridcell.png
    :width: 50 %
    :align: center

.. image:: /img/onwind-gridcell.png
    :width: 50 %
    :align: center

.. image:: /img/solar-gridcell.png
    :width: 50 %
    :align: center

This layout is then used to compute the generation availability time series
from the weather data cutout from ``atlite``.

Two methods are available to compute the maximal installable potential for the
node (`p_nom_max`): ``simple`` and ``conservative``:

- ``simple`` adds up the installable potentials of the individual grid cells.
  If the model comes close to this limit, then the time series may slightly
  overestimate production since it is assumed the geographical distribution is
  proportional to capacity factor.

- ``conservative`` ascertains the nodal limit by increasing capacities
  proportional to the layout until the limit of an individual grid cell is
  reached.
"""

import functools
import os
import time

import atlite
import country_converter as coco
import geopandas as gpd
import numpy as np
import pandas as pd
import progressbar as pgb
import xarray as xr
from _helpers import (
    BASE_DIR,
    configure_logging,
    create_logger,
    read_csv_nafix,
)
from add_electricity import load_powerplants
from dask.distributed import Client
from pypsa.geo import haversine
from shapely.geometry import LineString, box

cc = coco.CountryConverter()


logger = create_logger(__name__)

COPERNICUS_CRS = "EPSG:4326"
GEBCO_CRS = "EPSG:4326"
PPL_CRS = "EPSG:4326"


def _format_bounds(bounds):
    """Format spatial bounds for a user-facing message."""
    return "(" + ", ".join(f"{float(value):.15g}" for value in bounds) + ")"


def check_cutout_match(cutout, regions):
    """
    Check whether a weather cutout covers the requested regions and report details.

    A lack of overlap likely indicates that the cutout was created for a
    different region. Partial coverage triggers a warning because excluding
    remote areas may be intentional.
    """
    cutout_box = box(*cutout.bounds)
    region_box = box(*regions.total_bounds)

    outside_sides = [
        side
        for side, outside in (
            ("west", region_box.bounds[0] < cutout_box.bounds[0]),
            ("south", region_box.bounds[1] < cutout_box.bounds[1]),
            ("east", region_box.bounds[2] > cutout_box.bounds[2]),
            ("north", region_box.bounds[3] > cutout_box.bounds[3]),
        )
        if outside
    ]
    bounds_details = (
        "Bounds use (minimum longitude, minimum latitude, maximum longitude, "
        "maximum latitude).\n"
        f"Cutout bounds: {_format_bounds(cutout_box.bounds)}\n"
        f"Requested region bounds: {_format_bounds(region_box.bounds)}\n"
        "Requested region exceeds cutout bounds on: "
        f"{', '.join(outside_sides)}."
    )

    assert not region_box.intersection(cutout_box).is_empty, (
        "The requested region does not overlap the cutout.\n"
        f"{bounds_details}\n"
        "This usually means the cutout was generated for a different region.\n"
        "More details on cutout generation are available in the documentation:\n"
        "https://pypsa-earth.readthedocs.io/en/latest/tutorial.html"
    )

    if not region_box.covered_by(cutout_box):
        logger.warning(
            "Weather data only partially covers the requested region.\n"
            f"{bounds_details}\n"
            "Partial coverage can be intentional; check that the uncovered area "
            "is acceptable.\n"
            "More details on cutout generation are available in the documentation:\n"
            "https://pypsa-earth.readthedocs.io/en/latest/tutorial.html"
        )


def get_eia_annual_hydro_generation(fn, countries):
    # in billion kWh/a = TWh/a
    df = read_csv_nafix(fn, skiprows=1, index_col=1, na_values=[" ", "--"])
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.iloc[1:, 1:]
    df.index = df.index.str.strip()

    df.loc["Germany"] = df.filter(like="Germany", axis=0).astype(float).sum()
    df.loc["Serbia"] += df.loc["Kosovo"]
    df = df.loc[~df.index.str.contains("Former")]
    df.drop(["World", "Germany, West", "Germany, East"], inplace=True)

    df.index = cc.convert(df.index, to="iso2")
    df.index.name = "countries"

    df = df.T[countries].astype(float) * 1e6  # in MWh/a
    df.index = df.index.astype(int)

    return df


def get_irena_annual_hydro_generation(fn, countries):
    """
    Load annual renewable hydropower generation data from the IRENA Country sheet.
    Convert ISO3 country codes to ISO2 and annual generation from GWh to MWh.

    Original source:
    https://www.irena.org/-/media/Files/IRENA/Agency/Publication/2025/Jul/IRENA_Statistics_Extract_2025H2.xlsx

    Note
    ----
    IRENA energy statistics dataset is available for non-commercial use only.
    Users are responsible for ensuring compliance with the dataset’s licensing terms.
    """
    df = pd.read_excel(fn, sheet_name="Country")

    iso3_to_iso2 = {coco.convert(names=name, to="ISO3"): name for name in countries}

    df = (
        df.query(
            "Technology == 'Renewable hydropower' "
            "and `Producer Type` != 'All types' "
            "and `ISO3 code` in @iso3_to_iso2"
        )
        .assign(countries=df["ISO3 code"].replace(iso3_to_iso2))
        .groupby(["countries", "Year"])["Electricity Generation (GWh)"]
        .sum(min_count=1)
        .unstack("countries")
        .mul(1e3)
        .reindex(columns=countries)
    )

    return df


def get_hydro_capacities_annual_hydro_generation(fn, countries, year):
    hydro_stats = (
        read_csv_nafix(
            fn,
            comment="#",
            keep_default_na=False,
            na_values=["-", ""],
            index_col=0,
        )
        .rename({"Country": "countries"}, axis=1)
        .set_index("countries")
    )
    hydro_prod_by_country = (
        hydro_stats[hydro_stats.index.isin(countries)][
            ["InflowHourlyAvg[GWh]"]
        ].transpose()
        * 1e3
        * 8760
    )  # change unit to MWh/y
    hydro_prod_by_country.index = pd.Index([year])

    return hydro_prod_by_country


def check_cutout_completness(cf):
    """
    Check if a cutout contains missed values.

    That may be the case due to some issues with accessibility of ERA5
    data See for details
    https://confluence.ecmwf.int/display/CUSF/Missing+data+in+ERA5T
    Returns share of cutout cells with missed data
    """
    n_missed_cells = pd.isnull(cf).sum()
    n_cells = len(np.ndarray.flatten(cf.data))
    share_missed_cells = 100 * (n_missed_cells / n_cells)
    if share_missed_cells > 0:
        logger.warning(
            f"A provided cutout contains missed data:\r\n content of {share_missed_cells:2.1f}% all cutout cells is lost"
        )
    return share_missed_cells


def estimate_bus_loss(data_column, tech):
    """
    Calculated share of buses with data loss due to flaws in the cutout data.

    Returns share of the buses with missed data
    """
    n_weights_initial = len(data_column)
    n_lost_weights = pd.isnull(data_column).sum()
    share_missed_buses = 100 * (n_lost_weights / n_weights_initial)
    if share_missed_buses >= 30:
        recommend_msg = "\r\nYou may want to re-generate the cutout"
    else:
        recommend_msg = ""

    if n_lost_weights > 0:
        logger.warning(
            f"Missed cutout cells have resulted in data loss:\r\n for {tech} {share_missed_buses:2.1f}% buses overall {recommend_msg}"
        )
    return share_missed_buses


def filter_cutout_region(cutout, regions):
    """
    Filter the cutout to focus on the region of interest.
    """
    # filter cutout regions to focus on the region of interest
    minx, miny, maxx, maxy = regions.total_bounds
    minx, maxx = max(-180.0, minx - cutout.dx), min(180.0, maxx + cutout.dx)
    miny, maxy = max(-90.0, miny - cutout.dy), min(90.0, maxy + cutout.dy)
    cutout.data = cutout.data.sel(x=slice(minx, maxx), y=slice(miny, maxy))
    return cutout


def rescale_hydro(plants, runoff, normalize_using_yearly, ref_year, q_ror, q_reservoir):
    """
    Function used to rescale the inflows of the hydro capacities to match
    country statistics.

    Parameters
    ----------
    plants : DataFrame
        Run-of-river plants orf dams with lon, lat, countries, installed_hydro columns.
        Countries and installed_hydro column are only used with normalize_using_yearly
        installed_hydro column shall be a boolean vector specifying whether that plant
        is currently installed and used to normalize the inflows
    runoff : xarray object
        Runoff at each bus
    normalize_using_yearly : DataFrame
        Dataframe that specifies for every country the total hydro production
    ref_year : int
        Year used for normalization
    q_ror : float
        Quantile used to clip run-of-river inflows
    q_reservoir : float
        Quantile used to clip reservoir inflows
    """

    if plants.empty or plants.installed_hydro.any() == False:
        logger.info("No bus has installed hydro plants, ignoring normalization.")
        return runoff

    years_statistics = normalize_using_yearly.index
    if isinstance(years_statistics, pd.DatetimeIndex):
        years_statistics = years_statistics.year
    else:
        years_statistics = years_statistics.astype(int)

    years_statistics = years_statistics.unique()

    if ref_year not in set(years_statistics):
        logger.warning(
            f"Missing hydro statistics for year {ref_year}; no normalization performed."
        )
        return runoff
    else:
        logger.info(
            f"Normalizing hydro inflows to match national statistics for year {ref_year}."
        )
        p_nom = xr.DataArray(
            plants["p_nom"],
            dims=("plant",),
            coords={"plant": plants.index},
        )
        country_of_plant = xr.DataArray(
            plants["countries"],
            dims=("plant",),
            coords={"plant": plants.index},
        )

        reservoir_buses = plants.query(
            "technology not in ['Run-Of-River', 'Pumped Storage']"
        ).index  # Note: this implicitly induce the unknown hydro technologies to be considered as reservoirs

        mask_reservoirs = runoff["plant"].isin(reservoir_buses)

        # expected energy
        generation = normalize_using_yearly.loc[ref_year].reindex(
            plants.countries.unique()
        )
        missing_countries = generation.index[generation.isna()]
        if not missing_countries.empty:
            logger.warning(
                f"Missing hydro statistics for countries: {', '.join(missing_countries)}. "
                "Keeping their inflows without normalization."
            )

        exp_en_by_cnt = xr.DataArray(
            generation.values,
            dims=("country",),
            coords={"country": generation.index.values},
        )

        # check nans
        share_nans = float(runoff.isnull().sum() / runoff.shape[0] / runoff.shape[1])
        if share_nans > 1e-4:
            logger.warning(
                "Share of NaN values in hydro cutout: {:.2f}%".format(100 * share_nans)
            )

        # calculate runoff quantiles by category
        runoff_quantile = xr.where(
            mask_reservoirs,
            runoff.quantile(q_reservoir, dim="time", skipna=True),  # reservoir plants
            runoff.quantile(q_ror, dim="time", skipna=True),  # run-of-river plants
        )

        # clip runoff values beyond quantile values
        runoff_clipped = xr.where(
            runoff > runoff_quantile,
            runoff_quantile,
            runoff,
        )

        # scale runoff to nominal capacity for run-of-river plants
        mx = runoff_clipped.max("time", skipna=True)
        runoff_ror = (
            xr.where(
                mask_reservoirs,
                0.0,
                runoff_clipped / mx * p_nom,
            )
            .fillna(0.0)
            .assign_coords(country=country_of_plant)
        )
        runoff_res = (
            xr.where(
                mask_reservoirs,
                runoff_clipped,
                0.0,
            )
            .fillna(0.0)
            .assign_coords(country=country_of_plant)
        )

        # ignore new plants when calculating the normalization factors
        new_plants_id = plants[plants.installed_hydro != True].index

        # Estimate annual generation potential by country [MWh/a]
        ror_tot_c = (
            runoff_ror.mean(dim=("time"), skipna=True)
            .drop_sel(plant=new_plants_id, errors="ignore")
            .groupby("country")
            .sum()
            * 8760  # convert to MWh/a
        )
        res_tot_c = (
            runoff_res.mean(dim=("time"), skipna=True)
            .drop_sel(plant=new_plants_id, errors="ignore")
            .groupby("country")
            .sum()
            * 8760  # convert to MWh/a
        )

        # compute required reservoir scaling factor per country
        target_res_c = exp_en_by_cnt - ror_tot_c
        scale_c = xr.where(
            res_tot_c > 0, target_res_c.sel(country=res_tot_c.country) / res_tot_c, 0.0
        )
        # fill missing countries with 1.0 scaling factor
        scale_c = scale_c.reindex(country=plants.countries.unique(), fill_value=1.0)

        if (target_res_c < 0).any():
            negative_countries = target_res_c.country.values[target_res_c < 0].tolist()
            logger.warning(
                f"RoR potential exceeds the national hydro generation target in countries: "
                f"{', '.join(negative_countries)}. "
                "Cannot match national statistics; setting reservoir inflows to zero."
            )
            scale_c = scale_c.clip(min=0.0)

        # if unmet generation target but no usable reservoir inflows (1MWh tolerance), warn user that the national hydro generation target cannot be met
        unmet_target = (target_res_c > 1.0) & (res_tot_c <= 0)

        if unmet_target.any():
            unmet_countries = target_res_c.where(unmet_target, drop=True)
            unmet_details = ", ".join(
                f"{country}: {value:.1f} MWh/a"
                for country, value in zip(
                    unmet_countries.country.values, unmet_countries.values
                )
            )
            logger.warning(
                "National hydro generation targets cannot be met due to "
                "insufficient RoR potential and no usable reservoir inflows. "
                f"Unmet targets by country: {unmet_details}."
            )

        runoff_final = runoff_ror + runoff_res * scale_c.sel(country=country_of_plant)

        return runoff_final.where(
            ~country_of_plant.isin(missing_countries), runoff
        ).drop_vars(
            "country"
        )  # missing countries are not normalized, so we keep the original inflows for them


def check_flag(d: dict, field: str) -> bool:
    """
    Check if a string is contained in keys of a dictionary and is either True or non-boolean
    """
    safe_field = d.get(field, False)
    return (not isinstance(safe_field, bool)) or safe_field


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake("build_renewable_profiles", technology="hydro")
    configure_logging(snakemake)

    pgb.streams.wrap_stderr()
    countries = snakemake.params.countries
    paths = snakemake.input
    nprocesses = int(snakemake.threads)
    noprogress = not snakemake.config["enable"]["progress_bar"]
    config = snakemake.params.renewable[snakemake.wildcards.technology]
    resource = config["resource"]
    correction_factor = config.get("correction_factor", 1.0)
    p_nom_max_meth = config.get("potential", "conservative")

    # crs
    geo_crs = snakemake.params.crs["geo_crs"]
    area_crs = snakemake.params.crs["area_crs"]
    COPERNICUS_CRS = "EPSG:4326"  # projection for Copernicus data, used by atlite. "EPSG:4326" is the standard used by OSM and google maps

    if isinstance(config.get("copernicus", {}), list):
        config["copernicus"] = {"grid_codes": config["copernicus"]}

    if correction_factor != 1.0:
        logger.info(f"correction_factor is set as {correction_factor}")
    regions = gpd.read_file(paths.regions)  # .set_index("name").rename_axis("bus")

    assert not regions.empty, (
        f"List of regions in {snakemake.input.regions} is empty, please "
        "disable the corresponding renewable technology"
    )

    # do not pull up, set_index does not work if geo dataframe is empty
    regions = regions.set_index("name").rename_axis("bus")

    if nprocesses > 1:
        client = Client(n_workers=nprocesses, threads_per_worker=1)
    else:
        client = None

    cutout = atlite.Cutout(paths["cutout"])

    check_cutout_match(cutout=cutout, regions=regions)

    if not snakemake.wildcards.technology.startswith("hydro"):
        # the region should be restricted for non-hydro technologies, as the hydro potential is calculated across hydrobasins which may span beyond the region of the country
        cutout = filter_cutout_region(cutout, regions)

    buses = regions.index

    func = getattr(cutout, resource.pop("method"))
    resource["dask_kwargs"] = {"scheduler": client}

    # filter plants for hydro
    if snakemake.wildcards.technology.startswith("hydro"):
        country_shapes = gpd.read_file(paths.country_shapes)
        hydrobasins_path = os.path.join(BASE_DIR, resource["hydrobasins"])
        hydrobasins = gpd.read_file(hydrobasins_path)
        resource["hydrobasins"] = hydrobasins
        ppls = load_powerplants(paths.powerplants)

        inflow_ppls = ppls.query(
            "(carrier == 'hydro') and (technology != 'Pumped Storage')"
        )

        # select hydro units within hydrobasins
        hgdf = gpd.GeoDataFrame(
            inflow_ppls,
            index=inflow_ppls.index,
            geometry=gpd.points_from_xy(inflow_ppls.lon, inflow_ppls.lat),
            crs=PPL_CRS,
        ).to_crs(hydrobasins.crs)
        temp_gdf = gpd.sjoin(hgdf, hydrobasins, predicate="within", how="left")

        hydro_ppls = pd.DataFrame(
            hgdf.loc[temp_gdf.index_right.dropna().index].drop(columns="geometry")
        )

        bus_notin_hydrobasins = list(
            set(inflow_ppls.index).difference(set(hydro_ppls.index))
        )

        resource["plants"] = hydro_ppls.rename(columns={"country": "countries"})[
            ["lon", "lat", "countries", "technology", "p_nom"]
        ]

        resource["plants"]["installed_hydro"] = resource["plants"].p_nom > 0

        # get normalization before executing runoff
        normalization = None
        if ("normalization" in config) and isinstance(config["normalization"], dict):
            normalization = config.pop("normalization")

        # check if there are hydro powerplants
        if resource["plants"].empty:
            # when no powerplants are available save an empty file
            xr.DataArray(
                dims=["plant", "time"], coords={"plant": []}, name="inflow"
            ).to_netcdf(snakemake.output.profile)
        else:
            # otherwise perform the calculations
            inflow = func(**resource)

            if "clip_min_inflow" in config:
                inflow = inflow.where(inflow >= config["clip_min_inflow"], 0)

            # check if normalization field belongs to the settings and it is not false
            if normalization:
                method = normalization["method"]
                norm_year = normalization.get("year", int(inflow.time[0].dt.year))
                q_ror = normalization["quantile_ror"]
                q_reservoir = normalization["quantile_reservoir"]
                if method == "hydro_capacities":
                    path_hydro_capacities = paths.hydro_capacities
                    normalize_using_yearly = (
                        get_hydro_capacities_annual_hydro_generation(
                            path_hydro_capacities, countries, norm_year
                        )
                    )

                elif method == "eia":
                    path_eia_stats = paths.eia_hydro_generation
                    normalize_using_yearly = get_eia_annual_hydro_generation(
                        path_eia_stats, countries
                    )

                elif method == "irena":
                    path_irena_stats = paths.irena_stats
                    normalize_using_yearly = get_irena_annual_hydro_generation(
                        path_irena_stats, countries
                    )

                inflow = rescale_hydro(
                    resource["plants"],
                    inflow,
                    normalize_using_yearly * correction_factor,
                    norm_year,
                    q_ror,
                    q_reservoir,
                )
                logger.info(
                    f"Hydro normalization method '{method}' on year-statistics {norm_year}"
                )
            else:
                logger.info("No hydro normalization")
                inflow *= correction_factor

            # add zero values for out of hydrobasins elements
            if len(bus_notin_hydrobasins) > 0:
                regions_notin = inflow_ppls.loc[
                    bus_notin_hydrobasins, ["lon", "lat", "country"]
                ]
                logger.warning(
                    f"Buses {bus_notin_hydrobasins} are not contained into hydrobasins."
                    f"Setting empty time series. Bus location:\n{regions_notin}"
                )

                # initialize empty DataArray and append to inflow
                notin_data = xr.DataArray(
                    np.zeros(
                        (len(bus_notin_hydrobasins), inflow.coords["time"].shape[0])
                    ),
                    dims=("plant", "time"),
                    coords=dict(
                        plant=bus_notin_hydrobasins,
                        time=inflow.coords["time"],
                    ),
                )
                inflow = xr.concat([inflow, notin_data], dim="plant")

            inflow.rename("inflow").to_netcdf(snakemake.output.profile)
    else:
        capacity_per_sqkm = config["capacity_per_sqkm"]

        excluder = atlite.ExclusionContainer(crs=area_crs, res=100)

        if check_flag(config, "natura"):
            # natura.tiff is binary (1: protected, 0: not protected). Select the
            # protected code explicitly: with recent GDAL, reprojection with
            # nodata=0 shifts valid zeros to the next float (5e-324), which
            # atlite's default non-zero check would treat as protected (#2093)
            excluder.add_raster(
                paths.natura, codes=[1], nodata=0, allow_no_overlap=True
            )

        if check_flag(config, "copernicus"):
            copernicus = config["copernicus"]
            excluder.add_raster(
                paths.copernicus,
                codes=copernicus["grid_codes"],
                invert=True,
                crs=COPERNICUS_CRS,
            )
            if "distance" in copernicus and config["copernicus"]["distance"] > 0:
                excluder.add_raster(
                    paths.copernicus,
                    codes=copernicus["distance_grid_codes"],
                    buffer=copernicus["distance"],
                    crs=COPERNICUS_CRS,
                )

        if check_flag(config, "max_depth"):
            # lambda not supported for atlite + multiprocessing
            # use named function np.greater with partially frozen argument instead
            # and exclude areas where: -max_depth > grid cell depth
            func_depth = functools.partial(np.greater, -config["max_depth"])
            excluder.add_raster(
                paths.gebco, codes=func_depth, crs=GEBCO_CRS, nodata=-1000
            )

        if check_flag(config, "min_shore_distance"):
            buffer = config["min_shore_distance"]
            excluder.add_geometry(paths.country_shapes, buffer=buffer)

        if check_flag(config, "max_shore_distance"):
            buffer = config["max_shore_distance"]
            excluder.add_geometry(paths.country_shapes, buffer=buffer, invert=True)

        kwargs = dict(nprocesses=nprocesses, disable_progressbar=noprogress)
        if noprogress:
            logger.info("Calculate landuse availabilities...")
            start = time.time()
            availability = cutout.availabilitymatrix(regions, excluder, **kwargs)

            duration = time.time() - start
            logger.info(f"Completed availability calculation ({duration:2.2f}s)")
        else:
            availability = cutout.availabilitymatrix(regions, excluder, **kwargs)
        area = cutout.grid.to_crs(area_crs).area / 1e6
        area = xr.DataArray(
            area.values.reshape(cutout.shape), [cutout.coords["y"], cutout.coords["x"]]
        )

        potential = capacity_per_sqkm * availability.sum("bus") * area

        capacity_factor = correction_factor * func(capacity_factor=True, **resource)
        layout = capacity_factor * area * capacity_per_sqkm

        n_cells_lost = check_cutout_completness(capacity_factor)

        profile, capacities = func(
            matrix=availability.stack(spatial=["y", "x"]),
            layout=layout,
            index=buses,
            per_unit=True,
            return_capacity=True,
            **resource,
        )

        logger.info(f"Calculating maximal capacity per bus (method '{p_nom_max_meth}')")
        if p_nom_max_meth == "simple":
            p_nom_max = capacity_per_sqkm * availability @ area
        elif p_nom_max_meth == "conservative":
            max_cap_factor = capacity_factor.where(availability != 0).max(["x", "y"])
            p_nom_max = capacities / max_cap_factor
        else:
            raise AssertionError(
                'Config key `potential` should be one of "simple" '
                f'(default) or "conservative", not "{p_nom_max_meth}"'
            )

        logger.info("Calculate average distances.")
        layoutmatrix = (layout * availability).stack(spatial=["y", "x"])

        coords = cutout.grid[["x", "y"]]
        bus_coords = regions[["x", "y"]]

        average_distance = []
        centre_of_mass = []
        for bus in buses:
            row = layoutmatrix.sel(bus=bus).data
            nz_b = (row != 0) & (~pd.isnull(row))
            row = row[nz_b]
            co = coords[nz_b]
            distances = haversine(bus_coords.loc[bus], co)
            average_distance.append((distances * (row / row.sum())).sum())
            centre_of_mass.append(co.values.T @ (row / row.sum()))

        average_distance = xr.DataArray(average_distance, [buses])
        centre_of_mass = xr.DataArray(centre_of_mass, [buses, ("spatial", ["x", "y"])])

        ds = xr.merge(
            [
                (correction_factor * profile).rename("profile"),
                capacities.rename("weight"),
                p_nom_max.rename("p_nom_max"),
                potential.rename("potential"),
                average_distance.rename("average_distance"),
            ]
        )

        if n_cells_lost > 0:
            estimate_bus_loss(
                data_column=ds.weight, tech=snakemake.wildcards.technology
            )

        if snakemake.wildcards.technology.startswith("offwind"):
            logger.info("Calculate underwater fraction of connections.")
            offshore_shape = gpd.read_file(paths["offshore_shapes"]).union_all()
            underwater_fraction = []
            for bus in buses:
                p = centre_of_mass.sel(bus=bus).data
                line = LineString([tuple(p), tuple(regions.loc[bus, ["x", "y"]])])
                frac = line.intersection(offshore_shape).length / line.length
                underwater_fraction.append(frac)

            ds["underwater_fraction"] = xr.DataArray(underwater_fraction, [buses])

        # select only buses with some capacity and minimal capacity factor
        ds = ds.sel(
            bus=(
                (ds["profile"].mean("time") >= config.get("min_p_max_pu", 0.0))
                & (ds["p_nom_max"] >= config.get("min_p_nom_max", 0.0))
            )
        )

        if "clip_p_max_pu" in config:
            min_p_max_pu = config["clip_p_max_pu"]
            ds["profile"] = ds["profile"].where(ds["profile"] >= min_p_max_pu, 0)

        ds.to_netcdf(snakemake.output.profile)

    if client is not None:
        client.shutdown()
