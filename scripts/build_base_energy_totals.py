# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-
import glob
import logging
import os
import shutil
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import country_converter as coco
import numpy as np
import pandas as pd
from _helpers import BASE_DIR, aggregate_fuels, get_conv_factors, read_csv_nafix
from googledrivedownloader import download_file_from_google_drive as download_gdrive
from unsd import WASTE_FUELS, prepare_demand_rows, select_sector

_logger = logging.getLogger(__name__)

pd.options.mode.chained_assignment = None


def calc_sector(sector):
    for country in countries:
        # print(country, sector)
        df_co = df_yr[df_yr.country == country]

        if "transaction_code" in df_co.columns:
            df_sector = select_sector(df_co, sector)
        else:
            if sector == "navigation":
                df_sector = df_co.loc[
                    (df_co["Commodity - Transaction"].str.lower().str.contains(sector))
                    | (
                        df_co["Commodity - Transaction"]
                        .str.lower()
                        .str.contains("marine bunkers")
                    )
                ]

            elif sector == "non energy use":
                df_sector = df_co.loc[
                    (df_co["Transaction"].str.lower().str.contains(sector))
                    | (
                        df_co["Transaction"]
                        .str.replace("-", " ")
                        .str.replace("uses", "use")
                        .str.lower()
                        .str.contains(sector)
                    )
                ]
            elif sector == "other energy":
                df_sector = df_co.loc[df_co["Transaction"].isin(other_energy)]
            else:
                df_sector = df_co.loc[
                    df_co["Commodity - Transaction"].str.lower().str.contains(sector)
                ]
                # assert df_yr[df_yr["Commodity - Transaction"].str.contains(sector)]["Unit"].unique() == 'Metric tons,  thousand', "Not all quantities have the expected unit: {}".format(expected_unit)

        if df_sector.empty:
            if sector == "consumption by households":
                energy_totals_base.at[country, "electricity residential"] = np.nan
                energy_totals_base.at[country, "residential oil"] = np.nan
                energy_totals_base.at[country, "residential biomass"] = np.nan
                energy_totals_base.at[country, "residential gas"] = np.nan
                energy_totals_base.at[country, "total residential space"] = np.nan
                energy_totals_base.at[country, "total residential water"] = np.nan

            elif sector == "services":
                energy_totals_base.at[country, "services electricity"] = np.nan
                energy_totals_base.at[country, "services oil"] = np.nan
                energy_totals_base.at[country, "services biomass"] = np.nan
                energy_totals_base.at[country, "services gas"] = np.nan
                energy_totals_base.at[country, "total services space"] = np.nan
                energy_totals_base.at[country, "total services water"] = np.nan

            elif sector == "road":
                energy_totals_base.at[country, "total road"] = np.nan

            elif sector == "agriculture":
                energy_totals_base.at[country, "agriculture electricity"] = np.nan
                energy_totals_base.at[country, "agriculture oil"] = np.nan
                energy_totals_base.at[country, "agriculture biomass"] = np.nan
                # energy_totals_base.at[country, "electricity rail"] = np.nan

            elif sector == "rail":
                energy_totals_base.at[country, "total rail"] = np.nan
                energy_totals_base.at[country, "electricity rail"] = np.nan

            elif sector == "aviation":
                energy_totals_base.at[country, "total international aviation"] = np.nan
                energy_totals_base.at[country, "total domestic aviation"] = np.nan

            elif sector == "navigation":
                energy_totals_base.at[country, "total international navigation"] = (
                    np.nan
                )
                energy_totals_base.at[country, "total domestic navigation"] = np.nan

            _logger.warning("No data for " + country + " in the sector " + sector + ".")

        else:
            if "Quantity_TWh" not in df_sector.columns:
                index_mass = df_sector["Unit"] == "Metric tons,  thousand"
                mass_factors = df_sector.loc[index_mass, "Commodity"].map(
                    fuels_conv_toTWh
                )
                if mass_factors.isna().any():
                    missing = df_sector.loc[index_mass, "Commodity"][
                        mass_factors.isna()
                    ].unique()
                    raise KeyError(f"Missing fuel conversion factors: {missing}")

                df_sector.loc[index_mass, "Quantity_TWh"] = (
                    df_sector.loc[index_mass, "Quantity"] * mass_factors
                )

                index_energy = df_sector[
                    df_sector["Unit"] == "Kilowatt-hours, million"
                ].index
                df_sector.loc[index_energy, "Quantity_TWh"] = df_sector.loc[
                    index_energy
                ].apply(lambda x: x["Quantity"] / 1e3, axis=1)

                index_energy_TJ = df_sector[df_sector["Unit"] == "Terajoules"].index
                df_sector.loc[index_energy_TJ, "Quantity_TWh"] = df_sector.loc[
                    index_energy_TJ
                ].apply(lambda x: x["Quantity"] / 3600, axis=1)

                index_volume = df_sector["Unit"] == "Cubic metres, thousand"
                volume_factors = df_sector.loc[index_volume, "Commodity"].map(
                    fuels_conv_toTWh
                )
                if volume_factors.isna().any():
                    missing = df_sector.loc[index_volume, "Commodity"][
                        volume_factors.isna()
                    ].unique()
                    raise KeyError(f"Missing fuel conversion factors: {missing}")

                df_sector.loc[index_volume, "Quantity_TWh"] = (
                    df_sector.loc[index_volume, "Quantity"] * volume_factors
                )

            sectors_dfs[sector] = df_sector.copy()

            waste_mask = df_sector.Commodity.isin(WASTE_FUELS)
            waste_demand = df_sector.loc[waste_mask, "Quantity_TWh"].sum()
            waste_sectors = {
                "consumption by households": "residential",
                "services": "services",
                "agriculture": "agriculture",
                "other energy": "other",
            }

            if sector in waste_sectors:
                column = f"{waste_sectors[sector]} waste"
                energy_totals_base.at[country, column] = waste_demand
                df_sector = df_sector.loc[~waste_mask].copy()
            elif sector != "non energy use" and waste_demand > 1e-8:
                raise NotImplementedError(
                    f"Waste demand in {sector} is not implemented for {country}."
                )

            if sector == "consumption by households":
                if snakemake.params.shift_coal_to_elec:
                    condition = (df_sector.Commodity == "Electricity") | (
                        df_sector.Commodity.isin(coal_fuels)
                    )
                else:
                    condition = df_sector.Commodity == "Electricity"

                energy_totals_base.at[country, "electricity residential"] = round(
                    df_sector[condition].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "residential oil"] = round(
                    df_sector[df_sector.Commodity.isin(oil_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "residential biomass"] = round(
                    df_sector[
                        df_sector.Commodity.isin(biomass_fuels)
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "residential gas"] = round(
                    df_sector[df_sector.Commodity.isin(gas_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "total residential space"] = (
                    round(
                        df_sector[df_sector.Commodity.isin(heat)].Quantity_TWh.sum(), 4
                    )
                    * snakemake.params.space_heat_share
                )
                energy_totals_base.at[country, "total residential water"] = round(
                    df_sector[df_sector.Commodity.isin(heat)].Quantity_TWh.sum(), 4
                ) * (1 - snakemake.params.space_heat_share)

            elif sector == "services":
                if snakemake.params.shift_coal_to_elec:
                    condition = (df_sector.Commodity == "Electricity") | (
                        df_sector.Commodity.isin(coal_fuels)
                    )
                else:
                    condition = df_sector.Commodity == "Electricity"

                energy_totals_base.at[country, "services electricity"] = round(
                    df_sector[condition].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "services oil"] = round(
                    df_sector[df_sector.Commodity.isin(oil_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "services biomass"] = round(
                    df_sector[
                        df_sector.Commodity.isin(biomass_fuels)
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "services gas"] = round(
                    df_sector[df_sector.Commodity.isin(gas_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "total services space"] = (
                    round(
                        df_sector[df_sector.Commodity.isin(heat)].Quantity_TWh.sum(), 4
                    )
                    * snakemake.params.space_heat_share
                )
                energy_totals_base.at[country, "total services water"] = round(
                    df_sector[df_sector.Commodity.isin(heat)].Quantity_TWh.sum(), 4
                ) * (1 - snakemake.params.space_heat_share)

            elif sector == "road":
                energy_totals_base.at[country, "total road"] = round(
                    df_sector.Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "road electricity"] = round(
                    df_sector[df_sector.Commodity == "Electricity"].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "road gas"] = round(
                    df_sector[df_sector.Commodity.isin(gas_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "road biomass"] = round(
                    df_sector[
                        df_sector.Commodity.isin(biomass_fuels)
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "road oil"] = round(
                    df_sector[df_sector.Commodity.isin(oil_fuels)].Quantity_TWh.sum(), 4
                )

            elif sector == "agriculture":
                energy_totals_base.at[country, "agriculture electricity"] = round(
                    df_sector[
                        (df_sector.Commodity == "Electricity")
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "agriculture oil"] = round(
                    df_sector[df_sector.Commodity.isin(oil_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "agriculture biomass"] = round(
                    df_sector[
                        df_sector.Commodity.isin(biomass_fuels)
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "agriculture coal"] = round(
                    df_sector[df_sector.Commodity.isin(coal_fuels)].Quantity_TWh.sum(),
                    4,
                )
                # energy_totals_base.at[country, "electricity rail"] = round(df_house[(df_house.Commodity=="Electricity")].Quantity_TWh.sum(), 4)

            elif sector == "rail":
                energy_totals_base.at[country, "total rail"] = round(
                    df_sector[
                        (df_sector.Commodity == "Gas Oil/ Diesel Oil")
                        | (df_sector.Commodity == "Biodiesel")
                        | (df_sector.Commodity == "Electricity")
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "electricity rail"] = round(
                    df_sector[
                        (df_sector.Commodity == "Electricity")
                    ].Quantity_TWh.sum(),
                    4,
                )

            elif sector == "aviation":
                energy_totals_base.at[country, "total international aviation"] = round(
                    df_sector[
                        (df_sector.Commodity == "Kerosene-type Jet Fuel")
                        & (df_sector.Transaction == "International aviation bunkers")
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "total domestic aviation"] = round(
                    df_sector[
                        (df_sector.Commodity == "Kerosene-type Jet Fuel")
                        & (df_sector.Transaction == "Consumption by domestic aviation")
                    ].Quantity_TWh.sum(),
                    4,
                )

            elif sector == "navigation":
                energy_totals_base.at[country, "total international navigation"] = (
                    round(
                        df_sector[
                            df_sector.Transaction == "International marine bunkers"
                        ].Quantity_TWh.sum(),
                        4,
                    )
                )
                energy_totals_base.at[country, "total domestic navigation"] = round(
                    df_sector[
                        df_sector.Transaction == "Consumption by domestic navigation"
                    ].Quantity_TWh.sum(),
                    4,
                )
            elif sector == "other energy":
                if snakemake.params.shift_coal_to_elec:
                    condition = (df_sector.Commodity == "Electricity") | (
                        df_sector.Commodity.isin(coal_fuels)
                    )
                else:
                    condition = df_sector.Commodity == "Electricity"

                energy_totals_base.at[country, "other electricity"] = round(
                    df_sector[condition].Quantity_TWh.sum(), 4
                )

                energy_totals_base.at[country, "other oil"] = round(
                    df_sector[df_sector.Commodity.isin(oil_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "other biomass"] = round(
                    df_sector[
                        df_sector.Commodity.isin(biomass_fuels)
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "other gas"] = round(
                    df_sector[df_sector.Commodity.isin(gas_fuels)].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "other heat"] = round(
                    df_sector[df_sector.Commodity.isin(heat)].Quantity_TWh.sum(),
                    4,
                )
            elif sector == "non energy use":
                if snakemake.params.shift_coal_to_elec:
                    condition = (df_sector.Commodity == "Electricity") | (
                        df_sector.Commodity.isin(coal_fuels)
                    )
                else:
                    condition = df_sector.Commodity == "Electricity"

                energy_totals_base.at[country, "non energy electricity"] = round(
                    df_sector[condition].Quantity_TWh.sum(), 4
                )

                energy_totals_base.at[country, "non energy oil"] = round(
                    df_sector[df_sector.Commodity.isin(oil_fuels)].Quantity_TWh.sum(), 4
                )
                energy_totals_base.at[country, "non energy biomass"] = round(
                    df_sector[
                        df_sector.Commodity.isin(biomass_fuels)
                    ].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "non energy gas"] = round(
                    df_sector[df_sector.Commodity.isin(gas_fuels)].Quantity_TWh.sum(),
                    4,
                )
                energy_totals_base.at[country, "non energy heat"] = round(
                    df_sector[df_sector.Commodity.isin(heat)].Quantity_TWh.sum(),
                    4,
                )
            else:
                print("wrong sector")


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_base_energy_totals",
            simpl="",
            clusters=4,
            planning_horizons=2030,
        )

    sdmx_structure = getattr(snakemake.input, "unsd_sdmx_structure", None)

    if sdmx_structure:
        countries = snakemake.params.countries
        year = snakemake.params.base_year
        fuels_conv_toTWh = get_conv_factors("industry")

        df_yr = prepare_demand_rows(
            Path(sdmx_structure).parent,
            countries,
            year,
            fuels_conv_toTWh,
            set().union(*aggregate_fuels("industry")),
            max_year_gap=getattr(snakemake.params, "unsd_max_year_gap", 0),
        )
    else:
        energy_stat_database = pd.read_excel(
            snakemake.input.unsd_paths, index_col=0, header=0
        )  # pd.read_excel("/nfs/home/haz43975/pypsa-earth-sec/scripts/Energy_Statistics_Database.xlsx"

        # Load the links and make a dictionary
        df = energy_stat_database.copy()
        df = df.dropna(axis=0, subset=["Link"])
        df = df.to_dict("dict")
        d = df["Link"]

        if snakemake.params.update_data:
            # Delete and existing files to avoid duplication and double counting

            files = glob.glob(os.path.join(BASE_DIR, "data/demand/unsd/data/*.txt"))
            for f in files:
                os.remove(f)

            # Feed the dictionary of links to the for loop, download and unzip all files
            try:
                for key, value in d.items():
                    zipurl = value

                    with urlopen(zipurl) as zipresp:
                        with ZipFile(BytesIO(zipresp.read())) as zfile:
                            zfile.extractall(
                                os.path.join(BASE_DIR, "data/demand/unsd/data")
                            )

                    path = os.path.join(BASE_DIR, "data/demand/unsd/data")
            except:
                _logger.warning(
                    f"Could not open the file from {zipurl}. "
                    "Using the data stored in google drive."
                )
                download_gdrive(
                    file_id="1VUV0X-tTQECi2pHdE5EWXjPI2yeCdk6F",
                    dest_path=os.path.join(BASE_DIR, "data/demand/unsd/unsd.zip"),
                    unzip=True,
                    overwrite=True,
                )

                # clean up __MACOSX folder if it exists
                macosx_root_path = os.path.join(BASE_DIR, "data/demand/unsd/__MACOSX")
                if os.path.exists(macosx_root_path):
                    shutil.rmtree(macosx_root_path)

        # Get the files from the path provided in the OP
        all_files = list(
            Path(os.path.join(BASE_DIR, "data/demand/unsd/data")).glob("*.txt")
        )

        # Create a dataframe from all downloaded files
        df = pd.concat(
            (read_csv_nafix(f, encoding="utf8", sep=";") for f in all_files),
            ignore_index=True,
        )

        # Split 'Commodity', 'Transaction' column to two
        df[["Commodity", "Transaction", "extra"]] = df[
            "Commodity - Transaction"
        ].str.split(" - ", expand=True)

        # Remove Foootnote and Estimate from 'Commodity - Transaction' column
        df = df.loc[df["Commodity - Transaction"] != "Footnote"]
        df = df.loc[df["Commodity - Transaction"] != "Estimate"]

        # Create a column with iso2 country code
        cc = coco.CountryConverter()
        Country = pd.Series(df["Country or Area"])

        df["country"] = cc.pandas_convert(
            series=Country, to="ISO2", not_found="not found"
        )

        # remove countries or areas that have no iso2 such as former countries names
        df = df.loc[df["country"] != "not found"]

        # Convert country column that contains lists for some country names that are identified with more than one country.
        df["country"] = df["country"].astype(str)

        # Remove all iso2 conversions for some country names that are identified with more than one country.
        df = df[~df.country.str.contains(",", na=False)].reset_index(drop=True)

        # Create a dictionary with all the conversion factors from ktons or m3 to TWh based on https://unstats.un.org/unsd/energy/balance/2014/05.pdf
        fuels_conv_toTWh = get_conv_factors("industry")

        # Fetch country list and demand base year from the config file
        year = snakemake.params.base_year
        countries = snakemake.params.countries

        # Filter for the year and country
        df_yr = df[df.Year == year]
        df_yr = df_yr[df_yr.country.isin(countries)]

    # Create an empty dataframe for energy_totals_base
    energy_totals_cols = read_csv_nafix(
        os.path.join(BASE_DIR, "data/energy_totals_DF_2030.csv")
    ).columns
    energy_totals_base = pd.DataFrame(columns=energy_totals_cols, index=countries)

    # Lists that combine the different fuels in the dataset to the model's carriers
    (
        gas_fuels,
        oil_fuels,
        biomass_fuels,
        coal_fuels,
        heat,
        electricity,
    ) = aggregate_fuels("industry")

    for sector in ("residential", "services", "agriculture", "other"):
        energy_totals_base[f"{sector} waste"] = 0.0

    other_energy = [
        "consumption not elsewhere specified (other)",
        "consumption not elsewhere specified (other)",
        "Consumption not elsewhere specified (other)",
        "Consumption by other consumers not elsewhere specified",
        "consumption by other consumers not elsewhere specified",
    ]

    # non_energy = ['non energy uses', 'non-energy uses', 'consumption for non-energy uses', 'Consumption for non-energy uses', 'non-energy use']
    # Create a dictionary to save the data if need to be checked
    sectors_dfs = {}

    # Run the function that processes the data for all the sectors
    sectors = [
        "consumption by households",
        "road",
        "rail",
        "aviation",
        "navigation",
        "agriculture",
        "services",
        "other energy",
        "non energy use",
    ]
    for sector in sectors:
        calc_sector(sector)

    # Export the base energy totals file
    energy_totals_base.to_csv(snakemake.output.energy_totals_base)
