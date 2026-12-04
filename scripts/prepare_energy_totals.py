# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later
import logging

import numpy as np
import pandas as pd
from _helpers import read_csv_nafix

_logger = logging.getLogger(__name__)


def get(item, investment_year=None):
    """
    Check whether item depends on investment year.
    """
    if isinstance(item, dict):
        return item[investment_year]
    else:
        return item


def calculate_end_values(df):
    return (1 + df) ** no_years


def fill_country_data(df, country, default_key="DEFAULT", label="", logger=_logger):
    if country not in df.index:
        df.loc[country] = df.loc[default_key]
        logger.warning(f"No {label} data for {country} — using default data instead.")
    else:
        df.loc[country] = df.loc[country].fillna(df.loc[default_key])


def reconstruct_useful_heat(projected, heat_shares, countries):
    """Allocate projected final energy to end uses and reconstruct useful heat.

    Energy totals are expressed in TWh. Heating efficiencies may exceed
    one when representing heat pumps or aggregated heating technologies.
    """
    sectors = {"residential", "services"}
    fuels = {"electricity", "gas", "oil", "biomass"}

    shares = heat_shares.loc[heat_shares.country.isin(countries)].copy()
    result = pd.DataFrame(index=projected.index)

    if shares.duplicated(["country", "sector", "fuel"]).any():
        raise ValueError("Duplicate heat end-use shares.")

    for country, rows in shares.groupby("country"):
        expected = {(sector, fuel) for sector in sectors for fuel in fuels}
        actual = set(zip(rows.sector, rows.fuel))

        if actual != expected:
            raise ValueError(f"Incomplete or unsupported heat end-use data: {country}")

    for row in shares.itertuples(index=False):
        country, sector, fuel = row.country, row.sector, row.fuel

        space_share = float(row.space_share)
        water_share = float(row.water_share)

        if not (
            0 <= space_share <= 1
            and 0 <= water_share <= 1
            and space_share + water_share <= 1
        ):
            raise ValueError(f"Invalid heat end-use shares: {row}")

        column = (
            "electricity residential"
            if sector == "residential" and fuel == "electricity"
            else f"{sector} {fuel}"
        )

        total = projected.at[country, column]

        if not np.isfinite(total) or total < 0:
            raise ValueError(f"Invalid final energy demand: {country}, {column}")

        result.at[country, f"final {sector} other {fuel}"] = total * (
            1 - space_share - water_share
        )

        for use, share in (("space", space_share), ("water", water_share)):
            efficiency = float(getattr(row, f"{use}_efficiency"))

            if not np.isfinite(efficiency) or efficiency <= 0:
                raise ValueError(f"Invalid heating efficiency: {row}")

            final = total * share

            result.at[country, f"final {sector} {use} {fuel}"] = final
            result.at[country, f"useful {sector} {use} {fuel}"] = final * efficiency

    for (country, sector), rows in shares.groupby(["country", "sector"]):
        result.at[country, f"heat end use {sector}"] = 1

        for use in ("space", "water"):
            reported_heat = projected.at[country, f"total {sector} {use}"]

            if not np.isfinite(reported_heat) or reported_heat < 0:
                raise ValueError(f"Invalid reported heat demand: {country}, {sector}")

            result.at[country, f"useful {sector} {use}"] = reported_heat + sum(
                result.at[country, f"useful {sector} {use} {fuel}"]
                for fuel in rows.fuel
            )

    return result


def separate_reported_heat(reconstructed, projected, base):
    """Split reported heat into purchased and direct renewable heat in TWh."""
    result = reconstructed.copy()

    for sector in ("residential", "services"):
        marker = f"heat end use {sector}"

        if marker not in result:
            continue

        for country in result.index[result[marker].eq(1)]:
            for use in ("space", "water"):
                reported = projected.at[country, f"total {sector} {use}"]
                shares = {}

                for source in ("geothermal", "solar thermal"):
                    column = f"{sector} direct {source} share"

                    if column not in base or pd.isna(base.at[country, column]):
                        if reported > 0:
                            raise ValueError(
                                f"Missing heat source data: {country}, {column}"
                            )
                        shares[source] = 0.0
                    else:
                        shares[source] = float(base.at[country, column])

                if not all(0 <= share <= 1 for share in shares.values()):
                    raise ValueError(f"Invalid direct heat shares: {country}, {sector}")

                if sum(shares.values()) > 1 + 1e-10:
                    raise ValueError(
                        f"Direct heat exceeds reported heat: {country}, {sector}"
                    )

                for source, share in shares.items():
                    result.at[country, f"direct {sector} {use} {source}"] = (
                        reported * share
                    )

                result.at[country, f"purchased {sector} {use}"] = reported * max(
                    0.0, 1 - sum(shares.values())
                )

    return result


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "prepare_energy_totals",
            simpl="",
            clusters="4",
            planning_horizons=2030,
        )

    countries = snakemake.params.countries
    # countries = ["NG", "BJ"]
    investment_year = int(snakemake.wildcards.planning_horizons)
    demand_sc = snakemake.params.demand_scenario

    base_energy_totals = read_csv_nafix(snakemake.input.unsd_paths, index_col=0)
    growth_factors_cagr = read_csv_nafix(
        snakemake.input.growth_factors_cagr, index_col=0
    )
    efficiency_gains_cagr = read_csv_nafix(
        snakemake.input.efficiency_gains_cagr, index_col=0
    )
    fuel_shares = read_csv_nafix(snakemake.input.fuel_shares, index_col=0)
    district_heating = read_csv_nafix(snakemake.input.district_heating, index_col=0)

    no_years = int(snakemake.wildcards.planning_horizons) - int(
        snakemake.params.base_year
    )

    for country in countries:
        fill_country_data(efficiency_gains_cagr, country, label="efficiency gains CAGR")
        fill_country_data(growth_factors_cagr, country, label="growth factors CAGR")
        fill_country_data(fuel_shares, country, label="fuel share")
        fill_country_data(district_heating, country, label="heating")

    growth_factors = calculate_end_values(growth_factors_cagr)
    efficiency_gains = calculate_end_values(efficiency_gains_cagr)

    efficiency_gains = efficiency_gains[efficiency_gains.index.isin(countries)]
    fuel_shares = fuel_shares[fuel_shares.index.isin(countries)]
    district_heating = district_heating[district_heating.index.isin(countries)]
    growth_factors = growth_factors[growth_factors.index.isin(countries)]

    options = snakemake.params.sector_options

    fuel_cell_share = get(
        options["land_transport_fuel_cell_share"],
        demand_sc + "_" + str(investment_year),
    )
    electric_share = get(
        options["land_transport_electric_share"], demand_sc + "_" + str(investment_year)
    )

    hydrogen_shipping_share = get(
        options["shipping_hydrogen_share"], demand_sc + "_" + str(investment_year)
    )

    energy_totals = (
        base_energy_totals
        * efficiency_gains.loc[countries]
        * growth_factors.loc[countries]
    )

    # Source shares are dimensionless and must not be projected.
    source_columns = [
        col
        for col in base_energy_totals
        if " direct " in col and col.endswith(" share")
    ]
    energy_totals = energy_totals.drop(columns=source_columns, errors="ignore")

    # Reconstruct useful heat before applying legacy fuel switching.
    reconstructed_heat = None
    heat_shares_path = getattr(snakemake.input, "heat_end_use_shares", [])

    if heat_shares_path and options["enable"]["heat"]:
        if not all(options["enable"][sector] for sector in ("residential", "services")):
            raise ValueError(
                "Heat end-use reconstruction requires residential and services sectors."
            )

        reconstructed_heat = reconstruct_useful_heat(
            energy_totals, read_csv_nafix(heat_shares_path), countries
        )

    if options["enable"]["heat"] and options["district_heating"].get(
        "use_purchased_heat", False
    ):
        if reconstructed_heat is None:
            raise ValueError("Purchased heat requires heat end-use reconstruction.")

        reconstructed_heat = separate_reported_heat(
            reconstructed_heat, energy_totals, base_energy_totals
        )

    # Residential
    efficiency_heat_oil_to_elec = snakemake.params.sector_options[
        "efficiency_heat_oil_to_elec"
    ]
    efficiency_heat_biomass_to_elec = snakemake.params.sector_options[
        "efficiency_heat_biomass_to_elec"
    ]
    efficiency_heat_gas_to_elec = snakemake.params.sector_options[
        "efficiency_heat_gas_to_elec"
    ]

    energy_totals["electricity residential space"] = (
        base_energy_totals["total residential space"]
        + (
            fuel_shares["biomass to elec heat share"]
            * fuel_shares["biomass residential heat share"]
            * (fuel_shares["space to water heat share"])
            * base_energy_totals["residential biomass"]
            * efficiency_heat_biomass_to_elec
        )
        + (
            fuel_shares["oil to elec heat share"]
            * fuel_shares["oil residential heat share"]
            * (fuel_shares["space to water heat share"])
            * base_energy_totals["residential oil"]
            * efficiency_heat_oil_to_elec
        )
        + (
            fuel_shares["gas to elec heat share"]
            * fuel_shares["gas residential heat share"]
            * (fuel_shares["space to water heat share"])
            * base_energy_totals["residential gas"]
            * efficiency_heat_gas_to_elec
        )
    )

    energy_totals["electricity residential water"] = (
        base_energy_totals["total residential water"]
        + (
            fuel_shares["biomass to elec heat share"]
            * fuel_shares["biomass residential heat share"]
            * (1 - fuel_shares["space to water heat share"])
            * base_energy_totals["residential biomass"]
            * efficiency_heat_biomass_to_elec
        )
        + (
            fuel_shares["oil to elec heat share"]
            * fuel_shares["oil residential heat share"]
            * (1 - fuel_shares["space to water heat share"])
            * base_energy_totals["residential oil"]
            * efficiency_heat_oil_to_elec
        )
        + (
            fuel_shares["gas to elec heat share"]
            * fuel_shares["gas residential heat share"]
            * (1 - fuel_shares["space to water heat share"])
            * base_energy_totals["residential gas"]
            * efficiency_heat_gas_to_elec
        )
    )

    energy_totals["residential heat oil"] = (
        base_energy_totals["residential oil"]
        * fuel_shares["oil residential heat share"]
        * (1 - fuel_shares["oil to elec heat share"])
        * efficiency_gains["residential heat oil"]
        * growth_factors["residential heat oil"]
    )

    energy_totals["residential oil"] = (
        base_energy_totals["residential oil"]
        * (1 - fuel_shares["oil residential heat share"])
        * (1 - fuel_shares["oil to elec share"])
        * efficiency_gains["residential oil"]
        * growth_factors["residential oil"]
    )

    energy_totals["residential heat biomass"] = (
        base_energy_totals["residential biomass"]
        * fuel_shares["biomass residential heat share"]
        * (1 - fuel_shares["biomass to elec heat share"])
        * efficiency_gains["residential heat biomass"]
        * growth_factors["residential heat biomass"]
    )

    energy_totals["residential biomass"] = (
        base_energy_totals["residential biomass"]
        * (1 - fuel_shares["biomass residential heat share"])
        * (1 - fuel_shares["biomass to elec share"])
        * efficiency_gains["residential biomass"]
        * growth_factors["residential biomass"]
    )

    energy_totals["residential heat gas"] = (
        base_energy_totals["residential gas"]
        * fuel_shares["gas residential heat share"]
        * (1 - fuel_shares["gas to elec heat share"])
        * efficiency_gains["residential heat gas"]
        * growth_factors["residential heat gas"]
    )

    energy_totals["residential gas"] = (
        base_energy_totals["residential gas"]
        * (1 - fuel_shares["gas residential heat share"])
        * (1 - fuel_shares["gas to elec share"])
        * efficiency_gains["residential gas"]
        * growth_factors["residential gas"]
    )

    energy_totals["total residential space"] = energy_totals[
        "electricity residential space"
    ] + (
        energy_totals["residential heat oil"]
        + energy_totals["residential heat biomass"]
        + energy_totals["residential heat gas"]
    ) * (
        fuel_shares["space to water heat share"]
    )

    energy_totals["total residential water"] = energy_totals[
        "electricity residential water"
    ] + (
        energy_totals["residential heat oil"]
        + energy_totals["residential heat biomass"]
        + energy_totals["residential heat gas"]
    ) * (
        1 - fuel_shares["space to water heat share"]
    )

    energy_totals["electricity residential"] = (
        energy_totals["electricity residential"]
        + (
            fuel_shares["oil to elec share"]
            * (1 - fuel_shares["oil residential heat share"])
            * base_energy_totals["residential oil"]
        )
        + (
            fuel_shares["biomass to elec share"]
            * (1 - fuel_shares["biomass residential heat share"])
            * base_energy_totals["residential biomass"]
        )
        + (
            fuel_shares["gas to elec share"]
            * (1 - fuel_shares["gas residential heat share"])
            * base_energy_totals["residential gas"]
        )
    )

    # Road
    energy_totals["total road"] = (
        (1 - fuel_cell_share - electric_share)
        * efficiency_gains["total road ice"]
        * base_energy_totals["total road"]
        + fuel_cell_share
        * efficiency_gains["total road fcev"]
        * base_energy_totals["total road"]
        + electric_share
        * efficiency_gains["total road ev"]
        * base_energy_totals["total road"]
    ) * growth_factors["total road"]

    # Navigation
    energy_totals["total domestic navigation"] = (
        (1 - hydrogen_shipping_share)
        * efficiency_gains["total navigation oil"]
        * base_energy_totals["total domestic navigation"]
        + hydrogen_shipping_share
        * efficiency_gains["total navigation hydrogen"]
        * base_energy_totals["total domestic navigation"]
    ) * growth_factors["total domestic navigation"]

    energy_totals["total international navigation"] = (
        (1 - hydrogen_shipping_share)
        * efficiency_gains["total navigation oil"]
        * base_energy_totals["total international navigation"]
        + hydrogen_shipping_share
        * efficiency_gains["total navigation hydrogen"]
        * base_energy_totals["total international navigation"]
    ) * growth_factors["total international navigation"]

    energy_totals["district heat share"] = district_heating["current"]

    energy_totals["electricity services space"] = 0
    energy_totals["electricity services water"] = 0

    if reconstructed_heat is not None:
        energy_totals = energy_totals.join(reconstructed_heat)

    energy_totals.fillna(0).to_csv(snakemake.output.energy_totals)
