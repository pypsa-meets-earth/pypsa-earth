# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Created on Thu Jul 14 21:18:06 2022.

@author: user
"""

import logging
import os
from itertools import product

import pandas as pd
from _helpers import BASE_DIR, get_conv_factors, mock_snakemake, read_csv_nafix

_logger = logging.getLogger(__name__)


def calculate_end_values(df):
    return (1 + df) ** no_years


def country_to_nodal(industrial_production, keys):
    # keys["country"] = keys.index.str[:2]  # TODO 2digit_3_digit adaptation needed

    nodal_production = pd.DataFrame(
        index=keys.index, columns=industrial_production.columns, dtype=float
    )

    countries = keys.country.unique()
    sectors = industrial_production.columns

    for country, sector in product(countries, sectors):
        buses = keys.index[keys.country == country]

        if sector not in keys.columns or keys[sector].sum() == 0:
            mapping = "gdp"
        else:
            mapping = sector

        key = keys.loc[buses, mapping]
        # print(sector)
        nodal_production.loc[buses, sector] = (
            industrial_production.at[country, sector] * key
        )

    return nodal_production


if __name__ == "__main__":
    if "snakemake" not in globals():
        snakemake = mock_snakemake(
            "build_industry_demand",
            simpl="",
            clusters="4",
            planning_horizons=2030,
        )

    countries = snakemake.params.countries
    product_emissions = []

    if snakemake.params.industry_demand:
        _logger.info(
            "Fetching custom industry demand data.. expecting file at 'data/custom/industry_demand_{0}_{1}.csv'".format(
                snakemake.params.demand_scenario,
                snakemake.wildcards["planning_horizons"],
            )
        )

        industry_demand = read_csv_nafix(
            os.path.join(
                BASE_DIR,
                "data/custom/industry_demand_{0}_{1}.csv".format(
                    snakemake.params.demand_scenario,
                    snakemake.wildcards["planning_horizons"],
                ),
            ),
            index_col=[0, 1],
        )
        keys_path = snakemake.input.industrial_distribution_key

        dist_keys = read_csv_nafix(
            keys_path, index_col=0, keep_default_na=False, na_values=[""]
        )
        production_base = pd.DataFrame(
            1, columns=industry_demand.columns, index=countries
        )
        nodal_keys = country_to_nodal(production_base, dist_keys)

        nodal_df = pd.DataFrame()

        for country in countries:
            nodal_production_tom_co = nodal_keys[
                nodal_keys.index.to_series().str.startswith(country)
            ]
            industry_base_totals_co = industry_demand.loc[country]
            # final energy consumption per node and industry (TWh/a)
            nodal_df_co = nodal_production_tom_co.dot(industry_base_totals_co.T)
            nodal_df = pd.concat([nodal_df, nodal_df_co])

    else:
        no_years = int(snakemake.wildcards.planning_horizons) - int(
            snakemake.params.base_year
        )

        cagr = read_csv_nafix(snakemake.input.industry_growth_cagr, index_col=0)

        # Building nodal industry production growth
        for country in countries:
            if country not in cagr.index:
                cagr.loc[country] = cagr.loc["DEFAULT"]
                _logger.warning(
                    "No industry growth data for "
                    + country
                    + " using default data instead."
                )
            else:
                cagr.loc[country] = cagr.loc[country].fillna(cagr.loc["DEFAULT"])

        cagr = cagr[cagr.index.isin(countries)]

        growth_factors = calculate_end_values(cagr)

        industry_base_totals = read_csv_nafix(
            snakemake.input["base_industry_totals"], index_col=[0, 1]
        )

        production_base = cagr.map(lambda x: 1)
        production_tom = production_base * growth_factors

        # non-used line; commented out
        # industry_totals = (production_tom * industry_base_totals).fillna(0)

        industry_util_factor = snakemake.params.industry_util_factor

        # Load distribution keys
        keys_path = snakemake.input.industrial_distribution_key

        dist_keys = read_csv_nafix(
            keys_path, index_col=0, keep_default_na=False, na_values=[""]
        )

        # production of industries per node compared to current
        nodal_production_tom = country_to_nodal(production_tom, dist_keys)

        clean_industry_list = [
            "iron and steel",
            "chemical and petrochemical",
            "non-ferrous metals",
            "non-metallic minerals",
            "transport equipment",
            "machinery",
            "mining and quarrying",
            "food and tobacco",
            "paper pulp and print",
            "wood and wood products",
            "textile and leather",
            "construction",
            "ammonia",
            "other",
        ]

        method = snakemake.params.process_emissions_method

        if method not in {"legacy", "edgar", "national"}:
            raise ValueError(f"Unknown process emissions method: {method}")

        # fill industry_base_totals
        level_2nd = industry_base_totals.index.get_level_values(1).unique()
        mlv_index = pd.MultiIndex.from_product([countries, level_2nd])
        industry_base_totals = industry_base_totals.reindex(mlv_index, fill_value=0)

        for country in countries:
            industry_base_totals.loc[(country, "process emissions"), :] = 0

        if method in {"legacy", "edgar"}:
            emission_factors = {  # Based on JR data following PyPSA-EUR
                "iron and steel": 0.025,
                "chemical and petrochemical": 0.51,  # taken from HVC including process and feedstock
                "non-ferrous metals": 1.5,  # taken from Aluminum primary
                "non-metallic minerals": 0.542,  # taken for cement
                "transport equipment": 0,
                "machinery": 0,
                "mining and quarrying": 0,  # assumed
                "food and tobacco": 0,
                "paper pulp and print": 0,
                "wood and wood products": 0,
                "textile and leather": 0,
                "construction": 0,  # assumed
                "other": 0,
            }

            geo_locs = read_csv_nafix(
                snakemake.input.industrial_database,
                sep=",",
                header=0,
                keep_default_na=False,
                index_col=0,
            )
            geo_locs["capacity"] = pd.to_numeric(geo_locs.capacity)

            def match_technology(df):
                industry_mapping = {
                    "Integrated steelworks": "iron and steel",
                    "DRI + Electric arc": "iron and steel",
                    "Electric arc": "iron and steel",
                    "Cement": "non-metallic minerals",
                    "HVC": "chemical and petrochemical",
                    "Paper": "paper pulp and print",
                    "Haber-Bosch": "ammonia",
                }

                df["industry"] = df["technology"].map(industry_mapping)
                return df

            # Calculating emissions

            # get the subset of countries that al
            countries_geo = geo_locs.index.unique().intersection(countries)
            geo_locs = match_technology(geo_locs).loc[countries_geo]

            aluminium_year = snakemake.params.aluminium_year
            AL = read_csv_nafix(
                os.path.join(BASE_DIR, "data/AL_production.csv"), index_col=0
            )
            # Filter data for the given year and countries
            AL_prod_tom = AL.query(
                "Year == @aluminium_year and index in @countries_geo"
            )["production[ktons/a]"]

            # Check if aluminum data is missing for any countries
            for country in countries_geo:
                if country not in AL_prod_tom.index:
                    _logger.warning(
                        f"No aluminum production data found for {country}. Filled with 0.0."
                    )

            # Reindex and fill missing values with 0.0
            AL_prod_tom = AL_prod_tom.reindex(countries_geo, fill_value=0.0)

            # Estimate emissions for aluminum production and converting from ktons to tons
            AL_emissions = AL_prod_tom * emission_factors["non-ferrous metals"] * 1000

            Steel_emissions = (
                geo_locs[geo_locs.industry == "iron and steel"]
                .groupby("country")
                .sum()
                .capacity
                * 1000
                * emission_factors["iron and steel"]
                * industry_util_factor
            )

        if method == "legacy":
            NMM_emissions = (
                geo_locs[geo_locs.industry == "non-metallic minerals"]
                .groupby("country")
                .sum()
                .capacity
                * 1000
                * emission_factors["non-metallic minerals"]
                * industry_util_factor
            )
            refinery_emissons = (
                geo_locs[geo_locs.industry == "chemical and petrochemical"]
                .groupby("country")
                .sum()
                .capacity
                * emission_factors["chemical and petrochemical"]
                * 0.136
                * 365
                * industry_util_factor
            )

            for country in countries:
                try:
                    industry_base_totals.loc[
                        (country, "process emissions"), "non-metallic minerals"
                    ] = NMM_emissions.loc[country]
                except KeyError:
                    pass

                try:
                    industry_base_totals.loc[
                        (country, "process emissions"), "iron and steel"
                    ] = Steel_emissions.loc[country]
                except KeyError:
                    pass
                try:
                    industry_base_totals.loc[
                        (country, "process emissions"), "non-ferrous metals"
                    ] = AL_emissions.loc[country]
                except KeyError:
                    pass
                try:
                    industry_base_totals.loc[
                        (country, "process emissions"), "chemical and petrochemical"
                    ] = refinery_emissons.loc[country]
                except KeyError:
                    pass

        if method == "edgar":
            import country_converter as coco
            from build_industry_process_emissions import (
                build_process_emissions_baseline,
                get_non_energy_product_emissions,
            )

            edgar_emissions = pd.read_csv(snakemake.input.process_emissions)

            reference_year = int(snakemake.params.process_emissions_year)
            for country in countries:
                iso3 = coco.convert(names=country, to="ISO3")
                product_emissions.append(
                    {
                        "country": country,
                        "reference_year": reference_year,
                        "emissions_tco2": get_non_energy_product_emissions(
                            edgar_emissions, iso3, reference_year, method
                        ),
                    }
                )
                baseline = build_process_emissions_baseline(
                    emissions=edgar_emissions,
                    country_iso3=iso3,
                    base_year=int(snakemake.params.base_year),
                    growth_rates=cagr.loc[country],
                    steel_proxy=Steel_emissions.get(country, 0.0),
                    nonferrous_proxy=AL_emissions.get(country, 0.0),
                )

                industry_base_totals.loc[
                    (country, "process emissions"), baseline.index
                ] = baseline.to_numpy()

        national_ammonia = {}

        if method == "national":
            import country_converter as coco
            from build_industry_process_emissions import (
                get_non_energy_product_emissions,
                read_national_process_emissions,
            )

            reference_year = int(snakemake.params.process_emissions_year)
            base_year = int(snakemake.params.base_year)

            if reference_year > base_year:
                raise ValueError(
                    "National inventory year cannot exceed the demand base year."
                )

            national_inventory = pd.read_csv(snakemake.input.national_inventory)

            for country in countries:
                baseline, ammonia = read_national_process_emissions(
                    snakemake.input.national_inventory,
                    coco.convert(names=country, to="ISO3"),
                    reference_year,
                )

                product_emissions.append(
                    {
                        "country": country,
                        "reference_year": reference_year,
                        "emissions_tco2": get_non_energy_product_emissions(
                            national_inventory,
                            coco.convert(names=country, to="ISO3"),
                            reference_year,
                            method,
                        ),
                    }
                )

                rates = cagr.loc[country, baseline.index].astype(float)

                if not rates.map(lambda x: -1 < x < float("inf")).all():
                    raise ValueError("Invalid industry growth rates.")

                national_ammonia[country] = ammonia * (
                    1 + rates["chemical and petrochemical"]
                ) ** (base_year - reference_year)

                baseline *= (1 + rates) ** (base_year - reference_year)

                industry_base_totals.loc[
                    (country, "process emissions"), baseline.index
                ] = baseline.to_numpy()

        industry_base_totals = industry_base_totals.sort_index()

        # Remove ammonia from chemical and petrochemical and add as separate industry
        # with gas and electricity demand and process emissions, based on production
        # data and energy/emission factors.
        # Only when ammonia is modelled explicitly; otherwise it stays embedded in
        # chemical and petrochemical.
        industry_base_totals["ammonia"] = 0.0

        if snakemake.params.ammonia_enable:
            ammonia_gas_mwh_per_t = snakemake.params.ammonia_gas_mwh_per_t
            ammonia_elec_mwh_per_t = snakemake.params.ammonia_elec_mwh_per_t
            ammonia_lhv_mwh_per_t = (
                get_conv_factors("industry")["ammonia"] * 1e3
            )  # TWh/kton → MWh/t

            ammonia_prod = read_csv_nafix(
                snakemake.input.ammonia_production, index_col=0
            )
            ammonia_production_year = str(snakemake.params.ammonia_year)

            if method != "legacy":
                from build_industry_process_emissions import reconcile_ammonia_demand

                base_year = int(snakemake.params.base_year)

                if int(ammonia_production_year) != base_year:
                    raise ValueError(
                        "Ammonia production year must match the demand base year."
                    )

                reconciliation = pd.read_csv(snakemake.input.ammonia_reconciliation)

            for country in countries:
                if country not in ammonia_prod.index:
                    if method != "legacy":
                        raise ValueError(
                            f"Missing ammonia production data for {country}"
                        )
                    continue

                prod_kton = ammonia_prod.at[country, ammonia_production_year]

                if method == "legacy":
                    if pd.isna(prod_kton) or prod_kton == 0:
                        continue
                else:
                    import math

                    if not math.isfinite(prod_kton) or prod_kton < 0:
                        raise ValueError(f"Invalid ammonia production for {country}")

                    rows = reconciliation.loc[
                        reconciliation.country_iso3.eq(
                            coco.convert(names=country, to="ISO3")
                        )
                        & reconciliation.base_year.eq(base_year)
                        & reconciliation.method.eq(method)
                    ]

                    if (
                        rows.empty
                        or rows.carrier.duplicated().any()
                        or rows.source.fillna("").str.strip().eq("").any()
                    ):
                        raise ValueError(
                            f"Invalid ammonia reconciliation data for {country}"
                        )

                    historical_inputs = rows.set_index("carrier")["value"]

                    chemical = industry_base_totals.loc[
                        country, "chemical and petrochemical"
                    ]

                    # Require explicit values, including zeros, for every carrier.
                    required = set(chemical.index) - {"ammonia"}

                    if set(historical_inputs.index) != required:
                        raise ValueError(
                            f"Incomplete ammonia carrier coverage for {country}"
                        )

                    if method == "national" and not math.isclose(
                        historical_inputs["process emissions"],
                        national_ammonia[country],
                        rel_tol=1e-8,
                        abs_tol=1.0,
                    ):
                        raise ValueError(
                            f"Inconsistent ammonia process emissions for {country}"
                        )

                    residual = reconcile_ammonia_demand(chemical, historical_inputs)

                    if prod_kton == 0:
                        if historical_inputs.ne(0).any():
                            raise ValueError(
                                f"Nonzero ammonia inputs with zero production for {country}"
                            )
                        continue

                gas_mwh = prod_kton * 1000 * ammonia_gas_mwh_per_t
                elec_mwh = prod_kton * 1000 * ammonia_elec_mwh_per_t
                nh3_mwh = prod_kton * 1000 * ammonia_lhv_mwh_per_t

                # Zero-initialise the full row first to avoid NaN in other industry columns
                industry_base_totals.loc[(country, "ammonia"), :] = 0.0

                # NH3 output as ammonia carrier; process emissions handled in prepare_sector_network
                industry_base_totals.loc[(country, "ammonia"), "ammonia"] = nh3_mwh

                if method != "legacy":
                    for carrier in historical_inputs.index:
                        industry_base_totals.loc[
                            (country, carrier), "chemical and petrochemical"
                        ] = residual[carrier]
                    continue

                # Subtract gas and electricity feedstock from chemical and petrochemical (clip at 0)
                for carrier, value in [("gas", gas_mwh), ("electricity", elec_mwh)]:
                    current = industry_base_totals.loc[
                        (country, carrier), "chemical and petrochemical"
                    ]
                    if value > current:
                        _logger.warning(
                            f"Ammonia {carrier} demand ({value:.2f} MWh) exceeds "
                            f"chemical and petrochemical {carrier} total ({current:.2f} MWh) "
                            f"for {country}. Clipping to 0; energy totals are not preserved."
                        )
                    industry_base_totals.loc[
                        (country, carrier), "chemical and petrochemical"
                    ] = max(0.0, current - value)

        all_carriers = [
            "electricity",
            "gas",
            "coal",
            "oil",
            "hydrogen",
            "ammonia",
            "biomass",
            "low-temperature heat",
        ]

        # Fill missing carriers with 0s
        for country in countries:
            carriers_present = industry_base_totals.xs(country, level=0).index
            missing_carriers = set(all_carriers) - set(carriers_present)
            for carrier in missing_carriers:
                # Add the missing carrier with a value of 0
                industry_base_totals.loc[(country, carrier), :] = 0

        # temporary fix: merge other manufacturing, construction and non-fuel into other and drop the column
        other_cols = list(set(industry_base_totals.columns) - set(clean_industry_list))
        if len(other_cols) > 0:
            industry_base_totals["other"] += industry_base_totals[other_cols].sum(
                axis=1
            )
            industry_base_totals.drop(columns=other_cols, inplace=True)

        nodal_df = pd.DataFrame()

        for country in countries:
            nodal_production_tom_co = nodal_production_tom[
                nodal_production_tom.index.to_series().str.startswith(country)
            ]
            industry_base_totals_co = industry_base_totals.loc[country]
            # final energy consumption per node and industry (TWh/a)
            nodal_df_co = nodal_production_tom_co.dot(industry_base_totals_co.T)
            nodal_df = pd.concat([nodal_df, nodal_df_co])

    rename_sectors = {
        "elec": "electricity",
        "biomass": "solid biomass",
        "heat": "low-temperature heat",
    }
    nodal_df.rename(columns=rename_sectors, inplace=True)

    nodal_df.index.name = "MWh/a (tCO2/a)"

    nodal_df.to_csv(
        snakemake.output.industrial_energy_demand_per_node, float_format="%.2f"
    )

    pd.DataFrame(
        product_emissions, columns=["country", "reference_year", "emissions_tco2"]
    ).to_csv(snakemake.output.non_energy_product_emissions, index=False)
