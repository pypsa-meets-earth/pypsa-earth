# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Harmonise country- and year-specific biomass transport costs."""

import logging

import numpy as np
import pandas as pd
from process_cost_data import (
    TECH_DATA_REFERENCE_YEAR,
    currency_converter,
    get_yearly_currency_exchange_rate,
)

logger = logging.getLogger(__name__)


def read_inflation_rates(path):
    """Read annual EEA inflation rates from the technology-data workbook.

    Convert percentage values to fractional annual inflation rates.
    """
    rates = (
        pd.read_excel(
            path,
            sheet_name="Sheet 1",
            index_col=0,
            header=8,
            na_values=[":", "d"],
            engine="openpyxl",
        )
        .loc[
            "European Economic Area (EEA18-1995, EEA28-2004, EEA30-2007, EEA31-2013, EEA30-2020)"
        ]
        .dropna()
    )

    rates.index = rates.index.astype(int)
    return rates.astype(float) / 100


def inflation_factor(rates, source_year, reference_year):
    """Compound annual inflation following technology-data."""
    if source_year == reference_year:
        return 1.0

    years = range(
        min(source_year, reference_year) + 1,
        max(source_year, reference_year) + 1,
    )
    factor = (1 + rates.reindex(years).fillna(rates.mean())).prod()

    return factor if source_year < reference_year else 1 / factor


def historical_exchange_rate(currency, year):
    """Convert the source currency to EUR using annual historical rates."""
    if currency == "EUR":
        return 1.0

    dates = [
        date
        for date in currency_converter._rates.get(currency, {})
        if date.year == year
    ]

    if not dates:
        raise ValueError(f"No historical exchange rates for {currency} in {year}.")

    return np.mean(
        [currency_converter.convert(1, currency, "EUR", date) for date in dates]
    )


def positive(value, name):
    """Validate a strictly positive numerical input."""
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive.")
    return value


def normalise_transport_cost(row, rates, reference_year=TECH_DATA_REFERENCE_YEAR):
    """Convert one observation to reference-year EUR/MWh/km."""
    currency, unit = row.unit.split("/", 1)
    value = float(row.value)

    if not np.isfinite(value) or value < 0:
        raise ValueError("Transport cost must be finite and non-negative.")

    if unit in {"t/km", "t/mile", "trip"}:
        value /= positive(float(row.lhv_mwh_per_t), "LHV")

    if unit == "trip":
        value /= positive(float(row.payload_t), "Payload")
        value /= positive(float(row.distance_km), "Distance")
    elif unit == "t/mile":
        value /= 1.609344
    elif unit not in {"t/km", "MWh/km", "km/MWh"}:
        raise ValueError(f"Unsupported transport cost unit: {row.unit}")

    value *= historical_exchange_rate(currency, int(row.currency_year))
    value *= inflation_factor(rates, int(row.currency_year), reference_year)

    return value


def resolve_transport_costs(
    observations,
    legacy,
    rates,
    countries,
    year,
    default_cost,
    currency_config,
):
    """Select harmonised costs, preserving existing country-level fallbacks."""
    observations = observations.copy()

    if observations.duplicated(["country", "year"]).any():
        raise ValueError("Duplicate biomass transport country-year observations.")

    observations["cost"] = observations.apply(
        normalise_transport_cost, axis=1, rates=rates
    )

    output_currency = currency_config["output_currency"]
    exchange_rate = (
        1.0
        if output_currency == "EUR"
        else get_yearly_currency_exchange_rate(
            "EUR",
            output_currency,
            default_exchange_rate=currency_config.get("default_exchange_rate"),
            future_exchange_rate_strategy=currency_config.get(
                "future_exchange_rate_strategy", "reference"
            ),
            custom_future_exchange_rate=currency_config.get(
                "custom_future_exchange_rate"
            ),
        )
    )

    result = {}

    for country in countries:
        data = observations.loc[observations.country.eq(country)].sort_values("year")

        if data.empty:
            if country in legacy.index:
                cost = float(legacy.loc[country])
                logger.info("Using legacy biomass transport cost for %s.", country)
            else:
                cost = default_cost
                logger.warning("Using default biomass transport cost for %s.", country)
        else:
            cost = np.interp(year, data.year, data.cost)

            if year < data.year.min() or year > data.year.max():
                logger.info(
                    "Using closest available biomass transport cost for %s in %s.",
                    country,
                    year,
                )

        result[country] = cost * exchange_rate

    return pd.Series(
        result,
        name=f"{output_currency}/MWh/km",
        dtype=float,
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    observations = pd.read_csv(
        snakemake.input.observations,
        keep_default_na=False,
    )
    legacy = pd.read_csv(
        snakemake.input.legacy,
        index_col=0,
        keep_default_na=False,
    ).squeeze("columns")
    rates = read_inflation_rates(snakemake.input.inflation_rates)

    costs = resolve_transport_costs(
        observations=observations,
        legacy=legacy,
        rates=rates,
        countries=snakemake.params.countries,
        year=int(snakemake.wildcards.planning_horizons),
        default_cost=snakemake.params.default_cost,
        currency_config=snakemake.params.costs,
    )

    costs.index.name = "country"
    costs.to_csv(snakemake.output.costs)
