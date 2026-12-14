# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Preserve industrial fuel identities and reported secondary-fuel flows."""

import logging

import numpy as np
import pandas as pd
from unsd import convert_to_twh, load_unsd

logger = logging.getLogger(__name__)

# SIEC coal products and manufactured gases, plus petroleum coke.
SECONDARY_FUELS = {
    "0311",
    "0312",
    "0320",
    "0330",
    "0340",
    "0350",
    "0360",
    "0371",
    "0379",
    "0390",
    "4694",
}
STEEL_TRANSFORMATIONS = {"081", "084"}
DEMAND_COLUMNS = [
    "country",
    "subsector",
    "carrier",
    "commodity_code",
    "commodity",
    "reference_year",
    "demand_mwh",
]
FLOW_COLUMNS = [
    "country",
    "commodity_code",
    "commodity",
    "transaction_code",
    "transaction",
    "reference_year",
    "quantity",
    "unit",
    "energy_mwh",
]


def industrial_demand_by_commodity(rows, include_other=True):
    """Preserve the observations contributing to aggregated industrial demand.

    The caller supplies the same normalized, reconciled observations as the
    existing industrial totals. Legacy observations do not have SIEC codes.
    """
    data = rows.loc[rows.carrier.notna() & rows.Transaction.notna()].copy()
    if not include_other:
        data = data.loc[data.Transaction.ne("other")]

    data["commodity_code"] = data.get("COMMODITY", "")
    data["commodity_code"] = data.commodity_code.fillna("")
    data = data.rename(
        columns={
            "Transaction": "subsector",
            "Commodity": "commodity",
            "Year": "reference_year",
            "Quantity_TWh": "demand_mwh",
        }
    )
    data["subsector"] = data.subsector.replace(
        {"paper, pulp and print": "paper pulp and print"}
    )
    data["demand_mwh"] *= 1e6
    return (
        data.groupby(DEMAND_COLUMNS[:-1], dropna=False, as_index=False)
        .demand_mwh.sum(min_count=1)[DEMAND_COLUMNS]
        .sort_values(DEMAND_COLUMNS[:-1], ignore_index=True)
    )


def secondary_fuel_flows(rows, year, factors):
    """Return observed commodity flows for a single physical reference year.

    Keep both totals and breakdowns under their original transaction codes.
    Production is not assigned to a transformation route without observations.
    Missing conversions remain missing; native quantities and units are kept.
    """
    if rows.empty:
        return pd.DataFrame(columns=FLOW_COLUMNS)

    code = rows.transaction_code
    product = rows.COMMODITY.isin(SECONDARY_FUELS)
    energy_flow = code.isin(
        {
            "01",
            "022",
            "022H",
            "03",
            "04",
            "051",
            "052",
            "06",
            "07",
            "GA",
            "101",
            "103",
            "104",
            "104A",
            "104B",
            "105",
            "11",
        }
    ) | code.str.startswith(("01", "08", "09", "12"), na=False)
    steel_input = code.isin(STEEL_TRANSFORMATIONS)

    selected = rows.loc[
        rows.Year.eq(year) & ((product & energy_flow) | steel_input)
    ].copy()
    if selected.empty:
        return pd.DataFrame(columns=FLOW_COLUMNS)

    keys = ["country", "COMMODITY", "transaction_code", "Year"]
    if selected.duplicated(keys).any():
        raise ValueError("Multiple UNSD observations for a secondary-fuel flow.")

    selected = convert_to_twh(selected, factors)
    invalid = selected.Quantity.notna() & ~np.isfinite(selected.Quantity_TWh)
    if invalid.any():
        logger.warning(
            "Missing secondary-fuel energy conversions for %s",
            sorted(selected.loc[invalid, "Commodity"].unique()),
        )
    selected.loc[~np.isfinite(selected.Quantity_TWh), "Quantity_TWh"] = np.nan

    selected = selected.rename(
        columns={
            "COMMODITY": "commodity_code",
            "Commodity": "commodity",
            "Transaction": "transaction",
            "Year": "reference_year",
            "Quantity": "quantity",
            "Unit": "unit",
            "Quantity_TWh": "energy_mwh",
        }
    )
    selected["energy_mwh"] *= 1e6
    return selected[FLOW_COLUMNS].sort_values(
        ["country", "commodity_code", "transaction_code"], ignore_index=True
    )


BALANCE_TRANSACTIONS = {
    "GA": "supply_mwh",
    "07": "transfers_mwh",
    "08": "transformation_mwh",
    "09": "own_use_mwh",
    "101": "losses_mwh",
    "11": "non_energy_mwh",
    "12": "final_energy_mwh",
}


def secondary_fuel_balance(flows):
    """Compare reported commodity supply with top-level reported uses.

    Missing transactions remain NaN. The residual is diagnostic only:
    missing observations and approximate energy conversions can prevent
    closure, so it must not be interpreted as available additional fuel.
    """
    keys = ["country", "commodity_code", "commodity", "reference_year"]
    uses = ["08", "09", "101", "11", "12"]
    data = flows.loc[
        flows.commodity_code.isin(SECONDARY_FUELS)
        & flows.transaction_code.isin(BALANCE_TRANSACTIONS)
    ]
    values = data.pivot(
        index=keys, columns="transaction_code", values="energy_mwh"
    ).reindex(columns=list(BALANCE_TRANSACTIONS))

    reported_uses = values[uses].sum(axis=1, min_count=1)
    # An observation with a missing conversion is not an absent transaction.
    invalid = data.loc[data.energy_mwh.isna(), keys].drop_duplicates()
    invalid_uses = data.loc[
        data.energy_mwh.isna() & data.transaction_code.isin(uses), keys
    ].drop_duplicates()
    reported_uses.loc[
        reported_uses.index.isin(pd.MultiIndex.from_frame(invalid_uses))
    ] = np.nan
    residual = values["GA"] + values["07"].fillna(0) - reported_uses
    residual.loc[residual.index.isin(pd.MultiIndex.from_frame(invalid))] = np.nan

    balance = values.rename(columns=BALANCE_TRANSACTIONS)
    balance["reported_uses_mwh"] = reported_uses
    balance["unreconciled_mwh"] = residual
    return balance.reset_index()


def build_secondary_fuel_flows(directory, countries, year, factors):
    """Load national SDMX data and extract reported secondary-fuel flows."""
    flows = secondary_fuel_flows(load_unsd(directory, countries), year, factors)
    missing = set(countries) - set(flows.country)
    if missing:
        logger.info(
            "No reported secondary-fuel flows in %s for %s.", year, sorted(missing)
        )
    return flows
