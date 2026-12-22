# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-
"""
Creates summaries of aggregated energy and costs as ``.csv`` files.

Relevant Settings
-----------------
.. code:: yaml

    scenario:

.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`meta_cf`

Inputs
------

Outputs
-------

Description
-----------
The following rule can be used to summarize the results in separate .csv files:

.. code:: bash

    snakemake results/summaries/elec_s_all_lall_Co2L-3H_all
                                         clusters
                                             line volume or cost cap
                                                - options
                                                        - all countries

The line volume/cost cap field can be set to one of the following:

- ``lv1.25`` for a particular line volume extension by 25%
- ``lc1.25`` for a line cost extension by 25 %
- ``lall`` for all evaluated caps
- ``lvall`` for all line volume caps
- ``lcall`` for all line cost caps

Replacing *summaries* with *plots* creates nice colored maps of the results.
"""

import os
from itertools import product

import numpy as np
import pandas as pd
import pypsa
from _helpers import configure_logging
from add_electricity import create_logger
from assign_costs import update_transmission_costs
from pypsa.descriptors import get_switchable_as_dense

idx = pd.IndexSlice

logger = create_logger(__name__)


opt_name = {"Store": "e", "Line": "s", "Transformer": "s"}


def _add_indexed_rows(df, raw_index):
    new_index = df.index.union(pd.MultiIndex.from_product(raw_index))
    if isinstance(new_index, pd.Index):
        new_index = pd.MultiIndex.from_tuples(new_index)

    return df.reindex(new_index)


def assign_carriers(n):
    if "carrier" not in n.loads:
        n.loads["carrier"] = "electricity"
        for carrier in ["transport", "heat", "urban heat"]:
            n.loads.loc[n.loads.index.str.contains(carrier), "carrier"] = carrier

    n.storage_units["carrier"].replace(
        {"hydro": "hydro+PHS", "PHS": "hydro+PHS"}, inplace=True
    )

    if "carrier" not in n.lines:
        n.lines["carrier"] = "AC"

    n.lines["carrier"].replace({"AC": "lines"}, inplace=True)

    if n.links.empty:
        n.links["carrier"] = pd.Series(dtype=str)
    n.links["carrier"].replace({"DC": "lines"}, inplace=True)

    if (
        "EU gas store" in n.stores.index
        and n.stores.loc["EU gas Store", "carrier"] == ""
    ):
        n.stores.loc["EU gas Store", "carrier"] = "gas Store"


def _store_summary(summary, label, values, *prefix):
    """Insert a grouped series into one scenario column."""
    if values.empty:
        return summary
    values = pd.concat([values], keys=[prefix]) if prefix else values
    summary = summary.reindex(summary.index.union(values.index))
    summary.loc[values.index, label] = values
    return summary


def _component_location(n, c):
    """Allocate one-port assets to their bus and branches to their origin."""
    bus = c.df.bus if "bus" in c.df else c.df.bus0
    return bus.map(n.buses.location.replace("", np.nan)).fillna(bus)


def calculate_costs(n, label, costs, nodal=False):
    for c in n.iterate_components(
        n.branch_components | n.controllable_one_port_components ^ {"Load"}
    ):
        groupers = [_component_location(n, c), c.df.carrier] if nodal else c.df.carrier
        capital_costs = c.df.capital_cost * c.df[opt_name.get(c.name, "p") + "_nom_opt"]
        costs = _store_summary(
            costs, label, capital_costs.groupby(groupers).sum(), c.list_name, "capital"
        )

        if nodal:
            if c.name in n.passive_branch_components:
                continue
            dispatch = (
                c.pnl.p0
                if c.name == "Link"
                else c.pnl.p_dispatch if c.name == "StorageUnit" else c.pnl.p
            )
            marginal_costs = (
                (dispatch * get_switchable_as_dense(n, c.name, "marginal_cost"))
                .multiply(n.snapshot_weightings.objective, axis=0)
                .sum()
            )
            costs = _store_summary(
                costs,
                label,
                marginal_costs.groupby(groupers).sum(),
                c.list_name,
                "marginal",
            )
            continue

        if c.name == "Link":
            p = c.pnl.p0.multiply(n.snapshot_weightings.generators, axis=0).sum()
        elif c.name == "Line":
            continue
        elif c.name == "StorageUnit":
            p_all = c.pnl.p.multiply(n.snapshot_weightings.generators, axis=0)
            p_all[p_all < 0.0] = 0.0
            p = p_all.sum()
        else:
            p = c.pnl.p.multiply(n.snapshot_weightings.generators, axis=0).sum()

        marginal_costs = p * c.df.marginal_cost
        costs = _store_summary(
            costs,
            label,
            marginal_costs.groupby(groupers).sum(),
            c.list_name,
            "marginal",
        )

    return costs


def calculate_curtailment(n, label, curtailment, sector=False):
    p_max_pu = (
        get_switchable_as_dense(n, "Generator", "p_max_pu")
        if sector
        else n.generators_t.p_max_pu
    )
    avail = (
        p_max_pu.multiply(n.generators.p_nom_opt)
        .multiply(n.snapshot_weightings.generators, axis=0)
        .sum()
        .groupby(n.generators.carrier)
        .sum()
    )
    used = (
        n.generators_t.p.multiply(n.snapshot_weightings.generators, axis=0)
        .sum()
        .groupby(n.generators.carrier)
        .sum()
    )

    if sector:
        values = (((avail - used) / avail.replace(0.0, np.nan)) * 100).round(3)
        return _store_summary(curtailment, label, values)
    curtailment[label] = (((avail - used) / avail) * 100).round(3)

    return curtailment


def calculate_energy(n, label, energy):
    for c in n.iterate_components(n.one_port_components | n.branch_components):
        if c.name in {"Generator", "Load", "ShuntImpedance"}:
            c_energies = (
                c.pnl.p.multiply(n.snapshot_weightings.generators, axis=0)
                .sum()
                .multiply(c.df.sign)
                .groupby(c.df.carrier)
                .sum()
            )
        elif c.name in {"StorageUnit", "Store"}:
            c_energies = (
                c.pnl.p.multiply(n.snapshot_weightings.stores, axis=0)
                .sum()
                .multiply(c.df.sign)
                .groupby(c.df.carrier)
                .sum()
            )
        else:
            c_energies = (
                (
                    -c.pnl.p1.multiply(n.snapshot_weightings.generators, axis=0).sum()
                    - c.pnl.p0.multiply(n.snapshot_weightings.generators, axis=0).sum()
                )
                .groupby(c.df.carrier)
                .sum()
            )

        # fix to avoid missing data
        if c_energies.empty:
            c_energies = pd.Series(0.0, index=[c.list_name])

        energy = include_in_summary(energy, [c.list_name], label, c_energies)

    return energy


def include_in_summary(summary, multiindexprefix, label, item):
    # Index tuple(s) indicating the newly to-be-added row(s)
    raw_index = tuple([multiindexprefix, list(item.index)])
    summary = _add_indexed_rows(summary, raw_index)

    summary.loc[idx[raw_index], label] = item.values

    return summary


def calculate_capacity(n, label, capacity):
    for c in n.iterate_components(n.one_port_components):
        if "p_nom_opt" in c.df.columns:
            c_capacities = (
                abs(c.df.p_nom_opt.multiply(c.df.sign)).groupby(c.df.carrier).sum()
            )
            capacity = include_in_summary(capacity, [c.list_name], label, c_capacities)

    for c in n.iterate_components(n.passive_branch_components):
        c_capacities = c.df["s_nom_opt"].groupby(c.df.carrier).sum()
        capacity = include_in_summary(capacity, [c.list_name], label, c_capacities)

    for c in n.iterate_components(n.controllable_branch_components):
        c_capacities = c.df.p_nom_opt.groupby(c.df.carrier).sum()
        capacity = include_in_summary(capacity, [c.list_name], label, c_capacities)

    return capacity


def calculate_supply(n, label, supply):
    """
    Calculate the max dispatch of each component at the buses where the loads
    are attached.
    """

    load_types = n.loads.carrier.value_counts().index

    for i in load_types:
        buses = n.loads.bus[n.loads.carrier == i].values

        bus_map = pd.Series(False, index=n.buses.index)

        bus_map.loc[buses] = True

        for c in n.iterate_components(n.one_port_components):
            items = c.df.index[c.df.bus.map(bus_map)]

            if len(items) == 0 or c.pnl.p.empty:
                continue

            s = (
                c.pnl.p[items]
                .max()
                .multiply(c.df.loc[items, "sign"])
                .groupby(c.df.loc[items, "carrier"])
                .sum()
            )

            # Index tuple(s) indicating the newly to-be-added row(s)
            raw_index = tuple([[i], [c.list_name], list(s.index)])
            supply = _add_indexed_rows(supply, raw_index)

            supply.loc[idx[raw_index], label] = s.values

        for c in n.iterate_components(n.branch_components):
            for end in ["0", "1"]:
                items = c.df.index[c.df["bus" + end].map(bus_map)]

                if len(items) == 0 or c.pnl["p" + end].empty:
                    continue

                # lots of sign compensation for direction and to do maximums
                s = (-1) ** (1 - int(end)) * (
                    (-1) ** int(end) * c.pnl["p" + end][items]
                ).max().groupby(c.df.loc[items, "carrier"]).sum()

                supply = supply.reindex(
                    supply.index.union(
                        pd.MultiIndex.from_product([[i], [c.list_name], s.index])
                    )
                )
                supply.loc[idx[i, c.list_name, list(s.index)], label] = s.values

    return supply


def calculate_supply_energy(n, label, supply_energy):
    """
    Calculate the total dispatch of each component at the buses where the loads
    are attached.
    """

    load_types = n.loads.carrier.value_counts().index

    for i in load_types:
        buses_tot = n.loads.bus[n.loads.carrier == i].values

        bus_map = pd.Series(False, index=n.buses.index)

        bus_map.loc[buses_tot] = True

        for c in n.iterate_components(n.one_port_components):
            items_c = c.df.index[c.df.bus.map(bus_map)]

            if len(items_c) == 0 or c.pnl.p.empty:
                continue

            weights = (
                n.snapshot_weightings.stores
                if c.name in {"StorageUnit", "Store"}
                else n.snapshot_weightings.generators
            )

            s = (
                c.pnl.p[items_c]
                .multiply(weights, axis=0)
                .sum()
                .multiply(c.df.loc[items_c, "sign"])
                .groupby(c.df.loc[items_c, "carrier"])
                .sum()
            )

            # Index tuple(s) indicating the newly to-be-added row(s)
            raw_index = tuple([[i], [c.list_name], list(s.index)])
            supply_energy = _add_indexed_rows(supply_energy, raw_index)

            supply_energy.loc[idx[raw_index], label] = s.values

        for c in n.iterate_components(n.branch_components):
            for end in ["0", "1"]:
                items_cend = c.df.index[c.df["bus" + end].map(bus_map)]

                if len(items_cend) == 0 or c.pnl["p" + end].empty:
                    continue

                s = (-1) * c.pnl["p" + end][items_cend].multiply(
                    n.snapshot_weightings.generators, axis=0
                ).sum().groupby(c.df.loc[items_cend, "carrier"]).sum()

                supply_energy = supply_energy.reindex(
                    supply_energy.index.union(
                        pd.MultiIndex.from_product([[i], [c.list_name], s.index])
                    )
                )
                supply_energy.loc[idx[i, c.list_name, list(s.index)], label] = s.values

    return supply_energy


def calculate_metrics(n, label, metrics):
    metrics = metrics.reindex(
        metrics.index.union(
            pd.Index(
                [
                    "line_volume",
                    "line_volume_limit",
                    "line_volume_AC",
                    "line_volume_DC",
                    "line_volume_shadow",
                    "co2_shadow",
                ]
            )
        )
    )

    metrics.at["line_volume_DC", label] = (n.links.length * n.links.p_nom_opt)[
        n.links.carrier == "DC"
    ].sum()
    metrics.at["line_volume_AC", label] = (n.lines.length * n.lines.s_nom_opt).sum()
    metrics.at["line_volume", label] = metrics.loc[
        ["line_volume_AC", "line_volume_DC"], label
    ].sum()

    if hasattr(n, "line_volume_limit"):
        metrics.at["line_volume_limit", label] = n.line_volume_limit

    if hasattr(n, "line_volume_limit_dual"):
        metrics.at["line_volume_shadow", label] = n.line_volume_limit_dual

    if "CO2Limit" in n.global_constraints.index:
        metrics.at["co2_shadow", label] = n.global_constraints.at["CO2Limit", "mu"]

    return metrics


def calculate_prices(n, label, prices):
    bus_type = pd.Series(n.buses.index.str[3:], n.buses.index).replace(
        "", "electricity"
    )

    prices = prices.reindex(prices.index.union(bus_type.value_counts().index))

    logger.warning("Prices are time-averaged, not load-weighted")
    weights = n.snapshot_weightings.generators
    time_weighted_prices = (
        n.buses_t.marginal_price.multiply(weights, axis=0).sum() / weights.sum()
    )
    prices[label] = time_weighted_prices.groupby(bus_type).mean()

    return prices


def calculate_weighted_prices(n, label, weighted_prices):
    logger.warning("Weighted prices don't include storage units as loads")

    weighted_prices = weighted_prices.reindex(
        pd.Index(
            [
                "electricity",
                "heat",
                "space heat",
                "urban heat",
                "space urban heat",
                "gas",
                "H2",
            ]
        )
    )

    link_loads = {
        "electricity": [
            "heat pump",
            "resistive heater",
            "battery charger",
            "H2 Electrolysis",
        ],
        "heat": ["water tanks charger"],
        "urban heat": ["water tanks charger"],
        "space heat": [],
        "space urban heat": [],
        "gas": ["OCGT", "gas boiler", "CHP electric", "CHP heat"],
        "H2": ["Sabatier", "H2 Fuel Cell"],
    }

    for carrier in link_loads:
        if carrier == "electricity":
            suffix = ""
        elif carrier[:5] == "space":
            suffix = carrier[5:]
        else:
            suffix = " " + carrier

        buses = n.buses.index[n.buses.index.str[2:] == suffix]

        if buses.empty:
            continue

        load = pd.DataFrame(0.0, index=n.snapshots, columns=buses)
        loads_i = n.loads.index[n.loads.bus.isin(buses)]

        if not loads_i.empty:
            loads_by_bus = (
                n.loads_t.p_set[loads_i].T.groupby(n.loads.loc[loads_i, "bus"]).sum().T
            )
            load += loads_by_bus.reindex(columns=buses, fill_value=0.0)

        if not n.links.empty:
            for tech in link_loads[carrier]:
                names = n.links.index[
                    n.links.index.to_series().str[-len(tech) :] == tech
                ]

                if names.empty:
                    continue

                load += (
                    n.links_t.p0[names].T.groupby(n.links.loc[names, "bus0"]).sum().T
                )

        # Add H2 Store charging as load
        if carrier == "H2":
            stores_i = n.stores.index[n.stores.bus.isin(buses)]

            if not stores_i.empty:
                stores = (
                    n.stores_t.p[stores_i]
                    .T.groupby(n.stores.loc[stores_i, "bus"])
                    .sum()
                    .T.reindex(columns=buses, fill_value=0.0)
                )
                stores = stores.clip(upper=0.0)
                load += -stores

        weights = n.snapshot_weightings.generators
        weighted_load = load.multiply(weights, axis=0)
        total_load = weighted_load.sum().sum()

        if total_load == 0:
            continue

        weighted_prices.loc[carrier, label] = (
            load * n.buses_t.marginal_price[buses]
        ).multiply(weights, axis=0).sum().sum() / total_load

        if carrier[:5] == "space":
            print(load * n.buses_t.marginal_price[buses])

    return weighted_prices


# Carbon flows have mass units, not energy units.
carbon_carriers = {"co2", "co2 stored", "process emissions"}


def calculate_sector_capacities(n, label, dfs):
    """Report nominal capacities and capacity-weighted utilisation by location.

    For stores, utilisation is mean stored energy divided by energy capacity.
    For other components, it is mean absolute dispatch divided by capacity.
    """
    for c in n.iterate_components(
        n.branch_components | n.controllable_one_port_components ^ {"Load"}
    ):
        capacity = c.df[opt_name.get(c.name, "p") + "_nom_opt"]
        operation = (
            c.pnl.e
            if c.name == "Store"
            else c.pnl.p0 if c.name in n.branch_components else c.pnl.p
        )
        weights = (
            n.snapshot_weightings.stores
            if c.name in {"Store", "StorageUnit"}
            else n.snapshot_weightings.generators
        )
        mean_operation = operation.abs().multiply(weights, axis=0).sum() / weights.sum()

        for suffix, groupers in [
            ("", c.df.carrier),
            ("nodal_", [_component_location(n, c), c.df.carrier]),
        ]:
            grouped_capacity = capacity.groupby(groupers).sum()
            grouped_operation = mean_operation.groupby(groupers).sum()
            utilisation = grouped_operation / grouped_capacity.replace(0.0, np.nan)
            for key, values in [
                (suffix + "capacities", grouped_capacity),
                (suffix + "cfs", utilisation),
            ]:
                dfs[key] = _store_summary(dfs[key], label, values, c.list_name)


def calculate_sector_flows(n, label, dfs):
    """Collect signed injections at all connected ports, grouped by bus carrier.

    Use a common snapshot weighting for the bus balances. Carbon flows remain
    in the carrier-specific balances but are excluded from the energy totals.
    Weighted prices use gross withdrawals; market values use positive AC
    injections from generators and links. Unavailable dual prices remain NaN.
    """
    load = pd.Series(dtype=float)
    expenditure = pd.Series(dtype=float)
    weights = n.snapshot_weightings.generators
    bus_prices = n.buses_t.marginal_price.reindex(columns=n.buses.index)
    market_revenue = pd.Series(dtype=float)
    market_energy = pd.Series(dtype=float)

    for c in n.iterate_components(n.one_port_components | n.branch_components):
        if c.name in n.one_port_components:
            ports = [("bus", c.pnl.p.multiply(c.df.sign))]
        else:
            ports = (
                (column, -c.pnl["p" + column[3:]])
                for column in c.df.columns
                if column.startswith("bus") and column[3:].isdigit()
            )
        component_energy = pd.Series(0.0, index=c.df.carrier.unique())

        for port, dispatch in ports:
            buses = c.df[port]
            items = dispatch.columns.intersection(
                buses.index[buses.isin(n.buses.index)]
            )
            dispatch = dispatch[items]
            buses = buses[items]
            if dispatch.empty:
                continue
            carriers = c.df.loc[items, "carrier"]
            bus_carriers = buses.map(n.buses.carrier)
            energy = dispatch.multiply(weights, axis=0).sum()

            # Peak magnitude retains the sign of the largest absolute injection.
            peak = dispatch.max()
            minimum = dispatch.min()
            peak = peak.where(peak.abs() >= minimum.abs(), minimum)
            for key, values in [("supply", peak), ("supply_energy", energy)]:
                # Keep branch ports distinct, including those beyond bus1.
                port_carriers = (
                    carriers + " (port " + port[3:] + ")"
                    if c.name in n.branch_components
                    else carriers
                )
                grouped = values.groupby([bus_carriers, port_carriers]).sum()
                grouped.index = pd.MultiIndex.from_tuples(
                    [
                        (bus_carrier, c.list_name, carrier)
                        for bus_carrier, carrier in grouped.index
                    ]
                )
                dfs[key] = _store_summary(dfs[key], label, grouped)

            energy_items = ~bus_carriers.isin(carbon_carriers)
            component_energy = component_energy.add(
                energy[energy_items].groupby(carriers[energy_items]).sum(),
                fill_value=0.0,
            )

            # Weight bus prices by gross withdrawals, including conversion inputs.
            withdrawal = -dispatch.clip(upper=0.0).multiply(weights, axis=0)
            prices = bus_prices[buses].set_axis(items, axis=1)
            withdrawal = withdrawal.where(prices.notna())
            load = load.add(
                withdrawal.sum(min_count=1).groupby(bus_carriers).sum(min_count=1),
                fill_value=0.0,
            )
            expenditure = expenditure.add(
                (withdrawal * prices)
                .sum(min_count=1)
                .groupby(bus_carriers)
                .sum(min_count=1),
                fill_value=0.0,
            )

            # Market values refer to positive injections at electricity buses.
            if c.name in {"Generator", "Link"}:
                ac = bus_carriers.index[bus_carriers == "AC"]
                injection = dispatch[ac].clip(lower=0.0).multiply(weights, axis=0)
                injection = injection.where(prices[ac].notna())
                market_revenue = market_revenue.add(
                    (injection * prices[ac])
                    .sum(min_count=1)
                    .groupby(carriers[ac])
                    .sum(min_count=1),
                    fill_value=0.0,
                )
                market_energy = market_energy.add(
                    injection.sum(min_count=1).groupby(carriers[ac]).sum(min_count=1),
                    fill_value=0.0,
                )

        dfs["energy"] = _store_summary(
            dfs["energy"], label, component_energy, c.list_name
        )

    prices = bus_prices
    average_prices = prices.multiply(weights, axis=0).sum(min_count=1) / (
        prices.notna().multiply(weights, axis=0).sum().replace(0.0, np.nan)
    )
    dfs["prices"] = _store_summary(
        dfs["prices"], label, average_prices.groupby(n.buses.carrier).mean()
    )
    dfs["weighted_prices"] = _store_summary(
        dfs["weighted_prices"], label, expenditure / load.replace(0.0, np.nan)
    )
    dfs["market_values"] = _store_summary(
        dfs["market_values"], label, market_revenue / market_energy.replace(0.0, np.nan)
    )

    ac_prices = prices.loc[:, n.buses.carrier == "AC"]
    mean = ac_prices.mean(axis=1).dot(weights) / weights.sum()
    statistics = pd.Series(
        {
            "zero_hours": ac_prices.lt(0.1)
            .where(ac_prices.notna())
            .mean(axis=1)
            .dot(weights)
            / weights.sum(),
            "mean": mean,
            "standard_deviation": np.sqrt(
                ((ac_prices - mean) ** 2).mean(axis=1).dot(weights) / weights.sum()
            ),
        }
    )
    dfs["price_statistics"] = _store_summary(dfs["price_statistics"], label, statistics)


def make_sector_summaries(networks, dimensions, output_names):
    """Summarise solved sector networks using their stored costs and dispatch."""
    columns = pd.MultiIndex.from_tuples(
        list(product(*dimensions.values())), names=list(dimensions)
    )
    dfs = {key: pd.DataFrame(columns=columns, dtype=float) for key in output_names}

    for label, filename in zip(columns, networks, strict=True):
        n = pypsa.Network(filename)
        dfs["nodal_costs"] = calculate_costs(n, label, dfs["nodal_costs"], nodal=True)
        dfs["curtailment"] = calculate_curtailment(
            n, label, dfs["curtailment"], sector=True
        )
        dfs["metrics"] = calculate_metrics(n, label, dfs["metrics"])
        calculate_sector_capacities(n, label, dfs)
        calculate_sector_flows(n, label, dfs)

    dfs["costs"] = dfs["nodal_costs"].groupby(level=[0, 1, 3]).sum(min_count=1)
    return dfs


outputs = [
    "costs",
    "curtailment",
    "energy",
    "capacity",
    "supply",
    "supply_energy",
    "prices",
    "weighted_prices",
    "metrics",
]


def make_summaries(networks_dict, costs_files, country="all"):
    columns = pd.MultiIndex.from_tuples(
        networks_dict.keys(),
        names=["simpl", "clusters", "ll", "opts", "planning_horizons"],
    )

    dfs = {}

    for output in outputs:
        dfs[output] = pd.DataFrame(columns=columns, dtype=float)

    for label, filename in networks_dict.items():
        print(label, filename)
        if not os.path.exists(filename):
            print("does not exist!!")
            continue

        try:
            n = pypsa.Network(filename)
        except OSError:
            logger.warning("Skipping {filename}".format(filename=filename))
            continue

        if country != "all":
            n = n[n.buses.country == country]

        planning_horizon = label[-1]
        costs = pd.read_csv(costs_files[planning_horizon], index_col=0)
        update_transmission_costs(n, costs, simple_hvdc_costs=False)

        assign_carriers(n)

        for output in outputs:
            dfs[output] = globals()["calculate_" + output](n, label, dfs[output])

    return dfs


def to_csv(dfs, dir):
    os.makedirs(dir, exist_ok=True)
    for key, df in dfs.items():
        df.to_csv(os.path.join(dir, f"{key}.csv"))


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "make_summary",
            simpl="",
            clusters="4",
            ll="copt",
            opts="Co2L-4H",
            country="all",
        )
        network_dir = ".."
    else:
        network_dir = "."

    if snakemake.rule == "make_sector_summary":
        configure_logging(snakemake)
        dfs = make_sector_summaries(
            snakemake.input.networks,
            snakemake.params.scenario_config,
            snakemake.output.keys(),
        )
        for key, df in dfs.items():
            df.to_csv(snakemake.output[key])
    else:
        scenario_name = snakemake.config.get("run", {}).get("name", "")
        if scenario_name:
            network_dir = os.path.join(
                network_dir, "results", scenario_name, "networks"
            )
        else:
            network_dir = os.path.join(network_dir, "results", "networks")

        configure_logging(snakemake)

        def expand_from_wildcard(key):
            w = getattr(snakemake.wildcards, key)
            return snakemake.params.scenario[key] if w == "all" else [w]

        if snakemake.wildcards.ll.endswith("all"):
            ll = snakemake.params.ll
            if len(snakemake.wildcards.ll) == 4:
                ll = [l for l in ll if l[0] == snakemake.wildcards.ll[0]]
        else:
            ll = [snakemake.wildcards.ll]

        planning_horizons = snakemake.params.scenario["planning_horizons"]

        networks_dict = {
            (simpl, clusters, l, opts, ph): os.path.join(
                network_dir, f"elec_s{simpl}_" f"{clusters}_ec_l{l}_{opts}_{ph}.nc"
            )
            for simpl in expand_from_wildcard("simpl")
            for clusters in expand_from_wildcard("clusters")
            for l in ll
            for opts in expand_from_wildcard("opts")
            for ph in planning_horizons
        }

        costs_files = dict(zip(planning_horizons, snakemake.input.tech_costs))

        dfs = make_summaries(
            networks_dict,
            costs_files,
            country=snakemake.wildcards.country,
        )

        to_csv(dfs, snakemake.output.summary)
