# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-
"""
Solves linear optimal power flow for a network iteratively while updating
reactances.

Relevant Settings
-----------------

.. code:: yaml

    solving:
        tmpdir:
        options:
            formulation:
            clip_p_max_pu:
            load_shedding:
            noisy_costs:
            nhours:
            min_iterations:
            max_iterations:
            skip_iterations:
            track_iterations:
        solver:
            name:

.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`electricity_cf`, :ref:`solving_cf`, :ref:`plotting_cf`

Inputs
------

- ``networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc``: confer :ref:`prepare`

Outputs
-------

- ``results/networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc``: Solved PyPSA network including optimisation results

    .. image:: /img/results.png
        :width: 40 %

Description
-----------

Total annual system costs are minimised with PyPSA. The full formulation of the
linear optimal power flow (plus investment planning)
is provided in the
`documentation of PyPSA <https://pypsa.readthedocs.io/en/latest/optimal_power_flow.html#linear-optimal-power-flow>`_.
The optimization is based on the :func:`network.optimize` function.
Additionally, some extra constraints specified in :mod:`prepare_network` and :mod:`solve_network` are added.

Solving the network in multiple iterations is motivated through the dependence of transmission line capacities and impedances on values of corresponding flows.
As lines are expanded their electrical parameters change, which renders the optimisation bilinear even if the power flow
equations are linearized.
To retain the computational advantage of continuous linear programming, a sequential linear programming technique
is used, where in between iterations the line impedances are updated.
Details (and errors introduced through this heuristic) are discussed in the paper

- Fabian Neumann and Tom Brown. `Heuristics for Transmission Expansion Planning in Low-Carbon Energy System Models <https://arxiv.org/abs/1907.10548>`_), *16th International Conference on the European Energy Market*, 2019. `arXiv:1907.10548 <https://arxiv.org/abs/1907.10548>`_.

.. warning::
    Capital costs of existing network components are not included in the objective function,
    since for the optimisation problem they are just a constant term (no influence on optimal result).

    Therefore, these capital costs are not included in ``network.objective``!

    If you want to calculate the full total annual system costs add these to the objective value.

.. tip::
    The rule :mod:`solve_all_networks` runs
    for all ``scenario`` s in the configuration file
    the rule :mod:`solve_network`.
"""

import logging
import re

import networkx as nx
import numpy as np
import pandas as pd
import pypsa
import xarray as xr
from _helpers import (
    PYPSA_V1,
    configure_logging,
    create_logger,
    read_csv_nafix,
)
from linopy import LinearExpression
from process_cost_data import get_yearly_currency_exchange_rate
from pypsa.descriptors import get_switchable_as_dense as get_as_dense

logger = create_logger(__name__)


if PYPSA_V1:
    pypsa.optimization.optimize.logger.setLevel(logging.WARNING)
else:
    pypsa.pf.logger.setLevel(logging.WARNING)


def get_load_shedding_capacity(n, safety_margin=1.2):
    """
    Calculate required load shedding p_nom per bus based on the
    maximum positive aggregated load observed in any snapshot.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network.
    safety_margin : float, default 1.2
        Safety factor applied to the maximum positive load.

    Returns
    -------
    pd.Series
        Required load shedding capacity per bus.
    """
    loads = get_as_dense(n, "Load", "p_set")
    loads_by_bus = loads.T.groupby(n.loads.bus).sum().T
    max_load = loads_by_bus.max(axis=0).clip(lower=0.0)

    return max_load.reindex(n.buses.index, fill_value=0.0) * safety_margin


def prepare_network(n, solve_opts, config):
    if "clip_p_max_pu" in solve_opts:
        for df in (
            n.generators_t.p_max_pu,
            n.generators_t.p_min_pu,
            n.storage_units_t.inflow,
        ):
            df.where(df > solve_opts["clip_p_max_pu"], other=0.0, inplace=True)

    if "lv_limit" in n.global_constraints.index:
        n.line_volume_limit = n.global_constraints.at["lv_limit", "constant"]
        n.line_volume_limit_dual = n.global_constraints.at["lv_limit", "mu"]

    if solve_opts.get("load_shedding"):
        costs_config = config["costs"]
        output_currency = costs_config["output_currency"]
        exchange_rate = 1.0
        if output_currency != "EUR":
            exchange_rate = get_yearly_currency_exchange_rate(
                "EUR",
                output_currency,
                future_exchange_rate_strategy=costs_config.get(
                    "future_exchange_rate_strategy", "reference"
                ),
                custom_future_exchange_rate=costs_config.get(
                    "custom_future_exchange_rate"
                ),
            )
        # Convert EUR/kWh to model currency/MWh.
        shedding_cost = solve_opts["load_shedding"] * 1000 * exchange_rate
        required_p_nom = get_load_shedding_capacity(n, safety_margin=1.2)
        n.add("Carrier", "load shedding", color="#dd2e23", nice_name="Load shedding")
        n.add(
            "Generator",
            n.buses.index,
            " load shedding",
            bus=n.buses.index,
            carrier="load shedding",
            sign=1,
            marginal_cost=shedding_cost,
            p_nom=required_p_nom.reindex(n.buses.index, fill_value=0.5e6),
        )

    if solve_opts.get("noisy_costs"):
        for t in n.iterate_components():
            if "marginal_cost" in t.df:
                np.random.seed(174)
                t.df["marginal_cost"] += 1e-2 + 2e-3 * (
                    np.random.random(len(t.df)) - 0.5
                )

        for t in n.iterate_components(["Line", "Link"]):
            np.random.seed(123)
            t.df["capital_cost"] += (
                1e-1 + 2e-2 * (np.random.random(len(t.df)) - 0.5)
            ) * t.df["length"]

    if solve_opts.get("nhours"):
        nhours = solve_opts["nhours"]
        n.set_snapshots(n.snapshots[:nhours])
        n.snapshot_weightings = pd.DataFrame(
            8760.0 / nhours, index=n.snapshots, columns=n.snapshot_weightings.columns
        )

    if config["foresight"] == "myopic":
        add_land_use_constraint(n)

    return n


def add_CCL_constraints(n, config):
    """
    Add CCL (country & carrier limit) constraint to the network.

    Add minimum and maximum levels of generator nominal capacity per carrier
    for individual countries. Opts and path for agg_p_nom_minmax.csv must be defined
    in config.yaml. Default file is available at data/agg_p_nom_minmax.csv.
    Parameter include_existing in config.yaml decides whether existing capacities
    are considered in the CCL constraints. Default is false.

    Parameters
    ----------
    n : pypsa.Network
    config : dict

    Example
    -------
    scenario:
        opts: [CCL-Co2L-24H]
    electricity:
        agg_p_nom_limits:
            file: data/agg_p_nom_minmax.csv
            include_existing: false
    """
    agg_p_nom_limits = config["electricity"].get("agg_p_nom_limits")

    try:
        agg_p_nom_minmax = read_csv_nafix(
            snakemake.input.agg_p_nom_minmax, index_col=list(range(2)), header=[0, 1]
        )[snakemake.wildcards.planning_horizons]
    except IOError:
        logger.exception(
            "Need to specify the path to a .csv file containing "
            "aggregate capacity limits per country in "
            "config['electricity']['agg_p_nom_limit']."
        )
    logger.info(
        "Adding per carrier generation capacity constraints for " "individual countries"
    )

    capacity_variable = n.model["Generator-p_nom"]
    generator_dim = capacity_variable.dims[-1]
    extendable_i = capacity_variable.indexes[generator_dim]

    # Get carriers to which CCL constraints apply from generators represented
    # by the nominal-capacity variable.
    gens = n.generators.loc[extendable_i]
    ccl_carriers = agg_p_nom_minmax.index.get_level_values(1).unique()
    ccl_carriers = ccl_carriers[ccl_carriers.isin(gens.carrier.unique())]

    # If no CCL carriers found, return early
    if not ccl_carriers.any():
        logger.info(
            "No CCL carriers found that are extendable. Skipping CCL constraints."
        )
        return

    gens = gens[gens.carrier.isin(ccl_carriers)]
    capacity_variable = capacity_variable.loc[gens.index]

    if not PYPSA_V1:
        gens = gens.rename_axis(index="Generator-ext")

    # Prepare country and carrier grouper
    grouper = pd.concat(
        [gens.bus.map(n.buses.country).rename("country"), gens.carrier], axis=1
    )

    # Prepare LHS
    lhs = capacity_variable.groupby(grouper).sum()

    # Obtain minimum and maximum constraint limits
    min_values = agg_p_nom_minmax["min"]
    max_values = agg_p_nom_minmax["max"]

    # Adjust limits for active fixed capacity if requested.
    if agg_p_nom_limits.get("include_existing", False):
        dispatch_variable = n.model["Generator-p"]
        dispatch_dim = dispatch_variable.dims[-1]
        active_i = dispatch_variable.indexes[dispatch_dim]

        fixed_i = active_i.difference(extendable_i)
        fixed = n.generators.loc[fixed_i]
        fixed = fixed[fixed.carrier.isin(ccl_carriers)]

        fixed_grouper = pd.concat(
            [
                fixed.bus.map(n.buses.country).rename("country"),
                fixed.carrier,
            ],
            axis=1,
        )
        existing_capacities = fixed.p_nom.groupby(
            [fixed_grouper["country"], fixed_grouper["carrier"]]
        ).sum()

        existing_capacities = existing_capacities.reindex(
            agg_p_nom_minmax.index, fill_value=0
        )
        min_values = (min_values - existing_capacities).clip(lower=0)
        max_values = (max_values - existing_capacities).clip(lower=0)

        logger.info("Considered existing fixed capacities in CCL constraints.")

    # Convert limits to xarray for masking
    min_values = xr.DataArray(min_values.dropna()).rename(dim_0="group")
    max_values = xr.DataArray(max_values.dropna()).rename(dim_0="group")

    # Valid constraints
    valid_min_index = min_values.indexes["group"].intersection(lhs.indexes["group"])
    valid_max_index = max_values.indexes["group"].intersection(lhs.indexes["group"])

    if not valid_min_index.empty:
        n.model.add_constraints(
            lhs.sel(group=valid_min_index) >= min_values.loc[valid_min_index],
            name="agg_p_nom_min",
        )

    if not valid_max_index.empty:
        n.model.add_constraints(
            lhs.sel(group=valid_max_index) <= max_values.loc[valid_max_index],
            name="agg_p_nom_max",
        )


def add_EQ_constraints(n, o, scaling=1e-1):
    """
    Add equity constraints to the network.

    Currently this is only implemented for the electricity sector only.

    Opts must be specified in the config.yaml.

    Parameters
    ----------
    n : pypsa.Network
    o : str

    Example
    -------
    scenario:
        opts: [Co2L-EQ0.7-24h]

    Require each country or node to on average produce a minimal share
    of its total electricity consumption itself. Example: EQ0.7c demands each country
    to produce on average at least 70% of its consumption; EQ0.7 demands
    each node to produce on average at least 70% of its consumption.
    """
    float_regex = r"[0-9]*\.?[0-9]+"
    level = float(re.findall(float_regex, o)[0])
    if o[-1] == "c":
        ggrouper = n.generators.bus.map(n.buses.country)
        lgrouper = n.loads.bus.map(n.buses.country)
        sgrouper = n.storage_units.bus.map(n.buses.country)
    else:
        ggrouper = n.generators.bus
        lgrouper = n.loads.bus
        sgrouper = n.storage_units.bus
    load = (
        n.snapshot_weightings.generators @ n.loads_t.p_set.T.groupby(lgrouper).sum().T
    )
    inflow = (
        n.snapshot_weightings.stores
        @ n.storage_units_t.inflow.T.groupby(sgrouper).sum().T
    )
    inflow = inflow.reindex(load.index).fillna(0.0)
    rhs = scaling * (level * load - inflow)
    dispatch_variable = n.model["Generator-p"]
    lhs_gen = (
        (dispatch_variable * (n.snapshot_weightings.generators * scaling))
        .groupby(ggrouper.to_xarray())
        .sum()
        .sum("snapshot")
    )
    # the current formulation implies that the available hydro power is (inflow - spillage)
    # it implies efficiency_dispatch is 1 which is not quite general
    # see https://github.com/pypsa-meets-earth/pypsa-earth/issues/1245 for possible improvements
    if not n.storage_units_t.inflow.empty:
        spillage_variable = n.model["StorageUnit-spill"]
        lhs_spill = (
            (spillage_variable * (-n.snapshot_weightings.stores * scaling))
            .groupby(sgrouper.to_xarray())
            .sum()
            .sum("snapshot")
        )
        lhs = lhs_gen + lhs_spill
    else:
        lhs = lhs_gen
    n.model.add_constraints(lhs >= rhs, name="equity_min")


def add_BAU_constraints(n, config):
    """
    Add a per-carrier minimal overall capacity.

    BAU_mincapacities and opts must be adjusted in the config.yaml.

    Parameters
    ----------
    n : pypsa.Network
    config : dict

    Example
    -------
    scenario:
        opts: [Co2L-BAU-24h]
    electricity:
        BAU_mincapacities:
            solar: 0
            onwind: 0
            OCGT: 100000
            offwind-ac: 0
            offwind-dc: 0
    Which sets minimum expansion across all nodes e.g. in Europe to 100GW.
    OCGT bus 1 + OCGT bus 2 + ... > 100000
    """
    mincaps = pd.Series(config["electricity"]["BAU_mincapacities"])
    generators = n.components.generators
    ext_i = generators.extendables.difference(generators.inactive_assets)
    if ext_i.empty:
        return
    p_nom = n.model["Generator-p_nom"]
    ext_carrier = n.generators.loc[ext_i, "carrier"]
    ext_carrier_i = xr.DataArray(ext_carrier)
    lhs = p_nom.groupby(ext_carrier_i).sum()
    rhs = mincaps[lhs.indexes["carrier"]].rename_axis("carrier")
    n.model.add_constraints(lhs >= rhs, name="bau_mincaps")


def add_SAFE_constraints(n, config):
    """
    Add a capacity reserve margin of a certain fraction above the peak demand.
    Renewable generators and storage do not contribute. Ignores network.

    Parameters
    ----------
        n : pypsa.Network
        config : dict

    Example
    -------
    config.yaml requires to specify opts:

    scenario:
        opts: [Co2L-SAFE-24h]
    electricity:
        SAFE_reservemargin: 0.1
    Which sets a reserve margin of 10% above the peak demand.
    """
    peakdemand = n.loads_t.p_set.sum(axis=1).max()
    margin = 1.0 + config["electricity"]["SAFE_reservemargin"]
    reserve_margin = peakdemand * margin
    conventional_carriers = config["electricity"]["conventional_carriers"]

    generators = n.components.generators
    p_nom_i = generators.extendables.difference(generators.inactive_assets)
    if p_nom_i.empty:
        return
    p_nom = n.model["Generator-p_nom"]
    ext_gens = n.generators.loc[p_nom_i]
    ext_gens_i = ext_gens.index[ext_gens["carrier"].isin(conventional_carriers)]
    lhs = p_nom.loc[ext_gens_i].sum()

    dispatch_i = generators.active_assets
    fixed_gens = n.generators.loc[dispatch_i]
    fixed_conv_i = fixed_gens.index[
        ~fixed_gens["p_nom_extendable"]
        & fixed_gens["carrier"].isin(conventional_carriers)
    ]
    exist_conv_caps = n.generators.loc[fixed_conv_i, "p_nom"].sum()

    rhs = reserve_margin - exist_conv_caps
    n.model.add_constraints(lhs >= rhs, name="safe_mintotalcap")


def add_operational_reserve_margin_constraint(n, sns, config):
    """
    Build reserve margin constraints based on the formulation
    as suggested in GenX
    https://energy.mit.edu/wp-content/uploads/2017/10/Enhanced-Decision-Support-for-a-Changing-Electricity-Landscape.pdf
    It implies that the reserve margin also accounts for optimal
    dispatch of distributed energy resources (DERs) and demand response
    which is a novel feature of GenX.
    """
    reserve_config = config["electricity"]["operational_reserve"]
    EPSILON_LOAD = reserve_config["epsilon_load"]
    EPSILON_VRES = reserve_config["epsilon_vres"]
    CONTINGENCY = reserve_config["contingency"]

    gen_i = n.components.generators.active_assets

    # Reserve variables
    n.model.add_variables(0, np.inf, coords=[sns, gen_i], name="Generator-r")
    reserve = n.model["Generator-r"]
    lhs = reserve.sum("name")

    # Share of extendable renewable capacities
    generators = n.generators.loc[gen_i]
    ext_i = generators.index[generators["p_nom_extendable"]]
    vres_i = n.generators_t.p_max_pu.columns.intersection(gen_i)

    if not ext_i.empty and not vres_i.empty:
        vres_ext_i = vres_i.intersection(ext_i)
        if not vres_ext_i.empty:
            capacity_factor = n.generators_t.p_max_pu[vres_ext_i]
            p_nom_vres = n.model["Generator-p_nom"].loc[vres_ext_i]

            lhs += (p_nom_vres * (-EPSILON_VRES * xr.DataArray(capacity_factor))).sum(
                "name"
            )

    # Total demand per snapshot
    demand = get_as_dense(n, "Load", "p_set").sum(axis=1)

    # VRES potential of non-extendable generators
    fixed_vres_i = vres_i.difference(ext_i)
    capacity_factor = n.generators_t.p_max_pu[fixed_vres_i]
    renewable_capacity = n.generators.loc[fixed_vres_i, "p_nom"]
    potential = (capacity_factor * renewable_capacity).sum(axis=1)

    rhs = EPSILON_LOAD * demand + EPSILON_VRES * potential + CONTINGENCY

    n.model.add_constraints(lhs >= rhs, name="reserve_margin")


def update_capacity_constraint(n):
    dispatch = n.model["Generator-p"]
    reserve = n.model["Generator-r"]
    gen_i = n.components.generators.active_assets

    generators = n.generators.loc[gen_i]
    ext_i = generators.index[generators["p_nom_extendable"]]
    fix_i = generators.index[~generators["p_nom_extendable"]]

    capacity_fixed = n.generators.loc[fix_i, "p_nom"]
    p_max_pu = get_as_dense(n, "Generator", "p_max_pu")

    lhs = dispatch + reserve

    if not ext_i.empty:
        capacity_variable = n.model["Generator-p_nom"].loc[ext_i]

        lhs -= capacity_variable * xr.DataArray(p_max_pu[ext_i])

    rhs = (p_max_pu[fix_i] * capacity_fixed).reindex(columns=gen_i, fill_value=0)

    n.model.add_constraints(lhs <= rhs, name="gen_updated_capacity_constraint")


def add_operational_reserve_margin(n, sns, config):
    """
    Parameters
    ----------
        n : pypsa.Network
        sns: pd.DatetimeIndex
        config : dict

    Example:
    --------
    config.yaml requires to specify operational_reserve:
    operational_reserve: # like https://genxproject.github.io/GenX/dev/core/#Reserves
        activate: true
        epsilon_load: 0.02 # percentage of load at each snapshot
        epsilon_vres: 0.02 # percentage of VRES at each snapshot
        contingency: 400000 # MW
    """

    add_operational_reserve_margin_constraint(n, sns, config)

    update_capacity_constraint(n)


def add_battery_constraints(n):
    """
    Add constraint ensuring that charger = discharger, i.e.
    1 * charger_size - efficiency * discharger_size = 0
    """
    links = n.components.links
    ext_i = links.extendables.difference(links.inactive_assets)
    if ext_i.empty:
        return

    dischargers_ext = ext_i[ext_i.str.contains("battery discharger")]
    chargers_ext = ext_i[ext_i.str.contains("battery charger")]

    if len(chargers_ext) != len(dischargers_ext):
        raise ValueError("Mismatch between active battery chargers and dischargers.")

    if chargers_ext.empty:
        return

    links_p_nom = n.model["Link-p_nom"]
    eff = n.links.loc[dischargers_ext, "efficiency"].values
    lhs = links_p_nom.loc[chargers_ext] - links_p_nom.loc[dischargers_ext] * eff

    n.model.add_constraints(lhs == 0, name="Link-charger_ratio")


def add_RES_constraints(n, res_share, config):
    """
    The constraint ensures that a predefined share of power is generated
    by renewable sources.

    Parameters
    ----------
        n : pypsa.Network
        res_share: float
        config : dict
    """

    logger.warning(
        "The add_RES_constraints() is still work in progress. "
        "Unexpected results might be incurred, particularly if "
        "temporal clustering is applied or if an unexpected change of technologies "
        "is subject to future improvements."
    )

    renew_techs = config["electricity"]["renewable_carriers"]

    storage_carriers = n.stores.carrier[
        n.stores.carrier.isin(config["storage_techs"])
    ].unique()

    charger_carriers = [
        f"{carrier} {suffix}"
        for carrier in storage_carriers
        for suffix in ("charger", "electrolysis")
    ]
    discharger_carriers = [
        f"{carrier} {suffix}"
        for carrier in storage_carriers
        for suffix in ("discharger", "fuel cell")
    ]

    lgrouper = n.loads.bus.map(n.buses.country).rename("country")

    load_profiles = n.get_switchable_as_dense("Load", "p_set")
    load = n.snapshot_weightings.generators @ load_profiles.T.groupby(lgrouper).sum().T

    rhs = res_share * load

    dispatch = n.model["Generator-p"]
    generator_dim = dispatch.dims[-1]
    model_generators = dispatch.indexes[generator_dim]

    gens_i = n.generators.index[n.generators.carrier.isin(renew_techs)].intersection(
        model_generators
    )

    ggrouper = n.generators.loc[gens_i, "bus"].map(n.buses.country).rename("country")

    lhs = (
        (dispatch.loc[:, gens_i] * n.snapshot_weightings.generators)
        .groupby(ggrouper.to_xarray())
        .sum()
        .sum("snapshot")
    )

    if "StorageUnit-p_dispatch" in n.model.variables:
        storage_dispatch = n.model["StorageUnit-p_dispatch"]
        storage_dim = storage_dispatch.dims[-1]
        model_storage_units = storage_dispatch.indexes[storage_dim]

        stores_i = n.storage_units.index[
            n.storage_units.carrier.isin(renew_techs)
        ].intersection(model_storage_units)

        if not stores_i.empty:
            storage_store = n.model["StorageUnit-p_store"]
            sgrouper = (
                n.storage_units.loc[stores_i, "bus"]
                .map(n.buses.country)
                .rename("country")
            )
            weights = n.snapshot_weightings.stores

            lhs_dispatch = (
                (storage_dispatch.loc[:, stores_i] * weights)
                .groupby(sgrouper.to_xarray())
                .sum()
                .sum("snapshot")
            )
            lhs_store = (
                (storage_store.loc[:, stores_i] * weights)
                .groupby(sgrouper.to_xarray())
                .sum()
                .sum("snapshot")
            )

            lhs = lhs + lhs_dispatch - lhs_store

    if "Link-p" in n.model.variables:
        link_dispatch = n.model["Link-p"]
        link_dim = link_dispatch.dims[-1]
        model_links = link_dispatch.indexes[link_dim]
        weights = n.snapshot_weightings.stores

        charger_i = n.links.index[n.links.carrier.isin(charger_carriers)].intersection(
            model_links
        )

        if not charger_i.empty:
            cgrouper = (
                n.links.loc[charger_i, "bus0"].map(n.buses.country).rename("country")
            )

            # Link-p is the electrical input at bus0 for charging links.
            lhs_charge = (
                (link_dispatch.loc[:, charger_i] * weights)
                .groupby(cgrouper.to_xarray())
                .sum()
                .sum("snapshot")
            )

            lhs = lhs - lhs_charge

        discharger_i = n.links.index[
            n.links.carrier.isin(discharger_carriers)
        ].intersection(model_links)

        if not discharger_i.empty:
            dgrouper = (
                n.links.loc[discharger_i, "bus1"].map(n.buses.country).rename("country")
            )
            efficiency = n.links.loc[discharger_i, "efficiency"]

            # Electrical output at bus1 is Link-p multiplied by efficiency.
            lhs_discharge = (
                (
                    link_dispatch.loc[:, discharger_i]
                    * weights.apply(lambda r: r * efficiency)
                )
                .groupby(dgrouper.to_xarray())
                .sum()
                .sum("snapshot")
            )

            lhs = lhs + lhs_discharge

    n.model.add_constraints(lhs >= rhs, name="res_share")


def add_land_use_constraint(n):
    if "m" in snakemake.wildcards.clusters:
        _add_land_use_constraint_m(n)
    else:
        _add_land_use_constraint(n)


def _add_land_use_constraint(n):
    # warning: this will miss existing offwind which is not classed AC-DC and has carrier 'offwind'

    current_horizon = int(snakemake.wildcards.planning_horizons)

    carriers = ["solar", "solar rooftop", "onwind", "offwind-ac", "offwind-dc"]
    current_i = n.generators.index[
        n.generators.carrier.isin(carriers)
        & (n.generators.build_year == current_horizon)
        & n.generators.p_nom_extendable
    ]

    for carrier in carriers:
        # Only capacities built before the current horizon consume land.
        previous = n.generators.loc[
            (n.generators.carrier == carrier)
            & (n.generators.build_year < current_horizon)
            & (n.generators.p_nom > 0)
        ]

        if previous.empty:
            continue

        existing = previous.groupby(previous.bus.map(n.buses.location))["p_nom"].sum()

        existing.index += f" {carrier}-{current_horizon}"

        target = existing.index.intersection(current_i)

        n.generators.loc[target, "p_nom_max"] -= existing.loc[target]

    n.generators.loc[current_i, "p_nom_max"] = n.generators.loc[
        current_i, "p_nom_max"
    ].clip(lower=0)

    current = n.generators.loc[current_i]
    violating = current.index[current.p_nom_min > current.p_nom_max]

    if not violating.empty:
        logger.warning(
            "Land-use potential is below mandatory capacity. "
            "Setting p_nom_max to p_nom_min for: %s",
            violating.tolist(),
        )
        n.generators.loc[violating, "p_nom_max"] = n.generators.loc[
            violating, "p_nom_min"
        ]


def _add_land_use_constraint_m(n):
    # if generators clustering is lower than network clustering, land_use accounting is at generators clusters

    planning_horizons = snakemake.config["scenario"]["planning_horizons"]
    grouping_years = snakemake.config["existing_capacities"]["grouping_years"]
    current_horizon = snakemake.wildcards.planning_horizons

    for carrier in ["solar", "solar rooftop", "onwind", "offwind-ac", "offwind-dc"]:
        existing = n.generators.loc[n.generators.carrier == carrier, "p_nom"]
        ind = list(
            set(
                [
                    i.split(sep=" ")[0] + " " + i.split(sep=" ")[1]
                    for i in existing.index
                ]
            )
        )

        previous_years = [
            str(y)
            for y in planning_horizons + grouping_years
            if y < int(snakemake.wildcards.planning_horizons)
        ]

        for p_year in previous_years:
            ind2 = [
                i for i in ind if i + " " + carrier + "-" + p_year in existing.index
            ]
            sel_p_year = [i + " " + carrier + "-" + p_year for i in ind2]
            existing_current = existing.loc[sel_p_year].rename(
                lambda x: x[:-4] + current_horizon
            )
            existing_current = existing_current[
                existing_current.index.isin(n.generators.index)
            ]
            n.generators.loc[existing_current.index, "p_nom_max"] -= existing_current

    n.generators["p_nom_max"] = n.generators.p_nom_max.clip(lower=0)


def add_h2_network_cap(n, cap):
    h2_network = n.links.loc[n.links.carrier == "H2 pipeline"]
    if h2_network.index.empty:
        return
    h2_network_cap = n.model["Link-p_nom"]
    if PYPSA_V1:
        h2_network_cap_index = h2_network_cap.indexes["name"]
    else:
        h2_network_cap_index = h2_network_cap.indexes["Link-ext"]
    subset_index = h2_network.index.intersection(h2_network_cap_index)
    diff_index = h2_network.index.difference(subset_index)
    if len(diff_index) > 0:
        logger.warning(
            f"Impossible to set a limit for H2 pipelines extension for the following links: {diff_index}"
        )
    lhs = (
        h2_network_cap.loc[subset_index] * h2_network.loc[subset_index, "length"]
    ).sum()
    rhs = cap * 1000
    n.model.add_constraints(lhs <= rhs, name="h2_network_cap")


def hydrogen_temporal_constraint(
    n: pypsa.Network,
    n_ref: pypsa.Network | None,
    time_period: str,
) -> None:
    """
    Applies temporal constraints for hydrogen production based on renewable energy sources (RES)
    and electrolysis within a specified time period. The function ensures that the hydrogen production
    adheres to policy configurations such as temporal matching and allowed excess.
    Parameters:
    -----------
    n : pypsa.Network
        The PyPSA network object containing the current state of the energy system model.
    n_ref : pypsa.Network
        A reference PyPSA network object used for additionality constraints (if enabled).
    time_period : str
        The time period for grouping constraints. Can be one of "hour", "month", or "year".
    Returns:
    --------
    None
        Adds constraints directly to the PyPSA network model.
    Raises:
    -------
    KeyError
        If required configuration keys are missing in `snakemake.config`.
    ValueError
        If an unsupported `time_period` is provided.
    """
    temporal_matching_carriers = snakemake.params.policy_config["hydrogen"][
        "temporal_matching_carriers"
    ]
    allowed_excess = snakemake.params.policy_config["hydrogen"]["allowed_excess"]

    # Generation
    res_gen_index = n.generators.loc[
        n.generators.carrier.isin(temporal_matching_carriers)
    ].index
    res_stor_index = n.storage_units.loc[
        n.storage_units.carrier.isin(temporal_matching_carriers)
    ].index

    weightings_gen = pd.DataFrame(
        np.outer(n.snapshot_weightings["generators"], [1.0] * len(res_gen_index)),
        index=n.snapshots,
        columns=res_gen_index,
    )

    p_gen_var = n.model["Generator-p"].loc[:, res_gen_index]

    res = (weightings_gen * p_gen_var).sum(dim=("name" if PYPSA_V1 else "Generator"))

    # Store
    if not res_stor_index.empty:
        weightings_stor = pd.DataFrame(
            np.outer(n.snapshot_weightings["generators"], [1.0] * len(res_stor_index)),
            index=n.snapshots,
            columns=res_stor_index,
        )

        p_dispatch_var = n.model["StorageUnit-p_dispatch"].loc[:, res_stor_index]

        store = (weightings_stor * p_dispatch_var).sum(
            dim=("name" if PYPSA_V1 else "StorageUnit")
        )

        res = res + store

    # Electrolysis
    matching_technologies = snakemake.params.policy_config["hydrogen"][
        "matching_technologies"
    ]
    electrolysis_index = n.links.index[n.links.carrier.isin(matching_technologies)]

    link_p = n.model["Link-p"]
    electrolysis = link_p.loc[:, electrolysis_index]

    weightings_electrolysis = pd.DataFrame(
        np.outer(n.snapshot_weightings["generators"], [1.0] * len(electrolysis_index)),
        index=n.snapshots,
        columns=electrolysis_index,
    )

    elec_input = (-allowed_excess * weightings_electrolysis * electrolysis).sum(
        dim=("name" if PYPSA_V1 else "Link")
    )

    def _sum_by_period(
        expr: LinearExpression,
        period: str,
    ) -> LinearExpression:
        """
        Aggregate a snapshot-indexed Linopy expression to the requested
        temporal matching resolution.

        Parameters
        ----------
        expr : linopy.LinearExpression
            Snapshot-indexed expression to aggregate.
        period : str
            Temporal aggregation level. Supported values are
            ``"hour"``, ``"month"``, and ``"year"``.

        Returns
        -------
        linopy.LinearExpression
            Expression indexed by a ``period`` dimension. Passing the returned
            expression to ``add_constraints`` creates one constraint per period
            while avoiding explicit Python loops.
        """
        if period in ("hour", "hourly"):
            labels = n.snapshots
        elif period in ("month", "monthly"):
            labels = n.snapshots.month
        elif period in ("year", "yearly"):
            labels = n.snapshots.year
        else:
            raise ValueError(f"Unsupported time period: {period}")

        period_da = xr.DataArray(
            labels,
            dims=["snapshot"],
            coords={"snapshot": n.snapshots},
            name="period",
        )

        return expr.groupby(period_da).sum("snapshot")

    # Aggregate RES generation and electrolysis demand to the requested
    # temporal matching resolution. This preserves one constraint per period.
    lhs = _sum_by_period(res, time_period) + _sum_by_period(elec_input, time_period)

    n.model.add_constraints(
        lhs >= 0.0,
        name="H2_temporal_matching",
    )


def add_co2_sequestration_limit(n, sns):
    """Limit new geological CO2 sequestration over the modelled duration."""
    co2_stores = n.stores.index[
        n.stores.carrier.eq("co2 stored") & _co2_active_assets(n, "Store")
    ]
    if co2_stores.empty:
        return

    duration = n.snapshot_weightings.objective.loc[sns].sum() / 8760.0
    potential = float(n.config["sector"].get("co2_sequestration_potential", 5))
    if (
        not np.isfinite(duration)
        or duration <= 0
        or np.isnan(potential)
        or potential < 0
    ):
        raise ValueError("Invalid geological CO2 sequestration potential or duration.")

    # Explicitly disallow geological stock withdrawal in separated networks.
    # Older prenetworks use the same bus for reversible CO2 storage and CCU.
    if n.buses.carrier.eq("co2 captured").any():
        dispatch = n.model["Store-p"]
        store_dim = dispatch.dims[-1]
        n.model.add_constraints(
            dispatch.sel({"snapshot": sns, store_dim: co2_stores}) <= 0,
            name="CO2-geological-storage-no-withdrawal",
        )

    # The initial inventory is not new sequestration. Keep the existing
    # global constraint name for downstream consumers.
    energy = n.model["Store-e"]
    store_dim = energy.dims[-1]
    final_stock = energy.sel({"snapshot": sns[-1], store_dim: co2_stores}).sum()
    new_stock = final_stock - n.stores.loc[co2_stores, "e_initial"].sum()

    if np.isfinite(potential):
        n.model.add_constraints(
            new_stock <= potential * 1e6 * duration,
            name="GlobalConstraint-co2_sequestration_limit",
        )


def _co2_active_assets(n, component):
    """Return active assets for the single planning horizon being solved."""
    if PYPSA_V1:
        return n.components[component].get_active_assets()

    assets = n.df(component)
    return assets.get("active", pd.Series(True, index=assets.index)).astype(bool)


def _co2_dense(n, component, attribute, snapshots, inds):
    """Read switchable inputs on either supported PyPSA API."""
    if PYPSA_V1:
        return n.get_switchable_as_dense(
            component, attribute, snapshots=snapshots, inds=inds
        )
    return get_as_dense(n, component, attribute, snapshots=snapshots, inds=inds)


def _co2_factor_for_links(n, link_names, snapshots):
    """Return signed, snapshot-dependent atmospheric CO2 factors for Links."""
    links = n.links.loc[link_names]
    factor = pd.DataFrame(0.0, index=snapshots, columns=link_names)

    for bus_col in links.columns:
        if not (bus_col.startswith("bus") and bus_col[3:].isdigit()):
            continue

        names = links.index[links[bus_col].eq("co2 atmosphere")]
        if names.empty:
            continue

        port = int(bus_col[3:])
        if port == 0:
            # Positive input dispatch removes CO2 from the atmospheric bus.
            factor.loc[:, names] -= 1.0
            continue

        attr = "efficiency" if port == 1 else f"efficiency{port}"
        efficiency = _co2_dense(n, "Link", attr, snapshots=snapshots, inds=names)
        if not np.isfinite(efficiency.to_numpy()).all():
            raise ValueError(f"Invalid {attr} for atmospheric Links.")
        factor.loc[:, names] += efficiency

    return factor


def _co2_commodity_buses(n):
    """Identify transportable CO2, including legacy shared-pool networks."""
    buses = n.buses.index[n.buses.carrier.eq("co2 captured")]
    if buses.empty:
        return n.buses.index[n.buses.carrier.eq("co2 stored")]
    return buses


def _prevent_sector_policy_venting(n, snapshots, capture_buses):
    """Prevent re-release of captured CO2 from pools covered by sector caps.

    The shared CO2 commodity network has no source provenance. A conservative
    safeguard is therefore needed until source-resolved carbon accounting is
    available. Only connected pools reached by capped capture assets are
    affected; CO2 transport, utilisation and storage remain available.
    """
    if not capture_buses:
        return

    captured_buses = _co2_commodity_buses(n)
    active = _co2_active_assets(n, "Link")
    available = active & (n.links.p_nom_extendable | n.links.p_nom.gt(0))
    links = n.links.loc[available]

    graph = nx.Graph()
    graph.add_nodes_from(captured_buses)
    transport = links.bus0.isin(captured_buses) & links.bus1.isin(captured_buses)
    graph.add_edges_from(
        links.loc[transport, ["bus0", "bus1"]].itertuples(index=False, name=None)
    )

    connected_pools = set()
    for bus in capture_buses:
        if bus not in connected_pools:
            connected_pools.update(nx.node_connected_component(graph, bus))

    atmospheric_factor = _co2_factor_for_links(
        n, links.index[links.bus0.isin(connected_pools)], snapshots
    )
    vents = atmospheric_factor.columns[atmospheric_factor.gt(0).any(axis=0)]
    if vents.empty:
        return

    logger.warning(
        "Preventing CO2 re-release through %d Links in pools connected to "
        "capture assets covered by finite sector CO2 limits. Shared pools "
        "do not track the origin of captured CO2.",
        len(vents),
    )
    dispatch = n.model["Link-p"]
    link_dim = dispatch.dims[-1]
    n.model.add_constraints(
        dispatch.sel({"snapshot": snapshots, link_dim: vents}) == 0,
        name="CO2-sector-policy-no-rerelease",
    )


def _captured_co2_buses(n, link_names, snapshots):
    """Find CO2 commodity buses receiving captured carbon from sector Links."""
    links = n.links.loc[link_names]
    captured_buses = _co2_commodity_buses(n)
    links = links.loc[links.p_nom_extendable | links.p_nom.gt(0)]
    capture_buses = set()

    for col in links.columns:
        if not (col.startswith("bus") and col[3:].isdigit()):
            continue
        port = int(col[3:])
        if port == 0:
            continue
        names = links.index[links[col].isin(captured_buses)]
        if names.empty:
            continue
        attr = "efficiency" if port == 1 else f"efficiency{port}"
        efficiency = _co2_dense(n, "Link", attr, snapshots=snapshots, inds=names)
        capture_names = efficiency.columns[efficiency.gt(0).any(axis=0)]
        capture_buses.update(links.loc[capture_names, col])

    return capture_buses


def add_co2_sector_limits(n, policy_file, snapshots, planning_horizon):
    """Add annual direct CO2 limits by sector and optional subsector.

    The policy file requires ``year``, ``country``, ``sector`` and
    ``limit_tco2_per_year`` columns. ``year`` must correspond to the
    planning horizon being solved. ``country`` identifies the country
    whose direct emissions are constrained. ``subsector`` is optional;
    a blank subsector applies the limit to the entire sector, while a
    populated subsector applies it only to that sector/subsector
    combination. A limit of ``inf`` disables the corresponding policy
    constraint.
    """
    try:
        co2_policy = pd.read_csv(policy_file)
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            f"CO2 sector policy file not found: {policy_file}"
        ) from exc

    required_columns = {
        "year",
        "country",
        "sector",
        "limit_tco2_per_year",
    }
    missing_columns = required_columns - set(co2_policy.columns)
    if missing_columns:
        raise ValueError(
            "CO2 sector policy file is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    if "subsector" not in co2_policy.columns:
        co2_policy["subsector"] = ""

    co2_policy["country"] = (
        co2_policy["country"].fillna("").astype(str).str.strip().str.upper()
    )
    co2_policy["sector"] = co2_policy["sector"].fillna("").astype(str).str.strip()
    co2_policy["subsector"] = co2_policy["subsector"].fillna("").astype(str).str.strip()

    if co2_policy["country"].eq("").any():
        raise ValueError("CO2 sector policy contains an empty country.")

    if co2_policy["sector"].eq("").any():
        raise ValueError("CO2 sector policy contains an empty sector.")

    policy_year = pd.to_numeric(co2_policy["year"], errors="coerce")
    invalid_year = policy_year.isna() | (policy_year % 1 != 0)
    if invalid_year.any():
        invalid_values = co2_policy.loc[invalid_year, "year"].tolist()
        raise ValueError(
            "CO2 sector policy contains invalid years: "
            + ", ".join(map(str, invalid_values))
        )

    co2_policy["year"] = policy_year.astype(int)

    duplicated = co2_policy.duplicated(
        ["year", "country", "sector", "subsector"],
        keep=False,
    )
    if duplicated.any():
        duplicate_rows = co2_policy.loc[
            duplicated,
            ["year", "country", "sector", "subsector"],
        ].drop_duplicates()
        raise ValueError(
            "Duplicate CO2 policy entries found for: "
            + ", ".join(
                f"{row.year}:{row.country}:{row.sector}/" f"{row.subsector or '*'}"
                for row in duplicate_rows.itertuples(index=False)
            )
        )

    planning_horizon = int(planning_horizon)
    co2_policy = co2_policy.loc[co2_policy["year"].eq(planning_horizon)].copy()

    if co2_policy.empty:
        logger.info(
            "No sector specific CO2 policy entries found for planning "
            f"horizon {planning_horizon}."
        )
        return

    # Atmospheric flows change the CO2 Store using storage snapshot weights.
    weight = n.snapshot_weightings.stores.loc[snapshots]
    Nyears = n.snapshot_weightings.objective.loc[snapshots].sum() / 8760.0
    if not np.isfinite(weight).all() or weight.lt(0).any():
        raise ValueError("Invalid atmospheric CO2 snapshot weights.")
    if not np.isfinite(Nyears) or Nyears <= 0:
        raise ValueError("Invalid duration for annual CO2 policy.")

    atmospheric_ports = [
        col for col in n.links.columns if col.startswith("bus") and col[3:].isdigit()
    ]
    atmospheric_links = n.links[atmospheric_ports].eq("co2 atmosphere").any(axis=1)
    active_links_mask = _co2_active_assets(n, "Link")
    active_link_mask = active_links_mask & atmospheric_links
    active_load_mask = _co2_active_assets(n, "Load")

    link_country = (
        n.links.get(
            "country",
            pd.Series("", index=n.links.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
        .str.upper()
    )
    link_sector = (
        n.links.get(
            "sector",
            pd.Series("", index=n.links.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
    )
    link_subsector = (
        n.links.get(
            "subsector",
            pd.Series("", index=n.links.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
    )

    load_country = (
        n.loads.get(
            "country",
            pd.Series("", index=n.loads.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
        .str.upper()
    )
    load_sector = (
        n.loads.get(
            "sector",
            pd.Series("", index=n.loads.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
    )
    load_subsector = (
        n.loads.get(
            "subsector",
            pd.Series("", index=n.loads.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # Direct Generator emissions follow PyPSA's primary-energy convention.
    generator_factor = n.generators.carrier.map(n.carriers.co2_emissions).fillna(0.0)
    active_generators = _co2_active_assets(n, "Generator") & generator_factor.ne(0)
    generator_country = (
        n.generators.get("country", pd.Series("", index=n.generators.index))
        .fillna("")
        .astype(str)
        .str.strip()
        .str.upper()
    )
    generator_sector = (
        n.generators.get("sector", pd.Series("", index=n.generators.index))
        .fillna("")
        .astype(str)
        .str.strip()
    )
    generator_subsector = (
        n.generators.get("subsector", pd.Series("", index=n.generators.index))
        .fillna("")
        .astype(str)
        .str.strip()
    )

    capture_buses = set()
    for policy in co2_policy.itertuples(index=False):
        country = policy.country
        sector = policy.sector
        subsector = policy.subsector
        limit = float(policy.limit_tco2_per_year)

        label = (
            f"{country}/{sector}/{subsector}" if subsector else f"{country}/{sector}"
        )

        if np.isnan(limit):
            raise ValueError(
                f"CO2 policy '{label}' for {planning_horizon} has a NaN limit."
            )

        if limit < 0:
            raise ValueError(
                f"CO2 policy '{label}' for {planning_horizon} " "has a negative limit."
            )

        if np.isinf(limit):
            logger.info(
                f"CO2 policy '{label}' for {planning_horizon} "
                "has no finite limit. Skipping."
            )
            continue

        unresolved_link_mask = (
            link_country.eq("") & link_sector.eq(sector) & active_link_mask
        )
        unresolved_load_mask = (
            load_country.eq("")
            & load_sector.eq(sector)
            & n.loads.bus.eq("co2 atmosphere")
            & active_load_mask
        )

        if subsector:
            unresolved_link_mask &= link_subsector.eq(subsector)
            unresolved_load_mask &= load_subsector.eq(subsector)

        generator_mask = active_generators & generator_sector.eq(sector)
        if subsector:
            generator_mask &= generator_subsector.eq(subsector)
        unresolved_generators = n.generators.index[
            generator_mask & generator_country.eq("")
        ]
        if not unresolved_generators.empty:
            raise ValueError(
                f"Cannot apply CO2 policy '{label}' for {planning_horizon}: "
                "direct-emitting Generators lack country metadata: "
                + ", ".join(unresolved_generators.astype(str))
            )
        generator_names = n.generators.index[
            generator_mask & generator_country.eq(country)
        ]

        unresolved_links = n.links.index[unresolved_link_mask]
        unresolved_factor = _co2_factor_for_links(n, unresolved_links, snapshots)
        unresolved_emitters = unresolved_factor.columns[
            unresolved_factor.ne(0).any(axis=0)
        ]

        if not unresolved_emitters.empty:
            raise ValueError(
                f"Cannot apply CO2 policy '{label}' for {planning_horizon}: "
                "direct-emitting Links lack country metadata: "
                + ", ".join(unresolved_emitters.astype(str))
            )

        unresolved_loads = n.loads.index[unresolved_load_mask]
        if not unresolved_loads.empty:
            raise ValueError(
                f"Cannot apply CO2 policy '{label}' for {planning_horizon}: "
                "atmospheric CO2 Loads lack country metadata: "
                + ", ".join(unresolved_loads.astype(str))
            )

        link_mask = link_country.eq(country) & link_sector.eq(sector) & active_link_mask
        load_mask = (
            load_country.eq(country)
            & load_sector.eq(sector)
            & n.loads.bus.eq("co2 atmosphere")
            & active_load_mask
        )

        if subsector:
            link_mask &= link_subsector.eq(subsector)
            load_mask &= load_subsector.eq(subsector)

        link_names = n.links.index[link_mask]
        load_names = n.loads.index[load_mask]

        if sector != "carbon_management":
            capture_mask = (
                link_country.eq(country) & link_sector.eq(sector) & active_links_mask
            )
            if subsector:
                capture_mask &= link_subsector.eq(subsector)
            capture_buses.update(
                _captured_co2_buses(n, n.links.index[capture_mask], snapshots)
            )

        factor = _co2_factor_for_links(n, link_names, snapshots)
        active_links = factor.columns[factor.ne(0).any(axis=0)]

        if load_names.empty:
            fixed_emissions = 0.0
        else:
            p_load = _co2_dense(
                n, "Load", "p_set", snapshots=snapshots, inds=load_names
            )
            fixed_emissions = (
                p_load.mul(n.loads.loc[load_names, "sign"], axis=1)
                .mul(weight, axis=0)
                .sum()
                .sum()
            )

        rhs = limit * Nyears

        if active_links.empty and generator_names.empty:
            if load_names.empty:
                link_matches = link_country.eq(country) & link_sector.eq(sector)
                load_matches = load_country.eq(country) & load_sector.eq(sector)
                generator_matches = generator_country.eq(country) & generator_sector.eq(
                    sector
                )
                if subsector:
                    link_matches &= link_subsector.eq(subsector)
                    load_matches &= load_subsector.eq(subsector)
                    generator_matches &= generator_subsector.eq(subsector)
                if not (
                    link_matches.any() or load_matches.any() or generator_matches.any()
                ):
                    raise ValueError(
                        f"No components matched finite CO2 policy '{label}' "
                        f"for {planning_horizon}. Check country, sector and subsector."
                    )
                logger.info(
                    f"No active direct CO2 emissions matched policy '{label}' "
                    f"for {planning_horizon}. No constraint required."
                )
                continue

            if fixed_emissions > rhs:
                raise ValueError(
                    f"Fixed CO2 emissions for '{label}' in {planning_horizon} "
                    f"({fixed_emissions} tCO2) exceed the policy limit "
                    f"({rhs} tCO2)."
                )

            logger.info(
                f"CO2 policy '{label}' for {planning_horizon} contains "
                "only fixed emissions within the specified limit; "
                "no optimization constraint is required."
            )
            continue

        lhs = 0.0
        if not active_links.empty:
            dispatch = n.model["Link-p"]
            link_dim = dispatch.dims[-1]
            p_link = dispatch.sel({"snapshot": snapshots, link_dim: active_links})
            link_factor = xr.DataArray(
                factor.loc[:, active_links].to_numpy(),
                dims=["snapshot", link_dim],
                coords={"snapshot": snapshots, link_dim: active_links},
            )
            snapshot_weight = xr.DataArray(
                weight.to_numpy(),
                dims=["snapshot"],
                coords={"snapshot": snapshots},
            )
            lhs = (p_link * link_factor * snapshot_weight).sum()

        if not generator_names.empty:
            efficiency = _co2_dense(
                n, "Generator", "efficiency", snapshots=snapshots, inds=generator_names
            )
            if (
                not np.isfinite(efficiency.to_numpy()).all()
                or efficiency.le(0).any().any()
            ):
                raise ValueError(
                    f"Invalid Generator efficiency for CO2 policy '{label}'."
                )
            emissions = efficiency.rdiv(
                generator_factor.loc[generator_names], axis=1
            ).mul(n.snapshot_weightings.generators.loc[snapshots], axis=0)
            dispatch = n.model["Generator-p"]
            generator_dim = dispatch.dims[-1]
            p_generator = dispatch.sel(
                {"snapshot": snapshots, generator_dim: generator_names}
            )
            generator_emissions = xr.DataArray(
                emissions.to_numpy(),
                dims=["snapshot", generator_dim],
                coords={"snapshot": snapshots, generator_dim: generator_names},
            )
            lhs = lhs + (p_generator * generator_emissions).sum()

        constraint_label = re.sub(
            r"[^0-9A-Za-z_]+",
            "_",
            (
                f"{planning_horizon}_{country}_{sector}_{subsector}"
                if subsector
                else f"{planning_horizon}_{country}_{sector}"
            ),
        )

        n.model.add_constraints(
            lhs + fixed_emissions <= rhs,
            name=f"co2_{constraint_label}_limit",
        )

    _prevent_sector_policy_venting(n, snapshots, capture_buses)


def set_h2_colors(n):
    blue_h2 = n.model["Link-p"].loc[
        n.links.index[n.links.index.str.contains("blue H2")]
    ]

    pink_h2 = n.model["Link-p"].loc[
        n.links.index[n.links.index.str.contains("pink H2")]
    ]

    fuelcell_ind = n.loads[n.loads.carrier == "land transport fuel cell"].index

    other_ind = n.loads[
        (n.loads.carrier == "H2 for industry")
        | (n.loads.carrier == "H2 for shipping")
        | (n.loads.carrier == "H2")
    ].index

    load_fuelcell = (
        n.loads_t.p_set[fuelcell_ind].sum(axis=1) * n.snapshot_weightings["generators"]
    ).sum()

    load_other_h2 = n.loads.loc[other_ind].p_set.sum() * 8760

    load_h2 = load_fuelcell + load_other_h2

    weightings_blue = pd.DataFrame(
        np.outer(n.snapshot_weightings["generators"], [1.0] * len(blue_h2.columns)),
        index=n.snapshots,
        columns=blue_h2.columns,
    )

    weightings_pink = pd.DataFrame(
        np.outer(n.snapshot_weightings["generators"], [1.0] * len(pink_h2.columns)),
        index=n.snapshots,
        columns=pink_h2.columns,
    )

    total_blue = (weightings_blue * blue_h2).sum().sum()

    total_pink = (weightings_pink * pink_h2).sum().sum()

    rhs_blue = load_h2 * snakemake.config["sector"]["hydrogen"]["blue_share"]
    rhs_pink = load_h2 * snakemake.config["sector"]["hydrogen"]["pink_share"]

    n.model.add_constraints(total_blue == rhs_blue, name="blue_h2_share")

    n.model.add_constraints(total_pink == rhs_pink, name="pink_h2_share")


def add_existing(n):
    if snakemake.wildcards["planning_horizons"] == "2050":
        directory = (
            "results/"
            + "Existing_capacities/"
            + snakemake.config["run"].replace("2050", "2030")
        )
        n_name = (
            snakemake.input.network.split("/")[-1]
            .replace(str(snakemake.config["scenario"]["clusters"][0]), "")
            .replace(str(snakemake.config["costs"]["discountrate"][0]), "")
            .replace("_presec", "")
            .replace(".nc", ".csv")
        )
        df = read_csv_nafix(directory + "/electrolyzer_caps_" + n_name, index_col=0)
        existing_electrolyzers = df["p_nom_opt"]

        h2_index = n.links[n.links.carrier == "H2 Electrolysis"].index
        matching_h2 = h2_index.intersection(existing_electrolyzers.index)
        n.links.loc[matching_h2, "p_nom_min"] = existing_electrolyzers.reindex(
            matching_h2
        )

        # n_name = snakemake.input.network.split("/")[-1].replace(str(snakemake.config["scenario"]["clusters"][0]), "").\
        #     replace(".nc", ".csv").replace(str(snakemake.config["costs"]["discountrate"][0]), "")
        df = read_csv_nafix(directory + "/res_caps_" + n_name, index_col=0)

        for tech in snakemake.config["custom_data"]["renewables"]:
            existing_res = df.loc[tech]
            tech_index = n.generators[n.generators.carrier == tech].index

            capacities = n.generators.loc[tech_index, "bus"].map(existing_res)
            capacities = capacities.dropna()

            n.generators.loc[capacities.index, "p_nom_min"] = capacities


def add_lossy_bidirectional_link_constraints(n: pypsa.Network) -> None:
    """
    Ensures that the two links simulating a bidirectional_link are extended the same amount.
    """

    if not n.links.p_nom_extendable.any() or "reversed" not in n.links.columns:
        return

    # ensure that the 'reversed' column is boolean and identify all link carriers that have 'reversed' links
    n.links["reversed"] = n.links.reversed.fillna(False).astype(bool)
    carriers = n.links.loc[n.links.reversed, "carrier"].unique()

    # get the indices of all forward links (non-reversed), that have a reversed counterpart
    forward_i = n.links.index[
        n.links["carrier"].isin(carriers)
        & ~n.links["reversed"]
        & n.links["p_nom_extendable"]
    ]

    # function to get backward (reversed) indices corresponding to forward links
    # this function is required to properly interact with the myopic naming scheme
    def get_backward_i(forward_i):
        return pd.Index(
            [
                (
                    re.sub(r"-(\d{4})$", r"-reversed-\1", s)
                    if re.search(r"-\d{4}$", s)
                    else s + "-reversed"
                )
                for s in forward_i
            ]
        )

    # get the indices of all backward links (reversed)
    backward_i = get_backward_i(forward_i)

    links = n.components.links
    links_p_nom_i = links.extendables.difference(links.inactive_assets)

    forward_active = forward_i.isin(links_p_nom_i)
    backward_active = backward_i.isin(links_p_nom_i)

    if not np.array_equal(forward_active, backward_active):
        raise ValueError("Mismatch between active forward and backward links.")

    forward_i = forward_i[forward_active]
    backward_i = backward_i[backward_active]

    if forward_i.empty:
        return

    links_p_nom = n.model["Link-p_nom"]
    lhs = links_p_nom.loc[backward_i] - links_p_nom.loc[forward_i]

    n.model.add_constraints(lhs == 0, name="Link-bidirectional_sync")


def extra_functionality(n, snapshots):
    """
    Collects supplementary constraints which will be passed to
    ``pypsa.linopf.network_lopf``.

    If you want to enforce additional custom constraints, this is a good location to add them.
    The arguments ``opts`` and ``snakemake.config`` are expected to be attached to the network.
    """
    opts = n.opts
    config = n.config
    if "BAU" in opts and n.generators.p_nom_extendable.any():
        add_BAU_constraints(n, config)
    if "SAFE" in opts and n.generators.p_nom_extendable.any():
        add_SAFE_constraints(n, config)
    if "CCL" in opts and n.generators.p_nom_extendable.any():
        add_CCL_constraints(n, config)
    reserve = config["electricity"].get("operational_reserve", {})
    if reserve.get("activate"):
        add_operational_reserve_margin(n, snapshots, config)
    for o in opts:
        if "RES" in o:
            res_share = float(re.findall(r"[0-9]*\.?[0-9]+$", o)[0])
            add_RES_constraints(n, res_share, config)
    for o in opts:
        if "EQ" in o:
            add_EQ_constraints(n, o)

    add_battery_constraints(n)
    add_lossy_bidirectional_link_constraints(n)

    additionality = snakemake.params.policy_config["hydrogen"]["additionality"]
    ref_for_additionality = snakemake.params.policy_config["hydrogen"]["is_reference"]
    temportal_matching_period = snakemake.params.policy_config["hydrogen"][
        "temporal_matching"
    ]

    if temportal_matching_period == "no_temporal_matching":
        logger.info("no h2 temporal constraint set")

    elif additionality:
        if ref_for_additionality:
            logger.info("preparing reference case for additionality constraint")
        else:
            logger.info(
                "setting h2 export to {}ly matching constraint with additionality".format(
                    temportal_matching_period
                )
            )
            hydrogen_temporal_constraint(n, n_ref, temportal_matching_period)
    elif not additionality:
        logger.info(
            "setting h2 export to {}ly matching constraint without additionality".format(
                temportal_matching_period
            )
        )
        hydrogen_temporal_constraint(n, n_ref, temportal_matching_period)

    else:
        raise ValueError(
            'H2 export constraint is invalid, check config["policy_config"]'
        )

    if snakemake.config["sector"]["hydrogen"]["network"]:
        if snakemake.config["sector"]["hydrogen"]["network_limit"]:
            add_h2_network_cap(
                n, snakemake.config["sector"]["hydrogen"]["network_limit"]
            )

    if snakemake.config["sector"]["hydrogen"]["set_color_shares"]:
        logger.info("setting H2 color mix")
        set_h2_colors(n)

    co2_limit_active = any(option.startswith("Co2L") for option in opts)
    sector_policy = config.get("co2", {}).get("sector_policy") or {}
    policy_file = sector_policy.get("policy_file")
    planning_horizon = getattr(snakemake.wildcards, "planning_horizons", None)

    if co2_limit_active and policy_file and planning_horizon is not None:
        logger.info("setting country and sector specific CO2 limits")
        add_co2_sector_limits(
            n,
            policy_file,
            snapshots,
            planning_horizon,
        )

    add_co2_sequestration_limit(n, snapshots)


def solve_network(n, config, solving, **kwargs):
    set_of_options = solving["solver"]["options"]
    cf_solving = solving["options"]

    kwargs["solver_options"] = (
        solving["solver_options"][set_of_options] if set_of_options else {}
    )
    kwargs["solver_name"] = solving["solver"]["name"]
    kwargs["extra_functionality"] = extra_functionality

    skip_iterations = cf_solving.get("skip_iterations", False)
    if not n.lines.s_nom_extendable.any():
        skip_iterations = True
        logger.info("No expandable lines found. Skipping iterative solving.")

    # add to network for extra_functionality
    n.config = config
    n.opts = opts

    if skip_iterations:
        status, condition = n.optimize(**kwargs)
    else:
        kwargs["track_iterations"] = cf_solving.get("track_iterations", False)
        kwargs["min_iterations"] = cf_solving.get("min_iterations", 4)
        kwargs["max_iterations"] = cf_solving.get("max_iterations", 6)
        status, condition = n.optimize.optimize_transmission_expansion_iteratively(
            **kwargs
        )

    if status != "ok":  # and not rolling_horizon:
        logger.warning(
            f"Solving status '{status}' with termination condition '{condition}'"
        )
    if "infeasible" in condition:
        labels = n.model.compute_infeasibilities()
        logger.info(f"Labels:\n{labels}")
        n.model.print_infeasibilities()
        raise RuntimeError("Solving status 'infeasible'")

    return n


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "solve_sector_network",
            simpl="",
            clusters="4",
            ll="c1",
            opts="Co2L-4H",
            planning_horizons="2030",
            discountrate="0.071",
            sopts="144H",
            configfiles="config.tutorial.yaml",
        )

    configure_logging(snakemake)

    opts = snakemake.wildcards.opts.split("-")
    solve_opts = snakemake.config["solving"]["options"]

    is_sector_coupled = "sopts" in snakemake.wildcards.keys()

    n = pypsa.Network(snakemake.input.network)

    if snakemake.params.augmented_line_connection.get("add_to_snakefile"):
        if not n.lines.empty:
            n.lines.loc[n.lines.index.str.contains("new"), "s_nom_min"] = (
                snakemake.params.augmented_line_connection.get("min_expansion")
            )

    if (
        snakemake.config["custom_data"]["add_existing"]
        and snakemake.wildcards.planning_horizons == "2050"
        and is_sector_coupled
    ):
        add_existing(n)

    if (
        snakemake.params.policy_config["hydrogen"]["additionality"]
        and not snakemake.params.policy_config["hydrogen"]["is_reference"]
        and snakemake.params.policy_config["hydrogen"]["temporal_matching"]
        != "no_temporal_matching"
        and is_sector_coupled
    ):
        n_ref_path = snakemake.params.policy_config["hydrogen"]["path_to_ref"]
        n_ref = pypsa.Network(n_ref_path)
    else:
        n_ref = None

    n = prepare_network(n, solve_opts, config=snakemake.config)

    n = solve_network(
        n,
        config=snakemake.config,
        solving=snakemake.params.solving,
        log_fn=snakemake.log.solver,
    )
    n.meta = dict(snakemake.config, **dict(wildcards=dict(snakemake.wildcards)))
    n.export_to_netcdf(snakemake.output.network)
    logger.info(f"Objective function: {n.objective}")
    logger.info(f"Objective constant: {n.objective_constant}")
