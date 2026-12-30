# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-
"""
Adds sector based technologies to the PyPSA network

Relevant Settings
-----------------

```yaml

    sector:
        enable:
            heat:
            biomass:
            industry:
            shipping:
            aviation:
            land_transport:
            rail_transport:
            agriculture:
            residential:
            services:

        gas:
            spatial_gas:
            network:
            network_data:
            network_data_GGIT_status:

        hydrogen:
            network:
            H2_retrofit_capacity_per_CH4:
            network_limit:
            network_routes:
            gas_network_repurposing:
            underground_storage:
            hydrogen_colors:
            set_color_shares:
            blue_share:
            pink_share:
            production_technologies:

        coal:
            spatial_coal:
            shift_to_elec:

        lignite:
            spatial_lignite:

        oil:
            spatial_oil:

        ammonia:
            enable:
            spatial_ammonia:
            production_year:
            gas_MWh_per_tNH3:
            elec_MWh_per_tNH3:
            co2_t_per_tNH3:

        # ------------------- HEAT SECTOR -------------------

        district_heating:
            potential:
            progress:
            district_heating_loss:
        reduce_space_heat_exogenously:
        reduce_space_heat_exogenously_factor:
        space_heat_share:

        tes:
        tes_tau:
            decentral:
            central:
        boilers:
        oil_boilers:
        chp:
        micro_chp:
        solar_thermal:
        heat_pump_sink_T:
        time_dep_hp_cop:
        solar_cf_correction:

        # ------------------- LAND TRANSPORT SECTOR -------------------

        bev_charge_efficiency:
        transport_heating_deadband_upper:
        transport_heating_deadband_lower:
        ICE_lower_degree_factor:
        ICE_upper_degree_factor:
        bev_avail_max:
        bev_avail_mean:
        bev_dsm_restriction_value:
        bev_dsm_restriction_time:
        v2g:
        bev_dsm:
        bev_energy:
        bev_availability:
        transport_fuel_cell_efficiency:
        transport_internal_combustion_efficiency:

        land_transport_fuel_cell_share:
        land_transport_electric_share:

        dynamic_transport
            enable:
            land_transport_fuel_cell_share
            land_transport_electric_share

        # ------------------- BIOMASS SECTOR -------------------

        biomass_transport:
        biomass_transport_default_cost:
        biomass_potential_scenario:
        solid_biomass_potential:
        biogas_potential:

        # ------------------- ELECTRICITY DISTRIBUTION GRID -------------------

        electricity_distribution_grid:
        enable_electricity_connection_cost:
        solar_rooftop:
            enable:
            kW_per_m2:
            m2_per_person:
            use_building_size:
            tolerance:

        home_battery:
        transmission_efficiency
            electricity distribution grid
            efficiency_static:
            H2 pipeline
            efficiency_per_1000km:
            compression_per_1000km:

        # ------------------- SHIPPING & AVIATION SECTOR -------------------

        shipping_hydrogen_liquefaction:
        shipping_average_efficiency:
        shipping_hydrogen_share:
        airport_sizing_factor:
        international_bunkers:

        # ------------------- CCUS & CONVERSION OPTIONS -------------------

        co2_network:
        co2_sequestration_potential:
        co2_sequestration_cost:

        methanation:
        helmeth:
        dac:
        cc_fraction:
        cc:
        fischer_tropsch:
        min_part_load_fischer_tropsch:

        # ------------------- INDUSTRY OPTIONS -------------------

        industry_util_factor:

        efficiency_heat_oil_to_elec:
        efficiency_heat_biomass_to_elec:
        efficiency_heat_gas_to_elec:

        # ------------------- POWERPLANTS OPTIONS -------------------

        conventional_generation:
        keep_existing_capacities:

        marginal_cost_storage:
```

Inputs
------

- ``resources/{SECDIR}/demand/transport_s{simpl}_{clusters}_{planning_horizons}.csv``: Transport demand per node and carrier for transport sectors (road, rail, aviation, shipping) if enabled.
- ``resources/{SECDIR}/pattern_profiles/avail_profile_s{simpl}_{clusters}_{planning_horizons}.csv``: Availability profiles for the transport sector if enabled.
- ``resources/{SECDIR}/pattern_profiles/dsm_profile_s{simpl}_{clusters}_{planning_horizons}.csv``: Demand-side management profiles for the transport sector if enabled.
- ``resources/{SECDIR}/demand/nodal_transport_data_s{simpl}_{clusters}_{planning_horizons}.csv``: Nodal transport demand data for transport sectors if enabled.

- ``resources/{SECDIR}/demand/heat/heat_demand_s{simpl}_{clusters}_{planning_horizons}.csv``: Heat demand per node for heat sector if enabled.
- ``resources/{SECDIR}/demand/heat/ashp_cop_s{simpl}_{clusters}_{planning_horizons}.csv``: Coefficient of performance for air source heat pumps for heat sector if enabled.
- ``resources/{SECDIR}/demand/heat/gshp_cop_s{simpl}_{clusters}_{planning_horizons}.csv``: Coefficient of performance for ground source heat pumps for heat sector if enabled.
- ``resources/{SECDIR}/demand/heat/solar_thermal_s{simpl}_{clusters}_{planning_horizons}.csv``: Solar thermal availability profiles for heat sector if enabled.
- ``resources/{SECDIR}/demand/heat/district_heat_share_s{simpl}_{clusters}_{planning_horizons}.csv``: District heat share per node for heat sector if enabled.

- ``resources/{RDIR}/solar_rooftop/solar_rooftop_layout_elec_s{simpl}_{clusters}_{country}.csv``: Solar rooftop layout per country if enabled.

- ``networks/{RDIR}/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc``: PyPSA network file for electricity sector.

- ``resources/{RDIR}/costs_{planning_horizons}_sec.csv``: Cost parameters for sector technologies.

- ``data/hydrogen_salt_cavern_potentials.csv``: Hydrogen salt cavern potentials per country.

- ``resources/{SECDIR}/demand/heat/nodal_energy_heat_totals_s{simpl}_{clusters}_{planning_horizons}.csv``: Nodal energy totals if rail transport or agriculture sector is enabled.

- ``resources/{SECDIR}/population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv``: Population layout per node.

- ``resources/{SECDIR}/demand/industrial_energy_demand_per_node_elec_s{simpl}_{clusters}_{planning_horizons}.csv``: Industrial energy demand per node if industry sector is enabled.

- ``resources/{SECDIR}/energy_totals_{planning_horizons}.csv``: Energy totals per sector

- ``resources/{SECDIR}/airports.csv``: Airport locations if aviation sector is enabled.

- ``resources/{SECDIR}/ports.csv``: Port locations if shipping sector is enabled.

- ``data/temp_hard_coded/biomass_transport_costs.csv``: Biomass transport costs if biomass sector is enabled.

- ``resources/{RDIR}/bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson``: GeoJSON file containing onshore regions.

- ``resources/{SECDIR}/gas_network/gas_network_elec_s{simpl}_{clusters}.csv``: Gas network data if gas sector is enabled.

Outputs
-------
- ``{RESDIR}/prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.nc``: Prepared network file after adding sectoral technologies,


Description
-----------
Add sector based technologies to the PyPSA network, including:
- Carrier buses for fossil fuels (coal, oil, gas) and nuclear.
- Electricity grid connection costs for solar and wind generators.
- Hydrogen as an energy carrier, including production technologies, storage options, and a potential hydrogen network.
- Battery storage and other storage technologies if enabled.
- Rail transport technologies (e.g. electric and diesel trains) if the rail transport sector is enabled.
- Land transport technologies (e.g. electric vehicles) if the land transport sectors are enabled.
- Shipping and aviation sectors if enabled
- Heat sector technologies (e.g. heat pumps, solar thermal) if the heat sector is enabled.
- Industrial sector technologies if the industry sector is enabled.
- Agriculture sector technologies if the agriculture sector is enabled.
- Biomass supply chain technologies if biomass is used in any sector.
- CO2 storage and direct air capture technologies if carbon capture or negative emissions are enabled.

"""

import logging
import os
import re
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pypsa
from _helpers import (
    BASE_DIR,
    create_network_topology,
    cycling_shift,
    locate_bus,
    lossy_bidirectional_links,
    mock_snakemake,
    read_csv_nafix,
    sanitize_carriers,
    sanitize_locations,
)
from prepare_network import _weighted_resample, add_co2limit

logger = logging.getLogger(__name__)

spatial = SimpleNamespace()


def add_carrier_buses(n: pypsa.Network, carrier: str, nodes: list = None) -> None:
    """
    Add buses to connect e.g. coal, nuclear and oil plants.

    Parameters
    ----------
    n: PyPSA Network
        Network to which the carrier and buses will be added.
    carrier: str
        Name of the carrier to be added (e.g. 'coal', 'nuclear', 'oil').
    nodes: list or pd.Index, optional
        List of nodes to which the carrier buses will be added. If None, uses all nodes from spatial data for the given carrier.

    """

    if nodes is None:
        nodes = vars(spatial)[carrier].nodes
    location = vars(spatial)[carrier].locations

    # skip if carrier already exists
    if carrier in n.carriers.index:
        return

    if not isinstance(nodes, pd.Index):
        nodes = pd.Index(nodes)

    n.add("Carrier", carrier, co2_emissions=costs.at[carrier, "CO2 intensity"])

    n.add("Bus", nodes, location=location, carrier=carrier)

    n.add(
        "Store",
        nodes + " Store",
        bus=nodes,
        e_nom_extendable=True,
        e_cyclic=True,
        carrier=carrier,
    )
    n.add(
        "Generator",
        nodes,
        bus=nodes,
        p_nom_extendable=True,
        carrier=carrier,
        marginal_cost=costs.at[carrier, "fuel"],
    )


def add_electricity_grid_connection(n: pypsa.Network, costs: pd.DataFrame) -> None:
    """
    Add electricity grid connection costs for solar and wind generators

    Parameters
    ----------
    n: PyPSA Network
        Network to which the grid connection costs will be added.
    costs: pd.DataFrame
        DataFrame containing the cost parameters, including 'electricity grid connection' costs.

    Returns
    -------
    None
    """
    carriers = ["onwind", "solar"]

    gens = n.generators.index[n.generators.carrier.isin(carriers)]

    n.generators.loc[gens, "capital_cost"] += costs.at[
        "electricity grid connection", "fixed"
    ]
    logger.info("Added electricity grid connection costs for solar and wind generators")


def H2_liquid_fossil_conversions(n: pypsa.Network, costs: pd.DataFrame) -> None:
    """
    Function to add conversions between H2 and liquid fossil Carrier and bus is
    added in add_oil, which later on might be switched to add_generation.

    Parameters
    ----------
    n: PyPSA Network
        Network to which the conversions will be added.
    costs: pd.DataFrame
        DataFrame containing the cost and efficiency parameters for the conversions.

    Returns
    -------
    None
    """

    n.add(
        "Link",
        spatial.nodes + " Fischer-Tropsch",
        bus0=spatial.nodes + " H2",
        bus1=spatial.oil.nodes,
        bus2=spatial.co2.nodes,
        bus3=spatial.nodes,
        carrier="Fischer-Tropsch",
        efficiency=costs.at["Fischer-Tropsch", "efficiency"],
        capital_cost=costs.at["Fischer-Tropsch", "fixed"]
        * costs.at[
            "Fischer-Tropsch", "efficiency"
        ],  # Use efficiency to convert from EUR/MW_FT/a to EUR/MW_H2/a
        efficiency2=-costs.at["oil", "CO2 intensity"]
        * costs.at["Fischer-Tropsch", "efficiency"],
        efficiency3=-costs.at["Fischer-Tropsch", "electricity-input"]
        / costs.at["Fischer-Tropsch", "hydrogen-input"],
        p_nom_extendable=True,
        p_min_pu=options.get("min_part_load_fischer_tropsch", 0),
        lifetime=costs.at["Fischer-Tropsch", "lifetime"],
    )


def validate_extendable_powerplant_links(carriers: list) -> None:
    """Reject invalid carrier names in the powerplant expansion configuration."""
    allowed = {"H2 Fuel Cell", "H2 turbine", "biomass EOP"}

    if not isinstance(carriers, list) or not all(
        isinstance(carrier, str) for carrier in carriers
    ):
        raise ValueError(
            "sector.extendable_powerplant_links must be a list of strings."
        )

    unknown = set(carriers) - allowed
    if unknown:
        raise ValueError(
            f"Unknown carriers in sector.extendable_powerplant_links: "
            f"{sorted(unknown)}. Allowed carriers: {sorted(allowed)}."
        )


def add_hydrogen(n: pypsa.Network, costs: pd.DataFrame) -> None:
    """
    Function to add hydrogen as an energy carrier with its conversion technologies from and to AC.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which hydrogen components will be added.
    costs : pd.DataFrame
        DataFrame containing the cost and efficiency parameters for hydrogen technologies.

    Returns
    -------
    None
    """
    # Remove existing H2 carrier and related components that are added in electricity only model
    remove_carrier_related_components(n, carriers_to_drop=["H2"])

    logger.info("Adding hydrogen")

    n.add("Carrier", "H2")

    n.add(
        "Bus",
        spatial.nodes + " H2",
        location=spatial.nodes,
        carrier="H2",
        x=n.buses.loc[list(spatial.nodes)].x.values,
        y=n.buses.loc[list(spatial.nodes)].y.values,
    )

    # Read hydrogen production technologies
    h2_techs = options["hydrogen"].get("production_technologies", [])

    # Dictionary containing distinct parameters of H2 production technologies
    tech_params = {
        "H2 Electrolysis": {
            "cost_name": "electrolysis",
            "bus0": spatial.nodes,
            "bus1": spatial.nodes + " grid H2",
            "efficiency": costs.at["electrolysis", "efficiency"],
        },
        "Alkaline electrolyzer large": {
            "cost_name": "Alkaline electrolyzer large size",
            "bus0": spatial.nodes,
            "bus1": spatial.nodes + " grid H2",
            "efficiency": 1
            / costs.at["Alkaline electrolyzer large size", "electricity-input"],
        },
        "Alkaline electrolyzer medium": {
            "cost_name": "Alkaline electrolyzer medium size",
            "bus0": spatial.nodes,
            "bus1": spatial.nodes + " grid H2",
            "efficiency": 1
            / costs.at["Alkaline electrolyzer medium size", "electricity-input"],
        },
        "Alkaline electrolyzer small": {
            "cost_name": "Alkaline electrolyzer small size",
            "bus0": spatial.nodes,
            "bus1": spatial.nodes + " grid H2",
            "efficiency": 1
            / costs.at["Alkaline electrolyzer small size", "electricity-input"],
        },
        "PEM electrolyzer": {
            "cost_name": "PEM electrolyzer small size",
            "bus0": spatial.nodes,
            "bus1": spatial.nodes + " grid H2",
            "efficiency": 1
            / costs.at["PEM electrolyzer small size", "electricity-input"],
        },
        "SOEC": {
            "cost_name": "SOEC",
            "bus0": spatial.nodes,
            "bus1": spatial.nodes + " grid H2",
            "efficiency": 1 / costs.at["SOEC", "electricity-input"],
        },
        "Solid biomass steam reforming": {
            "cost_name": "H2 production solid biomass steam reforming",
            "bus0": spatial.biomass.nodes,
            "bus1": spatial.nodes + " green H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "efficiency": 1
            / costs.at["H2 production solid biomass steam reforming", "wood-input"],
            "efficiency2": -costs.at[
                "H2 production solid biomass steam reforming", "electricity-input"
            ]
            / costs.at["H2 production solid biomass steam reforming", "wood-input"],
            "efficiency3": costs.at["solid biomass", "CO2 intensity"],
        },
        "Biomass gasification": {
            "cost_name": "H2 production biomass gasification",
            "bus0": spatial.biomass.nodes,
            "bus1": spatial.nodes + " green H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "efficiency": 1
            / costs.at["H2 production biomass gasification", "wood-input"],
            "efficiency2": -costs.at[
                "H2 production biomass gasification", "electricity-input"
            ]
            / costs.at["H2 production biomass gasification", "wood-input"],
            "efficiency3": costs.at["solid biomass", "CO2 intensity"],
        },
        "Biomass gasification CC": {
            "cost_name": "H2 production biomass gasification CC",
            "bus0": spatial.biomass.nodes,
            "bus1": spatial.nodes + " green H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "bus4": spatial.co2.nodes,
            "efficiency": 1
            / costs.at["H2 production biomass gasification CC", "wood-input"],
            "efficiency2": -costs.at[
                "H2 production biomass gasification CC", "electricity-input"
            ]
            / costs.at["H2 production biomass gasification CC", "wood-input"],
            "efficiency3": costs.at["solid biomass", "CO2 intensity"]
            * (1 - options["cc_fraction"]),
            "efficiency4": costs.at["solid biomass", "CO2 intensity"]
            * options["cc_fraction"],
        },
        "SMR": {
            "cost_name": "SMR",
            "bus0": spatial.gas.nodes,
            "bus1": spatial.nodes + " grey H2",
            "bus2": "co2 atmosphere",
            "efficiency": costs.at["SMR", "efficiency"],
            "efficiency2": costs.at["gas", "CO2 intensity"],
        },
        "SMR CC": {
            "cost_name": "SMR CC",
            "bus0": spatial.gas.nodes,
            "bus1": spatial.nodes + " blue H2",
            "bus2": "co2 atmosphere",
            "bus3": spatial.co2.nodes,
            "efficiency": costs.at["SMR CC", "efficiency"],
            "efficiency2": costs.at["gas", "CO2 intensity"]
            * (1 - options["cc_fraction"]),
            "efficiency3": costs.at["gas", "CO2 intensity"] * options["cc_fraction"],
        },
        "Natural gas steam reforming": {
            "cost_name": "H2 production natural gas steam reforming",
            "bus0": spatial.gas.nodes,
            "bus1": spatial.nodes + " grey H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "efficiency": 1
            / costs.at["H2 production natural gas steam reforming", "gas-input"],
            "efficiency2": -costs.at[
                "H2 production natural gas steam reforming", "electricity-input"
            ]
            / costs.at["H2 production natural gas steam reforming", "gas-input"],
            "efficiency3": costs.at["gas", "CO2 intensity"],
        },
        "Natural gas steam reforming CC": {
            "cost_name": "H2 production natural gas steam reforming CC",
            "bus0": spatial.gas.nodes,
            "bus1": spatial.nodes + " blue H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "bus4": spatial.co2.nodes,
            "efficiency": 1
            / costs.at["H2 production natural gas steam reforming CC", "gas-input"],
            "efficiency2": -costs.at[
                "H2 production natural gas steam reforming CC", "electricity-input"
            ]
            / costs.at["H2 production natural gas steam reforming CC", "gas-input"],
            "efficiency3": costs.at["gas", "CO2 intensity"]
            * (1 - options["cc_fraction"]),
            "efficiency4": costs.at["gas", "CO2 intensity"] * options["cc_fraction"],
        },
        "Coal gasification": {
            "cost_name": "H2 production coal gasification",
            "bus0": spatial.coal.nodes,
            "bus1": spatial.nodes + " grey H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "efficiency": 1 / costs.at["H2 production coal gasification", "coal-input"],
            "efficiency2": -costs.at[
                "H2 production coal gasification", "electricity-input"
            ]
            / costs.at["H2 production coal gasification", "coal-input"],
            "efficiency3": costs.at["coal", "CO2 intensity"],
        },
        "Coal gasification CC": {
            "cost_name": "H2 production coal gasification CC",
            "bus0": spatial.coal.nodes,
            "bus1": spatial.nodes + " blue H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "bus4": spatial.co2.nodes,
            "efficiency": 1
            / costs.at["H2 production coal gasification CC", "coal-input"],
            "efficiency2": -costs.at[
                "H2 production coal gasification CC", "electricity-input"
            ]
            / costs.at["H2 production coal gasification CC", "coal-input"],
            "efficiency3": costs.at["coal", "CO2 intensity"]
            * (1 - options["cc_fraction"]),
            "efficiency4": costs.at["coal", "CO2 intensity"] * options["cc_fraction"],
        },
        "Heavy oil partial oxidation": {
            "cost_name": "H2 production heavy oil partial oxidation",
            "bus0": spatial.oil.nodes,
            "bus1": spatial.nodes + " grey H2",
            "bus2": spatial.nodes,
            "bus3": "co2 atmosphere",
            "efficiency": 1
            / costs.at["H2 production heavy oil partial oxidation", "oil-input"],
            "efficiency2": -costs.at[
                "H2 production heavy oil partial oxidation", "electricity-input"
            ]
            / costs.at["H2 production heavy oil partial oxidation", "oil-input"],
            "efficiency3": costs.at["oil", "CO2 intensity"],
        },
    }

    color_techs = {
        "grid H2": [
            "H2 Electrolysis",
            "Alkaline electrolyzer large",
            "Alkaline electrolyzer medium",
            "Alkaline electrolyzer small",
            "PEM electrolyzer",
            "SOEC",
        ],
        "green H2": [
            "Solid biomass steam reforming",
            "Biomass gasification",
            "Biomass gasification CC",
        ],
        "grey H2": [
            "SMR",
            "Natural gas steam reforming",
            "Coal gasification",
            "Heavy oil partial oxidation",
        ],
        "blue H2": [
            "SMR CC",
            "Natural gas steam reforming CC",
            "Coal gasification CC",
        ],
    }

    h2_subsectors = {
        tech: color.lower().replace(" ", "_")
        for color, techs in color_techs.items()
        for tech in techs
    }

    missing_h2_subsectors = set(h2_techs) - set(h2_subsectors)
    if missing_h2_subsectors:
        raise ValueError(
            "Missing hydrogen subsector mapping for: "
            + ", ".join(sorted(missing_h2_subsectors))
        )

    if options["hydrogen"].get("hydrogen_colors", False):
        for color, techs in color_techs.items():
            if set(h2_techs) & set(techs):
                n.add(
                    "Bus",
                    spatial.nodes + f" {color}",
                    location=spatial.nodes,
                    carrier=color,
                    x=n.buses.loc[list(spatial.nodes)].x.values,
                    y=n.buses.loc[list(spatial.nodes)].y.values,
                )
                n.add(
                    "Link",
                    spatial.nodes + f" {color}",
                    bus0=spatial.nodes + f" {color}",
                    bus1=spatial.nodes + " H2",
                    p_nom_extendable=True,
                    carrier=color,
                    efficiency=1,
                    capital_cost=0,
                )

    # Add hydrogen production technologies
    for h2_tech in h2_techs:
        # Set H2 buses as production output if colors are not used
        params = tech_params[h2_tech]
        bus1 = (
            params["bus1"]
            if options["hydrogen"].get("hydrogen_colors", False)
            else spatial.nodes + " H2"
        )

        # Base parameters (always present)
        link_kwargs = {
            "bus0": params["bus0"],
            "bus1": bus1,
            "p_nom_extendable": True,
            "carrier": h2_tech,
            "efficiency": params["efficiency"],
            "capital_cost": costs.at[params["cost_name"], "fixed"],
            "lifetime": costs.at[params["cost_name"], "lifetime"],
        }

        # Optional parameters (only add if present)
        for key in [
            "bus2",
            "bus3",
            "bus4",
            "efficiency2",
            "efficiency3",
            "efficiency4",
        ]:
            if key in params:
                link_kwargs[key] = params[key]

        h2_links = spatial.nodes + " " + h2_tech
        n.add("Link", h2_links, **link_kwargs)
        n.links.loc[h2_links, "sector"] = "hydrogen"
        n.links.loc[h2_links, "subsector"] = h2_subsectors[h2_tech]

    n.add(
        "Link",
        spatial.nodes + " H2 Fuel Cell",
        bus0=spatial.nodes + " H2",
        bus1=spatial.nodes,
        p_nom_extendable="H2 Fuel Cell" in options["extendable_powerplant_links"],
        carrier="H2 Fuel Cell",
        efficiency=costs.at["fuel cell", "efficiency"],
        # NB: fixed cost is per MWel
        capital_cost=costs.at["fuel cell", "fixed"]
        * costs.at["fuel cell", "efficiency"],
        lifetime=costs.at["fuel cell", "lifetime"],
    )

    if snakemake.params.sector_options["hydrogen"].get("h2_turbine", False):
        # Assumption:
        # Hydrogen turbines are approximated using OCGT techno-economic parameters,
        # as both represent open-cycle gas turbines.
        # This is a proxy due to limited data availability for dedicated H2 turbines (didn't find suitable in technology data).
        # TODO: Update with dedicated H2 turbine parameters when available.
        n.add(
            "Link",
            spatial.nodes + " H2 turbine",
            bus0=spatial.nodes + " H2",
            bus1=spatial.nodes,
            p_nom_extendable="H2 turbine" in options["extendable_powerplant_links"],
            carrier="H2 turbine",
            efficiency=costs.at["OCGT", "efficiency"],
            capital_cost=costs.at["OCGT", "fixed"]
            * costs.at["OCGT", "efficiency"],  # NB: fixed cost is per MWel
            marginal_cost=costs.at["OCGT", "VOM"],
            lifetime=costs.at["OCGT", "lifetime"],
        )

    if snakemake.params.sector_options["hydrogen"]["underground_storage"]["enabled"]:
        if snakemake.params.h2_underground:
            cavern_nodes = pd.DataFrame()
            custom_cavern = read_csv_nafix(
                os.path.join(
                    BASE_DIR,
                    "data/custom/h2_underground_{0}_{1}.csv".format(
                        demand_sc, investment_year
                    ),
                )
            )
            # countries = n.buses.country.unique().to_list()
            countries = snakemake.params.countries
            custom_cavern = custom_cavern[custom_cavern.country.isin(countries)]

            cavern_nodes = n.buses[n.buses.country.isin(custom_cavern.country)]

            h2_pot = custom_cavern.set_index("id_region")["storage_cap_MWh"]

            h2_capital_cost = costs.at["hydrogen storage underground", "fixed"]

            # h2_pot.index = cavern_nodes.index

            # n.add("Carrier", "H2 UHS")

            n.add(
                "Store",
                cavern_nodes.index + " H2 UHS",
                bus=cavern_nodes.index + " H2",
                e_nom_extendable=True,
                e_nom_max=h2_pot.values,
                e_cyclic=True,
                carrier="H2 UHS",
                capital_cost=h2_capital_cost,
                lifetime=costs.at["hydrogen storage underground", "lifetime"],
            )

        else:
            cavern_types = snakemake.params.sector_options["hydrogen"][
                "underground_storage"
            ]["locations"]
            h2_caverns = read_csv_nafix(snakemake.input.h2_cavern, index_col=0)
            if not h2_caverns.empty and set(cavern_types).intersection(
                h2_caverns.columns
            ):
                available_caverns = [c for c in cavern_types if c in h2_caverns.columns]
                h2_caverns = h2_caverns[available_caverns].sum(axis=1)

                # only use sites with at least 2 TWh potential
                h2_caverns = h2_caverns[h2_caverns > 2]

                # convert TWh to MWh
                h2_caverns = h2_caverns * 1e6

                logger.info("Add hydrogen underground storage")

                h2_capital_cost = costs.at["hydrogen storage underground", "fixed"]

                n.add(
                    "Store",
                    h2_caverns.index + " H2 UHS",
                    bus=h2_caverns.index + " H2",
                    e_nom_extendable=True,
                    e_nom_max=h2_caverns.values,
                    e_cyclic=True,
                    carrier="H2 UHS",
                    capital_cost=h2_capital_cost,
                    lifetime=costs.at["hydrogen storage underground", "lifetime"],
                )

    # hydrogen stored overground (where not already underground)
    h2_capital_cost = costs.at[
        "hydrogen storage tank type 1 including compressor", "fixed"
    ]
    nodes_overground = spatial.nodes
    n.add(
        "Store",
        nodes_overground + " H2 Store Tank",
        bus=nodes_overground + " H2",
        e_nom_extendable=True,
        e_cyclic=True,
        carrier="H2 Store Tank",
        capital_cost=h2_capital_cost,
    )

    # Hydrogen network:
    # -----------------
    def add_links_repurposed_H2_pipelines():
        n.add(
            "Link",
            h2_links.index + " repurposed",
            bus0=h2_links.bus0.values + " H2",
            bus1=h2_links.bus1.values + " H2",
            p_min_pu=-1,
            p_nom_extendable=True,
            p_nom_max=h2_links.capacity.values
            * 0.8,  # https://gasforclimate2050.eu/wp-content/uploads/2020/07/2020_European-Hydrogen-Backbone_Report.pdf
            length=h2_links.length.values,
            capital_cost=costs.at["H2 (g) pipeline repurposed", "fixed"]
            * h2_links.length.values,
            carrier="H2 pipeline repurposed",
            lifetime=costs.at["H2 (g) pipeline repurposed", "lifetime"],
        )

    def add_links_new_H2_pipelines():
        n.add(
            "Link",
            h2_links.index,
            bus0=h2_links.bus0.values + " H2",
            bus1=h2_links.bus1.values + " H2",
            p_min_pu=-1,
            p_nom_extendable=True,
            length=h2_links.length.values,
            capital_cost=costs.at["H2 (g) pipeline", "fixed"] * h2_links.length.values,
            carrier="H2 pipeline",
            lifetime=costs.at["H2 (g) pipeline", "lifetime"],
        )

    def add_links_elec_routing_new_H2_pipelines():
        attrs = ["bus0", "bus1", "length"]
        h2_links = pd.DataFrame(columns=attrs)

        candidates = pd.concat(
            {
                "lines": n.lines[attrs],
                "links": n.links.loc[n.links.carrier == "DC", attrs],
            }
        )

        for candidate in candidates.index:
            buses = [
                candidates.at[candidate, "bus0"],
                candidates.at[candidate, "bus1"],
            ]
            buses.sort()
            name = f"H2 pipeline {buses[0]} -> {buses[1]}"
            if name not in h2_links.index:
                h2_links.at[name, "bus0"] = buses[0]
                h2_links.at[name, "bus1"] = buses[1]
                h2_links.at[name, "length"] = candidates.at[candidate, "length"]

        n.add(
            "Link",
            h2_links.index,
            bus0=h2_links.bus0.values + " H2",
            bus1=h2_links.bus1.values + " H2",
            p_min_pu=-1,
            p_nom_extendable=True,
            length=h2_links.length.values,
            capital_cost=costs.at["H2 (g) pipeline", "fixed"] * h2_links.length.values,
            carrier="H2 pipeline",
            lifetime=costs.at["H2 (g) pipeline", "lifetime"],
        )

    # Add H2 Links:
    if snakemake.params.sector_options["hydrogen"]["network"]:
        h2_links = read_csv_nafix(snakemake.input.pipelines)

        # Order buses to detect equal pairs for bidirectional pipelines
        # buses_ordered = h2_links.apply(lambda p: sorted([p.bus0, p.bus1]), axis=1)
        if len(h2_links) > 0:
            # Appending string for carrier specification '_AC', because hydrogen has _AC in bus names
            # h2_links["bus0"] = buses_ordered.str[0] + "_AC"
            # h2_links["bus1"] = buses_ordered.str[1] + "_AC"

            # Create index column
            h2_links["buses_idx"] = (
                "H2 pipeline " + h2_links["bus0"] + " -> " + h2_links["bus1"]
            )

            # Aggregate pipelines applying mean on length and sum on capacities
            h2_links = h2_links.groupby("buses_idx").agg(
                {"bus0": "first", "bus1": "first", "length": "mean", "capacity": "sum"}
            )

            if snakemake.params.sector_options["hydrogen"]["gas_network_repurposing"]:
                add_links_repurposed_H2_pipelines()
            if (
                snakemake.params.sector_options["hydrogen"]["network_routes"]
                == "greenfield"
            ):
                add_links_elec_routing_new_H2_pipelines()
            else:
                add_links_new_H2_pipelines()
        else:
            print(
                "No existing gas network; applying greenfield for H2 network"
            )  # TODO change to logger.info
            add_links_elec_routing_new_H2_pipelines()

        if snakemake.params.sector_options["hydrogen"]["hydrogen_colors"]:
            nuclear_gens_bus = n.generators[
                n.generators.carrier == "nuclear"
            ].bus.values
            buses_with_nuclear = n.buses.loc[nuclear_gens_bus]
            buses_with_nuclear_ind = n.buses.loc[nuclear_gens_bus].index

            # nn.add("Carrier", "nuclear electricity")
            # nn.add("Carrier", "pink H2")

            n.add(
                "Bus",
                nuclear_gens_bus + " nuclear electricity",
                location=buses_with_nuclear_ind,
                carrier="nuclear electricity",
                x=buses_with_nuclear.x.values,
                y=buses_with_nuclear.y.values,
            )

            n.add(
                "Bus",
                nuclear_gens_bus + " pink H2",
                location=buses_with_nuclear_ind,
                carrier="pink H2",
                x=buses_with_nuclear.x.values,
                y=buses_with_nuclear.y.values,
            )

            n.generators.loc[n.generators.carrier == "nuclear", "bus"] = (
                n.generators.loc[n.generators.carrier == "nuclear", "bus"]
                + " nuclear electricity"
            )

            n.add(
                "Link",
                buses_with_nuclear_ind + " nuclear-to-grid",
                bus0=buses_with_nuclear_ind + " nuclear electricity",
                bus1=buses_with_nuclear_ind,
                carrier="nuclear-to-grid",
                capital_cost=0,
                p_nom_extendable=True,
                # lifetime=costs.at["battery inverter", "lifetime"],
            )

            n.add(
                "Link",
                buses_with_nuclear_ind + " high-temp electrolysis",
                bus0=buses_with_nuclear_ind + " nuclear electricity",
                bus1=buses_with_nuclear_ind + " pink H2",
                carrier="high-temp electrolysis",
                # capital_cost=0,
                p_nom_extendable=True,
                efficiency=costs.at["electrolysis", "efficiency"] + 0.1,
                capital_cost=costs.at["electrolysis", "fixed"]
                + costs.at["electrolysis", "fixed"] * 0.1,
                lifetime=costs.at["electrolysis", "lifetime"],
            )

            n.add(
                "Link",
                buses_with_nuclear_ind + " pink H2",
                bus0=buses_with_nuclear_ind + " pink H2",
                bus1=buses_with_nuclear_ind + " H2",
                carrier="pink H2",
                # efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
                capital_cost=0,
                p_nom_extendable=True,
                # lifetime=costs.at["battery inverter", "lifetime"],
            )


def define_spatial(nodes: list, options: dict) -> SimpleNamespace:
    """
    Namespace for spatial.

    Parameters
    ----------
    nodes : list
        List of nodes in the model.
    options: dict
        Dictionary containing the options for spatially resolved carriers and technologies.

    Returns
    -------
    spatial : SimpleNamespace
        Namespace containing the spatial attributes for the model, including nodes and spatially resolved carriers and technologies.
    """

    global spatial

    spatial.nodes = nodes

    # biomass

    spatial.biomass = SimpleNamespace()

    if options["biomass_transport"]:
        spatial.biomass.nodes = nodes + " solid biomass"
        spatial.biomass.locations = nodes
        spatial.biomass.industry = nodes + " solid biomass for industry"
        spatial.biomass.industry_cc = nodes + " solid biomass for industry CC"
    else:
        spatial.biomass.nodes = ["Earth solid biomass"]
        spatial.biomass.locations = ["Earth"]
        spatial.biomass.industry = ["solid biomass for industry"]
        spatial.biomass.industry_cc = ["solid biomass for industry CC"]

    spatial.biomass.df = pd.DataFrame(vars(spatial.biomass), index=nodes)

    # co2

    spatial.co2 = SimpleNamespace()

    if options["co2_network"]:
        spatial.co2.nodes = nodes + " co2 captured"
        spatial.co2.sequestration = nodes + " co2 stored"
        spatial.co2.injection = nodes + " CO2 sequestration"
        spatial.co2.locations = nodes
        spatial.co2.vents = nodes + " co2 vent"
        # spatial.co2.x = (n.buses.loc[list(nodes)].x.values,)
        # spatial.co2.y = (n.buses.loc[list(nodes)].y.values,)
    else:
        spatial.co2.nodes = ["co2 captured"]
        spatial.co2.sequestration = ["co2 stored"]
        spatial.co2.injection = ["CO2 sequestration"]
        spatial.co2.locations = ["Earth"]
        spatial.co2.vents = ["co2 vent"]
        # spatial.co2.x = (0,)
        # spatial.co2.y = 0

    spatial.co2.df = pd.DataFrame(vars(spatial.co2), index=nodes)

    # oil

    spatial.oil = SimpleNamespace()

    if options["oil"]["spatial_oil"]:
        spatial.oil.nodes = nodes + " oil"
        spatial.oil.locations = nodes
    else:
        spatial.oil.nodes = ["Earth oil"]
        spatial.oil.locations = ["Earth"]

    spatial.oil.df = pd.DataFrame(vars(spatial.oil), index=nodes)

    # gas

    spatial.gas = SimpleNamespace()

    if options["gas"]["spatial_gas"]:
        spatial.gas.nodes = nodes + " gas"
        spatial.gas.locations = nodes
        spatial.gas.biogas = nodes + " biogas"
        spatial.gas.industry = nodes + " gas for industry"
        if options["cc"]:
            spatial.gas.industry_cc = nodes + " gas for industry CC"
        spatial.gas.biogas_to_gas = nodes + " biogas to gas"
    else:
        spatial.gas.nodes = ["Earth gas"]
        spatial.gas.locations = ["Earth"]
        spatial.gas.biogas = ["Earth biogas"]
        spatial.gas.industry = ["gas for industry"]
        if options["cc"]:
            spatial.gas.industry_cc = ["gas for industry CC"]
        spatial.gas.biogas_to_gas = ["Earth biogas to gas"]

    spatial.gas.df = pd.DataFrame(vars(spatial.gas), index=spatial.nodes)

    # coal

    spatial.coal = SimpleNamespace()

    if options["coal"]["spatial_coal"]:
        spatial.coal.nodes = nodes + " coal"
        spatial.coal.locations = nodes
        spatial.coal.industry = nodes + " coal for industry"
    else:
        spatial.coal.nodes = ["Earth coal"]
        spatial.coal.locations = ["Earth"]
        spatial.coal.industry = ["Earth coal for industry"]

    spatial.coal.df = pd.DataFrame(vars(spatial.coal), index=spatial.nodes)

    # lignite

    spatial.lignite = SimpleNamespace()

    if options["lignite"]["spatial_lignite"]:
        spatial.lignite.nodes = nodes + " lignite"
        spatial.lignite.locations = nodes
    else:
        spatial.lignite.nodes = ["Earth lignite"]
        spatial.lignite.locations = ["Earth"]

    spatial.lignite.df = pd.DataFrame(vars(spatial.lignite), index=spatial.nodes)

    # ammonia

    if options["ammonia"]["enable"]:
        spatial.ammonia = SimpleNamespace()
        if options["ammonia"]["spatial_ammonia"]:
            spatial.ammonia.nodes = nodes + " NH3"
            spatial.ammonia.locations = nodes
        else:
            spatial.ammonia.nodes = ["Earth NH3"]
            spatial.ammonia.locations = ["Earth"]

        spatial.ammonia.df = pd.DataFrame(vars(spatial.ammonia), index=spatial.nodes)

    return spatial


BIOMASS_POTENTIAL_CARRIERS = ["solid_biomass", "biogas"]


def select_country_potentials(
    potentials: pd.DataFrame,
    countries: list[str],
    year: int,
    scenario: str,
    fallback_potentials: pd.DataFrame,
) -> pd.DataFrame:
    """Select and interpolate annual national potentials in TWh/a."""
    if scenario not in {"BAU", "TSS"}:
        raise ValueError(f"Unknown LUT-Bioenergy scenario: {scenario}")

    if not 2015 <= year <= 2050:
        raise ValueError(
            f"Planning horizon {year} is outside LUT coverage (2015-2050)."
        )

    countries = pd.Index(countries).unique()

    data = potentials.loc[
        potentials["scenario"].eq(scenario) & potentials["country"].isin(countries)
    ]

    if data.duplicated(["country", "year"]).any():
        raise ValueError("Duplicate country-year biomass potentials.")

    lower = year - (year - 2015) % 5
    upper = min(lower + 5, 2050)

    def get_year(reference_year):
        values = (
            data.loc[data["year"].eq(reference_year)]
            .set_index("country")[BIOMASS_POTENTIAL_CARRIERS]
            .reindex(countries)
        )

        return values.astype(float).where(np.isfinite(values) & values.ge(0))

    before = get_year(lower)

    if year == lower:
        selected = before.copy()
    else:
        after = get_year(upper)
        weight = (year - lower) / (upper - lower)
        selected = before * (1 - weight) + after * weight

    for carrier in BIOMASS_POTENTIAL_CARRIERS:
        missing = selected[carrier].isna()
        fallback = fallback_potentials[carrier]

        for country in selected.index[missing]:
            logger.warning(
                "Missing or invalid LUT-Bioenergy %s potential for %s "
                "(%s, %s). Using configured fallback of %.2f TWh/a.",
                carrier,
                country,
                scenario,
                year,
                fallback.at[country],
            )

        selected[carrier] = selected[carrier].fillna(fallback)

    return selected


def allocate_country_potential(
    potential: pd.Series,
    node_countries: pd.Series,
    node_to_bus: pd.Series,
) -> pd.Series:
    """Allocate annual national potentials equally among country nodes."""
    if not node_countries.index.is_unique:
        raise ValueError("Duplicate nodes in country mapping.")

    node_to_bus = node_to_bus.reindex(node_countries.index)

    if node_countries.isna().any() or node_to_bus.isna().any():
        raise ValueError("Incomplete biomass node mapping.")

    missing = node_countries.unique()
    missing = pd.Index(missing).difference(potential.index)

    if not missing.empty:
        raise ValueError(
            f"Missing biomass potentials for countries: {missing.tolist()}"
        )

    unallocated = potential.index.difference(node_countries.unique())

    if not unallocated.empty:
        raise ValueError(f"No model nodes for countries: {unallocated.tolist()}")

    counts = node_countries.value_counts()

    nodal_potential = node_countries.map(potential) / node_countries.map(counts)

    # Multiple nodes may share a single non-spatial resource bus.
    allocated = nodal_potential.groupby(node_to_bus).sum()

    if not np.isclose(allocated.sum(), potential.sum()):
        raise ValueError("Biomass potential is not conserved during allocation.")

    return allocated


def add_biomass(
    n: pypsa.Network,
    costs: pd.DataFrame,
    node_countries: pd.Series,
    investment_year: int,
) -> None:
    """
    Add biomass and biogas potentials to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which the biomass and biogas potentials will be added.
    costs : pd.DataFrame
        DataFrame containing the costs for the biomass and biogas technologies.

    Returns
    -------
    None
    """
    logger.info("adding biomass")

    n_years = n.snapshot_weightings.generators.sum() / 8760.0

    scenario = options["biomass_potential_scenario"]

    if scenario not in {"BAU", "TSS", "manual"}:
        raise ValueError("biomass_potential_scenario must be BAU, TSS or manual.")

    node_shares = node_countries.value_counts(normalize=True)

    manual_potentials = {}

    for carrier in BIOMASS_POTENTIAL_CARRIERS:
        name = f"{carrier}_potential"
        potential = float(options[name])

        if np.isnan(potential) or potential < 0:
            raise ValueError(f"{name} must be non-negative or infinite.")

        manual_potentials[carrier] = node_shares * potential

    manual_potentials = pd.DataFrame(manual_potentials)

    if scenario == "manual":
        national = manual_potentials
    else:
        potentials = read_csv_nafix(
            snakemake.input.biomass_potentials,
            keep_default_na=False,
            na_values=[""],
        )

        national = select_country_potentials(
            potentials,
            node_shares.index,
            investment_year,
            scenario,
            manual_potentials,
        )

    biomass_pot_spatial = (
        allocate_country_potential(
            national["solid_biomass"],
            node_countries,
            spatial.biomass.df["nodes"],
        )
        * 1e6
        * n_years
    )

    biogas_pot_spatial = (
        allocate_country_potential(
            national["biogas"],
            node_countries,
            spatial.gas.df["biogas"],
        )
        * 1e6
        * n_years
    )

    logger.info(
        "Biomass %s potentials for %s [TWh/a]:\n%s",
        scenario,
        investment_year,
        national.to_string(),
    )

    n.add("Carrier", "biogas")
    n.add("Carrier", "solid biomass")

    n.add("Bus", spatial.gas.biogas, location=spatial.gas.locations, carrier="biogas")

    biomass_nodes = pd.Index(spatial.biomass.nodes)
    biomass_locations = pd.Series(spatial.biomass.locations, index=biomass_nodes)
    missing_biomass_nodes = biomass_nodes.difference(n.buses.index)

    if not missing_biomass_nodes.empty:
        n.add(
            "Bus",
            missing_biomass_nodes,
            location=biomass_locations.loc[missing_biomass_nodes],
            carrier="solid biomass",
        )

    n.buses.loc[biomass_nodes, "carrier"] = "solid biomass"

    # Remove unrestricted biomass fuel supply created during
    # conventional generator conversion. Existing power plants are
    # already represented as Links at this stage.
    biomass_supply = n.generators.index[
        n.generators.carrier.eq("biomass")
        & n.generators.bus.isin(spatial.biomass.nodes)
    ]

    if not biomass_supply.empty:
        n.remove("Generator", biomass_supply)

    # Remove redundant cyclic stores created for conventional biomass supply.
    legacy_stores = (biomass_nodes + " Store").intersection(n.stores.index)
    legacy_stores = legacy_stores[
        n.stores.loc[legacy_stores, "carrier"].eq("biomass").to_numpy()
    ]

    if not legacy_stores.empty:
        n.remove("Store", legacy_stores)

    # Supply potentials are specified in TWh per optimization year.
    # Generator.e_sum_max limits weighted energy production in MWh.
    for carrier, potential in [
        ("solid biomass", biomass_pot_spatial),
        ("biogas", biogas_pot_spatial),
    ]:
        potential = potential[potential.gt(0)]

        if potential.empty:
            continue

        n.add(
            "Generator",
            potential.index,
            bus=potential.index,
            carrier=carrier,
            p_nom_extendable=True,
            marginal_cost=costs.at[carrier, "fuel"],
            e_sum_max=potential,
        )

    biomass_gen = "biomass EOP"
    n.add(
        "Link",
        spatial.nodes + " biomass EOP",
        bus0=spatial.biomass.nodes,
        bus1=spatial.nodes,
        # bus2="co2 atmosphere",
        marginal_cost=costs.at[biomass_gen, "efficiency"]
        * costs.at[biomass_gen, "VOM"],  # NB: VOM is per MWel
        # NB: fixed cost is per MWel
        capital_cost=costs.at[biomass_gen, "efficiency"]
        * costs.at[biomass_gen, "fixed"],
        p_nom_extendable="biomass EOP" in options["extendable_powerplant_links"],
        carrier=biomass_gen,
        efficiency=costs.at[biomass_gen, "efficiency"],
        # efficiency2=costs.at["solid biomass", "CO2 intensity"],
        lifetime=costs.at[biomass_gen, "lifetime"],
    )
    n.add(
        "Link",
        spatial.gas.biogas_to_gas,
        bus0=spatial.gas.biogas,
        bus1=spatial.gas.nodes,
        bus2="co2 atmosphere",
        carrier="biogas to gas",
        capital_cost=costs.loc["biogas upgrading", "fixed"],
        marginal_cost=costs.loc["biogas upgrading", "VOM"],
        efficiency2=-costs.at["gas", "CO2 intensity"],
        p_nom_extendable=True,
    )
    names = n.links.index[n.links.carrier.eq("biogas to gas")]
    n.links.loc[names, "sector"] = "fuel_supply"
    n.links.loc[names, "subsector"] = "biogas_upgrading"

    if options["biomass_transport"]:
        # TODO add biomass transport costs
        transport_costs = read_csv_nafix(
            snakemake.input.biomass_transport_costs,
            index_col=0,
            keep_default_na=False,
        ).squeeze()

        # Build biomass transport only between locations represented in the
        # spatial biomass topology.
        biomass_transport = create_network_topology(
            n,
            "biomass transport ",
            bidirectional=False,
        )

        biomass_bus_map = spatial.biomass.df["nodes"]

        valid_biomass_routes = biomass_transport["bus0"].isin(
            biomass_bus_map.index
        ) & biomass_transport["bus1"].isin(biomass_bus_map.index)

        if (~valid_biomass_routes).any():
            logger.warning(
                "Dropping %d biomass transport routes outside the spatial "
                "biomass topology:\n%s",
                (~valid_biomass_routes).sum(),
                biomass_transport.loc[
                    ~valid_biomass_routes,
                    ["bus0", "bus1"],
                ].to_string(),
            )

        biomass_transport = biomass_transport.loc[valid_biomass_routes]

        biomass_transport["bus0"] = biomass_transport["bus0"].map(biomass_bus_map)
        biomass_transport["bus1"] = biomass_transport["bus1"].map(biomass_bus_map)

        # costs
        countries_not_in_index = set(countries) - set(biomass_transport.index)
        if countries_not_in_index:
            logger.info(
                "No transport values found for {0}, using default value of {1}".format(
                    ", ".join(countries_not_in_index),
                    snakemake.params.sector_options["biomass_transport_default_cost"],
                )
            )

        bus0_costs = biomass_transport.bus0.apply(
            lambda x: transport_costs.get(
                x[:2], snakemake.params.sector_options["biomass_transport_default_cost"]
            )
        )
        bus1_costs = biomass_transport.bus1.apply(
            lambda x: transport_costs.get(
                x[:2], snakemake.params.sector_options["biomass_transport_default_cost"]
            )
        )
        biomass_transport["costs"] = pd.concat([bus0_costs, bus1_costs], axis=1).mean(
            axis=1
        )

        n.add(
            "Link",
            biomass_transport.index,
            bus0=biomass_transport["bus0"],
            bus1=biomass_transport["bus1"],
            p_nom_extendable=True,
            length=biomass_transport["length"],
            marginal_cost=biomass_transport["costs"] * biomass_transport["length"],
            capital_cost=1,
            carrier="solid biomass transport",
        )

    # AC buses with district heating
    urban_central = n.buses.index[n.buses.carrier == "urban central heat"]
    if not urban_central.empty and options["chp"]:
        urban_central = urban_central.str[: -len(" urban central heat")]

        key = "central solid biomass CHP"

        n.add(
            "Link",
            urban_central + " urban central solid biomass CHP",
            bus0=spatial.biomass.df.loc[urban_central, "nodes"].values,
            bus1=urban_central,
            bus2=urban_central + " urban central heat",
            carrier="urban central solid biomass CHP",
            p_nom_extendable=True,
            capital_cost=costs.at[key, "fixed"] * costs.at[key, "efficiency"],
            marginal_cost=costs.at[key, "VOM"],
            efficiency=costs.at[key, "efficiency"],
            efficiency2=costs.at[key, "efficiency-heat"],
            lifetime=costs.at[key, "lifetime"],
        )

        if snakemake.params.sector_options["cc"]:
            n.add(
                "Link",
                urban_central + " urban central solid biomass CHP CC",
                bus0=spatial.biomass.df.loc[urban_central, "nodes"].values,
                bus1=urban_central,
                bus2=urban_central + " urban central heat",
                bus3="co2 atmosphere",
                bus4=spatial.co2.df.loc[urban_central, "nodes"].values,
                carrier="urban central solid biomass CHP CC",
                p_nom_extendable=True,
                capital_cost=costs.at[key, "fixed"] * costs.at[key, "efficiency"]
                + costs.at["biomass CHP capture", "fixed"]
                * costs.at["solid biomass", "CO2 intensity"],
                marginal_cost=costs.at[key, "VOM"],
                efficiency=costs.at[key, "efficiency"]
                - costs.at["solid biomass", "CO2 intensity"]
                * (
                    costs.at["biomass CHP capture", "electricity-input"]
                    + costs.at["biomass CHP capture", "compression-electricity-input"]
                ),
                efficiency2=costs.at[key, "efficiency-heat"]
                + costs.at["solid biomass", "CO2 intensity"]
                * (
                    costs.at["biomass CHP capture", "heat-output"]
                    + costs.at["biomass CHP capture", "compression-heat-output"]
                    - costs.at["biomass CHP capture", "heat-input"]
                ),
                efficiency3=-costs.at["solid biomass", "CO2 intensity"]
                * costs.at["biomass CHP capture", "capture_rate"],
                efficiency4=costs.at["solid biomass", "CO2 intensity"]
                * costs.at["biomass CHP capture", "capture_rate"],
                lifetime=costs.at[key, "lifetime"],
            )
            biomass_chp_cc = urban_central + " urban central solid biomass CHP CC"
            n.links.loc[biomass_chp_cc, "sector"] = "power_and_heat_generation"
            n.links.loc[biomass_chp_cc, "subsector"] = "chp"


def warn_biomass_demand_shortfall(n: pypsa.Network) -> None:
    """Warn when fixed biomass demand exceeds the modeled resource potential."""
    biomass_buses = pd.Index(spatial.biomass.nodes).union(spatial.biomass.industry)
    loads = n.loads.index[n.loads.bus.isin(biomass_buses)]

    if loads.empty:
        return

    demand = (
        n.get_switchable_as_dense("Load", "p_set", inds=loads)
        .mul(n.snapshot_weightings.generators, axis=0)
        .sum()
    )
    supply = n.generators.loc[n.generators.carrier.eq("solid biomass"), "e_sum_max"]

    if demand.sum() > supply.sum():
        logger.warning(
            "Fixed solid biomass demand (%.2f TWh) exceeds the modeled "
            "resource potential (%.2f TWh).",
            demand.sum() / 1e6,
            supply.sum() / 1e6,
        )


def add_co2(n: pypsa.Network, costs: pd.DataFrame, co2_network: bool) -> None:
    """
    Add carbon carrier, its networks and storage units

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which the carbon carrier, its networks and storage units will be added.
    costs : pd.DataFrame
        DataFrame containing the costs for the carbon carrier, its networks and storage units.
    co2_network : bool
        Whether to add CO2 network components.

    Returns
    -------
    None
    """

    # minus sign because opposite to how fossil fuels used:
    # CH4 burning puts CH4 down, atmosphere up
    n.add("Carrier", "co2", co2_emissions=-1.0)

    # this tracks CO2 in the atmosphere
    n.add(
        "Bus",
        "co2 atmosphere",
        location="Earth",  # TODO Ignoed by pypsa check
        carrier="co2",
    )

    # can also be negative
    n.add(
        "Store",
        "co2 atmosphere",
        e_nom_extendable=True,
        e_min_pu=-1,
        carrier="co2",
        bus="co2 atmosphere",
    )

    # Captured CO2 is a transportable commodity, not a geological stock.
    n.add(
        "Bus",
        spatial.co2.nodes,
        location=spatial.co2.locations,
        carrier="co2 captured",
    )

    n.add(
        "Link",
        spatial.co2.vents,
        bus0=spatial.co2.nodes,
        bus1="co2 atmosphere",
        carrier="co2 vent",
        efficiency=1.0,
        p_nom_extendable=True,
    )
    names = n.links.index[n.links.carrier.eq("co2 vent")]
    n.links.loc[names, "sector"] = "carbon_management"
    n.links.loc[names, "subsector"] = "co2_release_to_atmosphere"

    # Geological storage can receive CO2 only through an irreversible Link.
    n.add(
        "Bus",
        spatial.co2.sequestration,
        location=spatial.co2.locations,
        carrier="co2 stored",
    )
    n.add(
        "Link",
        spatial.co2.injection,
        bus0=spatial.co2.nodes,
        bus1=spatial.co2.sequestration,
        carrier="CO2 sequestration",
        efficiency=1.0,
        p_nom_extendable=True,
        p_min_pu=0.0,
    )
    n.add(
        "Store",
        spatial.co2.sequestration,
        e_nom_extendable=True,
        e_nom_max=np.inf,
        e_cyclic=False,
        e_initial=0.0,
        capital_cost=options["co2_sequestration_cost"],
        carrier="co2 stored",
        bus=spatial.co2.sequestration,
    )

    if co2_network:

        logger.info("Adding CO2 network.")

        # Build CO2 pipelines only between locations represented in the
        # spatial CO2 topology.
        co2_links = create_network_topology(
            n,
            "CO2 pipeline ",
        )

        co2_bus_map = spatial.co2.df["nodes"]

        valid_co2_routes = co2_links["bus0"].isin(co2_bus_map.index) & co2_links[
            "bus1"
        ].isin(co2_bus_map.index)

        if (~valid_co2_routes).any():
            logger.warning(
                "Dropping %d CO2 pipeline routes outside the spatial CO2 "
                "topology:\n%s",
                (~valid_co2_routes).sum(),
                co2_links.loc[
                    ~valid_co2_routes,
                    ["bus0", "bus1"],
                ].to_string(),
            )

        co2_links = co2_links.loc[valid_co2_routes]

        co2_links["bus0"] = co2_links["bus0"].map(co2_bus_map)
        co2_links["bus1"] = co2_links["bus1"].map(co2_bus_map)

        cost_onshore = (
            (1 - co2_links.underwater_fraction)
            * costs.at["CO2 pipeline", "fixed"]
            * co2_links.length
        )
        cost_submarine = (
            co2_links.underwater_fraction
            * costs.at["CO2 submarine pipeline", "fixed"]
            * co2_links.length
        )
        capital_cost = cost_onshore + cost_submarine

        n.add(
            "Link",
            co2_links.index,
            bus0=co2_links["bus0"],
            bus1=co2_links["bus1"],
            p_min_pu=-1,
            p_nom_extendable=True,
            length=co2_links["length"].to_numpy(),
            capital_cost=capital_cost.to_numpy(),
            carrier="CO2 pipeline",
            lifetime=costs.at["CO2 pipeline", "lifetime"],
        )


def _country_for_nodes(n, nodes):
    """Return the country associated with network nodes."""
    nodes = pd.Index(nodes)

    countries = n.buses.loc[nodes, "country"].fillna("").astype(str).str.strip()

    if countries.eq("").any():
        missing = countries.index[countries.eq("")]
        raise ValueError(
            "Missing country information for buses: " + ", ".join(missing.astype(str))
        )

    return countries


def _add_country_emission_loads(
    n,
    emissions_by_node,
    name,
    carrier,
    sector,
    subsector="",
):
    """Add static or time-dependent atmospheric CO2 Loads aggregated by country."""
    if isinstance(emissions_by_node, pd.DataFrame):
        countries = _country_for_nodes(n, emissions_by_node.columns)
        emissions_by_country = emissions_by_node.T.groupby(countries).sum().T
        country_emissions = (
            (country, emissions_by_country[country])
            for country in emissions_by_country.columns
        )
    else:
        emissions_by_node = pd.Series(emissions_by_node, dtype=float)
        countries = _country_for_nodes(n, emissions_by_node.index)
        emissions_by_country = emissions_by_node.groupby(countries).sum()
        country_emissions = emissions_by_country.items()

    for country, emissions in country_emissions:
        load_name = f"{country} {name}"

        n.add(
            "Load",
            load_name,
            bus="co2 atmosphere",
            carrier=carrier,
            p_set=-emissions,
        )
        n.loads.loc[load_name, "country"] = country
        n.loads.loc[load_name, "sector"] = sector
        n.loads.loc[load_name, "subsector"] = subsector


def _get_bus_country(n, bus):
    """Return the country of a bus, falling back to its location bus."""
    if pd.isna(bus) or bus == "" or bus == "co2 atmosphere":
        return ""

    if bus not in n.buses.index:
        return ""

    country = n.buses.at[bus, "country"]
    country = "" if pd.isna(country) else str(country).strip()
    if country:
        return country

    location = n.buses.at[bus, "location"]
    if pd.isna(location) or location not in n.buses.index:
        return ""

    country = n.buses.at[location, "country"]
    return "" if pd.isna(country) else str(country).strip()


def _assign_sector_link_countries(n):
    """Assign country metadata to sector-tagged Links where unambiguous."""
    sector = (
        n.links.get(
            "sector",
            pd.Series("", index=n.links.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
    )

    if "country" not in n.links.columns:
        n.links["country"] = ""

    model_countries = n.buses["country"].fillna("").astype(str).str.strip()
    model_countries = pd.Index(model_countries[model_countries.ne("")].unique())

    bus_columns = sorted(
        [
            column
            for column in n.links.columns
            if column.startswith("bus") and column[3:].isdigit()
        ],
        key=lambda column: int(column[3:]),
    )

    unresolved = []

    for link_name in n.links.index[sector.ne("")]:
        country = n.links.at[link_name, "country"]
        country = "" if pd.isna(country) else str(country).strip()

        countries = {
            _get_bus_country(n, n.links.at[link_name, bus_column])
            for bus_column in bus_columns
        }
        countries.discard("")

        if len(countries) > 1:
            raise ValueError(
                "Could not uniquely determine country for sector Link "
                f"'{link_name}': {sorted(countries)}"
            )

        if country:
            if countries and country not in countries:
                raise ValueError(
                    f"Country metadata for sector Link '{link_name}' "
                    f"conflicts with connected buses: '{country}' vs "
                    f"{sorted(countries)}"
                )
            continue

        if countries:
            n.links.at[link_name, "country"] = next(iter(countries))
        elif len(model_countries) == 1:
            n.links.at[link_name, "country"] = model_countries[0]
        else:
            unresolved.append(link_name)

    if unresolved:
        logger.warning(
            "Could not assign country metadata to %d sector-tagged Links "
            "without country-specific buses in a multi-country network.",
            len(unresolved),
        )


def _assign_sector_generator_metadata(n):
    """Tag direct electricity Generator emissions, not upstream fuel supply."""
    electricity_buses = n.buses.index[n.buses.carrier.isin(["AC", "DC", "low voltage"])]
    emission_factor = n.generators.carrier.map(n.carriers.co2_emissions).fillna(0.0)
    names = n.generators.index[
        n.generators.bus.isin(electricity_buses) & emission_factor.ne(0)
    ]
    if names.empty:
        return

    n.generators.loc[names, "sector"] = "power_and_heat_generation"
    n.generators.loc[names, "subsector"] = "power"
    n.generators.loc[names, "country"] = n.generators.loc[names, "bus"].map(
        lambda bus: _get_bus_country(n, bus)
    )


def _assign_sector_load_countries(n):
    """Assign country metadata to sector-tagged Loads."""
    sector = (
        n.loads.get(
            "sector",
            pd.Series("", index=n.loads.index, dtype=object),
        )
        .fillna("")
        .astype(str)
        .str.strip()
    )

    if "country" not in n.loads.columns:
        n.loads["country"] = ""

    for load_name in n.loads.index[sector.ne("")]:
        country = n.loads.at[load_name, "country"]
        country = "" if pd.isna(country) else str(country).strip()

        # Keep explicitly assigned countries, e.g. aggregated CO2 emission loads.
        if country:
            continue

        bus = n.loads.at[load_name, "bus"]
        country = _get_bus_country(n, bus)

        if not country:
            raise ValueError(
                f"Could not determine country for sector Load '{load_name}' "
                f"from bus '{bus}'."
            )

        n.loads.at[load_name, "country"] = country


def add_aviation(
    n: pypsa.Network, costs: pd.DataFrame, energy_totals: pd.DataFrame, airports_fn: str
) -> None:
    """
    Add aviation demand and emissions to the sector network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which aviation demand and emissions will be added.
    costs : pd.DataFrame
        DataFrame containing the costs for aviation technologies.
    energy_totals : pd.DataFrame
        DataFrame containing energy total values for different sectors.
    airports_fn : str
        File path to the airports data file.

    Returns
    -------
    None
    """
    # Load data required for aviation and navigation
    # TODO follow the same structure as land transport and heat

    all_aviation = ["total international aviation", "total domestic aviation"]

    aviation_demand = energy_totals.loc[countries, all_aviation].sum(axis=1)

    airports = read_csv_nafix(airports_fn, keep_default_na=False)
    airports = airports[airports.country.isin(countries)]

    gadm_layer_id = snakemake.params.gadm_layer_id

    # Map airports location to gadm location
    airports = locate_bus(
        airports,
        countries,
        gadm_layer_id,
        snakemake.input.shapes_path,
        snakemake.params.alternative_clustering,
    ).set_index("gadm_{}".format(gadm_layer_id))

    ind = pd.DataFrame(n.buses.index[n.buses.carrier == "AC"])

    ind = ind.set_index(n.buses.index[n.buses.carrier == "AC"])
    airport_demand = airports["country"].map(aviation_demand).astype(float)
    airports["p_set"] = airports["fraction"] * airport_demand * 1e6 / 8760

    airports = pd.concat([airports, ind])

    # airports = airports.fillna(0)

    airports = airports.groupby(airports.index).sum()
    n.add(
        "Load",
        spatial.nodes,
        suffix=" kerosene for aviation",
        bus=spatial.oil.nodes,
        carrier="kerosene for aviation",
        p_set=airports["p_set"],
    )

    airport_country = _country_for_nodes(n, airports.index)

    if snakemake.params.sector_options["international_bunkers"]:
        co2_by_node = airports["p_set"] * costs.at["oil", "CO2 intensity"]
    else:
        domestic_to_total = energy_totals["total domestic aviation"] / (
            energy_totals["total international aviation"]
            + energy_totals["total domestic aviation"]
        )
        co2_by_node = (
            airports["p_set"]
            * airport_country.map(domestic_to_total)
            * costs.at["oil", "CO2 intensity"]
        )

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="aviation oil emissions",
        carrier="oil emissions",
        sector="transport",
        subsector="non_road_aviation",
    )


def h2_hc_conversions(n: pypsa.Network, costs: pd.DataFrame) -> None:
    """
    function to add the conversion technologies between H2 and hydrocarbons

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which the conversion technologies will be added.
    costs : pd.DataFrame
        DataFrame containing the costs for the conversion technologies.

    Returns
    -------
    None
    """
    if options["methanation"]:
        n.add(
            "Link",
            spatial.nodes,
            suffix=" Sabatier",
            bus0=spatial.nodes + " H2",
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            p_nom_extendable=True,
            carrier="Sabatier",
            efficiency=costs.at["methanation", "efficiency"],
            efficiency2=-costs.at["methanation", "efficiency"]
            * costs.at["gas", "CO2 intensity"],
            # costs given per kW_gas
            capital_cost=costs.at["methanation", "fixed"]
            * costs.at["methanation", "efficiency"],
            lifetime=costs.at["methanation", "lifetime"],
        )

    if options["helmeth"]:
        n.add(
            "Link",
            spatial.nodes,
            suffix=" helmeth",
            bus0=spatial.nodes,
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            carrier="helmeth",
            p_nom_extendable=True,
            efficiency=costs.at["helmeth", "efficiency"],
            efficiency2=-costs.at["helmeth", "efficiency"]
            * costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["helmeth", "fixed"],
            lifetime=costs.at["helmeth", "lifetime"],
        )


def add_shipping(
    n: pypsa.Network, costs: pd.DataFrame, energy_totals: pd.DataFrame, ports_fn: str
) -> None:
    """
    Add shipping technologies to the sector model

    Parameters
    ----------
    n: pypsa.Network
        PyPSA Network to which the shipping technologies will be added
    costs: pd.DataFrame
        DataFrame containing the costs for the shipping technologies
    energy_totals: pd.DataFrame
        DataFrame containing energy total values for different sectors
    ports_fn: str
        File path to the ports data file

    Returns
    -------
    None
    """
    ports = read_csv_nafix(ports_fn, index_col=None, keep_default_na=False).squeeze()
    ports = ports[ports.country.isin(countries)]

    gadm_layer_id = snakemake.params.gadm_layer_id

    all_navigation = ["total international navigation", "total domestic navigation"]

    navigation_demand = energy_totals.loc[countries, all_navigation].sum(axis=1)

    efficiency = (
        options["shipping_average_efficiency"] / costs.at["fuel cell", "efficiency"]
    )

    # check whether item depends on investment year
    shipping_hydrogen_share = get(
        options["shipping_hydrogen_share"], demand_sc + "_" + str(investment_year)
    )

    # TODO: verify and check ability to generalize with/without GADM shapes
    ports = locate_bus(
        ports,
        countries,
        gadm_layer_id,
        snakemake.input.shapes_path,
        snakemake.params.alternative_clustering,
    ).set_index("gadm_{}".format(gadm_layer_id))

    ind = pd.DataFrame(n.buses.index[n.buses.carrier == "AC"])
    ind = ind.set_index(n.buses.index[n.buses.carrier == "AC"])

    port_demand = ports["country"].map(navigation_demand).astype(float)
    ports["p_set"] = (
        shipping_hydrogen_share
        * ports["fraction"]
        * port_demand
        * efficiency
        * 1e6
        / 8760
        # TODO double check the use of efficiency
    )  # TODO use real data here

    # map the country demand per port before aggregating to nodes, since
    # summing the "country" column joins the codes (e.g. "EGEG")
    ports["navigation_p_set"] = ports["fraction"] * port_demand * 1e6 / 8760

    ports = pd.concat([ports, ind]).drop(["Bus", "name"], axis=1, errors="ignore")

    # ports = ports.fillna(0.0)
    ports = ports.groupby(ports.index).sum()

    if options["shipping_hydrogen_liquefaction"]:
        n.add(
            "Bus",
            spatial.nodes,
            suffix=" H2 liquid",
            carrier="H2 liquid",
            location=spatial.nodes,
        )

        # link the H2 supply to liquified H2
        n.add(
            "Link",
            spatial.nodes + " H2 liquefaction",
            bus0=spatial.nodes + " H2",
            bus1=spatial.nodes + " H2 liquid",
            carrier="H2 liquefaction",
            efficiency=costs.at["H2 liquefaction", "efficiency"],
            capital_cost=costs.at["H2 liquefaction", "fixed"],
            p_nom_extendable=True,
            lifetime=costs.at["H2 liquefaction", "lifetime"],
        )

        shipping_bus = spatial.nodes + " H2 liquid"
    else:
        shipping_bus = spatial.nodes + " H2"

    if not (
        snakemake.params.h2_policy["is_reference"]
        and snakemake.params.h2_policy["remove_h2_load"]
    ):
        n.add(
            "Load",
            spatial.nodes,
            suffix=" H2 for shipping",
            bus=shipping_bus,
            carrier="H2 for shipping",
            p_set=ports["p_set"],
        )

    if shipping_hydrogen_share < 1:
        shipping_oil_share = 1 - shipping_hydrogen_share

        ports["p_set"] = shipping_oil_share * ports["navigation_p_set"]

        n.add(
            "Load",
            spatial.nodes,
            suffix=" shipping oil",
            bus=spatial.oil.nodes,
            carrier="shipping oil",
            p_set=ports["p_set"],
        )

        port_country = _country_for_nodes(n, ports.index)

        if snakemake.params.sector_options["international_bunkers"]:
            co2_by_node = ports["p_set"] * costs.at["oil", "CO2 intensity"]
        else:
            domestic_to_total = energy_totals["total domestic navigation"] / (
                energy_totals["total domestic navigation"]
                + energy_totals["total international navigation"]
            )
            co2_by_node = (
                ports["p_set"]
                * port_country.map(domestic_to_total)
                * costs.at["oil", "CO2 intensity"]
            )

        _add_country_emission_loads(
            n,
            co2_by_node,
            name="shipping oil emissions",
            carrier="shipping oil emissions",
            sector="transport",
            subsector="non_road_shipping",
        )

    if "oil" not in n.buses.carrier.unique():
        n.add("Bus", spatial.oil.nodes, location=spatial.oil.locations, carrier="oil")
    if "oil" not in n.stores.carrier.unique():
        # could correct to e.g. 0.001 EUR/kWh * annuity and O&M
        n.add(
            "Store",
            [oil_bus + " Store" for oil_bus in spatial.oil.nodes],
            bus=spatial.oil.nodes,
            e_nom_extendable=True,
            e_cyclic=True,
            carrier="oil",
        )

    if "oil" not in n.generators.carrier.unique():
        n.add(
            "Generator",
            spatial.oil.nodes,
            bus=spatial.oil.nodes,
            p_nom_extendable=True,
            carrier="oil",
            marginal_cost=costs.at["oil", "fuel"],
        )


def add_industry(
    n: pypsa.Network, costs: pd.DataFrame, industrial_demand_fn: str
) -> None:
    """
    Add industrial technologies and industrial demands to the sector network

    Parameters
    ----------
    n: pypsa.Network
        PyPSA Network to which industrial demands will be added
    costs: pd.DataFrame
        DataFrame containing the costs for industrial technologies
    industrial_demand_fn: str
        File path to the industrial demand data file

    Returns
    -------
    None
    """
    logger.info("adding industrial demand")

    # Load industry demand data
    industrial_demand = read_csv_nafix(
        industrial_demand_fn, index_col=0, header=0
    )  # * 1e6

    # 1e6 to convert TWh to MWh

    # Add carrier Biomass

    n.add(
        "Bus",
        spatial.biomass.industry,
        location=spatial.biomass.locations,
        carrier="solid biomass for industry",
    )

    if options["biomass_transport"]:
        p_set = (
            industrial_demand.loc[spatial.biomass.locations, "solid biomass"].rename(
                index=lambda x: x + " solid biomass for industry"
            )
            / 8760
        )
    else:
        p_set = industrial_demand["solid biomass"].sum() / 8760

    n.add(
        "Load",
        spatial.biomass.industry,
        bus=spatial.biomass.industry,
        carrier="solid biomass for industry",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.biomass.industry,
        bus0=spatial.biomass.nodes,
        bus1=spatial.biomass.industry,
        carrier="solid biomass for industry",
        p_nom_extendable=True,
        efficiency=1.0,
    )
    if snakemake.params.sector_options["cc"]:
        n.add(
            "Link",
            spatial.biomass.industry_cc,
            bus0=spatial.biomass.nodes,
            bus1=spatial.biomass.industry,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            carrier="solid biomass for industry CC",
            p_nom_extendable=True,
            capital_cost=costs.at["cement capture", "fixed"]
            * costs.at["solid biomass", "CO2 intensity"],
            efficiency=0.9,  # TODO: make config option
            efficiency2=-costs.at["solid biomass", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            efficiency3=costs.at["solid biomass", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            lifetime=costs.at["cement capture", "lifetime"],
        )
        n.links.loc[spatial.biomass.industry_cc, "sector"] = "industry"
        n.links.loc[spatial.biomass.industry_cc, "subsector"] = ""

    # CARRIER = FOSSIL GAS

    # nodes = pop_layout.index

    # industrial_demand['TWh/a (MtCO2/a)'] = industrial_demand['TWh/a (MtCO2/a)'].apply(
    #     lambda cocode: two_2_three_digits_country(cocode[:2]) + "." + cocode[3:])

    # industrial_demand.set_index("TWh/a (MtCO2/a)", inplace=True)

    # n.add("Bus", "gas for industry", location="Earth", carrier="gas for industry")
    n.add(
        "Bus",
        spatial.gas.industry,
        location=spatial.gas.locations,
        carrier="gas for industry",
    )

    gas_demand = industrial_demand.loc[spatial.nodes, "gas"] / 8760.0

    if options["gas"]["spatial_gas"]:
        spatial_gas_demand = gas_demand.rename(index=lambda x: x + " gas for industry")
    else:
        spatial_gas_demand = gas_demand.sum()

    n.add(
        "Load",
        spatial.gas.industry,
        bus=spatial.gas.industry,
        carrier="gas for industry",
        p_set=spatial_gas_demand,
    )

    n.add(
        "Link",
        spatial.gas.industry,
        bus0=spatial.gas.nodes,
        bus1=spatial.gas.industry,
        bus2="co2 atmosphere",
        carrier="gas for industry",
        p_nom_extendable=True,
        efficiency=1.0,
        efficiency2=costs.at["gas", "CO2 intensity"],
    )
    n.links.loc[spatial.gas.industry, "sector"] = "industry"
    n.links.loc[spatial.gas.industry, "subsector"] = ""

    if snakemake.params.sector_options["cc"]:
        n.add(
            "Link",
            spatial.gas.industry_cc,
            bus0=spatial.gas.nodes,
            bus1=spatial.gas.industry,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            carrier="gas for industry CC",
            p_nom_extendable=True,
            capital_cost=costs.at["cement capture", "fixed"]
            * costs.at["gas", "CO2 intensity"],
            efficiency=0.9,
            efficiency2=costs.at["gas", "CO2 intensity"]
            * (1 - costs.at["cement capture", "capture_rate"]),
            efficiency3=costs.at["gas", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            lifetime=costs.at["cement capture", "lifetime"],
        )
        n.links.loc[spatial.gas.industry_cc, "sector"] = "industry"
        n.links.loc[spatial.gas.industry_cc, "subsector"] = ""

    #################################################### CARRIER = COAL

    # Ensure coal supply is available even without coal-fired power plants.
    add_carrier_buses(n, "coal")

    # Coal emissions are explicitly represented by Links to the atmosphere.
    n.carriers.loc["coal", "co2_emissions"] = 0.0

    n.add(
        "Bus",
        spatial.coal.industry,
        location=spatial.coal.locations,
        carrier="coal for industry",
    )

    coal_demand = industrial_demand.loc[spatial.nodes, "coal"] / 8760.0

    if options["coal"]["spatial_coal"]:
        coal_demand = coal_demand.rename(index=lambda node: node + " coal for industry")
    else:
        coal_demand = coal_demand.sum()

    n.add(
        "Load",
        spatial.coal.industry,
        bus=spatial.coal.industry,
        carrier="coal for industry",
        p_set=coal_demand,
    )

    n.add(
        "Link",
        spatial.coal.industry,
        bus0=spatial.coal.nodes,
        bus1=spatial.coal.industry,
        bus2="co2 atmosphere",
        carrier="coal for industry",
        p_nom_extendable=True,
        efficiency=1.0,
        efficiency2=costs.at["coal", "CO2 intensity"],
        sector="industry",
    )
    # Subsector allocation requires detailed industrial demand (PR #2040).

    #################################################### CARRIER = HYDROGEN

    if not (
        snakemake.params.h2_policy["is_reference"]
        and snakemake.params.h2_policy["remove_h2_load"]
    ):
        n.add(
            "Load",
            spatial.nodes,
            suffix=" H2 for industry",
            bus=spatial.nodes + " H2",
            carrier="H2 for industry",
            p_set=industrial_demand["hydrogen"] / 8760,
        )

    # CARRIER = LIQUID HYDROCARBONS
    n.add(
        "Load",
        spatial.nodes,
        suffix=" naphtha for industry",
        bus=spatial.oil.nodes,
        carrier="naphtha for industry",
        p_set=industrial_demand.loc[spatial.nodes, "oil"] / 8760,
    )

    #     #NB: CO2 gets released again to atmosphere when plastics decay or kerosene is burned
    #     #except for the process emissions when naphtha is used for petrochemicals, which can be captured with other industry process emissions
    #     #tco2 per hour
    # TODO kerosene for aviation should be added too but in the right func.
    # check land transport

    oil_loads = spatial.nodes + " naphtha for industry"
    co2_by_node = (
        pd.Series(
            n.loads.loc[oil_loads, "p_set"].to_numpy(),
            index=spatial.nodes,
        )
        * costs.at["oil", "CO2 intensity"]
    )

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="industry oil emissions",
        carrier="industry oil emissions",
        sector="industry",
    )

    ########################################################### CARRIER = HEAT
    # TODO simplify bus expression
    n.add(
        "Load",
        spatial.nodes,
        suffix=" low-temperature heat for industry",
        bus=[
            (
                node + " urban central heat"
                if node + " urban central heat" in n.buses.index
                else node + " services urban decentral heat"
            )
            for node in spatial.nodes
        ],
        carrier="low-temperature heat for industry",
        p_set=industrial_demand.loc[spatial.nodes, "low-temperature heat"] / 8760,
    )

    ################################################## CARRIER = ELECTRICITY

    #     # remove today's industrial electricity demand by scaling down total electricity demand
    for ct in n.buses.country.dropna().unique():
        # TODO map onto n.bus.country
        # TODO make sure to check this one, should AC have carrier pf "electricity"?
        loads_i = n.loads.index[
            (n.loads.index.str[:2] == ct) & (n.loads.carrier == "AC")
        ]
        if n.loads_t.p_set.columns.intersection(loads_i).empty:
            continue

    industrial_elec = industrial_demand["electricity"] / 8760

    n.add(
        "Load",
        spatial.nodes,
        suffix=" industry electricity",
        bus=spatial.nodes,
        carrier="industry electricity",
        p_set=industrial_elec.loc[spatial.nodes],
    )

    process_node_country = _country_for_nodes(n, spatial.nodes)
    process_emissions_by_country = (
        industrial_demand.loc[spatial.nodes, "process emissions"]
        .groupby(process_node_country)
        .sum()
        / 8760
    )

    process_countries = pd.Index(process_emissions_by_country.index)
    process_buses = process_countries + " process emissions"

    n.add(
        "Bus",
        process_buses,
        location=process_countries,
        carrier="process emissions",
    )
    n.buses.loc[process_buses, "country"] = process_countries.to_numpy()

    n.add(
        "Load",
        process_buses,
        bus=process_buses,
        carrier="process emissions",
        p_set=-process_emissions_by_country.to_numpy(),
    )

    n.add(
        "Link",
        process_buses,
        bus0=process_buses,
        bus1="co2 atmosphere",
        carrier="process emissions",
        p_nom_extendable=True,
        efficiency=1.0,
    )
    n.links.loc[process_buses, "sector"] = "industry_process_emissions"
    n.links.loc[process_buses, "subsector"] = ""

    # assume enough local waste heat for CC
    if snakemake.params.sector_options["cc"]:
        if options["co2_network"]:
            co2_location_country = _country_for_nodes(n, spatial.co2.locations)
            process_cc_links = spatial.co2.locations + " process emissions CC"
            process_cc_bus0 = (co2_location_country + " process emissions").to_numpy()
            process_cc_bus2 = spatial.co2.nodes
        else:
            process_cc_links = process_countries + " process emissions CC"
            process_cc_bus0 = process_buses
            process_cc_bus2 = spatial.co2.nodes[0]

        n.add(
            "Link",
            process_cc_links,
            bus0=process_cc_bus0,
            bus1="co2 atmosphere",
            bus2=process_cc_bus2,
            carrier="process emissions CC",
            p_nom_extendable=True,
            capital_cost=costs.at["cement capture", "fixed"],
            efficiency=1 - costs.at["cement capture", "capture_rate"],
            efficiency2=costs.at["cement capture", "capture_rate"],
            lifetime=costs.at["cement capture", "lifetime"],
        )
        n.links.loc[process_cc_links, "sector"] = "industry_process_emissions"
        n.links.loc[process_cc_links, "subsector"] = ""


def add_ammonia(
    n: pypsa.Network, costs: pd.DataFrame, industrial_demand_fn: str
) -> None:
    """
    Add conventional Haber-Bosch ammonia production and demand to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which ammonia production and demand will be added.
    costs : pd.DataFrame
        DataFrame containing cost information for ammonia production technologies.
    industrial_demand_fn : str
        Path to the industrial demand CSV file. Must contain an 'ammonia'
        column in MWh/year, indexed by spatial nodes.

    Returns
    -------
    None
    """
    industrial_demand = pd.read_csv(industrial_demand_fn, index_col=0, header=0)

    logger.info("Adding conventional Haber-Bosch ammonia industry")

    if "NH3" not in n.carriers.index:
        n.add("Carrier", "NH3", co2_emissions=0)

    n.add(
        "Bus",
        spatial.ammonia.nodes,
        location=spatial.ammonia.locations,
        carrier="NH3",
    )

    # Define ammonia demand
    n.add(
        "Load",
        spatial.nodes,
        suffix=" NH3",
        bus=spatial.ammonia.nodes,
        carrier="NH3",
        p_set=industrial_demand.loc[spatial.nodes, "ammonia"] / 8760,
    )

    # Define Haber-Bosch
    n.add(
        "Link",
        spatial.nodes,
        suffix=" Haber-Bosch",
        bus0=spatial.nodes + " H2",
        bus1=spatial.ammonia.nodes,
        bus2=spatial.nodes,
        carrier="Haber-Bosch",
        p_nom_extendable=True,
        efficiency=1 / costs.at["Haber-Bosch", "hydrogen-input"],
        efficiency2=-costs.at["Haber-Bosch", "electricity-input"]
        / costs.at["Haber-Bosch", "hydrogen-input"],
        capital_cost=costs.at["Haber-Bosch", "fixed"]
        / costs.at["Haber-Bosch", "hydrogen-input"],  # costs are per MWh_NH3
        marginal_cost=costs.at["Haber-Bosch", "VOM"]
        / costs.at["Haber-Bosch", "hydrogen-input"],
        lifetime=costs.at["Haber-Bosch", "lifetime"],
    )

    # Ammonia cracker (NH3 to H2)
    n.add(
        "Link",
        spatial.nodes,
        suffix=" ammonia cracker",
        bus0=spatial.ammonia.nodes,
        bus1=spatial.nodes + " H2",
        carrier="ammonia cracker",
        p_nom_extendable=True,
        efficiency=1 / costs.at["Ammonia cracker", "ammonia-input"],
        capital_cost=costs.at["Ammonia cracker", "fixed"]
        / costs.at["Ammonia cracker", "ammonia-input"],  # costs are per MWh_H2
        lifetime=costs.at["Ammonia cracker", "lifetime"],
    )

    # Ammonia liquid storage (incl. liquefaction)
    n.add(
        "Store",
        spatial.ammonia.nodes,
        suffix=" ammonia store",
        bus=spatial.ammonia.nodes,
        carrier="ammonia store",
        e_nom_extendable=True,
        e_cyclic=True,
        capital_cost=costs.at["NH3 (l) storage tank incl. liquefaction", "fixed"],
        lifetime=costs.at["NH3 (l) storage tank incl. liquefaction", "lifetime"],
    )


def get(item, investment_year=None):
    """
    Check whether item depends on investment year.
    """
    if isinstance(item, dict):
        return item[investment_year]
    else:
        return item


"""
Missing data:
 - transport
 - aviation data
 - nodal_transport_data
 - cycling_shift
 - dsm_profile
 - avail_profile
"""


def align_temporal_profile(
    profile: pd.DataFrame,
    snapshots: pd.Index,
    aggregation: str,
) -> pd.DataFrame:
    """
    Align a temporal profile to the network snapshots.

    Profiles at a finer regular resolution are aggregated before being
    reindexed. Mismatched irregular snapshots raise an error instead of being
    silently sampled.
    """
    if profile.index.equals(snapshots):
        return profile

    if not isinstance(profile.index, pd.DatetimeIndex) or not isinstance(
        snapshots, pd.DatetimeIndex
    ):
        raise ValueError("Cannot align temporal profiles with non-datetime snapshots.")

    target_frequency = snapshots.freqstr

    if target_frequency is None and len(snapshots) >= 3:
        target_frequency = pd.infer_freq(snapshots)

    if target_frequency is None:
        raise ValueError(
            "Cannot infer the network snapshot frequency required "
            "to align temporal profiles."
        )

    resampler = profile.resample(
        target_frequency,
        origin=snapshots[0],
        label="left",
        closed="left",
    )

    if aggregation == "mean":
        aligned = resampler.mean()
    elif aggregation == "max":
        aligned = resampler.max()
    else:
        raise ValueError(f"Unsupported temporal-profile aggregation: {aggregation}")

    missing_snapshots = snapshots.difference(aligned.index)

    if not missing_snapshots.empty:
        raise ValueError(
            "Temporal profiles do not cover all network snapshots. "
            f"Missing: {missing_snapshots.tolist()}"
        )

    return aligned.reindex(snapshots)


def road_transport_service_factor(ice_share, electric_share, fuel_cell_share, options):
    """Convert projected final road energy into equivalent transport demand."""
    shares = np.array([ice_share, electric_share, fuel_cell_share])
    efficiencies = np.array(
        [
            options["transport_internal_combustion_efficiency"],
            options["bev_charge_efficiency"],
            options["transport_fuel_cell_efficiency"],
        ]
    )

    if (
        not np.isfinite(shares).all()
        or (shares < 0).any()
        or not np.isclose(shares.sum(), 1.0)
    ):
        raise ValueError("Invalid land transport technology shares.")

    if (
        not np.isfinite(efficiencies).all()
        or (efficiencies <= 0).any()
        or (efficiencies > 1).any()
    ):
        raise ValueError("Land transport efficiencies must be in (0, 1].")

    return 1.0 / (shares / efficiencies).sum()


def add_land_transport(
    n: pypsa.Network,
    costs: pd.DataFrame,
    transport_fn: str,
    avail_profile_fn: str,
    dsm_profile_fn: str,
    nodal_transport_data_fn: str,
) -> None:
    """
    Function to add land transport to network.

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which land transport will be added.
    costs: pd.DataFrame
        DataFrame containing cost information for land transport technologies.
    transport_fn: str
        File path to the transport demand data file.
    avail_profile_fn: str
        File path to the availability profile data file for electric vehicles.
    dsm_profile_fn: str
        File path to the demand-side management profile data file for electric vehicles.
    nodal_transport_data_fn: str
        File path to the nodal transport data file containing information such as the number of cars.

    Returns
    -------
    None
    """
    # Get the data required for land transport
    # TODO Leon, This contains transport demand, right? if so let's change it to transport_demand?
    transport = read_csv_nafix(
        transport_fn,
        index_col=0,
        parse_dates=True,
    ).reindex(columns=spatial.nodes, fill_value=0.0)

    avail_profile = read_csv_nafix(
        avail_profile_fn,
        index_col=0,
        parse_dates=True,
    )

    dsm_profile = read_csv_nafix(
        dsm_profile_fn,
        index_col=0,
        parse_dates=True,
    )

    transport = align_temporal_profile(
        transport,
        n.snapshots,
        aggregation="mean",
    )

    avail_profile = align_temporal_profile(
        avail_profile,
        n.snapshots,
        aggregation="mean",
    )

    dsm_profile = align_temporal_profile(
        dsm_profile,
        n.snapshots,
        aggregation="max",
    )

    nodal_transport_data = read_csv_nafix(
        nodal_transport_data_fn,
        index_col=0,
    )
    # TODO nodal_transport_data only includes no. of cars, change name to something descriptive?
    # TODO options?

    logger.info("adding land transport")

    if options["dynamic_transport"]["enable"] == False:
        fuel_cell_share = get(
            options["land_transport_fuel_cell_share"],
            demand_sc + "_" + str(investment_year),
        )
        electric_share = get(
            options["land_transport_electric_share"],
            demand_sc + "_" + str(investment_year),
        )

    elif options["dynamic_transport"]["enable"] == True:
        fuel_cell_share = options["dynamic_transport"][
            "land_transport_fuel_cell_share"
        ][snakemake.wildcards.opts]
        electric_share = options["dynamic_transport"]["land_transport_electric_share"][
            snakemake.wildcards.opts
        ]

    ice_share = 1 - fuel_cell_share - electric_share

    logger.info("FCEV share: {}".format(fuel_cell_share))
    logger.info("EV share: {}".format(electric_share))
    logger.info("ICEV share: {}".format(ice_share))

    assert ice_share >= 0, "Error, more FCEV and EV share than 1."

    # Replace the ICE reference conversion with the scenario fleet efficiency.
    # Custom transport demand is already expressed as equivalent service demand.
    if not snakemake.config["custom_data"]["transport_demand"]:
        fleet_efficiency = road_transport_service_factor(
            ice_share, electric_share, fuel_cell_share, options
        )
        transport *= (
            fleet_efficiency / options["transport_internal_combustion_efficiency"]
        )

    # Nodes are already defined, remove it from here
    # nodes = pop_layout.index

    if electric_share > 0:
        n.add("Carrier", "Li ion")

        n.add(
            "Bus",
            spatial.nodes,
            location=spatial.nodes,
            suffix=" EV battery",
            carrier="Li ion",
            x=n.buses.loc[list(spatial.nodes)].x.values,
            y=n.buses.loc[list(spatial.nodes)].y.values,
        )

        p_set = (
            electric_share
            * (
                transport[spatial.nodes]
                + cycling_shift(transport[spatial.nodes], 1)
                + cycling_shift(transport[spatial.nodes], 2)
            )
            / 3
        )

        n.add(
            "Load",
            spatial.nodes,
            suffix=" land transport EV",
            bus=spatial.nodes + " EV battery",
            carrier="land transport EV",
            p_set=p_set.loc[n.snapshots],
        )

        p_nom = (
            nodal_transport_data["number cars"]
            * options.get("bev_charge_rate", 0.011)
            * electric_share
        )

        n.add(
            "Link",
            spatial.nodes,
            suffix=" BEV charger",
            bus0=spatial.nodes,
            bus1=spatial.nodes + " EV battery",
            p_nom=p_nom,
            carrier="BEV charger",
            p_max_pu=avail_profile[spatial.nodes].loc[n.snapshots],
            efficiency=options.get("bev_charge_efficiency", 0.9),
            # These were set non-zero to find LU infeasibility when availability = 0.25
            # p_nom_extendable=True,
            # p_nom_min=p_nom,
            # capital_cost=1e6,  #i.e. so high it only gets built where necessary
        )

    if electric_share > 0 and options["v2g"]:
        n.add(
            "Link",
            spatial.nodes,
            suffix=" V2G",
            bus1=spatial.nodes,
            bus0=spatial.nodes + " EV battery",
            p_nom=p_nom,
            carrier="V2G",
            p_max_pu=avail_profile[spatial.nodes].loc[n.snapshots],
            efficiency=options.get("bev_charge_efficiency", 0.9),
        )

    if electric_share > 0 and options["bev_dsm"]:
        e_nom = (
            nodal_transport_data["number cars"]
            * options.get("bev_energy", 0.05)
            * options["bev_availability"]
            * electric_share
        )

        n.add(
            "Store",
            spatial.nodes,
            suffix=" EV battery storage",
            bus=spatial.nodes + " EV battery",
            carrier="EV battery storage",
            e_cyclic=True,
            e_nom=e_nom,
            e_max_pu=1,
            e_min_pu=dsm_profile[spatial.nodes].loc[n.snapshots],
        )

    if fuel_cell_share > 0:
        if not (
            snakemake.params.h2_policy["is_reference"]
            and snakemake.params.h2_policy["remove_h2_load"]
        ):
            n.add(
                "Load",
                spatial.nodes,
                suffix=" land transport fuel cell",
                bus=spatial.nodes + " H2",
                carrier="land transport fuel cell",
                p_set=fuel_cell_share
                / options["transport_fuel_cell_efficiency"]
                * transport[spatial.nodes].loc[n.snapshots],
            )

    if ice_share > 0:
        if "oil" not in n.buses.carrier.unique():
            n.add(
                "Bus", spatial.oil.nodes, location=spatial.oil.locations, carrier="oil"
            )
        ice_efficiency = options["transport_internal_combustion_efficiency"]

        n.add(
            "Load",
            spatial.nodes,
            suffix=" land transport oil",
            bus=spatial.oil.nodes,
            carrier="land transport oil",
            p_set=ice_share
            / ice_efficiency
            * transport[spatial.nodes].loc[n.snapshots],
        )

        co2_by_node = (
            ice_share
            / ice_efficiency
            * transport[spatial.nodes]
            * costs.at["oil", "CO2 intensity"]
        )

        _add_country_emission_loads(
            n,
            co2_by_node,
            name="land transport oil emissions",
            carrier="land transport oil emissions",
            sector="transport",
            subsector="road_transport",
        )


def create_nodes_for_heat_sector(district_heat_share: pd.DataFrame) -> tuple:
    """
    Create nodes for the heat sector based on population layout and district heating share.

    Parameters
    ----------
    district_heat_share : pd.DataFrame
        DataFrame containing the share of district heating at each node.

    Returns
    -------
    h_nodes : dict
        Dictionary containing the nodes for each heat sector.
    dist_fraction_node : pd.Series
        Series containing the district heating share at each node.
    urban_fraction : pd.Series
        Series containing the urban fraction at each node.
    """
    # TODO pop_layout

    # rural are areas with low heating density and individual heating
    # urban are areas with high heating density
    # urban can be split into district heating (central) and individual heating (decentral)

    ct_urban = pop_layout.urban.groupby(pop_layout.ct).sum()
    # distribution of urban population within a country
    pop_layout["urban_ct_fraction"] = pop_layout.urban / pop_layout.ct.map(ct_urban.get)

    sectors = ["residential", "services"]

    h_nodes = {}
    urban_fraction = pop_layout.urban / pop_layout[["rural", "urban"]].sum(axis=1)

    for sector in sectors:
        h_nodes[sector + " rural"] = pop_layout.index
        h_nodes[sector + " urban decentral"] = pop_layout.index

    # maximum potential of urban demand covered by district heating
    central_fraction = options["district_heating"]["potential"]
    # district heating share at each node
    dist_fraction_node = (
        district_heat_share["district heat share"]
        * pop_layout["urban_ct_fraction"]
        / pop_layout["fraction"]
    )
    h_nodes["urban central"] = dist_fraction_node.index
    # if district heating share larger than urban fraction -> set urban
    # fraction to district heating share
    urban_fraction = pd.concat([urban_fraction, dist_fraction_node], axis=1).max(axis=1)
    # difference of max potential and today's share of district heating
    diff = (urban_fraction * central_fraction) - dist_fraction_node
    progress = get(options["district_heating"]["progress"], investment_year)
    dist_fraction_node += diff * progress
    # logger.info(
    #     "The current district heating share compared to the maximum",
    #     f"possible is increased by a progress factor of\n{progress}",
    #     "resulting in a district heating share of",  # "\n{dist_fraction_node}", #TODO fix district heat share
    # )

    return h_nodes, dist_fraction_node, urban_fraction


def add_heat(
    n: pypsa.Network,
    costs: pd.DataFrame,
    heat_demand_fn: str,
    solar_thermal_fn: str,
    gshp_cop_fn: str,
    ashp_cop_fn: str,
    district_heat_share_fn: str,
) -> None:
    """
    Add heat sector to the network

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which the heat sector will be added.
    costs: pd.DataFrame
        DataFrame containing cost information for heat sector technologies.
    heat_demand_fn: str
        File path to the heat demand data file.
    solar_thermal_fn: str
        File path to the solar thermal availability profiles data file.
    gshp_cop_fn: str
        File path to the ground-sourced heat pump coefficient of performance data file.
    ashp_cop_fn: str
        File path to the air-sourced heat pump coefficient of performance data file.
    district_heat_share_fn: str
        File path to the district heating share data file.

    Returns
    -------
    None
    """
    # Load data required for heat sector
    heat_demand = read_csv_nafix(
        heat_demand_fn, index_col=0, header=[0, 1], parse_dates=True
    ).fillna(0)
    # Solar thermal availability profiles
    solar_thermal = read_csv_nafix(solar_thermal_fn, index_col=0, parse_dates=True)
    # Ground-sourced heatpump coefficient of performance
    gshp_cop = read_csv_nafix(gshp_cop_fn, index_col=0, parse_dates=True)
    # Air-sourced heatpump coefficient of performance
    ashp_cop = read_csv_nafix(
        ashp_cop_fn, index_col=0, parse_dates=True
    )  # only needed with heat dep. hp cop allowed from config
    # TODO add option heat_dep_hp_cop to the config

    # Aggregate heat profiles to the network resolution.
    heat_demand = align_temporal_profile(heat_demand, n.snapshots, "mean")
    solar_thermal = align_temporal_profile(solar_thermal, n.snapshots, "mean")
    gshp_cop = align_temporal_profile(gshp_cop, n.snapshots, "mean")
    ashp_cop = align_temporal_profile(ashp_cop, n.snapshots, "mean")

    # Share of district heating at each node
    district_heat_share = read_csv_nafix(district_heat_share_fn, index_col=0)
    # TODO options?
    # TODO pop_layout?

    logger.info("adding heat")

    sectors = ["residential", "services"]

    h_nodes, dist_fraction, urban_fraction = create_nodes_for_heat_sector(
        district_heat_share
    )

    # NB: must add costs of central heating afterwards (EUR 400 / kWpeak, 50a, 1% FOM from Fraunhofer ISE)

    # exogenously reduce space heat demand
    if options["reduce_space_heat_exogenously"]:
        dE = get(options["reduce_space_heat_exogenously_factor"], investment_year)
        # print(f"assumed space heat reduction of {dE*100} %")
        for sector in sectors:
            heat_demand[sector + " space"] = (1 - dE) * heat_demand[sector + " space"]

    heat_systems = [
        "residential rural",
        "services rural",
        "residential urban decentral",
        "services urban decentral",
        "urban central",
    ]

    for name in heat_systems:
        name_type = "central" if name == "urban central" else "decentral"

        n.add("Carrier", name + " heat")

        n.add(
            "Bus",
            h_nodes[name] + " {} heat".format(name),
            location=h_nodes[name],
            carrier=name + " heat",
        )

        ## Add heat load

        for sector in sectors:
            # heat demand weighting
            if "rural" in name:
                factor = 1 - urban_fraction[h_nodes[name]]
            elif "urban central" in name:
                factor = dist_fraction[h_nodes[name]]
            elif "urban decentral" in name:
                factor = urban_fraction[h_nodes[name]] - dist_fraction[h_nodes[name]]
            else:
                raise NotImplementedError(
                    f" {name} not in " f"heat systems: {heat_systems}"
                )

            if sector in name:
                heat_load = (
                    heat_demand[[sector + " water", sector + " space"]]
                    .T.groupby(level=1)
                    .sum()
                    .T[h_nodes[name]]
                    .multiply(factor)
                )

        if name == "urban central":
            central_loads = {
                sector: heat_demand[[f"{sector} water", f"{sector} space"]]
                .T.groupby(level=1)
                .sum()
                .T[h_nodes[name]]
                .multiply(factor)
                for sector in sectors
            }

            central_loads["distribution losses"] = (
                central_loads["residential"] + central_loads["services"]
            ) * options["district_heating"]["district_heating_loss"]

            for sector, demand in central_loads.items():
                carrier = (
                    "urban central heat distribution losses"
                    if sector == "distribution losses"
                    else f"{sector} urban central heat"
                )

                n.add("Carrier", carrier)
                n.add(
                    "Load",
                    h_nodes[name],
                    suffix=f" {carrier}",
                    bus=h_nodes[name] + " urban central heat",
                    carrier=carrier,
                    p_set=demand.loc[n.snapshots],
                )
        else:
            n.add(
                "Load",
                h_nodes[name],
                suffix=f" {name} heat",
                bus=h_nodes[name] + f" {name} heat",
                carrier=name + " heat",
                p_set=heat_load.loc[n.snapshots],
            )

        ## Add heat pumps

        heat_pump_type = "air" if "urban" in name else "ground"

        costs_name = f"{name_type} {heat_pump_type}-sourced heat pump"
        cop = {"air": ashp_cop, "ground": gshp_cop}
        efficiency = (
            cop[heat_pump_type][h_nodes[name]]
            if options["time_dep_hp_cop"]
            else costs.at[costs_name, "efficiency"]
        )

        n.add(
            "Link",
            h_nodes[name],
            suffix=f" {name} {heat_pump_type} heat pump",
            bus0=h_nodes[name],
            bus1=h_nodes[name] + f" {name} heat",
            carrier=f"{name} {heat_pump_type} heat pump",
            efficiency=efficiency.loc[n.snapshots],
            capital_cost=costs.at[costs_name, "efficiency"]
            * costs.at[costs_name, "fixed"],
            p_nom_extendable=True,
            lifetime=costs.at[costs_name, "lifetime"],
        )

        if options["tes"]:
            n.add("Carrier", name + " water tanks")

            n.add(
                "Bus",
                h_nodes[name] + f" {name} water tanks",
                location=h_nodes[name],
                carrier=name + " water tanks",
            )

            n.add(
                "Link",
                h_nodes[name] + f" {name} water tanks charger",
                bus0=h_nodes[name] + f" {name} heat",
                bus1=h_nodes[name] + f" {name} water tanks",
                efficiency=costs.at["water tank charger", "efficiency"],
                carrier=name + " water tanks charger",
                p_nom_extendable=True,
            )

            n.add(
                "Link",
                h_nodes[name] + f" {name} water tanks discharger",
                bus0=h_nodes[name] + f" {name} water tanks",
                bus1=h_nodes[name] + f" {name} heat",
                carrier=name + " water tanks discharger",
                efficiency=costs.at["water tank discharger", "efficiency"],
                p_nom_extendable=True,
            )

            if isinstance(options["tes_tau"], dict):
                tes_time_constant_days = options["tes_tau"][name_type]
            else:  # TODO add logger
                # logger.warning("Deprecated: a future version will require you to specify 'tes_tau' ",
                # "for 'decentral' and 'central' separately.")
                tes_time_constant_days = (
                    options["tes_tau"] if name_type == "decentral" else 180.0
                )

            # conversion from EUR/m^3 to EUR/MWh for 40 K diff and 1.17 kWh/m^3/K
            capital_cost = (
                costs.at[name_type + " water tank storage", "fixed"] / 0.00117 / 40
            )

            n.add(
                "Store",
                h_nodes[name] + f" {name} water tanks",
                bus=h_nodes[name] + f" {name} water tanks",
                e_cyclic=True,
                e_nom_extendable=True,
                carrier=name + " water tanks",
                standing_loss=1 - np.exp(-1 / 24 / tes_time_constant_days),
                capital_cost=capital_cost,
                lifetime=costs.at[name_type + " water tank storage", "lifetime"],
            )

        if options["boilers"]:
            key = f"{name_type} resistive heater"

            n.add(
                "Link",
                h_nodes[name] + f" {name} resistive heater",
                bus0=h_nodes[name],
                bus1=h_nodes[name] + f" {name} heat",
                carrier=name + " resistive heater",
                efficiency=costs.at[key, "efficiency"],
                capital_cost=costs.at[key, "efficiency"] * costs.at[key, "fixed"],
                p_nom_extendable=True,
                lifetime=costs.at[key, "lifetime"],
            )

            key = f"{name_type} gas boiler"

            if name == "urban central":
                emission_sector = "power_and_heat_generation"
                emission_subsector = "heat"
            elif name.startswith("residential"):
                emission_sector = "residential"
                emission_subsector = ""
            elif name.startswith("services"):
                emission_sector = "services"
                emission_subsector = ""
            else:
                raise ValueError(f"Unknown heat system: {name}")

            n.add(
                "Link",
                h_nodes[name] + f" {name} gas boiler",
                p_nom_extendable=True,
                bus0=spatial.gas.nodes,
                bus1=h_nodes[name] + f" {name} heat",
                bus2="co2 atmosphere",
                carrier=name + " gas boiler",
                efficiency=costs.at[key, "efficiency"],
                efficiency2=costs.at["gas", "CO2 intensity"],
                capital_cost=costs.at[key, "efficiency"] * costs.at[key, "fixed"],
                lifetime=costs.at[key, "lifetime"],
            )
            gas_boilers = h_nodes[name] + f" {name} gas boiler"
            n.links.loc[gas_boilers, "sector"] = emission_sector
            n.links.loc[gas_boilers, "subsector"] = emission_subsector

        if options["solar_thermal_collector"]["enable"]:
            n.add("Carrier", name + " solar thermal")

            n.add(
                "Generator",
                h_nodes[name],
                suffix=f" {name} solar thermal collector",
                bus=h_nodes[name] + f" {name} heat",
                carrier=name + " solar thermal",
                p_nom_extendable=True,
                capital_cost=costs.at[name_type + " solar thermal", "fixed"],
                p_max_pu=solar_thermal[h_nodes[name]].loc[n.snapshots],
                lifetime=costs.at[name_type + " solar thermal", "lifetime"],
            )

        if options["chp"] and name == "urban central":
            # add gas CHP; biomass CHP is added in biomass section
            n.add(
                "Link",
                h_nodes[name] + " urban central gas CHP",
                bus0=spatial.gas.nodes,
                bus1=h_nodes[name],
                bus2=h_nodes[name] + " urban central heat",
                bus3="co2 atmosphere",
                carrier="urban central gas CHP",
                p_nom_extendable=True,
                capital_cost=costs.at["central gas CHP", "fixed"]
                * costs.at["central gas CHP", "efficiency"],
                marginal_cost=costs.at["central gas CHP", "VOM"],
                efficiency=costs.at["central gas CHP", "efficiency"],
                efficiency2=costs.at["central gas CHP", "efficiency"]
                / costs.at["central gas CHP", "c_b"],
                efficiency3=costs.at["gas", "CO2 intensity"],
                lifetime=costs.at["central gas CHP", "lifetime"],
            )
            central_gas_chp = h_nodes[name] + " urban central gas CHP"
            n.links.loc[central_gas_chp, "sector"] = "power_and_heat_generation"
            n.links.loc[central_gas_chp, "subsector"] = "chp"

            if snakemake.params.sector_options["cc"]:
                n.add(
                    "Link",
                    h_nodes[name] + " urban central gas CHP CC",
                    # bus0="Earth gas",
                    bus0=spatial.gas.nodes,
                    bus1=h_nodes[name],
                    bus2=h_nodes[name] + " urban central heat",
                    bus3="co2 atmosphere",
                    bus4=spatial.co2.df.loc[h_nodes[name], "nodes"].values,
                    carrier="urban central gas CHP CC",
                    p_nom_extendable=True,
                    capital_cost=costs.at["central gas CHP", "fixed"]
                    * costs.at["central gas CHP", "efficiency"]
                    + costs.at["biomass CHP capture", "fixed"]
                    * costs.at["gas", "CO2 intensity"],
                    marginal_cost=costs.at["central gas CHP", "VOM"],
                    efficiency=costs.at["central gas CHP", "efficiency"]
                    - costs.at["gas", "CO2 intensity"]
                    * (
                        costs.at["biomass CHP capture", "electricity-input"]
                        + costs.at[
                            "biomass CHP capture", "compression-electricity-input"
                        ]
                    ),
                    efficiency2=costs.at["central gas CHP", "efficiency"]
                    / costs.at["central gas CHP", "c_b"]
                    + costs.at["gas", "CO2 intensity"]
                    * (
                        costs.at["biomass CHP capture", "heat-output"]
                        + costs.at["biomass CHP capture", "compression-heat-output"]
                        - costs.at["biomass CHP capture", "heat-input"]
                    ),
                    efficiency3=costs.at["gas", "CO2 intensity"]
                    * (1 - costs.at["biomass CHP capture", "capture_rate"]),
                    efficiency4=costs.at["gas", "CO2 intensity"]
                    * costs.at["biomass CHP capture", "capture_rate"],
                    lifetime=costs.at["central gas CHP", "lifetime"],
                )
                central_gas_chp_cc = h_nodes[name] + " urban central gas CHP CC"
                n.links.loc[central_gas_chp_cc, "sector"] = "power_and_heat_generation"
                n.links.loc[central_gas_chp_cc, "subsector"] = "chp"

        if options["chp"] and options["micro_chp"] and name != "urban central":
            if name.startswith("residential"):
                micro_chp_sector = "residential"
            elif name.startswith("services"):
                micro_chp_sector = "services"
            else:
                raise ValueError(f"Unknown heat system: {name}")

            n.add(
                "Link",
                h_nodes[name] + f" {name} micro gas CHP",
                p_nom_extendable=True,
                # bus0="Earth gas",
                bus0=spatial.gas.nodes,
                bus1=h_nodes[name],
                bus2=h_nodes[name] + f" {name} heat",
                bus3="co2 atmosphere",
                carrier=name + " micro gas CHP",
                efficiency=costs.at["micro CHP", "efficiency"],
                efficiency2=costs.at["micro CHP", "efficiency-heat"],
                efficiency3=costs.at["gas", "CO2 intensity"],
                capital_cost=costs.at["micro CHP", "fixed"],
                lifetime=costs.at["micro CHP", "lifetime"],
            )
            micro_chp = h_nodes[name] + f" {name} micro gas CHP"
            n.links.loc[micro_chp, "sector"] = micro_chp_sector
            n.links.loc[micro_chp, "subsector"] = ""


def average_every_nhours(n: pypsa.Network, offset: str) -> pypsa.Network:
    """
    Resample the network to a lower temporal resolution by averaging every n hours.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to be resampled.
    offset : str
        The offset string representing the new temporal resolution (e.g., '2H' for 2 hours).

    Returns
    -------
    pypsa.Network
        A new PyPSA network resampled to the specified temporal resolution.
    """
    offset = offset.casefold()

    m = n.copy(snapshots=[])

    snapshot_weightings = n.snapshot_weightings.resample(offset).sum()
    m.set_snapshots(snapshot_weightings.index)
    m.snapshot_weightings = snapshot_weightings

    for c in n.iterate_components():
        pnl = getattr(m, c.list_name + "_t")
        weights = (
            n.snapshot_weightings.stores
            if c.name in {"Store", "StorageUnit"}
            else n.snapshot_weightings.generators
        )

        for k, df in c.pnl.items():
            if not df.empty:
                if c.list_name == "stores" and k == "e_max_pu":
                    pnl[k] = df.resample(offset).min()
                elif c.list_name == "stores" and k == "e_min_pu":
                    pnl[k] = df.resample(offset).max()
                else:
                    pnl[k] = _weighted_resample(df, weights, offset)

    return m


def add_dac(n: pypsa.Network, costs: pd.DataFrame) -> None:
    """
    Add direct air capture (DAC) technology to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to which DAC will be added.
    costs : pd.DataFrame
        DataFrame containing cost information for DAC technology.

    Returns
    -------
    None
    """
    heat_carriers = ["urban central heat", "services urban decentral heat"]
    heat_buses = n.buses.index[n.buses.carrier.isin(heat_carriers)]
    locations = n.buses.location[heat_buses]

    efficiency2 = -(
        costs.at["direct air capture", "electricity-input"]
        + costs.at["direct air capture", "compression-electricity-input"]
    )
    efficiency3 = -(
        costs.at["direct air capture", "heat-input"]
        - costs.at["direct air capture", "compression-heat-output"]
    )

    n.add(
        "Link",
        heat_buses.str.replace(" heat", " DAC"),
        bus0="co2 atmosphere",
        bus1=spatial.co2.df.loc[locations, "nodes"].values,
        bus2=locations.values,
        bus3=heat_buses,
        carrier="DAC",
        capital_cost=costs.at["direct air capture", "fixed"],
        efficiency=1.0,
        efficiency2=efficiency2,
        efficiency3=efficiency3,
        p_nom_extendable=True,
        lifetime=costs.at["direct air capture", "lifetime"],
    )
    names = n.links.index[n.links.carrier.eq("DAC")]
    n.links.loc[names, "sector"] = "carbon_management"
    n.links.loc[names, "subsector"] = "direct_air_capture"


def add_services(
    n: pypsa.Network, costs: pd.DataFrame, energy_totals: pd.DataFrame
) -> None:
    """
    Add services sector to the network.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network to which the services sector will be added.
    costs : pd.DataFrame
        DataFrame containing cost information for services sector technologies.
    energy_totals : pd.DataFrame
        DataFrame containing energy total information for the services sector.

    Returns
    -------
    None
    """
    temporal_resolution = n.snapshot_weightings.generators
    buses = spatial.nodes.intersection(n.loads_t.p_set.columns)

    profile_residential = normalize_by_country(
        n.loads_t.p_set[buses].reindex(columns=spatial.nodes, fill_value=0.0)
    ).fillna(0)

    p_set_elec = p_set_from_scaling(
        "services electricity", profile_residential, energy_totals, temporal_resolution
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" services electricity",
        bus=spatial.nodes,
        carrier="services electricity",
        p_set=p_set_elec,
    )
    p_set_biomass = p_set_from_scaling(
        "services biomass", profile_residential, energy_totals, temporal_resolution
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" services biomass",
        bus=spatial.biomass.nodes,
        carrier="services biomass",
        p_set=p_set_biomass,
    )

    # co2 = (
    #     p_set_biomass.sum().sum() * costs.at["solid biomass", "CO2 intensity"]
    # ) / 8760

    # n.add(
    #     "Load",
    #     "services biomass emissions",
    #     bus="co2 atmosphere",
    #     carrier="biomass emissions",
    #     p_set=-co2,
    # )
    p_set_oil = p_set_from_scaling(
        "services oil", profile_residential, energy_totals, temporal_resolution
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" services oil",
        bus=spatial.oil.nodes,
        carrier="services oil",
        p_set=p_set_oil,
    )

    co2_by_node = p_set_oil * costs.at["oil", "CO2 intensity"]

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="services oil emissions",
        carrier="oil emissions",
        sector="services",
    )

    p_set_gas = p_set_from_scaling(
        "services gas", profile_residential, energy_totals, temporal_resolution
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" services gas",
        bus=spatial.gas.nodes,
        carrier="services gas",
        p_set=p_set_gas,
    )

    co2_by_node = p_set_gas * costs.at["gas", "CO2 intensity"]

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="services gas emissions",
        carrier="gas emissions",
        sector="services",
    )


def add_agriculture(
    n: pypsa.Network, costs: pd.DataFrame, nodal_energy_totals_fn: str
) -> None:
    """
    Add agriculture to the pypsa network.

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which agriculture technologies will be added
    costs: pd.DataFrame
        DataFrame containing cost information for agriculture technologies
    nodal_energy_totals_fn: str
        File path to the nodal energy totals data file

    Returns
    -------
    None
    """
    nodal_energy_totals = read_csv_nafix(
        nodal_energy_totals_fn,
        index_col=0,
        keep_default_na=False,
        na_values=[""],
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" agriculture electricity",
        bus=spatial.nodes,
        carrier="agriculture electricity",
        p_set=nodal_energy_totals.loc[spatial.nodes, "agriculture electricity"]
        * 1e6
        / 8760,
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" agriculture oil",
        bus=spatial.oil.nodes,
        carrier="agriculture oil",
        p_set=nodal_energy_totals.loc[spatial.nodes, "agriculture oil"] * 1e6 / 8760,
    )
    co2_by_node = (
        nodal_energy_totals.loc[spatial.nodes, "agriculture oil"]
        * 1e6
        / 8760
        * costs.at["oil", "CO2 intensity"]
    )

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="agriculture oil emissions",
        carrier="oil emissions",
        sector="agriculture",
    )


def normalize_by_country(df, droplevel=False):
    """
    Auxiliary function to normalize a dataframe by the country.

    If droplevel is False (default), the country level is added to the
    column index If droplevel is True, the original column format is
    preserved
    """
    ret = df.T.groupby(df.columns.str[:2]).apply(lambda x: x / x.sum().sum()).T
    if droplevel:
        return ret.droplevel(0, axis=1)
    else:
        return ret


def group_by_node(df, multiindex=False):
    """
    Auxiliary function to group a dataframe by the node name.
    """
    ret = df.T.groupby(df.columns.str.split(" ").str[0]).sum().T
    if multiindex:
        ret.columns = pd.MultiIndex.from_tuples(zip(ret.columns.str[:2], ret.columns))
    return ret


def normalize_and_group(df, multiindex=False):
    """
    Function to concatenate normalize_by_country and group_by_node.
    """
    return group_by_node(
        normalize_by_country(df, droplevel=True), multiindex=multiindex
    )


def p_set_from_scaling(col, scaling, energy_totals, nhours):
    """
    Function to create p_set from energy_totals, using the per-unit scaling
    dataframe.
    """
    return 1e6 * scaling.div(nhours, axis=0).mul(energy_totals[col], level=0).droplevel(
        level=0, axis=1
    )


def add_residential(
    n: pypsa.Network, costs: pd.DataFrame, energy_totals: pd.DataFrame
) -> None:
    """
    Add residential sector to the network

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA Network to which the residential sector will be added
    costs: pd.DataFrame
        DataFrame containing cost information for residential sector technologies
    energy_totals: pd.DataFrame
        DataFrame containing energy total information for the residential sector

    Returns
    -------
    None
    """
    # need to adapt for many countries #TODO

    # if snakemake.config["custom_data"]["heat_demand"]:
    # heat_demand_index=n.loads_t.p.filter(like='residential').filter(like='heat').dropna(axis=1).index
    # oil_res_index=n.loads_t.p.filter(like='residential').filter(like='oil').dropna(axis=1).index

    temporal_resolution = n.snapshot_weightings.generators

    heat_ind = (
        n.loads_t.p_set.filter(like="residential")
        .filter(like="heat")
        .dropna(axis=1)
        .columns
    )
    heat_shape_raw = normalize_by_country(n.loads_t.p_set[heat_ind]).fillna(0.0)
    heat_shape = heat_shape_raw.rename(
        columns=n.loads.bus.map(n.buses.location), level=1
    )
    heat_shape = heat_shape.T.groupby(level=[0, 1]).sum().T

    n.loads_t.p_set[heat_ind] = 1e6 * heat_shape_raw.mul(
        energy_totals["total residential space"]
        + energy_totals["total residential water"]
        - energy_totals["residential heat biomass"]
        - energy_totals["residential heat oil"]
        - energy_totals["residential heat gas"],
        level=0,
    ).droplevel(level=0, axis=1).div(temporal_resolution, axis=0).reindex(
        columns=heat_ind
    )

    heat_oil_demand = p_set_from_scaling(
        "residential heat oil", heat_shape, energy_totals, temporal_resolution
    )
    heat_biomass_demand = p_set_from_scaling(
        "residential heat biomass", heat_shape, energy_totals, temporal_resolution
    )

    heat_gas_demand = p_set_from_scaling(
        "residential heat gas", heat_shape, energy_totals, temporal_resolution
    )

    res_index = spatial.nodes.intersection(n.loads_t.p_set.columns)
    profile_residential_raw = normalize_by_country(n.loads_t.p_set[res_index])
    profile_residential = profile_residential_raw.rename(
        columns=n.loads.bus.map(n.buses.location), level=1
    )
    profile_residential = profile_residential.T.groupby(level=[0, 1]).sum().T

    p_set_oil = (
        p_set_from_scaling(
            "residential oil", profile_residential, energy_totals, temporal_resolution
        )
        + heat_oil_demand
    )

    p_set_biomass = (
        p_set_from_scaling(
            "residential biomass",
            profile_residential,
            energy_totals,
            temporal_resolution,
        )
        + heat_biomass_demand
    )

    p_set_gas = (
        p_set_from_scaling(
            "residential gas", profile_residential, energy_totals, temporal_resolution
        )
        + heat_gas_demand
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" residential oil",
        bus=spatial.oil.nodes,
        carrier="residential oil",
        p_set=p_set_oil,
    )

    co2_by_node = p_set_oil * costs.at["oil", "CO2 intensity"]

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="residential oil emissions",
        carrier="oil emissions",
        sector="residential",
    )
    n.add(
        "Load",
        spatial.nodes,
        suffix=" residential biomass",
        bus=spatial.biomass.nodes,
        carrier="residential biomass",
        p_set=p_set_biomass,
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" residential gas",
        bus=spatial.gas.nodes,
        carrier="residential gas",
        p_set=p_set_gas,
    )

    co2_by_node = p_set_gas * costs.at["gas", "CO2 intensity"]

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="residential gas emissions",
        carrier="gas emissions",
        sector="residential",
    )

    # Recalculate district heating losses after residential demand scaling.
    loss_ind = n.loads.index[
        n.loads.carrier == "urban central heat distribution losses"
    ]

    if len(loss_ind):
        central_ind = n.loads.index[
            n.loads.carrier.isin(
                ["residential urban central heat", "services urban central heat"]
            )
        ]
        central_demand = (
            n.loads_t.p_set[central_ind]
            .T.groupby(n.loads.loc[central_ind, "bus"])
            .sum()
            .T
        )
        loss_buses = n.loads.loc[loss_ind, "bus"]
        n.loads_t.p_set[loss_ind] = (
            central_demand.reindex(columns=loss_buses).set_axis(loss_ind, axis=1)
            * options["district_heating"]["district_heating_loss"]
        )

    # Revise residential electricity demand
    buses = n.buses[n.buses.carrier == "AC"].index.intersection(n.loads_t.p_set.columns)

    profile_pu = normalize_by_country(n.loads_t.p_set[buses]).fillna(0)
    n.loads_t.p_set.loc[:, buses] = p_set_from_scaling(
        "electricity residential", profile_pu, energy_totals, temporal_resolution
    )


def add_electricity_distribution_grid(n: pypsa.Network, costs: pd.DataFrame) -> None:
    """
    Add electricity distribution grid to the network

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which the electricity distribution grid will be added
    costs: pd.DataFrame
        DataFrame containing cost information for electricity distribution grid technology

    Returns
    -------
    None

    """
    logger.info("Adding electricity distribution network")

    distribution_options = options["transmission_efficiency"][
        "electricity distribution grid"
    ]
    efficiency = distribution_options["efficiency_static"]

    if efficiency is None or efficiency is False:
        efficiency = 1.0

    if not 0 < efficiency <= 1:
        raise ValueError("Electricity distribution efficiency must be in (0, 1].")

    n.add(
        "Bus",
        spatial.nodes + " low voltage",
        location=spatial.nodes,
        carrier="low voltage",
        unit="MWh_el",
    )

    n.add(
        "Link",
        spatial.nodes + " electricity distribution grid",
        bus0=spatial.nodes,
        bus1=spatial.nodes + " low voltage",
        p_nom_extendable=True,
        p_min_pu=-1,
        carrier="electricity distribution grid",
        efficiency=efficiency,
        lifetime=costs.at["electricity distribution grid", "lifetime"],
        capital_cost=costs.at["electricity distribution grid", "fixed"],
    )

    # Preserve final electricity demand and model distribution losses in the links.
    if efficiency < 1:
        lossy_bidirectional_links(n, "electricity distribution grid")

        # Remove embedded losses only from the original gross electricity demand.
        if distribution_options["demand_includes_distribution_losses"]:
            ac_loads = n.loads.index[n.loads.carrier == "AC"]
            dynamic_loads = ac_loads.intersection(n.loads_t.p_set.columns)

            n.loads.loc[ac_loads, "p_set"] *= efficiency
            n.loads_t.p_set.loc[:, dynamic_loads] *= efficiency

    # move AC loads to low voltage buses
    ac_loads = n.loads.index[n.loads.carrier == "AC"]
    n.loads.loc[ac_loads, "bus"] += " low voltage"

    # move industry, rail transport, agriculture and services electricity to low voltage
    loads = n.loads.index[n.loads.carrier.str.contains("electricity")]
    n.loads.loc[loads, "bus"] += " low voltage"

    bevs = n.links.index[n.links.carrier == "BEV charger"]
    n.links.loc[bevs, "bus0"] += " low voltage"

    v2gs = n.links.index[n.links.carrier == "V2G"]
    n.links.loc[v2gs, "bus1"] += " low voltage"

    hps = n.links.index[n.links.carrier.str.contains("heat pump")]
    n.links.loc[hps, "bus0"] += " low voltage"

    rh = n.links.index[n.links.carrier.str.contains("resistive heater")]
    n.links.loc[rh, "bus0"] += " low voltage"

    mchp = n.links.index[n.links.carrier.str.contains("micro gas")]
    n.links.loc[mchp, "bus1"] += " low voltage"

    if options.get("solar_rooftop", False):
        if isinstance(options["solar_rooftop"], dict):
            enable_solar_rooftop = options["solar_rooftop"]["enable"]
            solar_opts = options["solar_rooftop"]
        else:
            enable_solar_rooftop = True
            solar_opts = {}

    if enable_solar_rooftop:
        # set existing solar to cost of utility cost rather the 50-50 rooftop-utility
        solar = n.generators.index[n.generators.carrier == "solar"]
        n.generators.loc[solar, "capital_cost"] = costs.at["solar-utility", "fixed"]

        if solar_opts.get("use_building_size"):
            solar_logger = "building_size"

            solar_rooftop_layout = pd.concat(
                [
                    read_csv_nafix(snakemake.input[fn], index_col=0)
                    for fn in snakemake.input.keys()
                    if "solar_rooftop_layout" in fn
                ]
            )
            solar_rooftop_layout = solar_rooftop_layout["usefull_area"].rename(
                index=lambda x: x + " solar"
            )

            potential = (
                solar_opts.get("kW_per_m2", 0.1)
                * 1e-3  # kW to MW
                * solar_rooftop_layout
            )

        else:
            solar_logger = "population distribution"
            pop_solar = pop_layout.total.rename(index=lambda x: x + " solar")

            # add max solar rooftop potential assuming 0.1 kW/m2 and 20 m2/person,
            # i.e. 2 kW/person (population data is in thousands of people) so we get MW
            potential = (
                solar_opts.get("kW_per_m2", 0.1)
                * solar_opts.get("m2_per_person", 20)
                * pop_solar
            )

        logger.info(
            f"Adding solar rooftop technology with potential based on {solar_logger}"
        )

        solar_rooftop_index = potential.index
        n.add(
            "Generator",
            solar_rooftop_index,
            suffix=" rooftop",
            bus=n.generators.loc[solar_rooftop_index, "bus"] + " low voltage",
            carrier="solar rooftop",
            p_nom_extendable=True,
            p_nom_max=potential.loc[solar_rooftop_index],
            marginal_cost=n.generators.loc[solar_rooftop_index, "marginal_cost"],
            capital_cost=costs.at["solar-rooftop", "fixed"],
            efficiency=n.generators.loc[solar_rooftop_index, "efficiency"],
            p_max_pu=n.generators_t.p_max_pu[solar_rooftop_index],
            lifetime=costs.at["solar-rooftop", "lifetime"],
        )

    if options.get("home_battery", False):
        logger.info("Adding home battery technology")
        n.add("Carrier", "home battery")

        n.add(
            "Bus",
            spatial.nodes + " home battery",
            location=spatial.nodes,
            carrier="home battery",
            unit="MWh_el",
        )

        n.add(
            "Store",
            spatial.nodes + " home battery",
            bus=spatial.nodes + " home battery",
            location=spatial.nodes,
            e_cyclic=True,
            e_nom_extendable=True,
            carrier="home battery",
            capital_cost=costs.at["home battery storage", "fixed"],
            lifetime=costs.at["battery storage", "lifetime"],
        )

        n.add(
            "Link",
            spatial.nodes + " home battery charger",
            bus0=spatial.nodes + " low voltage",
            bus1=spatial.nodes + " home battery",
            carrier="home battery charger",
            efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
            capital_cost=costs.at["home battery inverter", "fixed"],
            p_nom_extendable=True,
            lifetime=costs.at["battery inverter", "lifetime"],
        )

        n.add(
            "Link",
            spatial.nodes + " home battery discharger",
            bus0=spatial.nodes + " home battery",
            bus1=spatial.nodes + " low voltage",
            carrier="home battery discharger",
            efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
            marginal_cost=options["marginal_cost_storage"],
            p_nom_extendable=True,
            lifetime=costs.at["battery inverter", "lifetime"],
        )


def add_co2_budget(
    n: pypsa.Network,
    co2: dict,
    investment_year: int,
    elec_opts: dict | None = None,
) -> None:
    """
    Add CO2 budget constraint to the network based on the specified co2_budget parameters.

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which the CO2 budget constraint will be added.
    co2: dict
        Dictionary containing CO2 budget parameters
    investment_year: int
        The year for which the CO2 budget constraint is being added
    elec_opts: dict
        Dictionary containing electricity options, used if co2base_value is 'co2limit' or 'co2base'

    Returns
    -------
    None
    """

    budget = co2["budget"]

    # Check if CO2Limit already exists
    if "CO2Limit" in n.global_constraints.index:
        if budget["override_co2opt"]:
            logger.warning("CO2Limit already exists, value will be overwritten.")
            n.global_constraints.drop(index="CO2Limit", inplace=True)
        else:
            logger.info("CO2Limit already exists, value will not be overwritten.")
            return

    # Get base year emission factor
    factor = (
        budget["year"][investment_year] if investment_year in budget["year"] else 1.0
    )

    base_value = budget["base_value"]
    if base_value == "limit":
        annual_emissions = factor * co2["limit"]
    elif base_value == "base":
        annual_emissions = factor * co2["base"]
    elif base_value == "absolute":
        annual_emissions = factor
    elif isinstance(base_value, float):
        annual_emissions = factor * base_value
    else:
        raise ValueError(
            f"co2.budget.base_value: '{base_value}' is not valid. "
            "Choose from: 'limit', 'base', 'absolute', or a float."
        )

    Nyears = n.snapshot_weightings.objective.sum() / 8760.0
    logger.info(
        f"Annual emissions for {investment_year} set to {annual_emissions / 1e6:.2f} MtCO₂-eq/year."
    )

    add_co2limit(n, annual_emissions, Nyears)


def add_custom_water_cost(n: pypsa.Network) -> None:
    """
    Add custom water cost to the network based on country-specific water cost data.

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which the custom water cost will be added.

    Returns
    -------
    None
    """
    for country in countries:
        water_costs = read_csv_nafix(
            os.path.join(
                BASE_DIR,
                "resources/custom_data/{}_water_costs.csv".format(country),
                sep=",",
                index_col=0,
            )
        )
        water_costs = water_costs.filter(like=country, axis=0).loc[spatial.nodes]

        elec_index = n.links[
            (n.links.carrier == "H2 Electrolysis")
            & (n.links.bus0.str.contains(country))
        ].index
        n.links.loc[elec_index, "marginal_cost"] = water_costs.values


def add_rail_transport(
    n: pypsa.Network, costs: pd.DataFrame, nodal_energy_totals_fn: str
) -> None:
    """
    Add rail transport sector to the network based on nodal energy totals for rail transport.

    Parameters
    ----------
    n: pypsa.Network
        The PyPSA network to which the rail transport sector will be added.
    costs: pd.DataFrame
        DataFrame containing cost information for rail transport technologies.
    nodal_energy_totals_fn: str
        File path to the nodal energy totals data file for rail transport.

    Returns
    -------
    None
    """
    nodal_energy_totals = read_csv_nafix(
        nodal_energy_totals_fn,
        index_col=0,
        keep_default_na=False,
        na_values=[""],
    )
    p_set_elec = nodal_energy_totals.loc[spatial.nodes, "electricity rail"]
    p_set_oil = (nodal_energy_totals.loc[spatial.nodes, "total rail"]) - p_set_elec

    n.add(
        "Load",
        spatial.nodes,
        suffix=" rail transport oil",
        bus=spatial.oil.nodes,
        carrier="rail transport oil",
        p_set=p_set_oil * 1e6 / 8760,
    )

    n.add(
        "Load",
        spatial.nodes,
        suffix=" rail transport electricity",
        bus=spatial.nodes,
        carrier="rail transport electricity",
        p_set=p_set_elec * 1e6 / 8760,
    )

    co2_by_node = p_set_oil * 1e6 / 8760 * costs.at["oil", "CO2 intensity"]

    _add_country_emission_loads(
        n,
        co2_by_node,
        name="rail transport oil emissions",
        carrier="rail transport oil emissions",
        sector="transport",
        subsector="non_road_rail",
    )


def convert_conventional_generators_to_links(
    n: pypsa.Network, costs: pd.DataFrame
) -> None:
    """
    Convert conventional generators from electricity network to Link components
    in sector network, preserving existing capacities, efficiencies, build_year,
    lifetime, and extendability.

    The function:
    1. Extracts existing generator data
    2. Removes original generators and their carriers (to avoid name collision)
    3. Adds fuel carrier buses (gas, coal, oil, etc.)
    4. Adds generators as Links

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network object to modify.
    costs : pd.DataFrame
        DataFrame containing cost data.

    Returns
    -------
    None
    """
    logger.info("Converting conventional generators to links")

    fallback = {"OCGT": "gas", "CCGT": "gas"}
    conventionals = options.get("conventional_generation", fallback)

    # Extract all conventional generators (all carriers and vintage years)
    conventional_generators = n.generators[
        n.generators.carrier.isin(conventionals.keys())
    ].copy()

    # Remove generators
    if not conventional_generators.empty:
        logger.info(f"Removing {len(conventional_generators)} conventional generators")
        n.remove("Generator", conventional_generators.index)

    # Remove carrier definitions for technology carriers (not fuel carriers)
    carriers_to_remove = pd.Index(conventionals.keys()).intersection(n.carriers.index)
    if not carriers_to_remove.empty:
        logger.info(f"Removing carrier definitions: {list(carriers_to_remove)}")
        n.carriers.drop(carriers_to_remove, inplace=True, errors="ignore")

    if conventional_generators.empty:
        logger.info("No conventional generators found to convert")
        return

    # Convert generators to links for each carrier
    for carrier, fuel_carrier in conventionals.items():
        carrier_gens = conventional_generators[
            conventional_generators.carrier == carrier
        ]

        # Add fuel carrier buses if not already added
        add_carrier_buses(n, fuel_carrier)

        if carrier_gens.empty:
            logger.info(f"No generators with carrier {carrier} found to convert")
            continue

        # Map each generator's AC bus to its fuel bus using spatial
        fuel_carrier_df = vars(spatial)[fuel_carrier].df
        fuel_buses = fuel_carrier_df.loc[carrier_gens["bus"], "nodes"]

        # Add generators as links
        n.add(
            "Link",
            carrier_gens.index,
            bus0=fuel_buses.values,
            bus1=carrier_gens["bus"],
            bus2="co2 atmosphere",
            carrier=carrier,
            p_nom=carrier_gens["p_nom"] / carrier_gens["efficiency"],
            p_nom_extendable=carrier_gens["p_nom_extendable"],
            efficiency=carrier_gens["efficiency"],
            efficiency2=costs.at[fuel_carrier, "CO2 intensity"],
            marginal_cost=costs.at[carrier, "efficiency"] * costs.at[carrier, "VOM"],
            capital_cost=costs.at[carrier, "efficiency"] * costs.at[carrier, "fixed"],
            build_year=carrier_gens["build_year"],
            lifetime=carrier_gens["lifetime"],
        )
        n.links.loc[carrier_gens.index, "sector"] = "power_and_heat_generation"
        n.links.loc[carrier_gens.index, "subsector"] = "power"

        logger.info(
            f"Converted {len(carrier_gens)} {carrier} generators with {carrier_gens['p_nom'].sum():.2f} MW total capacity to links"
        )

        # Set carrier co2_emissions to 0 because handled by link
        n.carriers.loc[fuel_carrier, "co2_emissions"] = 0


def remove_carrier_related_components(
    n: pypsa.Network, carriers_to_drop: list[str]
) -> None:
    """
    Removes carrier related components, such as "Carrier", "Generator", "Link", "Store", and "Storage Unit"

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network object to modify.
    carriers_to_drop : list[str]
        List of carrier names to remove from the network.

    Returns
    -------
    None
    """
    # remove carriers
    n.carriers.drop(carriers_to_drop, inplace=True, errors="ignore")

    # remove buses, generators, stores, and storage units with carrier to remote
    for c in n.iterate_components(["Bus", "Generator", "Store", "StorageUnit"]):
        logger.info(f"Removing {c.list_name} with carrier {list(carriers_to_drop)}")
        names = c.df.index[c.df.carrier.isin(carriers_to_drop)]
        if c.name == "Bus":
            buses_to_remove = names
        n.remove(c.name, names)

    # remove links connected to buses that were removed
    bus_cols = [c for c in n.links.columns if c.startswith("bus")]
    links_to_remove = n.links[n.links[bus_cols].isin(buses_to_remove).any(axis=1)].index
    logger.info(
        f"Removing links with carrier {list(n.links.loc[links_to_remove].carrier.unique())}"
    )
    n.remove("Link", links_to_remove)


def remove_unused_co2_infrastructure(n: pypsa.Network) -> None:
    """Remove captured and geological CO2 infrastructure when unused."""
    carriers = ["co2 captured", "co2 stored"]
    buses = n.buses.index[n.buses.carrier.isin(carriers)]
    if buses.empty:
        return

    infrastructure = ["CO2 pipeline", "CO2 sequestration", "co2 vent"]
    links = n.links.loc[~n.links.carrier.isin(infrastructure)]
    if links.filter(regex=r"^bus\d+$").isin(buses).any(axis=None):
        return

    for components in (
        n.generators,
        n.loads,
        n.storage_units,
        n.stores.loc[~n.stores.carrier.eq("co2 stored")],
    ):
        if components.bus.isin(buses).any():
            return

    remove_carrier_related_components(n, carriers + infrastructure)


if __name__ == "__main__":
    if "snakemake" not in globals():
        # from helper import mock_snakemake #TODO remove func from here to helper script
        snakemake = mock_snakemake(
            "prepare_sector_network",
            simpl="",
            clusters="4",
            ll="copt",
            opts="CCL-Co2L-24h",
            planning_horizons="2030",
            sopts="144h",
            discountrate=0.071,
            configfiles="test/config.sector.yaml",
        )

    # Load population layout
    pop_layout = read_csv_nafix(snakemake.input.clustered_pop_layout, index_col=0)

    # Load all sector wildcards
    options = snakemake.params.sector_options
    validate_extendable_powerplant_links(options["extendable_powerplant_links"])
    enable = options["enable"]

    # Load input network
    n = pypsa.Network(snakemake.input.network)

    # Fetch the country list from the network
    # countries = list(n.buses.country.unique())
    countries = snakemake.params.countries
    # Locate all the AC buses
    acnodes = n.buses[
        n.buses.carrier == "AC"
    ].index  # TODO if you take nodes from the index of buses of n it's more than pop_layout
    # clustering of regions must be double checked.. refer to regions onshore

    # Add location. TODO: move it into pypsa-earth
    n.buses.loc[:, "location"] = n.buses.index

    # Set carrier of AC loads
    existing_nodes = [node for node in acnodes if node in n.loads.index]
    if len(existing_nodes) < len(acnodes):
        print(
            f"Warning: For {len(acnodes) - len(existing_nodes)} of {len(acnodes)} nodes there were no load nodes found in network and were skipped."
        )
    n.loads.loc[existing_nodes, "carrier"] = "AC"

    Nyears = n.snapshot_weightings.generators.sum() / 8760

    # Fetch wildcards
    investment_year = int(snakemake.wildcards.planning_horizons[-4:])
    demand_sc = snakemake.params.demand_scenario

    # Prepare the costs dataframe
    costs = read_csv_nafix(snakemake.input.costs, index_col=0)

    # Define spatial for biomass and co2. They require the same spatial definition
    spatial = define_spatial(pop_layout.index, options)

    # TODO logging

    energy_totals = read_csv_nafix(
        snakemake.input.energy_totals,
        index_col=0,
        keep_default_na=False,
        na_values=[""],
    )

    ##########################################################################
    ############## Functions adding different carrires and sectors ###########
    ##########################################################################

    add_co2(n, costs, options["co2_network"])  # TODO add costs

    # Convert conventional generators to links
    convert_conventional_generators_to_links(n, costs)

    # Add hydrogen related technologies
    add_hydrogen(n, costs)

    if options["fischer_tropsch"]:
        H2_liquid_fossil_conversions(n, costs)

    h2_hc_conversions(n, costs)

    if enable["heat"]:
        add_heat(
            n,
            costs,
            heat_demand_fn=snakemake.input.heat_demand,
            solar_thermal_fn=snakemake.input.solar_thermal,
            gshp_cop_fn=snakemake.input.gshp_cop,
            ashp_cop_fn=snakemake.input.ashp_cop,
            district_heat_share_fn=snakemake.input.district_heat_share,
        )

    if enable["biomass"]:
        add_biomass(n, costs, pop_layout["ct"], investment_year)

    if enable["industry"]:
        add_industry(
            n,
            costs,
            industrial_demand_fn=snakemake.input.industrial_demand,
        )

    if options["ammonia"]["enable"]:
        add_ammonia(n, costs, industrial_demand_fn=snakemake.input.industrial_demand)

    if enable["shipping"]:
        add_shipping(
            n,
            costs,
            energy_totals,
            ports_fn=snakemake.input.ports,
        )

    if enable["aviation"]:
        # aviation runs with dummy data
        add_aviation(
            n,
            costs,
            energy_totals,
            airports_fn=snakemake.input.airports,
        )

    if enable["land_transport"]:
        # prepare_transport_data(n)

        add_land_transport(
            n,
            costs,
            transport_fn=snakemake.input.transport,
            avail_profile_fn=snakemake.input.avail_profile,
            dsm_profile_fn=snakemake.input.dsm_profile,
            nodal_transport_data_fn=snakemake.input.nodal_transport_data,
        )

    if enable["rail_transport"]:
        add_rail_transport(
            n, costs, nodal_energy_totals_fn=snakemake.input.nodal_energy_totals
        )

    if enable["agriculture"]:
        add_agriculture(
            n, costs, nodal_energy_totals_fn=snakemake.input.nodal_energy_totals
        )

    if enable["residential"]:
        add_residential(n, costs, energy_totals)

    if enable["services"]:
        add_services(n, costs, energy_totals)

    if options["electricity_distribution_grid"]:
        add_electricity_distribution_grid(n, costs)

    if options.get("enable_electricity_connection_cost", False):
        add_electricity_grid_connection(n, costs)

    sopts = snakemake.wildcards.sopts.split("-")

    for o in sopts:
        m = re.match(r"^\d+h$", o, re.IGNORECASE)
        if m is not None:
            n = average_every_nhours(n, m.group(0))
            break

    co2 = snakemake.params.co2
    if co2["budget"]["enable"]:
        add_co2_budget(n, co2, investment_year)

    if options["dac"]:
        add_dac(n, costs)

    if snakemake.params.water_costs:
        add_custom_water_cost(n)

    if enable["biomass"]:
        warn_biomass_demand_shortfall(n)

    remove_unused_co2_infrastructure(n)

    sanitize_carriers(n, snakemake.config)
    sanitize_locations(n)
    _assign_sector_link_countries(n)
    _assign_sector_generator_metadata(n)
    _assign_sector_load_countries(n)

    n.export_to_netcdf(snakemake.output.network)

    # TODO changes in case of myopic oversight
