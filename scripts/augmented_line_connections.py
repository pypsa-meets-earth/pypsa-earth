# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Guarantees that every bus has at least X-number of connections.

Relevant Settings
-----------------

```yaml
augmented_line_connection:
  add_to_snakefile:
  connectivity_upgrade:
  new_line_type:
  min_expansion:
  min_DC_length:

lines:
  ac_types:
  dc_types:
  use_country_specific_types:
```

.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`augmented_line_connection_cf` and :ref:`lines_cf`

Inputs
------

- ``networks/elec_s{simpl}_{clusters}_pre_augmentation.nc``: Input network before augmentation.
- ``resources/costs_{year}_elec.csv``: Technology cost assumptions.

Outputs
-------

- ``networks/elec_s{simpl}_{clusters}.nc``: Network with the configured connectivity augmentation applied.

Description
-----------

Augments the clustered electricity network using k-edge connectivity
augmentation (adding new HVAC lines) and distance-based sampling (adding new
HVDC links for long intracountry corridors above ``min_DC_length``).

New HVAC connections use country-specific line-type mappings only when enabled
and when mappings are available for every configured country. Otherwise,
the complete default mapping is used. Availability is evaluated separately
for AC and DC mappings.
"""

from __future__ import annotations

import networkx as nx
import numpy as np
import pandas as pd
import pypsa
from _helpers import (
    configure_logging,
    create_logger,
    get_linetype_by_voltage_and_country,
)
from networkx.algorithms import complement
from networkx.algorithms.connectivity.edge_augmentation import k_edge_augmentation
from pypsa.geo import haversine_pts

logger = create_logger(__name__)


def haversine(p: pd.Series, buses: pd.DataFrame | None = None) -> float:
    """
    Calculate the 1.5x haversine distance between two buses of an edge.

    Parameters
    ----------
    p : pd.Series
        Series representing a candidate edge with ``bus0`` and ``bus1`` entries.
    buses : pd.DataFrame | None, default None
        Bus table containing ``x`` and ``y`` coordinates indexed by bus ID.
        If None, falls back to the module-level network buses ``n.buses``.

    Returns
    -------
    float
        Estimated line length in km scaled by a 1.5 detour factor.
    """
    bus_df = n.buses if buses is None else buses
    coord0 = bus_df.loc[p.bus0, ["x", "y"]].values
    coord1 = bus_df.loc[p.bus1, ["x", "y"]].values
    return float(1.5 * haversine_pts(coord0, coord1))


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "augmented_line_connections", network="elec", simpl="", clusters="4"
        )

    configure_logging(snakemake)

    n = pypsa.Network(snakemake.input.network)

    clusters = str(getattr(snakemake.wildcards, "clusters", ""))
    ac_buses = n.buses.index[n.buses.carrier == "AC"]
    if clusters == "1" or len(ac_buses) < 2:
        logger.info(
            f"Skipping augmentation (clusters={clusters}, AC buses={len(ac_buses)})."
        )
        n.meta = dict(snakemake.config, **dict(wildcards=dict(snakemake.wildcards)))
        n.export_to_netcdf(snakemake.output.network)
        raise SystemExit(0)

    costs = pd.read_csv(snakemake.input.tech_costs, index_col=0)
    # TODO: Implement below comment in future. Requires transformer consideration.
    # component_type = {"False": "Line", "True":  "Link"}.get(snakemake.params.hvdc_as_lines)
    options = snakemake.params.augmented_line_connection
    min_expansion_option = options.get("min_expansion")
    k_edge_option = options.get("connectivity_upgrade", 3)
    line_type_option = options.get("new_line_type", ["HVDC"])
    min_DC_length = options.get("min_DC_length", 0)

    # k_edge algorithm implementation
    G = nx.Graph()

    network_buses = n.buses.loc[n.buses.carrier == "AC"].index
    G.add_nodes_from(np.unique(network_buses.values))

    # TODO: Currently only AC lines are read in and meshed. One need to combine
    # AC & DC lines and then move on.
    # rather there is a need to filter-out DC lines
    network_lines = n.lines
    attrs = ["bus0", "bus1", "length"]
    G.add_weighted_edges_from(network_lines.loc[:, attrs].values)

    # find all complement edges, info on complement edges https://www.geeksforgeeks.org/complement-of-graph/
    complement_edges = pd.DataFrame(complement(G).edges, columns=["bus0", "bus1"])
    if complement_edges.empty:
        logger.info("Network graph is already complete; no complement edges to add.")
        n.meta = dict(snakemake.config, **dict(wildcards=dict(snakemake.wildcards)))
        n.export_to_netcdf(snakemake.output.network)
        raise SystemExit(0)

    complement_edges["length"] = complement_edges.apply(
        haversine, buses=n.buses, axis=1
    )
    complement_edges["interconnector"] = (
        complement_edges["bus0"].str[:2] != complement_edges["bus1"].str[:2]
    )

    # apply k_edge_augmentation weighted by length of complement edges
    # pick shortest lines per bus to fill k_edge condition (=degree of connectivity)
    k_edge = k_edge_option
    augmentation = k_edge_augmentation(
        G, k_edge, avail=complement_edges[["bus0", "bus1", "length"]].values
    )
    new_kedge_lines = pd.DataFrame(augmentation, columns=["bus0", "bus1"])
    if not new_kedge_lines.empty:
        new_kedge_lines["length"] = new_kedge_lines.apply(
            haversine, buses=n.buses, axis=1
        )
        new_kedge_lines.index = new_kedge_lines.apply(
            lambda x: f"lines new {x.bus0} <-> {x.bus1}", axis=1
        )

    # random sampling for long lines above <min DC length [km]>, including min and max distance, excluding interconnectors
    intracountry_edges = complement_edges[~complement_edges["interconnector"]]
    df = intracountry_edges[intracountry_edges["length"] > min_DC_length].sort_values(
        by=["length"]
    )
    random_sample = df.sample(
        frac=0.01, random_state=1
    )  # frac extract 1% of complement_edges as samples
    min_sample = df.head(1)
    max_sample = df.tail(1)
    new_long_lines = (
        pd.concat([min_sample, max_sample, random_sample]).drop_duplicates().dropna()
    )

    #  add new lines to the network
    lines_config = snakemake.params.lines

    ac_linetypes = lines_config["ac_types"]
    dc_linetypes = lines_config["dc_types"]

    use_country_specific_types = lines_config.get(
        "use_country_specific_types",
        False,
    )

    if not new_kedge_lines.empty:
        new_kedge_lines["country"] = new_kedge_lines["bus0"].map(n.buses["country"])
        new_kedge_lines["v_nom"] = new_kedge_lines["bus0"].map(n.buses["v_nom"])
        new_kedge_lines["type"] = new_kedge_lines.apply(
            lambda line: get_linetype_by_voltage_and_country(
                line.v_nom,
                line.country,
                ac_linetypes,
                use_country_specific_types,
            ),
            axis=1,
        )

    if not new_long_lines.empty:
        new_long_lines["country"] = new_long_lines["bus0"].map(n.buses["country"])
        new_long_lines["v_nom"] = new_long_lines["bus0"].map(n.buses["v_nom"])
        new_long_lines["type"] = new_long_lines.apply(
            lambda line: get_linetype_by_voltage_and_country(
                line.v_nom,
                line.country,
                dc_linetypes,
                use_country_specific_types,
            ),
            axis=1,
        )

    if "HVDC" in list(line_type_option) and not new_long_lines.empty:
        n.add(
            "Link",
            new_long_lines.index,
            suffix=" DC",
            bus0=new_long_lines.bus0,
            bus1=new_long_lines.bus1,
            type=new_long_lines["type"],
            p_min_pu=-1,  # network is bidirectional
            p_nom_extendable=True,
            p_nom_min=min_expansion_option,
            length=new_long_lines.length,
            capital_cost=new_long_lines.length
            * costs.at["HVDC overhead", "capital_cost"],
            carrier="DC",
            lifetime=costs.at["HVDC overhead", "lifetime"],
            underwater_fraction=0.0,
        )

    if "HVAC" in list(line_type_option) and not new_kedge_lines.empty:
        n.add(
            "Line",
            new_kedge_lines.index,
            suffix=" AC",
            bus0=new_kedge_lines.bus0,
            bus1=new_kedge_lines.bus1,
            type=new_kedge_lines["type"],
            s_nom_extendable=True,
            # TODO: Check if minimum value needs to be set.
            s_nom_min=min_expansion_option,
            length=new_kedge_lines.length,
            capital_cost=new_kedge_lines.length
            * costs.at["HVAC overhead", "capital_cost"],
            carrier="AC",
            lifetime=costs.at["HVAC overhead", "lifetime"],
        )

        # TODO There is a need to add calculations of `underwater_fraction`
        # considering only lines added during augmentation
        # _set_dc_underwater_fraction(n.links, snakemake.input.regions_offshore)
        # _set_dc_underwater_fraction(n.lines, snakemake.input.regions_offshore)

    n.meta = dict(snakemake.config, **dict(wildcards=dict(snakemake.wildcards)))
    n.export_to_netcdf(snakemake.output.network)
