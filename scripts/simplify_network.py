# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-
"""
Lifts the electrical transmission network to a single configured voltage layer,
removes dead ends of the network, and reduces multi-hop HVDC connections to a
single link.

Relevant Settings
-----------------

.. code:: yaml

    clustering:
        simplify:
        aggregation_strategies:

    electricity:
        base_voltage:

    lines:
        length_factor:

    links:
        p_max_pu:

    solving:
        solver:
            name:

.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`electricity_cf`, :ref:`renewable_cf`,
    :ref:`lines_cf`, :ref:`links_cf`, :ref:`solving_cf`

Inputs
------

- ``resources/regions_onshore.geojson``: confer :ref:`busregions`
- ``resources/regions_offshore.geojson``: confer :ref:`busregions`
- ``networks/elec.nc``: confer :ref:`electricity`

Outputs
-------

- ``resources/regions_onshore_elec_s{simpl}.geojson``:

    .. image:: /img/regions_onshore_elec_s.png
            :width: 33 %

- ``resources/regions_offshore_elec_s{simpl}.geojson``:

    .. image:: /img/regions_offshore_elec_s  .png
            :width: 33 %

- ``resources/busmap_elec_s{simpl}.csv``: Mapping of buses from ``networks/elec.nc`` to ``networks/elec_s{simpl}.nc``;
- ``networks/elec_s{simpl}.nc``:

    .. image:: /img/elec_s.png
        :width: 33 %

Description
-----------

The rule :mod:`simplify_network` does up to four things:

1. Create an equivalent transmission network in which all voltage levels are mapped to the configured base-voltage layer by ``simplify_network_to_base_voltage(...)``. Country-specific line-type mappings are used only when enabled and when mappings are available for every configured country. Otherwise, the complete default mapping is used. AC and DC mappings are evaluated separately.

2. DC only sub-networks that are connected at only two buses to the AC network are reduced to a single representative link in the function ``simplify_links(...)``. The components attached to buses in between are moved to the nearest endpoint. The submarine and underground lengths of the path an offshore wind generator is moved along are added to its ``connection_submarine_length`` and ``connection_underground_length``, which ``assign_costs`` converts into connection costs.

3. Stub lines and links, i.e. dead ends of the network, are sequentially removed from the network in the function ``remove_stubs(...)``. Components are moved along.

4. Optionally, if an integer were provided for the wildcard ``{simpl}`` (e.g. ``networks/elec_s500.nc``), the network is clustered to this number of clusters with the routines from the ``cluster_network`` rule with the function ``cluster_network.cluster(...)``. This step is usually skipped!
"""

import sys
from functools import reduce

import geopandas as gpd
import numpy as np
import pandas as pd
import pypsa
import scipy as sp
from _helpers import (
    add_year_suffix_to_carriers,
    configure_logging,
    create_logger,
    get_aggregate_carriers,
    get_linetype_by_voltage_and_country,
    nearest_shape,
    restore_base_carrier_names,
    update_config_dictionary,
    update_p_nom_max,
)
from cluster_network import cluster_regions, clustering_for_n_clusters
from pypsa.clustering.spatial import (
    aggregateoneport,
    busmap_by_stubs,
    get_clustering_from_busmap,
)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra

sys.settrace

logger = create_logger(__name__)


def simplify_network_to_base_voltage(
    n,
    ac_types,
    dc_types,
    base_voltage,
    use_country_specific_ac_types,
    use_country_specific_dc_types,
):
    """
    Map all lines to a common voltage while preserving country-specific types.

    Each line is assigned the closest available line type for the country of
    its first bus. Transmission capacity is preserved by recalculating the
    number of parallel bundles after updating the voltage and line type.
    Transformers are removed and connected components are moved from their
    starting bus to their ending bus.

    Parameters
    ----------
    n : pypsa.Network
        Network to simplify.
    ac_types : dict
        AC line-type mappings by country and nominal voltage.
    dc_types : dict
        DC line-type mappings by country and nominal voltage.
    base_voltage : float
        Common nominal voltage assigned to buses and lines.
    use_country_specific_ac_types : bool
        Whether to use country-specific AC mappings.
    use_country_specific_dc_types : bool
        Whether to use country-specific DC mappings.

    Returns
    -------
    tuple
        Simplified network and transformer bus mapping.
    """

    logger.info(f"Mapping all network lines onto a single {int(base_voltage)}kV layer")
    n.buses["v_nom"] = base_voltage

    line_countries = n.lines["bus0"].map(n.buses["country"])

    ac_line_mask = n.lines["carrier"] == "AC"
    dc_line_mask = n.lines["carrier"] == "DC"

    n.lines.loc[ac_line_mask, "type"] = line_countries.loc[ac_line_mask].map(
        lambda country: get_linetype_by_voltage_and_country(
            base_voltage,
            country,
            ac_types,
            use_country_specific_ac_types,
        )
    )

    n.lines.loc[dc_line_mask, "type"] = line_countries.loc[dc_line_mask].map(
        lambda country: get_linetype_by_voltage_and_country(
            base_voltage,
            country,
            dc_types,
            use_country_specific_dc_types,
        )
    )

    n.lines["v_nom"] = base_voltage
    n.lines["i_nom"] = n.lines["type"].map(n.line_types["i_nom"])
    # Note: s_nom is set in base_network
    n.lines["num_parallel"] = n.lines.eval("s_nom / (sqrt(3) * v_nom * i_nom)")

    # Re-define s_nom for DC lines
    n.lines.loc[dc_line_mask, "num_parallel"] = n.lines.loc[dc_line_mask].eval(
        "s_nom / (v_nom * i_nom)"
    )

    # Replace transformers by lines
    trafo_map = pd.Series(n.transformers.bus1.values, n.transformers.bus0.values)
    trafo_map = trafo_map[~trafo_map.index.duplicated(keep="first")]
    several_trafo_b = trafo_map.isin(trafo_map.index) & (trafo_map != trafo_map.index)
    while several_trafo_b.any():
        trafo_map[several_trafo_b] = trafo_map[several_trafo_b].map(trafo_map)
        several_trafo_b = trafo_map.isin(trafo_map.index) & (
            trafo_map != trafo_map.index
        )
    trafo_map[several_trafo_b] = trafo_map[several_trafo_b].map(trafo_map)
    missing_buses_i = n.buses.index.difference(trafo_map.index)
    trafo_map = pd.concat([trafo_map, pd.Series(missing_buses_i, missing_buses_i)])

    for c in n.one_port_components | n.branch_components:
        df = n.df(c)
        for col in df.columns:
            if col.startswith("bus"):
                df[col] = df[col].map(trafo_map)

    n.remove("Transformer", n.transformers.index)
    n.remove("Bus", n.buses.index.difference(trafo_map))

    return n, trafo_map


def _prepare_connection_lengths_per_link(
    n: pypsa.Network,
    renewable_config: dict,
    hvdc_as_lines: bool,
    lines_length_factor: float,
) -> dict:
    """
    Return per-link submarine and underground lengths for offshore connections.

    Parameters
    ----------
    n : pypsa.Network
        The network to modify.
    renewable_config : dict
        Configuration dictionary for renewable technologies.
    hvdc_as_lines : bool
        Flag indicating whether HVDC lines are treated as lines.
    lines_length_factor : float
        Factor to scale line lengths by.

    Returns
    -------
    dict
        Per-link submarine and underground lengths [km], keyed by the generator
        attributes ``connection_submarine_length`` and
        ``connection_underground_length``. Empty if there are no DC branches or no
        offshore wind carriers.
    """
    if not any(t.startswith("offwind") for t in renewable_config):
        return {}

    if hvdc_as_lines:
        dc_branches = n.lines.loc[n.lines.carrier == "DC"]
    else:
        dc_branches = n.links.loc[n.links.carrier == "DC"]

    if dc_branches.empty:
        return {}

    dc_lengths = dc_branches.length
    unterwater_fractions = dc_branches.underwater_fraction

    # keys are the generator attributes the displacement lengths are added to
    return {
        "connection_submarine_length": dc_lengths
        * lines_length_factor
        * unterwater_fractions,
        "connection_underground_length": dc_lengths
        * lines_length_factor
        * (1.0 - unterwater_fractions),
    }


def _build_connection_length_graph(n, connection_lengths, hvdc_as_lines):
    """Build a sparse graph preserving zero-weight AC connections."""
    link_edges = n.links[["bus0", "bus1"]].copy()
    line_edges = n.lines[["bus0", "bus1"]].copy()

    link_edges["weight"] = 0.0
    line_edges["weight"] = 0.0

    if hvdc_as_lines:
        dc_mask = n.lines.carrier == "DC"
        line_edges.loc[dc_mask, "weight"] = connection_lengths.reindex(
            n.lines.index[dc_mask]
        )
    else:
        dc_mask = n.links.carrier == "DC"
        link_edges.loc[dc_mask, "weight"] = connection_lengths.reindex(
            n.links.index[dc_mask]
        )

    edges = pd.concat([link_edges, line_edges], ignore_index=True)

    if not np.isfinite(edges["weight"].to_numpy(dtype=float)).all():
        invalid = edges.loc[~np.isfinite(edges["weight"].to_numpy(dtype=float))]
        raise ValueError(
            "Connection graph contains non-finite edge weights:\n"
            + invalid.head(20).to_string()
            + f"\nTotal invalid edges: {len(invalid)}"
        )

    if (edges["weight"] < 0).any():
        raise ValueError("Connection graph contains negative edge weights.")

    bus_indices = pd.Series(np.arange(len(n.buses)), index=n.buses.index)
    edges["i"] = edges["bus0"].map(bus_indices)
    edges["j"] = edges["bus1"].map(bus_indices)

    if edges[["i", "j"]].isna().any().any():
        raise ValueError("Connection graph references unknown buses.")

    i = edges["i"].to_numpy(dtype=int)
    j = edges["j"].to_numpy(dtype=int)

    edges["i"] = np.minimum(i, j)
    edges["j"] = np.maximum(i, j)

    edges = edges.groupby(["i", "j"], as_index=False)["weight"].min()

    graph = coo_matrix(
        (
            edges["weight"].to_numpy(dtype=float),
            (
                edges["i"].to_numpy(dtype=int),
                edges["j"].to_numpy(dtype=int),
            ),
        ),
        shape=(len(n.buses), len(n.buses)),
    )

    return graph.tocsr()


def _compute_connection_lengths_to_bus(
    n: pypsa.Network,
    busmap: pd.Series,
    renewable_config: dict,
    hvdc_as_lines: bool,
    lines_length_factor: float,
    buses: pd.Index = None,
) -> pd.DataFrame:
    """
    Compute connection lengths to buses for offshore techs.

    Parameters
    ----------
    n : pypsa.Network
        The network to modify.
    busmap : pd.Series
        Mapping from previous bus names to new bus names.
    renewable_config : dict
        Configuration dictionary for renewable technologies.
    hvdc_as_lines : bool
        Flag indicating whether HVDC lines are treated as lines.
    lines_length_factor : float
        Factor to scale line lengths by.
    buses : pd.Index
        Indices of buses to compute connection lengths to.

    Returns
    -------
    pd.DataFrame
        Submarine and underground connection lengths to buses [km].
        Index is the indices of the buses, columns are
        ``connection_submarine_length`` and ``connection_underground_length``.
    """
    # Recompute branch lengths after topology changes.
    connection_lengths_per_link = _prepare_connection_lengths_per_link(
        n, renewable_config, hvdc_as_lines, lines_length_factor
    )

    if buses is None:
        buses = busmap.index[busmap.index != busmap.values]

    # Support both lists and pandas indexes.
    buses = pd.Index(buses)
    connection_lengths_to_bus = pd.DataFrame(index=buses)

    for attr in connection_lengths_per_link:
        adj = _build_connection_length_graph(
            n, connection_lengths_per_link[attr], hvdc_as_lines
        )

        source_indices = n.buses.index.get_indexer(buses)
        target_indices = n.buses.index.get_indexer(busmap.reindex(buses))

        if (source_indices < 0).any() or (target_indices < 0).any():
            raise ValueError("Connection length busmap references unknown buses.")

        lengths_between_buses = dijkstra(adj, directed=False, indices=source_indices)

        connection_lengths_to_bus[attr] = lengths_between_buses[
            np.arange(len(buses)), target_indices
        ]

        unreachable = ~np.isfinite(connection_lengths_to_bus[attr])

        if unreachable.any():
            raise ValueError(
                f"Unreachable bus mappings for {attr}: "
                f"{busmap.loc[buses[unreachable.to_numpy()]].to_dict()}"
            )

    return connection_lengths_to_bus


def _add_displacement_connection_lengths(
    n: pypsa.Network,
    connection_lengths_to_bus: pd.DataFrame,
) -> None:
    """
    Add displacement connection lengths to offshore wind generators in-place.

    Parameters
    ----------
    n : pypsa.Network
        The network to modify.
    connection_lengths_to_bus : pd.DataFrame
        Submarine and underground connection lengths per bus, see
        :func:`_compute_connection_lengths_to_bus`.

    Returns
    -------
    None
    """
    offwind_b = n.generators.carrier.str.startswith("offwind")
    for attr in connection_lengths_to_bus:
        lengths = (
            n.generators.loc[offwind_b, "bus"]
            .map(connection_lengths_to_bus[attr])
            .loc[lambda s: s > 0]
        )
        if not lengths.empty:
            n.generators.loc[lengths.index, attr] = (
                n.generators.loc[lengths.index, attr].fillna(0.0) + lengths
            )
            logger.info(
                "Displacing offshore generator(s) and adding to {}: {} ".format(
                    attr,
                    ", ".join(
                        "{:.1f} km for `{}`".format(d, b) for b, d in lengths.items()
                    ),
                )
            )


def _aggregate_and_move_components(
    n: pypsa.Network,
    busmap: pd.Series,
    connection_lengths_to_bus: pd.DataFrame,
    output: object,
    aggregate_one_ports: set = {"Load", "StorageUnit"},
    aggregation_strategies: dict = dict(),
    exclude_carriers: list = [],
) -> None:
    """
    Aggregate and move components according to busmap.

    For generators, existing (p_nom_extendable=False) and extendable
    (p_nom_extendable=True) generators are aggregated separately to preserve
    their distinct characteristics for myopic optimization.

    Parameters
    ----------
    n : pypsa.Network
        The network to modify.
    busmap : pd.Series
        Mapping from previous bus names to new bus names.
    connection_lengths_to_bus : pd.DataFrame
        Displacement connection lengths per bus.
    output : object
        Snakemake output object.
    aggregate_one_ports : set
        Set of one-port components to aggregate.
    aggregation_strategies : dict
        Strategies for aggregating components.
    exclude_carriers : list
        Carriers to exclude from aggregation.
    """

    def replace_components(n, c, df, pnl):
        n.remove(c, n.df(c).index)

        n.add(c, df.index, **df)
        for attr, df in pnl.items():
            if not df.empty:
                n._import_series_from_df(df, c, attr)

    _add_displacement_connection_lengths(n, connection_lengths_to_bus)

    generator_strategies = aggregation_strategies["generators"]
    one_port_strategies = aggregation_strategies["one_ports"]

    carriers = get_aggregate_carriers(n, exclude_carriers)
    generators, generators_pnl = aggregateoneport(
        n,
        busmap,
        "Generator",
        carriers=carriers,
        custom_strategies=generator_strategies,
    )

    replace_components(n, "Generator", generators, generators_pnl)

    for one_port in aggregate_one_ports:
        one_port_strategy = one_port_strategies.get(one_port, dict())
        df, pnl = aggregateoneport(
            n,
            busmap,
            component=one_port,
            custom_strategies=one_port_strategy,
        )
        replace_components(n, one_port, df, pnl)

    buses_to_del = n.buses.index.difference(busmap)
    n.remove("Bus", buses_to_del)
    for c in n.branch_components:
        df = n.df(c)
        n.remove(c, df.index[df.bus0.isin(buses_to_del) | df.bus1.isin(buses_to_del)])


# Filter AC lines to avoid mixing with DC part when processing links
def contains_ac(n, ls):
    def is_ac_branch(x):
        if x[0] == "Link":
            return n.links.loc[x[1]].dc != True
        elif x[0] == "Line":
            return n.lines.loc[x[1]].dc != True
        else:
            logger.error(f"Unknown branch type for the instance {x}")
            return False

    return any(is_ac_branch(x) for x in ls)


def simplify_links(
    n: pypsa.Network,
    renewable_config: dict,
    hvdc_as_lines: bool,
    config_lines: dict,
    config_links: dict,
    output: object,
    exclude_carriers: list = [],
    aggregation_strategies: dict = dict(),
) -> tuple[pypsa.Network, pd.Series]:
    """
    Simplifies multi-node DC link components into single links between end-points.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to be simplified.
    renewable_config : dict
        Configuration dictionary for renewable technologies.
    hvdc_as_lines : bool
        Flag indicating whether HVDC lines are treated as lines.
    config_lines : dict
        Configuration dictionary for lines.
    config_links : dict
        Configuration dictionary for links.
    output : object
        Output object containing file paths for saving results.
    exclude_carriers : list, optional
        List of carriers to exclude from simplification, by default [].
    aggregation_strategies : dict, optional
        Strategies for aggregating components, by default dict().

    Returns
    -------
    n : pypsa.Network
        The simplified PyPSA network.
    busmap : pd.Series
        Mapping of the original buses to the buses of the simplified network.
    """
    # Complex multi-node links are folded into end-points
    logger.info("Simplifying connected link components")

    if n.links.empty:
        return n, n.buses.index.to_series()

    dc_as_links = not (n.lines.carrier == "DC").any()

    # Determine connected link components, ignore all links but DC
    adjacency_matrix = n.adjacency_matrix(
        branch_components=["Link", "Line"],
        weights=dict(
            Link=(n.links.carrier == "DC").astype(float),
            Line=(n.lines.carrier == "DC").astype(float),
        ),
    )

    _, labels = connected_components(adjacency_matrix, directed=False)
    labels = pd.Series(labels, n.buses.index)

    G = n.graph()

    # Split DC part by supernodes
    def split_links(nodes):
        # only DC nodes are of interest for further supernodes treatment
        nodes_links = n.links["bus0"].to_list() + n.links["bus1"].to_list()
        nodes_dc_lines = [
            d
            for d in nodes
            if n.lines.loc[(n.lines.bus0 == d) | (n.lines.bus1 == d)].dc.any()
        ]
        nodes = nodes_links + nodes_dc_lines

        nodes = frozenset(nodes)

        seen = set()
        supernodes = {m for m in nodes if len(G.adj[m]) > 2 or (set(G.adj[m]) - nodes)}

        for u in supernodes:
            for m, ls in G.adj[u].items():
                # AC lines can be captured in case of complicated network topologies
                # even despite using `nodes` defined by links
                if m not in nodes or m in seen or contains_ac(n, ls):
                    continue

                buses = [u, m]
                links = [list(ls)]  # [name for name in ls]]

                while m not in (supernodes | seen):
                    seen.add(m)
                    for m2, ls2 in G.adj[m].items():
                        # there may be AC lines which connect ends of DC chains
                        if m2 in seen or m2 == u or contains_ac(n, ls2):
                            continue
                        buses.append(m2)
                        links.append(list(ls2))  # [name for name in ls])
                        break
                    else:
                        # stub
                        break
                    m = m2
                if m != u:
                    yield pd.Index((u, m)), buses, links
            seen.add(u)

    busmap = n.buses.index.to_series()

    connection_lengths_per_link = _prepare_connection_lengths_per_link(
        n, renewable_config, hvdc_as_lines, config_lines["length_factor"]
    )
    connection_lengths_to_bus = pd.DataFrame(
        0.0, index=n.buses.index, columns=list(connection_lengths_per_link)
    )

    for lbl in labels.value_counts().loc[lambda s: s > 2].index:
        for b, buses, dc_edges in split_links(labels.index[labels == lbl]):
            if len(buses) <= 2:
                continue

            logger.debug("nodes = {}".format(labels.index[labels == lbl]))
            logger.debug("b = {}\nbuses = {}\nlinks = {}".format(b, buses, dc_edges))

            m = sp.spatial.distance_matrix(
                n.buses.loc[b, ["x", "y"]], n.buses.loc[buses[1:-1], ["x", "y"]]
            )
            busmap.loc[buses] = b[np.r_[0, m.argmin(axis=0), 1]]
            connection_lengths_to_bus.loc[buses] += _compute_connection_lengths_to_bus(
                n,
                busmap,
                renewable_config,
                hvdc_as_lines,
                config_lines["length_factor"],
                buses=buses,
            )

            # TODO revise a variable name for `dc_edges` variable
            # `dc_edges` is a list containing dc-relevant graph elements like [('Line', '712308316-1_0')]
            all_dc_branches = [i for _, i in sum(dc_edges, [])]
            all_links = list(set(n.links.index).intersection(all_dc_branches))
            all_dc_lines = list(set(n.lines.index).intersection(all_dc_branches))

            all_dc_lengths = pd.concat(
                [n.links.loc[all_links, "length"], n.lines.loc[all_dc_lines, "length"]]
            )
            all_dc_capacities = pd.concat(
                [n.links.loc[all_links, "p_nom"], n.lines.loc[all_dc_lines, "s_nom"]]
            )
            name = all_dc_lengths.idxmax() + "+{}".format(len(all_dc_branches) - 1)

            # branches of a segment run in parallel, segments run in series
            segments = [
                [branch for component, branch in segment] for segment in dc_edges
            ]
            length = sum(all_dc_lengths.loc[s].mean() for s in segments)
            p_nom = min(all_dc_capacities.loc[s].sum() for s in segments)

            # HVDC part is represented as "Link" component
            if dc_as_links:
                p_max_pu = config_links.get("p_max_pu", 1.0)
                lengths = n.links.loc[all_links, "length"]
                underwater_fraction = (
                    lengths * n.links.loc[all_links, "underwater_fraction"]
                ).sum() / lengths.sum()
            # HVDC part is represented as "Line" component
            else:
                p_max_pu = config_lines.get("p_max_pu", 1.0)
                lengths = n.lines.loc[all_dc_lines, "length"]
                underwater_fraction = (
                    (lengths * n.lines.loc[all_dc_lines, "underwater_fraction"]).sum()
                    / lengths.sum()
                    if len(lengths) > 0
                    else 0
                )

            params = dict(
                carrier="DC",
                bus0=b[0],
                bus1=b[1],
                length=length,
                p_nom=p_nom,
                underwater_fraction=underwater_fraction,
                p_max_pu=p_max_pu,
                p_min_pu=-p_max_pu,
                underground=False,
                under_construction=False,
            )

            logger.info(
                "Joining the links and DC lines {} connecting the buses {} to simple link {}".format(
                    ", ".join(all_dc_branches), ", ".join(buses), name
                )
            )

            n.remove("Link", all_links)
            n.remove("Line", all_dc_lines)

            static_attrs = n.components["Link"]["attrs"].loc[lambda df: df.static]
            for attr, default in static_attrs.default.items():
                params.setdefault(attr, default)
            n.links.loc[name] = params

    logger.debug("Collecting all components using the busmap")

    _aggregate_and_move_components(
        n,
        busmap,
        connection_lengths_to_bus,
        output,
        aggregation_strategies=aggregation_strategies,
        exclude_carriers=exclude_carriers,
    )
    return n, busmap


def remove_stubs(
    n: pypsa.Network,
    cluster_config: dict,
    renewable_config: dict,
    hvdc_as_lines: bool,
    lines_length_factor: float,
    output: object,
    aggregation_strategies: dict = dict(),
):
    """
    Remove stubs from the network.

    Parameters
    ----------
    n : pypsa.Network
        The network to modify.
    cluster_config : dict
        Configuration dictionary for cluster configuration.
    renewable_config : dict
        Configuration dictionary for renewable technologies.
    hvdc_as_lines : bool
        Flag indicating whether HVDC lines are treated as lines.
    lines_length_factor : float
        Factor to scale line lengths by.
    output : object
        Output Snakemake object to write to.
    aggregation_strategies : dict
        Strategies for aggregating components.

    Returns
    -------
    n : pypsa.Network
        The network with stubs removed.
    busmap : pd.Series
        Mapping from previous bus names to new bus names.
    """
    logger.info("Removing stubs")

    across_borders = cluster_config.get("remove_stubs_across_borders", True)
    matching_attrs = [] if across_borders else ["country"]

    busmap = busmap_by_stubs(n, matching_attrs)

    connection_lengths_to_bus = _compute_connection_lengths_to_bus(
        n,
        busmap,
        renewable_config,
        hvdc_as_lines,
        lines_length_factor,
    )

    exclude_carriers = cluster_config.get("exclude_carriers", [])

    _aggregate_and_move_components(
        n,
        busmap,
        connection_lengths_to_bus,
        output,
        aggregation_strategies=aggregation_strategies,
        exclude_carriers=exclude_carriers,
    )

    return n, busmap


def aggregate_to_substations(n, aggregation_strategies=dict(), buses_i=None):
    # can be used to aggregate a selection of buses to electrically closest neighbors
    # if no buses are given, nodes that are no substations or without offshore connection are aggregated

    if buses_i is None:
        logger.info(
            "Aggregating buses that are no substations or have no valid offshore connection"
        )
        # isolated buses should be excluded from adjacency_matrix calculations
        n.determine_network_topology()
        # duplicated sub-networks mean that there is at least one interconnection between buses
        i_islands = n.buses[
            (~n.buses.duplicated(subset=["sub_network"], keep=False))
            & (n.buses.carrier == "AC")
        ].index

        buses_i = list(
            set(n.buses.index)
            - set(i_islands)
            - set(n.generators.bus)
            - set(n.loads.bus)
        )

    weight = pd.concat(
        {
            "Line": n.lines.length / n.lines.s_nom.clip(1e-3),
            "Link": n.links.length / n.links.p_nom.clip(1e-3),
        }
    )

    adj = n.adjacency_matrix(branch_components=["Line", "Link"], weights=weight)

    bus_indexer = n.buses.index.get_indexer(buses_i)
    dist = pd.DataFrame(
        dijkstra(adj, directed=False, indices=bus_indexer), buses_i, n.buses.index
    )

    dist[buses_i] = (
        np.inf
    )  # bus in buses_i should not be assigned to different bus in buses_i

    # avoid assignment a bus to a wrong country
    for c in n.buses.country.unique():
        incountry_b = n.buses.country == c
        dist.loc[incountry_b, ~incountry_b] = np.inf

    # avoid assignment DC buses to AC ones
    for c in n.buses.carrier.unique():
        incarrier_b = n.buses.carrier == c
        dist.loc[incarrier_b, ~incarrier_b] = np.inf

    busmap = n.buses.index.to_series()
    if not dist.empty:
        busmap.loc[buses_i] = dist.idxmin(1)

    line_strategies = aggregation_strategies.get("lines", dict())
    bus_strategies = aggregation_strategies.get("buses", dict())
    generator_strategies = aggregation_strategies.get("generators", dict())
    one_port_strategies = aggregation_strategies.get("one_ports", dict())

    clustering = get_clustering_from_busmap(
        n,
        busmap,
        aggregate_generators_weighted=True,
        aggregate_generators_carriers=None,
        aggregate_one_ports=["Load", "StorageUnit"],
        line_length_factor=1.0,
        line_strategies=line_strategies,
        bus_strategies=bus_strategies,
        generator_strategies=generator_strategies,
        one_port_strategies=one_port_strategies,
        scale_link_capital_costs=False,
    )
    return clustering.n, busmap


def cluster(
    n,
    n_clusters,
    alternative_clustering,
    build_shape_options,
    country_list,
    distribution_cluster,
    focus_weights,
    gadm_layer_id,
    geo_crs,
    renewable_config,
    solver_name,
    algorithm="hac",
    feature=None,
    aggregation_strategies=dict(),
):
    logger.info(f"Clustering to {n_clusters} buses")

    renewable_carriers = pd.Index(
        [
            tech
            for tech in n.generators.carrier.unique()
            if tech.split("-", 2)[0] in renewable_config
        ]
    )

    def consense(x):
        v = x.iat[0]
        assert (
            x == v
        ).all() or x.isnull().all(), "The `potential` configuration option must agree for all renewable carriers, for now!"
        return v

    potential_mode = (
        consense(
            pd.Series(
                [renewable_config[tech]["potential"] for tech in renewable_carriers]
            )
        )
        if len(renewable_carriers) > 0
        else "conservative"
    )
    clustering = clustering_for_n_clusters(
        n,
        n_clusters,
        alternative_clustering,
        gadm_layer_id,
        geo_crs,
        country_list,
        distribution_cluster,
        build_shape_options,
        custom_busmap=False,
        aggregation_strategies=aggregation_strategies,
        potential_mode=potential_mode,
        solver_name=solver_name,
        algorithm=algorithm,
        feature=feature,
        focus_weights=focus_weights,
    )

    return clustering.n, clustering.busmap


def drop_isolated_networks(n, threshold):
    """
    Find isolated subnetworks in the network and drop those of them which don't have
    load or have a load value lower than a threshold.

    Parameters
    ----------
    iso_code : PyPSA.Network
        Original network
    threshold: float
        Load power used as a threshold to drop isolated nodes

    Returns
    -------
    modified network
    """
    n.determine_network_topology()

    # keep original values of the overall load and generation in the network
    # to track changes due to drop of buses
    generators_mean_origin = n.generators.p_nom.mean()
    load_mean_origin = n.loads_t.p_set.mean().mean()

    # duplicated sub-networks mean that there is at least one interconnection between buses
    p_by_node = (
        n.loads_t.p_set.mean()
        .groupby(n.loads.bus)
        .sum()
        .reindex(n.buses.index, fill_value=0.0)
    )
    p_by_sub = p_by_node.groupby(p_by_node.index.map(n.buses.sub_network)).sum()

    small_subs = p_by_sub[p_by_sub < threshold].index

    off_buses = n.buses[
        (n.buses.carrier == "AC") & n.buses.sub_network.isin(small_subs)
    ]

    i_islands = off_buses.index

    if off_buses.empty:
        return n

    # skip a isolated bus for countries represented by only isolated nodes
    for c in off_buses["country"].unique():
        isc_offbus = off_buses["country"] == c
        n_bus_off = isc_offbus.sum()
        n_bus = (n.buses["country"] == c).sum()
        if n_bus_off == n_bus:
            i_islands = i_islands[i_islands != off_buses[isc_offbus].index[0]]

    i_loads_drop = n.loads[n.loads.bus.isin(i_islands)].index
    i_generators_drop = n.generators[n.generators.bus.isin(i_islands)].index
    i_links_drop = n.links[
        n.links.bus0.isin(i_islands) | n.links.bus1.isin(i_islands)
    ].index
    i_lines_drop = n.lines[
        n.lines.bus0.isin(i_islands) | n.lines.bus1.isin(i_islands)
    ].index

    n.remove("Bus", i_islands)
    n.remove("Load", i_loads_drop)
    n.remove("Generator", i_generators_drop)
    n.remove("Link", i_links_drop)
    n.remove("Line", i_lines_drop)

    n.determine_network_topology()

    load_mean_final = n.loads_t.p_set.mean().mean()
    generators_mean_final = n.generators.p_nom.mean()

    logger.info(
        f"Dropped {len(i_islands)} buses. A resulted load discrepancy is {(100 * ((load_mean_final - load_mean_origin)/load_mean_origin)):2.1}% and {(100 * ((generators_mean_final - generators_mean_origin)/generators_mean_origin)):2.1}% for average load and generation capacity, respectively"
    )

    return n


def transform_to_gdf(n, network_crs):
    buses_df = n.buses.copy()
    buses_df["bus_id"] = buses_df.index

    # load data are crucial to deal with sub-networks
    load_by_bus = n.loads_t.p_set.sum().groupby(n.loads.bus).sum()
    buses_df["load"] = load_by_bus.reindex(buses_df.index, fill_value=0.0)
    buses_df["load_in_subnetw"] = buses_df.groupby(["country", "sub_network"])[
        "load"
    ].transform("sum")
    buses_df["load_in_country"] = buses_df.groupby(["country"])["load"].transform("sum")
    buses_df["sbntw_share_of_country_load"] = buses_df.apply(
        lambda row: (
            row.load_in_subnetw / row.load_in_country if row.load_in_country > 0 else 0
        ),
        axis=1,
    )
    buses_df["is_backbone_sbntw"] = (
        buses_df.groupby(["country"], as_index=True)[
            "sbntw_share_of_country_load"
        ].transform("max")
        <= buses_df["sbntw_share_of_country_load"]
    )

    gdf_buses = gpd.GeoDataFrame(
        buses_df,
        geometry=gpd.points_from_xy(buses_df.x, buses_df.y),
        crs=network_crs,
    )
    return gdf_buses


def merge_into_network(n, threshold, aggregation_strategies=dict()):
    """
    Find isolated AC nodes and sub-networks in the network and merge those of
    them which have load value and a number of buses below than the specified
    thresholds into a backbone network.

    Parameters
    ----------
    n : PyPSA.Network
        Original network
    threshold : float
        Load power used as a threshold to merge isolated nodes
    aggregation_strategies: dictionary
        Functions to be applied to calculate parameters of the aggregated grid

    Returns
    -------
    modified network
    """
    # keep original values of the overall load and generation in the network
    # to track changes due to drop of buses
    generators_mean_origin = n.generators.p_nom.mean()
    load_mean_origin = n.loads_t.p_set.mean().mean()

    network_crs = snakemake.params.crs["geo_crs"]

    n.determine_network_topology()

    n_buses_gdf = transform_to_gdf(n, network_crs=network_crs)

    # do not merge sub-networks spanned through a number of countries
    n_buses_gdf["is_multicnt_subntw"] = n_buses_gdf.sub_network.map(
        n_buses_gdf.groupby(["sub_network"]).country.nunique() > 1
    )

    gdf_islands = (
        n_buses_gdf.query("~is_multicnt_subntw")
        .query("carrier=='AC'")
        .query("sbntw_share_of_country_load < @threshold")
    )
    # return the original network if no isolated nodes are detected
    if len(gdf_islands) == 0:
        return n, n.buses.index.to_series()

    gdf_backbone_buses = n_buses_gdf.query("is_backbone_sbntw").query("carrier=='AC'")

    # find the closest buses of the backbone networks for each isolated network and each country
    islands_bcountry = {k: d for k, d in gdf_islands.groupby("country")}
    gdf_map = (
        gdf_backbone_buses.query("country in @islands_bcountry")
        .groupby("country")
        .apply(
            lambda d: gpd.sjoin_nearest(islands_bcountry[d.name], d),
            include_groups=False,
        )
    )
    nearest_bus_df = n.buses.loc[n.buses.index.isin(gdf_map.bus_id_right)]

    i_lines_islands = n.lines.loc[n.lines.bus1.isin(gdf_islands.index)].index
    n.remove("Line", i_lines_islands)

    isolated_buses_mapping = (
        gdf_map[["bus_id_right"]].droplevel("country").to_dict()["bus_id_right"]
    )

    busmap = (
        n.buses.index.to_series()
        .replace(isolated_buses_mapping)
        .astype(str)
        .rename("busmap")
    )

    # return the original network if no changes are detected
    if (busmap.index == busmap).all():
        return n, n.buses.index.to_series()

    line_strategies = aggregation_strategies.get("lines", dict())
    bus_strategies = aggregation_strategies.get("buses", dict())
    generator_strategies = aggregation_strategies.get("generators", dict())
    one_port_strategies = aggregation_strategies.get("one_ports", dict())

    clustering = get_clustering_from_busmap(
        n,
        busmap,
        aggregate_generators_weighted=True,
        aggregate_generators_carriers=None,
        # aggregate_one_ports=["Load", "StorageUnit"],  # TODO: restore when PyPSA version is updated
        line_length_factor=1.0,
        line_strategies=line_strategies,
        bus_strategies=bus_strategies,
        generator_strategies=generator_strategies,
        one_port_strategies=one_port_strategies,
        scale_link_capital_costs=False,
    )

    load_mean_final = n.loads_t.p_set.mean().mean()
    generators_mean_final = n.generators.p_nom.mean()

    logger.info(
        f"Fetched {len(gdf_islands)} isolated buses into the network. Load attached to a single bus with discrepancies of {(100 * ((load_mean_final - load_mean_origin)/load_mean_origin)):2.1E}% and {(100 * ((generators_mean_final - generators_mean_origin)/generators_mean_origin)):2.1E}% for load and generation capacity, respectively"
    )

    return clustering.n, busmap


def merge_isolated_networks(n, threshold, aggregation_strategies=dict()):
    """
    Find isolated subnetworks in the network and merge those of them which have load
    value below than a specified threshold into a single isolated node which
    represents all the remote generation.

    Parameters
    ----------
    n : PyPSA.Network
        Original network
    threshold : float
        Load power used as a threshold to merge isolated nodes
    aggregation_strategies: dictionary
        Functions to be applied to calculate parameters of the aggregated grid

    Returns
    -------
    modified network
    """
    # keep original values of the overall load and generation in the network
    # to track changes due to drop of buses
    generators_mean_origin = n.generators.p_nom.mean()
    load_mean_origin = n.loads_t.p_set.mean().mean()

    n.determine_network_topology()

    p_by_node = (
        n.loads_t.p_set.mean()
        .groupby(n.loads.bus)
        .sum()
        .reindex(n.buses.index, fill_value=0.0)
    )
    p_by_sub = p_by_node.groupby(p_by_node.index.map(n.buses.sub_network)).sum()

    small_subs = p_by_sub[p_by_sub < threshold].index

    off_buses = n.buses[
        (n.buses.carrier == "AC") & n.buses.sub_network.isin(small_subs)
    ]

    i_islands_merge = off_buses.index

    # all the nodes to be merged should be mapped into a single node
    map_isolated_node_by_country = (
        n.buses.assign(bus_id=n.buses.index)
        .loc[i_islands_merge]
        .groupby("country")["bus_id"]
        .first()
        .to_dict()
    )
    isolated_buses_mapping = n.buses.loc[i_islands_merge, "country"].replace(
        map_isolated_node_by_country
    )
    busmap = (
        n.buses.index.to_series()
        .replace(isolated_buses_mapping)
        .astype(str)
        .rename("busmap")
    )

    # return the original network if no changes are detected
    if (busmap.index == busmap).all():
        return n, n.buses.index.to_series()

    line_strategies = aggregation_strategies.get("lines", dict())
    bus_strategies = aggregation_strategies.get("buses", dict())
    generator_strategies = aggregation_strategies.get("generators", dict())
    one_port_strategies = aggregation_strategies.get("one_ports", dict())

    clustering = get_clustering_from_busmap(
        n,
        busmap,
        aggregate_generators_weighted=True,
        aggregate_generators_carriers=None,
        aggregate_one_ports=["Load", "StorageUnit"],
        line_length_factor=1.0,
        line_strategies=line_strategies,
        bus_strategies=bus_strategies,
        generator_strategies=generator_strategies,
        one_port_strategies=one_port_strategies,
        scale_link_capital_costs=False,
    )

    load_mean_final = n.loads_t.p_set.mean().mean()
    generators_mean_final = n.generators.p_nom.mean()

    logger.info(
        f"Merged {len(i_islands_merge)} buses. Load attached to a single bus with discrepancies of {(100 * ((load_mean_final - load_mean_origin)/load_mean_origin)):2.1E}% and {(100 * ((generators_mean_final - generators_mean_origin)/generators_mean_origin)):2.1E}% for load and generation capacity, respectively"
    )

    return clustering.n, busmap


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake("simplify_network", simpl="")

    configure_logging(snakemake)

    n = pypsa.Network(snakemake.input.network)
    source_line_types = n.line_types.copy()

    # Add year suffix to carrier names for clustering
    add_year_suffix_to_carriers(n)

    base_voltage = snakemake.params.electricity["base_voltage"]
    lines_config = snakemake.params.config_lines
    countries = snakemake.config["countries"]

    use_country_specific_types = lines_config.get(
        "use_country_specific_types",
        False,
    )

    ac_types = lines_config["ac_types"]
    dc_types = lines_config["dc_types"]

    use_country_specific_ac_types = use_country_specific_types and all(
        country in ac_types for country in countries
    )

    use_country_specific_dc_types = use_country_specific_types and all(
        country in dc_types for country in countries
    )
    exclude_carriers = snakemake.params.clustering["simplify_network"].get(
        "exclude_carriers", []
    )
    hvdc_as_lines = snakemake.params.electricity["hvdc_as_lines"]
    aggregation_strategies = snakemake.params.aggregation_strategies

    # Aggregation strategies must be set for all columns
    update_config_dictionary(
        config_dict=aggregation_strategies,
        parameter_key_to_fill="lines",
        dict_to_use={"v_nom": "first", "geometry": "first", "bounds": "first"},
    )
    update_config_dictionary(
        config_dict=aggregation_strategies,
        parameter_key_to_fill="buses",
        dict_to_use={
            "v_nom": "first",
            "lat": "mean",
            "lon": "mean",
            "country": "first",
        },
    )

    n, trafo_map = simplify_network_to_base_voltage(
        n,
        ac_types,
        dc_types,
        base_voltage,
        use_country_specific_ac_types,
        use_country_specific_dc_types,
    )

    n, simplify_links_map = simplify_links(
        n,
        snakemake.params.renewable,
        hvdc_as_lines,
        snakemake.params.config_lines,
        snakemake.params.config_links,
        snakemake.output,
        exclude_carriers,
        aggregation_strategies,
    )

    busmaps = [trafo_map, simplify_links_map]

    cluster_config = snakemake.params.clustering["simplify_network"]
    renewable_config = snakemake.params.renewable
    lines_length_factor = snakemake.params.config_lines["length_factor"]
    if cluster_config.get("remove_stubs", True):
        n, stub_map = remove_stubs(
            n,
            cluster_config,
            renewable_config,
            hvdc_as_lines,
            lines_length_factor,
            snakemake.output,
            aggregation_strategies=aggregation_strategies,
        )
        busmaps.append(stub_map)

    if cluster_config.get("to_substations", False):
        n, substation_map = aggregate_to_substations(n, aggregation_strategies)
        busmaps.append(substation_map)

    # treatment of outliers (nodes without a profile for considered carrier):
    # all nodes that have no profile of the given carrier are being aggregated to closest neighbor
    if (
        snakemake.config.get("clustering", {})
        .get("cluster_network", {})
        .get("algorithm", "hac")
        == "hac"
        or cluster_config.get("algorithm", "hac") == "hac"
    ):
        carriers = (
            cluster_config.get("feature", "solar+onwind-time").split("-")[0].split("+")
        )
        for carrier in carriers:
            # isolated buses should be excluded from adjacency_matrix calculations
            n.determine_network_topology()
            # duplicated sub-networks mean that there is at least one interconnection between buses
            i_islands = n.buses[
                (~n.buses.duplicated(subset=["sub_network"], keep=False))
                & (n.buses.carrier == "AC")
            ].index

            buses_i = list(
                set(n.buses.index)
                - set(i_islands)
                - set(n.generators.query("carrier == @carrier").bus)
            )
            logger.info(
                f"clustering preparation (hac): aggregating {len(buses_i)} buses of type {carrier}."
            )
            n, busmap_hac = aggregate_to_substations(n, aggregation_strategies, buses_i)
            busmaps.append(busmap_hac)

    if snakemake.wildcards.simpl:
        alternative_clustering = snakemake.params.clustering["alternative_clustering"]
        build_shape_options = snakemake.params.build_shape_options
        country_list = snakemake.params.countries
        distribution_cluster = snakemake.params.clustering["distribute_cluster"]
        focus_weights = (
            snakemake.params.focus_weights
            or snakemake.params.clustering["focus_weights"]
        )
        gadm_layer_id = snakemake.params.build_shape_options["gadm_layer_id"]
        geo_crs = snakemake.params.crs["geo_crs"]
        renewable_config = snakemake.params.renewable
        solver_name = snakemake.config["solving"]["solver"]["name"]

        n, cluster_map = cluster(
            n,
            int(snakemake.wildcards.simpl),
            alternative_clustering,
            build_shape_options,
            country_list,
            distribution_cluster,
            focus_weights,
            gadm_layer_id,
            geo_crs,
            renewable_config,
            solver_name,
            cluster_config.get("algorithm", "hac"),
            cluster_config.get("feature", None),
            aggregation_strategies=aggregation_strategies,
        )
        busmaps.append(cluster_map)

    # some entries in n.buses are not updated in previous functions, therefore can be wrong. as they are not needed
    # and are lost when clustering (for example with the simpl wildcard), we remove them for consistency:
    buses_c = {
        "symbol",
        "tags",
        "under_construction",
        "substation_lv",
        "substation_off",
    }.intersection(n.buses.columns)

    n.buses = n.buses.drop(buses_c, axis=1)

    update_p_nom_max(n)

    # Option for subregion
    subregion_shapes = snakemake.input.get("subregion_shapes")
    if subregion_shapes:
        crs = snakemake.params.crs
        tolerance = snakemake.config.get("subregion", {}).get("tolerance", 100)
        n = nearest_shape(n, subregion_shapes, crs, tolerance=tolerance)

    p_threshold_drop_isolated = cluster_config.get("p_threshold_drop_isolated", False)
    p_threshold_merge_isolated = cluster_config.get("p_threshold_merge_isolated", False)
    s_threshold_fetch_isolated = cluster_config.get("s_threshold_fetch_isolated", False)

    if p_threshold_drop_isolated:
        n = drop_isolated_networks(n, threshold=p_threshold_drop_isolated)

    if p_threshold_merge_isolated:
        n, merged_nodes_map = merge_isolated_networks(
            n,
            threshold=p_threshold_merge_isolated,
            aggregation_strategies=aggregation_strategies,
        )
        busmaps.append(merged_nodes_map)

    if s_threshold_fetch_isolated:
        n, fetched_nodes_map = merge_into_network(
            n,
            threshold=s_threshold_fetch_isolated,
            aggregation_strategies=aggregation_strategies,
        )
        busmaps.append(fetched_nodes_map)

    if subregion_shapes:
        logger.info("Deactivate subregion classificaition")
        original_shapes = snakemake.input.original_shapes
        n = nearest_shape(n, original_shapes, crs, tolerance=tolerance)

    # Restore base carrier names (remove year suffixes) before saving
    restore_base_carrier_names(n)

    # Restore line types lost when clustering creates a new network.
    used_line_types = pd.Index(
        n.lines["type"].dropna().loc[lambda values: values != ""].unique()
    )
    missing_line_types = used_line_types.difference(n.line_types.index)

    unavailable_line_types = missing_line_types.difference(source_line_types.index)
    if not unavailable_line_types.empty:
        raise ValueError(
            "The following line types are used by lines but are unavailable in "
            f"the source network: {unavailable_line_types.tolist()}"
        )

    for line_type in missing_line_types:
        n.add(
            "LineType",
            line_type,
            **source_line_types.loc[line_type].dropna().to_dict(),
        )

    if not missing_line_types.empty:
        logger.info(
            "Restored line types removed during network clustering: %s",
            missing_line_types.tolist(),
        )

    n.meta = dict(snakemake.config, **dict(wildcards=dict(snakemake.wildcards)))
    n.export_to_netcdf(snakemake.output.network)

    busmap_s = reduce(lambda x, y: x.map(y), busmaps[1:], busmaps[0])
    busmap_s.to_csv(snakemake.output.busmap)

    cluster_regions(busmaps, snakemake.input, snakemake.output)
