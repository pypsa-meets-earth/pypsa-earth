# SPDX-FileCopyrightText: GED (Global Energy District) contributors
#
# SPDX-License-Identifier: MIT
"""
GED (Global Energy District) nuclear island scenario.

Adds to the PyPSA network:

* 100 islands (buses ``GED island <i>``, carrier "island"),
* 10 nuclear generators per island (identical capacity, carrier "nuclear"),
* one offshore platform per island (bus ``GED platform <i>``, carrier
  "offshore platform") that controls the world-wide distribution of energy
  via inter-island and platform-to-platform HVDC links.

The scenario follows the standard PyPSA-Earth script conventions
(``add_electricity.py`` etc.): one module per building block, a
:func:`build` entry point that takes a ``pypsa.Network`` and modifies it
in place, and ``if __name__ == "__main__":`` execution that loads the
currently solved network, applies the scenario and saves it.

Configuration is read from ``config.ged.yaml`` under the ``GED`` key.

SPDX-License-Identifier: MIT
"""

import logging

import pypsa

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Defaults (overridable from config.ged.yaml -> GED section)
# ---------------------------------------------------------------------------

DEFAULTS = {
    "n_islands": 100,
    "generators_per_island": 10,
    "generator_capacity": 1.0,          # GW, identical for every plant
    "generator_efficiency": 0.9,        # availability/capacity factor
    "marginal_cost": 0.5,               # EUR/MWh (nuclear fuel + O&M)
    "platform_capacity": 50.0,          # GW, throughput per offshore platform
    "link_capacity": 5.0,               # GW, per inter-island/platform HVDC link
    "p_nom_min": 0.0,
    "carrier": "nuclear",
    "bus_suffix_island": "GED island",
    "bus_suffix_platform": "GED platform",
}


def ged_config(cfg):
    """Return the GED section of a configuration dict, merged over defaults."""
    section = dict(DEFAULTS)
    try:
        section.update(cfg.get("GED", {}))
    except AttributeError:
        pass
    return section


# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------


def add_islands(n, cfg):
    """Add the 100 island buses, one per district.

    Each island is modelled as an AC bus carrying the carrier ``island`` so
    that the topology is visible in plots and statistics.
    """
    islands = [
        f"{cfg['bus_suffix_island']} {i:03d}" for i in range(1, cfg["n_islands"] + 1)
    ]
    n.add(
        "Bus",
        islands,
        carrier="island",
        voltage=cfg.get("bus_voltage", 380.0),
        coordinates=cfg.get("bus_coordinates", (0.0, 0.0)),
    )
    logger.info("Added %d GED islands.", len(islands))
    return islands


def add_nuclear_plants(n, cfg, islands):
    """Add 10 identical nuclear generators on every island.

    Naming convention: ``GED nuclear <island index>-<plant index>``
    e.g. ``GED nuclear 001-03`` is the third plant of island 1.
    """
    records = []
    for bus in islands:
        idx = bus.split()[-1]  # island number, zero-padded
        for j in range(1, cfg["generators_per_island"] + 1):
            records.append(
                {
                    "Name": f"GED nuclear {idx}-{j:02d}",
                    "Bus": bus,
                    "carrier": cfg["carrier"],
                    "p_nom": cfg["generator_capacity"],
                    "p_nom_extendable": False,
                    "p_nom_min": cfg["p_nom_min"],
                    "efficiency": cfg["generator_efficiency"],
                    "marginal_cost": cfg["marginal_cost"],
                    "capital_cost": 0.0,
                    "build_year": cfg.get("build_year", 2026),
                    "lifetime": cfg.get("lifetime", 40),
                }
            )
    n.add("Generator", records)
    total = cfg["n_islands"] * cfg["generators_per_island"]
    logger.info(
        "Added %d GED nuclear generators (%.2f GW each).", total, cfg["generator_capacity"]
    )


def add_offshore_platforms(n, cfg):
    """Add one offshore platform bus per island.

    The platform is the distribution hub: it collects the nuclear output of
    its island and routes it to the world grid through HVDC links.
    """
    platforms = [
        f"{cfg['bus_suffix_platform']} {i:03d}"
        for i in range(1, cfg["n_islands"] + 1)
    ]
    n.add(
        "Bus",
        platforms,
        carrier="offshore platform",
        voltage=cfg.get("bus_voltage", 380.0),
        coordinates=cfg.get("platform_coordinates", (0.0, 0.0)),
    )
    n.add(
        "Store",
        [f"GED platform store {i:03d}" for i in range(1, cfg["n_islands"] + 1)],
        bus=platforms,
        e_nom_nom=cfg.get("platform_storage_capacity", 100.0),
        e_cyl=cfg.get("platform_storage_e_cyl", 1.0),
        e_nom_extendable=False,
    )
    logger.info("Added %d GED offshore platforms with stores.", len(platforms))
    return platforms


def add_distribution_links(n, cfg, islands, platforms):
    """Link islands to their platform and build the world-wide grid.

    Topology:

    * island -> its own platform: collector link (``GED collector``),
      capacity = 10 plants * plant capacity,
    * platform k -> platform k+1 (ring, wrapping around): HVDC backbone
      (``GED world grid``),
    * every island is connected to the backbone through its platform, so the
      platforms jointly control the distribution of energy to the world.
    """
    collector_capacity = cfg["generators_per_island"] * cfg["generator_capacity"]
    link_capacity = cfg["link_capacity"]

    # 1. island -> platform collectors
    n.add(
        "Link",
        [f"GED collector {idx}" for idx in (b.split()[-1] for b in islands)],
        bus0=islands,
        bus1=platforms,
        p_nom=collector_capacity,
        p_min_pu=-1.0,
        efficiency=cfg.get("link_efficiency", 0.98),
    )

    # 2. platform ring backbone (k -> k+1, last wraps to first)
    ring = [f"GED world grid {idx}" for idx in (b.split()[-1] for b in platforms)]
    n.add(
        "Link",
        ring,
        bus0=platforms,
        bus1=platforms[1:] + platforms[:1],
        p_nom=link_capacity,
        p_nom_extendable=True,
        p_min_pu=-1.0,
        efficiency=cfg.get("link_efficiency", 0.98),
    )
    logger.info(
        "Added %d collector links and %d world-grid HVDC links.",
        len(islands),
        len(ring),
    )


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def build(n, cfg=None):
    """Apply the GED scenario to network ``n`` in place.

    Parameters
    ----------n
    pypsa.Network
        The network to modify.
    cfg : dict, optional
        Full configuration dict (as loaded from YAML); the ``GED`` section
        is used. Falls back to defaults when omitted.
    """
    cfg = ged_config(cfg or {})
    islands = add_islands(n, cfg)
    add_nuclear_plants(n, cfg, islands)
    platforms = add_offshore_platforms(n, cfg)
    add_distribution_links(n, cfg, islands, platforms)
    return n


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--network", default="networks/network.ged.nc",
                        help="PyPSA network file (.nc) to modify")
    parser.add_argument("--config", default="config.ged.yaml",
                        help="YAML config file with a GED section")
    args = parser.parse_args()

    import yaml

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    n = pypsa.Network(args.network)
    build(n, cfg)
    n.export()
    logger.info("GED scenario applied; network saved to %s", args.network)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
